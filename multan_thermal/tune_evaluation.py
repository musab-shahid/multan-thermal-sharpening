"""Run the registered inner forest fits for one date, resuming completed block pairs."""

import argparse
import csv
import hashlib
import json
import sqlite3
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import sklearn
from threadpoolctl import threadpool_limits

from .evaluation_pair import ROOT, evaluation_pair
from .forest import GEOMETRY, LEAF_SIZES, _forest
from .pilot_range import read_pilot_grid
from .predictors import FEATURES
from .spatial import iter_block_folds


def read_rows(path):
    with path.open(newline='', encoding='utf-8') as handle:
        return list(csv.DictReader(handle))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_design(date):
    grid, pair = evaluation_pair(date)
    directory = ROOT/'evaluation'/date
    audit = json.loads((directory/'audit.json').read_text())
    cfg = json.loads(GEOMETRY.read_text())
    if audit['geometry'] != cfg or audit['pair'] != pair:
        raise ValueError('Evaluation date or geometry differs from the recorded audit')
    data = directory/'rasters'
    def checked(name, size, **kwargs):
        if sha(data/name) != audit['raster_sha256'][name]:
            raise ValueError(f'{name} differs from the input audit')
        return read_pilot_grid(data/name, grid, size, **kwargs)
    coarse = checked('coarse_270m_K.tif', 270)
    cube = checked('predictors_270m.tif', 270, predictors=True)
    eligible = np.isfinite(coarse) & np.isfinite(cube).all(axis=0) & (abs(cube[FEATURES.index('NDVI')]) <= 1)
    with np.load(directory/'support_masks.npz', allow_pickle=False) as masks:
        np.testing.assert_array_equal(masks['eligible'], eligible)
        supported = masks['supported']
    folds = {f.block_id: f for f in iter_block_folds(eligible, block_parents=cfg['block_parents'],
                                                     buffer_m=cfg['buffer_m'], parent_size_m=270)}
    supported_folds = {}
    for row in read_rows(directory/'outer_folds.csv'):
        key = (int(row['outer_row']), int(row['outer_col']))
        f = folds[key]
        if int(f.test.sum()) != int(row['test_parents']) or int(f.train.sum()) != int(row['train_parents']):
            raise ValueError(f'Outer counts differ for {key}')
        if row['supported'] == 'True':
            supported_folds[key] = int(row['qualifying_inner_blocks'])
    union = np.zeros_like(eligible)
    for key in supported_folds:
        union |= folds[key].test
    np.testing.assert_array_equal(union, supported)
    if len(supported_folds) != audit['support']['supported_outer_blocks']:
        raise ValueError('Unexpected number of supported blocks')
    return grid, directory, audit, coarse, cube, folds, supported_folds, supported


def pair_jobs(directory, folds, outer):
    """Swapping outer/inner leaves the training intersection identical. Test masks remain directional."""
    jobs = {}
    counts = dict.fromkeys(outer, 0)
    for row in read_rows(directory/'inner_folds.csv'):
        a = (int(row['outer_row']), int(row['outer_col']))
        b = (int(row['inner_row']), int(row['inner_col']))
        if a not in outer or row['supported'] != 'True':
            continue
        if ((folds[a].train & folds[b].train).sum() != int(row['train_parents'])
                or (folds[a].train & folds[b].test).sum() != int(row['test_parents'])):
            raise ValueError(f'Inner masks differ from the frozen counts for {a}, {b}')
        jobs.setdefault(tuple(sorted((a, b))), []).append((a, b))
        counts[a] += 1
    if counts != outer:
        raise ValueError('Qualifying inner blocks differ from the audit')
    return jobs


def fit_pair(keys, directions, folds, coarse, cube):
    a, b = keys
    train = folds[a].train & folds[b].train
    x, y = cube[:, train].T, coarse[train]
    rows = []
    for leaf in LEAF_SIZES:
        model = _forest(leaf).fit(x, y)
        for outer, inner in directions:
            test = folds[outer].train & folds[inner].test
            error = model.predict(cube[:, test].T) - coarse[test]
            rows.append([*outer, *inner, leaf, float(np.sqrt(np.mean(error**2)))])
    return rows


def run_key(directory):
    sources = Path(__file__).parent
    files = [directory/n for n in ('audit.json','support_masks.npz','inner_folds.csv','outer_folds.csv')]
    files += [sources/n for n in ('forest.py','spatial.py','tune_evaluation.py')]
    signature = [sklearn.__version__, np.__version__, *(sha(path) for path in files)]
    return hashlib.sha256(json.dumps(signature).encode()).hexdigest()


def tune(date, workers):
    if workers < 1:
        raise ValueError('Use at least one worker')
    _, directory, _, coarse, cube, folds, outer, _ = load_design(date)
    jobs = pair_jobs(directory, folds, outer)
    run = run_key(directory)
    path = directory/'rasters'/'inner_fits.sqlite'
    with sqlite3.connect(path, timeout=60) as db, threadpool_limits(limits=1):
        db.execute('CREATE TABLE IF NOT EXISTS fits (run TEXT, pair TEXT, scores TEXT NOT NULL, PRIMARY KEY(run,pair))')
        completed = {key for key, in db.execute('SELECT pair FROM fits WHERE run=?', (run,))}
        todo = [key for key in jobs if json.dumps(key) not in completed]
        # Short fits first so checkpoints begin arriving promptly.
        todo.sort(key=lambda k: int((folds[k[0]].train & folds[k[1]].train).sum()))
        total = len(jobs)
        print(f'{total} training masks, {sum(map(len,jobs.values()))} directional splits, '
              f'{total-len(todo)} cached; {workers} independent workers', flush=True)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(fit_pair, key, jobs[key], folds, coarse, cube): key for key in todo}
            for n, future in enumerate(as_completed(futures), total-len(todo)+1):
                key = futures[future]
                rows = future.result()
                db.execute('INSERT OR REPLACE INTO fits VALUES(?,?,?)', (run,json.dumps(key),json.dumps(rows, allow_nan=False)))
                db.commit()
                if n % 50 == 0 or n == total:
                    print(f'{n}/{total} training masks complete', flush=True)
        rows = [r for payload, in db.execute('SELECT scores FROM fits WHERE run=?', (run,))
                for r in json.loads(payload)]
    expected = {(*a,*b,leaf) for directions in jobs.values() for a,b in directions for leaf in LEAF_SIZES}
    if {tuple(r[:5]) for r in rows} != expected or len(rows) != len(expected):
        raise ValueError('Incomplete or duplicated directional tuning scores')
    out = directory/'scores'
    out.mkdir(exist_ok=True)
    from tempfile import NamedTemporaryFile
    with NamedTemporaryFile(mode='w', newline='', encoding='utf-8', dir=out, delete=False) as handle:
        writer = csv.writer(handle, lineterminator='\n')
        writer.writerow(['outer_row','outer_col','inner_row','inner_col','leaf','coarse_rmse_K'])
        writer.writerows(sorted(rows))
    Path(handle.name).replace(out/'tuning.csv')
    (out/'tuning_run.json').write_text(json.dumps(dict(date=date, run=run, unique_train_pairs=total,
                directional_splits=len(rows)//len(LEAF_SIZES), tuning_sha256=sha(out/'tuning.csv'),
                sklearn_version=sklearn.__version__), indent=2)+'\n', encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--date', required=True)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    tune(args.date, args.workers)

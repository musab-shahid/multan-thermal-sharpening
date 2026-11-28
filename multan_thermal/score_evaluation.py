"""Predict and score a registered date on its frozen common test footprint."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
from threadpoolctl import threadpool_limits

from .baselines import bicubic, fit_tsharp
from .evaluation_pair import ROOT
from .forest import LEAF_SIZES, refit_forest_fold
from .pilot_range import read_pilot_grid
from .predictors import FEATURES
from .scoring import score_block
from .tune_evaluation import load_design, read_rows, run_key, sha, tune
from .worldcover import FRACTIONS, block_scores, classify

METHODS = ('B0', 'B1', 'M1')


def write_csv(path, rows):
    with NamedTemporaryFile('w', newline='', encoding='utf-8', dir=path.parent, delete=False) as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    Path(handle.name).replace(path)


def save_arrays(path, **arrays):
    with NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        np.savez_compressed(handle, **arrays)
    Path(handle.name).replace(path)


def crop(block, side, factor=1):
    step = side*factor
    r, c = block
    return np.s_[r*step:(r+1)*step, c*step:(c+1)*step]


def baselines(coarse, cube, fine, folds, outer, supported):
    ndvi = FEATURES.index('NDVI')
    images = {'B0': bicubic(coarse, supported), 'B1': np.full(fine.shape[1:], np.nan)}
    slopes = {}
    for key in outer:
        fold = folds[key]
        model = fit_tsharp(coarse, cube[ndvi], fold.train)
        values = model.predict(coarse, fine[ndvi], fold.test)
        mask = fold.test_children
        np.testing.assert_array_equal(np.isfinite(values), mask)
        images['B1'][mask] = values[mask]
        slopes[key] = model
    return images, slopes


def load_scores(directory, outer):
    path = directory/'scores/tuning.csv'
    record = json.loads((path.parent/'tuning_run.json').read_text())
    if record['run'] != run_key(directory) or record['tuning_sha256'] != sha(path):
        raise ValueError('Tuning record does not match the current inputs and estimator')
    scores = {k: {leaf: {} for leaf in LEAF_SIZES} for k in outer}
    for row in read_rows(path):
        k = (int(row['outer_row']), int(row['outer_col']))
        inner = (int(row['inner_row']), int(row['inner_col']))
        leaf = int(row['leaf'])
        rmse = float(row['coarse_rmse_K'])
        if inner in scores[k][leaf] or not np.isfinite(rmse) or rmse < 0:
            raise ValueError('Invalid directional tuning score')
        scores[k][leaf][inner] = rmse
    expected = {k: set() for k in outer}
    for row in read_rows(directory/'inner_folds.csv'):
        k = (int(row['outer_row']), int(row['outer_col']))
        if k in expected and row['supported'] == 'True':
            expected[k].add((int(row['inner_row']), int(row['inner_col'])))
    for k in outer:
        if len(expected[k]) != outer[k] or any(set(v) != expected[k] for v in scores[k].values()):
            raise ValueError(f'Incomplete tuning for block {k}')
    return scores, record


def forest_image(directory, audit, coarse, cube, fine, folds, outer, scores, record):
    """Persist each completed outer prediction under a fingerprint of inputs and code."""
    sources = Path(__file__).parent
    signature = [record['run'], record['tuning_sha256'],
                 *(sha(sources/n) for n in ('score_evaluation.py', 'aggregation.py', 'baselines.py'))]
    key = hashlib.sha256(json.dumps(signature).encode()).hexdigest()
    cache = directory/'rasters'/'outer_predictions'/key
    cache.mkdir(parents=True, exist_ok=True)
    field = np.full(fine.shape[1:], np.nan)
    leaves = {}
    for i, block in enumerate(outer, 1):
        fold = folds[block]
        window = crop(block, audit['geometry']['block_parents'], 3)
        path = cache/f'{block[0]}_{block[1]}.npz'
        leaf = min(LEAF_SIZES, key=lambda v: np.mean(list(scores[block][v].values())))
        if not path.exists():
            fitted = refit_forest_fold(coarse, cube, fold, scores[block])
            values = fitted.predict(coarse, fine)
            np.testing.assert_array_equal(np.isfinite(values), fold.test_children)
            save_arrays(path, values=values[window], leaf=fitted.estimator.min_samples_leaf, block=block)
        with np.load(path, allow_pickle=False) as saved:
            if saved['leaf'].item() != leaf or tuple(saved['block']) != block:
                raise ValueError(f'Invalid prediction checkpoint for {block}')
            values = saved['values']
        np.testing.assert_array_equal(np.isfinite(values), fold.test_children[window])
        field[window] = values
        leaves[block] = leaf
        if i % 10 == 0 or i == len(outer):
            print(f'{i}/{len(outer)} outer predictions ready', flush=True)
    return field, leaves


def summarize(directory, coarse, truth, fields, labels, folds, outer, supported, slopes, leaves, audit):
    expected = supported.repeat(3, axis=0).repeat(3, axis=1)
    for image in fields.values():
        np.testing.assert_array_equal(np.isfinite(image), expected)
    side = audit['geometry']['block_parents']
    per_block, differences, by_class = [], [], []
    for block in outer:
        window, children = crop(block, side), crop(block, side, 3)
        fold = folds[block]
        pred = {m: field[children] for m, field in fields.items()}
        metrics = score_block(coarse[window], truth[children], pred, fold.test[window])
        identifier = dict(landsat_date=directory.name, block_row=block[0], block_col=block[1])
        for method in METHODS:
            m = metrics[method]
            per_block.append(dict(**identifier, method=method, children=m['scored_children'],
                                  **{k:m[k] for k in ('rmse_K','mae_K','bias_K','r2','within_parent_sd_K',
                                                      'spread_ratio','anomaly_correlation','parent_max_abs_K')}))
        for row in block_scores(labels[children], truth[children], pred, fold.test_children[children]):
            by_class.append(dict(**identifier, **row))
        differences.append(dict(**identifier, train_parents=int(fold.train.sum()), test_parents=int(fold.test.sum()),
                                inner_blocks=outer[block], leaf=leaves[block], tsharp_slope_K=slopes[block].slope,
                                tsharp_intercept_K=slopes[block].intercept,
                                bicubic_minus_forest_K=metrics['B0']['rmse_K']-metrics['M1']['rmse_K'],
                                tsharp_minus_forest_K=metrics['B1']['rmse_K']-metrics['M1']['rmse_K']))
    overall = score_block(coarse, truth, fields, supported)
    if (overall['Reference']['parent_max_abs_K'] > 3.1e-5
            or max(overall[m]['parent_max_abs_K'] for m in ('M1','B1')) > 1e-10):
        raise ValueError('Coarse-mean reconciliation failed')
    pooled = block_scores(labels, truth, fields, expected)
    counts = {r['group']:int(r['supported_children']) for r in read_rows(directory/'land_cover.csv')}
    for row in pooled:
        if row['children'] != counts[row['group']]:
            raise ValueError('Scored class coverage differs from the input audit')
        row['blocks'] = sum(r['blocks'] for r in by_class if (r['group'],r['method']) == (row['group'],row['method']))
    equal_block = {m:float(np.mean([r['rmse_K'] for r in per_block if r['method']==m])) for m in METHODS}
    out = directory/'scores'
    write_csv(out/'block_metrics.csv', per_block)
    write_csv(out/'paired_blocks.csv', differences)
    write_csv(out/'block_classes.csv', by_class)
    write_csv(out/'class_metrics.csv', pooled)
    summary = dict(landsat_date=directory.name, supported_blocks=len(outer), parents=int(supported.sum()),
                   children=int(expected.sum()), equal_block_rmse_K=equal_block, pooled=overall,
                   bicubic_minus_forest_K=equal_block['B0']-equal_block['M1'],
                   tsharp_minus_forest_K=equal_block['B1']-equal_block['M1'])
    (out/'summary.json').write_text(json.dumps(summary, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    return summary


def evaluate(date, workers):
    grid, directory, audit, coarse, cube, folds, outer, supported = load_design(date)
    if not outer:
        print(f'{date} has zero supported folds and no score.')
        return
    rasters = directory/'rasters'
    def checked(name, size, **kwargs):
        path = rasters/name
        if sha(path) != audit['raster_sha256'][name]:
            raise ValueError(f'Input hash mismatch for {name}')
        return read_pilot_grid(path, grid, size, **kwargs)
    fine = checked('predictors_90m.tif', 90, predictors=True)
    with threadpool_limits(limits=1):
        fields, slopes = baselines(coarse, cube, fine, folds, outer, supported)
        # The committed CSV can also reproduce outer fits on a fresh checkout.
        run = directory/'scores/tuning_run.json'
        if not run.exists() or json.loads(run.read_text())['run'] != run_key(directory):
            tune(date, workers)
        scores, record = load_scores(directory, outer)
        fields['M1'], leaves = forest_image(directory, audit, coarse, cube, fine, folds, outer, scores, record)
    truth = checked('reference_90m_K.tif', 90)
    cover = ROOT/'pilot/rasters/worldcover_90m.tif'
    if sha(cover) != audit['support']['worldcover_sha256']:
        raise ValueError('Land-cover overlay differs from the audit')
    labels = classify(read_pilot_grid(cover, grid, 90, band_names=FRACTIONS))
    summary = summarize(directory, coarse, truth, fields, labels, folds, outer, supported, slopes, leaves, audit)
    save_arrays(rasters/'held_out_predictions.npz', **fields, west=grid['west'], north=grid['north'],
                crs=grid['crs'], cell_m=90, landsat_date=date)
    print(json.dumps(summary['equal_block_rmse_K'], indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--date', required=True)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    evaluate(args.date, args.workers)

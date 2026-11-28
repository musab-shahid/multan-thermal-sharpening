"""Recalculate held-out errors from saved predictions and frozen masks."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
import tifffile

ROOT = Path(__file__).resolve().parents[1]
METHODS = ('B0', 'B1', 'M1')
GROUPS = ('built_up', 'vegetation', 'bare_sparse', 'water', 'other', 'mixed', 'unmapped')
METRICS = ('rmse_K', 'mae_K', 'bias_K', 'r2')


def read_rows(path):
    with path.open(newline='', encoding='utf-8') as handle:
        return list(csv.DictReader(handle))


def errors(predicted, target):
    difference = predicted - target
    variance_sum = np.sum((target - target.mean())**2)
    return {
        'rmse_K': np.sqrt(np.mean(difference**2)),
        'mae_K': abs(difference).mean(),
        'bias_K': difference.mean(),
        'r2': 1 - np.sum(difference**2)/variance_sum if variance_sum else None,
    }


def check_values(record, expected):
    for key, value in expected.items():
        if value is None:
            assert record[key] in ('', None)
        else:
            np.testing.assert_allclose(float(record[key]), value, rtol=1e-11, atol=1e-10)


def verify(date):
    directory = ROOT / 'evaluation' / date
    scores = directory / 'scores'
    rasters = directory / 'rasters'
    summary = json.loads((scores / 'summary.json').read_text())
    audit = json.loads((directory / 'audit.json').read_text())
    with np.load(directory / 'support_masks.npz') as data:
        parents = data['supported']
    mask = np.kron(parents, np.ones((3, 3), dtype=bool))
    truth = tifffile.imread(rasters / 'reference_90m_K.tif').astype(float)
    coarse = tifffile.imread(rasters / 'coarse_270m_K.tif').astype(float)
    assert summary['landsat_date'] == date and summary['children'] == mask.sum()
    assert (truth[mask] != -9999).all() and np.isfinite(truth[mask]).all()
    with np.load(rasters / 'held_out_predictions.npz') as data:
        assert str(data['landsat_date']) == date
        predictions = {method: data[method] for method in METHODS}
    for method, field in predictions.items():
        np.testing.assert_array_equal(np.isfinite(field), mask)
        if method in ('B1', 'M1'):
            means = field.reshape(coarse.shape[0], 3, coarse.shape[1], 3).mean(axis=(1, 3))
            np.testing.assert_allclose(means[parents], coarse[parents], rtol=0, atol=1e-10)

    fractions = tifffile.imread(ROOT / 'pilot/rasters/worldcover_90m.tif')
    labels = np.full(mask.shape, GROUPS.index('mixed'))
    for i, fraction in enumerate(fractions[:-1]):
        labels[fraction >= .75 - 1e-6] = i
    labels[fractions[-1] > 1e-6] = GROUPS.index('unmapped')
    side = 3 * audit['geometry']['block_parents']
    rmses = {method: {} for method in METHODS}
    rows, cols = np.nonzero(mask)
    blocks_expected = set(zip(rows // side, cols // side))
    for name in ('block_metrics', 'block_classes', 'class_metrics'):
        expected_groups = ('all',) if name == 'block_metrics' else (*GROUPS, 'all')
        expected_blocks = (None,) if name == 'class_metrics' else blocks_expected
        remaining = {(b, m, g) for b in expected_blocks for m in METHODS for g in expected_groups}
        for row in read_rows(scores / f'{name}.csv'):
            window = np.s_[:, :]
            block = None
            if 'block_row' in row:
                block = int(row['block_row']), int(row['block_col'])
                r, c = block
                window = np.s_[r*side:(r+1)*side, c*side:(c+1)*side]
            group = row.get('group', 'all')
            method = row['method']
            remaining.remove((block, method, group))
            selected = mask[window]
            if group != 'all':
                selected = selected & (labels[window] == GROUPS.index(group))
            assert selected.sum() == int(row['children'])
            if not selected.any():
                assert all(row[key] == '' for key in METRICS)
                continue
            target = truth[window][selected]
            calculated = errors(predictions[method][window][selected], target)
            check_values(row, calculated)
            if name == 'block_metrics':
                rmses[method][block] = calculated['rmse_K']
            if name == 'class_metrics' and group == 'all':
                check_values(summary['pooled'][method], calculated)
        assert not remaining, f'Missing rows in {name}'
    remaining = blocks_expected.copy()
    for row in read_rows(scores / 'paired_blocks.csv'):
        block = int(row['block_row']), int(row['block_col'])
        remaining.remove(block)
        for comparator, key in [('B0', 'bicubic_minus_forest_K'), ('B1', 'tsharp_minus_forest_K')]:
            difference = rmses[comparator][block] - rmses['M1'][block]
            np.testing.assert_allclose(float(row[key]), difference, rtol=0, atol=1e-12)
    assert not remaining, 'Missing paired block comparisons'
    for method, blocks in rmses.items():
        assert len(blocks) == summary['supported_blocks']
        np.testing.assert_allclose(np.mean(list(blocks.values())), summary['equal_block_rmse_K'][method],
                                   rtol=0, atol=1e-12)
    print(f"{date}: verified {summary['supported_blocks']} blocks and {summary['children']:,} cells.")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--date', required=True)
    verify(parser.parse_args().date)

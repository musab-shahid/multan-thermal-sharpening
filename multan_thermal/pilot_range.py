"""Estimate design-only spatial range and audit buffered folds for the April pilot."""

import csv
import hashlib
import json
from pathlib import Path
from xml.etree import ElementTree

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import tifffile

from .baselines import fit_tsharp, vegetation_term
from .predictors import FEATURES
from .spatial import iter_block_folds
from .variogram import empirical_variogram, sustained_crossing

ROOT = Path(__file__).resolve().parents[1]
PILOT = ROOT / 'pilot'
CELL_M, BIN_M, BINS = 270, 540, 46


def read_pilot_grid(path, grid, size, *, predictors=False, band_names=()):
    """Read a single raster or verify an ordered stack on the pilot lattice."""
    shape = (grid['height_30m']*30//size, grid['width_30m']*30//size)
    with tifffile.TiffFile(path) as tif:
        page = tif.pages[0]
        np.testing.assert_array_equal(page.tags[33550].value, [size, size, 0])
        np.testing.assert_array_equal(page.tags[33922].value, [0, 0, 0, grid['west'], grid['north'], 0])
        if (int(tif.geotiff_metadata['ProjectedCSTypeGeoKey']) != int(grid['crs'].split(':')[1])
                or int(tif.geotiff_metadata['GTRasterTypeGeoKey']) != 1):
            raise ValueError(f'Wrong CRS or pixel convention in {path.name}')
        expected_names = FEATURES if predictors else band_names
        if expected_names:
            names = tuple(e.text for e in ElementTree.fromstring(page.tags[42112].value))
            if names != tuple(expected_names):
                raise ValueError(f'Unexpected band names or order in {path.name}')
            shape = (len(expected_names), *shape)
        raw = tif.asarray().astype(float)
        if raw.shape != shape:
            raise ValueError(f'Wrong dimensions in {path.name}')
        return np.where(raw == float(page.tags[42113].value), np.nan, raw)


def load_parent_stack(grid):
    with (ROOT / 'design/analysis_dates.csv').open(newline='') as handle:
        design_dates = [r['landsat_date'] for r in csv.DictReader(handle) if r['analysis_role'] == 'design']
    if design_dates != [grid['date']]:
        raise ValueError('Raster date differs from the design-only allocation')
    directory = PILOT / 'rasters'
    inputs = [directory / n for n in ('coarse_270m_K.tif', 'predictors_270m.tif')]
    temperature = read_pilot_grid(inputs[0], grid, CELL_M)
    features = read_pilot_grid(inputs[1], grid, CELL_M, predictors=True)
    ndvi = features[FEATURES.index('NDVI')]
    eligible = np.isfinite(temperature) & np.isfinite(features).all(axis=0) & (np.abs(ndvi) <= 1)
    hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    return temperature, features, eligible, hashes


def load_parents(grid):
    temperature, features, eligible, hashes = load_parent_stack(grid)
    return temperature, features[FEATURES.index('NDVI')], eligible, hashes


def fold_counts(eligible, side, buffer_m):
    folds = iter_block_folds(eligible, block_parents=side, buffer_m=buffer_m, parent_size_m=CELL_M)
    by_block = {f'{f.block_id[0]},{f.block_id[1]}': [int(f.train.sum()), int(f.test.sum()), int(f.buffer.sum())]
                for f in folds}
    counts = np.asarray(list(by_block.values()))
    np.testing.assert_array_equal(counts.sum(axis=1), np.full(len(counts), eligible.sum()))
    if counts[:, 1].sum() != eligible.sum():
        raise ValueError('Folds did not test each eligible parent once')
    def distribution(column):
        return {'min': int(column.min()), 'median': float(np.median(column)), 'max': int(column.max())}
    return {'block_parents': int(side), 'block_width_m': int(side*CELL_M), 'buffer_m': int(buffer_m),
            'occupied_blocks': len(counts), 'folds_without_training': int((counts[:, 0] == 0).sum()),
            'test_parents_without_training': int(counts[counts[:, 0] == 0, 1].sum()),
            'training_parents': distribution(counts[:, 0]), 'test_parents': distribution(counts[:, 1]),
            'buffer_parents': distribution(counts[:, 2]), 'folds_with_under_10_test_parents': int((counts[:, 1]<10).sum()),
            'train_test_buffer_counts_by_block': by_block}


def save_curves(curves, sill, ranges):
    with (PILOT / 'variogram.csv').open('w', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle, lineterminator='\n')
        writer.writerow(['direction', 'lower_exclusive_m', 'upper_inclusive_m', 'pairs', 'semivariance_K2'])
        for name, (upper, count, gamma) in curves.items():
            for edge, n, value in zip(upper, count, gamma):
                writer.writerow([name, edge-BIN_M, edge, n, value if n else ''])
    fig, (overall, sectors) = plt.subplots(2, 1, figsize=(8, 6.4), sharex=True, sharey=True,
                                          constrained_layout=True)
    for name, (upper, _, gamma) in curves.items():
        ax = overall if name == 'all' else sectors
        ax.plot((upper-BIN_M/2)/1000, gamma, linewidth=2 if name == 'all' else 1.6,
                label='All directions' if name == 'all' else name)
    for ax in (overall, sectors):
        ax.axhline(.95*sill, color='#555555', linestyle='--', linewidth=1, label='95% of residual variance')
        ax.set_ylabel('Semivariance (K²)')
        ax.grid(axis='y', alpha=.18)
        ax.spines[['top', 'right']].set_visible(False)
    if ranges['all'] is not None:
        h = ranges['all']/1000
        overall.axvline(h, ls=':', color='#953c23', label=f'Range crossing ({h:g} km)')
    overall.legend(loc='best', fontsize=8)
    sectors.legend(loc='best', fontsize=8, ncol=2)
    sectors.set_xlabel('Parent-centre separation (km)')
    fig.suptitle('Multan  |  Coarse TsHARP residuals, 29 April 2024', fontsize=14)
    fig.savefig(PILOT / 'variogram.png', dpi=160)
    plt.close(fig)


def main():
    grid = json.loads((PILOT / 'grid.json').read_text())
    temperature, ndvi, eligible, hashes = load_parents(grid)
    model = fit_tsharp(temperature, ndvi, eligible)
    residual = np.where(eligible, temperature - (model.intercept + model.slope*vegetation_term(ndvi)), np.nan)
    sill = float(residual[eligible].var(ddof=1))
    curves = empirical_variogram(residual, CELL_M, BIN_M, BINS)
    ranges = {name: sustained_crossing(curve, sill) for name, curve in curves.items()}
    base_buffer = ranges['all'] or BIN_M*BINS
    side = int(np.ceil(base_buffer/CELL_M))
    scenarios = {'primary' if ranges['all'] else 'limit_only': fold_counts(eligible, side, base_buffer),
                 'double_width': fold_counts(eligible, 2*side, base_buffer)}
    longest = max((r for r in ranges.values() if r is not None), default=0)
    if longest > base_buffer:
        scenarios['longest_resolved_buffer'] = fold_counts(eligible, side, longest)
    # Added after the primary design produced an unsupported pilot fold.
    exploratory = {label: fold_counts(eligible, (side+divisor-1)//divisor, base_buffer)
                   for label, divisor in (('half_width', 2), ('quarter_width', 4))}
    report = {'date': grid['date'], 'input_sha256': hashes, 'eligible_parents': int(eligible.sum()),
              'intercept_K': model.intercept, 'slope_K': model.slope, 'residual_variance_K2': sill,
              'threshold_K2': .95*sill, 'range_m': ranges, 'maximum_lag_m': BINS*BIN_M,
              'pairs_within_maximum_lag': int(curves['all'][1].sum()), 'fold_support': scenarios,
              'exploratory_smaller_blocks_full_buffer': exploratory}
    save_curves(curves, sill, ranges)
    output = json.dumps(report, indent=2, allow_nan=False) + '\n'
    (PILOT / 'range_checks.json').write_text(output, encoding='utf-8')
    print(output)


if __name__ == '__main__':
    main()

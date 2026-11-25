"""Run the prespecified single design-block comparison on the 29 April pilot."""

import csv
import hashlib
import json

import numpy as np
import sklearn

from .baselines import bicubic, fit_tsharp
from .forest import GEOMETRY, fit_forest_fold
from .pilot_range import PILOT, load_parent_stack, read_pilot_grid, plt
from .predictors import FEATURES
from .scoring import score_block

BLOCK = (4, 3)
OUT = PILOT / 'block_comparison'


def plot_comparison(fields, summary):
    fine = list(fields.values())
    details = []
    for field in fine:
        h, w = field.shape
        grouped = field.reshape(h//3, 3, w//3, 3)
        details.append((grouped - grouped.mean(axis=(1, 3), keepdims=True)).reshape(h, w))
    lo, hi = np.nanpercentile(fine, [2, 98])
    span = np.nanpercentile(np.abs(details), 98)
    fig, axes = plt.subplots(2, 4, figsize=(11, 6), constrained_layout=True)
    extent = (0, fine[0].shape[1]*.09, 0, fine[0].shape[0]*.09)
    names = ('Landsat reference', 'B0 · Bicubic', 'B1 · TsHARP', 'M1 · Random forest')
    for j, (method, title) in enumerate(zip(fields, names)):
        top, bottom = axes[:, j]
        image = top.imshow(fine[j], cmap='inferno', vmin=lo, vmax=hi, extent=extent, interpolation='nearest')
        anomaly = bottom.imshow(details[j], cmap='RdBu_r', vmin=-span, vmax=span, extent=extent, interpolation='nearest')
        top.set_title(title, fontsize=12)
        bottom.set_title(f"Within-parent SD  {summary[method]['within_parent_sd_K']:.2f} K", fontsize=10)
        for ax in (top, bottom):
            ax.set_xticks([0, 2, 4])
            ax.set_yticks([0, 2, 4])
            if j:
                ax.tick_params(labelleft=False)
        top.tick_params(labelbottom=False)
    axes[0, 0].set_ylabel('North (km)')
    axes[1, 0].set_ylabel('North (km)')
    fig.supxlabel('East from the block’s western edge (km)', fontsize=10)
    fig.colorbar(image, ax=axes[0].tolist(), shrink=.8, extend='both', label='Temperature (K)')
    fig.colorbar(anomaly, ax=axes[1].tolist(), shrink=.8, extend='both', label='Offset from parent mean (K)')
    fig.suptitle('Multan  ·  29 April 2024  ·  Design block (4, 3) at 90 m', fontsize=15)
    fig.savefig(OUT/'comparison.png', dpi=160)
    plt.close(fig)


def main():
    grid = json.loads((PILOT/'grid.json').read_text())
    cfg = json.loads(GEOMETRY.read_text())
    side = cfg['block_parents']
    geom = cfg['analysis_grid']
    if (grid['date'], grid['crs'], grid['west'], grid['north']) != (
            '2024-04-29', geom['crs'], geom['upper_left_edge_easting_m'], geom['upper_left_edge_northing_m']):
        raise ValueError('Pilot identity or grid origin differs from the registered design')
    with (PILOT/'spatial_support/outer_folds.csv').open(newline='') as handle:
        audited, = [row for row in csv.DictReader(handle) if int(row['block_parents']) == side and
                    (int(row['outer_row']), int(row['outer_col'])) == BLOCK and row['supported'] == 'True']
    coarse, parent_features, eligible, hashes = load_parent_stack(grid)
    if hashes != json.loads((PILOT/'range_checks.json').read_text())['input_sha256']:
        raise ValueError('Coarse rasters differ from the audited pilot')
    print('Fitting M1 on the design block with the frozen buffer and leaf sizes.', flush=True)
    forest = fit_forest_fold(coarse, parent_features, eligible, BLOCK)
    test, train = forest.fold.test, forest.fold.train
    expected_inner = int(audited['qualifying_inner_blocks'])
    if (int(test.sum()) != int(audited['test_parents']) or int(train.sum()) != int(audited['train_parents'])
            or any(len(scores) != expected_inner for scores in forest.inner_rmse_K.values())):
        raise ValueError('Fold counts differ from the frozen audit')
    ndvi = FEATURES.index('NDVI')
    tsharp = fit_tsharp(coarse, parent_features[ndvi], train)
    directory = PILOT/'rasters'
    fine_path = directory/'predictors_90m.tif'
    fine = read_pilot_grid(fine_path, grid, 90, predictors=True)
    predictions = {'B0': bicubic(coarse, test), 'B1': tsharp.predict(coarse, fine[ndvi], test),
                   'M1': forest.predict(coarse, fine)}

    # Temperature values at 90 m enter only after every prediction has been made.
    reference_path = directory/'reference_90m_K.tif'
    reference = read_pilot_grid(reference_path, grid, 90)
    summary = score_block(coarse, reference, predictions, test)
    for method, tolerance in [('Reference', 3.1e-5), ('B1', 1e-10), ('M1', 1e-10)]:
        if summary[method]['parent_max_abs_K'] > tolerance:
            raise ValueError(f'{method} exceeds its parent-mean tolerance of {tolerance} K')
    for path in (fine_path, reference_path):
        hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    cols = np.s_[3*side*BLOCK[1]:3*side*(BLOCK[1]+1)]
    rows = np.s_[3*side*BLOCK[0]:3*side*(BLOCK[0]+1)]
    fields = {'Reference': np.where(forest.fold.test_children, reference, np.nan)[rows, cols]}
    fields.update({name: image[rows, cols] for name, image in predictions.items()})
    west = grid['west'] + cfg['block_width_m']*BLOCK[1]
    north = grid['north'] - cfg['block_width_m']*BLOCK[0]
    report = dict(date=grid['date'], block_id=BLOCK, crs=grid['crs'], upper_left_edge_m=[west, north],
                  train_parents=int(train.sum()), buffer_parents=int(forest.fold.buffer.sum()),
                  test_parents=int(test.sum()), test_children=int(forest.fold.test_children.sum()),
                  mask_match_all_methods=True, input_sha256=hashes, sklearn_version=sklearn.__version__,
                  tsharp_intercept_K=tsharp.intercept, tsharp_slope_K=tsharp.slope,
                  selected_leaf_size=forest.estimator.min_samples_leaf,
                  inner_blocks=expected_inner, inner_rmse_K={
                      leaf: {f'{r},{c}': val for (r, c), val in scores.items()}
                      for leaf, scores in forest.inner_rmse_K.items()}, metrics=summary)
    # A small aligned crop makes the exact predictions available for offline audit.
    np.savez_compressed(OUT/'cells.npz', **fields, coarse_K=coarse[rows.start//3:rows.stop//3,
                                                                   cols.start//3:cols.stop//3],
                        mask=forest.fold.test_children[rows, cols], west=west, north=north,
                        crs=grid['crs'], cell_m=90)
    plot_comparison(fields, summary)
    (OUT/'results.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()

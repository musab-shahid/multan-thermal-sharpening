"""Score direct 810→270 m and 810→90 m sharpening on the selected design block."""

import csv
import hashlib
import json

import numpy as np

from .baselines import bicubic, fit_tsharp, vegetation_term
from .pilot_range import PILOT, ROOT, plt, read_pilot_grid
from .pilot_scale import OPTICAL, RASTERS
from .predictors import FEATURES
from .scoring import score_block
from .support import SupportRule, iter_checked_folds
from .worldcover import FRACTIONS, block_scores, classify

OUT = PILOT/'scale_transfer'
TARGETS = (270, 90)
ERROR_METRICS = ('rmse_K', 'mae_K', 'bias_K', 'r2')


def rescore_previous(path, coarse, test, reference, grid, west, north):
    """Restrict the prior 270→90 m predictions to exactly the current test children."""
    mask = test.repeat(9, axis=0).repeat(9, axis=1)
    with np.load(path, allow_pickle=False) as prior:
        if ((prior['west'].item(), prior['north'].item(), prior['crs'].item(), prior['cell_m'].item())
                != (west, north, grid['crs'], 90) or prior['mask'].shape != mask.shape):
            raise ValueError('Previous comparison covers a different grid')
        if (mask & ~prior['mask']).any():
            raise ValueError('Previous comparison does not cover all current test children')
        np.testing.assert_array_equal(prior['Reference'][mask], reference[mask])
        predictions = {method: np.where(mask, prior[method], np.nan) for method in ('B0', 'B1')}
    scores = score_block(coarse, reference, predictions, test, factor=9)
    return {m: {k: scores[m][k] for k in ('scored_children', *ERROR_METRICS)} for m in predictions}


def plot_errors(fields, targets):
    fig, axes = plt.subplots(2, 3, figsize=(9.3, 6.3), constrained_layout=True)
    references = [fields[f'Reference_{size}m'] for size in TARGETS]
    lo, hi = np.nanpercentile(np.concatenate([v.ravel() for v in references]), [2, 98])
    errors = {(size, method): fields[f'{method}_{size}m'] - ref
              for size, ref in zip(TARGETS, references) for method in ('B0', 'B1')}
    span = np.nanpercentile(np.abs(np.concatenate([v.ravel() for v in errors.values()])), 98)
    extent = (0, references[0].shape[1]*.270, 0, references[0].shape[0]*.270)
    for row, (size, ref) in enumerate(zip(TARGETS, references)):
        ax = axes[row, 0]
        obs = ax.imshow(ref, extent=extent, interpolation='nearest', cmap='inferno', vmin=lo, vmax=hi)
        ax.set_title(f'{size} m Landsat reference')
        ax.set_ylabel('North from block edge (km)')
        for col, (method, name) in enumerate([('B0', 'Bicubic'), ('B1', 'TsHARP')], start=1):
            ax = axes[row, col]
            err = ax.imshow(errors[size, method], extent=extent, interpolation='nearest',
                            cmap='RdBu_r', vmin=-span, vmax=span)
            ax.set_title(f"{name}  ·  RMSE {targets[str(size)][method]['rmse_K']:.2f} K")
    for ax in axes.flat:
        ax.set_xticks([0, 2, 4])
        ax.set_yticks([0, 2, 4])
        ax.label_outer()
    fig.supxlabel('East from block edge (km)', fontsize=10)
    fig.colorbar(obs, ax=axes[:, 0], location='bottom', shrink=.85, extend='both', label='Temperature (K)')
    fig.colorbar(err, ax=axes[:, 1:], location='bottom', shrink=.7, extend='both',
                 label='Prediction minus reference (K)')
    fig.suptitle('Sharpening from 810 m in Multan  ·  29 April 2024')
    fig.savefig(OUT/'errors.png', dpi=155)
    plt.close(fig)


def main():
    grid = json.loads((PILOT/'grid.json').read_text())
    cfg = json.loads((ROOT/'design/spatial_geometry.json').read_text())
    previous = json.loads((PILOT/'block_comparison/results.json').read_text())
    scale = json.loads((PILOT/'scale_check/checks.json').read_text())
    block = tuple(previous['block_id'])
    if (grid['date'] != cfg['design_date'] or grid['date'] != previous['date']
            or grid['date'] != scale['date'] or block != (4, 3)):
        raise ValueError('Date or block differs from the registered pilot')
    hashes = {}

    def read(name, size, **kwargs):
        path = RASTERS/name
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if name in scale['input_sha256'] and digest != scale['input_sha256'][name]:
            raise ValueError(f'{name} has changed since the scale diagnostic')
        hashes[name] = digest
        return read_pilot_grid(path, grid, size, **kwargs)

    coarse = read('matched_810m_K.tif', 810)
    ndvi = read('tsharp_optical_810m.tif', 810, band_names=OPTICAL)[OPTICAL.index('NDVI')]
    eligible = np.isfinite(coarse)
    np.testing.assert_array_equal(np.isfinite(vegetation_term(ndvi)), eligible)
    if int(eligible.sum()) != scale['complete_810m']:
        raise ValueError('Unexpected 810 m coverage')
    side, remainder = divmod(cfg['block_width_m'], 810)
    if remainder:
        raise ValueError('The registered block must contain whole 810 m parents')
    folds = iter_checked_folds(eligible, side, cfg['buffer_m'], 810, SupportRule(**cfg['support_rule']))
    fold, counts, reasons = next(entry for entry in folds if entry[0].block_id == block)
    if reasons:
        raise ValueError(f'Insufficient support for the selected block: {reasons}')
    model = fit_tsharp(coarse, ndvi, fold.train)
    top, left = (side*k for k in block)
    west, north = grid['west']+810*left, grid['north']-810*top

    def crop(field, factor):
        return field[factor*top:factor*(top+side), factor*left:factor*(left+side)]

    test = crop(fold.test, 1)
    fields = {'coarse_810m_K': crop(coarse, 1), 'test_810m': test}
    for size in TARGETS:
        factor = 810//size
        target_ndvi = read(f'predictors_{size}m.tif', size, predictors=True)[FEATURES.index('NDVI')]
        preds = {'B0': bicubic(coarse, fold.test, factor=factor),
                 'B1': model.predict(coarse, target_ndvi, fold.test, factor=factor)}
        expected = fold.test.repeat(factor, axis=0).repeat(factor, axis=1)
        for method, pred in preds.items():
            np.testing.assert_array_equal(np.isfinite(pred), expected)
            fields[f'{method}_{size}m'] = crop(pred, factor)

    # Finer temperatures first enter here, after both direct forecasts at both scales.
    targets, classes = {}, []
    for size in TARGETS:
        factor = 810//size
        mask = test.repeat(factor, axis=0).repeat(factor, axis=1)
        name = 'coarse_270m_K.tif' if size == 270 else 'reference_90m_K.tif'
        ref = np.where(mask, crop(read(name, size), factor), np.nan)
        fields[f'Reference_{size}m'] = ref
        predictions = {method: fields[f'{method}_{size}m'] for method in ('B0', 'B1')}
        scores = score_block(fields['coarse_810m_K'], ref, predictions, test, factor=factor)
        if scores['Reference']['parent_max_abs_K'] > 5e-5 or scores['B1']['parent_max_abs_K'] > 1e-10:
            raise ValueError(f'Re-aggregation to 810 m failed for the {size} m target')
        targets[str(size)] = scores
        labels = crop(classify(read(f'worldcover_{size}m.tif', size, band_names=FRACTIONS)), factor)
        for row in block_scores(labels, ref, predictions, mask, factor=factor):
            if row['group'] == 'all':
                for metric in ERROR_METRICS:
                    np.testing.assert_allclose(row[metric], scores[row['method']][metric], rtol=0, atol=1e-12)
            classes.append(dict(target_m=size, **row))

    archive = PILOT/'block_comparison/cells.npz'
    earlier = rescore_previous(archive, fields['coarse_810m_K'], test, fields['Reference_90m'],
                               grid, west, north)
    report = dict(date=grid['date'], design_commit='a6bb1db', block=block, crs=grid['crs'],
                  upper_left_edge_m=[west, north], block_width_m=cfg['block_width_m'],
                  buffer_m=cfg['buffer_m'], buffer_parents=int(fold.buffer.sum()), **counts,
                  tsharp_intercept_K=model.intercept, tsharp_slope_K=model.slope, targets=targets,
                  previous_270_to_90_on_common_children=earlier, input_sha256=hashes,
                  previous_archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest())
    OUT.mkdir(exist_ok=True)
    (OUT/'results.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    with (OUT/'class_scores.csv').open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=classes[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(classes)
    np.savez_compressed(OUT/'cells.npz', **fields, west=west, north=north, crs=grid['crs'])
    plot_errors(fields, targets)
    print(json.dumps(targets, indent=2))


if __name__ == '__main__':
    main()

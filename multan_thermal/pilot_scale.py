"""Compare TsHARP fits on matched 270 m and 810 m footprints for the design date."""

import csv
import hashlib
import json

import numpy as np

from .aggregation import complete_mean
from .baselines import fit_tsharp, vegetation_term
from .build_predictors import thermal_template, write_stack
from .pilot import save_and_check
from .pilot_range import PILOT, ROOT, load_parent_stack, plt, read_pilot_grid
from .predictors import FEATURES, ratio
from .worldcover import FRACTIONS, LABELS, classify, parent_fractions

OPTICAL = ('red', 'nir', 'NDVI')
RASTERS = PILOT / 'rasters'
OUT = PILOT / 'scale_check'


def build_810(temperature, red, nir, eligible):
    if eligible.dtype != bool or any(field.shape != eligible.shape for field in (temperature, red, nir)):
        raise ValueError('Expected a boolean eligibility mask aligned with all three rasters')
    coarse = []
    for field in (temperature, red, nir):
        if not np.isfinite(field[eligible]).all():
            raise ValueError('Missing value inside the declared eligible area')
        coarse.append(complete_mean(np.where(eligible, field, np.nan))[0])
    temp, red, nir = coarse
    ndvi = ratio(nir-red, nir+red)
    if not np.isfinite(vegetation_term(ndvi[np.isfinite(temp)])).all():
        raise ValueError('Undefined 810 m regressor on a complete footprint')
    return temp, np.stack([red, nir, ndvi])


def compare_group(parent, agreement, block_side, fine_t, fine_ndvi, coarse_t, coarse_ndvi):
    child = parent.repeat(3, axis=0).repeat(3, axis=1)
    r, c = np.where(parent)
    blocks = np.unique(np.column_stack((r//block_side, c//block_side)), axis=0)
    n = len(r)
    row = dict(footprints_810m=n, children_270m=9*n, blocks=len(blocks),
               child_label_agreement=float(agreement[parent].sum()/(9*n)) if n else None,
               status='estimated', intercept_270m_K=None, slope_270m_K=None,
               intercept_810m_K=None, slope_810m_K=None, common_low_NDVI=None,
               common_high_NDVI=None, contrast_270m_K=None, contrast_810m_K=None,
               contrast_difference_K=None)
    if n < 10 or len(blocks) < 3:
        row['status'] = 'insufficient_support' if n else 'empty'
        return row
    samples = (fine_ndvi[child], coarse_ndvi[parent])
    if any(np.ptp(vegetation_term(sample)) == 0 for sample in samples):
        row['status'] = 'constant_regressor'
        return row
    fits = [fit_tsharp(fine_t, fine_ndvi, child), fit_tsharp(coarse_t, coarse_ndvi, parent)]
    for scale, fit in zip((270, 810), fits):
        row[f'intercept_{scale}m_K'] = fit.intercept
        row[f'slope_{scale}m_K'] = fit.slope
    intervals = np.array([np.quantile(sample, [.1, .9]) for sample in samples])
    lo, hi = intervals[:, 0].max(), intervals[:, 1].min()
    if lo >= hi:
        row['status'] = 'no_central_overlap'
        return row
    delta_x = vegetation_term(lo) - vegetation_term(hi)
    row.update(common_low_NDVI=lo, common_high_NDVI=hi,
               contrast_270m_K=fits[0].slope*delta_x, contrast_810m_K=fits[1].slope*delta_x,
               contrast_difference_K=(fits[1].slope - fits[0].slope)*delta_x)
    return row


def compare_scales(fine_t, fine_ndvi, fine_labels, coarse_t, coarse_ndvi, coarse_labels, block_side):
    child_shape = tuple(3*n for n in coarse_t.shape)
    if (coarse_t.ndim != 2 or coarse_ndvi.shape != coarse_t.shape or coarse_labels.shape != coarse_t.shape
            or any(field.shape != child_shape for field in (fine_t, fine_ndvi, fine_labels))):
        raise ValueError('Expected temperature, NDVI and label rasters on two nested grids')
    good = np.isfinite(coarse_t)
    lifted = coarse_labels.repeat(3, axis=0).repeat(3, axis=1)
    children = good.repeat(3, axis=0).repeat(3, axis=1)
    if (not np.isfinite(fine_t[children]).all()
            or not np.isfinite(vegetation_term(fine_ndvi[children])).all()
            or not np.isfinite(vegetation_term(coarse_ndvi[good])).all()):
        raise ValueError('The two fitted samples must cover the same complete footprints')
    h, w = good.shape
    agreement = (fine_labels == lifted).reshape(h, 3, w, 3).sum(axis=(1, 3))
    rows = []
    for cohort, mask in [('all_footprints', good), ('all_children_agree', good & (agreement == 9))]:
        for label in ('all', *LABELS):
            parent = mask if label == 'all' else mask & (coarse_labels == LABELS.index(label))
            summary = compare_group(parent, agreement, block_side, fine_t, fine_ndvi, coarse_t, coarse_ndvi)
            rows.append(dict(cohort=cohort, group=label, **summary))
    return rows


def direct_check(grid, temp, optical, fractions):
    """Independently sum the 81 fine cells at different offsets for each 810 m cell."""
    fine_t = read_pilot_grid(RASTERS/'reference_90m_K.tif', grid, 90)
    features = read_pilot_grid(RASTERS/'predictors_90m.tif', grid, 90, predictors=True)
    cover = read_pilot_grid(RASTERS/'worldcover_90m.tif', grid, 90, band_names=FRACTIONS)
    valid = np.isfinite(fine_t) & np.isfinite(features).all(axis=0)

    def mean81(field):
        total = np.zeros(temp.shape)
        for r in range(9):
            for c in range(9):
                total += field[r::9, c::9]
        return total/81

    full = mean81(valid) == 1
    np.testing.assert_array_equal(np.isfinite(temp), full)
    red, nir = [mean81(features[FEATURES.index(band)]) for band in ('red', 'nir')]
    checks = {}
    for name, stored, direct, mask, tolerance in (
            ('temperature_K', temp, mean81(fine_t), full, 5e-5),
            ('red', optical[0], red, full, 1e-6), ('nir', optical[1], nir, full, 1e-6),
            ('NDVI', optical[2], ratio(nir-red, nir+red), full, 1e-6)):
        np.testing.assert_array_equal(np.isfinite(stored), mask)
        diff = np.abs(stored[mask] - direct[mask])
        np.testing.assert_allclose(diff, 0, rtol=0, atol=tolerance)
        checks[name] = float(diff.max())
    direct_cover = np.stack([mean81(band) for band in cover])
    np.testing.assert_allclose(fractions, direct_cover, rtol=0, atol=1e-6)
    np.testing.assert_array_equal(classify(fractions), classify(direct_cover))
    checks['cover_fraction'] = float(np.abs(fractions - direct_cover).max())
    return checks


def plot_fits(rows, temperature, ndvi, labels):
    selected = [r for r in rows if r['cohort'] == 'all_footprints' and r['status'] == 'estimated']
    if not selected:
        raise ValueError('No group has a fitted curve over a common NDVI interval')
    nrows = (len(selected)+1)//2
    fig, axes = plt.subplots(nrows, 2, figsize=(9, 2.65*nrows+0.8), squeeze=False,
                             constrained_layout=True)
    for ax, row in zip(axes.flat, selected):
        group = row['group']
        lo, hi = row['common_low_NDVI'], row['common_high_NDVI']
        mask = np.isfinite(temperature) & (ndvi >= lo) & (ndvi <= hi)
        if group != 'all':
            mask &= labels == LABELS.index(group)
        ax.scatter(ndvi[mask], temperature[mask], color='#595b64', s=7, alpha=.18, linewidth=0)
        x = np.linspace(lo, hi)
        for size, color, style in [(270, '#12676b', '-'), (810, '#b84224', '--')]:
            y = row[f'intercept_{size}m_K'] + row[f'slope_{size}m_K']*vegetation_term(x)
            ax.plot(x, y, color=color, linestyle=style, linewidth=2, label=f'{size} m fit')
        title = {'all': 'All footprints', 'built_up': 'Built-up',
                 'bare_sparse': 'Bare / sparse'}.get(group, group.capitalize())
        ax.set_title(f"{title}   ·   {row['footprints_810m']:,} footprints", loc='left', fontsize=11)
        ax.set_xlabel('NDVI')
        ax.set_ylabel('Surface temperature (K)')
        ax.spines[['top', 'right']].set_visible(False)
        ax.legend(fontsize=8, frameon=False)
    for ax in list(axes.flat)[len(selected):]:
        ax.set_visible(False)
    fig.suptitle('Vegetation and surface temperature in Multan, 29 April 2024\n'
                 'Dots show 810 m observations within each group’s shared NDVI interval', fontsize=13)
    fig.savefig(OUT/'relationships.png', dpi=155)
    plt.close(fig)


def main():
    grid = json.loads((PILOT/'grid.json').read_text())
    geometry = json.loads((ROOT/'design/spatial_geometry.json').read_text())
    side, remainder = divmod(geometry['block_width_m'], 810)
    if remainder or side < 1:
        raise ValueError('Spatial blocks must align with the 810 m grid')
    fine_t, features, eligible, hashes = load_parent_stack(grid)
    red, nir, fine_ndvi = [features[FEATURES.index(name)] for name in OPTICAL]
    fine_cover = read_pilot_grid(RASTERS/'worldcover_270m.tif', grid, 270, band_names=FRACTIONS)
    temp, optical = build_810(fine_t, red, nir, eligible)
    fractions = parent_fractions(fine_cover)
    thermal_path = RASTERS/'matched_810m_K.tif'
    save_and_check(thermal_path, temp, grid, 810, True)
    _, geo = thermal_template(thermal_path, grid, 810)
    optical_path, cover_path = RASTERS/'tsharp_optical_810m.tif', RASTERS/'worldcover_810m.tif'
    write_stack(optical_path, optical, geo, OPTICAL)
    write_stack(cover_path, fractions, geo, FRACTIONS)
    temp = read_pilot_grid(thermal_path, grid, 810)
    optical = read_pilot_grid(optical_path, grid, 810, band_names=OPTICAL)
    fractions = read_pilot_grid(cover_path, grid, 810, band_names=FRACTIONS)
    checks = direct_check(grid, temp, optical, fractions)
    labels = classify(fractions)
    rows = compare_scales(fine_t, fine_ndvi, classify(fine_cover), temp, optical[2], labels, side)
    OUT.mkdir(exist_ok=True)
    with (OUT/'relationships.csv').open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    plot_fits(rows, temp, optical[2], labels)
    for name in ('worldcover_270m.tif', 'reference_90m_K.tif', 'predictors_90m.tif', 'worldcover_90m.tif'):
        hashes[name] = hashlib.sha256((RASTERS/name).read_bytes()).hexdigest()
    matched = 9*int(np.isfinite(temp).sum())
    report = dict(date=grid['date'], design_commit='5c2cb2a', crs=grid['crs'],
                  upper_left_edge_m=[grid['west'], grid['north']], shape_810m=list(temp.shape),
                  eligible_270m=int(eligible.sum()), matched_270m=matched,
                  excluded_270m=int(eligible.sum())-matched, complete_810m=matched//9,
                  direct_90m_max_abs_difference=checks, input_sha256=hashes)
    (OUT/'checks.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()

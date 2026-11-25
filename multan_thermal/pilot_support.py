"""Design-only geographic trend and nested feasibility audit for 29 April 2024."""

import csv
from dataclasses import asdict
import json

import numpy as np
from pyproj import Transformer

from .baselines import fit_tsharp, vegetation_term
from .pilot_range import BIN_M, BINS, CELL_M, PILOT, ROOT, load_parents, plt
from .support import SupportRule, audit_layout
from .variogram import empirical_variogram, sustained_crossing

OUT = PILOT / 'spatial_support'
WIDTHS = (82, 164, 41, 21)
BUFFER_M = 22140


def fit_plane(residual, x_km, y_km):
    valid = np.isfinite(residual)
    design = np.column_stack((np.ones(valid.sum()), x_km[valid], y_km[valid]))
    beta, _, rank, _ = np.linalg.lstsq(design, residual[valid], rcond=None)
    if rank < 3:
        raise ValueError('Eligible coordinates must span a plane')
    trend = np.where(valid, beta[0] + beta[1]*x_km + beta[2]*y_km, np.nan)
    return beta, trend, residual - trend


def write_rows(name, rows):
    with (OUT / name).open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def plot_maps(raw, remainder, x, y, supported, curves, variances, width):
    fig, axes = plt.subplots(2, 2, figsize=(10, 8), constrained_layout=True)
    extent = [x.min()-.135, x.max()+.135, y.min()-.135, y.max()+.135]
    limit = np.percentile(np.abs(raw[np.isfinite(raw)]), 98)
    for ax, field, title in zip(axes[0], (raw, remainder), ('Raw TsHARP residual', 'Residual after removing the plane')):
        im = ax.imshow(field, extent=extent, origin='upper', interpolation='nearest',
                       vmin=-limit, vmax=limit, cmap='RdBu_r')
        ax.set_title(title)
    fig.colorbar(im, ax=axes[0].tolist(), shrink=.75, label='Residual (K)', extend='both')
    gap = axes[1, 1]
    gap.axhline(.95, ls=':', color='0.3', label='95% threshold')
    for label, curve in curves.items():
        upper, _, gamma = curve['all']
        gap.plot((upper-BIN_M/2)/1000, gamma / variances[label], label=label)
    gap.set(xlabel='Parent-centre separation (km)', ylabel='Semivariance / residual variance',
            title='All directions')
    gap.legend(fontsize=8)
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch
    colors = ['#c9bda7', '#216a75']
    ax = axes[1, 0]
    ax.imshow(np.where(np.isfinite(raw), supported.astype(float), np.nan), cmap=ListedColormap(colors),
              vmin=0, vmax=1, origin='upper', interpolation='nearest', extent=extent)
    title = f'Test footprint at {width*CELL_M/1000:g} km block width' if width else 'No supported layout'
    ax.set_title(title)
    ax.legend(handles=[Patch(facecolor=c, label=l) for c, l in zip(colors, ['Omitted', 'Supported'])],
              loc='upper right', fontsize=8)
    for ax in (axes[0, 0], axes[0, 1], axes[1, 0]):
        ax.plot(0, 0, marker='+', color='black', markersize=7)
        ax.set_xlabel('East of study centre (km)')
        ax.set_ylabel('North of study centre (km)')
    fig.suptitle('Multan design pilot, 29 April 2024', fontsize=15)
    fig.savefig(OUT/'pilot_support.png', dpi=150)
    plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True)
    grid = json.loads((PILOT/'grid.json').read_text())
    temperature, ndvi, eligible, hashes = load_parents(grid)
    previous = json.loads((PILOT/'range_checks.json').read_text())
    if previous['input_sha256'] != hashes or previous['range_m']['all'] != BUFFER_M:
        raise ValueError('Pilot inputs or raw range differ from the design record')
    model = fit_tsharp(temperature, ndvi, eligible)
    raw = np.where(eligible, temperature - model.intercept - model.slope*vegetation_term(ndvi), np.nan)
    centre = json.loads((ROOT/'inventory/study_area.geojson').read_text())['properties']
    cx, cy = Transformer.from_crs(4326, grid['crs'], always_xy=True).transform(
        centre['center_longitude'], centre['center_latitude'])
    row, col = np.indices(eligible.shape)
    x = (grid['west'] + (col+.5)*CELL_M - cx)/1000
    y = (grid['north'] - (row+.5)*CELL_M - cy)/1000
    beta, _, remainder = fit_plane(raw, x, y)
    curves, variances, crossings, bins = {}, {}, {}, []
    for name, field in [('Raw', raw), ('Detrended', remainder)]:
        curves[name] = empirical_variogram(field, CELL_M, BIN_M, BINS)
        variances[name] = float(np.var(field[eligible], ddof=1))
        crossings[name] = {}
        for direction, curve in curves[name].items():
            crossings[name][direction] = sustained_crossing(curve, variances[name])
            for end, n, value in zip(*curve):
                bins.append(dict(series=name, direction=direction, upper_m=int(end), pairs=int(n),
                                 semivariance_K2=float(value) if n else ''))
    if crossings['Raw'] != previous['range_m']:
        raise ValueError('Raw crossings differ from the prior analysis')
    write_rows('variograms.csv', bins)
    rule = SupportRule()
    all_outer, all_inner, layouts, masks = [], [], {}, {}
    for side in WIDTHS:
        outer, inner, masks[side] = audit_layout(eligible, side, BUFFER_M, CELL_M, rule)
        all_outer.extend(outer)
        all_inner.extend(inner)
        ok = [f for f in outer if f['supported']]
        layouts[side] = dict(block_width_m=side*CELL_M, occupied_outer=len(outer), supported_outer=len(ok),
                             supported_test_parents=int(masks[side].sum()),
                             min_qualifying_inner_if_supported=min((f['qualifying_inner_blocks'] for f in ok), default=None))
    write_rows('outer_folds.csv', all_outer)
    write_rows('inner_folds.csv', all_inner)
    best = max(WIDTHS, key=lambda side: (layouts[side]['supported_test_parents'], side))
    choice = best if masks[best].any() else None
    footprint = masks[best]
    radius = np.hypot(x, y)
    zones = {}
    for name, zone in [('0-5 km', radius < 5), ('5-15 km', (radius >= 5) & (radius < 15)), ('15+ km', radius >= 15)]:
        use = zone & eligible
        zones[name] = dict(eligible=int(use.sum()), supported=int((footprint & use).sum()),
                           mean_raw_K=float(raw[use].mean()), mean_detrended_K=float(remainder[use].mean()))
    stats = dict(pilot_date=grid['date'], input_sha256=hashes, eligible_parents=int(eligible.sum()),
                 trend_intercept_at_centre_K=float(beta[0]), east_K_per_km=float(beta[1]), north_K_per_km=float(beta[2]),
                 residual_variances_K2=variances, variance_fraction_explained=1-variances['Detrended']/variances['Raw'],
                 crossings_m=crossings, buffer_m=BUFFER_M, support_rule=asdict(rule), layouts=layouts,
                 selected_width_parents=choice, zones=zones)
    plot_maps(raw, remainder, x, y, footprint, curves, variances, choice)
    (OUT/'audit.json').write_text(json.dumps(stats, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    print(json.dumps(stats, indent=2))


if __name__ == '__main__':
    main()

"""Build verified inputs and audit buffered spatial support for one evaluation pair."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Circle, Patch
from pyproj import Transformer

from .build_predictors import build_predictors
from .evaluation_pair import ROOT, evaluation_pair
from .pilot import build_thermal
from .pilot_cover import outline_counts
from .pilot_range import plt, read_pilot_grid
from .predictors import FEATURES
from .support import SupportRule, audit_layout
from .worldcover import FRACTIONS, classify


def write_rows(path, columns, rows):
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def coordinates(grid, shape):
    centre = json.loads((ROOT/'inventory/study_area.geojson').read_text())['properties']
    east, north = Transformer.from_crs(4326, grid['crs'], always_xy=True).transform(
        centre['center_longitude'], centre['center_latitude'])
    rows, cols = np.indices(shape)
    return ((grid['west'] + 270*(cols+.5) - east)/1000,
            (grid['north'] - 270*(rows+.5) - north)/1000)


def zone_coverage(distance_km, eligible, supported):
    zones = [('under_5_km', distance_km < 5),
             ('5_to_under_15_km', (distance_km >= 5) & (distance_km < 15)),
             ('15_km_and_beyond', distance_km >= 15), ('all', np.ones_like(eligible))]
    result = []
    for name, region in zones:
        total = int((region & eligible).sum())
        keep = int((region & supported).sum())
        result.append(dict(zone=name, eligible_parents=total, supported_parents=keep,
                           omitted_parents=total-keep, eligible_km2=round(total*.270**2, 4),
                           supported_km2=round(keep*.270**2, 4), omitted_km2=round((total-keep)*.270**2, 4),
                           retained_fraction=keep/total if total else None))
    return result


def plot_coverage(path, date, x, y, eligible, supported):
    colors = ['#f2f1eb', '#d38142', '#297579']
    fig, ax = plt.subplots(figsize=(6.1, 5.6), constrained_layout=True)
    ax.imshow(eligible.astype(int)+supported.astype(int), cmap=ListedColormap(colors), vmin=0, vmax=2,
              interpolation='nearest', extent=[x.min()-.135, x.max()+.135, y.min()-.135, y.max()+.135])
    for radius in (5, 15):
        ax.add_patch(Circle((0, 0), radius, fill=False, edgecolor='#27363c', linestyle=':', linewidth=1))
    ax.plot(0, 0, '+', color='#172025', markersize=8)
    ax.set(title=f'Multan evaluation footprint · {date}', xlabel='East of study centre (km)',
           ylabel='North of study centre (km)')
    handles = [Patch(color=c, label=label) for c, label in zip(colors, ['Ineligible or outside', 'Omitted', 'Supported'])]
    ax.legend(handles=handles, loc='upper center', bbox_to_anchor=(.5, -.11), ncol=3, frameon=False)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def audit_pair(work, grid, pair, geometry, optical):
    rasters = work/'rasters'
    parent = read_pilot_grid(rasters/'coarse_270m_K.tif', grid, 270)
    features = read_pilot_grid(rasters/'predictors_270m.tif', grid, 270, predictors=True)
    eligible = np.isfinite(parent) & np.isfinite(features).all(axis=0) & (abs(features[FEATURES.index('NDVI')]) <= 1)
    child = eligible.repeat(3, 0).repeat(3, 1)
    fine = read_pilot_grid(rasters/'reference_90m_K.tif', grid, 90)
    fine_features = read_pilot_grid(rasters/'predictors_90m.tif', grid, 90, predictors=True)
    if (int(child.sum()) != optical['paired_90m_cells'] or not np.isfinite(fine[child]).all()
            or not np.isfinite(fine_features[:, child]).all()):
        raise ValueError('Persisted rasters disagree on the paired parent and child footprint')
    side = geometry['block_parents']
    rule = SupportRule(**geometry['support_rule'])
    outer, inner, supported = audit_layout(eligible, side, geometry['buffer_m'], 270, rule)
    kept = [r for r in outer if r['supported']]
    if (int(eligible.sum()) != sum(r['test_parents'] for r in outer)
            or int(supported.sum()) != sum(r['test_parents'] for r in kept) or (supported & ~eligible).any()):
        raise ValueError('Buffered folds do not partition the eligible footprint')
    ids = ['block_parents', 'outer_row', 'outer_col']
    counts = ['train_parents', 'occupied_train_blocks', 'qualifying_train_blocks', 'test_parents']
    write_rows(work/'outer_folds.csv', ids+counts+['qualifying_inner_blocks', 'supported', 'reasons'], outer)
    write_rows(work/'inner_folds.csv', ids+['inner_row', 'inner_col']+counts+['supported', 'reasons'], inner)
    x, y = coordinates(grid, eligible.shape)
    zones = zone_coverage(np.hypot(x, y), eligible, supported)
    write_rows(work/'zones.csv', zones[0], zones)
    cover_path = ROOT/'pilot/rasters/worldcover_90m.tif'
    cover = read_pilot_grid(cover_path, grid, 90, band_names=FRACTIONS)
    classes = outline_counts(classify(cover), {'eligible_children': child,
                            'supported_children': supported.repeat(3, 0).repeat(3, 1)})
    for row in classes:
        for key in ('eligible', 'supported', 'unsupported'):
            row[f'{key}_km2'] = round(row[f'{key}_children']*.090**2, 4)
    write_rows(work/'land_cover.csv', classes[0], classes)
    np.savez_compressed(work/'support_masks.npz', eligible=eligible, supported=supported,
                        landsat_date=pair['landsat_date'], west=grid['west'], north=grid['north'],
                        crs=grid['crs'], cell_m=270)
    plot_coverage(work/'coverage.png', grid['date'], x, y, eligible, supported)
    return dict(occupied_outer_blocks=len(outer), supported_outer_blocks=len(kept),
                eligible_parents=int(eligible.sum()), supported_parents=int(supported.sum()),
                omitted_parents=int(eligible.sum()-supported.sum()), supported_90m_cells=int(supported.sum())*9,
                inner_splits_examined=len(inner), worldcover_sha256=hashlib.sha256(cover_path.read_bytes()).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--date', required=True)
    parser.add_argument('--cache-dir', required=True, type=Path)
    args = parser.parse_args()
    grid, pair = evaluation_pair(args.date)
    cache = args.cache_dir/args.date
    output = ROOT/'evaluation'/args.date
    (output/'rasters').mkdir(parents=True, exist_ok=True)
    geometry = json.loads((ROOT/'design/spatial_geometry.json').read_text())
    with TemporaryDirectory(dir=output/'rasters') as tmp:
        work = Path(tmp)
        rasters = work/'rasters'
        thermal = build_thermal(cache/'inputs.npz', grid, pair, rasters)
        if 'source_projection' not in thermal:
            raise ValueError('The evaluation cache must record the native Landsat projection')
        optical = build_predictors(cache/'optical.npz', grid, pair, rasters)
        support = audit_pair(work, grid, pair, geometry, optical)
        report = dict(pair=pair, geometry=geometry, thermal=thermal, optical=optical, support=support,
                      cache_sha256={n: hashlib.sha256((cache/n).read_bytes()).hexdigest()
                                    for n in ('inputs.npz', 'optical.npz')},
                      raster_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(rasters.glob('*.tif'))})
        (work/'audit.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n', encoding='utf-8')
        for path in sorted(rasters.glob('*.tif')):
            path.replace(output/'rasters'/path.name)
        for path in sorted(work.iterdir()):
            if path.is_file() and path.name != 'audit.json':
                path.replace(output/path.name)
        (work/'audit.json').replace(output/'audit.json')
    print(json.dumps(support, indent=2))


if __name__ == '__main__':
    main()

"""Build pilot WorldCover rasters and stratify the existing single-block scores."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch, Rectangle
import numpy as np

from .build_predictors import thermal_template, write_stack
from .pilot_range import load_parents
from .worldcover import DOMINANCE, FRACTIONS, LABELS, ROOT, block_scores, classify, parent_fractions

PILOT = ROOT / 'pilot'
OUT = PILOT / 'worldcover'


def write_csv(name, rows):
    with (OUT/name).open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def outline_counts(labels, masks):
    rows = []
    for i, group in enumerate((*LABELS, 'all')):
        record = {'group': group}
        for key, mask in masks.items():
            record[key] = int(mask.sum() if group == 'all' else (mask & (labels == i)).sum())
        record['unsupported_children'] = record['eligible_children'] - record['supported_children']
        rows.append(record)
    return rows


def plot_map(labels, eligible, block, side):
    colors = ['#b64c37', '#41875a', '#d7b777', '#3779aa', '#a090ba', '#aa9ca2', '#34333c']
    cmap = ListedColormap(colors)
    cmap.set_bad('#f2f2ef')
    masked = np.ma.masked_where(~eligible, labels)
    row, col = (k*side*3 for k in block)
    size = side*3
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 4.9))
    fig.subplots_adjust(left=.035, right=.98, bottom=.17, top=.84, wspace=.08)
    for ax, field, title in ((left, masked, 'Eligible pilot footprint'), (right, masked[row:row+size, col:col+size],
                              'Design block (4, 3)  ·  5.67 km across')):
        ax.imshow(field, cmap=cmap, interpolation='nearest', vmin=-.5, vmax=len(LABELS)-.5, origin='upper')
        ax.set_title(title, fontsize=11)
        ax.set_axis_off()
    left.add_patch(Rectangle((col-.5, row-.5), size, size, lw=1.3, ec='black', fc='none'))
    fig.suptitle('Multan  ·  2021 land cover on the 90 m analysis grid', fontsize=15)
    fig.legend(handles=[Patch(color=color, label=label) for color, label in zip(colors, (
        'Built-up', 'Vegetation', 'Bare/sparse', 'Water', 'Other', 'Mixed', 'Unmapped'))],
        loc='lower center', ncol=7, frameon=False, fontsize=9)
    fig.savefig(OUT/'overlay.png', dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True, type=Path)
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    grid = json.loads((PILOT/'grid.json').read_text())
    cfg = json.loads((ROOT/'design/spatial_geometry.json').read_text())
    comparison = json.loads((PILOT/'block_comparison/results.json').read_text())
    block, side = comparison['block_id'], cfg['block_parents']
    with np.load(args.input, allow_pickle=False) as cache:
        if (json.loads(cache['grid'].item()) != grid or tuple(cache['names']) != FRACTIONS
                or cache['asset'].item() != 'ESA/WorldCover/v200/2021' or cache['check_block'].tolist() != block):
            raise ValueError('Unexpected input, check block, grid or band ordering')
        fine, direct = cache['fractions'], cache['check270']
        projection = json.loads(cache['projection'].item())
    coarse = parent_fractions(fine)
    labels, parent_labels = classify(fine), classify(coarse)
    row, col = (k*side for k in block)
    crop = np.s_[row:row+side, col:col+side]
    child_crop = np.s_[3*row:3*(row+side), 3*col:3*(col+side)]
    delta = coarse[:, crop[0], crop[1]] - direct
    np.testing.assert_allclose(delta, 0, rtol=0, atol=1e-5)
    direct_label_difference = int((parent_labels[crop] != classify(direct)).sum())
    rasters = PILOT/'rasters'
    for size, cube, template in ((90, fine, 'reference_90m_K.tif'), (270, coarse, 'coarse_270m_K.tif')):
        valid, geo = thermal_template(rasters/template, grid, size)
        if cube.shape[1:] != valid.shape:
            raise ValueError('Overlay dimensions differ from temperature template')
        # Casting the exported fractions to float32 must preserve every reporting label.
        np.testing.assert_array_equal(classify(cube.astype(np.float32)), classify(cube))
        write_stack(rasters/f'worldcover_{size}m.tif', cube, geo, FRACTIONS)
    _, _, eligible, _ = load_parents(grid)
    supported = np.zeros_like(eligible)
    with (PILOT/'spatial_support/outer_folds.csv').open(newline='') as handle:
        for fold in csv.DictReader(handle):
            if int(fold['block_parents']) == side and fold['supported'] == 'True':
                r, c = int(fold['outer_row'])*side, int(fold['outer_col'])*side
                supported[r:r+side, c:c+side] = eligible[r:r+side, c:c+side]
    eligible90 = eligible.repeat(3, 0).repeat(3, 1)
    supported90 = supported.repeat(3, 0).repeat(3, 1)
    with np.load(PILOT/'block_comparison/cells.npz', allow_pickle=False) as sample:
        if (sample['west'] != grid['west'] + col*270 or sample['north'] != grid['north'] - row*270
                or sample['crs'].item() != grid['crs'] or sample['cell_m'] != 90):
            raise ValueError('Misaligned pilot scoring archive')
        mask = sample['mask']
        np.testing.assert_array_equal(mask, supported90[child_crop])
        scores = block_scores(labels[child_crop], sample['Reference'], {m: sample[m] for m in ('B0','B1','M1')}, mask)
    scored90 = np.zeros_like(eligible90)
    scored90[child_crop] = mask
    coverage = outline_counts(labels, {'eligible_children': eligible90, 'supported_children': supported90,
                                       'single_block_scored_children': scored90})
    for entry in scores:
        if entry['group'] == 'all':
            previous = comparison['metrics'][entry['method']]
            for metric in ('rmse_K', 'mae_K', 'bias_K', 'r2'):
                np.testing.assert_allclose(entry[metric], previous[metric], rtol=0, atol=1e-12)
    write_csv('class_scores.csv', scores)
    write_csv('coverage.csv', coverage)
    np.savez_compressed(OUT/'block_overlay.npz', fractions_90m=fine[:,child_crop[0],child_crop[1]],
                        fractions_270m=coarse[:,crop[0],crop[1]], labels_90m=labels[child_crop],
                        labels_270m=parent_labels[crop], fraction_names=FRACTIONS, label_names=LABELS,
                        west=grid['west']+col*270, north=grid['north']-row*270, crs=grid['crs'])
    checks = dict(asset='ESA/WorldCover/v200/2021', source_year=2021, scene_date=grid['date'],
                  temporal_status='historical label; change unverified', source_projection=projection,
                  dominance=DOMINANCE, fraction_band_order=FRACTIONS, class_order=LABELS,
                  grid=grid, check_block=block, check_parents=int(direct.shape[1]*direct.shape[2]),
                  direct270_max_abs_fraction_difference=float(np.abs(delta).max()),
                  direct270_disagreeing_labels=direct_label_difference,
                  max_fraction_sum_error_90m=float(abs(fine.sum(axis=0,dtype=float)-1).max()),
                  max_fraction_sum_error_270m=float(abs(coarse.sum(axis=0)-1).max()),
                  eligible_parent_class_counts={g:int(((parent_labels==i)&eligible).sum()) for i,g in enumerate(LABELS)})
    (OUT/'checks.json').write_text(json.dumps(checks, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    plot_map(labels, eligible90, block, side)
    print(json.dumps(checks, indent=2))
    print(coverage)


if __name__ == '__main__':
    main()

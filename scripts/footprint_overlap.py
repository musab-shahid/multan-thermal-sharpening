"""Count reference cells and geographic blocks available on each date and on all dates together."""

import argparse
import csv
import json
import sys

import numpy as np

from multan_thermal.evaluation_pair import ROOT, check_archive, evaluation_pair
from multan_thermal.pilot_range import read_pilot_grid
from multan_thermal.worldcover import FRACTIONS, LABELS, classify


def overlap_counts(masks, labels, block_parents, *, include_union=False):
    height, width = labels.shape
    expected_shape = (height // 3, width // 3)
    if height % 3 or width % 3 or any(
            m.dtype != bool or m.shape != expected_shape for m in masks.values()):
        raise ValueError('Expected one boolean 270 m mask per date on the common 90 m label grid')
    # Intersect parent locations before counting blocks. Two dates can occupy disjoint cells in one block.
    footprints = dict(masks)
    footprints['shared'] = np.logical_and.reduce(list(masks.values()))
    if include_union:
        footprints['any_date'] = np.logical_or.reduce(list(masks.values()))
    side = 3 * block_parents
    y, x = np.ogrid[:height, :width]
    block_ids = (y // side) * ((width + side - 1) // side) + x // side
    for name, parents in footprints.items():
        children = parents.repeat(3, axis=0).repeat(3, axis=1)
        for i, group in enumerate((*LABELS, 'all')):
            selected = children if group == 'all' else children & (labels == i)
            yield (name, group, int(selected.sum()), int(np.unique(block_ids[selected]).size))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--include-union', action='store_true',
                        help='Also count each location that qualifies on at least one supplied date.')
    parser.add_argument('dates', nargs='+', metavar='YYYY-MM-DD')
    args = parser.parse_args()
    dates = args.dates
    if len(dates) < 2 or len(dates) != len(set(dates)):
        parser.error('Supply at least two distinct evaluation dates')
    masks = {}
    for date in dates:
        grid, _ = evaluation_pair(date)
        with np.load(ROOT / 'evaluation' / date / 'support_masks.npz') as archive:
            check_archive(archive, date, grid, 270)
            masks[date] = archive['supported']
    cover = read_pilot_grid(ROOT / 'pilot/rasters/worldcover_90m.tif', grid, 90, band_names=FRACTIONS)
    geometry = json.loads((ROOT / 'design/spatial_geometry.json').read_text())
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(('footprint', 'group', 'reference_cells_90m', 'geographic_blocks'))
    writer.writerows(overlap_counts(masks, classify(cover), geometry['block_parents'],
                                    include_union=args.include_union))


if __name__ == '__main__':
    main()

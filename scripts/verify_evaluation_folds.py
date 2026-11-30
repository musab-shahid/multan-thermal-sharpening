"""Check one date's outer and inner fold tables directly from projected cell edges."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def fold_table(path, levels):
    records = {}
    with path.open(newline='', encoding='utf-8') as handle:
        for row in csv.DictReader(handle):
            key = tuple((int(row[f'{level}_row']), int(row[f'{level}_col'])) for level in levels)
            if key in records:
                raise ValueError(f'Duplicate fold {key} in {path.name}')
            records[key] = row
    return records


def check_counts(row, training_ids, test_count, rule):
    counts = np.bincount(training_ids)
    qualifying = int((counts >= rule['min_parents_per_block']).sum())
    expected = (len(training_ids), np.count_nonzero(counts), qualifying, test_count)
    fields = ('train_parents', 'occupied_train_blocks', 'qualifying_train_blocks', 'test_parents')
    np.testing.assert_array_equal([int(row[field]) for field in fields], expected)
    return (len(training_ids) >= rule['min_train_parents'] and qualifying >= rule['min_train_blocks']
            and test_count >= rule['min_parents_per_block'])


def axis_gap(index, block_index, block_cells, extent, cell_size):
    # Both the parent cell and the clipped block occupy intervals with two edges.
    first = block_index * block_cells
    end = min(first + block_cells, extent)
    return np.maximum(0, np.maximum(first - (index + 1), index - end)) * cell_size


def verify(date):
    directory = ROOT / 'evaluation' / date
    geometry = json.loads((ROOT / 'design/spatial_geometry.json').read_text())
    grid = geometry['analysis_grid']
    cell_size = grid['parent_size_m']
    side = geometry['block_parents']
    rule = geometry['support_rule']
    with np.load(directory / 'support_masks.npz') as data:
        saved_grid = tuple(data[k].item() for k in ('landsat_date', 'crs', 'west', 'north', 'cell_m'))
        assert saved_grid == (date, grid['crs'], grid['upper_left_edge_easting_m'],
                              grid['upper_left_edge_northing_m'], cell_size)
        eligible, supported = data['eligible'], data['supported']
    h, w = eligible.shape
    assert (h, w) == (grid['height_parents'], grid['width_parents'])
    y, x = np.nonzero(eligible)
    ncols = (w + side - 1) // side
    ids = (y // side) * ncols + x // side
    distant = {}
    for block_id in np.unique(ids):
        block_y, block_x = divmod(int(block_id), ncols)
        dy = axis_gap(y, block_y, side, h, cell_size)
        dx = axis_gap(x, block_x, side, w, cell_size)
        distant[block_id] = np.hypot(dy, dx) >= geometry['buffer_m']

    outer = fold_table(directory / 'outer_folds.csv', ('outer',))
    inner = fold_table(directory / 'inner_folds.csv', ('outer', 'inner'))
    n_outer, n_inner = len(outer), len(inner)
    recovered = np.zeros_like(eligible)
    for block_id, train in distant.items():
        block = divmod(int(block_id), ncols)
        row = outer.pop((block,))
        assert int(row['block_parents']) == side, block
        test = ids == block_id
        outer_ok = check_counts(row, ids[train], int(test.sum()), rule)
        qualifying_inner = 0
        for inner_id, test_count in zip(*np.unique(ids[train], return_counts=True)):
            inner_block = divmod(int(inner_id), ncols)
            inner_row = inner.pop((block, inner_block))
            assert int(inner_row['block_parents']) == side, (block, inner_block)
            inner_train = train & distant[inner_id]
            ok = check_counts(inner_row, ids[inner_train], int(test_count), rule)
            assert inner_row['supported'] == str(ok), (block, inner_block)
            qualifying_inner += int(ok)
        assert qualifying_inner == int(row['qualifying_inner_blocks']), block
        keep = outer_ok and qualifying_inner >= rule['min_inner_folds']
        assert row['supported'] == str(keep), block
        if keep:
            recovered[y[test], x[test]] = True
    assert not outer and not inner, 'Unexpected fold rows'
    np.testing.assert_array_equal(recovered, supported)
    print(f'{date}: verified {n_outer} outer blocks, {n_inner:,} inner splits and '
          f'{recovered.sum():,} supported parents.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--date', required=True)
    verify(parser.parse_args().date)

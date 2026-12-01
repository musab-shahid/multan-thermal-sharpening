"""Resolve a reviewed evaluation pair on the registered Landsat lattice."""

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def check_archive(archive, date, grid, cell_size):
    expected = (date, grid['crs'], grid['west'], grid['north'], cell_size)
    actual = tuple(archive[key].item() for key in ('landsat_date', 'crs', 'west', 'north', 'cell_m'))
    if actual != expected:
        raise ValueError(f'Archive does not match the registered {cell_size} m grid for {date}')


def evaluation_pair(date):
    with (ROOT/'design/analysis_dates.csv').open(newline='') as handle:
        rows = [r for r in csv.DictReader(handle) if r['landsat_date'] == date]
    if len(rows) != 1 or rows[0]['analysis_role'] != 'evaluation':
        raise ValueError(f'{date} is not a registered evaluation date')
    pair = rows[0]
    review = json.loads((ROOT/'review/ee_checks'/f'{date}.json').read_text())
    if any(pair[k] != review[k] for k in ('landsat_ee_id', 'sentinel_ee_id')):
        raise ValueError('Manifest assets differ from the reviewed pair')
    grid = json.loads((ROOT/'pilot/grid.json').read_text())
    frozen = json.loads((ROOT/'design/spatial_geometry.json').read_text())['analysis_grid']
    if (grid['crs'], grid['west'], grid['north'], grid['width_30m'], grid['height_30m']) != (
            frozen['crs'], frozen['upper_left_edge_easting_m'], frozen['upper_left_edge_northing_m'],
            frozen['width_parents']*9, frozen['height_parents']*9):
        raise ValueError('Pilot lattice differs from the frozen evaluation geometry')
    # The template's source_transform anchors the design lattice. Each thermal cache
    # records its own acquisition's actual asset transform in source_projection.
    return dict(grid, date=date), pair

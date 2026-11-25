import json

import numpy as np
import pytest
import tifffile

from multan_thermal.evaluation_pair import evaluation_pair
from multan_thermal.optical_window import check_window
from multan_thermal.pilot import build_thermal
from multan_thermal.prepare_evaluation import zone_coverage


def test_manifest_uses_its_own_pair_on_the_registered_grid():
    grid, pair = evaluation_pair('2022-02-03')
    assert grid['date'] == pair['landsat_date'] == '2022-02-03'
    assert pair['sentinel_date'] == '2022-02-04'
    assert (grid['west'], grid['north'], grid['crs']) == (135375, 3366885, 'EPSG:32643')
    for wrong in ('2024-04-29', '2022-02-04'):
        with pytest.raises(ValueError, match='evaluation date'):
            evaluation_pair(wrong)


def test_pair_thermal_grid_allows_integer_native_offset_and_detects_misalignment(tmp_path):
    grid = dict(date='2022-02-03', west=0, north=810, height_30m=27, width_30m=27,
                crs='EPSG:32643', source_transform=[30, 0, 0, 0, -30, 810])
    pair = dict(landsat_ee_id='landsat', sentinel_ee_id='sentinel')
    raw = np.zeros((27, 27), dtype=[(k, 'u2') for k in ('dn', 'qa', 'saturation', 'aoi', 'sentinel')])
    raw['dn'] = 45000
    raw['aoi'] = raw['sentinel'] = 1
    raw['qa'][1, 1] = 8
    path = tmp_path/'inputs.npz'
    for origin in (30, 15):
        source = dict(crs=grid['crs'], transform=[30, 0, origin, 0, -30, 810])
        np.savez(path, grid=json.dumps(grid), source_projection=json.dumps(source),
                 landsat='landsat', sentinel='sentinel', pixels=raw)
        if origin == 15:
            with pytest.raises(ValueError, match='align'):
                build_thermal(path, grid, pair, tmp_path)
        else:
            result = build_thermal(path, grid, pair, tmp_path)
            assert result['90m']['full_cells'] == 80 and result['270m']['full_cells'] == 8
            assert tifffile.imread(tmp_path/'coarse_270m_K.tif')[0, 0] == -9999
            with pytest.raises(ValueError, match='acquisitions'):
                build_thermal(path, grid, dict(pair, sentinel_ee_id='other'), tmp_path)


def test_cloudy_centre_checks_the_mask_without_rejecting_the_scene():
    grid = dict(height_30m=3, width_30m=3, west=0, north=90, crs='EPSG:32643')
    bands = ('B2', 'B3', 'B4', 'B8', 'B11')
    means = np.ones((1, 1), dtype=[(b, float) for b in (*bands, 'invalid')])
    ten = np.ones((9, 9), dtype=[(b, int) for b in bands[:4]])
    twenty = np.ones((5, 5), dtype=[('B11', int), ('SCL', int)])
    twenty['SCL'] = 4
    twenty['SCL'][2, 2] = 9
    inputs = (grid, {'B2': {'crs': grid['crs']}}, [0, 90], ten, twenty, means)
    assert 'ineligible' in check_window(*inputs)['status']
    means['invalid'] = 0
    with pytest.raises(ValueError, match='validity flag'):
        check_window(*inputs)


def test_radial_coverage_partitions_boundary_cells_and_empty_zones():
    radius = np.array([[5., 15., 20., 25.]])
    valid = np.array([[True, True, False, True]])
    supported = np.array([[True, False, False, True]])
    centre, middle, outer, total = zone_coverage(radius, valid, supported)
    assert centre['retained_fraction'] is None
    assert middle['eligible_parents'] == 1 and middle['retained_fraction'] == 1
    assert outer['retained_fraction'] == .5
    assert total['eligible_parents'] == 3 and total['omitted_km2'] == pytest.approx(.0729)

import itertools

import numpy as np
import pytest

from multan_thermal.variogram import empirical_variogram, sustained_crossing


def test_masked_all_pairs_and_geographic_directions_against_direct_enumeration():
    values = np.array([[0., 1., np.nan, 9.], [2., 5., 7., np.nan], [4., np.nan, 8., 3.]])
    curves = empirical_variogram(values, cell_m=270, bin_m=270, bins=4)
    points = list(zip(*np.where(np.isfinite(values))))
    expected = {direction: [[] for _ in range(4)] for direction in curves}
    for a, b in itertools.combinations(points, 2):
        dr, dc = b[0]-a[0], b[1]-a[1]
        h = np.hypot(dr, dc)
        k = next(i for i, edge in enumerate((1, 2, 3, 4)) if h <= edge)
        # Separate the four axes by angle to the nearest compass direction.
        compass = {'E-W': (1, 0), 'NE-SW': (2**-.5, 2**-.5),
                   'N-S': (0, 1), 'NW-SE': (2**-.5, -2**-.5)}
        direction = max(compass, key=lambda d: abs(dc*compass[d][0] - dr*compass[d][1]))
        gamma = (values[a]-values[b])**2 / 2
        expected['all'][k].append(gamma)
        expected[direction][k].append(gamma)
    for direction, (edges, counts, gamma) in curves.items():
        np.testing.assert_array_equal(edges, [270, 540, 810, 1080])
        np.testing.assert_array_equal(counts, [len(block) for block in expected[direction]])
        np.testing.assert_allclose(gamma, [np.mean(block) if block else np.nan for block in expected[direction]],
                                   rtol=0, atol=1e-12)
    assert curves['all'][1].sum() == len(points)*(len(points)-1)//2


def test_no_wraparound_or_pairs_across_missing_cells_at_short_lags():
    curves = empirical_variogram([[8, np.nan, np.nan, 11]], 270, 270, 2)
    assert not curves['all'][1].any()
    assert np.isnan(curves['all'][2]).all()
    with pytest.raises(ValueError, match='two finite'):
        empirical_variogram([[np.nan, 1]], 270, 270, 4)


def test_crossing_requires_three_consecutive_populated_bins():
    edges = np.arange(1, 9)*540
    counts = np.array([1, 1, 1, 0, 1, 1, 1, 1])
    gamma = np.array([.95, .94, 1.1, 1.1, 1., .95, .96, .80])
    assert sustained_crossing((edges, counts, gamma), 1.) == 2700
    assert sustained_crossing((edges, counts, gamma), 0) is None
    assert sustained_crossing((edges, counts, gamma), 2.) is None
    assert sustained_crossing((edges[:2], counts[:2], gamma[:2]), .1) is None

import numpy as np
import pytest

from multan_thermal.aggregation import OFFSET_K, SCALE_K, complete_mean, landsat_valid


def test_water_is_allowed_and_cloud_flags_and_saturation_are_rejected():
    flags = np.array([0, 128, 1, 2, 4, 8, 16, 32, 0], dtype=np.uint16)
    sat = np.zeros_like(flags)
    sat[-1] = 1
    valid = landsat_valid(np.full_like(flags, 44947), flags, sat)
    np.testing.assert_array_equal(valid, [True, True] + [False] * 7)


def test_temperature_dn_range_and_published_example():
    dn = np.array([0, 292, 293, 44947, 65535, 65536])
    np.testing.assert_array_equal(landsat_valid(dn, 0, 0), [False, False, True, True, True, False])
    assert round(44947 * SCALE_K + OFFSET_K, 1) == 302.6


def test_aligned_ramp_has_distinct_neighbouring_parents():
    values = np.arange(9 * 18).reshape(9, 18)
    reference, counts30 = complete_mean(values)
    coarse, counts90 = complete_mean(reference)
    np.testing.assert_array_equal(reference[0], [19, 22, 25, 28, 31, 34])
    np.testing.assert_array_equal(coarse, [[76, 85]])
    assert (counts30 == 9).all() and (counts90 == 9).all()


def test_single_missing_sample_and_empty_cell_propagate_to_exact_parents():
    values = np.full((9, 27), 300.0)
    values[1, 4] = np.nan
    values[:3, 9:12] = np.nan
    reference, counts30 = complete_mean(values)
    coarse, counts90 = complete_mean(reference)
    assert counts30[0, 1] == 8 and counts30[0, 3] == 0
    assert np.isnan(reference).sum() == 2
    np.testing.assert_array_equal(counts90, [[8, 8, 9]])
    np.testing.assert_array_equal(coarse, [[np.nan, np.nan, 300.0]])


@pytest.mark.parametrize('shape', [(8, 9), (9, 8), (3,), (0, 3)])
def test_reject_incomplete_grid(shape):
    with pytest.raises(ValueError):
        complete_mean(np.zeros(shape))

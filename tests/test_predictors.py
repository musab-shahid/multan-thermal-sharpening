import numpy as np

from multan_thermal.predictors import build_stacks, features


def test_ratios_are_formed_after_aggregation():
    # Blue, green, red, NIR, SWIR1. All but one child have the same spectrum.
    dn = np.broadcast_to(np.array([800, 1600, 1200, 3600, 2400])[:, None, None], (5, 3, 3)).copy()
    dn[3, 0, 0] = 1200
    full = np.ones((3, 3), dtype=bool)
    fine, coarse, paired = build_stacks(dn, full, full, np.array([[True]]))
    expected = [.12, .36, .24, .5, -.2, -.2, -.1]
    np.testing.assert_allclose(fine[:, 2, 0], expected)
    np.testing.assert_allclose(coarse[3, 0, 0], (30000 - 10800) / (30000 + 10800))
    assert not np.isclose(coarse[3, 0, 0], fine[3].mean())
    assert paired.all()


def test_optical_gap_undefined_index_and_missing_thermal_parent():
    dn = np.ones((5, 3, 12), dtype=float)
    optical = np.ones((3, 12), dtype=bool)
    optical[0, 0] = False
    dn[[1, 4], 1, 4] = 0  # Undefined MNDWI only.
    thermal = np.ones_like(optical)
    fine, coarse, paired = build_stacks(dn, optical, thermal, np.array([[True, True, False, True]]))
    assert np.isnan(fine[:, 0, 0]).all() and np.isnan(fine[:, 1, 4]).all()
    assert np.isfinite(fine[:, 1, 6:]).all()
    assert np.isnan(coarse[:, 0, :3]).all()
    np.testing.assert_array_equal(paired, np.tile([False]*9 + [True]*3, (3, 1)))
    assert np.isfinite(coarse[:, 0, 3]).all()


def test_zero_reflectance_can_give_defined_index():
    bands = np.array([0, .2, 0, .3, .4])[:, None, None]
    values = features(bands)
    assert np.isfinite(values).all() and values[3, 0, 0] == 1

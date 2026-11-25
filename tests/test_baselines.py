import numpy as np
import pytest

from multan_thermal.baselines import (
    bicubic, correct_parent_means, fit_tsharp, vegetation_term,
)


def test_bicubic_cell_centres_and_affine_plane():
    row, col = np.indices((6, 8))
    observed = 300.0 + 2*row - 0.4*col
    fine = bicubic(observed, np.ones(observed.shape, dtype=bool))
    assert fine.shape == (18, 24)
    np.testing.assert_array_equal(fine[1::3, 1::3], observed)
    r, c = np.indices(fine.shape)
    expected = 300 + 2*(r-1)/3 - .4*(c-1)/3
    np.testing.assert_allclose(fine[4:-4, 4:-4], expected[4:-4, 4:-4], rtol=0, atol=2e-13)


def test_bicubic_impulse_has_cubic_lobes_in_two_dimensions():
    # At 1/3 and 4/3 of a parent spacing, Keys weights are 7/9 and -2/27.
    field = np.full((7, 8), 300.)
    field[3, 3] += 9
    fine = bicubic(field, np.ones(field.shape, dtype=bool))
    assert fine[11, 11] == pytest.approx(300 + 9*(7/9)**2, abs=2e-13)
    assert fine[10, 14] == pytest.approx(300 - 9*2/27, abs=2e-13)
    # The uncorrected interpolant generally does not preserve the areal mean.
    assert fine[9:12, 9:12].mean() < 309


def test_bicubic_exterior_holes_and_paired_mask():
    field = np.array([[300., -9999., 300.], [np.nan, 300., 300.]])
    eligible = np.array([[True, True, False], [True, True, True]])
    fine = bicubic(field, eligible)
    keep = np.array([[True, False, False], [False, True, True]])
    keep = keep.repeat(3, axis=0).repeat(3, axis=1)
    np.testing.assert_array_equal(np.isfinite(fine), keep)
    np.testing.assert_allclose(fine[keep], 300., rtol=0, atol=2e-13)
    assert np.isnan(bicubic(np.full((1, 2), np.nan), np.ones((1, 2), bool))).all()


def test_bicubic_uses_nearest_temperature_at_hole_and_repeats_outer_edges():
    field = np.array([[np.nan, 295., 302., 306.]])
    fine = bicubic(field, np.ones(field.shape, bool))
    filled = np.array([[295., 295., 302., 306.]])
    expected = bicubic(filled, np.ones(field.shape, bool))
    np.testing.assert_allclose(fine[:, 3:], expected[:, 3:], rtol=0, atol=1e-12)
    assert np.isnan(fine[:, :3]).all()
    # One row checks degenerate-axis handling; at the right edge the negative
    # lobe for the penultimate parent gives the only departure from 306 K.
    np.testing.assert_allclose(fine[:, -1], 306 + (306-302)*2/27, rtol=0, atol=2e-13)


def test_vegetation_term_handles_negative_water_values_and_nodata():
    values = np.array([-1., 0., .75, 1., 1.1, np.nan, -9999])
    expected = [2**.625, 1., .25**.625, 0., np.nan, np.nan, np.nan]
    np.testing.assert_allclose(vegetation_term(values), expected, rtol=1e-14)


def test_tsharp_training_separation_and_parent_correction():
    coarse_ndvi = np.array([[-.2, 0., .3], [.5, .71, .8]])
    coarse = 287 + 23*(1-coarse_ndvi)**.625
    train = np.array([[True, True, False], [True, False, False]])
    coarse[~train] += np.array([5., -3., 7.])
    model = fit_tsharp(coarse, coarse_ndvi, train)
    assert model.intercept == pytest.approx(287)
    assert model.slope == pytest.approx(23)
    r, c = np.indices((6, 9))
    fine_ndvi = coarse_ndvi.repeat(3, 0).repeat(3, 1) + .025*((r % 3) - (c % 3))
    eligible = np.ones(coarse.shape, bool)
    fine = model.predict(coarse, fine_ndvi, eligible)
    altered = coarse.copy()
    altered[0, 2] += 10.
    assert fit_tsharp(altered, coarse_ndvi, train) == model
    difference = model.predict(altered, fine_ndvi, eligible) - fine
    target_difference = np.zeros_like(difference)
    target_difference[:3, 6:9] = 10.
    np.testing.assert_allclose(difference, target_difference, rtol=0, atol=1e-12)
    for i, j in np.ndindex(coarse.shape):
        window = np.s_[3*i:3*i+3, 3*j:3*j+3]
        predicted = fine[window]
        uncorrected = 287 + 23*(1-fine_ndvi[window])**.625
        assert abs(predicted.mean() - coarse[i, j]) < 1e-12
        np.testing.assert_allclose(predicted - predicted[0, 0],
                                   uncorrected - uncorrected[0, 0], rtol=0, atol=1e-12)


def test_invalid_child_or_parent_suppresses_whole_group():
    raw = np.full((3, 15), 301.)
    raw[0, 2] = -9999.
    coarse = np.array([[299., 303., np.nan, -9999., 308.]])
    fine = correct_parent_means(raw, coarse, np.array([[True, True, True, True, False]]))
    expected = np.full_like(raw, np.nan)
    expected[:, 3:6] = 303.
    np.testing.assert_array_equal(fine, expected)


def test_constant_training_ndvi_has_zero_slope_and_flat_children():
    coarse = np.array([[298., 303., 318.]])
    model = fit_tsharp(coarse, np.full_like(coarse, .4), np.ones(coarse.shape, bool))
    assert model.slope == 0 and model.intercept == pytest.approx(coarse.mean())
    fine = model.predict(coarse, np.linspace(0, .9, 27).reshape(3, 9), np.ones(coarse.shape, bool))
    np.testing.assert_array_equal(fine, coarse.repeat(3, 0).repeat(3, 1))


def test_exclude_invalid_training_pairs_and_reject_misaligned_grids():
    coarse = np.array([[300., -9999., 315., 318.]])
    x = np.array([[0., .3, -9999., 1.]])
    model = fit_tsharp(coarse, x, np.ones(x.shape, bool))
    assert model.intercept == 318. and model.slope == -18.
    with pytest.raises(ValueError, match='two valid'):
        fit_tsharp(coarse, x, np.array([[False, True, True, True]]))
    with pytest.raises(ValueError, match='boolean'):
        fit_tsharp(coarse, x, np.ones(x.shape))
    with pytest.raises(ValueError, match='grid'):
        model.predict(coarse, np.ones((3, 9)), np.ones(x.shape, bool))

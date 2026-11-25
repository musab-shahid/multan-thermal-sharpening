import numpy as np
import pytest

from multan_thermal.aggregation import complete_mean
from multan_thermal.baselines import bicubic, fit_tsharp
from multan_thermal.scoring import score_block
from multan_thermal.worldcover import LABELS, block_scores


def test_direct_ninefold_bicubic_uses_original_centres_and_kernel():
    coarse = np.full((5, 6), 300.)
    coarse[2, 2] += 9
    test = np.ones_like(coarse, dtype=bool)
    fine = bicubic(coarse, test, factor=9)
    np.testing.assert_array_equal(fine[4::9, 4::9], coarse)
    # The adjacent fine cell lies one ninth of a parent spacing away on each axis.
    weight = 1 - 2.5*(1/9)**2 + 1.5*(1/9)**3
    assert fine[23, 23] == pytest.approx(300 + 9*weight**2, abs=1e-12)
    staged = bicubic(bicubic(coarse, test), np.ones((15, 18), dtype=bool))
    assert abs(staged[23, 23] - fine[23, 23]) > .01
    coarse[1, 1] = np.nan
    test[4, 5] = False
    result = bicubic(coarse, test, factor=9)
    expected = (test & np.isfinite(coarse)).repeat(9, 0).repeat(9, 1)
    np.testing.assert_array_equal(np.isfinite(result), expected)


def test_direct_tsharp_preserves_each_810m_mean_and_masks_a_whole_incomplete_parent():
    coarse_ndvi = np.array([[.05, .15, .3], [.45, .55, .8]])
    coarse = 285 + 30*(1-coarse_ndvi)**.625
    test = np.array([[True, False, True], [False, True, False]])
    fine_ndvi = np.linspace(-.1, .9, 18*27).reshape(18, 27)
    fine_ndvi[0, 20] = np.nan
    model = fit_tsharp(coarse, coarse_ndvi, ~test)
    fine = model.predict(coarse, fine_ndvi, test, factor=9)
    for r, c in np.ndindex(test.shape):
        key = np.s_[9*r:9*r+9, 9*c:9*c+9]
        if not test[r, c] or (r, c) == (0, 2):
            assert np.isnan(fine[key]).all()
            continue
        raw = 285 + 30*(1-fine_ndvi[key])**.625
        expected = raw + (coarse[r, c] - raw.mean())
        np.testing.assert_allclose(fine[key], expected, atol=2e-13, rtol=0)
        assert abs(fine[key].mean() - coarse[r, c]) < 2e-13
        assert np.ptp(complete_mean(fine[key])[0]) > .1


def test_ninefold_scoring_uses_810m_parents_for_spread_and_class_counts():
    coarse = np.array([[300., 310., 320.]])
    test = np.array([[True, False, True]])
    pattern = np.arange(-40, 41).reshape(9, 9)/10
    ref = np.hstack([c + pattern for c in coarse[0]])
    pred = np.hstack([c - pattern + 1 for c in coarse[0]])
    mask = test.repeat(9, 0).repeat(9, 1)
    pred[~mask] = np.nan
    stats = score_block(coarse, ref, {'B1': pred}, test, factor=9)['B1']
    assert stats['scored_children'] == 162
    assert stats['parent_max_abs_K'] == pytest.approx(1.)
    assert stats['within_parent_sd_K'] == pytest.approx(pattern.std())
    assert stats['anomaly_correlation'] == pytest.approx(-1.)
    assert stats['rmse_K'] == pytest.approx(np.sqrt(np.mean((1-2*pattern)**2)))
    labels = np.full_like(ref, LABELS.index('vegetation'), dtype=int)
    labels[::3, ::3] = LABELS.index('built_up')
    rows = block_scores(labels, ref, {'B1': pred}, mask, factor=9)
    built = next(row for row in rows if row['group'] == 'built_up')
    assert (built['children'], built['parents']) == (18, 2)
    assert next(row for row in rows if row['group'] == 'all')['rmse_K'] == pytest.approx(stats['rmse_K'])


@pytest.mark.parametrize('factor', [0, -1, True, 3.5])
def test_invalid_factor_is_rejected_even_for_empty_predictions(factor):
    with pytest.raises(ValueError, match='factor'):
        bicubic(np.full((1, 1), np.nan), np.zeros((1, 1), dtype=bool), factor=factor)

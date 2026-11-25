import numpy as np
import pytest

from multan_thermal.scoring import score_block


def test_parent_spread_removes_level_but_preserves_misplaced_contrasts():
    coarse = np.array([[300., 320.]])
    pattern = np.arange(-4., 5.).reshape(3, 3)
    reference = np.hstack([300 + pattern, 320 + pattern])
    wrong = np.hstack([301 - 2*pattern, 321 - 2*pattern])
    result = score_block(coarse, reference, {'model': wrong}, np.ones_like(coarse, bool))
    stats = result['model']
    expected_var = 60/9
    assert result['Reference']['within_parent_sd_K'] == pytest.approx(np.sqrt(expected_var))
    assert stats['spread_ratio'] == pytest.approx(2)
    assert stats['anomaly_correlation'] == pytest.approx(-1)
    assert stats['bias_K'] == pytest.approx(1)
    assert stats['rmse_K'] == pytest.approx(np.sqrt(61))
    assert stats['mae_K'] == pytest.approx(np.abs(1 - 3*pattern).mean())
    assert stats['r2'] == pytest.approx(1 - 61/(100 + expected_var))
    assert stats['parent_max_abs_K'] == stats['parent_mean_abs_K'] == 1
    np.testing.assert_allclose(stats['anomaly_p02_p98_K'], [-8, 8])


def test_reference_can_extend_outside_fold_but_all_predictions_must_match():
    parent = np.array([[300., 310.]])
    test = np.array([[True, False]])
    truth = parent.repeat(3, axis=1).repeat(3, axis=0)
    predicted = truth.copy()
    predicted[:, 3:] = np.nan
    stats = score_block(parent, truth, {'M1': predicted}, test)['M1']
    assert stats['scored_children'] == 9 and stats['rmse_K'] == 0
    assert stats['spread_ratio'] is None and stats['r2'] is None and stats['anomaly_correlation'] is None
    with pytest.raises(ValueError, match='footprint'):
        score_block(parent, truth, {'M1': truth}, test)
    predicted[0, 0] = np.nan
    with pytest.raises(ValueError, match='footprint'):
        score_block(parent, truth, {'M1': predicted}, test)
    truth[0, 0] = np.nan
    with pytest.raises(ValueError, match='Missing children'):
        score_block(parent, truth, {}, test)

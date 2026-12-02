import numpy as np
import pytest

from multan_thermal.paired_bootstrap import crossed_bootstrap, decision


def test_crossed_draws_keep_paired_scores_and_repeated_geography():
    # The two dates have different support and different numbers of eligible blocks.
    first = np.array([[1., 5., 9.], [8., np.nan, np.nan]])
    values = np.stack((first, -2 * first), axis=-1)
    replicates, seed = 320, 14
    daily, draws = crossed_bootstrap(values, replicates, seed)
    np.testing.assert_allclose(daily, [[5, -10], [8, -16]])
    assert daily[:, 0].mean() == 6.5

    rng = np.random.Generator(np.random.PCG64(seed))
    dates = rng.integers(2, size=(replicates, 2))
    blocks = rng.integers(3, size=(replicates, 3))
    expected = []
    for sampled_dates, sampled_blocks in zip(dates, blocks):
        means = []
        for date in sampled_dates:
            observed = [first[date, b] for b in sampled_blocks if np.isfinite(first[date, b])]
            if observed:
                means.append(sum(observed) / len(observed))
        if len(means) == len(sampled_dates):
            expected.append(sum(means) / len(means))
    assert 0 < len(draws) == len(expected) < replicates
    np.testing.assert_allclose(draws[:, 0], expected)
    np.testing.assert_allclose(draws[:, 1], -2 * np.array(expected))


def test_complete_support_preserves_constant_paired_offset():
    base = np.array([[0., 4., 9.], [2., -4., 12.]])
    daily, draws = crossed_bootstrap(np.stack((base, base + 10), axis=-1), 100, 42)
    assert len(draws) == 100
    np.testing.assert_allclose(draws[:, 1] - draws[:, 0], 10)
    np.testing.assert_allclose(daily[:, 1] - daily[:, 0], 10)


@pytest.mark.parametrize("values", [
    [[[1., np.nan]]], [[[np.inf, 2.]]], [[[np.nan]], [[1.]]], [[[1.], [np.nan]]],
])
def test_invalid_support_is_rejected(values):
    with pytest.raises(ValueError):
        crossed_bootstrap(values, 10)


@pytest.mark.parametrize("interval, result", [
    ((0.11, 0.3), ("forest", "forest_gain_exceeds_margin")),
    ((-0.3, -0.11), ("comparator", "comparator_gain_exceeds_margin")),
    ((0.02, 0.2), ("forest", "interval_reaches_practical_threshold")),
    ((-0.04, 0.04), ("unresolved", "both_gains_at_margin_ruled_out")),
    ((0.0, 0.03), ("unresolved", "both_gains_at_margin_ruled_out")),
    ((-0.1, 0.0), ("unresolved", "interval_reaches_practical_threshold")),
    ((0.1, 0.2), ("forest", "interval_reaches_practical_threshold")),
])
def test_interval_direction_and_practical_size(interval, result):
    assert decision(*interval) == result

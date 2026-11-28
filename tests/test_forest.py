import numpy as np
import pytest
from sklearn.ensemble import RandomForestRegressor

from multan_thermal.forest import LEAF_SIZES, UnsupportedFold, fit_forest_fold
from multan_thermal.predictors import features


@pytest.fixture(scope='module')
def scene():
    """Five widely separated blocks, a buffer neighbour and a sparse sliver."""
    rng = np.random.default_rng(204)
    shape = (189, 186)
    patches = [(0, 0), (0, 1), (0, 5), (5, 0), (5, 5), (8, 8), (7, 8)]
    eligible = np.zeros(shape, bool)
    parents = np.full((7, *shape), np.nan)
    children = np.full((7, 3*shape[0], 3*shape[1]), np.nan)
    temperature = np.full(shape, np.nan)
    for key in patches:
        r, c = (21*i for i in key)
        height = 1 if key == (7, 8) else 10
        width = 1 if height == 1 else 10
        block = np.s_[r:r+height, c:c+width]
        eligible[block] = True
        # Within-parent variation plus differences among parent spectra.
        coarse_bands = rng.uniform(.04, .55, (5, height, width))
        fine_bands = coarse_bands.repeat(3, 1).repeat(3, 2)
        fine_bands *= rng.uniform(.7, 1.3, fine_bands.shape)
        parent_bands = fine_bands.reshape(5, height, 3, width, 3).mean(axis=(2, 4))
        x = features(parent_bands)
        parents[:, r:r+height, c:c+width] = x
        children[:, 3*r:3*(r+height), 3*c:3*(c+width)] = features(fine_bands)
        temperature[block] = 295 + 25*x[2] - 7*x[3] + 3*x[6]**2
    return temperature, parents, children, eligible


@pytest.fixture(scope='module')
def fitted(scene):
    t, x, _, eligible = scene
    return fit_forest_fold(t, x, eligible, (0, 0))


def test_tunes_only_on_qualifying_blocks_and_refits_on_all_outer_training(scene, fitted):
    t, x, _, eligible = scene
    expected_blocks = {(0, 5), (5, 0), (5, 5), (8, 8)}
    for leaf in LEAF_SIZES:
        assert set(fitted.inner_rmse_K[leaf]) == expected_blocks
    means = {k: np.mean(list(scores.values())) for k, scores in fitted.inner_rmse_K.items()}
    assert fitted.estimator.min_samples_leaf == min(LEAF_SIZES, key=means.get)
    assert fitted.fold.test.sum() == 100 and fitted.fold.buffer.sum() == 100
    assert fitted.fold.train.sum() == 401
    # Independently reconstruct inner fold (5,5) from rectangle-edge distances.
    rows, cols = np.indices(t.shape)
    dr = np.maximum(0, np.maximum(105 - (rows+1), rows-126))
    dc = np.maximum(0, np.maximum(105 - (cols+1), cols-126))
    outer_train = eligible & ~((rows < 21) & (cols < 42))
    inner_train = outer_train & (np.hypot(dr, dc)*270 >= 22140)
    inner_test = outer_train & (rows//21 == 5) & (cols//21 == 5)
    for leaf in LEAF_SIZES:
        params = fitted.estimator.get_params()
        params['min_samples_leaf'] = leaf
        independent = RandomForestRegressor(**params).fit(x[:, inner_train].T, t[inner_train])
        delta = independent.predict(x[:, inner_test].T) - t[inner_test]
        assert fitted.inner_rmse_K[leaf][5, 5] == pytest.approx(np.sqrt(np.mean(delta**2)), abs=1e-12)
    refit = RandomForestRegressor(**fitted.estimator.get_params()).fit(x[:, outer_train].T, t[outer_train])
    np.testing.assert_array_equal(refit.predict(x[:, eligible].T), fitted.estimator.predict(x[:, eligible].T))


def test_changing_outer_test_and_buffer_does_not_change_scores_or_fitted_predictions(scene, fitted):
    t, x, _, eligible = scene
    changed_t, changed_x = t.copy(), x.copy()
    outside = fitted.fold.test | fitted.fold.buffer
    changed_t[outside] += np.linspace(20., 70., outside.sum())
    changed_x[:, outside] *= .6
    other = fit_forest_fold(changed_t, changed_x, eligible, (0, 0))
    assert other.inner_rmse_K == fitted.inner_rmse_K
    assert other.estimator.min_samples_leaf == fitted.estimator.min_samples_leaf
    np.testing.assert_array_equal(other.estimator.predict(x[:, eligible].T),
                                  fitted.estimator.predict(x[:, eligible].T))


def test_outer_parent_means_contrasts_and_local_temperature_shift(scene, fitted):
    t, _, children, _ = scene
    pred = fitted.predict(t, children)
    np.testing.assert_array_equal(np.isfinite(pred), fitted.fold.test_children)
    raw = fitted.estimator.predict(children[:, :30, :30].reshape(7, -1).T).reshape(30, 30)
    groups = pred[:30, :30].reshape(10, 3, 10, 3)
    np.testing.assert_allclose(groups.mean(axis=(1, 3)), t[:10, :10], rtol=0, atol=1e-12)
    shifts = groups - raw.reshape(10, 3, 10, 3)
    assert np.max(np.ptp(raw.reshape(10, 3, 10, 3), axis=(1, 3))) > 1.
    np.testing.assert_allclose(np.ptp(shifts, axis=(1, 3)), 0, atol=1e-12)
    changed = t.copy()
    changed[2, 4] += 10.
    delta = fitted.predict(changed, children)[:30, :30] - pred[:30, :30]
    expected = np.zeros_like(delta)
    expected[6:9, 12:15] = 10.
    np.testing.assert_allclose(delta, expected, atol=1e-12, rtol=0)


def test_missing_child_and_parent_suppress_only_their_groups(scene, fitted):
    t, _, children, _ = scene
    fine = children.copy()
    fine[4, 1, 5] = -9999
    fine[0, 7, 8] = np.inf
    observed = t.copy()
    observed[5, 7] = np.nan
    expected = fitted.fold.test.copy()
    expected[0, 1] = expected[2, 2] = expected[5, 7] = False
    np.testing.assert_array_equal(np.isfinite(fitted.predict(observed, fine)), expected.repeat(3, 0).repeat(3, 1))


def test_unsupported_inner_and_outer_folds_do_not_fit(scene, monkeypatch):
    t, x, _, eligible = scene
    def unexpected_fit(*args, **kwargs):
        raise AssertionError('Unsupported folds must not fit a tree')
    monkeypatch.setattr(RandomForestRegressor, 'fit', unexpected_fit)
    with pytest.raises(UnsupportedFold, match='small_test_block'):
        fit_forest_fold(t, x, eligible, (7, 8))
    # The outer fold has two full training blocks but each inner fit has only one.
    fewer = eligible.copy()
    fewer[105:, 105:] = False
    with pytest.raises(UnsupportedFold, match='few_tuning_blocks'):
        fit_forest_fold(t, x, fewer, (0, 0))
    with pytest.raises(UnsupportedFold, match='no eligible'):
        fit_forest_fold(t, x, fewer, (4, 4))


def test_exact_tie_and_input_checks(scene):
    t, x, _, eligible = scene
    constant = np.where(eligible, 300., np.nan)
    tied = fit_forest_fold(constant, x, eligible, (0, 0))
    assert tied.estimator.min_samples_leaf == 10
    assert all(v == 0. for scores in tied.inner_rmse_K.values() for v in scores.values())
    missing = t.copy()
    missing[0, 0] = -9999.
    with pytest.raises(ValueError, match='valid coarse'):
        fit_forest_fold(missing, x, eligible, (0, 0))
    with pytest.raises(ValueError, match='seven predictor'):
        fit_forest_fold(t, x[1:], eligible, (0, 0))
    with pytest.raises(ValueError, match='frozen parent grid'):
        fit_forest_fold(t[:-1], x, eligible, (0, 0))


def test_shared_inner_fit_matches_both_independently_buffered_directions(scene):
    from multan_thermal.spatial import iter_block_folds
    from multan_thermal.tune_evaluation import fit_pair

    t, x, _, eligible = scene
    folds = {f.block_id: f for f in iter_block_folds(eligible, block_parents=21, buffer_m=22140)}
    a, b = (0, 0), (5, 5)
    scores = fit_pair((a, b), [(a, b), (b, a)], folds, t, x)
    assert len(scores) == 2*len(LEAF_SIZES)
    for outer, inner in [(a, b), (b, a)]:
        direct = fit_forest_fold(t, x, eligible, outer)
        for r, c, ir, ic, leaf, value in scores:
            if (r, c) == outer:
                assert (ir, ic) == inner
                assert value == direct.inner_rmse_K[leaf][inner]

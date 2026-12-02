import numpy as np

from multan_thermal.evaluation_transfer import build_parent_inputs, transfer_predictions
from multan_thermal.forest import _forest
from multan_thermal.spatial import iter_block_folds


def test_complete_footprints_and_seven_features_from_mean_reflectance():
    rng = np.random.default_rng(9)
    reflectance = rng.uniform(.02, .7, (5, 9, 18))
    temperature = np.arange(18.).reshape(3, 6) + 280
    eligible = np.ones_like(temperature, dtype=bool)
    eligible[2, 5] = False
    coarse, cube = build_parent_inputs(temperature, eligible, reflectance)
    b, g, r, n, s = reflectance[:, :, :9].mean(axis=(1, 2))
    np.testing.assert_allclose(cube[:, 0, 0], [r, n, s, (n-r)/(n+r), (s-n)/(s+n),
                                               (g-s)/(g+s), (s+r-n-b)/(s+r+n+b)])
    np.testing.assert_allclose(coarse[0, 0], temperature[:, :3].mean())
    assert np.isnan(coarse[0, 1]) and np.isnan(cube[:, 0, 1]).all()


def test_direct_forest_transfers_training_fit_and_reconciles_each_target():
    rng = np.random.default_rng(1)
    cube = rng.uniform(.01, .8, (7, 5, 6))
    coarse = 282 + 50 * cube[0]
    folds = iter_block_folds(np.ones((5, 6), bool), block_parents=2, buffer_m=810, parent_size_m=810)
    fold = next(f for f in folds if f.block_id == (0, 1))
    targets = {f: rng.uniform(.01, .8, (7, 5 * f, 6 * f)) for f in (3, 9)}
    expected_model = _forest(3).fit(cube[:, fold.train].T, coarse[fold.train])
    # Buffer observations and held-out coarse predictors must never affect the fitted forest.
    coarse[fold.buffer] += 200
    cube[:, ~fold.train] = .95
    fields = transfer_predictions(coarse, cube, targets, {fold.block_id: fold}, {fold.block_id: 3},
                                  2, fold.test)
    for factor, fine in targets.items():
        forest = fields[factor]["M1"]
        np.testing.assert_array_equal(np.isfinite(forest), np.kron(fold.test, np.ones((factor, factor), bool)))
        for r, c in zip(*np.where(fold.test)):
            win = np.s_[r*factor:(r+1)*factor, c*factor:(c+1)*factor]
            raw = expected_model.predict(fine[:, win[0], win[1]].reshape(7, -1).T).reshape(factor, factor)
            np.testing.assert_allclose(forest[win], raw - raw.mean() + coarse[r, c], rtol=0, atol=2e-13)

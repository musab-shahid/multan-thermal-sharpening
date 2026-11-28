"""M1: date-specific 270 m random-forest regression with buffered inner tuning."""

from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from sklearn.ensemble import RandomForestRegressor

from .baselines import _children, _mask, _temperature, correct_parent_means
from .predictors import FEATURES
from .spatial import SpatialFold
from .support import SupportRule, iter_checked_folds

GEOMETRY = Path(__file__).resolve().parents[1] / 'design/spatial_geometry.json'
LEAF_SIZES = (10, 3)  # First entry wins an exact tie.
TREES = 64
SEED = 42


def _feature_cube(values, shape):
    cube = np.asarray(values, dtype=np.float64)
    if cube.shape != (len(FEATURES), *shape):
        raise ValueError(f'Expected seven predictor bands in project order on grid {shape}')
    valid = (np.isfinite(cube) & (cube != -9999)).all(axis=0)
    return cube, valid


def _forest(leaf_size):
    return RandomForestRegressor(n_estimators=TREES, min_samples_leaf=leaf_size,
                                 max_features=1.0, bootstrap=True, random_state=SEED,
                                 criterion='squared_error', n_jobs=1)


class UnsupportedFold(ValueError):
    """A fold excluded from the common scoring footprint by the frozen support rule."""


@dataclass
class FittedForestFold:
    fold: SpatialFold
    estimator: RandomForestRegressor
    # Each candidate retains its block scores in kelvin, before averaging across blocks.
    inner_rmse_K: dict[int, dict[tuple[int, int], float]]

    def predict(self, coarse_temperature, fine_features):
        """Sharpen only this outer test block, requiring all nine children per parent."""
        coarse = _temperature(coarse_temperature)
        if coarse.shape != self.fold.test.shape:
            raise ValueError('Prediction parents must use the fitted outer grid')
        shape = (3*coarse.shape[0], 3*coarse.shape[1])
        cube, valid = _feature_cube(fine_features, shape)
        use = valid & _children(self.fold.test & np.isfinite(coarse))
        raw = np.full(shape, np.nan)
        if use.any():
            raw[use] = self.estimator.predict(cube[:, use].T)
        return correct_parent_means(raw, coarse, self.fold.test)


def fit_forest_fold(coarse_temperature, coarse_features, eligible_parents, block_id):
    """Tune and fit one date and one outer fold on the project's frozen grid.

    Pass band-first reflectance and index arrays in FEATURES order. eligible_parents
    is the shared complete-parent mask, already checked against child predictor
    coverage by the caller. No fine temperature or fine predictor is used in tuning.
    """
    cfg = json.loads(GEOMETRY.read_text(encoding='utf-8'))
    grid = cfg['analysis_grid']
    shape = (grid['height_parents'], grid['width_parents'])
    coarse = _temperature(coarse_temperature)
    if coarse.shape != shape:
        raise ValueError(f'Expected the frozen parent grid of shape {shape}')
    cube, valid = _feature_cube(coarse_features, shape)
    eligible = _mask(eligible_parents, shape)
    if (eligible & ~(valid & np.isfinite(coarse))).any():
        raise ValueError('Eligible parents must have valid coarse temperature and all predictors')
    rule = SupportRule(**cfg['support_rule'])
    args = (cfg['block_parents'], cfg['buffer_m'], grid['parent_size_m'], rule)
    outer_rows = iter_checked_folds(eligible, *args)
    match = next((entry for entry in outer_rows if entry[0].block_id == block_id), None)
    if match is None:
        raise UnsupportedFold(f'Block {block_id} has no eligible test parents')
    outer, _, failures = match
    if failures:
        raise UnsupportedFold(f'Block {block_id}: {", ".join(failures)}')
    inner = [fold for fold, _, failures in iter_checked_folds(outer.train, *args) if not failures]
    if len(inner) < rule.min_inner_folds:
        raise UnsupportedFold(f'Block {block_id}: few_tuning_blocks ({len(inner)})')

    scores = {leaf: {} for leaf in LEAF_SIZES}
    for fold in inner:
        x_train, y_train = cube[:, fold.train].T, coarse[fold.train]
        x_test, y_test = cube[:, fold.test].T, coarse[fold.test]
        for leaf in LEAF_SIZES:
            forest = _forest(leaf).fit(x_train, y_train)
            errors = forest.predict(x_test) - y_test
            scores[leaf][fold.block_id] = float(np.sqrt(np.mean(errors**2)))
    return refit_forest_fold(coarse, cube, outer, scores)


def refit_forest_fold(coarse, cube, outer, scores):
    """Select by equal inner-block mean RMSE, then fit exactly the outer training parents."""
    best = min(LEAF_SIZES, key=lambda leaf: np.mean(list(scores[leaf].values())))
    final = _forest(best).fit(cube[:, outer.train].T, coarse[outer.train])
    return FittedForestFold(outer, final, scores)

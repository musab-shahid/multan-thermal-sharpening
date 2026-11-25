"""Paired diagnostics on complete test parents and their children."""

import numpy as np

from .aggregation import grid_factor


def child_groups(field, test, *, factor=3):
    """Return one row of children per test parent in raster order."""
    factor = grid_factor(factor)
    h, w = test.shape
    if field.shape != (factor*h, factor*w):
        raise ValueError('Fine grid dimensions must match the parent grid and scale factor')
    groups = field.reshape(h, factor, w, factor).transpose(0, 2, 1, 3)[test].reshape(-1, factor**2)
    if not groups.size or not np.isfinite(groups).all():
        raise ValueError('Missing children on the expected scoring footprint')
    return groups


def score_block(coarse, reference, predictions, test, *, factor=3):
    factor = grid_factor(factor)
    coarse_values = coarse[test]
    if not np.isfinite(coarse_values).all():
        raise ValueError('Missing coarse input on the scoring footprint')
    expected = test.repeat(factor, axis=0).repeat(factor, axis=1)
    truth = child_groups(reference, test, factor=factor)
    target_detail = truth - truth.mean(axis=1, keepdims=True)
    observed_sd = float(np.sqrt(np.mean(target_detail**2)))
    total_var = float(np.var(truth))
    summary = {}
    for method, field in [('Reference', reference), *predictions.items()]:
        if method != 'Reference' and not np.array_equal(np.isfinite(field), expected):
            raise ValueError(f'{method} output disagrees with the expected scoring footprint')
        groups = child_groups(field, test, factor=factor)
        means = groups.mean(axis=1)
        detail = groups - means[:, None]
        sd = float(np.sqrt(np.mean(detail**2)))
        discrepancy = np.abs(means - coarse_values)
        entry = dict(scored_children=int(groups.size), within_parent_sd_K=sd,
                     temperature_p02_p98_K=np.percentile(groups, [2, 98]).tolist(),
                     anomaly_p02_p98_K=np.percentile(detail, [2, 98]).tolist(),
                     parent_mean_abs_K=float(discrepancy.mean()), parent_max_abs_K=float(discrepancy.max()))
        if method != 'Reference':
            error = groups - truth
            mse = float(np.mean(error**2))
            entry.update(rmse_K=float(np.sqrt(mse)), mae_K=float(np.mean(np.abs(error))),
                         bias_K=float(error.mean()), r2=1-mse/total_var if total_var else None,
                         spread_ratio=sd/observed_sd if observed_sd else None,
                         anomaly_correlation=float(np.corrcoef(detail.ravel(), target_detail.ravel())[0, 1])
                         if sd and observed_sd else None)
        summary[method] = entry
    return summary

"""Area fractions and exclusive ESA WorldCover reporting classes."""

from pathlib import Path

import numpy as np

from .aggregation import grid_factor

ROOT = Path(__file__).resolve().parents[1]
GROUPS = {'built_up': (50,), 'vegetation': (10, 20, 30, 40, 90, 95, 100),
          'bare_sparse': (60,), 'water': (80,), 'other': (70,)}
FRACTIONS = (*GROUPS, 'unknown')
LABELS = (*GROUPS, 'mixed', 'unmapped')
TOL = 1e-6
DOMINANCE = .75


def classify(fractions):
    f = np.asarray(fractions)
    if f.ndim != 3 or f.shape[0] != len(FRACTIONS):
        raise ValueError('Expected six fraction layers on one grid')
    if not np.isfinite(f).all() or np.any((f < -TOL) | (f > 1+TOL)):
        raise ValueError('Invalid class fraction')
    if not np.allclose(f.sum(axis=0, dtype=np.float64), 1, rtol=0, atol=TOL):
        raise ValueError('Mapped and unknown fractions must sum to one')
    dominant = np.argmax(f[:-1], axis=0).astype(np.uint8)
    dominant[f[:-1].max(axis=0) < DOMINANCE-TOL] = LABELS.index('mixed')
    dominant[f[-1] > TOL] = LABELS.index('unmapped')
    return dominant


def parent_fractions(fine):
    n, h, w = fine.shape
    if n != len(FRACTIONS) or h % 3 or w % 3:
        raise ValueError('Expected six bands and a complete, nested 3 by 3 lattice')
    return fine.reshape(n, h//3, 3, w//3, 3).mean(axis=(2, 4), dtype=np.float64)


def block_scores(labels, reference, predictions, mask, *, factor=3):
    """Summarize one whole-parent-aligned block on one date, in the common mask."""
    factor = grid_factor(factor)
    if (labels.shape != reference.shape or mask.shape != reference.shape or mask.dtype != bool
            or any(size % factor for size in mask.shape) or not np.isin(labels, range(len(LABELS))).all()):
        raise ValueError('Expected aligned class labels, reference and boolean child mask')
    if not np.isfinite(reference[mask]).all():
        raise ValueError('Missing reference on the expected scoring footprint')
    for name, field in predictions.items():
        if not np.array_equal(np.isfinite(field), mask):
            raise ValueError(f'{name} does not match the scoring footprint')
    rows = []
    for i, label in enumerate((*LABELS, 'all')):
        use = mask if label == 'all' else mask & (labels == i)
        n = int(use.sum())
        parents = use.reshape(use.shape[0]//factor, factor, use.shape[1]//factor, factor).any(axis=(1, 3))
        truth = reference[use]
        var = float(np.var(truth)) if n else 0.
        for name, field in predictions.items():
            entry = dict(group=label, method=name, children=n, parents=int(parents.sum()),
                         blocks=int(n > 0), dates=int(n > 0), sparse=0 < n < 10,
                         rmse_K=None, mae_K=None, bias_K=None, r2=None)
            if n:
                error = field[use] - truth
                mse = float(np.mean(error**2))
                entry.update(rmse_K=float(np.sqrt(mse)), mae_K=float(np.mean(np.abs(error))),
                             bias_K=float(error.mean()), r2=1-mse/var if var else None)
            rows.append(entry)
    return rows

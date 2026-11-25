"""Construct nested Landsat temperature grids using complete, aligned groups of cells."""

from numbers import Integral

import numpy as np

SCALE_K = 0.00341802
OFFSET_K = 149.0


def landsat_valid(dn, qa_pixel, qa_radsat):
    """Retain valid Collection 2 ST DNs, clear QA bits 0-5 and unsaturated cells."""
    return (dn >= 293) & (dn <= 65535) & ((qa_pixel & 63) == 0) & (qa_radsat == 0)


def grid_factor(factor):
    """Return the positive number of target cells per parent along each axis."""
    if isinstance(factor, bool) or not isinstance(factor, Integral) or factor < 1:
        raise ValueError('Grid factor must be a positive whole number')
    return int(factor)


def complete_mean(values, *, factor=3):
    """Average complete aligned square groups and return their finite counts."""
    factor = grid_factor(factor)
    values = np.asarray(values, dtype=np.float64)
    if values.ndim != 2 or 0 in values.shape or any(size % factor for size in values.shape):
        raise ValueError('Expected a nonempty 2D raster divisible by the grid factor')
    height, width = values.shape
    groups = values.reshape(height // factor, factor, width // factor, factor)
    finite = np.isfinite(groups)
    children = factor**2
    counts = finite.sum(axis=(1, 3), dtype=np.min_scalar_type(children))
    means = np.full(counts.shape, np.nan)
    sums = np.sum(groups, axis=(1, 3), where=finite)
    np.divide(sums, children, out=means, where=counts == children)
    return means, counts

"""Construct nested Landsat temperature grids using complete, aligned groups of cells."""

import numpy as np

SCALE_K = 0.00341802
OFFSET_K = 149.0


def landsat_valid(dn, qa_pixel, qa_radsat):
    """Retain valid Collection 2 ST DNs, clear QA bits 0-5 and unsaturated cells."""
    return (dn >= 293) & (dn <= 65535) & ((qa_pixel & 63) == 0) & (qa_radsat == 0)


def complete_mean(values):
    """Average aligned 3 by 3 groups with full coverage, also return finite counts."""
    values = np.asarray(values, dtype=np.float64)
    if values.ndim != 2 or 0 in values.shape or any(size % 3 for size in values.shape):
        raise ValueError('Expected a nonempty 2D raster whose dimensions are divisible by three')
    height, width = values.shape
    groups = values.reshape(height // 3, 3, width // 3, 3)
    finite = np.isfinite(groups)
    counts = finite.sum(axis=(1, 3), dtype=np.uint8)
    means = np.full(counts.shape, np.nan)
    sums = np.sum(groups, axis=(1, 3), where=finite)
    np.divide(sums, 9, out=means, where=counts == 9)
    return means, counts

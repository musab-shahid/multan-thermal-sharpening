"""Buffered leave-one-block-out folds on a fixed, projected Landsat parent grid."""

from dataclasses import dataclass
from numbers import Integral, Real

import numpy as np


@dataclass(frozen=True)
class SpatialFold:
    """Zero-based geographic block ID and three disjoint eligible-parent masks."""

    block_id: tuple[int, int]
    train: np.ndarray
    test: np.ndarray
    buffer: np.ndarray

    @property
    def test_children(self):
        """The 90 m scoring mask when the parent grid is 270 m."""
        return self.test.repeat(3, axis=0).repeat(3, axis=1)


def iter_block_folds(eligible, *, block_parents, buffer_m, parent_size_m=270):
    """Hold out one occupied square block at a time, ordered north–south, west–east.

    eligible is a 2D boolean array on the full common study grid. Block IDs count
    from its upper-left edge. Use the same origin, extent and cell size for all
    dates. block_parents is the side length in whole parent cells. buffer_m
    is the minimum Euclidean edge-to-edge separation in projected metres.
    Ineligible cells inside a test block still contribute to its footprint.
    An occupied block with no training support yields an empty train mask.
    """
    eligible = np.asarray(eligible)
    if eligible.dtype != np.bool_ or eligible.ndim != 2 or not eligible.size:
        raise ValueError("eligible must be a nonempty 2D boolean parent mask")
    if isinstance(block_parents, bool) or not isinstance(block_parents, Integral) or block_parents < 1:
        raise ValueError("block_parents must be a positive whole number of parent cells")
    for name, value in (("parent_size_m", parent_size_m), ("buffer_m", buffer_m)):
        if isinstance(value, bool) or not isinstance(value, Real) or not np.isfinite(value):
            raise ValueError(f"{name} must be a finite distance in metres")
    if parent_size_m <= 0 or buffer_m < 0:
        raise ValueError("parent_size_m must be positive and buffer_m nonnegative")

    height, width = eligible.shape
    rows, cols = np.ogrid[:height, :width]
    for block_row, top in enumerate(range(0, height, block_parents)):
        bottom = min(top + block_parents, height)
        # [r, r+1] and [top, bottom] are closed intervals along the row axis.
        row_gap_m = np.maximum(0, np.maximum(top - (rows + 1), rows - bottom)) * parent_size_m
        for block_col, left in enumerate(range(0, width, block_parents)):
            right = min(left + block_parents, width)
            window = np.s_[top:bottom, left:right]
            if not eligible[window].any():
                continue
            test = np.zeros_like(eligible)
            test[window] = eligible[window]
            col_gap_m = np.maximum(0, np.maximum(left - (cols + 1), cols - right)) * parent_size_m
            too_close = np.hypot(row_gap_m, col_gap_m) < buffer_m
            buffer = eligible & ~test & too_close
            train = eligible & ~test & ~buffer
            yield SpatialFold((block_row, block_col), train, test, buffer)

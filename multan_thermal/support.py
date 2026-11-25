"""Count geographic training and validation support without using model scores."""

from dataclasses import dataclass

import numpy as np

from .spatial import iter_block_folds


@dataclass(frozen=True)
class SupportRule:
    min_train_parents: int = 100
    min_train_blocks: int = 2
    min_parents_per_block: int = 10
    min_inner_folds: int = 3


def iter_checked_folds(eligible, side, buffer_m, parent_size_m, rule):
    """Yield each buffered fold, its geographic support counts and failure reasons."""
    height, width = eligible.shape
    rows, cols = np.ogrid[:height, :width]
    ncols = (width + side - 1) // side
    ids = (rows // side)*ncols + cols // side
    for fold in iter_block_folds(eligible, block_parents=side, buffer_m=buffer_m, parent_size_m=parent_size_m):
        by_block = np.bincount(ids[fold.train])
        record = dict(train_parents=int(by_block.sum()), occupied_train_blocks=int((by_block > 0).sum()),
                      qualifying_train_blocks=int((by_block >= rule.min_parents_per_block).sum()),
                      test_parents=int(fold.test.sum()))
        reasons = []
        if record['test_parents'] < rule.min_parents_per_block:
            reasons.append('small_test_block')
        if record['train_parents'] < rule.min_train_parents:
            reasons.append('few_training_parents')
        if record['qualifying_train_blocks'] < rule.min_train_blocks:
            reasons.append('few_training_blocks')
        yield fold, record, reasons


def audit_layout(eligible, side, buffer_m, parent_size_m, rule):
    """Return outer/inner fold records and the supported outer-test parent mask."""
    args = (side, buffer_m, parent_size_m, rule)
    outer_rows, inner_rows = [], []
    supported = np.zeros_like(eligible)

    for outer, info, reasons in iter_checked_folds(eligible, *args):
        key = dict(block_parents=side, outer_row=outer.block_id[0], outer_col=outer.block_id[1])
        qualified = 0
        for inner, inside, failed in iter_checked_folds(outer.train, *args):
            inner_rows.append(dict(**key, inner_row=inner.block_id[0], inner_col=inner.block_id[1],
                                   **inside, supported=not failed, reasons='|'.join(failed)))
            qualified += int(not failed)
        if qualified < rule.min_inner_folds:
            reasons.append('few_tuning_blocks')
        outer_rows.append(dict(**key, **info, qualifying_inner_blocks=qualified,
                               supported=not reasons, reasons='|'.join(reasons)))
        if not reasons:
            supported |= outer.test
    return outer_rows, inner_rows, supported

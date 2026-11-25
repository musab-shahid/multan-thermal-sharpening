import numpy as np
import pytest

from multan_thermal.baselines import fit_tsharp
from multan_thermal.spatial import iter_block_folds


def test_irregular_extent_missing_parents_and_block_ids_across_dates():
    first = np.ones((5, 7), dtype=bool)
    second = first.copy()
    second[:2, :2] = False  # A whole block disappears on date two.
    second[2:4, 2] = False
    second[4, 0] = False
    for eligible in (first, second):
        folds = list(iter_block_folds(eligible, block_parents=2, buffer_m=270))
        owners = np.zeros((15, 21), dtype=int)
        seen = set()
        for fold in folds:
            block_row, block_col = fold.block_id
            assert fold.block_id not in seen
            seen.add(fold.block_id)
            row, col = np.nonzero(fold.test)
            assert row.size and (row // 2 == block_row).all() and (col // 2 == block_col).all()
            children = fold.test_children
            # Every parent, including an edge parent, has zero or nine scoring children.
            np.testing.assert_array_equal(children.reshape(5, 3, 7, 3).sum(axis=(1, 3)), 9*fold.test)
            owners += children
            np.testing.assert_array_equal(
                fold.train.astype(int) + fold.test + fold.buffer, eligible.astype(int))
        assert len(seen) == (12 if eligible is first else 11)
        assert (2, 3) in seen  # Clipped south-east block retains its ID on both dates.
        np.testing.assert_array_equal(owners, np.kron(eligible, np.ones((3, 3), dtype=int)))


def test_hand_counted_central_fold_and_inclusive_minimum_gap():
    folds = list(iter_block_folds(np.ones((9, 9), bool), block_parents=3, buffer_m=270))
    central = next(f for f in folds if f.block_id == (1, 1))
    # The test rectangle is rows 3..5, columns 3..5. Only the touching ring is too close.
    assert (central.test.sum(), central.buffer.sum(), central.train.sum()) == (9, 16, 56)
    assert central.buffer[2, 2] and central.buffer[2, 4]
    assert central.train[1, 4]  # One clear parent width of 270 m.
    assert central.test_children.sum() == 81


def test_diagonal_gap_uses_euclidean_distance_to_the_whole_block():
    eligible = np.ones((12, 12), bool)
    eligible[4:8, 4:8] = False
    eligible[7, 7] = True  # The opposite corner of the block remains protected.
    for buffer_m in (300, 400):
        fold = next(f for f in iter_block_folds(eligible, block_parents=4, buffer_m=buffer_m)
                    if f.block_id == (1, 1))
        assert fold.buffer[3, 3]  # Touches masked NW corner of the test block.
        assert fold.buffer[2, 5]  # 270 m along a single axis.
        assert fold.train[2, 2] == (buffer_m == 300)  # sqrt(2) * 270 m.


def test_every_training_decision_against_independent_polygon_geometry():
    from shapely.geometry import box

    eligible = np.ones((7, 11), bool)
    eligible[::2, ::3] = False
    size = 90.
    gap = 134.
    # Rectangles are expressed in projected coordinates, with north at the top.
    def rectangle(top, left, bottom, right):
        return box(135375 + left*size, 3366885 - bottom*size,
                   135375 + right*size, 3366885 - top*size)

    cells = {(r, c): rectangle(r, c, r+1, c+1) for r, c in zip(*np.nonzero(eligible))}
    for fold in iter_block_folds(eligible, block_parents=3, buffer_m=gap, parent_size_m=size):
        br, bc = fold.block_id
        block = rectangle(3*br, 3*bc, min(3*br+3, 7), min(3*bc+3, 11))
        for (r, c), cell in cells.items():
            assert fold.test[r, c] == block.covers(cell)
            assert fold.train[r, c] == (not block.covers(cell) and cell.distance(block) >= gap)


def test_empty_support_is_visible_and_zero_buffer_only_removes_test_parents():
    eligible = np.ones((4, 6), bool)
    eligible[1, 5] = False
    for fold in iter_block_folds(eligible, block_parents=2, buffer_m=0):
        assert not fold.buffer.any()
        np.testing.assert_array_equal(fold.train, eligible & ~fold.test)
    for fold in iter_block_folds(eligible, block_parents=2, buffer_m=10000):
        assert fold.test.any() and not fold.train.any()
    single, = iter_block_folds(eligible, block_parents=10, buffer_m=270)
    assert not single.train.any() and not single.buffer.any()
    assert list(iter_block_folds(~np.ones((2, 2), bool), block_parents=2, buffer_m=1)) == []


def test_fold_masks_with_tsharp_and_training_only_inner_splits():
    shape = (12, 13)
    eligible = np.ones(shape, bool)
    outer = next(f for f in iter_block_folds(eligible, block_parents=4, buffer_m=270)
                 if f.block_id == (1, 1))
    for inner in iter_block_folds(outer.train, block_parents=4, buffer_m=270):
        assert not ((inner.train | inner.test | inner.buffer) & ~outer.train).any()
    ndvi = np.linspace(0, .9, eligible.size).reshape(shape)
    observed = 290 + 17*(1-ndvi)**.625
    model = fit_tsharp(observed, ndvi, outer.train)
    observed[outer.test | outer.buffer] += 5.
    assert fit_tsharp(observed, ndvi, outer.train) == model
    predicted = model.predict(observed, ndvi.repeat(3, 0).repeat(3, 1), outer.test)
    np.testing.assert_array_equal(np.isfinite(predicted), outer.test_children)
    np.testing.assert_allclose(predicted[outer.test_children], np.repeat(
        np.repeat(observed, 3, axis=0), 3, axis=1)[outer.test_children], rtol=0, atol=1e-12)


@pytest.mark.parametrize('kwargs', [
    {'eligible': np.ones((2, 2), int)}, {'eligible': np.ones(3, bool)},
    {'eligible': np.empty((0, 2), bool)}, {'block_parents': 1.5}, {'block_parents': 0},
    {'block_parents': True}, {'buffer_m': -1}, {'buffer_m': np.nan}, {'parent_size_m': 0},
    {'parent_size_m': np.inf},
])
def test_reject_invalid_geometry(kwargs):
    args = dict(eligible=np.ones((2, 4), bool), block_parents=2, buffer_m=270)
    args.update(kwargs)
    with pytest.raises(ValueError):
        list(iter_block_folds(**args))

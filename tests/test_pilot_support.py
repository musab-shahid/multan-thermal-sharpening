import numpy as np
import pytest

from multan_thermal.pilot_support import fit_plane
from multan_thermal.spatial import iter_block_folds
from multan_thermal.support import SupportRule, audit_layout


def test_plane_recovers_signed_east_and_north_slopes_with_a_hole():
    row, x = np.indices((4, 5))
    y = -row
    field = 5 + .25*x - .125*y
    field[0, 1] = np.nan
    beta, trend, remainder = fit_plane(field, x, y)
    np.testing.assert_allclose(beta, [5, .25, -.125], atol=1e-12)
    np.testing.assert_allclose(trend, field, atol=1e-12)
    assert np.isnan(remainder[0, 1])
    np.testing.assert_allclose(remainder[np.isfinite(field)], 0, atol=1e-12)
    with pytest.raises(ValueError, match='span a plane'):
        fit_plane(field[:1], x[:1], y[:1])


def test_nested_counts_with_missing_cells_match_manual_empty_buffer_layout():
    # Four 2x2 blocks with 4, 4, 4 and 1 parents, respectively.
    eligible = np.ones((4, 4), bool)
    eligible[2:, 2:] = False
    eligible[2, 2] = True
    rule = SupportRule(min_train_parents=4, min_train_blocks=1, min_parents_per_block=4, min_inner_folds=2)
    outer, inner, supported = audit_layout(eligible, 2, 0, 270, rule)
    assert len(outer) == 4 and len(inner) == 12
    expected = eligible.copy()
    expected[2:, 2:] = False
    np.testing.assert_array_equal(supported, expected)
    assert [o['qualifying_inner_blocks'] for o in outer] == [2, 2, 2, 3]
    assert [o['qualifying_train_blocks'] for o in outer] == [2, 2, 2, 3]
    assert outer[-1]['reasons'] == 'small_test_block'
    example = next(i for i in inner if (i['outer_row'], i['outer_col'], i['inner_row'], i['inner_col']) == (0, 0, 0, 1))
    assert example['supported'] and (example['train_parents'], example['qualifying_train_blocks']) == (5, 1)


def test_inner_audit_uses_outer_training_mask_and_full_buffer():
    eligible = np.ones((9, 12), bool)
    rule = SupportRule(min_train_parents=4, min_train_blocks=1, min_parents_per_block=2, min_inner_folds=2)
    outer_rows, inner_rows, mask = audit_layout(eligible, 3, 270, 270, rule)
    lookup = {(i['outer_row'], i['outer_col'], i['inner_row'], i['inner_col']): i for i in inner_rows}
    for out in iter_block_folds(eligible, block_parents=3, buffer_m=270):
        for inside in iter_block_folds(out.train, block_parents=3, buffer_m=270):
            record = lookup[(*out.block_id, *inside.block_id)]
            assert record['train_parents'] == inside.train.sum()
            row, col = inside.train.nonzero()
            blocks, counts = np.unique(np.column_stack((row//3, col//3)), axis=0, return_counts=True)
            assert record['occupied_train_blocks'] == len(blocks)
            assert record['qualifying_train_blocks'] == (counts>=2).sum()
    assert mask.sum() == sum(r['test_parents'] for r in outer_rows if r['supported'])

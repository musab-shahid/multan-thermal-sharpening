import numpy as np
import pytest

from multan_thermal.worldcover import FRACTIONS, GROUPS, LABELS, block_scores, classify, parent_fractions


def test_worldcover_legend_partition_and_dominance_boundaries():
    codes = [c for values in GROUPS.values() for c in values]
    assert sorted(codes) == [10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 100]
    assert 40 in GROUPS['vegetation'] and GROUPS['water'] == (80,)
    f = np.zeros((len(FRACTIONS), 1, 6))
    f[0, 0] = [.75, .749, .5, .9, 0, 0]
    f[1, 0] = [.25, .251, .5, .08, 0, 0]
    f[-1, 0, 3] = .02
    f[4, 0, 4] = 1
    f[-1, 0, 5] = 1
    expected = ['built_up', 'mixed', 'mixed', 'unmapped', 'other', 'unmapped']
    np.testing.assert_array_equal(classify(f)[0], [LABELS.index(n) for n in expected])
    f[0, 0, 0] += .001
    with pytest.raises(ValueError, match='sum to one'):
        classify(f)


def test_parent_from_area_fractions_can_be_mixed_despite_majority_of_child_labels():
    f = np.zeros((len(FRACTIONS), 3, 3))
    f[0].flat[:5] = .76
    f[1] = 1 - f[0]
    assert (classify(f) == LABELS.index('built_up')).sum() == 5
    coarse = parent_fractions(f)
    assert coarse[0, 0, 0] == pytest.approx(.76*5/9)
    assert classify(coarse).item() == LABELS.index('mixed')
    with pytest.raises(ValueError, match='lattice'):
        parent_fractions(f[:, :, :2])


def test_scores_partition_exactly_with_empty_sparse_and_constant_reference_groups():
    ref = np.array([[2., 2, 2, 3, 4, 5]]*3)
    labels = np.full(ref.shape, LABELS.index('mixed'))
    labels[0, :2] = LABELS.index('water')
    labels[0, 3] = LABELS.index('vegetation')
    mask = np.ones(ref.shape, bool)
    mask[2, 5] = False
    pred = np.where(mask, ref + 1, np.nan)
    report = {r['group']: r for r in block_scores(labels, ref, {'B0':pred}, mask)}
    assert sum(report[g]['children'] for g in LABELS) == report['all']['children'] == 17
    assert (report['water']['parents'],report['water']['children'],report['water']['sparse']) == (1,2,True)
    assert report['water']['r2'] is None and report['water']['rmse_K'] == 1
    assert report['vegetation']['r2'] is None
    assert report['mixed']['parents'] == 2 and not report['mixed']['sparse']
    assert report['unmapped']['rmse_K'] is None and report['unmapped']['dates'] == 0
    assert report['all']['rmse_K'] == report['all']['mae_K'] == report['all']['bias_K'] == 1
    with pytest.raises(ValueError, match='footprint'):
        block_scores(labels, ref, {'B0':ref}, mask)

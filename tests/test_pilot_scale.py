import numpy as np
import pytest

from multan_thermal.pilot_scale import build_810, compare_scales
from multan_thermal.worldcover import LABELS


def test_810_uses_complete_groups_and_ratio_of_mean_reflectances():
    red = np.ones((3, 6))
    nir = np.ones_like(red)
    red[1, 1], nir[1, 1] = .1, 10
    temperature = np.arange(18).reshape(3, 6) + 300.
    eligible = np.ones_like(red, dtype=bool)
    eligible[2, 5] = False
    coarse, optical = build_810(temperature, red, nir, eligible)
    expected = (18-8.1)/(18+8.1)
    np.testing.assert_allclose(optical[:, 0, 0], [8.1/9, 18/9, expected])
    assert expected != pytest.approx(np.mean(((nir-red)/(nir+red))[:, :3]))
    assert coarse[0, 0] == pytest.approx(temperature[:, :3].mean())
    assert np.isnan(coarse[0, 1]) and np.isnan(optical[:, 0, 1]).all()


def test_matched_fits_keep_all_children_and_repeat_on_agreeing_labels():
    # The last footprint is incomplete. Its extreme child values must have no influence.
    ndvi = np.linspace(.1, .5, 18).reshape(3, 6)
    fine_ndvi = ndvi.repeat(3, 0).repeat(3, 1)
    temp = 280 + 20*(1-ndvi)**.625
    fine_t = 290 + 15*(1-fine_ndvi)**.625
    temp[-1, -1] = np.nan
    fine_t[-3:, -3:] = 1000
    labels = np.full(temp.shape, LABELS.index('vegetation'))
    fine_labels = labels.repeat(3, 0).repeat(3, 1)
    fine_labels[0, 1] = LABELS.index('built_up')

    rows = compare_scales(fine_t, fine_ndvi, fine_labels, temp, ndvi, labels, block_side=2)
    primary = next(r for r in rows if r['cohort'] == 'all_footprints' and r['group'] == 'vegetation')
    subset = next(r for r in rows if r['cohort'] == 'all_children_agree' and r['group'] == 'vegetation')
    assert (primary['footprints_810m'], primary['children_270m'], primary['blocks']) == (17, 153, 6)
    assert primary['child_label_agreement'] == pytest.approx(152/153)
    assert (subset['footprints_810m'], subset['children_270m'], subset['child_label_agreement']) == (16, 144, 1)
    assert next(r for r in rows if r['group'] == 'built_up')['status'] == 'empty'
    for row in (primary, subset):
        assert row['status'] == 'estimated'
        np.testing.assert_allclose([row['intercept_270m_K'], row['slope_270m_K'],
                                    row['intercept_810m_K'], row['slope_810m_K']], [290, 15, 280, 20])
        low, high = row['common_low_NDVI'], row['common_high_NDVI']
        assert row['contrast_difference_K'] == pytest.approx(5*((1-low)**.625 - (1-high)**.625))


@pytest.mark.parametrize('case, expected', [
    ('too_few_parents', 'insufficient_support'), ('one_block', 'insufficient_support'),
    ('constant', 'constant_regressor'), ('disjoint', 'no_central_overlap')])
def test_unsupported_contrasts_are_undefined(case, expected):
    ndvi = np.linspace(.1, .2, 12).reshape(3, 4)
    temp = np.full(ndvi.shape, 300.)
    fine_ndvi = ndvi.repeat(3, 0).repeat(3, 1)
    fine_t = temp.repeat(3, 0).repeat(3, 1)
    block_side = 1
    if case == 'too_few_parents':
        temp[0] = np.nan
    elif case == 'one_block':
        block_side = 4
    elif case == 'constant':
        ndvi[:] = .1
    else:
        fine_ndvi += .5
    rows = compare_scales(fine_t, fine_ndvi, np.zeros_like(fine_t), temp, ndvi,
                          np.zeros_like(temp), block_side)
    assert rows[0]['status'] == expected
    assert rows[0]['contrast_difference_K'] is None
    assert (rows[0]['slope_810m_K'] is not None) == (case == 'disjoint')

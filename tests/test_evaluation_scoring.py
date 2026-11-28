import csv
from types import SimpleNamespace

import numpy as np
import pytest

from multan_thermal.score_evaluation import METHODS, summarize
from multan_thermal.spatial import iter_block_folds
from multan_thermal.worldcover import LABELS


def test_date_scores_weight_blocks_equally_and_count_class_coverage(tmp_path):
    eligible = np.array([[True, True, True, False], [True, True, False, False]])
    coarse = np.full(eligible.shape, 300.)
    mask = eligible.repeat(3, 0).repeat(3, 1)
    detail = np.tile(np.arange(9).reshape(3, 3)-4., (2, 4))
    truth = np.where(mask, 300.+detail, np.nan)
    coarse_bicubic = truth.copy()
    coarse_bicubic[:, 6:] += 5.
    fields = dict(B0=coarse_bicubic, B1=truth.copy(), M1=truth.copy())
    folds = {f.block_id:f for f in iter_block_folds(eligible, block_parents=2, buffer_m=0)}
    labels = np.full(mask.shape, LABELS.index('vegetation'))
    labels[:, 6:] = LABELS.index('water')
    counts = {**dict.fromkeys(LABELS, 0), 'vegetation':36, 'water':9, 'all':45}
    (tmp_path/'scores').mkdir()
    with (tmp_path/'land_cover.csv').open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['group', 'supported_children'])
        writer.writerows(counts.items())
    result = summarize(tmp_path, coarse, truth, fields, labels, folds, dict.fromkeys(folds, 3), eligible,
                       dict.fromkeys(folds, SimpleNamespace(slope=2, intercept=300)), dict.fromkeys(folds, 10),
                       {'geometry': {'block_parents':2}})
    assert result['equal_block_rmse_K']['B0'] == 2.5
    assert result['pooled']['B0']['rmse_K'] == pytest.approx(np.sqrt(5))
    assert result['bicubic_minus_forest_K'] == 2.5
    with (tmp_path/'scores/class_metrics.csv').open() as handle:
        rows = list(csv.DictReader(handle))
    for m in METHODS:
        groups = {r['group']:r for r in rows if r['method']==m}
        assert groups['all']['blocks']=='2' and groups['vegetation']['blocks']=='1'
        assert groups['water']['parents']=='1' and groups['water']['sparse']=='True'
        assert groups['unmapped']['r2']=='' and groups['unmapped']['dates']=='0'

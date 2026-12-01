# Held-out temperature errors for 7 September 2022

**Bicubic had the lowest mean block RMSE on the first autumn date, at 1.151 K.** All three methods scored the same 219,645 near-native Landsat reference cells in 69 held-out blocks. Bicubic had lower error than the forest in 63 blocks and higher error in six. Its average advantage was 0.330 K. [Paired block differences](paired_blocks.csv)

| Method | Mean block RMSE (K) | Pooled RMSE (K) | Pooled MAE (K) | Pooled bias (K) | Pooled R² |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bicubic | **1.151** | 1.172 | 0.874 | −0.0028 | 0.919 |
| TsHARP | 1.484 | 1.551 | 1.132 | ≈0 | 0.858 |
| Random forest | 1.481 | 1.521 | 1.150 | ≈0 | 0.864 |

The forest and TsHARP were separated by just 0.003 K in mean block RMSE. The forest gained an average of 0.344 K in its 27 lower-error blocks and lost an average of 0.217 K in the other 42. The registered comparison weights blocks equally, and the pooled metrics weight reference cells equally. Bias is prediction minus reference and R² is dimensionless. The study-wide decision uses the paired 95% interval across dates and geographic blocks. [Block metrics](block_metrics.csv) · [Validation design](../../../design/validation.md)

![September block error maps around Multan. Bicubic has lower error than the forest across much of the south and east. The largest forest gains over TsHARP appear in western blocks.](paired_differences.png)

Green marks lower forest error and brown marks lower comparator error. The central block at the cross left only 24 training cells beyond the 22.14 km buffer. The evaluation covers 98.1% of eligible area overall and 58.4% within 5 km of the centre. [Footprint fixed before fitting](../README.md)

## Land-cover results

| WorldCover 2021 group | Scored 90 m cells | Blocks | Bicubic RMSE (K) | TsHARP RMSE (K) | Forest RMSE (K) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Built-up | 16,281 | 64 | **0.903** | 0.946 | 1.374 |
| Vegetation | 157,122 | 69 | **1.170** | 1.550 | 1.515 |
| Bare or sparse | 10,432 | 66 | **1.165** | 1.296 | 1.285 |
| Permanent water | 2,016 | 30 | 2.158 | 3.800 | **1.785** |
| Mixed | 33,794 | 69 | **1.211** | 1.633 | 1.661 |

Bicubic had the lowest error in four of the five represented groups. Water was the exception. The forest's water RMSE was 0.373 K lower than bicubic's, and its mean warm bias was +0.400 K, compared with +1.155 K for bicubic and +2.260 K for TsHARP. The other and unmapped groups had zero scored cells. [Class RMSE, MAE, bias and R²](class_metrics.csv) · [Class metrics within each block](block_classes.csv)

## Water errors at the same locations in June and September

| Date | Bicubic RMSE (K) | TsHARP RMSE (K) | Forest RMSE (K) |
| --- | ---: | ---: | ---: |
| 11 June | 2.319 | 4.129 | **1.849** |
| 7 September | 2.152 | 3.804 | **1.784** |

Both dates cover these 1,996 water-labelled cells across 30 blocks. They represent 30.3% of June's water sample and 99.0% of September's. Using each date's full water sample, forest RMSE rose from 1.458 K in June to 1.785 K in September. On identical locations the direction reverses, with a decrease from 1.849 K to 1.784 K. All three methods had lower error in September on the matched sample. This comparison holds geography and the 2021 water label fixed. [Overlap and mask losses](../README.md#water-locations-shared-with-june) · [11 June results](../../2022-06-11/scores/README.md)

## Temperature variation within a coarse cell

After subtracting the mean temperature of each 270 m parent, the 90 m reference cells had a standard deviation of 1.374 K. Bicubic reduced that spread to 0.639 K. TsHARP and the forest increased it to 2.046 K and 2.221 K, respectively, even though both reproduced the coarse-cell means within 10⁻¹² K. These scores evaluate sharpening from 270 m to the 90 m aggregated Landsat reference. A future 10 m estimate can be checked for agreement with observations after re-aggregation. [Spread, percentiles and coarse-cell discrepancies](summary.json)

## Verification and reproduction

The forest compared two minimum leaf sizes across 2,638 qualifying inner splits. It selected three training cells per leaf in 31 held-out blocks and ten in 38. A separate fit for block (4, 3) reproduced all 36 tuning scores to eleven decimal places and all 3,924 predictions exactly. Independent calculations reproduced both baseline arrays within 10⁻¹² K, verified each block and land-cover score, and reproduced the shared-water comparison. Repeating the scoring from the saved fits gave byte-identical copies of all seven numeric files. [Tuning scores](tuning.csv) · [Tuning record](tuning_run.json) · [Independent score check](../../../scripts/verify_evaluation_scores.py)

Run these commands from the repository root after preparing the September data. The water comparison also uses the saved 11 June predictions. [Shared-water calculation](../../../scripts/shared_water_scores.py)

```sh
python -m multan_thermal.score_evaluation --date 2022-09-07 --workers 8
python -m multan_thermal.plot_evaluation --date 2022-09-07
python scripts/verify_evaluation_scores.py --date 2022-09-07
python -m scripts.shared_water_scores 2022-06-11 2022-09-07
python -m pytest -q
```

# Held-out temperature errors for 3 June 2022

**Bicubic had the lowest mean block RMSE on the first summer date, at 1.502 K.** All three methods sharpened the 270 m input and scored the same 230,796 Landsat reference cells across 69 held-out blocks. In the primary comparison, bicubic had lower error than the forest in 62 blocks and higher error in seven. Its average advantage was 0.267 K. In the secondary comparison, the forest had lower error than TsHARP in 53 blocks and higher error in 16, averaging a 0.283 K advantage. [Paired block differences](paired_blocks.csv)

| Method | Mean block RMSE (K) | Pooled RMSE (K) | Pooled MAE (K) | Pooled bias (K) | Pooled R² |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bicubic | **1.502** | 1.543 | 1.155 | +0.0007 | 0.905 |
| TsHARP | 2.051 | 2.125 | 1.507 | ≈0 | 0.820 |
| Random forest | 1.768 | 1.783 | 1.367 | ≈0 | 0.873 |

The registered comparison gives each held-out block equal weight. The pooled metrics give each scored cell equal weight. Signed bias is prediction minus reference and R² is dimensionless. The reference aggregates Landsat observations on a 90 m grid, near the sensor's native thermal resolution. A future 10 m map will require a separate check of agreement after re-aggregation. The study-wide decision uses a paired interval across dates and geographic blocks. [Block metrics](block_metrics.csv) · [Date summary](summary.json) · [Validation design](../../../design/validation.md)

![Maps of block RMSE differences around Multan. Bicubic has its largest advantage over the forest immediately north of the centre. The forest has its largest gains over TsHARP in western blocks.](paired_differences.png)

Green shows lower error for the forest and brown shows lower error for the comparator. The cross marks the study centre. Its block had only 24 eligible training cells beyond the 22.14 km buffer and therefore did not qualify. The evaluation covers 98.2% of eligible area overall and 58.9% within 5 km of the centre. [Footprint fixed before fitting](../README.md)

## Land-cover results

| WorldCover 2021 group | Scored 90 m cells | Blocks | Bicubic RMSE (K) | TsHARP RMSE (K) | Forest RMSE (K) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Built-up | 16,409 | 65 | **1.023** | 1.145 | 1.706 |
| Vegetation | 162,767 | 69 | **1.530** | 2.077 | 1.793 |
| Bare or sparse | 10,868 | 67 | 1.451 | 1.705 | **1.312** |
| Permanent water | 4,217 | 34 | 3.126 | 5.332 | **2.344** |
| Mixed | 36,535 | 69 | **1.547** | 2.138 | 1.821 |

All three methods predicted warmer temperatures on average over water. The mean warm bias was 0.227 K for the forest, 1.770 K for bicubic and 2.887 K for TsHARP. On built-up land, bicubic's RMSE was 0.683 K lower than the forest's. The other and unmapped groups contained zero scored cells. [Class RMSE, MAE, bias and R²](class_metrics.csv) · [Class metrics within each block](block_classes.csv)

## May and June at the same water locations

The two dates share 4,175 water-labelled cells in 34 blocks, covering 61.4% of May's water sample and 99.0% of June's. On these identical locations all three methods had higher pooled RMSE in June. The forest had the lowest error on each date. This two-date comparison holds geography and the 2021 water label fixed. It cannot distinguish a seasonal effect from conditions specific to these acquisitions. [Footprint overlap](../README.md#locations-shared-with-may) · [May results](../../2022-05-10/scores/README.md)

| Date | Bicubic RMSE (K) | TsHARP RMSE (K) | Forest RMSE (K) |
| --- | ---: | ---: | ---: |
| 10 May | 2.039 | 3.549 | **1.690** |
| 3 June | 3.128 | 5.345 | **2.347** |

## Temperature variation within a coarse cell

After subtracting each 270 m cell's mean, the standard deviation of the 90 m reference temperatures was 1.830 K. Bicubic reduced this spread to 0.859 K. TsHARP and the forest increased it to 2.687 K and 2.722 K respectively. Both fitted methods reproduced the coarse-cell means within 10⁻¹² K. On this date, recovering the observed means still allowed both methods to exaggerate local temperature differences. [Spread, percentiles and coarse-cell discrepancies](summary.json)

## Verification and reproduction

The forest compared two minimum leaf sizes across 2,645 qualifying inner splits. It selected three parents per leaf in 51 outer blocks and ten in 18. A separate fit for block (4, 3) reproduced all 36 tuning scores to eleven decimal places and all 3,933 held-out predictions. Independent calculations reproduced both baseline prediction arrays within 10⁻¹² K, checked all three methods' scored cells and metrics, and reproduced the shared-water table. A repeat using the saved fits returned byte-identical copies of all seven numeric files. [Tuning scores](tuning.csv) · [Tuning record](tuning_run.json) · [Independent score check](../../../scripts/verify_evaluation_scores.py)

Run these commands from the repository root after preparing the June inputs. The water comparison also uses May's saved predictions. [Shared-water calculation](../../../scripts/shared_water_scores.py)

```sh
python -m multan_thermal.score_evaluation --date 2022-06-03 --workers 8
python -m multan_thermal.plot_evaluation --date 2022-06-03
python scripts/verify_evaluation_scores.py --date 2022-06-03
python -m scripts.shared_water_scores 2022-05-10 2022-06-03
python -m pytest -q
```

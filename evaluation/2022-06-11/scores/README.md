# Held-out temperature errors for 11 June 2022

**Bicubic had the lowest mean block RMSE (1.132 K) across the 69 held-out blocks.** The forest averaged 1.428 K and TsHARP averaged 1.795 K on the same 235,458 cells. Bicubic had lower RMSE than the forest in 62 blocks, with a mean advantage of 0.296 K. The forest had lower RMSE than TsHARP in 58 blocks, with a mean advantage of 0.367 K. Neither comparison had a tied block. [Paired block differences](paired_blocks.csv)

| Method | Mean block RMSE (K) | Pooled RMSE (K) | Pooled MAE (K) | Pooled bias (K) | Pooled R² |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bicubic | **1.132** | 1.155 | 0.871 | −0.0003 | 0.934 |
| TsHARP | 1.795 | 1.861 | 1.337 | ≈0 | 0.829 |
| Random forest | 1.428 | 1.443 | 1.098 | ≈0 | 0.897 |

Mean block RMSE weights each held-out block equally. Pooled metrics weight each scored 90 m cell equally. Bias is prediction minus reference and R² is dimensionless. These scores measure sharpening from 270 m against aggregated Landsat temperature on a 90 m grid, near its native thermal resolution. The eventual 10 m map can be checked for agreement after re-aggregation. The registered study-wide comparison uses a paired interval across dates and geographic blocks. [Block metrics](block_metrics.csv) · [Date summary](summary.json) · [Validation design](../../../design/validation.md)

![Maps of June 11 block errors. Bicubic has its largest advantage over the forest immediately north of central Multan. The forest has lower error than TsHARP across much of the west.](paired_differences.png)

Green marks blocks where the forest had lower RMSE and brown marks blocks where the comparator had lower RMSE. The central block, marked with a cross, left just 24 training cells beyond the 22.14 km buffer. The evaluation covers 98.3% of eligible area overall and 58.9% within 5 km of the centre. [Footprint fixed before fitting](../README.md)

## Land-cover results

| WorldCover 2021 group | Scored 90 m cells | Blocks | Bicubic RMSE (K) | TsHARP RMSE (K) | Forest RMSE (K) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Built-up | 16,418 | 66 | **0.789** | 1.044 | 1.406 |
| Vegetation | 163,787 | 69 | **1.151** | 1.882 | 1.458 |
| Bare or sparse | 10,923 | 67 | 1.134 | 1.323 | **1.126** |
| Permanent water | 6,593 | 35 | 1.791 | 3.359 | **1.458** |
| Mixed | 37,737 | 69 | **1.170** | 1.813 | 1.471 |

Bicubic had the lowest error over built-up land, vegetation and mixed cells. The forest's advantage over bicubic was 0.334 K over water and only 0.008 K over bare or sparse land. All three methods predicted warmer temperatures on average over water, with biases of +0.857 K for bicubic, +1.638 K for TsHARP and +0.132 K for the forest. The other and unmapped groups had zero scored cells. [Class RMSE, MAE, bias and R²](class_metrics.csv) · [Class metrics within each block](block_classes.csv)

## Water errors at the same locations on both June dates

| Date | Bicubic RMSE (K) | TsHARP RMSE (K) | Forest RMSE (K) |
| --- | ---: | ---: | ---: |
| 3 June | 3.122 | 5.332 | **2.344** |
| 11 June | 2.105 | 3.852 | **1.677** |

Both dates cover these 4,187 water-labelled cells in 34 blocks. On this shared area all three methods had lower errors on 11 June, and the forest had the lowest error on both dates. The forest's 11 June RMSE was 1.677 K at the shared locations and 1.458 K across its full water sample. That difference shows how the choice of locations affects the estimate even for the same method and acquisition. [Overlap fixed before scoring](../README.md#locations-shared-by-the-two-june-dates) · [3 June results](../../2022-06-03/scores/README.md)

## Temperature variation within a coarse cell

After subtracting each 270 m cell's mean, the observed standard deviation at 90 m was 1.394 K. Bicubic smoothed that variation to 0.682 K. TsHARP and the forest produced larger spreads of 2.385 K and 2.191 K, respectively, even though both recovered the coarse-cell means within 10⁻¹² K. [Within-cell spread, percentiles and coarse-cell discrepancies](summary.json)

## Verification and reproduction

Across 2,645 qualifying inner splits, the forest compared minimum leaf sizes of three and ten training cells. It selected three in 40 held-out blocks and ten in 29. A separate fit for block (4, 3) reproduced all 36 tuning scores to eleven decimal places and all 3,969 predictions exactly. Independent calculations reproduced both baseline prediction arrays within 10⁻¹² K, verified each block and land-cover score, and reproduced the matched-water table. A repeat run from the saved fits yielded byte-identical copies of all seven numeric files. [Tuning scores](tuning.csv) · [Tuning record](tuning_run.json) · [Independent score check](../../../scripts/verify_evaluation_scores.py)

Run these commands from the repository root after preparing the 11 June inputs. The shared-water calculation also reads the saved 3 June predictions. [Shared-water calculation](../../../scripts/shared_water_scores.py)

```sh
python -m multan_thermal.score_evaluation --date 2022-06-11 --workers 8
python -m multan_thermal.plot_evaluation --date 2022-06-11
python scripts/verify_evaluation_scores.py --date 2022-06-11
python -m scripts.shared_water_scores 2022-06-03 2022-06-11
python -m pytest -q
```

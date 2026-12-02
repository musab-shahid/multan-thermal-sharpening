# Held-out temperature errors for 17 October 2022

**Bicubic had the lowest mean block RMSE (0.984 K) across 217,251 Landsat reference cells in 69 held-out blocks.** Its error was lower than the forest's in 63 blocks and higher in six, with a mean advantage of 0.326 K. The forest had lower error than TsHARP in 54 blocks and higher error in 15, with a mean advantage of 0.304 K. [Paired block differences](paired_blocks.csv)

| Method | Mean block RMSE (K) | Pooled RMSE (K) | Pooled MAE (K) | Pooled bias (K) | Pooled R² |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bicubic | **0.984** | 1.008 | 0.754 | −0.0010 | 0.924 |
| TsHARP | 1.614 | 1.727 | 1.260 | ≈0 | 0.778 |
| Random forest | 1.310 | 1.330 | 1.024 | ≈0 | 0.868 |

Mean block RMSE weights held-out blocks equally. Pooled metrics weight scored 90 m cells equally. Signed bias is prediction minus reference and R² is dimensionless. These errors describe sharpening from 270 m against Landsat temperature aggregated near the sensor's native thermal resolution on a 90 m grid. [Block metrics](block_metrics.csv) · [Date summary](summary.json)

![Block RMSE differences for October. Bicubic has its largest advantage over the forest just north of the study centre. Several western blocks favour the forest over TsHARP.](paired_differences.png)

Green marks lower error for the forest and brown marks lower error for the comparator. The central block, marked by the cross, had only 24 training cells beyond the 22.14 km buffer. The test footprint covers 98.1% of eligible area overall and 58.8% within 5 km of the centre. [Footprint fixed before fitting](../README.md)

## Land-cover results

| WorldCover 2021 group | Scored 90 m cells | Blocks | Bicubic RMSE (K) | TsHARP RMSE (K) | Forest RMSE (K) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Built-up | 16,243 | 64 | **0.622** | 1.056 | 1.305 |
| Vegetation | 155,588 | 69 | **1.003** | 1.746 | 1.333 |
| Bare or sparse | 10,266 | 66 | **0.958** | 1.175 | 1.027 |
| Permanent water | 2,218 | 26 | 2.408 | 4.528 | **1.444** |
| Mixed | 32,936 | 69 | **1.036** | 1.702 | 1.404 |

Bicubic had the lowest pooled RMSE over built-up land, vegetation, bare or sparse land, and mixed cells. Over water, the forest's RMSE was 0.964 K lower than bicubic's. All three methods predicted warmer temperatures on average over water. The biases were +0.445 K for the forest, +0.875 K for bicubic and +2.046 K for TsHARP. The other and unmapped groups contained zero scored cells. [Class RMSE, MAE, bias and R²](class_metrics.csv) · [Class metrics by block](block_classes.csv)

## Water errors at the same locations on both autumn dates

| Date | Bicubic RMSE (K) | TsHARP RMSE (K) | Forest RMSE (K) |
| --- | ---: | ---: | ---: |
| 7 September | 2.182 | 3.792 | **1.805** |
| 17 October | 2.476 | 4.606 | **1.480** |

The two dates share 1,552 water-labelled cells in 22 blocks, covering 77.0% of September's water sample and 70.0% of October's. At those locations, October forest RMSE fell by 0.326 K relative to September. Both baselines had higher error in October. The full-footprint comparisons above use all available cells on each date. [Autumn overlap](../README.md#locations-shared-by-the-two-autumn-dates) · [September results](../../2022-09-07/scores/README.md)

## Temperature variation within a coarse cell

After subtracting each 270 m cell's mean, the observed standard deviation at 90 m was 1.174 K. Bicubic reduced this spread to 0.543 K. TsHARP increased it to 2.158 K and the forest to 1.880 K, even though both fitted methods recovered the coarse means within 10⁻¹² K. Agreement after re-aggregation will be a separate check on the eventual 10 m estimate. [Spread, percentiles and coarse-cell discrepancies](summary.json)

## Verification and reproduction

The forest compared two minimum leaf sizes over 2,637 qualifying inner splits. It selected three training cells per leaf in 28 outer blocks and ten in 41. A separate fit for block (4, 3) reproduced all 34 tuning scores to eleven decimal places and all 3,897 predictions exactly. Independent calculations reproduced both baseline arrays within 10⁻¹² K, verified the block and land-cover scores, and reproduced the matched autumn water table. Repeating the scoring from the saved fits produced byte-identical copies of all seven numeric files. [Tuning scores](tuning.csv) · [Tuning record](tuning_run.json) · [Independent score check](../../../scripts/verify_evaluation_scores.py)

Run from the repository root after preparing the October inputs. Each water comparison uses the saved predictions for the dates supplied. The final water command reproduces the eight-date comparison in the project summary. [Water calculation](../../../scripts/shared_water_scores.py) · [Eight-date results](../../../README.md#evaluation-progress)

```sh
python -m multan_thermal.score_evaluation --date 2022-10-17 --workers 8
python -m multan_thermal.plot_evaluation --date 2022-10-17
python scripts/verify_evaluation_scores.py --date 2022-10-17
python -m scripts.shared_water_scores 2022-09-07 2022-10-17
python -m scripts.shared_water_scores 2022-02-03 2022-02-19 2022-03-15 2022-05-10 2022-06-03 2022-06-11 2022-09-07 2022-10-17
python -m pytest -q
```

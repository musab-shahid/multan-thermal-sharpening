# Held-out temperature errors for 19 February 2022

**Bicubic interpolation had the lowest mean block RMSE, 0.747 K.** All three methods predicted the same 224,001 Landsat reference cells on the 90 m grid. The forest averaged 0.188 K higher error than bicubic and 0.087 K lower error than TsHARP. It had lower RMSE than bicubic in 10 of 69 blocks and lower RMSE than TsHARP in 52. [Paired block differences](paired_blocks.csv) · [Date summary](summary.json)

| Method | Mean block RMSE (K) | Pooled RMSE (K) | Pooled MAE (K) | Pooled bias (K) | Pooled R² |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bicubic | 0.747 | 0.745 | 0.557 | +0.0003 | 0.926 |
| TsHARP | 1.022 | 1.042 | 0.786 | ≈0 | 0.856 |
| Random forest | 0.935 | 0.941 | 0.705 | ≈0 | 0.882 |

Each held-out block has equal weight in mean block RMSE, the registered comparison. The pooled measures give each scored 90 m cell equal weight. Bias is prediction minus reference. This is the second of 32 intended dates and both scored dates fall in February. The study-wide comparison requires the paired interval across dates and geographic blocks. [Block metrics](block_metrics.csv) · [Validation design](../../../design/validation.md)

![Maps of paired block differences showing lower bicubic errors across much of eastern Multan and lower forest errors than TsHARP across much of the south.](paired_differences.png)

Green marks lower forest error and brown marks lower comparator error. White areas have no score. The central block lacked sufficient training data beyond the 22.14 km buffer. The scored footprint covers 98.2% of eligible area overall and 58.9% within 5 km of the centre. [Map and counts fixed before scoring](../README.md)

## Land-cover differences

| WorldCover 2021 group | Scored 90 m cells | Blocks | Bicubic RMSE (K) | TsHARP RMSE (K) | Forest RMSE (K) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Built-up | 16,348 | 66 | **0.522** | 0.816 | 0.868 |
| Vegetation | 159,865 | 69 | **0.708** | 1.020 | 0.878 |
| Bare or sparse | 10,255 | 66 | 1.065 | **0.795** | 0.946 |
| Permanent water | 2,617 | 35 | 1.091 | 1.922 | **0.988** |
| Mixed | 34,916 | 69 | **0.844** | 1.192 | 1.209 |

Bicubic had the lowest pooled RMSE for built-up, vegetated and mixed cells. TsHARP had the lowest for bare or sparse land, and the forest had the lowest for water. The other and unmapped groups contained zero scored cells. [Class RMSE, MAE, bias and R²](class_metrics.csv) · [Class scores within each block](block_classes.csv)

The water footprint fell from 6,215 cells on 3 February to 2,617 on 19 February. As a descriptive check, we intersected both scoring masks and kept the 2,532 reference cells labelled permanent water in WorldCover. At those same locations, pooled RMSE for bicubic, TsHARP and forest was 1.098, 1.893 and 0.851 K on 3 February, and 1.098, 1.933 and 0.991 K on 19 February. The forest advantage over bicubic persisted on both dates at those locations. [3 February results](../../2022-02-03/scores/README.md) · [19 February coverage](../land_cover.csv)

## Temperature variation within a coarse cell

The observed within-parent standard deviation was 0.877 K, calculated by centring the nine reference temperatures in each 270 m cell on their mean and pooling the deviations across the footprint. Bicubic smoothed that variation to 0.410 K. TsHARP and the forest amplified it to 1.496 and 1.406 K. Both corrected methods reproduced their observed parent means to numerical precision. Agreement after aggregation can therefore coexist with excess fine-scale contrast. This accuracy test covers sharpening from 270 m to an approximately native-resolution Landsat reference on a 90 m grid. [Spread, percentiles and mean discrepancies](summary.json)

## Tuning and verification

The forest compared leaf sizes of 10 and 3 parents in 2,644 qualifying inner splits using only 270 m training data. It selected 10 in 36 outer blocks and 3 in 33. A standalone nested fit for block (4, 3) reproduced all 36 inner scores and all 3,969 held-out forest predictions. An independent calculation checked the three prediction masks against the frozen footprint and reproduced the block, land-cover and paired error tables. Repeating the scoring run from its saved fits reproduced all seven numeric tables and run records byte for byte. [Tuning scores](tuning.csv) · [Independent score check](../../../scripts/verify_evaluation_scores.py)

After preparing the 19 February inputs, run these commands from the repository root. The scoring command saves the full prediction arrays locally in the date's ignored `rasters/` directory.

```sh
python -m multan_thermal.score_evaluation --date 2022-02-19 --workers 8
python -m multan_thermal.plot_evaluation --date 2022-02-19
python scripts/verify_evaluation_scores.py --date 2022-02-19
python -m pytest -q
```

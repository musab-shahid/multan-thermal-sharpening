# Held-out temperature errors for 15 March 2022

**Bicubic had the lowest mean block RMSE (0.931 K) on the first spring date.** All three methods scored the same 225,405 reference cells across 69 held-out blocks. Random forest averaged 0.137 K higher error than bicubic and 0.151 K lower error than TsHARP. It had lower RMSE than bicubic in 13 blocks and lower RMSE than TsHARP in 47. These comparisons measure 270 m to 90 m sharpening against Landsat temperature aggregated near native thermal resolution. [Paired block differences](paired_blocks.csv) · [Date summary](summary.json)

| Method | Mean block RMSE (K) | Pooled RMSE (K) | Pooled MAE (K) | Pooled bias (K) | Pooled R² |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bicubic | **0.931** | 0.934 | 0.697 | +0.0005 | 0.924 |
| TsHARP | 1.220 | 1.262 | 0.901 | ≈0 | 0.862 |
| Random forest | 1.068 | 1.074 | 0.809 | ≈0 | 0.900 |

Mean block RMSE gives each supported block equal weight. Pooled metrics give each scored cell equal weight. Bias is prediction minus reference. Three dates have been scored, two in winter and one in spring. The registered study-wide decision uses the paired interval over dates and geographic blocks. [Block metrics](block_metrics.csv) · [Validation design](../../../design/validation.md)

![Two maps of block RMSE differences. The forest shows its largest improvements over TsHARP in western blocks. Bicubic has lower errors in most blocks.](paired_differences.png)

Green indicates lower forest error and brown indicates lower comparator error. The white central block had insufficient training data beyond the 22.14 km buffer. Across the study area, 98.2% of eligible cells could be scored. Within 5 km of the centre, that share was 58.9%. [Footprint fixed before scoring](../README.md)

## Land-cover results

| WorldCover 2021 group | Scored 90 m cells | Blocks | Bicubic RMSE (K) | TsHARP RMSE (K) | Forest RMSE (K) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Built-up | 16,371 | 65 | **0.731** | 0.783 | 1.090 |
| Vegetation | 159,563 | 69 | **0.848** | 1.165 | 0.999 |
| Bare or sparse | 10,743 | 66 | 1.347 | 1.276 | **1.036** |
| Permanent water | 3,638 | 35 | 1.787 | 3.364 | **1.259** |
| Mixed | 35,090 | 69 | **1.097** | 1.450 | 1.350 |

The forest's largest advantage over bicubic was on permanent water (0.528 K). Its largest disadvantage was on built-up land (0.358 K). The historical other and unmapped groups had zero scored cells. [Class RMSE, MAE, bias and R²](class_metrics.csv) · [Class scores by block](block_classes.csv)

## Water at the same locations on all three dates

The March coverage audit identified 843 permanent-water reference cells in all three scoring masks. They span 33 blocks. At these same locations the forest had the lowest pooled RMSE on each date. This descriptive comparison uses fewer cells than the full March water result above. [Geographic overlap](../README.md#which-locations-overlap-with-february) · [3 February results](../../2022-02-03/scores/README.md) · [19 February results](../../2022-02-19/scores/README.md)

| Date | Bicubic RMSE (K) | TsHARP RMSE (K) | Forest RMSE (K) |
| --- | ---: | ---: | ---: |
| 3 February | 1.312 | 2.273 | **0.898** |
| 19 February | 1.227 | 2.190 | **1.119** |
| 15 March | 1.820 | 3.496 | **1.454** |

To reproduce the table, expand each date's supported 270 m mask to its nine 90 m children, intersect the three masks and retain cells assigned to permanent water by the registered WorldCover rule. For each date and method, use its saved predictions and that date's Landsat reference to calculate RMSE on the intersection. [Land-cover rules](../../../design/land_cover.md)

## Temperature variation within each 270 m cell

After subtracting each parent's nine-child mean, the observed 90 m temperatures had a pooled standard deviation of 1.106 K. Bicubic reduced this spread to 0.525 K. TsHARP and the forest increased it to 1.653 and 1.685 K. Both corrected methods recovered the observed parent means to numerical precision while exaggerating the within-parent contrast. The March comparison establishes accuracy only at the 90 m reference scale. [Temperature percentiles, spread and parent-mean discrepancies](summary.json)

## Tuning and reproduction

The forest compared two minimum leaf sizes in 2,644 qualifying inner splits using only the 270 m training observations. It selected three parents per leaf in 55 outer blocks and ten in the other 14. A separate nested fit for block (4, 3) reproduced every one of its 36 inner scores to eleven decimal places and all 3,969 held-out predictions. Independent calculations reproduced the mean block RMSE of both baselines, the three prediction masks, and the block, land-cover and paired error tables. [Tuning scores](tuning.csv) · [Verification script](../../../scripts/verify_evaluation_scores.py)

With the March inputs prepared and eight tuning workers, about 45 minutes elapsed from the first tuning checkpoint database's creation to the first complete prediction archive. Repeating the scoring command from the saved fits reproduced all seven numeric tables and run records byte for byte.

Run the commands from the repository root after preparing the March inputs. Full prediction arrays are saved in the date's local `rasters/` directory.

```sh
python -m multan_thermal.score_evaluation --date 2022-03-15 --workers 8
python -m multan_thermal.plot_evaluation --date 2022-03-15
python scripts/verify_evaluation_scores.py --date 2022-03-15
python -m pytest -q
```

# Held-out temperature errors for 10 May 2022

**Bicubic had the lowest mean block RMSE (1.089 K).** All three methods scored 233,217 Landsat reference cells in the same 69 held-out blocks. The forest averaged 0.165 K higher error than bicubic and 0.142 K lower error than TsHARP. It had lower RMSE than bicubic in 8 blocks and lower RMSE than TsHARP in 40. The reference is Landsat temperature aggregated near its native thermal resolution on a 90 m grid. [Paired block differences](paired_blocks.csv) · [Date summary](summary.json)

| Method | Mean block RMSE (K) | Pooled RMSE (K) | Pooled MAE (K) | Pooled bias (K) | Pooled R² |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bicubic | **1.089** | 1.117 | 0.839 | −0.0042 | 0.916 |
| TsHARP | 1.395 | 1.449 | 1.029 | ≈0 | 0.859 |
| Random forest | 1.253 | 1.268 | 0.980 | ≈0 | 0.892 |

The registered comparison weights each block equally. Pooled metrics weight each scored 90 m cell equally. Bias is prediction minus reference. Bicubic has had the lowest mean block RMSE on the four dates scored so far. These dates cover winter and spring 2022. The study-wide comparison uses the paired interval across dates and geographic blocks. [Block metrics](block_metrics.csv) · [Validation design](../../../design/validation.md)

![Maps of block RMSE differences. Bicubic has lower error than the forest across much of the east. The strongest forest gains over TsHARP are in western blocks.](paired_differences.png)

Green marks lower forest error and brown marks lower comparator error. The central block was omitted because its 22.14 km buffer left too few training cells. The scoring area covers 98.3% of eligible area overall and 59.1% within 5 km of the centre. [Footprint fixed before fitting](../README.md)

## Land-cover results

| WorldCover 2021 group | Scored 90 m cells | Blocks | Bicubic RMSE (K) | TsHARP RMSE (K) | Forest RMSE (K) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Built-up | 16,380 | 66 | **0.671** | 0.764 | 1.045 |
| Vegetation | 161,550 | 69 | **1.134** | 1.406 | 1.305 |
| Bare or sparse | 10,895 | 67 | 1.017 | 1.209 | **0.906** |
| Permanent water | 6,795 | 36 | 1.758 | 3.087 | **1.471** |
| Mixed | 37,597 | 69 | **1.074** | 1.463 | 1.246 |

For the 6,795 water-labelled cells, bicubic averaged 0.919 K warmer than the reference, TsHARP 1.541 K warmer and the forest 0.003 K warmer. Over built-up land, bicubic had 0.373 K lower RMSE than the forest. The other and unmapped groups contained zero scored cells. [Class RMSE, MAE, bias and R²](class_metrics.csv) · [Class metrics within each block](block_classes.csv)

## Spring comparison at the same water locations

The frozen March and May masks share 3,625 water-labelled cells in 35 blocks. This accounts for 99.6% of the March water sample and 53.3% of May's. On these identical locations the forest had the lowest pooled RMSE on both dates. All three methods had higher error in May. The table is a descriptive comparison separate from the full-footprint block estimates. [Spring coverage overlap](../README.md#which-spring-locations-are-shared) · [March results](../../2022-03-15/scores/README.md)

| Date | Bicubic RMSE (K) | TsHARP RMSE (K) | Forest RMSE (K) |
| --- | ---: | ---: | ---: |
| 15 March | 1.785 | 3.362 | **1.258** |
| 10 May | 1.975 | 3.494 | **1.636** |

## Temperature variation within a coarse cell

After subtracting the mean of the nine reference temperatures in each 270 m cell, the observed standard deviation across the May footprint was 1.339 K. Bicubic smoothed this spread to 0.646 K. TsHARP and the forest increased it to 1.768 and 1.965 K, respectively, even though both recovered the coarse-cell means to numerical precision. These errors and contrasts describe sharpening from 270 m to the 90 m reference grid. [Spread, percentiles and parent-mean discrepancies](summary.json)

## Tuning and reproduction

The forest compared two minimum leaf sizes across 2,645 qualifying inner splits. It selected three parents per leaf in 56 outer blocks and ten in 13. A separate fit for block (4, 3) reproduced all 36 inner scores to eleven decimal places and all 3,825 held-out predictions. Independent calculations reproduced both baseline prediction arrays within 10⁻¹² K and checked all three methods' masks, block errors and land-cover metrics. A repeat run using the saved fits produced byte-identical versions of all seven numeric tables and run records. [Tuning scores](tuning.csv) · [Independent score check](../../../scripts/verify_evaluation_scores.py)

Run these commands from the repository root after preparing the May inputs. The first scoring run took about 36 minutes on this machine with eight tuning workers. The shared-water command uses the saved predictions from both spring dates. [Shared-water calculation](../../../scripts/shared_water_scores.py)

```sh
python -m multan_thermal.score_evaluation --date 2022-05-10 --workers 8
python -m multan_thermal.plot_evaluation --date 2022-05-10
python scripts/verify_evaluation_scores.py --date 2022-05-10
python -m scripts.shared_water_scores 2022-03-15 2022-05-10
python -m pytest -q
```

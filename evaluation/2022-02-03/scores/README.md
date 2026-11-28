# February held-out temperature errors

**Bicubic had the lowest mean block RMSE on 3 February 2022.** On the 69 supported blocks, the forest's RMSE averaged 0.132 K higher than bicubic and 0.013 K lower than TsHARP. The forest improved on bicubic in 10 blocks and on TsHARP in 21. Its larger gains in a subset of blocks brought its average just below TsHARP's. The study-wide decision requires the paired interval across evaluation dates and geographic blocks. This is the first of 32 intended dates. [Date summary](summary.json)

| Method | Mean block RMSE (K) | Pooled RMSE (K) | Pooled MAE (K) | Signed bias (K) | Pooled R² |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bicubic | 0.700 | 0.708 | 0.525 | +0.0004 | 0.909 |
| TsHARP | 0.845 | 0.884 | 0.624 | ≈0 | 0.858 |
| Random forest | 0.832 | 0.835 | 0.633 | ≈0 | 0.874 |

![Two maps of held-out block RMSE differences. Forest gains over TsHARP cluster in parts of western and northern Multan.](paired_differences.png)

Green marks a lower forest RMSE and brown a lower comparator RMSE. The cross marks the study centre. White areas have no score, including the central block that failed the buffered training rule. The scored footprint covers 98.2% of eligible area across Multan and 58.7% within 5 km of the centre.

## Errors by land cover

| WorldCover 2021 group | Scored 90 m cells | Blocks | Bicubic RMSE (K) | TsHARP RMSE (K) | Forest RMSE (K) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Built-up | 16,382 | 66 | 0.469 | 0.611 | 0.758 |
| Vegetation | 163,722 | 69 | 0.658 | 0.775 | 0.785 |
| Bare or sparse | 10,836 | 67 | 1.005 | 0.940 | 0.881 |
| Permanent water | 6,215 | 36 | 1.249 | 2.132 | 0.849 |
| Mixed | 37,592 | 69 | 0.775 | 1.048 | 1.035 |

The forest's largest improvement over bicubic was on water, where its pooled RMSE was 0.400 K lower. Bicubic's largest advantage over the forest was on built-up land, at 0.289 K. Other and unmapped groups contained zero scored cells. Classes use the historical 2021 labels and the registered 75% dominance threshold. [Class scores, including MAE, bias and R²](class_metrics.csv) · [Class scores by block](block_classes.csv)

The observed within-parent temperature standard deviation at 90 m was 0.829 K. Bicubic compressed that spread to 0.380 K. TsHARP and random forest amplified it to 1.103 and 1.215 K despite matching the observed 270 m parent means. The near-zero pooled bias of the corrected methods follows from that constraint. Accuracy at 10 m remains unknown.

## What was scored

Each supported 5.67 km block was held out once. The three methods predicted the same nine 90 m children in each eligible 270 m parent. All methods could use the observed coarse temperatures in the held-out block. TsHARP and the forest used training parents at least 22.14 km from the held-out block to fit their regressions. The 90 m target is aggregated Landsat surface temperature near native thermal resolution. [Frozen validation design](../../../design/validation.md) · [Footprint fixed before scoring](../README.md)

Each block receives equal weight in the registered date comparison. The paired differences subtract forest RMSE from comparator RMSE, so positive values favour the forest. The pooled metrics in the class table give each scored 90 m cell equal weight. A small edge block therefore contributes less to the pooled result than a full block. [Paired block differences](paired_blocks.csv) · [Block metrics](block_metrics.csv) · [Land-cover metrics](class_metrics.csv)

## Tuning and reproduction

The forest selected three parents per leaf in 59 outer blocks and ten in the other ten blocks. On block (4, 3), the original nested fitter reproduced both candidates' inner scores and every saved forest prediction. A separate calculation reproduced all three methods' block and land-cover metrics from the target and prediction arrays. Restarting the scoring command reused all 69 outer checkpoints and reproduced the numeric tables byte for byte.

The forest compared minimum leaf sizes 10 and 3 across 2,645 qualifying inner splits using the 270 m observations. In a pair of blocks A and B, the parents outside both buffers form the same training set when the block roles are reversed. The estimator, row order and seed are identical. Reusing the fit in those cases reduced the work to 1,366 pairs of training blocks for each candidate leaf size. Each direction retained its own held-out parents and RMSE. Each outer block then used an independent final fit on all its eligible training parents. [Inner scores for both candidates](tuning.csv) · [Per-block selection and fitted TsHARP coefficients](paired_blocks.csv)

From the repository root, run the following after preparing the February rasters. The worker count controls concurrent training sets. Each forest uses one worker and the registered seed. Completed inner fits and outer predictions are saved under the date's local `rasters/` directory, alongside the final held-out prediction arrays. The scoring command can reuse the recorded inner scores when their input and implementation fingerprints match.

```sh
python -m multan_thermal.score_evaluation --date 2022-02-03 --workers 8
python -m multan_thermal.plot_evaluation --date 2022-02-03
python -m pytest -q
```

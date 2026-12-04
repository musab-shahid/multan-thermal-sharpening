# How sharpening accuracy changed with scale in Multan

**The overall ranking reversed on all eight 2022 dates.** Bicubic interpolation had the lowest mean block error when sharpening from 270 m to 90 m. With an 810 m input and the same 90 m reference cells, random forest had the lowest error. All three methods lost accuracy at the larger jump. The increase in mean block RMSE was 0.405 K for the forest, 0.856 K for bicubic and 0.846 K for TsHARP. [Block scores](block_rmse.csv) · [Numerical results by date](results.json)

| Input → reference | Ratio | Bicubic RMSE (K) | TsHARP RMSE (K) | Forest RMSE (K) |
| --- | ---: | ---: | ---: | ---: |
| 270 → 90 m | 3× | **1.017** | 1.410 | 1.253 |
| 810 → 90 m | 9× | 1.873 | 2.256 | **1.658** |
| 810 → 270 m | 3× | 1.453 | 1.287 | **0.973** |

The first two rows score predictions against identical 90 m cells. The third uses the same 810 m footprints and a 270 m reference, showing that the same threefold ratio can give a different ranking at a different absolute scale. Each block has equal weight within its date and each date has equal weight in the table. These are descriptive transfer results. The original paired bootstrap intervals apply to the 270→90 m comparison on its full supported footprint. [Transfer protocol](../../design/eight_date_transfer.md) · [Original eight-date comparison](../2022_comparison/README.md)

![On every date bicubic had lower error at 270 to 90 m and the forest had lower error at 810 to 90 m. The largest ninefold forest advantage was on 3 June.](rank_by_date.png)

On the ninefold test the forest's advantage over bicubic ranged from 0.046 K on 17 October to 0.487 K on 3 June. Its average advantage was 0.215 K. The forest still exaggerated local contrasts. After removing each 810 m parent's mean, the predicted standard deviation among its 90 m children was 1.19–1.46 times the observed value across dates. TsHARP produced 1.31–1.92 times the observed spread and bicubic 0.27–0.33 times. The corrected forest and TsHARP predictions recovered every scored 810 m mean to within 2 × 10⁻¹³ K. Agreement of a coarse mean therefore leaves substantial uncertainty in the fine detail. [Spread, percentiles and parent discrepancies](results.json)

## Where the ranking changed

The forest had the lowest average ninefold RMSE over vegetation, bare or sparse land, water and mixed cells. Bicubic retained the lowest error over built-up land. Water had the largest errors for all three methods at both input scales. Each entry below averages eight date-specific RMSEs, pooling cells within a class on each date. The overall table above weights geographic blocks equally. [Daily class RMSE, MAE, bias and R²](class_scores.csv)

| 90 m land cover | Matched cell-date observations | 270 → 90 m bicubic / TsHARP / forest (K) | 810 → 90 m bicubic / TsHARP / forest (K) |
| --- | ---: | ---: | ---: |
| Built-up | 125,187 | **0.703** / 0.888 / 1.186 | **1.500** / 1.560 / 1.595 |
| Vegetation | 1,157,147 | **1.022** / 1.448 / 1.259 | 1.812 / 2.290 / **1.637** |
| Bare or sparse | 73,850 | 1.108 / 1.162 / **1.055** | 2.445 / 1.912 / **1.520** |
| Water | 24,938 | 1.976 / 3.648 / **1.494** | 4.100 / 7.242 / **3.052** |
| Mixed | 253,377 | **1.081** / 1.519 / 1.402 | 2.022 / 2.367 / **1.828** |

The WorldCover “other” and unmapped groups contained no scored cells. The following vegetation diagnostic uses all complete eligible 810 m footprints, including those outside the test folds. We fitted the TsHARP relationship at 270 m and 810 m over identical ground, then compared the temperature difference between low and high NDVI across the range both fits shared on that date. Vegetation-dominated footprints showed a larger fitted temperature drop at the coarser scale on all eight dates, by 0.35–1.35 K. The difference persisted on all eight dates when every child had to share the vegetation label. On built-up footprints the difference changed sign across dates. Only three dates had sufficient water-dominated footprints for this comparison. [Class fits, support counts and NDVI ranges](relationships.csv) · [Land-cover rules](../../design/land_cover.md)

## Footprint and fitting choices

Every 810 m input contained nine complete 270 m cells and 81 complete 90 m reference cells. The diagnostic used 534 held-out date–block combinations. Summing across dates, 1,634,499 of the original 1,820,520 scored cell-date observations remained (89.8%). These counts include repeated observations of the same location. [Block eligibility and exclusions](support.csv)

| 2022 date | Matched blocks | Matched 90 m cells | Original scored cells retained |
| --- | ---: | ---: | ---: |
| 3 February | 68 | 223,560 | 95.2% |
| 19 February | 66 | 196,668 | 87.8% |
| 15 March | 66 | 197,559 | 87.6% |
| 10 May | 68 | 211,815 | 90.8% |
| 3 June | 68 | 217,242 | 94.1% |
| 11 June | 68 | 226,071 | 96.0% |
| 7 September | 66 | 183,951 | 83.7% |
| 17 October | 64 | 177,633 | 81.8% |

The transfer protocol was committed as `1925207` before the new predictions. For each held-out 5.67 km block we refitted both models on 810 m training cells at least 22.14 km away. We carried over the forest leaf size selected by that block's original buffered 270 m training folds. This keeps settings paired across scale, while leaving open how a forest tuned specifically at 810 m would perform. Coarser input also changes the number of training observations and the spatial variation available to each model. The ninefold arm predicts directly from observed 810 m temperature and 90 m optical features. The archive of earlier predictions supplies the 270→90 m arm. [Implementation](../../multan_thermal/evaluation_transfer.py) · [Committed protocol](../../design/eight_date_transfer.md)

The proposed 90→10 m map has the same ninefold ratio at a finer absolute scale. There is no observed 10 m temperature here against which to measure its accuracy. For that map, the measurable claims concern agreement after re-aggregation and the amount of within-parent variation the model introduces.

## Reproduction

To reconstruct the nine table entries from the committed block scores, run `python -m scripts.verify_eight_date_transfer --tables-only` from the repository root. This also checks each date's mean and matched footprint size.

From the repository root, run with the eight audited evaluation raster sets, original held-out prediction archives, the cached optical inputs and the shared WorldCover overlay. The first command saves the transfer predictions alongside each date's ignored rasters and regenerates the small tables. The separate verifier reconstructs the support from projected edges, checks 810 m means directly against their 81 reference cells and recomputes each block RMSE and class metric from the prediction rasters. [Independent verification](../../scripts/verify_eight_date_transfer.py) · [Synthetic forest and predictor tests](../../tests/test_evaluation_transfer.py)

```sh
python -m multan_thermal.evaluation_transfer --cache-dir ../.tools/multan-evaluation
python -m scripts.verify_eight_date_transfer
python -m scripts.plot_eight_date_transfer
python -m pytest -q
```

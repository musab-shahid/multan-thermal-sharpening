# Which method sharpened Multan temperatures most accurately?

**Bicubic interpolation had the lowest mean held-out block RMSE on all eight 2022 dates.** Its average error was 1.030 K, followed by random forest at 1.260 K and TsHARP at 1.428 K. Each method sharpened the same 270 m temperatures and was scored against Landsat surface temperature aggregated near its native thermal resolution on a 90 m grid. [Numerical results](results.json) · [Validation design](../../design/validation.md)

| Registered comparison | Lower RMSE | Mean RMSE reduction (K) | 95% bootstrap interval for the reduction (K) | What the interval supports |
| --- | --- | ---: | ---: | --- |
| Primary, forest versus bicubic | Bicubic | 0.230 | 0.166 to 0.298 | Bicubic's advantage exceeds the 0.1 K practical margin. |
| Secondary, forest versus TsHARP | Forest | 0.169 | 0.060 to 0.287 | The forest's advantage is positive. Gains below 0.1 K remain plausible. |

The table reports the reduction in the direction of the lower-error method. The figure and data file use the registered sign convention of comparator RMSE minus forest RMSE. The intervals apply to separate comparisons. They describe mean block RMSE on the supported area across these eight clear-sky dates. [Signed results](results.json)

![Signed paired RMSE differences. The bicubic-minus-forest interval lies below −0.1 K. The TsHARP-minus-forest interval is above zero and spans +0.1 K. Grey points show the eight date means.](paired_intervals.png)

## What changed across dates?

All eight dates gave the same overall ranking, although the size of each advantage varied. The forest improved on TsHARP by just 0.003 K on 7 September and by 0.367 K on 11 June. Each date link includes its scoring footprint and errors by land cover.

| Landsat date | Bicubic minus forest (K) | TsHARP minus forest (K) |
| --- | ---: | ---: |
| [3 February](../2022-02-03/scores/README.md) | −0.132 | +0.013 |
| [19 February](../2022-02-19/scores/README.md) | −0.188 | +0.087 |
| [15 March](../2022-03-15/scores/README.md) | −0.137 | +0.151 |
| [10 May](../2022-05-10/scores/README.md) | −0.165 | +0.142 |
| [3 June](../2022-06-03/scores/README.md) | −0.267 | +0.283 |
| [11 June](../2022-06-11/scores/README.md) | −0.296 | +0.367 |
| [7 September](../2022-09-07/scores/README.md) | −0.330 | +0.003 |
| [17 October](../2022-10-17/scores/README.md) | −0.326 | +0.304 |

## Which parts of Multan contributed?

The three methods scored identical cells on each date. Across the eight dates, 98.2% of the eligible area contributed to scoring, including 58.8% within 5 km of the centre. The table gives mean area per date in km². Retention is total scored area divided by total eligible area across the dates. Distance zones and land-cover groups each partition the same area. [Coverage data](results.json) · [Land-cover grouping](../../design/land_cover.md)

| Area | Eligible (km²) | Scored (km²) | Omitted (km²) | Retained |
| --- | ---: | ---: | ---: | ---: |
| **All** | **1,877.03** | **1,843.28** | **33.75** | **98.20%** |
| Under 5 km from centre | 77.85 | 45.80 | 32.05 | 58.83% |
| 5 to under 15 km | 618.10 | 618.10 | 0.00 | 100% |
| 15 km and beyond | 1,181.08 | 1,179.38 | 1.70 | 99.86% |
| Built-up | 152.67 | 132.47 | 20.20 | 86.77% |
| Vegetation | 1,305.20 | 1,300.01 | 5.18 | 99.60% |
| Bare or sparse | 87.45 | 86.28 | 1.17 | 98.67% |
| Water | 34.75 | 34.74 | 0.01 | 99.97% |
| Mixed | 296.97 | 289.77 | 7.19 | 97.58% |
| Other | 0.00 | 0.00 | 0.00 | — |
| Unmapped | 0.00 | 0.00 | 0.00 | — |

The same 202,095 reference cells contributed on every date, covering 1,636.97 km² or 83.1% of the study area. Water illustrates the difference between retaining eligible area on a given date and observing the same locations through time. Only 217 water-labelled cells were scored on all eight dates. The forest had the lowest pooled water RMSE on each date even at those fixed locations. That class result is descriptive. [Eight-date geographic overlap](../2022-10-17/README.md#coverage-across-all-eight-2022-dates) · [Fixed-location water analysis](../2022-10-17/scores/README.md#verification-and-reproduction)

## How the intervals were estimated

Within each date and held-out block, we subtracted forest RMSE from each comparator's RMSE on the same 90 m cells. We gave each supported block equal weight within its date, then gave the eight dates equal weight. Block IDs refer to fixed 5.67 km squares. The same 69 IDs recur on all eight dates, giving 552 paired date–block observations.

Each bootstrap replicate sampled eight whole dates and 69 geographic IDs independently with replacement. The sampled block IDs were reused on every selected date and for both comparisons. All 50,000 replicates retained observations. The reported endpoints are the 2.5th and 97.5th percentiles. Resampling respects the recurrence of a location across dates, but nearby blocks may still have correlated errors. The 22.14 km buffer separates test blocks from training observations. Temporal replication comes from eight dates in one year, two per season. [Bootstrap implementation](../../multan_thermal/paired_bootstrap.py) · [Spatial design](../../design/validation.md)

The original manifest specified 32 evaluation dates across 2022–2025. We closed the evaluation at eight for workload reasons after reviewing the individual 2022 scores. The method comparisons, weights and practical margin were set before scoring. The eight-date scope and numerical bootstrap settings were recorded in commit `d80370c` before calculating these intervals. This limits the claim to the 2022 sample. Accuracy at 10 m remains unknown. Any future 10 m map can be checked for agreement with observed temperatures after re-aggregation. [Scope decision](../../design/validation.md#eight-date-scope-decision-2-december-2026) · [Original manifest](../../design/analysis_dates.csv)

## Reproduction

Run these commands from the repository root. The calculation uses the committed score and coverage tables and runs offline. A separate calculation starts from the three individual method RMSEs, weights them by the number of times each block and date was drawn, and checks both estimated differences and all four interval endpoints to within 10⁻¹² K. [Independent calculation](../../scripts/verify_paired_bootstrap.py) · [Synthetic checks](../../tests/test_paired_bootstrap.py)

```sh
python -m multan_thermal.paired_bootstrap
python -m scripts.verify_paired_bootstrap
python -m scripts.plot_paired_bootstrap
python -m pytest -q
```

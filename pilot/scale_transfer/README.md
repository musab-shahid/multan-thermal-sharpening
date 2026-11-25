# Held-out transfer from 810 m in the April design block

**Bicubic had the lower RMSE at both targets.** On the same 3,969 cells at 90 m, using 810 m inputs increased bicubic RMSE from 0.795 to 1.464 K and TsHARP RMSE from 1.621 to 2.851 K. TsHARP reproduced every observed 810 m mean, but the predicted variation among its 90 m children was 2.54 times the observed variation, measured by standard deviation.

## Protocol

Recorded before generating these predictions. Use only the 29 April 2024 design pair and the previously selected 5.67 km block (row 4, column 3). Use the matched 810 m temperature and NDVI grids from the preceding scale check. The test block spans seven 810 m parents per side. Apply the frozen 22.14 km edge-to-edge buffer in metres to the 810 m parent footprints. Fit one pooled TsHARP regression on eligible 810 m training parents outside the buffer and record the support counts and coefficients. Require at least 100 training parents, two training blocks containing ten or more parents each, and ten test parents. Both baselines have fixed settings. There is no tuning in this diagnostic. [Original block selection](../block_comparison/README.md) · [Grid construction](../scale_check/README.md)

Produce four predictions before opening either target temperature raster for scoring. Apply the same TsHARP coefficients directly to NDVI at 270 m and at 90 m. Add one constant per observed 810 m parent so its nine or 81 predicted children average to its temperature. The 90 m prediction takes only 810 m temperature and 90 m NDVI as image inputs to the fitted model. Bicubic uses the same observed 810 m temperature field, the existing Keys kernel and edge handling, evaluated directly at each target's cell centres with no mean correction.

Score both methods on all children of exactly the same eligible 810 m test parents. Require identical prediction masks and check every reference mean against the stored 810 m observation within 0.00005 K. Require corrected predictions to reproduce it within 1e-10 K. Report RMSE, MAE, signed bias, unitless R², within-810 m spread and anomaly correlation. Report errors by the existing WorldCover label at the target resolution. [Land-cover rule](../../design/land_cover.md)

As a same-target comparison, re-score the saved B0 and B1 predictions from the earlier 270→90 m run on the common 90 m cells. Check coordinates, mask coverage and reference values before comparing. That comparison changes the coarse input and the scale of the TsHARP fit together. The 810→270 m and 810→90 m scores also use different reference resolutions. All contrasts describe this one design date and block. The confirmatory bootstrap uses the separate evaluation cohort.

## Results

All 49 test parents had complete coverage at both targets. The 22.14 km buffer excluded 2,165 eligible 810 m parents, leaving 198 for fitting across 14 occupied blocks. Nine training blocks had at least ten parents. The fitted temperature in kelvin was `270.551 + 51.023 × (1 − NDVI)^0.625`. Both predictions used these coefficients for TsHARP and the same observed 810 m temperatures for parent correction. The two target temperature rasters entered the run after all four predictions had been generated.

| Target | Method | Scored cells | RMSE (K) | MAE (K) | Bias (K) | R² | Within-parent SD (K) | Anomaly correlation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 270 m | Bicubic | 441 | 1.131 | 0.826 | −0.0033 | 0.720 | 0.506 | 0.440 |
| 270 m | TsHARP | 441 | 1.713 | 1.302 | ≈0 | 0.357 | 2.683 | 0.876 |
| 90 m | Bicubic | 3,969 | 1.464 | 1.072 | −0.0035 | 0.610 | 0.543 | 0.389 |
| 90 m | TsHARP | 3,969 | 2.851 | 2.144 | ≈0 | −0.480 | 3.967 | 0.811 |

The observed within-parent standard deviation was **1.228 K at 270 m** and **1.560 K at 90 m**. TsHARP followed the locations of warmer and cooler children more closely than bicubic on both grids, but it exaggerated their departures from the parent mean. At 90 m its central 96% of predicted departures ran from −10.53 to +6.50 K. The observed interval was −3.74 to +3.03 K. Bicubic compressed it to −1.34 to +1.23 K. Parent-mean correction held to within 1.14 × 10⁻¹³ K for TsHARP. The largest reference-to-parent difference was 0.000020 K. [Scores, settings and input hashes](results.json)

![Observed temperatures at 270 m and 90 m alongside bicubic and TsHARP prediction errors on the same held-out block.](errors.png)

Red in the error maps means the prediction was warmer than the reference. The four error panels share one colour scale. Some bicubic interpolation weights extended beyond the block into missing coarse cells. The prespecified nearest-valid fill contributed to 15 of 441 predictions at 270 m and 228 of 3,969 predictions at 90 m. Every scored parent itself had an observed temperature.

Among the 1,252 vegetation-labelled 90 m cells, TsHARP averaged **1.48 K too cool**. Among the 1,489 built-up cells, it averaged **0.94 K too warm**. These local errors coexist with the near-zero signed bias for the whole block. Bicubic had lower RMSE for all four represented classes at 90 m. No test cell at either scale was dominated by water in the 2021 WorldCover map. [Class scores and coverage at both targets](class_scores.csv)

The direct 810→90 m run used the same ninefold ratio contemplated for the final 90→10 m map. Here the 90 m target has a Landsat reference near the instrument's native thermal resolution. These errors show what happened at that observable scale on one date. Accuracy at 10 m remains unknown.

## Reproduction

The protocol was committed as `a6bb1db` before prediction. With the April pilot rasters in place, run the commands below from the repository root. The sample archive contains the 7 × 7 observed parent temperatures and mask, the two target references and the four predictions with their projected origin and CRS. Independent pixel calculations using the source rasters reproduced all four predictions to within 6 × 10⁻¹³ K. [Block arrays](cells.npz) · [Direct transfer implementation](../../multan_thermal/pilot_transfer.py) · [Ninefold synthetic tests](../../tests/test_scale_transfer.py)

```sh
python -m multan_thermal.pilot_transfer
python -m pytest -q
```

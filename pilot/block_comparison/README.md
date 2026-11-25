# Single-block sharpening check

Use the April 29 design-only date and frozen 21-parent block width. Before generating predictions, select the supported outer block whose geometric centre is nearest the fixed Multan study centre in projected metres. Break a tie by block row, then column. This exercises a supported area close to the urban centre, where spatial buffering costs the most coverage. The selected block is **(4, 3)**, 5.26 km from the centre. Its audit record has 441 test parents, 2,552 training parents and 18 qualifying inner blocks. [Support audit](../spatial_support/outer_folds.csv)

Predict B0, B1 and M1 using the existing methods and frozen settings. Compare all 3,969 children of those 441 parents. Require the predicted mask of every method to equal the expected mask exactly. Open the 90 m temperature reference for scoring after prediction. Check its re-aggregated means against the stored coarse input within 0.000031 K, allowing for float32 storage. For the two corrected methods also check their predicted means against the coarse input within 1e-10 K in float64.

Report RMSE, MAE, signed bias and unitless R² on the identical cells. For spatial detail, subtract each group's own nine-child mean from each child. Report the root mean of the squared anomalies (pooled within-parent standard deviation), its ratio to the reference, and predicted versus observed anomaly correlation. Report absolute-temperature and anomaly 2nd/98th percentiles and mean and maximum absolute parent-mean discrepancies. All these quantities describe one design block. The paired decision rule applies later to the evaluation cohort.

## Results

Bicubic had the lowest 90 m RMSE in this block. TsHARP and M1 tracked the locations of warm and cool children more closely by anomaly correlation, but both amplified the temperature contrasts. The Landsat reference's within-parent standard deviation was **0.962 K**. All three prediction masks matched the 3,969-cell scoring footprint exactly.

| Method | RMSE (K) | MAE (K) | Signed bias (K) | R² | Within-parent SD (K) | Predicted / observed SD | Anomaly correlation |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B0 · Bicubic | 0.795 | 0.572 | +0.00472 | 0.885 | 0.459 | 0.477 | 0.637 |
| B1 · TsHARP | 1.621 | 1.177 | +0.00000004 | 0.522 | 2.220 | 2.307 | 0.756 |
| M1 · Random forest | 1.111 | 0.853 | +0.00000004 | 0.775 | 1.630 | 1.694 | 0.749 |

![Landsat reference and three predictions at 90 m, with their within-parent anomalies below](comparison.png)

The top row uses a common temperature scale. The bottom row gives each 90 m child's departure from the mean of its own 270 m parent in that panel. Each row shares one stretch across all four panels. Red and blue mark warmer and cooler children in the bottom row. For example, the central 96% of observed anomalies ranged from −2.334 to +2.164 K. Bicubic narrowed that interval to −1.058 to +0.984 K. M1 widened it to −3.752 to +3.389 K, and TsHARP to −5.562 to +4.622 K. The full temperature and anomaly percentiles are in the results file.

The largest absolute discrepancy between a re-aggregated prediction and its observed coarse mean was 0.940 K for bicubic (mean absolute discrepancy 0.178 K). The two corrected models matched every parent within 1.14 × 10⁻¹³ K. The saved 90 m reference itself matched the separately stored coarse temperatures to within 0.000021 K. Thus near-zero signed bias for the corrected methods is expected even when individual children have substantial errors.

Both regression models used the same 2,552 coarse training parents. The outer buffer excluded 20,892 parents. M1 selected leaf size 3 on its 18 qualifying inner blocks, with equal-block mean **coarse** RMSE of 2.295 K compared with 2.424 K for leaf size 10. Predictions and methods were fixed before opening the fine temperatures for scoring. Block selection and diagnostics were recorded in local commit `16d208f`. One design date and block cannot support the project's bootstrap decision.

From the project directory, run `python -m multan_thermal.pilot_block` with the four pilot GeoTIFFs in `pilot/rasters/`. Run `python -m pytest -q` for the tests. The sample archive contains the aligned 63 × 63 reference and three prediction arrays, the 21 × 21 observed parent grid, a common child mask and grid coordinates. The upper-left pixel edge is (152,385 m E, 3,344,205 m N) in EPSG:32643. [Cell arrays](cells.npz) · [Full diagnostics, model settings and input hashes](results.json)

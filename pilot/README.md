# Multan temperature aggregation pilot

On 29 April 2024, Landsat 9 and Sentinel-2A observed Multan on the same day. This pilot produces the two inputs for the first sharpening experiment. The 90 m reference is an average of the delivered Landsat temperature product, whose thermal observations have approximately 100 m native resolution. The 270 m input contains the means of those reference cells. The contrast in the figure shows how much spatial detail a downscaler would have to recover. Any eventual 10 m estimate will require a separate check after re-aggregation. [Scene review](../review/ee_checks/2024-04-29.json) · [Landsat 9 band resolutions](https://www.usgs.gov/landsat-missions/landsat-9)

![Temperature across the Multan study area and the same city window at 90 m and 270 m](multan_pilot.png)

## Grid and coverage

The temperature band is delivered in WGS 84 / UTM zone 43N (EPSG:32643). Its 30 m pixel edges begin at easting 103,785 m and northing 3,474,615 m. The study window starts at (135,375 m E, 3,366,885 m N) and spans 1,674 columns by 1,701 rows. Its four edges follow 810 m grid lines measured from the Landsat origin. The 90 m and 270 m grids share that upper-left corner and outer extent. The earlier scene-review counts used zone 42N to screen coverage. Only the optical mask needs sampling onto the Landsat grid for this pilot. All later paired analyses should use the analysis-grid mask. [Grid definition](grid.json) · [Earth Engine guidance on pixel alignment](https://developers.google.com/earth-engine/guides/exporting_images)

A 30 m sample qualifies when it lies inside the study polygon, has a valid temperature DN (293–65,535), has `QA_PIXEL` bits 0–5 clear and `QA_RADSAT` equal to zero, and passes the reviewed Sentinel-2 mask. The optical mask keeps SCL classes 4, 5 and 6 with valid blue, green, red, NIR and SWIR1 bands, sampled by nearest neighbour. Water is eligible. Convert each retained temperature to kelvin with `DN × 0.00341802 + 149`. [USGS scale and valid range](https://www.usgs.gov/faqs/how-do-i-use-a-scale-factor-landsat-level-2-science-products) · [Reused optical mask](../scripts/review_scenes.py)

For this pilot I chose complete coverage at each step. A 90 m cell needs all nine 30 m samples. A 270 m cell needs all nine 90 m cells. This gives each original sample equal weight and prevents clouds, fill and area outside the boundary from affecting a mean. It also removes some valid reference cells near gaps. The two support rasters give the number of eligible children (0–9) for every cell, including incomplete ones.

| Quantity | Cells |
| --- | ---: |
| 30 m cells inside the study polygon | 2,189,053 |
| 30 m cells passing both masks inside the polygon | 2,051,245 |
| 90 m reference cells with all nine samples | 223,432 |
| 270 m inputs with all nine reference cells | 23,917 |
| 90 m reference cells available for paired comparison | 215,253 |
| Valid 90 m reference cells outside complete 270 m parents | 8,179 |

The common area covers 88.50% of the polygon's 30 m grid cells. To reconstruct the paired mask, expand each valid 270 m parent to its nine 90 m children. For accuracy metrics this is the starting mask shared by all methods. The additional 8,179 reference cells remain available in the 90 m GeoTIFF. [Machine-readable checks](checks.json)

## Verification and sample

The builder reopened all four GeoTIFFs and checked their dimensions, pixel size, coordinates, projection tags and values. A second calculation added the original integer DNs at each child offset, converted their means to kelvin, and checked the stored temperature and missing-data pattern of every output cell. The largest absolute difference was 0.00001526 K at either scale, within float32 storage precision. This check establishes aggregation fidelity. Model accuracy will require predictions on held-out data.

The local `rasters/` directory contains `reference_90m_K.tif`, `coarse_270m_K.tif` and the `valid_children_90m.tif` and `valid_children_270m.tif` count layers. Temperature rasters use float32 and a nodata value of −9999. Counts use unsigned bytes, with zero denoting no eligible children. A small downloadable window contains 27 × 27 original DN and QA samples, their expected 9 × 9 reference and 3 × 3 coarse arrays in kelvin, plus the corner coordinates and CRS. The window includes complete, partial and empty groups. [Sample NPZ](sample.npz) · [Offline sample test](../tests/test_pilot_sample.py)

## Reproduction

Run these commands from the project directory using Python with the Earth Engine API, NumPy, Pillow, pyproj, tifffile, matplotlib and pytest. The first command uses an authenticated Earth Engine project. To repeat the aggregation from an existing cache, start at the second command. The sample and synthetic tests run offline with NumPy and pytest alone.

```sh
python scripts/fetch_pilot.py --project YOUR_EE_PROJECT --output ../.tools/multan-pilot-20240429/inputs.npz
python -m multan_thermal.pilot --input ../.tools/multan-pilot-20240429/inputs.npz
python scripts/plot_pilot.py
python -m pytest -q
```

## Sentinel-2 predictors for 29 April

The two seven-band GeoTIFFs match their temperature rasters in CRS, pixel size, corner coordinates and dimensions. Each band uses float32 with −9999 for missing data. They are available locally in `pilot/rasters/` as `predictors_90m.tif` and `predictors_270m.tif`. All seven bands share the same validity mask within each file. [Predictor counts, ranges and verification](predictor_checks.json)

| Band order | Predictor | Definition |
| ---: | --- | --- |
| 1 | Red reflectance | B4 |
| 2 | Near-infrared reflectance | B8 |
| 3 | Shortwave-infrared reflectance | B11 |
| 4 | NDVI | (B8 − B4) / (B8 + B4) |
| 5 | NDBI | (B11 − B8) / (B11 + B8) |
| 6 | MNDWI | (B3 − B11) / (B3 + B11) |
| 7 | Bare-soil index (BSI) | ((B11 + B4) − (B8 + B2)) / ((B11 + B4) + (B8 + B2)) |

The optical tile is in UTM zone 42N. Earth Engine weighted each source pixel by its overlap with the 90 m Landsat cell in zone 43N. B2, B3, B4 and B8 contributed at 10 m. B11 contributed at its native 20 m. The harmonized digital numbers were multiplied by 0.0001 to obtain unitless surface reflectance. For the 270 m inputs, the code averaged nine eligible 90 m reflectances before computing each index. This follows the same reflectance-first definition at both scales. [Earth Engine Sentinel-2 catalog](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED) · [Area-weighted reduction](https://developers.google.com/earth-engine/apidocs/ee-image-reduceresolution)

A 90 m cell must pass the temperature mask and have optical coverage across its footprint. The optical check combines SCL classes 4–6 and all five band validity flags on the nested native 10 m lattice, then checks for any contributing invalid pixel. A zero denominator makes an index undefined and excludes the cell from all seven bands. On this date the footprint check removed **887** of the 223,432 eligible temperature references. Undefined indices removed **zero** further cells. At 270 m, requiring all nine eligible children removed **32** of the 23,917 temperature parents.

For a paired comparison, take the validity mask of band 1 in the 270 m predictor file and expand each valid parent to its nine children on the 90 m grid. This yields **23,885 parents and 214,965 paired reference cells**. The 90 m predictor file has 222,545 valid cells in total, including valid children of incomplete parents.

As an independent spatial check, the builder projected the four corners of one central 90 m cell onto the Sentinel-2 grid, intersected that polygon with native pixel rectangles and averaged each band by overlap area. The cell intersected 100 native pixels in each 10 m band and 25 in the 20 m SWIR band. All five means matched the Earth Engine values within 0.000000006 reflectance. The saved file checks cover every pixel. The independent polygon check covers this one location. [Source-window check](../multan_thermal/optical_window.py)

With the temperature GeoTIFFs already built, run the following from the project directory. The native-window check also uses Shapely. The second command can be rerun offline.

```sh
python scripts/fetch_predictors.py --project YOUR_EE_PROJECT --output ../.tools/multan-pilot-20240429/optical.npz
python -m multan_thermal.build_predictors --input ../.tools/multan-pilot-20240429/optical.npz
python -m pytest -q
```

## Residual variogram and fold feasibility

The April 29 pilot gives an **operational range of 22.14 km**. Fitting TsHARP to 23,885 eligible 270 m parents gave the coarse relation `T = 284.611 + 33.168 × (1 − NDVI)^0.625` in kelvin. We analysed the residuals before parent correction. Their sample variance was 3.656 K². The all-directions curve first sustained the specified 95% threshold (3.473 K²) in the bin ending at 22.14 km. It was still rising near the maximum lag. Directional crossings were 12.42 km northwest–southeast, 18.36 km north–south and 21.06 km east–west. The northeast–southwest curve stayed below the shared threshold throughout. These measurements come from one clear spring date.

![Empirical semivariograms for coarse pilot residuals across all directions and in four compass sectors](variogram.png)

The estimator used all 175,478,258 distinct pairs within 24.84 km and 540 m distance bins. Points are plotted at bin midpoints and the vertical line marks the upper edge used by the selection rule. Linear cross-correlations on the masked raster give the pairwise sums to numerical precision. Direct enumeration on a synthetic masked grid independently verifies every directional count and semivariance. The pairs share pixels and cannot serve as independent bootstrap units. [Empirical bins](variogram.csv) · [Estimator tests](../tests/test_variogram.py)

All four layouts use the **same 22.14 km edge-to-edge buffer**. Counts refer to eligible 270 m parents. The first two layouts follow the rule recorded before fitting. The smaller widths were explored after the primary layout produced an empty training fold.

| Block width | Occupied blocks | Minimum training parents | Median training parents | Test parents in folds with no training |
| --- | ---: | ---: | ---: | ---: |
| 22.14 km, primary | 8 | 0 | 7,255.5 | 6,666 |
| 44.28 km, double width | 3 | 0 | 8,590 | 20,369 |
| 11.07 km, exploratory | 24 | 0 | 10,189.5 | 1,681 |
| 5.67 km, exploratory | 71 | 5 | 10,363 | 0 |

The primary layout cannot score block (1, 1), which contains 27.9% of eligible pilot parents. Dropping it would change the geographic population in the comparison. With 5.67 km blocks, all 71 folds have some training data, but block (4, 4) has five training parents for 441 test parents. Four boundary blocks also contain fewer than ten test parents. This prompted the nested training-support audit below. [Per-block counts, curve crossings and input hashes](range_checks.json)

Git commit `96006fd` recorded the pilot/reserve allocation, range-selection rule and paired comparisons before fitting. The analysis read only the two coarse GeoTIFFs. To reproduce it from the project directory, run the commands below after building those rasters. [Design record](../design/validation.md) · [Analysis manifest](../design/analysis_dates.csv)

```sh
python -m multan_thermal.pilot_range
python -m pytest -q
```

## Spatial trend and nested training support

Across the April pilot, raw TsHARP residuals increased by 0.062 K per km eastward and decreased by 0.051 K per km northward in a fitted plane. Its in-sample fit accounted for **22.3% of residual variance**, which fell from 3.656 to 2.843 K² after subtracting the plane. Using the same pairs and each series' own variance, the all-directions crossing fell from **22.14 to 12.42 km**. The northeast–southwest curve still did not sustain its threshold within 24.84 km. The geographic gradient accounts for part of the long-range pattern on this date. It has no role in the predictor set or in held-out predictions. [Diagnostic curves](spatial_support/variograms.csv)

![Coarse pilot residual maps before and after removing a plane, the supported test area, and the normalized empirical variograms](spatial_support/pilot_support.png)

Each candidate kept the raw 22.14 km edge buffer in **both** levels of validation. The support minima and width-selection rule were committed before this follow-up audit. Count one training block when at least ten parents remain in it. For a fit require at least 100 parents and two such blocks. For tuning require at least three qualifying inner validation blocks, each containing at least ten test parents. The same ten-parent minimum applies to the outer test block. These are study design choices. Future date masks will determine where the comparison can be scored. [Rules and rationale](../design/validation.md)

| Block width | Outer folds supported / occupied | Supported test parents | Eligible pilot area retained |
| --- | ---: | ---: | ---: |
| 22.14 km | 3 / 8 | 4,723 | 19.8% |
| 44.28 km | 0 / 3 | 0 | 0.0% |
| 11.07 km | 22 / 24 | 22,196 | 92.9% |
| **5.67 km** | **66 / 71** | **23,429** | **98.1%** |

At the selected width, supported outer fits had **13–48** qualifying training blocks and **9–47** qualifying inner validation blocks. Across the 2,305 qualifying inner splits in those outer folds, inner fits had 2–36 qualifying training blocks and 102–10,413 parents. The omitted central block had only five training parents after buffering and zero qualifying inner folds. It accounts for 441 of the 456 omitted test parents. Four boundary blocks accounted for the remaining 15 because each held fewer than ten test parents. [Per-outer-fold counts](spatial_support/outer_folds.csv) · [Per-inner-split counts](spatial_support/inner_folds.csv)

| Projected distance from study centre | Eligible parents | Supported parents | Eligible area retained | Mean raw residual |
| --- | ---: | ---: | ---: | ---: |
| Under 5 km | 1,073 | 632 | 58.9% | −0.059 K |
| 5 to under 15 km | 8,404 | 8,404 | 100.0% | −0.240 K |
| 15 km and beyond | 14,408 | 14,393 | 99.9% | +0.144 K |

The centre and outer fringe are defined here by distance from the study centre. Land-cover class results require the separate WorldCover overlay. A positive residual means the observed coarse temperature was warmer than its TsHARP estimate. White areas on the maps had no eligible parent. The map and counts explain why high overall coverage alone is inadequate for a claim about central Multan. [Audit values](spatial_support/audit.json) · [Frozen geometry](../design/spatial_geometry.json)

Run `python -m multan_thermal.pilot_support` from the project directory to reproduce the audit and figure from the two pilot GeoTIFFs and the previous range report. Run `python -m pytest -q` for the synthetic checks.

## Next session

The single-block run is complete. On the same 3,969 reference cells, bicubic had the lowest RMSE, while TsHARP and M1 matched parent means and amplified within-parent contrasts. [Pilot comparison, maps and reproducible sample](block_comparison/README.md)

The WorldCover overlay is complete at 90 m and 270 m. Mixed cells accounted for 29.2% of the scored block, and the coverage audit found substantially lower spatial support for built-up cells than for vegetation. [Class scores, coverage and overlay](worldcover/README.md)

The 810 m grid is complete. Across 2,412 matched footprints, the pooled TsHARP temperature contrast over the same NDVI interval grew from 5.80 K at 270 m to 6.95 K at 810 m. [Matched fits by land cover and sensitivity to child labels](scale_check/README.md)

The April block now has direct 810→270 m and 810→90 m tests. Bicubic had the lower RMSE at both targets. With 810 m input, TsHARP amplified within-parent variation at 90 m by a factor of 2.54 in standard deviation. [Scale-transfer report, error maps and sample](scale_transfer/README.md)

The February 2022 pair is ready for evaluation. Its frozen footprint contains 69 supported blocks and 234,747 reference cells. The next session will start the paired B0, B1 and M1 comparison on that footprint. [February coverage audit](../evaluation/2022-02-03/README.md)

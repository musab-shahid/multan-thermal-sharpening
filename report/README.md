# Sharpening Landsat surface temperature in Multan

Musab Shahid  ·  Independent Earth observation project  ·  4 December 2026

Landsat 8 and 9 measure thermal radiation at about 100 m. Their surface-temperature product is delivered on a 30 m grid. With no independent 10 m temperature observations for this study, I tested how much detail three methods recovered on a 90 m grid close to the sensor’s native resolution. At 10 m, the measurable claim is agreement after averaging back to Landsat. [USGS sensor specifications](https://www.usgs.gov/centers/eros/science/usgs-eros-archive-landsat-archives-landsat-8-9-operational-land-imager-and)

**The best method depended on the input scale.** Bicubic interpolation had the lowest error on all eight dates when sharpening from 270 m to 90 m. When the available temperature was coarsened to 810 m, random forest had the lowest error on every date at the same 90 m locations. Even then, the forest exaggerated temperature differences within a coarse cell.

### Observations and reference grid

The study covers Multan, Pakistan, and its agricultural fringe within 25 km of the city centre. I paired clear-sky Landsat Collection 2 Level 2 surface temperature with harmonized Sentinel-2 surface reflectance. The 2022 Landsat dates were 3 and 19 February, 15 March, 10 May, 3 and 11 June, 7 September and 17 October. Four optical acquisitions fell on the same day, three differed by one day and one differed by two. The review included visual inspection for haze and changes between acquisitions. [Scene manifest](../design/analysis_dates.csv) · [Review decisions](../review/scene_review.csv)

I applied Landsat quality and saturation masks, converted the thermal band to kelvin, and retained Sentinel-2 scene classes 4 to 6. An aligned 3 × 3 mean of valid 30 m product cells formed each 90 m reference cell. I averaged nine complete 90 m cells to make each 270 m input and repeated the operation for the 810 m test. All methods used identical reference cells within each comparison. These averages approximate the change in grid scale. The sensor’s actual thermal footprint has its own spatial response.

### Three ways to estimate the finer temperatures

| Method | What determines the detail inside a coarse cell? |
| --- | --- |
| Bicubic interpolation | A cubic kernel interpolates neighbouring coarse temperatures. The method uses no optical predictors. |
| TsHARP | A regression fitted per date and training fold relates temperature to (1 − NDVI)^0.625. I implemented the fit and correction from scratch. |
| Random forest | A 64-tree regression uses red, near-infrared and shortwave-infrared reflectance, plus indices for vegetation, built surfaces, water and bare soil. |

Both fitted models assume the coarse temperature–reflectance relationship carries to finer cells. I added one offset per coarse cell so its fine predictions average to the observed temperature. The model still determines where the hot and cool areas fall. [Baseline implementation](../multan_thermal/baselines.py) · [Forest implementation](../multan_thermal/forest.py)

<!-- page -->

## What the 90 m reference could resolve

Mean held-out block root-mean-square error (RMSE) across eight dates was **1.030 K for bicubic, 1.260 K for random forest and 1.428 K for TsHARP**.

| Registered comparison | Lower-error method | Mean RMSE advantage | 95% interval for the advantage |
| --- | --- | ---: | ---: |
| Primary · forest versus bicubic | Bicubic | 0.230 K | 0.166 to 0.298 K |
| Secondary · forest versus TsHARP | Forest | 0.169 K | 0.060 to 0.287 K |

The rule committed before scoring required the paired interval to exclude zero. Bicubic’s advantage also cleared the prespecified practical margin of 0.1 K. The forest improved on TsHARP, although its advantage could be smaller than that margin. [Registered decision rule](../design/validation.md) · [Full-precision estimates](../evaluation/2022_comparison/results.json)

![Paired differences in held-out RMSE with the 95% bootstrap intervals and eight individual date means.](../evaluation/2022_comparison/paired_intervals.png)

*Figure 1. Positive signed differences favour the forest. The table expresses each difference in the direction of the lower-error method.*

### How the comparison was held out

A separate April 2024 pilot supplied a 22.14 km buffer from its residual variogram. Training coverage determined the 5.67 km block width. I implemented the buffered splitter and tuned forest leaf size only in the inner training folds. Each date contributed the same 69 geographic blocks, with identical test pixels for all methods on that date.

I averaged paired block differences within dates, then weighted dates equally. In 50,000 bootstrap replicates I resampled whole dates and block IDs independently with replacement, keeping the same drawn locations across dates and methods. Nearby blocks may still share errors. Tests covered 98.2% of eligible area overall and 58.8% within 5 km of the centre.

The manifest originally specified 32 dates across 2022–2025. I stopped for workload reasons after seeing the eight 2022 scores and before computing the intervals. Two clear-sky dates per season support this one-year comparison. Performance on unseen dates remains untested.

<!-- page -->

## A ninefold jump changed the ranking

To isolate the effect of a coarser input on a common target, I re-scored the original predictions on the 90 m cells that also belonged to complete 810 m footprints. The matched comparison retained 89.8% of the original scored cell-date observations across 534 held-out date–block combinations. The forest retained each block’s previously selected leaf size and was refitted on its buffered 810 m training cells.

| Input and reference grid | Bicubic RMSE | TsHARP RMSE | Forest RMSE |
| --- | ---: | ---: | ---: |
| 270 m to 90 m · matched cells | **1.017 K** | 1.410 K | 1.253 K |
| 810 m to 90 m · same cells | 1.873 K | 2.256 K | **1.658 K** |
| 810 m to 270 m · same footprints | 1.453 K | 1.287 K | **0.973 K** |

All three methods lost accuracy with the ninefold jump to 90 m. Forest RMSE increased by 0.405 K and bicubic RMSE by 0.856 K. The forest’s mean ninefold advantage over bicubic was 0.215 K. Those are descriptive results from a separate transfer experiment. The intervals on the preceding page apply to the full 270 m comparison. [Matched block scores](../evaluation/eight_date_transfer/block_rmse.csv)

![Forest advantage relative to bicubic by date on identical 90 m target cells at two input scales.](../evaluation/eight_date_transfer/rank_by_date.png)

*Figure 2. Each line connects two results for the same date and the same reference cells. The forest’s ninefold advantage ranged from 0.046 K in October to 0.487 K on 3 June.*

### Where the overall ranking breaks down

Bicubic retained the lowest average ninefold RMSE over built-up land (1.500 K, compared with 1.595 K for the forest). Over water the forest did best, although its error still reached 3.052 K. Within vegetation-dominated footprints, the coarser TsHARP fit assigned a 0.35–1.35 K larger temperature drop to the same within-date change in NDVI on all eight dates. The temperature–vegetation relationship itself changed with scale. [Class scores](../evaluation/eight_date_transfer/class_scores.csv) · [Matched vegetation fits](../evaluation/eight_date_transfer/relationships.csv)

<!-- page -->

## What the 10 m map shows

Landsat 9 and Sentinel-2A observed Multan on 10 May 2022. This pair had the largest scored area among the four same-day pairs. I chose the forest for the demonstration after observing its performance at the ninefold jump. I refitted it on all 26,371 eligible 270 m training cells, applied it to the 10 m optical predictors, then reconciled each group of 81 estimates to its observed 90 m mean. Shortwave infrared and scene classification have 20 m native spacing.

![Multan temperature estimate and a central 1.89 km window comparing the 90 m Landsat reference with the 10 m estimate.](../demonstration/2022-05-10/map.png)

*Figure 3. The cyan square locates the inset. Both inset panels use the same temperature scale. The finer pattern follows Sentinel-2 predictors. Colours are in °C and the GeoTIFF stores kelvin.*

| Check on the exported map | Result |
| --- | ---: |
| Mapped area | 1,960.61 km² |
| Complete observed 90 m footprints | 242,051 |
| Estimated 10 m cells | 19,606,131 |
| RMSE of raw predictions averaged back to 90 m | 1.603 K |
| Largest absolute discrepancy after correction and export | 0.00001243 K |
| Pooled standard deviation within 90 m footprints | 1.93 K |

The correction enforces agreement with every observed footprint. The very small remaining discrepancy comes from writing the raster at 32-bit precision. Across the full map, the central 96% of estimated 10 m departures from the parent mean ranged from −4.46 to +4.19 K. In the observable ninefold experiment, forest predictions produced 1.19–1.46 times the measured within-parent spread. Individual hot and cool features on this map are therefore hypotheses, with unknown 10 m error.

A separate calculation reopened the GeoTIFF, checked its coordinates, counted the 81 children of each mapped parent and reconstructed the 90 m means. It also refitted the forest and reproduced the 35,721 central estimates within 0.000016 K. The repository includes matching 90 m and 10 m samples for an offline check. [Map and samples](../demonstration/2022-05-10/README.md) · [Verification results](../demonstration/2022-05-10/verification.json)

<!-- page -->

## Errors by land cover and supporting evidence

Each entry gives **bicubic / TsHARP / forest** at 270 m to 90 m. I pooled scored cells by class within each date, then averaged the eight daily metrics. The primary test weights blocks equally. MAE is mean absolute error, bias is prediction minus reference, and R² is dimensionless.

| WorldCover group | RMSE (K) | MAE (K) | Bias (K) | R² |
| --- | ---: | ---: | ---: | ---: |
| All cells | 1.05 / 1.49 / 1.27 | 0.78 / 1.07 / 0.97 | 0.00 / 0.00 / 0.00 | 0.92 / 0.84 / 0.88 |
| Built-up | 0.72 / 0.90 / 1.19 | 0.48 / 0.63 / 0.88 | −0.26 / 0.32 / 0.35 | 0.71 / 0.53 / 0.19 |
| Vegetation | 1.03 / 1.45 / 1.26 | 0.78 / 1.09 / 0.97 | 0.13 / −0.17 / −0.14 | 0.87 / 0.75 / 0.81 |
| Bare or sparse | 1.14 / 1.22 / 1.06 | 0.81 / 0.72 / 0.77 | −0.61 / −0.01 / 0.22 | 0.83 / 0.81 / 0.86 |
| Water | 1.92 / 3.44 / 1.45 | 1.53 / 2.67 / 1.11 | 0.94 / 1.80 / 0.26 | 0.65 / −0.12 / 0.79 |
| Mixed | 1.09 / 1.55 / 1.40 | 0.84 / 1.12 / 1.09 | −0.39 / 0.43 / 0.37 | 0.88 / 0.77 / 0.81 |

ESA WorldCover 2021 labels used a 75% dominance threshold. Only 217 water cells appeared on all eight dates, or 3.2% of those scored at least once. The forest had the lowest water RMSE on every date even at those fixed locations. [Land-cover definitions](../design/land_cover.md) · [Eight-date coverage](../evaluation/2022-10-17/README.md)

Using the primary block weighting and the same method order, RMSE was 0.993 / 1.379 / 1.245 K for the four same-day pairs, 1.044 / 1.372 / 1.223 K for three one-day pairs and 1.132 / 1.795 / 1.428 K for the single two-day pair. Season and pairing gap vary together in this small sample.

### Relation to earlier work

TsHARP uses the simplified vegetation-cover transformation tested by Agam et al. (equation 10d). Hutengs and Vohland found a modest forest advantage on real MODIS data. Zhan et al. discuss how sensor footprints complicate aggregation, a limitation of the arithmetic means used here.

[Agam et al. (2007). A vegetation index based technique for spatial sharpening of thermal imagery. Remote Sensing of Environment, 107, 545–558.](https://doi.org/10.1016/j.rse.2006.10.006)

[Hutengs and Vohland (2016). Downscaling land surface temperatures at regional scales with random forest regression. Remote Sensing of Environment, 178, 127–141.](https://doi.org/10.1016/j.rse.2016.03.006)

[Zhan et al. (2013). Disaggregation of remotely sensed land surface temperature: Literature survey, taxonomy, issues, and caveats. Remote Sensing of Environment, 131, 119–139.](https://doi.org/10.1016/j.rse.2012.12.014)

<!-- page -->

## From the satellite bands to a temperature estimate

My undergraduate research at Bahauddin Zakariya University used Landsat to study where Multan’s surface was warmest. Here I asked a question that follows from that work. If two neighbouring fields look different in an optical image, how much of their temperature difference can a sharpening model actually recover?

### Inputs and implementation

The study circle is centred at 30.1575° N, 71.4753° E. I kept the native Landsat grid alignment in UTM zone 43N (EPSG:32643). I converted ST_B10 to kelvin as 149.0 + 0.00341802 × digital number and excluded fill, cloud, cirrus, shadow, snow and saturation. For the seven optical predictors I used Sentinel-2 bands B2, B3, B4, B8 and B11. At each evaluation scale I computed the indices from the averaged reflectances. The WorldCover labels describe 2021; river edges, fields and built-up land may have changed by acquisition time. [Landsat product documentation](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2)

For TsHARP, I fitted a straight line to coarse temperature using the transformed NDVI. For each coarse footprint I computed its observed temperature minus the mean of its raw fine predictions and added that difference to every fine cell. This recovers the coarse mean while preserving the model’s temperature differences inside the footprint. The forest used the same correction. At a held-out block the coarse temperature is an available input to sharpening. Its finer reference temperatures enter only when scoring predictions. [Algorithms](../multan_thermal/baselines.py) · [Buffered folds](../multan_thermal/spatial.py)

### Interpreting the demonstration

Three distances matter for the May map. The forest learned at 270 m, received optical predictors on a 10 m grid and used measured means on a 90 m grid for the correction. The output grid is nine times finer than the observation grid and 27 times finer than the training grid along each axis. The 810 m to 90 m experiment tests a ninefold jump where reference data exist. The accuracy of the final 270 m fit applied at 10 m remains open.

For similar clear-sky dates and 270 m inputs, the eight-date evidence favours bicubic interpolation overall. For an 810 m input, the forest recovered more of the 90 m pattern, with larger-than-observed variation inside coarse cells. An independent high-resolution thermal acquisition would allow the field boundaries and extremes in the 10 m estimate to be tested directly.

### Reproduce the evidence

The repository includes the scene manifest, model implementations, block scores and matching 10 m and 90 m sample rasters. The offline commands reconstruct both confidence intervals, the scale comparison and the May sample’s agreement with Landsat. AI assistance supported the design, code, verification, figures and writing. [Code, data and reproduction instructions](https://github.com/musab-shahid/multan-thermal-sharpening)

Original report text and figures © 2026 Musab Shahid. [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/)

# Multan surface temperature estimate on a 10 m grid

**Averaging the exported map back to the Landsat grid recovered every one of the 242,051 observed 90 m footprint means to within 0.000013 K.** The map contains 19,606,131 estimated 10 m temperatures across 1,960.61 km². The forest produced a within-footprint standard deviation of 1.93 K, pooled over all mapped footprints. Agreement at 90 m follows from the correction applied to the map. The temperature differences among individual 10 m cells remain unverified. [Numerical checks and input fingerprints](checks.json)

![Multan estimated surface temperature and a 1.89 km central window showing the observed 90 m grid and estimated 10 m detail on the same local colour scale.](map.png)

The cyan square marks the central window. The two zoom panels share a colour scale in degrees Celsius. The overview uses a wider scale for the whole study area. GeoTIFF values are in kelvin, with −9999 for missing data. The full local raster is `rasters/multan_lst_estimate_20220510_10m_K.tif`. The central window is available in two small, georeferenced files. [10 m estimate](centre_sample_10m_K.tif) · [Observed 90 m temperatures](centre_observed_90m_K.tif)

## Agreement and fine-scale variation

| Diagnostic on all mapped footprints | Result |
| --- | ---: |
| Raw forest predictions averaged to 90 m, RMSE against observed means | 1.603 K |
| Raw forest predictions averaged to 90 m, maximum absolute difference | 9.617 K |
| Corrected GeoTIFF averaged to 90 m, RMSE against observed means | 0.00000101 K |
| Corrected GeoTIFF averaged to 90 m, maximum absolute difference | 0.00001243 K |
| Observed 90 m temperature, 2nd and 98th percentiles | 310.03 and 325.64 K |
| Estimated 10 m temperature, 2nd and 98th percentiles | 309.37 and 326.02 K |
| Temperature variance across the mapped area, observed 90 m / estimated 10 m | 14.98 / 18.72 K² |
| Estimated 10 m departure from its parent mean, 2nd and 98th percentiles | −4.46 and +4.19 K |

All 242,051 eligible observed footprints had 81 usable children. The raw errors in the table measure agreement after aggregation. The very small corrected errors reflect numerical rounding when the map is written as float32. Neither quantity measures 10 m prediction accuracy. [Export diagnostics](checks.json) · [Independent checks](verification.json)

An independent check matched all six optical layers against archived native Sentinel-2 pixels in the central window. Rebuilding the forest from the training rasters and recomputing the 35,721 central estimates reproduced the published sample within 0.000016 K. Across the complete exported map, summing the 81 pixel positions separately reproduced the counts, maximum discrepancy and within-parent spread. [Verification code](../../scripts/verify_demonstration_map.py)

## Scene and model

Landsat 9 and Sentinel-2A observed Multan on 10 May 2022. Of the four same-day pairs in the eight-date evaluation, this one had the largest scored footprint at 233,217 reference cells. We chose the scene on that basis before making the map. The production footprint can include clear, observed areas that had insufficient geographic training support for a held-out test fold. [Map protocol](../../design/demonstration_map.md) · [Scene review](../../review/ee_checks/2022-05-10.json)

We used the project's date-specific random forest because it had the lowest mean block RMSE on all eight dates in the observable ninefold test. We refitted 64 trees on all 26,371 eligible 270 m training cells from this date. The minimum leaf size was three, chosen by 56 of the 69 original buffered training folds. We applied the fitted temperature relationship to seven optical predictors at 10 m. The 90 m Landsat observation supplies one mean-temperature constraint for each group of 81 children. The training scale (270 m), observation grid (90 m) and output spacing (10 m) have different roles. [Ninefold transfer results](../../evaluation/eight_date_transfer/README.md) · [Per-fold forest settings](../../evaluation/2022-05-10/scores/paired_blocks.csv)

The target grid uses EPSG:32643 and the Landsat grid's upper-left edge at 135,375 m E and 3,366,885 m N. Earth Engine samples each Sentinel-2 band at the centre of each target cell using nearest-neighbour reprojection. Blue, green, red and near-infrared reflectance come from 10 m source bands. SWIR1 and scene classification come from 20 m bands. We calculate the indices after sampling reflectance. Only clear vegetation, bare or built surfaces, and water (scene classes 4–6) qualify. A missing band, an undefined index or one invalid child omits the full 90 m parent. [Earth Engine sampling](https://developers.google.com/earth-engine/guides/resample) · [Sentinel-2 band and scene-class definitions](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED)

For each complete parent, we compute the observed 90 m temperature minus the mean of its 81 raw forest predictions. We add that offset to each child before writing the float32 GeoTIFF in kelvin. This adjusts the absolute temperature while preserving the forest's within-parent differences. In the earlier eight-date ninefold experiment those differences had 1.19–1.46 times the observed spread. That result is a reason to treat individual hot and cool pixels cautiously. It supplies no 10 m accuracy estimate.

## Reproduction

To check the two small GeoTIFFs supplied in the repository, run `python -m scripts.verify_demonstration_map` from the repository root. The check reads their spatial metadata, averages each complete 9 × 9 group in the estimate and compares that mean with the corresponding observed temperature.

Run from the repository root with the original 10 May evaluation rasters and optical archive in place. The download uses an Earth Engine project with read access to the public scene. Subsequent steps run offline. The full GeoTIFF and optical inputs stay outside version control. The repository includes small matching GeoTIFFs, the figure and the numerical diagnostics.

```sh
python -m multan_thermal.fetch_demo_optical --project YOUR_EE_PROJECT --output ../.tools/multan-evaluation/2022-05-10/demo_10m --workers 3
python -m multan_thermal.demonstration_map --optical-dir ../.tools/multan-evaluation/2022-05-10/demo_10m
python -m scripts.plot_demonstration_map
python -m scripts.verify_demonstration_map --optical-dir ../.tools/multan-evaluation/2022-05-10/demo_10m --original-cache ../.tools/multan-evaluation/2022-05-10/optical.npz
python -m pytest -q
```

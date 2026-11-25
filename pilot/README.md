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

## Next session

The buffered spatial splitter has passed its synthetic checks. The next session will use a design-only pilot to estimate the spatial range of coarse TsHARP residuals from an empirical variogram and assess feasible block widths and buffers. If 29 April is used for this choice, record it as a design date and document the substitution of the reviewed 23 May 2024 reserve before confirmatory scoring. Freeze the split design, comparison rule and treatment of the pilot date in Git before scoring real data. [Splitter methods and tests](../README.md#buffered-spatial-validation) · [Selection log](../review/scene_review.csv)

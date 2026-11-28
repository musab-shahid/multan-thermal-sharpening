# February 2022 evaluation footprint

The completed comparison covers the footprint recorded below. [February held-out scores and map](scores/README.md)

The 3 February Landsat 9 and 4 February Sentinel-2B pair has **69 supported test blocks out of 75 occupied blocks**. They contain 26,083 complete 270 m parents and **234,747 paired 90 m reference cells**. The frozen validation design retains 98.2% of the eligible area overall and 58.7% within 5 km of the study centre. This audit fixes the footprint before fitting the sharpening methods. [Outer block decisions](outer_folds.csv) · [Nested training and tuning counts](inner_folds.csv)

![Coverage of the February evaluation date, showing the omitted block around central Multan and the supported area farther out.](coverage.png)

The cross marks the study centre. The dotted circles mark 5 and 15 km. Each 270 m parent is assigned to a distance band by its centre. Area is the sum of projected cell footprints.

| Distance from centre | Eligible parents | Supported parents | Omitted parents | Eligible area retained |
| --- | ---: | ---: | ---: | ---: |
| Under 5 km | 1,069 | 628 | 441 | 58.7% |
| 5 to under 15 km | 8,596 | 8,596 | 0 | 100% |
| 15 km and beyond | 16,883 | 16,859 | 24 | 99.9% |
| **All** | **26,548** | **26,083** | **465** | **98.2%** |

The central block (4, 4) had observations for all 441 parents. Holding it out with the 22.14 km buffer left 24 training parents, only one training block with at least ten parents, and zero qualifying inner folds. Five boundary blocks also dropped out because each contained fewer than ten test parents. Together those five account for the other 24 omitted parents. The supported footprint covers 1,901.45 km² of the 1,935.35 km² eligible for modelling. [Area by distance](zones.csv) · [Frozen rules](../../design/validation.md)

The omissions matter more for built-up land than for vegetation. Of 18,879 eligible 90 m cells labelled built-up in WorldCover 2021, 16,382 (86.8%) can be scored. For vegetation the corresponding counts are 163,722 of 164,369 (99.6%). Land-cover labels are assigned to individual 90 m cells and include a mixed group. [All classes and areas](land_cover.csv) · [Land-cover definitions](../../design/land_cover.md)

## Input checks

The acquisitions were 24.12 hours apart. The existing scene review found clear city and field boundaries and a similar river outline. The daily CHIRPS estimates reported zero precipitation across the sampled area on both dates. Field irrigation status is unknown. [Reviewed pair and rainfall record](../../review/ee_checks/2022-02-03.json) · [Visual review](../../review/scene_review.csv)

The February Landsat raster begins 1,200 m west of the April source raster, exactly 40 cells on the delivered 30 m product grid. Both lie on the same EPSG:32643 lattice. The fixed study origin, parent boundaries and block IDs carry over directly. Sentinel-2 native footprints in EPSG:32642 were averaged onto that grid. Complete thermal groups yielded 26,560 parents. Requiring all seven optical predictors for the parent and its nine children retained 26,548.

Independent calculations from the cached source arrays reproduced every validity mask, all seven predictor bands and both temperature grids. The largest absolute difference was 0.000016 K in temperature and less than 0.000000030 in a predictor. The native-pixel overlap check at the central 90 m cell agreed with Earth Engine within 0.000000014 reflectance across all five bands. A separate distance calculation reproduced the decisions and counts for all 75 outer blocks and 3,225 inner splits. [Scene IDs, grid checks and file hashes](audit.json) · [Eligible and supported parent masks](support_masks.npz)

## Reproduction

From the repository root, use an Earth Engine project with access to the registered assets for the download. The second command runs offline using the downloaded pair and the shared 90 m WorldCover raster. It writes six full GeoTIFFs under this date's ignored `rasters/` directory and regenerates the footprint and tables. [Shared WorldCover raster preparation](../../pilot/worldcover/README.md#alignment-and-reuse)

```sh
python -m multan_thermal.fetch_evaluation --date 2022-02-03 --project YOUR_EE_PROJECT --cache-dir ../.tools/multan-evaluation
python -m multan_thermal.prepare_evaluation --date 2022-02-03 --cache-dir ../.tools/multan-evaluation
python -m pytest -q
```

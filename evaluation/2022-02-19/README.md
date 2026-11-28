# 19 February 2022 evaluation footprint

The three methods have now been scored on the footprint recorded below. [Held-out results and map](scores/README.md)

The same-day Landsat 9 and Sentinel-2A pair qualifies for scoring in **69 of 75 occupied blocks**. The three sharpening methods will share 24,889 eligible 270 m cells within these blocks and **224,001 Landsat reference cells** on the 90 m grid. The reference averages the delivered Landsat product to approximately its native thermal resolution. [Block decisions](outer_folds.csv) · [Frozen validation design](../../design/validation.md)

![Map of Multan showing a gap along the western river corridor, an omitted square around the study centre and broad coverage farther out.](coverage.png)

The cross marks the study centre. The dotted circles are 5 and 15 km from it. Distances in the table use the centre of each 270 m cell. [Counts and projected areas](zones.csv)

| Distance from centre | Eligible 270 m cells | Available for scoring | Share retained |
| --- | ---: | ---: | ---: |
| Under 5 km | 1,072 | 631 | 58.9% |
| 5 to under 15 km | 8,299 | 8,299 | 100% |
| 15 km and beyond | 15,982 | 15,959 | 99.9% |
| **All** | **25,353** | **24,889** | **98.2%** |

The central block had valid observations for all 441 of its coarse cells. Holding it out with the 22.14 km buffer left only 24 training cells. One training block had at least ten cells and zero inner folds qualified for tuning. Five blocks at the study boundary fell below the ten-cell test minimum and accounted for the other 23 omissions. The remaining blocks cover 1,814.41 km². Of 18,845 eligible built-up reference cells, 16,348 (86.7%) fall within those blocks. [Inner training and tuning counts](inner_folds.csv) · [Land-cover counts](land_cover.csv)

## How the footprint compares with 3 February

Both February dates qualify in the same 69 geographic blocks. Of the coarse cells inside them, 24,858 can be scored on both dates, 1,225 only on 3 February and 31 only on 19 February. Each date keeps its own eligible cells for the planned comparison.

Water coverage differs substantially between the two dates. On 19 February, 2,619 water-labelled reference cells have complete inputs, and 2,617 survive the block rules. On 3 February those counts were 6,217 and 6,215. Almost all the difference therefore arises before the block split. The visual review also identified a masked stretch of the river. WorldCover supplies the same 2021 land-cover labels on both dates. [3 February land-cover counts](../2022-02-03/land_cover.csv) · [19 February land-cover counts](land_cover.csv) · [Scene review](../../review/scene_review.csv)

## Input and split checks

The acquisitions were about five minutes apart. The review found agreement in the field boundaries and river channels. CHIRPS reported zero daily precipitation in all 75 sampled cells. Field irrigation status is unknown. All 25,353 complete thermal parents also had all seven optical predictors for themselves and their nine children. [Earth Engine scene and rainfall record](../../review/ee_checks/2022-02-19.json) · [Input counts, grid and hashes](audit.json)

An independent calculation from the downloaded arrays reproduced the validity masks and both temperature grids within 0.000016 K, and all seven predictor bands at both resolutions within 0.000000030. A separate edge-distance calculation reproduced the counts and support decisions for all 75 outer blocks and 3,225 inner splits. [Eligible and supported cells](support_masks.npz)

## Reproduction

From the repository root, use an Earth Engine project with access to the registered pair. The second command runs offline with the cached downloads and shared WorldCover raster. It regenerates the tables, map and six local GeoTIFFs. [Shared WorldCover raster](../../pilot/worldcover/README.md#alignment-and-reuse)

```sh
python -m multan_thermal.fetch_evaluation --date 2022-02-19 --project YOUR_EE_PROJECT --cache-dir ../.tools/multan-evaluation
python -m multan_thermal.prepare_evaluation --date 2022-02-19 --cache-dir ../.tools/multan-evaluation
python -m pytest -q
```

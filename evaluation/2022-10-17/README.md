# 17 October 2022 evaluation footprint

**217,251 Landsat reference cells in 69 of 73 occupied blocks qualify for the second autumn evaluation.** This footprint fixes the locations for the 270 m to 90 m comparison before fitting any method. The 90 m grid aggregates the delivered Landsat surface temperatures near the native thermal resolution. [Scoring masks](support_masks.npz) · [Validation design](../../design/validation.md)

All three methods have since been scored on this footprint. [October errors, block map and matched autumn water comparison](scores/README.md)

![October scoring area. Missing input cells follow the western river corridor and several narrow strips. The central square has insufficient training data beyond the buffer.](coverage.png)

## Coverage across Multan

Landsat 9 and Sentinel-2A observed Multan about five minutes apart. The city and field patterns align in the visible and infrared previews. Some river-corridor locations are missing from the joint mask. CHIRPS recorded zero rainfall in all 75 sampled cells on the acquisition day. Field irrigation status is unknown. [Scene previews](../../review/previews/2022-10-17.jpg) · [Review log](../../review/scene_review.csv) · [Assets and rainfall record](../../review/ee_checks/2022-10-17.json)

The joint mask retained 2,168,311 of 2,189,053 study cells on the 30 m grid. Requiring complete groups of nine at both aggregation steps yielded 24,948 coarse temperature cells. Requiring valid predictors at both scales removed another 350 cells, leaving 24,598 eligible for the block checks. [Input counts and hashes](audit.json)

| Distance from study centre | Eligible 270 m cells | Available for scoring | Share retained |
| --- | ---: | ---: | ---: |
| Under 5 km | 1,061 | 624 | 58.8% |
| 5 to under 15 km | 8,352 | 8,352 | 100% |
| 15 km and beyond | 15,185 | 15,163 | 99.9% |
| **All** | **24,598** | **24,139** | **98.1%** |

The scoring footprint covers 1,759.73 km², or 89.3% of the study area measured on the 30 m grid. Holding out the central block left 24 training cells beyond the 22.14 km buffer and no qualifying inner splits. This excluded its 437 eligible cells. Three small boundary blocks account for the remaining 22 omissions. Among built-up reference cells, 16,243 of 18,730 eligible cells (86.7%) qualify. [Coverage by distance](zones.csv) · [Block decisions](outer_folds.csv) · [Land-cover counts](land_cover.csv)

## Locations shared by the two autumn dates

| 90 m reference cells | 7 September | 17 October | Available on both dates |
| --- | ---: | ---: | ---: |
| All land-cover groups | 219,645 | 217,251 | 212,625 |
| Built-up | 16,281 | 16,243 | 16,166 |
| Permanent water | 2,016 | 2,218 | 1,552 |

The 1,552 common water-labelled cells span 22 geographic blocks. They represent 77.0% of September's water sample and 70.0% of October's. All 2,016 September water locations had complete October Landsat coverage across their 270 m parent. Requiring the Sentinel-2 mask reduced this to 1,615. Requiring all seven predictors reduced the count to 1,552, all of which passed the block checks. These are fixed WorldCover 2021 labels across the two acquisitions. [September footprint](../2022-09-07/README.md) · [Land-cover definitions](../../design/land_cover.md)

## Coverage across all eight 2022 dates

Each location counts once in each column. The percentage is the share of locations available at least once that also qualify on every date.

| WorldCover 2021 group | Available at least once | Available on all eight dates | Share retained |
| --- | ---: | ---: | ---: |
| Built-up | 16,420 | 16,045 | 97.7% |
| Vegetation | 163,945 | 146,285 | 89.2% |
| Bare or sparse | 10,941 | 9,564 | 87.4% |
| Permanent water | 6,847 | 217 | 3.2% |
| Mixed | 37,935 | 29,984 | 79.0% |
| **All** | **236,088** | **202,095** | **85.6%** |

The eight-date intersection covers 1,636.97 km², or 83.1% of the whole study area, across 69 blocks. Water coverage varies the most. Only 217 water-labelled cells in 19 blocks qualify on every date. The registered method comparison keeps each date's full supported footprint. Same-location comparisons report their own sample sizes. [Footprint calculation](../../scripts/footprint_overlap.py) · [Registered analysis population](../../design/validation.md)

## Verification and reproduction

Independent calculations reproduced both saved temperature grids from the original digital numbers within 0.000016 K and the seven predictors at both scales within 0.000000030. Recalculating edge-to-edge distances reproduced all 73 outer decisions and 3,017 inner splits. The saved masks also reproduced the distance-zone, land-cover and overlap counts. [Input verifier](../../scripts/verify_evaluation_inputs.py) · [Fold verifier](../../scripts/verify_evaluation_folds.py) · [Inner split decisions](inner_folds.csv)

Run from the repository root with the shared WorldCover raster prepared. The overlap commands use the saved scoring masks. [WorldCover grid preparation](../../pilot/worldcover/README.md#alignment-and-reuse)

```sh
python -m multan_thermal.fetch_evaluation --date 2022-10-17 --project YOUR_EE_PROJECT --cache-dir ../.tools/multan-evaluation
python -m multan_thermal.prepare_evaluation --date 2022-10-17 --cache-dir ../.tools/multan-evaluation
python scripts/verify_evaluation_inputs.py --date 2022-10-17 --cache-dir ../.tools/multan-evaluation
python scripts/verify_evaluation_folds.py --date 2022-10-17
python -m scripts.footprint_overlap 2022-09-07 2022-10-17
python -m scripts.footprint_overlap --include-union 2022-02-03 2022-02-19 2022-03-15 2022-05-10 2022-06-03 2022-06-11 2022-09-07 2022-10-17
python -m pytest -q
```

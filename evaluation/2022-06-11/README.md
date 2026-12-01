# 11 June 2022 evaluation footprint

**235,458 Landsat reference cells across 69 held-out blocks qualify for the second summer evaluation.** Bicubic, TsHARP and random forest will use the same cells to evaluate sharpening from 270 m to a 90 m grid, close to the native Landsat thermal resolution. This footprint was fixed before fitting the three methods. [Scoring masks](support_masks.npz) · [Validation design](../../design/validation.md)

All three methods have since been scored on this footprint. [11 June results, block map and comparison of shared water locations](scores/README.md)

![Multan scoring area on 11 June. Most of the study circle qualifies. The central square and a few small boundary areas are omitted.](coverage.png)

## Coverage across Multan

Sentinel-2A observed Multan on 9 June, 47.93 hours before the Landsat 9 acquisition on 11 June. The scene review found a softer Landsat image with the river and adjoining fields still visible across the pair. CHIRPS recorded zero rainfall in all 75 sampled cells on each of the three days. Field irrigation status is unknown. [Scene review](../../review/scene_review.csv) · [Acquisitions and rainfall](../../review/ee_checks/2022-06-11.json)

All 2,189,053 study cells on the 30 m analysis grid passed the Landsat checks. The joint Landsat and Sentinel-2 mask retained 2,188,818. Requiring complete groups of nine at both aggregation steps yielded 26,651 coarse temperature cells. Requiring valid predictors at both scales removed another 24, leaving 26,627 eligible cells. [Input counts and hashes](audit.json)

| Distance from study centre | Eligible 270 m cells | Available for scoring | Share retained |
| --- | ---: | ---: | ---: |
| Under 5 km | 1,073 | 632 | 58.9% |
| 5 to under 15 km | 8,597 | 8,597 | 100% |
| 15 km and beyond | 16,957 | 16,933 | 99.9% |
| **All** | **26,627** | **26,162** | **98.3%** |

The scoring footprint covers 1,907.21 km², or 96.8% of the entire study area measured on the 30 m grid. Holding out the central block and applying the 22.14 km buffer left only 24 training cells and no qualifying inner splits. This excluded all 441 eligible cells in that block. Five boundary blocks with fewer than ten test cells each account for the other 24 omissions. Of the 18,915 eligible built-up reference cells, 16,418 (86.8%) qualify for scoring. [Coverage by distance](zones.csv) · [Block decisions](outer_folds.csv) · [Land-cover counts](land_cover.csv)

## Locations shared by the two June dates

| 90 m reference cells | 3 June | 11 June | Available on both dates |
| --- | ---: | ---: | ---: |
| All land-cover groups | 230,796 | 235,458 | 230,706 |
| Built-up | 16,409 | 16,418 | 16,407 |
| Permanent water | 4,217 | 6,593 | 4,187 |

The dates share the same 69 geographic blocks. Of the 6,593 water-labelled cells available on 11 June, 2,406 fall outside the 3 June footprint. Comparing water errors at the 4,187 common locations in 34 blocks will hold geography fixed and retain 99.3% of the 3 June water sample and 63.5% of the 11 June sample. Each date keeps its own full footprint for the registered method comparison. [3 June footprint](../2022-06-03/README.md) · [WorldCover label definitions](../../design/land_cover.md)

Across all six prepared dates, 212,319 reference cells qualify at the same locations, including 593 labelled permanent water. The overlap counts intersect the saved scoring masks on the 270 m grid and count the WorldCover labels across their nine 90 m children.

## Verification and reproduction

Recalculating both temperature grids from the original Landsat digital numbers reproduced the saved temperatures within 0.000016 K. Recalculating all seven predictors at both scales from the downloaded Sentinel-2 reflectances gave a maximum absolute difference below 0.000000030. Independent checks also reproduced the eligible mask, all 75 outer block decisions, all 3,225 inner splits and the distance-zone and land-cover counts. [Input verifier](../../scripts/verify_evaluation_inputs.py) · [Fold verifier](../../scripts/verify_evaluation_folds.py) · [Inner split decisions](inner_folds.csv)

Run these commands from the repository root with the shared WorldCover raster prepared. The two verification commands work offline once the inputs are downloaded. [WorldCover grid preparation](../../pilot/worldcover/README.md#alignment-and-reuse)

```sh
python -m multan_thermal.fetch_evaluation --date 2022-06-11 --project YOUR_EE_PROJECT --cache-dir ../.tools/multan-evaluation
python -m multan_thermal.prepare_evaluation --date 2022-06-11 --cache-dir ../.tools/multan-evaluation
python scripts/verify_evaluation_inputs.py --date 2022-06-11 --cache-dir ../.tools/multan-evaluation
python scripts/verify_evaluation_folds.py --date 2022-06-11
python -m pytest -q
```

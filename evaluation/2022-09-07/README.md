# 7 September 2022 evaluation footprint

**219,645 Landsat reference cells in 69 of 74 occupied blocks qualify for the first autumn evaluation.** This fixes where bicubic, TsHARP and random forest will be scored before fitting. All three will sharpen temperatures from 270 m to a 90 m grid, near the native Landsat thermal resolution. [Scoring masks](support_masks.npz) · [Validation design](../../design/validation.md)

All three methods have since been scored on this footprint. [September errors, block map and matched June water comparison](scores/README.md)

![September scoring area around Multan. A band of missing inputs follows the western river corridor, and the central square is omitted by the training buffer.](coverage.png)

## Coverage across Multan

Landsat 8 and Sentinel-2A observed Multan about three minutes apart on 7 September. The river channels and adjoining fields align in the visible and infrared previews. The main exclusions follow the river in the west. CHIRPS recorded zero rainfall in all 75 sampled cells that day. Field irrigation status is unknown. [Paired scene previews](../../review/previews/2022-09-07.jpg) · [Review log](../../review/scene_review.csv) · [Assets and rainfall record](../../review/ee_checks/2022-09-07.json)

Of 2,189,053 study cells on the 30 m grid, 2,161,032 passed the joint Landsat and Sentinel-2 mask. Requiring complete groups of nine at both aggregation steps gave 25,273 coarse temperature cells. Requiring all seven predictors at both scales removed 404, leaving 24,869 eligible cells. [Input counts and hashes](audit.json)

| Distance from study centre | Eligible 270 m cells | Available for scoring | Share retained |
| --- | ---: | ---: | ---: |
| Under 5 km | 1,061 | 620 | 58.4% |
| 5 to under 15 km | 8,389 | 8,389 | 100% |
| 15 km and beyond | 15,419 | 15,396 | 99.9% |
| **All** | **24,869** | **24,405** | **98.1%** |

The scoring area covers 1,779.12 km², or 90.3% of the whole study area on the 30 m grid. Holding out the central block left only 24 training cells beyond the 22.14 km buffer and no qualifying inner splits, excluding all 441 eligible cells in that block. Four small boundary blocks accounted for the other 23 omissions. Of 18,778 eligible built-up reference cells, 16,281 (86.7%) qualify. [Coverage by distance](zones.csv) · [Block decisions](outer_folds.csv) · [Land-cover counts](land_cover.csv)

## Water locations shared with June

| 90 m reference cells | 11 June | 7 September | Available on both dates |
| --- | ---: | ---: | ---: |
| All land-cover groups | 235,458 | 219,645 | 219,573 |
| Built-up | 16,418 | 16,281 | 16,279 |
| Permanent water | 6,593 | 2,016 | 1,996 |

The dates share 1,996 water-labelled cells in 30 blocks. This retains 99.0% of September's water sample and 30.3% of June's. The matched comparison will use those locations, and the registered overall comparison will keep each date's full footprint. Water labels come from WorldCover 2021, so the counts describe where temperatures can be compared under a fixed label. [11 June footprint](../2022-06-11/README.md) · [Land-cover definitions](../../design/land_cover.md)

Starting with the 6,593 June water cells, 6,068 had complete September Landsat coverage across their 270 m parent. Requiring the Sentinel-2 mask as well reduced this to 2,093. Requiring complete predictor coverage reduced it to 1,996. All 1,996 then passed the buffered block rules. These sequential counts apply each September parent mask to the same June water locations. [Mask and aggregation procedure](../../multan_thermal/pilot.py) · [Predictor checks](audit.json)

Across both June dates and September, 1,990 water-labelled locations qualify in all three. Across all seven prepared dates, the common footprint contains 206,712 reference cells, of which 272 are water-labelled. [Reproducible footprint intersection](../../scripts/footprint_overlap.py)

## Verification and reproduction

Independent calculations reproduced both temperature grids from the source digital numbers within 0.000016 K, all seven predictors at both scales within 0.000000030, and the saved mask of eligible cells. Recalculating distances from cell edges reproduced all 74 outer block decisions and all 3,121 inner splits. The area, land-cover and overlap counts were checked against the saved masks. [Input verifier](../../scripts/verify_evaluation_inputs.py) · [Fold verifier](../../scripts/verify_evaluation_folds.py) · [Inner split decisions](inner_folds.csv)

Run these commands from the repository root with the shared WorldCover raster prepared. The overlap command uses only the dates' saved scoring masks, the grid and the land-cover raster. Supply additional dates to obtain their common footprint. [WorldCover preparation](../../pilot/worldcover/README.md#alignment-and-reuse)

```sh
python -m multan_thermal.fetch_evaluation --date 2022-09-07 --project YOUR_EE_PROJECT --cache-dir ../.tools/multan-evaluation
python -m multan_thermal.prepare_evaluation --date 2022-09-07 --cache-dir ../.tools/multan-evaluation
python scripts/verify_evaluation_inputs.py --date 2022-09-07 --cache-dir ../.tools/multan-evaluation
python scripts/verify_evaluation_folds.py --date 2022-09-07
python -m scripts.footprint_overlap 2022-06-11 2022-09-07
python -m pytest -q
```

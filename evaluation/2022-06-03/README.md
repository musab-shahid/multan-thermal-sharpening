# 3 June 2022 evaluation footprint

**230,796 Landsat reference cells in 69 of 75 occupied blocks qualify for the first summer evaluation.** The footprint fixes where bicubic, TsHARP and random forest will be scored before their June fits. The 90 m reference aggregates the delivered Landsat surface temperature product to approximately its native thermal resolution. [Scoring masks](support_masks.npz) · [Registered validation rules](../../design/validation.md)

All three methods have since been scored on this footprint. [June errors, block map and matched May–June water comparison](scores/README.md)

![June scoring area in Multan. The central block is omitted, and the largest gaps in the inputs are in the northwest.](coverage.png)

## Coverage across Multan

Landsat 8 observed Multan on 3 June and Sentinel-2B followed 24.06 hours later on 4 June. In the scene review, the river channels and city edge aligned across acquisitions. CHIRPS recorded zero daily precipitation in all 75 sampled cells on each day. Field irrigation status is unknown. [Review log](../../review/scene_review.csv) · [Assets and rainfall record](../../review/ee_checks/2022-06-03.json)

On the 30 m analysis grid, 2,184,496 of 2,189,053 study cells passed the joint mask. Complete aggregation yielded 26,190 coarse temperature cells. Requiring valid Sentinel-2 predictors for each parent and all nine children removed 81 more coarse cells, leaving 26,109 eligible for the block checks. [Input counts and hashes](audit.json)

| Distance from study centre | Eligible 270 m cells | Available for scoring | Share retained |
| --- | ---: | ---: | ---: |
| Under 5 km | 1,073 | 632 | 58.9% |
| 5 to under 15 km | 8,589 | 8,589 | 100% |
| 15 km and beyond | 16,447 | 16,423 | 99.9% |
| **All** | **26,109** | **25,644** | **98.2%** |

The scoring area covers 1,869.45 km², or 94.9% of the whole study area counted on the 30 m grid. The central block had 441 eligible cells. Holding it out left only 24 training cells beyond the 22.14 km buffer and no qualifying inner folds. Five small boundary blocks accounted for the remaining 24 omitted cells. Among built-up reference cells, 16,409 of 18,906 (86.8%) qualify. [Area by distance](zones.csv) · [Outer block decisions](outer_folds.csv) · [Land-cover counts](land_cover.csv)

## Locations shared with May

| 90 m reference cells | 10 May | 3 June | Available on both dates |
| --- | ---: | ---: | ---: |
| All land-cover groups | 233,217 | 230,796 | 227,979 |
| Built-up | 16,380 | 16,409 | 16,369 |
| Permanent water | 6,795 | 4,217 | 4,175 |

Both dates qualify in the same 69 geographic blocks. Only 42 of June's water-labelled cells are absent from May's scoring area, while 2,620 May water cells are absent in June. The 4,175 shared locations allow a direct comparison across the two dates under the fixed WorldCover 2021 labels. Each date keeps its full supported footprint for the registered method comparison. [May coverage](../2022-05-10/README.md) · [Land-cover definitions](../../design/land_cover.md)

Intersecting all five prepared dates leaves 212,355 reference cells, including 597 labelled permanent water. These counts intersect the saved 270 m support masks, expand each shared parent to its nine 90 m children and count the labels on that common grid.

## Verification and reproduction

Independent calculations from the downloaded arrays reproduced both temperature grids within 0.000016 K and all seven predictor bands at both resolutions within 0.000000030. Recalculating the distance from each eligible cell's edge to each held-out block reproduced every outer decision, all 3,225 inner splits and the final support mask. The checked mask also reproduced the distance-zone and land-cover counts. [Inner fold decisions](inner_folds.csv) · [Independent fold check](../../scripts/verify_evaluation_folds.py)

Run these commands from the repository root. Preparation uses the cached downloads and the shared WorldCover raster. The fold check needs only the saved support masks, fold tables and frozen geometry. [WorldCover preparation](../../pilot/worldcover/README.md#alignment-and-reuse)

```sh
python -m multan_thermal.fetch_evaluation --date 2022-06-03 --project YOUR_EE_PROJECT --cache-dir ../.tools/multan-evaluation
python -m multan_thermal.prepare_evaluation --date 2022-06-03 --cache-dir ../.tools/multan-evaluation
python scripts/verify_evaluation_folds.py --date 2022-06-03
python -m pytest -q
```

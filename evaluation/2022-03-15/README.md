# 15 March 2022 evaluation footprint

All three methods have been scored on the footprint recorded below. [Held-out temperature errors and map](scores/README.md)

The first spring pair supplies **225,405 Landsat reference cells in 69 of 74 occupied blocks** for the comparison of bicubic, TsHARP and random forest. The 90 m reference approximates native thermal resolution. The footprint was recorded before fitting the methods to this date. [Outer block decisions](outer_folds.csv) · [Frozen validation rules](../../design/validation.md)

![March scoring footprint around Multan. The central block is omitted, and gaps in the inputs are visible in the western corridor and parts of the north.](coverage.png)

## Where the methods can be scored

The cross marks the study centre and the circles mark 5 and 15 km. Each 270 m cell is assigned to a distance band by its centre. Eligible cells have complete inputs, including all nine 90 m reference cells. [Area by distance](zones.csv)

| Distance from centre | Eligible 270 m cells | Available for scoring | Share retained |
| --- | ---: | ---: | ---: |
| Under 5 km | 1,073 | 632 | 58.9% |
| 5 to under 15 km | 8,496 | 8,496 | 100% |
| 15 km and beyond | 15,940 | 15,917 | 99.9% |
| **All** | **25,509** | **25,045** | **98.2%** |

The full scoring area is 1,825.78 km². This covers 98.2% of the area with complete inputs and 92.7% of the whole study area counted on the 30 m analysis grid. The central block contained 441 eligible cells. Holding it out with the 22.14 km buffer left 24 training cells, one training block with at least ten cells, and zero qualifying inner folds. Four boundary blocks also fell below the ten-cell test minimum and together accounted for the remaining 23 omissions. Of 18,868 eligible built-up reference cells, 16,371 (86.8%) fall inside the scoring area. [Inner fold counts](inner_folds.csv) · [Land-cover coverage](land_cover.csv)

## Which locations overlap with February

All three dates qualify in the same 69 geographic blocks. Within them, 215,937 reference cells qualify on all three dates, including **843 permanent-water cells**. WorldCover supplies a fixed 2021 label for each location. The overlap describes which locations can be compared over time. Each date retains its own full footprint for scoring.

| Date | All 90 m cells available | Water cells available | Water cells also available on 15 March |
| --- | ---: | ---: | ---: |
| 3 February | 234,747 | 6,215 | 3,258 |
| 19 February | 224,001 | 2,617 | 872 |
| 15 March | 225,405 | 3,638 | 3,638 |

To count shared locations, we intersected the scoring masks on the common grid and counted the nine reference cells in each shared 270 m cell. Water counts use the registered WorldCover dominance rule. Only two of the 3,640 March water cells with complete inputs fall outside supported blocks. [3 February footprint](../2022-02-03/README.md) · [19 February footprint](../2022-02-19/README.md) · [March masks](support_masks.npz) · [Land-cover definitions](../../design/land_cover.md)

## Input and split checks

Landsat 8 acquired the temperature scene on 15 March. Sentinel-2B acquired the optical scene 24.06 hours later on 16 March. The visual review found matching field patterns and channel positions, with a few isolated gaps in Sentinel-2. CHIRPS recorded zero daily precipitation in all 75 sampled cells on both dates. Field irrigation status is unknown. [Scene review](../../review/scene_review.csv) · [Scene IDs and rainfall record](../../review/ee_checks/2022-03-15.json)

On the frozen grid, 2,182,076 of 2,189,053 study cells passed the joint 30 m mask. Complete aggregation yielded 25,731 coarse temperature cells. Requiring all seven optical predictors across each group removed a further 222 coarse cells, leaving 25,509 before the block rules. Independent calculations from the downloaded arrays reproduced the masks, both temperature rasters within 0.000016 K and all seven predictor bands at both resolutions within 0.000000030. A separate edge-distance calculation reproduced the counts and support decisions for all 74 outer blocks and 3,121 inner splits. [Input checks and file hashes](audit.json)

## Reproduction

Run the commands from the repository root. The preparation step uses the cached pair and the shared WorldCover raster to regenerate the map, masks, tables and six local GeoTIFFs. [Shared WorldCover preparation](../../pilot/worldcover/README.md#alignment-and-reuse)

```sh
python -m multan_thermal.fetch_evaluation --date 2022-03-15 --project YOUR_EE_PROJECT --cache-dir ../.tools/multan-evaluation
python -m multan_thermal.prepare_evaluation --date 2022-03-15 --cache-dir ../.tools/multan-evaluation
python -m pytest -q
```

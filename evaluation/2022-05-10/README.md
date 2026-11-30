# 10 May 2022 evaluation footprint

The three methods have been scored on the footprint recorded below. [Held-out results and paired error map](scores/README.md)

**233,217 Landsat reference cells in 69 of 75 occupied blocks qualify for scoring.** This fixes the area on which bicubic, TsHARP and random forest will be compared for the second spring date. The 90 m reference aggregates the delivered Landsat temperature product to approximately native thermal resolution. [Eligible and supported cells](support_masks.npz) · [Frozen validation rules](../../design/validation.md)

![Map of the May scoring area in Multan. Most of the study circle qualifies. The square around the centre is omitted and small gaps are scattered across the circle.](coverage.png)

## From clear observations to the scoring area

Landsat 9 and Sentinel-2A observed Multan about four minutes apart. The visual review found pale, dry-looking surfaces in both images, with the city and agricultural margins distinguishable. CHIRPS reported zero daily precipitation in all 75 sampled cells on 10 May. Field irrigation status is unknown. [Scene review](../../review/scene_review.csv) · [Acquisitions and rainfall record](../../review/ee_checks/2022-05-10.json)

All 2,189,053 study cells on the frozen 30 m grid passed the joint mask. Requiring complete groups inside the study boundary yielded 26,697 coarse temperature cells. For the optical predictors, every contributing Sentinel-2 footprint must have valid reflectances and an accepted scene classification. This finer check excluded 443 otherwise complete 90 m cells. Requiring complete predictors for each parent and its nine children left 26,371 eligible 270 m cells. [Input checks and hashes](audit.json) · [Optical aggregation rules](../../scripts/fetch_predictors.py)

| Distance from centre | Eligible 270 m cells | Available for scoring | Share retained |
| --- | ---: | ---: | ---: |
| Under 5 km | 1,061 | 627 | 59.1% |
| 5 to under 15 km | 8,512 | 8,512 | 100% |
| 15 km and beyond | 16,798 | 16,774 | 99.9% |
| **All** | **26,371** | **25,913** | **98.3%** |

The scoring area covers 1,889.06 km², or 95.9% of the whole study area counted on the 30 m grid. Holding out the central block's 434 eligible parents left just 24 training parents beyond the 22.14 km buffer and zero qualifying inner folds. Five boundary blocks contributed the other 24 omitted parents because each fell below the ten-cell test minimum. Among built-up reference cells, 16,380 of 18,863 (86.8%) qualify. [Area by distance](zones.csv) · [Outer block decisions](outer_folds.csv) · [Land-cover counts](land_cover.csv)

## Which spring locations are shared

| 90 m reference cells | 15 March | 10 May | Available on both dates |
| --- | ---: | ---: | ---: |
| All land-cover groups | 225,405 | 233,217 | 222,687 |
| Built-up | 16,371 | 16,380 | 16,331 |
| Permanent water | 3,638 | 6,795 | 3,625 |

The same 69 geographic blocks qualify on both dates. The shared water locations account for 99.6% of the March water sample and 53.3% of the May sample. Comparing errors on these shared locations holds the water footprint fixed between the spring dates. A total of 213,264 reference cells qualify on all four dates prepared so far, including 831 labelled permanent water.

The overlap counts intersect the supported parent masks on the fixed grid, expand each shared parent to its nine reference cells and apply the same WorldCover 2021 class labels throughout. The registered comparison uses each date's full supported footprint. [March masks and coverage](../2022-03-15/README.md) · [3 February footprint](../2022-02-03/README.md) · [19 February footprint](../2022-02-19/README.md) · [Land-cover definitions](../../design/land_cover.md)

## Verification and reproduction

Independent calculations from the downloaded arrays reproduced both temperature grids within 0.000016 K and all seven predictor bands at both resolutions within 0.000000030. An independent edge-distance calculation reproduced the counts and decisions for all 75 outer blocks and 3,225 inner splits. The resulting mask also reproduced the distance and land-cover totals. [Inner split counts](inner_folds.csv) · [Input and grid checks](audit.json)

Run these commands from the repository root. The preparation step uses the cached downloads and the shared WorldCover raster to regenerate the footprint, tables, map and six local GeoTIFFs. [Shared WorldCover preparation](../../pilot/worldcover/README.md#alignment-and-reuse)

```sh
python -m multan_thermal.fetch_evaluation --date 2022-05-10 --project YOUR_EE_PROJECT --cache-dir ../.tools/multan-evaluation
python -m multan_thermal.prepare_evaluation --date 2022-05-10 --cache-dir ../.tools/multan-evaluation
python -m pytest -q
```

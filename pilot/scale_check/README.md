# Does the April vegetation–temperature fit carry across scales?

On 29 April 2024, the pooled TsHARP fit associated an increase in NDVI from 0.143 to 0.385 with a **5.80 K lower fitted temperature at 270 m** and a **6.95 K lower fitted temperature at 810 m**. The 1.15 K difference arose on the same ground. Vegetation-dominated footprints also showed a larger contrast at the coarser scale, including when every child had the same cover label as its parent. This gives a concrete reason to test the model's predictions after transferring the coarse fit to a finer grid. [Comparison protocol, committed before fitting](../../design/land_cover.md#april-scale-diagnostic)

## What changed with scale

The table gives the fitted temperature at the low end of each NDVI interval minus the fitted temperature at the high end. Both fits use the same interval within a row. Endpoints are the overlap of their 10th–90th percentile NDVI ranges, so a contrast across one row can span a different NDVI change from another. A positive difference means the 810 m fit assigned a larger temperature contrast to that change.

| 810 m footprint group | Footprints | 5.67 km blocks | Shared NDVI interval | 270 m contrast | 810 m contrast | Difference |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| All | 2,412 | 65 | 0.143–0.385 | 5.80 K | 6.95 K | +1.15 K |
| Built-up | 151 | 10 | 0.094–0.180 | 0.96 K | 1.18 K | +0.23 K |
| Vegetation | 1,748 | 63 | 0.179–0.406 | 5.66 K | 7.11 K | +1.45 K |
| Bare / sparse | 13 | 3 | 0.085–0.121 | 0.63 K | 0.35 K | −0.28 K |
| Mixed | 500 | 56 | 0.132–0.292 | 3.64 K | 4.80 K | +1.16 K |

Temperature decreased with increasing NDVI in every estimable group. The bare/sparse result rests on just 13 footprints across three blocks. No complete 810 m footprint was dominated by water, labelled other, or unmapped. The group regressions describe spatial associations on this design date. Coarsening changes the variation inside each sample even when the outer boundary stays fixed. These values give neither a prediction error nor an estimate of 10 m accuracy. [All coefficients, counts, intervals and contrasts](relationships.csv)

![TsHARP fits at 270 m and 810 m over the shared NDVI range for the pooled sample and four land-cover groups.](relationships.png)

Dots show observed 810 m temperature. Both curves use all cells belonging to the group at their respective scale. Each panel displays the shared central NDVI interval and has its own axis limits.

## How much did the footprint labels matter?

Every complete footprint contributed all nine children to its group's 270 m fit. Across the 500 mixed footprints, 58% of the children were themselves labelled mixed. For vegetation-dominated footprints, 91.4% of children carried the vegetation label. Labels use the 2021 WorldCover map and the 75% dominance rule. They describe historical cover on the projected footprint.

Requiring **all nine child labels to agree** retained 1,104 footprints. For vegetation, 1,004 footprints across 62 blocks remained. The contrast was 6.07 K at 270 m and 7.59 K at 810 m, a difference of **+1.52 K** over NDVI 0.183–0.427. Built-up footprints retained a positive difference (+0.30 K across 79 footprints). Only 14 mixed footprints met the agreement rule (+0.95 K). The seven remaining bare/sparse footprints fell below the prespecified reporting minimum. Each subset uses its own shared NDVI interval. [Full sensitivity results](relationships.csv) · [Land-cover definitions](../../design/land_cover.md)

## Grid and reproduction

All 2,412 footprints contained nine eligible 270 m children, totalling 21,708 of 23,885 eligible cells (90.9%). The other 2,177 cells belonged to incomplete footprints. The 63-row × 62-column grid shares the Landsat origin in EPSG:32643. Temperature, red reflectance, near-infrared reflectance and each cover fraction were averaged by area. NDVI was calculated from the two mean reflectances. The matching rule and the minimum of ten footprints across three blocks were recorded in Git commit `5c2cb2a`.

An independent aggregation of the 81 corresponding 90 m cells per footprint reproduced the stored mask and all dominant labels. The largest discrepancies were 0.000022 K in temperature, 0.000000030 in NDVI and 0.000000043 in a cover fraction. A separate least-squares calculation from the original 270 m tiles reproduced the sample sizes for every row and the reported contrasts to within 0.000008 K. [Grid checks and input hashes](checks.json)

After building the April temperature, predictor and WorldCover rasters, run these commands from the repository root. The module writes the three 810 m GeoTIFFs to the local `pilot/rasters/` directory and regenerates the CSV, figure and grid checks here. The 32 evaluation dates remain reserved for the held-out method comparison. [Pilot inputs](../README.md) · [WorldCover inputs](../worldcover/README.md)

```sh
python -m multan_thermal.pilot_scale
python -m pytest -q
```

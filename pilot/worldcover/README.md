# Land-cover reporting on the Multan pilot

The overlay assigns a 2021 land-cover group to each scored 90 m cell in the April 29, 2024 design block. **1,157 of 3,969 cells (29.2%) are mixed** under the 75% dominance threshold. Bicubic had the lowest RMSE for the built-up, vegetated and mixed groups. Random forest had the lowest RMSE for the 71 bare/sparse cells. All these comparisons come from a single block and date. The pilot cannot establish a method advantage for any class.

| 2021 reporting group | Scored 90 m cells | Distinct parents | Bicubic RMSE (K) | TsHARP RMSE (K) | Forest RMSE (K) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Built-up | 1,489 | 271 | 0.451 | 0.980 | 0.870 |
| Vegetation, including cropland | 1,252 | 259 | 1.055 | 2.249 | 1.289 |
| Bare/sparse vegetation | 71 | 41 | 1.187 | 1.901 | 1.129 |
| Permanent water | 0 | 0 | — | — | — |
| Mixed | 1,157 | 313 | 0.784 | 1.442 | 1.178 |
| All cells | 3,969 | 441 | 0.795 | 1.621 | 1.111 |

Parent counts can overlap across groups because siblings can have different labels. The scored block had no dominant permanent-water cells, although 1,750 eligible cells in the full pilot footprint carried that label. Other and unmapped groups had zero observations. The CSV gives RMSE, MAE, signed bias, R², parent/cell/block/date counts and a flag for 1–9 children. Blank metrics denote unavailable estimates. For this pilot, every populated class contributes one block and one date. The overall metrics reproduce the earlier single-block scores. [Class scores](class_scores.csv) · [Original comparison](../block_comparison/README.md)

![2021 land cover across the eligible pilot footprint and the scored block](overlay.png)

## Coverage and interpretation

Of 18,760 eligible built-up cells across the April pilot, 16,263 (86.7%) were in blocks with enough training and tuning support. Vegetation retained 155,211 of 155,849 (99.6%). The white-grey background on the overview is outside the eligible footprint. The outlined square is the only block scored in this session. The coverage file distinguishes all eligible children, those supported by the frozen spatial design, those excluded by that design and those actually scored. [Coverage by class](coverage.csv)

WorldCover is a land-cover snapshot from 2021. A 2024 pixel may reflect later development, altered water edges or field changes. Change status is unverified for this block. The 75% rule identifies dominance among mapped groups and carries no estimate of class accuracy. The mapping, sparse-cell convention and threshold were committed in `07a8606` before inspecting these class results. [Reporting rules](../../design/land_cover.md)

## Alignment and reuse

Earth Engine averaged binary class indicators by native pixel overlap with the 90 m Landsat footprints. Averaging nine child fraction vectors gave each 270 m parent its own fractions and label. For an independent cross-scale check, native flags were also reduced directly to the 270 m grid across all 441 parents in block (4, 3). The largest fraction difference was 0.000000040 and every resulting label agreed. All six fractions summed to one within 0.000000045 on both full grids. [Grid checks and provenance](checks.json)

The full local GeoTIFFs `pilot/rasters/worldcover_90m.tif` and `pilot/rasters/worldcover_270m.tif` contain dimensionless fractions in this order: built-up, vegetation, bare/sparse, water, other and unknown. Read the band descriptions for the machine names. They cover the full rectangular grid, including cells outside the thermal mask, so the same static overlay can join future aligned dates. Apply each date's own eligibility and scoring masks. The small block sample contains fractions, exclusive labels, label names, CRS and corner coordinates at both scales. [Block sample](block_overlay.npz) · [Aggregation and scoring code](../../multan_thermal/pilot_cover.py)

To reproduce from the project directory with the pilot rasters and single-block results in place, run the following. Only the first command uses an authenticated Earth Engine project.

```sh
python -m multan_thermal.fetch_worldcover --project YOUR_EE_PROJECT --output ../.tools/multan-pilot-20240429/worldcover.npz
python -m multan_thermal.pilot_cover --input ../.tools/multan-pilot-20240429/worldcover.npz
python -m pytest -q
```

WorldCover source: Zanaga et al. (2022), *ESA WorldCover 10 m 2021 v200*, used under CC BY 4.0. This project regrouped classes, calculated area fractions and derived dominant/mixed labels. [Dataset and attribution](https://doi.org/10.5281/zenodo.7254221) · [Earth Engine catalog](https://developers.google.com/earth-engine/datasets/catalog/ESA_WorldCover_v200) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

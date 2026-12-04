# Thermal sharpening of Landsat surface temperature in Multan

[Read the CDE project report (PDF)](report/Multan_thermal_sharpening.pdf) · [Report with linked evidence](report/README.md)

The experiment evaluates sharpening from 270 m to a 90 m grid against Landsat surface temperature aggregated near its native thermal resolution. The first 10 m demonstration uses Landsat 9 and Sentinel-2A observations from 10 May 2022. Its 19.6 million estimated temperatures cover 1,960.61 km² of Multan and its surroundings. Averaged back to the 90 m grid, every complete footprint agrees with the Landsat observation to within 0.000013 K. The model introduces 1.93 K of within-footprint standard deviation. Accuracy at 10 m remains unknown. [Demonstration map, paired sample and checks](demonstration/2022-05-10/README.md)

## Reproduce the results offline

From the repository root, create the Python 3.12 environment with Conda. Setup downloads the software once. The checks below use the scores, figures and sample rasters included in the repository. [Environment file](environment.yml)

```sh
conda env create -f environment.yml
conda activate multan-thermal
python -m pytest -q
python -m scripts.verify_paired_bootstrap
python -m scripts.verify_eight_date_transfer --tables-only
python -m scripts.verify_demonstration_map
python -m scripts.build_project_report
```

The first verifier reconstructs both paired estimates and their 95% intervals from the eight dates of block scores. The second recomputes the nine scale-comparison RMSEs, weighting blocks equally within each date and then weighting dates equally. The third averages the committed 10 m sample back to the observed 90 m grid. The final command rebuilds the PDF. The GitHub Actions workflow is configured to run these checks on pushes and pull requests. [Test workflow](.github/workflows/tests.yml)

The random forest and the 50,000-replicate bootstrap use seed 42. To repeat the full raster analysis, the acquisition scripts require an authenticated Earth Engine project. The separate instructions describe the inputs and commands. [Evaluation data preparation](evaluation/2022-02-03/README.md) · [Scale comparison](evaluation/eight_date_transfer/README.md#reproduction) · [Full demonstration map](demonstration/2022-05-10/README.md) · [Software citation](CITATION.cff)

In a fresh Windows environment, the five commands above passed and the PDF matched the committed copy byte-for-byte. Rebuilding the thermal grids, valid-child counts and optical predictor stacks from the cached satellite downloads also reproduced all 48 GeoTIFF hashes recorded in the eight date-specific audits.

## Reviewed scene set

The scene review selected **32 primary Landsat–Sentinel-2 pairs** across 2022–2025. Two further pairs passed as reserves, three were held for uncertain atmospheric quality and three were excluded. The 29 April 2024 primary pair was reserved for design. The reviewed 23 May 2024 Landsat / 24 May Sentinel-2 pair took its place. The analysis manifest preserves the 32 originally intended evaluation pairs. The completed comparison uses its eight 2022 evaluation dates, two per season. [Analysis manifest](design/analysis_dates.csv) · [Review log](review/scene_review.csv) · [Eight-date scope decision](design/validation.md#eight-date-scope-decision-2-december-2026)

## Evaluation progress

**Bicubic had the lowest mean block RMSE on all eight 2022 dates.** Mean errors were 1.030 K for bicubic, 1.260 K for random forest and 1.428 K for TsHARP. In the primary comparison, bicubic reduced RMSE by 0.230 K relative to the forest (95% interval 0.166 to 0.298 K), clearing the 0.1 K practical margin. In the secondary comparison, the forest reduced RMSE by 0.169 K relative to TsHARP (0.060 to 0.287 K), with plausible gains on either side of that margin. The intervals resample whole dates and geographic blocks. We closed the sample for workload reasons after reviewing the date scores. These results apply to the supported Multan footprint at 270 m to 90 m in 2022. [Eight-date comparison, figure and coverage](evaluation/2022_comparison/README.md) · [Validation design](design/validation.md)

Water had a different ranking. The forest had the lowest pooled water RMSE on each date. Repeating the calculation at the same 217 water-labelled cells also put the forest first on all eight dates. Those locations span 19 blocks and represent 3.2% of the 6,847 water-labelled cells available at least once. [Eight-date coverage](evaluation/2022-10-17/README.md#coverage-across-all-eight-2022-dates) · [Water calculation and reproduction commands](evaluation/2022-10-17/scores/README.md#verification-and-reproduction)

**Increasing the input size to 810 m reversed the overall ranking on all eight dates.** On identical 90 m reference cells, bicubic had the lowest error with 270 m input (1.017 K). With 810 m input, the forest had the lowest error (1.658 K), ahead of bicubic (1.873 K) and TsHARP (2.256 K). Bicubic still had the lowest average ninefold error over built-up land. The forest recovered the observed 810 m means but produced 1.19–1.46 times the observed within-parent temperature spread across dates. The comparison tests a ninefold jump at an observable scale. Accuracy at 10 m remains unknown. [Matched scale-transfer comparison](evaluation/eight_date_transfer/README.md)

On 3 February 2022, bicubic had the lowest mean held-out block RMSE (0.700 K), followed by random forest (0.832 K) and TsHARP (0.845 K). All three scored the same 234,747 near-native-resolution reference cells in 69 blocks. The forest had the lowest pooled RMSE for water and bare or sparsely vegetated land. The frozen footprint covered 98.2% of eligible area overall and 58.7% within 5 km of the study centre. [Paired comparison and map](evaluation/2022-02-03/scores/README.md) · [Pre-scoring coverage audit](evaluation/2022-02-03/README.md)

On 19 February 2022, bicubic again had the lowest mean block RMSE (0.747 K), followed by random forest (0.935 K) and TsHARP (1.022 K). The same 69 blocks supplied 224,001 reference cells. The forest had the lowest pooled RMSE over water, and TsHARP had the lowest over bare or sparsely vegetated land. [19 February results and map](evaluation/2022-02-19/scores/README.md) · [Pre-scoring coverage audit](evaluation/2022-02-19/README.md)

On 15 March 2022, the first spring date, bicubic had the lowest mean block RMSE (0.931 K), followed by random forest (1.068 K) and TsHARP (1.220 K). All three scored the same 225,405 reference cells in 69 blocks. The forest had the lowest pooled RMSE over water and bare or sparse land. [15 March results and map](evaluation/2022-03-15/scores/README.md) · [Pre-scoring coverage audit](evaluation/2022-03-15/README.md)

On 10 May 2022, bicubic had the lowest mean block RMSE (1.089 K), followed by random forest (1.253 K) and TsHARP (1.395 K) across 233,217 reference cells in 69 blocks. The forest had the lowest pooled RMSE over water and bare or sparse land. It also had the lowest water RMSE on both spring dates when compared at the same 3,625 locations. [10 May results and map](evaluation/2022-05-10/scores/README.md) · [Pre-scoring coverage audit](evaluation/2022-05-10/README.md)

On 3 June 2022, the first summer date, bicubic had the lowest mean block RMSE (1.502 K), followed by random forest (1.768 K) and TsHARP (2.051 K) across 230,796 reference cells in 69 blocks. On the 4,175 water-labelled locations shared with May, the forest had the lowest pooled RMSE on both dates (1.690 K in May and 2.347 K in June). [3 June results and map](evaluation/2022-06-03/scores/README.md) · [Pre-scoring coverage audit](evaluation/2022-06-03/README.md)

On 11 June 2022, bicubic had the lowest mean block RMSE (1.132 K), followed by random forest (1.428 K) and TsHARP (1.795 K) across 235,458 reference cells in 69 blocks. On the 4,187 water-labelled locations shared by the two June dates, the forest had the lowest pooled RMSE on both (2.344 K on 3 June and 1.677 K on 11 June). [11 June results and map](evaluation/2022-06-11/scores/README.md) · [Pre-scoring coverage audit](evaluation/2022-06-11/README.md)

On 7 September 2022, the first autumn date, bicubic had the lowest mean block RMSE (1.151 K), followed by random forest (1.481 K) and TsHARP (1.484 K) across 219,645 reference cells in 69 blocks. At the 1,996 water-labelled locations shared with 11 June, the forest had the lowest pooled RMSE on both dates (1.849 K in June and 1.784 K in September). [September results and map](evaluation/2022-09-07/scores/README.md) · [Pre-scoring coverage audit](evaluation/2022-09-07/README.md)

On 17 October 2022, bicubic had the lowest mean block RMSE (0.984 K), followed by random forest (1.310 K) and TsHARP (1.614 K) across 217,251 reference cells in 69 blocks. On the 1,552 water-labelled locations shared with September, forest RMSE decreased from 1.805 K in September to 1.480 K in October. [October results and map](evaluation/2022-10-17/scores/README.md) · [October footprint and eight-date coverage](evaluation/2022-10-17/README.md)

## Single-date aggregation pilot

The 29 April 2024 pair has a verified 90 m Landsat reference and 270 m coarse input on the native Landsat grid. Requiring complete groups of nine at each step retained 23,917 coarse cells and 215,253 corresponding reference cells, covering 88.50% of the study polygon on the analysis grid. The pilot includes a map, the exact grid and mask rules, an offline sample and reproduction commands. [Pilot report](pilot/README.md) · [Numerical checks](pilot/checks.json)

The same-date Sentinel-2 reflectances and indices now share these grids. Complete optical coverage gives 23,885 eligible parents and 214,965 paired reference cells for this date. [Predictor definitions and reproduction](pilot/README.md#sentinel-2-predictors-for-29-april) · [Predictor checks](pilot/predictor_checks.json)

## Sharpening baselines

ESA WorldCover 2021 is aligned to both pilot grids. The 90 m land-cover report accounts for all 3,969 scored cells, including 1,157 mixed cells. The design block had no dominant permanent-water cells. [Overlay, class scores and spatial coverage](pilot/worldcover/README.md) · [Frozen reporting rules](design/land_cover.md)

On the April design date, TsHARP associated the same NDVI increase (0.143 to 0.385) with a 5.80 K decrease in fitted temperature at 270 m and a 6.95 K decrease at 810 m. Both fits covered the same 2,412 complete 810 m footprints. The scale dependence persisted within vegetation-dominated footprints whose nine children all shared the vegetation label. [Scale diagnostic and fitted curves](pilot/scale_check/README.md)

The first real-raster check covers a single preselected April 29 design block. Bicubic, TsHARP and M1 scored the same 3,969 aggregated Landsat reference cells at 90 m. Bicubic had the lowest RMSE there (0.795 K). M1 and TsHARP reproduced observed coarse means but exaggerated within-parent temperature contrasts. [Pilot comparison and maps](pilot/block_comparison/README.md)

Sharpening directly from 810 m on that block increased 90 m RMSE to 1.464 K for bicubic and 2.851 K for TsHARP. TsHARP matched the observed 810 m means, while its 90 m within-parent standard deviation reached 3.967 K against an observed 1.560 K. This ninefold test supplies an observable analogue for the final scale jump. [Held-out scale transfer and error maps](pilot/scale_transfer/README.md)

**B0, bicubic interpolation.** The baseline interpolates observed parent temperatures onto a grid with three children per axis using separable Keys cubic convolution (`a = −0.5`). The middle child lies at the parent centre. At the raster boundary, the kernel repeats the outermost sample. For a kernel overlapping a missing temperature, it uses the nearest finite coarse temperature in coarse-grid Euclidean distance as a temporary input. Children of missing or ineligible parents remain masked. This edge policy keeps neighbouring eligible parents in the paired comparison. Bicubic receives no parent-mean correction. [Implementation](multan_thermal/baselines.py)

**B1, TsHARP.** For one date, select valid coarse training parents and fit an intercept and slope by ordinary least squares on `(1 − NDVI)^0.625`. Apply the coefficients to fine NDVI. In each eligible parent, subtract the arithmetic mean of its nine raw child predictions from its observed temperature. Add that offset to every child. The procedure preserves each parent's observed mean and every within-parent temperature difference. When training NDVI is constant, the model uses a zero slope. At least two valid training parents are required. The implementation accepts valid negative NDVI, including over water. Agam et al.'s USDA abstract describes the selection of a fractional-cover transformation. The explicit regressor and implementation of the mean correction were checked in Dominguez et al., section 4.2, equations 2–3. [Agam et al. (2007), USDA record](https://www.ars.usda.gov/research/publications/publication/?seqNo115=202530) · [Dominguez et al., author manuscript, p. 11](https://maeresearch.ucsd.edu/kleissl/pubs/HUTS.pdf#page=11)

Both methods take the observed coarse temperature field and a boolean mask identifying eligible output parents. TsHARP takes a separate training mask when fitting. For the pilot files, parent eligibility comes from the 270 m predictor validity mask and NDVI is band 4 at each scale. Inputs use the same upper-left edge and extent. A missing parent or an incomplete group of fine predictions masks all nine TsHARP children. The fitting and prediction interfaces require no fine temperature observations.

**Synthetic evidence.** On a six-parent raster, an independent arithmetic mean of each corrected group recovered the observed parent temperature within `1e-12 K`. Increasing one held-out parent by 10 K shifted each of its children by 10 K and left every other child and both fitted coefficients unchanged. The bicubic tests check cell centres, an interior temperature gradient, the response to an isolated peak, boundaries and missing values. Run the checks offline from this directory with NumPy, SciPy and pytest. [Synthetic tests](tests/test_baselines.py)

```sh
python -m pytest -q tests/test_baselines.py
```

## Random-forest sharpening

M1 fits the seven optical predictors to observed 270 m temperature separately for each date and supported outer fold. It fits 64 bootstrap trees and compares minimum leaf sizes of 10 and 3 parents using uncorrected 270 m RMSE on each qualifying inner block. Each block gets equal weight. All tuning takes place inside the buffered outer training area. The selected forest is refitted there, predicts from 90 m features, and adds the same parent-mean correction used by TsHARP. [Implementation](multan_thermal/forest.py) · [Tuning decisions](design/validation.md#random-forest-fitting-and-inner-selection)

The callable entry point takes band-first arrays in the project predictor order, the shared eligibility mask on the full frozen grid and a geographic block ID. It exposes the inner scores for each candidate and raises `UnsupportedFold` when the fold fails a support minimum.

```python
from multan_thermal.forest import fit_forest_fold

fitted = fit_forest_fold(coarse_temperature, predictors_270m, eligible_parents, block_id)
predicted_90m = fitted.predict(coarse_temperature, predictors_90m)
```

On the synthetic test raster, 401 parents could train, 100 were held out and 100 fell in the buffer. Four inner blocks qualified. Changing the outer test and buffer temperatures and predictors left the tuning scores and fitted predictions identical. All 900 corrected child predictions reproduced their 100 parent means within `1e-12 K`. Raising one parent by 10 K shifted exactly its nine children. Separate tests cover incomplete children, missing coarse data, unsupported tuning, deterministic ties and the independent reconstruction of an inner fit. Run `python -m pytest -q tests/test_forest.py` from the project directory with NumPy, SciPy, scikit-learn and pytest. [Synthetic checks](tests/test_forest.py)

## Buffered spatial validation

The splitter holds out one occupied geographic block per fold. It partitions the full parent grid into squares with a whole number of parents per side, starting at the study window's upper-left edge. A block's ID is its zero-based block row and column. All dates must use the same projected origin, extent, resolution and block width. Pass a full-grid eligibility mask for each date so a cloud gap cannot renumber the remaining blocks. A partial block on the southern or eastern edge keeps its clipped extent. [Splitter](multan_thermal/spatial.py)

The buffer is the shortest Euclidean distance in projected metres between the **edge of a candidate training parent and the edge of the held-out block**. The entire test block counts, including cloudy areas inside it. A positive buffer excludes touching parents, including those touching just a corner. A parent exactly at the requested minimum gap can train. Each fold returns three disjoint boolean masks on the parent grid: training, test and buffer. Each eligible parent appears in the test set once across folds. Every test parent contributes all nine of its 90 m children to the scoring mask.

The frozen evaluation design uses **5.67 km test blocks and a 22.14 km edge-to-edge buffer** for both outer and inner splits. Removing a geographic plane accounted for 22.3% of pilot residual variance. The raw residual range still determines the buffer. On 29 April, 66 of 71 outer blocks met the common fitting and tuning rules, covering 98.1% of eligible parents overall and 58.9% within 5 km of the study centre. Each evaluation date will have its own supported footprint. [Pilot maps and counts](pilot/README.md#spatial-trend-and-nested-training-support) · [Frozen geometry](design/spatial_geometry.json) · [Comparison rule](design/validation.md)

In the synthetic example below the central fold holds out 9 parents (81 children), excludes 16 touching parents and retains 56 training parents.

```python
import numpy as np
from multan_thermal.spatial import iter_block_folds

eligible = np.ones((9, 9), dtype=bool)
folds = iter_block_folds(eligible, block_parents=3, buffer_m=270)
centre = next(fold for fold in folds if fold.block_id == (1, 1))
assert (centre.train.sum(), centre.buffer.sum(), centre.test.sum()) == (56, 16, 9)
```

For training-only tuning, run the inner splitter on the outer fold's full-sized `train` mask. A fold with test cells and no training cells stays visible for reporting as unsupported. A block with no eligible test cells on that date yields no fold. The tests compare every train/test decision on an irregular synthetic layout to an independent polygon-distance calculation and exercise the fit and prediction masks with TsHARP. [Synthetic geometry and integration tests](tests/test_spatial.py)

## Study area and scene inventory

The study area is a 25 km radius around 71.4753° E, 30.1575° N. This repeats the centre and radius of Musab Shahid’s earlier Multan heat study and includes the city and its agricultural fringe. For this experiment the boundary is fixed in GeoJSON as a WGS84 geodesic polygon with one vertex per degree of azimuth. Its area is approximately 1,963 km². Use this polygon when clipping and reporting coverage. [Study boundary](inventory/study_area.geojson) · [Earlier study](https://github.com/musab-shahid/multan-uhi-analysis)

The 22 November 2026 catalog snapshot yielded **91 unique Landsat dates** with a qualifying Sentinel-2 acquisition in 2022–2025. All selected pairs use WRS-2 path 150, row 039 and Sentinel-2 tile 42RYU. Their published footprints cover the full study polygon to the reported precision. The count uses acquisition metadata. The candidate inventory preserves its original pre-review status. [Candidate pairs](inventory/candidate_pairs.csv)

| Season by Landsat month | 2022 | 2023 | 2024 | 2025 | Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| December–February | 7 | 3 | 4 | 5 | 19 |
| March–May | 5 | 5 | 7 | 7 | 24 |
| June–August | 3 | 4 | 5 | 5 | 17 |
| September–November | 8 | 6 | 8 | 9 | 31 |
| **Total** | **23** | **18** | **24** | **26** | **91** |

The year is the Landsat acquisition calendar year. For example, the 2022 December–February cell combines January, February and December 2022. The four month groups measure seasonal coverage. Local rainfall and irrigation conditions require separate checks. [Counts and absolute pairing gaps by year and season](inventory/season_counts.csv)

## Pair selection

1. Search the Planetary Computer STAC catalog using the boundary’s bounding box, then intersect the actual scene footprints with the polygon. Require both acquisitions to fall from 1 January 2022 through 31 December 2025 inclusive. The raw Sentinel-2 query includes three extra days at either end so the date-window decision remains auditable. [Landsat Collection 2 Level 2](https://planetarycomputer.microsoft.com/dataset/landsat-c2-l2) · [Sentinel-2 Level 2A](https://planetarycomputer.microsoft.com/dataset/sentinel-2-l2a)
2. Keep Landsat 8/9 Collection 2 Tier 1 scenes marked L2SP and Sentinel-2 Level 2A tiles. Require a reported cloud percentage of 0–20% for each scene or tile. Keep pairs whose footprint intersection covers at least 95% of the study polygon, measured in a local Lambert azimuthal equal-area projection. After screening each footprint and cloud value individually, 106 Landsat scenes and 240 Sentinel-2 items remained available for matching.
3. Match by UTC acquisition dates within three calendar days in either direction. The manifest also records the signed difference in hours. Of 142 eligible catalog item combinations, retain one per Landsat date. Choose the smallest absolute date gap, then the lower worst cloud percentage, larger common footprint, lower sum of cloud percentages and finally the catalog IDs in lexical order. This gives 25 same-day matches, 30 one day apart, 28 two days apart and 8 three days apart.
4. Within each calendar year and season, rank candidates for visual review by absolute date gap, worst cloud percentage and Landsat date. The first two in each group give 32 candidates across all 16 groups. Of these, 20 are same-day, nine are one day apart and three are two days apart. If a candidate fails inspection, record the reason and take the next candidate from that group.

## Earth Engine handoff

The manifest records Planetary Computer item IDs and acquisition timestamps. For Earth Engine, use the Landsat platform, date and WRS path/row to identify the L2SP scene. Match Sentinel-2 by acquisition time, platform and MGRS tile in the harmonized collection. The completed review matched the acquisitions to Earth Engine and recorded their exact asset IDs. [Landsat 8](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2) · [Landsat 9](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC09_C02_T1_L2) · [Harmonized Sentinel-2 SR](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED)

Of the eight selected summer pairs, six fall in June and two in July. The August 6, 2025 Landsat scene passed as a reserve. This is a clear-sky sample with limited coverage of the later monsoon. [Review log](review/scene_review.csv)

## Reproducing the count

From this project directory, run the following command with Python, pyproj and Shapely. The inventory was generated with Python 3.12.8, pyproj 3.7.1 and Shapely 2.1.0.

```sh
python scripts/scene_inventory.py
```

The default run uses the saved metadata and rebuilds the boundary and both CSVs offline. The compressed JSON includes catalog IDs, geometries, acquisition properties, original query URLs, pagination counts and the retrieval timestamp. To build a new snapshot from the public catalog, use the command below with curl available. Refreshing replaces the local snapshot and generated files. [Frozen catalog snapshot](inventory/catalog_snapshot.json.gz) · [Inventory script](scripts/scene_inventory.py)

```sh
python scripts/scene_inventory.py --refresh
```

AI assistance was used to prepare the study design, write and run the inventory and review scripts, inspect scene previews, document selection decisions, implement the temperature, predictor and land-cover pipelines, write and test the sharpening and validation code, and run, verify and document the pilot and evaluation results. AI assistance also contributed to generating the 10 m demonstration and checking the exported map against the Landsat observations. The saved images, code, tests and notes allow the author to audit this work.

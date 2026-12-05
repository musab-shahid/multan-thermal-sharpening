# Sharpening Landsat surface temperature in Multan

**How much temperature detail can an optical satellite image recover?** Landsat measures thermal radiation at about 100 m, even though its surface-temperature product is distributed on a 30 m grid. I tested three sharpening methods against Landsat aggregated to a 90 m grid. The 10 m demonstration can be checked by averaging it back to the observations. Its individual temperatures have unknown accuracy.

Musab Shahid · Independent Earth observation project · Multan, Pakistan

**Cite this release.** Shahid, M. (2026). *Sharpening Landsat surface temperature in Multan* (v1.0.0). Zenodo. [doi:10.5281/zenodo.24854233](https://doi.org/10.5281/zenodo.24854233)

[Read the full report (PDF)](report/Multan_thermal_sharpening.pdf) · [Portfolio case study](https://musab-shahid.github.io/projects/multan-thermal-sharpening.html) · [Read with linked evidence](report/README.md) · [Explore the May map and GeoTIFF samples](demonstration/2022-05-10/README.md)

## The result depended on the input scale

For the main 270 m to 90 m experiment, bicubic interpolation had the lowest error on all eight 2022 dates. It beat random forest by **0.230 K** on average, with a 95% paired bootstrap interval of **0.166 to 0.298 K**. The study used two dates per season and a separately chosen 2024 design pilot. I closed the sample for workload reasons after reviewing the eight daily scores and before calculating the intervals. [Registered comparison and scope decision](design/validation.md) · [Scores and intervals](evaluation/2022_comparison/README.md)

| Input and reference | Bicubic RMSE | TsHARP RMSE | Forest RMSE |
| --- | ---: | ---: | ---: |
| 270 m to 90 m, full scoring area | **1.030 K** | 1.428 K | 1.260 K |
| 270 m to 90 m, matched cells | **1.017 K** | 1.410 K | 1.253 K |
| 810 m to 90 m, same matched cells | 1.873 K | 2.256 K | **1.658 K** |

At the ninefold jump, the forest won on all eight dates at those same 90 m locations. All three methods lost accuracy. Bicubic still had the lowest average ninefold error over built-up land. [Scale comparison by date and land cover](evaluation/eight_date_transfer/README.md)

![Multan on 10 May 2022 with an inset comparing Landsat on its 90 m grid and the estimated 10 m detail.](demonstration/2022-05-10/map.png)

The May map covers 1,960.61 km². The model learned at 270 m, estimated temperatures from optical predictors at 10 m and was corrected to each observed 90 m mean. The 242,051 complete footprints agree within 0.000013 K after export. The model introduced 1.93 K of within-footprint standard deviation. [Map checks and sample rasters](demonstration/2022-05-10/README.md)

## What I implemented

- **Thermal sharpening.** I implemented the TsHARP regression and coarse-mean correction, plus a bicubic baseline. The multi-index model uses scikit-learn’s random forest. [Baseline code](multan_thermal/baselines.py) · [Forest fitting](multan_thermal/forest.py)
- **Spatial validation.** My splitter holds out 5.67 km blocks with a 22.14 km buffer determined from the pilot. Forest tuning uses the inner training blocks. [Splitter](multan_thermal/spatial.py) · [Synthetic checks](tests/test_spatial.py) · [Fixed geometry](design/spatial_geometry.json)
- **Uncertainty.** The paired bootstrap resamples whole dates and geographic blocks. The same drawn locations are retained across methods and dates. [Bootstrap code](multan_thermal/paired_bootstrap.py) · [Independent verification](scripts/verify_paired_bootstrap.py)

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

## Data and authorship

The dated study record documents the scene inventory, visual review, pilot choices and evaluation sequence. Large source rasters can be rebuilt from Earth Engine. The repository carries the tables, figures and small samples used for the offline checks. [Study record](RESEARCH_LOG.md) · [Evaluated and planned dates](design/analysis_dates.csv) · [Visual scene decisions](review/scene_review.csv)

Musab Shahid is the project author. AI assistance supported the research design, implementation, testing, figure preparation and writing. [Software citation](CITATION.cff)

The project code uses the MIT License. Musab Shahid’s original report text and figures are available under Creative Commons Attribution 4.0 International. Please credit the author and identify changes. Underlying Landsat, Sentinel-2 and ESA WorldCover data retain their providers’ terms and attribution. [Code license](LICENSE) · [Report and figure license](https://creativecommons.org/licenses/by/4.0/) · [Landsat](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2) · [Sentinel-2](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED) · [WorldCover](https://doi.org/10.5281/zenodo.7254221)

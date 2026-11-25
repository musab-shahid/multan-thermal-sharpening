# Scene review for the Multan thermal sharpening experiment

Review the first two dates in each year and season, plus the remaining July and August candidates. Replace an excluded or unresolved primary date with the next usable candidate from its year and season. The ranked inventory remains the record of how dates entered review.

## Screening rules

These choices precede inspection of the review images and any modelling. Require at least 80% of the fixed study circle to pass both masks on a common 30 m grid. This threshold reserves most of the urban and agricultural study area while allowing local cloud or missing thermal retrievals. Check how the remaining coverage is distributed before accepting a date.

* For Landsat, exclude QA_PIXEL bits 0–5 (fill, dilated cloud, cirrus, cloud, shadow and snow), saturated or terrain-occluded pixels and missing surface temperature. Keep water.
* For Sentinel-2, retain SCL classes 4, 5 and 6 (vegetation, bare or built surfaces, and water). Require valid visible, NIR and SWIR1 reflectance. Count other SCL classes, including unclassified pixels, as unavailable.
* Inspect both sensors at the same display stretch in true colour and SWIR1/NIR/red. Look for coherent veils, cloud fringes, displaced field boundaries or large wetting changes. Reject material contamination or change. Hold an ambiguous pair for closer inspection. A small masked patch can remain when enough of the study area still represents both urban and agricultural land.
* For a multi-day pair, use daily CHIRPS rainfall as supporting evidence. Rain on an acquisition date has uncertain timing relative to the overpass. If rain or a marked moisture change could separate the images, hold the pair unless the timing or spatial evidence resolves it. Record irrigation as unknown wherever field-level evidence is unavailable.

All percentages use the whole study polygon as the denominator. A date accepted here is a candidate for later temperature modelling. Model scores play no role in this review.

## Outcome on 24 November 2026

The analysis set contains **32 primary pairs** from 2022–2025, two per year in each of DJF, MAM, JJA and SON. Seasons follow the Landsat acquisition month within each calendar year. The review covered the 32 originally shortlisted pairs, four additional July–August pairs and four next-ranked candidates. The final log has 32 primary, two reserve, three held and three excluded pairs. Filter `selection` to `primary` to reproduce the analysis cohort. The original manifest retains its candidate rankings. [Decisions and Earth Engine IDs](scene_review.csv) · [Visual notes](visual_notes.csv)

| Primary pairs | Result |
| --- | --- |
| Acquisition gap | 19 same-day, 9 one day apart, 4 two days apart |
| Joint Earth Engine coverage of the study circle | Minimum 84.5%, median 99.3%, maximum 100.0% at the displayed precision |
| Seasonal representation | Eight dates in each season |
| Summer distribution | Six June dates and two July dates. August 6, 2025 passed as a reserve |

### Decisions that affected selection

| Landsat date | Earth Engine joint coverage | Decision and evidence |
| --- | ---: | --- |
| August 1, 2023 | 76.0% | Exclude. Sentinel-2 cumulus fragmented the central and eastern study area. |
| August 17, 2023 | 93.4% | Hold. A diffuse veil in Landsat obscured contrast across the city and fields. The next-ranked June 22 pair passed. |
| April 29, 2024 | 93.7% | Retain after checking the matched Earth Engine imagery. The unmasked urban and field boundaries agree in both views. The May 23 pair remains a reserve. |
| July 10, 2024 | 81.8% | Exclude. A diagonal cloud band in Sentinel-2 crossed the city. CHIRPS also reported rain on the Landsat date. |
| August 19, 2024 | 46.7% | Exclude. Clouds obscured both scenes. CHIRPS reported rain on an intervening day and on the Sentinel-2 date. |
| May 26 and June 3, 2025 | 99.6% and 99.2% | Hold. Muted field contrast left atmospheric quality uncertain. April 16 and June 19 passed as the respective spring and summer replacements. |

Suspected haze is a visual judgement. The browse images cannot identify its composition. Clear-sky selection and the concentration of summer observations in June limit inference to the sampled conditions. The two reserve scenes can support a separately identified sensitivity analysis. [Public scene previews](previews/) · [Additional Earth Engine previews for five cases](evidence/)

### Coverage and rainfall evidence

Both sensors were compared on a 30 m grid in WGS 84 / UTM zone 42N. The upper-left grid corner is at 712470 m east, 3364740 m north. Earth Engine counted 2,182,859 pixel centres in the fixed polygon. The independent public-catalog calculation counted 2,182,861. The largest difference in joint coverage across the 40 acquisitions was 0.22 percentage points or less. Both calculations classified the same two pairs below 80%. The decision log uses the Earth Engine values. Catalog matches refer to the same acquisitions and tiles. Processing timestamps can differ across providers. [Earth Engine counts, product identifiers and daily rainfall by pair](ee_checks/) · [Public-catalog mask counts](mask_coverage.csv)

The 108 m browse panels use true colour and SWIR1/NIR/red at a common stretch. The public browse panels use nearest-neighbour resampling. The mask shows green where both sensors are usable, blue for Landsat alone, orange for Sentinel-2 alone, and black where neither passes. Masked patches remain visible in the colour panels for inspection. [Public review scripts](../scripts/public_review_crops.py) · [Rendering and mask counts](../scripts/render_public_review.py)

CHIRPS v2 daily rainfall was available from Earth Engine for all 67 calendar dates spanning the 40 pairs, including both endpoints. Each day had 75 valid native-grid cell centres in the circle. The evidence files give the unweighted mean across centres and the regional maximum in mm/day. A positive grid-cell value flags possible rain. Daily totals cannot establish the time of a shower. May 5, 2023 was the only retained pair with reported rain. The daily study-area mean was 0.08 mm and the maximum was 2.31 mm. The two overpasses were 4 min 5 s apart, both showed a clear urban core and the joint mask removed localized southern clouds and shadows. That pair retains its rain flag. Field-level irrigation remains unknown for all pairs. [CHIRPS v2 collection](https://developers.google.com/earth-engine/datasets/catalog/UCSB-CHG_CHIRPS_DAILY) · [May 5 imagery](evidence/2023-05-05.jpg)

### Reproducing the review log

From the project directory, run `python scripts/finalize_review.py` to rebuild the decisions offline from the saved visual judgements, coverage and Earth Engine evidence. The script applies the coverage and rainfall rules and selects the two highest-ranked retained pairs in each year and season. The screening criteria and final scene list precede model fitting.

To rebuild the imagery in a fresh cache, run these commands from the project directory. Use a Python environment with NumPy, Pillow, pyproj, Shapely, tifffile and imagecodecs, plus curl on the system path. The rendering scripts use Arial when available.

```sh
python scripts/public_review_crops.py --cache ../.tools/multan-review-cache
python scripts/public_review_crops.py --cache ../.tools/multan-review-cache --dates 2023-06-22 2024-05-23 2025-04-16 2025-06-19
python scripts/render_public_review.py --cache ../.tools/multan-review-cache
```

For a fresh Earth Engine run, use `earthengine-api` in the same environment. Sign in locally with `ee.Authenticate()` and run the commands below with your registered project ID. The verification script reuses completed records in `review/ee_checks`. To obtain a new independent snapshot, run it in a fresh copy with an empty `review/ee_checks` directory. The supplemental previews use a separate centred browse grid and their accompanying summaries use area-weighted coverage. Use the fixed-grid counts in `ee_checks` for the cohort.

```sh
python scripts/verify_review_inputs.py --project YOUR_PROJECT_ID
python scripts/review_scenes.py --project YOUR_PROJECT_ID --dates 2023-05-05 2023-08-17 2024-04-29 2025-05-26 2025-06-03
python scripts/finalize_review.py
```

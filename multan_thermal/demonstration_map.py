"""Produce the May 2022 temperature estimate on the Landsat-aligned 10 m grid."""

import argparse
import json
import time
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .aggregation import complete_mean
from .baselines import correct_parent_means
from .evaluation_pair import ROOT, evaluation_pair
from .fetch_demo_optical import DATE, MISSING, read_strip, windows
from .forest import LEAF_SIZES, SEED, TREES, _forest
from .pilot import NODATA, save_and_check
from .pilot_range import read_pilot_grid
from .predictors import BANDS, FEATURES, SCALE, features
from .tune_evaluation import read_rows, sha


OUT = ROOT / "demonstration" / DATE
FILENAME = "multan_lst_estimate_20220510_10m_K.tif"
FACTOR = 9


def sharpen_strip(pixels, observed, eligible, forest):
    """Predict only in complete parents, reconcile in float64, and return raw parent means."""
    optical = np.stack([pixels[n] for n in BANDS])
    valid = np.isin(pixels["SCL"], [4, 5, 6]) & (optical != MISSING).all(axis=0)
    cube = features(optical.astype(float) * SCALE)
    valid &= np.isfinite(cube).all(axis=0)
    height, width = observed.shape
    complete = valid.reshape(height, FACTOR, width, FACTOR).all(axis=(1, 3))
    parents = eligible & np.isfinite(observed) & complete
    children = parents.repeat(FACTOR, axis=0).repeat(FACTOR, axis=1)
    raw = np.full(children.shape, np.nan)
    if children.any():
        raw[children] = forest.predict(cube[:, children].T)
    raw_means, _ = complete_mean(raw, factor=FACTOR)
    temperature = correct_parent_means(raw, observed, parents, factor=FACTOR)
    return temperature.astype(np.float32), raw_means


def spatial_summary(field, observed, parents):
    """Measure variation on the exported grid, within and between observed footprints."""
    height, width = parents.shape
    groups = field.reshape(height, FACTOR, width, FACTOR).transpose(0, 2, 1, 3)[parents]
    means = groups.mean(axis=(1, 2), dtype=np.float64)
    difference = means - observed[parents]
    deviation = groups - means[:, None, None]
    return {
        "mean_bias_K": float(difference.mean()),
        "mean_abs_K": float(abs(difference).mean()),
        "rmse_K": float(np.sqrt(np.mean(difference**2))),
        "max_abs_K": float(abs(difference).max()),
        "observed_parent_p02_p98_K": np.percentile(observed[parents], [2, 98]).tolist(),
        "estimated_10m_p02_p98_K": np.percentile(groups, [2, 98]).tolist(),
        "within_parent_sd_K": float(np.sqrt(np.mean(deviation**2))),
        "within_parent_deviation_p02_p98_K": np.percentile(deviation, [2, 98]).tolist(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--optical-dir", required=True, type=Path)
    parser.add_argument("--wait-for-download", action="store_true",
                        help="Process arriving strips in order, waiting up to 20 minutes per missing strip.")
    args = parser.parse_args()
    grid, pair = evaluation_pair(DATE)
    evaluation = ROOT / "evaluation" / DATE
    audit = json.loads((evaluation / "audit.json").read_text())

    def checked_raster(name, size, **kwargs):
        path = evaluation / "rasters" / name
        if sha(path) != audit["raster_sha256"][name]:
            raise ValueError(f"Input has changed since the evaluation: {name}")
        return read_pilot_grid(path, grid, size, **kwargs)

    training = checked_raster("coarse_270m_K.tif", 270)
    predictors = checked_raster("predictors_270m.tif", 270, predictors=True)
    observed = checked_raster("reference_90m_K.tif", 90)
    eligible = np.isfinite(observed) & np.isfinite(checked_raster("predictors_90m.tif", 90, predictors=True)).all(axis=0)
    with np.load(evaluation / "support_masks.npz", allow_pickle=False) as masks:
        train = masks["eligible"]
    expected = np.isfinite(training) & np.isfinite(predictors).all(axis=0)
    expected &= abs(predictors[FEATURES.index("NDVI")]) <= 1
    np.testing.assert_array_equal(train, expected)
    if int(train.sum()) != audit["support"]["eligible_parents"]:
        raise ValueError("Unexpected number of training parents")
    settings = Counter(int(r["leaf"]) for r in read_rows(evaluation / "scores/paired_blocks.csv"))
    leaf = max(LEAF_SIZES, key=lambda k: settings[k])
    forest = _forest(leaf).fit(predictors[:, train].T, training[train])
    height, width = observed.shape
    result = np.full((height*FACTOR, width*FACTOR), np.nan, dtype=np.float32)
    raw_means = np.full_like(observed, np.nan)
    for start, rows in windows(grid):
        if args.wait_for_download:
            deadline = time.monotonic() + 1200
            path = args.optical_dir / f"row_{start:03d}.npz"
            while not path.exists() and time.monotonic() < deadline:
                time.sleep(5)
        pixels = read_strip(args.optical_dir, grid, pair["sentinel_ee_id"], start, rows)
        window = slice(start, start + rows)
        image, strip_means = sharpen_strip(pixels, observed[window], eligible[window], forest)
        raw_means[window] = strip_means
        result[start*FACTOR:(start+rows)*FACTOR] = image
        print(f"Produced 10 m estimates through parent row {start + rows}/{height}", flush=True)
    parents = np.isfinite(raw_means)
    counts = np.isfinite(result).reshape(height, FACTOR, width, FACTOR).sum(axis=(1, 3))
    np.testing.assert_array_equal(counts, parents.astype(int) * FACTOR**2)
    directory = OUT / "rasters"
    directory.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=directory) as tmp:
        path = Path(tmp) / FILENAME
        stored = save_and_check(path, result, grid, 10, True)
        stats = spatial_summary(stored, observed, parents)
        if stats["max_abs_K"] >= 5e-5:
            raise ValueError("Exported pixels fail the registered re-aggregation tolerance")
        path.replace(directory / FILENAME)
    # A fixed 21 × 21 parent window centred on the study grid is small enough to share.
    top, left = height // 2 - 10, width // 2 - 10
    sample = result[top*9:(top+21)*9, left*9:(left+21)*9]
    sample_grid = dict(grid, west=grid["west"] + left*90, north=grid["north"] - top*90,
                       height_30m=63, width_30m=63)
    save_and_check(OUT / "centre_sample_10m_K.tif", sample, sample_grid, 10, True)
    diff = raw_means[parents] - observed[parents]
    report = {
        "date": DATE, "landsat_asset": pair["landsat_ee_id"], "sentinel_asset": pair["sentinel_ee_id"],
        "crs": grid["crs"], "upper_left_edge_m": [grid["west"], grid["north"]],
        "shape_10m": list(result.shape), "units": "K", "nodata": NODATA,
        "training_parents_270m": int(train.sum()), "trees": TREES, "seed": SEED,
        "leaf_votes": dict(settings), "selected_leaf": leaf,
        "eligible_parents_90m": int(eligible.sum()), "exported_parents_90m": int(parents.sum()),
        "omitted_incomplete_parents": int((eligible & ~parents).sum()),
        "estimated_10m_cells": int(counts.sum()), "mapped_area_km2": int(counts.sum()) / 10_000,
        "raw_parent_agreement": {"bias_K": float(diff.mean()), "rmse_K": float(np.sqrt(np.mean(diff**2))),
                                 "max_abs_K": float(abs(diff).max())},
        "exported_diagnostics": stats, "file_sha256": sha(directory / FILENAME),
        "sample_sha256": sha(OUT / "centre_sample_10m_K.tif"), "sample_top_left_parent": [top, left],
        "input_sha256": {n: audit["raster_sha256"][n] for n in
                         ("coarse_270m_K.tif", "predictors_270m.tif", "reference_90m_K.tif", "predictors_90m.tif")},
        "optical_strip_sha256": {f"row_{s:03d}.npz": sha(args.optical_dir / f"row_{s:03d}.npz")
                                for s, _ in windows(grid)},
    }
    (OUT / "checks.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    main()

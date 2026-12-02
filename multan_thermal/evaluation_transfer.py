"""Compare direct 810 m sharpening with the archived 270 m run on matched ground."""

import argparse
import json
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from .aggregation import complete_mean
from .baselines import _children, bicubic, correct_parent_means, fit_tsharp
from .evaluation_pair import ROOT, check_archive
from .forest import LEAF_SIZES, _forest
from .pilot_range import read_pilot_grid
from .pilot_scale import compare_scales
from .predictors import BANDS, FEATURES, SCALE, features
from .score_evaluation import METHODS, crop, save_arrays, write_csv
from .scoring import score_block
from .support import SupportRule, iter_checked_folds
from .tune_evaluation import load_design, read_rows, sha
from .worldcover import FRACTIONS, block_scores, classify, parent_fractions


OUT = ROOT / "evaluation/eight_date_transfer"
NDVI = FEATURES.index("NDVI")
ARMS = ("270_to_90", "810_to_90", "810_to_270")


def build_parent_inputs(temperature, eligible, reflectance):
    """Keep complete 810 m observations and compute indices from averaged reflectance."""
    if eligible.dtype != bool or temperature.shape != eligible.shape:
        raise ValueError("Expected aligned 270 m temperatures and eligibility mask")
    if reflectance.shape != (len(BANDS), *[3 * n for n in eligible.shape]):
        raise ValueError("Expected five aligned 90 m reflectance bands")
    if not np.isfinite(temperature[eligible]).all():
        raise ValueError("Incomplete thermal observations under an eligible parent")
    coarse, counts = complete_mean(np.where(eligible, temperature, np.nan))
    valid = _children(eligible)
    if not np.isfinite(reflectance[:, valid]).all():
        raise ValueError("Incomplete reflectance under an eligible parent")
    bands = [complete_mean(np.where(valid, band, np.nan), factor=9)[0] for band in reflectance]
    cube = features(bands)
    np.testing.assert_array_equal(np.isfinite(cube).all(axis=0), counts == 9)
    return coarse, cube


def transfer_predictions(coarse, cube, targets, folds, leaves, side, supported):
    """Fit outside each held-out block, then predict directly at both target sizes."""
    predictions = {}
    for factor, fine in targets.items():
        predictions[factor] = {"B0": bicubic(coarse, supported, factor=factor),
                               "B1": np.full(fine.shape[1:], np.nan),
                               "M1": np.full(fine.shape[1:], np.nan)}
    for block, fold in folds.items():
        model = fit_tsharp(coarse, cube[NDVI], fold.train)
        forest = _forest(leaves[block]).fit(cube[:, fold.train].T, coarse[fold.train])
        window = crop(block, side)
        parent = coarse[window]
        test = fold.test[window]
        for factor, fine in targets.items():
            child_window = crop(block, side, factor)
            optical = fine[:, child_window[0], child_window[1]]
            use = _children(test, factor)
            raw = np.full(use.shape, np.nan)
            raw[use] = forest.predict(optical[:, use].T)
            predictions[factor]["M1"][child_window] = correct_parent_means(raw, parent, test, factor=factor)
            predictions[factor]["B1"][child_window] = model.predict(parent, optical[NDVI], test, factor=factor)
    for factor, fields in predictions.items():
        for field in fields.values():
            np.testing.assert_array_equal(np.isfinite(field), _children(supported, factor))
    return predictions


def evaluate(date, cache):
    grid, directory, audit, thermal270, optical270, _, original, prior_mask = load_design(date)
    rasters = directory / "rasters"

    def checked_raster(name, size, **kwargs):
        if sha(rasters / name) != audit["raster_sha256"][name]:
            raise ValueError(f"Changed audited input {name} for {date}")
        return read_pilot_grid(rasters / name, grid, size, **kwargs)

    optical90 = checked_raster("predictors_90m.tif", 90, predictors=True)
    eligible = np.isfinite(thermal270) & np.isfinite(optical270).all(axis=0) & (abs(optical270[NDVI]) <= 1)
    cache_file = cache / date / "optical.npz"
    if sha(cache_file) != audit["cache_sha256"]["optical.npz"]:
        raise ValueError(f"Changed optical source for {date}")
    with np.load(cache_file, allow_pickle=False) as data:
        means = data["means"]
        np.testing.assert_equal(means["invalid"][_children(eligible)], 0)
        reflectance = np.stack([means[name] for name in BANDS]).astype(float) * SCALE
    coarse, cube = build_parent_inputs(thermal270, eligible, reflectance)
    cfg = audit["geometry"]
    side, remainder = divmod(cfg["block_width_m"], 810)
    if remainder:
        raise ValueError("Block boundaries must follow the 810 m lattice")
    folds, audit_rows = {}, []
    supported = np.zeros_like(coarse, dtype=bool)
    rule = SupportRule(**cfg["support_rule"])
    for fold, info, reasons in iter_checked_folds(np.isfinite(coarse), side, cfg["buffer_m"], 810, rule):
        block = fold.block_id
        if block not in original:
            reasons.append("outside_original_support")
        if not reasons:
            folds[block] = fold
            supported |= fold.test
        audit_rows.append(dict(date=date, row=block[0], col=block[1], **info,
                               included=not reasons, reasons="|".join(reasons)))
    if not folds:
        raise ValueError(f"No supported 810 m block on {date}")
    matched = _children(supported, 9)
    if (matched & ~_children(prior_mask)).any():
        raise ValueError("Transfer test cells extend outside the original scored footprint")
    leaves = {(int(r["block_row"]), int(r["block_col"])): int(r["leaf"])
              for r in read_rows(directory / "scores/paired_blocks.csv")}
    if leaves.keys() != original.keys() or not set(leaves.values()) <= set(LEAF_SIZES):
        raise ValueError("Archived per-block forest settings disagree with the original design")
    predictions = transfer_predictions(coarse, cube, {3: optical270, 9: optical90},
                                       folds, leaves, side, supported)

    reference = checked_raster("reference_90m_K.tif", 90)
    with np.load(rasters / "held_out_predictions.npz", allow_pickle=False) as data:
        check_archive(data, date, grid, 90)
        previous = {}
        for method in METHODS:
            field = data[method]
            np.testing.assert_array_equal(np.isfinite(field), _children(prior_mask))
            previous[method] = np.where(matched, field, np.nan)
    cover_path = ROOT / "pilot/rasters/worldcover_90m.tif"
    if sha(cover_path) != audit["support"]["worldcover_sha256"]:
        raise ValueError("Changed land-cover overlay")
    fractions90 = read_pilot_grid(cover_path, grid, 90, band_names=FRACTIONS)
    labels90 = classify(fractions90)
    fractions270 = parent_fractions(fractions90)
    relations = compare_scales(thermal270, optical270[NDVI], classify(fractions270),
                               coarse, cube[NDVI], classify(parent_fractions(fractions270)), side)
    classes = []
    for arm, fields in [(ARMS[0], previous), (ARMS[1], predictions[9])]:
        for row in block_scores(labels90, reference, fields, matched, factor=9):
            classes.append(dict(date=date, arm=arm, **{k: row[k] for k in
                                ("group", "method", "children", "rmse_K", "mae_K", "bias_K", "r2")}))

    block_rows = []
    for block in folds:
        row = dict(date=date, row=block[0], col=block[1], leaf=leaves[block],
                   parents_810m=int(folds[block].test.sum()))
        for arm, factor, truth, fields in [(ARMS[0], 9, reference, previous),
                                           (ARMS[1], 9, reference, predictions[9]),
                                           (ARMS[2], 3, thermal270, predictions[3])]:
            window = crop(block, side, factor)
            use = _children(supported[crop(block, side)], factor)
            for method, field in fields.items():
                errors = field[window][use] - truth[window][use]
                row[f"{arm}_{method}_rmse_K"] = float(np.sqrt(np.mean(errors**2)))
        block_rows.append(row)
    diagnostics = {}
    for factor, truth in [(3, thermal270), (9, reference)]:
        stats = score_block(coarse, truth, predictions[factor], supported, factor=factor)
        if stats["Reference"]["parent_max_abs_K"] > 5e-5 or max(
                stats[m]["parent_max_abs_K"] for m in ("M1", "B1")) > 1e-10:
            raise ValueError("Re-aggregation differs from the observed 810 m parent")
        diagnostics[f"810_to_{810 // factor}"] = stats
    summary = dict(original_blocks=len(original), matched_blocks=len(folds),
                   complete_810m_parents=int(np.isfinite(coarse).sum()), scored_810m_parents=int(supported.sum()),
                   original_90m_cells=int(prior_mask.sum()) * 9, matched_90m_cells=int(matched.sum()),
                   mean_block_rmse_K={a: {m: float(np.mean([r[f"{a}_{m}_rmse_K"] for r in block_rows]))
                                          for m in METHODS} for a in ARMS},
                   pooled_transfer_diagnostics=diagnostics)
    save_arrays(rasters / "transfer_predictions.npz", coarse=coarse, supported=supported,
                landsat_date=date, west=grid["west"], north=grid["north"], crs=grid["crs"], cell_m=810,
                **{f"{m}_{810 // f}m": field for f, fields in predictions.items() for m, field in fields.items()})
    return summary, {"block_rmse": block_rows, "support": audit_rows, "class_scores": classes,
                     "relationships": [dict(date=date, **r) for r in relations]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache-dir", required=True, type=Path)
    args = parser.parse_args()
    dates = sorted(json.loads((ROOT / "evaluation/2022_comparison/results.json").read_text())["daily"])
    daily, tables = {}, {}
    with threadpool_limits(limits=1):
        for date in dates:
            daily[date], rows = evaluate(date, args.cache_dir)
            for key, entries in rows.items():
                tables.setdefault(key, []).extend(entries)
            print(f"{date}: {daily[date]['matched_blocks']} matched blocks scored", flush=True)
    results = dict(daily=daily, mean_block_and_date_rmse_K={
        a: {m: float(np.mean([d["mean_block_rmse_K"][a][m] for d in daily.values()]))
            for m in METHODS} for a in ARMS})
    OUT.mkdir(exist_ok=True)
    for key, rows in tables.items():
        write_csv(OUT / f"{key}.csv", rows)
    (OUT / "results.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(results["mean_block_and_date_rmse_K"], indent=2))


if __name__ == "__main__":
    main()

"""Compare the eight 2022 dates using the registered crossed date/block bootstrap."""

import csv
import json
from collections import defaultdict

import numpy as np

from .evaluation_pair import ROOT


CONTRASTS = ("bicubic_minus_forest_K", "tsharp_minus_forest_K")
REPLICATES = 50_000
SEED = 42
MARGIN_K = 0.1


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def load_scores(root):
    dates = sorted(row["landsat_date"] for row in read_rows(root / "design/analysis_dates.csv")
                   if row["analysis_role"] == "evaluation" and row["landsat_date"].startswith("2022-"))
    if len(dates) != 8 or len(set(dates)) != len(dates):
        raise ValueError("Expected eight distinct 2022 evaluation dates in the manifest")
    scores = {}
    geographic_ids = set()
    for date in dates:
        folder = root / "evaluation" / date
        expected = {(int(row["outer_row"]), int(row["outer_col"])): int(row["test_parents"])
                    for row in read_rows(folder / "outer_folds.csv") if row["supported"] == "True"}
        date_scores = {}
        for row in read_rows(folder / "scores/paired_blocks.csv"):
            block = (int(row["block_row"]), int(row["block_col"]))
            if row["landsat_date"] != date or block in date_scores:
                raise ValueError(f"Unexpected date or duplicate score for {date}, {block}")
            if expected.get(block) != int(row["test_parents"]):
                raise ValueError(f"Scored footprint differs from the supported fold for {date}, {block}")
            pair = [float(row[name]) for name in CONTRASTS]
            if not np.isfinite(pair).all():
                raise ValueError(f"Non-finite score for {date}, {block}")
            date_scores[block] = pair
        if not expected or date_scores.keys() != expected.keys():
            raise ValueError(f"Missing supported folds for {date}")
        scores[date] = date_scores
        geographic_ids.update(date_scores)
    blocks = sorted(geographic_ids)
    indices = {block: i for i, block in enumerate(blocks)}
    values = np.full((len(dates), len(blocks), len(CONTRASTS)), np.nan)
    for i, date in enumerate(dates):
        for block, pair in scores[date].items():
            values[i, indices[block]] = pair
    return dates, values


def crossed_bootstrap(values, replicates=REPLICATES, seed=SEED):
    """Return daily means and valid bootstrap means for paired date × block × contrast data."""
    values = np.asarray(values, dtype=float)
    if values.ndim != 3 or min(values.shape) == 0 or replicates < 1:
        raise ValueError("Expected nonempty date, block and contrast dimensions and positive replicates")
    observed = np.isfinite(values[:, :, 0])
    if np.isinf(values).any() or not (np.isfinite(values) == observed[:, :, None]).all():
        raise ValueError("All contrasts must share one finite footprint with NaN for missing pairs")
    if not observed.any(axis=0).all() or not observed.any(axis=1).all():
        raise ValueError("Every included date and geographic ID must have a supported intersection")
    n_dates, n_blocks, _ = values.shape
    rng = np.random.Generator(np.random.PCG64(seed))
    date_draws = rng.integers(n_dates, size=(replicates, n_dates))
    block_draws = rng.integers(n_blocks, size=(replicates, n_blocks))
    draws = []
    for start in range(0, replicates, 256):
        dates = date_draws[start:start + 256]
        blocks = block_draws[start:start + 256]
        # Each replicate uses the same block IDs on every selected date.
        counts = observed[dates[:, :, None], blocks[:, None, :]].sum(axis=2)
        valid = (counts > 0).all(axis=1)
        if valid.any():
            sample = values[dates[valid, :, None], blocks[valid, None, :]]
            date_means = np.nansum(sample, axis=2) / counts[valid, :, None]
            draws.append(date_means.mean(axis=1))
    if not draws:
        raise ValueError("No replicate had observations for every sampled date")
    return np.nanmean(values, axis=1), np.concatenate(draws)


def decision(low, high):
    if low > 0:
        winner = "forest"
    elif high < 0:
        winner = "comparator"
    else:
        winner = "unresolved"
    if low > MARGIN_K:
        practical = "forest_gain_exceeds_margin"
    elif high < -MARGIN_K:
        practical = "comparator_gain_exceeds_margin"
    elif low > -MARGIN_K and high < MARGIN_K:
        practical = "both_gains_at_margin_ruled_out"
    else:
        practical = "interval_reaches_practical_threshold"
    return winner, practical


def coverage(root, dates, filename, group_key, unit, omitted_key, cell_area):
    """Mean daily area and retention pooled over eligible cell-date occurrences."""
    totals = defaultdict(lambda: np.zeros(3, dtype=int))
    for date in dates:
        for row in read_rows(root / "evaluation" / date / filename):
            counts = [int(row[f"eligible_{unit}"]), int(row[f"supported_{unit}"]),
                      int(row[f"{omitted_key}_{unit}"])]
            if counts[0] != counts[1] + counts[2]:
                raise ValueError(f"Inconsistent coverage for {date}, {row[group_key]}")
            totals[row[group_key]] += counts
    result = {}
    for group, counts in totals.items():
        eligible, scored, omitted = counts * cell_area / len(dates)
        result[group] = {"eligible_km2": eligible, "scored_km2": scored, "omitted_km2": omitted,
                         "retained_fraction": scored / eligible if eligible else None}
    return result


def main():
    dates, values = load_scores(ROOT)
    daily, draws = crossed_bootstrap(values)
    limits = np.quantile(draws, [0.025, 0.975], axis=0, method="linear")
    comparisons = {}
    for j, name in enumerate(CONTRASTS):
        low, high = limits[:, j]
        winner, practical = decision(low, high)
        comparisons[name] = {"mean_K": daily[:, j].mean(), "percentile_95_K": [low, high],
                             "lower_rmse": winner, "practical_decision": practical}
    observed = np.isfinite(values[:, :, 0])
    output = {
        "date_count": len(dates), "distinct_blocks": values.shape[1],
        "blocks_on_every_date": int(observed.all(axis=0).sum()),
        "observed_date_block_pairs": int(observed.sum()),
        "bootstrap": {"seed": SEED, "generator": "PCG64", "attempted": REPLICATES,
                      "used": len(draws), "omitted": REPLICATES - len(draws),
                      "percentile_method": "linear", "practical_margin_K": MARGIN_K},
        "comparisons": comparisons,
        "daily": {date: {"supported_blocks": int(observed[i].sum()),
                         **dict(zip(CONTRASTS, daily[i]))} for i, date in enumerate(dates)},
        "mean_daily_area_by_zone": coverage(ROOT, dates, "zones.csv", "zone", "parents",
                                            "omitted", 0.27 ** 2),
        "mean_daily_area_by_land_cover": coverage(ROOT, dates, "land_cover.csv", "group",
                                                  "children", "unsupported", 0.09 ** 2),
    }
    path = ROOT / "evaluation/2022_comparison/results.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(comparisons, indent=2))


if __name__ == "__main__":
    main()

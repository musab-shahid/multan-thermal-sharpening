"""Rebuild the complete 2022 comparison from the three separate method RMSEs."""

import csv
import json
from pathlib import Path

import numpy as np


def main():
    evaluation = Path(__file__).resolve().parents[1] / "evaluation"
    result = json.loads((evaluation / "2022_comparison/results.json").read_text())
    dates = sorted(result["daily"])
    contrasts = ["bicubic_minus_forest_K", "tsharp_minus_forest_K"]
    all_methods = []
    all_ids = []
    for date in dates:
        by_block = {}
        with (evaluation / date / "scores/block_metrics.csv").open(newline="") as stream:
            for row in csv.DictReader(stream):
                key = int(row["block_row"]), int(row["block_col"])
                methods = by_block.setdefault(key, {})
                assert row["landsat_date"] == date and row["method"] not in methods
                methods[row["method"]] = (int(row["children"]), float(row["rmse_K"]))
        ids = sorted(by_block)
        daily_methods = []
        for block in ids:
            methods = by_block[block]
            assert methods.keys() == {"B0", "B1", "M1"}
            assert len({n for n, _ in methods.values()}) == 1
            daily_methods.append([methods[m][1] for m in ("B0", "B1", "M1")])
        all_ids.append(ids)
        all_methods.append(daily_methods)
    assert len(dates) == 8 and all(ids == all_ids[0] for ids in all_ids)
    assert len(all_ids[0]) == 69
    errors = np.asarray(all_methods)
    delta = errors[:, :, :2] - errors[:, :, 2:3]
    daily = delta.mean(axis=1)
    np.testing.assert_allclose(daily, [[result["daily"][d][k] for k in contrasts] for d in dates],
                               rtol=0, atol=1e-12)

    # Count how often each date and block appears, then weight the complete table.
    # This route uses no resampled date-by-block array and no precomputed differences.
    n_dates, n_blocks, _ = errors.shape
    repeats = 50_000
    rng = np.random.Generator(np.random.PCG64(42))
    date_draws = rng.integers(n_dates, size=(repeats, n_dates))
    block_draws = rng.integers(n_blocks, size=(repeats, n_blocks))
    date_weights = np.stack([np.bincount(ids, minlength=n_dates) for ids in date_draws])
    block_weights = np.stack([np.bincount(ids, minlength=n_blocks) for ids in block_draws])
    assert result["bootstrap"]["used"] == repeats and result["bootstrap"]["omitted"] == 0
    for i, k in enumerate(contrasts):
        means = ((date_weights @ delta[:, :, i]) * block_weights).sum(axis=1) / (n_dates * n_blocks)
        np.testing.assert_allclose(np.percentile(means, [2.5, 97.5]),
                                   result["comparisons"][k]["percentile_95_K"], rtol=0, atol=1e-12)
        np.testing.assert_allclose(daily[:, i].mean(), result["comparisons"][k]["mean_K"],
                                   rtol=0, atol=1e-12)
    print("Verified both means and all four percentile endpoints to 1e-12 K.")
    print("Mean block RMSE for B0, B1, M1 (K):", errors.mean(axis=(0, 1)))


if __name__ == "__main__":
    main()

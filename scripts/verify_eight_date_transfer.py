"""Reconstruct the transfer comparison from block scores or verify the full rasters."""

import argparse
import json

import numpy as np
import tifffile

from scripts.verify_evaluation_folds import axis_gap, check_counts
from scripts.verify_evaluation_scores import GROUPS, METHODS, ROOT, check_values, errors, read_rows


def recover_parents(directory, rows, geometry):
    with np.load(directory / "support_masks.npz") as saved:
        eligible, original = saved["eligible"], saved["supported"]
    h, w = eligible.shape
    complete = eligible.reshape(h // 3, 3, w // 3, 3).all(axis=(1, 3))
    y, x = np.nonzero(complete)
    side = geometry["block_width_m"] // 810
    h, w = complete.shape
    ncols = (w + side - 1) // side
    ids = y // side * ncols + x // side
    output = np.zeros_like(complete)
    expected = {divmod(i, ncols) for i in np.unique(ids)}
    for row in rows:
        r, c = int(row["row"]), int(row["col"])
        expected.remove((r, c))
        test = ids == r * ncols + c
        far = np.hypot(axis_gap(y, r, side, h, 810), axis_gap(x, c, side, w, 810)) >= geometry["buffer_m"]
        supported = check_counts(row, ids[far], test.sum(), geometry["support_rule"])
        if supported and original[3 * y[test], 3 * x[test]].all():
            output[y[test], x[test]] = True
            assert row["included"] == "True"
        else:
            assert row["included"] == "False"
    assert not expected
    return output, complete


def check_block_table(results, rows):
    """Weight blocks equally within each date, then give each date equal weight."""
    dates = results["daily"]
    arms = ("270_to_90", "810_to_90", "810_to_270")
    assert {row["date"] for row in rows} == set(dates)
    totals = {arm: [] for arm in arms}
    for date, summary in dates.items():
        blocks = [row for row in rows if row["date"] == date]
        ids = {(int(row["row"]), int(row["col"])) for row in blocks}
        assert len(ids) == len(blocks) == summary["matched_blocks"]
        counts = [int(row["parents_810m"]) for row in blocks]
        assert min(counts) > 0 and sum(counts) == summary["scored_810m_parents"]
        assert 81 * sum(counts) == summary["matched_90m_cells"]
        for arm in arms:
            values = np.array([[float(row[f"{arm}_{method}_rmse_K"]) for method in METHODS]
                               for row in blocks])
            assert np.isfinite(values).all() and (values >= 0).all()
            daily = values.mean(axis=0)
            expected = [summary["mean_block_rmse_K"][arm][method] for method in METHODS]
            np.testing.assert_allclose(daily, expected, rtol=0, atol=1e-12)
            totals[arm].append(daily)
    for arm in arms:
        expected = [results["mean_block_and_date_rmse_K"][arm][method] for method in METHODS]
        np.testing.assert_allclose(np.mean(totals[arm], axis=0), expected, rtol=0, atol=1e-12)
    print(f"Verified all nine transfer scores from {len(rows)} block-date records across {len(dates)} dates.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables-only", action="store_true",
                        help="Use the committed block scores without reading full-size rasters.")
    args = parser.parse_args()
    evaluation = ROOT / "evaluation"
    folder = evaluation / "eight_date_transfer"
    results = json.loads((folder / "results.json").read_text())
    blocks = read_rows(folder / "block_rmse.csv")
    check_block_table(results, blocks)
    if args.tables_only:
        return
    geometry = json.loads((ROOT / "design/spatial_geometry.json").read_text())
    tables = {"block_rmse": blocks, "support": read_rows(folder / "support.csv"),
              "class_scores": read_rows(folder / "class_scores.csv")}
    fractions = tifffile.imread(ROOT / "pilot/rasters/worldcover_90m.tif")
    labels = np.full(fractions.shape[1:], GROUPS.index("mixed"))
    for i, proportion in enumerate(fractions[:-1]):
        labels[proportion >= .75 - 1e-6] = i
    labels[fractions[-1] > 1e-6] = GROUPS.index("unmapped")
    for date, summary in results["daily"].items():
        directory = evaluation / date
        rasters = directory / "rasters"
        selected = {k: [r for r in v if r["date"] == date] for k, v in tables.items()}
        test, complete = recover_parents(directory, selected["support"], geometry)
        truth = {s: tifffile.imread(rasters / name).astype(float) for s, name in
                 [(90, "reference_90m_K.tif"), (270, "coarse_270m_K.tif")]}
        with np.load(rasters / "transfer_predictions.npz") as transfer:
            np.testing.assert_array_equal(test, transfer["supported"])
            coarse = transfer["coarse"]
            np.testing.assert_array_equal(np.isfinite(coarse), complete)
            arms = {f"810_to_{s}": {m: transfer[f"{m}_{s}m"] for m in METHODS} for s in (90, 270)}
        with np.load(rasters / "held_out_predictions.npz") as previous:
            arms["270_to_90"] = {m: previous[m] for m in METHODS}
        h, w = test.shape
        block_side = geometry["block_width_m"] // 810
        block_columns = (w + block_side - 1) // block_side
        ref = truth[90].reshape(h, 9, w, 9).mean(axis=(1, 3))
        np.testing.assert_allclose(ref[complete], coarse[complete], rtol=0, atol=5e-5)
        assert int(test.sum()) * 81 == summary["matched_90m_cells"]
        for arm, fields in arms.items():
            target = int(arm.split("_")[-1])
            f = 810 // target
            mask = np.kron(test, np.ones((f, f), bool))
            r, c = np.nonzero(mask)
            # The integer ID is common to every target cell in one geographic block.
            side = block_side * f
            ids = r // side * block_columns + c // side
            counts = np.bincount(ids)
            for method, field in fields.items():
                if arm.startswith("810"):
                    np.testing.assert_array_equal(np.isfinite(field), mask)
                    means = field.reshape(h, f, w, f).mean(axis=(1, 3))
                    if method != "B0":
                        np.testing.assert_allclose(means[test], coarse[test], rtol=0, atol=1e-10)
                difference = field[mask] - truth[target][mask]
                sse = np.bincount(ids, weights=difference**2)
                assert len(selected["block_rmse"]) == np.count_nonzero(counts)
                for row in selected["block_rmse"]:
                    i = int(row["row"]) * block_columns + int(row["col"])
                    assert int(row["parents_810m"]) * f**2 == counts[i]
                    np.testing.assert_allclose(np.sqrt(sse[i]/counts[i]), float(row[f"{arm}_{method}_rmse_K"]),
                                               rtol=0, atol=1e-12)
                occupied = counts > 0
                np.testing.assert_allclose(np.sqrt(sse[occupied]/counts[occupied]).mean(),
                                           summary["mean_block_rmse_K"][arm][method], rtol=0, atol=1e-12)
                if target == 90:
                    for row in selected["class_scores"]:
                        if (row["arm"], row["method"]) != (arm, method):
                            continue
                        label = row["group"]
                        use = mask if label == "all" else mask & (labels == GROUPS.index(label))
                        assert int(row["children"]) == use.sum()
                        if use.any():
                            check_values(row, errors(field[use], truth[target][use]))
        print(f"{date}: verified support, block RMSEs, class metrics and parent means")


if __name__ == "__main__":
    main()

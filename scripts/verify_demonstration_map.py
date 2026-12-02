"""Verify the on-disk GeoTIFF, masked coverage and coarse reconciliation independently."""

import argparse
import json
from pathlib import Path

import numpy as np
import tifffile
from pyproj import Transformer

from multan_thermal.demonstration_map import FILENAME, OUT
from multan_thermal.evaluation_pair import ROOT, evaluation_pair
from multan_thermal.fetch_demo_optical import DATE, NAMES, read_strip, windows
from multan_thermal.tune_evaluation import sha


def check_shared_sample():
    with tifffile.TiffFile(OUT / "centre_sample_10m_K.tif") as fine_file, \
            tifffile.TiffFile(OUT / "centre_observed_90m_K.tif") as parent_file:
        for tif, size in [(fine_file, 10), (parent_file, 90)]:
            assert tif.pages[0].tags[33550].value == (size, size, 0)
            assert int(tif.geotiff_metadata["ProjectedCSTypeGeoKey"]) == 32643
        assert fine_file.pages[0].tags[33922].value == parent_file.pages[0].tags[33922].value
        fine, parent = fine_file.asarray(), parent_file.asarray()
    groups = fine.reshape(21, 9, 21, 9)
    present = (groups != -9999).sum(axis=(1, 3))
    assert np.isin(present, [0, 81]).all()
    used = present == 81
    assert used.any() and (parent[used] != -9999).all()
    maximum = abs(groups.mean(axis=(1, 3), dtype=float)[used] - parent[used]).max()
    assert maximum < .00005
    return {"sample_parents": int(used.sum()), "sample_max_abs_K": float(maximum)}


def check_sample_fit(grid, pair, optical_dir, observed, report):
    """Refit from the original rasters and reconstruct the published central estimate."""
    from sklearn.ensemble import RandomForestRegressor

    source = ROOT / "evaluation" / DATE / "rasters"
    temp = tifffile.imread(source / "coarse_270m_K.tif")
    optical = tifffile.imread(source / "predictors_270m.tif")
    train = (temp != -9999) & (optical != -9999).all(axis=0) & (abs(optical[3]) <= 1)
    assert int(train.sum()) == report["training_parents_270m"]
    forest = RandomForestRegressor(n_estimators=64, min_samples_leaf=3, max_features=1.0,
                                   bootstrap=True, random_state=42, n_jobs=1)
    forest.fit(optical[:, train].T, temp[train])
    top, left = report["sample_top_left_parent"]
    strips = []
    for start, rows in windows(grid):
        lo, hi = max(top, start), min(top+21, start+rows)
        if lo < hi:
            strip = read_strip(optical_dir, grid, pair["sentinel_ee_id"], start, rows)
            strips.append(strip[(lo-start)*9:(hi-start)*9, left*9:(left+21)*9])
    p = np.concatenate(strips)
    saved = tifffile.imread(OUT / "centre_sample_10m_K.tif")
    valid = saved != -9999
    b, g, r, n, s = [p[k][valid].astype(float)*.0001 for k in NAMES[:-1]]
    x = np.column_stack([r, n, s, (n-r)/(n+r), (s-n)/(s+n), (g-s)/(g+s),
                         ((s+r)-(n+b))/((s+r)+(n+b))])
    raw = np.full(saved.shape, np.nan)
    raw[valid] = forest.predict(x)
    means = raw.reshape(21, 9, 21, 9).mean(axis=(1, 3))
    offsets = observed[top:top+21, left:left+21] - means
    rebuilt = raw + np.kron(offsets, np.ones((9, 9)))
    difference = float(np.max(abs(rebuilt[valid] - saved[valid])))
    assert difference <= .00003
    return difference


def native_check(grid, pair, optical_dir, original_cache):
    """Look up the original native source pixel independently at central target centres."""
    with np.load(original_cache, allow_pickle=False) as saved:
        source_crs = json.loads(saved["projections"].item())["B2"]["crs"]
        wx, ny = saved["window_origin"]
        native = {s: saved[f"native_{s}"] for s in (10, 20)}
    cy, cx = grid["height_30m"] * 3 // 2, grid["width_30m"] * 3 // 2
    yy, xx = np.mgrid[cy-18:cy+18, cx-18:cx+18]
    sx, sy = Transformer.from_crs(grid["crs"], source_crs, always_xy=True).transform(
        grid["west"] + 10*(xx+.5), grid["north"] - 10*(yy+.5))
    checked = dict.fromkeys(NAMES, 0)
    for start, rows in windows(grid):
        in_strip = (yy >= start*9) & (yy < (start+rows)*9)
        if not in_strip.any():
            continue
        strip = read_strip(optical_dir, grid, pair["sentinel_ee_id"], start, rows)
        for size, chip in native.items():
            u, v = (sx-wx)/size, (ny-sy)/size
            col, row = np.floor(u).astype(int), np.floor(v).astype(int)
            # Avoid ambiguous nearest-neighbour choices near a source pixel edge.
            inside = in_strip & (row >= 0) & (row < chip.shape[0]) & (col >= 0) & (col < chip.shape[1])
            inside &= (abs(u-np.rint(u)) > .15) & (abs(v-np.rint(v)) > .15)
            for name in chip.dtype.names:
                actual = strip[name][yy[inside]-start*9, xx[inside]]
                expected = chip[name][row[inside], col[inside]]
                np.testing.assert_array_equal(actual, np.where(expected < 0, 65535, expected))
                checked[name] += int(inside.sum())
    if min(checked.values()) == 0:
        raise ValueError("Native check window missed the map")
    return checked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--optical-dir", type=Path)
    parser.add_argument("--original-cache", type=Path)
    args = parser.parse_args()
    sample = check_shared_sample()
    if args.optical_dir is None and args.original_cache is None:
        print(json.dumps(sample, indent=2))
        return
    if args.optical_dir is None or args.original_cache is None:
        parser.error("Supply both optical paths for the full-map verification")
    grid, pair = evaluation_pair(DATE)
    report = json.loads((OUT / "checks.json").read_text())
    path = OUT / "rasters" / FILENAME
    assert sha(path) == report["file_sha256"]
    source = ROOT / "evaluation" / DATE / "rasters"
    audit = json.loads((source.parent / "audit.json").read_text())
    assert sha(args.original_cache) == audit["cache_sha256"]["optical.npz"]
    native = native_check(grid, pair, args.optical_dir, args.original_cache)
    observed = tifffile.imread(source / "reference_90m_K.tif").astype(float)
    fit_difference = check_sample_fit(grid, pair, args.optical_dir, observed, report)
    coarse_features = tifffile.imread(source / "predictors_90m.tif")
    eligible = (observed != -9999) & np.isfinite(observed) & (coarse_features != -9999).all(axis=0)
    with tifffile.TiffFile(path) as tif:
        pixel_size = tif.pages[0].tags[33550].value
        origin = tif.pages[0].tags[33922].value
        assert pixel_size == (10, 10, 0) and origin[3:5] == (grid["west"], grid["north"])
        assert int(tif.geotiff_metadata["ProjectedCSTypeGeoKey"]) == int(grid["crs"].split(":")[1])
        assert float(tif.pages[0].tags[42113].value) == -9999 and tif.pages[0].dtype == np.float32
        pixels = tif.asarray()
    valid_count, max_diff, squared_deviations = 0, 0., 0.
    for start, rows in windows(grid):
        p = read_strip(args.optical_dir, grid, pair["sentinel_ee_id"], start, rows)
        valid = np.isin(p["SCL"], [4, 5, 6])
        for name in NAMES[:-1]:
            valid &= p[name] != 65535
        # All reflectances are nonnegative, so an undefined index has all zero terms.
        for terms in [("B8", "B4"), ("B11", "B8"), ("B3", "B11"), ("B11", "B4", "B8", "B2")]:
            valid &= np.logical_or.reduce([p[n] > 0 for n in terms])
        expected = eligible[start:start+rows].copy()
        chunk = pixels[start*9:(start+rows)*9]
        total = np.zeros_like(expected, dtype=float)
        for i in range(9):
            for j in range(9):
                expected &= valid[i::9, j::9]
                total += chunk[i::9, j::9]
        np.testing.assert_array_equal(chunk != -9999, np.kron(expected, np.ones((9, 9), bool)))
        if expected.any():
            means = total / 81
            obs = observed[start:start+rows][expected]
            max_diff = max(max_diff, float(np.max(abs(means[expected] - obs))))
            valid_count += int(expected.sum())
            for i in range(9):
                for j in range(9):
                    delta = chunk[i::9, j::9][expected] - means[expected]
                    squared_deviations += np.sum(delta*delta)
    assert valid_count == report["exported_parents_90m"] and valid_count*81 == report["estimated_10m_cells"]
    assert max_diff < .00005
    sd = np.sqrt(squared_deviations / (valid_count*81))
    stats = report["exported_diagnostics"]
    np.testing.assert_allclose([max_diff, sd], [stats["max_abs_K"], stats["within_parent_sd_K"]],
                               atol=1e-10, rtol=0)
    y, x = report["sample_top_left_parent"]
    np.testing.assert_array_equal(tifffile.imread(OUT / "centre_sample_10m_K.tif"),
                                  pixels[y*9:(y+21)*9, x*9:(x+21)*9])
    fine = pixels[pixels != -9999]
    matched_observed = observed[pixels[4::9, 4::9] != -9999]
    verified = {"parents": valid_count, "maximum_discrepancy_K": max_diff,
                "within_parent_sd_K": sd, "observed_90m_variance_K2": float(matched_observed.var()),
                "estimated_10m_variance_K2": float(fine.var(dtype=float)),
                "native_optical_matches_by_band": native, "sample_refit_max_abs_K": fit_difference, **sample}
    output = json.dumps(verified, indent=2, allow_nan=False)
    (OUT / "verification.json").write_text(output + "\n", encoding="utf-8")
    print(output)


if __name__ == "__main__":
    main()

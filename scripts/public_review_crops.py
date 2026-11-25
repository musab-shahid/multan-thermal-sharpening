"""Cache public STAC browse bands and aligned binary masks for independent scene review."""

import argparse
import csv
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode

from PIL import Image
import tifffile

ROOT = Path(__file__).resolve().parents[1]
API = "https://planetarycomputer.microsoft.com/api/data/v1/item/bbox"
# One 51.84 km square on the 30 m UTM 42N grid. Browse pixels are 108 m.
BOUNDS = (712470, 3312900, 764310, 3364740)
LANDSAT_BANDS = ["red", "green", "blue", "nir08", "swir16"]
SENTINEL_BANDS = ["B04", "B03", "B02", "B08", "B11"]
LANDSAT_MASK = "((qa_pixel_b1%64)==0)&(qa_radsat_b1==0)&(lwir11_b1>0)"
SENTINEL_MASK = "&".join(["(SCL_b1>=4)", "(SCL_b1<=6)"] +
                         [f"({band}_b1>0)" for band in SENTINEL_BANDS])


def fetch(url, path):
    target = path.with_suffix(path.suffix + ".part")
    subprocess.run(["curl", "--fail", "--silent", "--show-error", "--max-time", "120",
                    "--retry", "3", "--retry-all-errors", url, "--output", str(target)], check=True)
    target.replace(path)


def acquire(row, directory):
    folder = directory / row["landsat_date"]
    folder.mkdir(parents=True, exist_ok=True)
    for sensor, collection, bands, mask in (
        ("landsat", "landsat-c2-l2", LANDSAT_BANDS, LANDSAT_MASK),
        ("sentinel", "sentinel-2-l2a", SENTINEL_BANDS, SENTINEL_MASK),
    ):
        item = row[sensor + "_stac_id"]
        base = {"collection": collection, "item": item, "coord_crs": "EPSG:32642",
                "dst_crs": "EPSG:32642", "return_mask": "false",
                "resampling": "nearest", "reproject": "nearest"}
        for name, fmt, size, extra in [
            ("browse", "tif", 480, [("assets", v) for v in bands]),
            ("mask", "png", 1728, [("expression", mask), ("rescale", "0,1")]),
        ]:
            path = folder / f"{sensor}-{name}.{fmt}"
            if not path.exists():
                params = urlencode(list(base.items()) + extra)
                box = ",".join(map(str, BOUNDS))
                fetch(f"{API}/{box}/{size}x{size}.{fmt}?{params}", path)
            if fmt == "tif":
                with tifffile.TiffFile(path) as f:
                    assert f.series[0].shape == (size, size, 5)
                    assert f.pages[0].tags["ModelPixelScaleTag"].value[:2] == (108, 108)
                    assert f.pages[0].tags["ModelTiepointTag"].value[3:5] == (BOUNDS[0], BOUNDS[3])
            else:
                with Image.open(path) as image:
                    assert image.size == (size, size) and image.mode in ("L", "1")
    item_path = folder / "sentinel-record.json"
    if not item_path.exists():
        url = "https://planetarycomputer.microsoft.com/api/stac/v1/collections/sentinel-2-l2a/items/"
        fetch(url + row["sentinel_stac_id"], item_path)
    record = json.loads(item_path.read_text(encoding="utf-8"))
    assert record["id"] == row["sentinel_stac_id"]
    print(row["landsat_date"], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--dates", nargs="+")
    args = parser.parse_args()
    with (ROOT / "inventory/candidate_pairs.csv").open() as handle:
        rows = list(csv.DictReader(handle))
    if args.dates:
        rows = [r for r in rows if r["landsat_date"] in args.dates]
    else:
        rows = [r for r in rows if int(r["review_rank_within_year_season"]) <= 2 or
                r["landsat_date"][5:7] in ("07", "08")]
    rows.sort(key=lambda r: (r["landsat_date"][5:7] not in ("07", "08"), r["landsat_date"]))
    with ThreadPoolExecutor(max_workers=5) as pool:
        list(pool.map(lambda row: acquire(row, args.cache), rows))


if __name__ == "__main__":
    main()

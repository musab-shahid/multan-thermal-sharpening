"""Fetch native-band centre samples on the Landsat-aligned 10 m demonstration grid."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from .evaluation_pair import evaluation_pair
from .predictors import BANDS
from .score_evaluation import save_arrays


DATE = "2022-05-10"
NAMES = (*BANDS, "SCL")
MISSING = 65535
PARENT_ROWS = 27


def windows(grid):
    height = grid["height_30m"] // 3
    for start in range(0, height, PARENT_ROWS):
        yield start, min(PARENT_ROWS, height - start)


def geometry(grid, start, rows):
    return {"crsCode": grid["crs"],
            "dimensions": {"width": grid["width_30m"] * 3, "height": rows * 9},
            "affineTransform": {"scaleX": 10, "scaleY": -10, "translateX": grid["west"],
                                "translateY": grid["north"] - 90 * start}}


def read_strip(directory, grid, scene, start, rows):
    with np.load(directory / f"row_{start:03d}.npz", allow_pickle=False) as data:
        if (data["scene"].item() != scene or
                json.loads(data["grid"].item()) != geometry(grid, start, rows)):
            raise ValueError("Cached strip has a different scene or georeferencing")
        pixels = data["pixels"]
    if (pixels.shape != (rows * 9, grid["width_30m"] * 3) or pixels.dtype.names != NAMES
            or any(pixels.dtype[n] != np.uint16 for n in NAMES)):
        raise ValueError("Unexpected optical dimensions, bands or data type")
    return pixels


def download_partition(project, output, grid, asset, starts):
    import ee
    ee.Initialize(project=project)
    stack = ee.Image(asset).select(list(NAMES)).toUint16().unmask(MISSING, False)
    for start, rows in starts:
        path = output / f"row_{start:03d}.npz"
        if not path.exists():
            projection = geometry(grid, start, rows)
            pixels = ee.data.computePixels({"expression": stack, "fileFormat": "NUMPY_NDARRAY",
                                            "grid": projection})
            save_arrays(path, pixels=pixels, scene=asset, grid=json.dumps(projection))
        read_strip(output, grid, asset, start, rows)
        print(f"Verified optical parent rows {start} to {start + rows - 1}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    grid, pair = evaluation_pair(DATE)
    args.output.mkdir(parents=True, exist_ok=True)
    # Interleave the geographic strips across independent Earth Engine clients.
    work = list(reversed(list(windows(grid))))
    jobs = [(args.project, args.output, grid, pair["sentinel_ee_id"], work[i::args.workers])
            for i in range(args.workers)]
    if args.workers == 1:
        download_partition(*jobs[0])
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            submitted = [pool.submit(download_partition, *job) for job in jobs]
            for job in submitted:
                job.result()


if __name__ == "__main__":
    main()

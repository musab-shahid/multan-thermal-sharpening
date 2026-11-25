"""Download the pilot's original Landsat samples and aligned optical and AOI flags."""

import argparse
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

import ee
import numpy as np

from review_scenes import masks

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    grid = json.loads((ROOT / "pilot/grid.json").read_text())
    evidence = json.loads((ROOT / "review/ee_checks" / (grid['date'] + '.json')).read_text())
    feature = json.loads((ROOT / "inventory/study_area.geojson").read_text())
    ee.Initialize(project=args.project)
    landsat = ee.Image(evidence['landsat_ee_id'])
    sentinel = ee.Image(evidence['sentinel_ee_id'])
    projection = landsat.select('ST_B10').projection().getInfo()
    if projection['crs'] != grid['crs'] or projection['transform'] != grid['source_transform']:
        raise ValueError(f"Source projection differs from the pilot grid: {projection}")
    aoi = ee.Geometry(feature['geometry'])
    stack = ee.Image.cat(
        landsat.select('ST_B10').unmask(0, False).rename('dn').toUint16(),
        landsat.select('QA_PIXEL').unmask(1, False).rename('qa').toUint16(),
        landsat.select('QA_RADSAT').unmask(65535, False).rename('saturation').toUint16(),
        masks(landsat, sentinel).select('sentinel').toByte(),
        ee.Image.constant(1).clip(aoi).unmask(0, False).toByte().rename('aoi'),
    )
    strips = []
    width, height = grid['width_30m'], grid['height_30m']
    for row in range(0, height, 324):
        rows = min(324, height - row)
        request_grid = {
            'dimensions': {'width': width, 'height': rows}, 'crsCode': grid['crs'],
            'affineTransform': {'scaleX': 30, 'scaleY': -30,
                                'translateX': grid['west'], 'translateY': grid['north'] - 30 * row},
        }
        strip = ee.data.computePixels({'expression': stack, 'fileFormat': 'NUMPY_NDARRAY',
                                       'grid': request_grid})
        if strip.shape != (rows, width):
            raise ValueError(f"Unexpected strip dimensions {strip.shape}")
        strips.append(strip)
        print(f"Fetched rows {row + 1} through {row + rows} of {height}", flush=True)
    raw = np.concatenate(strips)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=args.output.parent, suffix='.npz', delete=False) as handle:
        temp = Path(handle.name)
    try:
        np.savez_compressed(temp, pixels=raw, grid=json.dumps(grid, sort_keys=True),
                            landsat=evidence['landsat_ee_id'], sentinel=evidence['sentinel_ee_id'])
        os.replace(temp, args.output)
    finally:
        temp.unlink(missing_ok=True)


if __name__ == '__main__':
    main()

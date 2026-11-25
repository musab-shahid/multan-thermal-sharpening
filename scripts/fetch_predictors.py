"""Retrieve native-footprint Sentinel-2 means on the frozen 90 m pilot grid."""

import argparse
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

import ee
import numpy as np
from pyproj import Transformer

ROOT = Path(__file__).resolve().parents[1]
BANDS = ('B2', 'B3', 'B4', 'B8', 'B11')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    grid = json.loads((ROOT / 'pilot/grid.json').read_text())
    scene = json.loads((ROOT / 'review/ee_checks' / (grid['date'] + '.json')).read_text())
    ee.Initialize(project=args.project)
    download(grid, scene, args.output)


def download(grid, scene, output):
    image = ee.Image(scene['sentinel_ee_id'])
    source = {name: image.select(name).projection() for name in (*BANDS, 'SCL')}
    projections = ee.Dictionary(source).getInfo()
    base = projections['B2']['transform']
    for name, projection in projections.items():
        size = 20 if name in ('B11', 'SCL') else 10
        if (projection['crs'] != projections['B2']['crs'] or
                projection['transform'] != [size, 0, base[2], 0, -size, base[5]]):
            raise ValueError(f'Expected nested 10 m and 20 m Sentinel-2 grids, got {projection}')
    print('Verified the native projections', flush=True)
    scl = image.select('SCL')
    usable = scl.gte(4).And(scl.lte(6)).reproject(source['B2'])
    for name in BANDS:
        usable = usable.And(image.select(name).mask().unmask(0, False).reproject(source['B2']))
    # Intersect all native validity flags on the aligned 10 m source lattice.
    invalid = usable.unmask(0, False).Not().setDefaultProjection(source['B2'])
    invalid90 = invalid.reduceResolution(ee.Reducer.max(), maxPixels=256).rename('invalid')
    layers = []
    for name in BANDS:
        band = image.select(name).unmask(0, False).setDefaultProjection(source[name])
        layers.append(band.reduceResolution(ee.Reducer.mean(), maxPixels=256).rename(name))
    stack = ee.Image.cat(*layers, invalid90).toFloat()
    # A native-resolution window around the study centre provides independent check values.
    col, row = grid['width_30m'] // 6, grid['height_30m'] // 6
    cx, cy = Transformer.from_crs(grid['crs'], projections['B2']['crs'], always_xy=True).transform(
        grid['west'] + (col + .5)*90, grid['north'] - (row + .5)*90)
    wx = base[2] + 20 * np.floor((cx-base[2])/20) - 180
    ny = base[5] + 20 * np.ceil((cy-base[5])/20) + 180
    native = {}
    for size, names in ((10, BANDS[:4]), (20, ('B11', 'SCL'))):
        native[f'native_{size}'] = ee.data.computePixels({
            'expression': image.select(list(names)).toInt32().unmask(-1, False),
            'fileFormat': 'NUMPY_NDARRAY',
            'grid': {'crsCode': projections['B2']['crs'],
                     'affineTransform': {'scaleX': size, 'scaleY': -size, 'translateX': wx, 'translateY': ny},
                     'dimensions': {'width': 360//size, 'height': 360//size}}})
    strips = []
    height, width = grid['height_30m'] // 3, grid['width_30m'] // 3
    for row in range(0, height, 81):
        rows = min(81, height - row)
        result = ee.data.computePixels({
            'expression': stack, 'fileFormat': 'NUMPY_NDARRAY',
            'grid': {'crsCode': grid['crs'], 'dimensions': {'width': width, 'height': rows},
                     'affineTransform': {'scaleX': 90, 'scaleY': -90, 'translateX': grid['west'],
                                         'translateY': grid['north'] - row*90}}})
        if result.shape != (rows, width) or result.dtype.names != (*BANDS, 'invalid'):
            raise ValueError('Unexpected response shape or fields')
        strips.append(result)
        print(f'Fetched {row+rows} / {height} rows', flush=True)
    output.parent.mkdir(exist_ok=True, parents=True)
    with NamedTemporaryFile(dir=output.parent, suffix='.npz', delete=False) as tmp:
        tmp_path = Path(tmp.name)
    try:
        np.savez_compressed(tmp_path, means=np.concatenate(strips), grid=json.dumps(grid),
                            sentinel=scene['sentinel_ee_id'], projections=json.dumps(projections),
                            window_origin=[wx, ny], **native)
        tmp_path.replace(output)
    finally:
        tmp_path.unlink(missing_ok=True)


if __name__ == '__main__':
    main()

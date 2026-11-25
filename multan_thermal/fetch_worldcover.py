"""Fetch WorldCover overlap fractions on the pilot grid and independent 270 m checks."""

import argparse
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

import ee
import numpy as np

from .worldcover import GROUPS, ROOT


def fetch(stack, grid, size, first_row, rows, max_columns=None, first_col=0):
    width = max_columns or grid['width_30m']*30//size
    result = ee.data.computePixels({
        'expression': stack, 'fileFormat': 'NUMPY_NDARRAY',
        'grid': {'crsCode': grid['crs'], 'dimensions': {'width': width, 'height': rows},
                 'affineTransform': {'scaleX': size, 'scaleY': -size,
                                     'translateX': grid['west']+first_col*size,
                                     'translateY': grid['north']-first_row*size}}})
    if result.shape != (rows, width) or result.dtype.names != (*GROUPS, 'unknown'):
        raise ValueError('Unexpected Earth Engine output dimensions or band order')
    return np.stack([result[n] for n in result.dtype.names])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    grid = json.loads((ROOT/'pilot/grid.json').read_text())
    ee.Initialize(project=args.project)
    ids = ee.ImageCollection('ESA/WorldCover/v200').aggregate_array('system:index').getInfo()
    asset_id, = ['ESA/WorldCover/v200/' + index for index in ids if index == '2021']
    cover = ee.Image(asset_id).select('Map')
    projection = cover.projection()
    metadata = projection.getInfo()
    codes = [code for values in GROUPS.values() for code in values]
    group_ids = [i for i, values in enumerate(GROUPS.values()) for _ in values]
    grouped = cover.unmask(0, False).remap(codes, group_ids, len(GROUPS)).setDefaultProjection(projection)
    names = (*GROUPS, 'unknown')
    flags = ee.Image.cat(*[grouped.eq(i).rename(name) for i, name in enumerate(names)])
    fractions = flags.setDefaultProjection(projection).reduceResolution(ee.Reducer.mean(), maxPixels=4096).toFloat()
    height = grid['height_30m']//3
    strips = []
    for start in range(0, height, 81):
        strips.append(fetch(fractions, grid, 90, start, min(81, height-start)))
        print(f'Retrieved 90 m rows through {min(start+81, height)} of {height}', flush=True)
    # Direct native-to-270 m aggregation for the previously selected 21x21 test block.
    block = json.loads((ROOT/'pilot/block_comparison/results.json').read_text())['block_id']
    side = json.loads((ROOT/'design/spatial_geometry.json').read_text())['block_parents']
    direct = fetch(fractions, grid, 270, block[0]*side, side, side, block[1]*side)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=args.output.parent, suffix='.npz', delete=False) as tmp:
        tmp_path = Path(tmp.name)
    try:
        np.savez_compressed(tmp_path, fractions=np.concatenate(strips, axis=1), check270=direct,
                            check_block=block, names=names, asset=asset_id, grid=json.dumps(grid),
                            projection=json.dumps(metadata))
        tmp_path.replace(args.output)
    finally:
        tmp_path.unlink(missing_ok=True)


if __name__ == '__main__':
    main()

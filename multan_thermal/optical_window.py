"""Check a central 90 m cell against polygon overlaps with native Sentinel-2 pixels."""

import numpy as np
from pyproj import Transformer
from shapely.geometry import Polygon, box


def check_window(grid, projections, origin, native10, native20, means):
    row, col = grid['height_30m']//6, grid['width_30m']//6
    west, north = grid['west'] + 90*col, grid['north'] - 90*row
    transform = Transformer.from_crs(grid['crs'], projections['B2']['crs'], always_xy=True)
    corners = [(west, north), (west+90, north), (west+90, north-90), (west, north-90)]
    cell = Polygon([transform.transform(x, y) for x, y in corners])
    out = {'row_90m': row, 'column_90m': col, 'bands': {}}
    wx, ny = origin
    native_valid = True
    for pixels, size in ((native10, 10), (native20, 20)):
        weights = np.zeros(pixels.shape)
        for r, c in np.ndindex(pixels.shape):
            x, y = wx+c*size, ny-r*size
            weights[r,c] = cell.intersection(box(x, y-size, x+size, y)).area
        np.testing.assert_allclose(weights.sum(), cell.area, rtol=1e-9)
        overlaps = weights > 0
        for name in pixels.dtype.names:
            if name == 'SCL':
                native_valid &= bool(np.isin(pixels[name][overlaps], [4, 5, 6]).all())
                continue
            if (pixels[name][overlaps] < 0).any():
                native_valid = False
                continue
            exact = np.average(pixels[name][overlaps], weights=weights[overlaps]) * .0001
            gee = float(means[name][row, col]) * .0001
            out['bands'][name] = {'source_pixels': int(overlaps.sum()),
                                  'native_overlap_mean': float(exact), 'earth_engine_mean': gee,
                                  'absolute_difference': float(abs(gee-exact))}
    if means['invalid'][row, col] != int(not native_valid):
        raise ValueError('Native sample disagrees with the exported validity flag')
    if not native_valid:
        out['status'] = 'mask verified; centre cell ineligible'
    if any(band['absolute_difference'] > 1e-5 for band in out['bands'].values()):
        raise ValueError(f'Native area check exceeded 0.00001 reflectance: {out}')
    return out

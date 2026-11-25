"""Build and verify the April 2024 pilot GeoTIFFs from a cached Earth Engine download."""

import argparse
import json
from pathlib import Path

import numpy as np
import tifffile

from .aggregation import OFFSET_K, SCALE_K, complete_mean, landsat_valid

ROOT = Path(__file__).resolve().parents[1]
NODATA = -9999.0


def save_and_check(path, array, grid, size, is_temperature):
    """Write PixelIsArea in projected metres and verify the persisted grid and values."""
    epsg = int(grid['crs'].split(':')[1])
    keys = (1, 1, 0, 4, 1024, 0, 1, 1, 1025, 0, 1, 1, 3072, 0, 1, epsg, 3076, 0, 1, 9001)
    tiepoint = (0, 0, 0, grid['west'], grid['north'], 0)
    tags = [(33550, 'd', 3, (size, size, 0), False), (33922, 'd', 6, tiepoint, False),
            (34735, 'H', 20, keys, False)]
    if is_temperature:
        tags.append((42113, 's', 0, '-9999', False))
        pixels = np.where(np.isfinite(array), array, NODATA).astype(np.float32)
    else:
        pixels = array.astype(np.uint8)
    tifffile.imwrite(path, pixels, photometric='minisblack', compression='deflate',
                     metadata=None, extratags=tags)
    with tifffile.TiffFile(path) as tif:
        actual = tif.pages[0].tags
        np.testing.assert_array_equal(actual[33550].value, (size, size, 0))
        np.testing.assert_array_equal(actual[33922].value, tiepoint)
        np.testing.assert_array_equal(actual[34735].value, keys)
        if is_temperature and float(actual[42113].value) != NODATA:
            raise ValueError('Incorrect temperature nodata tag')
        stored = tif.asarray()
    expected_shape = (grid['height_30m'] * 30 // size, grid['width_30m'] * 30 // size)
    if stored.shape != expected_shape:
        raise ValueError(f'Unexpected shape in {path}: {stored.shape}')
    np.testing.assert_array_equal(stored, pixels)
    return stored


def direct_check(stored, dn, valid, factor):
    """Independently accumulate original integer samples at each child offset."""
    sums = np.zeros(stored.shape, dtype=np.int64)
    count = np.zeros(stored.shape, dtype=np.uint8)
    for row in range(factor):
        for col in range(factor):
            child = np.s_[row::factor, col::factor]
            sums += np.where(valid[child], dn[child], 0)
            count += valid[child]
    full = count == factor**2
    np.testing.assert_array_equal(stored != NODATA, full)
    if not full.any():
        return None, count
    direct = sums[full] / factor**2 * SCALE_K + OFFSET_K
    error = np.abs(stored[full].astype(np.float64) - direct)
    np.testing.assert_allclose(error, 0, rtol=0, atol=3.1e-5)
    return float(error.max()), count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    args = parser.parse_args()
    grid = json.loads((ROOT / 'pilot/grid.json').read_text())
    scene = json.loads((ROOT / 'review/ee_checks' / (grid['date'] + '.json')).read_text())
    report = build_thermal(args.input, grid, scene, ROOT/'pilot/rasters', sample_path=ROOT/'pilot/sample.npz')
    (ROOT / 'pilot/checks.json').write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(report, indent=2))


def build_thermal(input_path, grid, scene, directory, *, sample_path=None):
    """Build and check the 90/270 m thermal grids from one matched source cache."""
    with np.load(input_path, allow_pickle=False) as cache:
        if (json.loads(cache['grid'].item()) != grid or cache['landsat'].item() != scene['landsat_ee_id']
                or cache['sentinel'].item() != scene['sentinel_ee_id']):
            raise ValueError('Cache differs from the pilot grid or acquisitions')
        raw = cache['pixels']
        source = json.loads(cache['source_projection'].item()) if 'source_projection' in cache else None
    if raw.shape != (grid['height_30m'], grid['width_30m']):
        raise ValueError('Unexpected source raster shape')
    if not all(np.isin(raw[key], [0, 1]).all() for key in ('aoi', 'sentinel')):
        raise ValueError('Invalid AOI or optical mask in the source cache')
    if source is not None:
        sx, rx, x0, ry, sy, y0 = source['transform']
        if (source['crs'] != grid['crs'] or (sx, rx, ry, sy) != (30, 0, 0, -30)
                or (grid['west']-x0) % 30 or (grid['north']-y0) % 30):
            raise ValueError('Source Landsat pixels do not align with the frozen lattice')
    sx, rx, x0, ry, sy, y0 = grid['source_transform']
    if (sx, rx, ry, sy) != (30, 0, 0, -30):
        raise ValueError('Unsupported source grid')
    if any(value % 810 for value in (grid['west'] - x0, grid['north'] - y0,
                                      raw.shape[0] * 30, raw.shape[1] * 30)):
        raise ValueError('Pilot bounds must lie on source-aligned 810 m grid lines')
    inside = raw['aoi'].astype(bool)
    thermal = landsat_valid(raw['dn'], raw['qa'], raw['saturation'])
    optical = raw['sentinel'].astype(bool)
    valid = inside & thermal & optical
    temperature = np.where(valid, raw['dn'] * SCALE_K + OFFSET_K, np.nan)
    reference, n30 = complete_mean(temperature)
    coarse, n90 = complete_mean(reference)
    directory.mkdir(parents=True, exist_ok=True)
    report = {'date': grid['date'], 'landsat': scene['landsat_ee_id'], 'sentinel': scene['sentinel_ee_id'],
              'grid_30m_aoi_cells': int(inside.sum()), 'landsat_valid_in_aoi': int((inside & thermal).sum()),
              'sentinel_valid_in_aoi': int((inside & optical).sum()), 'joint_valid_30m': int(valid.sum()),
              'positive_dn_below_293_in_aoi': int((inside & (raw['dn'] > 0) & (raw['dn'] < 293)).sum())}
    if source is not None:
        report['source_projection'] = source
    for size, values, children, name in ((90, reference, n30, 'reference'),
                                         (270, coarse, n90, 'coarse')):
        stored = save_and_check(directory / f'{name}_{size}m_K.tif', values, grid, size, True)
        counts = save_and_check(directory / f'valid_children_{size}m.tif', children, grid, size, False)
        factor = size // 30
        max_error, direct_counts = direct_check(stored, raw['dn'], valid, factor)
        if size == 90:
            np.testing.assert_array_equal(counts, direct_counts)
            independently_full_90m = direct_counts == 9
        else:
            # Count the complete 90 m cells from their independently verified raw sample counts.
            expected = np.zeros(counts.shape, dtype=np.uint8)
            for r in range(3):
                for c in range(3):
                    expected += independently_full_90m[r::3, c::3]
            np.testing.assert_array_equal(counts, expected)
        report[f'{size}m'] = {'rows': values.shape[0], 'columns': values.shape[1],
                              'full_cells': int(np.isfinite(values).sum()),
                              'max_abs_difference_from_direct_30m_mean_K': max_error}
    common = np.repeat(np.repeat(np.isfinite(coarse), 3, axis=0), 3, axis=1)
    report['paired_90m_cells'] = int(common.sum())
    report['valid_90m_without_complete_parent'] = int((np.isfinite(reference) & ~common).sum())
    report['paired_fraction_of_aoi_30m_cells'] = float(common.sum() * 9 / inside.sum())
    # A small western AOI window includes complete, partial and empty groups.
    row, col = 92, 18  # 270 m grid, zero based
    if sample_path is not None:
        np.savez_compressed(sample_path, raw=raw[9*row:9*(row+3), 9*col:9*(col+3)],
                            reference_K=reference[3*row:3*(row+3), 3*col:3*(col+3)],
                            coarse_K=coarse[row:row+3, col:col+3],
                            west=grid['west'] + col*270, north=grid['north'] - row*270, crs=grid['crs'])
    return report


if __name__ == '__main__':
    main()

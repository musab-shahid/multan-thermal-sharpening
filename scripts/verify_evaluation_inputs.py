"""Recalculate the saved temperature and predictor grids from a date's Earth Engine inputs."""

import argparse
import json
from pathlib import Path

import numpy as np
import tifffile

ROOT = Path(__file__).resolve().parents[1]


def groups(array, factor):
    height, width = array.shape
    return array.reshape(height // factor, factor, width // factor, factor)


def check_raster(path, expected, tolerance):
    stored = tifffile.imread(path)
    valid = np.isfinite(expected)
    np.testing.assert_array_equal(stored == -9999, ~valid, err_msg=path.name)
    difference = stored[valid].astype(float) - expected[valid]
    np.testing.assert_allclose(difference, 0, rtol=0, atol=tolerance, err_msg=path.name)
    return float(np.max(np.abs(difference), initial=0))


def features(bands):
    blue, green, red, nir, swir = bands
    with np.errstate(divide='ignore', invalid='ignore'):
        result = np.stack((red, nir, swir, (nir-red)/(nir+red), (swir-nir)/(swir+nir),
                           (green-swir)/(green+swir),
                           ((swir+red)-(nir+blue))/((swir+red)+(nir+blue))))
    result[:, ~np.isfinite(result).all(axis=0)] = np.nan
    return result


def verify(date, cache_dir):
    directory = ROOT / 'evaluation' / date
    rasters = directory / 'rasters'
    pair = json.loads((directory / 'audit.json').read_text())['pair']
    with np.load(cache_dir / date / 'inputs.npz') as archive:
        assert archive['landsat'].item() == pair['landsat_ee_id']
        assert archive['sentinel'].item() == pair['sentinel_ee_id']
        grid = json.loads(archive['grid'].item())
        raw = archive['pixels']
    assert grid['date'] == date and raw.shape == (grid['height_30m'], grid['width_30m'])
    usable = ((raw['aoi'] == 1) & (raw['sentinel'] == 1) & (raw['dn'] >= 293)
              & ((raw['qa'] & 63) == 0) & (raw['saturation'] == 0))

    full = {}
    temperature_error = {}
    for factor, size, name in [(3, 90, 'reference'), (9, 270, 'coarse')]:
        full[size] = groups(usable, factor).all(axis=(1, 3))
        # At both scales start from the original integer samples.
        expected = groups(raw['dn'], factor).mean(axis=(1, 3)) * 0.00341802 + 149
        expected[~full[size]] = np.nan
        temperature_error[size] = check_raster(rasters / f'{name}_{size}m_K.tif', expected, 3.1e-5)
        children = usable if size == 90 else full[90]
        np.testing.assert_array_equal(tifffile.imread(rasters / f'valid_children_{size}m.tif'),
                                      groups(children, 3).sum(axis=(1, 3)))

    with np.load(cache_dir / date / 'optical.npz') as archive:
        assert archive['sentinel'].item() == pair['sentinel_ee_id']
        assert json.loads(archive['grid'].item()) == grid
        means = archive['means']
    assert means.shape == full[90].shape
    bands = np.stack([means[k] for k in ('B2', 'B3', 'B4', 'B8', 'B11')]).astype(float) / 10000
    bands[:, (means['invalid'] != 0) | ~full[90]] = np.nan
    fine = features(bands)
    # A coarse predictor needs all nine children and is calculated from the mean reflectances.
    bands[:, ~np.isfinite(fine).all(axis=0)] = np.nan
    coarse = features([groups(band, 3).mean(axis=(1, 3)) for band in bands])
    coarse[:, ~full[270]] = np.nan
    predictor_error = {size: check_raster(rasters / f'predictors_{size}m.tif', stack, 1.2e-7)
                       for size, stack in [(90, fine), (270, coarse)]}
    eligible = np.isfinite(coarse).all(axis=0) & (np.abs(coarse[3]) <= 1)
    with np.load(directory / 'support_masks.npz') as masks:
        np.testing.assert_array_equal(eligible, masks['eligible'])

    print(f'{date}: verified both temperature grids, child counts, seven predictors at each scale '
          f'and {eligible.sum():,} eligible parents.')
    print(f'Maximum temperature difference in K: {temperature_error}')
    print(f'Maximum predictor difference: {predictor_error}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--date', required=True)
    parser.add_argument('--cache-dir', required=True, type=Path)
    args = parser.parse_args()
    verify(args.date, args.cache_dir)

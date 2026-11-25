"""Sentinel-2 reflectance and indices on the Landsat analysis grids."""

import numpy as np

from .aggregation import complete_mean

BANDS = ('B2', 'B3', 'B4', 'B8', 'B11')
FEATURES = ('red', 'nir', 'swir1', 'NDVI', 'NDBI', 'MNDWI', 'BSI')
SCALE = 0.0001


def ratio(numerator, denominator):
    result = np.full_like(numerator, np.nan, dtype=np.float64)
    np.divide(numerator, denominator, out=result, where=denominator != 0)
    return result


def features(reflectance):
    blue, green, red, nir, swir = reflectance
    soil = swir + red
    vegetation = nir + blue
    return np.stack((red, nir, swir, ratio(nir-red, nir+red), ratio(swir-nir, swir+nir),
                     ratio(green-swir, green+swir), ratio(soil-vegetation, soil+vegetation)))


def build_stacks(dn, optical_valid, thermal90, thermal270):
    """Require the full set of defined predictors at each child and its parent."""
    valid = optical_valid & thermal90
    reflectance = np.where(valid, dn * SCALE, np.nan)
    fine = features(reflectance)
    fine_valid = np.isfinite(fine).all(axis=0)
    fine[:, ~fine_valid] = np.nan
    coarse_reflectance = np.stack([complete_mean(np.where(fine_valid, band, np.nan))[0]
                                   for band in reflectance])
    coarse = features(coarse_reflectance)
    coarse_valid = thermal270 & np.isfinite(coarse).all(axis=0)
    coarse[:, ~coarse_valid] = np.nan
    paired = coarse_valid.repeat(3, axis=0).repeat(3, axis=1)
    if np.any(paired & ~fine_valid):
        raise ValueError('Incomplete fine coverage under a valid coarse parent')
    return fine, coarse, paired

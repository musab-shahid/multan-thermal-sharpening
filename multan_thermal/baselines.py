"""B0 and B1 for aligned 3:1 Landsat grids. Temperatures are in kelvin."""

from dataclasses import dataclass

import numpy as np
from scipy.ndimage import distance_transform_edt

from .aggregation import complete_mean


def _temperature(values):
    array = np.asarray(values, dtype=np.float64)
    if array.ndim != 2 or not array.size:
        raise ValueError('Temperature must be a nonempty 2D grid')
    return np.where(np.isfinite(array) & (array != -9999), array, np.nan)


def _mask(mask, shape):
    mask = np.asarray(mask)
    if mask.shape != shape or mask.dtype != np.bool_:
        raise ValueError('Supply a boolean parent mask on the coarse grid')
    return mask


def _children(values):
    return values.repeat(3, axis=0).repeat(3, axis=1)


def _cubic_axis(values, axis):
    """Keys cubic convolution, a=-1/2, with replicated exterior edge samples."""
    n = values.shape[axis]
    # Child 3*i+1 is centred on parent i for coextensive PixelIsArea grids.
    x = (np.arange(3*n) - 1) / 3
    left = np.floor(x).astype(int)
    shape = list(values.shape)
    shape[axis] *= 3
    result = np.zeros(shape, dtype=np.float64)
    for offset in (-1, 0, 1, 2):
        index = left + offset
        d = np.abs(x - index)
        weight = np.where(d <= 1, 1 + d*d*(1.5*d - 2.5),
                          np.where(d < 2, -0.5*(d-1)*(d-2)**2, 0))
        weights = weight[:, None] if axis == 0 else weight[None, :]
        result += weights * np.take(values, np.clip(index, 0, n-1), axis=axis)
    return result


def bicubic(coarse_temperature, eligible_parents):
    """Interpolate observed coarse LST, returning only eligible parents' children."""
    coarse = _temperature(coarse_temperature)
    eligible = _mask(eligible_parents, coarse.shape) & np.isfinite(coarse)
    if not eligible.any():
        return np.full((3*coarse.shape[0], 3*coarse.shape[1]), np.nan)
    missing = ~np.isfinite(coarse)
    if missing.any():
        nearest = distance_transform_edt(missing, return_distances=False, return_indices=True)
        coarse = coarse[tuple(nearest)]
    fine = _cubic_axis(_cubic_axis(coarse, axis=1), axis=0)
    return np.where(_children(eligible), fine, np.nan)


def vegetation_term(ndvi):
    """The simplified TsHARP regressor (1 - NDVI)^0.625."""
    ndvi = np.asarray(ndvi, dtype=np.float64)
    valid = np.isfinite(ndvi) & (ndvi >= -1) & (ndvi <= 1)
    return (1 - np.where(valid, ndvi, np.nan))**0.625


def correct_parent_means(raw_fine, coarse_temperature, eligible_parents):
    """Add one offset per full 3 by 3 group, keeping its within-parent contrasts."""
    coarse = _temperature(coarse_temperature)
    raw = _temperature(raw_fine)
    if raw.shape != (3*coarse.shape[0], 3*coarse.shape[1]):
        raise ValueError('Fine grid must contain three children per parent along each axis')
    means, _ = complete_mean(raw)
    offset = np.where(_mask(eligible_parents, coarse.shape), coarse - means, np.nan)
    return raw + _children(offset)


@dataclass(frozen=True)
class TsHARP:
    intercept: float
    slope: float

    def predict(self, coarse_temperature, fine_ndvi, eligible_parents):
        raw = self.intercept + self.slope * vegetation_term(fine_ndvi)
        return correct_parent_means(raw, coarse_temperature, eligible_parents)


def fit_tsharp(coarse_temperature, coarse_ndvi, train_mask):
    """Fit an intercept and slope using only selected coarse cells from one date."""
    coarse = _temperature(coarse_temperature)
    x = vegetation_term(coarse_ndvi)
    if x.shape != coarse.shape:
        raise ValueError('Coarse NDVI and temperature grids must match')
    train = _mask(train_mask, coarse.shape) & np.isfinite(x) & np.isfinite(coarse)
    if train.sum() < 2:
        raise ValueError('TsHARP needs at least two valid training parents')
    x, y = x[train], coarse[train]
    if np.ptp(x) == 0:
        return TsHARP(float(y.mean()), 0.0)
    centred = x - x.mean()
    slope = np.dot(centred, y - y.mean()) / np.dot(centred, centred)
    return TsHARP(float(y.mean() - slope*x.mean()), float(slope))

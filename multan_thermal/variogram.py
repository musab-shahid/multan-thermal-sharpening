"""All-pairs empirical semivariograms on a masked square lattice."""

import numpy as np
from scipy.signal import correlate

DIRECTIONS = ('all', 'E-W', 'NE-SW', 'N-S', 'NW-SE')


def empirical_variogram(residuals, cell_m, bin_m, bins):
    """Return (bin upper edges, pair counts, semivariances) for each direction.

    Array rows increase southward. Only one of each opposite pair of offsets is
    counted. Linear cross-correlations sum over actual overlaps, with no wrap.
    """
    z = np.asarray(residuals, dtype=np.float64)
    if z.ndim != 2 or not z.size or cell_m <= 0 or bin_m <= 0 or bins < 1:
        raise ValueError('Expected a nonempty grid and positive distances and bin count')
    mask = np.isfinite(z)
    if mask.sum() < 2:
        raise ValueError('At least two finite residuals are required')
    values = np.where(mask, z - z[mask].mean(), 0)
    weights = mask.astype(np.float64)
    pairs = np.rint(correlate(weights, weights, method='fft')).astype(np.int64)
    squares = correlate(values**2, weights, method='fft')
    products = correlate(values, values, method='fft')
    # Sum (a-b)^2 = sum a^2 + sum b^2 - 2 sum a*b for each displacement.
    half_squares = np.maximum((squares + squares[::-1, ::-1]) / 2 - products, 0)
    height, width = z.shape
    dr, dc = np.ogrid[1-height:height, 1-width:width]
    distance = np.hypot(dr, dc) * cell_m
    select = ((dr > 0) | ((dr == 0) & (dc > 0))) & (distance <= bin_m*bins) & (pairs > 0)
    groups = np.ceil(distance[select]/bin_m).astype(int) - 1
    sector = np.floor(((np.degrees(np.arctan2(-dr, dc)) + 22.5) % 180) / 45)[select]
    counts, sums = pairs[select], half_squares[select]
    upper = np.arange(1, bins+1) * bin_m
    result = {}
    for i, name in enumerate(DIRECTIONS):
        take = np.ones(len(counts), bool) if i == 0 else sector == i-1
        n = np.bincount(groups[take], weights=counts[take], minlength=bins).astype(np.int64)
        total = np.bincount(groups[take], weights=sums[take], minlength=bins)
        gamma = np.divide(total, n, out=np.full(bins, np.nan), where=n > 0)
        result[name] = (upper, n, gamma)
    return result


def sustained_crossing(curve, sill):
    """Upper edge of the first bin in a run of three at or above 95% of the sill."""
    upper, pairs, gamma = curve
    if not np.isfinite(sill) or sill <= 0:
        return None
    above = (pairs > 0) & (gamma >= .95*sill)
    hits = np.flatnonzero(above[:-2] & above[1:-1] & above[2:])
    return int(upper[hits[0]]) if hits.size else None

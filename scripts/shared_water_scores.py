"""Report pooled RMSE at the same WorldCover water locations on each requested date."""

import argparse
import csv
import sys

import numpy as np

from multan_thermal.evaluation_pair import ROOT, evaluation_pair
from multan_thermal.pilot_range import read_pilot_grid
from multan_thermal.score_evaluation import METHODS
from multan_thermal.worldcover import FRACTIONS, LABELS, classify


def check_archive(archive, date, grid, cell_size):
    expected = (date, grid['crs'], grid['west'], grid['north'], cell_size)
    actual = tuple(archive[key].item() for key in ('landsat_date', 'crs', 'west', 'north', 'cell_m'))
    if actual != expected:
        raise ValueError(f'Archive does not match the registered {cell_size} m grid for {date}')


def shared_water_scores(dates):
    if len(set(dates)) != len(dates) or len(dates) < 2:
        raise ValueError('Supply at least two distinct evaluation dates')
    grids = {date: evaluation_pair(date)[0] for date in dates}
    cover = read_pilot_grid(ROOT / 'pilot/rasters/worldcover_90m.tif', grids[dates[0]], 90,
                            band_names=FRACTIONS)
    shared = classify(cover) == LABELS.index('water')
    for date, grid in grids.items():
        with np.load(ROOT / 'evaluation' / date / 'support_masks.npz') as masks:
            check_archive(masks, date, grid, 270)
            shared &= masks['supported'].repeat(3, axis=0).repeat(3, axis=1)

    count = int(shared.sum())
    rows = []
    for date, grid in grids.items():
        directory = ROOT / 'evaluation' / date / 'rasters'
        reference = read_pilot_grid(directory / 'reference_90m_K.tif', grid, 90)[shared]
        with np.load(directory / 'held_out_predictions.npz') as predictions:
            check_archive(predictions, date, grid, 90)
            for method in METHODS:
                error = predictions[method][shared] - reference
                if not np.isfinite(error).all():
                    raise ValueError(f'Missing reference or {method} predictions on the shared area for {date}')
                rmse = float(np.sqrt(np.mean(error**2))) if count else None
                rows.append((date, method, count, rmse))
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dates', nargs='+', metavar='YYYY-MM-DD')
    rows = shared_water_scores(parser.parse_args().dates)
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(('landsat_date', 'method', 'shared_water_cells', 'pooled_rmse_K'))
    writer.writerows(rows)

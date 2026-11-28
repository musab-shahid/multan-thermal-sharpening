"""Map paired RMSE differences using the saved block table and scoring footprint."""

import argparse
import json

import numpy as np
from matplotlib.colors import TwoSlopeNorm

from .evaluation_pair import ROOT, evaluation_pair
from .pilot_range import plt
from .prepare_evaluation import coordinates
from .tune_evaluation import read_rows


def plot(date):
    grid, _ = evaluation_pair(date)
    directory = ROOT/'evaluation'/date
    audit = json.loads((directory/'audit.json').read_text())
    side = audit['geometry']['block_parents']
    with np.load(directory/'support_masks.npz') as data:
        supported = data['supported']
    rows = read_rows(directory/'scores/paired_blocks.csv')
    x, y = coordinates(grid, supported.shape)
    extent = [x.min()-.135, x.max()+.135, y.min()-.135, y.max()+.135]
    cols = ('bicubic_minus_forest_K','tsharp_minus_forest_K')
    limit = max(abs(float(row[key])) for key in cols for row in rows) or .01
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.9), sharey=True, constrained_layout=True)
    for ax, title, key in zip(axes, ('Bicubic minus forest', 'TsHARP minus forest'), cols):
        values = np.full(supported.shape, np.nan)
        for row in rows:
            r, c = int(row['block_row'])*side, int(row['block_col'])*side
            values[r:r+side, c:c+side] = float(row[key])
        image = ax.imshow(np.where(supported, values, np.nan), extent=extent, interpolation='nearest',
                          cmap='BrBG', norm=TwoSlopeNorm(0, -limit, limit))
        ax.plot(0, 0, '+', color='#333333', ms=7)
        ax.set(title=title, xlabel='East of study centre (km)')
    axes[0].set_ylabel('North of study centre (km)')
    fig.colorbar(image, ax=axes, location='bottom', shrink=.83, aspect=45,
                 label='Block RMSE difference (K) · positive values favour the forest')
    fig.suptitle(f'Multan · Held-out blocks on {date}')
    fig.savefig(directory/'scores/paired_differences.png', dpi=155)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--date', required=True)
    plot(parser.parse_args().date)

"""Render the pilot overview and matched 8.1 km windows from the saved GeoTIFFs."""

import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
from pyproj import Transformer
import tifffile

ROOT = Path(__file__).resolve().parents[1]
PILOT = ROOT / 'pilot'


def main():
    grid = json.loads((PILOT / 'grid.json').read_text())
    feature = json.loads((ROOT / 'inventory/study_area.geojson').read_text())
    centre = feature['properties']
    x, y = Transformer.from_crs(4326, grid['crs'], always_xy=True).transform(
        centre['center_longitude'], centre['center_latitude'])
    west, north = grid['west'], grid['north']
    # The zoom spans 30 coarse cells and has identical pixel edges in both panels.
    col = round((x - west) / 270) - 15
    row = round((north - y) / 270) - 15
    arrays = []
    for name in ('reference_90m_K.tif', 'coarse_270m_K.tif'):
        pixels = tifffile.imread(PILOT / 'rasters' / name)
        arrays.append(np.ma.masked_equal(pixels, -9999))
    fine, coarse = arrays
    low, high = np.percentile(fine.compressed(), [2, 98])
    cmap = plt.get_cmap('inferno').copy()
    cmap.set_bad('#d9dfe3')
    fig, axes = plt.subplots(1, 3, figsize=(12, 5.2))
    fig.subplots_adjust(left=.035, right=.965, top=.79, bottom=.22, wspace=.11)
    fig.suptitle('Surface temperature across Multan', x=.035, y=.97, ha='left',
                 fontsize=20, fontweight='bold', color='#192729')
    fig.text(.035, .87, 'Landsat 9 temperature with Landsat and Sentinel-2 quality masks  |  29 April 2024', color='#415458', fontsize=11)
    fine_window = fine[3*row:3*(row+30), 3*col:3*(col+30)]
    coarse_window = coarse[row:row+30, col:col+30]
    for ax, values, title in zip(axes, (fine, fine_window, coarse_window),
            ('Study area at 90 m', 'City centre at 90 m', 'Same window at 270 m')):
        image = ax.imshow(values, vmin=low, vmax=high, cmap=cmap, interpolation='nearest', origin='upper')
        ax.set_title(title, loc='left', fontsize=11, color='#192729', pad=8)
        ax.set_axis_off()
    axes[0].add_patch(Rectangle((3*col-.5, 3*row-.5), 90, 90, facecolor='none',
                                edgecolor='white', linewidth=1.4))
    cax = fig.add_axes([.09, .128, .28, .018])
    bar = fig.colorbar(image, cax=cax, orientation='horizontal', extend='both')
    bar.set_label('Land surface temperature (K)', fontsize=9)
    bar.ax.tick_params(labelsize=8)
    fig.text(.41, .132, 'White box shows the 8.1 km city window. Grey indicates missing coverage.', fontsize=9)
    fig.text(.41, .089, 'All panels use the 2nd to 98th percentiles of the 90 m reference.', fontsize=9)
    fig.savefig(PILOT / 'multan_pilot.png', dpi=150, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    main()

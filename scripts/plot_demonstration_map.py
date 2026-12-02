"""Plot the full model estimate and the same central area at two grid spacings."""

import json

import numpy as np
import tifffile
from matplotlib.patches import Rectangle

from multan_thermal.demonstration_map import FILENAME, OUT
from multan_thermal.evaluation_pair import ROOT
from multan_thermal.fetch_demo_optical import DATE
from multan_thermal.pilot import save_and_check
from multan_thermal.pilot_range import plt


def main():
    report = json.loads((OUT / "checks.json").read_text())
    west, north = np.array(report["upper_left_edge_m"]) / 1000
    height, width = report["shape_10m"]
    y, x = report["sample_top_left_parent"]
    overview = tifffile.imread(OUT / "rasters" / FILENAME)[::4, ::4]
    sample = tifffile.imread(OUT / "centre_sample_10m_K.tif")
    parent = tifffile.imread(ROOT / "evaluation" / DATE / "rasters/reference_90m_K.tif")[y:y+21, x:x+21]
    sample_grid = {"west": report["upper_left_edge_m"][0] + 90*x,
                   "north": report["upper_left_edge_m"][1] - 90*y,
                   "crs": report["crs"], "width_30m": 63, "height_30m": 63}
    save_and_check(OUT / "centre_observed_90m_K.tif", parent, sample_grid, 90, True)
    layers = [np.where(a != -9999, a - 273.15, np.nan) for a in (overview, parent, sample)]
    cmap = plt.get_cmap("inferno").copy()
    cmap.set_bad("#ecece6")
    fig, axes = plt.subplots(1, 3, figsize=(12.0, 4.1), width_ratios=[1.35, 1, 1], layout="constrained")
    lo, hi = np.array(report["exported_diagnostics"]["estimated_10m_p02_p98_K"]) - 273.15
    overview_extent = (west, west + width*.01, north - height*.01, north)
    whole = axes[0].imshow(layers[0], cmap=cmap, vmin=lo, vmax=hi, extent=overview_extent)
    axes[0].add_patch(Rectangle((west + x*.09, north - (y+21)*.09), 1.89, 1.89,
                                fill=False, edgecolor="#55e4e1", lw=1.6))
    axes[0].set(title="Estimated surface temperature", xlabel="UTM easting (km)", ylabel="UTM northing (km)")
    fig.colorbar(whole, ax=axes[0], location="bottom", shrink=.83, pad=.02,
                 label="Study area (°C)", extend="both")
    zoom_lo, zoom_hi = np.nanpercentile(layers[2], [2, 98])
    for ax, field, title in zip(axes[1:], layers[1:], ["Observed at 90 m", "Estimated at 10 m"]):
        zoom = ax.imshow(field, cmap=cmap, interpolation="nearest", vmin=zoom_lo, vmax=zoom_hi,
                         extent=[0, 1.89, 0, 1.89])
        ax.set(title=title, xlabel="East from inset edge (km)", xticks=[0, .9, 1.8], yticks=[0, .9, 1.8])
    axes[1].set_ylabel("North from inset edge (km)")
    axes[2].tick_params(labelleft=False)
    fig.colorbar(zoom, ax=axes[1:], location="bottom", shrink=.75, pad=.02,
                 label="Central 1.89 km window (°C)", extend="both")
    fig.suptitle("Multan land surface temperature  ·  10 May 2022")
    fig.savefig(OUT / "map.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()

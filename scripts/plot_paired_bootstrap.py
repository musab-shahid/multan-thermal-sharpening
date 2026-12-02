"""Plot the eight date means alongside the crossed date/block intervals."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    folder = Path(__file__).resolve().parents[1] / "evaluation/2022_comparison"
    result = json.loads((folder / "results.json").read_text())
    fig, ax = plt.subplots(figsize=(8.4, 3.8), layout="constrained")
    margin = result["bootstrap"]["practical_margin_K"]
    ax.axvspan(-margin, margin, color="#edf0f1", label="±0.1 K practical margin")
    ax.axvline(0, color="#68777b", linewidth=1)
    for y, name in [(1, "bicubic_minus_forest_K"), (0, "tsharp_minus_forest_K")]:
        row = result["comparisons"][name]
        lo, hi = row["percentile_95_K"]
        mean = row["mean_K"]
        by_date = [r[name] for r in result["daily"].values()]
        ax.scatter(by_date, [y - 0.18] * len(by_date), color="#7b888d", alpha=0.72, s=23,
                   label="Individual date means" if y == 1 else None)
        ax.errorbar(mean, y, xerr=[[mean - lo], [hi - mean]], color="#075a61",
                    fmt="o", markersize=7, linewidth=2.5, capsize=5,
                    label="Mean and 95% interval" if y == 1 else None)
    ax.set(yticks=[1, 0], yticklabels=["Bicubic minus forest", "TsHARP minus forest"],
           ylim=(-0.46, 1.32), xlim=(-0.40, 0.40),
           xlabel="Difference in mean block RMSE (K)    ·    Positive values favour the forest")
    ax.set_title("Sharpening from 270 m to 90 m across eight Multan dates", pad=16)
    ax.legend(loc="upper center", bbox_to_anchor=(0.43, -0.29), ncol=3, frameon=False,
              fontsize=9)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    fig.savefig(folder / "paired_intervals.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()

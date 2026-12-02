"""Show the change in forest advantage on matched 90 m cells, by date."""

import json
from datetime import date

from multan_thermal.pilot_range import ROOT, plt


def main():
    folder = ROOT / "evaluation/eight_date_transfer"
    result = json.loads((folder / "results.json").read_text())
    days = result["daily"]
    fig, ax = plt.subplots(figsize=(7.8, 4.6), layout="constrained")
    ax.axvline(0, color="#5e696e", linewidth=1)
    for y, row in enumerate(days.values()):
        scores = row["mean_block_rmse_K"]
        differences = [scores[arm]["B0"] - scores[arm]["M1"] for arm in ("270_to_90", "810_to_90")]
        ax.plot(differences, [y, y], color="#aeb9b9", lw=1.5, zorder=1)
        for x, color, marker, label in zip(differences, ["#995125", "#00696c"], ["s", "o"],
                                          ["270 m input (3×)", "810 m input (9×)"]):
            ax.scatter(x, y, c=color, marker=marker, s=57, label=label if y == 0 else None, zorder=2)
    ax.set(yticks=range(len(days)), yticklabels=[date.fromisoformat(d).strftime("%d %b") for d in days],
           xlabel="Bicubic minus forest RMSE (K)   ·   Positive values favour the forest",
           title="Does the forest improve on bicubic at the same 90 m locations?")
    ax.invert_yaxis()
    ax.margins(x=.08, y=.10)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.legend(loc="upper center", bbox_to_anchor=(.5, -.15), ncol=2, frameon=False)
    fig.savefig(folder / "rank_by_date.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()

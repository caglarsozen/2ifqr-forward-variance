"""Render the two paired-loss plots using the archived figure design."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import pandas as pd

ASSETS = ["PAVE", "KO", "BTC-USD", "PPLT", "GLD"]
COLOR = "#006F78"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "axes.titlesize": 11,
    "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
    "legend.fontsize": 9, "axes.spines.top": False, "axes.spines.right": False,
    "axes.spines.left": False, "axes.spines.bottom": True, "axes.edgecolor": "#A5ACB3",
    "axes.linewidth": .6, "savefig.facecolor": "white", "pdf.fonttype": 42,
})


def grid(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E1E5E8", linewidth=.6)


def save(fig, path):
    fig.savefig(path, dpi=600, bbox_inches="tight", pad_inches=.06)
    plt.close(fig)


def gains(output, dest):
    data = pd.read_csv(output / "paired_baseline.csv")
    primary = data[(data.BlockLength == 30) & (data.Comparator == "Unweighted")]
    fig, ax = plt.subplots(figsize=(6.9, 3.5))
    for i, row in enumerate(primary.set_index("Asset").loc[ASSETS].itertuples()):
        value = row.GainPct
        ax.errorbar(value, i, xerr=[[value - row.LowerPct], [row.UpperPct - value]],
                    fmt="o", ms=6.5, mfc=COLOR if row.HolmP < .05 else "white",
                    mec=COLOR, color=COLOR, elinewidth=1.3, capsize=3)
    ax.axvline(0, color="#555B61", ls="--", lw=.9)
    ax.set_yticks(range(5), ASSETS)
    ax.set_ylim(4.55, -.55)
    ax.set_xlabel("Mean pinball-loss gain (%)")
    grid(ax)
    handles = [Line2D([], [], marker="o", ls="", color=COLOR, label="Holm p < 0.05"),
               Line2D([], [], marker="o", ls="", color=COLOR, mfc="white", label="Holm p ≥ 0.05")]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, -.20), ncol=2, frameon=False)
    fig.subplots_adjust(left=.13, right=.99, bottom=.27, top=.98)
    save(fig, dest / "fig01_primary_gain.pdf")


def horizons(output, dest):
    data = pd.read_csv(output / "paired_horizon.csv")
    data = data[data.BlockLength == 30]
    fig, axes = plt.subplots(3, 2, figsize=(7.2, 6.6))
    fig.subplots_adjust(left=.11, right=.99, bottom=.10, top=.96, hspace=.48, wspace=.32)
    axes = axes.ravel()
    for ax, asset in zip(axes, ASSETS):
        ax.set_title(asset, weight="bold", pad=7)
        grid(ax)
        d = data[data.Asset == asset].sort_values("Horizon")
        ax.fill_between(d.Horizon, d.Lower95*1e4, d.Upper95*1e4, color=COLOR, alpha=.16, lw=0)
        ax.plot(d.Horizon, d.MeanGain*1e4, color=COLOR, lw=1.6)
        ax.axhline(0, color="#6E7378", lw=.8, ls="--")
        ax.set_xlim(1, 30)
        ax.set_xticks([1, 10, 20, 30])
        ax.tick_params(axis="y", labelsize=8.5)
    axes[5].axis("off")
    handles = [Line2D([], [], color=COLOR, label="Unweighted − selected"),
               Patch(color=COLOR, alpha=.16, label="Pointwise 95% interval")]
    axes[5].legend(handles=handles, loc="center", frameon=False)
    fig.supxlabel("Forecast horizon", y=.025, fontsize=11)
    fig.supylabel("Mean pinball-loss difference (×10⁴)", x=.012, fontsize=11)
    save(fig, dest / "fig02_horizon_gains.pdf")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "output")
    parser.add_argument("--dest", type=Path, default=Path(__file__).resolve().parent / "output")
    args = parser.parse_args()
    args.dest.mkdir(parents=True, exist_ok=True)
    gains(args.output, args.dest)
    horizons(args.output, args.dest)

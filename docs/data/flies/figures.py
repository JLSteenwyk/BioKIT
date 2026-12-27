"""Render the two fly figures from pairs.tsv with BioKIT's plotting dependency."""
import csv
from itertools import combinations
from pathlib import Path

import matplotlib as mpl
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
import numpy as np


INK = "#172e42"
TEAL = "#166d75"
HIGHLIGHT = "#ad4417"
GRAY = "#506373"
PAPER = "#ffffff"
PALETTE = ["#fff3d5", "#afd9c9", "#589fa3", "#23617b", "#172343"]


def save(fig, out, name):
    for fmt in ("svg", "pdf"):
        metadata = {"Date": None} if fmt == "svg" else {"CreationDate": None}
        fig.savefig(out / f"{name}.{fmt}", metadata=metadata, dpi=600, facecolor=PAPER)


def heatmap(values, out):
    species = sorted({s for pair in values for s in pair})
    if set(values) != set(combinations(species, 2)):
        raise ValueError("Expected exactly one observation for each species pair")
    n = len(species)
    matrix = np.full((n, n), np.nan)
    for (a, b), (pooled, _) in values.items():
        i, j = species.index(a), species.index(b)
        matrix[i, j] = matrix[j, i] = pooled
    fig = Figure(figsize=(7.2, 6.35))
    ax = fig.add_axes([0.378, 0.20, 0.590, 0.67])
    cmap = LinearSegmentedColormap.from_list("lagoon", PALETTE)
    mesh = ax.pcolormesh(matrix, cmap=cmap, vmin=0, vmax=0.24,
                         edgecolors=PAPER, linewidth=0.85)
    ax.invert_yaxis()
    ax.xaxis.tick_top()
    ax.set_xticks(np.arange(n) + .5, range(1, n + 1))
    ax.set_yticks(np.arange(n) + .5, range(1, n + 1))
    ax.tick_params(length=0, labelsize=12.5, colors=GRAY, pad=7)
    for i, label in enumerate(species):
        ax.text(-1.26, i + .5, "D. " + label, fontstyle="italic", fontsize=13.25,
                ha="right", va="center")
    ax.text(-.096, 1.062, "Species", transform=ax.transAxes, ha="right", color=GRAY,
            va="center", fontsize=13, weight="bold")
    for spine in ax.spines.values():
        spine.set_visible(False)
    bar = fig.colorbar(mesh, cax=fig.add_axes([0.378, 0.12, 0.590, 0.027]),
                       orientation="horizontal", ticks=np.arange(0, .241, .06))
    # Matplotlib rasterizes long color scales even in vector files by default.
    bar.solids.set_rasterized(False)
    bar.solids.set_edgecolor("face")
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=0, pad=5, labelsize=12.5)
    bar.set_label("Pooled codon usage distance", labelpad=6, fontsize=13)
    save(fig, out, "pooled")


def scatter(values, out):
    fig = Figure(figsize=(6.8, 6.15))
    ax = fig.add_axes([.15, .13, .78, .862])
    ax.set_aspect("equal")
    ax.set(xlim=(0, .34), ylim=(0, .34))
    ticks = np.arange(0, .31, .1)
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xlabel("Pooled distance", labelpad=8)
    ax.set_ylabel("Median distance across orthogroups", labelpad=8)
    ax.tick_params(labelsize=12.5, length=0, pad=6)
    ax.grid(color="#dfe5e8", linewidth=.65)
    ax.set_axisbelow(True)
    for pos, spine in ax.spines.items():
        spine.set_visible(pos in ("left", "bottom"))
        spine.set_color(GRAY)
    ax.plot([0, .34], [0, .34], "--", linewidth=1.1, color=GRAY)
    ax.text(.238, .222, "Equal distances", color=GRAY, rotation=45,
            fontsize=12, ha="center", va="center")

    for mark, color, chosen, label in [
        ("o", TEAL, False, "Other species pairs"),
        ("^", HIGHLIGHT, True, r"Pairs with $\it{D.\ willistoni}$"),
    ]:
        pairs = [xy for pair, xy in values.items() if ("willistoni" in pair) == chosen]
        x, y = zip(*pairs)
        ax.scatter(x, y, marker=mark, edgecolors=PAPER, facecolor=color,
                   s=59 if chosen else 43, alpha=.85, linewidth=.65, label=label, zorder=3)

    # Anchor the worked example to its actual coordinates.
    xy = values["melanogaster", "simulans"]
    ax.annotate("D. melanogaster\n  + D. simulans", xy=xy, xytext=(.042, .168),
                fontsize=12.6, fontstyle="italic", va="center",
                bbox=dict(facecolor=PAPER, edgecolor="none", pad=1.2),
                arrowprops=dict(arrowstyle="-", shrinkB=5, color=GRAY, linewidth=.9))
    ax.legend(frameon=False, loc="lower right", fontsize=12.6, borderaxespad=.65,
              labelspacing=.8, handletextpad=.35)
    save(fig, out, "paired")


def plot(table, out):
    with table.open(encoding="utf-8", newline="") as file:
        values = {}
        for row in csv.DictReader(file, delimiter="\t"):
            if row["min_family"] == "4":
                key = row["sample_a"], row["sample_b"]
                if key in values:
                    raise ValueError(f"Duplicate pair {key}")
                values[key] = float(row["pooled"]), float(row["group_median"])
    with mpl.rc_context({"font.family": "DejaVu Sans", "font.size": 14, "text.color": INK,
                         "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                         "svg.hashsalt": "fly-codons", "pdf.fonttype": 42}):
        heatmap(values, out)
        scatter(values, out)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path, nargs="?", default=Path("results/pairs.tsv"))
    parser.add_argument("output", type=Path, nargs="?", default=Path("results"))
    args = parser.parse_args()
    plot(args.table, args.output)

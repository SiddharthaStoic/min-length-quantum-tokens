"""Shared poster style. Figures are drawn at their printed size: 26 cm wide (one column of a
three-column A0 poster), so a font size here is the printed size. 24 pt (capital letters about
6 mm tall) is the smallest text, a common minimum for reading a poster from 1.5 m; axis labels
28 pt, titles 30 pt.

Colours: Okabe-Ito, a palette designed to be distinguishable with the common colour-vision
deficiencies. Colour is never the only cue: every series also has its own marker shape and line
style, and is labelled directly on the plot.
"""
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = ROOT / "figures"

CM = 1 / 2.54
WIDTH = 26 * CM

BLUE, ORANGE, VERMILION, GREEN, SKY, PURPLE, GREY = (
    "#0072B2", "#E69F00", "#D55E00", "#009E73", "#56B4E9", "#CC79A7", "#555555")
# one look per series, used in every figure
COSET = dict(color=BLUE, marker="o", ls="-")
BB84 = dict(color=VERMILION, marker="s", ls="--")
MTG = dict(color=GREY, marker="^", ls=":")

SMALL, MED, BIG = 24, 28, 30


def setup():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": SMALL, "axes.labelsize": MED, "axes.titlesize": BIG,
        "xtick.labelsize": SMALL, "ytick.labelsize": SMALL, "legend.fontsize": SMALL,
        "axes.linewidth": 2, "xtick.major.width": 2, "ytick.major.width": 2, "xtick.major.size": 8,
        "ytick.major.size": 8, "xtick.minor.size": 4, "ytick.minor.size": 4, "lines.linewidth": 4,
        "lines.markersize": 14, "axes.spines.top": False, "axes.spines.right": False,
        "svg.fonttype": "path", "savefig.dpi": 300,
    })


def read(name):
    with open(RESULTS / name, newline="") as f:
        return list(csv.DictReader(f))


def save(fig, stem):
    for ext in ("png", "svg"):
        fig.savefig(OUT / f"{stem}.{ext}")
    plt.close(fig)
    print(f"  wrote figures/{stem}.png and .svg")

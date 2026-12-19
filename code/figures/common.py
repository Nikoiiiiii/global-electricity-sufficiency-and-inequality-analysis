"""Shared layout, paths and export settings. All paths are relative to this file."""
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
INPUT = HERE / "inputs"
OUT = Path(os.environ.get("FIG_OUT", ROOT / "results" / "figures"))
DPI = int(os.environ.get("FIG_DPI", "350"))
FORMATS = os.environ.get("FIG_FORMATS", "png,svg").split(",")
REGIONS = [
    "Sub-Saharan Africa", "Northern Africa and Western Asia", "South Asia",
    "Eastern and South-eastern Asia", "Europe", "Latin America and the Caribbean",
    "Northern America and Oceania",
]
SHORT = ["Sub-Saharan Africa", "N. Africa & W. Asia", "South Asia",
         "E. & SE Asia", "Europe", "Latin America & Caribbean", "N. America & Oceania"]
COLOURS = ["#53a8e1", "#ffa74f", "#ed5f5f", "#9a72c7", "#afd3e7", "#fca3a3", "#fdcd8c"]
plt.rcParams.update({"svg.fonttype": "none", "pdf.fonttype": 42, "font.size": 11,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#85929e", "axes.axisbelow": True,
                     "axes.titlepad": 12, "axes.titleweight": "bold"})


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in FORMATS:
        dest = OUT / f"{name}.{ext.strip()}"
        fig.savefig(dest, dpi=DPI, bbox_inches="tight", facecolor="white", pad_inches=.17)
        print(dest)
    plt.close(fig)


def stars(p):
    return "***" if p < .001 else "**" if p < .01 else "*" if p < .05 else "†" if p < .1 else ""

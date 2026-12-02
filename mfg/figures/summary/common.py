"""Shared inputs and helpers for the summary figures (figures/summary_figures.sh): where each result table lives and
a save that takes a directory and name. Colours and axes come from mfg.common.plotting, as in every other figure."""

from pathlib import Path

import pandas as pd

from mfg.common.paths import SAMPLE_METADATA, results_dir
from mfg.common.plotting import (  # noqa: F401
    FUNGAL_WEAK_EDGE,
    FUNGAL_WEAK_FILL,
    FUNGAL_WEAK_HATCH,
    GRID_COLOR,
    GROUP_COLORS,
    INK_MUTED,
    INK_PRIMARY,
    INK_SECONDARY,
    header,
    tidy,
)
from mfg.common.plotting import save as save_figure
from mfg.common.regions import basin

## === START: Colours === ##
SUPPORTED_COLOR = GROUP_COLORS["Fungi"]
WEAK_COLOR = FUNGAL_WEAK_FILL
WEAK_HATCH = FUNGAL_WEAK_HATCH
WEAK_EDGE = FUNGAL_WEAK_EDGE
## === END: Colours === ##


## === START: Inputs === ##
class Inputs:
    """Result tables the figures read, from 06's results folder and the sample metadata."""

    def __init__(self):
        review = results_dir("review")
        self.coordinates = SAMPLE_METADATA
        self.review_summary = review / "review_summary.tsv"
        self.evidence = review / "fungal_call_evidence_all.tsv"
        self.fungal_leaves = review / "itol" / "fungal_tree" / "leaf_data.tsv"
        self.lineage_legend = review / "itol" / "fungal_tree" / "lineage_legend.tsv"


def run_basins(coordinates: Path) -> pd.DataFrame:
    """run_accession, lat, lon and ocean basin for every run with coordinates."""
    runs = pd.read_csv(coordinates, usecols=["run_accession", "lat", "lon"]).dropna(subset=["lat", "lon"])
    runs["basin"] = [basin(la, lo) for la, lo in zip(runs.lat, runs.lon)]
    return runs
## === END: Inputs === ##


## === START: Figure helpers === ##
def save(fig, out_dir: Path, name: str) -> None:
    """out_dir/name.svg and .pdf."""
    save_figure(fig, out_dir / name)
## === END: Figure helpers === ##

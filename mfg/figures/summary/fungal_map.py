"""Fungal calls per sampling site, all calls above and supported (06) calls below, on the site map's (projection,
basemap, log dot sizing) so it reads against the runs map."""

import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgba_array
from matplotlib.lines import Line2D

from mfg.figures import map_style as style
from mfg.figures.summary.common import INK_MUTED, INK_SECONDARY, Inputs, header, run_basins, save

## === START: Rate classes === ##
# Calls per 1,000 predicted proteins: site medians sit near 1 (all calls), the top 1% above 90.
RATE_EDGES = (1, 5, 20, 100)
RATE_LABELS = ("< 1", "1–5", "5–20", "20–100", "≥ 100")
RATE_COLORS = style.EUKARYOTE_CLASSES
SIZE_EXAMPLES = (1, 10, 100, 1000)
PANELS = (("fungal", "All fungal calls"), ("supported", "Supported fungal calls (no caution)"))
## === END: Rate classes === ##


## === START: Sites === ##
def site_table(inputs: Inputs) -> pd.DataFrame:
    """One row per reported coordinate: runs, runs with predicted proteins, proteins, fungal and supported calls."""
    runs = run_basins(inputs.coordinates)
    summary = pd.read_csv(inputs.review_summary, sep="\t",
                          usecols=["assembly_id", "proteins", "Fungi", "fungal_no_caution"])
    merged = runs.merge(summary, left_on="run_accession", right_on="assembly_id", how="left")
    sites = (merged.groupby(["lat", "lon"])
             .agg(basin=("basin", "first"), n_runs=("run_accession", "size"),
                  runs_with_proteins=("proteins", lambda s: int((s > 0).sum())),
                  proteins=("proteins", "sum"), fungal=("Fungi", "sum"), supported=("fungal_no_caution", "sum"))
             .reset_index())
    for column in ("proteins", "fungal", "supported"):
        sites[column] = sites[column].astype(int)
        if column != "proteins":
            rate = 1000 * sites[column] / sites.proteins.clip(lower=1)
            sites[f"{column}_per_1000"] = np.where(sites.proteins > 0, rate, np.nan)
    return sites
## === END: Sites === ##


## === START: Map panels === ##
def draw_panel(ax, sites: pd.DataFrame, column: str):
    """Hollow rings for sites without calls, then called sites sized by calls and coloured by calls per 1,000 proteins."""
    style.add_basemap(ax)
    empty = sites[sites[column] == 0]
    ax.scatter(empty.lon, empty.lat, s=9, facecolor="none", edgecolor=INK_MUTED, linewidth=0.6,
               transform=style.DATA_CRS, zorder=2)
    called = sites[sites[column] > 0].sort_values(column, ascending=False)
    classes = np.digitize(called[f"{column}_per_1000"].to_numpy(), RATE_EDGES)
    fills = to_rgba_array([RATE_COLORS[c] for c in classes])
    ax.scatter(called.lon, called.lat, s=style.marker_area(called[column]), c=fills,
               edgecolors=style.edge_colors(fills), linewidths=style.DOT_EDGE_WIDTH,
               transform=style.DATA_CRS, zorder=3)
    return len(called), len(empty)


def legends(fig, n_without_proteins: int):
    """Rate classes, dot sizes and the no-protein ring, under both panels."""
    rate_handles = [Line2D([], [], linestyle="none", marker="o", markersize=8, markerfacecolor=c,
                           markeredgecolor=e, markeredgewidth=style.DOT_EDGE_WIDTH)
                    for c, e in zip(RATE_COLORS, style.edge_colors(to_rgba_array(RATE_COLORS)))]
    rate_handles.append(Line2D([], [], linestyle="none", marker="o", markersize=4, markerfacecolor="none",
                               markeredgecolor=INK_MUTED, markeredgewidth=0.6))
    fig.legend(rate_handles, list(RATE_LABELS) + [f"no calls (incl. {n_without_proteins} sites without proteins)"],
               title="Calls per 1,000 predicted proteins at the site", loc="lower left", bbox_to_anchor=(0.03, 0.045),
               ncol=6, frameon=False, fontsize=8, title_fontsize=8.5, labelcolor=INK_SECONDARY,
               handletextpad=0.3, columnspacing=1.2, alignment="left")
    size_handles = [Line2D([], [], linestyle="none", marker="o", markersize=math.sqrt(style.marker_area(n)),
                           markerfacecolor=style.LAND_COLOR, markeredgecolor=style.LEGEND_EDGE_COLOR,
                           markeredgewidth=style.DOT_EDGE_WIDTH) for n in SIZE_EXAMPLES]
    fig.legend(size_handles, [f"{n:,}" for n in SIZE_EXAMPLES], title="Fungal calls per site", loc="lower left",
               bbox_to_anchor=(0.03, 0.0), ncol=len(SIZE_EXAMPLES), frameon=False, fontsize=8, title_fontsize=8.5,
               labelcolor=INK_SECONDARY, handletextpad=0.3, columnspacing=1.2, alignment="left")
## === END: Map panels === ##


## === START: Figure === ##
def plot(inputs: Inputs, out_dir: Path):
    """Two stacked maps: all fungal calls and supported calls per 1,000 proteins per site."""
    sites = site_table(inputs)
    sites.to_csv(out_dir / "fungal_calls_by_site.tsv", sep="\t", index=False)
    fig = plt.figure(figsize=(12, 12.6), facecolor="white")
    header(fig, f"Fungal calls at {len(sites):,} sampling sites",
           "Dots sized by the site's fungal calls, "
           "coloured by calls per 1,000 predicted proteins, which allows for sampling effort.", top=0.955)
    for i, (column, title) in enumerate(PANELS):
        bottom = 0.535 - i * 0.425
        ax = fig.add_axes([0.02, bottom, 0.96, 0.37], projection=style.PROJECTION)
        n_called, _ = draw_panel(ax, sites, column)
        fig.text(0.04, bottom + 0.38, f"{'AB'[i]}   {title}: {sites[column].sum():,} calls at {n_called:,} sites",
                 fontsize=11, fontweight="bold", color=style.INK_PRIMARY)
    legends(fig, int((sites.runs_with_proteins == 0).sum()))
    save(fig, out_dir, "fungal_calls_map")
    print(f"Sites: {len(sites):,}; with fungal calls {(sites.fungal > 0).sum():,}; "
          f"with supported calls {(sites.supported > 0).sum():,}; without proteins {(sites.runs_with_proteins == 0).sum():,}")
## === END: Figure === ##

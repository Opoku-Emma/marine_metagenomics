"""Look of the world maps: projection, colour ramps, region colours, marker sizing and legends.
General colour tokens and saving come from mfg.common.plotting."""

import math

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import numpy as np
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D

from mfg.common.plotting import (  # noqa: F401
    BASIN_COLORS,
    FIGURE_FORMATS,
    GRID_COLOR,
    INK_MUTED,
    INK_PRIMARY,
    INK_SECONDARY,
    LAND_COLOR,
    OUTLINE_COLOR,
    SINGLE_SERIES_COLOR,
)

## === START: Colours === ##

# One hue per domain; continuous ramps span OKLCH L 0.90 -> 0.34.
EUKARYOTE_RAMP = ["#f3d9d0", "#f8ad92", "#f67b4d", "#da5821", "#b43f01", "#892e01", "#611f01"]
PROKARYOTE_RAMP = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
# Five classes 0.115 apart in OKLCH L, lightest >= 2:1 on white.
EUKARYOTE_CLASSES = ["#fe9975", "#e96632", "#be4403", "#8a2f02", "#5a1b00"]

# One hue per region (mfg.common.regions); pairs that touch on the map pass the CVD checks (D43).
REGION_COLORS = {
    "North Atlantic": "#2a78d6", "South Atlantic": "#d95926", "North Pacific": "#eda100",
    "South Pacific": "#199e70", "Indian Ocean": "#e87ba4", "Southern Ocean": "#6250d6",
    "Arctic Ocean": "#008300", "Mediterranean & Black Sea": "#e66767",
}

# Every dot gets a thin ring in a darker shade of its own colour (light dots vanish on the land colour).
DOT_EDGE_DARKEN = 0.65
DOT_EDGE_WIDTH = 0.35
LEGEND_EDGE_COLOR = INK_SECONDARY
## === END: Colours === ##

## === START: Projection === ##
PROJECTION = ccrs.Robinson()
DATA_CRS = ccrs.PlateCarree()
## === END: Projection === ##


## === START: Helpers === ##
def edge_colors(rgba):
    """Tone-on-tone rings: each dot's fill, darkened, fully opaque."""
    edges = np.array(rgba, dtype=float, copy=True)
    edges[:, :3] *= DOT_EDGE_DARKEN
    edges[:, 3] = 1.0
    return edges


def marker_area(n_runs):
    """Scatter area for a site, log-scaled so single-run sites stay visible."""
    return 10 * (1 + np.log2(n_runs))


def add_basemap(ax):
    """Global Robinson map with 50m land and a dashed graticule."""
    ax.set_global()
    ax.add_feature(cfeature.LAND.with_scale("50m"), facecolor=LAND_COLOR, edgecolor="none", zorder=0)
    ax.spines["geo"].set_edgecolor(OUTLINE_COLOR)
    ax.spines["geo"].set_linewidth(0.8)
    ax.gridlines(xlocs=range(-180, 181, 30), ylocs=range(-60, 61, 30),
                 color=GRID_COLOR, linewidth=0.5, linestyle=(0, (2, 2)), zorder=1)


def size_legend(fig, anchor=(0.03, 0.02)):
    """Runs-per-site legend in neutral grey, since dot colour carries the data."""
    size_examples = [1, 10, 100, 1000]
    handles = [Line2D([], [], linestyle="none", marker="o",
                      markersize=math.sqrt(marker_area(n)), markerfacecolor=LAND_COLOR,
                      markeredgecolor=LEGEND_EDGE_COLOR, markeredgewidth=DOT_EDGE_WIDTH)
               for n in size_examples]
    fig.legend(handles, [f"{n:,}" for n in size_examples], title="Runs per site",
               loc="lower left", bbox_to_anchor=anchor, ncol=len(size_examples),
               frameon=False, fontsize=8, title_fontsize=8.5, labelcolor=INK_SECONDARY,
               handletextpad=0.3, columnspacing=1.2, alignment="left")


def group_handles(colors, counts=None):
    """Legend entries per region or basin, in the colour table's order, optionally labelled with a run count."""
    handles, labels = [], []
    for name, color in colors.items():
        if counts is not None and not counts.get(name):
            continue
        handles.append(Line2D([], [], linestyle="none", marker="o", markersize=7, markerfacecolor=color,
                              markeredgecolor=edge_colors([to_rgba(color)])[0], markeredgewidth=DOT_EDGE_WIDTH))
        labels.append(name if counts is None else f"{name} ({counts[name]:,})")
    return handles, labels


def no_call_handle():
    """Legend entry matching how sites without a classified assembly are drawn."""
    return Line2D([], [], linestyle="none", marker="o", markersize=7,
                  markerfacecolor="none", markeredgecolor=INK_MUTED, markeredgewidth=0.8)
## === END: Helpers === ##

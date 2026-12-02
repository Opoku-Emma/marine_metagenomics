"""Sampling-site world map coloured by ocean basin (results/site_map/site_map.svg/.pdf, D36, D43), an interactive
HTML map and each run's region and basin (run_basins.csv, D50), from data/sample_metadata.csv.

Usage: python -m mfg.figures.site_map (figures/site_map.sh)
"""

import argparse
import math

import folium
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import patheffects
from matplotlib.colors import to_rgba

from mfg.common.paths import RESULTS, RUN_BASINS, SAMPLE_METADATA
from mfg.common.plotting import save
from mfg.common.regions import assign_region, basin
from mfg.figures import map_style as style

## === START: Paths === ##
FIGURE_PREFIX = RESULTS / "site_map" / "site_map"
HTML_MAP = RESULTS / "site_map" / "site_map.html"
## === END: Paths === ##

## === START: Colouring === ##
# "basin" (six merged basins, user choice 2026-10-15) or "region" (the eight regions; kept as the fallback, D43).
COLOR_BY = "basin"
GROUP_COLORS = {"basin": style.BASIN_COLORS, "region": style.REGION_COLORS}[COLOR_BY]
## === END: Colouring === ##

## === START: Labels and tiles === ##
# Region label positions: open water furthest from any site (Mediterranean label sits over North Africa).
REGION_LABEL_POSITIONS = {
    "Arctic Ocean": (45, 72),
    "North Pacific": (-165, 34),
    "South Pacific": (-129, -20),
    "North Atlantic": (-26, 58),
    "South Atlantic": (-20, -44),
    "Indian Ocean": (84, -42),
    "Southern Ocean": (-141, -64),
    "Mediterranean & Black Sea": (15, 26),
}

# Esri light-gray tiles: OpenStreetMap blocks local-file pages and CARTO needs a key.
TILE_URL = "https://server.arcgisonline.com/ArcGIS/rest/services/Canvas/World_Light_Gray_Base/MapServer/tile/{z}/{y}/{x}"
TILE_ATTR = "Tiles &copy; Esri"
## === END: Labels and tiles === ##


## === START: Sites === ##
def summarise_sites(df: pd.DataFrame) -> pd.DataFrame:
    """Collapse runs to one row per unique site, with a run count, region and basin."""
    sites = (
        df.groupby(["lat", "lon"])
        .agg(
            n_runs=("run_accession", "size"),
            runs=("run_accession", lambda s: ", ".join(s.head(10)) + (" ..." if len(s) > 10 else "")),
            label=("country", "first"),
        )
        .reset_index()
    )
    sites["region"] = [assign_region(la, lo) for la, lo in zip(sites.lat, sites.lon)]
    sites["basin"] = [basin(la, lo) for la, lo in zip(sites.lat, sites.lon)]
    return sites


def draw_latitude_strip(ax, map_ax, located: pd.DataFrame):
    """Runs per 10-degree latitude band, stacked by basin or region and aligned to the map's own latitudes."""
    edges = np.arange(-90, 91, 10)
    y_edges = np.array([style.PROJECTION.transform_point(0, lat, style.DATA_CRS)[1] for lat in edges])
    heights = np.diff(y_edges)
    left = np.zeros(len(edges) - 1)
    for name, color in GROUP_COLORS.items():
        counts, _ = np.histogram(located.loc[located[COLOR_BY] == name, "lat"], bins=edges)
        ax.barh(y_edges[:-1] + heights / 2, counts, left=left, height=heights * 0.8, color=color, linewidth=0)
        left += counts
    ax.set_ylim(map_ax.get_ylim())

    tick_lats = [-60, -30, 0, 30, 60]
    ax.set_yticks([style.PROJECTION.transform_point(0, lat, style.DATA_CRS)[1] for lat in tick_lats])
    ax.set_yticklabels([f"{abs(lat)}°{'N' if lat > 0 else 'S' if lat < 0 else ''}" for lat in tick_lats])
    ax.yaxis.tick_right()
    ax.tick_params(axis="y", length=0, labelsize=8, labelcolor=style.INK_MUTED)
    ax.tick_params(axis="x", length=2, labelsize=7, labelcolor=style.INK_MUTED, color=style.GRID_COLOR)
    ax.xaxis.set_major_locator(plt.MaxNLocator(2))
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(style.GRID_COLOR)
    ax.set_xlabel("runs per 10° band", fontsize=7.5, color=style.INK_MUTED)
## === END: Sites === ##


## === START: Static map === ##
def make_static_map(sites: pd.DataFrame, located: pd.DataFrame):
    """Single-globe Robinson map, sites sized by run count and coloured by basin or region."""
    fig = plt.figure(figsize=(12, 6.9), facecolor="white")
    grid = fig.add_gridspec(1, 2, width_ratios=[1, 0.07], wspace=0.02,
                            left=0.02, right=0.95, top=0.97, bottom=0.16)
    ax = fig.add_subplot(grid[0], projection=style.PROJECTION)
    style.add_basemap(ax)

    ordered = sites.sort_values("n_runs", ascending=False)
    fills = np.array([to_rgba(GROUP_COLORS[g], alpha=0.75) for g in ordered[COLOR_BY]])
    ax.scatter(ordered.lon, ordered.lat, s=style.marker_area(ordered.n_runs), c=fills,
               edgecolors=style.edge_colors(fills), linewidths=style.DOT_EDGE_WIDTH,
               transform=style.DATA_CRS, zorder=3)

    totals = sites.groupby("region").agg(runs=("n_runs", "sum"), n_sites=("n_runs", "size"))
    halo = [patheffects.withStroke(linewidth=2.5, foreground="white")]
    for region, (lon, lat) in REGION_LABEL_POSITIONS.items():
        if region not in totals.index:
            continue
        runs, n_sites = totals.loc[region, ["runs", "n_sites"]]
        ax.text(lon, lat, region, transform=style.DATA_CRS, ha="center", va="bottom",
                fontsize=9, fontweight="bold", color=style.INK_PRIMARY, zorder=4, path_effects=halo)
        ax.text(lon, lat, f"{runs:,} runs · {n_sites:,} sites", transform=style.DATA_CRS,
                ha="center", va="top", fontsize=8, color=style.INK_SECONDARY, zorder=4, path_effects=halo)

    # No title: the caption carries it (user request, 2026-10-23).
    draw_latitude_strip(fig.add_subplot(grid[1]), ax, located)

    handles, labels = style.group_handles(GROUP_COLORS, located[COLOR_BY].value_counts().to_dict())
    fig.legend(handles, labels, title=f"Ocean {COLOR_BY} (runs)", loc="lower left", bbox_to_anchor=(0.03, 0.06),
               ncol=min(len(handles), 6), frameon=False, fontsize=8, title_fontsize=8.5,
               labelcolor=style.INK_SECONDARY, handletextpad=0.3, columnspacing=1.2, alignment="left")
    style.size_legend(fig, anchor=(0.03, 0.0))

    save(fig, FIGURE_PREFIX)
    return totals
## === END: Static map === ##


## === START: Interactive map === ##
def make_interactive_map(sites: pd.DataFrame) -> folium.Map:
    """Build a folium map with one marker per unique site, coloured like the static map."""
    # One world only: no repeated tile copies, no panning past the date line.
    fmap = folium.Map(
        location=[sites["lat"].mean(), sites["lon"].mean()],
        zoom_start=2,
        tiles=None,  # added below so we can set no_wrap
        min_lat=-90,
        max_lat=90,
        min_lon=-180,
        max_lon=180,
        max_bounds=True,
    )
    folium.TileLayer(tiles=TILE_URL, attr=TILE_ATTR, no_wrap=True, max_zoom=16).add_to(fmap)
    for s in sites.itertuples():
        label = s.label if pd.notna(s.label) else "(no label)"
        folium.CircleMarker(
            location=[s.lat, s.lon],
            radius=4 + 2 * math.log2(s.n_runs),  # bigger dot = more runs at this site
            tooltip=f"{label}: {s.n_runs} runs",
            popup=folium.Popup(f"{label}<br>{s.region}<br>{s.n_runs} runs<br>{s.runs}", max_width=300),
            color=GROUP_COLORS[getattr(s, COLOR_BY)],
            fill=True,
            fill_color=GROUP_COLORS[getattr(s, COLOR_BY)],
            fill_opacity=0.6,
            weight=1,
        ).add_to(fmap)
    fmap.fit_bounds(sites[["lat", "lon"]].values.tolist())
    return fmap
## === END: Interactive map === ##


## === START: Entry point === ##
def main() -> None:
    """Static and interactive site maps, plus run totals per region."""
    argparse.ArgumentParser(description=__doc__.splitlines()[0]).parse_args()
    df = pd.read_csv(SAMPLE_METADATA)
    located = df.dropna(subset=["lat", "lon"]).copy()
    print(f"{len(located)}/{len(df)} runs have coordinates in {SAMPLE_METADATA}")
    if located.empty:
        print("No coordinates found, so no map was made.")
        return
    located["region"] = [assign_region(la, lo) for la, lo in zip(located.lat, located.lon)]
    located["basin"] = [basin(la, lo) for la, lo in zip(located.lat, located.lon)]
    # Every run, so a run without coordinates (empty basin) stays apart from a run missing from the table.
    groups = df[["run_accession", "lat", "lon"]].merge(located[["run_accession", "region", "basin"]],
                                                       on="run_accession", how="left", validate="one_to_one")
    RUN_BASINS.parent.mkdir(parents=True, exist_ok=True)
    groups.to_csv(RUN_BASINS, index=False)
    print(f"Region and basin of {groups['basin'].notna().sum():,} of {len(groups):,} runs -> {RUN_BASINS}")

    sites = summarise_sites(located)
    totals = make_static_map(sites, located)
    print(f"Static map saved -> {FIGURE_PREFIX}.svg / .pdf")
    print(totals.sort_values("runs", ascending=False).to_string())

    make_interactive_map(sites).save(HTML_MAP)
    print(f"Interactive map saved -> {HTML_MAP}")


if __name__ == "__main__":
    main()
## === END: Entry point === ##

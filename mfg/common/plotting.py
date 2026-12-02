"""One figure style for every plot: matplotlib settings, colour tokens, axis tidying and SVG + PDF saving.
v1 kept three palettes (maps, trees, overview); group and basin colours now live only here."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

## === START: Matplotlib settings === ##
# TrueType fonts keep PDF labels copyable; SVG text stays text.
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
matplotlib.rcParams["svg.fonttype"] = "none"
# Generic fallback: an SVG viewer without DejaVu Sans otherwise substitutes a serif font.
matplotlib.rcParams["font.family"] = ["DejaVu Sans", "sans-serif"]
matplotlib.rcParams["hatch.linewidth"] = 0.6
# Vector only: PNG pixelates (user preference).
FIGURE_FORMATS = ("svg", "pdf")
BACKGROUND = "white"
## === END: Matplotlib settings === ##

## === START: Colour tokens === ##
INK_PRIMARY = "#0b0b0b"
INK_SECONDARY = "#52514e"
INK_MUTED = "#898781"
GRID_COLOR = "#e1e0d9"
LAND_COLOR = "#e4e3de"
OUTLINE_COLOR = "#898781"
# Dataviz categorical slots in fixed order; every label is also written, so colour is never the only cue.
GROUP_COLORS = {
    # One colour for every eukaryotic lineage (D62); "Other eukaryotes" and "Fungi" are 06's review split.
    "Eukaryotes": "#2a78d6",
    "Other eukaryotes": "#2a78d6",
    "Fungi": "#eb6834",
    "Bacteria": "#1baf7a",
    "Viruses": "#eda100",
    "Archaea": "#e87ba4",
}
# Weak fungal calls: pale and hatched, so supported vs weak survives greyscale.
FUNGAL_WEAK_FILL = "#f9cdb9"
FUNGAL_WEAK_HATCH = "////"
FUNGAL_WEAK_EDGE = "#e9a07f"
# Basins that touch on the map pass the colour-vision checks (D43).
BASIN_COLORS = {
    "Atlantic": "#d95926", "Pacific": "#2a78d6", "Indian": "#199e70",
    "Southern": "#eda100", "Arctic": "#e87ba4", "Mediterranean": "#6250d6",
}
SINGLE_SERIES_COLOR = "#2a78d6"
# Taxonomy databases (D58): UniProtKB, the baseline, neutral; the others the dataviz slots 6-8 in their validated order.
DATABASE_COLORS = {"04": "#6b6964", "04b": "#008300", "04c": "#6250d6", "04d": "#e34948"}
# Included sample types (D60): the group palette's first three slots, in their validated order.
SAMPLE_TYPE_COLORS = {"seawater_metagenome": "#2a78d6", "unreviewed": "#eb6834", "estuarine_water": "#1baf7a"}
# Where a temperature comes from: the pair already checked for colour-vision separation (D43).
TEMPERATURE_SOURCE_COLORS = {"In situ": "#2a78d6", "Satellite": "#d95926"}
# One neutral hue, light to dark, for ordered classes next to group colours (exons per gene, D52).
NEUTRAL_RAMP = ["#e4e3de", "#c9c7bf", "#a9a7a0", "#898781", "#6b6964", "#4a4945"]


def tint(hex_color: str, amount: float) -> str:
    """Mix a colour toward white (amount 1 = white)."""
    rgb = [int(hex_color[i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(c + (255 - c) * amount):02x}" for c in rgb)
## === END: Colour tokens === ##


## === START: Figure helpers === ##
def header(fig, title: str, subtitle: str, top: float = 0.95) -> None:
    """Bold title and a one-line grey subtitle, left-aligned."""
    fig.text(0.02, top, title, fontsize=14, fontweight="bold", color=INK_PRIMARY, va="bottom")
    fig.text(0.02, top - 0.012, subtitle, fontsize=9.5, color=INK_SECONDARY, va="top")


def single_chart(size, title: str, subtitle: str, **margins):
    """(fig, ax) for a one-chart file: the shared header, then one axes placed by subplots_adjust margins."""
    fig, ax = plt.subplots(figsize=size)
    header(fig, title, subtitle, top=0.93)
    fig.subplots_adjust(**margins)
    return fig, ax


def tidy(ax, grid_axis: str = "x") -> None:
    """Recessive axes: no top/right spines, light grid on the value axis, muted ticks."""
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GRID_COLOR)
    if grid_axis:
        ax.grid(axis=grid_axis, color=GRID_COLOR, linewidth=0.6)
        ax.set_axisbelow(True)
    ax.tick_params(colors=INK_MUTED, labelcolor=INK_SECONDARY, labelsize=8.5, length=3)


def save(fig, out_base) -> None:
    """Write out_base.svg and out_base.pdf on the shared background, then close the figure."""
    out_base = Path(out_base)
    out_base.parent.mkdir(parents=True, exist_ok=True)
    for fmt in FIGURE_FORMATS:
        fig.savefig(f"{out_base}.{fmt}", facecolor=BACKGROUND)
    plt.close(fig)
    print(f"Figure saved -> {out_base}.svg / .pdf", flush=True)
## === END: Figure helpers === ##

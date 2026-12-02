"""Pieces shared by the circular renderer and the iTOL export: bar scale, leaf notes, band tints, the header.
TreeFigure carries everything a renderer needs besides the layout."""

import math
import textwrap
from collections import Counter

from matplotlib.patches import Patch

from mfg.common.regions import BASINS
from mfg.trees.style import (
    GROUP_TINTS,
    INK_PRIMARY,
    INK_SECONDARY,
    LOG_BARS_RATIO,
    NEUTRAL_TINT,
    SUMMARY_COLORS,
    SURFACE,
)


## === START: Shared drawing pieces === ##
def _trimmer(max_chars):
    max_chars = max(4, max_chars)
    return lambda name: name if len(name) <= max_chars else name[:max_chars - 1] + "…"


def band_tint(layout, lo, index):
    """Background tint of the major-clade band starting at leaf `lo` (alternates by band index)."""
    group = layout.leaves[lo].group
    return GROUP_TINTS.get(group, (NEUTRAL_TINT, NEUTRAL_TINT))[index % 2]


def bar_scale(leaves):
    """(is_log, length) where length(n) maps a count to 0..1 of the longest bar."""
    counts = sorted(leaf.n for leaf in leaves)
    top, middle = counts[-1], max(1, counts[len(counts) // 2])
    if top >= LOG_BARS_RATIO * middle:
        return True, lambda n: math.log10(n + 1) / math.log10(top + 1)
    return False, lambda n: n / top


def leaf_note(leaf, detailed, inline=False):
    """Text at the end of a leaf's bar; `inline` avoids nested brackets when
    the note itself goes in brackets after the label."""
    if leaf.group != "Fungi" or leaf.supported + leaf.weak == 0:
        return f"{leaf.n:,}"
    flags = "".join([f" · {leaf.single_hit:,} single-hit" if leaf.single_hit else "",
                     f" · {leaf.nonfungal_hits:,} non-fungal hits" if leaf.nonfungal_hits else ""])
    note = f"{leaf.n:,}{'; ' if inline else ' ('}{leaf.supported:,} supported{flags}{'' if inline else ')'}"
    if detailed and leaf.median_identity is not None:
        note += f" · {leaf.median_identity:.0%} id"
    return note


def leaf_text(leaf, detailed):
    """Label plus note, for layouts without a separate note column."""
    return f"{leaf.label} ({leaf_note(leaf, detailed, inline=True)})"


class TreeFigure:
    """Everything a renderer needs besides the layout."""

    def __init__(self, title, subtitle, summary, basin_of, rings, detailed_notes, closeup=False, leaf_names=False,
                 phylum_order=None):
        self.title, self.subtitle = title, subtitle
        self.summary = summary            # {"placed": n, "cellular only": n, "unclassified": n}
        self.basin_of = basin_of          # assembly_id -> basin (or missing)
        self.rings = rings                # draw assembly and ocean rings
        self.detailed_notes = detailed_notes
        self.closeup = closeup            # the fungal close-up (phylum layer, supported-call highlights)
        self.leaf_names = leaf_names      # circular: one named arc per leaf (small trees cut at a rank; D55)
        self.phylum_order = phylum_order  # the close-up's phylum order, so cut trees share its colours

    def ring_values(self, leaf):
        """[assemblies, then assemblies per basin] for one leaf."""
        per_basin = Counter(self.basin_of.get(a) for a in leaf.assemblies)
        return [len(leaf.assemblies)] + [per_basin.get(b, 0) for b in BASINS]


def _header(fig, figure, subtitle, height_in, wrap, scale=1.0):
    """Title, subtitle and the what-was-drawn bar.
    `scale` enlarges the header with the figure, so a 20-inch circular tree
    does not get a header sized for a 10-inch one."""
    y = lambda inches: 1 - inches * scale / height_in
    fs = lambda points: points * scale
    fig.text(0.02, y(0.28), figure.title, fontsize=fs(11), color=INK_PRIMARY, fontweight="bold", va="top")
    fig.text(0.02, y(0.52), textwrap.fill(subtitle, wrap), fontsize=fs(7.5), color=INK_SECONDARY,
             va="top", linespacing=1.4)

    # What share of all proteins the tree shows (the rest has no usable call).
    total = sum(figure.summary.values()) if figure.summary else 0
    if total:
        bar_ax = fig.add_axes([0.02, y(1.08), 0.34, 0.1 * scale / height_in])
        bar_ax.axis("off")
        left = 0
        for name, count in figure.summary.items():
            bar_ax.barh(0, count, left=left, height=1, color=SUMMARY_COLORS[name], edgecolor=SURFACE, lw=1)
            left += count
        bar_ax.set_xlim(0, total)
        bar_ax.set_ylim(-0.5, 0.5)
        parts = [f"{name} {count:,} ({count / total:.0%})" for name, count in figure.summary.items()]
        fig.text(0.02, y(1.2), "Proteins: " + " · ".join(parts), fontsize=fs(7), color=INK_SECONDARY, va="top")
        handles = [Patch(fc=SUMMARY_COLORS[n], ec="none") for n in figure.summary]
        fig.legend(handles, list(figure.summary), loc="upper left", bbox_to_anchor=(0.37, y(0.98)),
                   ncol=3, frameon=False, fontsize=fs(7), labelcolor=INK_SECONDARY, handlelength=1,
                   handletextpad=0.3, columnspacing=0.8)
## === END: Shared drawing pieces === ##

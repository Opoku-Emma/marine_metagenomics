"""Tree-specific style: displayed ranks, geometry, tints and labels; base colours from mfg.common.plotting.
Shared by the circular renderer and the exports."""

from mfg.common.plotting import (  # noqa: F401
    BACKGROUND,
    FUNGAL_WEAK_FILL,
    FUNGAL_WEAK_HATCH,
    GROUP_COLORS,
    INK_MUTED,
    INK_PRIMARY,
    INK_SECONDARY,
    tint,
)

## === START: Ranks and colours === ##
# Tree levels; unranked supergroups (Sar, Haptista, ...) sit directly under Eukaryota, so that taxon is kept too.
DISPLAY_RANKS = ("domain", "acellular root", "realm", "kingdom", "phylum", "class", "order")
FUNGAL_RANKS = ("kingdom", "subkingdom", "phylum", "subphylum", "class", "subclass", "order",
                "family", "genus", "species")

# The background every figure shares (mfg.common.plotting; v1 trees used #fcfcfb).
SURFACE = BACKGROUND
# Assemblies-per-leaf rings: one hue over log-spaced classes (counts run from 1 to thousands).
PREVALENCE_EDGES = (1, 2, 5, 20, 100, 500)
PREVALENCE_RAMP = ("#e6e2f8", "#c6bef0", "#a295e2", "#7b6bcf", "#5646b3", "#35298a")
BAND_DEPTH = 2


# Leaf backgrounds: a pale step of the group's colour, alternating between two steps by major clade.
GROUP_TINTS = {group: (tint(color, 0.9), tint(color, 0.8)) for group, color in GROUP_COLORS.items()}
NEUTRAL_TINT = "#f1f0eb"
SUMMARY_COLORS = {"placed": "#6f6d67", "cellular only": "#b9b7b0", "unclassified": "#e2e0da"}

HEADER_IN = 1.75           # title, subtitle and summary bar
# Bars go log-scale when the biggest leaf is this many times the median, so one group can't flatten the rest.
LOG_BARS_RATIO = 100
## === END: Ranks and colours === ##


## === START: Labels === ##
def unresolved_label(name, note="no finer call"):
    """Label of the leaf for proteins called at `name` itself (or, in a cut tree, with no taxon at the cut rank)."""
    return f"{name} ({note})"


def folded_label(name):
    """Label of the leaf for small clades folded into `name`."""
    return f"other {name}"


def prevalence_color(n_assemblies):
    """Ring colour for a number of assemblies (log-spaced classes), None for zero."""
    if n_assemblies <= 0:
        return None
    index = sum(1 for edge in PREVALENCE_EDGES if n_assemblies >= edge) - 1
    return PREVALENCE_RAMP[index]


def prevalence_labels():
    """Legend labels of the prevalence classes."""
    edges = PREVALENCE_EDGES
    labels = [f"{a}" if b - a == 1 else f"{a}–{b - 1}" for a, b in zip(edges, edges[1:])]
    return labels + [f"≥{edges[-1]}"]
## === END: Labels === ##

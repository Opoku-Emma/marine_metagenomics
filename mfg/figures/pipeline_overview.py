"""Conceptual pipeline overview for talks and papers (Transformer-figure style), into results/pipeline_overview/.
Blocks are placed in figure inches on a fixed canvas; text carries the meaning, colour only groups.

Usage: python -m mfg.figures.pipeline_overview (figures/pipeline_overview.sh)
"""

import argparse

from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from mfg.common.paths import RESULTS
from mfg.common.plotting import BACKGROUND, INK_MUTED, INK_SECONDARY, plt, save

## === START: Output and style === ##
OUT_DIR = RESULTS / "pipeline_overview"
INK = "#1f1f1d"
EDGE = "#3b3a37"
SURFACE = BACKGROUND
CONTAINER_FILL = "#f3f2ee"
CONTAINER_EDGE = "#a9a7a0"
# One pastel per kind of step; text carries the meaning, colour only groups.
FILL = {
    "input": "#f6d5cb",
    "classify": "#fbe1bf",
    "consensus": "#f8f0b8",
    "predict": "#cfe2f6",
    "assign": "#e1d8f3",
    "triage": "#cfeedd",
    "review": "#e6e4dc",
    "output": "#f5cbd9",
    "reference": "#ffffff",
    # The review's grey, free since the simplified figure dropped that block.
    "annotate": "#e6e4dc",
}

# Canvas and the one column, in inches: the eukaryote path only (D65; simplified figure, user 2026-10-22: no question
# margin, reference, retained or check boxes).
WIDTH_IN, HEIGHT_IN = 4.9, 11.3
EUK_X, EUK_W = 2.45, 3.85
# Bottoms of the stacked rows, one pitch apart.
ROW_H, ROW_PITCH, FIRST_ROW = 0.87, 1.3, 4.22
ROWS = {name: FIRST_ROW + i * ROW_PITCH for i, name in
        enumerate(("predict", "annotate", "assign", "filter", "output"))}

## === END: Output and style === ##

## === START: Drawing primitives === ##
def block(ax, cx, y, w, h, title, detail, fill, dashed=False, title_size=9.5):
    """A rounded step box centred at cx with its bottom at y; returns (cx, y, w, h) for placing arrows."""
    ax.add_patch(FancyBboxPatch((cx - w / 2, y), w, h, boxstyle="round,pad=0,rounding_size=0.09",
                                fc=fill, ec=EDGE, lw=1.0, ls=(0, (3, 2)) if dashed else "-", zorder=2))
    if detail:
        ax.text(cx, y + h * 0.64, title, ha="center", va="center", fontsize=title_size,
                fontweight="bold", color=INK, zorder=3)
        ax.text(cx, y + h * 0.28, detail, ha="center", va="center", fontsize=7.2,
                color=INK_SECONDARY, zorder=3, linespacing=1.3)
    else:
        ax.text(cx, y + h / 2, title, ha="center", va="center", fontsize=title_size,
                fontweight="bold", color=INK, zorder=3)
    return (cx, y, w, h)


def arrow(ax, start, end, dashed=False, color=EDGE, rad=0.0):
    """An arrow between two points; rad bends it."""
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=9, lw=1.0, color=color,
                                 ls=(0, (3, 2)) if dashed else "-", shrinkA=0, shrinkB=0,
                                 connectionstyle=f"arc3,rad={rad}", zorder=1))



def top(b):
    """Top-centre point of a block."""
    return (b[0], b[1] + b[3])


def bottom(b):
    """Bottom-centre point of a block."""
    return (b[0], b[1])


def question(ax, y, text):
    """The scientific question a step answers, in the left margin (two lines at most)."""
    ax.text(0.22, y, text, ha="left", va="center", fontsize=7.8, style="italic",
            color=INK_SECONDARY, linespacing=1.25)


def mid_y(b):
    """Vertical centre of a block."""
    return b[1] + b[3] / 2


def left_mid(b):
    """Left edge centre of a block."""
    return (b[0] - b[2] / 2, mid_y(b))


def right_mid(b):
    """Right edge centre of a block."""
    return (b[0] + b[2] / 2, mid_y(b))


def container(ax, x0, y0, w, h, label, label_side="right"):
    """A grey labelled background grouping several blocks; returns it as a block tuple."""
    ax.add_patch(FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0,rounding_size=0.14", fc=CONTAINER_FILL,
                                ec=CONTAINER_EDGE, lw=1.0, zorder=0))
    lx = x0 + w - 0.08 if label_side == "right" else x0 + 0.08
    ax.text(lx, y0 + h - 0.07, label, ha=label_side, va="top", fontsize=7, color=INK_MUTED, style="italic")
    return (x0 + w / 2, y0, w, h)
## === END: Drawing primitives === ##



## === START: Figure === ##
def main() -> None:
    """Draw the overview."""
    argparse.ArgumentParser(description=__doc__.splitlines()[0]).parse_args()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(WIDTH_IN, HEIGHT_IN), facecolor=SURFACE)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, WIDTH_IN)
    ax.set_ylim(0, HEIGHT_IN)
    ax.axis("off")

    # Commented-out parts were dropped for the simplified figure (user, 2026-10-22); kept to restore the full version.
    # ax.text(0.22, HEIGHT_IN - 0.3, "From marine metagenomes to a fungal protein set",
    #         fontsize=12.5, fontweight="bold", color=INK, va="top")
    # ax.text(0.22, HEIGHT_IN - 0.58, "Eukaryotic contigs feed the fungal path; prokaryotic contigs run in a "
    #         "parallel branch. Nothing flagged is deleted.", fontsize=8, color=INK_SECONDARY, va="top")
    # ax.text(0.22, HEIGHT_IN - 0.78, "Dashed: retained for review, or an alternative setting. "
    #         "Numbered badges: the check that tests a step.", fontsize=8, color=INK_SECONDARY, va="top")

    ax.text(EUK_X, 0.1, "Marine metagenome assemblies", ha="center", va="center", fontsize=9.5,
            fontweight="bold", color=INK)

    # Classification of every contig >= 5 kb with EukRep (D10, D65).
    container(ax, EUK_X - EUK_W / 2 - 0.15, 0.55, EUK_W + 0.3, 1.5, "per contig", label_side="left")
    eukrep = block(ax, EUK_X, 0.83, 2.5, 0.99, "EukRep", "k-mer composition", FILL["classify"], title_size=9)
    arrow(ax, (EUK_X, 0.25), bottom(eukrep))

    # The eukaryotic contigs go forward (D34).
    eukaryotic = block(ax, EUK_X, 2.56, EUK_W, 0.9, "Eukaryotic contigs", "every contig EukRep calls eukaryotic",
                       FILL["consensus"], title_size=9)
    arrow(ax, top(eukrep), bottom(eukaryotic))

    predict = block(ax, EUK_X, ROWS["predict"], EUK_W, ROW_H, "Gene prediction", None, FILL["predict"])
    # predict detail: "homology-guided, intron-aware (MetaEuk)"
    arrow(ax, top(eukaryotic), bottom(predict))

    # Every predicted protein is annotated (D41, D47), so the fungal set carries its function into the ML data.
    annotate = block(ax, EUK_X, ROWS["annotate"], EUK_W, ROW_H, "Protein annotation",
                     "every predicted protein: KEGG, GO, COG, Pfam (eggNOG-mapper),\n"
                     "CAZymes (dbCAN), peptidases (MEROPS)", FILL["annotate"])
    arrow(ax, top(predict), bottom(annotate))

    assign = block(ax, EUK_X, ROWS["assign"], EUK_W, ROW_H, "Taxonomic assignment",
                   "lowest common ancestor of protein hits (MMseqs2)", FILL["assign"])
    arrow(ax, top(annotate), bottom(assign))

    triage = block(ax, EUK_X, ROWS["filter"], EUK_W, ROW_H, "Taxonomic filtering for Fungi",
                   "keep proteins assigned to Fungi; set aside those\nfrom algae, protists, animals, bacteria, viruses",
                   FILL["triage"])
    arrow(ax, top(assign), bottom(triage))

    output = block(ax, EUK_X, ROWS["output"], EUK_W, 0.72, "Curated fungal protein set", None, FILL["output"])
    arrow(ax, top(triage), bottom(output))
    ml_y = top(output)[1] + 0.2
    ax.text(EUK_X, ml_y + 0.68, "Machine learning", ha="center", va="center", fontsize=9.5, fontweight="bold",
            color=INK)
    ax.text(EUK_X, ml_y + 0.06, "protein sequences &\nfunctional annotations", ha="center",
            va="bottom", fontsize=7.2, color=INK_SECONDARY, linespacing=1.3)
    arrow(ax, top(output), (EUK_X, ml_y))

    save(fig, OUT_DIR / "pipeline_overview")
    print(f"Wrote {OUT_DIR}/pipeline_overview.svg and .pdf")


if __name__ == "__main__":
    main()
## === END: Figure === ##

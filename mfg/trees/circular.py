"""Circular tree in the user's reference style (anvi'o tree, Delmont et al. 2022 Fig. 2): grey cladogram, numbered
layers, clade arcs with horizontal names, legend underneath."""

import math
from collections import Counter

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import patheffects
from matplotlib.patches import Polygon, Rectangle, Wedge

from mfg.common.plotting import save, tint
from mfg.common.taxonomy import REVIEW_GROUP_TAXA as GROUP_TAXA
from mfg.trees.figure import _header, _trimmer, bar_scale
from mfg.trees.style import (
    FUNGAL_WEAK_FILL,
    FUNGAL_WEAK_HATCH,
    GROUP_COLORS,
    HEADER_IN,
    INK_PRIMARY,
    INK_SECONDARY,
    PREVALENCE_RAMP,
    SURFACE,
    folded_label,
    prevalence_color,
    prevalence_labels,
    unresolved_label,
)

## === START: Circular layout === ##
# Styled after the anvi'o tree of Delmont et al. 2022 (Cell Genomics Fig. 2): grey cladogram, numbered layers,
# clade arcs with horizontal names, legend underneath. Sizes in inches (one data unit = 1 inch).
ARC_SPAN_DEG = 340          # the gap at the top holds the layer numbers
LEAF_ARC_IN = 0.05          # arc length per leaf at the tips
MIN_TIP_RADIUS_IN = 3.0     # keeps a readable tree even for small assemblies
LAYER_GAP_IN = 0.04
LAYER_WIDTH_IN = {"lineage": 0.16, "verdict": 0.13, "assemblies": 0.12, "proteins": 0.75, "novelty": 0.5}
ARC_GAP_IN = 0.12           # outermost layer to the clade arcs
ARC_LABEL_PT = 9.5
ARC_LABEL_CHARS = 28
LEAF_LABEL_CHARS = 40       # leaf arcs (cut trees): room for "<subphylum> (no class)"
# Clades wider than this share are split into children (up to MAX_ARCS); mixed fungal/non-fungal clades always are.
MAX_ARC_SHARE = 0.1
MAX_ARCS = 44              # the reference names about 45 clades
MIN_ARC_LEAVES = 2
# Only split clades above this share of proteins get a name inside the circle.
CIRCULAR_CLADE_MIN_SHARE = 0.015
NOVELTY_MAX = 0.7           # novelty axis ends at 70% (30% identity to the best hit)
CIRCULAR_BRANCH = "#8f8d86"
EXTENSION_COLOR = "#e4e2dc"  # faint lines carrying shallow leaves out to the rings
ARC_COLOR = "#8f8d86"
TRACK_COLOR = "#f1f0ec"     # empty ring cells
PROFILE_COLOR = "#9b8a86"   # layer profiles in the reference's muted taupe and slate
NOVELTY_COLOR = "#8a90ab"
# iTOL hit flags (export.py) in a dark neutral: they are cautions, not categories.
FLAG_COLOR = "#5c5a55"
# Fungal phyla (close-up layer 1): slots 3-8 then 1, in validated order; orange stays for highlighted branches.
LINEAGE_SLOTS = ("#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948", "#2a78d6")
OTHER_LINEAGE, NO_LINEAGE = "#b9b7b0", "#dedcd5"
LEGEND_ROW_IN = 0.26
NO_PHYLUM = "no phylum call"


def lineage_of(leaf, closeup):
    """Layer 1: the leaf's group, or in the fungal close-up its phylum."""
    if not closeup:
        return leaf.group
    return leaf.node.phylum or NO_PHYLUM


def phylum_order(leaves):
    """Phyla of the close-up's leaves, most leaves first: the order layer 1's colours are dealt in."""
    counts = Counter(lineage_of(leaf, True) for leaf in leaves)
    return [name for name, _ in counts.most_common() if name != NO_PHYLUM]


def lineage_palette(leaves, closeup, order=None):
    """([(legend name, colour)], lineage -> colour) for layer 1; `order` deals the phylum colours (D55)."""
    if not closeup:
        entries = [(g, GROUP_COLORS[g]) for g, _ in GROUP_TAXA if any(leaf.group == g for leaf in leaves)]
        return entries, dict(entries)
    counts = Counter(lineage_of(leaf, True) for leaf in leaves)
    named = phylum_order(leaves)
    if order:
        # Cut trees take the close-up's order, so a phylum keeps its colour across the fungal trees.
        named = [name for name in order if name in named] + [name for name in named if name not in order]
    colors = dict(zip(named, LINEAGE_SLOTS))
    entries = list(colors.items())
    if len(named) > len(LINEAGE_SLOTS):
        colors.update({name: OTHER_LINEAGE for name in named[len(LINEAGE_SLOTS):]})
        entries.append(("other phyla", OTHER_LINEAGE))
    if NO_PHYLUM in counts:
        colors[NO_PHYLUM] = NO_LINEAGE
        entries.append((NO_PHYLUM, NO_LINEAGE))
    return entries, colors


def _node_spans(node, layout, out):
    """Fills out[id(node)] = (first, last leaf pos) for node and descendants."""
    positions = []
    for child in node.children.values():
        if child.children:
            positions.extend(_node_spans(child, layout, out))
        else:
            pos = layout.pos[(id(child), child.name)]
            out[id(child)] = (pos, pos)
            positions.append(pos)
    for label in (unresolved_label(node.name, node.remainder_note), folded_label(node.name)):
        if (id(node), label) in layout.pos:
            positions.append(layout.pos[(id(node), label)])
    out[id(node)] = (min(positions), max(positions))
    return out[id(node)]


def choose_arcs(layout):
    """([(lo, hi, node)] clades named by an arc, [nodes split to get them]).

    Starts from the root's children and splits the widest clade into its
    children until none is wider than MAX_ARC_SHARE of the leaves (or only
    single leaves would be left)."""
    spans = {}
    _node_spans(layout.root, layout, spans)
    n = len(layout.leaves)
    width = lambda node: spans[id(node)][1] - spans[id(node)][0] + 1

    def mixed(node):
        lo, hi = spans[id(node)]
        return len({layout.leaves[i].group == "Fungi" for i in range(lo, hi + 1)}) > 1

    arcs, split = layout.root.sorted_children(), []
    # Single leaves get no arc, so they do not count against MAX_ARCS.
    named = lambda: sum(1 for a in arcs if width(a) >= MIN_ARC_LEAVES)
    while True:
        # Splitting a clade of single leaves would only trade one named arc for slivers.
        candidates = [a for a in arcs if a.children and (mixed(a) or (
            width(a) > MAX_ARC_SHARE * n and any(c.children for c in a.children.values())))]
        forced = [a for a in candidates if mixed(a)]
        if not candidates or (not forced and named() >= MAX_ARCS):
            break
        node = max(forced or candidates, key=width)
        index = next(i for i, a in enumerate(arcs) if a is node)
        arcs[index:index + 1] = node.sorted_children()
        split.append(node)
    return [(*spans[id(a)], a) for a in arcs if width(a) >= MIN_ARC_LEAVES], split


def tree_arcs(layout, figure):
    """([(lo, hi, name, node)] named arcs, [split nodes]): clades from choose_arcs, or one arc per leaf."""
    if figure.leaf_names:
        return [(pos, pos, leaf.label, leaf.node) for pos, leaf in enumerate(layout.leaves)], []
    arcs, split = choose_arcs(layout)
    return [(lo, hi, node.name, node) for lo, hi, node in arcs], split


def _place_labels(items, r_start, font_pt):
    """Horizontal clade names around the circle, none overlapping.

    items: [(theta, text)], placed in the given order (widest clades first
    get the closest spots). Each name starts just outside its arc and moves
    outward along its own angle until it clears the names already placed.
    Returns [(x, y, ha, va, pushed, box)]."""
    char_in, line_in = font_pt * 0.64 / 72, font_pt * 1.35 / 72
    boxes, out = [], []
    for theta, text in items:
        c, s = math.cos(theta), math.sin(theta)
        ha = "left" if c > 0.2 else "right" if c < -0.2 else "center"
        va = "center" if abs(s) < 0.75 else ("bottom" if s > 0 else "top")
        w = len(text) * char_in
        for k in range(60):
            r = r_start + k * line_in * 0.8
            x, y = r * c, r * s
            x0 = x if ha == "left" else x - w if ha == "right" else x - w / 2
            y0 = y - line_in / 2 if va == "center" else y if va == "bottom" else y - line_in
            box = (x0, y0, x0 + w, y0 + line_in)
            if not any(box[0] < b[2] and b[0] < box[2] and box[1] < b[3] and b[1] < box[3] for b in boxes):
                break
        boxes.append(box)
        out.append((x, y, ha, va, k > 0, box))
    return out


def _number_marker(ax, x, y, number, fontsize=6.5):
    ax.text(x, y, str(number), ha="center", va="center", fontsize=fontsize, color=INK_PRIMARY, fontweight="bold",
            zorder=6, bbox=dict(boxstyle="circle,pad=0.18", fc=SURFACE, ec=INK_PRIMARY, lw=0.7))


def plot_circular(layout, figure, out_base):
    """Cladogram in the middle; outward: numbered layers, clade arcs, names."""
    leaves, tip = layout.leaves, layout.tip
    n = len(leaves)
    closeup = figure.closeup
    span = np.radians(ARC_SPAN_DEG)
    gap = 2 * np.pi - span
    slot = span / n
    r_tip = max(MIN_TIP_RADIUS_IN, n * LEAF_ARC_IN / span)
    step = r_tip / tip

    def angle(pos):
        # Clockwise from the top, like a clock, starting just past the gap.
        return np.pi / 2 - gap / 2 - (pos + 0.5) * slot

    def xy(radius, theta):
        return radius * np.cos(theta), radius * np.sin(theta)

    def degrees_of(lo, hi):
        """Wedge angles (theta1, theta2) covering leaf slots lo..hi."""
        return np.degrees(angle(hi) - slot / 2), np.degrees(angle(lo) + slot / 2)

    # Layers, inside out, numbered in drawing order; optional ones only when there is data.
    has_verdicts = any(leaf.supported + leaf.weak for leaf in leaves)
    has_identity = any(leaf.median_identity is not None for leaf in leaves)
    kinds = (["lineage"] + (["verdict"] if has_verdicts else []) + (["assemblies"] if figure.rings else [])
             + ["proteins"] + (["novelty"] if has_identity else []))
    layers, r = {}, r_tip + 2 * LAYER_GAP_IN
    for number, kind in enumerate(kinds, 1):
        width = LAYER_WIDTH_IN[kind]
        layers[kind] = (number, r, width)
        r += width + LAYER_GAP_IN
    r_arc = r + ARC_GAP_IN

    arcs, split = tree_arcs(layout, figure)
    order = sorted(range(len(arcs)), key=lambda i: -(arcs[i][1] - arcs[i][0]))
    trim = _trimmer(LEAF_LABEL_CHARS if figure.leaf_names else ARC_LABEL_CHARS)
    mids = [angle((lo + hi) / 2) for lo, hi, _, _ in arcs]
    placed = _place_labels([(mids[i], trim(arcs[i][2])) for i in order], r_arc + 0.1, ARC_LABEL_PT)
    placement = dict(zip(order, placed, strict=True))

    # Bounds: the circle plus the names on each side, separately.
    reach = r_arc + 0.1
    x_lo = min([-reach] + [p[5][0] for p in placed]) - 0.3
    x_hi = max([reach] + [p[5][2] for p in placed]) + 0.3
    y_lo = min([-reach] + [p[5][1] for p in placed]) - 0.3
    y_hi = max([reach] + [p[5][3] for p in placed]) + 0.3
    size = x_hi - x_lo
    scale = max(1.0, size / 12)
    entries, lineage_color = lineage_palette(leaves, closeup, figure.phylum_order)
    legend_rows = max(1 + math.ceil(len(entries) / 2), len(kinds))
    legend_in = (legend_rows + 1) * LEGEND_ROW_IN * scale
    header_in = HEADER_IN * scale
    height = header_in + (y_hi - y_lo) + legend_in
    fig = plt.figure(figsize=(size, height), facecolor=SURFACE)
    ax = fig.add_axes([0, legend_in / height, 1, (y_hi - y_lo) / height])
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(y_lo, y_hi)
    ax.set_aspect("equal")
    ax.axis("off")

    # Grey branches; lineages of interest in the fungal colour (fungi, or branches to supported calls in the close-up).
    highlight = GROUP_COLORS["Fungi"]
    lit = (lambda fungal, supported: supported) if closeup else (lambda fungal, supported: fungal)

    def branch(on, dashed=False):
        return {"color": highlight if on else CIRCULAR_BRANCH, "lw": 1.1 if on else 0.6,
                "ls": (0, (2, 1.5)) if dashed else "-", "zorder": 2 if on else 1}

    r_rings = layers["lineage"][1]
    for d0, d1, pos, dashed, fungal, supported in layout.edges:
        on, theta = lit(fungal, supported), angle(pos)
        # Leaf branches stop at the next level; a faint line carries them on to the rings.
        solid_to = min(d1, d0 + 1)
        ax.plot(*zip(xy(d0 * step, theta), xy(solid_to * step, theta)), **branch(on, dashed))
        if d1 == tip:
            ax.plot(*zip(xy(solid_to * step, theta), xy(r_rings, theta)), lw=0.5, zorder=0,
                    color=tint(highlight, 0.6) if on else EXTENSION_COLOR)
    for depth, lo, hi, fungal, here, parts in layout.joins:
        if depth == 0:
            continue  # the root is a point; its children start at the centre
        radius = depth * step

        def join(a, b, style):
            thetas = np.linspace(angle(a), angle(b), max(8, int(abs(b - a)) * 4))
            ax.plot(*xy(radius, thetas), **style)

        join(lo, hi, branch(False))
        for pos, fungal_part, supported_part in parts:
            if lit(fungal_part, supported_part):
                join(here, pos, branch(True))

    # Names of split clades inside the circle, slid outward until clear of placed names (dropped if no room).
    total = sum(leaf.n for leaf in leaves)
    split_ids = {id(node) for node in split}
    clade_label = _trimmer(16)
    halo = [patheffects.withStroke(linewidth=2.5, foreground=SURFACE)]
    taken = []
    wanted = [c for c in layout.clades if id(c[5]) in split_ids and c[3] / total >= CIRCULAR_CLADE_MIN_SHARE]
    for depth, pos, name, _, is_band, _ in sorted(wanted, key=lambda c: -c[3]):
        text = clade_label(name)
        font = 7.5 if is_band else 7
        half_w, half_h = len(text) * font * 0.32 / 72, font * 0.75 / 72
        for radius in np.arange(depth * step, r_tip * 0.97, 0.05):
            x, y = xy(radius, angle(pos))
            if all(abs(x - px) > half_w + pw or abs(y - py) > half_h + ph for px, py, pw, ph in taken):
                break
        else:
            continue
        taken.append((x, y, half_w, half_h))
        ax.text(x, y, text, ha="center", va="center", fontsize=font, color=INK_PRIMARY if is_band else INK_SECONDARY,
                fontweight="bold" if is_band else "normal", path_effects=halo, zorder=4)

    def track(r_in, width):
        ax.add_patch(Wedge((0, 0), r_in + width, *degrees_of(0, n - 1), width=width, fc=TRACK_COLOR, ec="none",
                           zorder=1))

    def cell(pos, r_in, width, color):
        ax.add_patch(Wedge((0, 0), r_in + width, *degrees_of(pos, pos), width=width, fc=color, ec="none", zorder=2))

    def profile(r_in, heights, color):
        points = []
        for pos, h in enumerate(heights):
            points += [xy(r_in + h, angle(pos) + slot / 2), xy(r_in + h, angle(pos) - slot / 2)]
        points += [xy(r_in, t) for t in np.linspace(angle(n - 1) - slot / 2, angle(0) + slot / 2, 400)]
        ax.add_patch(Polygon(points, closed=True, fc=color, ec="none", zorder=2))

    # 1: lineage, one block per run of leaves sharing a lineage and an arc.
    _, r_in, width = layers["lineage"]
    arc_of = {pos: i for i, (lo, hi, _, _) in enumerate(arcs) for pos in range(lo, hi + 1)}
    run_start = 0
    for pos in range(1, n + 1):
        key = lambda p: (lineage_of(leaves[p], closeup), arc_of.get(p))
        if pos == n or key(pos) != key(run_start):
            ax.add_patch(Wedge((0, 0), r_in + width, *degrees_of(run_start, pos - 1), width=width,
                               fc=lineage_color[lineage_of(leaves[run_start], closeup)], ec=SURFACE, lw=0.8,
                               zorder=2))
            run_start = pos
    if has_verdicts:
        # 2: 06 review, each fungal leaf's cell split by its supported share.
        _, r_in, width = layers["verdict"]
        track(r_in, width)
        for pos, leaf in enumerate(leaves):
            reviewed = leaf.supported + leaf.weak
            if reviewed:
                inner = width * leaf.supported / reviewed
                if inner:
                    cell(pos, r_in, inner, highlight)
                if width - inner:
                    cell(pos, r_in + inner, width - inner, FUNGAL_WEAK_FILL)
    if figure.rings:
        # Assemblies with the leaf.
        _, r_in, width = layers["assemblies"]
        track(r_in, width)
        for pos, leaf in enumerate(leaves):
            n_assemblies = figure.ring_values(leaf)[0]
            if prevalence_color(n_assemblies):
                cell(pos, r_in, width, prevalence_color(n_assemblies))
    # Profiles, like the reference's outer layers.
    is_log, bar_length = bar_scale(leaves)
    _, r_in, width = layers["proteins"]
    profile(r_in, [width * bar_length(leaf.n) for leaf in leaves], PROFILE_COLOR)
    if has_identity:
        _, r_in, width = layers["novelty"]
        profile(r_in, [0 if leaf.median_identity is None
                       else width * min(1 - leaf.median_identity, NOVELTY_MAX) / NOVELTY_MAX for leaf in leaves],
                NOVELTY_COLOR)

    # Layer numbers in the gap at the top.
    for kind, (number, r_in, width) in layers.items():
        _number_marker(ax, -0.14, r_in + width / 2, number)

    # Clade arcs and names; fungal clades of the main tree in the fungal colour.
    for i, (lo, hi, name, node) in enumerate(arcs):
        on = not closeup and node.group == "Fungi"
        color = highlight if on else ARC_COLOR
        inset = slot * 0.3
        thetas = np.linspace(angle(lo) + slot / 2 - inset, angle(hi) - slot / 2 + inset, max(6, (hi - lo + 1) * 3))
        ax.plot(*xy(r_arc, thetas), color=color, lw=2.4, solid_capstyle="butt", zorder=3)
        x, y, ha, va, pushed, _ = placement[i]
        ax.text(x, y, trim(name), ha=ha, va=va, fontsize=ARC_LABEL_PT, fontweight="bold",
                color=highlight if on else INK_SECONDARY, zorder=4)
        if pushed:
            ax.plot(*zip(xy(r_arc + 0.03, mids[i]), (x, y)), color=color, lw=0.6, zorder=3)

    named = "leaves" if figure.leaf_names else "clades"
    subtitle = (figure.subtitle + f" Arcs name {named}, and the numbered layers are explained below.")
    _header(fig, figure, subtitle, height, int(size * 17 / scale), scale)
    _circular_legend(fig, figure, leaves, kinds, layers, entries, is_log, legend_in, size, scale)
    save(fig, out_base)


def _circular_legend(fig, figure, leaves, kinds, layers, entries, is_log, legend_in, size, scale):
    """Legend under the circle, as in the reference: layer 1's colours on
    the left, the other numbered layers and the branch colours on the right."""
    ax = fig.add_axes([0, 0, 1, legend_in / fig.get_figheight()])
    ax.set_xlim(0, size)
    ax.set_ylim(0, legend_in)
    ax.axis("off")
    fs = lambda points: points * scale
    row = LEGEND_ROW_IN * scale
    char_in = fs(8) * 0.56 / 72
    sw = 0.14 * scale

    def swatch(x, y, color, hatch=None):
        ax.add_patch(Rectangle((x, y - sw / 2), sw, sw, fc=color, ec=GROUP_COLORS["Fungi"] if hatch else "none",
                               hatch=hatch, lw=0.5))
        return x + sw + 0.06 * scale

    def words(x, y, text, **style):
        ax.text(x, y, text, va="center", fontsize=fs(8), **{"color": INK_SECONDARY, **style})
        return x + len(text) * char_in + 0.12 * scale

    top = legend_in - row
    x0 = 0.35 * scale
    _number_marker(ax, x0, top, 1, fs(6.5))
    words(x0 + 0.16 * scale, top, "Fungal phyla" if figure.closeup else "Main groups", fontweight="bold",
          color=INK_PRIMARY)
    column_in = 0.3 * scale + max(len(name) for name, _ in entries) * char_in + sw
    for i, (name, color) in enumerate(entries):
        x = x0 + (i % 2) * column_in
        y = top - (1 + i // 2) * row
        words(swatch(x, y, color), y, name)

    x1 = max(size * 0.36, x0 + 2 * column_in + 0.4 * scale)
    y = top
    for kind in kinds[1:]:
        number = layers[kind][0]
        _number_marker(ax, x1, y, number, fs(6.5))
        x = x1 + 0.2 * scale
        if kind == "verdict":
            x = words(x, y, "Review of fungal calls:")
            x = words(swatch(x, y, GROUP_COLORS["Fungi"]), y, "supported")
            x = words(swatch(x, y, FUNGAL_WEAK_FILL, FUNGAL_WEAK_HATCH), y, "weak")
            words(x, y, "(each cell split by share)")
        elif kind == "assemblies":
            x = words(x, y, "Assemblies with the leaf:")
            for color, label in zip(PREVALENCE_RAMP, prevalence_labels()):
                x = words(swatch(x, y, color), y, label)
        elif kind == "proteins":
            top_n = max(leaf.n for leaf in leaves)
            words(swatch(x, y, PROFILE_COLOR), y,
                  f"Proteins per leaf{' (log scale)' if is_log else ''}; tallest = {top_n:,}")
        elif kind == "novelty":
            words(swatch(x, y, NOVELTY_COLOR), y, "Novelty: 100% minus identity to the best UniProtKB hit, "
                  f"median per leaf (0 to {NOVELTY_MAX:.0%})")
        y -= row
    x = x1 + 0.2 * scale
    ax.plot([x, x + 0.3 * scale], [y, y], color=GROUP_COLORS["Fungi"], lw=1.4)
    x = words(x + 0.36 * scale, y, "branches leading to supported fungal calls" if figure.closeup
              else "fungal branches")
    ax.plot([x, x + 0.3 * scale], [y, y], color=CIRCULAR_BRANCH, lw=0.8, ls=(0, (2, 1.5)))
    note = next((leaf.node.remainder_note for leaf in leaves if leaf.kind == "unresolved"), "no finer call")
    words(x + 0.36 * scale, y, f"proteins with {note}")
## === END: Circular layout === ##

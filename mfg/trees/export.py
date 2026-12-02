"""Newick, iTOL annotation files and the plot tables the ggtree renderer reads (figures/ggtree_trees).
Leaf IDs are shared by the Newick and the tables, so the two stay in step."""

import re
from collections import Counter
from pathlib import Path

from mfg.common.plotting import tint
from mfg.common.regions import BASINS
from mfg.trees.circular import FLAG_COLOR, NO_LINEAGE, NOVELTY_COLOR, lineage_of, lineage_palette, tree_arcs
from mfg.trees.figure import band_tint, leaf_text
from mfg.trees.style import FUNGAL_WEAK_FILL, GROUP_COLORS, INK_MUTED, INK_PRIMARY, PREVALENCE_RAMP


## === START: Exports === ##
def _clean(text):
    return re.sub(r"[\s():,;\[\]'|]+", "_", text).strip("_")


def leaf_ids(layout):
    """Unique, Newick-safe IDs for the leaves, in layout order."""
    ids, seen = [], Counter()
    for leaf in layout.leaves:
        base = _clean(leaf.label)
        seen[base] += 1
        ids.append(base if seen[base] == 1 else f"{base}_{seen[base]}")
    return ids


def to_newick(root, ids):
    """Newick with the same leaf order and IDs as the drawn tree."""
    remaining = iter(ids)

    def render(node):
        children = node.sorted_children()
        if not children:
            return next(remaining)
        items = [render(c) for c in children]
        if node.taxid != 0:
            if node.direct:
                items.append(next(remaining))
            if node.folded:
                items.append(next(remaining))
        name = _clean(node.name) if node.taxid != 0 else ""
        return f"({','.join(f'{item}:1' for item in items)}){name}"

    return render(root) + ";\n"


def write_itol(root, layout, figure, out_dir):
    """Newick plus iTOL annotation files (itol.embl.de): upload tree.nwk, then
    drag the .txt files onto it to restyle the tree interactively."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ids = leaf_ids(layout)
    (out_dir / "tree.nwk").write_text(to_newick(root, ids))
    leaves = layout.leaves

    rows = [f"{i},{leaf_text(leaf, True)}" for i, leaf in zip(ids, leaves, strict=True)]
    (out_dir / "labels.txt").write_text("LABELS\nSEPARATOR COMMA\nDATA\n" + "\n".join(rows) + "\n")

    rows = []
    for i, leaf in zip(ids, leaves, strict=True):
        color = GROUP_COLORS.get(leaf.group, INK_MUTED)
        rows.append(f"{i},label,{color if leaf.group == 'Fungi' else INK_PRIMARY},"
                    f"{'bold' if leaf.group == 'Fungi' else 'normal'},1")
        if leaf.group == "Fungi":
            rows.append(f"{i},branch,{color},normal,2")
    for band, (lo, hi, name) in enumerate(layout.bands):
        rows.append(f"{ids[lo]}|{ids[hi]},range,{band_tint(layout, lo, band)},{name}")
    (out_dir / "colors_and_bands.txt").write_text("TREE_COLORS\nSEPARATOR COMMA\nDATA\n" + "\n".join(rows) + "\n")

    # No commas in the labels: iTOL splits the whole line on SEPARATOR COMMA.
    fields = ("Fungal supported", "Fungal weak") + tuple(g for g in GROUP_COLORS if g != "Fungi")
    colors = (GROUP_COLORS["Fungi"], FUNGAL_WEAK_FILL) + tuple(c for g, c in GROUP_COLORS.items() if g != "Fungi")
    rows = []
    for i, leaf in zip(ids, leaves, strict=True):
        values = dict.fromkeys(fields, 0)
        if leaf.group == "Fungi":
            values["Fungal supported"] = leaf.n - leaf.weak
            values["Fungal weak"] = leaf.weak
        elif leaf.group in values:
            values[leaf.group] = leaf.n
        rows.append(",".join([i] + [str(values[f]) for f in fields]))
    (out_dir / "protein_bars.txt").write_text(
        "DATASET_MULTIBAR\nSEPARATOR COMMA\nDATASET_LABEL,Proteins\nCOLOR,#52514e\n"
        f"FIELD_LABELS,{','.join(fields)}\nFIELD_COLORS,{','.join(colors)}\nALIGN_FIELDS,0\nDATA\n"
        + "\n".join(rows) + "\n")

    if any(leaf.supported + leaf.weak for leaf in leaves):
        # Hit flags as counts per fungal leaf (the circular tree shows shares).
        rows = [f"{i},{leaf.single_hit},{leaf.nonfungal_hits}" for i, leaf in zip(ids, leaves, strict=True)
                if leaf.supported + leaf.weak]
        (out_dir / "hit_flags.txt").write_text(
            "DATASET_MULTIBAR\nSEPARATOR COMMA\nDATASET_LABEL,Hit flags\nCOLOR,#5c5a55\n"
            "FIELD_LABELS,Single database hit,Mostly non-fungal hits\n"
            f"FIELD_COLORS,{FLAG_COLOR},{tint(FLAG_COLOR, 0.5)}\nALIGN_FIELDS,1\nDATA\n" + "\n".join(rows) + "\n")

    if figure.rings:
        header = ("DATASET_HEATMAP\nSEPARATOR COMMA\nDATASET_LABEL,{label}\nCOLOR,#5646b3\n"
                  "FIELD_LABELS,{fields}\nCOLOR_MIN,{low}\nCOLOR_MAX,{high}\nUSE_MID_COLOR,0\nDATA\n")
        values = [figure.ring_values(leaf) for leaf in leaves]
        (out_dir / "assemblies.txt").write_text(
            header.format(label="Assemblies", fields="Assemblies", low=PREVALENCE_RAMP[0], high=PREVALENCE_RAMP[-1])
            + "\n".join(f"{i},{v[0]}" for i, v in zip(ids, values, strict=True)) + "\n")
        (out_dir / "oceans.txt").write_text(
            header.format(label="Assemblies per ocean", fields=",".join(BASINS), low=PREVALENCE_RAMP[0],
                          high=PREVALENCE_RAMP[-1])
            + "\n".join(",".join([i] + [str(x) for x in v[1:]]) for i, v in zip(ids, values, strict=True)) + "\n")

    if any(leaf.median_identity is not None for leaf in leaves):
        # Leaves without a realigned hit are left out rather than shown as 0.
        rows = [f"{i},{1 - leaf.median_identity:.4f}" for i, leaf in zip(ids, leaves, strict=True)
                if leaf.median_identity is not None]
        (out_dir / "novelty.txt").write_text(
            f"DATASET_SIMPLEBAR\nSEPARATOR COMMA\nDATASET_LABEL,Novelty\nCOLOR,{NOVELTY_COLOR}\n"
            "WIDTH,300\nDATA\n" + "\n".join(rows) + "\n")
    write_plot_tables(root, layout, figure, ids, out_dir)


def write_plot_tables(root, layout, figure, ids, out_dir):
    """Plain tables beside the iTOL files, for redrawing the circular tree
    elsewhere (figures/ggtree_trees.sh draws it with R/ggtree): one row per leaf, the clade arcs,
    and layer 1's legend, all from the same choices as plot_circular."""
    leaves, closeup = layout.leaves, figure.closeup
    entries, colors = lineage_palette(leaves, closeup, figure.phylum_order)
    legend_names = {name for name, _ in entries}
    lit = (lambda leaf: leaf.supported > 0) if closeup else (lambda leaf: leaf.group == "Fungi")
    ring_names = ["assemblies"] + [f"basin_{b}" for b in BASINS] if figure.rings else []
    header = ["id", "label", "kind", "depth", "group", "lineage", "lineage_legend", "lineage_color", "highlight",
              "proteins", "supported", "weak", "single_hit", "nonfungal_hits", "median_identity"] + ring_names
    rows = ["\t".join(header)]
    for i, leaf in zip(ids, leaves, strict=True):
        lineage = lineage_of(leaf, closeup)
        legend = lineage if lineage in legend_names else "other phyla"
        identity = "" if leaf.median_identity is None else f"{leaf.median_identity:.4f}"
        rings = [str(v) for v in figure.ring_values(leaf)] if figure.rings else []
        rows.append("\t".join([i, leaf.label, leaf.kind, str(leaf.depth), leaf.group, lineage, legend,
                               colors.get(lineage, NO_LINEAGE), str(lit(leaf)).upper(), str(leaf.n),
                               str(leaf.supported), str(leaf.weak), str(leaf.single_hit),
                               str(leaf.nonfungal_hits), identity] + rings))
    (out_dir / "leaf_data.tsv").write_text("\n".join(rows) + "\n")

    arcs, _ = tree_arcs(layout, figure)
    rows = ["name\tfirst_id\tlast_id\tleaves\thighlight"]
    for lo, hi, name, node in arcs:
        # Fungal clades of the main tree get the fungal colour, as in plot_circular.
        rows.append(f"{name}\t{ids[lo]}\t{ids[hi]}\t{hi - lo + 1}\t"
                    f"{str(not closeup and node.group == 'Fungi').upper()}")
    (out_dir / "clade_arcs.tsv").write_text("\n".join(rows) + "\n")
    (out_dir / "lineage_legend.tsv").write_text(
        "name\tcolor\n" + "".join(f"{name}\t{color}\n" for name, color in entries))
## === END: Exports === ##

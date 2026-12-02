"""Taxonomy tree model (NCBI classification of the calls, not a phylogeny) and the circular renderer's layout.
Nodes hold protein records (assembly, verdict, identity, single-hit flag, non-fungal-hits flag)."""

import math
from collections import Counter
from statistics import median

from mfg.common.taxonomy import EUKARYOTA, FUNGI
from mfg.common.taxonomy import review_group_of as group_of
from mfg.trees.style import BAND_DEPTH, DISPLAY_RANKS, FUNGAL_RANKS, GROUP_COLORS, folded_label, unresolved_label


## === START: Tree model === ##
class Node:
    """A taxon in the tree. Records are (assembly_id, verdict, best-hit identity, single_hit, nonfungal_hits)."""

    def __init__(self, taxid, name, group):
        self.taxid, self.name, self.group = taxid, name, group
        self.children = {}
        self.direct = []   # records of proteins called exactly at this level
        self.folded = []   # records from clades too small to draw
        self.phylum = None  # fungal close-up only: colours layer 1 of the circular tree
        self.remainder_note = "no finer call"  # cut trees: "no <rank>", as the call may be finer than the cut

    @property
    def total(self):
        """Proteins at this node and everything below it."""
        return len(self.direct) + len(self.folded) + sum(c.total for c in self.children.values())

    def sorted_children(self):
        """Children, biggest clade first."""
        return sorted(self.children.values(), key=lambda c: -c.total)


class Leaf:
    """One drawn row: a taxon, or a node's "no finer call" / "other" remainder."""

    def __init__(self, node, depth, label, records, kind):
        self.node, self.depth, self.label, self.kind = node, depth, label, kind
        self.group = node.group
        self.n = len(records)
        verdicts = Counter(r[1] for r in records)
        self.supported, self.weak = verdicts.get("supported", 0), verdicts.get("weak", 0)
        # 06's hit flags, counted over this leaf's reviewed (fungal) calls.
        self.single_hit = sum(1 for r in records if r[1] and r[3])
        self.nonfungal_hits = sum(1 for r in records if r[1] and r[4])
        self.assemblies = {r[0] for r in records}
        identities = [r[2] for r in records if r[2] is not None and not math.isnan(r[2])]
        self.median_identity = median(identities) if identities else None


def display_path(lineage, taxonomy, ranks, start=None):
    """Lineage taxa at the displayed ranks (from `start`), plus Eukaryota's direct child (unranked supergroups)."""
    if start is not None:
        lineage = lineage[lineage.index(start):]
    path, previous = [], None
    for taxid in lineage:
        if taxid == start or taxonomy.rank(taxid) in ranks or (start is None and previous == EUKARYOTA):
            path.append(taxid)
        previous = taxid
    return path


def build_tree(table, taxonomy, min_leaf_proteins, fungi_only=False, deepest=None):
    """Tree over classified proteins; returns (root, n proteins drawn).

    `table` needs taxid, lineage_ids and assembly_id; verdict,
    best_hit_identity, single_hit and nonfungal_hits are used when present
    (fungal calls reviewed by 06). `deepest` (fungal trees only) cuts the
    tree at that rank: a deeper call counts at its taxon of that rank (D55).
    """
    fungal_ranks = FUNGAL_RANKS[:FUNGAL_RANKS.index(deepest) + 1] if deepest else FUNGAL_RANKS
    root = Node(0, "root", None)
    drawn = 0
    column = lambda name, default: table[name] if name in table else [default] * len(table)
    verdicts, identities = column("verdict", ""), column("best_hit_identity", None)
    single_hits, nonfungal = column("single_hit", False), column("nonfungal_hits", False)
    for taxid, lineage, assembly_id, verdict, identity, one_hit, other_hits in zip(
            table["taxid"], table["lineage_ids"], table["assembly_id"], verdicts, identities, single_hits, nonfungal,
            strict=True):
        lineage = lineage if taxid in lineage else lineage + [taxid]
        group = group_of(taxid, lineage)
        if group not in GROUP_COLORS or (fungi_only and group != "Fungi"):
            continue
        path = (display_path(lineage, taxonomy, fungal_ranks, start=FUNGI) if fungi_only
                else display_path(lineage, taxonomy, DISPLAY_RANKS))
        node = root
        for step in path:
            if step not in node.children:
                step_lineage = taxonomy.lineage(step)
                child = Node(step, taxonomy.name(step), group_of(step, step_lineage))
                if fungi_only:
                    child.phylum = next((taxonomy.name(t) for t in step_lineage if taxonomy.rank(t) == "phylum"),
                                        None)
                if deepest:
                    child.remainder_note = f"no {deepest}"
                node.children[step] = child
            node = node.children[step]
        identity = None if identity is None or identity != identity else float(identity)
        node.direct.append((assembly_id, verdict if isinstance(verdict, str) else "", identity, bool(one_hit),
                            bool(other_hits)))
        drawn += 1
    _fold_small(root, min_leaf_proteins)
    _collapse_chains(root)
    return root, drawn


def _all_records(node):
    """Every record at or below `node`, folded ones included."""
    records = node.direct + node.folded
    for child in node.children.values():
        records = records + _all_records(child)
    return records


def _fold_small(node, min_leaf_proteins):
    """Fold clades under `min_leaf_proteins` into their parent's "other" leaf; fungal clades are never folded."""
    for key, child in list(node.children.items()):
        if child.total < min_leaf_proteins and node.taxid != 0 and child.group != "Fungi":
            node.folded.extend(_all_records(child))
            del node.children[key]
        else:
            _fold_small(child, min_leaf_proteins)


def _has_supported(records):
    """True when any record's verdict (field 1) is "supported"."""
    return any(r[1] == "supported" for r in records)


def _collapse_chains(node):
    """Skip levels with a single child and no proteins of their own.

    A chain like Varidnaviria > Bamfordvirae > Nucleocytoviricota >
    Megaviricetes adds no branching, only labels that crowd each other; the
    deepest name is kept.
    """
    for key, child in list(node.children.items()):
        while len(child.children) == 1 and not child.direct and not child.folded:
            child = next(iter(child.children.values()))
        node.children[key] = child
        _collapse_chains(child)


def leaves_of(node, depth=0):
    """Depth-first leaves, biggest clades first. A node that also has proteins
    called at its own level, or folded small clades, gets extra leaves for
    those, so every protein is counted once."""
    children = node.sorted_children()
    if not children:
        return [Leaf(node, depth, node.name, node.direct + node.folded, "taxon")]
    out = []
    for child in children:
        out.extend(leaves_of(child, depth + 1))
    if node.taxid != 0:
        if node.direct:
            out.append(Leaf(node, depth + 1, unresolved_label(node.name, node.remainder_note), node.direct,
                            "unresolved"))
        if node.folded:
            out.append(Leaf(node, depth + 1, folded_label(node.name), node.folded, "folded"))
    return out
## === END: Tree model === ##


## === START: Layout === ##
class Layout:
    """Where everything goes, in abstract units for the circular renderer and the iTOL export.

    `pos` is a leaf slot (0..n-1), an angle in the circular tree; `depth` is a tree level, a ring.
    """

    def __init__(self, root):
        self.root = root
        self.leaves = leaves_of(root)
        self.tip = max(leaf.depth for leaf in self.leaves)
        self.pos = {(id(leaf.node), leaf.label): i for i, leaf in enumerate(self.leaves)}
        # `supported`: the branch leads to at least one supported fungal call.
        self.edges = []   # (from_depth, to_depth, pos, dashed, fungal, supported)
        # `parts`: (pos, fungal, supported) per child, for colouring only part of a join.
        self.joins = []   # (depth, lo_pos, hi_pos, fungal, attach_pos, parts)
        self.clades = []  # (depth, pos, name, total, is_band, node)
        self.bands = []   # (lo_pos, hi_pos, name)
        self._walk(root, 0)

    def _walk(self, node, depth):
        """Returns (attachment pos, first leaf pos, last leaf pos) of `node`."""
        attach, span, parts = [], [], []
        for child in node.sorted_children():
            # Branches into fungal clades in the fungal colour.
            fungal = child.group == "Fungi"
            supported = _has_supported(_all_records(child))
            if child.children:
                pos, lo, hi = self._walk(child, depth + 1)
                self.edges.append((depth, depth + 1, pos, False, fungal, supported))
                is_band = depth + 1 == BAND_DEPTH and hi > lo
                if is_band:
                    self.bands.append((lo, hi, child.name))
                if depth + 1 < self.tip:
                    self.clades.append((depth + 1, pos, child.name, child.total, is_band, child))
                span.extend([lo, hi])
            else:
                pos = self.pos[(id(child), child.name)]
                self.edges.append((depth, self.tip, pos, False, fungal, supported))
                span.append(pos)
            attach.append(pos)
            parts.append((pos, fungal, supported))
        if node.taxid != 0:
            for label, records in ((unresolved_label(node.name, node.remainder_note), node.direct),
                                   (folded_label(node.name), node.folded)):
                if (id(node), label) in self.pos:
                    pos = self.pos[(id(node), label)]
                    fungal, supported = node.group == "Fungi", _has_supported(records)
                    self.edges.append((depth, self.tip, pos, True, fungal, supported))
                    attach.append(pos)
                    span.append(pos)
                    parts.append((pos, fungal, supported))
        here = sum(attach) / len(attach)
        if len(attach) > 1:
            self.joins.append((depth, min(attach), max(attach), node.group == "Fungi", here, parts))
        return here, min(span), max(span)
## === END: Layout === ##

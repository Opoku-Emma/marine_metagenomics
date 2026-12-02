"""NCBI taxdump names, ranks and lineages, the protein groups every stage reports (Eukaryotes, Bacteria, ...; D62)
and the fungal flag.
MMseqs2 lineages arrive as "131567;2759;..." taxid strings (MMSEQS_TAX_LINEAGE=2)."""

from collections import Counter
from pathlib import Path

from mfg.common.settings import load

## === START: Taxa and groups === ##
FUNGI = int(load("pipeline")["FUNGAL_TAXID"])
EUKARYOTA = 2759
BACTERIA = 2
ARCHAEA = 2157
VIRUSES = 10239

# The pipeline's groups: every eukaryotic lineage, fungi included, is "Eukaryotes" (D62).
GROUP_TAXA = (
    ("Eukaryotes", EUKARYOTA),
    ("Bacteria", BACTERIA),
    ("Archaea", ARCHAEA),
    ("Viruses", VIRUSES),
)
# 06's review and the fungal trees still split fungi out. Checked in order, so Fungi wins over Eukaryota.
REVIEW_GROUP_TAXA = (("Fungi", FUNGI), ("Other eukaryotes", EUKARYOTA)) + GROUP_TAXA[1:]
ROOT_ONLY = "Cellular organisms only"
UNCLASSIFIED = "Unclassified"
GROUPS = tuple(name for name, _ in GROUP_TAXA) + (ROOT_ONLY, UNCLASSIFIED)
REVIEW_GROUPS = tuple(name for name, _ in REVIEW_GROUP_TAXA) + (ROOT_ONLY, UNCLASSIFIED)
# Group names in per-assembly tables written before D62, mapped to today's when a summary reads them.
MERGED_GROUP = {"Fungi": "Eukaryotes", "Other eukaryotes": "Eukaryotes"}
## === END: Taxa and groups === ##


## === START: Lineage helpers === ##
def parse_lineage(text) -> list[int]:
    """An MMseqs2 lineage column ("131567;2759;...") as a list of ints; empty for missing values."""
    if not isinstance(text, str) or not text.strip():
        return []
    return [int(t) for t in text.split(";") if t]


def closure(taxid: int, lineage) -> set[int]:
    """The taxon and every ancestor in its lineage, for membership tests."""
    return set(lineage) | {taxid}


def group_of(taxid: int, lineage, anchors=GROUP_TAXA) -> str:
    """Report group of a call: the first anchor in its lineage, else root-only or unclassified."""
    if taxid == 0:
        return UNCLASSIFIED
    members = closure(taxid, lineage)
    for name, anchor in anchors:
        if anchor in members:
            return name
    return ROOT_ONLY


def review_group_of(taxid: int, lineage) -> str:
    """Group of a call with Fungi split from the other eukaryotes, as 06 and the fungal trees use it."""
    return group_of(taxid, lineage, REVIEW_GROUP_TAXA)


def is_fungal(taxid: int, lineage) -> bool:
    """The fungal flag: FUNGAL_TAXID is the call or in its lineage."""
    return FUNGI in closure(taxid, lineage)


def _dmp_rows(path):
    """Fields of a taxdump .dmp file, which separates columns with tab-pipe-tab."""
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            yield line.rstrip("\t|\n").split("\t|\t")
## === END: Lineage helpers === ##


## === START: NCBI taxdump === ##
class Taxonomy:
    """Scientific names, ranks and parents from names.dmp / nodes.dmp (and merged.dmp for renamed taxids)."""

    def __init__(self, taxdump_dir):
        taxdump_dir = Path(taxdump_dir)
        self.names = {int(r[0]): r[1] for r in _dmp_rows(taxdump_dir / "names.dmp")
                      if r[3] == "scientific name"}
        self.parents, self.ranks = {}, {}
        for r in _dmp_rows(taxdump_dir / "nodes.dmp"):
            taxid = int(r[0])
            self.parents[taxid] = int(r[1])
            self.ranks[taxid] = r[2]
        # The database's taxonomy predates this taxdump slightly; merged.dmp maps the few renamed taxids.
        merged = taxdump_dir / "merged.dmp"
        self.merged = {int(r[0]): int(r[1]) for r in _dmp_rows(merged)} if merged.exists() else {}

    def resolve(self, taxid: int) -> int:
        """Current taxid of a possibly merged one."""
        return self.merged.get(taxid, taxid)

    def name(self, taxid: int) -> str:
        """Scientific name, or "taxid N" when unknown."""
        return self.names.get(self.resolve(taxid), f"taxid {taxid}")

    def rank(self, taxid: int) -> str:
        """NCBI rank, or "unknown"."""
        return self.ranks.get(self.resolve(taxid), "unknown")

    def lineage(self, taxid: int) -> list[int]:
        """Root-to-taxon taxids (root itself left out), for taxa known only by id."""
        taxid = self.resolve(taxid)
        path = []
        while taxid in self.parents and taxid not in path:
            path.append(taxid)
            parent = self.parents[taxid]
            if parent == taxid:
                break
            taxid = parent
        return [t for t in reversed(path) if t != 1]

    def ancestor_at(self, taxid: int, rank: str) -> int | None:
        """The taxon's ancestor (or itself) at `rank`, if any."""
        for t in self.lineage(taxid):
            if self.rank(t) == rank:
                return t
        return None
## === END: NCBI taxdump === ##


## === START: Contig call === ##
def call_contig(lineages: list[set[int]], min_support: float, taxonomy: Taxonomy) -> tuple[int, float]:
    """(taxid, support) for one contig from its classified proteins' lineage sets (CAT's majority rule)."""
    counts = Counter()
    for lineage in lineages:
        counts.update(lineage)
    n = len(lineages)
    # Above 0.5 the supported taxa form one chain from the root, so the deepest is unambiguous.
    supported = [t for t, c in counts.items() if c / n > min_support]
    if not supported:
        return 0, 0.0
    deepest = max(supported, key=lambda t: len(taxonomy.lineage(t)))
    return deepest, counts[deepest] / n
## === END: Contig call === ##

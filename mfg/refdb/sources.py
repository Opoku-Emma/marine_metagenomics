"""Maps every source of the custom protein database (ProFun_Taxonomy.txt, PR2-style text lineages) to an NCBI taxid:
the table's taxid, the MMETSP header taxid, a lineage name, or the supergroup's anchor (D57). Exits 1 on any gap.

Usage: python -m mfg.refdb.sources TAX_TABLE HEADER_TAXIDS ANCHORS OUT_TSV [--fasta-sources SOURCE_COUNTS]
"""

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

from mfg.common.io import write_tsv
from mfg.common.settings import load
from mfg.common.taxonomy import EUKARYOTA, Taxonomy, _dmp_rows

## === START: Columns and name rules === ##
COLUMNS = ["source_id", "source_db", "pr2_lineage", "taxid", "ncbi_name", "ncbi_rank", "method",
           "supergroup_consistent"]
LINEAGE = ["Supergroup", "Division", "Class", "Order", "Family", "Genus", "Species"]
# Most specific first: the first level whose name NCBI knows (unambiguously) wins.
NAME_LEVELS = ["Species", "Genus", "Family", "Order", "Class", "Division"]
NAME_CLASSES = frozenset({"scientific name", "synonym", "equivalent name", "genbank synonym"})
# Taxonomy_Basis reads "NCBI taxid 5599", sometimes with a note after it.
NCBI_TAXID = re.compile(r"^NCBI taxid (\d+)")
# PR2 fills unnamed ranks with "<parent>_X", "_XX", ...; MAST clades, "-Clade-" groups, "sp."/"sp1" species and
# "Uncertain" are its labels, not taxon names, and could only hit NCBI by accident.
PLACEHOLDER = re.compile(r"_X+$|^MAST-|[-_]Clade[-_]| sp\.?\d*$|^(Uncertain|Unknown|Unclassified)$", re.IGNORECASE)
## === END: Columns and name rules === ##


## === START: Inputs === ##
def read_tax_table(path: Path) -> pd.DataFrame:
    """ProFun_Taxonomy.txt (first column an unnamed pandas index); exits on a repeated Source_ID."""
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, index_col=0)
    repeated = table.loc[table["Source_ID"].duplicated(), "Source_ID"]
    if not repeated.empty:
        sys.exit(f"ERROR: {path} lists these sources more than once: {', '.join(repeated)}")
    return table


def read_header_taxids(path: Path) -> dict[str, int]:
    """MMETSP source -> /TAXON_ID from the headers; exits when a source's proteins carry different taxids."""
    pairs = pd.read_csv(path, sep="\t", names=["source_id", "taxid"], dtype={"source_id": str, "taxid": int})
    split = pairs.loc[pairs["source_id"].duplicated(keep=False)]
    if not split.empty:
        detail = split.groupby("source_id")["taxid"].agg(lambda t: ",".join(map(str, t)))
        sys.exit("ERROR: header /TAXON_ID differs within a source: "
                 + "; ".join(f"{s} ({t})" for s, t in detail.items()))
    return {source: int(taxid) for source, taxid in zip(pairs["source_id"], pairs["taxid"])}


def read_anchors(path: Path, taxonomy: Taxonomy) -> dict[str, tuple[int, ...]]:
    """PR2 supergroup -> NCBI anchor taxids; exits when a taxid is missing from the taxdump or its name differs."""
    anchors = pd.read_csv(path, sep="\t", dtype={"pr2_supergroup": str, "ncbi_taxid": int, "ncbi_name": str})
    # A merged or renamed anchor would silently move every homonym filter, so names must match exactly.
    wrong = [f"{t} (expected {n}, taxdump has {taxonomy.names.get(t, 'no such taxid')})"
             for t, n in zip(anchors["ncbi_taxid"], anchors["ncbi_name"]) if taxonomy.names.get(t) != n]
    if wrong:
        sys.exit(f"ERROR: anchors in {path} do not match the taxdump: {'; '.join(wrong)}")
    groups = anchors.groupby("pr2_supergroup", sort=False)["ncbi_taxid"]
    return {group: tuple(int(t) for t in taxids) for group, taxids in groups}


def read_source_counts(path: Path) -> dict[str, int]:
    """Source -> protein count from the FASTA headers ("#" lines are comments)."""
    counts = pd.read_csv(path, sep="\t", names=["source_id", "proteins"], comment="#", dtype={"source_id": str})
    return dict(zip(counts["source_id"], counts["proteins"]))
## === END: Inputs === ##


## === START: Name matching === ##
def is_placeholder(name: str) -> bool:
    """True for empty cells and PR2 labels that are not taxon names."""
    return not name.strip() or bool(PLACEHOLDER.search(name))


def name_index(names_dmp: Path, wanted: set[str]) -> dict[str, set[int]]:
    """NCBI taxids per name for the wanted names only (scientific names, synonyms, equivalent and GenBank names)."""
    index: dict[str, set[int]] = {}
    for row in _dmp_rows(names_dmp):
        if row[1] in wanted and row[3] in NAME_CLASSES:
            index.setdefault(row[1], set()).add(int(row[0]))
    return index


def under_anchors(taxid: int, anchors: tuple[int, ...], taxonomy: Taxonomy) -> bool:
    """True when the taxon is one of the anchors or sits below one."""
    return bool(set(anchors) & set(taxonomy.lineage(taxid)))


def match_name(name: str, level: str, names: dict[str, set[int]], taxonomy: Taxonomy,
               anchors: tuple[int, ...]) -> int | None:
    """The one eukaryotic NCBI taxon a PR2 name points to, preferring candidates under the supergroup's anchors."""
    found = {taxonomy.resolve(t) for t in names.get(name, ())}
    found = {t for t in found if EUKARYOTA in taxonomy.lineage(t)}
    under = {t for t in found if under_anchors(t, anchors, taxonomy)}
    if len(under) == 1:
        return under.pop()
    # A binomial outside the anchors is a PR2/NCBI disagreement (Pygsuia); a genus or higher name there is more
    # likely a homonym (PR2's Sagenista vs NCBI's wasp genus), so only species may leave the anchors.
    if level == "Species" and not under and len(found) == 1:
        return found.pop()
    return None
## === END: Name matching === ##


## === START: Resolution === ##
def resolve_source(row: dict, header_taxid: int | None, taxonomy: Taxonomy, names: dict[str, set[int]],
                   anchors: tuple[int, ...]) -> dict:
    """Taxid, method and notes for one source: table taxid, header taxid, name by level, then the anchor."""
    rejected = []
    given = NCBI_TAXID.match(row["Taxonomy_Basis"])
    for method, taxid in (("table_taxid", int(given.group(1)) if given else None), ("header_taxid", header_taxid)):
        if taxid is None:
            continue
        current = taxonomy.resolve(taxid)
        if current not in taxonomy.parents:
            rejected.append(f"{method} {taxid} not in taxdump")
        # MMETSP headers hold typos (Aurantiochytrium as 87120, a Rhizopogon): a given taxid outside the
        # supergroup is not trusted; a true PR2/NCBI disagreement comes back through the species name.
        elif not under_anchors(current, anchors, taxonomy):
            rejected.append(f"{method} {taxid} ({taxonomy.name(current)}) outside {row['Supergroup']}")
        else:
            merged = str(taxid) if current != taxid else ""
            return {"taxid": current, "method": method, "level": "", "merged_from": merged, "rejected": ""}
    found = {"merged_from": "", "rejected": "; ".join(rejected)}
    for level in NAME_LEVELS:
        if is_placeholder(row[level]):
            continue
        taxid = match_name(row[level], level, names, taxonomy, anchors)
        if taxid is not None:
            return {"taxid": taxid, "method": "name", "level": f"{level}: {row[level]}", **found}
    # Several anchors (Archaeplastida, Hacrobia, ...) have no single NCBI node in common below Eukaryota.
    anchor = (anchors[0] if len(anchors) == 1 else EUKARYOTA) if anchors else None
    return {"taxid": anchor, "method": "anchor" if anchors else "unresolved", "level": "", **found}


def resolve_table(tax_table: pd.DataFrame, header_taxids: dict[str, int], taxonomy: Taxonomy,
                  names: dict[str, set[int]], anchors: dict[str, tuple[int, ...]]) -> pd.DataFrame:
    """COLUMNS plus the review notes (level, merged_from, rejected, above_genus, genus_elsewhere) per table row."""
    rows = []
    for row in tax_table.to_dict("records"):
        group_anchors = anchors.get(row["Supergroup"], ())
        hit = resolve_source(row, header_taxids.get(row["Source_ID"]), taxonomy, names, group_anchors)
        taxid = hit["taxid"]
        known = taxid is not None
        # Species without a genus in NCBI ("Pelagophyceae sp. CCMP2097") still name one organism.
        above_genus = known and not (taxonomy.ancestor_at(taxid, "genus") or taxonomy.ancestor_at(taxid, "species"))
        # A given taxid whose NCBI lineage lacks the PR2 genus: a renamed genus, or a wrong taxid to review.
        lineage_names = {taxonomy.name(t) for t in taxonomy.lineage(taxid)} if known else set()
        genus_elsewhere = hit["method"] in ("table_taxid", "header_taxid") and not is_placeholder(row["Genus"]) \
            and row["Genus"] not in lineage_names
        rows.append({
            "source_id": row["Source_ID"], "source_db": row["Source_DB"],
            "pr2_lineage": ";".join(row[level] for level in LINEAGE),
            "taxid": taxid if known else pd.NA,
            "ncbi_name": taxonomy.name(taxid) if known else "",
            "ncbi_rank": taxonomy.rank(taxid) if known else "",
            "method": hit["method"],
            "supergroup_consistent": known and under_anchors(taxid, group_anchors, taxonomy),
            "level": hit["level"], "merged_from": hit["merged_from"], "rejected": hit["rejected"],
            "above_genus": above_genus, "genus_elsewhere": genus_elsewhere,
        })
    table = pd.DataFrame(rows)
    table["taxid"] = table["taxid"].astype("Int64")
    return table
## === END: Resolution === ##


## === START: Review tables === ##
REVIEW_COLUMNS = [*COLUMNS, "level", "merged_from", "rejected", "above_genus", "genus_elsewhere", "problem"]
NO_TAXID = "no taxid (supergroup without an anchor)"


def counts(table: pd.DataFrame, column: str) -> pd.DataFrame:
    """Sources per value of one column, most common first."""
    return table[column].value_counts().rename_axis(column).reset_index(name="sources")


def write_review(table: pd.DataFrame, problems: list[str], notes: list[str], out_dir: Path) -> None:
    """source_review.tsv (every source with its review notes and problem) and source_review_notes.tsv (the run)."""
    review = table.assign(problem=table["taxid"].isna().map({True: NO_TAXID, False: ""}))
    write_tsv(review[REVIEW_COLUMNS], out_dir / "source_review.tsv")
    run = [("note", n) for n in notes] + [("problem", p) for p in problems]
    write_tsv(pd.DataFrame(run, columns=["kind", "text"]), out_dir / "source_review_notes.tsv")
## === END: Review tables === ##


## === START: Entry point === ##
def main() -> None:
    """Resolve every table row, write the review tables and OUT_TSV, and exit 1 (no OUT_TSV) on any gap or mismatch."""
    parser = argparse.ArgumentParser(description="Map the custom database's sources to NCBI taxids.")
    parser.add_argument("tax_table", type=Path)
    parser.add_argument("header_taxids", type=Path, help="source_id<TAB>taxid from MMETSP /TAXON_ID, no header")
    parser.add_argument("anchors", type=Path, help="pr2_supergroup, ncbi_taxid, ncbi_name")
    parser.add_argument("out_tsv", type=Path)
    parser.add_argument("--fasta-sources", type=Path, help="source_id<TAB>proteins from the FASTA headers")
    args = parser.parse_args()
    taxdump = Path(load("databases")["TAXDUMP_DIR"])
    taxonomy = Taxonomy(taxdump)
    anchors = read_anchors(args.anchors, taxonomy)
    tax_table = read_tax_table(args.tax_table)
    header_taxids = read_header_taxids(args.header_taxids)
    sources = set(tax_table["Source_ID"])
    stamp = taxdump / "download_date.txt"
    notes = [f"Table: {args.tax_table} ({len(tax_table):,} sources)", f"Anchors: {args.anchors}",
             f"Taxdump: {taxdump} ({stamp.read_text().strip() if stamp.exists() else 'date unknown'})",
             f"Header taxids: {len(header_taxids):,} sources"]
    problems = []
    if stray := sorted(set(header_taxids) - sources):
        problems.append(f"header taxids for sources not in the table: {', '.join(stray)}")
    if args.fasta_sources:
        in_fasta = read_source_counts(args.fasta_sources)
        notes.append(f"FASTA: {len(in_fasta):,} sources, {sum(in_fasta.values()):,} proteins; "
                     f"table sources absent from the FASTA: {', '.join(sorted(sources - set(in_fasta))) or 'none'}")
        if stray := sorted(set(in_fasta) - sources):
            problems.append(f"FASTA sources not in the table: {', '.join(stray)}")
    wanted = {row[level] for row in tax_table.to_dict("records") for level in NAME_LEVELS}
    table = resolve_table(tax_table, header_taxids, taxonomy, name_index(taxdump / "names.dmp", wanted), anchors)
    if not (unresolved := table.loc[table["taxid"].isna(), "source_id"]).empty:
        problems.append(f"{NO_TAXID}: {', '.join(unresolved)}")
    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    # Before the error exit: the review tables are what the user reads when the mapping fails.
    write_review(table, problems, notes, args.out_tsv.parent)
    print(counts(table, "method").to_string(index=False))
    print(counts(table, "ncbi_rank").to_string(index=False))
    print(f"Above genus: {int(table['above_genus'].sum())}; outside the supergroup's anchors: "
          f"{int((~table['supergroup_consistent']).sum())} (see source_review.tsv)")
    if problems:
        sys.exit("ERROR: " + "\n       ".join(problems))
    write_tsv(table[COLUMNS], args.out_tsv)
    print(f"Wrote {args.out_tsv} ({len(table):,} sources)")


if __name__ == "__main__":
    main()
## === END: Entry point === ##

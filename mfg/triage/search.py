"""Second search of the fungal calls (D22): writes the queries for 06's MMseqs2 search and summarises its hits
(counts and the best hit inside / outside the call, fungal and non-fungal) for the review.

Usage: python -m mfg.triage.search queries --triage-root T --metaeuk-root M --out-dir O
       python -m mfg.triage.search pooled-queries --assignments A --proteins P --out-dir O
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

from mfg.common.io import open_text, read_fasta
from mfg.common.taxonomy import FUNGI, parse_lineage
from mfg.triage.evidence import HIT_COLUMNS

## === START: Columns === ##
# Best hit overall, outside the called taxon, fungal outside it, and non-fungal.
SLOTS = ("best", "outside", "fungal_outside", "nonfungal")
FIELDS = ("bits", "target", "taxon", "clade", "identity", "bits_ratio")
COLUMNS = ["query_id", "n_hits", "n_fungal_hits", "n_hits_inside_call"] + \
    [f"{slot}_{field}" for slot in SLOTS for field in FIELDS]
CLADE_RANKS = ("phylum", "class", "kingdom", "superkingdom", "domain")
# Assembly ID of queries written from one pooled run (checks), which has no per-assembly split.
POOLED = "pooled"
## === END: Columns === ##


## === START: Queries === ##
def fungal_calls(assignments, wanted=None) -> dict[str, int]:
    """protein_id -> call taxid, for fungal calls (04's definition) or the IDs in `wanted`."""
    calls = {}
    with open(assignments) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            taxid, lineage = int(fields[1]), parse_lineage(fields[-1])
            if (wanted is not None and fields[0] in wanted) or \
                    (wanted is None and (taxid == FUNGI or FUNGI in lineage)):
                calls[fields[0]] = taxid
    return calls


def write_queries(jobs, out_dir) -> None:
    """queries.fasta (short IDs q0000001...) and queries.tsv from (assembly_id, protein FASTA, {protein: taxid})."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    n = 0
    with open(out_dir / "queries.fasta.tmp", "w") as fasta, open(out_dir / "queries.tsv.tmp", "w") as table:
        table.write("query_id\tassembly_id\tprotein_id\tcall_taxid\n")
        for assembly_id, proteins, calls in jobs:
            found = 0
            for header, sequence in read_fasta(proteins):
                if header in calls:
                    n += 1
                    found += 1
                    fasta.write(f">q{n:07d}\n{sequence}\n")
                    table.write(f"q{n:07d}\t{assembly_id}\t{header}\t{calls[header]}\n")
            if found != len(calls):
                sys.exit(f"ERROR: [{assembly_id}] found {found} of {len(calls)} fungal proteins in {proteins}")
    (out_dir / "queries.fasta.tmp").rename(out_dir / "queries.fasta")
    (out_dir / "queries.tsv.tmp").rename(out_dir / "queries.tsv")
    print(f"Wrote {n:,} fungal-flagged proteins as queries in {out_dir}", flush=True)


def pipeline_jobs(triage_root, metaeuk_root):
    """One query job per assembly with fungal calls in 04's output."""
    for ids_file in sorted(Path(triage_root).glob("*/taxonomic_triage/fungal_protein_ids.txt")):
        if not ids_file.stat().st_size:
            continue
        assembly_id = ids_file.parts[-3]
        calls = fungal_calls(ids_file.parent / "taxonomy_assignments.tsv", set(ids_file.read_text().split()))
        yield assembly_id, Path(metaeuk_root) / assembly_id / "metaeuk" / "predicted_proteins.fasta", calls
## === END: Queries === ##


## === START: Hit summaries === ##
def clade_name(taxonomy, taxid) -> str:
    """Phylum (or the nearest rank above it) of a taxon, for summaries."""
    if not taxid:
        return "unclassified"
    lineage = taxonomy.lineage(taxid)
    for rank in CLADE_RANKS:
        for t in reversed(lineage):
            if taxonomy.rank(t) == rank:
                return taxonomy.name(t)
    return taxonomy.name(lineage[-1]) if lineage else "unclassified"


_FUNGAL_CACHE: dict[tuple[int, int], bool] = {}


def is_fungal(taxonomy, taxid) -> bool:
    """True when taxid sits under Fungi; cached per taxonomy object."""
    key = (id(taxonomy), taxid)
    if key not in _FUNGAL_CACHE:
        _FUNGAL_CACHE[key] = bool(taxid) and FUNGI in taxonomy.lineage(taxid)
    return _FUNGAL_CACHE[key]


def best_hits(hits_path, called_taxid, taxonomy) -> pd.DataFrame:
    """One row per query: hit counts and the best hit per SLOTS category ("inside" = the call is in its lineage)."""
    lineage_cache = {}

    def lineage(taxid):
        """Taxid plus ancestors, cached."""
        if taxid not in lineage_cache:
            lineage_cache[taxid] = set(taxonomy.lineage(taxid)) | {taxid} if taxid else set()
        return lineage_cache[taxid]

    best = {}
    with open_text(hits_path) as handle:
        for line in handle:
            hit = dict(zip(HIT_COLUMNS, line.rstrip("\n").split("\t")))
            query = hit["query"]
            taxid = int(hit["taxid"]) if hit["taxid"].isdigit() else 0
            bits = float(hit["bits"])
            entry = best.setdefault(query, {"n_hits": 0, "n_fungal": 0, "n_inside": 0})
            entry["n_hits"] += 1
            fungal = is_fungal(taxonomy, taxid)
            entry["n_fungal"] += fungal
            inside = called_taxid.get(query) in lineage(taxid)
            entry["n_inside"] += inside
            slots = ["best"] + ([] if inside else ["outside"]) + ([] if fungal else ["nonfungal"]) \
                + (["fungal_outside"] if fungal and not inside else [])
            for slot in slots:
                if slot not in entry or bits > entry[slot][0]:
                    entry[slot] = (bits, taxid, hit["target"], float(hit["fident"]))

    rows = []
    for query, entry in best.items():
        row = {"query_id": query, "n_hits": entry["n_hits"], "n_fungal_hits": entry["n_fungal"],
               "n_hits_inside_call": entry["n_inside"]}
        top = entry["best"][0]
        for slot in SLOTS:
            if slot in entry:
                bits, taxid, target, identity = entry[slot]
                row.update({f"{slot}_bits": bits, f"{slot}_target": target, f"{slot}_taxon": taxonomy.name(taxid),
                            f"{slot}_clade": clade_name(taxonomy, taxid), f"{slot}_identity": identity,
                            f"{slot}_bits_ratio": round(bits / top, 3)})
        rows.append(row)
    return pd.DataFrame(rows).reindex(columns=COLUMNS)


def search_summary(search_dir, taxonomy) -> dict:
    """(assembly_id, protein_id) -> search row; empty when the search has not run (the caution is then skipped)."""
    search_dir = Path(search_dir)
    queries_tsv, hits = search_dir / "queries.tsv", search_dir / "search_hits.tsv.gz"
    if not (queries_tsv.exists() and hits.exists()):
        return {}
    queries = pd.read_csv(queries_tsv, sep="\t", dtype=str, keep_default_na=False)
    called = dict(zip(queries["query_id"], queries["call_taxid"].astype(int)))
    rows = best_hits(hits, called, taxonomy).set_index("query_id")
    summary = {}
    for query_id, assembly_id, protein_id in zip(queries["query_id"], queries["assembly_id"], queries["protein_id"]):
        summary[(assembly_id, protein_id)] = rows.loc[query_id].to_dict() if query_id in rows.index \
            else {"n_hits": 0, "n_fungal_hits": 0}
    return summary
## === END: Hit summaries === ##


## === START: Entry point === ##
def main() -> None:
    """Write second-search queries from the pipeline's 04 output or from one pooled run."""
    parser = argparse.ArgumentParser(description="Write the fungal calls as second-search queries.")
    sub = parser.add_subparsers(dest="mode", required=True)
    pipeline = sub.add_parser("queries", help="every assembly's fungal calls (06_review)")
    pipeline.add_argument("--triage-root", required=True)
    pipeline.add_argument("--metaeuk-root", required=True)
    pipeline.add_argument("--out-dir", required=True)
    pooled = sub.add_parser("pooled-queries", help="fungal calls of one pooled run (checks)")
    pooled.add_argument("--assignments", required=True)
    pooled.add_argument("--proteins", required=True)
    pooled.add_argument("--out-dir", required=True)
    args = parser.parse_args()
    if args.mode == "queries":
        write_queries(pipeline_jobs(args.triage_root, args.metaeuk_root), args.out_dir)
    else:
        write_queries([(POOLED, args.proteins, fungal_calls(args.assignments))], args.out_dir)


if __name__ == "__main__":
    main()
## === END: Entry point === ##

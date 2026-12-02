"""05's per-assembly join (D41, D47): one row per 03 protein with its eggNOG orthology (KO, GO, EC, COG, CAZy, Pfam
names), dbCAN CAZyme families after run_dbcan's overlap rule and best MEROPS hit with its class.

Usage: python -m mfg.function.summary [--finished] METAEUK_ROOT OUTPUT_ROOT ID [ID ...]
"""

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

from mfg.common.io import read_fasta
from mfg.common.settings import load

## === START: Columns === ##
SUBDIR = "functional_annotation"
# eggNOG-mapper 2.1 .emapper.annotations columns (comment and header lines are dropped before routing).
EMAPPER_COLUMNS = ["protein_id", "seed_ortholog", "evalue", "score", "eggNOG_OGs", "max_annot_lvl", "COG_category",
                   "Description", "Preferred_name", "GOs", "EC", "KEGG_ko", "KEGG_Pathway", "KEGG_Module",
                   "KEGG_Reaction", "KEGG_rclass", "BRITE", "KEGG_TC", "CAZy", "BiGG_Reaction", "PFAMs"]
CAZYME_COLUMNS = ["protein_id", "family", "hmm_length", "i_evalue", "hmm_coverage", "protein_from", "protein_to"]
PEPTIDASE_COLUMNS = ["protein_id", "merops_id", "merops_family", "pident", "length", "evalue", "bitscore",
                     "protein_length", "merops_length", "protein_from", "protein_to", "merops_from", "merops_to"]
TABLES = (("eggnog_annotations", EMAPPER_COLUMNS), ("cazymes", CAZYME_COLUMNS), ("peptidases", PEPTIDASE_COLUMNS))
KEPT = ["seed_ortholog", "max_annot_lvl", "COG_category", "Description", "Preferred_name", "KEGG_ko",
        "KEGG_Pathway", "KEGG_Module", "EC", "GOs", "CAZy", "PFAMs"]
## === END: Columns === ##


## === START: Inputs === ##
def routed(path: Path, columns: list[str]) -> pd.DataFrame:
    """A tool table without header, given its columns; empty when the tool found nothing."""
    if path.stat().st_size == 0:
        return pd.DataFrame(columns=columns)
    # quoting=3 (none): eggNOG descriptions contain stray quotes.
    return pd.read_csv(path, sep="\t", header=None, names=columns, dtype=str, keep_default_na=False, quoting=3)
## === END: Inputs === ##


## === START: dbCAN and MEROPS rules === ##
def dbcan_filter(cazy: pd.DataFrame, overlap: float) -> pd.DataFrame:
    """run_dbcan's filter_overlaps (D47): per protein, a hit overlapping the last kept one replaces it if better."""
    hits = cazy.astype({"protein_from": int, "protein_to": int, "i_evalue": float}) \
        .sort_values(["protein_id", "protein_from", "protein_to"], kind="stable")
    kept = []
    for hit in hits.itertuples(index=False):
        last = kept[-1] if kept and kept[-1].protein_id == hit.protein_id else None
        shared = min(last.protein_to, hit.protein_to) - max(last.protein_from, hit.protein_from) if last else 0
        if shared > 0 and (shared / max(1, last.protein_to - last.protein_from) > overlap
                           or shared / max(1, hit.protein_to - hit.protein_from) > overlap):
            # Equal i-Evalues keep the earlier hit, as run_dbcan does.
            if hit.i_evalue < last.i_evalue:
                kept[-1] = hit
        else:
            kept.append(hit)
    return pd.DataFrame(kept, columns=hits.columns)


def cazy_family(model: str) -> str:
    """dbCAN family of an HMM: subfamily number dropped (GH5_12 -> GH5), GT2_* Pfam variants -> GT2 (run_dbcan)."""
    return "GT2" if model.startswith("GT2_") else re.sub(r"_\d+$", "", model)


def merops_class(family: str) -> str:
    """MEROPS family letter I = protein inhibitor; every other letter (U included) is a peptidase family."""
    return "inhibitor" if family.startswith("I") else "peptidase"
## === END: dbCAN and MEROPS rules === ##


## === START: Join === ##
def summarise(proteins: list[str], tables: dict[str, pd.DataFrame], overlap: float) -> pd.DataFrame:
    """One row per protein from the three tables."""
    summary = pd.DataFrame({"protein_id": proteins})
    summary = summary.merge(tables["eggnog_annotations"][["protein_id", *KEPT]], on="protein_id", how="left")
    cazy = dbcan_filter(tables["cazymes"], overlap)
    cazy = cazy.assign(model=cazy["family"].str.removesuffix(".hmm"))
    cazy["family"] = cazy["model"].map(cazy_family)
    by_protein = cazy.groupby("protein_id")
    summary["dbcan_families"] = summary["protein_id"].map(by_protein["family"].agg(lambda f: ",".join(sorted(set(f)))))
    summary["dbcan_models"] = summary["protein_id"].map(by_protein["model"].agg(lambda m: ",".join(sorted(set(m)))))
    best = tables["peptidases"].assign(bits=lambda t: t["bitscore"].astype(float)) \
        .sort_values("bits", ascending=False).drop_duplicates("protein_id").set_index("protein_id")
    summary["merops_family"] = summary["protein_id"].map(best["merops_family"])
    summary["merops_id"] = summary["protein_id"].map(best["merops_id"])
    summary["merops_class"] = summary["merops_family"].map(merops_class, na_action="ignore")
    return summary


def join(metaeuk_root: Path, output_root: Path, assembly_id: str, overlap: float) -> None:
    """Give 05's three headerless tables their header, then write function_summary.tsv."""
    out = output_root / assembly_id / SUBDIR
    proteins = [name for name, _ in read_fasta(metaeuk_root / assembly_id / "metaeuk" / "predicted_proteins.fasta")]
    tables = {}
    for name, columns in TABLES:
        tables[name] = routed(out / f"{name}.tsv", columns)
        tables[name].to_csv(out / f"{name}.tsv", sep="\t", index=False)
    summary = summarise(proteins, tables, overlap)
    extra = set(tables["eggnog_annotations"]["protein_id"]) - set(proteins)
    if len(summary) != len(proteins) or extra:
        sys.exit(f"[{assembly_id}] ERROR: {len(summary)} rows for {len(proteins)} proteins; "
                 f"{len(extra)} annotated IDs not in 03's FASTA.")
    summary.to_csv(out / "function_summary.tsv", sep="\t", index=False)
    annotated = summary["seed_ortholog"].notna().sum()
    classes = summary["merops_class"].value_counts()
    print(f"[{assembly_id}] {len(proteins):,} proteins: eggNOG {annotated:,}, KO "
          f"{(summary['KEGG_ko'].fillna('-') != '-').sum():,}, dbCAN {summary['dbcan_families'].notna().sum():,}, "
          f"MEROPS peptidase {classes.get('peptidase', 0):,}, inhibitor {classes.get('inhibitor', 0):,}.",
          flush=True)
## === END: Join === ##


## === START: Entry point === ##
def main() -> None:
    """Join each given assembly."""
    parser = argparse.ArgumentParser(description="Join 05's tables per protein.")
    parser.add_argument("metaeuk_root", type=Path)
    parser.add_argument("output_root", type=Path)
    parser.add_argument("ids", nargs="+")
    args = parser.parse_args()
    overlap = float(load("annotation")["DBCAN_OVERLAP"])
    for assembly_id in args.ids:
        join(args.metaeuk_root, args.output_root, assembly_id, overlap)


if __name__ == "__main__":
    main()
## === END: Entry point === ##

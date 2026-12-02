"""04b's tables: EUKulele's pooled estimated-taxonomy table as one row per protein with a fungal flag (pool), then
one row per 03 protein per assembly, unhit proteins included, plus the fungal ID list (fill).

Usage: python -m mfg.eukulele.flag pool ESTIMATION POOLED_OUT
       python -m mfg.eukulele.flag fill METAEUK_ROOT OUTPUT_ROOT ID [ID ...]
"""

import argparse
import os
import sys
from pathlib import Path

import pandas as pd

from mfg.common.io import read_fasta
from mfg.common.settings import load

## === START: Columns and levels === ##
SUBDIR = "eukulele"
ASSIGNMENTS = "eukulele_assignments.tsv"
FUNGAL_IDS = "eukulele_fungal_protein_ids.txt"
COLUMNS = ["protein_id", "level", "name", "lineage", "max_score", "ambiguous", "sources", "is_fungal"]
# EUKulele's estimated-taxonomy columns (after its unnamed pandas index).
ESTIMATION_COLUMNS = {"transcript_name": "protein_id", "classification_level": "level",
                      "classification": "name", "full_classification": "lineage", "max_score": "max_score",
                      "ambiguous": "ambiguous", "database": "sources"}
# EUKulele leaves the level blank when hits passed its filters but no level reached the consensus cutoff.
UNRESOLVED = "unresolved"
# Proteins absent from EUKulele's table: no DIAMOND hit passed -e 1e-5.
NO_HIT = "no_hit"
## === END: Columns and levels === ##


## === START: Fungal rule === ##
def fungal_rule() -> tuple[str, frozenset[str]]:
    """Supergroup and fungal divisions from config/eukulele.sh (D56)."""
    settings = load("eukulele")
    return settings["EUKULELE_FUNGAL_SUPERGROUP"], frozenset(settings["EUKULELE_FUNGAL_DIVISIONS"].split(","))


def is_fungal(lineage: str, supergroup: str, divisions: frozenset[str]) -> bool:
    """True when the call reaches a fungal division; a supergroup-only Opisthokonta call could be an animal."""
    ranks = lineage.split(";") if isinstance(lineage, str) else []
    return len(ranks) > 1 and ranks[0] == supergroup and ranks[1] in divisions
## === END: Fungal rule === ##


## === START: Pooled table === ##
def read_estimation(path: Path) -> pd.DataFrame:
    """EUKulele's estimated-taxonomy table as COLUMNS, one row per protein."""
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False).rename(columns=ESTIMATION_COLUMNS)
    frame["level"] = frame["level"].replace("", UNRESOLVED)
    frame["max_score"] = pd.to_numeric(frame["max_score"])
    # EUKulele now and then reports a protein twice (1 of 47,247 in the pilot): keep the higher-scoring row.
    frame = frame.sort_values("max_score", ascending=False, kind="stable").drop_duplicates("protein_id")
    supergroup, divisions = fungal_rule()
    frame["is_fungal"] = frame["lineage"].map(lambda x: int(is_fungal(x, supergroup, divisions)))
    return frame[COLUMNS]


def table(estimation: Path, out: Path) -> None:
    """EUKulele's estimation as a headerless one-row-per-protein table; empty when nothing hit."""
    frame = read_estimation(estimation) if estimation.is_file() else pd.DataFrame(columns=COLUMNS)
    tmp = out.with_name(out.name + ".tmp")
    frame.to_csv(tmp, sep="\t", index=False, header=False)
    os.replace(tmp, out)
## === END: Pooled table === ##


## === START: Per-assembly tables === ##
def fill(metaeuk_root: Path, output_root: Path, assembly_id: str) -> None:
    """Rewrite the headerless table in 03's protein order, unhit proteins as no_hit, and write the fungal IDs."""
    out = output_root / assembly_id / SUBDIR
    routed = out / ASSIGNMENTS
    calls = pd.read_csv(routed, sep="\t", names=COLUMNS, dtype=str, keep_default_na=False) \
        if routed.stat().st_size else pd.DataFrame(columns=COLUMNS)
    proteins = [name for name, _ in read_fasta(metaeuk_root / assembly_id / "metaeuk" / "predicted_proteins.fasta")]
    unknown = set(calls["protein_id"]) - set(proteins)
    if unknown or calls["protein_id"].duplicated().any():
        sys.exit(f"[{assembly_id}] ERROR: EUKulele rows do not match 03's proteins "
                 f"({len(unknown)} unknown, {int(calls['protein_id'].duplicated().sum())} repeated).")
    table = pd.DataFrame({"protein_id": proteins}).merge(calls, on="protein_id", how="left", validate="one_to_one")
    table["level"] = table["level"].fillna(NO_HIT)
    table["is_fungal"] = table["is_fungal"].fillna("0")
    table = table.fillna("")
    tmp = routed.with_name(routed.name + ".tmp")
    table.to_csv(tmp, sep="\t", index=False)
    os.replace(tmp, routed)
    fungal = table.loc[table["is_fungal"] == "1", "protein_id"]
    (out / FUNGAL_IDS).write_text("".join(f"{p}\n" for p in fungal))
    print(f"[{assembly_id}] {len(table)} proteins: {len(calls)} with a EUKulele row, {len(fungal)} fungal.")
## === END: Per-assembly tables === ##


## === START: Entry point === ##
def main() -> None:
    """Run the table or fill step."""
    parser = argparse.ArgumentParser(description="04b's per-protein EUKulele tables.")
    steps = parser.add_subparsers(dest="step", required=True)
    raw = steps.add_parser("table", help="EUKulele's estimation -> headerless per-protein table")
    raw.add_argument("estimation", type=Path)
    raw.add_argument("out", type=Path)
    filled = steps.add_parser("fill", help="headerless rows -> one row per 03 protein, plus fungal IDs")
    filled.add_argument("metaeuk_root", type=Path)
    filled.add_argument("output_root", type=Path)
    filled.add_argument("ids", nargs="+")
    args = parser.parse_args()
    if args.step == "table":
        table(args.estimation, args.out)
    else:
        for assembly_id in args.ids:
            fill(args.metaeuk_root, args.output_root, assembly_id)


if __name__ == "__main__":
    main()
## === END: Entry point === ##

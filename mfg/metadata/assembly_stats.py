"""Per-run assembly size (01's inventory), reads mapped back to the contigs (<run>_coverage.tsv.gz) and read pairs
SPAdes assembled (<run>_spades.log.gz), one row per run in the sample metadata (D59; v1's 03b, totals only).

Usage: python -m mfg.metadata.assembly_stats --contigs-root DIR [--metadata ...csv] [--out ...tsv] [--workers N]
"""

from __future__ import annotations

import argparse
import gzip
import re
from multiprocessing import Pool
from pathlib import Path

import pandas as pd

from mfg.common import paths

## === START: One run === ##
READS_WRITTEN = re.compile(r"(\d+) reads written")
COLUMNS = ["run_accession", "contig_count", "assembly_bp", "coverage_contigs", "coverage_bp", "mapped_reads",
           "spades_read_pairs"]


def parse_log(path: Path) -> dict:
    """Read pairs SPAdes took in: the first "reads written" line of spades.log, which is the paired library."""
    with gzip.open(path, "rt", errors="replace") as handle:
        for line in handle:
            if m := READS_WRITTEN.search(line):
                return {"spades_read_pairs": int(m.group(1))}
    return {}


def parse_coverage(path: Path) -> dict:
    """Contigs, their total length and total mapped reads in the read-mapping table."""
    contigs = bp = mapped = 0
    with gzip.open(path, "rt") as handle:
        next(handle)
        for line in handle:
            _, length, reads = line.split("\t", 3)[:3]
            contigs += 1
            bp += int(length)
            mapped += int(reads)
    return {"coverage_contigs": contigs, "coverage_bp": bp, "mapped_reads": mapped}


def read_inventory(path: Path) -> dict:
    """Contig count and total length of the FASTA the pipeline ran on; unusable inputs (D6) have no inventory."""
    if not path.is_file():
        return {}
    row = pd.read_csv(path, sep="\t", usecols=["contig_count", "total_bp"]).iloc[0]
    return {"contig_count": int(row["contig_count"]), "assembly_bp": int(row["total_bp"])}


def run_stats(job: tuple[str, Path, Path]) -> dict:
    """One run's row; a run whose coverage table or log is missing keeps those columns empty."""
    run, contigs_root, inventory_root = job
    # The original directory, not the manifest's: repaired inputs (D6) carry only the FASTA.
    coverage = contigs_root / run / f"{run}_coverage.tsv.gz"
    log = contigs_root / run / f"{run}_spades.log.gz"
    row = {"run_accession": run, **read_inventory(inventory_root / run / "inventory.tsv")}
    if coverage.is_file():
        row.update(parse_coverage(coverage))
    if log.is_file():
        row.update(parse_log(log))
    return row
## === END: One run === ##


## === START: CLI === ##
def main() -> None:
    """Read every run's inventory, coverage table and SPAdes log, then write the table."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contigs-root", type=Path, required=True, help="directory of the original <run>/ outputs")
    parser.add_argument("--metadata", type=Path, default=paths.SAMPLE_METADATA)
    parser.add_argument("--inventory-root", type=Path, default=paths.stage_dir("inventory"))
    parser.add_argument("--out", type=Path, default=paths.ASSEMBLY_STATS)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()

    runs = pd.read_csv(args.metadata, usecols=["run_accession"], dtype=str)["run_accession"]
    jobs = [(run, args.contigs_root, args.inventory_root) for run in runs]
    with Pool(args.workers) as pool:
        rows = pool.map(run_stats, jobs, chunksize=20)
    # Int64 keeps the counts whole where a run has no value.
    table = pd.DataFrame(rows, columns=COLUMNS).astype(dict.fromkeys(COLUMNS[1:], "Int64"))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out, sep="\t", index=False)
    print(f"{len(table):,} runs; without inventory {table['contig_count'].isna().sum()}, "
          f"without coverage table {table['mapped_reads'].isna().sum()}, "
          f"without SPAdes read pairs {table['spades_read_pairs'].isna().sum()} -> {args.out}")


if __name__ == "__main__":
    main()
## === END: CLI === ##

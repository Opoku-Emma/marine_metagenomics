"""Rewrites the custom database FASTA for createdb + createtaxdb: each header becomes "ACC OX=taxid SOURCE_ID=src",
"|" in ACC turned into "_" so MMseqs2 keys a protein by its own ID, not the genome's (D57).

Usage: python -m mfg.refdb.fasta FASTA SOURCE_TAXIDS OUT_FASTA
"""

import argparse
import os
import re
import sys
from array import array
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

from mfg.common.settings import load

## === START: Header rules === ##
SOURCE_ID = re.compile(rb"/SOURCE_ID=(\S+)")
# UniProt's accession format: the combined database's custom IDs must never read as one.
UNIPROT_ACCESSION = re.compile(rb"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}")
## === END: Header rules === ##


## === START: Inputs === ##
def read_source_taxids(path: Path) -> dict[bytes, bytes]:
    """Source -> taxid from mfg.refdb.sources' table, as bytes for the byte-level rewrite."""
    table = pd.read_csv(path, sep="\t", usecols=["source_id", "taxid"], dtype=str, keep_default_na=False)
    return {s.encode(): t.encode() for s, t in zip(table["source_id"], table["taxid"]) if t}


def expected_records(sources_tsv: Path) -> int:
    """Total proteins the database was built from: column 2 of sources.tsv ("#" lines are comments)."""
    with open(sources_tsv) as handle:
        return sum(int(line.split("\t")[1]) for line in handle if line.strip() and not line.startswith("#"))
## === END: Inputs === ##


## === START: Rewrite === ##
def rewrite_header(line: bytes, taxids: dict[bytes, bytes]) -> tuple[bytes, bytes]:
    """(accession, new header line) for one ">" line; exits on a missing or unmapped SOURCE_ID or a UniProt-like ID."""
    accession = line[1:].split(None, 1)[0].replace(b"|", b"_")
    source = SOURCE_ID.search(line)
    if source is None or source.group(1) not in taxids:
        sys.exit(f"ERROR: no taxid for this header's SOURCE_ID: {line.decode().strip()}")
    if UNIPROT_ACCESSION.fullmatch(accession):
        sys.exit(f"ERROR: accession {accession.decode()} looks like a UniProt accession.")
    return accession, b">%s OX=%s SOURCE_ID=%s\n" % (accession, taxids[source.group(1)], source.group(1))


def duplicate_accessions(fasta: Path, hashes: array) -> list[str]:
    """Accessions that occur more than once; a second pass over the headers confirms equal hashes are equal IDs."""
    # 60.8 M IDs as Python strings would take many GB; 8-byte hashes take ~0.5 GB.
    ordered = np.sort(np.frombuffer(hashes, dtype=np.int64))
    suspects = set(ordered[1:][ordered[1:] == ordered[:-1]].tolist())
    if not suspects:
        return []
    seen = Counter()
    with open(fasta, "rb") as handle:
        for line in handle:
            if line.startswith(b">") and hash(accession := line[1:].split(None, 1)[0]) in suspects:
                seen[accession] += 1
    return sorted(a.decode() for a, n in seen.items() if n > 1)


def rewrite(fasta: Path, taxids: dict[bytes, bytes], out: Path, expected: int) -> int:
    """Stream FASTA into OUT with new headers, check count and uniqueness, then rename; returns records written."""
    tmp = out.with_name(out.name + ".tmp")
    hashes = array("q")
    try:
        with open(fasta, "rb") as source, open(tmp, "wb") as sink:
            for line in source:
                if line.startswith(b">"):
                    accession, line = rewrite_header(line, taxids)
                    # hash() is salted per process, which is fine: both passes run in this one.
                    hashes.append(hash(accession))
                sink.write(line)
        if len(hashes) != expected:
            sys.exit(f"ERROR: {fasta} holds {len(hashes):,} records; sources.tsv lists {expected:,}.")
        if repeated := duplicate_accessions(tmp, hashes):
            sys.exit(f"ERROR: {len(repeated):,} accessions occur more than once, e.g. {', '.join(repeated[:10])}")
    except BaseException:
        # A partial 30 GB rewrite is no use to anyone; the input is untouched.
        tmp.unlink(missing_ok=True)
        raise
    os.replace(tmp, out)
    return len(hashes)
## === END: Rewrite === ##


## === START: Entry point === ##
def main() -> None:
    """Rewrite the FASTA, checking the record count against $EUKULELE_DB_DIR/sources.tsv."""
    parser = argparse.ArgumentParser(description="Rewrite the custom database FASTA with OX= taxids.")
    parser.add_argument("fasta", type=Path)
    parser.add_argument("source_taxids", type=Path, help="mfg.refdb.sources' source_taxids.tsv")
    parser.add_argument("out_fasta", type=Path)
    args = parser.parse_args()
    expected = expected_records(Path(load("databases")["EUKULELE_DB_DIR"]) / "sources.tsv")
    written = rewrite(args.fasta, read_source_taxids(args.source_taxids), args.out_fasta, expected)
    print(f"Wrote {args.out_fasta}: {written:,} records, all accessions unique, every source with a taxid.")


if __name__ == "__main__":
    main()
## === END: Entry point === ##

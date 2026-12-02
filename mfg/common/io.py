"""Small file and table helpers: FASTA reading, gzip-aware text, atomic TSV writes and percentages.
Everything that used to be re-written per module in v1 (read_fasta 4x, pct 3x)."""

import gzip
import os
from collections.abc import Iterable, Iterator
from pathlib import Path

import pandas as pd


## === START: Text and FASTA === ##
def open_text(path):
    """Open a plain or .gz file for reading text."""
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_fasta(path) -> Iterator[tuple[str, str]]:
    """(first word of header, sequence) pairs; plain or gzipped."""
    header, chunks = None, []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)


def write_fasta(records: Iterable[tuple[str, str]], path) -> int:
    """Write (name, sequence) pairs atomically (via .tmp); returns the number written."""
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    n = 0
    with open(tmp, "w") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n{sequence}\n")
            n += 1
    os.replace(tmp, path)
    return n


def manifest_ids(manifest: Path) -> list[str]:
    """Assembly IDs (last path component of each line) in manifest order, blank lines skipped."""
    return [Path(line).name for line in Path(manifest).read_text().splitlines() if line]
## === END: Text and FASTA === ##


## === START: Tables === ##
def write_tsv(frame: pd.DataFrame, path, **kwargs) -> None:
    """Write a DataFrame as TSV via .tmp and rename, so a half-written table never looks finished."""
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    frame.to_csv(tmp, sep="\t", index=False, **kwargs)
    os.replace(tmp, path)


def pct(part, whole, digits: int = 1):
    """Percentage rounded to `digits`, or NA when the whole is zero."""
    return round(100 * part / whole, digits) if whole else pd.NA
## === END: Tables === ##

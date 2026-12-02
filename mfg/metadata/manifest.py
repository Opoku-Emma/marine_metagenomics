"""The pipeline's manifest: the lines of data/contigs.txt whose run has a sample type marked include = yes in
data/sample_type_inclusion.csv (D61), or a seeded random subset of them for a test run.

Usage: python -m mfg.metadata.manifest [--sample N --seed S --out data/test_contigs.txt]
"""

from __future__ import annotations

import argparse
import random
from collections import Counter
from pathlib import Path

import pandas as pd

from mfg.common import paths


## === START: Included lines === ##
def included_lines(all_lines: list[str], types: pd.DataFrame, inclusion: pd.DataFrame) -> tuple[list[str], Counter]:
    """Manifest lines whose run's sample type is included, in manifest order, and the dropped count per type."""
    if not inclusion["include"].isin(["yes", "no"]).all() or inclusion["sample_type"].duplicated().any():
        raise ValueError("the inclusion table needs one row per sample type with include = yes or no")
    type_of = dict(zip(types["run_accession"], types["sample_type"]))
    include = dict(zip(inclusion["sample_type"], inclusion["include"].eq("yes")))
    kept, dropped = [], Counter()
    for line in all_lines:
        run = Path(line).name
        # A run or type the tables do not know stops the run: guessing would silently change the input set.
        if run not in type_of:
            raise ValueError(f"{run} has no row in the sample types table")
        if type_of[run] not in include:
            raise ValueError(f"sample type {type_of[run]} has no row in the inclusion table")
        if include[type_of[run]]:
            kept.append(line)
        else:
            dropped[type_of[run]] += 1
    return kept, dropped


def write_if_changed(path: Path, lines: list[str]) -> bool:
    """Writes the manifest via .tmp unless it already holds these lines, so an unchanged manifest keeps its date."""
    text = "".join(f"{line}\n" for line in lines)
    if path.exists() and path.read_text() == text:
        return False
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text)
    tmp.replace(path)
    return True
## === END: Included lines === ##


## === START: CLI === ##
def main() -> None:
    """Write the included manifest, or a random subset of it with --sample."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", type=Path, default=paths.ALL_ASSEMBLIES, help="every assembly directory")
    parser.add_argument("--types", type=Path, default=paths.SAMPLE_TYPES)
    parser.add_argument("--inclusion", type=Path, default=paths.SAMPLE_TYPE_INCLUSION)
    parser.add_argument("--out", type=Path, default=paths.MANIFEST)
    parser.add_argument("--sample", type=int, help="write this many randomly chosen included lines instead")
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    all_lines = [line.strip() for line in args.all.read_text().splitlines() if line.strip()]
    kept, dropped = included_lines(all_lines, pd.read_csv(args.types, sep="\t", dtype=str),
                                   pd.read_csv(args.inclusion, dtype=str))
    print(f"{len(kept):,} of {len(all_lines):,} assemblies included; dropped by sample type: {dict(dropped)}")
    if args.sample is not None:
        if args.out == paths.MANIFEST:
            raise SystemExit("--sample needs its own --out; the included manifest is not a place for a subset.")
        chosen = set(random.Random(args.seed).sample(range(len(kept)), args.sample))
        kept = [line for i, line in enumerate(kept) if i in chosen]
    changed = write_if_changed(args.out, kept)
    print(f"{args.out}: {len(kept):,} lines ({'written' if changed else 'unchanged'})")


if __name__ == "__main__":
    main()
## === END: CLI === ##

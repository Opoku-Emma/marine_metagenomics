"""Join the curated R metadata (cleaned_metadata.RDS) to the ENA run metadata (sample_metadata.csv) on run and sample
accession, plus each run's basin (D50), assembly statistics (D59) and sample type (D60, from filled_metadata.csv).

Usage: python -m mfg.metadata.join [--cleaned ...RDS] [--sample ...csv] [--basins ...csv] [--assembly ...tsv]
       [--types ...csv] [--inclusion ...csv] [--out ...]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
import pyreadr

from mfg.common import paths

## === START: Keys === ##
# cleaned_metadata.RDS names -> sample_metadata.csv names.
KEY_RENAME = {"run": "run_accession", "bio_sample": "sample_accession"}
KEYS = list(KEY_RENAME.values())
# The curated coordinates, dropped where they equal ENA's (D72).
CURATED_COORDINATES = {"latitude": "lat", "longitude": "lon"}
## === END: Keys === ##


## === START: Join === ##
def read_cleaned(path: Path) -> pd.DataFrame:
    """The single data frame stored in an RDS file, with its keys renamed to the ENA column names."""
    frames = pyreadr.read_r(path)
    if len(frames) != 1:
        raise ValueError(f"{path}: expected one object, found {len(frames)}")
    return next(iter(frames.values())).rename(columns=KEY_RENAME)


def join_metadata(cleaned: pd.DataFrame, sample: pd.DataFrame) -> pd.DataFrame:
    """Inner join on run and sample accession; fails if a run is duplicated or a run's sample accession disagrees."""
    for name, frame in (("cleaned", cleaned), ("sample", sample)):
        if frame["run_accession"].duplicated().any():
            raise ValueError(f"{name} metadata has duplicated run accessions")
    # A run matched on run_accession but not sample_accession would be dropped silently by the two-key join.
    by_run = cleaned[KEYS].merge(sample[KEYS], on="run_accession", suffixes=("_cleaned", "_ena"))
    mismatched = by_run[by_run["sample_accession_cleaned"] != by_run["sample_accession_ena"]]
    if not mismatched.empty:
        raise ValueError(f"{len(mismatched)} runs have different sample accessions, e.g.\n{mismatched.head()}")
    joined = cleaned.merge(sample, on=KEYS, how="inner", suffixes=("_cleaned", "_ena"), validate="one_to_one")
    if len(joined) != len(by_run):
        raise ValueError(f"joined {len(joined)} rows, expected {len(by_run)}")
    return joined


def drop_curated_coordinates(joined: pd.DataFrame) -> pd.DataFrame:
    """Drops the curated latitude and longitude; fails if they differ from ENA's, which would lose a value."""
    for curated, ena in CURATED_COORDINATES.items():
        same = (joined[curated] == joined[ena]) | (joined[curated].isna() & joined[ena].isna())
        if not same.all():
            raise ValueError(f"{(~same).sum()} runs have a curated {curated} other than ENA's {ena}; keep both")
    return joined.drop(columns=list(CURATED_COORDINATES))


def add_basins(joined: pd.DataFrame, basins: pd.DataFrame) -> pd.DataFrame:
    """Adds the site map's region and basin per run; fails if the basin table is stale (missing run, moved site)."""
    missing = set(joined["run_accession"]) - set(basins["run_accession"])
    if missing:
        raise ValueError(f"{len(missing)} runs missing from the basin table; rerun figures/site_map.sh first")
    groups = basins.rename(columns={"lat": "lat_basins", "lon": "lon_basins"})
    out = joined.merge(groups, on="run_accession", how="left", validate="one_to_one")
    for axis in ("lat", "lon"):
        same = (out[axis] == out[f"{axis}_basins"]) | (out[axis].isna() & out[f"{axis}_basins"].isna())
        if not same.all():
            raise ValueError(f"{(~same).sum()} runs have other coordinates than the basin table; rerun "
                             "figures/site_map.sh first")
    return out.drop(columns=["lat_basins", "lon_basins"])


def add_assembly_stats(joined: pd.DataFrame, stats: pd.DataFrame) -> pd.DataFrame:
    """Adds each run's assembly size, mapped reads and the share of its reads that map back to its contigs."""
    missing = set(joined["run_accession"]) - set(stats["run_accession"])
    if missing:
        raise ValueError(f"{len(missing)} runs missing from the assembly statistics; rerun setup/assembly_stats.sh")
    columns = ["run_accession", "contig_count", "assembly_bp", "mapped_reads", "spades_read_pairs"]
    out = joined.merge(stats[columns], on="run_accession", how="left", validate="one_to_one")
    # mapped_reads counts single reads; ENA's read_count and SPAdes count pairs for a paired run.
    raw_reads = out["read_count"] * out["library_layout"].map({"PAIRED": 2, "SINGLE": 1})
    out["mapped_fraction_raw"] = (out["mapped_reads"] / raw_reads).astype(float).round(4)
    out["mapped_fraction_trimmed"] = (out["mapped_reads"] / (2 * out["spades_read_pairs"])).astype(float).round(4)
    return out


def add_sample_types(joined: pd.DataFrame, types: pd.DataFrame, inclusion: pd.DataFrame) -> pd.DataFrame:
    """Adds each run's sample type and analysis_include, true where the inclusion table says yes for its type."""
    missing = set(joined["run_accession"]) - set(types["run_accession"])
    if missing:
        raise ValueError(f"{len(missing)} runs missing from the sample types table")
    if not inclusion["include"].isin(["yes", "no"]).all() or inclusion["sample_type"].duplicated().any():
        raise ValueError("the inclusion table needs one row per sample type with include = yes or no")
    unlisted = set(types["sample_type"]) - set(inclusion["sample_type"])
    if unlisted:
        raise ValueError(f"sample types missing from the inclusion table: {sorted(unlisted)}")
    out = joined.merge(types[["run_accession", "sample_type"]], on="run_accession", how="left", validate="one_to_one")
    out["analysis_include"] = out["sample_type"].map(inclusion.set_index("sample_type")["include"].eq("yes"))
    return out
## === END: Join === ##


## === START: CLI === ##
def main() -> None:
    """Read both tables, join them, report unmatched runs and write the CSV."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cleaned", type=Path, default=paths.CLEANED_METADATA)
    parser.add_argument("--sample", type=Path, default=paths.SAMPLE_METADATA)
    parser.add_argument("--basins", type=Path, default=paths.RUN_BASINS)
    parser.add_argument("--assembly", type=Path, default=paths.ASSEMBLY_STATS)
    parser.add_argument("--types", type=Path, default=paths.FILLED_METADATA)
    parser.add_argument("--inclusion", type=Path, default=paths.SAMPLE_TYPE_INCLUSION)
    parser.add_argument("--out", type=Path, default=paths.JOINED_METADATA)
    args = parser.parse_args()

    cleaned = read_cleaned(args.cleaned)
    sample = pd.read_csv(args.sample, dtype={"run_accession": str, "sample_accession": str})
    joined = drop_curated_coordinates(join_metadata(cleaned, sample))
    joined = add_basins(joined, pd.read_csv(args.basins, dtype={"run_accession": str}))
    stats = pd.read_csv(args.assembly, sep="\t", dtype={"run_accession": str})
    joined = add_assembly_stats(joined, stats.astype(dict.fromkeys(stats.columns[1:], "Int64")))
    types = pd.read_csv(args.types, usecols=["run_accession", "sample_type"], dtype=str)
    joined = add_sample_types(joined, types, pd.read_csv(args.inclusion, dtype=str))
    print(f"analysis_include: {int(joined['analysis_include'].sum())} of {len(joined)} runs")
    # The cleaned-only runs are outside the pipeline's input set (data/README.md, Excluded runs).
    cleaned_only = (~cleaned["run_accession"].isin(joined["run_accession"])).sum()
    only_sample = len(set(sample["run_accession"]) - set(joined["run_accession"]))
    print(f"cleaned {len(cleaned)} runs, sample {len(sample)} runs, joined {len(joined)}; "
          f"unmatched: {cleaned_only} cleaned-only, {only_sample} sample-only")
    joined.to_csv(args.out, index=False)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
## === END: CLI === ##

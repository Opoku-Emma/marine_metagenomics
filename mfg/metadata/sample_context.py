"""Per-run sample context for choosing and joining ML targets (D46): normalised depth and date with provenance, in-situ
temperature, flags for runs that are not field community metagenomes, a default ml_include and a site_id.

Usage: python -m mfg.metadata.sample_context --metadata data/sample_metadata.csv --outdir data/sample_context
"""

from __future__ import annotations

import argparse
import io
import logging
import math
import re
import sys
import time
from collections.abc import Sequence
from pathlib import Path

import pandas as pd
import requests

LOGGER = logging.getLogger("sample_context")

## === START: ENA query and columns === ##
ENA_SEARCH_URL = "https://www.ebi.ac.uk/ena/portal/api/search"
ENA_BATCH_SIZE = 500
ENA_RETRIES = 3
# Run-level ENA fields; the text fields are what the flags below are matched against.
ENA_FIELDS: tuple[str, ...] = (
    "run_accession", "study_accession", "study_title", "sample_title", "experiment_title", "library_name",
    "library_selection", "depth", "temperature", "isolation_source", "environment_biome", "environment_material",
    "environmental_medium",
)
REQUIRED_METADATA_COLUMNS: tuple[str, ...] = (
    "run_accession", "sample_accession", "lat", "lon", "collection_date", "depth", "library_strategy",
    "library_source", "read_count", "base_count",
)
CONTEXT_COLUMNS: tuple[str, ...] = (
    "run_accession", "sample_accession", "study_accession", "site_id", "lat", "lon", "collection_date_iso",
    "date_precision", "depth_m", "depth_source", "depth_reference", "temperature_insitu_c", "read_count", "base_count",
    "is_fosmid", "is_cdna", "is_enrichment", "is_wga_or_clone", "is_genomic_source", "is_sediment", "exclude_reason",
    "ml_include", "study_title", "sample_title", "isolation_source", "environmental_medium",
)
## === END: ENA query and columns === ##

## === START: Text patterns === ##
# Matched case-insensitively against study_title | experiment_title | sample_title | library_name | isolation_source.
FOSMID_PATTERN = re.compile(r"\bfosmid", re.IGNORECASE)
ENRICHMENT_PATTERN = re.compile(r"\benrich|microcosm|mesocosm|incubation|\bculture\b|micro-particle", re.IGNORECASE)
SEDIMENT_PATTERN = re.compile(r"\bsediment", re.IGNORECASE)

# Depth strings: "surface", "100m", "90 m", "0 -1 m below surface", "70-146 mbsf", "24 cm".
_NUMBER = r"(\d+(?:\.\d+)?)"
_UNIT = r"(m|meters?|metres?|mbsf|mbsl|cm)?"
DEPTH_RANGE_PATTERN = re.compile(rf"{_NUMBER}\s*(?:-|to)\s*{_NUMBER}\s*{_UNIT}(?:\s*below\s+(?:sea\s+)?surface)?")
DEPTH_SINGLE_PATTERN = re.compile(rf"(?:aprox\.?|approx\.?|ca\.?)?\s*{_NUMBER}\s*{_UNIT}(?:\s*below\s+(?:sea\s+)?surface)?")
SURFACE_WORDS = frozenset({"surface", "surface water", "sea surface", "0"})
# A depth token inside a sample title, e.g. "SI072_LV_10m_DNA" or "DBO3.8 5.5m seawater".
TITLE_DEPTH_PATTERN = re.compile(r"(?:^|[_\s-])(\d{1,4}(?:\.\d+)?)\s?m(?=[_\s-]|$)")

DATE_DAY_PATTERN = re.compile(r"(\d{4}-\d{2}-\d{2})")
DATE_MONTH_PATTERN = re.compile(r"(\d{4}-\d{2})")
DATE_YEAR_PATTERN = re.compile(r"(\d{4})")
MAX_DATE_RANGE_DAYS = 31
## === END: Text patterns === ##


## === START: ENA fields === ##
def _post_ena_batch(accessions: Sequence[str]) -> pd.DataFrame:
    """ENA run fields for one batch of run accessions (strings), retried; raises after the last failure."""
    payload = {"result": "read_run", "includeAccessions": ",".join(accessions), "fields": ",".join(ENA_FIELDS),
               "format": "tsv", "limit": "0"}
    for attempt in range(1, ENA_RETRIES + 1):
        try:
            response = requests.post(ENA_SEARCH_URL, data=payload, timeout=300)
            response.raise_for_status()
            return pd.read_csv(io.StringIO(response.text), sep="\t", dtype=str)
        except requests.RequestException:
            if attempt == ENA_RETRIES:
                raise
            LOGGER.warning("ENA request failed (attempt %d/%d); retrying", attempt, ENA_RETRIES)
            time.sleep(5 * attempt)
    raise AssertionError("unreachable")


def load_or_fetch_ena(runs: Sequence[str], cache_path: Path, refresh: bool) -> pd.DataFrame:
    """ENA fields for `runs`, fetching only runs missing from the TSV cache (or all, with refresh)."""
    cached = pd.DataFrame(columns=list(ENA_FIELDS), dtype=str)
    if cache_path.exists() and not refresh:
        cached = pd.read_csv(cache_path, sep="\t", dtype=str)
    missing = sorted(set(runs) - set(cached["run_accession"]))
    if missing:
        LOGGER.info("Fetching ENA fields for %d runs (%d cached)", len(missing), len(cached))
        batches = [_post_ena_batch(missing[i:i + ENA_BATCH_SIZE]) for i in range(0, len(missing), ENA_BATCH_SIZE)]
        cached = pd.concat([cached, *batches], ignore_index=True).drop_duplicates("run_accession")
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cached.to_csv(cache_path, sep="\t", index=False)
    not_found = set(runs) - set(cached["run_accession"])
    if not_found:
        LOGGER.warning("%d runs not returned by ENA (e.g. %s)", len(not_found), sorted(not_found)[:3])
    return cached
## === END: ENA fields === ##


## === START: Parsers === ##
def _is_missing(value: object) -> bool:
    """True for None and float NaN (how pandas represents an empty cell)."""
    return value is None or (isinstance(value, float) and math.isnan(value))


def parse_depth(value: object) -> tuple[float | None, str]:
    """Free-text depth -> (metres, reference); ranges become midpoints, cm and mbsf are below the seafloor."""
    if _is_missing(value):
        return None, ""
    text = str(value).strip().lower()
    if text in SURFACE_WORDS:
        return 0.0, "below_surface"
    range_match = DEPTH_RANGE_PATTERN.fullmatch(text)
    single_match = DEPTH_SINGLE_PATTERN.fullmatch(text)
    if range_match:
        metres = (float(range_match[1]) + float(range_match[2])) / 2
        unit = range_match[3] or "m"
    elif single_match:
        metres = float(single_match[1])
        unit = single_match[2] or "m"
    else:
        return None, ""
    if unit == "cm":
        return metres / 100, "below_seafloor"
    if unit == "mbsf":
        return metres, "below_seafloor"
    return metres, "below_surface"


def depth_from_title(title: object) -> float | None:
    """Depth in metres from a sample title such as "SI072_LV_10m_DNA", if it holds exactly one depth token."""
    if _is_missing(title):
        return None
    hits = TITLE_DEPTH_PATTERN.findall(str(title))
    return float(hits[0]) if len(hits) == 1 else None


def parse_collection_date(value: object) -> tuple[str | None, str]:
    """INSDC collection date -> (ISO date, precision day/month/year/none); short ranges become their midpoint day."""
    if _is_missing(value):
        return None, "none"
    text = str(value).strip()
    if "/" in text:
        start_text, end_text = text.split("/", 1)
        start = pd.to_datetime(start_text[:10], errors="coerce")
        end = pd.to_datetime(end_text[:10], errors="coerce")
        if pd.isna(start) or pd.isna(end):
            return None, "none"
        if (end - start).days <= MAX_DATE_RANGE_DAYS:
            return (start + (end - start) / 2).strftime("%Y-%m-%d"), "day"
        # A longer range keeps only a shared year.
        return (str(start.year), "year") if start.year == end.year else (None, "none")
    for pattern, precision in ((DATE_DAY_PATTERN, "day"), (DATE_MONTH_PATTERN, "month"), (DATE_YEAR_PATTERN, "year")):
        match = pattern.match(text)
        if match:
            return match[1], precision
    return None, "none"
## === END: Parsers === ##


## === START: Context table === ##
def build_context(metadata: pd.DataFrame, ena: pd.DataFrame) -> pd.DataFrame:
    """One row per run (CONTEXT_COLUMNS): the run table joined with ENA fields, depth, date and sample-type flags."""
    absent = [c for c in REQUIRED_METADATA_COLUMNS if c not in metadata.columns]
    if absent:
        raise ValueError(f"metadata is missing columns: {absent}")

    ctx = metadata.merge(ena, on="run_accession", how="left", suffixes=("", "_ena"), validate="one_to_one")
    text = (ctx[["study_title", "experiment_title", "sample_title", "library_name", "isolation_source"]]
            .fillna("").astype(str).agg(" | ".join, axis=1))

    # Depth: the pipeline table first, then ENA's current value, then the sample title.
    depth_value = ctx["depth"].where(ctx["depth"].notna(), ctx["depth_ena"])
    parsed = depth_value.map(parse_depth)
    ctx["depth_m"] = parsed.map(lambda p: p[0])
    ctx["depth_reference"] = parsed.map(lambda p: p[1])
    ctx["depth_source"] = ctx["depth_m"].notna().map({True: "ena_depth", False: ""})
    title_depth = ctx["sample_title"].map(depth_from_title)
    use_title = ctx["depth_m"].isna() & title_depth.notna()
    ctx.loc[use_title, "depth_m"] = title_depth[use_title]
    ctx.loc[use_title, "depth_source"] = "sample_title"
    ctx.loc[use_title, "depth_reference"] = "below_surface"
    ctx["depth_m"] = pd.to_numeric(ctx["depth_m"], errors="coerce")

    dates = ctx["collection_date"].map(parse_collection_date)
    ctx["collection_date_iso"] = dates.map(lambda d: d[0])
    ctx["date_precision"] = dates.map(lambda d: d[1])
    # ENA's temperature field is in degrees Celsius per the INSDC checklists.
    ctx["temperature_insitu_c"] = pd.to_numeric(ctx["temperature"], errors="coerce")

    ctx["is_fosmid"] = text.str.contains(FOSMID_PATTERN)
    ctx["is_cdna"] = ctx["library_selection"].eq("cDNA")
    ctx["is_enrichment"] = text.str.contains(ENRICHMENT_PATTERN)
    ctx["is_wga_or_clone"] = ctx["library_strategy"].isin(["WGA", "CLONE"])
    ctx["is_genomic_source"] = ctx["library_source"].eq("GENOMIC")
    ctx["is_sediment"] = text.str.contains(SEDIMENT_PATTERN) | ctx["depth_reference"].eq("below_seafloor")

    # Sediment is a habitat, not an exclusion: drop it per target (e.g. for water-column chlorophyll).
    exclusion_flags = ("is_fosmid", "is_cdna", "is_enrichment", "is_wga_or_clone", "is_genomic_source")
    ctx["exclude_reason"] = ctx[list(exclusion_flags)].apply(
        lambda row: ";".join(flag.removeprefix("is_") for flag in exclusion_flags if row[flag]), axis=1)
    ctx["ml_include"] = ctx["exclude_reason"].eq("")
    # Site key for blocked cross-validation: identical submitted coordinates, to 3 decimals, are one site.
    ctx["site_id"] = ctx["lat"].round(3).astype(str) + "_" + ctx["lon"].round(3).astype(str)
    return ctx.loc[:, list(CONTEXT_COLUMNS)]


def coverage_summary(ctx: pd.DataFrame) -> pd.DataFrame:
    """Non-missing counts of the target-relevant columns over all runs, ml_include runs and their sites."""
    included = ctx[ctx["ml_include"]]

    def counts(name: str, mask_all: pd.Series, mask_included: pd.Series) -> dict:
        """One summary row from two boolean masks."""
        return {"column": name, "all_runs": int(mask_all.sum()), "ml_include_runs": int(mask_included.sum()),
                "ml_include_sites": int(included.loc[mask_included, "site_id"].nunique())}

    rows = [counts(c, ctx[c].notna(), included[c].notna())
            for c in ("collection_date_iso", "depth_m", "temperature_insitu_c", "study_accession")]
    rows.append(counts("date_precision=day", ctx["date_precision"].eq("day"), included["date_precision"].eq("day")))
    rows.append(counts("runs", ctx["run_accession"].notna(), included["run_accession"].notna()))
    return pd.DataFrame(rows)
## === END: Context table === ##


## === START: Entry point === ##
def main(argv: Sequence[str] | None = None) -> int:
    """Fetch (or reuse) the ENA fields, then write sample_context.tsv and coverage.tsv."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--metadata", type=Path, required=True, help="ENA run table CSV (data/sample_metadata.csv)")
    parser.add_argument("--outdir", type=Path, required=True, help="output directory")
    parser.add_argument("--refresh-ena", action="store_true", help="ignore the ENA cache and refetch")
    parser.add_argument("--log-level", default="INFO")
    args = parser.parse_args(argv)
    logging.basicConfig(level=args.log_level, format="%(asctime)s %(levelname)s %(message)s")

    metadata = pd.read_csv(args.metadata, low_memory=False)
    args.outdir.mkdir(parents=True, exist_ok=True)
    ena = load_or_fetch_ena(metadata["run_accession"].tolist(), args.outdir / "ena_run_fields.tsv", args.refresh_ena)
    ctx = build_context(metadata, ena)
    ctx.to_csv(args.outdir / "sample_context.tsv", sep="\t", index=False)
    coverage_summary(ctx).to_csv(args.outdir / "coverage.tsv", sep="\t", index=False)
    flag_columns = [c for c in ctx.columns if c.startswith("is_")]
    LOGGER.info("Flag counts: %s", ctx[flag_columns].sum().to_dict())
    LOGGER.info("ml_include: %d of %d runs", int(ctx["ml_include"].sum()), len(ctx))
    return 0


if __name__ == "__main__":
    sys.exit(main())
## === END: Entry point === ##

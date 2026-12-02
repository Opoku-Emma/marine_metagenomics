"""Run accessions from the manifest (data/srr_accessions.txt) and their ENA coordinates, collection date, platform,
library and read counts (data/sample_metadata.csv). v1 did this in 00 and 01.

Usage: python -m mfg.metadata.ena
"""

import argparse
import io

import pandas as pd
import requests

from mfg.common.paths import ALL_ASSEMBLIES, DATA, SAMPLE_METADATA

## === START: ENA query === ##
ENA_URL = "https://www.ebi.ac.uk/ena/portal/api/search"
FIELDS = ["run_accession", "sample_accession", "lat", "lon", "country", "location", "collection_date", "depth",
          "instrument_platform", "instrument_model", "library_strategy", "library_source", "library_layout",
          "read_count", "base_count"]
# Accessions per request; keeps the query string manageable.
BATCH_SIZE = 100
## === END: ENA query === ##


## === START: ENA requests === ##
def parse_tsv(text: str) -> pd.DataFrame:
    """ENA's TSV response as a DataFrame; an empty body (nothing matched) gives an empty frame."""
    if not text.strip():
        return pd.DataFrame(columns=FIELDS)
    return pd.read_csv(io.StringIO(text), sep="\t")


def fetch_batch(accessions: list[str]) -> pd.DataFrame:
    """Query ENA for one batch of run accessions."""
    query = " OR ".join(f'run_accession="{acc}"' for acc in accessions)
    resp = requests.post(ENA_URL, data={"result": "read_run", "query": query, "fields": ",".join(FIELDS),
                                        "format": "tsv", "limit": 0}, timeout=60)
    resp.raise_for_status()
    return parse_tsv(resp.text)


def fetch_metadata(accessions: list[str]) -> pd.DataFrame:
    """Metadata for all accessions in order; accessions ENA does not know stay in as empty rows."""
    accessions = list(dict.fromkeys(accessions))
    batches = [accessions[i:i + BATCH_SIZE] for i in range(0, len(accessions), BATCH_SIZE)]
    df = pd.concat([fetch_batch(b) for b in batches], ignore_index=True).drop_duplicates("run_accession")
    df = df.set_index("run_accession").reindex(accessions).rename_axis("run_accession").reset_index()
    df["lat"] = pd.to_numeric(df["lat"], errors="coerce")
    df["lon"] = pd.to_numeric(df["lon"], errors="coerce")
    return df
## === END: ENA requests === ##


## === START: Entry point === ##
def main() -> None:
    """Write the accession list from the manifest, then the ENA metadata table."""
    argparse.ArgumentParser(description=__doc__.splitlines()[0]).parse_args()
    accessions = [line.strip().split("/")[-1] for line in ALL_ASSEMBLIES.read_text().splitlines() if line.strip()]
    (DATA / "srr_accessions.txt").write_text("".join(f"{a}\n" for a in accessions))
    print(f"Querying ENA for {len(accessions)} accessions...", flush=True)
    df = fetch_metadata(accessions)
    df.to_csv(SAMPLE_METADATA, index=False)
    n_found = df[["lat", "lon"]].notna().all(axis=1).sum()
    print(f"{n_found}/{len(df)} accessions have coordinates -> {SAMPLE_METADATA}", flush=True)


if __name__ == "__main__":
    main()
## === END: Entry point === ##

#!/usr/bin/env bash

# Run metadata from the ENA Portal API (needs outbound HTTPS): data/sample_metadata.csv (D36), then the per-run sample
# context for ML targets in data/sample_context/ (D46). Usage: bash setup/fetch_sample_metadata.sh (commit data/)
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Parameters === ##
# REFRESH_ENA=1 refetches both from ENA; otherwise the existing metadata and the ENA field cache are reused.
REFRESH_ENA="${REFRESH_ENA:-0}"
CONTEXT_DIR="data/sample_context"
## === END: Parameters === ##

## === START: Run metadata === ##
# Accessions from the manifest and their coordinates, dates, platform and read counts.
if [[ ! -s data/sample_metadata.csv || "$REFRESH_ENA" == "1" ]]; then
    project_python mfg.metadata.ena
fi
## === END: Run metadata === ##

## === START: Sample context === ##
# Normalised depth and date, in-situ temperature, non-community flags, ml_include and site_id per run.
refresh=()
[[ "$REFRESH_ENA" == "1" ]] && refresh=(--refresh-ena)
project_python mfg.metadata.sample_context --metadata data/sample_metadata.csv --outdir "$CONTEXT_DIR" "${refresh[@]}"
## === END: Sample context === ##

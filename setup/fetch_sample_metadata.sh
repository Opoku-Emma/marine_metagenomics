#!/usr/bin/env bash
#SBATCH --job-name=fetch_sample_metadata
#SBATCH --partition=gz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Run metadata from the ENA Portal API (needs outbound HTTPS): data/sample_metadata.csv (D36).
# Usage: sbatch setup/fetch_sample_metadata.sh (commit data/)
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Parameters === ##
# REFRESH_ENA=1 refetches the metadata from ENA; otherwise an existing table is kept.
REFRESH_ENA="${REFRESH_ENA:-0}"
## === END: Parameters === ##

## === START: Run metadata === ##
# Accessions from the manifest and their coordinates, dates, platform and read counts.
if [[ ! -s data/sample_metadata.csv || "$REFRESH_ENA" == "1" ]]; then
    project_python mfg.metadata.ena
fi
## === END: Run metadata === ##

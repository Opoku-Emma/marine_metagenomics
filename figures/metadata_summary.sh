#!/usr/bin/env bash
#SBATCH --job-name=metadata_summary
#SBATCH --partition=gz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Summary charts of the run metadata (sample types, projects, basins, depth, temperature, variables, runs for
# modelling) with their tables, in results/metadata_summary/. Usage: sbatch figures/metadata_summary.sh
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Parameters === ##
# Sample types, filled depth and temperature, and satellite values (data/README.md); the code that made it is not here yet.
FILLED_METADATA="data/filled_metadata.csv"
## === END: Parameters === ##

## === START: Figures === ##
project_python mfg.figures.metadata_summary --filled "$FILLED_METADATA"
## === END: Figures === ##

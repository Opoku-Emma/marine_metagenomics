#!/usr/bin/env bash
#SBATCH --job-name=manuscript_numbers
#SBATCH --partition=gz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Recomputes every number the manuscript's Results quote into results/manuscript_numbers.tsv.
# Usage: sbatch figures/manuscript_numbers.sh (after 06)
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Numbers === ##
project_python mfg.figures.manuscript_numbers
## === END: Numbers === ##

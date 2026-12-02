#!/usr/bin/env bash
#SBATCH --job-name=dataset_overview
#SBATCH --partition=gz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Dataset overview (eight panels) and runs per basin and year (two panels), with their tables (D54), after 01: for
# every run, then for the included runs only (D61) in results/dataset_overview/included_runs/.
# Usage: sbatch figures/dataset_overview.sh
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Figures === ##
project_python mfg.figures.dataset_overview
project_python mfg.figures.dataset_overview --included
## === END: Figures === ##

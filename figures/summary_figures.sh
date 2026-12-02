#!/usr/bin/env bash
#SBATCH --job-name=summary_figures
#SBATCH --partition=gz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Presentation figures from 06's results: the fungal calls map, and the phyla, cautions and identity behind the calls.
# Usage: sbatch figures/summary_figures.sh (after 06)
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Figures === ##
project_python mfg.figures.summary.make_figures results/summary_figures
## === END: Figures === ##

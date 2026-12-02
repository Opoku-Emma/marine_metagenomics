#!/usr/bin/env bash
#SBATCH --job-name=pipeline_overview
#SBATCH --partition=gz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# The conceptual pipeline diagram for talks and the paper. Usage: sbatch figures/pipeline_overview.sh
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Figure === ##
project_python mfg.figures.pipeline_overview
## === END: Figure === ##

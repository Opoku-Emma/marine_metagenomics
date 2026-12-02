#!/usr/bin/env bash
#SBATCH --job-name=site_map
#SBATCH --partition=gz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Sampling-site world map coloured by ocean basin, plus the interactive HTML map (D36, D43).
# Usage: sbatch figures/site_map.sh
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Site map === ##
project_python mfg.figures.site_map
## === END: Site map === ##

#!/usr/bin/env bash
#SBATCH --job-name=ggtree_trees
#SBATCH --partition=gz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Redraws 06's pooled circular trees with R/ggtree from 06's itol/ export (same layers and arcs; D24).
# Usage: sbatch figures/ggtree_trees.sh (after 06)
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Trees === ##
activate_env "$GGTREE_PIXI_MANIFEST"
R --version | head -1
GGTREE_ITOL_ROOT="results/06_review/itol" GGTREE_OUT_ROOT="results/06_review/ggtree" Rscript mfg/R/ggtree_trees.R
## === END: Trees === ##

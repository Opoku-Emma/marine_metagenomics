#!/usr/bin/env bash

# Redraws 06's pooled circular trees with R/ggtree from 06's itol/ export (same layers and arcs; D24).
# Usage: bash figures/ggtree_trees.sh (after 06)
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Trees === ##
activate_env "$GGTREE_PIXI_MANIFEST"
R --version | head -1
GGTREE_ITOL_ROOT="results/06_review/itol" GGTREE_OUT_ROOT="results/06_review/ggtree" Rscript mfg/R/ggtree_trees.R
## === END: Trees === ##

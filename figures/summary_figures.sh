#!/usr/bin/env bash

# Presentation figures from 06's results: the fungal calls map, and the phyla, cautions and identity behind the calls.
# Usage: bash figures/summary_figures.sh (after 06)
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Figures === ##
project_python mfg.figures.summary.make_figures results/summary_figures
## === END: Figures === ##

#!/usr/bin/env bash

# Dataset overview (eight panels) and runs per basin and year (two panels), with their tables (D54), after 01: for
# every run, then for the included runs only (D61) in results/dataset_overview/included_runs/.
# Usage: bash figures/dataset_overview.sh
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Figures === ##
project_python mfg.figures.dataset_overview
project_python mfg.figures.dataset_overview --included
## === END: Figures === ##

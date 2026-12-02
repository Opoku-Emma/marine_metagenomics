#!/usr/bin/env bash

# Recomputes every number the manuscript's Results quote into results/manuscript_numbers.tsv.
# Usage: bash figures/manuscript_numbers.sh (after 06)
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Numbers === ##
project_python mfg.figures.manuscript_numbers
## === END: Numbers === ##

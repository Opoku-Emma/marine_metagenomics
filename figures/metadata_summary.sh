#!/usr/bin/env bash

# Summary charts of the run metadata (sample types, projects, basins, depth, temperature, variables, runs for
# modelling) with their tables, in results/metadata_summary/. Usage: bash figures/metadata_summary.sh
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Parameters === ##
# Sample types, filled depth and temperature, and satellite values (data/README.md); the code that made it is not here yet.
FILLED_METADATA="data/filled_metadata.csv"
## === END: Parameters === ##

## === START: Figures === ##
project_python mfg.figures.metadata_summary --filled "$FILLED_METADATA"
## === END: Figures === ##

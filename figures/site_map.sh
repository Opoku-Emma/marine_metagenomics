#!/usr/bin/env bash

# Sampling-site world map coloured by ocean basin, plus the interactive HTML map (D36, D43).
# Usage: bash figures/site_map.sh
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Site map === ##
project_python mfg.figures.site_map
## === END: Site map === ##

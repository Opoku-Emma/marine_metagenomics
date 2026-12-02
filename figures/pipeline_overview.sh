#!/usr/bin/env bash

# The conceptual pipeline diagram for talks and the paper. Usage: bash figures/pipeline_overview.sh
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Figure === ##
project_python mfg.figures.pipeline_overview
## === END: Figure === ##

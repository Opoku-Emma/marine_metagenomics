#!/usr/bin/env bash

# 04's MMseqs2 taxonomy of 03's proteins against fungi_mast_mmetsp alone: a database comparison; 04 flags (D57).
# Usage: [MANIFEST=...] [THREADS=N] bash pipeline/04d_taxonomy_custom.sh (writes output/04_taxonomy/custom/)
set -euo pipefail
TAXONOMY_SET=custom exec bash pipeline/04_taxonomy.sh

#!/usr/bin/env bash

# 04's MMseqs2 taxonomy of 03's proteins against UniProtKB + fungi_mast_mmetsp: a database comparison; 04 flags (D57).
# Usage: [MANIFEST=...] [THREADS=N] bash pipeline/04c_taxonomy_combined.sh (writes output/04_taxonomy/combined/)
set -euo pipefail
TAXONOMY_SET=combined exec bash pipeline/04_taxonomy.sh

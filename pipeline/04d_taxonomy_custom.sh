#!/usr/bin/env bash

# Reruns 04 against fungi_mast_mmetsp alone to compare databases; 04's UniProtKB flag stays the flag (D57).
# Usage: [MANIFEST=...] [THREADS=N] bash pipeline/04d_taxonomy_custom.sh (writes output/04_taxonomy/custom/)
set -euo pipefail
TAXONOMY_SET=custom exec bash pipeline/04_taxonomy.sh

#!/usr/bin/env bash

# Reruns 04 against UniProtKB + fungi_mast_mmetsp to compare databases; 04's UniProtKB flag stays the flag (D57).
# Usage: [MANIFEST=...] [THREADS=N] bash pipeline/04c_taxonomy_combined.sh (writes output/04_taxonomy/combined/)
set -euo pipefail
TAXONOMY_SET=combined exec bash pipeline/04_taxonomy.sh

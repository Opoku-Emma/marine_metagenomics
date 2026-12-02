#!/usr/bin/env bash

# Contigs, assembled bp, mapped reads and SPAdes read pairs per run, then data/joined_metadata.csv with them (D59).
# Reads <run>_coverage.tsv.gz and <run>_spades.log.gz beside each run's contigs in ASSEMBLY_ROOT.
# Usage: bash setup/assembly_stats.sh (after 01_inventory; commit results/assembly_stats/ and data/)
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Assembly statistics === ##
project_python mfg.metadata.assembly_stats --contigs-root "$ASSEMBLY_ROOT" --workers "$THREADS"
## === END: Assembly statistics === ##

## === START: Joined metadata === ##
project_python mfg.metadata.join
## === END: Joined metadata === ##

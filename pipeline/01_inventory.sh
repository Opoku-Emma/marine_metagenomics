#!/usr/bin/env bash

# Records each assembly's contig count and size range with seqkit, which also checks every input is a readable FASTA.
# Usage: [MANIFEST=...] bash pipeline/01_inventory.sh
set -euo pipefail

## === START: Settings === ##
source pipeline/lib/stage.sh
## === END: Settings === ##

## === START: Parameters === ##
OUTPUT_ROOT="output/01_inventory"
## === END: Parameters === ##

## === START: One assembly === ##
# inventory ASSEMBLY_ID ASSEMBLY_DIR: writes <id>/inventory.tsv (header + one row: contig count and length stats).
inventory() {
    local assembly_id="$1" contigs="$2/$1_contigs.fasta.gz" out="$OUTPUT_ROOT/$1"
    mkdir -p "$out"
    # seqkit's row 2 holds the stats; keep its columns 1,4-8 under the fixed inventory.tsv names (D64).
    seqkit stats --tabular "$contigs" | awk -v assembly_id="$assembly_id" 'BEGIN { OFS = "\t"
            print "assembly_id", "contigs_fasta", "contig_count", "total_bp", "min_bp", "mean_bp", "max_bp" }
        NR == 2 { print assembly_id, $1, $4, $5, $6, $7, $8 }' > "$out/inventory.tsv"
    echo "[$assembly_id] Wrote $out/inventory.tsv"
}
## === END: One assembly === ##

activate_env "$SEQKIT_PIXI_MANIFEST"
for_each_assembly inventory

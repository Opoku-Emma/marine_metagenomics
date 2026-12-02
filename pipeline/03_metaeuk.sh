#!/usr/bin/env bash

# MetaEuk protein prediction on each assembly's EukRep eukaryotic contigs against UniProtKB (D15, D34, D65).
# Usage: [MANIFEST=...] [THREADS=N] bash pipeline/03_metaeuk.sh
set -euo pipefail

## === START: Settings === ##
# From config/databases.sh: UNIPROTKB_DB.
source pipeline/lib/stage.sh
source config/databases.sh
source config/metaeuk.sh
## === END: Settings === ##

## === START: Parameters === ##
INPUT_ROOT="output/02_eukrep"
OUTPUT_ROOT="output/03_metaeuk"
## === END: Parameters === ##

## === START: One assembly === ##
# predict ASSEMBLY_ID: writes <id>/metaeuk/ (proteins, codons, genes, headers map, input_contigs.txt). Assemblies
# EukRep recorded as unclassifiable get no folder; no eukaryotic contig: status.tsv and an empty protein FASTA.
predict() {
    local assembly_id="$1" eukrep="$INPUT_ROOT/$1/eukrep" out="$OUTPUT_ROOT/$1/metaeuk" route suffix name
    rm -rf "$out"
    [[ -s "$eukrep/status.tsv" ]] && { echo "[$assembly_id] Unclassifiable in 02; skipping."; return 0; }
    mkdir -p "$out"
    cp "$eukrep/eukaryote_contig_headers.txt" "$out/input_contigs.txt"
    if [[ ! -s "$out/input_contigs.txt" ]]; then
        # input_set is always eukrep since D65; the column stays because the file's format is fixed (D44, D64).
        printf 'assembly_id\tstatus\tinput_set\n%s\tno_input_contigs\teukrep\n' "$assembly_id" > "$out/status.tsv"
        : > "$out/predicted_proteins.fasta"
        echo "[$assembly_id] No eukaryotic contigs; recorded."
        return 0
    fi
    # Contigs named by the first word of their header.
    awk '/^>/ { print $1; next } { print }' "$eukrep/eukaryotes.fasta" > "$WORK/contigs.fasta"
    echo "[$assembly_id] MetaEuk on $(grep -c '^>' "$WORK/contigs.fasta") contigs."
    metaeuk easy-predict "$WORK/contigs.fasta" "$UNIPROTKB_DB" "$WORK/pred" "$WORK/tmp" -s "$METAEUK_SENSITIVITY" \
        --split-memory-limit "$METAEUK_SPLIT_MEMORY_LIMIT" --threads "$THREADS" --remove-tmp-files 1
    # Give MetaEuk's pred.* files the fixed output names; it writes none when it predicts nothing, so write them empty.
    for route in "fas predicted_proteins.fasta" "codon.fas predicted_codons.fasta" "gff predicted_genes.gff" \
                 "headersMap.tsv headers_map.tsv"; do
        read -r suffix name <<< "$route"
        if [[ -f "$WORK/pred.$suffix" ]]; then mv "$WORK/pred.$suffix" "$out/$name"; else : > "$out/$name"; fi
    done
    write_run_parameters "$out/run_parameters.tsv" target_database "$UNIPROTKB_DB" \
        sensitivity "$METAEUK_SENSITIVITY" split_memory_limit "$METAEUK_SPLIT_MEMORY_LIMIT" threads "$THREADS" \
        input_contigs "$(wc -l < "$out/input_contigs.txt")"
    rm -rf "$WORK"/*
    echo "[$assembly_id] $(grep -c '^>' "$out/predicted_proteins.fasta" || true) proteins -> $out"
}
## === END: One assembly === ##

use_scratch
activate_env "$METAEUK_PIXI_MANIFEST"
for_each_assembly predict

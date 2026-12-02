#!/usr/bin/env bash

# MMseqs2 taxonomy of 03's proteins: fungal flag per protein, realigned hits kept (D23). 04c and 04d rerun it (D57).
# Usage: [MANIFEST=...] [THREADS=N] bash pipeline/04_taxonomy.sh (TAXONOMY_SET=combined|custom is set by 04c/04d)
set -euo pipefail

## === START: Settings === ##
# From config/databases.sh: UNIPROTKB_DB, COMBINED_DB, CUSTOM_DB; config/pipeline.sh (via stage.sh): FUNGAL_TAXID.
source pipeline/lib/stage.sh
source config/databases.sh
source config/mmseqs2.sh
## === END: Settings === ##

## === START: Parameters === ##
# One method for every database, so they compare (D57): UniProtKB by default; 04c and 04d set the others (D67).
TAXONOMY_SET="${TAXONOMY_SET:-uniprotkb}"
case "$TAXONOMY_SET" in
    uniprotkb) TAXONOMY_DB="$UNIPROTKB_DB" ;;
    combined)  TAXONOMY_DB="$COMBINED_DB" ;;
    custom)    TAXONOMY_DB="$CUSTOM_DB" ;;
    *) echo "ERROR: TAXONOMY_SET must be uniprotkb, combined or custom, not '$TAXONOMY_SET'." >&2; exit 1 ;;
esac
INPUT_ROOT="output/03_metaeuk"
OUTPUT_ROOT="output/04_taxonomy/$TAXONOMY_SET"
## === END: Parameters === ##

## === START: One assembly === ##
# assign_taxonomy ASSEMBLY_ID: writes <id>/taxonomic_triage/ with the assignments, the LCA's hits realigned against
# our proteins (2bLCA's saved alignments describe the reference protein, not ours; D23) and the fungal / other ID lists.
assign_taxonomy() {
    local assembly_id="$1" proteins="$INPUT_ROOT/$1/metaeuk/predicted_proteins.fasta"
    local out="$OUTPUT_ROOT/$1/taxonomic_triage" work="$WORK/$1"
    rm -rf "$out"
    [[ -s "$proteins" ]] || { echo "[$assembly_id] No 03 proteins; skipping."; return 0; }
    mkdir -p "$out" "$work"
    echo "[$assembly_id] Taxonomy of $(grep -c '^>' "$proteins") proteins against $TAXONOMY_DB."
    mmseqs createdb "$proteins" "$work/query_db"
    mmseqs taxonomy "$work/query_db" "$TAXONOMY_DB" "$work/taxonomy_result" "$work/tmp" \
        --tax-lineage "$MMSEQS_TAX_LINEAGE" -e "$MMSEQS_E_VALUE" -c "$MMSEQS_MIN_QUERY_COVERAGE" \
        --cov-mode "$MMSEQS_COVERAGE_MODE" --alignment-mode "$MMSEQS_ALIGNMENT_MODE" \
        --tax-output-mode "$MMSEQS_TAX_OUTPUT_MODE" --split-memory-limit "$MMSEQS_SPLIT_MEMORY_LIMIT" --threads "$THREADS"
    mmseqs createtsv "$work/query_db" "$work/taxonomy_result" "$out/taxonomy_assignments.tsv" --threads "$THREADS"
    # Realign our proteins against the LCA's hits (taxonomy_result_aln), so identity and e-value describe ours (D23).
    mmseqs align "$work/query_db" "$TAXONOMY_DB" "$work/taxonomy_result_aln" "$work/hits_realigned" \
        --alignment-mode "$MMSEQS_ALIGNMENT_MODE" -e "$MMSEQS_REALIGN_E_VALUE" --min-seq-id "$MMSEQS_REALIGN_MIN_SEQ_ID" \
        -c "$MMSEQS_REALIGN_MIN_COVERAGE" --max-accept "$MMSEQS_REALIGN_MAX_ACCEPT" --threads "$THREADS"
    mmseqs convertalis "$work/query_db" "$TAXONOMY_DB" "$work/hits_realigned" "$work/hits.tsv" \
        --format-output "$MMSEQS_HIT_COLUMNS" --threads "$THREADS"
    gzip -c < "$work/hits.tsv" > "$out/taxonomy_hits.tsv.gz"
    # Fungal when the taxid (column 2) or its lineage (last column) contains FUNGAL_TAXID.
    awk -F '\t' -v fungal="$FUNGAL_TAXID" -v fungal_out="$out/fungal_protein_ids.txt" \
        -v other_out="$out/likely_other_eukaryote_or_unclassified_protein_ids.txt" '
        BEGIN { printf "" > fungal_out; printf "" > other_out }
        { if ($2 == fungal || $NF ~ ("(^|;)" fungal "(;|$)")) print $1 > fungal_out; else print $1 > other_out }
    ' "$out/taxonomy_assignments.tsv"
    write_run_parameters "$out/run_parameters.tsv" taxonomy_database "$TAXONOMY_DB" fungal_taxid "$FUNGAL_TAXID" \
        e_value "$MMSEQS_E_VALUE" minimum_query_coverage "$MMSEQS_MIN_QUERY_COVERAGE" \
        alignment_mode "$MMSEQS_ALIGNMENT_MODE" tax_output_mode "$MMSEQS_TAX_OUTPUT_MODE" \
        hit_columns "$MMSEQS_HIT_COLUMNS" hit_alignments query_realigned \
        split_memory_limit "$MMSEQS_SPLIT_MEMORY_LIMIT"
    rm -rf "$work"
    echo "[$assembly_id] $(wc -l < "$out/fungal_protein_ids.txt") fungal-flagged proteins -> $out"
}
## === END: One assembly === ##

use_scratch
activate_env "$MMSEQS_PIXI_MANIFEST"
for_each_assembly assign_taxonomy

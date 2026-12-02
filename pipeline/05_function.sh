#!/usr/bin/env bash

# Functional annotation of 03's proteins: eggNOG-mapper orthology, dbCAN CAZymes, MEROPS peptidases (D41, D47),
# then the summary tables over the manifest.
# Usage: [MANIFEST=...] [THREADS=N] bash pipeline/05_function.sh
set -euo pipefail

## === START: Settings === ##
# From config/databases.sh: EGGNOG_DATA_DIR, EGGNOG_DB_VERSION, DBCAN_HMM, DBCAN_VERSION, MEROPS_DMND, MEROPS_VERSION.
source pipeline/lib/stage.sh
source config/databases.sh
source config/annotation.sh
## === END: Settings === ##

## === START: Parameters === ##
INPUT_ROOT="output/03_metaeuk"
OUTPUT_ROOT="output/05_function"
RESULTS_ROOT="results/05_function"
## === END: Parameters === ##

## === START: One assembly === ##
# annotate ASSEMBLY_ID: writes <id>/functional_annotation/ with the three tool tables and function_summary.tsv
# (one row per protein).
annotate() {
    local assembly_id="$1" proteins="$INPUT_ROOT/$1/metaeuk/predicted_proteins.fasta"
    local out="$OUTPUT_ROOT/$1/functional_annotation" work="$WORK/$1"
    rm -rf "$out"
    [[ -s "$proteins" ]] || { echo "[$assembly_id] No 03 proteins; skipping."; return 0; }
    mkdir -p "$out" "$work/chunks"
    echo "[$assembly_id] Annotating $(grep -c '^>' "$proteins") proteins."
    emapper.py -i "$proteins" --itype proteins -m "$EMAPPER_SEARCH_MODE" --sensmode "$EMAPPER_SENSMODE" \
        --tax_scope "$EMAPPER_TAX_SCOPE" --go_evidence "$EMAPPER_GO_EVIDENCE" --data_dir "$EGGNOG_DATA_DIR" --dbmem \
        --cpu "$THREADS" --temp_dir "$work" --output_dir "$work" -o eggnog --override
    # Round-robin chunks, one single-threaded hmmsearch each: hmmsearch threads scale poorly.
    awk -v n="$THREADS" -v dir="$work/chunks" '/^>/ { f = sprintf("%s/chunk_%03d.fasta", dir, (i++ % n) + 1) }
        { print > f }' "$proteins"
    printf '%s\n' "$work"/chunks/*.fasta | xargs -P "$THREADS" -I{} hmmsearch --cpu 1 --noali -o /dev/null \
        --domtblout {}.domtbl -E "$DBCAN_E_VALUE" --domE "$DBCAN_E_VALUE" -Z "$DBCAN_HMM_COUNT" --domZ "$DBCAN_HMM_COUNT" \
        "$DBCAN_HMM" {}
    # MEROPS: best DIAMOND hit per protein, with lengths and coordinates for a coverage filter (D47).
    diamond blastp --"$MEROPS_SENSMODE" -d "$MEROPS_DMND" -q "$proteins" -o "$work/merops.tsv" --evalue "$MEROPS_E_VALUE" \
        --max-target-seqs 1 --outfmt 6 qseqid sseqid stitle pident length evalue bitscore qlen slen qstart qend \
        sstart send --threads "$THREADS"

    # Headerless tables; mfg.function.summary adds the headers and joins them per protein.
    awk '!/^#/' "$work/eggnog.emapper.annotations" > "$out/eggnog_annotations.tsv"
    # dbCAN's rule on the domain table: i-Evalue (13) and HMM coverage (hmm to - from over HMM length).
    cat "$work"/chunks/*.domtbl | awk -v e="$DBCAN_E_VALUE" -v c="$DBCAN_MIN_HMM_COVERAGE" 'BEGIN { OFS = "\t" }
        !/^#/ { cov = ($17 - $16) / $6; if ($13 + 0 < e && cov > c) print $1, $4, $6, $13, cov, $18, $19 }' \
        > "$out/cazymes.tsv"
    # MEROPS titles are "MER0000002 S01A": ID, then family; columns as summary.py's PEPTIDASE_COLUMNS.
    awk -F '\t' 'BEGIN { OFS = "\t" } { split($3, t, " ")
        print $1, $2, t[2], $4, $5, $6, $7, $8, $9, $10, $11, $12, $13 }' "$work/merops.tsv" > "$out/peptidases.tsv"
    project_python mfg.function.summary "$INPUT_ROOT" "$OUTPUT_ROOT" "$assembly_id"
    write_run_parameters "$out/run_parameters.tsv" eggnog_data "$EGGNOG_DATA_DIR" eggnog_db_version "$EGGNOG_DB_VERSION" \
        search_mode "$EMAPPER_SEARCH_MODE" sensmode "$EMAPPER_SENSMODE" tax_scope "$EMAPPER_TAX_SCOPE" \
        go_evidence "$EMAPPER_GO_EVIDENCE" dbcan_hmm "$DBCAN_HMM" dbcan_e_value "$DBCAN_E_VALUE" \
        dbcan_min_hmm_coverage "$DBCAN_MIN_HMM_COVERAGE" merops_db "$MEROPS_DMND" merops_e_value "$MEROPS_E_VALUE" \
        dbcan_version "$DBCAN_VERSION" merops_version "$MEROPS_VERSION" dbcan_overlap "$DBCAN_OVERLAP" \
        merops_sensmode "$MEROPS_SENSMODE"
    rm -rf "$work"
}
## === END: One assembly === ##

use_scratch
activate_env "$EGGNOG_PIXI_MANIFEST"
# hmmsearch -Z/--domZ: the number of dbCAN HMMs, so E-values match hmmscan's, which dbCAN's cut-off assumes.
DBCAN_HMM_COUNT="$(grep -c '^NAME' "$DBCAN_HMM")"
for_each_assembly annotate

## === START: Summary tables === ##
project_python mfg.function.report --manifest "$MANIFEST" --output-root "$OUTPUT_ROOT" \
    --triage-root output/04_taxonomy/uniprotkb --results-root "$RESULTS_ROOT"
## === END: Summary tables === ##

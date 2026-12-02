#!/usr/bin/env bash

# Reviews 04's fungal calls against their evidence (weak/supported, filters nothing) and draws the pooled trees.
# Usage: [THREADS=N] [TREES_ONLY=1] bash pipeline/06_review.sh (TREES_ONLY: redraw the trees from the saved review)
set -euo pipefail

## === START: Settings === ##
# From config/databases.sh: UNIPROTKB_DB.
source pipeline/lib/stage.sh
source config/databases.sh
source config/mmseqs2.sh
## === END: Settings === ##

## === START: Parameters === ##
OUTPUT_ROOT="output/06_review"
SEARCH_DIR="$OUTPUT_ROOT/fungal_search"
## === END: Parameters === ##

## === START: Second search === ##
# 04's own hits always agree with its fungal call (the LCA is built from them), so a wider search with 04's e-value
# and coverage (up to 300 hits) tests it instead (D22).
# run_fungal_search QUERY_DIR TARGET_DB: writes QUERY_DIR/search_hits.tsv.gz from queries.fasta (mfg.triage.search).
run_fungal_search() {
    local query_dir="$1" target_db="$2" work="$WORK"
    if [[ ! -s "$query_dir/queries.fasta" ]]; then
        echo "No fungal-flagged proteins to search; writing an empty hit table."
        gzip -c /dev/null > "$query_dir/search_hits.tsv.gz"
        return 0
    fi
    echo "Searching $(grep -c '^>' "$query_dir/queries.fasta") fungal-flagged proteins against $target_db."
    (
        activate_env "$MMSEQS_PIXI_MANIFEST"
        mmseqs createdb "$query_dir/queries.fasta" "$work/query_db"
        mmseqs search "$work/query_db" "$target_db" "$work/result" "$work/tmp" \
            -e "$MMSEQS_E_VALUE" -c "$MMSEQS_MIN_QUERY_COVERAGE" --cov-mode "$MMSEQS_COVERAGE_MODE" \
            --alignment-mode "$MMSEQS_ALIGNMENT_MODE" -s "$MMSEQS_FUNGAL_SEARCH_SENSITIVITY" \
            --max-seqs "$MMSEQS_FUNGAL_SEARCH_MAX_SEQS" --max-accept "$MMSEQS_FUNGAL_SEARCH_MAX_ACCEPT" \
            --split-memory-limit "$MMSEQS_SPLIT_MEMORY_LIMIT" --threads "$THREADS"
        mmseqs convertalis "$work/query_db" "$target_db" "$work/result" "$work/hits.tsv" \
            --format-output "$MMSEQS_HIT_COLUMNS" --threads "$THREADS"
    )
    gzip -c "$work/hits.tsv" > "$query_dir/search_hits.tsv.gz"
    write_run_parameters "$query_dir/run_parameters.tsv" target_database "$target_db" e_value "$MMSEQS_E_VALUE" \
        minimum_query_coverage "$MMSEQS_MIN_QUERY_COVERAGE" sensitivity "$MMSEQS_FUNGAL_SEARCH_SENSITIVITY" \
        max_seqs "$MMSEQS_FUNGAL_SEARCH_MAX_SEQS" max_accept "$MMSEQS_FUNGAL_SEARCH_MAX_ACCEPT"
}
## === END: Second search === ##

## === START: Run === ##
if [[ "${TREES_ONLY:-0}" == 1 ]]; then
    project_python mfg.triage.review --trees-only
    exit 0
fi
use_scratch
rm -rf "$SEARCH_DIR"
mkdir -p "$SEARCH_DIR"
project_python mfg.triage.search queries --triage-root output/04_taxonomy/uniprotkb --metaeuk-root output/03_metaeuk \
    --out-dir "$SEARCH_DIR"
run_fungal_search "$SEARCH_DIR" "$UNIPROTKB_DB"
project_python mfg.triage.review
## === END: Run === ##

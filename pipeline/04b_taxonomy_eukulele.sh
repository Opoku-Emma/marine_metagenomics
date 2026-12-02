#!/usr/bin/env bash

# EUKulele on 03's proteins: a second-opinion taxonomy against fungi_mast_mmetsp; 04's flag stays the flag (D56).
# Usage: [MANIFEST=...] [THREADS=N] bash pipeline/04b_taxonomy_eukulele.sh
set -euo pipefail

## === START: Settings === ##
# From config/databases.sh: EUKULELE_DB_DIR, EUKULELE_REF_FASTA, EUKULELE_TAX_TABLE, EUKULELE_PROTEIN_MAP,
# EUKULELE_DIAMOND_DB.
source pipeline/lib/stage.sh
source config/databases.sh
source config/eukulele.sh
## === END: Settings === ##

## === START: Parameters === ##
INPUT_ROOT="output/03_metaeuk"
OUTPUT_ROOT="output/04_taxonomy/eukulele"
## === END: Parameters === ##

## === START: One assembly === ##
# classify ASSEMBLY_ID: writes <id>/eukulele/ with one row per 03 protein and the fungal IDs. EUKulele runs from
# inside its work folder (it writes relative paths there), so every path it gets is absolute.
classify() {
    local assembly_id="$1" proteins="$INPUT_ROOT/$1/metaeuk/predicted_proteins.fasta"
    local out="$OUTPUT_ROOT/$1/eukulele" work="$WORK/$1" db_dir version
    rm -rf "$out"
    [[ -s "$proteins" ]] || { echo "[$assembly_id] No 03 proteins; skipping."; return 0; }
    mkdir -p "$out" "$work/sample"
    db_dir="$(realpath "$EUKULELE_DB_DIR")"
    # EUKulele reads every .faa in a sample folder and names its output after the file: link the proteins as <id>.faa.
    ln -s "$(realpath "$proteins")" "$work/sample/$assembly_id.faa"
    echo "[$assembly_id] EUKulele on $(grep -c '^>' "$proteins") proteins."
    (
        cd "$work"
        EUKulele all -m "$EUKULELE_MODE" --p_ext .faa -s "$work/sample" -o "$work/output" \
            --reference_dir "$db_dir" --ref_fasta "$EUKULELE_REF_FASTA" --tax_table "$EUKULELE_TAX_TABLE" \
            --protein_map "$EUKULELE_PROTEIN_MAP" --alignment_choice "$EUKULELE_ALIGNER" \
            --filter_metric "$EUKULELE_FILTER_METRIC" --consensus_cutoff "$EUKULELE_CONSENSUS_CUTOFF" \
            --cutoff_file "$EUKULELE_CUTOFF_FILE" --CPUs "$THREADS" --scratch "$work/scratch" --no_busco
    ) 2>&1 | tee "$work/eukulele.log"
    # EUKulele can exit 0 without finishing.
    grep -q "EUKulele run complete" "$work/eukulele.log" \
        || { echo "[$assembly_id] ERROR: EUKulele did not finish; see the log above." >&2; return 1; }
    version="$(sed -n 's/^The current EUKulele version is //p' "$work/eukulele.log")"
    project_python mfg.eukulele.flag table "$work/output/taxonomy_estimation/$assembly_id-estimated-taxonomy.out" \
        "$out/eukulele_assignments.tsv"
    project_python mfg.eukulele.flag fill "$INPUT_ROOT" "$OUTPUT_ROOT" "$assembly_id"
    write_run_parameters "$out/run_parameters.tsv" eukulele_version "$version" database_dir "$EUKULELE_DB_DIR" \
        ref_fasta "$EUKULELE_REF_FASTA" tax_table "$EUKULELE_TAX_TABLE" protein_map "$EUKULELE_PROTEIN_MAP" \
        diamond_db "$EUKULELE_DIAMOND_DB" mode "$EUKULELE_MODE" aligner "$EUKULELE_ALIGNER" \
        filter_metric "$EUKULELE_FILTER_METRIC" consensus_cutoff "$EUKULELE_CONSENSUS_CUTOFF" \
        cutoff_file "$EUKULELE_CUTOFF_FILE" fungal_supergroup "$EUKULELE_FUNGAL_SUPERGROUP" \
        fungal_divisions "$EUKULELE_FUNGAL_DIVISIONS"
    rm -rf "$work"
}
## === END: One assembly === ##

# A missing database file makes EUKulele download MarRef-MMETSP instead and carry on (D56).
for file in "$EUKULELE_REF_FASTA" "$EUKULELE_TAX_TABLE" "$EUKULELE_PROTEIN_MAP" "$EUKULELE_DIAMOND_DB"; do
    [[ -s "$EUKULELE_DB_DIR/$file" ]] || { echo "ERROR: $EUKULELE_DB_DIR/$file is missing." >&2; exit 1; }
done
use_scratch
activate_env "$EUKULELE_PIXI_MANIFEST"
for_each_assembly classify

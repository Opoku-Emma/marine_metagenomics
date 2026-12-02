#!/usr/bin/env bash
#SBATCH --job-name=build_custom_mmseqs_dbs
#SBATCH --partition=gz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=48:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Builds two MMseqs2 taxonomy databases from fungi_mast_mmetsp with the reviewed source taxids: custom alone (04d) and
# UniProtKB + custom (04c) (D57). Usage: sbatch setup/build_custom_mmseqs_dbs.sh; test: SUBSET=1000 sbatch setup/build_custom_mmseqs_dbs.sh
set -euo pipefail
source pipeline/lib/stage.sh
source config/databases.sh
source pipeline/lib/mmseqs_db.sh
source config/mmseqs2.sh

## === START: Parameters === ##
# SUBSET=N builds from the first N proteins of each source type and of UniProtKB, under output/, never the real paths.
SUBSET="${SUBSET:-0}"
SOURCE_TAXIDS="results/refdb/source_taxids.tsv"
REF_FASTA="$EUKULELE_DB_DIR/$EUKULELE_REF_FASTA"
TAX_TABLE="$EUKULELE_DB_DIR/$EUKULELE_TAX_TABLE"
SUBSET_ROOT="output/refdb/subset_build"
if (( SUBSET > 0 )); then
    BUILD_CUSTOM_DB="$SUBSET_ROOT/fungi_mast_mmetsp/fungi_mast_mmetsp"
    BUILD_COMBINED_DB="$SUBSET_ROOT/uniprotkb_fungi_mast_mmetsp/UniProtKB_fungi_mast_mmetsp"
else
    BUILD_CUSTOM_DB="$CUSTOM_DB"
    BUILD_COMBINED_DB="$COMBINED_DB"
fi
# Temporary files run to several hundred GB, more than node-local scratch holds.
CUSTOM_TMP="$(dirname "$BUILD_CUSTOM_DB")/tmp"
COMBINED_TMP="$(dirname "$BUILD_COMBINED_DB")/tmp"
CUSTOM_FASTA="$CUSTOM_TMP/custom_ox.fasta"
UNIPROT_FASTA="$COMBINED_TMP/uniprot.fasta"
## === END: Parameters === ##

## === START: Helpers === ##
# is_complete DB: build_info.txt is written last, so with the taxonomy files it marks a finished database.
is_complete() {
    [[ -e "${1}_taxonomy" && -e "${1}_mapping" && -s "$(dirname "$1")/build_info.txt" ]]
}

# clear_partial DB: an unfinished build's own files; createtaxdb would silently keep a stale _mapping or _taxonomy.
clear_partial() {
    if [[ "$(realpath -m "$1")" == "$(realpath -m "$UNIPROTKB_DB_DIR")"/* ]]; then
        echo "ERROR: refusing to clear $1: UniProtKB $UNIPROT_RELEASE is irreplaceable (D26)." >&2
        exit 1
    fi
    rm -f "$1" "$1".* "$1"_*
}

# first_per_source N FASTA OUT: the first N records of each source_db, by the headers' SOURCE_ID=.
first_per_source() {
    awk -F '\t' -v n="$1" '
        NR == FNR { if (FNR == 1) { for (i = 1; i <= NF; i++) col[$i] = i; next }
                    type[$col["source_id"]] = $col["source_db"]; next }
        /^>/ { match($0, / SOURCE_ID=[^ ]+/); keep = (seen[type[substr($0, RSTART + 11, RLENGTH - 11)]]++ < n) }
        keep' "$SOURCE_TAXIDS" "$2" > "$3.tmp"
    mv "$3.tmp" "$3"
}

# write_build_info DB UNIPROT_RELEASE INPUT...: provenance beside the database; written last, it is the done marker.
write_build_info() {
    local db="$1" release="$2" info
    info="$(dirname "$1")/build_info.txt"
    shift 2
    {
        printf 'database\t%s\n' "$db"
        printf 'built\t%s\n' "$(date -u '+%Y-%m-%d %H:%M UTC')"
        printf 'subset_per_source\t%s\n' "$SUBSET"
        printf 'entries\t%s\n' "$(wc -l < "$db.index")"
        printf 'mmseqs_version\t%s\n' "$(mmseqs version)"
        printf 'uniprot_release\t%s\n' "$release"
        printf 'taxdump\t%s\n' "$(< "$TAXDUMP_DIR/download_date.txt")"
        printf 'tax_table_md5\t%s\n' "$(md5sum < "$TAX_TABLE" | cut -d ' ' -f 1)"
        printf 'source_taxids_md5\t%s\n' "$(md5sum < "$SOURCE_TAXIDS" | cut -d ' ' -f 1)"
        stat -c $'input\t%n\t%s bytes\t%y' "$@"
    } > "$info.tmp"
    mv "$info.tmp" "$info"
}
## === END: Helpers === ##

## === START: Build one database === ##
# build_taxdb DB EXPECTED_ENTRIES FASTA...: createdb --gpu 0 + createtaxdb on the OX= headers, as build_uniprotkb.sh
# does (D16), with the same NCBI taxdump the source taxids were resolved against.
build_taxdb() {
    local db="$1" expected="$2" tmp entries distinct mapped
    tmp="$(dirname "$db")/tmp"
    shift 2
    clear_partial "$db"
    echo "Creating $db (standard layout, --gpu $MMSEQS_CREATEDB_GPU) from $*"
    mmseqs createdb "$@" "$db" --gpu "$MMSEQS_CREATEDB_GPU"
    entries="$(wc -l < "$db.index")"
    (( entries == expected )) || { echo "ERROR: $db has $entries entries, expected $expected." >&2; exit 1; }

    # createtaxdb maps by accession, so two entries sharing one would silently share a taxid.
    distinct="$(cut -f 2 "$db.lookup" | LC_ALL=C sort -u -S 16G --parallel "$THREADS" -T "$tmp" | wc -l)"
    (( distinct == entries )) || { echo "ERROR: $db has $((entries - distinct)) duplicate accessions." >&2; exit 1; }

    ox_taxid_mapping "$db" "$tmp/taxid_mapping.tsv"
    mmseqs createtaxdb "$db" "$tmp/taxonomy" --ncbi-tax-dump "$TAXDUMP_DIR" \
        --tax-mapping-file "$tmp/taxid_mapping.tsv" --threads "$THREADS"
    check_standard_dbtype "$db"
    # A missing OX= or an accession the .lookup keys differently would leave the entry without a taxid.
    mapped="$(wc -l < "${db}_mapping")"
    (( mapped == entries )) || { echo "ERROR: $db: $mapped of $entries entries have a taxid." >&2; exit 1; }
}
## === END: Build one database === ##

## === START: Guards === ##
# Only the source table reviewed with source_review.tsv beside it is used; this job never regenerates it.
[[ -s "$SOURCE_TAXIDS" ]] || { echo "ERROR: $SOURCE_TAXIDS is missing; run and review mfg.refdb.sources first." >&2; exit 1; }
if is_complete "$BUILD_CUSTOM_DB" && is_complete "$BUILD_COMBINED_DB"; then
    echo "Both databases already built: $BUILD_CUSTOM_DB, $BUILD_COMBINED_DB; skipping."
    exit 0
fi
mkdir -p "$CUSTOM_TMP" "$COMBINED_TMP"
activate_env "$MMSEQS_PIXI_MANIFEST"
echo "MMseqs2 version: $(mmseqs version); subset per source: $SUBSET"
## === END: Guards === ##

## === START: Input FASTAs === ##
# Custom headers become ">accession OX=taxid SOURCE_ID=source" without "|": MMseqs2 keeps a jgi|... word whole while
# the OX= mapping takes its second field. UniProtKB's own headers keep OX= (its source FASTA is gone; D26).
if (( SUBSET > 0 )); then
    full="$SUBSET_ROOT/custom_ox_full.fasta"
    [[ -s "$full" && ! "$SOURCE_TAXIDS" -nt "$full" ]] || project_python mfg.refdb.fasta "$REF_FASTA" "$SOURCE_TAXIDS" "$full"
    first_per_source "$SUBSET" "$full" "$CUSTOM_FASTA"
    head -n "$SUBSET" "$UNIPROTKB_DB.index" | cut -f 1 > "$COMBINED_TMP/uniprot_keys.txt"
    rm -f "$COMBINED_TMP"/uniprot_subset*
    mmseqs createsubdb "$COMBINED_TMP/uniprot_keys.txt" "$UNIPROTKB_DB" "$COMBINED_TMP/uniprot_subset" --subdb-mode 0
    uniprot_source="$COMBINED_TMP/uniprot_subset"
    rm -f "$UNIPROT_FASTA"
else
    if [[ ! -s "$CUSTOM_FASTA" || "$SOURCE_TAXIDS" -nt "$CUSTOM_FASTA" ]]; then
        project_python mfg.refdb.fasta "$REF_FASTA" "$SOURCE_TAXIDS" "$CUSTOM_FASTA"
    fi
    uniprot_source="$UNIPROTKB_DB"
fi
n_custom="$(grep -c '^>' "$CUSTOM_FASTA")"
n_uniprot="$(wc -l < "$uniprot_source.index")"
echo "Custom proteins: $n_custom; UniProtKB entries: $n_uniprot"
## === END: Input FASTAs === ##

## === START: Custom alone (04d) === ##
if is_complete "$BUILD_CUSTOM_DB"; then
    echo "Custom database already built: $BUILD_CUSTOM_DB; skipping."
else
    build_taxdb "$BUILD_CUSTOM_DB" "$n_custom" "$CUSTOM_FASTA"
    write_build_info "$BUILD_CUSTOM_DB" none "$REF_FASTA" "$TAX_TABLE" "$SOURCE_TAXIDS" "$TAXDUMP_DIR"/*.dmp
    echo "Custom database complete: $BUILD_CUSTOM_DB"
fi
## === END: Custom alone (04d) === ##

## === START: UniProtKB + custom (04c) === ##
# UniProtKB is only read here; the combined database is a new one in its own directory.
if is_complete "$BUILD_COMBINED_DB"; then
    echo "Combined database already built: $BUILD_COMBINED_DB; skipping."
else
    if [[ ! -s "$UNIPROT_FASTA" ]]; then
        echo "Writing UniProtKB back to FASTA from $uniprot_source"
        mmseqs convert2fasta "$uniprot_source" "$UNIPROT_FASTA.tmp"
        mv "$UNIPROT_FASTA.tmp" "$UNIPROT_FASTA"
    fi
    build_taxdb "$BUILD_COMBINED_DB" "$((n_uniprot + n_custom))" "$UNIPROT_FASTA" "$CUSTOM_FASTA"
    write_build_info "$BUILD_COMBINED_DB" "$UNIPROT_RELEASE" "$UNIPROTKB_DB" "${UNIPROTKB_DB}_h" "$REF_FASTA" \
        "$TAX_TABLE" "$SOURCE_TAXIDS" "$TAXDUMP_DIR"/*.dmp
    echo "Combined database complete: $BUILD_COMBINED_DB"
fi
## === END: UniProtKB + custom (04c) === ##

## === START: Subset self-search === ##
# A few custom proteins against each subset database with 04's settings: each should come back at its OX= taxid,
# or above it only where the subset holds a near-identical relative.
if (( SUBSET > 0 )); then
    search_root="$SUBSET_ROOT/self_search"
    rm -rf "$search_root"
    mkdir -p "$search_root"
    first_per_source 3 "$CUSTOM_FASTA" "$search_root/query.fasta"
    mmseqs createdb "$search_root/query.fasta" "$search_root/query_db"
    for db in "$BUILD_CUSTOM_DB" "$BUILD_COMBINED_DB"; do
        work="$search_root/$(basename "$db")"
        mkdir -p "$work"
        mmseqs taxonomy "$search_root/query_db" "$db" "$work/taxonomy_result" "$work/tmp" \
            --tax-lineage "$MMSEQS_TAX_LINEAGE" -e "$MMSEQS_E_VALUE" -c "$MMSEQS_MIN_QUERY_COVERAGE" \
            --cov-mode "$MMSEQS_COVERAGE_MODE" --alignment-mode "$MMSEQS_ALIGNMENT_MODE" \
            --tax-output-mode "$MMSEQS_TAX_OUTPUT_MODE" --split-memory-limit "$MMSEQS_SPLIT_MEMORY_LIMIT" \
            --threads "$THREADS"
        mmseqs createtsv "$search_root/query_db" "$work/taxonomy_result" "$work/assignments.tsv" --threads "$THREADS"
        echo "== Self-search against $db =="
        awk -F '\t' '
            NR == FNR { if (/^>/) { split(substr($0, 2), w, " "); match($0, / OX=[0-9]+/)
                        ox[w[1]] = substr($0, RSTART + 4, RLENGTH - 4); match($0, / SOURCE_ID=[^ ]+/)
                        src[w[1]] = substr($0, RSTART + 11, RLENGTH - 11) }; next }
            FNR == 1 { print "accession\tsource_id\texpected_taxid\tassigned_taxid\trank\tname\tsame" }
            { print $1 "\t" src[$1] "\t" ox[$1] "\t" $2 "\t" $3 "\t" $4 "\t" ($2 == ox[$1] ? "yes" : "no") }
        ' "$search_root/query.fasta" "$work/assignments.tsv"
    done
fi
## === END: Subset self-search === ##

## === START: Clean up === ##
rm -rf "$CUSTOM_TMP" "$COMBINED_TMP"
echo "Done: $BUILD_CUSTOM_DB and $BUILD_COMBINED_DB"
## === END: Clean up === ##

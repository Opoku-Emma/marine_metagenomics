#!/usr/bin/env bash
#SBATCH --job-name=build_uniprotkb
#SBATCH --partition=gz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=72:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Builds the shared UniProtKB (Swiss-Prot + TrEMBL) MMseqs2 database with taxonomy for 03, 04 and 06, pinned to
# UNIPROT_RELEASE (D26), and fetches the NCBI taxdump the review reads. Usage: sbatch setup/build_uniprotkb.sh
set -euo pipefail
source pipeline/lib/stage.sh
source config/databases.sh
source pipeline/lib/mmseqs_db.sh
source config/mmseqs2.sh

## === START: Parameters === ##
# Temporary files run to several hundred GB, so they sit beside the database rather than in TMPDIR.
TMP_DIR="$UNIPROTKB_DB_DIR/tmp"

# reldate.txt starts "UniProt Knowledgebase Release 2026_03 consists of:".
release_of() {
    awk 'NR == 1 { for (i = 1; i < NF; i++) if ($i == "Release") { print $(i + 1); exit } }' "$1"
}
## === END: Parameters === ##

## === START: NCBI taxdump === ##
# Names and ranks for the review; a download a few days off the database build is fine.
if [[ ! -s "$TAXDUMP_DIR/names.dmp" || ! -s "$TAXDUMP_DIR/nodes.dmp" ]]; then
    echo "Downloading the NCBI taxdump into $TAXDUMP_DIR"
    mkdir -p "$TAXDUMP_DIR"
    curl -fsS --retry 5 -o "$TAXDUMP_DIR/taxdump.tar.gz" "$TAXDUMP_URL"
    tar -xzf "$TAXDUMP_DIR/taxdump.tar.gz" -C "$TAXDUMP_DIR" names.dmp nodes.dmp merged.dmp
    rm -f "$TAXDUMP_DIR/taxdump.tar.gz"
    date -u '+downloaded %Y-%m-%d %H:%M UTC from '"$TAXDUMP_URL" > "$TAXDUMP_DIR/download_date.txt"
fi
cat "$TAXDUMP_DIR/download_date.txt" 2>/dev/null || true
## === END: NCBI taxdump === ##

## === START: Existing build and release pin === ##
# A finished build (taxonomy mapping present) must match UNIPROT_RELEASE; so must the release UniProt serves now.
if [[ -e "${UNIPROTKB_DB}_taxonomy" && -e "${UNIPROTKB_DB}_mapping" ]]; then
    built="$( [[ -s "$UNIPROT_RELEASE_FILE" ]] && release_of "$UNIPROT_RELEASE_FILE" || echo unknown)"
    if [[ "$built" != "$UNIPROT_RELEASE" ]]; then
        echo "ERROR: $UNIPROTKB_DB was built from release $built, not UNIPROT_RELEASE=$UNIPROT_RELEASE." >&2
        exit 1
    fi
    echo "UniProtKB release $built already built at $UNIPROTKB_DB; skipping."
    exit 0
fi
mkdir -p "$UNIPROTKB_DB_DIR" "$TMP_DIR"
activate_env "$MMSEQS_PIXI_MANIFEST"
echo "MMseqs2 version: $(mmseqs version)"
curl -fsS "$UNIPROT_URL/reldate.txt" > "$UNIPROT_RELEASE_FILE.tmp"
cat "$UNIPROT_RELEASE_FILE.tmp"
current="$(release_of "$UNIPROT_RELEASE_FILE.tmp")"
if [[ "$current" != "$UNIPROT_RELEASE" ]]; then
    echo "ERROR: UniProt now serves release $current, not UNIPROT_RELEASE=$UNIPROT_RELEASE." >&2
    echo "       Release $UNIPROT_RELEASE is no longer downloadable. To build $current instead, set UNIPROT_RELEASE in" >&2
    echo "       config/databases.sh; 03-06 will then differ from the published results (D26)." >&2
    rm -f "$UNIPROT_RELEASE_FILE.tmp"
    exit 1
fi
mv "$UNIPROT_RELEASE_FILE.tmp" "$UNIPROT_RELEASE_FILE"
## === END: Existing build and release pin === ##

## === START: Build === ##
# createdb --gpu 0 + createtaxdb, never `mmseqs databases`: its GPU layout is unreadable by MetaEuk 7 (D16).
for part in sprot trembl; do
    fasta="$TMP_DIR/uniprot_${part}.fasta.gz"
    if [[ ! -s "$fasta" ]] || ! gzip -t "$fasta" 2>/dev/null; then
        echo "Downloading uniprot_${part}.fasta.gz"
        curl -fsS --retry 5 -o "$fasta" "$UNIPROT_URL/uniprot_${part}.fasta.gz"
        gzip -t "$fasta"
    fi
done
echo "Creating the sequence database (standard layout, --gpu 0)."
mmseqs createdb "$TMP_DIR/uniprot_sprot.fasta.gz" "$TMP_DIR/uniprot_trembl.fasta.gz" "$UNIPROTKB_DB" --gpu "$MMSEQS_CREATEDB_GPU"

echo "Building the accession -> taxid mapping from OX= fields."
ox_taxid_mapping "$UNIPROTKB_DB" "$TMP_DIR/taxid_mapping.tsv"
echo "Mapping rows: $(wc -l < "$TMP_DIR/taxid_mapping.tsv"); database entries: $(wc -l < "${UNIPROTKB_DB}.index")"
mmseqs createtaxdb "$UNIPROTKB_DB" "$TMP_DIR/taxonomy" --tax-mapping-file "$TMP_DIR/taxid_mapping.tsv" --threads "$THREADS"
check_standard_dbtype "$UNIPROTKB_DB"
rm -rf "$TMP_DIR"
echo "UniProtKB database complete: $UNIPROTKB_DB"
## === END: Build === ##

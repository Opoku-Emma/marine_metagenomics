#!/usr/bin/env bash
#SBATCH --job-name=fetch_annotation_dbs
#SBATCH --partition=gz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Fetches what 05 reads: eggNOG data (pinned to EGGNOG_DB_VERSION), dbCAN and MEROPS (D41).
# Usage: sbatch setup/fetch_annotation_dbs.sh (after setup/install_envs.sh)
set -euo pipefail
source pipeline/lib/stage.sh
source config/databases.sh

## === START: Parameters === ##
mkdir -p "$(dirname "$DBCAN_HMM")" "$(dirname "$MEROPS_DMND")"
## === END: Parameters === ##

## === START: eggNOG data === ##
activate_env "$EGGNOG_PIXI_MANIFEST"
if [[ ! -s "$EGGNOG_DATA_DIR/eggnog.db" ]]; then
    echo "Downloading eggNOG data into $EGGNOG_DATA_DIR."
    rm -rf "$EGGNOG_DATA_DIR.inprogress"
    mkdir -p "$EGGNOG_DATA_DIR.inprogress"
    # wget rather than download_eggnog_data.py, whose host is gone and which exits 0 when a download fails.
    for file in eggnog.db.gz eggnog_proteins.dmnd.gz eggnog.taxa.tar.gz; do
        wget -nv -O "$EGGNOG_DATA_DIR.inprogress/$file" "$EGGNOG_URL/$file"
    done
    gunzip "$EGGNOG_DATA_DIR.inprogress/eggnog.db.gz" "$EGGNOG_DATA_DIR.inprogress/eggnog_proteins.dmnd.gz"
    tar -xzf "$EGGNOG_DATA_DIR.inprogress/eggnog.taxa.tar.gz" -C "$EGGNOG_DATA_DIR.inprogress"
    rm "$EGGNOG_DATA_DIR.inprogress/eggnog.taxa.tar.gz"
    mv "$EGGNOG_DATA_DIR.inprogress" "$EGGNOG_DATA_DIR"
fi
emapper.py --data_dir "$EGGNOG_DATA_DIR" --version | tee "$EGGNOG_DATA_DIR/versions.txt"
grep -q "Installed eggNOG DB version: $EGGNOG_DB_VERSION" "$EGGNOG_DATA_DIR/versions.txt" \
    || { echo "ERROR: eggNOG data is not release $EGGNOG_DB_VERSION (see versions.txt)." >&2; exit 1; }
## === END: eggNOG data === ##

## === START: dbCAN and MEROPS === ##
# Copied from a funannotate2 database folder (dbCAN 12.0, MEROPS 12.5; README) with its version record; MEROPS is
# rebuilt with this environment's DIAMOND so the database format matches the binary.
for file in dbCAN.hmm merops.formatted.fa funannotate-db-info.json; do
    [[ -s "$FUNANNOTATE_DB_DIR/$file" ]] || { echo "ERROR: $FUNANNOTATE_DB_DIR/$file is missing (see README)." >&2; exit 1; }
done
cp "$FUNANNOTATE_DB_DIR/dbCAN.hmm" "$DBCAN_HMM"
cp "$FUNANNOTATE_DB_DIR/funannotate-db-info.json" "$(dirname "$DBCAN_HMM")/"
cp "$FUNANNOTATE_DB_DIR/funannotate-db-info.json" "$(dirname "$MEROPS_DMND")/"
diamond makedb --in "$FUNANNOTATE_DB_DIR/merops.formatted.fa" --db "${MEROPS_DMND%.dmnd}" --threads "$THREADS"
echo "dbCAN HMMs: $(grep -c '^NAME' "$DBCAN_HMM"); MEROPS sequences: $(grep -c '^>' "$FUNANNOTATE_DB_DIR/merops.formatted.fa")."
## === END: dbCAN and MEROPS === ##

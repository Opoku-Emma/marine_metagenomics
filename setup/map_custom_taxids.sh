#!/usr/bin/env bash
#SBATCH --job-name=map_custom_taxids
#SBATCH --partition=gz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Maps every source of the custom protein database to an NCBI taxid for review before the MMseqs2 builds (D57):
# header taxids and source counts by awk, then mfg.refdb.sources. Usage: sbatch setup/map_custom_taxids.sh
set -euo pipefail
source pipeline/lib/stage.sh
source config/databases.sh

## === START: Parameters === ##
FASTA="$EUKULELE_DB_DIR/$EUKULELE_REF_FASTA"
TAX_TABLE="$EUKULELE_DB_DIR/$EUKULELE_TAX_TABLE"
ANCHORS="$REFDB_ANCHORS"
WORK_DIR="output/refdb"
HEADER_TAXIDS="$WORK_DIR/header_taxids.tsv"
SOURCE_COUNTS="$WORK_DIR/fasta_source_counts.tsv"
OUT_TSV="results/refdb/source_taxids.tsv"
## === END: Parameters === ##

## === START: Header taxids === ##
# One pass over the 60.8 M headers: proteins per /SOURCE_ID= and each MMETSP source's /TAXON_ID= (26 EukProt sets
# reuse MMETSP headers, one with two taxids). Unique pairs: a source whose proteins disagree stops mfg.refdb.sources.
if [[ ! -s "$HEADER_TAXIDS" || ! -s "$SOURCE_COUNTS" || "$FASTA" -nt "$HEADER_TAXIDS" ]]; then
    mkdir -p "$WORK_DIR"
    echo "Reading the headers of $FASTA"
    LC_ALL=C grep '^>' "$FASTA" | LC_ALL=C awk -v taxids="$HEADER_TAXIDS.tmp" -v counts="$SOURCE_COUNTS.tmp" '
        !match($0, /\/SOURCE_ID=[^ ]+/) { missing++; next }
        { source = substr($0, RSTART + 11, RLENGTH - 11); proteins[source]++ }
        source ~ /^MMETSP/ && match($0, /\/TAXON_ID=[0-9]+/) { pairs[source "\t" substr($0, RSTART + 10, RLENGTH - 10)] = 1 }
        END {
            for (s in proteins) print s "\t" proteins[s] | "sort > " counts
            for (p in pairs) print p | "sort > " taxids
            if (missing) { print missing " headers without /SOURCE_ID=" > "/dev/stderr"; exit 1 }
        }'
    mv "$SOURCE_COUNTS.tmp" "$SOURCE_COUNTS"
    mv "$HEADER_TAXIDS.tmp" "$HEADER_TAXIDS"
fi
echo "Sources in the FASTA: $(wc -l < "$SOURCE_COUNTS"); with a header taxid: $(wc -l < "$HEADER_TAXIDS")"
## === END: Header taxids === ##

## === START: Source taxids === ##
project_python mfg.refdb.sources "$TAX_TABLE" "$HEADER_TAXIDS" "$ANCHORS" "$OUT_TSV" --fasta-sources "$SOURCE_COUNTS"
## === END: Source taxids === ##

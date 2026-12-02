#!/usr/bin/env bash

# Eukaryote/prokaryote call per contig >= MIN_CONTIG_LENGTH with EukRep (k-mer composition; D10, D65); 03 reads it.
# Usage: [MANIFEST=...] bash pipeline/02_eukrep.sh
set -euo pipefail

## === START: Settings === ##
# Also from config/pipeline.sh (via stage.sh): MIN_CONTIG_LENGTH.
source pipeline/lib/stage.sh
source config/eukrep.sh
## === END: Settings === ##

## === START: Parameters === ##
INVENTORY_ROOT="output/01_inventory"
OUTPUT_ROOT="output/02_eukrep"
## === END: Parameters === ##

## === START: Unclassifiable assemblies === ##
# max_contig_bp INVENTORY_TSV: the longest contig, from 01's inventory.
max_contig_bp() {
    awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "max_bp") col = i; next } { print $col; exit }' "$1"
}

# record_unclassifiable OUT_DIR ASSEMBLY_ID MAX_BP FILE...: writes each FILE empty plus status.tsv, so the assembly
# is recorded as unclassifiable, not failed (D8).
record_unclassifiable() {
    local out_dir="$1" assembly_id="$2" max_bp="$3" name
    shift 3
    echo "[$assembly_id] Longest contig is ${max_bp} bp (< ${MIN_CONTIG_LENGTH} bp); recording as unclassifiable."
    mkdir -p "$out_dir"
    for name in "$@"; do
        : > "$out_dir/$name"
    done
    printf 'assembly_id\tstatus\tmax_contig_bp\tminimum_contig_length_bp\n%s\tno_contigs_above_minimum_length\t%s\t%s\n' \
        "$assembly_id" "$max_bp" "$MIN_CONTIG_LENGTH" > "$out_dir/status.tsv"
}
## === END: Unclassifiable assemblies === ##

## === START: One assembly === ##
# classify ASSEMBLY_ID ASSEMBLY_DIR: writes <id>/eukrep/ (per-contig calls, header lists, eukaryotic FASTA);
# an assembly with no contig >= the minimum is recorded as unclassifiable (D8).
classify() {
    local assembly_id="$1" contigs="$2/$1_contigs.fasta.gz" out="$OUTPUT_ROOT/$1/eukrep" max_bp
    local scored="$WORK/contigs_min${MIN_CONTIG_LENGTH}.fasta"
    rm -rf "$out"
    max_bp="$(max_contig_bp "$INVENTORY_ROOT/$assembly_id/inventory.tsv")"
    if (( max_bp < MIN_CONTIG_LENGTH )); then
        record_unclassifiable "$out" "$assembly_id" "$max_bp" \
            eukaryotes.fasta eukaryote_contig_headers.txt prokaryote_contig_headers.txt
        return 0
    fi
    mkdir -p "$out"
    # Most contigs are below the minimum: keep only those >= it (header + all sequence lines), so EukRep skips the rest.
    gzip -cd "$contigs" | awk -v min="$MIN_CONTIG_LENGTH" '
        /^>/ { if (header != "" && len >= min) printf "%s\n%s", header, seq
               header = $0; seq = ""; len = 0; next }
        { seq = seq $0 "\n"; len += length($0) }
        END { if (header != "" && len >= min) printf "%s\n%s", header, seq }' > "$scored"
    echo "[$assembly_id] EukRep mode $EUKREP_MODE, k=$EUKREP_KMER_LEN, min ${MIN_CONTIG_LENGTH} bp."
    # --seq_names: EukRep writes name lists only (its FASTA writer is quadratic); eukaryotes.fasta is built below (D10).
    EukRep -i "$scored" -o "$out/eukaryote_contig_headers.txt" --prokarya "$out/prokaryote_contig_headers.txt" \
        --seq_names -m "$EUKREP_MODE" -k "$EUKREP_KMER_LEN" --min "$MIN_CONTIG_LENGTH" --tie "$EUKREP_TIE_RULE" -ff
    # Contigs EukRep leaves out of both lists are kept as unclassified, so the table covers every scored contig.
    awk -v euk="$out/eukaryote_contig_headers.txt" -v prok="$out/prokaryote_contig_headers.txt" '
        BEGIN { while ((getline id < euk) > 0) call[id] = "eukaryote"
                while ((getline id < prok) > 0) call[id] = "prokaryote"
                print "contig\tlength_bp\teukrep_call" }
        function emit() { if (name != "") print name "\t" len "\t" (name in call ? call[name] : "unclassified") }
        /^>/ { emit(); name = substr($1, 2); len = 0; next }
        { len += length($0) }
        END { emit() }' "$scored" > "$out/eukrep_calls.tsv"
    # eukaryotes.fasta: the scored contigs whose header is in EukRep's eukaryote list.
    awk -v euk="$out/eukaryote_contig_headers.txt" '
        BEGIN { while ((getline id < euk) > 0) keep[id] = 1 }
        /^>/ { printing = (substr($1, 2) in keep) }
        printing' "$scored" > "$out/eukaryotes.fasta"
    write_run_parameters "$out/run_parameters.tsv" tool_version "$EUKREP_VERSION" mode "$EUKREP_MODE" \
        kmer_length "$EUKREP_KMER_LEN" minimum_contig_length_bp "$MIN_CONTIG_LENGTH" tie_rule "$EUKREP_TIE_RULE"
    rm -f "$scored"
}
## === END: One assembly === ##

use_scratch
activate_env "$EUKREP_PIXI_MANIFEST"
EUKREP_VERSION="$(EukRep --version 2>&1)"
for_each_assembly classify

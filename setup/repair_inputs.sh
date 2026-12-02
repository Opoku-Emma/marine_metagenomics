#!/usr/bin/env bash
#SBATCH --job-name=repair_inputs
#SBATCH --partition=gz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Rescues inputs 01 rejected only for trailing bytes after a complete gzip stream (clean copy in REPAIRED_ROOT, which
# stages use in place of the original; originals untouched); every other failure goes to unusable_inputs.tsv, which 01
# skips (D6). Usage: sbatch setup/repair_inputs.sh after a first run of 01, then rerun 01
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Parameters === ##
MANIFEST="data/contigs.txt"
INVENTORY_ROOT="output/01_inventory"
UNUSABLE_TABLE="$INVENTORY_ROOT/unusable_inputs.tsv"
REPAIR_TABLE="$INVENTORY_ROOT/repaired_inputs.tsv"
mkdir -p "$REPAIRED_ROOT" "$INVENTORY_ROOT"
## === END: Parameters === ##

## === START: Tables === ##
# 01 reads the unusable table as its skip list, so it is written aside and renamed only once complete.
printf 'manifest_line\tassembly_id\toriginal_path\tproblem\n' > "$UNUSABLE_TABLE.tmp"
[[ -f "$REPAIR_TABLE" ]] || printf 'manifest_line\tassembly_id\toriginal_path\trepaired_path\n' > "$REPAIR_TABLE"
## === END: Tables === ##

## === START: Repair or list each uninventoried input === ##
line_number=0
while IFS= read -r line || [[ -n "$line" ]]; do
    line_number=$((line_number + 1))
    [[ -z "$line" ]] && continue
    assembly_id="$(basename "$line")"
    [[ -s "$INVENTORY_ROOT/$assembly_id/inventory.tsv" ]] && continue
    repaired_dir="$REPAIRED_ROOT/$assembly_id"
    repaired_fasta="$repaired_dir/${assembly_id}_contigs.fasta.gz"
    [[ -s "$repaired_fasta" ]] && continue

    if [[ "$line" == */* ]]; then
        contigs_fasta="$line/${assembly_id}_contigs.fasta.gz"
    else
        contigs_fasta="$ASSEMBLY_ROOT/$assembly_id/${assembly_id}_contigs.fasta.gz"
    fi
    if [[ ! -s "$contigs_fasta" ]]; then
        printf '%s\t%s\t%s\t%s\n' "$line_number" "$assembly_id" "$contigs_fasta" "missing_or_empty" >> "$UNUSABLE_TABLE.tmp"
        echo "[$assembly_id] Missing or empty; listed as unusable."
        continue
    fi
    gzip_message="$(gzip -t "$contigs_fasta" 2>&1 || true)"
    if [[ "$gzip_message" != *"trailing garbage ignored"* ]]; then
        problem="$(printf '%s' "${gzip_message##*: }" | tr '\t\n' '  ')"
        printf '%s\t%s\t%s\t%s\n' "$line_number" "$assembly_id" "$contigs_fasta" "${problem:-unreadable}" >> "$UNUSABLE_TABLE.tmp"
        echo "[$assembly_id] Unrecoverable ($problem); listed as unusable."
        continue
    fi

    # gzip exits 2 (warning) on the trailing bytes, after the stream's own CRC check has passed.
    mkdir -p "$repaired_dir"
    echo "[$assembly_id] Complete stream with trailing bytes; writing a clean copy."
    { gzip -cd "$contigs_fasta" 2>/dev/null || [[ $? -eq 2 ]]; } | gzip > "$repaired_fasta.tmp"
    gzip -t "$repaired_fasta.tmp"
    mv "$repaired_fasta.tmp" "$repaired_fasta"
    printf '%s\t%s\t%s\t%s\n' "$line_number" "$assembly_id" "$contigs_fasta" "$repaired_fasta" >> "$REPAIR_TABLE"
done < "$MANIFEST"
mv "$UNUSABLE_TABLE.tmp" "$UNUSABLE_TABLE"
echo "Repaired: $(( $(wc -l < "$REPAIR_TABLE") - 1 )); unusable: $(( $(wc -l < "$UNUSABLE_TABLE") - 1 ))"
## === END: Repair or list each uninventoried input === ##

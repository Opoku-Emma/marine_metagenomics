#!/usr/bin/env bash
#SBATCH --job-name=assembly_stats
#SBATCH --partition=gz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Contigs, assembled bp, mapped reads and SPAdes read pairs per run, then data/joined_metadata.csv with them (D59).
# Reads <run>_coverage.tsv.gz and <run>_spades.log.gz beside each run's contigs in ASSEMBLY_ROOT.
# Usage: sbatch setup/assembly_stats.sh (after 01_inventory; commit results/assembly_stats/ and data/)
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Assembly statistics === ##
project_python mfg.metadata.assembly_stats --contigs-root "$ASSEMBLY_ROOT" --workers "$THREADS"
## === END: Assembly statistics === ##

## === START: Joined metadata === ##
project_python mfg.metadata.join
## === END: Joined metadata === ##

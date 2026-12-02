#!/usr/bin/env bash
# Runs pipeline/run_pipeline.sh as one Slurm job, sized for its heaviest stage (03 MetaEuk, ~450 GB; D74).
# Usage, from the repository root: mkdir -p logs/slurm && [MANIFEST=...] [STAGES="..."] sbatch slurm/run_pipeline.sbatch
#SBATCH --job-name=mfg_pipeline
#SBATCH --partition=gz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=500G
#SBATCH --time=72:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err
set -euo pipefail

## === START: Run === ##
# Slurm runs a spooled copy of this script, so dirname "$0" is not the repository: the submit directory is.
cd "$SLURM_SUBMIT_DIR"
THREADS="$SLURM_CPUS_PER_TASK" bash pipeline/run_pipeline.sh
## === END: Run === ##

#!/usr/bin/env bash
#SBATCH --job-name=install_envs
#SBATCH --partition=gz
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

# Installs the project environment and every tool environment named in config/environments.sh from its pixi.toml and
# pixi.lock (--frozen, so versions match the record). Usage: sbatch setup/install_envs.sh
set -euo pipefail
source pipeline/lib/stage.sh

## === START: Install === ##
# ENVS limits the install to some variables of config/environments.sh, e.g. ENVS="PROJECT_PIXI_MANIFEST MMSEQS_PIXI_MANIFEST".
for var in ${ENVS:-$(grep -o '^[A-Z_]*_PIXI_MANIFEST' config/environments.sh)}; do
    manifest="${!var}"
    echo "Installing $manifest"
    pixi install --frozen --manifest-path "$manifest"
done
echo "Environments installed."
## === END: Install === ##

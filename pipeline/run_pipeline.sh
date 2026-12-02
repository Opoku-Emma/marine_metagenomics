#!/usr/bin/env bash

# Runs the stages in order; the run stops at the first error. Default: 01-05; 04b-04d (database
# comparisons) and 06 (fungal review) run when STAGES names them (D62, D65, D66).
# Usage: [MANIFEST=data/test_contigs.txt] [STAGES="01 02 ..."] [THREADS=N] bash pipeline/run_pipeline.sh
set -euo pipefail
# Every path below is relative to the repository root, so the script works from any directory.
cd "$(dirname "$0")/.."

## === START: Stages === ##
ORDER="01 02 03 04 04b 04c 04d 05 06"
STAGES="${STAGES:-01 02 03 04 05}"
for stage in $STAGES; do
    [[ " $ORDER " == *" $stage "* ]] || { echo "ERROR: unknown stage '$stage'; stages are: $ORDER" >&2; exit 1; }
done
## === END: Stages === ##

## === START: Manifest === ##
# Without MANIFEST, rewrite data/contigs_included.txt (stage.sh's default) from data/sample_type_inclusion.csv (D61).
if [[ -z "${MANIFEST:-}" ]]; then
    source pipeline/lib/stage.sh
    project_python mfg.metadata.manifest
fi
## === END: Manifest === ##

## === START: Run === ##
# Stages run in ORDER, whatever order STAGES lists them in.
for stage in $ORDER; do
    [[ " $STAGES " == *" $stage "* ]] || continue
    script="$(ls pipeline/"${stage}"_*.sh)"
    echo "[$(date '+%F %T')] === $script"
    bash "$script"
done
echo "[$(date '+%F %T')] Done: $STAGES"
## === END: Run === ##

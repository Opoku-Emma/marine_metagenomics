# Shared plumbing, sourced by every pipeline/NN_*.sh (and the figures and setup) from the repository root:
# activate_env, project_python, use_scratch, write_run_parameters, for_each_assembly. Reads only the configs below.

## === START: Settings === ##
# environments.sh: PROJECT_PIXI_MANIFEST and the tool envs; pipeline.sh: ASSEMBLY_ROOT, REPAIRED_ROOT;
# resources.sh: DEFAULT_THREADS.
source config/environments.sh
source config/pipeline.sh
source config/resources.sh
# Included sample types by default (mfg.metadata.manifest, D61); data/contigs.txt lists every assembly.
MANIFEST="${MANIFEST:-data/contigs_included.txt}"
THREADS="${THREADS:-$DEFAULT_THREADS}"
## === END: Settings === ##

## === START: Environments === ##
# activate_env PIXI_MANIFEST: activates that pixi env in this shell (set -u paused: pixi's shell hook breaks under it).
activate_env() {
    set +u
    eval "$(pixi shell-hook --manifest-path "$1")"
    set -u
}

# project_python MODULE ARGS...: python -m in the project env, in a subshell so the tool env stays active
# (activation costs ~1-2 s per call).
project_python() {
    (
        activate_env "$PROJECT_PIXI_MANIFEST"
        python -m "$@"
    )
}
## === END: Environments === ##

## === START: Scratch === ##
# use_scratch: WORK, a temporary directory removed when the stage exits, however it exits.
use_scratch() {
    WORK="$(mktemp -d "${TMPDIR:-/tmp}/mfg_XXXXXX")"
    trap 'rm -rf "$WORK"' EXIT
}
## === END: Scratch === ##

## === START: Run records === ##
# write_run_parameters FILE NAME VALUE ...: the parameter/value table every stage leaves next to its outputs.
write_run_parameters() {
    local file="$1"
    shift
    {
        printf 'parameter\tvalue\n'
        while (( $# )); do
            printf '%s\t%s\n' "$1" "$2"
            shift 2
        done
    } > "$file"
}
## === END: Run records === ##

## === START: Assemblies === ##
# assembly_dir LINE: the directory holding <id>_contigs.fasta.gz for a manifest line. A line with a "/" is a path used
# as is; a run ID resolves to REPAIRED_ROOT when setup/repair_inputs.sh made a clean copy (D6), else ASSEMBLY_ROOT.
assembly_dir() {
    local line="$1"
    [[ "$line" == */* ]] && { echo "$line"; return 0; }
    if [[ -s "$REPAIRED_ROOT/$line/${line}_contigs.fasta.gz" ]]; then
        echo "$REPAIRED_ROOT/$line"
    else
        echo "$ASSEMBLY_ROOT/$line"
    fi
}

# manifest_lines: the manifest's non-empty lines.
manifest_lines() {
    grep . "$MANIFEST"
}

# for_each_assembly FN: FN ASSEMBLY_ID ASSEMBLY_DIR for each manifest line in order; the stage stops at the first error.
for_each_assembly() {
    local line
    while read -r line; do
        # < /dev/null: a tool that reads its input would otherwise swallow the rest of the manifest.
        "$1" "$(basename "$line")" "$(assembly_dir "$line")" < /dev/null
    done < <(manifest_lines)
}
## === END: Assemblies === ##

# Shared Apptainer/Singularity launcher for Rosetta containers.
#
# Under Slurm, host PMI/PMIx/MPI env leaks into the container and MPI-linked
# Rosetta binaries (relax, rosetta_scripts, extract_pdbs) abort in MPI_Init.
# --cleanenv strips that host environment so Rosetta runs as a singleton.
#
# Usage (from another script in scripts/):
#   # shellcheck source=glass_apptainer.sh
#   source "$(dirname "${BASH_SOURCE[0]}")/glass_apptainer.sh"
#   glass_apptainer_run /path/to/rosetta_ml.sif relax -s input.pdb ...
#   # or bind a different host dir (default: pwd):
#   glass_apptainer_run --bind-dir "$REPO_ROOT" "$image" rosetta_scripts ...
#
# DEBUG: GLASS_APPTAINER_DEBUG=1
#
# shellcheck shell=bash

glass_apptainer_bin() {
    if command -v apptainer >/dev/null 2>&1; then
        printf '%s\n' "apptainer"
        return 0
    fi
    if command -v singularity >/dev/null 2>&1; then
        printf '%s\n' "singularity"
        return 0
    fi
    echo "Error: neither apptainer nor singularity found in PATH." >&2
    return 127
}

# glass_apptainer_run [--bind-dir DIR] <image.sif> <rosetta_cmd> [args...]
glass_apptainer_run() {
    local bind_dir image bin
    bind_dir="$(pwd)"
    if [[ "${1:-}" == "--bind-dir" ]]; then
        bind_dir="${2:?glass_apptainer_run: --bind-dir needs a path}"
        shift 2
    fi
    image="${1:?glass_apptainer_run: missing image path}"
    shift
    if [[ "$#" -lt 1 ]]; then
        echo "Error: glass_apptainer_run: missing Rosetta command after image." >&2
        return 1
    fi
    if [[ -z "$image" ]]; then
        echo "Error: glass_apptainer_run: empty image path." >&2
        return 1
    fi
    bin="$(glass_apptainer_bin)" || return $?

    if [[ "${GLASS_APPTAINER_DEBUG:-0}" == "1" || "${GLASS_INITIAL_RELAX_DEBUG:-0}" == "1" || "${GLASS_MASKING_DEBUG:-0}" == "1" ]]; then
        echo "[DEBUG] apptainer: bin=$bin image=$image bind=$bind_dir --cleanenv cmd=$*" >&2
    fi

    # --cleanenv: required on Slurm so host PMI/MPI env does not break Rosetta MPI_Init.
    "$bin" run --cleanenv -B "${bind_dir}:/workspace" -W /workspace "$image" "$@"
}

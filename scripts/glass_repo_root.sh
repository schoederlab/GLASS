# Resolve the GLASS repository root.
#
# Slurm copies #SBATCH scripts into /var/spool/slurmd/, so dirname(BASH_SOURCE)
# is NOT the repo. Prefer SLURM_SUBMIT_DIR (directory where sbatch was run),
# then walk upward looking for run_glass_nextflow.sh.
#
# Usage (from an entry script at repo root or under scripts|/benchmarks):
#   # shellcheck source=glass_repo_root.sh
#   source "$(dirname "${BASH_SOURCE[0]}")/glass_repo_root.sh"  # if colocated in scripts/
#   # or after guessing a start dir:
#   REPO_ROOT="$(glass_repo_root)" || exit 1
#
# DEBUG: GLASS_REPO_ROOT_DEBUG=1
#
# shellcheck shell=bash

glass_repo_root_from() {
    local start="${1:-.}" d
    d="$(cd "$start" && pwd)" || return 1
    while [[ "$d" != "/" ]]; do
        if [[ -f "$d/run_glass_nextflow.sh" && -d "$d/scripts" && -d "$d/config" ]]; then
            printf '%s\n' "$d"
            return 0
        fi
        d="$(dirname "$d")"
    done
    return 1
}

# Print absolute repo root to stdout. Exit 1 if not found.
glass_repo_root() {
    local root=""
    if [[ -n "${GLASS_LAUNCH_DIR:-}" ]]; then
        root="$(glass_repo_root_from "$GLASS_LAUNCH_DIR")" || true
    fi
    if [[ -z "$root" && -n "${SLURM_SUBMIT_DIR:-}" ]]; then
        root="$(glass_repo_root_from "$SLURM_SUBMIT_DIR")" || true
    fi
    if [[ -z "$root" ]]; then
        # Caller may pass an explicit start (e.g. dirname of BASH_SOURCE).
        if [[ -n "${1:-}" ]]; then
            root="$(glass_repo_root_from "$1")" || true
        fi
    fi
    if [[ -z "$root" ]]; then
        root="$(glass_repo_root_from "$(pwd)")" || true
    fi
    if [[ -z "$root" ]]; then
        echo "Error: GLASS repo root not found (need run_glass_nextflow.sh + scripts/ + config/)." >&2
        echo "  Submit from the repo: cd /path/to/GLASS && sbatch <script> ..." >&2
        echo "  SLURM_SUBMIT_DIR=${SLURM_SUBMIT_DIR:-}  GLASS_LAUNCH_DIR=${GLASS_LAUNCH_DIR:-}  pwd=$(pwd)" >&2
        return 1
    fi
    if [[ "${GLASS_REPO_ROOT_DEBUG:-0}" == "1" || "${GLASS_BENCH_DEBUG:-0}" == "1" || "${GLASS_NEXTFLOW_DEBUG:-0}" == "1" ]]; then
        echo "[DEBUG] glass_repo_root → $root (SLURM_SUBMIT_DIR=${SLURM_SUBMIT_DIR:-} GLASS_LAUNCH_DIR=${GLASS_LAUNCH_DIR:-})" >&2
    fi
    printf '%s\n' "$root"
}

#!/usr/bin/env bash
#
# Front-end for the full GLASS runtime benchmark suite (launch → collect → summarize).
# Mirrors ./run_glass_nextflow.sh: first arg is local|slurm; remaining args go to
# benchmarks/run_benchmarks.py. Safe to sbatch on HPC (SBATCH headers below).
#
# Usage:
#   ./benchmarks/run_benchmarks.sh local --all
#   ./benchmarks/run_benchmarks.sh local --group nag_prescan
#   ./benchmarks/run_benchmarks.sh slurm --all
#   sbatch benchmarks/run_benchmarks.sh slurm --all
#
#   # Re-aggregate only (after runs already finished):
#   ./benchmarks/run_benchmarks.sh local --skip-launch --all
#
# DEBUG:
#   GLASS_BENCH_DEBUG=1
#   GLASS_NEXTFLOW_DEBUG=1
#   GLASS_NEXTFLOW_SLURM_INI=path   — same Slurm resource INI as the main pipeline
#   GLASS_NEXTFLOW_WORKDIR=/path
#   GLASS_NEXTFLOW_SKIP_ENV_SETUP=1
#

# Driver job resources (each matrix cell still submits its own Nextflow/Slurm tasks
# when profile=slurm). Raise --time if the full suite will exceed this wallclock.
#SBATCH --job-name=GLASS_bench
#SBATCH --output=GLASS_bench_%j.out
#SBATCH --error=GLASS_bench_%j.err
#SBATCH --time=48:00:00
#SBATCH --mem=4GB
#SBATCH --cpus-per-task=1
#SBATCH --partition=paul

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$REPO_ROOT"

MODE="${1:-}"
if [[ -z "$MODE" || "$MODE" == "-h" || "$MODE" == "--help" ]]; then
    sed -n '2,30s/^# \{0,1\}//p' "$0"
    exit 0
fi
shift || true

case "$MODE" in
    local|slurm) ;;
    *)
        echo "Error: Unknown mode '$MODE'. Expected 'local' or 'slurm' (same as run_glass_nextflow.sh)." >&2
        exit 1
        ;;
esac

# Activate the same uv venv as the main pipeline.
VENV_DIR="$REPO_ROOT/.venv"
VENV_ACTIVATE="$VENV_DIR/bin/activate"
if [[ "${GLASS_NEXTFLOW_SKIP_ENV_SETUP:-0}" != "1" ]]; then
    if [[ ! -f "$VENV_ACTIVATE" ]]; then
        echo "Error: venv not found at $VENV_DIR" >&2
        echo "  Create it with: ./setup.sh" >&2
        exit 1
    fi
    # shellcheck source=/dev/null
    source "$VENV_ACTIVATE"
fi

export GLASS_PYTHON="${GLASS_PYTHON:-$VENV_DIR/bin/python}"
if [[ ! -x "$GLASS_PYTHON" ]]; then
    echo "Error: Python not executable: $GLASS_PYTHON" >&2
    exit 1
fi

# Progress sidecar defaults: on Slurm prefer JSON-only (same idea as run_glass_nextflow.sh).
if [[ "$MODE" == "slurm" ]]; then
    export GLASS_WATCH_TTY="${GLASS_WATCH_TTY:-0}"
    export GLASS_WATCH_INTERVAL="${GLASS_WATCH_INTERVAL:-5}"
fi
# Benchmarks always want timestamped Rosetta logs for stage timings.
export GLASS_ROSETTA_LOG_TIMESTAMPS="${GLASS_ROSETTA_LOG_TIMESTAMPS:-1}"

LOG_DIR="${GLASS_BENCH_LOG_DIR:-$REPO_ROOT/logs}"
mkdir -p "$LOG_DIR"
ts="$(date +%Y%m%d_%H%M%S)"
OUT_FILE="${LOG_DIR}/run_benchmarks_${MODE}_${ts}.out"
ERR_FILE="${LOG_DIR}/run_benchmarks_${MODE}_${ts}.err"

if [[ "${GLASS_BENCH_LOG_STDOUT:-0}" != "1" ]]; then
    >&2 echo "[GLASS-bench] Logging stdout → $OUT_FILE"
    >&2 echo "[GLASS-bench] Logging stderr → $ERR_FILE"
    exec > >(tee -a "$OUT_FILE") 2> >(tee -a "$ERR_FILE" >&2)
fi

echo "[GLASS-bench] profile=$MODE args=$*"
exec "$GLASS_PYTHON" "$SCRIPT_DIR/run_benchmarks.py" "$MODE" "$@"

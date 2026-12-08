#!/usr/bin/env bash
#
# Front-end launcher for the GLASS Nextflow workflow.
# =============================================================================
#
# Prerequisites:
#   A single uv venv at <repo>/venv/ containing Python deps, PyRosetta, and Nextflow.
#   Activate once before running, or let this script activate it automatically:
#     source venv/bin/activate
#
# Usage:
#   ./run_glass_nextflow.sh local
#   ./run_glass_nextflow.sh slurm
#   ./run_glass_nextflow.sh local --config /abs/path/to/config.ini
#   ./run_glass_nextflow.sh local -resume
#
# DEBUG:
#   GLASS_NEXTFLOW_DEBUG=1              — print nextflow command and glass_config_json stderr
#   GLASS_NEXTFLOW_SLURM_INI=path       — optional Slurm resource file (default: <config dir>/nextflow_slurm.ini)
#   GLASS_NEXTFLOW_LOG_STDOUT=1         — disable tee to log files (interactive debugging)
#   GLASS_NEXTFLOW_WORKDIR=/path        — override Nextflow -work-dir (default: <repo>/.nextflow_work)
#   GLASS_NEXTFLOW_RUN_NAME=name        — optional Nextflow -name (omit by default so each run gets a unique auto name).
#                                         If set, must match Nextflow: ^[a-z](?:[a-z\d]|[-_](?=[a-z\d])){0,79}$
#   GLASS_NEXTFLOW_SKIP_ENV_SETUP=1     — skip auto-activation of venv (you pre-activated manually)
#   GLASS_NEXTFLOW_SKIP_CONFIG_SNAPSHOT=1 — use live config.ini path for the whole run (not recommended)
#   GLASS_RESULTS_STAMP=YYYYMMDD_HHMMSS — force/reuse results dir stamp (default: new stamp, or latest on -resume)
#   GLASS_WATCH_PROGRESS=0              — disable auto progress sidecar (default: on)
#   GLASS_WATCH_INTERVAL=2              — progress poll seconds (local ~2–5; HPC/NFS ~5–10)
#   GLASS_WATCH_TTY=0|1                 — force TTY roster off/on (default: on for local if /dev/tty works;
#                                         off for slurm so Nextflow batch logs stay clean)
#

#SBATCH --job-name=GLASS
#SBATCH --output=logs/GLASS_%j.out
#SBATCH --error=logs/GLASS_%j.err
#SBATCH --time=02:00:00
#SBATCH --mem=1GB
#SBATCH --cpus-per-task=1
#SBATCH --partition=paul


echo "╔════════════════════════════════════════════════════════════════════════════════════════════════════════════╗"
echo "║         +++      +++                                                                 +++      +++          ║"
echo "║         +++      +++                      Thank you for using                        +++      +++          ║"
echo "║         +++++  ++++                                                                   ++++  +++++          ║"
echo "║ ++        +++++++       █████████  █████         █████████    █████████   █████████     +++++++        ++  ║"
echo "║ ++++       ++++        ███░░░░░███░░███         ███░░░░░███  ███░░░░░███ ███░░░░░███      ++++       ++++  ║"
echo "║   ++++   +++++        ███     ░░░  ░███        ░███    ░███ ░███    ░░░ ░███    ░░░        +++++   ++++    ║"
echo "║     ++++++++         ░███          ░███        ░███████████ ░░█████████ ░░█████████           ++++++++     ║"
echo "║       ++++           ░███    █████ ░███        ░███░░░░░███  ░░░░░░░░███ ░░░░░░░░███            ++++       ║"
echo "║       +++            ░░███  ░░███  ░███      █ ░███    ░███  ███    ░███ ███    ░███             +++       ║"
echo "║       +++             ░░█████████  ███████████ █████   █████░░█████████ ░░█████████              +++       ║"
echo "║       +++              ░░░░░░░░░  ░░░░░░░░░░░ ░░░░░   ░░░░░  ░░░░░░░░░   ░░░░░░░░░               +++       ║"
echo "║       +++                                                                                        +++       ║"
echo "║       +++                           Glycan Analysis for Site Shielding                           +++       ║"
echo "╚════════════════════════════════════════════════════════════════════════════════════════════════════════════╝"

set -euo pipefail

MODE="${1:-local}"
shift || true

case "$MODE" in
    -h|--help) sed -n 's/^# \{0,1\}//p' "$0" | sed '/^!/q'; exit 0 ;;
    local|slurm) ;;
    *) echo "Error: Unknown mode '$MODE'. Expected 'local' or 'slurm'." >&2; exit 1 ;;
esac

CUSTOM_CONFIG_INI=""
PASSTHRU_ARGS=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        --config)
            if [[ $# -lt 2 ]]; then
                echo "Error: --config requires a path argument." >&2
                exit 1
            fi
            CUSTOM_CONFIG_INI="$2"
            shift 2
            ;;
        --config=*)
            CUSTOM_CONFIG_INI="${1#*=}"
            shift
            ;;
        *)
            PASSTHRU_ARGS+=("$1")
            shift
            ;;
    esac
done

# Slurm copies this script into /var/spool/slurmd/; do not trust BASH_SOURCE alone.
_glass_source_repo_helper() {
    local c
    for c in \
        "${SLURM_SUBMIT_DIR:-}/scripts/glass_repo_root.sh" \
        "${GLASS_LAUNCH_DIR:-}/scripts/glass_repo_root.sh" \
        "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/scripts/glass_repo_root.sh"
    do
        if [[ -n "$c" && -f "$c" ]]; then
            # shellcheck source=scripts/glass_repo_root.sh
            source "$c"
            return 0
        fi
    done
    echo "Error: cannot find scripts/glass_repo_root.sh (Slurm spool vs repo root)." >&2
    echo "  Submit from the GLASS repo: cd /path/to/GLASS && sbatch run_glass_nextflow.sh slurm" >&2
    return 1
}
_glass_source_repo_helper || exit 1
_src_hint="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(glass_repo_root "$_src_hint")" || exit 1
SCRIPT_DIR="$REPO_ROOT"
mkdir -p "$REPO_ROOT/logs"
cd "$REPO_ROOT"

CONFIG_FILE="${CUSTOM_CONFIG_INI:-config/config.ini}"
if [[ -f "$REPO_ROOT/$CONFIG_FILE" ]]; then
    CONFIG_ABS="$(realpath "$REPO_ROOT/$CONFIG_FILE")"
elif [[ -f "$CONFIG_FILE" ]]; then
    CONFIG_ABS="$(realpath "$CONFIG_FILE")"
else
    echo "Error: config not found: $CONFIG_FILE (repo root: $REPO_ROOT)." >&2
    exit 1
fi

GLASS_USER_CONFIG_ABS="$CONFIG_ABS"
export GLASS_LAUNCH_DIR="$REPO_ROOT"

# -----------------------------------------------------------------------------
# Freeze config for this run: all Nextflow tasks use a copy so edits to config/config.ini
# after launch do not change glycan_model, nstruct, paths, etc. Snapshot lives under
# results/<pdb>_<glycan>[_<stamp>]/.glass/run_config.ini (matches glass_config_json result_dir).
# With -resume, an existing snapshot is kept so params stay consistent with the prior session.
# DEBUG: GLASS_NEXTFLOW_SKIP_CONFIG_SNAPSHOT=1 uses the original file path (unsafe if you edit mid-run).
# -----------------------------------------------------------------------------
_glass_ini_get() {
    local _key="$1" _file="$2"
    # Always exit 0: missing keys must not trip set -e / pipefail (grep status 1).
    grep -m1 -E "^${_key}[[:space:]]*=" "$_file" 2>/dev/null | cut -d'=' -f2- | sed 's/^[[:space:]]*//;s/[[:space:]]*$//' | sed 's/[[:space:]]*#.*$//' || true
}

_glass_ini_bool_true() {
    local v
    v="$(echo "$1" | tr '[:upper:]' '[:lower:]' | tr -d '[:space:]')"
    [[ "$v" == "true" || "$v" == "1" || "$v" == "yes" || "$v" == "on" ]]
}

CONFIG_PIPELINE_ABS="$GLASS_USER_CONFIG_ABS"
GLASS_RESULTS_STAMP="${GLASS_RESULTS_STAMP:-}"
_want_resume=0
for _a in "${PASSTHRU_ARGS[@]+"${PASSTHRU_ARGS[@]}"}"; do
    if [[ "$_a" == "-resume" ]]; then
        _want_resume=1
        break
    fi
done

_snap_pdb="$(_glass_ini_get pdb_name "$GLASS_USER_CONFIG_ABS")"
_snap_gly="$(_glass_ini_get glycan_model "$GLASS_USER_CONFIG_ABS")"
[[ -z "${_snap_gly// }" ]] && _snap_gly="no_glycans"
# Timestamps are always on (unique run folders). Optional escape hatch: results_dir_timestamp=false in config.
_results_ts_raw="$(_glass_ini_get results_dir_timestamp "$GLASS_USER_CONFIG_ABS")"
if [[ -n "${_results_ts_raw// }" ]] && ! _glass_ini_bool_true "$_results_ts_raw"; then
    _use_results_stamp=0
else
    _use_results_stamp=1
fi

_results_base=""
if [[ -n "${_snap_pdb// }" ]]; then
    _results_base="${_snap_pdb}_${_snap_gly}"
    _index_dir="${REPO_ROOT}/results/${_results_base}/.glass"
    if [[ "$_use_results_stamp" -eq 1 ]]; then
        if [[ -z "$GLASS_RESULTS_STAMP" ]]; then
            if [[ "$_want_resume" -eq 1 ]] && [[ -f "${_index_dir}/latest_run_stamp" ]]; then
                GLASS_RESULTS_STAMP="$(tr -d '[:space:]' < "${_index_dir}/latest_run_stamp")"
            else
                GLASS_RESULTS_STAMP="$(date +%Y%m%d_%H%M%S)"
                # Avoid rare same-second collisions.
                while [[ -d "${REPO_ROOT}/results/${_results_base}_${GLASS_RESULTS_STAMP}" ]]; do
                    GLASS_RESULTS_STAMP="$(date +%Y%m%d_%H%M%S)_${RANDOM}"
                done
            fi
        fi
        _result_leaf="${_results_base}_${GLASS_RESULTS_STAMP}"
    else
        GLASS_RESULTS_STAMP=""
        _result_leaf="${_results_base}"
    fi
    export GLASS_RESULTS_STAMP
    echo "[GLASS] Results directory: results/${_result_leaf}"
fi

if [[ "${GLASS_NEXTFLOW_SKIP_CONFIG_SNAPSHOT:-0}" != "1" ]]; then
    if [[ -n "${_snap_pdb// }" ]]; then
        _snap_dir="${REPO_ROOT}/results/${_result_leaf}/.glass"
        CONFIG_SNAPSHOT="${_snap_dir}/run_config.ini"
        mkdir -p "$_snap_dir"
        mkdir -p "$_index_dir"
        if [[ "$_want_resume" -eq 1 ]] && [[ -f "$CONFIG_SNAPSHOT" ]]; then
            [[ "${GLASS_NEXTFLOW_DEBUG:-0}" == "1" ]] && echo "[DEBUG] Using frozen config (resume): $CONFIG_SNAPSHOT" >&2
        else
            cp -f "$GLASS_USER_CONFIG_ABS" "$CONFIG_SNAPSHOT"
            [[ "${GLASS_NEXTFLOW_DEBUG:-0}" == "1" ]] && echo "[DEBUG] Wrote frozen config snapshot: $CONFIG_SNAPSHOT (source: $GLASS_USER_CONFIG_ABS)" >&2
        fi
        # Point -resume / postprocess at this run (even when resuming, keep pointer current).
        if [[ "$_use_results_stamp" -eq 1 ]] && [[ -n "$GLASS_RESULTS_STAMP" ]]; then
            printf '%s\n' "$GLASS_RESULTS_STAMP" > "${_index_dir}/latest_run_stamp"
        fi
        CONFIG_PIPELINE_ABS="$(realpath "$CONFIG_SNAPSHOT")"
    else
        echo "[GLASS] Warning: pdb_name not found in config; using live config path (no snapshot): $GLASS_USER_CONFIG_ABS" >&2
    fi
else
    [[ "${GLASS_NEXTFLOW_DEBUG:-0}" == "1" ]] && echo "[DEBUG] GLASS_NEXTFLOW_SKIP_CONFIG_SNAPSHOT=1 — tasks read config from: $GLASS_USER_CONFIG_ABS" >&2
    # Still export stamp for glass_config_json when snapshot is skipped.
    if [[ -n "${_snap_pdb// }" ]] && [[ "$_use_results_stamp" -eq 1 ]] && [[ -n "$GLASS_RESULTS_STAMP" ]]; then
        mkdir -p "${REPO_ROOT}/results/${_results_base}/.glass"
        printf '%s\n' "$GLASS_RESULTS_STAMP" > "${REPO_ROOT}/results/${_results_base}/.glass/latest_run_stamp"
    fi
fi

export GLASS_CONFIG_INI="$CONFIG_PIPELINE_ABS"
export GLASS_CONFIG_INI_SOURCE="$GLASS_USER_CONFIG_ABS"

# -----------------------------------------------------------------------------
# Activate the uv venv (contains Python deps, PyRosetta, and Nextflow).
# Skip with GLASS_NEXTFLOW_SKIP_ENV_SETUP=1 if you pre-activated manually.
# -----------------------------------------------------------------------------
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
    [[ "${GLASS_NEXTFLOW_DEBUG:-0}" == "1" ]] && echo "[DEBUG] Activated venv: $VENV_DIR" >&2
fi

# Export Python and Nextflow paths so Nextflow task processes (which don't re-source activate)
# inherit the correct interpreter and nextflow binary.
export GLASS_PYTHON="$VENV_DIR/bin/python"
export NEXTFLOW_BIN="$VENV_DIR/bin/nextflow"
export PATH="$VENV_DIR/bin:${PATH}"

# Set JAVA_HOME from the bundled JDK; on macOS the layout includes Contents/Home.
JDK_BASE="$REPO_ROOT/jdk"
if ls "$JDK_BASE"/jdk-* > /dev/null 2>&1; then
    export JAVA_HOME="$("$GLASS_PYTHON" -c "
import jdk, os, glob
d = sorted(glob.glob(os.path.join('$JDK_BASE', 'jdk-*')))[0]
print(os.path.join(d, 'Contents', 'Home') if jdk.OS == 'mac' else d)
")"
    [[ "${GLASS_NEXTFLOW_DEBUG:-0}" == "1" ]] && echo "[DEBUG] JAVA_HOME=$JAVA_HOME" >&2
else
    echo "Error: JDK not found at $JDK_BASE. Run ./setup.sh first." >&2; exit 1
fi

if [[ ! -x "$GLASS_PYTHON" ]]; then
    echo "Error: Python not found at $GLASS_PYTHON" >&2
    exit 1
fi
if [[ ! -x "$NEXTFLOW_BIN" ]]; then
    echo "Error: Nextflow not found at $NEXTFLOW_BIN" >&2
    exit 1
fi

[[ "${GLASS_NEXTFLOW_DEBUG:-0}" == "1" ]] && echo "[DEBUG] GLASS_PYTHON=$GLASS_PYTHON  NEXTFLOW_BIN=$NEXTFLOW_BIN" >&2

# -----------------------------------------------------------------------------
# Logging (timestamped logs under logs/)
# -----------------------------------------------------------------------------
LOG_DIR="${GLASS_NEXTFLOW_LOG_DIR:-$REPO_ROOT/logs}"
mkdir -p "$LOG_DIR"
timestamp="$(date +%Y%m%d_%H%M%S)"
OUT_FILE="${LOG_DIR}/run_glass_nextflow_${MODE}_${timestamp}.out"
ERR_FILE="${LOG_DIR}/run_glass_nextflow_${MODE}_${timestamp}.err"

if [[ "${GLASS_NEXTFLOW_LOG_STDOUT:-0}" != "1" ]]; then
    >&2 echo "[GLASS] Logging stdout to: $OUT_FILE"
    >&2 echo "[GLASS] Logging stderr to: $ERR_FILE"
    exec > >(tee -a "$OUT_FILE") 2> >(tee -a "$ERR_FILE" >&2)
fi

WATCH_PID=""
_glass_cleanup() {
    if [[ -n "${WATCH_PID}" ]] && kill -0 "$WATCH_PID" 2>/dev/null; then
        kill "$WATCH_PID" 2>/dev/null || true
        wait "$WATCH_PID" 2>/dev/null || true
    fi
    [[ -f "${PARAMS_JSON:-}" ]] && rm -f "$PARAMS_JSON"
}
trap '_glass_cleanup' EXIT

# -----------------------------------------------------------------------------
# Generate Nextflow params JSON from config.ini
# -----------------------------------------------------------------------------
PARAMS_JSON="${GLASS_NEXTFLOW_PARAMS_JSON:-}"
if [[ -z "$PARAMS_JSON" ]]; then
    PARAMS_JSON="${TMPDIR:-/tmp}/glass_nextflow_params_${timestamp}.json"
    GLASS_LAUNCH_DIR="$REPO_ROOT" GLASS_CONFIG_INI="$CONFIG_PIPELINE_ABS" \
        "$GLASS_PYTHON" "$REPO_ROOT/workflows/nextflow/glass_config_json.py" "$CONFIG_PIPELINE_ABS" >"$PARAMS_JSON"
fi

WORK_DIR="${GLASS_NEXTFLOW_WORKDIR:-$REPO_ROOT/.nextflow_work}"
mkdir -p "$WORK_DIR"

NF_CONFIG="$REPO_ROOT/workflows/nextflow/nextflow.config"
NF_MAIN="$REPO_ROOT/workflows/nextflow/main.nf"

CMD=(
    "$NEXTFLOW_BIN" run "$NF_MAIN"
    "-c" "$NF_CONFIG"
    "-profile" "$MODE"
    "-work-dir" "$WORK_DIR"
    "-params-file" "$PARAMS_JSON"
)
if [[ -n "${GLASS_NEXTFLOW_RUN_NAME:-}" ]]; then
    CMD+=("-name" "$GLASS_NEXTFLOW_RUN_NAME")
fi

if [[ "${GLASS_NEXTFLOW_DEBUG:-0}" == "1" ]]; then
    echo "[DEBUG] GLASS_CONFIG_INI_SOURCE=$GLASS_USER_CONFIG_ABS"
    echo "[DEBUG] GLASS_CONFIG_INI (frozen pipeline)=$CONFIG_PIPELINE_ABS"
    echo "[DEBUG] PARAMS_JSON=$PARAMS_JSON"
    echo "[DEBUG] GLASS_PYTHON=${GLASS_PYTHON:-}"
    echo "[DEBUG] Nextflow command: ${CMD[*]} ${PASSTHRU_ARGS[*]}"
fi

cd "$REPO_ROOT"

# Progress sidecar: always writes results/<run>/.glass/progress.json when enabled.
# TTY roster only when interactive /dev/tty is usable (local default on; slurm default off).
# Disable entirely with GLASS_WATCH_PROGRESS=0. Attach later:
#   ./scripts/glass_watch_rosetta_progress.sh results/<run> --attach
if [[ "${GLASS_WATCH_PROGRESS:-1}" != "0" ]]; then
    _watch_result_dir="$("$GLASS_PYTHON" -c "import json,sys; print(json.load(open(sys.argv[1]))['result_dir'])" "$PARAMS_JSON" 2>/dev/null || true)"
    if [[ -n "${_watch_result_dir}" ]]; then
        mkdir -p "${REPO_ROOT}/${_watch_result_dir}/out_by_position" \
                 "${REPO_ROOT}/${_watch_result_dir}/.glass" 2>/dev/null || true
        # Slurm default: JSON-only (avoids ANSI fights with Nextflow batch logs).
        # Local default: also paint /dev/tty when present (works under tee via --display).
        # Override with GLASS_WATCH_TTY=0|1.
        _want_tty=0
        if [[ "${GLASS_WATCH_TTY:-}" == "1" ]]; then
            _want_tty=1
        elif [[ "${GLASS_WATCH_TTY:-}" == "0" ]]; then
            _want_tty=0
        elif [[ "$MODE" != "slurm" ]]; then
            _want_tty=1
        fi
        _use_tty=0
        if [[ "$_want_tty" == "1" ]] && [[ -e /dev/tty ]] && [[ -r /dev/tty ]] && [[ -w /dev/tty ]]; then
            _use_tty=1
        fi
        if [[ "$MODE" == "slurm" ]]; then
            _watch_interval="${GLASS_WATCH_INTERVAL:-5}"
        else
            _watch_interval="${GLASS_WATCH_INTERVAL:-2}"
        fi
        _watch_cmd=(
            "$GLASS_PYTHON" "$REPO_ROOT/scripts/glass_watch_rosetta_progress.py"
            "${REPO_ROOT}/${_watch_result_dir}"
            --interval "$_watch_interval"
        )
        if [[ "$_use_tty" == "1" ]]; then
            >&2 echo "[GLASS] Live Rosetta progress → .glass/progress.json + /dev/tty (GLASS_WATCH_PROGRESS=0 to disable)"
            _watch_cmd+=(--display /dev/tty)
            "${_watch_cmd[@]}" </dev/null >/dev/null 2>/dev/null &
        else
            >&2 echo "[GLASS] Rosetta progress sidecar → ${_watch_result_dir}/.glass/progress.json (JSON-only; attach with --attach)"
            _watch_cmd+=(--write-json-only)
            "${_watch_cmd[@]}" </dev/null >/dev/null 2>/dev/null &
        fi
        WATCH_PID=$!
    fi
fi

"${CMD[@]}" "${PASSTHRU_ARGS[@]+"${PASSTHRU_ARGS[@]}"}"
_nf_rc=$?
exit "$_nf_rc"

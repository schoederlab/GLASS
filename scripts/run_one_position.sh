#!/usr/bin/env bash
#
# Run Rosetta glycan masking for a single position (Nextflow via run_glycan_masking.sh).
# Usage: run_one_position.sh <pdb_path> <position_string> <enhanced> <glycan_model> <container> <job_output_dir> [batch_id] [batch_size] [total_nstruct]
# Optional batch args (7,8,9): glycans parallel mode — multiple jobs per position share one output dir,
#   one scorefile ({pdb}_position{id}.sc), -nstruct = chunk per job, MPWOD + stagger (see below).
# no_glycans: single job per position, never uses -multiple_processes_writing_to_one_directory.
# Output: <job_output_dir>/{pdb_name}_position{position_id}.sc
# Reads nstruct and RMSD_filter from config.ini (unless overridden by batch args for chunk size).
#
# DEBUG env:
#   GLASS_MASKING_DEBUG=1           — verbose
#   GLASS_MASKING_MPWOD=0           — omit MPWOD for glycans *parallel* batches only (testing)
#   GLASS_PARALLEL_STAGGER_SECONDS  — sleep (batch_id-1)*N before Rosetta in parallel mode (default 2)
#   GLASS_ROSETTA_LOG_TIMESTAMPS=1  — prefix each Rosetta log line with ISO wall-clock time
#                                     (benchmarks; enables per-stage duration parsing)
#   GLASS_APPTAINER_DEBUG=1         — log apptainer launcher (see glass_apptainer.sh)
#
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=glass_apptainer.sh
source "$SCRIPT_DIR/glass_apptainer.sh"
GLASS_ROOT="$(dirname "$SCRIPT_DIR")"
# Allow overriding the config path from the launcher via environment variable.
# Use repo default if unset.
CONFIG_FILE="${GLASS_CONFIG_INI:-${GLASS_ROOT}/config/config.ini}"
if [[ ! -f "$CONFIG_FILE" ]]; then
    echo "Error: config.ini not found at $CONFIG_FILE" >&2
    exit 1
fi

nstruct=$(grep "^nstruct" "$CONFIG_FILE" | cut -d'=' -f2 | tr -d ' ')
rmsd_filter=$(grep "^RMSD_filter" "$CONFIG_FILE" | cut -d'=' -f2 | tr -d ' ')
[[ -n "$nstruct" && -n "$rmsd_filter" ]] || { echo "Error: nstruct or RMSD_filter missing in config.ini." >&2; exit 1; }

# Chain ID for Rosetta residue selection (PDB num + chain, e.g. 123A) — required for multimers.
chain_id_raw=$(grep -m1 "^chain_id" "$CONFIG_FILE" | cut -d'=' -f2- | sed 's/#.*$//' | tr -d '\r' | sed 's/^[[:space:]]*//;s/[[:space:]]*$//')
chain_id="${chain_id_raw%% *}"
if [[ -z "$chain_id" ]]; then
    echo "Error: chain_id missing or empty in $CONFIG_FILE" >&2
    exit 1
fi

# Optional NAG pre-scan (glycans only).
# nag_score_cutoff: bare number = max ΔE in REU; trailing % = max fraction worse than |E_WT|
#   e.g. 5 → ΔE ≤ 5 REU; 5% → ΔE/|E_WT| < 0.05 (≈ 95% of WT score when E_WT < 0).
# Always pass both %%nag_score_cutoff%% and %%nag_pct_cutoff%% (XML declares both).
_ini_bool_true() {
    local v
    v="$(echo "$1" | tr '[:upper:]' '[:lower:]' | tr -d '[:space:]')"
    [[ "$v" == "true" || "$v" == "1" || "$v" == "yes" || "$v" == "on" ]]
}
enable_pre_scan_raw=$(grep -m1 "^enable_pre_scan" "$CONFIG_FILE" 2>/dev/null | cut -d'=' -f2- | sed 's/#.*$//' | tr -d '\r' || true)
nag_score_cutoff_raw=$(grep -m1 "^nag_score_cutoff" "$CONFIG_FILE" 2>/dev/null | cut -d'=' -f2- | sed 's/#.*$//' | tr -d '\r' | sed 's/^[[:space:]]*//;s/[[:space:]]*$//' || true)
nag_score_cutoff_raw="${nag_score_cutoff_raw:-0}"
ENABLE_PRE_SCAN=0
if _ini_bool_true "${enable_pre_scan_raw:-false}"; then
    ENABLE_PRE_SCAN=1
fi

# Parse absolute vs percent cutoff.
NAG_CUTOFF_MODE="abs"
nag_score_cutoff="0"
nag_pct_cutoff="1"
_nag_trim="$(echo "$nag_score_cutoff_raw" | tr -d '[:space:]')"
if [[ "$_nag_trim" == *% ]]; then
    NAG_CUTOFF_MODE="pct"
    _nag_pct_num="${_nag_trim%\%}"
    if [[ ! "$_nag_pct_num" =~ ^[0-9]+([.][0-9]+)?$ ]]; then
        echo "Error: nag_score_cutoff percent must be numeric (got '${nag_score_cutoff_raw}')." >&2
        exit 1
    fi
    # Percent gate uses SimpleMetricFilter comparison_type=lt; shell passes fraction (5% → 0.05).
    nag_pct_cutoff="$(awk -v p="$_nag_pct_num" 'BEGIN { printf "%.10g", p / 100.0 }')"
    nag_score_cutoff="999999"
else
    NAG_CUTOFF_MODE="abs"
    if [[ ! "$_nag_trim" =~ ^-?[0-9]+([.][0-9]+)?$ ]]; then
        echo "Error: nag_score_cutoff must be a number or percent (got '${nag_score_cutoff_raw}')." >&2
        exit 1
    fi
    nag_score_cutoff="$_nag_trim"
    nag_pct_cutoff="1"
fi

# GlycanTreeModeler sampler rounds (config; default 150 if missing/invalid).
glycan_sampler_rounds_raw=$(grep -m1 "^glycan_sampler_rounds" "$CONFIG_FILE" 2>/dev/null | cut -d'=' -f2- | sed 's/#.*$//' | tr -d '\r' | sed 's/^[[:space:]]*//;s/[[:space:]]*$//' || true)
glycan_sampler_rounds="${glycan_sampler_rounds_raw%% *}"
if [[ ! "$glycan_sampler_rounds" =~ ^[1-9][0-9]*$ ]]; then
    glycan_sampler_rounds="150"
fi

# Design of sequon X (N–X–S/T). Default false; true is untested in GLASS.
design_x_raw=$(grep -m1 "^design_x_positions" "$CONFIG_FILE" 2>/dev/null | cut -d'=' -f2- | sed 's/#.*$//' | tr -d '\r' || true)
design_x_positions="false"
if _ini_bool_true "${design_x_raw:-false}"; then
    design_x_positions="true"
fi

pdb_path="$1"
positions="$2"
enhanced="$3"
glycan_model="$4"
container="$5"
job_output_dir="$6"
batch_id="${7:-}"
batch_size="${8:-}"
total_nstruct="${9:-$nstruct}"

# Post-NAG relax for pre-scan: local (neighborhood, default) or full (whole pose).
nag_pre_scan_relax_raw=$(grep -m1 "^nag_pre_scan_relax" "$CONFIG_FILE" 2>/dev/null | cut -d'=' -f2- | sed 's/#.*$//' | tr -d '\r' | sed 's/^[[:space:]]*//;s/[[:space:]]*$//' || true)
nag_pre_scan_relax="$(echo "${nag_pre_scan_relax_raw:-local}" | tr '[:upper:]' '[:lower:]' | awk '{print $1}')"
if [[ "$nag_pre_scan_relax" != "full" ]]; then
    nag_pre_scan_relax="local"
fi

# Map glycan_model → Rosetta ParsedProtocol. Pre-scan keeps results dir naming (glycans) but
# selects glycans_pre_scan[_pct][_full] inside Glycan_Masking.xml.
rosetta_protocol="$glycan_model"
if [[ "$ENABLE_PRE_SCAN" -eq 1 && "$glycan_model" == "glycans" ]]; then
    if [[ "$NAG_CUTOFF_MODE" == "pct" ]]; then
        if [[ "$nag_pre_scan_relax" == "full" ]]; then
            rosetta_protocol="glycans_pre_scan_pct_full"
        else
            rosetta_protocol="glycans_pre_scan_pct"
        fi
    else
        if [[ "$nag_pre_scan_relax" == "full" ]]; then
            rosetta_protocol="glycans_pre_scan_full"
        else
            rosetta_protocol="glycans_pre_scan"
        fi
    fi
fi

# Derive PDB name from path for scorefile naming (e.g. input_files/Hk6a.pdb -> Hk6a)
pdb_name=$(basename "$pdb_path" .pdb)
pdb_name="${pdb_name%.PDB}"

# Filesystem-safe position ID for scorefile naming (e.g. 123,124 -> 123_124)
position_id="${positions//,/_}"

mkdir -p "$job_output_dir"

# Glycans parallel mode: Nextflow passes batch_id, batch_size, total_nstruct — workers share one scorefile + MPWOD.
glycan_parallel=0
if [[ -n "$batch_id" && -n "$batch_size" && "$batch_id" =~ ^[0-9]+$ && "$batch_size" =~ ^[0-9]+$ ]]; then
    glycan_parallel=1
fi

GLASS_PARALLEL_STAGGER_SECONDS="${GLASS_PARALLEL_STAGGER_SECONDS:-2}"
GLASS_MASKING_MPWOD="${GLASS_MASKING_MPWOD:-1}"

# One scorefile per position for all parallel workers (Rosetta coordinates via MPWOD).
scorefile_name="${pdb_name}_position${position_id}.sc"
scorefile_for_rosetta="${scorefile_name}"
scorefile_path="${job_output_dir}/${scorefile_name}"

# Decoy output: silent (default) | pdb
decoy_output_raw=$(grep -m1 "^decoy_output" "$CONFIG_FILE" 2>/dev/null | cut -d'=' -f2- | sed 's/#.*$//' | tr -d '\r' | sed 's/^[[:space:]]*//;s/[[:space:]]*$//' || true)
decoy_output="$(echo "${decoy_output_raw:-silent}" | tr '[:upper:]' '[:lower:]' | awk '{print $1}')"
if [[ "$decoy_output" != "pdb" ]]; then
    decoy_output="silent"
fi

# Per-job chunk size when parallel; otherwise full nstruct.
if [[ "$glycan_parallel" -eq 1 ]]; then
    start_index=$(( (batch_id - 1) * batch_size ))
    remaining=$(( total_nstruct - start_index ))
    if [[ "$remaining" -le 0 ]]; then
        echo "Batch $batch_id has no remaining structures; skipping."
        exit 0
    fi
    effective_nstruct="$batch_size"
    if [[ "$remaining" -lt "$batch_size" ]]; then
        effective_nstruct="$remaining"
    fi
    silent_name="${pdb_name}_position${position_id}_batch${batch_id}.out"
else
    effective_nstruct="$nstruct"
    silent_name="${pdb_name}_position${position_id}.out"
fi

# Decoy output mode (config decoy_output):
#   silent — binary silent only; no per-decoy PDBs (−out:pdb false). Extract later.
#   pdb    — write all decoy PDBs directly (legacy; no silent file).
_EXTRA_DECOY_OUT=()
if [[ "$decoy_output" == "silent" ]]; then
    _EXTRA_DECOY_OUT=(
        -out:file:silent "$silent_name"
        -out:file:silent_struct_type binary
        -out:pdb false
    )
else
    _EXTRA_DECOY_OUT=(
        -out:pdb true
    )
fi

if [[ "$positions" =~ , ]]; then
    suffix=$(echo "$positions" | tr ',' '_')
else
    suffix="$positions"
fi

# Rosetta Index / SimpleGlycosylateMover: use PDB number + chain (e.g. 123A,124A) so the site is unambiguous in multimers.
# DEBUG: GLASS_MASKING_DEBUG=1 prints qualified start string.
start_qualified=""
IFS=',' read -ra _pos_parts <<< "${positions//_/,}"
for _p in "${_pos_parts[@]}"; do
    _p="${_p//[[:space:]]/}"
    [[ -z "$_p" ]] && continue
    if [[ -n "$start_qualified" ]]; then
        start_qualified+=","
    fi
    start_qualified+="${_p}${chain_id}"
done

# Parallel workers append separate logs so output is readable (all share one scorefile).
if [[ "$glycan_parallel" -eq 1 ]]; then
    LOG_FILE="${job_output_dir}/run_batch${batch_id}.log"
else
    LOG_FILE="${job_output_dir}/run.log"
fi

echo "Starting single-position run: positions=${positions} chain=${chain_id} rosetta_start=${start_qualified} -> $job_output_dir (scorefile=${scorefile_for_rosetta}, nstruct=$effective_nstruct, parallel=${glycan_parallel}, decoy_output=${decoy_output}, protocol=${rosetta_protocol}, enable_pre_scan=${ENABLE_PRE_SCAN}, nag_pre_scan_relax=${nag_pre_scan_relax}, nag_cutoff_mode=${NAG_CUTOFF_MODE}, nag_score_cutoff=${nag_score_cutoff}, nag_pct_cutoff=${nag_pct_cutoff}, glycan_sampler_rounds=${glycan_sampler_rounds})"

# Debug toggle (easy to remove): set GLASS_MASKING_DEBUG=1 to print more info.
GLASS_MASKING_DEBUG="${GLASS_MASKING_DEBUG:-0}"

# Helper: detect whether an existing scorefile is just our minimal placeholder.
is_placeholder_scorefile() {
    local f="$1"
    [[ -f "$f" ]] || return 1
    # Placeholder is exactly two lines: "SEQUENCE" and "SCORE"
    local nlines
    nlines="$(wc -l < "$f" 2>/dev/null || echo 0)"
    [[ "$nlines" -eq 2 ]] || return 1
    local l1 l2
    l1="$(head -n 1 "$f" 2>/dev/null || true)"
    l2="$(sed -n '2p' "$f" 2>/dev/null || true)"
    [[ "$l1" == "SEQUENCE" && "$l2" == "SCORE" ]]
}

# Cache skip: only for non-parallel runs. Parallel workers share one scorefile — never skip or only
# the first job would run Rosetta.
if [[ "$glycan_parallel" -eq 0 ]]; then
    if [[ -f "${scorefile_path}" ]] && ! is_placeholder_scorefile "${scorefile_path}"; then
        [[ "${GLASS_MASKING_DEBUG}" == "1" ]] && echo "[DEBUG] Scorefile exists; skipping Rosetta: ${scorefile_path}" >&2
        echo "Done (cached): ${scorefile_path}"
        exit 0
    fi
fi

# Stagger parallel container starts so processes do not launch at identical wall times.
if [[ "$glycan_parallel" -eq 1 ]] && [[ "${GLASS_PARALLEL_STAGGER_SECONDS}" =~ ^[0-9]+$ ]] && [[ "${GLASS_PARALLEL_STAGGER_SECONDS}" -gt 0 ]]; then
    _sleep_sec=$(( (batch_id - 1) * GLASS_PARALLEL_STAGGER_SECONDS ))
    if [[ "${_sleep_sec}" -gt 0 ]]; then
        [[ "${GLASS_MASKING_DEBUG}" == "1" ]] && echo "[DEBUG] Stagger sleep ${_sleep_sec}s (batch_id=${batch_id})" >&2
        sleep "${_sleep_sec}"
    fi
fi

# MPWOD: only for glycans parallel batches (multiple jobs sharing one scorefile/dir).
# no_glycans runs as a single job per position — MPWOD must NOT be set, otherwise
# Rosetta skips writing the column-header row (assumes a sibling process wrote it) and the scorefile
# ends up with only SEQUENCE/SCORE lines and data rows but no field-name header.
_EXTRA_MPWOD=()
if [[ "$glycan_model" == "glycans" ]] && [[ "$glycan_parallel" -eq 1 ]]; then
    if [[ "${GLASS_MASKING_MPWOD}" != "0" ]]; then
        _EXTRA_MPWOD=(-multiple_processes_writing_to_one_directory)
    fi
fi

# Determine container backend from config (docker or apptainer); default to docker.
container_backend=$(grep "^container_backend" "$CONFIG_FILE" | cut -d'=' -f2 | tr -d '[:space:]')
if [[ -z "$container_backend" ]]; then
    container_backend="docker"
fi
rosetta_apptainer_image=$(grep "^rosetta_apptainer_image" "$CONFIG_FILE" | cut -d'=' -f2 | sed 's/^[[:space:]]*//;s/[[:space:]]*$//')

# Optional ISO timestamps on every Rosetta log line (benchmarks / stage timing).
_ts_raw="$(echo "${GLASS_ROSETTA_LOG_TIMESTAMPS:-0}" | tr '[:upper:]' '[:lower:]' | tr -d '[:space:]')"
_ROSETTA_LOG_TS=0
if [[ "$_ts_raw" == "1" || "$_ts_raw" == "true" || "$_ts_raw" == "yes" || "$_ts_raw" == "on" ]]; then
    _ROSETTA_LOG_TS=1
fi
_TS_PREFIX_PY="${SCRIPT_DIR}/prefix_log_timestamps.py"
if [[ "$_ROSETTA_LOG_TS" -eq 1 ]]; then
    if [[ ! -f "$_TS_PREFIX_PY" ]]; then
        echo "Error: GLASS_ROSETTA_LOG_TIMESTAMPS=1 but missing $_TS_PREFIX_PY" >&2
        exit 1
    fi
    [[ "${GLASS_MASKING_DEBUG}" == "1" ]] && echo "[DEBUG] Rosetta log timestamps ON → $LOG_FILE" >&2
fi

# Shared Rosetta argv after the container launcher (docker/apptainer + image differ).
_ROSETTA_ARGS=(
    rosetta_scripts
    -s "$pdb_path"
    -parser:protocol "scripts/Glycan_Masking.xml"
    -parser:script_vars "start=$start_qualified" "enhanced=$enhanced" "protocol=$rosetta_protocol" "rmsd_cutoff=$rmsd_filter" "nag_score_cutoff=$nag_score_cutoff" "nag_pct_cutoff=$nag_pct_cutoff" "glycan_sampler_rounds=$glycan_sampler_rounds" "design_x_positions=$design_x_positions"
    -out:suffix _"$suffix"
    -scorefile "$scorefile_for_rosetta"
    -out:path:all "$job_output_dir"
    -nstruct "$effective_nstruct"
    -in:file:native "$pdb_path"
    -pdb_comments
    -ignore_unrecognized_res
    -ignore_zero_occupancy false
    -include_sugars
    -beta -ex1 -ex2 -use_input_sc
    "${_EXTRA_DECOY_OUT[@]}"
    "${_EXTRA_MPWOD[@]}"
)

rosetta_exit_code=0
case "$container_backend" in
  apptainer)
    image="${rosetta_apptainer_image:-$container}"
    if [[ -z "$image" ]]; then
        echo "Error: container_backend=apptainer but rosetta_apptainer_image is not set in config.ini and no image was passed." >&2
        exit 1
    fi
    # We want to gracefully handle Rosetta exits due to filters.
    # Temporarily disable 'exit-on-error' to capture exit code.
    # glass_apptainer_run adds --cleanenv (Slurm PMI/MPI env otherwise breaks Rosetta MPI_Init).
    set +e
    if [[ "$_ROSETTA_LOG_TS" -eq 1 ]]; then
        glass_apptainer_run "$image" \
            "${_ROSETTA_ARGS[@]}" 2>&1 \
            | python3 -u "$_TS_PREFIX_PY" >> "$LOG_FILE"
        rosetta_exit_code=${PIPESTATUS[0]}
    else
        glass_apptainer_run "$image" \
            "${_ROSETTA_ARGS[@]}" \
            >> "$LOG_FILE" 2>&1
        rosetta_exit_code=$?
    fi
    set -e
    ;;
  *)
    # Default: Docker, run as current user so outputs are owned by the caller.
    # We want to gracefully handle Rosetta exits due to filters.
    # Temporarily disable 'exit-on-error' to capture exit code.
    set +e
    if [[ "$_ROSETTA_LOG_TS" -eq 1 ]]; then
        docker run -u "$(id -u):$(id -g)" -v "$(pwd)":/workspace -w /workspace "$container" \
            "${_ROSETTA_ARGS[@]}" 2>&1 \
            | python3 -u "$_TS_PREFIX_PY" >> "$LOG_FILE"
        rosetta_exit_code=${PIPESTATUS[0]}
    else
        docker run -u "$(id -u):$(id -g)" -v "$(pwd)":/workspace -w /workspace "$container" \
            "${_ROSETTA_ARGS[@]}" \
            >> "$LOG_FILE" 2>&1
        rosetta_exit_code=$?
    fi
    set -e
    ;;
esac

# Decide success/failure based on both exit code and expected output.
if [[ "${GLASS_MASKING_DEBUG}" == "1" ]]; then
    echo "[DEBUG] Rosetta exit code: ${rosetta_exit_code}" >&2
    echo "[DEBUG] Expected scorefile: ${scorefile_path}" >&2
    echo "[DEBUG] chain_id=${chain_id} start_qualified=${start_qualified}" >&2
fi

# If Rosetta exited non-zero OR the expected scorefile is missing, write a placeholder.
# Parallel workers share one scorefile: do not overwrite real data written by a sibling process.
if [[ "${rosetta_exit_code}" -ne 0 || ! -f "${scorefile_path}" ]]; then
    if [[ "${glycan_parallel}" -eq 1 ]] && [[ -f "${scorefile_path}" ]] && ! is_placeholder_scorefile "${scorefile_path}"; then
        [[ "${GLASS_MASKING_DEBUG}" == "1" ]] && echo "[DEBUG] Parallel job exit ${rosetta_exit_code}; shared scorefile already has rows — not touching." >&2
    else
        echo "[WARN] Glycan masking did not produce a valid scorefile for positions='${positions}' (batch_id='${batch_id:-}'). Writing placeholder. Check ${LOG_FILE}" >&2
        if [[ ! -f "${scorefile_path}" ]]; then
            printf "SEQUENCE\nSCORE\n" > "${scorefile_path}"
        fi
    fi
fi

echo "Done: ${scorefile_path}"

# Always exit 0 so Nextflow can continue sibling jobs; failures are placeholders + logs.
exit 0

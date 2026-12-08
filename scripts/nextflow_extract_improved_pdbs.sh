#!/usr/bin/env bash
# After global merge: extract best decoy PDB per position from silent files
# (highest PTM, then lowest design ΔE). No-op when decoy_output=pdb or
# extract_improved_pdbs=false.
#
# Usage (Nextflow / postprocess):
#   nextflow_extract_improved_pdbs.sh <launch_dir> <result_dir_rel> <config_ini>
#
# DEBUG: GLASS_EXTRACT_DEBUG=1
set -euo pipefail

LAUNCH_DIR="${1:?launch_dir required}"
RESULT_DIR="${2:?result_dir required}"
CONFIG_FILE="${3:?config.ini required}"

cd "$LAUNCH_DIR"

_ini_val() {
  local key="$1"
  grep -m1 -E "^${key}[[:space:]]*=" "$CONFIG_FILE" 2>/dev/null \
    | cut -d'=' -f2- | sed 's/#.*$//' | tr -d '\r' | sed 's/^[[:space:]]*//;s/[[:space:]]*$//' || true
}

_ini_bool_true() {
  local v
  v="$(echo "$1" | tr '[:upper:]' '[:lower:]' | tr -d '[:space:]')"
  [[ "$v" == "true" || "$v" == "1" || "$v" == "yes" || "$v" == "on" ]]
}

decoy_output="$(_ini_val decoy_output | tr '[:upper:]' '[:lower:]' | awk '{print $1}')"
[[ -n "$decoy_output" ]] || decoy_output="silent"
extract_raw="$(_ini_val extract_improved_pdbs)"
# Default true when key missing
if [[ -z "$extract_raw" ]]; then
  extract_raw="true"
fi

if [[ "$decoy_output" != "silent" ]]; then
  echo "[GLASS] decoy_output=${decoy_output}: skip improved PDB extract"
  exit 0
fi
if ! _ini_bool_true "$extract_raw"; then
  echo "[GLASS] extract_improved_pdbs=false: skip improved PDB extract"
  exit 0
fi

if [[ ! -d "$RESULT_DIR/out_by_position" ]]; then
  echo "[WARN] missing $RESULT_DIR/out_by_position; skip extract" >&2
  exit 0
fi

echo "[GLASS] Extracting best decoy PDBs (max PTM, then min ΔE) under $RESULT_DIR"
# --force so ranking (PTM/ΔE) always wins over any older total_score-based *_best.pdb
python3 scripts/extract_improved_pdbs.py --repo "$LAUNCH_DIR" --force "$RESULT_DIR"

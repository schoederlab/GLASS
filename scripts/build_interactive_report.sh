#!/usr/bin/env bash
# Build additive interactive HTML analysis viewer from an existing GLASS results run.
# Does not modify pipeline/analysis code — reads CSV + PDBs already on disk.
#
# Usage:
#   ./scripts/build_interactive_report.sh results/Hk6a_..._glycans_YYYYMMDD_HHMMSS
#   ./scripts/build_interactive_report.sh --latest
#   ./scripts/build_interactive_report.sh --latest --copy-pdbs --chain-id A
#
# DEBUG: GLASS_HTML_VIEW_DEBUG=1
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$SCRIPT_DIR")"

RESULT_DIR=""
EXTRA=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --latest)
      RESULT_DIR="$(
        ls -1dt "$ROOT"/results/*/analysis_results 2>/dev/null \
          | head -1 \
          | sed 's|/analysis_results$||'
      )"
      if [[ -z "${RESULT_DIR}" ]]; then
        echo "Error: no results/*/analysis_results found under $ROOT/results" >&2
        exit 1
      fi
      shift
      ;;
    --copy-pdbs)
      EXTRA+=(--copy-pdbs)
      shift
      ;;
    --chain-id)
      if [[ $# -lt 2 ]]; then
        echo "Error: --chain-id requires a value" >&2
        exit 1
      fi
      EXTRA+=(--chain-id "$2")
      shift 2
      ;;
    --chain-id=*)
      EXTRA+=(--chain-id "${1#*=}")
      shift
      ;;
    -h|--help)
      sed -n '2,12p' "$0" | sed 's/^# \{0,1\}//'
      exit 0
      ;;
    -*)
      echo "Unknown option: $1" >&2
      exit 1
      ;;
    *)
      RESULT_DIR="$1"
      shift
      ;;
  esac
done

if [[ -z "$RESULT_DIR" ]]; then
  echo "Usage: $0 <result_dir> | --latest [--copy-pdbs] [--chain-id A]" >&2
  exit 1
fi
# Resolve relative to repo if needed
if [[ "$RESULT_DIR" != /* ]]; then
  RESULT_DIR="$ROOT/$RESULT_DIR"
fi

exec python3 "$ROOT/analysis/build_interactive_report.py" \
  --result-dir "$RESULT_DIR" \
  --repo "$ROOT" \
  "${EXTRA[@]+"${EXTRA[@]}"}"

#!/usr/bin/env bash
# Extract best-scoring decoy PDBs from Rosetta binary silent files under a GLASS results run.
#
# Usage:
#   ./scripts/extract_improved_pdbs.sh results/<pdb>_<glycan>_<stamp>
#   ./scripts/extract_improved_pdbs.sh results/... --position 7 --dry-run
#
# Requires decoy_output=silent (default) job outputs (*.out). Uses docker/apptainer extract_pdbs
# from config.ini (or results/.../.glass/run_config.ini).
#
# DEBUG: GLASS_EXTRACT_DEBUG=1
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$SCRIPT_DIR")"

if [[ $# -lt 1 ]]; then
  sed -n '2,14p' "$0" | sed 's/^# \{0,1\}//'
  exit 1
fi

RESULT="${1:?}"
shift || true

if [[ ! -d "$RESULT" ]]; then
  # Allow relative to repo
  if [[ -d "$ROOT/$RESULT" ]]; then
    RESULT="$ROOT/$RESULT"
  else
    echo "Error: result dir not found: $RESULT" >&2
    exit 2
  fi
fi

exec python3 "$ROOT/scripts/extract_improved_pdbs.py" --repo "$ROOT" "$RESULT" "$@"

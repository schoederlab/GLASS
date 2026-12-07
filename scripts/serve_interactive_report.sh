#!/usr/bin/env bash
# Build (if needed) and serve the interactive HTML viewer for a GLASS results run.
#
# Usage:
#   ./scripts/serve_interactive_report.sh --latest
#   ./scripts/serve_interactive_report.sh results/Hk6a_..._glycans_YYYYMMDD_HHMMSS
#   ./scripts/serve_interactive_report.sh --list
#   ./scripts/serve_interactive_report.sh --latest --port 8765 --no-rebuild
#
# Open the printed URL in a browser (PDB fetch needs http://, not file://).
# DEBUG: GLASS_HTML_VIEW_DEBUG=1
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$SCRIPT_DIR")"

RESULT_DIR=""
PORT="${GLASS_HTML_PORT:-8765}"
REBUILD=1
LIST=0
EXTRA=()

list_runs() {
  local found=0
  # Newest analysis_results first
  while IFS= read -r ar; do
    [[ -z "$ar" ]] && continue
    found=1
    local run
    run="$(dirname "$ar")"
    local tag="no interactive yet"
    if [[ -f "$ar/interactive/index.html" ]]; then
      tag="interactive ready"
    fi
    # Prefer relative path from repo for copy-paste
    local rel="${run#"$ROOT"/}"
    printf "  %s  (%s)\n" "$rel" "$tag"
  done < <(ls -1dt "$ROOT"/results/*/analysis_results 2>/dev/null || true)
  if [[ "$found" -eq 0 ]]; then
    echo "No results/*/analysis_results found under $ROOT/results" >&2
    return 1
  fi
}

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
    --list)
      LIST=1
      shift
      ;;
    --port)
      PORT="${2:?}"
      shift 2
      ;;
    --port=*)
      PORT="${1#*=}"
      shift
      ;;
    --no-rebuild)
      REBUILD=0
      shift
      ;;
    --copy-pdbs)
      EXTRA+=(--copy-pdbs)
      shift
      ;;
    --chain-id)
      EXTRA+=(--chain-id "${2:?}")
      shift 2
      ;;
    --chain-id=*)
      EXTRA+=(--chain-id "${1#*=}")
      shift
      ;;
    -h|--help)
      sed -n '2,14p' "$0" | sed 's/^# \{0,1\}//'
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

if [[ "$LIST" -eq 1 ]]; then
  echo "GLASS result runs with analysis_results/ (newest first):"
  list_runs
  echo
  echo "Serve one with:"
  echo "  ./scripts/serve_interactive_report.sh results/<run_dir>"
  echo "  ./scripts/serve_interactive_report.sh --latest"
  exit 0
fi

if [[ -z "$RESULT_DIR" ]]; then
  echo "Usage: $0 <result_dir> | --latest | --list [--port N] [--no-rebuild]" >&2
  echo "Tip: ./scripts/serve_interactive_report.sh --list" >&2
  exit 1
fi
if [[ "$RESULT_DIR" != /* ]]; then
  RESULT_DIR="$ROOT/$RESULT_DIR"
fi
if [[ ! -d "$RESULT_DIR/analysis_results" ]]; then
  echo "Error: missing analysis_results/ under $RESULT_DIR" >&2
  exit 1
fi

INTERACTIVE="$RESULT_DIR/analysis_results/interactive"
if [[ "$REBUILD" -eq 1 ]] || [[ ! -f "$INTERACTIVE/index.html" ]]; then
  echo "Building interactive report for: ${RESULT_DIR#"$ROOT"/}"
  python3 "$ROOT/analysis/build_interactive_report.py" \
    --result-dir "$RESULT_DIR" \
    --repo "$ROOT" \
    "${EXTRA[@]+"${EXTRA[@]}"}"
else
  echo "Using existing report: ${INTERACTIVE#"$ROOT"/}"
fi

if [[ ! -f "$INTERACTIVE/index.html" ]]; then
  echo "Error: interactive/index.html was not created" >&2
  exit 1
fi

# If port busy, try the next few ports.
pick_port() {
  local p="$1"
  local i
  for i in $(seq 0 20); do
    local try=$((p + i))
    if ! (echo >/dev/tcp/127.0.0.1/"$try") 2>/dev/null; then
      echo "$try"
      return 0
    fi
  done
  echo "$p"
}

PORT="$(pick_port "$PORT")"
URL="http://127.0.0.1:${PORT}/"

echo
echo "Serving: ${INTERACTIVE#"$ROOT"/}"
echo "Open:    $URL"
echo "(Ctrl+C to stop)"
echo

cd "$INTERACTIVE"
exec python3 -m http.server "$PORT" --bind 127.0.0.1

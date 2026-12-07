#!/usr/bin/env bash
# Start one local server with a hub page to pick any GLASS results run.
#
# Usage:
#   ./scripts/serve_interactive_hub.sh
#   ./scripts/serve_interactive_hub.sh --build-missing   # also build viewers that are missing
#   ./scripts/serve_interactive_hub.sh --port 8765
#
# Opens: http://127.0.0.1:<port>/results/interactive_hub/
# Serve root = GLASS repo (needed so each run's models/ paths resolve).
#
# DEBUG: GLASS_HTML_VIEW_DEBUG=1
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$SCRIPT_DIR")"

PORT="${GLASS_HTML_PORT:-8765}"
BUILD_MISSING=0
EXTRA=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --port)
      PORT="${2:?}"
      shift 2
      ;;
    --port=*)
      PORT="${1#*=}"
      shift
      ;;
    --build-missing)
      BUILD_MISSING=1
      shift
      ;;
    --chain-id)
      EXTRA+=(--chain-id "${2:?}")
      shift 2
      ;;
    -h|--help)
      sed -n '2,14p' "$0" | sed 's/^# \{0,1\}//'
      exit 0
      ;;
    *)
      echo "Unknown option: $1" >&2
      exit 1
      ;;
  esac
done

pick_port() {
  local p="$1" i try
  for i in $(seq 0 20); do
    try=$((p + i))
    if ! (echo >/dev/tcp/127.0.0.1/"$try") 2>/dev/null; then
      echo "$try"
      return 0
    fi
  done
  echo "$p"
}

HUB_ARGS=()
if [[ "$BUILD_MISSING" -eq 1 ]]; then
  HUB_ARGS+=(--build-missing)
fi

cd "$ROOT/analysis"
python3 build_interactive_hub.py --repo "$ROOT" "${HUB_ARGS[@]+"${HUB_ARGS[@]}"}" "${EXTRA[@]+"${EXTRA[@]}"}"
cd "$ROOT"

PORT="$(pick_port "$PORT")"
URL="http://127.0.0.1:${PORT}/results/interactive_hub/"

echo
echo "Hub URL: $URL"
echo "Serving repo root (Ctrl+C to stop)"
echo

# Prefer opening the hub in a browser when possible (non-fatal).
if command -v xdg-open >/dev/null 2>&1; then
  (sleep 0.4 && xdg-open "$URL" >/dev/null 2>&1) &
elif command -v open >/dev/null 2>&1; then
  (sleep 0.4 && open "$URL" >/dev/null 2>&1) &
fi

exec python3 -m http.server "$PORT" --bind 127.0.0.1

#!/usr/bin/env bash
# Localhost interactive GLASS run launcher (3D residue pick + session config + Nextflow).
#
# Additive only: never edits config/config.ini; no Nextflow/pipeline hooks.
# Session overlays live under results/_launcher_sessions/<stamp>/.
#
# Usage:
#   ./scripts/serve_run_launcher.sh
#   ./scripts/serve_run_launcher.sh --port 8787
#   GLASS_LAUNCHER_DEBUG=1 ./scripts/serve_run_launcher.sh
#
# Opens: http://127.0.0.1:<port>/
#
# DEBUG: GLASS_LAUNCHER_DEBUG=1
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$SCRIPT_DIR")"

PORT="${GLASS_LAUNCHER_PORT:-8787}"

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
    -h|--help)
      sed -n '2,16p' "$0" | sed 's/^# \{0,1\}//'
      exit 0
      ;;
    *)
      echo "Unknown option: $1" >&2
      exit 1
      ;;
  esac
done

# If our preferred port already hosts a GLASS run_launcher, replace it so
# browser tabs keep working after code updates (avoids stale /api 404 HTML).
stop_existing_launcher() {
  local p="$1"
  local pid cmdline
  pid="$(ss -ltnp 2>/dev/null | awk -v p=":$p" '
    index($0, p) {
      if (match($0, /pid=[0-9]+/)) {
        print substr($0, RSTART+4, RLENGTH-4)
        exit
      }
    }')"
  [[ -n "${pid:-}" ]] || return 0
  cmdline="$(ps -p "$pid" -o args= 2>/dev/null || true)"
  if [[ "$cmdline" == *run_launcher/server.py* ]] || [[ "$cmdline" == *serve_run_launcher* ]]; then
    echo "Replacing existing GLASS launcher on :$p (pid $pid)…"
    kill "$pid" 2>/dev/null || true
    # Wait briefly for the port to free.
    local i
    for i in $(seq 1 20); do
      if ! (echo >/dev/tcp/127.0.0.1/"$p") 2>/dev/null; then
        return 0
      fi
      sleep 0.1
    done
  fi
}

pick_port() {
  local p="$1" i try
  for i in $(seq 0 20); do
    try=$((p + i))
    if ! (echo >/dev/tcp/127.0.0.1/"$try") 2>/dev/null; then
      echo "$try"
      return 0
    fi
  done
  return 1
}

stop_existing_launcher "$PORT"
# After SIGTERM the old process may still hold the socket briefly; wait until free.
for _i in $(seq 1 50); do
  if ! (echo >/dev/tcp/127.0.0.1/"$PORT") 2>/dev/null; then
    break
  fi
  sleep 0.1
done
if ! PORT="$(pick_port "$PORT")"; then
  echo "Error: no free port in range ${GLASS_LAUNCHER_PORT:-8787}–$(( ${GLASS_LAUNCHER_PORT:-8787} + 20 ))." >&2
  exit 1
fi
URL="http://127.0.0.1:${PORT}/"

echo
echo "Starting GLASS run launcher on $URL"
echo "Session overlays: results/_launcher_sessions/"
echo "Ctrl+C stops the server only (use Stop in the UI to terminate Nextflow)."
echo

cd "$ROOT"
# Start server in background so we can wait until it accepts connections before
# opening a browser (avoids "unable to connect" from opening too early / bind race).
python3 "$ROOT/analysis/run_launcher/server.py" --repo "$ROOT" --host 127.0.0.1 --port "$PORT" &
SERVER_PID=$!
cleanup() {
  if kill -0 "$SERVER_PID" 2>/dev/null; then
    kill "$SERVER_PID" 2>/dev/null || true
    wait "$SERVER_PID" 2>/dev/null || true
  fi
}
trap cleanup INT TERM

ready=0
for _i in $(seq 1 50); do
  if ! kill -0 "$SERVER_PID" 2>/dev/null; then
    echo "Error: launcher server exited before becoming ready (pid $SERVER_PID)." >&2
    wait "$SERVER_PID" 2>/dev/null || true
    exit 1
  fi
  if (echo >/dev/tcp/127.0.0.1/"$PORT") 2>/dev/null; then
    ready=1
    break
  fi
  sleep 0.1
done
if [[ "$ready" -ne 1 ]]; then
  echo "Error: launcher did not accept connections on $URL within 5s." >&2
  cleanup
  exit 1
fi

echo "Ready: $URL"
if command -v xdg-open >/dev/null 2>&1; then
  (xdg-open "$URL" >/dev/null 2>&1) &
elif command -v open >/dev/null 2>&1; then
  (open "$URL" >/dev/null 2>&1) &
fi

wait "$SERVER_PID"
trap - INT TERM

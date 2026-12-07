#!/usr/bin/env bash
# Live Rosetta progress for a GLASS results run (sidecar / attach to Nextflow).
# Writes results/<run>/.glass/progress.json; optional TTY roster.
# Usage:
#   ./scripts/glass_watch_rosetta_progress.sh
#   ./scripts/glass_watch_rosetta_progress.sh results/Hk6a_..._glycans_YYYYMMDD_HHMMSS
#   ./scripts/glass_watch_rosetta_progress.sh --latest --interval 1
#   ./scripts/glass_watch_rosetta_progress.sh results/<run> --write-json-only   # HPC-safe
#   ./scripts/glass_watch_rosetta_progress.sh results/<run> --attach            # TTY from JSON
#
# Poll: local ~2–5s; HPC/NFS ~5–10s (--interval / GLASS_WATCH_INTERVAL).
# DEBUG: GLASS_WATCH_DEBUG=1
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$SCRIPT_DIR")"
exec python3 "$SCRIPT_DIR/glass_watch_rosetta_progress.py" --repo "$ROOT" "$@"

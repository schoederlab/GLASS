#!/usr/bin/env python3
"""Prefix each stdin line with an ISO wall-clock timestamp.

Used by run_one_position.sh when GLASS_ROSETTA_LOG_TIMESTAMPS=1 so benchmark
collectors can recover per-stage durations from BEGIN MOVER / BEGIN FILTER lines.

DEBUG: GLASS_TS_PREFIX_DEBUG=1 prints a startup line to stderr.
"""
from __future__ import annotations

import os
import sys
from datetime import datetime


def main() -> int:
    debug = os.environ.get("GLASS_TS_PREFIX_DEBUG", "").strip().lower() in (
        "1",
        "true",
        "yes",
        "on",
    )
    if debug:
        print("[DEBUG] prefix_log_timestamps: started", file=sys.stderr, flush=True)
    # Local wall clock (matches HPC node time where the container runs).
    # Keep timezone-aware ISO for unambiguous parsing.
    for line in sys.stdin:
        now = datetime.now().astimezone()
        ts = now.isoformat(timespec="milliseconds")
        sys.stdout.write(f"[{ts}] {line}")
        sys.stdout.flush()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

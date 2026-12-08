#!/usr/bin/env python3
"""Run the full GLASS benchmark suite: launch → collect → summarize.

Uses the same Nextflow entrypoint as production
(``./run_glass_nextflow.sh local|slurm``) for each matrix cell, then aggregates
script-compute timings (not HPC queue wall).

Typical usage (from repo root)::

    python benchmarks/run_benchmarks.py local --all
    python benchmarks/run_benchmarks.py slurm --group nag_prescan

Or via the HPC-friendly shell front-end (SBATCH headers, venv activation)::

    ./benchmarks/run_benchmarks.sh local --all
    sbatch benchmarks/run_benchmarks.sh slurm --all

DEBUG: GLASS_BENCH_DEBUG=1
"""
from __future__ import annotations

import argparse
import os
import sys
from datetime import datetime
from pathlib import Path
from typing import List, Optional


BENCH_DIR = Path(__file__).resolve().parent
REPO_ROOT = BENCH_DIR.parent
ARTIFACTS = BENCH_DIR / "artifacts"
MANIFEST = ARTIFACTS / "manifest.jsonl"
TIMINGS = ARTIFACTS / "timings.csv"
SUMMARY = ARTIFACTS / "summary"

# Import sibling modules as scripts (same directory).
sys.path.insert(0, str(BENCH_DIR))
import collect_timings  # noqa: E402
import run_matrix  # noqa: E402
import summarize_benchmarks  # noqa: E402


def _dbg(msg: str) -> None:
    if os.environ.get("GLASS_BENCH_DEBUG", "").strip().lower() in (
        "1",
        "true",
        "yes",
        "on",
    ):
        print(f"[DEBUG] run_benchmarks: {msg}", file=sys.stderr, flush=True)


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument(
        "profile",
        nargs="?",
        default="local",
        choices=("local", "slurm"),
        help="Nextflow profile (same as ./run_glass_nextflow.sh local|slurm)",
    )
    ap.add_argument(
        "--group",
        action="append",
        dest="groups",
        help="Matrix group (matrices/*.yaml stem). Repeatable. Default with --all.",
    )
    ap.add_argument(
        "--all",
        action="store_true",
        help="Run all matrices under benchmarks/matrices/",
    )
    ap.add_argument(
        "--stamp",
        default="",
        help="Shared stamp suffix for this suite (default: YYYYMMDD_HHMMSS)",
    )
    ap.add_argument(
        "--dry-run",
        action="store_true",
        help="Only write INIs/manifest; skip Nextflow, collect, and summarize",
    )
    ap.add_argument(
        "--skip-launch",
        action="store_true",
        help="Skip matrix launch; only collect + summarize from existing manifest",
    )
    ap.add_argument(
        "--skip-collect",
        action="store_true",
        help="Skip collect/summarize (launch only)",
    )
    ap.add_argument(
        "--fail-fast",
        action="store_true",
        help="Stop launching further cells if one Nextflow run fails "
        "(default: continue so partial timings can still be collected)",
    )
    ap.add_argument(
        "--manifest",
        type=Path,
        default=MANIFEST,
        help="Manifest JSONL path",
    )
    ap.add_argument(
        "--timings",
        type=Path,
        default=TIMINGS,
        help="Output timings CSV",
    )
    ap.add_argument(
        "--summary-outdir",
        type=Path,
        default=SUMMARY,
        help="Summary tables/plots directory",
    )
    args = ap.parse_args(argv)

    if not args.skip_launch and not args.all and not args.groups:
        ap.error("Specify --group NAME and/or --all (or --skip-launch)")

    stamp = args.stamp.strip() or datetime.now().strftime("%Y%m%d_%H%M%S")
    ARTIFACTS.mkdir(parents=True, exist_ok=True)

    launch_rc = 0
    if not args.skip_launch:
        matrix_argv: List[str] = ["--profile", args.profile, "--stamp", stamp]
        if args.dry_run:
            matrix_argv.append("--dry-run")
        if args.fail_fast:
            matrix_argv.append("--fail-fast")
        if args.all:
            matrix_argv.append("--all")
        for g in args.groups or []:
            matrix_argv.extend(["--group", g])

        # Point run_matrix at the same manifest path the user requested.
        # run_matrix uses module-level MANIFEST; temporarily align if needed.
        prev_manifest = run_matrix.MANIFEST
        run_matrix.MANIFEST = Path(args.manifest)
        try:
            print(
                f"[1/3] Launching benchmark matrix "
                f"(profile={args.profile}, stamp={stamp})…"
            )
            launch_rc = run_matrix.main(matrix_argv)
        finally:
            run_matrix.MANIFEST = prev_manifest

        if launch_rc != 0:
            print(
                f"[WARN] One or more matrix cells failed (rc={launch_rc})",
                file=sys.stderr,
            )
            if args.fail_fast or args.dry_run:
                return launch_rc
        else:
            print("[1/3] Launch finished OK")
    else:
        print("[1/3] Skipping launch (--skip-launch)")

    if args.dry_run:
        print("Dry-run complete — no collect/summarize.")
        return launch_rc

    if args.skip_collect:
        print("[2/3] Skipping collect/summarize (--skip-collect)")
        return launch_rc

    print(f"[2/3] Collecting timings from {args.manifest}…")
    collect_rc = collect_timings.main(
        ["--manifest", str(args.manifest), "--out", str(args.timings)]
    )
    if collect_rc != 0:
        print(f"[ERROR] collect_timings failed (rc={collect_rc})", file=sys.stderr)
        return collect_rc
    print(f"[2/3] Wrote {args.timings}")

    print(f"[3/3] Summarizing → {args.summary_outdir}…")
    summary_rc = summarize_benchmarks.main(
        [
            "--timings",
            str(args.timings),
            "--outdir",
            str(args.summary_outdir),
        ]
    )
    if summary_rc != 0:
        print(
            f"[ERROR] summarize_benchmarks failed (rc={summary_rc})",
            file=sys.stderr,
        )
        return summary_rc
    print(f"[3/3] Summary ready under {args.summary_outdir}")

    if launch_rc != 0:
        print(
            "[DONE] Collect/summarize OK, but some launches failed — "
            "check manifest status fields.",
            file=sys.stderr,
        )
        return launch_rc

    print("[DONE] Full benchmark suite finished.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Launch GLASS benchmark matrix runs via run_glass_nextflow.sh.

Writes per-run INIs under benchmarks/artifacts/<bench_id>/, sets
GLASS_ROSETTA_LOG_TIMESTAMPS=1, and enables Nextflow -with-trace/-with-report.

DEBUG: GLASS_BENCH_DEBUG=1
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional


DEBUG = os.environ.get("GLASS_BENCH_DEBUG", "").strip().lower() in (
    "1",
    "true",
    "yes",
    "on",
)
REPO_ROOT = Path(__file__).resolve().parents[1]
BENCH_DIR = Path(__file__).resolve().parent
ARTIFACTS = BENCH_DIR / "artifacts"
MANIFEST = ARTIFACTS / "manifest.jsonl"
BASELINE = BENCH_DIR / "baseline.ini"
POSITIONS_FILE = BENCH_DIR / "positions_bench.txt"
MATRICES_DIR = BENCH_DIR / "matrices"
RUN_SCRIPT = REPO_ROOT / "run_glass_nextflow.sh"


def _dbg(msg: str) -> None:
    if DEBUG:
        print(f"[DEBUG] run_matrix: {msg}", file=sys.stderr, flush=True)


def _load_simple_yaml(path: Path) -> Dict[str, Any]:
    """Minimal YAML subset loader for matrix files (no PyYAML dependency)."""
    text = path.read_text(encoding="utf-8")
    # Strip comments
    lines: List[str] = []
    for raw in text.splitlines():
        if "#" in raw:
            raw = raw.split("#", 1)[0]
        if raw.strip():
            lines.append(raw.rstrip())

    root: Dict[str, Any] = {}
    stack: List[tuple[int, Any]] = [(-1, root)]
    i = 0
    while i < len(lines):
        line = lines[i]
        indent = len(line) - len(line.lstrip(" "))
        content = line.strip()
        while stack and indent <= stack[-1][0]:
            stack.pop()
        parent = stack[-1][1]
        if not isinstance(parent, dict):
            raise ValueError(f"Invalid YAML structure near: {line!r} in {path}")

        if ":" not in content:
            raise ValueError(f"Expected key: value near: {line!r} in {path}")
        key, _, rest = content.partition(":")
        key = key.strip()
        rest = rest.strip()
        if rest == "":
            # Nested mapping follows
            child: Dict[str, Any] = {}
            parent[key] = child
            stack.append((indent, child))
        else:
            parent[key] = _parse_yaml_scalar(rest)
        i += 1
    return root


def _parse_yaml_scalar(s: str) -> Any:
    s = s.strip()
    if s.startswith("[") and s.endswith("]"):
        inner = s[1:-1].strip()
        if not inner:
            return []
        return [_parse_yaml_scalar(p.strip()) for p in inner.split(",")]
    low = s.lower()
    if low in ("true", "yes", "on"):
        return True
    if low in ("false", "no", "off"):
        return False
    if re.fullmatch(r"-?\d+", s):
        return int(s)
    if re.fullmatch(r"-?\d+\.\d+", s):
        return float(s)
    if (s.startswith('"') and s.endswith('"')) or (
        s.startswith("'") and s.endswith("'")
    ):
        return s[1:-1]
    return s


def _read_positions() -> str:
    parts: List[str] = []
    for raw in POSITIONS_FILE.read_text(encoding="utf-8").splitlines():
        line = raw.split("#", 1)[0].strip()
        if line:
            parts.append(line)
    if not parts:
        raise SystemExit(f"No positions in {POSITIONS_FILE}")
    return ",".join(parts)


def _ini_set(text: str, key: str, value: Any) -> str:
    """Replace or append a DEFAULT-section key=value line."""
    val = value
    if isinstance(val, bool):
        val = "true" if val else "false"
    else:
        val = str(val)
    pattern = re.compile(
        rf"^(?P<pre>\s*{re.escape(key)}\s*=\s*)(?P<old>.*?)(?P<com>\s*(#.*)?)?$",
        re.MULTILINE,
    )
    if pattern.search(text):
        return pattern.sub(rf"\g<pre>{val}\g<com>", text, count=1)
    # Append before end
    if not text.endswith("\n"):
        text += "\n"
    return text + f"{key} = {val}\n"


def _apply_overrides(baseline_text: str, overrides: Dict[str, Any]) -> str:
    out = baseline_text
    for k, v in overrides.items():
        out = _ini_set(out, k, v)
    return out


def _bool_token(v: Any) -> str:
    if isinstance(v, bool):
        return "on" if v else "off"
    return re.sub(r"[^A-Za-z0-9._-]+", "", str(v))


def _list_matrices(names: Optional[List[str]]) -> List[Path]:
    if names:
        paths = []
        for n in names:
            p = MATRICES_DIR / f"{n}.yaml"
            if not p.is_file():
                raise SystemExit(f"Unknown matrix group: {n} (expected {p})")
            paths.append(p)
        return paths
    return sorted(MATRICES_DIR.glob("*.yaml"))


def _append_manifest(row: Dict[str, Any]) -> None:
    ARTIFACTS.mkdir(parents=True, exist_ok=True)
    with MANIFEST.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(row) + "\n")


def build_jobs(
    matrix_path: Path, positions: str, stamp: str
) -> List[Dict[str, Any]]:
    meta = _load_simple_yaml(matrix_path)
    group = str(meta.get("group") or matrix_path.stem)
    fixed = dict(meta.get("fixed") or {})
    sweep = meta.get("sweep") or {}
    sweep_key = str(sweep.get("key") or "")
    values = list(sweep.get("values") or [])
    if not sweep_key or not values:
        raise SystemExit(f"Matrix {matrix_path} missing sweep.key/values")

    baseline = BASELINE.read_text(encoding="utf-8")
    jobs: List[Dict[str, Any]] = []
    for val in values:
        overrides = dict(fixed)
        overrides[sweep_key] = val
        overrides["position_ranges"] = positions
        overrides["pipeline_run_label"] = f"benchmark_{group}"

        val_tok = _bool_token(val)
        bench_id = f"{group}_{sweep_key}_{val_tok}_{stamp}"
        # Compact stamp for GLASS results leaf
        results_stamp = f"bench_{group[:6]}_{val_tok}_{stamp}"
        results_stamp = re.sub(r"[^A-Za-z0-9._-]+", "_", results_stamp)[:80]

        art_dir = ARTIFACTS / bench_id
        art_dir.mkdir(parents=True, exist_ok=True)
        ini_path = art_dir / "session_config.ini"
        ini_text = _apply_overrides(baseline, overrides)
        ini_path.write_text(ini_text, encoding="utf-8")

        # Predict result dir name (matches run_glass_nextflow.sh)
        pdb = "Hk6a_E2c3_AR3A_example"
        m = re.search(r"^\s*pdb_name\s*=\s*(\S+)", ini_text, re.MULTILINE)
        if m:
            pdb = m.group(1)
        gly = "glycans"
        m = re.search(r"^\s*glycan_model\s*=\s*(\S+)", ini_text, re.MULTILINE)
        if m:
            gly = m.group(1)
        result_name = f"{pdb}_{gly}_{results_stamp}"
        result_dir = REPO_ROOT / "results" / result_name

        nf_name = re.sub(r"[^A-Za-z0-9_]", "_", bench_id)[:80]
        # Nextflow run names must be unique and valid identifiers-ish
        if nf_name[0].isdigit():
            nf_name = "b_" + nf_name

        jobs.append(
            {
                "bench_id": bench_id,
                "group": group,
                "sweep_key": sweep_key,
                "sweep_value": val,
                "params": overrides,
                "session_ini": str(ini_path),
                "artifact_dir": str(art_dir),
                "results_stamp": results_stamp,
                "result_dir": str(result_dir),
                "result_name": result_name,
                "nextflow_run_name": nf_name,
                "trace": str(art_dir / "trace.txt"),
                "report": str(art_dir / "report.html"),
            }
        )
    return jobs


def launch_job(job: Dict[str, Any], profile: str, dry_run: bool) -> int:
    env = os.environ.copy()
    env["GLASS_ROSETTA_LOG_TIMESTAMPS"] = "1"
    env["GLASS_WATCH_PROGRESS"] = env.get("GLASS_WATCH_PROGRESS", "1")
    env["GLASS_WATCH_TTY"] = env.get("GLASS_WATCH_TTY", "0")
    env["GLASS_RESULTS_STAMP"] = job["results_stamp"]
    env["GLASS_NEXTFLOW_RUN_NAME"] = job["nextflow_run_name"]

    cmd = [
        str(RUN_SCRIPT),
        profile,
        "--config",
        job["session_ini"],
        "-with-trace",
        job["trace"],
        "-with-report",
        job["report"],
    ]
    _dbg(f"cmd={' '.join(cmd)}")
    row = dict(job)
    row["profile"] = profile
    row["launched_at"] = datetime.now().isoformat(timespec="seconds")
    row["dry_run"] = dry_run
    row["cmd"] = cmd

    if dry_run:
        row["status"] = "dry_run"
        _append_manifest(row)
        print(f"[dry-run] {job['bench_id']} → {job['result_name']}")
        return 0

    print(f"[launch] {job['bench_id']} → {job['result_name']}")
    try:
        proc = subprocess.run(
            cmd,
            cwd=str(REPO_ROOT),
            env=env,
            check=False,
        )
        row["exit_code"] = proc.returncode
        row["status"] = "ok" if proc.returncode == 0 else "error"
        _append_manifest(row)
        return proc.returncode
    except KeyboardInterrupt:
        row["status"] = "interrupted"
        _append_manifest(row)
        raise


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--group",
        action="append",
        dest="groups",
        help="Matrix group name (stem of matrices/*.yaml). Repeatable.",
    )
    ap.add_argument(
        "--all",
        action="store_true",
        help="Run all matrices under benchmarks/matrices/",
    )
    ap.add_argument(
        "--profile",
        default="local",
        choices=("local", "slurm"),
        help="Nextflow profile passed to run_glass_nextflow.sh",
    )
    ap.add_argument(
        "--dry-run",
        action="store_true",
        help="Write INIs + manifest only; do not launch Nextflow",
    )
    ap.add_argument(
        "--stamp",
        default="",
        help="Shared stamp suffix (default: YYYYMMDD_HHMMSS)",
    )
    ap.add_argument(
        "--fail-fast",
        action="store_true",
        help="Stop after the first failed Nextflow cell (default: continue)",
    )
    args = ap.parse_args(argv)

    if not args.all and not args.groups:
        ap.error("Specify --group NAME and/or --all")
    if not BASELINE.is_file():
        raise SystemExit(f"Missing {BASELINE}")
    if not RUN_SCRIPT.is_file():
        raise SystemExit(f"Missing {RUN_SCRIPT}")

    stamp = args.stamp.strip() or datetime.now().strftime("%Y%m%d_%H%M%S")
    positions = _read_positions()
    _dbg(f"positions={positions} stamp={stamp}")

    matrix_paths = _list_matrices(None if args.all else args.groups)
    rc = 0
    for mp in matrix_paths:
        jobs = build_jobs(mp, positions, stamp)
        for job in jobs:
            code = launch_job(job, args.profile, args.dry_run)
            if code != 0:
                rc = code
                print(
                    f"[WARN] {job['bench_id']} exited {code}",
                    file=sys.stderr,
                )
                if args.fail_fast:
                    print(
                        f"Manifest: {MANIFEST} (stopped early --fail-fast)",
                        file=sys.stderr,
                    )
                    return rc
    print(f"Manifest: {MANIFEST}")
    return rc


if __name__ == "__main__":
    raise SystemExit(main())

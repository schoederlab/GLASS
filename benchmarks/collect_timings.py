#!/usr/bin/env python3
"""Collect Rosetta JobDistributor + per-stage timings from benchmark runs.

Parses results/<run>/out_by_position/*/run*.log (timestamped when
GLASS_ROSETTA_LOG_TIMESTAMPS=1) and optional Nextflow trace.txt realtime.

DEBUG: GLASS_BENCH_DEBUG=1
"""
from __future__ import annotations

import argparse
import configparser
import csv
import json
import os
import re
import sys
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple


DEBUG = os.environ.get("GLASS_BENCH_DEBUG", "").strip().lower() in (
    "1",
    "true",
    "yes",
    "on",
)
REPO_ROOT = Path(__file__).resolve().parents[1]
BENCH_DIR = Path(__file__).resolve().parent
ARTIFACTS = BENCH_DIR / "artifacts"
DEFAULT_MANIFEST = ARTIFACTS / "manifest.jsonl"
DEFAULT_OUT = ARTIFACTS / "timings.csv"

# Ordered stage markers (substring match against BEGIN MOVER / BEGIN FILTER lines).
STAGE_MARKERS: List[Tuple[str, re.Pattern[str]]] = [
    (
        "neighborhood_relax",
        re.compile(r"BEGIN MOVER FastRelax - neighborhood_relax", re.I),
    ),
    (
        "stage_nag_attach",
        re.compile(r"BEGIN MOVER ParsedProtocol - stage_nag_attach", re.I),
    ),
    (
        "stage_nag_local_relax",
        re.compile(r"BEGIN MOVER ParsedProtocol - stage_nag_local_relax", re.I),
    ),
    (
        "stage_nag_full_relax",
        re.compile(r"BEGIN MOVER ParsedProtocol - stage_nag_full_relax", re.I),
    ),
    (
        "nag_metrics",
        re.compile(r"BEGIN MOVER RunSimpleMetrics - nag_metrics", re.I),
    ),
    (
        "nag_gate_pct",
        re.compile(r"BEGIN FILTER nag_pct_dE_over_abs_Ewt", re.I),
    ),
    (
        "nag_gate_reu",
        re.compile(r"BEGIN FILTER nag_dE_REU_filter", re.I),
    ),
    (
        "stage_man5_glycosylate",
        re.compile(
            r"BEGIN MOVER ParsedProtocol - stage_man5_glycosylate", re.I
        ),
    ),
    (
        "stage_glycan_tree_modeler",
        re.compile(
            r"BEGIN MOVER ParsedProtocol - stage_glycan_tree_modeler", re.I
        ),
    ),
    (
        "stage_full_relax_final",
        re.compile(
            r"BEGIN MOVER ParsedProtocol - stage_full_relax_final", re.I
        ),
    ),
]

TS_PREFIX_RE = re.compile(
    r"^\[(?P<ts>\d{4}-\d{2}-\d{2}T[^\]]+)\]\s*(?P<body>.*)$"
)
JD_ATTEMPTED_RE = re.compile(
    r"(\d+)\s+jobs?\s+considered,\s*(\d+)\s+jobs?\s+attempted in\s+(\d+)\s+seconds",
    re.I,
)
JD_SUCCESS_RE = re.compile(r"reported success in\s+(\d+)\s+seconds", re.I)
BATCH_RE = re.compile(r"run_batch(\d+)\.log$", re.I)


def _dbg(msg: str) -> None:
    if DEBUG:
        print(f"[DEBUG] collect_timings: {msg}", file=sys.stderr, flush=True)


def _parse_ts(ts: str) -> Optional[datetime]:
    # Support with/without timezone offset
    for fmt in (
        "%Y-%m-%dT%H:%M:%S.%f%z",
        "%Y-%m-%dT%H:%M:%S%z",
        "%Y-%m-%dT%H:%M:%S.%f",
        "%Y-%m-%dT%H:%M:%S",
    ):
        try:
            return datetime.strptime(ts, fmt)
        except ValueError:
            continue
    # fromisoformat handles many forms
    try:
        return datetime.fromisoformat(ts)
    except ValueError:
        return None


def _read_ini(path: Path) -> Dict[str, str]:
    cp = configparser.ConfigParser(interpolation=None)
    # Preserve literal 5% etc.
    text = path.read_text(encoding="utf-8", errors="replace")
    if not text.lstrip().startswith("["):
        text = "[DEFAULT]\n" + text
    cp.read_string(text)
    sec = cp.defaults() if cp.defaults() else {}
    # Also read named sections
    out = {k: v for k, v in sec.items()}
    for section in cp.sections():
        for k, v in cp.items(section):
            out[k] = v
    return out


def _classify_outcome(text: str) -> str:
    if re.search(
        r"Filter nag_pct_dE_over_abs_Ewt reports failure", text, re.I
    ) or (
        "nag_pct_dE_over_abs_Ewt" in text
        and re.search(
            r"BEGIN FILTER nag_pct_dE_over_abs_Ewt.*?Filter passed:\s*0",
            text,
            re.I | re.S,
        )
    ):
        return "nag_pct_fail"
    if re.search(r"Filter nag_dE_REU_filter reports failure", text, re.I) or (
        "nag_dE_REU_filter" in text
        and re.search(
            r"BEGIN FILTER nag_dE_REU_filter.*?Filter passed:\s*0",
            text,
            re.I | re.S,
        )
    ):
        return "nag_reu_fail"
    if re.search(r"reported success in\s+\d+\s+seconds", text, re.I):
        return "full_success"
    if re.search(r"reports failure", text, re.I) or re.search(
        r"reported failure", text, re.I
    ):
        return "later_filter_fail"
    if re.search(r"UtilityExitException|ERROR:|FATAL", text):
        return "job_error"
    return "unknown"


def _stage_events(lines: Iterable[str]) -> List[Tuple[str, Optional[datetime], str]]:
    """Return (stage_name, timestamp_or_None, body) for tracked markers in order.

    First hit per stage name only — nested FastRelax - neighborhood_relax inside
    stage_nag_local_relax must not create a second neighborhood_relax event.
    """
    events: List[Tuple[str, Optional[datetime], str]] = []
    seen: set[str] = set()
    for raw in lines:
        line = raw.rstrip("\n")
        ts: Optional[datetime] = None
        body = line
        m = TS_PREFIX_RE.match(line)
        if m:
            ts = _parse_ts(m.group("ts"))
            body = m.group("body")
        for name, pat in STAGE_MARKERS:
            if name in seen:
                continue
            if pat.search(body):
                events.append((name, ts, body))
                seen.add(name)
                break
    return events


def _stage_durations(
    events: List[Tuple[str, Optional[datetime], str]],
    end_ts: Optional[datetime],
) -> Dict[str, Optional[float]]:
    """Duration of each stage = next_event_ts - this_event_ts (or end_ts for last)."""
    out: Dict[str, Optional[float]] = {f"sec_{name}": None for name, _ in STAGE_MARKERS}
    if not events:
        return out
    # Prefer timestamped deltas; if any ts missing, leave nulls.
    stamped = [(n, t) for n, t, _ in events if t is not None]
    if len(stamped) < 1:
        return out
    for i, (name, t0) in enumerate(stamped):
        if i + 1 < len(stamped):
            t1 = stamped[i + 1][1]
        else:
            t1 = end_ts
        if t0 is not None and t1 is not None:
            out[f"sec_{name}"] = max(0.0, (t1 - t0).total_seconds())
    return out


def _time_to_nag_filter(
    events: List[Tuple[str, Optional[datetime], str]],
    first_ts: Optional[datetime],
) -> Optional[float]:
    gate = next(
        (
            t
            for n, t, _ in events
            if n in ("nag_gate_pct", "nag_gate_reu") and t is not None
        ),
        None,
    )
    if first_ts is None or gate is None:
        return None
    return max(0.0, (gate - first_ts).total_seconds())


def _first_last_ts(
    lines: List[str],
) -> Tuple[Optional[datetime], Optional[datetime]]:
    first = last = None
    for raw in lines:
        m = TS_PREFIX_RE.match(raw.rstrip("\n"))
        if not m:
            continue
        t = _parse_ts(m.group("ts"))
        if t is None:
            continue
        if first is None:
            first = t
        last = t
    return first, last


def parse_log(
    log_path: Path,
    result_dir: Path,
    cfg: Dict[str, str],
    meta: Dict[str, Any],
) -> Dict[str, Any]:
    text = log_path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    first_ts, last_ts = _first_last_ts(lines)
    events = _stage_events(lines)
    stages = _stage_durations(events, last_ts)

    jd_seconds: Optional[float] = None
    m = JD_ATTEMPTED_RE.search(text)
    if m:
        jd_seconds = float(m.group(3))
    else:
        m2 = JD_SUCCESS_RE.search(text)
        if m2:
            jd_seconds = float(m2.group(1))

    batch_id = 1
    bm = BATCH_RE.search(log_path.name)
    if bm:
        batch_id = int(bm.group(1))
    # position id from parent dir name
    position = log_path.parent.name

    outcome = _classify_outcome(text)
    reached_man5 = any(n == "stage_man5_glycosylate" for n, _, _ in events)
    reached_tree = any(n == "stage_glycan_tree_modeler" for n, _, _ in events)
    reached_final = any(n == "stage_full_relax_final" for n, _, _ in events)

    row: Dict[str, Any] = {
        "bench_id": meta.get("bench_id", ""),
        "group": meta.get("group", ""),
        "result_name": result_dir.name,
        "result_dir": str(result_dir),
        "position": position,
        "batch_id": batch_id,
        "log_path": str(log_path),
        "outcome": outcome,
        "reached_man5": int(reached_man5),
        "reached_tree": int(reached_tree),
        "reached_final_relax": int(reached_final),
        "rosetta_seconds": jd_seconds,
        "log_wall_seconds": (
            (last_ts - first_ts).total_seconds()
            if first_ts and last_ts
            else None
        ),
        "time_to_nag_filter_seconds": _time_to_nag_filter(events, first_ts),
        "glycan_sampler_rounds": cfg.get("glycan_sampler_rounds", ""),
        "nstruct": cfg.get("nstruct", ""),
        "enable_pre_scan": cfg.get("enable_pre_scan", ""),
        "nag_score_cutoff": cfg.get("nag_score_cutoff", ""),
        "nag_pre_scan_relax": cfg.get("nag_pre_scan_relax", ""),
        "glycan_batch_size": cfg.get("glycan_batch_size", ""),
        "protocol_hint": "",
        "nf_realtime_seconds": None,
        "has_timestamps": int(first_ts is not None),
    }
    # Protocol from first command line if present
    pm = re.search(r"protocol=(\S+)", text)
    if pm:
        row["protocol_hint"] = pm.group(1)

    row.update(stages)
    return row


def _load_trace_realtime(trace_path: Path) -> Dict[str, float]:
    """Map rough tags → realtime seconds from Nextflow trace TSV."""
    if not trace_path.is_file():
        return {}
    out: Dict[str, float] = {}
    with trace_path.open(encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if not header:
            return {}
        idx = {name: i for i, name in enumerate(header)}
        if "realtime" not in idx:
            return {}
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) <= idx["realtime"]:
                continue
            tag = cols[idx["tag"]] if "tag" in idx else ""
            process = cols[idx["process"]] if "process" in idx else ""
            rt_raw = cols[idx["realtime"]].strip()
            secs = _parse_nf_duration(rt_raw)
            if secs is None:
                continue
            key = f"{process}|{tag}"
            out[key] = secs
    return out


def _parse_nf_duration(s: str) -> Optional[float]:
    """Parse Nextflow duration strings like '1h 2m 3s', '45.2s', '2m 10s'."""
    s = s.strip()
    if not s or s == "-":
        return None
    if re.fullmatch(r"\d+(\.\d+)?", s):
        return float(s)
    total = 0.0
    for num, unit in re.findall(r"([\d.]+)\s*([a-zA-Z]+)", s):
        n = float(num)
        u = unit.lower()
        if u.startswith("ms"):
            total += n / 1000.0
        elif u.startswith("s"):
            total += n
        elif u.startswith("m"):
            total += n * 60.0
        elif u.startswith("h"):
            total += n * 3600.0
        elif u.startswith("d"):
            total += n * 86400.0
    return total if total > 0 else None


def _attach_nf_realtime(
    row: Dict[str, Any], trace_map: Dict[str, float]
) -> None:
    if not trace_map:
        return
    pos = str(row.get("position", ""))
    batch = str(row.get("batch_id", ""))
    # Heuristic: tag often contains position / batch
    for key, secs in trace_map.items():
        if "GLYCAN_MASKING" not in key.upper() and "MASK" not in key.upper():
            continue
        if pos and pos in key and (not batch or batch in key or f"b{batch}" in key):
            row["nf_realtime_seconds"] = secs
            return
        # tag like mask_7_b1
        if pos and f"_{pos}_" in key.replace(" ", "_"):
            row["nf_realtime_seconds"] = secs
            return


def _iter_manifest(path: Path) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    if not path.is_file():
        return rows
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        rows.append(json.loads(line))
    return rows


def _discover_logs(result_dir: Path) -> List[Path]:
    out_dir = result_dir / "out_by_position"
    if not out_dir.is_dir():
        return []
    logs = list(out_dir.glob("*/run_batch*.log")) + list(out_dir.glob("*/run.log"))
    return sorted(logs)


def collect_from_meta(meta: Dict[str, Any]) -> List[Dict[str, Any]]:
    result_dir = Path(meta.get("result_dir") or "")
    if not result_dir.is_absolute():
        result_dir = REPO_ROOT / result_dir
    if not result_dir.is_dir():
        _dbg(f"missing result_dir {result_dir}")
        return []
    cfg_path = result_dir / ".glass" / "run_config.ini"
    cfg = _read_ini(cfg_path) if cfg_path.is_file() else {}
    trace_path = Path(meta.get("trace") or "")
    trace_map = _load_trace_realtime(trace_path) if trace_path.is_file() else {}

    rows: List[Dict[str, Any]] = []
    for log in _discover_logs(result_dir):
        row = parse_log(log, result_dir, cfg, meta)
        _attach_nf_realtime(row, trace_map)
        rows.append(row)
    return rows


def _fieldnames(rows: List[Dict[str, Any]]) -> List[str]:
    base = [
        "bench_id",
        "group",
        "result_name",
        "result_dir",
        "position",
        "batch_id",
        "log_path",
        "outcome",
        "reached_man5",
        "reached_tree",
        "reached_final_relax",
        "rosetta_seconds",
        "log_wall_seconds",
        "time_to_nag_filter_seconds",
        "glycan_sampler_rounds",
        "nstruct",
        "enable_pre_scan",
        "nag_score_cutoff",
        "nag_pre_scan_relax",
        "glycan_batch_size",
        "protocol_hint",
        "nf_realtime_seconds",
        "has_timestamps",
    ]
    stage_cols = [f"sec_{name}" for name, _ in STAGE_MARKERS]
    extras = []
    for r in rows:
        for k in r:
            if k not in base and k not in stage_cols and k not in extras:
                extras.append(k)
    return base + stage_cols + extras


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--manifest",
        type=Path,
        default=DEFAULT_MANIFEST,
        help="manifest.jsonl from run_matrix.py",
    )
    ap.add_argument(
        "--result-dir",
        action="append",
        default=[],
        help="Also collect from this results/<run> path (repeatable)",
    )
    ap.add_argument(
        "--out",
        type=Path,
        default=DEFAULT_OUT,
        help="Output CSV path",
    )
    args = ap.parse_args(argv)

    metas = _iter_manifest(args.manifest)
    # Prefer latest non-dry_run entry per bench_id
    by_id: Dict[str, Dict[str, Any]] = {}
    for m in metas:
        if m.get("dry_run"):
            continue
        bid = str(m.get("bench_id") or m.get("result_name") or "")
        by_id[bid] = m
    metas_use = list(by_id.values())

    for rd in args.result_dir:
        p = Path(rd)
        if not p.is_absolute():
            p = REPO_ROOT / p
        metas_use.append(
            {
                "bench_id": p.name,
                "group": "",
                "result_dir": str(p),
                "trace": "",
            }
        )

    if not metas_use:
        print(
            f"No runs to collect (manifest empty / only dry-runs): {args.manifest}",
            file=sys.stderr,
        )
        return 1

    all_rows: List[Dict[str, Any]] = []
    for meta in metas_use:
        rows = collect_from_meta(meta)
        _dbg(f"{meta.get('bench_id')}: {len(rows)} log rows")
        all_rows.extend(rows)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    fields = _fieldnames(all_rows)
    with args.out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in all_rows:
            w.writerow(r)
    print(f"Wrote {len(all_rows)} rows → {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

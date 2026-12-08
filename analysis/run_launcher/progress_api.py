#!/usr/bin/env python3
"""
JSON progress snapshot for the interactive run launcher.

Prefers results/<run>/.glass/progress.json when fresh (written by the watch
sidecar). Falls back to live log parsing via glass_watch_rosetta_progress.

DEBUG: GLASS_LAUNCHER_DEBUG=1
       GLASS_PROGRESS_JSON_MAX_AGE=30  — seconds; stale JSON triggers live parse
"""
from __future__ import annotations

import importlib.util
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, Optional

DEBUG = os.environ.get("GLASS_LAUNCHER_DEBUG", "").strip().lower() in (
    "1",
    "true",
    "yes",
    "on",
)


def _dbg(msg: str) -> None:
    if DEBUG:
        print(f"[DEBUG] launcher_progress: {msg}", file=sys.stderr)


def _load_watch_module():
    repo = Path(__file__).resolve().parents[2]
    path = repo / "scripts" / "glass_watch_rosetta_progress.py"
    # Register before exec so @dataclass can resolve cls.__module__ in sys.modules.
    name = "glass_watch_rosetta_progress"
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


_WATCH = None


def watch():
    global _WATCH
    if _WATCH is None:
        _WATCH = _load_watch_module()
        _dbg("loaded glass_watch_rosetta_progress")
    return _WATCH


def _analysis_flags(result_dir: Path) -> Dict[str, bool]:
    analysis_dir = result_dir / "analysis_results"
    has_analysis = analysis_dir.is_dir() and any(analysis_dir.glob("*analysis*.csv"))
    interactive = (analysis_dir / "interactive" / "index.html").is_file()
    return {"has_analysis": has_analysis, "has_interactive": interactive}


def _progress_from_live_snapshot(result_dir: Path) -> Dict[str, Any]:
    """Parse logs now (same shape as progress.json)."""
    w = watch()
    positions = w.load_positions(result_dir)
    state = w.snapshot(result_dir, positions)
    return w.progress_dict_from_state(state)


def progress_for_result_dir(
    result_dir: Path,
    *,
    max_age_s: Optional[float] = None,
) -> Dict[str, Any]:
    """Return a JSON-serializable progress dict for one GLASS results run."""
    w = watch()
    result_dir = result_dir.resolve()

    if max_age_s is None:
        try:
            max_age_s = float(os.environ.get("GLASS_PROGRESS_JSON_MAX_AGE", "30") or "30")
        except ValueError:
            max_age_s = 30.0

    cached = w.read_progress_json(result_dir, max_age_s=max_age_s)
    if cached is not None:
        _dbg(f"using fresh progress.json age_ok max={max_age_s}s")
        # Sidecar may have exited after masking; refresh late analysis flags.
        cached.update(_analysis_flags(result_dir))
        cached.setdefault("result_dir", str(result_dir))
        cached.setdefault("result_name", result_dir.name)
        cached["source"] = "progress_json"
        # Upgrade generic job_error → specific filter reason without waiting for
        # the long-lived watch process to reload classify_log.
        return _upgrade_generic_fail_reasons(result_dir, cached)

    _dbg("progress.json missing/stale — live snapshot")
    payload = _progress_from_live_snapshot(result_dir)
    payload["source"] = "live_snapshot"
    payload["updated_at"] = time.time()
    return payload


def _upgrade_generic_fail_reasons(
    result_dir: Path, payload: Dict[str, Any]
) -> Dict[str, Any]:
    """Reclassify rows stuck on job_error using current classify_log."""
    rows = payload.get("positions") or []
    stale = [
        r
        for r in rows
        if r.get("failed") and str(r.get("fail_reason") or "") in ("job_error", "rmsd")
    ]
    if not stale:
        return payload
    _dbg(f"upgrading {len(stale)} generic fail_reason row(s) via live snapshot")
    live = _progress_from_live_snapshot(result_dir)
    by_pos = {str(r.get("position")): r for r in (live.get("positions") or [])}
    keys = ("stage", "label", "failed", "fail_reason", "status", "frac")
    for row in rows:
        live_row = by_pos.get(str(row.get("position")))
        if not live_row:
            continue
        if str(row.get("fail_reason") or "") not in ("job_error", "rmsd"):
            continue
        for k in keys:
            if k in live_row:
                row[k] = live_row[k]
    payload["source"] = "progress_json+fail_upgrade"
    return payload


def find_result_dir(repo: Path, result_name: Optional[str] = None) -> Optional[Path]:
    if result_name:
        name = str(result_name).strip().strip("/")
        if not name or ".." in Path(name).parts or name.startswith("/"):
            return None
        root = (repo / "results").resolve()
        p = (root / name).resolve()
        try:
            p.relative_to(root)
        except ValueError:
            return None
        return p if p.is_dir() else None
    w = watch()
    try:
        return w.discover_latest_result(repo)
    except SystemExit:
        return None

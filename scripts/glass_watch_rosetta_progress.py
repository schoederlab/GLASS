#!/usr/bin/env python3
"""
Live progress for GLASS Rosetta masking jobs (local + HPC).

Polls results/<run>/out_by_position/*/run*.log, writes a shared snapshot at
results/<run>/.glass/progress.json, and optionally redraws a fixed TTY roster.
Once positions.txt is known, every position keeps a stable slot (done/fail stay
visible). Prefers XML stage_* markers; falls back to mover/filter names; adds
optional tree-round detail (relax stages stay short: Final Relax / NAG FastRelax).

Usage:
  python scripts/glass_watch_rosetta_progress.py results/Hk6a_..._glycans_STAMP
  python scripts/glass_watch_rosetta_progress.py --latest
  python scripts/glass_watch_rosetta_progress.py results/... --write-json-only
  python scripts/glass_watch_rosetta_progress.py results/... --attach
  # Auto-started by run_glass_nextflow.sh (GLASS_WATCH_PROGRESS=0 to disable)

Poll interval: GLASS_WATCH_INTERVAL (launcher) or --interval.
  Local: ~2–5s; HPC/NFS: ~5–10s recommended.

DEBUG: GLASS_WATCH_DEBUG=1
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, TextIO, Tuple

DEBUG = os.environ.get("GLASS_WATCH_DEBUG", "").strip() in ("1", "true", "yes", "on")

PROGRESS_JSON_REL = Path(".glass") / "progress.json"
# How fresh progress.json must be for hub consumers (seconds).
DEFAULT_JSON_FRESH_S = 30.0

# (stage_id, display_label, regex) — chronological last match wins.
STAGES: List[Tuple[str, str, re.Pattern]] = [
    ("init", "init", re.compile(r"BEGIN MOVER ParsedProtocol - glycans")),
    ("pre_metrics", "pre_metrics", re.compile(r"BEGIN MOVER RunSimpleMetrics - pre_metrics")),
    ("sequon", "sequon", re.compile(r"BEGIN MOVER CreateGlycanSequonMover")),
    ("nbr_relax", "sequon_relax", re.compile(r"BEGIN MOVER FastRelax - neighborhood_relax")),
    ("rmsd", "motif_RMSD", re.compile(r"BEGIN FILTER RMSD_filter")),
    ("ptm", "PTM", re.compile(r"BEGIN MOVER RunSimpleMetrics - PTM_prediction")),
    # Explicit XML stage wrappers (preferred).
    ("nag", "NAG_attach", re.compile(r"BEGIN MOVER ParsedProtocol - stage_nag_attach")),
    ("nag_relax", "NAG_relax", re.compile(r"BEGIN MOVER ParsedProtocol - stage_nag_local_relax")),
    ("nag_full", "NAG FastRelax", re.compile(r"BEGIN MOVER ParsedProtocol - stage_nag_full_relax")),
    ("nag_metrics", "NAG_score", re.compile(r"BEGIN MOVER RunSimpleMetrics - nag_metrics")),
    ("nag_gate", "NAG_gate", re.compile(r"BEGIN FILTER (nag_pct_dE_over_abs_Ewt|nag_dE_REU_filter)")),
    ("man5", "Man5", re.compile(r"BEGIN MOVER ParsedProtocol - stage_man5_glycosylate")),
    ("tree", "tree_modeler", re.compile(r"BEGIN MOVER ParsedProtocol - stage_glycan_tree_modeler")),
    ("full_relax", "Final Relax", re.compile(r"BEGIN MOVER ParsedProtocol - stage_full_relax_final")),
    ("final_score", "final_filters", re.compile(r"BEGIN FILTER total_score_filter")),
    ("done_ok", "done", re.compile(r"reported success")),
    # Legacy fallbacks (pre-stage_* XML).
    ("nag", "NAG_attach", re.compile(r"BEGIN MOVER SimpleGlycosylateMover - glycosylate_nag")),
    ("man5", "Man5", re.compile(r"BEGIN MOVER SimpleGlycosylateMover - glycosylate(?!_nag)")),
    ("tree", "tree_modeler", re.compile(r"BEGIN MOVER GlycanTreeModeler - tree_modeler")),
    ("full_relax", "Final Relax", re.compile(r"BEGIN MOVER FastRelax - full_relax")),
]

# Unique order for progress fraction (first occurrence of each id).
_seen = set()
STAGE_ORDER: List[str] = []
for _sid, _, _ in STAGES:
    if _sid not in _seen:
        _seen.add(_sid)
        STAGE_ORDER.append(_sid)
STAGE_FRAC = {sid: (i + 1) / len(STAGE_ORDER) for i, sid in enumerate(STAGE_ORDER)}


@dataclass
class PosState:
    pos_id: str
    stage: str = "waiting"
    label: str = "waiting"
    failed: bool = False
    fail_reason: str = ""
    has_log: bool = False
    # Compat name: True if any decoy structure exists (PDB and/or silent *.out).
    has_pdb: bool = False
    log_mtime: float = 0.0
    log_size: int = 0


@dataclass
class RunState:
    result_dir: Path
    positions: List[str] = field(default_factory=list)
    by_pos: Dict[str, PosState] = field(default_factory=dict)


@dataclass
class _LogCacheEntry:
    mtime: float
    size: int
    has_pdb: bool
    stage: str
    label: str
    failed: bool
    fail_reason: str


class SnapshotCache:
    """Skip re-parsing unchanged logs (mtime+size); important on NFS/HPC."""

    def __init__(self) -> None:
        self._by_pos: Dict[str, _LogCacheEntry] = {}

    def get(self, pid: str) -> Optional[_LogCacheEntry]:
        return self._by_pos.get(pid)

    def put(self, pid: str, entry: _LogCacheEntry) -> None:
        self._by_pos[pid] = entry

    def drop_missing(self, positions: List[str]) -> None:
        keep = set(positions)
        for k in list(self._by_pos):
            if k not in keep:
                del self._by_pos[k]


def _dbg(msg: str) -> None:
    if DEBUG:
        print(f"[DEBUG] watch: {msg}", file=sys.stderr)


def progress_json_path(result_dir: Path) -> Path:
    return result_dir / PROGRESS_JSON_REL


def discover_latest_result(repo: Path) -> Path:
    results = repo / "results"
    if not results.is_dir():
        raise SystemExit(f"No results/ under {repo}")
    cands = sorted(
        (p for p in results.iterdir() if p.is_dir() and (p / "out_by_position").is_dir()),
        key=lambda p: p.stat().st_mtime,
        reverse=True,
    )
    if not cands:
        raise SystemExit(f"No result dirs with out_by_position under {results}")
    return cands[0]


def load_positions(result_dir: Path) -> List[str]:
    pos_file = result_dir / "positions" / "positions.txt"
    if pos_file.is_file():
        ids = [ln.strip() for ln in pos_file.read_text().splitlines() if ln.strip()]
        if ids:
            return ids
    out = result_dir / "out_by_position"
    if out.is_dir():
        return sorted(
            (p.name for p in out.iterdir() if p.is_dir()),
            key=lambda x: (0, int(x)) if x.isdigit() else (1, x),
        )
    return []


def primary_log(pos_dir: Path) -> Optional[Path]:
    run = pos_dir / "run.log"
    if run.is_file():
        return run
    batches = sorted(pos_dir.glob("run_batch*.log"))
    return batches[-1] if batches else None


def enrich_label(stage_id: str, label: str, text: str) -> str:
    """Optional extra detail for long stages. Relax stages stay as plain labels."""
    if stage_id == "tree":
        # Prefer detail after stage_glycan_tree_modeler (or GlycanTreeModeler) began.
        start = text.rfind("stage_glycan_tree_modeler")
        if start < 0:
            start = text.rfind("BEGIN MOVER GlycanTreeModeler")
        chunk = text[start:] if start >= 0 else text
        m_tot = re.search(r"Total bm rounds:\s*(\d+)", chunk)
        rounds = list(re.finditer(r"starting round\s+(\d+)", chunk))
        layers = list(
            re.finditer(
                r"Running the GlycanSampler on layer \[ start -> end \(including\) \]:\s*(\d+)\s+(\d+)",
                chunk,
            )
        )
        parts = ["tree"]
        if rounds and m_tot:
            parts.append(f"r{rounds[-1].group(1)}/{m_tot.group(1)}")
        elif rounds:
            parts.append(f"r{rounds[-1].group(1)}")
        if layers:
            a, b = layers[-1].group(1), layers[-1].group(2)
            parts.append(f"layer {a}-{b}")
        return " ".join(parts)

    # full_relax / nag_full / nag_relax: keep short labels (Final Relax / NAG FastRelax / …).
    return label


def _filter_failed(text: str, filter_name: str) -> bool:
    """True if Rosetta SimpleMetricFilter ``filter_name`` failed in ``text``."""
    if re.search(rf"Filter {re.escape(filter_name)} reports failure", text):
        return True
    # BEGIN … END block with Filter passed: 0 (same idea as position_run_audit.sh).
    if re.search(
        rf"BEGIN FILTER {re.escape(filter_name)}[\s\S]{{0,1200}}?Filter passed: 0",
        text,
    ):
        return True
    return False


def classify_log(text: str) -> Tuple[str, str, bool, str]:
    """Return (stage_id, label, failed, fail_reason).

    Filter failures are classified before generic job_error — Rosetta often
    also emits UtilityExitException after a filter fail, which used to hide
    RMSD / NAG / total_score reasons behind ``job_error``.
    """
    # Order matches Glycan_Masking.xml early-exit: RMSD → NAG pre-scan → final score.
    if _filter_failed(text, "RMSD_filter"):
        return "fail_rmsd", "FAIL RMSD filter", True, "RMSD_filter"
    if _filter_failed(text, "nag_pct_dE_over_abs_Ewt"):
        return "fail_nag_pct", "FAIL NAG% filter", True, "nag_pre_scan_pct"
    if _filter_failed(text, "nag_dE_REU_filter"):
        return "fail_nag_reu", "FAIL NAG ΔE filter", True, "nag_pre_scan_reu"
    if _filter_failed(text, "total_score_filter"):
        return "fail_score", "FAIL total_score filter", True, "total_score_filter"
    # Delta-energy style filters sometimes named in XML / logs.
    if _filter_failed(text, "dtotal_score"):
        return "fail_dscore", "FAIL ΔE filter", True, "dtotal_score_filter"
    if re.search(r"ERROR: Residues around modification site", text):
        return "fail_ptm_site", "FAIL PTM site", True, "ptm_site_error"
    # Avoid matching XML dump text; require JobDistributor / exit phrasing.
    if re.search(r"UtilityExitException|Error\(s\) were encountered when running jobs", text):
        return "fail_job", "FAIL job", True, "job_error"

    best_pos = -1
    stage_id = "waiting"
    label = "waiting"
    nag_attach_at = -1
    for pat in (
        r"BEGIN MOVER ParsedProtocol - stage_nag_attach",
        r"BEGIN MOVER SimpleGlycosylateMover - glycosylate_nag",
    ):
        m = re.search(pat, text)
        if m:
            nag_attach_at = m.start()
            break

    tree_started_at = -1
    for pat in (
        r"BEGIN MOVER ParsedProtocol - stage_glycan_tree_modeler",
        r"BEGIN MOVER GlycanTreeModeler",
    ):
        m = re.search(pat, text)
        if m:
            tree_started_at = m.start()
            break

    for sid, slab, pat in STAGES:
        for m in pat.finditer(text):
            pos = m.start()
            use_sid, use_lab = sid, slab
            if sid == "nbr_relax" and nag_attach_at >= 0 and pos > nag_attach_at:
                # Legacy: post-NAG neighborhood without stage wrapper.
                if "stage_nag_local_relax" not in text[nag_attach_at:pos]:
                    use_sid, use_lab = "nag_relax", "NAG_relax"
            if sid == "full_relax" and "stage_full_relax_final" not in m.group(0):
                # Legacy full_relax only after tree.
                if tree_started_at < 0 or pos < tree_started_at:
                    continue
            if sid == "man5" and "stage_man5" not in m.group(0):
                if nag_attach_at >= 0 and pos < nag_attach_at:
                    continue
            if pos >= best_pos:
                best_pos = pos
                stage_id, label = use_sid, use_lab

    if re.search(r"reported success", text):
        stage_id, label = "done_ok", "done"
    else:
        label = enrich_label(stage_id, label, text)

    return stage_id, label, False, ""


def count_pdbs(pos_dir: Path) -> int:
    n = 0
    for p in pos_dir.iterdir():
        if not p.is_file():
            continue
        name = p.name.lower()
        if name.endswith(".pdb") or name.endswith(".pdb.gz"):
            n += 1
    return n


def count_silent_structures(pos_dir: Path) -> int:
    """Count decoy SCORE rows in *.out silent files (exclude header)."""
    n = 0
    for p in pos_dir.iterdir():
        if not p.is_file() or p.suffix.lower() != ".out":
            continue
        try:
            with p.open(errors="replace") as fh:
                for line in fh:
                    if not line.startswith("SCORE:"):
                        continue
                    parts = line.split()
                    if len(parts) > 1 and parts[1] == "score":
                        continue  # header
                    if re.match(r"^SCORE:\s+-?\d", line):
                        n += 1
        except OSError:
            continue
    return n


def count_structures(pos_dir: Path) -> int:
    """PDBs or silent decoys — success signal for silent-first runs."""
    return max(count_pdbs(pos_dir), count_silent_structures(pos_dir))


def snapshot(
    result_dir: Path,
    positions: List[str],
    cache: Optional[SnapshotCache] = None,
) -> RunState:
    state = RunState(result_dir=result_dir, positions=positions)
    out = result_dir / "out_by_position"
    if cache is not None:
        cache.drop_missing(positions)
    for pid in positions:
        ps = PosState(pos_id=pid)
        pdir = out / pid
        if not pdir.is_dir():
            state.by_pos[pid] = ps
            continue
        # has_pdb = structure-on-disk (PDB or silent); JSON also mirrors as has_structure.
        ps.has_pdb = count_structures(pdir) > 0
        log = primary_log(pdir)
        if log is None:
            state.by_pos[pid] = ps
            continue
        ps.has_log = True
        try:
            st = log.stat()
            ps.log_mtime = st.st_mtime
            ps.log_size = int(st.st_size)
        except OSError as exc:
            _dbg(f"{pid}: stat error {exc}")
            state.by_pos[pid] = ps
            continue

        # Reuse prior classification when log bytes and PDB presence are unchanged.
        # Always re-parse generic job_error so filter-specific reasons can upgrade
        # after classify_log improvements without waiting for a log rewrite.
        if cache is not None:
            prev = cache.get(pid)
            if (
                prev is not None
                and prev.mtime == ps.log_mtime
                and prev.size == ps.log_size
                and prev.has_pdb == ps.has_pdb
                and not (prev.failed and prev.fail_reason in ("job_error", "rmsd"))
            ):
                ps.stage = prev.stage
                ps.label = prev.label
                ps.failed = prev.failed
                ps.fail_reason = prev.fail_reason
                state.by_pos[pid] = ps
                continue

        try:
            data = log.read_bytes()
            if len(data) > 393216:
                data = data[-393216:]
            text = data.decode("utf-8", errors="replace")
        except OSError as exc:
            _dbg(f"{pid}: read error {exc}")
            state.by_pos[pid] = ps
            continue
        sid, label, failed, reason = classify_log(text)
        ps.stage, ps.label, ps.failed, ps.fail_reason = sid, label, failed, reason
        if ps.has_pdb and not ps.failed:
            ps.stage, ps.label = "done_ok", "done"
        if cache is not None:
            cache.put(
                pid,
                _LogCacheEntry(
                    mtime=ps.log_mtime,
                    size=ps.log_size,
                    has_pdb=ps.has_pdb,
                    stage=ps.stage,
                    label=ps.label,
                    failed=ps.failed,
                    fail_reason=ps.fail_reason,
                ),
            )
        state.by_pos[pid] = ps
    return state


def bar(frac: float, width: int = 24) -> str:
    frac = max(0.0, min(1.0, frac))
    filled = int(round(frac * width))
    return "[" + ("#" * filled) + ("-" * (width - filled)) + "]"


def pos_frac(ps: PosState) -> float:
    if ps.failed:
        return STAGE_FRAC.get("nag_gate", 0.5)
    if ps.stage in STAGE_FRAC:
        base = STAGE_FRAC[ps.stage]
        # Nudge within tree/full_relax using label hints.
        if ps.stage == "tree" and "r" in ps.label:
            m = re.search(r"r(\d+)/(\d+)", ps.label)
            if m:
                a, b = int(m.group(1)), max(1, int(m.group(2)))
                nxt = STAGE_FRAC.get("full_relax", 1.0)
                return base + (nxt - base) * min(1.0, a / b) * 0.85
        return base
    if ps.has_pdb:
        return 1.0
    return 0.0


def pos_status(ps: PosState) -> str:
    if ps.failed:
        return "failed"
    if ps.label == "done" or ps.has_pdb:
        return "done"
    if ps.has_log:
        return "running"
    return "waiting"


def progress_dict_from_state(state: RunState) -> Dict[str, Any]:
    """JSON-serializable progress payload (hub + .glass/progress.json)."""
    rows: List[Dict[str, Any]] = []
    done = failed = running = waiting = 0
    for pid in state.positions:
        ps = state.by_pos[pid]
        status = pos_status(ps)
        if status == "failed":
            failed += 1
        elif status == "done":
            done += 1
        elif status == "running":
            running += 1
        else:
            waiting += 1
        rows.append(
            {
                "position": pid,
                "stage": ps.stage,
                "label": ps.label,
                "failed": bool(ps.failed),
                "fail_reason": ps.fail_reason or "",
                "has_log": bool(ps.has_log),
                # has_pdb: legacy key (same meaning as has_structure).
                "has_pdb": bool(ps.has_pdb),
                "has_structure": bool(ps.has_pdb),
                "frac": float(pos_frac(ps)),
                "status": status,
            }
        )
    n = len(state.positions)
    analysis_dir = state.result_dir / "analysis_results"
    has_analysis = analysis_dir.is_dir() and any(analysis_dir.glob("*analysis*.csv"))
    interactive = (analysis_dir / "interactive" / "index.html").is_file()
    return {
        "result_dir": str(state.result_dir),
        "result_name": state.result_dir.name,
        "n_positions": n,
        "done": done,
        "failed": failed,
        "running": running,
        "waiting": waiting,
        "overall_frac": ((done + failed) / n) if n else 0.0,
        "has_analysis": has_analysis,
        "has_interactive": interactive,
        "positions": rows,
        "stage_order": list(STAGE_ORDER),
        "updated_at": time.time(),
    }


def write_progress_json(result_dir: Path, state: RunState) -> Path:
    """Atomically write results/<run>/.glass/progress.json."""
    path = progress_json_path(result_dir)
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = progress_dict_from_state(state)
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    tmp.replace(path)
    _dbg(f"wrote {path}")
    return path


def read_progress_json(
    result_dir: Path,
    *,
    max_age_s: Optional[float] = None,
) -> Optional[Dict[str, Any]]:
    """Load progress.json if present (and optionally fresh by mtime)."""
    path = progress_json_path(result_dir)
    if not path.is_file():
        return None
    try:
        st = path.stat()
        if max_age_s is not None and (time.time() - st.st_mtime) > max_age_s:
            _dbg(f"progress.json stale age={time.time() - st.st_mtime:.1f}s")
            return None
        data = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            return None
        return data
    except (OSError, json.JSONDecodeError) as exc:
        _dbg(f"read_progress_json failed: {exc}")
        return None


def state_from_progress_dict(data: Dict[str, Any], result_dir: Optional[Path] = None) -> RunState:
    """Rebuild RunState for TTY render from a progress.json payload."""
    rd = Path(result_dir or data.get("result_dir") or ".")
    positions = [str(r.get("position")) for r in (data.get("positions") or []) if r.get("position") is not None]
    state = RunState(result_dir=rd, positions=positions)
    for row in data.get("positions") or []:
        pid = str(row.get("position", ""))
        if not pid:
            continue
        ps = PosState(
            pos_id=pid,
            stage=str(row.get("stage") or "waiting"),
            label=str(row.get("label") or "waiting"),
            failed=bool(row.get("failed")),
            fail_reason=str(row.get("fail_reason") or ""),
            has_log=bool(row.get("has_log")),
            has_pdb=bool(row.get("has_pdb")),
        )
        state.by_pos[pid] = ps
    return state


def _pos_row(pid: str, ps: PosState, bar_width: int = 16) -> str:
    """One fixed-width position status cell (label updates in place)."""
    label = ps.label
    if ps.failed and not label.startswith("FAIL"):
        label = f"FAIL {ps.fail_reason or label}"
    # Fixed cell width so multi-column rows stay aligned as labels change.
    return f"pos {pid:>4} {bar(pos_frac(ps), bar_width)} {label:<28}"[:48]


def render(state: RunState, *, footer: Optional[str] = None) -> List[str]:
    n = len(state.positions)
    done = sum(1 for p in state.positions if state.by_pos[p].label == "done" or state.by_pos[p].has_pdb)
    failed = sum(1 for p in state.positions if state.by_pos[p].failed)
    running = [
        p
        for p in state.positions
        if state.by_pos[p].has_log and not state.by_pos[p].has_pdb and not state.by_pos[p].failed
    ]
    waiting = max(0, n - done - failed - len(running))
    overall = (done + failed) / n if n else 0.0

    lines: List[str] = [
        f"GLASS Rosetta watch  {state.result_dir.name}",
        f"Overall {bar(overall)} {done + failed}/{n} finished "
        f"(done={done} fail={failed} run={len(running)} wait={waiting})",
        "",
    ]
    # Always paint every known position in a fixed roster. Active jobs only
    # change their bar/label; finished ones stay as "done"/"FAIL …" so the
    # TTY block is not rebuilt when a position leaves the running set.
    if not state.positions:
        lines.append("  (waiting for position list…)")
    else:
        # 2 columns once the list is long enough to keep vertical height usable.
        ncols = 2 if n > 20 else 1
        col_w = 48
        rows = (n + ncols - 1) // ncols
        for r in range(rows):
            cells: List[str] = []
            for c in range(ncols):
                idx = r + c * rows
                if idx >= n:
                    cells.append(" " * col_w)
                    continue
                pid = state.positions[idx]
                cells.append(_pos_row(pid, state.by_pos[pid]).ljust(col_w))
            lines.append("  " + "  ".join(cells).rstrip())
    lines.append("")
    lines.append(footer or "Ctrl+C stops watcher only (pipeline keeps running)")
    return lines


class LiveDisplay:
    def __init__(self, stream: TextIO) -> None:
        self._stream = stream
        self._nlines = 0
        # Never shrink the reserved block after growth (avoids flicker when
        # content briefly shortens before the full position list is known).
        self._reserved = 0
        self._tty = hasattr(stream, "isatty") and stream.isatty()
        self._last_non_tty = ""

    def update(self, lines: List[str]) -> None:
        # Wider than before: two-column roster can exceed 120 cols slightly.
        text_lines = [ln[:140] for ln in lines]
        if not self._tty:
            summary = " | ".join(text_lines[:2])
            if summary != self._last_non_tty:
                print(summary, file=self._stream, flush=True)
                self._last_non_tty = summary
            return
        # Pad to the high-water mark so line count stays stable in-place.
        if len(text_lines) < self._reserved:
            text_lines = text_lines + [""] * (self._reserved - len(text_lines))
        if self._nlines > 0:
            self._stream.write(f"\033[{self._nlines}A")
        for ln in text_lines:
            self._stream.write("\033[2K\r" + ln + "\n")
        if self._nlines > len(text_lines):
            for _ in range(self._nlines - len(text_lines)):
                self._stream.write("\033[2K\n")
            self._stream.write(f"\033[{self._nlines - len(text_lines)}A")
        self._stream.flush()
        self._nlines = len(text_lines)
        self._reserved = max(self._reserved, self._nlines)

    def restore(self) -> None:
        if self._tty:
            self._stream.write("\033[?25h")
            self._stream.flush()


def _all_finished(state: RunState) -> bool:
    if not state.positions:
        return False
    return all(
        state.by_pos[p].has_pdb or state.by_pos[p].failed or state.by_pos[p].label == "done"
        for p in state.positions
    )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("result_dir", nargs="?", help="results/<pdb>_<glycan>_<stamp>/")
    ap.add_argument("--latest", action="store_true", help="Watch newest results run")
    ap.add_argument("--interval", type=float, default=2.0, help="Poll seconds (HPC/NFS: try 5–10)")
    ap.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument(
        "--display",
        default="",
        help="Output stream path (default: stdout). Use /dev/tty when launched under tee.",
    )
    ap.add_argument(
        "--write-json-only",
        action="store_true",
        help="Poll logs and write .glass/progress.json only (no TTY redraw; HPC-safe).",
    )
    ap.add_argument(
        "--attach",
        action="store_true",
        help="Read .glass/progress.json and render TTY (do not re-parse logs).",
    )
    ap.add_argument(
        "--once",
        action="store_true",
        help="Single poll/render then exit (with --attach: one JSON read).",
    )
    args = ap.parse_args()

    if args.write_json_only and args.attach:
        raise SystemExit("Use only one of --write-json-only or --attach")

    if args.latest or not args.result_dir:
        result_dir = discover_latest_result(args.repo.resolve())
    else:
        result_dir = Path(args.result_dir).resolve()
    if not result_dir.is_dir():
        raise SystemExit(f"Not a directory: {result_dir}")

    write_json = not args.attach  # attach consumes JSON; writer modes produce it
    show_tty = not args.write_json_only

    display_stream: Optional[TextIO] = None
    close_stream = False
    disp: Optional[LiveDisplay] = None
    if show_tty:
        if args.display:
            display_stream = open(args.display, "w", encoding="utf-8", buffering=1)
            close_stream = True
        else:
            display_stream = sys.stdout
        disp = LiveDisplay(display_stream)
        if disp._tty:
            display_stream.write("\033[?25l")
            display_stream.flush()

    positions = load_positions(result_dir)
    cache = SnapshotCache() if write_json else None

    try:
        while True:
            if args.attach:
                data = read_progress_json(result_dir)
                if data is None:
                    state = RunState(result_dir=result_dir, positions=load_positions(result_dir) or positions)
                    for pid in state.positions:
                        state.by_pos[pid] = PosState(pos_id=pid)
                    footer = "Waiting for .glass/progress.json (is the sidecar running?)"
                else:
                    state = state_from_progress_dict(data, result_dir)
                    positions = state.positions or positions
                    footer = "Attached to progress.json (Ctrl+C detaches; pipeline keeps running)"
            else:
                positions = load_positions(result_dir) or positions
                state = snapshot(result_dir, positions, cache=cache)
                write_progress_json(result_dir, state)
                footer = None

            if disp is not None:
                disp.update(render(state, footer=footer))

            finished = _all_finished(state) if state.positions else False
            if args.once or finished:
                if finished and disp is not None:
                    time.sleep(0.5)
                    disp.update(
                        render(state, footer=footer)
                        + ["", "All positions finished — watcher exiting."]
                    )
                elif finished and args.write_json_only:
                    _dbg("all finished — exiting json-only watcher")
                break
            time.sleep(max(0.5, args.interval))
    except KeyboardInterrupt:
        if disp is not None and disp._tty and display_stream is not None:
            display_stream.write("\n")
        if display_stream is not None:
            print("Watcher stopped.", file=display_stream, flush=True)
        elif args.write_json_only:
            print("Watcher stopped.", file=sys.stderr, flush=True)
    finally:
        if disp is not None:
            disp.restore()
        if close_stream and display_stream is not None:
            display_stream.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

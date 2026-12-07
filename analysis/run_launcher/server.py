#!/usr/bin/env python3
"""
Localhost-only interactive GLASS run launcher API + static UI.

- Never edits config/config.ini (session overlay under results/_launcher_sessions/)
- Starts full Nextflow: ./run_glass_nextflow.sh local --config <session.ini>
- Progress via progress_api (glass_watch parsers)

Usage:
  python analysis/run_launcher/server.py --port 8787
  ./scripts/serve_run_launcher.sh

DEBUG: GLASS_LAUNCHER_DEBUG=1
"""
from __future__ import annotations

import argparse
import json
import mimetypes
import os
import re
import signal
import subprocess
import sys
import threading
import time
from datetime import datetime
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Dict, List, Optional
from urllib.parse import parse_qs, unquote, urlparse

# Allow `python analysis/run_launcher/server.py` and package imports.
_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))
if str(_HERE.parent) not in sys.path:
    sys.path.insert(0, str(_HERE.parent))

from progress_api import find_result_dir, progress_for_result_dir  # noqa: E402

DEBUG = os.environ.get("GLASS_LAUNCHER_DEBUG", "").strip().lower() in (
    "1",
    "true",
    "yes",
    "on",
)

LAYER_TYPES = ("surface", "boundary", "surface_and_boundary")
_AROMATIC = frozenset({"PHE", "TYR", "TRP", "HIS"})


def _resolve_input_pdb(repo: Path, pdb_stem: str) -> Path:
    pdb_path = repo / "input_files" / f"{pdb_stem}.pdb"
    if pdb_path.is_file():
        return pdb_path
    alt = repo / "input_files" / pdb_stem
    if alt.is_file():
        return alt
    raise FileNotFoundError(f"PDB not found: input_files/{pdb_stem}.pdb")


def _chain_residue_sequence(pdb_path: Path, chain_id: str) -> List[tuple]:
    """Ordered unique (resi, resname) for chain — mirrors position_utils.sh awk."""
    chain = (chain_id or "A").strip() or "A"
    ordered: List[tuple] = []
    seen = set()
    with pdb_path.open(errors="replace") as fh:
        for line in fh:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            if len(line) < 26:
                continue
            if line[21:22] != chain:
                continue
            try:
                resi = int(line[22:26])
            except ValueError:
                continue
            resname = line[17:20].strip().upper()
            key = (resi, resname)
            if key in seen:
                continue
            seen.add(key)
            ordered.append(key)
    ordered.sort(key=lambda t: t[0])
    return ordered


def find_native_sequons(
    pdb_path: Path, chain_id: str, *, include_enhanced: bool = True
) -> Dict[str, Any]:
    """Classic N–X–S/T (+ optional enhanced aromatic) Asn starts — same as prepare_positions."""
    residues = _chain_residue_sequence(pdb_path, chain_id)
    classic: List[int] = []
    enhanced: List[int] = []
    n = len(residues)
    for i in range(0, max(0, n - 2)):
        r0, n0 = residues[i]
        _r1, n1 = residues[i + 1]
        _r2, n2 = residues[i + 2]
        if n0 == "ASN" and n1 != "PRO" and n2 in ("SER", "THR"):
            classic.append(r0)
    if include_enhanced:
        for i in range(0, max(0, n - 4)):
            _ra, na = residues[i]
            rn, nn = residues[i + 2]
            _rx, nx = residues[i + 3]
            _rt, nt = residues[i + 4]
            if na in _AROMATIC and nn == "ASN" and nx != "PRO" and nt in ("SER", "THR"):
                enhanced.append(rn)
    classic_u = sorted(set(classic))
    enhanced_u = sorted(set(enhanced))
    merged = sorted(set(classic_u) | set(enhanced_u))
    return {
        "classic": classic_u,
        "enhanced": enhanced_u,
        "positions": merged,
        "n": len(merged),
        "n_classic": len(classic_u),
        "n_enhanced": len(enhanced_u),
    }


def resolve_layer_positions(
    repo: Path, pdb_stem: str, chain_id: str, layer: str
) -> Dict[str, Any]:
    """Expand a layer keyword to residue numbers (same helper as prepare_positions)."""
    layer = (layer or "").strip().lower()
    if layer not in LAYER_TYPES:
        raise ValueError(
            f"Unknown layer {layer!r}; expected one of: {', '.join(LAYER_TYPES)}"
        )
    pdb_path = _resolve_input_pdb(repo, pdb_stem)
    # get_surface_residues lives in analysis/ (already on sys.path)
    from get_surface_residues import get_surface_residues  # noqa: WPS433

    chain = (chain_id or "A").strip() or "A"
    _dbg(f"layer resolve: pdb={pdb_path} chain={chain} layer={layer}")
    positions = get_surface_residues(
        pdb_file=str(pdb_path),
        chain_id=chain,
        layer_type=layer,
        debug=DEBUG,
    )
    positions = sorted({int(p) for p in (positions or [])})
    return {
        "layer": layer,
        "pdb_stem": pdb_stem.replace(".pdb", ""),
        "chain_id": chain,
        "positions": positions,
        "n": len(positions),
    }


def resolve_sequon_positions(
    repo: Path, pdb_stem: str, chain_id: str, *, enhanced: bool = True
) -> Dict[str, Any]:
    pdb_path = _resolve_input_pdb(repo, pdb_stem)
    chain = (chain_id or "A").strip() or "A"
    info = find_native_sequons(pdb_path, chain, include_enhanced=enhanced)
    info.update(
        {
            "pdb_stem": pdb_stem.replace(".pdb", ""),
            "chain_id": chain,
            "include_enhanced": enhanced,
        }
    )
    return info

# Keys the UI may overlay onto a session config. Prefer keys present in
# config/config.ini; this list documents known fields and UI grouping.
# Empty string is meaningful for these (do not drop as "blank overlay"):
EMPTY_OK_KEYS = frozenset(
    {
        "exclude_positions",
        "rosetta_apptainer_image",
        "initial_relax_out_prefix",
    }
)

# Structural keys are set from the 3D selection / PDB picker, not free-typed.
STRUCTURAL_KEYS = frozenset({"pdb_name", "chain_id", "position_ranges"})

# UI field metadata for /api/config/defaults (common stays compact; rest → advanced).
CONFIG_FIELD_META: List[Dict[str, Any]] = [
    # --- common ---
    {
        "key": "glycan_model",
        "section": "common",
        "type": "select",
        "options": ["glycans", "no_glycans"],
    },
    {
        "key": "enhanced_mode",
        "section": "common",
        "type": "select",
        "options": ["false", "true"],
    },
    {
        "key": "design_x_positions",
        "section": "advanced",
        "type": "select",
        "options": ["false", "true"],
        "hint": "Design X in N–X–S/T (CreateGlycanSequonMover). Default false; true untested",
    },
    {
        "key": "enable_pre_scan",
        "section": "common",
        "type": "select",
        "options": ["true", "false"],
    },
    {"key": "nag_score_cutoff", "section": "common", "type": "text"},
    {"key": "glycan_sampler_rounds", "section": "common", "type": "number", "min": 1},
    {"key": "nstruct", "section": "common", "type": "number", "min": 1},
    {"key": "glycan_batch_size", "section": "common", "type": "number", "min": 0},
    {
        "key": "decoy_output",
        "section": "common",
        "type": "select",
        "options": ["silent", "pdb"],
        "hint": "silent: binary .out + extract best PDBs; pdb: write all decoys",
    },
    {
        "key": "exclude_positions",
        "section": "common",
        "type": "text",
        "placeholder": "optional",
    },
    {
        "key": "pipeline_run_label",
        "section": "common",
        "type": "text",
        "placeholder": "optional",
    },
    # --- advanced ---
    {
        "key": "initial_relax",
        "section": "advanced",
        "type": "select",
        "options": ["false", "true"],
    },
    {
        "key": "initial_relax_nstruct",
        "section": "advanced",
        "type": "number",
        "min": 1,
    },
    {
        "key": "initial_relax_out_prefix",
        "section": "advanced",
        "type": "text",
        "placeholder": "r_",
    },
    {
        "key": "nag_pre_scan_relax",
        "section": "advanced",
        "type": "select",
        "options": ["local", "full"],
    },
    {"key": "RMSD_filter", "section": "advanced", "type": "number", "min": 0},
    {
        "key": "extract_improved_pdbs",
        "section": "advanced",
        "type": "select",
        "options": ["true", "false"],
        "hint": "Used when decoy_output=silent (interactive / extract helper)",
    },
    {
        "key": "add_native_sequon_starts_to_position_list",
        "section": "advanced",
        "type": "select",
        "options": ["false", "true"],
        "hint": "Usually false here — WT sequons are picked in the 3D UI",
    },
    {
        "key": "container_backend",
        "section": "advanced",
        "type": "select",
        "options": ["docker", "apptainer"],
    },
    {"key": "rosetta_docker_cont", "section": "advanced", "type": "text"},
    {
        "key": "rosetta_apptainer_image",
        "section": "advanced",
        "type": "text",
        "placeholder": "/path/to/rosetta.sif",
    },
    {
        "key": "pipeline_debug",
        "section": "advanced",
        "type": "select",
        "options": ["false", "true"],
    },
    {
        "key": "nextflow_local_queue_size",
        "section": "advanced",
        "type": "number",
        "min": 1,
    },
]

OVERLAY_KEYS = tuple(
    dict.fromkeys(
        [f["key"] for f in CONFIG_FIELD_META]
        + list(STRUCTURAL_KEYS)
    )
)

REPO: Path = Path(__file__).resolve().parents[2]
STATIC_DIR = _HERE / "static"

# Process state (single active run for v1)
_run_lock = threading.Lock()
_active: Dict[str, Any] = {
    "session_id": None,
    "session_dir": None,
    "result_dir": None,
    "pid": None,
    "proc": None,
    "started_at": None,
}


def _dbg(msg: str) -> None:
    if DEBUG:
        print(f"[DEBUG] launcher: {msg}", file=sys.stderr)


def parse_ini(path: Path) -> Dict[str, str]:
    out: Dict[str, str] = {}
    if not path.is_file():
        return out
    for line in path.read_text(errors="replace").splitlines():
        raw = line.strip()
        if not raw or raw.startswith("#") or raw.startswith(";"):
            continue
        if raw.startswith("[") and raw.endswith("]"):
            continue
        if "=" not in raw:
            continue
        key, val = raw.split("=", 1)
        key = key.strip()
        val = val.split("#", 1)[0].strip()
        out[key] = val
    return out


def write_session_ini(base: Path, dest: Path, overlay: Dict[str, str]) -> None:
    """Copy base ini text; replace or append overlay keys (preserve comments where possible).

    Important: do not use ``\\s`` around ``=`` — on lines like ``key =\\n`` (empty value),
    ``\\s`` eats the newline and the new value spills onto the next line, which breaks
    ConfigParser (seen as a bare ``default`` line after ``exclude_positions =``).
    """
    text = base.read_text(errors="replace") if base.is_file() else "[DEFAULT]\n"
    lines = text.splitlines(keepends=True)
    # Sanitize overlay values: single-line only.
    clean = {
        k: str(v).replace("\r", " ").replace("\n", " ").strip()
        for k, v in overlay.items()
    }
    replaced = set()
    out_lines: List[str] = []
    # [ \\t] only — never match the trailing newline of an empty-value line.
    key_re = re.compile(r"^([ \t]*)([A-Za-z0-9_]+)([ \t]*=[ \t]*)(.*?)[ \t]*\r?\n?$")
    for line in lines:
        m = key_re.match(line)
        if m and m.group(2) in clean:
            key = m.group(2)
            # Always rewrite as "key = value\n" (stable spacing).
            out_lines.append(f"{m.group(1)}{key} = {clean[key]}\n")
            replaced.add(key)
        else:
            out_lines.append(line if line.endswith("\n") else line + "\n")
    missing = [k for k in clean if k not in replaced]
    if missing:
        if out_lines and not out_lines[-1].endswith("\n"):
            out_lines[-1] += "\n"
        out_lines.append("\n# --- launcher session overlays ---\n")
        for k in missing:
            out_lines.append(f"{k} = {clean[k]}\n")
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text("".join(out_lines))


def list_pdbs(repo: Path) -> List[Dict[str, str]]:
    inp = repo / "input_files"
    rows = []
    if not inp.is_dir():
        return rows
    for p in sorted(inp.glob("*.pdb")):
        rows.append({"name": p.name, "stem": p.stem, "path": f"/pdb/{p.name}"})
    return rows


def sessions_root(repo: Path) -> Path:
    return repo / "results" / "_launcher_sessions"


def create_session(
    repo: Path,
    pdb_stem: str,
    chain_id: str,
    positions: List[int],
    config_overlay: Dict[str, str],
) -> Dict[str, Any]:
    if not positions:
        raise ValueError("Select at least one residue position")
    _resolve_input_pdb(repo, pdb_stem)  # validate early

    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    # Collision-safe session id (== results stamp). Keep full id including _pid suffix.
    while (sessions_root(repo) / stamp).exists():
        stamp = datetime.now().strftime("%Y%m%d_%H%M%S") + f"_{os.getpid()}"
    sdir = sessions_root(repo) / stamp
    sdir.mkdir(parents=True, exist_ok=True)

    pos_sorted = sorted(set(int(p) for p in positions))
    base = repo / "config" / "config.ini"
    base_keys = set(parse_ini(base).keys()) | set(OVERLAY_KEYS)
    overlay = {
        k: str(v)
        for k, v in config_overlay.items()
        if k in base_keys and k not in STRUCTURAL_KEYS
    }
    # Drop blank overlays except keys where empty is meaningful.
    overlay = {
        k: v.strip()
        for k, v in overlay.items()
        if str(v).strip() != "" or k in EMPTY_OK_KEYS
    }
    # Never treat a mistaken "default" (pipeline_run_label autofill) as exclude list.
    if overlay.get("exclude_positions", "").strip().lower() == "default":
        overlay["exclude_positions"] = ""
    overlay["pdb_name"] = pdb_stem
    overlay["chain_id"] = chain_id.strip() or "A"
    overlay["position_ranges"] = ",".join(str(p) for p in pos_sorted)
    # Interactive selection is explicit — do not auto-append native sequons unless UI asked.
    if "add_native_sequon_starts_to_position_list" not in overlay:
        overlay["add_native_sequon_starts_to_position_list"] = "false"

    session_ini = sdir / "session_config.ini"
    write_session_ini(base, session_ini, overlay)

    selection = {
        "session_id": stamp,
        "pdb_stem": pdb_stem,
        "chain_id": overlay["chain_id"],
        "positions": pos_sorted,
        "config": overlay,
        "session_ini": str(session_ini),
        "created_at": stamp,
    }
    (sdir / "selection.json").write_text(json.dumps(selection, indent=2) + "\n")
    _dbg(f"session {stamp}: {len(pos_sorted)} positions → {session_ini}")
    return selection


def predict_result_dir(repo: Path, session_ini: Path, stamp: str) -> Path:
    cfg = parse_ini(session_ini)
    pdb = cfg.get("pdb_name", "unknown")
    gly = cfg.get("glycan_model", "no_glycans") or "no_glycans"
    return repo / "results" / f"{pdb}_{gly}_{stamp}"


def start_nextflow(repo: Path, session: Dict[str, Any]) -> Dict[str, Any]:
    with _run_lock:
        proc = _active.get("proc")
        if proc is not None and proc.poll() is None:
            raise RuntimeError(
                f"A run is already active (pid={_active.get('pid')}). Stop it first."
            )

        session_id = session["session_id"]
        session_ini = Path(session["session_ini"])
        # Full session_id is the results stamp (may include _pid on collision).
        # Never truncate — truncated stamps can reuse/clobber another run folder.
        if re.match(r"^\d{8}_\d{6}", session_id):
            stamp = session_id
        else:
            stamp = datetime.now().strftime("%Y%m%d_%H%M%S")

        result_dir = predict_result_dir(repo, session_ini, stamp)
        log_path = Path(session.get("session_ini", ".")).parent / "nextflow_launcher.log"

        env = os.environ.copy()
        env["GLASS_RESULTS_STAMP"] = stamp
        # Keep JSON progress sidecar for the launcher UI; disable TTY roster.
        env["GLASS_WATCH_PROGRESS"] = env.get("GLASS_WATCH_PROGRESS", "1")
        env["GLASS_WATCH_TTY"] = "0"
        env["GLASS_NEXTFLOW_SKIP_ENV_SETUP"] = env.get("GLASS_NEXTFLOW_SKIP_ENV_SETUP", "0")

        cmd = [
            str(repo / "run_glass_nextflow.sh"),
            "local",
            "--config",
            str(session_ini.resolve()),
        ]
        _dbg(f"spawn: {' '.join(cmd)} stamp={stamp}")
        log_f = open(log_path, "w")
        proc = subprocess.Popen(
            cmd,
            cwd=str(repo),
            env=env,
            stdout=log_f,
            stderr=subprocess.STDOUT,
            start_new_session=True,
        )
        meta: Dict[str, Any] = {
            "session_id": session_id,
            "session_dir": str(Path(session_ini).parent),
            "session_ini": str(session_ini),
            "result_dir": str(result_dir),
            "result_name": result_dir.name,
            "stamp": stamp,
            "pid": proc.pid,
            "started_at": time.time(),
            "log": str(log_path),
            "cmd": cmd,
        }
        (Path(session_ini).parent / "run_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
        _active.update(
            {
                "session_id": session_id,
                "session_dir": str(Path(session_ini).parent),
                "result_dir": str(result_dir),
                "pid": proc.pid,
                "proc": proc,
                "started_at": meta["started_at"],
                "log_f": log_f,
                "log": str(log_path),
                "meta": meta,
            }
        )

    # Poll outside the lock so /api/run/stop and status are not blocked.
    time.sleep(0.6)
    with _run_lock:
        proc = _active.get("proc")
        log_f = _active.get("log_f")
        meta = dict(_active.get("meta") or {})
        log_path_s = str(meta.get("log") or _active.get("log") or "")
        code = proc.poll() if proc is not None else None
        if code is not None:
            if log_f:
                try:
                    log_f.flush()
                    log_f.close()
                except Exception:
                    pass
            tail = ""
            try:
                if log_path_s:
                    tail = Path(log_path_s).read_text(errors="replace")[-2000:]
            except Exception:
                pass
            meta["exit_code"] = code
            meta["early_exit"] = True
            meta["log_tail"] = tail
            _active.update({"proc": None, "pid": None, "log_f": None})
            raise RuntimeError(
                f"Nextflow exited immediately (code {code}). "
                f"Check session log: {log_path_s}\n{tail[-800:]}"
            )
        return meta


def stop_nextflow() -> Dict[str, Any]:
    with _run_lock:
        proc = _active.get("proc")
        pid = _active.get("pid")
        if proc is None or pid is None:
            return {"stopped": False, "reason": "no active run"}
        try:
            os.killpg(pid, signal.SIGTERM)
        except (ProcessLookupError, PermissionError, OSError):
            try:
                proc.terminate()
            except Exception:
                pass
        try:
            proc.wait(timeout=15)
        except Exception:
            try:
                os.killpg(pid, signal.SIGKILL)
            except Exception:
                pass
        log_f = _active.get("log_f")
        if log_f:
            try:
                log_f.close()
            except Exception:
                pass
        _active.update(
            {"proc": None, "pid": None, "log_f": None}
        )
        return {"stopped": True, "pid": pid}


def active_status(repo: Path) -> Dict[str, Any]:
    with _run_lock:
        result_dir = _active.get("result_dir")
        pid = _active.get("pid")
        proc = _active.get("proc")
        session_id = _active.get("session_id")
        running = proc is not None and proc.poll() is None
        exit_code = None if proc is None else proc.poll()

    progress = None
    if result_dir:
        rd = Path(result_dir)
        if rd.is_dir():
            try:
                progress = progress_for_result_dir(rd)
            except Exception as e:
                progress = {"error": str(e), "result_dir": result_dir}
        else:
            progress = {
                "result_dir": result_dir,
                "result_name": rd.name,
                "n_positions": 0,
                "positions": [],
                "waiting_for_dir": True,
                "overall_frac": 0.0,
                "done": 0,
                "failed": 0,
                "running": 0,
                "waiting": 0,
                "has_analysis": False,
                "has_interactive": False,
            }

    return {
        "active": bool(running),
        "session_id": session_id,
        "pid": pid,
        "exit_code": exit_code,
        "result_dir": result_dir,
        "progress": progress,
    }


def resolve_target_result_dir(
    repo: Path, result_name: Optional[str] = None
) -> Path:
    """Active launcher result, named result, or latest discoverable run."""
    if result_name:
        rd = find_result_dir(repo, result_name)
        if rd is None:
            raise FileNotFoundError(f"Unknown result: {result_name}")
        return rd
    st = active_status(repo)
    if st.get("result_dir"):
        rd = Path(st["result_dir"])
        if rd.is_dir():
            return rd
    rd = find_result_dir(repo, None)
    if rd is None:
        raise FileNotFoundError(
            "No result directory yet — start a run or wait for analysis to finish"
        )
    return rd


def _analysis_inputs_ready(result_dir: Path) -> tuple[bool, str]:
    """Whether we can build/open interactive analysis for this run.

    Require analysis CSV or an already-built viewer — do not trigger mid-run
    merge/analysis from partial scorefiles.
    """
    interactive = result_dir / "analysis_results" / "interactive" / "index.html"
    if interactive.is_file():
        return True, "interactive"
    analysis_dir = result_dir / "analysis_results"
    if analysis_dir.is_dir() and any(analysis_dir.glob("*analysis*.csv")):
        return True, "csv"
    return (
        False,
        "Interactive analysis is not ready yet — wait until the pipeline finishes "
        "analysis (analysis_results/*.csv). Then click Open interactive analysis again.",
    )


def open_interactive_analysis(
    repo: Path,
    *,
    result_name: Optional[str] = None,
    chain_id: str = "A",
    prefer_hub: bool = True,
) -> Dict[str, Any]:
    """
    Build interactive report (+ hub) for a results run and return same-origin URLs
    served under /results/ by this launcher (no second http.server needed).
    """
    result_dir = resolve_target_result_dir(repo, result_name)
    ready, reason = _analysis_inputs_ready(result_dir)
    if not ready:
        # Friendly, JSON-safe early exit (do not import/build while jobs are still running).
        raise FileNotFoundError(reason)

    # analysis/ is already on sys.path
    from build_interactive_hub import build_hub, build_missing_for_run, discover_runs
    from build_interactive_report import build_report

    chain = (chain_id or "A").strip() or "A"
    interactive = result_dir / "analysis_results" / "interactive" / "index.html"
    built_report = False
    notes: List[str] = [f"inputs={reason}"]

    if not interactive.is_file():
        runs = discover_runs(repo / "results")
        run = next((r for r in runs if r.get("name") == result_dir.name), None)
        if run is not None:
            ok = build_missing_for_run(repo, run, chain_id=chain)
            built_report = ok
            if not ok:
                raise RuntimeError(
                    f"Could not build interactive analysis for {result_dir.name}. "
                    "Wait until scorefiles/analysis CSVs exist, then retry."
                )
            notes.append("built via hub prepare (merge/analysis if needed)")
        else:
            analysis_dir = result_dir / "analysis_results"
            if not analysis_dir.is_dir():
                raise FileNotFoundError(
                    f"Missing analysis_results/ under {result_dir.name} — "
                    "pipeline analysis has not finished yet"
                )
            build_report(result_dir=result_dir, repo=repo, chain_id=chain)
            built_report = True
            notes.append("built interactive report")

    if not interactive.is_file():
        raise FileNotFoundError(f"Interactive report missing after build: {interactive}")

    hub_dir = build_hub(repo=repo, build_missing=False, chain_id=chain)
    notes.append(f"hub refreshed ({hub_dir})")

    report_url = f"/results/{result_dir.name}/analysis_results/interactive/"
    hub_url = "/results/interactive_hub/"
    return {
        "ok": True,
        "result_name": result_dir.name,
        "result_dir": str(result_dir),
        "built_report": built_report,
        "hub_url": hub_url,
        "report_url": report_url,
        "open_url": hub_url if prefer_hub else report_url,
        "notes": notes,
    }


def _guess_content_type(path: Path) -> str:
    ctype, _ = mimetypes.guess_type(str(path))
    if ctype:
        return ctype
    if path.suffix.lower() == ".pdb":
        return "chemical/x-pdb"
    if path.suffix.lower() in (".json",):
        return "application/json"
    return "application/octet-stream"


def _under_root(path: Path, root: Path) -> bool:
    try:
        path.relative_to(root)
        return True
    except ValueError:
        return False


def _safe_results_file(repo: Path, url_path: str) -> Optional[Path]:
    """Map /results/<...> to repo/results/<...>; directories get index.html. Reject escapes."""
    raw = unquote(url_path)
    if raw.startswith("/results/"):
        rel = raw[len("/results/") :]
    elif raw == "/results":
        rel = "interactive_hub/"
    else:
        return None
    rel = rel.lstrip("/")
    if not rel or ".." in Path(rel).parts:
        return None
    root = (repo / "results").resolve()
    fp = (root / rel).resolve()
    if not _under_root(fp, root):
        return None
    if fp.is_dir():
        index = fp / "index.html"
        return index if index.is_file() else None
    if fp.is_file():
        return fp
    return None


def _read_json_body(handler: SimpleHTTPRequestHandler) -> Dict[str, Any]:
    length = int(handler.headers.get("Content-Length") or 0)
    if length <= 0:
        return {}
    raw = handler.rfile.read(length)
    try:
        return json.loads(raw.decode("utf-8"))
    except json.JSONDecodeError as e:
        raise ValueError(f"Invalid JSON: {e}") from e


def _send_json(handler: SimpleHTTPRequestHandler, code: int, obj: Any) -> None:
    data = json.dumps(obj).encode("utf-8")
    handler.send_response(code)
    handler.send_header("Content-Type", "application/json")
    handler.send_header("Content-Length", str(len(data)))
    handler.send_header("Cache-Control", "no-store")
    handler.end_headers()
    handler.wfile.write(data)


def _send_file(handler: SimpleHTTPRequestHandler, path: Path, content_type: str) -> None:
    data = path.read_bytes()
    handler.send_response(200)
    handler.send_header("Content-Type", content_type)
    handler.send_header("Content-Length", str(len(data)))
    handler.end_headers()
    handler.wfile.write(data)


class LauncherHandler(SimpleHTTPRequestHandler):
    repo: Path = REPO

    def log_message(self, fmt: str, *args: Any) -> None:
        if DEBUG:
            super().log_message(fmt, *args)

    def do_OPTIONS(self) -> None:  # CORS not needed for same-origin; keep simple
        self.send_response(204)
        self.end_headers()

    def do_GET(self) -> None:
        parsed = urlparse(self.path)
        path = unquote(parsed.path)
        try:
            if path in ("/", "/index.html"):
                _send_file(self, STATIC_DIR / "index.html", "text/html; charset=utf-8")
                return
            if path.startswith("/static/"):
                rel = path[len("/static/") :]
                fp = (STATIC_DIR / rel).resolve()
                if not str(fp).startswith(str(STATIC_DIR.resolve())) or not fp.is_file():
                    self.send_error(404)
                    return
                ctype = "application/octet-stream"
                if fp.suffix == ".css":
                    ctype = "text/css"
                elif fp.suffix == ".js":
                    ctype = "application/javascript"
                elif fp.suffix == ".html":
                    ctype = "text/html; charset=utf-8"
                _send_file(self, fp, ctype)
                return
            if path.startswith("/pdb/"):
                name = path[len("/pdb/") :]
                if "/" in name or ".." in name or not name.endswith(".pdb"):
                    self.send_error(400)
                    return
                fp = (self.repo / "input_files" / name).resolve()
                if not str(fp).startswith(str((self.repo / "input_files").resolve())) or not fp.is_file():
                    self.send_error(404)
                    return
                _send_file(self, fp, "chemical/x-pdb")
                return
            if path == "/api/pdbs":
                _send_json(self, 200, {"pdbs": list_pdbs(self.repo)})
                return
            if path == "/api/layers":
                qs = parse_qs(parsed.query)
                pdb = (qs.get("pdb") or qs.get("pdb_stem") or [""])[0].strip()
                chain = (qs.get("chain") or qs.get("chain_id") or ["A"])[0]
                layer = (qs.get("layer") or ["surface"])[0]
                if not pdb:
                    raise ValueError("Missing pdb= (stem or filename)")
                stem = pdb[:-4] if pdb.lower().endswith(".pdb") else pdb
                _send_json(self, 200, resolve_layer_positions(self.repo, stem, chain, layer))
                return
            if path == "/api/sequons":
                qs = parse_qs(parsed.query)
                pdb = (qs.get("pdb") or qs.get("pdb_stem") or [""])[0].strip()
                chain = (qs.get("chain") or qs.get("chain_id") or ["A"])[0]
                enh_raw = (qs.get("enhanced") or ["true"])[0].strip().lower()
                enhanced = enh_raw in ("1", "true", "yes", "on")
                if not pdb:
                    raise ValueError("Missing pdb= (stem or filename)")
                stem = pdb[:-4] if pdb.lower().endswith(".pdb") else pdb
                _send_json(
                    self,
                    200,
                    resolve_sequon_positions(self.repo, stem, chain, enhanced=enhanced),
                )
                return
            if path == "/api/config/defaults":
                cfg = parse_ini(self.repo / "config" / "config.ini")
                # Include every key from config.ini so new settings appear in Advanced.
                known = list(OVERLAY_KEYS)
                for k in cfg:
                    if k not in known and k not in STRUCTURAL_KEYS:
                        known.append(k)
                fields = list(CONFIG_FIELD_META)
                meta_keys = {f["key"] for f in fields}
                for k in known:
                    if k in STRUCTURAL_KEYS or k in meta_keys:
                        continue
                    fields.append(
                        {
                            "key": k,
                            "section": "advanced",
                            "type": "text",
                        }
                    )
                _send_json(
                    self,
                    200,
                    {
                        "config": {k: cfg.get(k, "") for k in known},
                        "all": cfg,
                        "overlay_keys": known,
                        "fields": fields,
                        "structural_keys": sorted(STRUCTURAL_KEYS),
                    },
                )
                return
            if path == "/api/run/status":
                qs = parse_qs(parsed.query)
                result_name = (qs.get("result") or [None])[0]
                st = active_status(self.repo)
                if result_name:
                    rd = find_result_dir(self.repo, result_name)
                    if rd is not None:
                        try:
                            st["progress"] = progress_for_result_dir(rd)
                        except Exception as e:
                            st["progress"] = {"error": str(e), "result_dir": str(rd)}
                _send_json(self, 200, st)
                return
            # Serve results/ (interactive hub + per-run viewers) from this same server.
            if path == "/results" or path.startswith("/results/"):
                if path.rstrip("/") == "/results":
                    self.send_response(302)
                    self.send_header("Location", "/results/interactive_hub/")
                    self.end_headers()
                    return
                fp = _safe_results_file(self.repo, path)
                if fp is None:
                    self.send_error(404)
                    return
                _send_file(self, fp, _guess_content_type(fp))
                return
            self.send_error(404)
        except Exception as e:
            _dbg(f"GET error: {e}")
            _send_json(self, 500, {"error": str(e)})

    def do_POST(self) -> None:
        parsed = urlparse(self.path)
        path = unquote(parsed.path)
        try:
            body = _read_json_body(self)
            if path == "/api/analysis/open":
                prefer = body.get("prefer", "hub")
                try:
                    meta = open_interactive_analysis(
                        self.repo,
                        result_name=(body.get("result_name") or body.get("result") or None),
                        chain_id=str(body.get("chain_id") or "A"),
                        prefer_hub=(str(prefer).lower() != "report"),
                    )
                    _send_json(self, 200, meta)
                except FileNotFoundError as e:
                    # Not ready yet (e.g. jobs still running) — keep JSON, HTTP 409.
                    _send_json(
                        self,
                        409,
                        {"ok": False, "ready": False, "error": str(e)},
                    )
                return
            if path == "/api/session":
                positions = body.get("positions") or []
                if isinstance(positions, str):
                    positions = [
                        int(x) for x in re.split(r"[,\s]+", positions) if x.strip().isdigit()
                    ]
                positions = [int(p) for p in positions]
                sel = create_session(
                    repo=self.repo,
                    pdb_stem=str(body.get("pdb_stem") or body.get("pdb_name") or "").strip(),
                    chain_id=str(body.get("chain_id") or "A"),
                    positions=positions,
                    config_overlay=dict(body.get("config") or {}),
                )
                _send_json(self, 200, sel)
                return
            if path == "/api/run/start":
                session_id = body.get("session_id")
                if not session_id:
                    # Allow inline create+start
                    positions = [int(p) for p in (body.get("positions") or [])]
                    sel = create_session(
                        repo=self.repo,
                        pdb_stem=str(body.get("pdb_stem") or "").strip(),
                        chain_id=str(body.get("chain_id") or "A"),
                        positions=positions,
                        config_overlay=dict(body.get("config") or {}),
                    )
                else:
                    sdir = sessions_root(self.repo) / str(session_id)
                    sel_path = sdir / "selection.json"
                    if not sel_path.is_file():
                        raise FileNotFoundError(f"Unknown session_id: {session_id}")
                    sel = json.loads(sel_path.read_text())
                meta = start_nextflow(self.repo, sel)
                _send_json(self, 200, meta)
                return
            if path == "/api/run/stop":
                _send_json(self, 200, stop_nextflow())
                return
            self.send_error(404)
        except Exception as e:
            _dbg(f"POST error: {e}")
            _send_json(self, 400, {"error": str(e)})


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo", type=Path, default=REPO)
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=int(os.environ.get("GLASS_LAUNCHER_PORT", "8787")))
    args = ap.parse_args()

    if args.host not in ("127.0.0.1", "localhost", "::1"):
        print("Refusing non-localhost bind (safety).", file=sys.stderr)
        return 2

    LauncherHandler.repo = args.repo.resolve()
    STATIC_DIR.mkdir(parents=True, exist_ok=True)
    if not (STATIC_DIR / "index.html").is_file():
        print(f"Warning: missing UI at {STATIC_DIR / 'index.html'}", file=sys.stderr)
    # Same logo asset as interactive analysis / hub (Github_Glass_theme.png → static/logo.png).
    try:
        from build_interactive_report import prepare_logo

        prepare_logo(LauncherHandler.repo, STATIC_DIR, max_height=44)
    except Exception as e:
        _dbg(f"launcher logo prepare skipped: {e}")

    httpd = ThreadingHTTPServer((args.host, args.port), LauncherHandler)
    url = f"http://{args.host}:{args.port}/"
    print(f"GLASS run launcher: {url}")
    print("Ctrl+C to stop (does not stop an active Nextflow run — use Stop in the UI).")
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down launcher server…")
    finally:
        httpd.server_close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

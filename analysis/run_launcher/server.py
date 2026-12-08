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

from glass_3d_assets import launcher_debug_env, sync_glass_3dmol_js  # noqa: E402
from ini_utils import parse_ini  # noqa: E402
from pdb_sequons import find_native_sequons  # noqa: E402


def _resolve_input_pdb(repo: Path, pdb_stem: str) -> Path:
    pdb_path = repo / "input_files" / f"{pdb_stem}.pdb"
    if pdb_path.is_file():
        return pdb_path
    alt = repo / "input_files" / pdb_stem
    if alt.is_file():
        return alt
    raise FileNotFoundError(f"PDB not found: input_files/{pdb_stem}.pdb")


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


def resolve_interface_positions(
    repo: Path,
    pdb_stem: str,
    chain_id: str,
    partners: str,
    *,
    neighbor_distance: float = 8.0,
) -> Dict[str, Any]:
    """Resolve ``exclude_positions = interface_<partners>`` residues for preview/UI."""
    from get_interface_residues import get_interface_residues  # noqa: WPS433

    pdb_path = _resolve_input_pdb(repo, pdb_stem)
    chain = (chain_id or "A").strip() or "A"
    partners_clean = re.sub(r"[^A-Za-z]", "", partners or "")
    if not partners_clean:
        raise ValueError(
            "Missing partners= (concatenated partner chain IDs, e.g. HL or BC)"
        )
    _dbg(
        f"interface resolve: pdb={pdb_path} chain={chain} partners={partners_clean} "
        f"neighbor={neighbor_distance}"
    )
    positions = get_interface_residues(
        str(pdb_path),
        chain,
        partners_clean,
        neighbor_distance=float(neighbor_distance),
        debug=DEBUG,
    )
    positions = sorted({int(p) for p in (positions or [])})
    return {
        "pdb_stem": pdb_stem.replace(".pdb", ""),
        "chain_id": chain,
        "partners": partners_clean,
        "neighbor_distance": float(neighbor_distance),
        "exclude_token": f"interface_{partners_clean}",
        "positions": positions,
        "n": len(positions),
    }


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
# label = human-readable name; help = config.ini-style explanation (shown in (i) tip).
# key remains the config.ini variable name.
CONFIG_FIELD_META: List[Dict[str, Any]] = [
    # --- common ---
    {
        "key": "glycan_model",
        "label": "Glycan modeling",
        "section": "common",
        "type": "select",
        "options": ["glycans", "no_glycans"],
        "help": (
            "Which Rosetta protocol to run. "
            "glycans — sequon design + Man5/GlycanTreeModeler + full relax. "
            "no_glycans — sequon design + neighborhood relax + PTM metric only (no glycan modeling)."
        ),
    },
    {
        "key": "enhanced_mode",
        "label": "Enhanced sequon motif",
        "section": "common",
        "type": "select",
        "options": ["false", "true"],
        "help": (
            "Use the enhanced aromatic sequon motif ([%AROMATIC]-N[^P][ST]) instead of "
            "basic N–X–S/T when designing sequons."
        ),
    },
    {
        "key": "design_x_positions",
        "label": "Design X in N–X–S/T",
        "section": "advanced",
        "type": "select",
        "options": ["false", "true"],
        "help": (
            "CreateGlycanSequonMover: allow design of the X residue in N–X–S/T. "
            "Default false (tested). true is wired but has not been validated by us."
        ),
    },
    {
        "key": "enable_pre_scan",
        "label": "NAG pre-scan filter",
        "section": "common",
        "type": "select",
        "options": ["true", "false"],
        "help": (
            "When true and glycan modeling is on: after sequon/neighborhood relax, attach a "
            "single NAG, relax, and gate on nag_score_cutoff before Man5 + GlycanTreeModeler. "
            "Failed decoys exit early. Ignored for no_glycans."
        ),
    },
    {
        "key": "nag_score_cutoff",
        "label": "NAG pre-scan cutoff",
        "section": "common",
        "type": "text",
        "help": (
            "NAG pre-scan cutoff (enable_pre_scan only). Dual syntax: "
            "5 — absolute ΔE = E_NAG − E_WT up to 5 REU; "
            "5% — relative: allow ΔE / |E_WT| < 0.05. "
            "0 means not worse than native in absolute mode."
        ),
    },
    {
        "key": "glycan_sampler_rounds",
        "label": "Glycan sampler rounds",
        "section": "common",
        "type": "number",
        "min": 1,
        "help": (
            "GlycanTreeModeler glycan_sampler_rounds (glycans mode only). "
            "Paper/historical default is 150; lower (e.g. 25) for faster screening. "
            "Ignored for no_glycans."
        ),
    },
    {
        "key": "nstruct",
        "label": "Decoys per position",
        "section": "common",
        "type": "number",
        "min": 1,
        "help": (
            "Number of structures to generate per position for glycan masking "
            "(usually ~50 for diversity). Initial relax uses initial_relax_nstruct instead."
        ),
    },
    {
        "key": "glycan_batch_size",
        "label": "Glycan batch size",
        "section": "common",
        "type": "number",
        "min": 0,
        "help": (
            "When modeling glycans, split each position into batches of this many structures "
            "for HPC robustness. Batches = ceil(nstruct / batch_size). "
            "Unset or < 1 → single batch per position."
        ),
    },
    {
        "key": "decoy_output",
        "label": "Decoy output format",
        "section": "common",
        "type": "select",
        "options": ["silent", "pdb"],
        "help": (
            "silent — binary silent .out only (smaller/faster); pipeline extracts one best "
            "PDB per position after merge. pdb — write every decoy as a PDB directly."
        ),
    },
    {
        "key": "exclude_positions",
        "label": "Exclude positions",
        "section": "common",
        "type": "text",
        "placeholder": "10,25 or interface_HL",
        # Visible UI: amber Excluded panel in the launcher (field kept for session overlay).
        "help": (
            "Positions to drop: numeric ranges (e.g. 10,12,99 or 10-15) and/or "
            "interface_<partners> (e.g. interface_HL). Edited via the Excluded panel; "
            "wild-type sequon Asn starts are not dropped by interface_* alone."
        ),
    },
    {
        "key": "pipeline_run_label",
        "label": "Run label",
        "section": "common",
        "type": "text",
        "placeholder": "optional",
        "help": (
            "Label for this run (used in the analysis done-marker file name: "
            ".analysis_done_<label>)."
        ),
    },
    # --- advanced ---
    {
        "key": "initial_relax",
        "label": "Initial FastRelax",
        "section": "advanced",
        "type": "select",
        "options": ["false", "true"],
        "help": (
            "Run FastRelax on the input PDB before glycan masking. The lowest-score "
            "structure is written to results/.../initial_relax/ and used as the "
            "pipeline starting model. When false, input_files/<pdb_name>.pdb is used."
        ),
    },
    {
        "key": "initial_relax_nstruct",
        "label": "Initial relax replicates",
        "section": "advanced",
        "type": "number",
        "min": 1,
        "help": (
            "Initial relax only: N parallel FastRelax replicates (same command each). "
            "Not the same as decoys-per-position (nstruct) for glycan masking."
        ),
    },
    {
        "key": "initial_relax_out_prefix",
        "label": "Initial relax output prefix",
        "section": "advanced",
        "type": "text",
        "placeholder": "r_",
        "help": (
            "Rosetta -out:prefix for initial-relax decoys (avoids name clashes). "
            "Empty = omit the flag. Default r_."
        ),
    },
    {
        "key": "nag_pre_scan_relax",
        "label": "NAG pre-scan relax mode",
        "section": "advanced",
        "type": "select",
        "options": ["local", "full"],
        "help": (
            "Post-NAG relax before the pre-scan score gate (enable_pre_scan only): "
            "local — neighborhood FastRelax (~10 Å; faster); "
            "full — whole-pose FastRelax (slow)."
        ),
    },
    {
        "key": "RMSD_filter",
        "label": "RMSD filter (Å)",
        "section": "advanced",
        "type": "number",
        "min": 0,
        "help": (
            "Discard designs with backbone RMSD greater than this value (Å). "
            "Lower is more stringent."
        ),
    },
    {
        "key": "extract_improved_pdbs",
        "label": "Extract best decoy PDBs",
        "section": "advanced",
        "type": "select",
        "options": ["true", "false"],
        "help": (
            "If decoy_output=silent: after merge (and in postprocess), extract one best "
            "decoy PDB per position — highest PTM, then lowest design ΔE. "
            "No-op when decoy_output=pdb."
        ),
    },
    {
        "key": "add_native_sequon_starts_to_position_list",
        "label": "Auto-add wild-type sequons",
        "section": "advanced",
        "type": "select",
        "options": ["false", "true"],
        "help": (
            "If true, append native N–X–S/T (and enhanced) Asn starts not already in the "
            "position list. In the interactive launcher this is forced false — use "
            "“Select wild-type sequons” in 3D instead. config.ini still applies to "
            "non-interactive pipelines."
        ),
    },
    {
        "key": "container_backend",
        "label": "Rosetta container backend",
        "section": "advanced",
        "type": "select",
        "options": ["docker", "apptainer"],
        "help": (
            "How to run Rosetta: docker (uses rosetta_docker_cont) or "
            "apptainer (uses rosetta_apptainer_image)."
        ),
    },
    {
        "key": "rosetta_docker_cont",
        "label": "Docker image",
        "section": "advanced",
        "type": "text",
        "help": "Rosetta Docker image name when container_backend = docker.",
    },
    {
        "key": "rosetta_apptainer_image",
        "label": "Apptainer image path",
        "section": "advanced",
        "type": "text",
        "placeholder": "/path/to/rosetta.sif",
        "help": (
            "Path to the Rosetta Apptainer/Singularity .sif when "
            "container_backend = apptainer."
        ),
    },
    {
        "key": "pipeline_debug",
        "label": "Pipeline debug logging",
        "section": "advanced",
        "type": "select",
        "options": ["false", "true"],
        "help": "Verbose prepare_positions / pipeline logging.",
    },
    {
        "key": "nextflow_local_queue_size",
        "label": "Local parallel jobs",
        "section": "advanced",
        "type": "number",
        "min": 1,
        "help": (
            "Max concurrent tasks on one machine (-profile local): Nextflow "
            "executor.queueSize and initial_relax replicate concurrency. "
            "Missing/invalid → 5."
        ),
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
    # Interactive runs: never auto-append WT sequons via prepare_positions.
    # Wild-type sites run only when the user clicked "Select wild-type sequons"
    # (they are then already in position_ranges). Do not inherit true from
    # config/config.ini. Non-interactive pipelines still honor that key in config.
    # DEBUG: GLASS_LAUNCHER_DEBUG=1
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

    runs = discover_runs(repo / "results")
    run = next((r for r in runs if r.get("name") == result_dir.name), None)
    had_interactive = interactive.is_file()
    if not had_interactive and run is not None:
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
        # Refresh HTML/JS/colors; skip Rosetta re-extract when decoys already exist.
        build_report(
            result_dir=result_dir,
            repo=repo,
            chain_id=chain,
            force_extract=not had_interactive,
        )
        built_report = True
        notes.append(
            "refreshed interactive report (no force extract)"
            if had_interactive
            else "built interactive report"
        )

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
    """Map /results/<...> to repo/results/<...>; directories get index.html. Reject escapes.

    Containment is on the path under results/ (no ``..`` segments). Do **not**
    require the resolved symlink target to stay under results/ — interactive
    viewers intentionally link ``models/native.pdb`` → ``input_files/*.pdb``.
    ``Path.is_file()`` / ``read_bytes()`` still follow the symlink for serving.
    DEBUG: GLASS_LAUNCHER_DEBUG=1
    """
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
    # Lexical join only — resolving would reject input_files symlinks.
    fp = root / rel
    if not _under_root(fp, root):
        return None
    if fp.is_dir():
        index = fp / "index.html"
        return index if index.is_file() else None
    # is_file() is True for symlinks to existing files.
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
            if path == "/api/interface":
                qs = parse_qs(parsed.query)
                pdb = (qs.get("pdb") or qs.get("pdb_stem") or [""])[0].strip()
                chain = (qs.get("chain") or qs.get("chain_id") or ["A"])[0]
                partners = (qs.get("partners") or [""])[0].strip()
                nd_raw = (qs.get("neighbor_distance") or qs.get("neighbor") or ["8.0"])[0]
                try:
                    neighbor = float(nd_raw)
                except ValueError as e:
                    raise ValueError(f"Invalid neighbor_distance={nd_raw!r}") from e
                if not pdb:
                    raise ValueError("Missing pdb= (stem or filename)")
                stem = pdb[:-4] if pdb.lower().endswith(".pdb") else pdb
                _send_json(
                    self,
                    200,
                    resolve_interface_positions(
                        self.repo, stem, chain, partners, neighbor_distance=neighbor
                    ),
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
    sync_glass_3dmol_js(STATIC_DIR / "glass_3dmol.js", debug=launcher_debug_env() or DEBUG)
    if not (STATIC_DIR / "index.html").is_file():
        print(f"Warning: missing UI at {STATIC_DIR / 'index.html'}", file=sys.stderr)
    # Same logo asset as interactive analysis / hub (Github_Glass_theme.png → static/logo.png).
    try:
        from build_interactive_report import prepare_logo

        prepare_logo(LauncherHandler.repo, STATIC_DIR, max_height=44)
    except Exception as e:
        _dbg(f"launcher logo prepare skipped: {e}")

    # Avoid EADDRINUSE after Ctrl+C / rapid restart (common "unable to connect" race).
    ThreadingHTTPServer.allow_reuse_address = True
    try:
        httpd = ThreadingHTTPServer((args.host, args.port), LauncherHandler)
    except OSError as e:
        print(
            f"Error: could not bind {args.host}:{args.port} ({e}). "
            "Another process may still be releasing the port — wait a second and retry, "
            "or: ./scripts/serve_run_launcher.sh --port 8790",
            file=sys.stderr,
        )
        return 1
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

#!/usr/bin/env python3
"""
Build a standalone interactive HTML report from existing GLASS analysis outputs.

Additive only: does not modify analysis/pipeline code. Reads CSV + PDBs already
on disk and writes under <result_dir>/analysis_results/interactive/.

Also re-derives d_total_score from the merged scorefile when design-ΔE columns
are present (avoids the old total_score_filter − native_total_energy mistake).

Usage:
  python analysis/build_interactive_report.py \\
      --result-dir results/Hk6a_E2c3_AR3A_example_glycans_20261204_141823

  cd results/.../analysis_results/interactive && python -m http.server 8765

DEBUG: GLASS_HTML_VIEW_DEBUG=1
"""
from __future__ import annotations

import argparse
import csv
import html as html_lib
import json
import os
import re
import shutil
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

DEBUG = os.environ.get("GLASS_HTML_VIEW_DEBUG", "").strip().lower() in (
    "1",
    "true",
    "yes",
    "on",
)

# Scatter colors — identical to CLI PlottingUtils (3D accents live in glass_3dmol.js).
from glass_3d_assets import (  # noqa: E402
    interactive_html_template,
    sync_interactive_report_assets,
)
from ini_utils import ini_truthy, parse_ini  # noqa: E402
from pdb_sequons import find_native_sequons  # noqa: E402
from plotting_utils import PlottingUtils as _PU  # noqa: E402

COLOR_MAP = _PU.get_standard_colors()

MARKER_MAP = {
    "^": "triangle-up",
    "o": "circle",
    "s": "square",
    "X": "x",
    "x": "x",
    "D": "diamond",
    "v": "triangle-down",
}


def _dbg(msg: str) -> None:
    if DEBUG:
        print(f"[DEBUG] html_view: {msg}", file=sys.stderr)


def find_analysis_csv(analysis_dir: Path) -> Path:
    cands = sorted(analysis_dir.glob("glycan_analysis_*_glycans.csv"))
    if not cands:
        cands = sorted(analysis_dir.glob("glycan_analysis_*.csv"))
    if not cands:
        cands = sorted(analysis_dir.glob("*analysis*.csv"))
    if not cands:
        raise FileNotFoundError(
            f"No analysis CSV under {analysis_dir} (expected glycan_analysis_*_glycans.csv)"
        )
    return cands[0]


def find_scorefile(result_dir: Path, pdb_stem: str) -> Optional[Path]:
    preferred = result_dir / f"{pdb_stem}.sc"
    if preferred.is_file():
        return preferred
    scs = sorted(result_dir.glob("*.sc"))
    return scs[0] if scs else None


def infer_pdb_stem(result_dir: Path, csv_path: Path) -> str:
    name = csv_path.stem
    m = re.match(r"glycan_analysis_(.+)_glycans$", name)
    if m:
        return m.group(1)
    sc = list(result_dir.glob("*.sc"))
    if sc:
        return sc[0].stem
    return result_dir.name.split("_glycans")[0]



def load_run_cfg(repo: Path, result_dir: Path) -> Dict[str, str]:
    """Prefer run-local ``.glass/run_config.ini``, else repo ``config/config.ini``."""
    for cand in (
        result_dir / ".glass" / "run_config.ini",
        repo / "config" / "config.ini",
    ):
        if cand.is_file():
            return parse_ini(cand)
    return {}


def find_native_pdb(
    repo: Path,
    result_dir: Path,
    pdb_stem: str,
    cfg: Optional[Dict[str, str]] = None,
) -> Path:
    """Resolve the wild-type / starting decoy for the interactive viewer.

    Prefer the **same structure the glycan-masking pipeline started from**:
    ``results/<run>/initial_relax/<prefix><pdb_name>.pdb`` when ``initial_relax``
    was enabled (best FastRelax replicate), else ``input_files/<pdb_name>.pdb``.
    DEBUG: GLASS_HTML_VIEW_DEBUG=1
    """
    if cfg is None:
        cfg = load_run_cfg(repo, result_dir)

    pdb_name = (cfg.get("pdb_name") or "").strip() or pdb_stem
    # Analysis stems sometimes include an r_ prefix from initial_relax naming.
    if "initial_relax_out_prefix" in cfg:
        prefix = (cfg.get("initial_relax_out_prefix") or "").strip()
    else:
        prefix = "r_"
    initial_relax = ini_truthy(cfg.get("initial_relax", "false"))

    if prefix and pdb_name.startswith(prefix):
        workflow_stem = pdb_name
        bare_name = pdb_name[len(prefix) :]
    elif initial_relax and prefix:
        workflow_stem = prefix + pdb_name
        bare_name = pdb_name
    else:
        workflow_stem = pdb_stem
        bare_name = pdb_name

    ir_dir = result_dir / "initial_relax"
    candidates: List[Path] = []
    # Pipeline start when initial_relax wrote a structure for this run.
    if initial_relax or ir_dir.is_dir():
        for stem in (
            workflow_stem,
            pdb_stem,
            f"{prefix}{bare_name}" if prefix else "",
            bare_name,
        ):
            if not stem:
                continue
            candidates.append(ir_dir / f"{stem}.pdb")
    # Fallbacks: input PDB (with/without relax prefix).
    for stem in (bare_name, pdb_name, pdb_stem, workflow_stem):
        if not stem:
            continue
        candidates.append(repo / "input_files" / f"{stem}.pdb")
    if pdb_stem.startswith("r_"):
        candidates.append(repo / "input_files" / f"{pdb_stem[2:]}.pdb")
    else:
        candidates.append(repo / "input_files" / f"r_{pdb_stem}.pdb")

    seen = set()
    uniq: List[Path] = []
    for p in candidates:
        rp = str(p)
        if rp in seen:
            continue
        seen.add(rp)
        uniq.append(p)
    for p in uniq:
        if p.is_file():
            _dbg(f"native/start PDB: {p} (initial_relax={initial_relax})")
            return p
    raise FileNotFoundError(
        f"Native/start PDB not found for stem={pdb_stem!r}; tried: "
        + ", ".join(str(c) for c in uniq)
    )


def find_position_pdb(out_by_pos: Path, pos: str) -> Optional[Path]:
    pdir = out_by_pos / str(pos)
    if not pdir.is_dir():
        return None
    # Prefer extracted best PDB (silent-first workflow).
    best = sorted(pdir.glob("*_best.pdb"))
    if best:
        return best[0]
    pdbs = sorted(pdir.glob("*.pdb"))
    ranked = sorted(
        pdbs,
        key=lambda p: (0 if re.search(r"_\d{4}\.pdb$", p.name) else 1, p.name),
    )
    return ranked[0] if ranked else None


def ensure_position_pdb(
    result_dir: Path,
    repo: Path,
    pos: str,
    *,
    extract: bool = True,
    force_silent: bool = False,
) -> Tuple[Optional[Path], Optional[str]]:
    """Find or extract best decoy PDB (max PTM, then min ΔE).

    By default reuses an existing ``*_best.pdb``. Pass force_silent=True to
    re-run extract with ``--force``. Returns (pdb_path, warning_or_None).
    """
    out_by_pos = result_dir / "out_by_position"
    pdir = out_by_pos / str(pos)
    has_silent = pdir.is_dir() and any(pdir.glob("*.out"))
    existing = find_position_pdb(out_by_pos, str(pos))

    if existing is not None and not force_silent:
        return existing, None
    if not extract or not has_silent:
        return existing, None

    script = repo / "scripts" / "extract_improved_pdbs.py"
    if not script.is_file():
        msg = f"pos {pos}: extract script missing ({script})"
        print(f"[WARN] {msg}", file=sys.stderr)
        return existing, msg

    cmd = [
        sys.executable,
        str(script),
        "--repo",
        str(repo),
        "--position",
        str(pos),
        str(result_dir),
    ]
    if force_silent:
        cmd.insert(-1, "--force")
    _dbg("extract: " + " ".join(cmd))
    import subprocess

    try:
        proc = subprocess.run(
            cmd,
            cwd=str(repo),
            check=False,
            capture_output=True,
            text=True,
        )
        if DEBUG:
            if proc.stdout:
                print(proc.stdout, end="" if proc.stdout.endswith("\n") else "\n")
            if proc.stderr:
                print(proc.stderr, end="" if proc.stderr.endswith("\n") else "\n", file=sys.stderr)
        if proc.returncode != 0:
            msg = f"pos {pos}: extract_improved_pdbs exit {proc.returncode}"
            print(f"[WARN] {msg}", file=sys.stderr)
            if proc.stderr and not DEBUG:
                print(proc.stderr[-2000:], file=sys.stderr)
            after = find_position_pdb(out_by_pos, str(pos))
            return after or existing, msg
    except (OSError, subprocess.SubprocessError) as e:
        msg = f"pos {pos}: extract failed ({e})"
        print(f"[WARN] {msg}", file=sys.stderr)
        return existing, msg

    after = find_position_pdb(out_by_pos, str(pos))
    if after is None:
        msg = f"pos {pos}: extract finished but no PDB found"
        print(f"[WARN] {msg}", file=sys.stderr)
        return existing, msg
    return after, None


def _parse_score_float(raw: str) -> float:
    try:
        return float(raw)
    except (TypeError, ValueError):
        return float("nan")


def read_scorefile_enrichment(scorefile: Path) -> Dict[int, Dict[str, Any]]:
    """
    Per-position means / majority sequences from the merged Rosetta scorefile.

    Prefer already-delta design columns for d_total_score (same logic as
    DataProcessor._resolve_glycan_energy_columns).
    """
    by_pos: Dict[int, Dict[str, List[Any]]] = defaultdict(
        lambda: {
            "d_vals": [],
            "native_seqs": [],
            "final_seqs": [],
        }
    )
    with scorefile.open() as fh:
        header: Optional[List[str]] = None
        for line in fh:
            if not line.startswith("SCORE:"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            cols = parts[1:]
            if header is None:
                header = cols
                continue
            if len(cols) < len(header):
                continue
            row = dict(zip(header, cols))
            desc = row.get("description", "")
            m = re.search(r"_(\d+)(?:_\d+)?$", desc)
            if not m:
                # description like stem_pos_0001
                m = re.search(r"_(\d+)_\d{4}$", desc)
            if not m:
                continue
            pos = int(m.group(1))

            # Same preference as DataProcessor: total_score_filter is already design ΔE.
            dval = float("nan")
            for col in (
                "total_score_filter",
                "r_total_energy_design_total_energy",
                "dtotal_score",
                "nag_total_energy_design_total_energy",
            ):
                if col in row:
                    dval = _parse_score_float(row[col])
                    break
            if dval != dval:  # NaN
                nag = row.get("nag_total_energy") or row.get("E_nag_absolute_total_score")
                wt = row.get("native_total_energy") or row.get("E_wt_absolute_total_score")
                if nag is not None and wt is not None:
                    dval = _parse_score_float(nag) - _parse_score_float(wt)

            by_pos[pos]["d_vals"].append(dval)
            if row.get("native_sequence"):
                by_pos[pos]["native_seqs"].append(row["native_sequence"])
            if row.get("final_sequence"):
                by_pos[pos]["final_seqs"].append(row["final_sequence"])

    out: Dict[int, Dict[str, Any]] = {}
    for pos, bucket in by_pos.items():
        vals = [v for v in bucket["d_vals"] if v == v]
        native_mode = (
            Counter(bucket["native_seqs"]).most_common(1)[0][0]
            if bucket["native_seqs"]
            else ""
        )
        final_mode = (
            Counter(bucket["final_seqs"]).most_common(1)[0][0]
            if bucket["final_seqs"]
            else ""
        )
        out[pos] = {
            "d_total_score": (sum(vals) / len(vals)) if vals else float("nan"),
            "seq_before": native_mode,
            "seq_after": final_mode,
        }
    _dbg(f"scorefile enrichment for {len(out)} positions from {scorefile}")
    return out


def read_positions_csv(csv_path: Path) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    with csv_path.open(newline="") as fh:
        reader = csv.DictReader(fh)
        for raw in reader:
            try:
                pos = int(float(raw.get("glycan_pos") or raw.get("position") or ""))
            except (TypeError, ValueError):
                continue
            try:
                ptm = float(raw.get("PTMPredictionMetric") or "nan")
            except ValueError:
                ptm = float("nan")
            try:
                dscore = float(raw.get("d_total_score") or "nan")
            except ValueError:
                dscore = float("nan")
            rows.append(
                {
                    "position": pos,
                    "ptm": ptm,
                    "d_total_score": dscore,
                    "color": (raw.get("color") or "").strip(),
                    "marker": (raw.get("marker") or "").strip(),
                    "sequon_type": (raw.get("sequon_type") or "").strip(),
                    "seq_before": (raw.get("native_sequence") or raw.get("seq_before") or "").strip(),
                    "seq_after": (raw.get("final_sequence") or raw.get("seq_after") or "").strip(),
                }
            )
    return rows


def safe_link_or_copy(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() or dst.is_symlink():
        dst.unlink()
    try:
        rel = os.path.relpath(src.resolve(), start=dst.parent.resolve())
        dst.symlink_to(rel)
        _dbg(f"symlink {dst} -> {rel}")
    except OSError:
        shutil.copy2(src, dst)
        _dbg(f"copy {src} -> {dst}")


def pdb_has_glycan(pdb_path: Path) -> bool:
    try:
        text = pdb_path.read_text(errors="replace")
    except OSError:
        return False
    return bool(
        re.search(
            r"^(HETATM|ATOM).{11}(Glc|Man|NAG|BMA|MAN|NDG|BGC)",
            text,
            re.MULTILINE,
        )
    )


def _backbone_n_ca_c(
    pdb_path: Path, chain_id: str, resi: int
):
    """Return (3,3) array of N,CA,C coords or None."""
    import numpy as np

    wanted = {"N": None, "CA": None, "C": None}
    wanted_any = {"N": None, "CA": None, "C": None}
    for line in pdb_path.read_text(errors="replace").splitlines():
        if not (line.startswith("ATOM") or line.startswith("HETATM")) or len(line) < 54:
            continue
        try:
            r = int(line[22:26])
            atom = line[12:16].strip()
            if r != resi or atom not in wanted:
                continue
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        ch = line[21]
        if ch == chain_id and wanted[atom] is None:
            wanted[atom] = xyz
        if wanted_any[atom] is None:
            wanted_any[atom] = xyz
    coords = wanted if all(wanted.values()) else wanted_any
    if not all(coords.values()):
        return None
    return np.array([coords["N"], coords["CA"], coords["C"]], dtype=float)


def write_decoy_aligned_to_native(
    native_pdb: Path,
    decoy_pdb: Path,
    out_pdb: Path,
    chain_id: str,
    position: int,
) -> bool:
    """
    Rigidly superpose the **entire decoy** onto native using N/CA/C at ``position``.

    Glycan stays correct relative to decoy neighbors; only the whole pose is
    registered into the wild-type frame for optional comparison.
    """
    import numpy as np

    P = _backbone_n_ca_c(decoy_pdb, chain_id, position)
    Q = _backbone_n_ca_c(native_pdb, chain_id, position)
    if P is None or Q is None:
        _dbg(f"align-to-native skip pos {position}: missing N/CA/C")
        return False

    Pc, Qc = P.mean(axis=0), Q.mean(axis=0)
    P0, Q0 = P - Pc, Q - Qc
    U, _S, Vt = np.linalg.svd(P0.T @ Q0)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt = Vt.copy()
        Vt[-1, :] *= -1
        R = Vt.T @ U.T
    t = Qc - R @ Pc
    rmsd = float(np.sqrt(((P @ R.T + t - Q) ** 2).sum(axis=1).mean()))
    _dbg(f"align-to-native pos {position}: site backbone RMSD={rmsd:.3f} Å")

    out_lines = [
        "REMARK   GLASS full decoy rigidly aligned to native via site N/CA/C\n",
        f"REMARK   position {position} chain {chain_id} rmsd {rmsd:.3f}\n",
    ]
    n_atoms = 0
    for line in decoy_pdb.read_text(errors="replace").splitlines():
        if not (line.startswith("ATOM") or line.startswith("HETATM")) or len(line) < 54:
            if line.startswith(("CRYST", "SCALE", "ORIGX", "HEADER", "TITLE", "REMARK")):
                continue
            continue
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        xyz = R @ np.array([x, y, z]) + t
        new = (
            f"{line[:30]}{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
            f"{line[54:] if len(line) > 54 else ''}"
        )
        if not new.endswith("\n"):
            new += "\n"
        out_lines.append(new)
        n_atoms += 1
    if n_atoms == 0:
        return False
    out_lines.append("END\n")
    out_pdb.write_text("".join(out_lines))
    _dbg(f"wrote {out_pdb} ({n_atoms} atoms)")
    return True


def compute_cutoffs(
    rows: List[Dict[str, Any]],
    ptm_cutoff: float,
) -> Dict[str, float]:
    """Mirror plotting_utils: WT max d_total_score, else leave NaN for JS quantile."""
    wt = [
        r["d_total_score"]
        for r in rows
        if r.get("color") == "Wild-type glycosylation"
        and r["d_total_score"] == r["d_total_score"]
    ]
    if wt:
        y_cut = max(wt)
    else:
        vals = sorted(r["d_total_score"] for r in rows if r["d_total_score"] == r["d_total_score"])
        if vals:
            # 5th percentile-ish fallback matching run_analysis RMSD_filter=5 used as %
            idx = max(0, int(len(vals) * 0.05) - 1)
            y_cut = vals[idx]
        else:
            y_cut = float("nan")
    return {"ptm_cutoff": ptm_cutoff, "score_cutoff": y_cut}


def prepare_logo(repo: Path, assets_dir: Path, max_height: int = 44) -> Optional[str]:
    """
    Copy/resize Github_Glass_theme.png into interactive/assets/logo.png.
    Returns relative path for HTML, or None if logo missing.
    """
    src = repo / "Github_Glass_theme.png"
    if not src.is_file():
        _dbg(f"logo not found: {src}")
        return None
    assets_dir.mkdir(parents=True, exist_ok=True)
    dst = assets_dir / "logo.png"
    try:
        from PIL import Image

        im = Image.open(src)
        w, h = im.size
        if h > max_height:
            new_w = max(1, int(round(w * (max_height / float(h)))))
            im = im.resize((new_w, max_height), Image.Resampling.LANCZOS)
        im.save(dst, format="PNG", optimize=True)
        _dbg(f"wrote resized logo {dst} ({im.size[0]}x{im.size[1]})")
    except (ImportError, OSError) as e:
        _dbg(f"Pillow resize failed ({e}); copying logo as-is")
        safe_link_or_copy(src, dst)
    return "assets/logo.png"


def build_report(
    result_dir: Path,
    repo: Path,
    chain_id: str,
    use_copy: bool = False,
    ptm_cutoff: float = 0.5,
    construct: str = "",
    motif: str = "NxS/T",
    force_extract: bool = False,
) -> Path:
    result_dir = result_dir.resolve()
    analysis_dir = result_dir / "analysis_results"
    if not analysis_dir.is_dir():
        raise FileNotFoundError(f"Missing analysis_results/: {analysis_dir}")

    csv_path = find_analysis_csv(analysis_dir)
    _dbg(f"CSV={csv_path}")
    pdb_stem = infer_pdb_stem(result_dir, csv_path)
    cfg = load_run_cfg(repo, result_dir)
    native = find_native_pdb(repo, result_dir, pdb_stem, cfg=cfg)
    _dbg(f"native={native} stem={pdb_stem}")

    include_enhanced = ini_truthy(cfg.get("enhanced_mode", "false"))
    wt_sequon_positions = list(
        find_native_sequons(
            native, chain_id, include_enhanced=include_enhanced
        )["positions"]
    )
    _dbg(
        f"WT sequons on start PDB (n={len(wt_sequon_positions)}, "
        f"enhanced={include_enhanced}): {wt_sequon_positions}"
    )

    out_by_pos = result_dir / "out_by_position"
    rows = read_positions_csv(csv_path)
    if not rows:
        raise RuntimeError(f"No position rows in {csv_path}")

    scorefile = find_scorefile(result_dir, pdb_stem)
    enrichment: Dict[int, Dict[str, Any]] = {}
    if scorefile is not None:
        enrichment = read_scorefile_enrichment(scorefile)
        for row in rows:
            extra = enrichment.get(row["position"])
            if not extra:
                continue
            # Prefer scorefile design-ΔE (correct) over CSV if CSV looks absolute-ish
            d_sc = extra["d_total_score"]
            d_csv = row["d_total_score"]
            if d_sc == d_sc:
                if (not (d_csv == d_csv)) or abs(d_csv) > 50 or abs(d_csv - d_sc) > 1.0:
                    _dbg(
                        f"pos {row['position']}: overriding d_total_score "
                        f"CSV={d_csv} -> scorefile={d_sc}"
                    )
                    row["d_total_score"] = d_sc
            if extra.get("seq_before"):
                row["seq_before"] = extra["seq_before"]
            if extra.get("seq_after"):
                row["seq_after"] = extra["seq_after"]

    interactive = analysis_dir / "interactive"
    models = interactive / "models"
    data_dir = interactive / "data"
    assets_dir = interactive / "assets"
    models.mkdir(parents=True, exist_ok=True)
    data_dir.mkdir(parents=True, exist_ok=True)

    logo_rel = prepare_logo(repo, assets_dir)
    written = sync_interactive_report_assets(interactive, debug=DEBUG)
    if written:
        _dbg(f"synced interactive assets: {', '.join(written)}")

    # Copy native into models/ (symlink targets under input_files/ 404 after resolve).
    native_dst = models / "native.pdb"
    if native_dst.exists() or native_dst.is_symlink():
        native_dst.unlink()
    shutil.copy2(native, native_dst)
    _dbg(f"copied native PDB -> {native_dst}")

    extract_flag = ini_truthy(cfg.get("extract_improved_pdbs", "true"), True)

    positions_out: List[Dict[str, Any]] = []
    extract_notes: List[str] = []
    for row in rows:
        pos = row["position"]
        decoy = None
        if out_by_pos.is_dir():
            decoy, note = ensure_position_pdb(
                result_dir,
                repo,
                str(pos),
                extract=extract_flag,
                force_silent=force_extract,
            )
            if note:
                extract_notes.append(note)
        model_rel = None
        aligned_rel = None
        has_glycan = False
        if decoy is not None:
            dst = models / f"pos_{pos}.pdb"
            if use_copy:
                if dst.exists() or dst.is_symlink():
                    dst.unlink()
                shutil.copy2(decoy, dst)
            else:
                safe_link_or_copy(decoy, dst)
            model_rel = f"models/pos_{pos}.pdb"
            has_glycan = pdb_has_glycan(decoy)
            if has_glycan:
                aln = models / f"aln_pos_{pos}.pdb"
                if write_decoy_aligned_to_native(
                    native_pdb=native,
                    decoy_pdb=decoy,
                    out_pdb=aln,
                    chain_id=chain_id,
                    position=int(pos),
                ):
                    aligned_rel = f"models/aln_pos_{pos}.pdb"
        positions_out.append(
            {
                **row,
                "pdb": model_rel,
                "pdb_aligned": aligned_rel,
                "has_glycan": has_glycan,
            }
        )

    if not construct:
        construct = pdb_stem

    if extract_notes:
        print(
            f"[WARN] interactive extract: {len(extract_notes)} position warning(s); "
            f"first: {extract_notes[0]}",
            file=sys.stderr,
        )

    cutoffs = compute_cutoffs(positions_out, ptm_cutoff=ptm_cutoff)
    payload = {
        "run": result_dir.name,
        "construct": construct,
        "motif": motif,
        "chain_id": chain_id,
        "native_pdb": "models/native.pdb",
        "native_source": str(native),
        "logo": logo_rel,
        "csv": str(csv_path.name),
        "ptm_cutoff": cutoffs["ptm_cutoff"],
        "score_cutoff": cutoffs["score_cutoff"],
        "color_map": COLOR_MAP,
        # All native sequon Asn starts on the start PDB (including sites not in this run).
        "wt_sequon_positions": wt_sequon_positions,
        "positions": positions_out,
        "extract_warnings": extract_notes,
    }
    json_path = data_dir / "positions.json"
    json_path.write_text(json.dumps(payload, indent=2) + "\n")
    _dbg(f"wrote {json_path} ({len(positions_out)} positions)")

    html_path = interactive / "index.html"
    html_path.write_text(render_html(payload))
    _dbg(f"wrote {html_path}")
    return interactive


def render_html(payload: Dict[str, Any]) -> str:
    """Fill the shared interactive HTML shell; JS/CSS synced beside index.html."""
    run = str(payload.get("run", "GLASS"))
    chain = str(payload.get("chain_id", "A"))
    construct = str(payload.get("construct", run))
    motif = str(payload.get("motif", "NxS/T"))
    boot = {
        "embedded": payload,
        "chain": chain,
        "construct": construct,
        "motif": motif,
        "markerMap": MARKER_MAP,
    }
    html = interactive_html_template()
    html = html.replace("__RUN__", html_lib.escape(run))
    html = html.replace("__CHAIN__", html_lib.escape(chain))
    html = html.replace("__MOTIF__", html_lib.escape(motif))
    html = html.replace("__DEBUG__", "true" if DEBUG else "false")
    # JSON boot payload (script context); ensure_ascii keeps it safe in HTML.
    html = html.replace("__GLASS_REPORT__", json.dumps(boot, ensure_ascii=True))
    return html


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--result-dir",
        required=True,
        type=Path,
        help="GLASS results/<pdb>_<glycan>_<stamp>/ directory",
    )
    ap.add_argument(
        "--repo",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="GLASS repo root (for input_files/)",
    )
    ap.add_argument(
        "--chain-id",
        default="",
        help="Chain ID for 3D coloring (default: read config.ini chain_id or A)",
    )
    ap.add_argument(
        "--copy-pdbs",
        action="store_true",
        help="Copy PDBs instead of symlinking into models/",
    )
    ap.add_argument("--ptm-cutoff", type=float, default=0.5)
    ap.add_argument("--construct", default="", help="Plot title construct (default: PDB stem)")
    ap.add_argument("--motif", default="", help="Motif subtitle (default: from config enhanced_mode)")
    args = ap.parse_args()

    chain = args.chain_id.strip()
    motif = args.motif.strip()
    cfg_path = args.repo / "config" / "config.ini"
    cfg = parse_ini(cfg_path) if cfg_path.is_file() else {}
    if not chain:
        chain = (cfg.get("chain_id") or "A").strip() or "A"
    if not motif:
        motif = "FxNxT" if ini_truthy(cfg.get("enhanced_mode", "false")) else "NxS/T"

    out = build_report(
        result_dir=args.result_dir,
        repo=args.repo.resolve(),
        chain_id=chain,
        use_copy=args.copy_pdbs,
        ptm_cutoff=args.ptm_cutoff,
        construct=args.construct.strip(),
        motif=motif,
    )
    print(f"Interactive report: {out / 'index.html'}")
    print(f"Serve with:  cd {out} && python -m http.server 8765")
    print("Then open http://127.0.0.1:8765/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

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

# Match analysis/plotting_utils.PlottingUtils standard colors
COLOR_MAP = {
    "Potential glycan sites": "#000000",
    "Introduced glycan motifs": "#34495E",
    "Introduced NxS": "#34495E",
    "Introduced NxT": "#34495E",
    "Wild-type glycosylation": "#DC143C",
    "Wild-type positions": "#DC143C",
    "Too close to wt glycan": "#95A5A6",
    "New positions": "#34495E",
}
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


def find_native_pdb(repo: Path, result_dir: Path, pdb_stem: str) -> Path:
    candidates = [
        repo / "input_files" / f"{pdb_stem}.pdb",
        result_dir / "initial_relax" / f"{pdb_stem}.pdb",
    ]
    if pdb_stem.startswith("r_"):
        candidates.append(repo / "input_files" / f"{pdb_stem[2:]}.pdb")
    else:
        candidates.append(repo / "input_files" / f"r_{pdb_stem}.pdb")
    for p in candidates:
        if p.is_file():
            return p
    raise FileNotFoundError(
        f"Native PDB not found for stem={pdb_stem!r}; tried: "
        + ", ".join(str(c) for c in candidates)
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


def _ini_bool(raw: str, default: bool = False) -> bool:
    v = (raw or "").strip().lower()
    if not v:
        return default
    return v in ("1", "true", "yes", "on")


def ensure_position_pdb(
    result_dir: Path,
    repo: Path,
    pos: str,
    *,
    extract: bool = True,
) -> Optional[Path]:
    """Find a decoy PDB; optionally extract best from silent via extract_improved_pdbs.py."""
    out_by_pos = result_dir / "out_by_position"
    existing = find_position_pdb(out_by_pos, str(pos))
    if existing is not None:
        return existing
    if not extract:
        return None
    pdir = out_by_pos / str(pos)
    if not pdir.is_dir():
        return None
    if not any(pdir.glob("*.out")):
        return None
    script = repo / "scripts" / "extract_improved_pdbs.py"
    if not script.is_file():
        _dbg(f"extract script missing: {script}")
        return None
    cmd = [
        sys.executable,
        str(script),
        "--repo",
        str(repo),
        "--position",
        str(pos),
        str(result_dir),
    ]
    _dbg("extract: " + " ".join(cmd))
    try:
        import subprocess

        subprocess.run(cmd, cwd=str(repo), check=False)
    except Exception as e:
        _dbg(f"extract failed for {pos}: {e}")
        return None
    return find_position_pdb(out_by_pos, str(pos))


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
    except Exception as e:
        # Fallback: symlink/copy full image if Pillow unavailable.
        _dbg(f"Pillow resize failed ({e}); copying logo as-is")
        if dst.exists() or dst.is_symlink():
            dst.unlink()
        try:
            rel = os.path.relpath(src.resolve(), start=dst.parent.resolve())
            dst.symlink_to(rel)
        except OSError:
            shutil.copy2(src, dst)
    return "assets/logo.png"


def build_report(
    result_dir: Path,
    repo: Path,
    chain_id: str,
    use_copy: bool = False,
    ptm_cutoff: float = 0.5,
    construct: str = "",
    motif: str = "NxS/T",
) -> Path:
    result_dir = result_dir.resolve()
    analysis_dir = result_dir / "analysis_results"
    if not analysis_dir.is_dir():
        raise FileNotFoundError(f"Missing analysis_results/: {analysis_dir}")

    csv_path = find_analysis_csv(analysis_dir)
    _dbg(f"CSV={csv_path}")
    pdb_stem = infer_pdb_stem(result_dir, csv_path)
    native = find_native_pdb(repo, result_dir, pdb_stem)
    _dbg(f"native={native} stem={pdb_stem}")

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

    native_dst = models / "native.pdb"
    if use_copy:
        if native_dst.exists() or native_dst.is_symlink():
            native_dst.unlink()
        shutil.copy2(native, native_dst)
    else:
        safe_link_or_copy(native, native_dst)

    # Silent-first: extract best PDBs when config asks (default true).
    cfg_snap = result_dir / ".glass" / "run_config.ini"
    cfg_live = repo / "config" / "config.ini"
    cfg_txt = ""
    for cand in (cfg_snap, cfg_live):
        if cand.is_file():
            cfg_txt = cand.read_text(errors="replace")
            break
    extract_flag = True
    for line in cfg_txt.splitlines():
        if line.strip().startswith("extract_improved_pdbs"):
            extract_flag = _ini_bool(line.split("=", 1)[-1].split("#")[0], True)
            break

    positions_out: List[Dict[str, Any]] = []
    for row in rows:
        pos = row["position"]
        decoy = (
            ensure_position_pdb(result_dir, repo, str(pos), extract=extract_flag)
            if out_by_pos.is_dir()
            else None
        )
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

    cutoffs = compute_cutoffs(positions_out, ptm_cutoff=ptm_cutoff)
    payload = {
        "run": result_dir.name,
        "construct": construct,
        "motif": motif,
        "chain_id": chain_id,
        "native_pdb": "models/native.pdb",
        "logo": logo_rel,
        "csv": str(csv_path.name),
        "ptm_cutoff": cutoffs["ptm_cutoff"],
        "score_cutoff": cutoffs["score_cutoff"],
        "color_map": COLOR_MAP,
        "positions": positions_out,
    }
    json_path = data_dir / "positions.json"
    json_path.write_text(json.dumps(payload, indent=2) + "\n")
    _dbg(f"wrote {json_path} ({len(positions_out)} positions)")

    html_path = interactive / "index.html"
    html_path.write_text(render_html(payload))
    _dbg(f"wrote {html_path}")
    return interactive


def render_html(payload: Dict[str, Any]) -> str:
    """Single-file UI; loads positions.json + PDB models via fetch (needs http.server)."""
    embedded = json.dumps(payload)
    run = payload.get("run", "GLASS")
    chain = payload.get("chain_id", "A")
    construct = payload.get("construct", run)
    motif = payload.get("motif", "NxS/T")
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>GLASS interactive — {run}</title>
<script src="https://cdn.plot.ly/plotly-2.35.2.min.js"></script>
<script src="https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.4.2/3Dmol-min.js"></script>
<style>
  :root {{
    --bg: #f4f6f8;
    --panel: #ffffff;
    --text: #1a1a1a;
    --muted: #5a6570;
    --accent: #34495E;
    --border: #d0d7de;
    --good: #2e7d4f;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0; font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    background: var(--bg); color: var(--text);
  }}
  header {{
    padding: 0.55rem 1rem; border-bottom: 1px solid var(--border);
    display: flex; flex-wrap: wrap; gap: 0.65rem 1rem; align-items: center;
    background: #fff;
  }}
  header .brand {{
    display: inline-flex; align-items: center; gap: 0.65rem; min-width: 0;
  }}
  header .brand img {{
    height: 40px; width: auto; display: block; object-fit: contain;
  }}
  header h1 {{ font-size: 1.05rem; margin: 0; font-weight: 600; }}
  header .meta {{ color: var(--muted); font-size: 0.85rem; }}
  main {{
    display: grid;
    grid-template-columns: minmax(340px, 1.15fr) minmax(300px, 0.85fr);
    grid-template-rows: minmax(320px, 48vh) minmax(240px, 1fr);
    gap: 0.75rem; padding: 0.75rem; height: calc(100vh - 52px);
  }}
  .panel {{
    background: var(--panel); border: 1px solid var(--border); border-radius: 6px;
    overflow: hidden; display: flex; flex-direction: column; min-height: 0;
    box-shadow: 0 1px 2px rgba(0,0,0,0.04);
  }}
  .panel h2 {{
    margin: 0; padding: 0.45rem 0.75rem; font-size: 0.75rem; font-weight: 600;
    text-transform: uppercase; letter-spacing: 0.05em; color: var(--muted);
    border-bottom: 1px solid var(--border); background: #fafbfc;
  }}
  #plot {{ flex: 1; min-height: 0; background: #fff; }}
  #viewer {{ flex: 1; min-height: 200px; position: relative; background: #0f1419; }}
  #viewerCanvas {{ width: 100%; height: 100%; }}
  .table-wrap {{ overflow: auto; flex: 1; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.8rem; }}
  th, td {{ padding: 0.32rem 0.5rem; text-align: left; border-bottom: 1px solid var(--border); }}
  th {{ position: sticky; top: 0; background: #f0f3f6; cursor: pointer; user-select: none; }}
  tr {{ cursor: pointer; }}
  tr:hover {{ background: rgba(52,73,94,0.08); }}
  tr.selected {{ background: rgba(220,20,60,0.12); }}
  .seq {{ font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; letter-spacing: 0.04em; }}
  .seq .mut {{ color: #DC143C; font-weight: 700; }}
  .controls {{
    padding: 0.45rem 0.75rem; border-top: 1px solid var(--border);
    font-size: 0.78rem; color: var(--muted); display: flex; flex-wrap: wrap; gap: 0.65rem;
    align-items: center; background: #fafbfc;
  }}
  .controls label {{ display: inline-flex; gap: 0.3rem; align-items: center; cursor: pointer; }}
  .glycan-list {{
    max-height: 6.5rem; overflow: auto; display: flex; flex-wrap: wrap; gap: 0.3rem 0.7rem;
    width: 100%;
  }}
  .badge {{
    display: inline-block; padding: 0.1rem 0.4rem; border-radius: 4px;
    background: #e8eef3; font-size: 0.72rem;
  }}
  .badge.ok {{ background: #d8f0e2; color: #1e5c3a; }}
  .badge.miss {{ background: #f5dede; color: #7a3030; }}
  .score-filters {{
    display: flex; flex-wrap: wrap; gap: 0.45rem 0.85rem; align-items: center;
    width: 100%; padding-top: 0.35rem;
  }}
  .score-filters .group {{
    display: inline-flex; flex-wrap: wrap; gap: 0.35rem 0.55rem; align-items: center;
    padding: 0.25rem 0.45rem; border: 1px solid var(--border); border-radius: 6px;
    background: #fff;
  }}
  .score-filters input[type="number"] {{
    width: 4.6rem; padding: 0.2rem 0.3rem; border: 1px solid var(--border);
    border-radius: 4px; background: #fff; color: var(--text); font-size: 0.75rem;
  }}
  .score-filters button {{
    background: #fff; color: var(--accent); border: 1px solid var(--border);
    border-radius: 4px; padding: 0.2rem 0.5rem; cursor: pointer; font-size: 0.72rem;
  }}
  .score-filters button.active {{ background: var(--accent); color: #fff; border-color: var(--accent); }}
  .score-filters button:hover {{ border-color: var(--accent); }}
  #filterCount {{ margin-left: auto; font-size: 0.75rem; color: var(--muted); }}
  @media (max-width: 960px) {{
    main {{ grid-template-columns: 1fr; grid-template-rows: auto; height: auto; }}
    #viewer {{ height: 360px; }}
  }}
</style>
</head>
<body>
<header>
  <div class="brand">
    <img id="logoImg" src="assets/logo.png" alt="GLASS" hidden/>
    <h1>GLASS interactive analysis</h1>
  </div>
  <a class="meta" href="../../../interactive_hub/" style="text-decoration:none; color:var(--accent);">← All results</a>
  <span class="meta">{run} · chain {chain} · {motif}</span>
  <span class="meta" id="status">Loading…</span>
</header>
<main>
  <section class="panel">
    <h2>Scatter · PTM vs dtotal_score</h2>
    <div id="plot"></div>
  </section>
  <section class="panel">
    <h2>Structure</h2>
    <div id="viewer"><div id="viewerCanvas"></div></div>
    <div class="controls">
      <label><input type="checkbox" id="chkCartoon" checked/> Cartoon</label>
      <label><input type="checkbox" id="chkAtoms"/> Atoms (sticks)</label>
      <label><input type="checkbox" id="chkSurface"/> Surface</label>
      <label><input type="checkbox" id="chkSurfacePtm" checked/> Color surface by PTM</label>
      <label><input type="checkbox" id="chkPtmColor" checked/> Color sites by PTM</label>
      <label><input type="checkbox" id="chkShowSelectedGlycan" checked/> Glycan for selection</label>
      <label title="Default off: only glycan + Asn sticks (decoy coordinates). On: also show that decoy’s protein cartoon."><input type="checkbox" id="chkDecoyBackbone"/> Show decoy backbone</label>
      <label title="Rigidly fit the whole decoy onto native via the site backbone (N/CA/C). Glycan stays correct vs decoy neighbors."><input type="checkbox" id="chkAlignDecoy"/> Align decoy to native</label>
      <label title="When decoy backbone is shown, hide native instead of ghosting it"><input type="checkbox" id="chkHideNativeWithDecoy"/> Hide native with decoy</label>
      <button type="button" id="btnResetView" style="margin-left:auto; background:#34495E; color:#fff; border:none; border-radius:4px; padding:0.25rem 0.6rem; cursor:pointer; font-size:0.75rem;">Reset view</button>
      <span id="selInfo" class="badge">none selected</span>
    </div>
  </section>
  <section class="panel" style="grid-column: 1 / -1;">
    <h2>Positions</h2>
    <div class="controls" style="border-top:none; border-bottom:1px solid var(--border);">
      <input id="filterText" type="search" placeholder="Filter positions / sequence…" style="flex:1; min-width:12rem; background:#fff; color:var(--text); border:1px solid var(--border); border-radius:4px; padding:0.35rem 0.5rem;"/>
      <span>Glycan overlays:</span>
      <div class="glycan-list" id="glycanToggles"></div>
      <div class="score-filters">
        <div class="group" title="Combine freely; empty min/max = no bound">
          <strong style="font-size:0.72rem; color:var(--text);">Filters</strong>
          <label><input type="checkbox" id="fltPtmPass"/> PTM ≥ cutoff</label>
          <label><input type="checkbox" id="fltReuPass"/> ΔE ≤ cutoff</label>
          <label><input type="checkbox" id="fltBothPass"/> Pass region (both)</label>
          <span>PTM</span>
          <input id="fltPtmMin" type="number" step="0.01" placeholder="min"/>
          <span>–</span>
          <input id="fltPtmMax" type="number" step="0.01" placeholder="max"/>
          <span>ΔE</span>
          <input id="fltReuMin" type="number" step="0.1" placeholder="min"/>
          <span>–</span>
          <input id="fltReuMax" type="number" step="0.1" placeholder="max"/>
          <button type="button" id="btnClearFilters">Clear filters</button>
        </div>
        <div class="group">
          <strong style="font-size:0.72rem; color:var(--text);">Sort</strong>
          <button type="button" id="btnSortPtm" data-preset="ptm">Best PTM</button>
          <button type="button" id="btnSortReu" data-preset="reu">Best ΔE</button>
          <button type="button" id="btnSortBoth" data-preset="both">Best PTM + ΔE</button>
          <button type="button" id="btnSortPos" data-preset="pos">By position</button>
        </div>
        <span id="filterCount"></span>
      </div>
    </div>
    <div class="table-wrap">
      <table id="posTable">
        <thead>
          <tr>
            <th data-key="position">Pos</th>
            <th data-key="seq_before">Before</th>
            <th data-key="seq_after">After</th>
            <th data-key="ptm">PTM</th>
            <th data-key="d_total_score">ΔE</th>
            <th data-key="sequon_type">Sequon</th>
            <th data-key="color">Class</th>
            <th data-key="has_glycan">Glycan PDB</th>
          </tr>
        </thead>
        <tbody></tbody>
      </table>
    </div>
  </section>
</main>
<script>
const EMBEDDED = {embedded};
const CHAIN = {json.dumps(chain)};
const CONSTRUCT = {json.dumps(construct)};
const MOTIF = {json.dumps(motif)};
const MARKER_MAP = {json.dumps(MARKER_MAP)};
let DATA = EMBEDDED;
let selectedPos = null;
let sortKey = "position";
let sortAsc = true;
let sortPreset = "pos";  // ptm | reu | both | pos
let viewer = null;
let nativeModel = null;
let surfaceObj = null;
let surfaceGen = 0;  // invalidate in-flight addSurface promises
const overlayModels = {{}};
const DEFAULT_VIEW = {{
  cartoon: true,
  atoms: false,
  surface: false,
  surfacePtm: true,
  ptmColor: true,
  showSelectedGlycan: true,
  decoyBackbone: false,   // default: floating glycan + Asn only
  alignDecoy: false,      // optional: whole decoy rigidly on native
  hideNativeWithDecoy: false,
}};

function cutoffs() {{
  return {{
    ptm: Number.isFinite(DATA.ptm_cutoff) ? DATA.ptm_cutoff : 0.5,
    reu: Number.isFinite(DATA.score_cutoff) ? DATA.score_cutoff : Infinity,
  }};
}}

function parseOptNumber(id) {{
  const raw = (document.getElementById(id).value || "").trim();
  if (raw === "") return null;
  const v = Number(raw);
  return Number.isFinite(v) ? v : null;
}}

function setSortPreset(preset) {{
  sortPreset = preset;
  if (preset === "ptm") {{ sortKey = "ptm"; sortAsc = false; }}          // higher PTM better
  else if (preset === "reu") {{ sortKey = "d_total_score"; sortAsc = true; }} // lower ΔE better
  else if (preset === "both") {{ sortKey = "ptm"; sortAsc = false; }}     // then ΔE asc as tie-break
  else {{ sortKey = "position"; sortAsc = true; }}
  document.querySelectorAll(".score-filters [data-preset]").forEach(btn => {{
    btn.classList.toggle("active", btn.getAttribute("data-preset") === preset);
  }});
}}

function ptmColor(v) {{
  const t = Math.max(0, Math.min(1, Number.isFinite(v) ? v : 0));
  // blue (low) → yellow → red (high), continuous
  const r = Math.round(255 * Math.min(1, Math.max(0, 2 * t)));
  const g = Math.round(255 * Math.min(1, Math.max(0, t < 0.5 ? 2 * t : 2 - 2 * t)));
  const b = Math.round(255 * Math.min(1, Math.max(0, 2 * (1 - t))));
  return `rgb(${{r}},${{g}},${{b}})`;
}}

function formatSeqDiff(before, after) {{
  const a = before || "";
  const b = after || "";
  if (!a && !b) return "—";
  const n = Math.max(a.length, b.length);
  let html = "";
  for (let i = 0; i < n; i++) {{
    const ca = a[i] || "";
    const cb = b[i] || "";
    if (ca && cb && ca !== cb) html += `<span class="mut">${{cb}}</span>`;
    else html += (cb || ca);
  }}
  return html || "—";
}}

async function loadJSON() {{
  try {{
    const r = await fetch("data/positions.json");
    if (r.ok) DATA = await r.json();
  }} catch (e) {{
    console.warn("Using embedded positions.json", e);
  }}
  document.getElementById("status").textContent =
    `${{DATA.positions.length}} positions · serve via http.server for 3D PDB fetch`;
}}

function passesScoreFilters(p) {{
  const c = cutoffs();
  const ptmOk = Number.isFinite(p.ptm);
  const reuOk = Number.isFinite(p.d_total_score);
  const wantPtm = document.getElementById("fltPtmPass").checked;
  const wantReu = document.getElementById("fltReuPass").checked;
  const wantBoth = document.getElementById("fltBothPass").checked;
  if (wantBoth || (wantPtm && wantReu)) {{
    if (!(ptmOk && reuOk && p.ptm >= c.ptm && p.d_total_score <= c.reu)) return false;
  }} else {{
    if (wantPtm && !(ptmOk && p.ptm >= c.ptm)) return false;
    if (wantReu && !(reuOk && p.d_total_score <= c.reu)) return false;
  }}
  const ptmMin = parseOptNumber("fltPtmMin");
  const ptmMax = parseOptNumber("fltPtmMax");
  const reuMin = parseOptNumber("fltReuMin");
  const reuMax = parseOptNumber("fltReuMax");
  if (ptmMin != null && !(ptmOk && p.ptm >= ptmMin)) return false;
  if (ptmMax != null && !(ptmOk && p.ptm <= ptmMax)) return false;
  if (reuMin != null && !(reuOk && p.d_total_score >= reuMin)) return false;
  if (reuMax != null && !(reuOk && p.d_total_score <= reuMax)) return false;
  return true;
}}

function cmpNum(a, b, asc) {{
  const aOk = Number.isFinite(a), bOk = Number.isFinite(b);
  if (!aOk && !bOk) return 0;
  if (!aOk) return 1;
  if (!bOk) return -1;
  if (a === b) return 0;
  return (a < b ? -1 : 1) * (asc ? 1 : -1);
}}

function filteredPositions() {{
  const q = (document.getElementById("filterText").value || "").trim().toLowerCase();
  let rows = DATA.positions.slice();
  if (q) {{
    rows = rows.filter(p =>
      String(p.position).includes(q) ||
      (p.color || "").toLowerCase().includes(q) ||
      (p.sequon_type || "").toLowerCase().includes(q) ||
      (p.seq_before || "").toLowerCase().includes(q) ||
      (p.seq_after || "").toLowerCase().includes(q)
    );
  }}
  rows = rows.filter(passesScoreFilters);
  rows.sort((a, b) => {{
    if (sortPreset === "both") {{
      // Best candidates: high PTM first, then low ΔE; keep position as final tie-break.
      let c = cmpNum(a.ptm, b.ptm, false);
      if (c) return c;
      c = cmpNum(a.d_total_score, b.d_total_score, true);
      if (c) return c;
      return cmpNum(a.position, b.position, true);
    }}
    if (sortKey === "ptm" || sortKey === "d_total_score" || sortKey === "position") {{
      const c = cmpNum(a[sortKey], b[sortKey], sortAsc);
      if (c) return c;
      return cmpNum(a.position, b.position, true);
    }}
    const av = a[sortKey], bv = b[sortKey];
    if (av === bv) return 0;
    if (av == null || av === "") return 1;
    if (bv == null || bv === "") return -1;
    return (av < bv ? -1 : 1) * (sortAsc ? 1 : -1);
  }});
  return rows;
}}

function renderTable() {{
  const tb = document.querySelector("#posTable tbody");
  tb.innerHTML = "";
  const rows = filteredPositions();
  const countEl = document.getElementById("filterCount");
  if (countEl) {{
    const c = cutoffs();
    countEl.textContent =
      `showing ${{rows.length}} / ${{DATA.positions.length}}` +
      ` · cutoffs PTM≥${{c.ptm}} , ΔE≤${{Number.isFinite(c.reu) ? c.reu.toFixed(2) : "—"}}`;
  }}
  for (const p of rows) {{
    const tr = document.createElement("tr");
    if (selectedPos === p.position) tr.classList.add("selected");
    tr.innerHTML = `
      <td>${{p.position}}</td>
      <td class="seq">${{p.seq_before || "—"}}</td>
      <td class="seq">${{formatSeqDiff(p.seq_before, p.seq_after)}}</td>
      <td>${{Number.isFinite(p.ptm) ? p.ptm.toFixed(3) : "—"}}</td>
      <td>${{Number.isFinite(p.d_total_score) ? p.d_total_score.toFixed(2) : "—"}}</td>
      <td>${{p.sequon_type || "—"}}</td>
      <td>${{p.color || "—"}}</td>
      <td><span class="badge ${{p.has_glycan ? "ok" : "miss"}}">${{p.pdb ? (p.has_glycan ? "yes" : "protein only") : "missing"}}</span></td>`;
    tr.addEventListener("click", () => selectPosition(p.position));
    tb.appendChild(tr);
  }}
}}

function renderGlycanToggles() {{
  const box = document.getElementById("glycanToggles");
  box.innerHTML = "";
  for (const p of DATA.positions) {{
    if (!p.has_glycan || !p.pdb) continue;
    const lab = document.createElement("label");
    lab.innerHTML = `<input type="checkbox" data-pos="${{p.position}}"/> ${{p.position}}`;
    lab.querySelector("input").addEventListener("change", (ev) => {{
      toggleGlycanOverlay(p.position, ev.target.checked);
    }});
    box.appendChild(lab);
  }}
  if (!box.children.length) box.textContent = "(no decoy glycan PDBs found)";
}}

function renderPlot() {{
  const rows = DATA.positions;
  const colorMap = Object.assign({{}}, DATA.color_map || {{}});
  const traces = {{}};
  for (const p of rows) {{
    const cls = p.color || "Other";
    if (!traces[cls]) {{
      const m = MARKER_MAP[p.marker] || "circle";
      traces[cls] = {{
        x: [], y: [], text: [], customdata: [], name: cls,
        mode: "markers+text", type: "scatter",
        textposition: "top center",
        textfont: {{ size: 10, color: colorMap[cls] || "#34495E" }},
        marker: {{
          size: 9,
          color: colorMap[cls] || "#34495E",
          symbol: m,
          line: {{ width: 0 }},
        }},
      }};
    }}
    traces[cls].x.push(p.ptm);
    traces[cls].y.push(p.d_total_score);
    traces[cls].text.push(String(p.position));
    traces[cls].customdata.push(p.position);
  }}

  const xs = rows.map(r => r.ptm).filter(Number.isFinite);
  const ys = rows.map(r => r.d_total_score).filter(Number.isFinite);
  const xmin0 = Math.min(...xs), xmax0 = Math.max(...xs);
  const ymin0 = Math.min(...ys), ymax0 = Math.max(...ys);
  const xpad = Math.max((xmax0 - xmin0) * 0.05, 0.01);
  const ypad = Math.max((ymax0 - ymin0) * 0.05, 0.5);
  const xmin = xmin0 - xpad, xmax = xmax0 + xpad;
  const ymin = ymin0 - ypad, ymax = ymax0 + ypad;

  const ptmCut = Number.isFinite(DATA.ptm_cutoff) ? DATA.ptm_cutoff : 0.5;
  const scoreCut = Number.isFinite(DATA.score_cutoff) ? DATA.score_cutoff : ymax;

  const shapes = [
    {{
      type: "rect", xref: "x", yref: "y",
      x0: ptmCut, x1: xmax, y0: ymin, y1: scoreCut,
      fillcolor: "lightgray", opacity: 0.55, line: {{ width: 0 }}, layer: "below",
    }},
    {{
      type: "line", xref: "x", yref: "y",
      x0: xmin, x1: xmax, y0: scoreCut, y1: scoreCut,
      line: {{ color: "black", width: 1, dash: "dash" }},
    }},
    {{
      type: "line", xref: "x", yref: "y",
      x0: ptmCut, x1: ptmCut, y0: ymin, y1: ymax,
      line: {{ color: "black", width: 1, dash: "dash" }},
    }},
  ];

  const data = Object.values(traces);
  data.push({{
    x: [null], y: [null], mode: "lines", name: "Threshold cutoff",
    line: {{ color: "black", width: 1, dash: "dash" }},
    showlegend: true, hoverinfo: "skip",
  }});

  const layout = {{
    title: {{
      text: `${{MOTIF}} motif<br><b>Results of ${{CONSTRUCT}} glycan masking</b>`,
      font: {{ size: 14, color: "#000" }},
      x: 0.5,
    }},
    paper_bgcolor: "#ffffff",
    plot_bgcolor: "#ffffff",
    font: {{ color: "#000", size: 12, family: "Helvetica, Arial, sans-serif" }},
    margin: {{ t: 64, r: 20, b: 56, l: 64 }},
    xaxis: {{
      title: {{ text: "<b>PTMPredictionMetric</b>", font: {{ size: 14 }} }},
      range: [xmin, xmax],
      tickangle: -45,
      gridcolor: "#e6e6e6",
      zeroline: false,
      showline: true,
      linecolor: "#000",
      mirror: true,
    }},
    yaxis: {{
      title: {{ text: "<b>dtotal_score [REU]</b>", font: {{ size: 14 }} }},
      range: [ymin, ymax],
      gridcolor: "#e6e6e6",
      zeroline: false,
      showline: true,
      linecolor: "#000",
      mirror: true,
    }},
    shapes,
    legend: {{
      bgcolor: "rgba(255,255,255,0.9)",
      bordercolor: "#ccc",
      borderwidth: 1,
      font: {{ size: 11 }},
    }},
    hovermode: "closest",
  }};
  Plotly.newPlot("plot", data, layout, {{responsive: true, displayModeBar: true}});
  document.getElementById("plot").on("plotly_click", (ev) => {{
    if (!ev.points || !ev.points.length) return;
    const cd = ev.points[0].customdata;
    if (cd != null) selectPosition(cd);
  }});
}}

async function fetchPDB(path) {{
  const r = await fetch(path);
  if (!r.ok) throw new Error(`Failed to fetch ${{path}}: ${{r.status}}`);
  return await r.text();
}}

async function initViewer() {{
  const el = document.getElementById("viewerCanvas");
  viewer = $3Dmol.createViewer(el, {{ backgroundColor: "#0f1419" }});
  try {{
    const pdb = await fetchPDB(DATA.native_pdb || "models/native.pdb");
    nativeModel = viewer.addModel(pdb, "pdb");
    await applyNativeStyle();
    viewer.zoomTo();
    viewer.render();
  }} catch (e) {{
    document.getElementById("status").textContent =
      "3D: could not load native PDB — run: python -m http.server 8765 in this folder";
    console.error(e);
  }}
}}

function clearSurface() {{
  if (!viewer) return;
  // 3Dmol addSurface often returns a Promise; removeAllSurfaces reliably clears leftovers.
  try {{
    if (typeof viewer.removeAllSurfaces === "function") viewer.removeAllSurfaces();
    else if (surfaceObj != null) viewer.removeSurface(surfaceObj);
  }} catch (_) {{}}
  surfaceObj = null;
}}

async function applyNativeStyle() {{
  if (!viewer || !nativeModel) return;
  const showCartoon = document.getElementById("chkCartoon").checked;
  const showAtoms = document.getElementById("chkAtoms").checked;
  const showSurf = document.getElementById("chkSurface").checked;
  const surfPtm = document.getElementById("chkSurfacePtm").checked;
  const sitePtm = document.getElementById("chkPtmColor").checked;
  const decoyActive = Object.keys(overlayModels).length > 0;
  const showDecoyBB = document.getElementById("chkDecoyBackbone").checked;
  const hideNative = decoyActive && showDecoyBB && document.getElementById("chkHideNativeWithDecoy").checked;
  const ghostNative = decoyActive && showDecoyBB && !hideNative;
  const nativeOpacity = hideNative ? 0.0 : (ghostNative ? 0.18 : 0.95);
  const myGen = ++surfaceGen;  // invalidate any in-flight surface from a prior call

  clearSurface();

  viewer.setStyle({{ model: nativeModel }}, {{}});  // clear
  if (hideNative) {{
    viewer.setStyle({{ model: nativeModel }}, {{ cartoon: {{ hidden: true }}, stick: {{ hidden: true }} }});
  }} else if (showCartoon) {{
    viewer.setStyle({{ model: nativeModel }}, {{ cartoon: {{ color: "#8a97a8", opacity: nativeOpacity }} }});
  }}
  if (!hideNative && showAtoms) {{
    viewer.setStyle(
      {{ model: nativeModel, hetflag: false }},
      {{
        cartoon: showCartoon ? {{ color: "#8a97a8", opacity: Math.min(nativeOpacity, 0.85) }} : undefined,
        stick: {{ colorscheme: "whiteCarbon", radius: 0.15 }},
      }}
    );
  }}

  // Per-site PTM colors on cartoon/sticks (skip when native is hidden/heavily ghosted)
  if (!hideNative && sitePtm && !ghostNative) {{
    for (const p of DATA.positions) {{
      const col = ptmColor(p.ptm);
      const style = {{}};
      if (showCartoon) style.cartoon = {{ color: col, opacity: nativeOpacity }};
      if (showAtoms) style.stick = {{ color: col, radius: 0.18 }};
      if (Object.keys(style).length) {{
        viewer.setStyle({{ model: nativeModel, chain: CHAIN, resi: p.position }}, style);
      }}
    }}
  }}

  if (!hideNative && selectedPos != null) {{
    const selStyle = {{}};
    if (showCartoon) selStyle.cartoon = {{ color: "#ff6b4a", opacity: Math.max(nativeOpacity, 0.35) }};
    selStyle.stick = {{ color: "#ff6b4a", radius: 0.22 }};
    viewer.setStyle({{ model: nativeModel, chain: CHAIN, resi: selectedPos }}, selStyle);
  }}

  if (showSurf && !hideNative) {{
    const surfStyle = surfPtm
      ? {{
          opacity: ghostNative ? 0.25 : 0.75,
          colorfunc: (atom) => {{
            const hit = DATA.positions.find(
              p => String(atom.resi) === String(p.position) &&
                   (!atom.chain || atom.chain === CHAIN)
            );
            return hit ? ptmColor(hit.ptm) : "#9aa7b8";
          }},
        }}
      : {{ opacity: ghostNative ? 0.25 : 0.7, color: "#9aa7b8" }};
    try {{
      const ret = viewer.addSurface(
        $3Dmol.SurfaceType.VDW,
        surfStyle,
        {{ model: nativeModel, hetflag: false }}
      );
      const surf = (ret && typeof ret.then === "function") ? await ret : ret;
      // Drop result if user toggled off / re-styled while surface was computing.
      if (myGen !== surfaceGen) {{
        try {{
          if (typeof viewer.removeAllSurfaces === "function") viewer.removeAllSurfaces();
          else if (surf != null) viewer.removeSurface(surf);
        }} catch (_) {{}}
        return;
      }}
      if (!document.getElementById("chkSurface").checked) {{
        try {{
          if (typeof viewer.removeAllSurfaces === "function") viewer.removeAllSurfaces();
          else if (surf != null) viewer.removeSurface(surf);
        }} catch (_) {{}}
        surfaceObj = null;
      }} else {{
        surfaceObj = surf;
      }}
    }} catch (e) {{
      console.warn("addSurface failed", e);
    }}
  }}

  viewer.render();
}}

async function resetDefaultView() {{
  selectedPos = null;
  document.getElementById("chkCartoon").checked = DEFAULT_VIEW.cartoon;
  document.getElementById("chkAtoms").checked = DEFAULT_VIEW.atoms;
  document.getElementById("chkSurface").checked = DEFAULT_VIEW.surface;
  document.getElementById("chkSurfacePtm").checked = DEFAULT_VIEW.surfacePtm;
  document.getElementById("chkPtmColor").checked = DEFAULT_VIEW.ptmColor;
  document.getElementById("chkShowSelectedGlycan").checked = DEFAULT_VIEW.showSelectedGlycan;
  document.getElementById("chkDecoyBackbone").checked = DEFAULT_VIEW.decoyBackbone;
  document.getElementById("chkAlignDecoy").checked = DEFAULT_VIEW.alignDecoy;
  document.getElementById("chkHideNativeWithDecoy").checked = DEFAULT_VIEW.hideNativeWithDecoy;
  document.getElementById("selInfo").textContent = "none selected";
  await clearAllGlycanOverlays();
  document.querySelectorAll("#glycanToggles input[type=checkbox]").forEach(cb => {{ cb.checked = false; }});
  renderTable();
  await applyNativeStyle();
  if (viewer && nativeModel) {{
    viewer.zoomTo();
    viewer.render();
  }}
}}

async function selectPosition(pos) {{
  selectedPos = pos;
  const p = DATA.positions.find(x => x.position === pos);
  document.getElementById("selInfo").textContent = p
    ? `pos ${{pos}} · ${{p.seq_before || "?"}}→${{p.seq_after || "?"}} · PTM ${{p.ptm?.toFixed?.(3) ?? p.ptm}} · ΔE ${{p.d_total_score?.toFixed?.(2) ?? p.d_total_score}}`
    : `pos ${{pos}}`;
  renderTable();
  await applyNativeStyle();
  if (viewer && nativeModel && !Object.keys(overlayModels).length) {{
    try {{ viewer.zoomTo({{ model: nativeModel, chain: CHAIN, resi: pos }}, 500); }} catch (_) {{}}
    viewer.render();
  }}
  if (document.getElementById("chkShowSelectedGlycan").checked && p && p.has_glycan) {{
    const cb = document.querySelector(`#glycanToggles input[data-pos="${{pos}}"]`);
    if (cb && !cb.checked) {{
      cb.checked = true;
      await toggleGlycanOverlay(pos, true);
    }} else if (cb && cb.checked) {{
      await toggleGlycanOverlay(pos, true);
    }}
  }}
}}

function overlayPathFor(p) {{
  const align = document.getElementById("chkAlignDecoy").checked;
  if (align && p.pdb_aligned) return p.pdb_aligned;
  return p.pdb;
}}

function styleGlycanOverlay(m, pos) {{
  const showBB = document.getElementById("chkDecoyBackbone").checked;
  viewer.setStyle({{ model: m }}, {{ cartoon: {{ hidden: true }}, stick: {{ hidden: true }} }});
  if (showBB) {{
    viewer.setStyle(
      {{ model: m, hetflag: false }},
      {{ cartoon: {{ color: "#c4a574", opacity: 0.85 }} }}
    );
  }}
  // Default / always: glycan + Asn sticks (floating when backbone off)
  viewer.setStyle(
    {{ model: m, resn: ["Glc", "Man", "NAG", "BMA", "MAN", "NDG", "BGC", "A2G", "FUC"] }},
    {{ stick: {{ colorscheme: "orangeCarbon", radius: 0.25 }} }}
  );
  viewer.setStyle(
    {{ model: m, chain: CHAIN, resi: pos }},
    {{ stick: {{ colorscheme: "cyanCarbon", radius: 0.2 }} }}
  );
}}

async function clearAllGlycanOverlays() {{
  for (const key of Object.keys(overlayModels)) {{
    try {{ viewer.removeModel(overlayModels[key]); }} catch (_) {{}}
    delete overlayModels[key];
  }}
}}

async function reloadActiveGlycanOverlays() {{
  const active = Object.keys(overlayModels).map(Number);
  for (const pos of active) {{
    await toggleGlycanOverlay(pos, true);
  }}
  if (!active.length) {{
    await applyNativeStyle();
    if (viewer) viewer.render();
  }}
}}

async function toggleGlycanOverlay(pos, on) {{
  if (!viewer) return;
  const key = String(pos);
  const showBB = document.getElementById("chkDecoyBackbone").checked;

  if (!on) {{
    if (overlayModels[key]) {{
      viewer.removeModel(overlayModels[key]);
      delete overlayModels[key];
    }}
    await applyNativeStyle();
    viewer.render();
    return;
  }}
  const p = DATA.positions.find(x => x.position === pos);
  if (!p || !p.pdb) return;

  // Showing full decoy backbone: keep a single decoy to avoid overcrowding.
  if (showBB) {{
    document.querySelectorAll("#glycanToggles input[type=checkbox]").forEach(cb => {{
      cb.checked = String(cb.getAttribute("data-pos")) === String(pos);
    }});
    await clearAllGlycanOverlays();
  }} else if (overlayModels[key]) {{
    viewer.removeModel(overlayModels[key]);
    delete overlayModels[key];
  }}

  const path = overlayPathFor(p);
  try {{
    const pdb = await fetchPDB(path);
    const m = viewer.addModel(pdb, "pdb");
    overlayModels[key] = m;
    styleGlycanOverlay(m, pos);
    await applyNativeStyle();
    try {{
      viewer.zoomTo({{ model: m, chain: CHAIN, resi: pos }}, 400);
    }} catch (_) {{}}
    viewer.render();
  }} catch (e) {{
    console.error(e);
    if (path !== p.pdb) {{
      try {{
        const pdb = await fetchPDB(p.pdb);
        const m = viewer.addModel(pdb, "pdb");
        overlayModels[key] = m;
        styleGlycanOverlay(m, pos);
        await applyNativeStyle();
        viewer.render();
        return;
      }} catch (e2) {{ console.error(e2); }}
    }}
    document.getElementById("status").textContent = `Failed to load glycan PDB for ${{pos}}`;
  }}
}}

document.querySelectorAll("#posTable th").forEach(th => {{
  th.addEventListener("click", () => {{
    const k = th.getAttribute("data-key");
    sortPreset = "custom";
    document.querySelectorAll(".score-filters [data-preset]").forEach(btn => btn.classList.remove("active"));
    if (sortKey === k) sortAsc = !sortAsc;
    else {{
      sortKey = k;
      // Sensible default direction for score columns
      sortAsc = !(k === "ptm");  // PTM: high first; ΔE/pos: low first
      if (k === "d_total_score") sortAsc = true;
      if (k === "position") sortAsc = true;
    }}
    renderTable();
  }});
}});
document.getElementById("filterText").addEventListener("input", renderTable);
["fltPtmPass","fltReuPass","fltBothPass"].forEach(id => {{
  document.getElementById(id).addEventListener("change", (ev) => {{
    if (id === "fltBothPass" && ev.target.checked) {{
      document.getElementById("fltPtmPass").checked = true;
      document.getElementById("fltReuPass").checked = true;
    }}
    renderTable();
  }});
}});
["fltPtmMin","fltPtmMax","fltReuMin","fltReuMax"].forEach(id => {{
  document.getElementById(id).addEventListener("input", renderTable);
}});
document.getElementById("btnClearFilters").addEventListener("click", () => {{
  document.getElementById("fltPtmPass").checked = false;
  document.getElementById("fltReuPass").checked = false;
  document.getElementById("fltBothPass").checked = false;
  ["fltPtmMin","fltPtmMax","fltReuMin","fltReuMax"].forEach(id => {{
    document.getElementById(id).value = "";
  }});
  document.getElementById("filterText").value = "";
  renderTable();
}});
document.getElementById("btnSortPtm").addEventListener("click", () => {{ setSortPreset("ptm"); renderTable(); }});
document.getElementById("btnSortReu").addEventListener("click", () => {{ setSortPreset("reu"); renderTable(); }});
document.getElementById("btnSortBoth").addEventListener("click", () => {{
  // One-click: restrict to pass region and rank by best PTM then best ΔE
  document.getElementById("fltBothPass").checked = true;
  document.getElementById("fltPtmPass").checked = true;
  document.getElementById("fltReuPass").checked = true;
  setSortPreset("both");
  renderTable();
}});
document.getElementById("btnSortPos").addEventListener("click", () => {{ setSortPreset("pos"); renderTable(); }});
["chkCartoon","chkAtoms","chkSurface","chkSurfacePtm","chkPtmColor"].forEach(id => {{
  document.getElementById(id).addEventListener("change", () => {{ applyNativeStyle(); }});
}});
document.getElementById("chkShowSelectedGlycan").addEventListener("change", async (ev) => {{
  if (ev.target.checked && selectedPos != null) await selectPosition(selectedPos);
  if (!ev.target.checked) {{
    document.querySelectorAll("#glycanToggles input[type=checkbox]").forEach(cb => {{ cb.checked = false; }});
    await clearAllGlycanOverlays();
    await applyNativeStyle();
    if (viewer) viewer.render();
  }}
}});
document.getElementById("chkDecoyBackbone").addEventListener("change", async () => {{
  await reloadActiveGlycanOverlays();
}});
document.getElementById("chkAlignDecoy").addEventListener("change", async () => {{
  await reloadActiveGlycanOverlays();
}});
document.getElementById("chkHideNativeWithDecoy").addEventListener("change", async () => {{
  await applyNativeStyle();
  if (viewer) viewer.render();
}});
document.getElementById("btnResetView").addEventListener("click", () => {{ resetDefaultView(); }});

(async function main() {{
  await loadJSON();
  const logo = document.getElementById("logoImg");
  if (logo) {{
    const src = DATA.logo || "assets/logo.png";
    logo.src = src;
    logo.onload = () => {{ logo.hidden = false; }};
    logo.onerror = () => {{ logo.hidden = true; }};
  }}
  setSortPreset("pos");
  renderPlot();
  renderTable();
  renderGlycanToggles();
  await initViewer();
}})();
</script>
</body>
</html>
"""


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
    cfg = args.repo / "config" / "config.ini"
    if cfg.is_file():
        cfg_txt = cfg.read_text()
        if not chain:
            for line in cfg_txt.splitlines():
                if line.strip().startswith("chain_id"):
                    chain = line.split("=", 1)[-1].split("#")[0].strip() or "A"
                    break
        if not motif:
            enhanced = False
            for line in cfg_txt.splitlines():
                if line.strip().startswith("enhanced_mode"):
                    enhanced = line.split("=", 1)[-1].split("#")[0].strip().lower() == "true"
                    break
            motif = "FxNxT" if enhanced else "NxS/T"
    chain = chain or "A"
    motif = motif or "NxS/T"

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

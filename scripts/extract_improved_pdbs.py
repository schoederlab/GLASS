#!/usr/bin/env python3
"""
Extract best decoy PDBs from Rosetta binary silent files.

For each out_by_position/<id>/:
  - Prefer an existing *_best.pdb / decoy PDB (unless --force)
  - Else parse the position scorefile; pick highest PTM, then lowest design ΔE
  - Run extract_pdbs (docker/apptainer) from silent *.out files

Usage:
  python scripts/extract_improved_pdbs.py results/<pdb>_<glycan>_<stamp>
  python scripts/extract_improved_pdbs.py results/... --position 7
  python scripts/extract_improved_pdbs.py results/... --dry-run

DEBUG: GLASS_EXTRACT_DEBUG=1
"""
from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, NamedTuple, Optional

DEBUG = os.environ.get("GLASS_EXTRACT_DEBUG", "").strip().lower() in (
    "1",
    "true",
    "yes",
    "on",
)

_REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(_REPO / "analysis"))
from ini_utils import parse_ini  # noqa: E402

# Design-ΔE columns (already relative to native); same preference as interactive report.
_D_SCORE_COLS = (
    "total_score_filter",
    "r_total_energy_design_total_energy",
    "dtotal_score",
    "nag_total_energy_design_total_energy",
)


def _dbg(msg: str) -> None:
    if DEBUG:
        print(f"[DEBUG] extract: {msg}", file=sys.stderr)


def _apptainer_bin() -> str:
    """Resolve apptainer or singularity; prefer apptainer."""
    for name in ("apptainer", "singularity"):
        path = shutil.which(name)
        if path:
            return path
    raise FileNotFoundError(
        "neither apptainer nor singularity found in PATH"
    )


def list_silent_files(pos_dir: Path) -> List[Path]:
    files = sorted(pos_dir.glob("*.out"))
    # Prefer position/batch naming; skip unrelated .out if any
    return [p for p in files if p.is_file()]


def _is_scorefile_header(cols: List[str]) -> bool:
    """True for SCORE header rows (column names), not decoy data rows.

    Rosetta may write either ``SCORE: score …`` or ``SCORE: total_score score …``.
    Require a non-numeric first field; prefer an explicit ``description`` column.
    DEBUG: GLASS_EXTRACT_DEBUG=1
    """
    if not cols:
        return False
    # Classic / modern headers always name the decoy tag column.
    if "description" in cols:
        return True
    if cols[0] in {"score", "total_score"}:
        return True
    try:
        float(cols[0])
    except ValueError:
        return True
    return False


def parse_scorefile_rows(scorefile: Path) -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    if not scorefile.is_file():
        return rows
    header: Optional[List[str]] = None
    for line in scorefile.read_text(errors="replace").splitlines():
        if not line.startswith("SCORE:"):
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        # SCORE: col1 col2 ...  → drop SCORE:
        cols = parts[1:]
        if header is None and _is_scorefile_header(cols):
            header = cols
            continue
        if header is None:
            continue
        if len(cols) < len(header):
            continue
        row = {header[i]: cols[i] for i in range(len(header))}
        rows.append(row)
    return rows


def _parse_float(raw: Optional[str]) -> float:
    if raw is None:
        return float("nan")
    try:
        return float(raw)
    except (TypeError, ValueError):
        return float("nan")


def row_ptm(row: Dict[str, str]) -> float:
    """Mean of all PTMPredictionMetric* columns (analysis merges multi-chain the same way)."""
    vals: List[float] = []
    for k, v in row.items():
        if "PTMPredictionMetric" not in k:
            continue
        x = _parse_float(v)
        if x == x:
            vals.append(x)
    if not vals:
        return float("nan")
    return sum(vals) / len(vals)


def row_d_total_score(row: Dict[str, str]) -> float:
    """Design ΔE for ranking (prefer already-delta columns)."""
    for col in _D_SCORE_COLS:
        if col in row:
            x = _parse_float(row[col])
            if x == x:
                return x
    nag = row.get("nag_total_energy") or row.get("E_nag_absolute_total_score")
    wt = row.get("native_total_energy") or row.get("E_wt_absolute_total_score")
    if nag is not None and wt is not None:
        a, b = _parse_float(nag), _parse_float(wt)
        if a == a and b == b:
            return a - b
    # Last resort: absolute total_score (not ideal for glycan “best”, but better than skip).
    return _parse_float(row.get("total_score") or row.get("score"))


class BestTag(NamedTuple):
    tag: str
    ptm: float
    d_total_score: float


def best_tag_from_scorefile(scorefile: Path) -> Optional[BestTag]:
    """Best decoy: highest PTM, then lowest design ΔE."""
    best: Optional[BestTag] = None
    for row in parse_scorefile_rows(scorefile):
        tag = (row.get("description") or "").strip()
        if not tag or tag == "description":
            continue
        ptm = row_ptm(row)
        d_sc = row_d_total_score(row)
        # Need at least one finite ranking signal
        if ptm != ptm and d_sc != d_sc:
            continue
        cand = BestTag(tag=tag, ptm=ptm, d_total_score=d_sc)
        if best is None:
            best = cand
            continue
        # Higher PTM wins; NaN PTM sorts below any finite PTM.
        best_ptm = best.ptm if best.ptm == best.ptm else float("-inf")
        cand_ptm = cand.ptm if cand.ptm == cand.ptm else float("-inf")
        if cand_ptm > best_ptm:
            best = cand
            continue
        if cand_ptm < best_ptm:
            continue
        # Same PTM (or both NaN): lower ΔE wins; NaN ΔE sorts worse than finite.
        best_d = best.d_total_score if best.d_total_score == best.d_total_score else float("inf")
        cand_d = cand.d_total_score if cand.d_total_score == cand.d_total_score else float("inf")
        if cand_d < best_d:
            best = cand
    return best


def find_scorefile(pos_dir: Path) -> Optional[Path]:
    scs = sorted(pos_dir.glob("*_position*.sc"))
    scs = [p for p in scs if "_batch" not in p.name]
    if scs:
        return scs[0]
    any_sc = sorted(pos_dir.glob("*.sc"))
    return any_sc[0] if any_sc else None


def existing_best_pdb(pos_dir: Path) -> Optional[Path]:
    for pat in ("*_best.pdb", "*_best.pdb.gz"):
        hits = sorted(pos_dir.glob(pat))
        if hits:
            return hits[0]
    # Any decoy PDB (legacy mode)
    pdbs = sorted(
        p
        for p in pos_dir.glob("*.pdb")
        if p.is_file() and not p.name.lower().startswith("native")
    )
    if not pdbs:
        return None
    ranked = sorted(
        pdbs,
        key=lambda p: (0 if re.search(r"_\d{4}\.pdb$", p.name) else 1, p.name),
    )
    return ranked[0]


def run_extract_pdbs(
    *,
    repo: Path,
    silent_files: List[Path],
    tag: str,
    out_dir: Path,
    container_backend: str,
    container: str,
    dry_run: bool,
) -> Path:
    """Extract one tag; returns path to expected PDB (tag.pdb) in out_dir."""
    out_dir.mkdir(parents=True, exist_ok=True)
    # extract_pdbs writes <tag>.pdb into CWD; run with cwd=out_dir via -w and relative paths.
    silent_args: List[str] = []
    for s in silent_files:
        # Paths relative to repo (container mounts repo as /workspace)
        rel = os.path.relpath(s, start=repo)
        silent_args.extend(["-in:file:silent", rel])

    cmd_inner = [
        "extract_pdbs",
        *silent_args,
        "-in:file:silent_struct_type",
        "binary",
        "-in:file:tags",
        tag,
        "-out:path:all",
        os.path.relpath(out_dir, start=repo),
        "-include_sugars",
        "-ignore_unrecognized_res",
    ]
    if dry_run:
        print("[dry-run]", " ".join(cmd_inner))
        return out_dir / f"{tag}.pdb"

    if container_backend == "apptainer":
        # --cleanenv: Slurm PMI/MPI host env otherwise breaks Rosetta MPI_Init.
        cmd = [
            _apptainer_bin(),
            "run",
            "--cleanenv",
            "-B",
            f"{repo}:/workspace",
            "-W",
            "/workspace",
            container,
            *cmd_inner,
        ]
    else:
        cmd = [
            "docker",
            "run",
            "--rm",
            "-u",
            f"{os.getuid()}:{os.getgid()}",
            "-v",
            f"{repo}:/workspace",
            "-w",
            "/workspace",
            container,
            *cmd_inner,
        ]
    _dbg("exec: " + " ".join(cmd))
    subprocess.run(cmd, cwd=str(repo), check=True)
    produced = out_dir / f"{tag}.pdb"
    return produced


def extract_position(
    repo: Path,
    pos_dir: Path,
    *,
    container_backend: str,
    container: str,
    dry_run: bool,
    force: bool,
) -> Optional[Path]:
    existing = existing_best_pdb(pos_dir)
    best_name = None
    # Canonical output name
    sc = find_scorefile(pos_dir)
    stem = pos_dir.name
    if sc:
        # e.g. Hk6a_position7.sc → Hk6a_position7_best.pdb
        best_name = pos_dir / f"{sc.stem}_best.pdb"
    else:
        best_name = pos_dir / f"position{stem}_best.pdb"

    if existing and not force:
        if existing.resolve() != best_name.resolve() and existing.suffix == ".pdb":
            # Keep existing decoy; optionally symlink/copy to _best for consistency
            if not best_name.is_file() and not dry_run:
                try:
                    if not best_name.exists():
                        best_name.symlink_to(existing.name)
                except OSError:
                    pass
        _dbg(f"{pos_dir.name}: using existing PDB {existing.name}")
        return existing if existing.is_file() else best_name

    if sc is None:
        print(f"[WARN] {pos_dir.name}: no scorefile; skip", file=sys.stderr)
        return None
    picked = best_tag_from_scorefile(sc)
    if picked is None:
        print(f"[WARN] {pos_dir.name}: no scored decoys in {sc.name}; skip", file=sys.stderr)
        return None
    tag = picked.tag
    silents = list_silent_files(pos_dir)
    if not silents:
        print(f"[WARN] {pos_dir.name}: no silent *.out for tag {tag}; skip", file=sys.stderr)
        return None

    ptm_s = f"{picked.ptm:.3f}" if picked.ptm == picked.ptm else "—"
    d_s = f"{picked.d_total_score:.3f}" if picked.d_total_score == picked.d_total_score else "—"
    print(
        f"{pos_dir.name}: extract tag={tag} PTM={ptm_s} ΔE={d_s} "
        f"from {len(silents)} silent file(s)"
    )
    produced = run_extract_pdbs(
        repo=repo,
        silent_files=silents,
        tag=tag,
        out_dir=pos_dir,
        container_backend=container_backend,
        container=container,
        dry_run=dry_run,
    )
    if dry_run:
        return best_name
    if not produced.is_file():
        # Some Rosetta builds ignore -out:path:all and write <tag>.pdb into CWD
        # (docker/apptainer -w /workspace = repo root). Search and relocate.
        candidates = [
            pos_dir / f"{tag}.pdb",
            repo / f"{tag}.pdb",
            *pos_dir.glob(f"*{tag}*.pdb"),
            *repo.glob(f"{tag}.pdb"),
        ]
        hits = [p for p in candidates if p.is_file()]
        # Deduplicate while preserving order
        seen = set()
        uniq: List[Path] = []
        for p in hits:
            rp = p.resolve()
            if rp in seen:
                continue
            seen.add(rp)
            uniq.append(p)
        if not uniq:
            print(f"[WARN] {pos_dir.name}: extract_pdbs did not write {tag}.pdb", file=sys.stderr)
            return None
        produced = uniq[0]
        _dbg(f"{pos_dir.name}: found extracted PDB at {produced}")
    if produced.resolve() != best_name.resolve():
        try:
            if best_name.exists() or best_name.is_symlink():
                best_name.unlink()
            produced.rename(best_name)
        except OSError as e:
            _dbg(f"rename failed: {e}; leaving {produced.name}")
            return produced
    return best_name


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "result_dir",
        type=Path,
        help="GLASS results/<pdb>_<glycan>_<stamp>/ directory",
    )
    ap.add_argument("--repo", type=Path, default=None, help="GLASS repo root (default: parent of results/)")
    ap.add_argument("--position", action="append", default=[], help="Limit to position id(s)")
    ap.add_argument("--force", action="store_true", help="Re-extract even if a PDB already exists")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument(
        "--config",
        type=Path,
        default=None,
        help="config.ini for container settings (default: result .glass/run_config.ini or config/config.ini)",
    )
    args = ap.parse_args()

    result_dir = args.result_dir.resolve()
    if not result_dir.is_dir():
        print(f"Error: not a directory: {result_dir}", file=sys.stderr)
        return 2
    repo = (args.repo or result_dir.parent.parent).resolve()
    if not (repo / "scripts").is_dir():
        # result_dir is results/X → parent is results → parent.parent is repo
        repo = result_dir.parents[1].resolve()

    cfg_path = args.config
    if cfg_path is None:
        snap = result_dir / ".glass" / "run_config.ini"
        cfg_path = snap if snap.is_file() else repo / "config" / "config.ini"
    cfg = parse_ini(cfg_path)
    backend = (cfg.get("container_backend") or "docker").strip().lower()
    if backend == "apptainer":
        container = (cfg.get("rosetta_apptainer_image") or "").strip()
        if not container:
            print("Error: container_backend=apptainer but rosetta_apptainer_image empty", file=sys.stderr)
            return 2
    else:
        container = (cfg.get("rosetta_docker_cont") or "rosettacommons/rosetta:ml").strip()
        backend = "docker"

    out_root = result_dir / "out_by_position"
    if not out_root.is_dir():
        print(f"Error: missing {out_root}", file=sys.stderr)
        return 2

    positions = sorted(
        (p for p in out_root.iterdir() if p.is_dir()),
        key=lambda p: (0, int(p.name)) if p.name.isdigit() else (1, p.name),
    )
    if args.position:
        want = set(args.position)
        positions = [p for p in positions if p.name in want]

    ok = 0
    for pdir in positions:
        path = extract_position(
            repo,
            pdir,
            container_backend=backend,
            container=container,
            dry_run=args.dry_run,
            force=args.force,
        )
        if path is not None:
            ok += 1
            print(f"  → {path}")
    print(f"Done: {ok}/{len(positions)} position(s) have a best PDB")
    # Soft-fail: partial or total Rosetta filter failures must not block ANALYZE /
    # interactive analysis. Missing decoys are already warned per position.
    if ok == 0 and positions:
        print(
            "[WARN] no best PDBs extracted (all positions failed or lacked scored decoys); "
            "continuing so analysis can still run on any merged score rows",
            file=sys.stderr,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

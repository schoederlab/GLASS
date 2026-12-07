#!/usr/bin/env python3
"""
Extract best-scoring decoy PDBs from Rosetta binary silent files.

For each out_by_position/<id>/:
  - Prefer an existing *_best.pdb / decoy PDB
  - Else parse the position scorefile, pick lowest total_score tag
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
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

DEBUG = os.environ.get("GLASS_EXTRACT_DEBUG", "").strip().lower() in (
    "1",
    "true",
    "yes",
    "on",
)


def _dbg(msg: str) -> None:
    if DEBUG:
        print(f"[DEBUG] extract: {msg}", file=sys.stderr)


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
        k, v = raw.split("=", 1)
        out[k.strip()] = v.split("#", 1)[0].strip()
    return out


def list_silent_files(pos_dir: Path) -> List[Path]:
    files = sorted(pos_dir.glob("*.out"))
    # Prefer position/batch naming; skip unrelated .out if any
    return [p for p in files if p.is_file()]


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
        if cols and cols[0] == "score":
            header = cols
            continue
        if header is None:
            continue
        if len(cols) < len(header):
            continue
        row = {header[i]: cols[i] for i in range(len(header))}
        rows.append(row)
    return rows


def best_tag_from_scorefile(scorefile: Path) -> Optional[Tuple[str, float]]:
    """Return (description_tag, total_score) for lowest total_score."""
    best_tag = None
    best_score = float("inf")
    for row in parse_scorefile_rows(scorefile):
        tag = (row.get("description") or "").strip()
        if not tag or tag == "description":
            continue
        raw = row.get("total_score") or row.get("score")
        if raw is None:
            continue
        try:
            sc = float(raw)
        except ValueError:
            continue
        if sc < best_score:
            best_score = sc
            best_tag = tag
    if best_tag is None:
        return None
    return best_tag, best_score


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
        cmd = [
            "apptainer",
            "run",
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
    tag, score = picked
    silents = list_silent_files(pos_dir)
    if not silents:
        print(f"[WARN] {pos_dir.name}: no silent *.out for tag {tag}; skip", file=sys.stderr)
        return None

    print(f"{pos_dir.name}: extract tag={tag} total_score={score:.3f} from {len(silents)} silent file(s)")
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
        # Some Rosetta builds write into CWD with path quirks — search
        hits = list(pos_dir.glob(f"{tag}.pdb")) + list(pos_dir.glob(f"*{tag}*.pdb"))
        if not hits:
            print(f"[WARN] {pos_dir.name}: extract_pdbs did not write {tag}.pdb", file=sys.stderr)
            return None
        produced = hits[0]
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
    return 0 if ok or not positions else 1


if __name__ == "__main__":
    raise SystemExit(main())

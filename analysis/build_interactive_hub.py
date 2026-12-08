#!/usr/bin/env python3
"""
Build a hub page listing all GLASS result runs with interactive analysis viewers.

Writes results/interactive_hub/index.html. Serve from the **repo root** so links into
each results/<run>/analysis_results/interactive/ resolve (models/ PDB fetch).

Usage:
  python analysis/build_interactive_hub.py
  python analysis/build_interactive_hub.py --build-missing
  ./scripts/serve_interactive_hub.sh --build-missing

DEBUG: GLASS_HTML_VIEW_DEBUG=1
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional

from build_interactive_report import build_report, prepare_logo
from ini_utils import parse_ini

DEBUG = os.environ.get("GLASS_HTML_VIEW_DEBUG", "").strip().lower() in (
    "1",
    "true",
    "yes",
    "on",
)

SKIP_DIR_NAMES = {"interactive_hub", "_launcher_sessions"}


def _dbg(msg: str) -> None:
    if DEBUG:
        print(f"[DEBUG] html_hub: {msg}", file=sys.stderr)


def infer_workflow_stem(result_dir_name: str) -> str:
    """results/<stem>_<glycan_model>[_stamp] → stem used for PDB/scorefile names."""
    name = re.sub(r"_\d{8}_\d{6}$", "", result_dir_name)
    for tag in (
        "_glycans_forced",
        "_no_glycans_forced",
        "_no_glycans",
        "_glycans",
    ):
        if name.endswith(tag):
            return name[: -len(tag)]
    return name


def _find_analysis_csvs(analysis_dir: Path) -> List[Path]:
    if not analysis_dir.is_dir():
        return []
    csvs = sorted(analysis_dir.glob("glycan_analysis_*_glycans.csv"))
    if not csvs:
        csvs = sorted(analysis_dir.glob("glycan_analysis_*.csv"))
    if not csvs:
        csvs = sorted(analysis_dir.glob("ptm_analysis_*.csv"))
    if not csvs:
        csvs = sorted(analysis_dir.glob("*analysis*.csv"))
    return csvs


def _position_scorefiles(result_dir: Path, stem: str) -> List[Path]:
    out = result_dir / "out_by_position"
    if not out.is_dir():
        return []
    files: List[Path] = []
    for sc in out.glob(f"*/{stem}_position*.sc"):
        if "_batch" in sc.name:
            continue
        try:
            if sc.stat().st_size < 50:
                continue
            # Need header + at least one SCORE data line
            text = sc.read_text(errors="replace")
            if text.count("\n") < 2:
                continue
        except OSError:
            continue
        files.append(sc)
    return sorted(files)


def inspect_run(result_dir: Path) -> Dict[str, Any]:
    analysis_dir = result_dir / "analysis_results"
    stem = infer_workflow_stem(result_dir.name)
    csvs = _find_analysis_csvs(analysis_dir)
    interactive = analysis_dir / "interactive" / "index.html"
    merged_sc = result_dir / f"{stem}.sc"
    if not merged_sc.is_file():
        # any top-level scorefile
        top = sorted(result_dir.glob("*.sc"))
        merged_sc_path = top[0] if top else None
    else:
        merged_sc_path = merged_sc

    pos_scs = _position_scorefiles(result_dir, stem)
    n_pos_dirs = 0
    out_by = result_dir / "out_by_position"
    if out_by.is_dir():
        n_pos_dirs = sum(1 for p in out_by.iterdir() if p.is_dir())

    n_pos = None
    pj = analysis_dir / "interactive" / "data" / "positions.json"
    if pj.is_file():
        try:
            n_pos = len(json.loads(pj.read_text()).get("positions") or [])
        except Exception:
            pass

    has_interactive = interactive.is_file()
    has_csv = bool(csvs)
    has_merged = merged_sc_path is not None and merged_sc_path.is_file()
    has_pos_scores = bool(pos_scs)
    has_out = out_by.is_dir() and n_pos_dirs > 0

    if has_interactive:
        status = "interactive ready"
        status_kind = "ok"
    elif has_csv:
        status = "analysis ready — viewer missing"
        status_kind = "warn"
    elif has_merged:
        status = "scorefile present — analysis missing"
        status_kind = "warn"
    elif has_pos_scores:
        status = f"per-position scores ({len(pos_scs)}) — merge/analysis missing"
        status_kind = "warn"
    elif has_out:
        status = f"out_by_position ({n_pos_dirs} dirs) — no usable scores yet"
        status_kind = "bad"
    else:
        status = "incomplete / empty run folder"
        status_kind = "bad"

    mtime = result_dir.stat().st_mtime
    return {
        "name": result_dir.name,
        "stem": stem,
        "result_dir": str(result_dir),
        "rel_result": f"results/{result_dir.name}",
        "href": f"../{result_dir.name}/analysis_results/interactive/",
        "has_csv": has_csv,
        "csv": csvs[0].name if csvs else "",
        "has_interactive": has_interactive,
        "has_merged_sc": has_merged,
        "merged_sc": str(merged_sc_path) if merged_sc_path else "",
        "n_position_scorefiles": len(pos_scs),
        "n_position_dirs": n_pos_dirs,
        "n_positions": n_pos,
        "status": status,
        "status_kind": status_kind,
        "mtime": mtime,
        "mtime_str": datetime.fromtimestamp(mtime).strftime("%Y-%m-%d %H:%M"),
    }


def discover_runs(results_dir: Path) -> List[Dict[str, Any]]:
    """List stamped result run folders (not only those with analysis_results/)."""
    runs: List[Dict[str, Any]] = []
    if not results_dir.is_dir():
        return runs
    # Prefer real pipeline runs: …_YYYYMMDD_HHMMSS (optional _pid/random suffix).
    stamp_re = re.compile(r"_\d{8}_\d{6}(?:_\w+)?$")
    for result_dir in sorted(
        (p for p in results_dir.iterdir() if p.is_dir() and p.name not in SKIP_DIR_NAMES),
        key=lambda p: p.stat().st_mtime,
        reverse=True,
    ):
        if not stamp_re.search(result_dir.name):
            _dbg(f"skip unstamped results dir: {result_dir.name}")
            continue
        runs.append(inspect_run(result_dir))
    return runs


def _run(cmd: List[str], cwd: Path) -> None:
    _dbg("exec: " + " ".join(cmd))
    subprocess.run(cmd, cwd=str(cwd), check=True)


def ensure_merged_scorefile(repo: Path, run: Dict[str, Any]) -> Optional[Path]:
    result_dir = Path(run["result_dir"])
    stem = run["stem"]
    if run["has_merged_sc"] and run["merged_sc"]:
        return Path(run["merged_sc"])
    pos_scs = _position_scorefiles(result_dir, stem)
    if not pos_scs:
        return None
    out_sc = result_dir / f"{stem}.sc"
    rel_out = os.path.relpath(out_sc, start=repo)
    rel_inputs = [os.path.relpath(p, start=repo) for p in pos_scs]
    print(f"  merging {len(pos_scs)} position scorefiles → {rel_out}")
    _run(
        ["python3", "scripts/merge_score_files.py", rel_out, *rel_inputs],
        cwd=repo,
    )
    return out_sc if out_sc.is_file() else None


def ensure_analysis(repo: Path, run: Dict[str, Any]) -> bool:
    """Create analysis_results CSV/PNG if missing (merge scores first if needed)."""
    result_dir = Path(run["result_dir"])
    if run["has_csv"]:
        return True

    merged = ensure_merged_scorefile(repo, run)
    if merged is None:
        print(f"  cannot analyze {run['name']}: no merged or per-position scorefiles")
        return False

    stem = run["stem"]
    pdb = repo / "input_files" / f"{stem}.pdb"
    if not pdb.is_file():
        # tolerate r_ prefix
        alt = repo / "input_files" / f"r_{stem}.pdb"
        pdb = alt if alt.is_file() else pdb
    if not pdb.is_file():
        print(f"  cannot analyze {run['name']}: PDB not found for stem={stem}")
        return False

    # Prefer the frozen run snapshot / launcher session overlay over live config.ini.
    config = result_dir / ".glass" / "run_config.ini"
    if not config.is_file():
        config = repo / "config" / "config.ini"
    rel_sc = os.path.relpath(merged, start=repo)
    rel_pdb = os.path.relpath(pdb, start=repo)
    rel_out = os.path.relpath(result_dir, start=repo)
    rel_marker = os.path.relpath(result_dir / ".analysis_done", start=repo)
    rel_cfg = os.path.relpath(config, start=repo) if config.is_file() else "config/config.ini"
    print(f"  running analysis for {run['name']} …")
    _run(
        [
            "bash",
            "scripts/run_analysis.sh",
            rel_cfg,
            rel_sc,
            rel_pdb,
            stem,
            rel_marker,
            rel_out,
        ],
        cwd=repo,
    )
    csvs = _find_analysis_csvs(result_dir / "analysis_results")
    return bool(csvs)


def build_missing_for_run(repo: Path, run: Dict[str, Any], chain_id: str) -> bool:
    """Return True if interactive viewer exists after this call."""
    if run["has_interactive"]:
        return True
    print(f"Preparing {run['name']} ({run['status']}) …")
    try:
        if not ensure_analysis(repo, run):
            return False
        build_report(
            result_dir=Path(run["result_dir"]),
            repo=repo,
            chain_id=chain_id,
        )
        return (Path(run["result_dir"]) / "analysis_results" / "interactive" / "index.html").is_file()
    except Exception as e:
        print(f"  skipped {run['name']}: {e}", file=sys.stderr)
        return False


def render_hub(runs: List[Dict[str, Any]], logo_rel: Optional[str]) -> str:
    embedded = json.dumps({"runs": runs})
    logo_html = (
        f'<img src="{logo_rel}" alt="GLASS" class="logo"/>' if logo_rel else ""
    )
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>GLASS interactive — select results</title>
<style>
  /* Shared with interactive report: light lavender chrome + slate accent. */
  :root {{
    --bg: #f3f0f7; --panel: #ffffff; --text: #1f1a2b; --muted: #6b6280;
    --accent: #34495E; --accent-soft: #805080; --border: #d8d0e0;
    --chrome: #f7f4fb; --ok: #2e7d4f; --warn: #9a6b00; --bad: #8a3030;
    --wt: #DC143C; --intro: #34495E;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0;
    font-family: "IBM Plex Sans", "Segoe UI", "Helvetica Neue", Helvetica, Arial, sans-serif;
    background:
      radial-gradient(900px 420px at 8% -8%, rgba(176, 143, 208, 0.16), transparent 55%),
      radial-gradient(700px 360px at 96% 0%, rgba(128, 80, 128, 0.10), transparent 50%),
      var(--bg);
    color: var(--text);
  }}
  header {{
    display: flex; flex-wrap: wrap; gap: 0.75rem 1.25rem; align-items: center;
    padding: 0.75rem 1.25rem;
    background: rgba(255, 255, 255, 0.92);
    border-bottom: 1px solid var(--border);
    backdrop-filter: blur(8px);
  }}
  header .brand {{ display: inline-flex; align-items: center; gap: 0.75rem; }}
  header .logo {{ height: 44px; width: auto; display: block; }}
  header h1 {{ margin: 0; font-size: 1.15rem; font-weight: 600; letter-spacing: 0.01em; }}
  header .meta {{ color: var(--muted); font-size: 0.85rem; }}
  main {{ max-width: 960px; margin: 0 auto; padding: 1rem 1.25rem 2rem; }}
  .toolbar {{ display: flex; flex-wrap: wrap; gap: 0.75rem; align-items: center; margin-bottom: 1rem; }}
  .toolbar input {{
    flex: 1; min-width: 14rem; padding: 0.5rem 0.65rem;
    border: 1px solid var(--border); border-radius: 6px; font-size: 0.95rem;
    background: #fff; color: var(--text);
  }}
  .hint {{ color: var(--muted); font-size: 0.85rem; margin: 0 0 1rem; line-height: 1.4; }}
  .run {{
    display: block; text-decoration: none; color: inherit;
    background: var(--panel); border: 1px solid var(--border); border-radius: 8px;
    padding: 0.85rem 1rem; margin-bottom: 0.65rem;
    box-shadow: 0 1px 2px rgba(31, 26, 43, 0.05);
  }}
  a.run:hover {{ border-color: var(--accent-soft); box-shadow: 0 2px 8px rgba(128, 80, 128, 0.14); }}
  .run.disabled {{ opacity: 0.75; }}
  .run h2 {{ margin: 0 0 0.35rem; font-size: 0.98rem; font-weight: 600; word-break: break-all; }}
  .run .row {{ display: flex; flex-wrap: wrap; gap: 0.4rem 0.75rem; font-size: 0.8rem; color: var(--muted); }}
  .badge {{ display: inline-block; padding: 0.1rem 0.45rem; border-radius: 4px; background: #ebe4f2; font-size: 0.72rem; }}
  .badge.ok {{ background: #d8f0e2; color: var(--ok); }}
  .badge.warn {{ background: #fff0cc; color: var(--warn); }}
  .badge.bad {{ background: #f5dede; color: var(--bad); }}
  .empty {{ color: var(--muted); padding: 2rem 0; text-align: center; }}
</style>
</head>
<body>
<header>
  <div class="brand">
    {logo_html}
    <h1>GLASS interactive analysis</h1>
  </div>
  <span class="meta" id="status">Loading…</span>
</header>
<main>
  <p class="hint">
    All folders under <code>results/</code> are listed. Click a ready run to open its viewer.
    For runs that only have Rosetta outputs, restart with
    <code>./scripts/serve_interactive_hub.sh --build-missing</code>
    to merge scores, run analysis, and build the interactive page.
  </p>
  <div class="toolbar">
    <input id="filter" type="search" placeholder="Filter by run name…" autofocus/>
  </div>
  <div id="list"></div>
</main>
<script>
const DATA = {embedded};

function render() {{
  const q = (document.getElementById("filter").value || "").trim().toLowerCase();
  const box = document.getElementById("list");
  box.innerHTML = "";
  let n = 0;
  for (const run of DATA.runs) {{
    if (q && !run.name.toLowerCase().includes(q)) continue;
    n++;
    const a = document.createElement(run.has_interactive ? "a" : "div");
    a.className = "run" + (run.has_interactive ? "" : " disabled");
    if (run.has_interactive) a.href = run.href;
    const pos = run.n_positions != null
      ? `${{run.n_positions}} plotted`
      : (run.n_position_dirs ? `${{run.n_position_dirs}} position dirs` : "no positions");
    a.innerHTML = `
      <h2>${{run.name}}</h2>
      <div class="row">
        <span class="badge ${{run.status_kind}}">${{run.status}}</span>
        <span>${{pos}}</span>
        <span>updated ${{run.mtime_str}}</span>
      </div>`;
    box.appendChild(a);
  }}
  if (!n) box.innerHTML = '<div class="empty">No matching result runs.</div>';
  document.getElementById("status").textContent = `${{DATA.runs.length}} run(s) · showing ${{n}}`;
}}

document.getElementById("filter").addEventListener("input", render);
render();
</script>
</body>
</html>
"""


def build_hub(
    repo: Path,
    build_missing: bool = False,
    chain_id: str = "A",
) -> Path:
    repo = repo.resolve()
    results_dir = repo / "results"
    hub_dir = results_dir / "interactive_hub"
    assets = hub_dir / "assets"
    hub_dir.mkdir(parents=True, exist_ok=True)

    logo_rel = prepare_logo(repo, assets, max_height=44)
    logo_href = "assets/logo.png" if logo_rel else None

    runs = discover_runs(results_dir)
    _dbg(f"discovered {len(runs)} runs")
    for r in runs:
        _dbg(f"  {r['name']}: {r['status']}")

    if build_missing:
        for run in runs:
            if run["has_interactive"]:
                continue
            # Only attempt runs that have some score material or analysis CSV.
            if not (
                run["has_csv"]
                or run["has_merged_sc"]
                or run["n_position_scorefiles"] > 0
            ):
                print(f"Skipping {run['name']}: {run['status']}")
                continue
            build_missing_for_run(repo, run, chain_id=chain_id)
        runs = discover_runs(results_dir)

    index = hub_dir / "index.html"
    index.write_text(render_hub(runs, logo_href))
    print(f"Hub: {index} ({len(runs)} runs)")
    print("Serve from repo root, then open /results/interactive_hub/")
    return hub_dir


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--repo",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="GLASS repo root",
    )
    ap.add_argument(
        "--build-missing",
        action="store_true",
        help=(
            "For each listed run: merge per-position scores if needed, run analysis if "
            "needed, then build interactive/"
        ),
    )
    ap.add_argument("--chain-id", default="A")
    args = ap.parse_args()

    chain = args.chain_id.strip() or "A"
    cfg_path = args.repo / "config" / "config.ini"
    # Default CLI flag is "A"; only then fall back to config.ini chain_id.
    if cfg_path.is_file() and args.chain_id == "A":
        chain = (parse_ini(cfg_path).get("chain_id") or "A").strip() or "A"

    build_hub(repo=args.repo.resolve(), build_missing=args.build_missing, chain_id=chain)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Summarize benchmark timings.csv into per-group tables and plots.

Uses Rosetta script compute (rosetta_seconds / stage columns), not HPC wall.

DEBUG: GLASS_BENCH_DEBUG=1
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple


DEBUG = os.environ.get("GLASS_BENCH_DEBUG", "").strip().lower() in (
    "1",
    "true",
    "yes",
    "on",
)
BENCH_DIR = Path(__file__).resolve().parent
ARTIFACTS = BENCH_DIR / "artifacts"
DEFAULT_TIMINGS = ARTIFACTS / "timings.csv"
DEFAULT_OUTDIR = ARTIFACTS / "summary"


def _dbg(msg: str) -> None:
    if DEBUG:
        print(f"[DEBUG] summarize: {msg}", file=sys.stderr, flush=True)


def _f(v: Any) -> Optional[float]:
    if v is None or v == "":
        return None
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _load_csv(path: Path) -> List[Dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def _mean(xs: Sequence[float]) -> Optional[float]:
    return sum(xs) / len(xs) if xs else None


def _median(xs: Sequence[float]) -> Optional[float]:
    if not xs:
        return None
    s = sorted(xs)
    n = len(s)
    mid = n // 2
    if n % 2:
        return s[mid]
    return 0.5 * (s[mid - 1] + s[mid])


def _write_csv(path: Path, rows: List[Dict[str, Any]], fields: List[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def _try_plot(
    out_png: Path,
    title: str,
    xs: List[Any],
    series: Dict[str, List[Optional[float]]],
    xlabel: str,
    ylabel: str = "seconds",
) -> None:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:  # noqa: BLE001
        print(f"[WARN] matplotlib unavailable ({e}); skip {out_png.name}", file=sys.stderr)
        return

    fig, ax = plt.subplots(figsize=(8, 4.5))
    for label, ys in series.items():
        ax.plot(xs, ys, marker="o", label=label)
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.legend()
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=140)
    plt.close(fig)
    _dbg(f"wrote {out_png}")


def summarize_sampler(rows: List[Dict[str, str]], outdir: Path) -> None:
    # group by glycan_sampler_rounds
    by_val: Dict[int, List[Dict[str, str]]] = defaultdict(list)
    for r in rows:
        g = (r.get("group") or "").strip()
        if g and g != "glycan_sampler_rounds":
            continue
        v = _f(r.get("glycan_sampler_rounds"))
        if v is None:
            continue
        # If group empty, still include if only this axis varies — prefer explicit group
        if not g:
            continue
        by_val[int(v)].append(r)

    if not by_val:
        # Fallback: all rows keyed by sampler rounds
        for r in rows:
            v = _f(r.get("glycan_sampler_rounds"))
            if v is not None:
                by_val[int(v)].append(r)
        if len(by_val) < 2:
            _dbg("sampler: not enough distinct values")
            return

    summary = []
    xs = sorted(by_val)
    mean_total: List[Optional[float]] = []
    med_total: List[Optional[float]] = []
    mean_tree: List[Optional[float]] = []
    med_tree: List[Optional[float]] = []

    for v in xs:
        rs = by_val[v]
        totals = [x for x in (_f(r.get("rosetta_seconds")) for r in rs) if x is not None]
        trees = [
            x
            for x in (_f(r.get("sec_stage_glycan_tree_modeler")) for r in rs)
            if x is not None
        ]
        row = {
            "glycan_sampler_rounds": v,
            "n_jobs": len(rs),
            "sum_rosetta_seconds": sum(totals) if totals else "",
            "mean_rosetta_seconds": _mean(totals) if totals else "",
            "median_rosetta_seconds": _median(totals) if totals else "",
            "mean_sec_stage_glycan_tree_modeler": _mean(trees) if trees else "",
            "median_sec_stage_glycan_tree_modeler": _median(trees) if trees else "",
            "n_with_tree_stage": len(trees),
        }
        summary.append(row)
        mean_total.append(_mean(totals))
        med_total.append(_median(totals))
        mean_tree.append(_mean(trees))
        med_tree.append(_median(trees))

    fields = list(summary[0].keys()) if summary else []
    _write_csv(outdir / "glycan_sampler_rounds_summary.csv", summary, fields)
    _try_plot(
        outdir / "glycan_sampler_rounds.png",
        "Glycan sampler rounds vs script time",
        xs,
        {
            "mean rosetta_seconds": mean_total,
            "median rosetta_seconds": med_total,
            "mean GlycanTreeModeler": mean_tree,
            "median GlycanTreeModeler": med_tree,
        },
        xlabel="glycan_sampler_rounds",
    )


def summarize_nstruct(rows: List[Dict[str, str]], outdir: Path) -> None:
    by_val: Dict[int, List[Dict[str, str]]] = defaultdict(list)
    for r in rows:
        g = (r.get("group") or "").strip()
        if g and g != "nstruct":
            continue
        if not g:
            continue
        v = _f(r.get("nstruct"))
        if v is None:
            continue
        by_val[int(v)].append(r)

    if not by_val:
        for r in rows:
            v = _f(r.get("nstruct"))
            if v is not None:
                by_val[int(v)].append(r)
        if len(by_val) < 2:
            _dbg("nstruct: not enough distinct values")
            return

    summary = []
    xs = sorted(by_val)
    sum_jd: List[Optional[float]] = []
    per_decoy: List[Optional[float]] = []
    mean_tree: List[Optional[float]] = []

    for v in xs:
        rs = by_val[v]
        totals = [x for x in (_f(r.get("rosetta_seconds")) for r in rs) if x is not None]
        trees = [
            x
            for x in (_f(r.get("sec_stage_glycan_tree_modeler")) for r in rs)
            if x is not None
        ]
        s = sum(totals) if totals else None
        # Approximate per-decoy: sum JD / (nstruct * n_positions_with_logs)
        n_pos = len({r.get("position") for r in rs})
        decoy_mean = (s / (v * n_pos)) if s is not None and v > 0 and n_pos else None
        summary.append(
            {
                "nstruct": v,
                "n_jobs": len(rs),
                "n_positions": n_pos,
                "sum_rosetta_seconds": s if s is not None else "",
                "mean_rosetta_seconds_per_job": _mean(totals) if totals else "",
                "approx_mean_seconds_per_decoy": decoy_mean if decoy_mean is not None else "",
                "mean_sec_stage_glycan_tree_modeler": _mean(trees) if trees else "",
            }
        )
        sum_jd.append(s)
        per_decoy.append(decoy_mean)
        mean_tree.append(_mean(trees))

    fields = list(summary[0].keys()) if summary else []
    _write_csv(outdir / "nstruct_summary.csv", summary, fields)
    _try_plot(
        outdir / "nstruct.png",
        "nstruct vs total script compute",
        xs,
        {
            "sum rosetta_seconds": sum_jd,
            "approx sec / decoy": per_decoy,
            "mean GlycanTreeModeler / job": mean_tree,
        },
        xlabel="nstruct",
    )


def _truthy(s: str) -> Optional[bool]:
    v = (s or "").strip().lower()
    if v in ("true", "1", "yes", "on"):
        return True
    if v in ("false", "0", "no", "off"):
        return False
    return None


def summarize_nag(rows: List[Dict[str, str]], outdir: Path) -> None:
    on_rows = [r for r in rows if (r.get("group") == "nag_prescan") and _truthy(r.get("enable_pre_scan", "")) is True]
    off_rows = [r for r in rows if (r.get("group") == "nag_prescan") and _truthy(r.get("enable_pre_scan", "")) is False]

    if not on_rows and not off_rows:
        # Fallback by enable_pre_scan only
        on_rows = [r for r in rows if _truthy(r.get("enable_pre_scan", "")) is True]
        off_rows = [r for r in rows if _truthy(r.get("enable_pre_scan", "")) is False]

    if not on_rows or not off_rows:
        _dbg("nag: need both enable_pre_scan true and false rows")
        return

    def _sum_jd(rs: List[Dict[str, str]]) -> float:
        return sum(x for x in (_f(r.get("rosetta_seconds")) for r in rs) if x is not None)

    overview = [
        {
            "enable_pre_scan": True,
            "n_jobs": len(on_rows),
            "sum_rosetta_seconds": _sum_jd(on_rows),
            "n_nag_pct_fail": sum(1 for r in on_rows if r.get("outcome") == "nag_pct_fail"),
            "n_nag_reu_fail": sum(1 for r in on_rows if r.get("outcome") == "nag_reu_fail"),
            "n_full_success": sum(1 for r in on_rows if r.get("outcome") == "full_success"),
        },
        {
            "enable_pre_scan": False,
            "n_jobs": len(off_rows),
            "sum_rosetta_seconds": _sum_jd(off_rows),
            "n_nag_pct_fail": 0,
            "n_nag_reu_fail": 0,
            "n_full_success": sum(1 for r in off_rows if r.get("outcome") == "full_success"),
        },
    ]
    _write_csv(
        outdir / "nag_prescan_overview.csv",
        overview,
        list(overview[0].keys()),
    )

    # Paired per-position: early exit vs full path
    off_by_pos: Dict[str, Dict[str, str]] = {}
    for r in off_rows:
        key = f"{r.get('position')}|{r.get('batch_id')}"
        off_by_pos[key] = r

    paired = []
    savings_xs: List[str] = []
    savings_on: List[Optional[float]] = []
    savings_off: List[Optional[float]] = []

    for r in on_rows:
        key = f"{r.get('position')}|{r.get('batch_id')}"
        other = off_by_pos.get(key)
        if not other:
            continue
        on_sec = _f(r.get("rosetta_seconds"))
        off_sec = _f(other.get("rosetta_seconds"))
        t_nag = _f(r.get("time_to_nag_filter_seconds"))
        outcome = r.get("outcome", "")
        saved = None
        if on_sec is not None and off_sec is not None:
            saved = off_sec - on_sec
        paired.append(
            {
                "position": r.get("position"),
                "batch_id": r.get("batch_id"),
                "outcome_prescan_on": outcome,
                "rosetta_seconds_on": on_sec if on_sec is not None else "",
                "rosetta_seconds_off": off_sec if off_sec is not None else "",
                "time_to_nag_filter_seconds": t_nag if t_nag is not None else "",
                "sec_stage_glycan_tree_modeler_on": r.get("sec_stage_glycan_tree_modeler", ""),
                "sec_stage_glycan_tree_modeler_off": other.get(
                    "sec_stage_glycan_tree_modeler", ""
                ),
                "saved_rosetta_seconds": saved if saved is not None else "",
                "is_nag_filtered": int(
                    outcome in ("nag_pct_fail", "nag_reu_fail")
                ),
            }
        )
        if outcome in ("nag_pct_fail", "nag_reu_fail"):
            savings_xs.append(str(r.get("position")))
            # Prefer time_to_nag_filter when available for the ON path
            savings_on.append(t_nag if t_nag is not None else on_sec)
            savings_off.append(off_sec)

    fields = list(paired[0].keys()) if paired else []
    if paired:
        _write_csv(outdir / "nag_prescan_paired.csv", paired, fields)

    if savings_xs:
        _try_plot(
            outdir / "nag_prescan_filtered_positions.png",
            "NAG-filtered positions: time to filter vs full path (no pre-scan)",
            savings_xs,
            {
                "prescan ON (to NAG filter)": savings_on,
                "prescan OFF (full Rosetta)": savings_off,
            },
            xlabel="position",
        )

    # Bar of total sum
    _try_plot(
        outdir / "nag_prescan_totals.png",
        "NAG pre-scan on vs off — sum Rosetta script seconds",
        ["ON", "OFF"],
        {
            "sum rosetta_seconds": [
                overview[0]["sum_rosetta_seconds"],
                overview[1]["sum_rosetta_seconds"],
            ]
        },
        xlabel="enable_pre_scan",
    )


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--timings",
        type=Path,
        default=DEFAULT_TIMINGS,
        help="timings.csv from collect_timings.py",
    )
    ap.add_argument(
        "--outdir",
        type=Path,
        default=DEFAULT_OUTDIR,
        help="Output directory for summary CSVs/plots",
    )
    args = ap.parse_args(argv)

    if not args.timings.is_file():
        print(f"Missing timings CSV: {args.timings}", file=sys.stderr)
        return 1

    rows = _load_csv(args.timings)
    if not rows:
        print("Empty timings CSV", file=sys.stderr)
        return 1

    args.outdir.mkdir(parents=True, exist_ok=True)
    summarize_sampler(rows, args.outdir)
    summarize_nstruct(rows, args.outdir)
    summarize_nag(rows, args.outdir)
    print(f"Summary written under {args.outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

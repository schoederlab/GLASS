#!/usr/bin/env python3
"""Unit tests for best-decoy ranking (max PTM, then min design ΔE)."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from extract_improved_pdbs import (  # noqa: E402
    BestTag,
    best_tag_from_scorefile,
    parse_scorefile_rows,
    row_d_total_score,
    row_ptm,
)


def _write_sc(
    path: Path,
    rows: list[dict],
    *,
    header: list[str] | None = None,
) -> None:
    # Minimal Rosetta-like scorefile
    cols = header or [
        "score",
        "total_score",
        "total_score_filter",
        "PTMPredictionMetric",
        "description",
    ]
    lines = ["SEQUENCE: ", "SCORE: " + " ".join(cols)]
    for r in rows:
        lines.append(
            "SCORE: "
            + " ".join(
                str(r.get(h, "0"))
                for h in cols
            )
        )
    path.write_text("\n".join(lines) + "\n")


def test_row_ptm_mean_of_columns():
    row = {
        "PTMPredictionMetric_chainA_0": "0.8",
        "PTMPredictionMetric_chainB_0": "0.4",
    }
    assert row_ptm(row) == pytest.approx(0.6)


def test_row_d_prefers_total_score_filter():
    row = {
        "total_score_filter": "-5.0",
        "total_score": "-900.0",
        "native_total_energy": "-880.0",
    }
    assert row_d_total_score(row) == pytest.approx(-5.0)


def test_best_tag_max_ptm_then_min_delta(tmp_path: Path):
    sc = tmp_path / "pos.sc"
    _write_sc(
        sc,
        [
            {
                "score": "-10",
                "total_score": "-10",
                "total_score_filter": "-1.0",
                "PTMPredictionMetric": "0.2",
                "description": "low_ptm_good_dE",
            },
            {
                "score": "-9",
                "total_score": "-9",
                "total_score_filter": "3.0",
                "PTMPredictionMetric": "0.9",
                "description": "high_ptm_worse_dE",
            },
            {
                "score": "-8",
                "total_score": "-8",
                "total_score_filter": "-2.0",
                "PTMPredictionMetric": "0.9",
                "description": "high_ptm_best_dE",
            },
        ],
    )
    picked = best_tag_from_scorefile(sc)
    assert picked is not None
    assert isinstance(picked, BestTag)
    assert picked.tag == "high_ptm_best_dE"
    assert picked.ptm == pytest.approx(0.9)
    assert picked.d_total_score == pytest.approx(-2.0)


def test_best_tag_ptm_beats_lower_delta(tmp_path: Path):
    sc = tmp_path / "pos.sc"
    _write_sc(
        sc,
        [
            {
                "score": "0",
                "total_score": "0",
                "total_score_filter": "-10.0",
                "PTMPredictionMetric": "0.1",
                "description": "tiny_ptm",
            },
            {
                "score": "0",
                "total_score": "0",
                "total_score_filter": "5.0",
                "PTMPredictionMetric": "0.95",
                "description": "big_ptm",
            },
        ],
    )
    picked = best_tag_from_scorefile(sc)
    assert picked is not None
    assert picked.tag == "big_ptm"


def test_parse_scorefile_total_score_first_header(tmp_path: Path):
    """Rosetta often writes total_score before score; header must still parse."""
    sc = tmp_path / "pos.sc"
    _write_sc(
        sc,
        [
            {
                "total_score": "-1005.089",
                "score": "-1005.089",
                "total_score_filter": "-5.877",
                "PTMPredictionMetric_12": "0.576",
                "description": "Hk6a_E2c3_AR3A_example_12_0001",
            }
        ],
        header=[
            "total_score",
            "score",
            "total_score_filter",
            "PTMPredictionMetric_12",
            "description",
        ],
    )
    rows = parse_scorefile_rows(sc)
    assert len(rows) == 1
    picked = best_tag_from_scorefile(sc)
    assert picked is not None
    assert picked.tag == "Hk6a_E2c3_AR3A_example_12_0001"
    assert picked.ptm == pytest.approx(0.576)
    assert picked.d_total_score == pytest.approx(-5.877)

#!/usr/bin/env python3
"""
Merge per-position Rosetta score files into one output file (e.g. {pdb_name}.sc) using pandas.
- First file: keep SEQUENCE (line 0) and header (line 1); read data from line 2.
- Subsequent files: skip first two lines (SEQUENCE and header), read data only.
- Normalize PTMPredictionMetric_* columns to a single 'PTMPredictionMetric' so
  merged columns align regardless of position-specific header names.
- Write one SEQUENCE line, one header row, then all data rows.

Robustness (MPWOD / placeholder races):
- Skip pure placeholders written as ``SEQUENCE\\nSCORE\\n`` (no column header, no decoys).
- Recover files that have a bare ``SCORE`` line followed by ``SCORE:`` data rows but are
  missing the real column-header row (sibling MPWOD worker skipped the header). Those used
  to be read by pandas as a 1-column frame named ``SCORE``, which then polluted the merged
  header as a trailing empty ``SCORE`` column and broke analysis construct matching.
- Drop any accidental ``SCORE`` column (without colon) before writing.

DEBUG: GLASS_MERGE_SCORE_DEBUG=1

Usage:
    python merge_score_files.py <output_path> <input1> [input2 ...]
"""
import os
import re
import sys

import pandas as pd

DEBUG = os.environ.get("GLASS_MERGE_SCORE_DEBUG", "").strip().lower() in (
    "1",
    "true",
    "yes",
    "on",
)


def _dbg(msg: str) -> None:
    if DEBUG:
        sys.stderr.write(f"[DEBUG] merge_score_files: {msg}\n")


def sort_key(path):
    """Sort by position_id (first number from directory name)."""
    try:
        return int(os.path.basename(os.path.dirname(path)).split("_")[0])
    except (ValueError, AttributeError):
        return 0


def _normalize_ptm_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Collapse PTMPredictionMetric_* into a single PTMPredictionMetric column."""
    ptm_cols = [c for c in df.columns if re.match(r"PTMPredictionMetric", str(c))]
    if len(ptm_cols) == 1 and ptm_cols[0] != "PTMPredictionMetric":
        df = df.rename(columns={ptm_cols[0]: "PTMPredictionMetric"})
    elif len(ptm_cols) > 1:
        first_ptm = ptm_cols[0]
        for c in ptm_cols[1:]:
            df[first_ptm] = df[first_ptm].where(df[first_ptm].astype(str).str.strip() != "", df[c])
        df = df.drop(columns=ptm_cols[1:]).rename(columns={first_ptm: "PTMPredictionMetric"})
    return df


def _is_header_line(line: str) -> bool:
    """True for a real Rosetta scorefile column-header row."""
    s = line.strip()
    return s.startswith("SCORE:") and "total_score" in s and "description" in s


def _is_data_line(line: str) -> bool:
    s = line.strip()
    return s.startswith("SCORE:") and not _is_header_line(s)


def _is_bare_score_line(line: str) -> bool:
    """Placeholder / header-missing marker: exactly SCORE (no colon, no columns)."""
    return line.strip() in ("SCORE", "SCORE:")


def _classify_score_file(lines: list[str]) -> str:
    """
    Return one of: empty | placeholder | proper | headerless_data | unknown
    """
    nonempty = [ln.rstrip("\n") for ln in lines if ln.strip()]
    if not nonempty:
        return "empty"
    has_header = any(_is_header_line(ln) for ln in nonempty)
    has_data = any(_is_data_line(ln) for ln in nonempty)
    if has_header:
        return "proper"
    if has_data:
        # e.g. SEQUENCE + bare SCORE + SCORE: data... (MPWOD skipped header)
        return "headerless_data"
    # SEQUENCE + SCORE only (failed-job placeholder)
    if any(_is_bare_score_line(ln) for ln in nonempty) or len(nonempty) <= 2:
        return "placeholder"
    return "unknown"


def _header_columns_from_line(header_line: str) -> list[str]:
    # "SCORE: total_score score ... description" → ["SCORE:", "total_score", ..., "description"]
    return header_line.strip().split()


def _parse_data_rows_with_columns(lines: list[str], columns: list[str]) -> pd.DataFrame:
    """Parse SCORE: data lines into a DataFrame with the given column names."""
    nrows = []
    expected = len(columns)
    for ln in lines:
        if not _is_data_line(ln):
            continue
        toks = ln.strip().split()
        if len(toks) < expected:
            # Pad missing trailing fields
            toks = toks + [""] * (expected - len(toks))
        elif len(toks) > expected:
            # Keep leading columns; join overflow into last field (description)
            toks = toks[: expected - 1] + [" ".join(toks[expected - 1 :])]
        nrows.append(toks[:expected])
    if not nrows:
        return pd.DataFrame(columns=columns)
    return pd.DataFrame(nrows, columns=columns)


def read_one_score_file(path, reference_columns=None):
    """
    Read a single Rosetta score file.
    Returns (sequence_line, dataframe, kind) where kind is from _classify_score_file.
    If kind is headerless_data and reference_columns is set, recover rows with that schema.
    """
    with open(path) as f:
        lines = f.readlines()
    if not lines:
        return "", pd.DataFrame(), "empty"

    sequence_line = lines[0].rstrip("\n") if lines else ""
    kind = _classify_score_file(lines)
    _dbg(f"{path}: kind={kind}")

    if kind in ("empty", "placeholder", "unknown"):
        return sequence_line, pd.DataFrame(), kind

    if kind == "headerless_data":
        if not reference_columns:
            _dbg(f"{path}: headerless_data deferred (no reference columns yet)")
            return sequence_line, pd.DataFrame(), kind
        df = _parse_data_rows_with_columns(lines, reference_columns)
        df = _normalize_ptm_columns(df)
        return sequence_line, df, kind

    # proper: prefer explicit header line; fall back to pandas read
    header_line = next((ln for ln in lines if _is_header_line(ln)), None)
    if header_line is not None:
        columns = _header_columns_from_line(header_line)
        df = _parse_data_rows_with_columns(lines, columns)
    else:
        df = pd.read_csv(
            path,
            sep=r"\s+",
            skiprows=[0],
            dtype=str,
            keep_default_na=False,
        )
    df = _normalize_ptm_columns(df)

    # Guard: never keep a phantom column named exactly SCORE (bare placeholder header).
    if "SCORE" in df.columns and "SCORE:" not in df.columns:
        _dbg(f"{path}: dropping phantom SCORE column from proper read")
        df = df.drop(columns=["SCORE"])

    return sequence_line, df, kind


def main():
    if len(sys.argv) < 3:
        sys.stderr.write("Usage: merge_score_files.py <output_path> <input1> [input2 ...]\n")
        sys.exit(1)
    out_path = sys.argv[1]
    inputs = sys.argv[2:]
    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)

    sorted_paths = sorted(inputs, key=sort_key)
    sequence_line = ""
    frames = []
    reference_columns = None
    deferred_headerless = []
    skipped = {"placeholder": 0, "empty": 0, "unknown": 0}

    # Pass 1: proper files establish schema (+ PTM-normalized columns).
    for path in sorted_paths:
        seq, df, kind = read_one_score_file(path, reference_columns=None)
        if kind in ("placeholder", "empty", "unknown"):
            skipped[kind] = skipped.get(kind, 0) + 1
            continue
        if kind == "headerless_data":
            deferred_headerless.append(path)
            continue
        if df.empty:
            continue
        if sequence_line == "" and seq:
            sequence_line = seq
        if reference_columns is None:
            reference_columns = list(df.columns)
            _dbg(f"reference_columns from {path}: n={len(reference_columns)} tail={reference_columns[-4:]}")
        frames.append(df)

    # Pass 2: recover headerless MPWOD/placeholder-race files using the reference schema.
    for path in deferred_headerless:
        seq, df, kind = read_one_score_file(path, reference_columns=reference_columns)
        if df.empty:
            sys.stderr.write(
                f"[WARN] merge_score_files: skipping headerless scorefile without recoverable schema: {path}\n"
            )
            continue
        if sequence_line == "" and seq:
            sequence_line = seq
        frames.append(df)
        _dbg(f"recovered headerless {path}: nrows={len(df)}")

    if skipped["placeholder"] or skipped["empty"]:
        sys.stderr.write(
            f"[INFO] merge_score_files: skipped placeholders={skipped['placeholder']} "
            f"empty={skipped['empty']} unknown={skipped['unknown']}; "
            f"recovered_headerless={len(deferred_headerless) if reference_columns else 0}\n"
        )

    if not frames:
        # All inputs were empty / placeholders (e.g. Rosetta filter failures).
        sys.stderr.write("No data read from any input file; writing empty placeholder scorefile.\n")
        with open(out_path, "w") as outf:
            outf.write("SEQUENCE\n")
            outf.write("SCORE\n")
        sys.exit(0)

    merged = pd.concat(frames, axis=0, ignore_index=True, sort=False)
    merged = merged.fillna("")

    # Ensure a single PTMPredictionMetric column for downstream analysis
    if "PTMPredictionMetric" not in merged.columns:
        ptm_cols = [c for c in merged.columns if re.match(r"PTMPredictionMetric", str(c))]
        if ptm_cols:
            merged = merged.rename(columns={ptm_cols[0]: "PTMPredictionMetric"})

    # Final guard against phantom SCORE column from bare placeholder headers.
    if "SCORE" in merged.columns:
        sys.stderr.write(
            "[WARN] merge_score_files: dropping phantom 'SCORE' column from merge "
            "(usually SEQUENCE/SCORE placeholder mixed with decoy rows).\n"
        )
        merged = merged.drop(columns=["SCORE"])

    with open(out_path, "w") as outf:
        outf.write(sequence_line + "\n")
        outf.write(" ".join(str(c) for c in merged.columns) + "\n")
        for _, row in merged.iterrows():
            outf.write(" ".join(str(v) for v in row) + "\n")


if __name__ == "__main__":
    main()

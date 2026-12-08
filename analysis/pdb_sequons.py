"""Shared PDB chain sequence + native N-X-S/T sequon detection.

Used by the run launcher API and interactive report builder so classic /
enhanced sequon logic stays identical.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Tuple

_AROMATIC = frozenset({"PHE", "TYR", "TRP", "HIS"})


def chain_residue_sequence(pdb_path: Path, chain_id: str) -> List[Tuple[int, str]]:
    """Ordered unique (resi, resname) for a chain (ATOM/HETATM)."""
    chain = (chain_id or "A").strip() or "A"
    ordered: List[Tuple[int, str]] = []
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
    """Classic N–X–S/T (+ optional enhanced aromatic) Asn starts."""
    residues = chain_residue_sequence(pdb_path, chain_id)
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

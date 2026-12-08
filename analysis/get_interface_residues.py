#!/usr/bin/env python3
"""
Interface Residue Identifier (PyRosetta)
======================================

Computes interface residues on a *target chain* against one or more *partner chains*
using PyRosetta's InterGroupInterfaceByVectorSelector.

This is used by the GLASS pipeline to support `exclude_positions = interface_XY,...`
in config.ini, allowing exclusion of residues at a chain interface.

Usage:
    python analysis/get_interface_residues.py --pdb <pdb_file> --chain <A> --partners <HL> [--debug]

Output:
    One PDB residue number per line (stdout). Warnings/debug to stderr.

Notes:
    - Requires PyRosetta.
    - Residues are reported in PDB numbering for the specified target chain.
"""

from __future__ import annotations

import argparse
import sys
from typing import List, Optional


def get_interface_residues(
    pdb_file: str,
    chain_id: str,
    partners: str,
    *,
    neighbor_distance: float = 8.0,
    debug: bool = False,
) -> List[int]:
    """
    Return sorted unique PDB residue numbers on ``chain_id`` that sit at (or near)
    the interface with ``partners`` (concatenated chain IDs, e.g. ``HL``).
    """
    chain = (chain_id or "").strip()
    partners = (partners or "").strip()
    if len(chain) != 1:
        raise ValueError(f"--chain must be a single character, got: {chain_id!r}")
    if not partners:
        raise ValueError("--partners must be non-empty (e.g. 'HL')")

    try:
        import pyrosetta
        from pyrosetta.rosetta.core.select.residue_selector import (
            ChainSelector,
            InterGroupInterfaceByVectorSelector,
            NeighborhoodResidueSelector,
            OrResidueSelector,
            ResidueIndexSelector,
        )
    except Exception as e:
        raise RuntimeError(
            f"PyRosetta is required for interface selection but could not be imported: {e}"
        ) from e

    try:
        # Keep init quiet; allow debugging by printing our own messages.
        pyrosetta.init(silent=True, options="-mute all")
    except Exception as e:
        raise RuntimeError(f"PyRosetta initialization failed: {e}") from e

    try:
        pose = pyrosetta.pose_from_pdb(pdb_file)
    except Exception as e:
        raise RuntimeError(f"Failed to load PDB '{pdb_file}': {e}") from e

    pdb_info = pose.pdb_info()
    total_res = pose.total_residue()
    chains_in_pose = sorted({pdb_info.chain(i) for i in range(1, total_res + 1)})
    if chain not in chains_in_pose:
        raise ValueError(
            f"Target chain '{chain}' not found in PDB. Available: {chains_in_pose}"
        )
    for ch in partners:
        if ch not in chains_in_pose:
            raise ValueError(
                f"Partner chain '{ch}' not found in PDB. Available: {chains_in_pose}"
            )

    target_sel = ChainSelector(chain)
    partner_sel = OrResidueSelector()
    for ch in partners:
        partner_sel.add_residue_selector(ChainSelector(ch))

    iface_sel = InterGroupInterfaceByVectorSelector()
    iface_sel.group1_selector(target_sel)
    iface_sel.group2_selector(partner_sel)

    iface_mask = iface_sel.apply(pose)

    # Expand interface residues by a neighborhood selector (on the pose),
    # then later restrict output to the target chain in PDB numbering.
    # This ensures we also exclude residues within ~8 Å around the interface.
    interface_pose_positions = [i for i, sel in enumerate(iface_mask, start=1) if sel]
    if interface_pose_positions:
        idx_sel = ResidueIndexSelector(",".join(str(i) for i in interface_pose_positions))
        neigh_sel = NeighborhoodResidueSelector()
        neigh_sel.set_focus_selector(idx_sel)
        neigh_sel.set_distance(float(neighbor_distance))
        neigh_sel.set_include_focus_in_subset(True)
        mask = neigh_sel.apply(pose)
    else:
        mask = iface_mask

    out_positions: List[int] = []
    for i, selected in enumerate(mask, start=1):
        if not selected:
            continue
        if pdb_info.chain(i) != chain:
            continue
        out_positions.append(pdb_info.number(i))
        if debug:
            print(
                f"[DEBUG] interface residue: chain={pdb_info.chain(i)} "
                f"pdb={pdb_info.number(i)} name3={pose.residue(i).name3()}",
                file=sys.stderr,
            )

    return sorted(set(out_positions))


def parse_args(argv: Optional[List[str]] = None):
    p = argparse.ArgumentParser(
        description="Print interface residue PDB numbers for a target chain vs partner chains (PyRosetta)."
    )
    p.add_argument("--pdb", required=True, help="Path to input PDB file")
    p.add_argument("--chain", required=True, help="Target chain ID (single character)")
    p.add_argument(
        "--partners",
        required=True,
        help="Partner chain IDs as a string, e.g. 'HL' (no separators)",
    )
    p.add_argument(
        "--neighbor-distance",
        type=float,
        default=8.0,
        help="Also include residues within this distance (Å) of interface residues (default: 8.0)",
    )
    p.add_argument("--debug", action="store_true", help="Enable debug output")
    return p.parse_args(argv)


def main(argv: Optional[List[str]] = None) -> int:
    args = parse_args(argv)
    try:
        positions = get_interface_residues(
            args.pdb,
            args.chain,
            args.partners,
            neighbor_distance=float(args.neighbor_distance),
            debug=bool(args.debug),
        )
    except ValueError as e:
        print(f"Error: {e}", file=sys.stderr)
        return 2
    except RuntimeError as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1

    for pnum in positions:
        print(pnum)
    return 0


if __name__ == "__main__":
    sys.exit(main())

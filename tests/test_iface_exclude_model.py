#!/usr/bin/env python3
"""Parity checks for launcher iface_model.js encode/decode + selection rules."""
from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
JS = REPO / "analysis" / "run_launcher" / "static" / "iface_model.js"


def _run_node(script: str) -> str:
    proc = subprocess.run(
        ["node", "-e", script],
        cwd=str(REPO),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise AssertionError(proc.stderr or proc.stdout or f"exit {proc.returncode}")
    return proc.stdout.strip()


def _load_glass_iface_prelude() -> str:
    """Shared Node bootstrap that loads production iface_model.js."""
    return f"""
        const fs = require('fs');
        const vm = require('vm');
        const ctx = {{ globalThis: {{}}, console }};
        ctx.globalThis = ctx;
        vm.createContext(ctx);
        vm.runInContext(fs.readFileSync({str(JS)!r}, 'utf8'), ctx);
        const GI = ctx.GlassIface;
    """


def test_iface_model_js_exists() -> None:
    assert JS.is_file(), f"missing {JS}"


def test_serialize_always_interface_token_with_overrides() -> None:
    """Overrides must NOT explode interface into numeric excludes."""
    out = _run_node(
        _load_glass_iface_prelude()
        + """
        const s = GI.serializeExcludeField({
          enabled: true,
          partners: 'HL',
          userExcludes: new Set([10]),
          userOther: ['note'],
          preview: new Set([1,2,3,50]),
          overrides: new Set([50]),
        });
        console.log(s);
        """
    )
    assert out == "note,10,interface_HL"
    assert not re.search(r",50(,|$)", "," + out + ",")


def test_parse_roundtrip_user_parts() -> None:
    out = _run_node(
        _load_glass_iface_prelude()
        + """
        const p = GI.parseExcludeField('25, interface_HL, foo, 10');
        const s = GI.serializeExcludeField({
          enabled: true,
          partners: p.interfacePartners.join(''),
          userExcludes: p.userExcludes,
          userOther: p.userOther,
        });
        console.log(JSON.stringify({
          partners: p.interfacePartners,
          excludes: [...p.userExcludes].sort((a,b)=>a-b),
          other: p.userOther,
          serialized: s,
        }));
        """
    )
    assert '"partners":["HL"]' in out
    assert '"excludes":[10,25]' in out
    assert "interface_HL" in out
    assert "foo" in out


def test_apply_drops_non_wt_keeps_override_and_wt() -> None:
    out = _run_node(
        _load_glass_iface_prelude()
        + """
        const iface = {
          enabled: true,
          partners: 'HL',
          preview: new Set([10, 20, 30]),
          overrides: new Set([20]),
          userExcludes: new Set(),
        };
        const selected = new Set([10, 20, 30, 99]);
        const wtSelected = new Set();
        const knownWt = new Set([30]);
        const stats = GI.applyIfaceToSelection(iface, selected, wtSelected, knownWt);
        console.log(JSON.stringify({
          selected: [...selected].sort((a,b)=>a-b),
          wt: [...wtSelected].sort((a,b)=>a-b),
          overrides: [...iface.overrides].sort((a,b)=>a-b),
          stats,
        }));
        """
    )
    # 10 dropped (preview, non-WT, no override); 20 kept (override); 30 kept (WT); 99 kept
    assert '"selected":[20,30,99]' in out
    assert '"wt":[30]' in out
    assert '"dropped":1' in out


def test_toggle_off_strips_interface_token() -> None:
    out = _run_node(
        _load_glass_iface_prelude()
        + """
        const s = GI.serializeExcludeField({
          enabled: false,
          partners: 'HL',
          userExcludes: new Set([7]),
          userOther: [],
        });
        console.log(s);
        """
    )
    assert out == "7"
    assert "interface_" not in out


if __name__ == "__main__":
    tests = [
        test_iface_model_js_exists,
        test_serialize_always_interface_token_with_overrides,
        test_parse_roundtrip_user_parts,
        test_apply_drops_non_wt_keeps_override_and_wt,
        test_toggle_off_strips_interface_token,
    ]
    failed = 0
    for fn in tests:
        try:
            fn()
            print(f"OK  {fn.__name__}")
        except Exception as e:
            failed += 1
            print(f"FAIL {fn.__name__}: {e}", file=sys.stderr)
    sys.exit(1 if failed else 0)

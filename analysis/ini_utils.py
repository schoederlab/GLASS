"""Minimal key=value INI parsing shared by launcher + interactive report."""
from __future__ import annotations

from pathlib import Path
from typing import Dict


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
        key, val = raw.split("=", 1)
        key = key.strip()
        if not key:
            continue
        out[key] = val.split("#", 1)[0].strip()
    return out


def ini_truthy(raw: str, default: bool = False) -> bool:
    v = (raw or "").strip().lower()
    if not v:
        return default
    return v in ("1", "true", "yes", "on")

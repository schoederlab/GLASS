"""Canonical shared viewer/report assets + sync into launcher static / report folders."""
from __future__ import annotations

import os
import sys
from pathlib import Path
from typing import Iterable, List, Tuple

_ANALYSIS = Path(__file__).resolve().parent
SHARED_DIR = _ANALYSIS / "shared"
SHARED_JS = SHARED_DIR / "js"
SHARED_CSS = SHARED_DIR / "css"
SHARED_HTML = SHARED_DIR / "html"

SHARED_GLASS_3D_JS = SHARED_JS / "glass_3dmol.js"
SHARED_INTERACTIVE_JS = SHARED_JS / "interactive_report.js"
SHARED_INTERACTIVE_CSS = SHARED_CSS / "interactive_report.css"
SHARED_INTERACTIVE_HTML = SHARED_HTML / "interactive_report.html"


def sync_shared_asset(src: Path, dest: Path, *, debug: bool = False) -> bool:
    """Copy src → dest if missing or contents differ. Returns True if written."""
    src = Path(src)
    if not src.is_file():
        print(f"[WARN] missing shared asset: {src}", file=sys.stderr)
        return False
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    src_bytes = src.read_bytes()
    try:
        if dest.is_file() and dest.read_bytes() == src_bytes:
            return False
        dest.write_bytes(src_bytes)
        if debug:
            print(f"[DEBUG] synced {src.name} → {dest}", file=sys.stderr)
        return True
    except OSError as e:
        print(f"[WARN] could not sync {src.name} to {dest}: {e}", file=sys.stderr)
        return False


def sync_glass_3dmol_js(dest: Path, *, debug: bool = False) -> bool:
    """Copy shared glass_3dmol.js to dest if missing or contents differ."""
    return sync_shared_asset(SHARED_GLASS_3D_JS, dest, debug=debug)


def sync_interactive_report_assets(
    interactive_dir: Path, *, debug: bool = False
) -> List[str]:
    """
    Sync CSS/JS for an interactive report folder.
    Writes: interactive/js/glass_3dmol.js, interactive/js/interactive_report.js,
            interactive/css/interactive_report.css
    Returns list of basenames that were written.
    """
    root = Path(interactive_dir)
    pairs: Iterable[Tuple[Path, Path]] = (
        (SHARED_GLASS_3D_JS, root / "js" / "glass_3dmol.js"),
        (SHARED_INTERACTIVE_JS, root / "js" / "interactive_report.js"),
        (SHARED_INTERACTIVE_CSS, root / "css" / "interactive_report.css"),
    )
    written: List[str] = []
    for src, dest in pairs:
        if sync_shared_asset(src, dest, debug=debug):
            written.append(src.name)
    return written


def interactive_html_template() -> str:
    """Raw HTML shell with __RUN__/__CHAIN__/__MOTIF__/__DEBUG__/__GLASS_REPORT__ tokens."""
    if not SHARED_INTERACTIVE_HTML.is_file():
        raise FileNotFoundError(f"Missing interactive HTML template: {SHARED_INTERACTIVE_HTML}")
    return SHARED_INTERACTIVE_HTML.read_text(encoding="utf-8")


def launcher_debug_env() -> bool:
    return os.environ.get("GLASS_LAUNCHER_DEBUG", "").strip().lower() in (
        "1",
        "true",
        "yes",
        "on",
    )

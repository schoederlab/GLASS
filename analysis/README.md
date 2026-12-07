# GLASS Analysis Helper Scripts

This directory contains modular analysis scripts for glycan masking and PTM (Post-Translational Modification) analysis.

## Scripts Overview

### Main Script
- **`main_analysis.py`** - Main entry point that combines both glycan and PTM analysis modes

### Core Modules
- **`glycan_analysis.py`** - Utilities for analyzing glycan structures and identifying glycosylation sites
- **`ptm_analysis.py`** - Utilities for analyzing PTM data from Rosetta output files
- **`data_processing.py`** - Utilities for processing score files and data cleaning
- **`plotting_utils.py`** - Utilities for creating plots and visualizations
- **`get_surface_residues.py`** - Surface/boundary layer residue selection (used when `position_ranges` includes layer keywords)

## Usage

### Glycan Analysis Mode
```bash
python main_analysis.py --mode glycan \
    --scorefile results.sc \
    --pdb-file structure.pdb \
    --construct MyProtein \
    --motif NxT \
    --percentage-cutoff 25 \
    --ptm-cutoff 0.5
```

### PTM Analysis Mode
```bash
python main_analysis.py --mode no_glycans \
    --scorefile ptm_scores.sc \
    --chain-id A \
    --pdb-dir ./structures \
    --output-dir ./plots
```

## Dependencies

- pandas >= 1.3.0
- numpy >= 1.21.0
- matplotlib >= 3.5.0
- seaborn >= 0.11.0
- adjustText >= 0.7
- biotite (for structure loading, CA distances, SASA; replaces PyRosetta in analysis)
- biopython >= 1.79

## Features

- **Modular Design**: Clear separation of concerns with dedicated modules
- **Comprehensive Argument Parsing**: All parameters configurable via command line
- **Debug Mode**: Verbose output for troubleshooting
- **Error Handling**: Robust error handling and validation
- **Flexible Output**: Configurable output directory and file naming
- **Wild-type Detection**: Automatic identification of wild-type glycosylation sites
- **Proximity Analysis**: Detection of nearby residues for glycan masking
- **Consensus Scoring**: Grouping and averaging of replicate data
- **Publication-ready Plots**: High-quality plots with proper formatting

## Interactive run launcher (additive)

Localhost UI to pick residues in 3D, overlay a **session** `config.ini` (never writes `config/config.ini`), start full Nextflow, and poll per-position Rosetta stage progress.

```bash
./scripts/serve_run_launcher.sh
# → http://127.0.0.1:8787/
```

Sessions: `results/_launcher_sessions/<stamp>/` (`session_config.ini`, `selection.json`, `run_meta.json`).
Progress via `analysis/run_launcher/progress_api.py` (prefers `results/<run>/.glass/progress.json` from the JSON-only watch sidecar; falls back to live log parsing).

Use **Open interactive analysis** in the launcher UI once analysis CSVs exist: builds the viewer if needed, refreshes the hub, and switches to `/results/interactive_hub/` on the same localhost server. Standalone hub/report scripts below remain available.

DEBUG: `GLASS_LAUNCHER_DEBUG=1` · port: `--port 8787` or `GLASS_LAUNCHER_PORT`

## Interactive HTML report (additive)

Standalone viewer for an **existing** results run (does not change the analysis pipeline).

```bash
# Hub: one server, pick any results run in the browser
./scripts/serve_interactive_hub.sh
./scripts/serve_interactive_hub.sh --build-missing   # also create viewers that are missing
# → http://127.0.0.1:8765/results/interactive_hub/

# Single run only
./scripts/serve_interactive_report.sh --latest
./scripts/serve_interactive_report.sh results/<pdb>_<glycan>_<stamp>

# Build only (no server)
./scripts/build_interactive_report.sh --latest
```

Per-run output: `analysis_results/interactive/`. Hub: `results/interactive_hub/`.
Includes Plotly scatter (PTM vs ΔE), position table, and 3Dmol.js view with PTM site coloring
and toggles for modeled glycans (`Glc`/`Man`) when decoy PDBs are present.

DEBUG: `GLASS_HTML_VIEW_DEBUG=1` · port: `--port 8765` or `GLASS_HTML_PORT`

## Running tests

Unit tests live in `local_run/tests/` and use pytest. From `local_run`:

```bash
pip install pytest   # if not already installed
python -m pytest tests/ -v
```

Or run the quick sanity check from `helper_scripts`: `python test_modules.py` (runs pytest if available, else import/init checks).

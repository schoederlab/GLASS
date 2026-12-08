# Scripts

Helpers used by the GLASS pipeline (Nextflow processes and utilities).

## Pipeline scripts (invoked from `workflows/nextflow/main.nf` or wrappers)

- **run_prepare_positions.sh** – Prepares position files for the workflow. Args: `<positions_dir>` `[debug]`. Writes `positions_preparation_report.txt` next to `positions.txt`.
- **run_one_position.sh** – Per-position Rosetta masking. Default `decoy_output=silent` writes binary `.out` silent files (`-out:pdb false`); set `decoy_output=pdb` for legacy per-decoy PDBs. `initial_relax` remains PDB.
- **extract_improved_pdbs.sh** / **extract_improved_pdbs.py** / **nextflow_extract_improved_pdbs.sh** – From silent + scorefile, extract the **best** decoy per position (highest PTM, then lowest design ΔE) as `*_best.pdb`. Auto-run after GLOBAL_MERGE / postprocess when `decoy_output=silent` and `extract_improved_pdbs=true`. Manual: `./scripts/extract_improved_pdbs.sh results/<run> [--force]`.
- **position_run_audit.sh** – After masking, audits each `out_by_position/<id>/`: counts structures (PDB and/or silent tags), scorefile rows vs `-nstruct`, failure hints from `run.log`. Writes `position_rosetta_run_audit.txt` and `GLASS_position_audit.txt`.
- **glass_watch_rosetta_progress.sh** / **glass_watch_rosetta_progress.py** – Live progress sidecar. Writes `results/<run>/.glass/progress.json` and optionally paints a fixed TTY roster. Structure count = silent tags and/or PDBs (`has_pdb` / `has_structure`). Auto-started by `./run_glass_nextflow.sh` (`GLASS_WATCH_PROGRESS=0` to disable). **Local:** JSON + `/dev/tty` when available. **Slurm:** JSON-only by default (set `GLASS_WATCH_TTY=1` for TTY). Attach later from a login node: `./scripts/glass_watch_rosetta_progress.sh results/<run> --attach`. HPC/NFS: `GLASS_WATCH_INTERVAL=5`–`10`. Hub/API prefer fresh `progress.json`.
- **serve_interactive_hub.sh** / **analysis/build_interactive_hub.py** – One local server with a hub page listing all `results/*/analysis_results` runs; click to open each interactive viewer. `--build-missing` builds viewers that do not exist yet. Not hooked into Nextflow.
- **serve_interactive_report.sh** – Build+serve a **single** results run. `--latest` / `results/<run>` / `--list`.
- **build_interactive_report.sh** / **analysis/build_interactive_report.py** – Build-only path for one run’s viewer (Plotly + 3Dmol). With silent decoys, extracts best PDBs on demand into `models/pos_*.pdb`.
- **serve_run_launcher.sh** / **analysis/run_launcher/** – Interactive localhost launcher (3Dmol residue multi-select, session config overlay, start/stop Nextflow via `run_glass_nextflow.sh local --config`, live progress). **Open interactive analysis** builds/serves the hub under `/results/` on the same server. Never edits `config/config.ini`. Not hooked into Nextflow.
- **run_glycan_masking.sh** – Runs glycan masking for one position. Args: `<pos_file>` `<pdb>` `<config>` `<output_dir>`.
- **merge_score_files.py** – Merges per-position score files into one. Args: `<output_path>` `<input1>` `[input2 ...]`.
- **run_analysis.sh** – Runs the analysis step (calls `helper_scripts/main_analysis.py`). Args: `<config>` `<scorefile>` `<pdb_path>` `<construct>` `<output_marker>` `<out_dir>`.

## Other

- **position_utils.sh** – Position/PDB helpers: `parse_positions`, `get_cysteine_positions`, `check_chain_in_pdb`, `get_sequence_bounds`, `is_terminal_position`, `get_residue_name_at_position`, `is_cysteine`, `find_nglyc_sequon_starts`. Requires `GLASS_ROOT` set to the repository root.

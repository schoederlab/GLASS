# GLASS runtime benchmarks

Controlled config matrices that measure **script compute time** (Rosetta JobDistributor + per-stage durations), not HPC queue / workflow wall time.

## What is measured

| Metric | Source | Use |
|--------|--------|-----|
| `rosetta_seconds` | `jobs attempted in N seconds` in `run_batch*.log` | Primary total Rosetta compute per job |
| Stage columns (`sec_stage_glycan_tree_modeler`, …) | Deltas between ISO-timestamped `BEGIN MOVER` / `BEGIN FILTER` lines | Exact step timing (e.g. GlycanTreeModeler) |
| `nf_realtime_seconds` | Nextflow `-with-trace` `realtime` | Optional cross-check (excludes executor queue) |

Do **not** compare Nextflow workflow wall clock or `duration` (includes queue wait).

Timestamped Rosetta logs are enabled via `GLASS_ROSETTA_LOG_TIMESTAMPS=1` (set automatically by `run_matrix.py`).

## Layout

```text
benchmarks/
  baseline.ini              # shared defaults
  positions_bench.txt       # fixed small position list
  matrices/*.yaml           # three sweep groups
  run_matrix.py             # launch runs
  collect_timings.py        # parse logs → CSV
  summarize_benchmarks.py   # tables + plots
  artifacts/                # manifests, traces, CSVs, plots (gitignored contents)
```

## Matrices (v1 defaults)

1. **glycan_sampler_rounds** — `10, 25, 50, 100, 150` (`nstruct=1`, NAG on)
2. **nstruct** — `1, 5, 10, 25, 50` (`glycan_sampler_rounds=25`, NAG on, `glycan_batch_size=10`)
3. **nag_prescan** — `enable_pre_scan` true vs false (`nstruct=1`, sampler 25)

### Selecting positions / PDB

- Edit [`positions_bench.txt`](positions_bench.txt) — that text becomes `position_ranges` for every cell (supports `surface`, `boundary`, `surface,boundary`, or numeric ranges).
- Edit [`baseline.ini`](baseline.ini) for PDB (`pdb_name`), chain, `initial_relax`, etc.
- Matrix YAML files only sweep their axis; they do not change positions unless you add overrides there.

Default v1 baseline: `Hk6a_E2c3_AR3A_example`, `surface,boundary`, `initial_relax=true` with `initial_relax_nstruct=10`.

## Usage

**Yes — each matrix cell is a full Nextflow GLASS run** via
`./run_glass_nextflow.sh local|slurm` (same workflow as production). Inside one
cell, positions/batches run in parallel under Nextflow’s queue size. **Between
cells**, the harness launches **one after another** (sequential), then runs
collect → summarize.

**Preferred wrapper:**

```bash
# Local (full suite)
./benchmarks/run_benchmarks.sh local --all

# One group only
./benchmarks/run_benchmarks.sh local --group nag_prescan

# HPC / Slurm — identical profile to the main pipeline
./benchmarks/run_benchmarks.sh slurm --all
# or submit the driver job (SBATCH headers in the script; cells use Nextflow slurm):
sbatch benchmarks/run_benchmarks.sh slurm --all

# Dry-run configs only
./benchmarks/run_benchmarks.sh local --all --dry-run

# Re-aggregate after launches already finished
./benchmarks/run_benchmarks.sh local --skip-launch --all
```

Slurm resources for Rosetta tasks still come from `config/nextflow_slurm.ini`
(same as `./run_glass_nextflow.sh slurm`). Override with `GLASS_NEXTFLOW_SLURM_INI`.

Lower-level steps (also usable alone):

```bash
python benchmarks/run_matrix.py --group nag_prescan --profile local
python benchmarks/collect_timings.py --manifest benchmarks/artifacts/manifest.jsonl
python benchmarks/summarize_benchmarks.py --timings benchmarks/artifacts/timings.csv
```

## Outputs

- `benchmarks/artifacts/manifest.jsonl` — one row per launched (or dry-run) config
- `benchmarks/artifacts/<bench_id>/` — Nextflow trace/report, session INI copy
- `benchmarks/artifacts/timings.csv` — per position/batch timings
- `benchmarks/artifacts/summary/` — group CSVs + PNG plots

## DEBUG

- `GLASS_BENCH_DEBUG=1` — verbose runner/collector logs
- `GLASS_MASKING_DEBUG=1` — verbose Rosetta worker (as usual)
- `GLASS_TS_PREFIX_DEBUG=1` — timestamp prefixer startup line

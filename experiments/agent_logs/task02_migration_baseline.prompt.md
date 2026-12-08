# Task 02 — Migrate legacy code, set up environment, reproduce baseline (spec E00)

Read first: `CLAUDE.md` (project rules), `experiments/specs/E00_migration_baseline.md`, `docs/legacy_code_review.md` (§1 inventory, §8 layout + commands), `WORKFLOWS/code-standards.md`, `WORKFLOWS/experiment-execution.md`.
Legacy source root: `../megido-yan` (READ-ONLY; never modify it; never write its path into any file in this repo).

## Part A — repo setup
1. `.gitignore`: replace the current generic one with a focused one that also covers: `.g4env`, `data`, `runs`, `build/`, `*.root`, `*.tmesh`, `*.ply`, `*.npz`, `experiments/logs/`, `experiments/pids/`, `.venv/`, python caches. (`data`, `runs`, `.g4env` are symlinks into /data — keep them as symlinks, do not replace them.)
2. `scripts/g4env.sh`: sourceable script that sets up Geant4 11.4.3 + toolchain from `.g4env` (PATH, the conda activate.d hooks for Geant4 data env vars, compilers CC/CXX), using paths relative to the repo root (resolve via the script's own location). Must work in a non-interactive bash.
3. uv project: `pyproject.toml` (name `megido-muontomography`, requires-python >=3.11, deps actually imported by migrated Python per review §7.1: numpy, scipy, matplotlib, uproot, pillow, plus anything else really imported), `.python-version`, `uv sync`, commit-ready `uv.lock`.
4. Copy code per review §8.1 into: `sim/` (C++ fullchain + macros, production.mac = legacy `mapping/g4geom/sim_run.mac`), `tools/geometry/` (megiddo_geometry.py→build_geometry.py, make_terrain.py→build_terrain.py, run_position.py, make_report.py, 0626/mapping.py→scan_qc.py, g4check/), `tools/analysis/` (analyse_hits.py, claude_megido.py→transmission_ratio.py), `configs/positions/<pos>.json`. Fix imports/paths so everything is repo-relative; remove absolute developer paths. NO physics/logic changes.
5. Data into the `data/` symlink store (not git): `data/geometry/<pos>/` (terrain.tmesh, tunnel.tmesh, detector_bars.csv, pathlength.npz, terrain.cfg — fix absolute paths inside terrain.cfg to relative), `data/reference/<pos>/` (legacy outputs listed in spec), `data/survey/` (RTK csv/shp/prj files, mtl, 0626 report), `data/measured/` (HistsOut*.root, position3/ contents — real detector data, kept for later), `data/docs/` (pptx/pdf site maps, muography_result.png, the legacy report PDFs). Do not copy `test.txt`. Copy the ply meshes too into `data/geometry/<pos>/` (needed later for vis). Write `DATA.md` (committed) listing each data dir, provenance (as "legacy project export, 2026-12-04"), and sha256 of geometry files; verify sha256 of the 5 sw_stairs geometry files equals those in review §8.2.
6. `README.md`: replace the template text with a short project README (purpose, layout, setup: `source scripts/g4env.sh`, `uv sync`, build + baseline commands). Keep template workflow docs untouched elsewhere.

## Part B — build + baseline (spec E00), both positions, sw_stairs_15m_az61 first
- Build `sim` and `g4check` into `build/` with the `.g4env` toolchain (Release).
- Run per spec: production (200k, legacy seeds, `-t 8`), sky reference, analysis, g4check. Run from repo root; outputs into `runs/E00_<pos>/`. Use per-run logs in `experiments/logs/` and PIDs in `experiments/pids/`; nohup for long runs and wait for them to finish (poll sparingly).
- Compare to legacy reference per spec acceptance 2–4 with a small script `tools/analysis/compare_baseline.py` (uv run); write numbers to `runs/E00_<pos>/comparison.json`.
- Append one record per run to `experiments/results.jsonl` (schema in experiment-execution workflow; implementer model id `opencode-go/deepseek-v4.1-flash#high`).
- Write `experiments/reviews/E00_baseline_comparison.md`: table of acceptance checks (value, legacy value, pass/fail), runtimes, output sizes, deviations from legacy, warnings.

## Rules
- Allowed to write: everything in this repo except `CLAUDE.md`, `DECISIONS.md`, `RESEARCH_STATE.md`, `HANDOFF.md`, `EXPERIMENT_MAP.md`, `AGENT_ROUTING.md`, `WORKFLOWS/`, `PROMPTS/`, `docs/legacy_code_review.md`, the spec. Never write outside this repo except via the data/runs symlinks.
- No git add/commit. No physics changes. If an acceptance check fails: stop, record evidence, report — do not "fix" physics.
- At most one recovery retry for build/env errors.

## Report back (<=20 lines)
Files/dirs created; env versions (python, geant4, cmake); per position: exposure, hit rows vs legacy, KS p-values, g4check overlaps/rays + max Δ, runtime, output size; pass/fail per acceptance item; deviations; any blocker.

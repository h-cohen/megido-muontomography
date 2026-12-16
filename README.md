# Muon transmission tomography of Tel Megiddo

Geant4 simulation and analysis of a muon tracker (4 × 23 scintillator bars)
installed in the water-system tunnel beneath Tel Megiddo, Israel. The model
combines a LiDAR-derived hill/tunnel geometry with Geant4 11.4.3 and a
sea-level cosmic-muon generator, and is used to quantify angular and density
resolution and the detection capability for hidden cavities or density
anomalies.

## Quick start

```bash
uv sync                      # Python analysis environment
source scripts/g4env.sh      # Geant4 11.4.3, CMake, gcc 15.3 from .g4env

# Build the Geant4 simulation and the geometry checker
cmake -S sim -B build/sim -DCMAKE_BUILD_TYPE=Release
cmake --build build/sim -j
cmake -S tools/geometry/g4check -B build/g4check -DFULLCHAIN="$PWD/sim"
cmake --build build/g4check -j
```

Run Geant4 from the repository root: `terrain.cfg` resolves `mesh` relative
to the config and its `output` path relative to the working directory.

## Repo map

- `sim/` — Geant4 C++17 application (FTFP_BERT): `megiddo_sim.cc`,
  `include/`, `src/`, `macros/`.
- `tools/` — Python analysis and utilities:
  - `tools/analysis/` — hit/rate/transmission analysis, digitisation,
    calibrated-rate and flux calibration, void detection, experiment analyses.
  - `tools/geometry/` — LiDAR mesh -> Geant4 geometry, `g4check/` overlap and
    ray checks, station rebasing and geometry report.
  - `tools/report/` — status-report builder and `report_config.yaml`.
  - `tools/surrogate/` — fast surrogate model for station response.
  - `tools/survey/` — tunnel/station coverage, flux, opacity and survey tools.
  - `tools/viewer/` — scene-viewer builder, studies and verification.
- `scripts/` — environment and launchers: `run_*.sh` has one launcher per
  experiment (S01, C01, E01–E04, E07; E04 has `run_e04_main.sh` and
  `run_e04_r1.sh`), plus `g4env.sh`, `make_status_report.sh`, `launch_run.sh`.
- `configs/` — detector position JSON (`positions/`), geometry and
  digitisation configs.
- `experiments/` — specs, run ledger `results.jsonl`, reviews, configs, logs
  and agent logs.
- `docs/` — methods, legacy review, generated status report (`status/`) and
  references (`reference/`).
- `reports/` — generated reports, figures and the scene viewer.
- `tests/` — pytest suite.
- `build/` — local CMake build tree (gitignored).
- `WORKFLOWS/` — agent task procedures.
- `PROMPTS/` — reusable focused agent prompts.

## Status report

```bash
bash scripts/make_status_report.sh
```

Writes `docs/status/status_report.html` and `docs/status/status_report.pdf`,
appends a summary to `docs/status/GENERATION_LOG.md`, and reads its table and
figure configuration from `tools/report/report_config.yaml`.

## Viewer

Open `reports/scene_viewer.html` in a browser for the interactive scene and
experiment viewer.

## Where to start (agents)

Read `CLAUDE.md` -> `HANDOFF.md` -> `RESEARCH_STATE.md` -> `EXPERIMENT_MAP.md`
-> `DECISIONS.md`. Data provenance and checksums are in `DATA.md`.

`data/`, `runs/` and `.g4env` are symlinks into `/data` (gitignored) and are
not in Git. Some reference files under `docs/reference/` are private and
gitignored.

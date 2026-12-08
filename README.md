# Muon transmission tomography of Tel Megiddo

Geant4 simulation and analysis of a muon tracker installed in the water-system
tunnel beneath Tel Megiddo (Israel). The aim is to quantify the angular and
density resolution of the detector and its capability to detect hidden
cavities / density anomalies in the tell, as a function of exposure time and
detector position.

The simulation combines a LiDAR-derived surface model (terrain) with the
tunnel cavity and the real 4 × 23 triangular-bar detector, and uses a
sea-level cosmic-muon generator (Guan et al. 2015). Background, method and
known limitations are documented in `RESEARCH_BRIEF.md`,
`RESEARCH_STATE.md` and `docs/legacy_code_review.md`.

## Layout

```
sim/                    Geant4 application (C++17, FTFP_BERT)
  megiddo_sim.cc, include/, src/
  macros/production.mac 200k muons, seeds 12345/67890, cut 1 m
  macros/vis.mac        interactive viewer
tools/geometry/         LiDAR -> Geant4 geometry, validation, reports
  build_geometry.py     OBJ/RTK -> terrain.tmesh, tunnel.tmesh, terrain.cfg,
                        detector_bars.csv, pathlength.npz (needs raw inputs)
  build_terrain.py      mesh/cfg/pathlength library (used by build_geometry)
  g4check/              overlap checks + navigator ray trace (tunnel + bars)
  run_position.py       one-command chain for one detector position
  make_report.py        PDF geometry/simulation report
  scan_qc.py            raw-scan QC / gridding (upstream, optional)
tools/analysis/
  analyse_hits.py       hits -> rate / transmission / opacity maps
  transmission_ratio.py measured-data void search (needs its histogram inputs)
  compare_baseline.py   E00 acceptance checks against the legacy reference
configs/positions/      one JSON per detector position
data/                   symlink into /data: geometry, reference, survey,
                        measured, docs (see DATA.md; not in Git)
runs/                   symlink into /data: experiment outputs (not in Git)
experiments/            specs, run records (results.jsonl), reviews, logs, pids
scripts/g4env.sh        puts Geant4 11.4.3 + toolchain on PATH
```

## Setup

```bash
source scripts/g4env.sh      # Geant4 11.4.3, CMake, gcc 15.3 from .g4env
uv sync                      # numpy, scipy, matplotlib, uproot, pillow
```

`.g4env`, `data/` and `runs/` are symlinks into `/data` (gitignored); do not
replace them with directories.

## Build

```bash
cmake -S sim -B build/sim -DCMAKE_BUILD_TYPE=Release
cmake --build build/sim -j
cmake -S tools/geometry/g4check -B build/g4check -DFULLCHAIN="$PWD/sim"
cmake --build build/g4check -j
```

## Baseline run (spec `experiments/specs/E00_migration_baseline.md`)

Run from the repository root; `<pos>` is `sw_stairs_15m_az61` or
`deepest_floor_az281`.

```bash
POS=sw_stairs_15m_az61
mkdir -p runs/E00_$POS/sim
cp sim/macros/production.mac runs/E00_$POS/sim/run.mac

# 200k muons through the rock
build/sim/megiddo_sim data/geometry/$POS/terrain.cfg runs/E00_$POS/sim/run.mac \
    -t 8 --out runs/E00_$POS/sim/megiddo_rock.root
# open-sky reference (rock -> air)
build/sim/megiddo_sim data/geometry/$POS/terrain.cfg runs/E00_$POS/sim/run.mac \
    -t 8 --sky --emin 0.2 --out runs/E00_$POS/sim/sky.root
# maps
uv run python tools/analysis/analyse_hits.py runs/E00_$POS/sim/megiddo_rock.root \
    --sky runs/E00_$POS/sim/sky.root --paths data/geometry/$POS/pathlength.npz \
    -o runs/E00_$POS/muography_maps.png
# geometry validation (tunnel + 92 bars)
build/g4check/g4check data/geometry/$POS/terrain.cfg runs/E00_$POS/rays_g4.csv
# acceptance comparison against data/reference/$POS/
uv run python tools/analysis/compare_baseline.py --pos $POS
```

The detector position is set in `configs/positions/<pos>.json`; regenerating
the geometry from scratch additionally needs the raw LiDAR scan and
`parameters.data`, which are not in this repository (see `DATA.md`).

## Conventions

Frame: detector envelope centre at (0,0,0), X east, Y north, Z up, metres;
azimuth clockwise from north, zenith from vertical. Geant4 runs must be
started from the repository root because `terrain.cfg`'s `output` path is
relative to the working directory while `mesh` is relative to the config.

## Working agreements

`CLAUDE.md` holds the always-loaded project rules; `WORKFLOWS/` the task
procedures. Paper numbers must trace to records in
`experiments/results.jsonl`.

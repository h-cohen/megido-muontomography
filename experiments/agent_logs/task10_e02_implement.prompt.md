# Task 10 — E02: implement generator fix + void option + detection analysis; run pilots (NOT full runs)

## Read first
- `CLAUDE.md`
- `experiments/specs/E02_void_resolution.md` (the contract; follow it exactly)
- `experiments/reviews/E01_r2.md` (defocusing blocker)
- `experiments/reviews/E01_results.md`
- `experiments/reviews/E01_implementation_notes.md` (build/run commands)
- `configs/geometry/sw_stairs_15m_az61_full.cfg`
- `sim/src/{DetectorConstruction,PrimaryGeneratorAction,Actions}.cc`
- `tools/analysis/{digitise_reco,e01_maps,transmission_ratio}.py`
- `configs/digitisation/position3_v1.yaml`

Before starting, check the load with `uptime`; other users share this machine. Use ≤ 32 threads.

## Implement
### 1. sim: `outside_air_material`
- New cfg key. Default: the current behaviour.
- `G4_Galactic` makes the world and above-terrain air vacuum.
- The tunnel interior and the detector envelope stay air.

### 2. sim: optional void
New cfg keys:
- `void_shape` (none | box)
- `void_size_m` (cube edge)
- `void_center_m` (x y z in the sim frame)
- `void_rot_deg` (about the vertical; use the detector azimuth so faces align)
- `void_material` (default G4_AIR)

Requirements:
- Place the void as a daughter of the rock/terrain volume.
- Check that it lies fully inside the rock with ≥ 1 m cover.
- Overlap check.
- g4check ray through the void centre: rock length reduced by exactly L.
- Compute the void centre = half the vertical rock overburden above the detector-top centre, from the meshes. Record the number.

### 3. Rebuild `build/sim`
- E00/E01 defaults must reproduce. Smoke-test a small legacy-mode run against the E00 summary exposure.

### 4. Stage 0 pilots (spec §Stage 0)
- (b) Disk-radius scan r ∈ {0.5, 1, 2, 3} m: vacuum outside, tunnel on, equal exposure.
- (c) Sky validation vs the straight-line geometric expectation.
- Rock rate vs the analytic prediction per bin, before vs after the fix.
- Choose r per the spec rule and justify it.

### 5. Stage 1 pilots (paired)
- Reference plus L = 2.0 m and L = 0.3 m, same seeds, θ_cut per spec, modest N.
- Verify pairing (fraction of identical events away from the void).
- Measure throughput (events/s/thread) and the template excess.
- Estimate N for the full runs to meet the spec MC target, plus the total wall time and disk at ≤ 48 threads.

### 6. `tools/analysis/void_detection.py` (spec §Method, all of 1–6)
**Inputs:** reference and void track files (`digitise_reco` outputs) plus exposures.
**Outputs to an out dir:**
- templates (npz)
- Z_A(T, L, σ_sys)
- blind scan with toy-calibrated global p
- T_det tables (targeted/blind, 50% and 90% power)
- localisation error
- figures
- JSON meta (all definitions)

**Tests** (`tests/test_void_detection.py`, synthetic inputs):
- Asimov formula vs toys
- uniform null p-values
- scan finds an injected excess
- Z monotonic in T

All tests pass, including the existing ones.

### 7. Full-run driver
- Write `scripts/run_e02.sh` (do NOT launch it): Stage 1 reference plus six sizes, paired seeds, isolated configs/logs/PIDs, single-line records to `experiments/results.jsonl` via flock (same pattern as `scripts/run_e01.sh`).
- Run the analysis on the pilots, end to end.

### Write-up
Write `experiments/reviews/E02_implementation_notes.md` with:
- changes (file:line)
- exact pilot commands
- stage-0 table (r vs rate ± stat; sky vs geometric; loss before/after)
- pairing fraction
- pilot templates and Z numbers
- full-run N/time/disk estimate
- open issues

## Rules
- Outputs only via `runs/` (symlink to /data).
- Do not touch `runs/E01_*` or `runs/E00_*` (read-only).
- Do not edit state files, specs, DECISIONS, or the viewer.
- No git. No subagents. No tuning to measured data.

## Report back (≤ 20 lines)
- stage-0 verdict and chosen disk r
- pairing fraction
- pilot excess and Z for L = 2.0 and 0.3 m
- full-run estimate
- test status
- blockers

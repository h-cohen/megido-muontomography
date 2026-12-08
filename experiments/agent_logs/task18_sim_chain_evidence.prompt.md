# Task 18 — Evidence report: the full simulation chain, from event generation to detection (read-only)

## Purpose
The PI is writing a one-page methods document for the repo. The repo's stated goal: analyse the REAL detector data using Geant4 simulation events, normalised to the CALIBRATED flux. Report exactly what the code does today, with file:line for every claim. Report it; do not fix it. Flag any gap between the code and that goal.

## Read
- `CLAUDE.md`, `DATA.md`, `DECISIONS.md`
- `docs/measured_data_characterization.md`
- `experiments/specs/E01*`, `experiments/specs/E02_void_resolution.md`
- `experiments/reviews/E01*`, `experiments/reviews/E02_implementation_notes.md`, `experiments/reviews/E02_r2.md`
- `sim/src/*`, `sim/include/*`, `configs/`
- `tools/analysis/`, `scripts/run_e02.sh`

Read-only: no edits, no runs, no git, no subagents. A short Python run that reads existing JSON/ROOT outputs is OK, ≤ 4 threads.

## Answer each item with numbers, units and file:line. Write "NOT IMPLEMENTED" or "UNKNOWN" where applicable.

1. **Primary generation.**
   - Flux model: the formula and its parameters, the energy range and the θ range, and the sampling method (accept/reject? weights?).
   - Charge ratio, and μ+/μ− handling.
   - Generation surface: disk centre, radius and height. Projection along the direction.
   - `gen_radius` 350 m: what it is.
   - The `gen_disk_center` option.
   - Seeds.
2. **Exposure normalisation.**
   - How N generated events convert to live time T. Give the formula, and the integrated flux over the generation area and solid angle.
   - Where the ±5% normalisation systematic comes from.
3. **Calibration.**
   - What measured data exist (`data/`, detector runs, the sw_stairs position): exposure, number of tracks, angular bins.
   - What is calibrated (absolute flux normalisation? angular shape? rock density? efficiency?), how, and the fitted values ± uncertainty: r0, the 6% figure, CSDA, sky residual.
   - Are the calibration results APPLIED to the simulation or analysis today? Where: a scale factor, per-bin weights, or not at all? Specifically: is the E02 reference map in "calibrated flux" units, or raw generator units?
4. **Geant4.**
   - Version, physics list, production cuts, step limits, threading.
   - World size and materials: rock (composition, density, source of the density), the tunnel and envelope air, and the outside-air material (G4_Galactic).
   - Magnetic field, if any.
5. **Geometry.**
   - LiDAR terrain and tunnel meshes: files, checksums or provenance, the tessellation method, the extent, and the CRS/origin.
   - The detector placement (sw_stairs): position and azimuth.
6. **Void.**
   - Shape, material, centre (x, y, z), overburden, rotation, sizes, and how the placement was chosen (`runs/E02_void_centre.json`).
   - The overlap check, and the g4check chord validation.
7. **Detector and reconstruction.**
   - Layers, bars, dimensions, material.
   - Digitisation (thresholds, efficiency, timing).
   - Hit → track reconstruction, the tan-angle variables, resolution, and the acceptance cuts.
   - What is stored in the ntuple.
8. **Analysis chain to the observable.**
   - Binning, the reference/null map, how sim is compared to the measured map, and the paired-run design.
   - Where real detector data enter (E01?).
9. **Gaps** versus the goal "analyse real data with G4 events w.r.t. the calibrated flux". Each gap: one line, plus the minimal fix.

## Output
Write `docs/sim_chain_evidence.md`: tables are fine, ≤ 250 lines, every claim with file:line or a run path.

Reply in ≤ 15 lines: the headline facts, and the gaps list.

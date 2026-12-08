# Task 29 — E03: implement the sim extensions + plan (do NOT launch full runs)

## Read first
- `CLAUDE.md`
- `WORKFLOWS/code-standards.md`
- `experiments/specs/E03_location_scan.md` (your spec)
- `experiments/reviews/S01_r1.md` (generator-edge findings)
- `docs/sim_chain_evidence.md` §1, §6
- `sim/src/{PrimaryGeneratorAction,DetectorConstruction,Actions,MuonFlux}.cc`
- `sim/megiddo_sim.cc`

## IMPORTANT: Geant4 S01 anchor runs are in progress, using the existing sim binary
- Build ONLY in a separate build directory, e.g. `sim/build_e03/`.
- Never overwrite, relink or delete the binary or build dir that the running S01/E02 drivers use. Check which it is from `scripts/run_s01.sh` and `ps -eo pid,args`.
- ≤ 8 threads for building and tests.

## Implement
1. **Angular-window generator.** cfg/CLI keys for the window: θ ∈ [θ1, θ2] and φ ∈ [φ1, φ2] in the site frame, or a cone around a direction with a half-angle; choose the form and document it.
   - Sample the Guan flux restricted to the window (tabulated CDF, as now).
   - Exposure = N / (Φ_window · A_disk), with Φ_window integrated exactly.
   - Write the window and Φ_window to the summary and the ntuple metadata.
   - With the default (no window), the output must be **bit-identical** to the current sim (verify with a seed-fixed short run).
2. **Non-cubic, rotated voids.** `void_size_xyz_m` and `void_rot_deg` (about z; optionally a full Euler angle set). Keep the cover/overlap checks for all 8 corners, and extend the g4check chord fan to boxes. The default stays bit-identical.
3. **Tests.**
   - The window normalisation: a short run's exposure-normalised rate in the window equals the full-sky run restricted to the same window, within stat.
   - The nested-window check machinery.
   - g4check for a 1 × 1 × 6 box and a rotated box.

## Plan (dry-run only)
- `scripts/run_e03.sh`: the θ ≤ 60° null (size by the spec's ≥ 50 tracks per 3° bin out to tan θ = 1.5; report where that is unreachable) and the 4 anchors (α = 30°/50° × up-slope/cross-slope, L = 3 m, D = 0.5) with their paired references and window margins per the spec, plus the nested-window variant.
  - Compute the void centres with the cover checks, from the E06 ray tracer.
  - Give N, hours at 32 threads, and GB, and check them against the cap (≤ 30 h, ≤ 20 GB).
  - Records must use the correct schema (avoid the E02 `KeyError` bug).
  - Pilot ≤ 15 min at ≤ 8 threads to measure cost per event per configuration.
- Write `experiments/reviews/E03_implementation_notes.md`: what changed (file:line), the bit-identity evidence, the tests, the plan and the pilot timing.

## Rules
- Do not edit the specs, the state files or `tools/viewer`. Do not launch the full runs.
- Every command < 90 s, or nohup + polling. Never use `pkill -f`/`pgrep -f`. No git. No subagents.

## Report (≤ 15 lines)
- the changes
- the bit-identity check
- the tests
- the run plan (N, h, GB)
- the cover-check results for the anchors
- issues

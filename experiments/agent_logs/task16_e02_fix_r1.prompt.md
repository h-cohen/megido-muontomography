# Task 16 — E02: fix review r1 issues, finalise the full-run plan (do NOT launch)

## Read first
- `CLAUDE.md`
- `experiments/reviews/E02_r1.md` (fix ALL issues 1–7 and adopt its recommendations)
- `experiments/specs/E02_void_resolution.md` (+ Amendment A)
- `experiments/reviews/E02_implementation_notes.md`

PI decisions (adopt as given):
- **Generator for the full scan.** Use the standard generator: disk r = 2 m on the detector, vacuum outside, θ ≤ 17°.
  - One paired reference plus six void runs (L = 2.0, 1.5, 1.0, 0.7, 0.5, 0.3), all with the same seeds, so each void run is an event-identical prefix of the reference.
  - Size N so the L = 0.3 window-flip MC error is ≤ 20% (reviewer estimate: ~1.2e7 events total, ~12 h). Cap: ≤ 30 h at ≤ 48 threads, ≤ 50 GB.
  - Keep the targeted generator code and pilots as a documented negative result. Do not use them in the scan.
- **Full-acceptance null reference.** Extend `runs/E02_amendA/fullacc_ref` (1.2e6) with 1.8e6 more events using different, recorded seeds, for 3e6 total. Put this in the driver.
- **Null map in blind toys.** Use a smoothed or fitted null map. Choose a method (e.g. a 2D fit in opacity or a kernel smooth). Validate it: residual pulls, and no bias in toy p-values. Propagate its MC error.
- **KS uniformity of null p-values.** Make it gating. Blind T_det is reported only where it passes; elsewhere it reads "not calibrated".
- **Binning.** 3° tan bins re-centred so tan θ = 0 is a bin centre (odd bin count); 1.5° as secondary.
- **Windows.**
  - Templates and `mc_limited`: a fixed a-priori symmetric 3×3 central window, plus a 5×5 spill check.
  - Targeted Z_A: full-map matched filter.
  - Blind windows: {1, 2, 4, 8}.
- **Template MC error.** Include it in the blind power toys and in `targeted_score` (r1 #3).
- **`run_e02.sh`.** Correct the provenance: no hard-coded `margin_m` (r1 #4). Every record must carry the actual parameters.
- **g4check (r1 #6).**
  - Honour `outside_air_material`.
  - Make the −L chord check automatic over a fan of rays through the void (not one manual ray).
  - Fix the cover-sample count or the notes claim.
- **Systematic floor (r1 #7).** Add a few-% systematic floor row (sky residual + CSDA amplitude) to the T_det table, and state it in the meta.

## Then
- Re-run the analysis on the existing pilots with the new binning/windows/null map, to show the pipeline works end to end.
- Tests: add and update tests for the smoothing, the gating KS, and the re-centred bins. All tests pass.
- Dry-run `scripts/run_e02.sh`: print the plan, N per run, threads, wall-time and disk estimate. Do NOT launch.
- Append a section "r1 fixes" to `experiments/reviews/E02_implementation_notes.md` (issue → fix, file:line, evidence).

## Rules
- Outputs only under `runs/E02_*`. Existing runs are read-only, except that the fullacc extension writes to a new dir.
- Do not edit specs, state files, reviews by others, or `tools/viewer` (another agent is editing it).
- Use ≤ 8 threads, and do not start Geant4 runs over 15 min. The full scan is not yours to launch.
- No git. No subagents.

## Report back (≤ 15 lines)
- each fix
- the dry-run plan
- re-analysis headline
- tests

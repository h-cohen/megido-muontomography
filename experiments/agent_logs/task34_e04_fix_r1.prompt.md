# Task 34 — E04: fix review r1 (blocker: the GRF projection index order) and re-run

## Read
- `CLAUDE.md`
- `experiments/reviews/E04_r1.md` (fix ALL issues; the blocker first)
- `experiments/specs/E04_robust_detection.md`
- `experiments/reviews/E04_results.md`
- `tools/analysis/systematics_model.py`, `robust_detection.py`, `e04_*`

## Do
1. **Blocker.** Fix the flatten-order mismatch in `StationGeometry.project` / `ray_bundle_matrix` (the matrix uses `ix + nx(iy + ny·iz)`, while the flatten is C-order).
   - Add regression tests:
     - the projected rms vs the analytic `ρ√(2Lℓ√(π/2))·|g|/X`;
     - a per-bin direct line-integral check.
   - Regenerate the `grf_ell*` towers and GP covariances.
2. Apply all the other r1 fixes:
   - the KS/stop-criteria corrections (the d5l3 (b)/(b′) failures at 30 d);
   - the single-method (b′) rows;
   - covariance truncation at 99.9%, plus the #5 residual covariance; then re-check the threshold stability before quoting any T > 1 yr;
   - remove the misdiagnosed "20% opacity" caveat (r1 Q4: per-bin agreement ≤ 1%);
   - the minor items.
3. Re-run the full scenario grid at the E02 location.
   - Keep the registration discipline: re-register (c) from null toys only if its inputs changed, with a new timestamped file. Do not overwrite the old one.
   - Re-issue `E04_results.md` (≤ 150 lines), including the window study from r1 Q3. Its conclusion: widening the window doesn't buy reach; the levers are external constraints on the norm/spectral/density block, and multiple stations.
   - Update the figures and the records.

## Rules
- CPU ≤ 16 threads; nohup for long jobs; every command < 90 s.
- NEVER use `pkill -f` or `pgrep -f` (not even for reading PIDs; use `ps -eo pid,args`).
- The Geant4 runs S01/E03 are active: do not touch them.
- Outputs under `runs/E04_*`; keep the old dirs and suffix the new ones `_r1`.
- No edits to `sim/`, the specs, the state files or the viewer. No git. No subagents.

## Report (≤ 12 lines)
- the corrected projected-inhomogeneity amplitude
- the new L_min table per (δ, ℓ) at 30 d / 90 d / 1 yr (adopted method)
- which scenarios still allow blind detection
- the calibration status
- the remaining issues

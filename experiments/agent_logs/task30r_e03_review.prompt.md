# Review E03 before its Geant4 runs (round 1 of max 2) — independent reviewer

Follow `WORKFLOWS/experiment-review.md`. Do not edit code, and do not run Geant4. Short checks on existing outputs are fine (≤ 4 threads; the S01 Geant4 runs are active, do not touch them).

## Inputs
- `experiments/specs/E03_location_scan.md`
- `experiments/reviews/E03_implementation_notes.md`
- the sim diffs it cites in `sim/src/*`
- `tools/surrogate/` (incl. `window.py`), `tools/analysis/e03_plan.py`, `e03_pilot_check.py`
- `scripts/run_e03.sh`
- `experiments/reviews/S01_r1.md`, `experiments/reviews/S01_notes.md` §10
- pilot outputs under `runs/E03_*`

## Check
1. **The angular-window generator.** Is the exposure normalisation exact? Is the bit-identity evidence adequate? Are the window margins (S01-r1 edge effect) applied correctly in the analysed-region definition? Does the nested-window test have the power to detect an edge bias?
2. **The non-cubic and rotated voids.** Rotation convention, cover checks, and the g4check evidence.
3. **The plan.** The null60 is 3e6 (6.8 h). The a30-cross pair is 2.3e6 each, giving σ_tpl ≈ 0.40; the nested pair is 0.2e6; 28.9 h in total. α = 50° is infeasible.
   - Is one α = 30° anchor at σ ≈ 0.4 decision-relevant?
   - Would a larger void (L = 4 m, or an elongated void along the line of sight), or a different α, give a decisive surrogate test off-axis within ≤ 30 h?
   - Is the θ ≤ 60° null sized correctly for S(X) beyond 106 m.w.e., given that detection is unreachable beyond tan θ ≈ 1.02 for a horizontal detector?
   - Recommend the minimal run list that decides "surrogate valid off-axis (α ≤ 30–40°)".
4. **Scope of the atlas.**
   - Agree or disagree: the single horizontal station's atlas should be limited to tan θ ≲ 1 (α ≲ 45°), with larger α deferred to tilted stations (Part 2).
   - Does the surrogate need S(X) beyond 106 m.w.e. for α ≤ 45° anywhere around sw_stairs? Use the E06 opacity maps.
5. Anything that would invalidate the E03 runs.

## Output
Write `experiments/reviews/E03_r1.md`.

Reply in ≤ 15 lines:
- `VERDICT: APPROVE` or `VERDICT: CHANGES_REQUIRED`
- the recommended run list (N, hours)
- the atlas scope
- the blocking issues

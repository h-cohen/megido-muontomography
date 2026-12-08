# Task 51 — E03 atlas: apply review r1 fixes

## Read
- `CLAUDE.md`, `experiments/reviews/E03_atlas_r1.md` (all required fixes), `experiments/reviews/E03_results.md`, your atlas code and `runs/E03_atlas/`.

## Do
1. (blocker) Rewrite E03_results §4 and issue 1 per r1: the Q2 gap is a (b′) linearisation floor on a steeper map (pose columns ∇ln b; nonlinear toy remaps outside the linear nuisance span), NOT a null-shape problem. The surrogate r⁰ stays the reference (E07 Amendment A). The E02-null branch is the optimistic one. Quote the controlled tests (4.07 / 3.68 / 3.56 / linear 3.56 vs 3.44).
2. (major) Q2 thresholds at p = 0.00135: raise to N ≥ 2×10⁴ toys for the representative subset (or as many as fit in ≤ 4 h at ≤ 8 threads, nice 10, nohup + polling), and give bootstrap intervals on the threshold and on L_min. Update the csv (new columns for intervals; keep the schema documented) and the records.
3. (minor) Name the ±0.47 S01-era scale and mark the L ≤ 1.0 E02 cross-check inconclusive; fix the NaN in the q3 record; wording "30–58 %", "L_min".
4. Add a `viewer_safe` boolean column per row, per r1: true for Q1 at α ≤ 30°, Q3 (LOS wall + σ_α), rate/acceptance vs α; false for Q2 blind reach, α ≥ 40° cells, D = 0.25 blind power, L ≤ 0.5 cross-check. Document it in the schema.
5. Append a "r1 fixes" section to E03_results.md (keep ≤ 140 lines total).

## Rules
≤ 8 threads, nice 10 (E07 Geant4 active). Every command < 90 s or nohup + polling. Never use `pkill -f`/`pgrep -f`. No edits to `sim/`, specs, state files, viewer. No git. No subagents.

## Report (≤ 8 lines)
the new thresholds ± intervals and Q2 L_min (zenith / 30°) with intervals; viewer_safe counts; issues.

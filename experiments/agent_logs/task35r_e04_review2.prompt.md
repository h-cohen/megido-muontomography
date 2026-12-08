# Review E04 r1 fixes (round 2 of max 2, final) — independent reviewer

Follow `WORKFLOWS/experiment-review.md`. No code edits, no Geant4. Short checks are fine (≤ 8 threads; the Geant4 runs are active, do not touch them).

## Inputs
- `experiments/reviews/E04_r1.md`
- the re-issued `experiments/reviews/E04_results.md`
- `tools/analysis/systematics_model.py`, `robust_detection.py`, `e04_*`, and their tests
- `runs/E04_*_r1`

## Check
1. Is every r1 issue resolved? Give file:line evidence. Especially the projection fix and its regression tests.
2. **Non-monotonic blind power in T** for (b′) (δ = 3%, ℓ = 3 m, L = 2 m: 0.03 → 0.37 → 0.01 at 30 d → 90 d → 1 yr), and the threshold rising beyond ~1 yr.
   - Is this a genuine property of a systematics-limited, look-elsewhere-calibrated scan, or a defect (covariance truncation, rank deficiency, toy noise)?
   - Is it acceptable to quote L_min only up to 1 yr?
3. **Physics plausibility.** Blind detection survives for ℓ = 10 m even at δ = 5% (smooth, low-rank inhomogeneity is separable from a local void), but is killed at ℓ ≤ 3 m for δ ≥ 3%. Is this consistent with the projected amplitudes and the GP ranks (488/201/28)?
4. **Go/no-go.** Can these numbers go into the atlas/viewer as "PROVISIONAL (systematics model)", with the caveats listed? List any wording that must change.

## Output
Write `experiments/reviews/E04_r2.md`.

Reply in ≤ 10 lines:
- `VERDICT: APPROVE` or `VERDICT: CHANGES_REQUIRED`
- the answers to 2–4

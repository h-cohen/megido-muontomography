# Review S01 before the step-3 Geant4 anchor runs (round 1 of max 2) — independent reviewer

Follow `WORKFLOWS/experiment-review.md`. Do not edit code, and do not run Geant4. Short Python checks on existing outputs are fine (≤ 8 threads).

## Inputs
- `experiments/specs/S01_surrogate.md`
- `experiments/reviews/S01_notes.md`
- `tools/surrogate/`, `tests/test_surrogate.py`
- `runs/S01_validation/`, `reports/figures/S01_*.png`
- `scripts/run_s01.sh`, `experiments/configs/S01_geom_*`
- `experiments/reviews/E02_results.md`
- `docs/reference/cafeteria_two_view_METHOD.md` §6 (aperture)

## Check
1. **Null closure.**
   - The 3e6 null passes (p = 0.048, ratio 1.008), but the E02 reference (θ ≤ 17° generator) shows a ~7% θ-dependent normalisation residual (χ²/dof 2.1).
   - PI hypothesis: an edge effect of the θ ≤ 17° generation cut. Reco bins near the cut lose tracks that scatter or are mis-reconstructed in from θ > 17°. Test this, e.g. with the residual vs distance to the cut, or by comparing with the θ ≤ 40° null in the same bins.
   - If confirmed, it constrains the margin that E03's angular-window generator needs, and which reference bins are usable.
   - Is the surrogate itself sound, or does the residual expose a defect in S(X), K or the aperture?
2. **Amplitude test.** a = 1.46 ± 0.47 across the six sizes (the per-L values are all within 1σ of 1).
   - Is the flip covariance (moves as −1/+1) correct?
   - Is σ_a a lower bound because the runs are nested, as claimed?
   - Does this support using the surrogate for the E03 dense grid?
3. **S(X) constraint** (effective log error 0.56; CSDA χ²/dof 7). Is the survival curve adequately determined over the X range of E03 (up to θ ≈ 60°, longer paths)? What extra Geant4 null coverage is needed (e.g. a θ ≤ 60° null)?
4. **The step-3 plan.**
   - New reference 4.5e6 + L4 3.5e6 + L3 4.5e6 + a chimney 3.0e6: 15.5e6 events, 17.5 h.
   - Is it the minimum that decides "surrogate accepted / scale-calibrated / rejected"?
   - Is the 15% window target right?
   - Should the chimney (which needs a non-cubic void in the sim) be kept or dropped?
   - Would a θ ≤ 60° null be more valuable for E03 than one of the anchors?
5. Anything else that would invalidate the use of S01 for the atlas.

## Output
Write `experiments/reviews/S01_r1.md`.

Reply in ≤ 15 lines:
- `VERDICT: APPROVE` or `VERDICT: CHANGES_REQUIRED`
- the verdict on the 7% hypothesis
- the recommended step-3 run list, with N and hours

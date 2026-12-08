# Review E02 r1 fixes (round 2 of max 2, FINAL gate before the full scan) — independent reviewer

Follow `WORKFLOWS/experiment-review.md`. Do not edit code, and do not run Geant4. Short Python checks on existing outputs are allowed.

## Inputs
- `experiments/reviews/E02_r1.md` (your round-1 issues)
- `experiments/reviews/E02_implementation_notes.md`, section "r1 fixes"
- `tools/analysis/void_detection.py`
- `tests/test_void_detection.py`
- `scripts/run_e02.sh`
- `runs/E02_plan_dryrun.txt`
- `runs/E02_g4check/void_chord.json`
- `runs/E02_analysis_r1*`
- `tools/geometry/g4check/`

## Check
1. **r1 issues 1–7.** Is each one resolved? Give evidence as file:line.
2. **PI concern: is the blind sensitivity limited by compute rather than physics?** The notes say that blind T_det is "not reached" because the 1.2e6 null map's own MC error dominates the blind Z.
   - In a real analysis the reference model is a simulation that can be made arbitrarily precise. Its uncertainty is the modelling systematic σ_sys (density, LiDAR, calibration), not our MC noise.
   - Should the blind sensitivity then use the smoothed null as a known expectation, with σ_sys as the model uncertainty? The MC error of the null would be reported separately, as a check that the MC is sufficient.
   - Or is propagating the MC error required for validity?
   - Recommend the correct treatment. Is 3e6 events with σ = 2-bin smoothing sufficient for it?
3. **Smoothing.** Could the Gaussian kernel (σ = 2 bins) bias the null near steep opacity gradients (terrain edges, the tunnel)? Pulls are rms 0.79, mean −0.09. Is that acceptable, and what does rms < 1 imply?
4. **KS gate.** Is the change from a one-sample to a two-sample KS sound, and is "not calibrated" applied correctly?
5. **Run plan.**
   - Is the paired prefix design correct (void runs are seed-identical prefixes of the reference)?
   - Are 13.5e6 events / 11 h at 48 threads sufficient for the 20% target at L = 0.3?
   - Are the records and provenance complete?
6. Anything that would invalidate the full scan.

## Output
Write `experiments/reviews/E02_r2.md`.

Reply in ≤ 15 lines:
- `VERDICT: APPROVE` or `VERDICT: CHANGES_REQUIRED`. Remaining issues may be marked fixable post-run (analysis-only) vs blocking (affects the runs).
- your answer to the PI concern (item 2)

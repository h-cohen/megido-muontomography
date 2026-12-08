# Task 23 — C01: test the slope-scale hypothesis (a short, decisive check)

## Read
- `experiments/reviews/C01_notes.md` (§6 especially)
- `experiments/reviews/C01_r1.md`
- `tools/analysis/flux_calibration.py`
- `docs/reference/cafeteria_two_view_METHOD.md` §2 (W = 35.375 cm, D = 38.9 cm, acceptance |t| < 0.909, "Track tangents follow the DAQ geometry")

## PI hypothesis (H*)
The measured DAQ tangents are computed with a different lever arm than the simulation geometry. For example, tx_meas = Δx / 38.9 cm, while the X-layer pair in the sim is 31.5 cm apart. Measured tangents would then be compressed by s ≈ 31.5/38.9 = 0.81. That produces:
- a zenith excess ≈ 1/s² ≈ 1.5 (cos^n shape → 1.5–1.8);
- a strong deficit at large tan;
- an acceptance edge at s × 1.168 ≈ 0.95, close to the cafeteria's 0.909.

This would explain both k ≈ 1.28–1.54 and Δn ≈ +3.5, which r1 and task22 left unexplained (task22: "the fixes explain the normalisation, not the shape").

## Do (no Geant4; existing pilot sim and measured maps only; ≤ 8 threads; ≤ 1 h)
1. Add a free slope-scale parameter, separately for x and y (s_x, s_y): map the sim tangents t → s·t before binning. Fit (k, s_x, s_y) with Δn fixed at 0, then with Δn free. Use the matched selection from task22 and the clean region and the full acceptance.
   - Report s_x, s_y, k, Δn, χ²/ndf, and the data/sim vs |tan| profile after the fit.
   - Compare against the task22 fit without s.
2. Re-estimate the measured acceptance edge in tan with a method that is robust to the fall-off shape, for example fitting the cafeteria acceptance form (W − D|t|) near the edge. Compare it with 0.909 and 1.168. Explain why the task22 estimate (1.185 ± 0.13) does or does not discriminate.
3. Check the per-layer position histograms (`XY02m`, `XY10m`, and the hit-position histograms). Where possible, find whether the measured slope is consistent with Δx/31.5 or Δx/38.9: for example, the joint distribution of top/bottom positions vs the measured slope, if such objects exist.
4. Verdict: H* confirmed / rejected / undetermined, with numbers. If it is confirmed, give the calibrated sw_stairs rate recomputed with the sim tangents scaled, i.e. measured bins mapped to true directions. Compare it with 0.2626 Hz.

## Rules
- Write only `runs/C01_slope/`, `tools/analysis/flux_calibration.py` (an additive option, defaults unchanged), the tests, and `C01_notes.md` §7.
- Do not touch E02. No git. No subagents. Python via uv.

## Report (≤ 10 lines)
- s_x and s_y ± error
- the χ² before and after
- k and Δn after
- the edge estimate
- the verdict
- the recomputed rate

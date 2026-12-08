# E03 null60 — reco-map closure and the extended S(X) fit

Task 43. Input `runs/E03_null60` (N = 3e6, θ ≤ 60°, T = 7643.3 s, seeds 31415/27182), digitised with the standard
chain (`digitise_reco.py`, `position3_v1`, as_fitted, seed 12345; the E03 driver digitises only void runs): 18081
ntuple events, 3548 4-of-4, **3387 MIP tracks**, signal σ_ang 3.05°. Analysis `tools/analysis/e03_null60.py` →
`runs/E03_null60/analysis/`; records `E03_null60_closure`, `E03_null60_SX_v2`, `E03_null60_S01_recheck`.
**Verdict:** the null60 reco map **closes** (χ²/dof 0.957, p = 0.67, meas/pred 0.973 per 3° bin to θ = 45.5°,
X binned to 121 m.w.e.); **S(X) extends from 58.1–105.8 to 58.1–119.4 m.w.e.**; the E02-location results are
unchanged within their carried errors.

## 1. Closure (tan_max = 1.5, 3° bins, θ < 45.5°)

tan_max = 1.5 (57×57) leaves the analysed disk (tan ≤ 1.02) ≥ 9 bins inside the grid (no kernel-edge bias).
Prediction K(M r0 S2), window θ_sampled < 60°, `pred ≥ 5` per bin → 231 bins. Reco **χ²/dof 0.957, p = 0.668,
meas/pred 0.973** (profiled 0.981); truth (arrival) 1.112, p = 0.10, ratio 0.972; with S(X) v1, 0.972/0.58/0.990.

Residual vs X (aggregate over every bin with a prediction; v2 | v1):

| X [m.w.e.] | 58–70 | 70–80 | 80–90 | 90–100 | 100–106 | 106–111 | 111–116 | 116–122 |
|---|---|---|---|---|---|---|---|---|
| n meas/pred | 1963/1945 | 729/746 | 385/378 | 190/191 | 47/52 | 27/28 | 11/12 | 3/3 |
| v2 | +0.9 % | −2.2 % | +1.9 % | −0.5 % | −10.1 % | −2.6 % | −5.1 % | +13 % |
| v1 | +1.8 % | +0.8 % | +5.7 % | +3.0 % | −7.5 % | −0.4 % | −3.4 % | +15 % |

**X > 106 m.w.e.: 41 tracks, ratio 0.977** (per-bin Poisson z = −0.14…+0.22) — the long-path cells Amendment A
requires close. Largest deviation is 100–106 (−10 %, z = −0.7); v2 is flatter than v1 at 80–100, as the fit implies.

Residual vs θ (reco): |resid| ≤ 3.5 % in every 3° bin to 24°, then −10.4 % (24–27°, z = −1.8), +7.7 % (27–30°),
+5.0 % (30–33°), 0.0 % (33–36°), +9.9 % (36–39°), −9.0 % (39–42°), **+26.5 % (42–45°, z = +2.0), +113 %
(45–45.5°, 12/6 tracks, z = +2.7)**. Flat and noise-dominated to 42°; the excess sits at the 4-of-4 acceptance
edge, where the straight-line contiguous acceptance vanishes identically (E03_r1 §4) but 12 measured tracks
remain (reco smearing of the edge). The excess is 21 tracks = 0.6 % of the rate: carry it as a background above 42°.

## 2. S(X) v2 (versioned; v1 untouched)

`fit_survival` on `survival_table_v2.npz`: 227 E02 rows (as v1) + 214 null60 5°×10° rows below 100 m.w.e. + 3
null60 aggregates (2.5°×10° table, so the ~2 m.w.e./deg θ gradient does not bias X; groups ≥ 5 tracks, X ≥ 100,
θ < 55°, pred > 0). No double counting.

| | v1 (S01) | v2 |
|---|---|---|
| valid X range [m.w.e.] | 58.1–105.8 | **58.1–119.4** |
| rows | 227 | 444 |
| x0, b, c | 71.86, −1.490, 0.668 | 71.55, −1.387, 0.361 |
| S(66), S(80), S(100), S(116) | .410, .309, .236, — | .417, .320, .244, .207 |

Aggregates: X = 102.0 (n = 35, 17 %), 107.9 (n = 10, 32 %), 119.4 (n = 6, 38 %). S(122) = .197 (.192 v1),
S(126) = .191 (.192 v1): the quadratic is forced monotone to 131 m.w.e. Only 7 of 1201 analysed bins (0.6 %) need
X > 119.4 and stay **badged extrapolated**. **Two-sample systematic (dominant):** the nulls agree where they overlap (60–70 1.03 ± 0.04,
70–80 0.99 ± 0.05, 80–90 1.00 ± 0.07) but **90–100 is 1.32 ± 0.13 and 100–106 1.18 ± 0.21** (null60/E02). The two
E02 halves agree with each other at 90–100 (0.190 ± 0.020 vs 0.202 ± 0.016), so the 32 % belongs to the null60
sample (2.9σ), not the E02 merge. The combined fit averages it; S above ~90 is uncertain by ~15–20 % from this alone.

## 3. E02-location stability (S01 steps 1–2 re-run with v2)

| quantity | S01 (v1) | v2 | change |
|---|---|---|---|
| null reco χ²/dof, p, ratio | 1.124, 0.045, 1.014 | 1.094, 0.095, 0.997 | −0.03, −1.7 % |
| null truth χ²/dof, ratio | 1.020, 1.007 | 1.000, 0.989 | −0.02, −1.8 % |
| reference reco χ²/dof, p, ratio | 1.725, 2.6e−5, 0.964 | 1.860, 1.6e−6, 0.947 | +0.13, −1.7 % |
| reference truth χ²/dof, ratio | 1.086, 0.964 | 1.253, 0.948 | +0.17, −1.7 % |
| joint amplitude a (6 sizes) | **1.51 ± 0.48** | **1.67 ± 0.53** | **+0.22σ** |

The reference per-bin χ² still fails for the same smooth normalisation reason as S01 (K-only unchanged); its ratio
moves 1.7 %, inside the carried ±7 % normalisation nuisance, and the amplitude is unchanged within errors. Mechanism: the log-slope at X = 66 goes −1.60 → −1.45, so E02 templates (X ~ 66) are 3–11 % smaller (dX = 2.3:
−10.5 % at X = 66; dX = 4.6: −11.5 % at X = 66, −4.4 % at X = 80) and T_det ∝ A⁻² lengthens +25 % at X = 66,
+8 % at X = 80 — inside the ±0.47 template-scale systematic (factor ~2 in T) that S01 carries, but now to be
quoted with the S version.

## 4. Issues

1. The 90–100 m.w.e. two-sample difference (2.9σ) is unresolved; high-X S and the up-slope atlas cells (α > 38°,
   X = 106–122) inherit 15–20 %.
2. S(119.4–122) is extrapolation (0.6 % of analysed bins, 3 tracks in 116–122); closure there is consistent
   (z = +0.2) but not a fit.
3. The θ > 42° acceptance-edge excess is a 2–3σ effect on 6–12 tracks per bin (a reco/edge background the
   contiguous acceptance misses); one 3e6 sample, no new Geant4, ≤ 4 threads, nothing written outside `runs/`.

Figures: `E03_null60_SX.png` (v1/v2 + high-X aggregates), `E03_null60_closure_X.png` (X residual, v1 vs v2,
per-bin scatter), `E03_null60_closure_theta.png` (θ residual, reco and truth).

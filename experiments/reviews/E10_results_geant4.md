# E10 Phase C Geant4 results: three views (sw_stairs, T06_along_t0, T10_along_t45m), 8 terms

Spec `experiments/specs/E10_multistation_void_size.md` Phase C, Amend. A-D. Same pipeline as `E10_sw_interim.md` (sw numbers are quoted from it). Code `tools/analysis/e10_views.py` (per station), `e10_joint.py` (joint/centroid/triangulation), reuse of `e10_sw_interim.py`; tests `tests/test_e10_views.py`. Files: `runs/E10_stage2_analysis/{sw_stairs,T06_along_t0,T10_along_t45m}/{pairing_identity,closure,paired}.json` (+ `closure_arrays_*.npz`, sw `closure_resid.json`), `runs/E10_stage2_analysis/joint.json`. Digitisation: keyed, sigma_intr 1.9 -> sigma_add 3.53 mm (`digi/`) and 0 (`digi_nosmear/`), per-run `digi_cfg.yaml` (T06 az 242.764/tilt 0; T10 az 245.128/tilt 45, dir -1), K and M measured on each station's keyed null. Sizes: T06 L2/3/4 (null 31.0M ev), T10 L3/4 (null 16.9M). a-reference 1.107, rule tol = 2 sqrt(s^2+0.062^2+(0.1*1.107)^2).

## 1. Pairing identity (e10_pairing, keyed)
All views, L, and both sigma_add: digitised-identical fraction = 1.000, has_track 1.000. Identical-sim events / common: T06 L2 183832/191748, L3 84033/93290, L4 28910/35486; T10 L3 53518/58974, L4 18819/22848 (`pairing_identity.json`).

## 2. Null closure (window box, inset 1.5 deg, pred >= 5)
| view / sigma_add | k (+-~k/sqrt n) | chi2/dof at k | p | z const/tx/ty/r2 | bins | tracks | K sigma 2D |
|---|---|---|---|---|---|---|---|
| sw 3.53 | 0.958 +- 0.005 | 1.42 | 3.5e-4 | +3.0/-1.4/-2.3/+0.6 | 165 | 47263 | 2.48 |
| T06 3.53 | 1.059 +- 0.006 | 3.02 | 1.6e-33 | -3.9/+1.5/+2.0/+0.2 | 158 | 38971 | 2.58 |
| T06 0 | 1.057 | 3.85 | 5.1e-53 | -3.9/+1.2/+1.8/+0.6 | 156 | 38971 | 2.44 |
| T10 3.53 | 0.919 +- 0.006 | 1.49 | 1.1e-3 | -1.8/-1.0/-0.9/+2.1 | 100 | 30500 | 2.41 |
| T10 0 | 0.916 | 1.32 | 0.019 | -0.6/-1.1/-0.4/+0.9 | 100 | 30500 | 2.28 |
- Gate (b) (k in 0.90-1.05 and p >= 0.01): sw fails p; T06 fails both (k 1.059 > 1.05, p 1.6e-33); T10 k in band, p fails (1e-3; passes at sigma_add 0, p 0.019). T06 is dominated by a single acceptance-edge feature (section 7); restricted to theta_det < 36 deg (the maximum reached by sw): k 1.031, chi2/dof 1.97 (p 5e-6), rms shape 5.4 % (`joint.json: T06_closure_thdet_lt_36`).

## 3. Paired a(L) +- sigma (inset window & acceptance, flip covariance), sigma_add 3.53 mm
| run | N | a +- sigma | chi2/dof (dof) | p | net MIP / exp. at a=1 | centroid - R^T void, tan (sigma) tx / ty | centroid - template z tx/ty | tol | verdict |
|---|---|---|---|---|---|---|---|---|---|
| T06 L2 | 31.0M | 1.340 +- 0.341 | 1.18 (104) | 0.10 | 291 / 209 | -0.0075 (-0.7) / -0.0144 (-1.2) | -0.4 / +0.3 | 0.73 | ACCEPT |
| T06 L3 | 15.8M | 1.105 +- 0.202 | 1.18 (113) | 0.10 | 398 / 372 | -0.0128 (-1.2) / -0.0149 (-1.2) | -0.9 / +0.6 | 0.48 | ACCEPT |
| T06 L4 | 6.5M | 1.098 +- 0.168 | 0.98 (119) | 0.54 | 409 / 373 | -0.0122 (-1.2) / -0.0409 (-3.5) | -0.7 / -0.9 | 0.42 | ACCEPT |
| T10 L3 | 16.9M | 1.555 +- 0.217 | 1.08 (93) | 0.27 | 552 / 373 | +0.0101 (+1.3) / +0.0211 (+2.5) | +1.5 / +2.4 | 0.50 | ACCEPT |
| T10 L4 | 7.0M | 1.467 +- 0.182 | 0.94 (94) | 0.63 | 597 / 375 | -0.0011 (-0.1) / +0.0160 (+1.7) | +0.0 / +1.3 | 0.44 | ACCEPT |
- sw (interim): L2 1.085 +- 0.306, L3 1.193 +- 0.181, L4 pooled with Stage 1 1.161 +- 0.141 (all ACCEPT, conditional on Amendment D).
- Status of ACCEPT: Stage-2 null gate (b) failed on all three nulls (sw p 3.5e-4, T06 p 1.6e-33 and k 1.059, T10 p 1.1e-3; section 2). The ACCEPT verdicts hold conditionally on spec Amendment D (4 % shape floor in the tolerance), not unconditionally.
- Unsmeared (sigma_add 0): T06 1.296 +- 0.340 / 1.064 +- 0.201 (p 0.03) / 1.089 +- 0.167; T10 1.488 +- 0.216 / 1.477 +- 0.182; all ACCEPT (conditional on Amendment D, see status above).
- Rule: ACCEPT needs |a-1.107| <= tol and p >= 0.01; none exceeds 3 sigma_tot. T10 sits 0.45 (L3) and 0.36 (L4) above the reference, at 90 % / 81 % of tol: T10 is the high view (per-view a 1.499 +- 0.161, +1.9 sigma_tot).
- sigma_a vs target (0.20/0.15/0.15): T06 0.341/0.202/0.168, T10 (L3, L4) 0.217/0.182; none meets target individually (the L2 and L3 shortfall seen at sw persists); joint 0.079. Bootstrap sigma T06 0.326/0.208/0.151, T10 0.217/0.190 vs GLS 0.341/0.202/0.168, 0.217/0.182 (agree within 10 %).
- Restricted region (primary, see section 4): the analysis region is also cut at theta_det < 36 deg (`paired_thdet36.json`; templates unchanged). Template weight kept (expected excess at a=1): sw 100 %, T10 100 %, T06 92.6 / 89.9 / 87.8 % (L2/L3/L4; support bins 144/153/159 -> 67), i.e. < 20 % lost, so restricted is primary. T06 restricted: L2 1.313 +- 0.353 (p 0.12), L3 1.186 +- 0.211 (p 0.03), L4 1.100 +- 0.177 (p 0.24), all ACCEPT; sw, T10 unchanged (region never exceeds 36 deg).
- T10 a = 1.499 +- 0.161 vs 1.107: +0.392 = +1.91 sigma_tot (adds ref 0.062 and scale 0.11), +2.44 sigma stat-only; two-sided p 0.056, look-elsewhere (Sidak, 3 views) p 0.16. Not significant (`joint.json: T10_look_elsewhere_full`).
- Within-view correlations (bootstrap): T06 rho L2-L3 0.28, L2-L4 0.06, L3-L4 0.24; T10 L3-L4 0.34.

## 4. Joint over 3 views x sizes (8 terms: sw L2,L3,L4pooled; T06 L2,L3,L4; T10 L3,L4; block-diagonal covariance)
| fit (sigma_add 3.53) | result | chi2/dof | p |
|---|---|---|---|
| common a | 1.234 +- 0.079 (+0.85 sigma_tot from 1.107; +1.6 sigma stat only) | 4.42/7 | 0.73 |
| common a + size slope | a(L3) 1.250 +- 0.098, slope -0.028 +- 0.100 /m (z -0.28) | 4.35/6 | 0.63 |
| per-view a, common slope | a(L3) sw 1.190 +- 0.134, T06 1.142 +- 0.148, T10 1.523 +- 0.173; slope -0.038 +- 0.101 (z -0.38) | 0.64/4 | 0.96 |
| per-view a (const in view) | sw 1.167 +- 0.121, T06 1.124 +- 0.139, T10 1.499 +- 0.161 | 0.78/5 | 0.98 |
| view consistency (3 a_v about joint) | joint 1.234 | 3.64/2 | 0.16 |
- Restricted theta_det < 36 deg (PRIMARY; `joint.json: joint_thdet36`; the cut is post hoc, chosen after seeing the T06 acceptance-edge residual, and declared in spec Amendment E; full-mask value for comparison: common a 1.234 +- 0.079, `joint.json: joint`): common a 1.243 +- 0.080 (chi2 3.96/7, p 0.78; +0.91 sigma_tot); slope -0.032 +- 0.102 /m (z -0.31, chi2 3.87/6, p 0.69); per-view a sw 1.167 +- 0.121, T06 1.148 +- 0.143, T10 1.499 +- 0.161 (within-view chi2 0.60/5, p 0.99); consistency chi2 3.36/2, p 0.19; per-view-intercept slope -0.042 +- 0.102. Full mask above is the cross-check: differences < 0.02 in a, same conclusions.
- The common-a sigma (+-0.080 primary, +-0.079 full) is statistical only (block-diagonal GLS; the 10 % scale and 5.6 % reference enter only sigma_tot). Systematic note: closure k spans 0.92-1.06 across views (sw 0.958, T06 1.059, T10 0.919), a anticorrelates with k across views (T10 lowest k, highest a), and the +-10 % scale nuisance is nearly used up; the template-model systematic is shared across views, so it does not average down.
- Sigma_add 0: common a 1.234 +- 0.079 (chi2 4.31/7, p 0.74), slope +0.001 +- 0.100 /m. Joint rule: |1.234-1.107| = 0.127 <= tol 0.298, p 0.73: ACCEPT (conditional on Amendment D; Stage-2 null gate (b) failed on all three nulls). Stop rule: slope z 0.3 < 2 and sizes agree: no Geant4 below 2 m justified.

## 5. Void position check (direct, `joint.json: geometry_check`) and centroid-offset diagnosis
| view | sim cfg void_center_m | = plan.void_local_m / template input | size / yaw / material | cfg az/tilt vs station | range |
|---|---|---|---|---|---|
| sw | 4.125 3.125 14.5 | identical (diff 0.0) | 2,3,4 / 61 / G4_AIR | 61/0 = 61/0 | 15.4 m |
| T06 | -8.388 -3.338 14.7 | identical (diff <1e-11 m) | 2,3,4 / 61 / G4_AIR | 242.764/0 = same | 17.3 m |
| T10 | 8.241 4.75 14.208 | identical (diff <1e-11 m) | 3,4 / 61 / G4_AIR | 245.128/45 dir -1 = same | 17.1 m |
- cfg centre + station ITM origin equals plan void_itm (217401.125, 721136.125, 143.62) for all three (diff <3e-14 m): one world void. Template = `BoxVoid(plan local, L, yaw 61)`; Geant4 void_rot_deg 61 = Rz(+61) world (DetectorConstruction.cc l.308-330), same as `BoxVoid.R`. No sim-vs-template geometry mismatch.
- Measured centroid offset, combined over sizes (inverse variance, size correlations 0.1-0.3 ignored), tan, detector frame, tx / ty (sigma):
| view | vs R^T void direction | vs template-matched centroid |
|---|---|---|
| sw | -0.0006 (-0.1) / -0.0262 (-4.4) | -0.0025 (-0.4) / -0.0065 (-1.1) |
| T06 | -0.0109 (-1.8) / -0.0239 (-3.5) | -0.0073 (-1.2) / +0.0001 (0.0) |
| T10 | +0.0053 (+0.9) / +0.0187 (+3.0) | +0.0068 (+1.1) / +0.0161 (+2.6) |
- Hypotheses (6 numbers, sigma ~0.006 tan): vs R^T: null chi2 44.3/6 (p 6e-8); one common world-frame displacement D (3 par) D = (E -0.06 +- 0.06, N -0.03 +- 0.05, up +0.64 +- 0.11) m, chi2 5.4/3 (p 0.14); one fixed detector-frame bias (2 par) b = (-0.002, -0.010 +- 0.004) tan, chi2 36.3/4 (p 2e-7). Dchi2 vs null 38.9 (A) vs 8.0 (B).
- The ty offset flips sign for T10 in the detector frame (tilt 45 deg, dir -1) while sw/T06 are negative, but all three agree in the world frame (up +0.64 m, chi2 5.4/3); a fixed detector-frame bias cannot produce a sign flip (chi2 36/4).
- Verdict: world-frame, common displacement (vertical), NOT a detector-frame bias. It is not a sim-vs-template geometry mismatch (5.1 above): the template-matched centroid itself lies from the R^T direction by -0.0197 (sw), -0.0240 (T06) tan in ty, i.e. 0.30 / 0.41 m of world displacement at 15.4 / 17.3 m range (the flux-weighted centre of the excess is not the geometric centre); for T10 the template is only +0.0026 from R^T, so its +0.0187 is mostly data. Against the template, no significant offset remains: null chi2 10.8/6 (p 0.095); common D = (-0.09 +- 0.06, -0.03 +- 0.05, +0.19 +- 0.11) m, chi2 4.0/3 (p 0.26) (up 1.7 sigma); fixed detector bias chi2 10.0/4 (p 0.04) is disfavoured. Largest single item: T10 ty +2.6 sigma (1 of 6, trials ~ 0.05), in the view whose a is high.
- The earlier ty = -2.2/-2.6/-4.1 sigma offsets were therefore a reference-direction convention (R^T void direction vs template centroid), not a position error; use the template-matched centroid for any localisation. The template-matched centroid is an optimistic localisation floor (a closure of the estimator, with a data-independent template), so this argument removes the convention offset, not a possible model-centroid systematic; the T10 ty +2.6 sigma offset against the template (table above) remains unexplained.

## 6. Null-closure residual characterisation (meas/(k pred)-1; `closure_arrays_*.npz`, `residuals` in `closure.json`, sw `closure_resid.json`)
| view (3.53) | X range m.w.e. | theta_det range | rms shape % (raw / Poisson) | dchi2 vs const: X / theta_det / X+theta_det | unique dchi2: X given theta, theta given X | corr(X, theta_det) |
|---|---|---|---|---|---|---|
| sw | 70-102 | 6-35 | 4.2 (9.3 / 8.4) | 31.3 / 26.3 / 31.4 | 5.1 / 0.1 | 0.92 |
| T06 | 72-80 | 17-46 | 36.2 (39.2 / 15.0) | 16.6 / 119.6 / 127.8 | 8.2 / 111.2 | 0.61 |
| T10 | 78-124 | 0-26 (theta_w 20-49) | 4.6 (8.0 / 6.6) | 2.4 / 1.4 / 2.5 | 1.1 / 0.0 | -0.82 (theta_world +0.99) |
- Unsmeared rms shape: sw 5.6 %, T06 45.0 %, T10 3.3 %. rms shape^2 = <r^2> - <1/(k pred)>, unweighted bins.
- T06: residual rises with theta_det (= theta_world, tilt 0): -4.7 % (17-28 deg), +6.3 % (33-38), +13.6 % (41-44), +46.9 +- 4.0 % (44-46); X-binned +28.9 +- 3.6 % only at X 76.6-79.6. It tracks acceptance, not S(X): the analytic straight-line acceptance falls to 0.0136 / 0.0062 / 0.0026 m^2 at 43/45/46 deg (0.154 on axis, 0 at 47), a reco-edge region fed by tracks the analytic map excludes; theta_det > 36 deg is reached by no other view. T10 spans X 78-124 (beyond T06's 80) with no trend (dchi2 2.4), so S(X) is not failing at T06's X. No dependence on distance to the generator-window edge in sw/T10; in T06 the edge and the acceptance edge coincide (2-5 deg from theta_max) and cannot be separated.
- sw: 4.2 % shape, X and theta_det degenerate (rho 0.92; z X -5.6, theta_det -5.1, jointly X -2.3 / theta_det +0.3): a mild smooth S(X)-or-acceptance trend, unresolved. T10: 4.6 % shape, no significant trend (chi2 148/99 vs const).

## 7. 3D localisation (H2), template-matched centroids, sigma_add 3.53
All dz values are paired Geant4 at the simulated exposure, not a deployment number. T_sim = N/(Phi_win A_disk) = plan `exposure_s_planned` = `t_void_s` (days per view, last column, from `joint.json: live_time_days`; the views have different live times, range 1.2-9.1 d over rows: sw 5.94/2.95/1.18 (+0.21 Stage 1 at L4), T06 9.13/4.65/1.91, T10 5.02 (L3)/2.08 (L4); the fitted sigma_maj/design ratio 0.84-1.03 is a separate column, not an exposure).
Offset D of the triangulated void from the true centre (ENU m; least squares over the per-view tan offsets, range-aware design matrix); sigma_t = rms of the per-view centroid sigma_tan used; z = mean range; b = longest baseline (ITM origins); design delta z = sqrt2 sigma_t z^2 / b; sigma_maj = largest principal sigma (mostly vertical); sw L4 centroid = Stage 2 + Stage 1 combined.
| L | views | dz (up) +- sigma m | |D| m | chi2/3 dof (p) | sigma_maj m | sigma_t | z / b m | design dz m | sigma_maj/design | T_sim days per view (in table order) |
|---|---|---|---|---|---|---|---|---|---|---|
| 2 | sw+T06 | -0.17 +- 0.26 | 0.21 | 1.48 (0.69) | 0.26 | 0.0115 | 16.3/14.1 | 0.31 | 0.85 | 5.94 / 9.13 |
| 3 | sw+T06 | +0.03 +- 0.24 | 0.14 | 1.45 (0.69) | 0.24 | 0.0106 | 16.3/14.1 | 0.28 | 0.84 | 2.95 / 4.65 |
| 3 | T06+T10 | +0.23 +- 0.19 | 0.34 | 6.31 (0.10) | 0.19 | 0.0098 | 17.2/18.5 | 0.22 | 0.86 | 4.65 / 5.02 |
| 3 | sw+T10 | +0.77 +- 0.70 | 0.81 | 10.2 (0.02) | 0.78 | 0.0092 | 16.2/4.4 | 0.77 | 1.01 | 2.95 / 5.02 |
| 3 | all 3 | +0.17 +- 0.18 | 0.27 | 7.41 (0.06) | 0.19 | 0.0099 | 16.6/18.5 | 0.21 | 0.90 | 2.95 / 4.65 / 5.02 |
| 4 | sw+T06 | +0.34 +- 0.23 | 0.35 | 2.56 (0.46) | 0.23 | 0.0101 | 16.3/14.1 | 0.27 | 0.84 | 1.18+0.21 / 1.91 |
| 4 | T06+T10 | +0.30 +- 0.19 | 0.30 | 2.60 (0.46) | 0.19 | 0.0102 | 17.2/18.5 | 0.23 | 0.85 | 1.91 / 2.08 |
| 4 | sw+T10 | +0.12 +- 0.71 | 0.19 | 3.48 (0.32) | 0.78 | 0.0091 | 16.2/4.4 | 0.76 | 1.03 | 1.18+0.21 / 2.08 |
| 4 | all 3 | +0.31 +- 0.18 | 0.31 | 4.10 (0.25) | 0.18 | 0.0098 | 16.6/18.5 | 0.21 | 0.90 | 1.18+0.21 / 1.91 / 2.08 |
- Realised offsets are 0.14-0.35 m (all but sw+T10 L3), consistent with zero within sigma (p >= 0.06 except sw+T10 L3, p 0.02, the 4.4 m baseline); the fitted sigma is 0.84-0.90 of the design formula for 14-18 m baselines and 1.0 for 4.4 m. Raw R^T-referenced triangulation gives |D| 0.30-1.24 m (chi2 up to 31/3; all-3 L3/L4 0.56/0.89 m): triangulate only with the template-matched centroid.
- Caveat: the template-matched centroid assumes the template is fitted for position and is a closure of the estimator (data-independent template, same mask/estimator); it is an optimistic localisation floor, not a deployment number. The T10 ty +2.6 sigma offset against it (section 5) is the largest single residual and is not included in these sigma. The best achieved depth-direction sigma is 0.18 m (3 views, L4, 90 % of design).

## Anomalies / open
1. T06 null shape fails (section 2, 6): acceptance edge, theta_det > 36 deg; the analytic acceptance map under-predicts there. Paired a is reported both on the full mask and restricted to theta_det < 36 deg (section 4; differences < 0.02).
2. T10 a high (1.50 +- 0.16, +1.9 sigma_tot) with k 0.92: not significant in the joint (consistency p 0.16), watch for H1 power.
3. All individual sigma_a above target; joint 0.079 is what the study rests on.
4. Offsets combine sizes ignoring the (0.1-0.3) size correlations; chi2 values are mildly inflated in significance.

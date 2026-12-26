# E10 Stage 2 interim: sw_stairs only (L2/L3/L4 + Stage-1 L4)

Spec: `experiments/specs/E10_multistation_void_size.md` Phase C, Amend. A-D. Driver `tools/analysis/e10_sw_interim.py` (test `tests/test_e10_sw_interim.py`). All numbers: `runs/E10_stage2_analysis/sw_stairs/{pairing_identity,closure,paired}.json` (logs in `logs/`). Digitisation: keyed RNG, sigma_intr 1.9 mm -> sigma_add 3.53 mm (`digi/`), unsmeared (`digi_nosmear/`); Stage-1 pair re-digitised with 1.9 mm as `digi_d/`. Templates use the measured keyed K of the Stage-2 null (2.48 deg smeared, 2.34 deg unsmeared; standard 2.35). Geant4 T06/T10 untouched; analysis used <= 4 threads.

## 1. Pairing identity (e10_pairing, keyed; events with identical simulated content in null prefix and void run)
- L2: 129110 identical-sim of 133723 common events; digitised identical fraction = 1.000 (has_track 1.000); same at sigma_add 0.
- L3: 59100 identical-sim of 64316 common events; digitised identical fraction = 1.000 (has_track 1.000); same at sigma_add 0.
- L4: 20685 identical-sim of 24402 common events; digitised identical fraction = 1.000 (has_track 1.000); same at sigma_add 0.

## 2. Null closure, window box (inset 1.5 deg, pred >= 5), Stage-2 null 28.8M events
| digitisation | k +- sigma | chi2/dof at k | p | z const/tx/ty/r2 | bins | MIP tracks mapped | n_meas / n_pred |
|---|---|---|---|---|---|---|---|
| sigma_add 3.53 | 0.958 +- 0.005 | 1.42 | 3.5e-04 | +3.0/-1.4/-2.3/+0.6 | 165 | 47263 | 37611 / 39254 |
| sigma_add 0 | 0.955 +- 0.005 | 1.64 | 5.0e-07 | +2.2/-1.9/-1.5/+0.0 | 165 | 47263 | 37704 / 39499 |
- Stage 1 (r2+r3 pooled): k = 0.930 +- 0.022. Stage 2 k is 1.3 sigma above it (statistical, +-0.005 here) and inside the 0.90-1.05 band, but the shape fails gate (b) p >= 0.01 (chi2/dof 1.42, p 3.5e-4): a constant offset (z +3.0) and a ty slope (z -2.3) in the Poisson-normalised residual. Source not diagnosed; Stage 1 (101 bins, 1080 tracks) had no power to see it. This is the surrogate-vs-Geant4 normalisation/shape issue that the +-10 % scale nuisance is meant to cover. No k correction was applied to the templates (untested effect on a).

## 3. Paired amplitude a(L) (inset window & acceptance, exact flip covariance), sigma_add 3.53 mm
| run | N | a +- sigma | chi2/dof (dof) | p | net MIP / expected excess at a=1 | centroid - R^T void, tan (sigma) tx / ty | centroid - template z tx/ty | tol | verdict |
|---|---|---|---|---|---|---|---|---|---|
| L2 | 28.8M | 1.085 +- 0.306 | 0.98 (102) | 0.53 | 239 / 210 | +0.0131 (+1.2) / -0.0032 (-0.3) | +1.0 / +0.6 | 0.66 | ACCEPT |
| L3 | 14.3M | 1.193 +- 0.181 | 1.06 (107) | 0.32 | 472 / 373 | -0.0105 (-1.1) / -0.0267 (-2.6) | -1.2 / -0.9 | 0.44 | ACCEPT |
| L4 | 5.7M | 1.104 +- 0.154 | 1.13 (118) | 0.16 | 462 / 371 | +0.0001 (+0.0) / -0.0260 (-2.2) | -0.2 / +0.1 | 0.40 | ACCEPT |
| L4s1 | 1.0M | 1.473 +- 0.360 | 1.02 (93) | 0.44 | 90 / 65 | -0.0038 (-0.3) / -0.0646 (-4.1) | -0.4 / -2.4 | 0.76 | ACCEPT |
| L4 pooled (S2+S1) | | 1.161 +- 0.141 | | | | | | 0.38 | ACCEPT |
Unsmeared (sigma_add 0): L2 1.052+-0.303 (ACCEPT); L3 1.243+-0.180 (ACCEPT); L4 1.124+-0.153 (ACCEPT); L4s1 1.507+-0.360 (ACCEPT); L4 pooled 1.183+-0.141.
- Rule: tol = 2 sqrt(sigma^2 + 0.062^2 + (0.1*1.107)^2), reference a = 1.107, ACCEPT needs |a-1.107| <= tol and p >= 0.01; FAIL if > 3 sigma_tot. All four ACCEPT (also unsmeared). No view fails.
- sigma_a vs target: L2 0.306 (target 0.20), L3 0.181 (0.15), L4 0.154 (0.15); only the pooled L4 (0.141) meets its target. L2 is 1.5x, L3 1.2x worse than the Stage-1-based sizing assumed (expected-excess-at-a=1 per run: 211/373/371).
- Centroid: ty offset vs the R^T void direction is negative again for L3 (-2.6 sigma), L4 (-2.2 sigma) and Stage-1 L4 (-4.1 sigma, own centroid), same sign as Stage 1 (-2 to -2.5 sigma vs template); tx is consistent with 0. Relative to the template centroid (z column) the ty offsets are -0.9 (L3), +0.1 (L4), -2.4 (S1 L4): the template itself sits off the R^T direction, so the offset is mostly a template-vs-void-direction effect. Not significant jointly; no localisation claim.

## 4. Size trend (a(L) correlated through the shared null prefix: shared-weight Poisson block bootstrap, 4000 reps, 100k-event blocks; L2-L3 rho 0.34, L2-L4 0.16, L3-L4 0.22; bootstrap sigma L2/L3/L4 = 0.320/0.171/0.126 vs GLS 0.306/0.181/0.154)
- sigma_add 3.53: common a = 1.167 +- 0.121 (dev from 1.107 +0.35 sigma), chi2 = 0.14/2, p = 0.93; slope da/dL = +0.018 +- 0.148 per m (z +0.12). Stage-2 only (no S1): a = 1.135 +- 0.128, slope -0.018 +- 0.150.
- sigma_add 0: common a = 1.195 +- 0.121 (dev from 1.107 +0.50 sigma), chi2 = 0.44/2, p = 0.80; slope da/dL = +0.029 +- 0.146 per m (z +0.20). Stage-2 only (no S1): a = 1.162 +- 0.129, slope -0.007 +- 0.148.
- Spec stop rule: L = 2/3/4 agree (common-a p 0.93), slope 0.1 sigma < 2 sigma -> no Geant4 sizes below 2 m justified for sw_stairs.

## Anomalies
1. Null closure shape fails p >= 0.01 at Stage-2 statistics (section 2); k itself fine.
2. sigma_a above target at L2 and L3 (section 3).
3. Persistent ty centroid offset (section 3).
4. GLS sigma at L4 (0.154) exceeds the bootstrap (0.126); L2 and L3 agree within 6 %. GLS is used for the verdicts (conservative).
5. L4 unsmeared chi2/dof 1.26 (p 0.029) in the Stage-2 L4 fit; others fine.

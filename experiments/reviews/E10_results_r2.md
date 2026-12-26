# E10 results review, round 2 (final, independent)

VERDICT: APPROVE

All five r1 Majors and four r1 Minors are resolved. The two r1 Minors that are only partly resolved (6, 7) are listed below. No new Majors.

## r1 items
1. Major 1 (section 7 table): resolved. `E10_results_geant4.md:78-88` has 11 columns and 11 values per row. Live times match `joint.json: live_time_days`: sw 5.94/2.95/1.18(+0.21), T06 9.13/4.65/1.91, T10 5.02/2.08. DECISIONS:155 now says 1.2-9.1 d.
2. Major 2 (floor labelling, bracket): resolved.
   - `E10_capability.md:5-6,16-18,29` give the 90 d sw+T06 bracket 1.18/1.24/1.37/1.66 m. This matches the last `E10_capability` record in `results.jsonl` (1.178/1.235/1.366/1.663).
   - diag4 is labelled not-physical and bin-size dependent. 90 d to 1 yr gains 2.4 % (1.663 -> 1.624), recomputed.
   - T06's template-correlated residual is stated (l.18).
   - The figure shows stat, E04 and diag4. The right-panel label is now "Total live time T (split equally between detectors)". Poly is not drawn, which is acceptable because the caption and md carry it.
3. Major 3 (stale a): resolved. `E10_capability.md:46-54` gives a = 1.243 and per-view a, and says the 1.107 tables are conservative by about 4 %. The record params carry a_geant4_joint and a_per_view.
4. Major 4 (correlated floors): resolved. Table at md:56-65, `report_summary.json corr`. The numbers match: e04 90 d 1.235/1.259/1.280, diag4 1.663/1.769/1.822, gains 10.3/8.6/7.1 % and 8.7/2.9/0 %.
5. Major 5 (Fisher dz label): resolved. md:104 says statistical-only and asymptotic, excludes the 0.3-0.4 m shift, the +0.19 m offset and the T10 ty offset. md:116-128 adds the scaled cross-check; the L3 sw+T06 ratio is 2.10.
6. Minor 6 (Amendment E): mostly resolved. Amendment E exists (spec:161-165) and DECISIONS:155 says capability keeps 40.5 deg (change < 0.4 %, verified at md:99-101). Stale text remains: `E10_results_geant4.md:43` says "Amendment E is being added by the PI", and `:93` says paired a is "not re-tested restricted" although `:31` reports it restricted.
7. Minor 7 (gate b): mostly resolved. Geant4 md:27 and 44 and spec:164 say ACCEPT is conditional on Amendment D, and that k anticorrelates with a. DECISIONS:155 still says "all 8 ... ACCEPT" without the condition. Add "(conditional on Amendment D; null gate b failed)".
8. Minor 8 (common-a sigma is statistical): resolved (md:44).
9. Minor 9 (x-label): resolved.

## Spot checks
- Third-station verdict: per-floor max gains in `report_summary.json` are stat 5.5 %, e04 5.1 %, poly 1.9 %, diag4 4.3 %, rho1 0 %. All are < 10 %, so the stop verdict holds under every floor. The md:130 text matches.
- Correlated-floor gains and table values: all match json (see Major 4).

## Assessment
(a) The cross-station floor combination is sound as a sensitivity. f_i = 1/z_floor^2 - 1/z_stat^2 is a scalar amplitude-variance floor. The covariance is stat + (1-rho) diag(f) + rho sqrt(f_i f_j), and the non-negative-weight constraint is conservative: at rho = 1 the combination reduces to the best single station (diag4 1.82 = T06). It cannot represent a shared bias with a known sign, and the text says so. rho = 0 as the headline default is only weakly supported, which is why the bracket and the rho 0.5/1 rows are shown. Fine.
(b) The unexplained Fisher/paired ratios (2.0-3.2; md:117 admits it) do not undermine a stated claim. The largest are at L2 and at the 4.4 m baseline, where asymptotics are weakest. Caveat only: md:104 says "paired ~2x tighter" and should read "2-3x". `E10_capability.md:117` already states the cause was not investigated.
(c) No new overstatement of substance. The remaining wording issues are:
- `E10_capability.md:63` shows a gain of "-0 %" (cosmetic).
- Spec:165 still calls diag4 "4 % per-bin uncorrelated". The capability md now says explicitly that it is not physical and is bin-size dependent; align the spec wording.

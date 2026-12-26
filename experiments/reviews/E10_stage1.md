# E10 Stage 1 analysis (sw_stairs, 2026-12-21)

Runs (ok, 32 thr): null_r2 1e6 (3348 s), L4_r2 1e6 paired seeds (3502 s), null_r3 2e6 3 m disk (6850 s).
Tool: `tools/analysis/e10_stage1_analysis.py` (new driver over shipped e10_digi/closure/pairing/report + e07_void_anchor GLS/flips; no existing code edited). All numbers: `runs/E10_stage1_analysis/` (A/) files named below. Keyed digitisation; `digi_nosmear` = sigma_add 0, `digi` = sigma_add 3.464 mm (total 4.0, sigma_intr 2.0 default).
Stats scale: ~1600 MIP tracks per 1e6 events.

## (a) Disk gate (`disk_gate_digi_nosmear.json`; same at `digi`)
| quantity | value |
|---|---|
| MIP tracks r2 / r3 | 1607 / 1433 |
| rate ratio r3/r2 | 1.003 +- 0.036 (0.09 sigma) |
| reco-theta bands 0-12/12-18/18-24/24-30/>30 | 1.08/0.99/0.94/1.04/0.96, each +-0.07-0.09 (|dev| <= 1.0 sigma) |
Verdict: PASS (within 2 sigma and |dev| 0.3 % <= 3 %). Coarse: 2 sigma = 7 %, a disk effect < ~7 % is not excluded. r = 2 m kept.

## (b) Null closure in the window box (`closure_digi_nosmear.json`, `closure_digi.json`)
| run, sigma_add | tracks mapped | bins | k | chi2/dof at k (p) | dipole z tx / ty / radial |
|---|---|---|---|---|---|
| r2, 0 | 1607 | 101 | 0.930 +- 0.030 | 0.92 (0.71) | +0.23 / -1.68 / +1.49 |
| r3, 0 | 1433 | 93 | 0.930 +- 0.033 | 1.00 (0.47) | +0.06 / -0.87 / +0.48 |
| r2, 3.46 mm | 1607 | 101 | 0.928 +- 0.030 | 0.85 (0.86) | +0.18 / -1.44 / +1.26 |
| r3, 3.46 mm | 1433 | 93 | 0.923 +- 0.033 | 0.91 (0.73) | -0.03 / -0.57 / +0.29 |
Gate (b) (k 0.90-1.05, p >= 0.01): PASS for all four, but k sits at the lower edge. Pooled r2+r3 k = 0.930 +- 0.022 (3.2 sigma below 1; 0.926, 3.3 sigma with sigma_add). The deficit is the same at r2 and r3, so it is not a disk effect; a ~7 % normalisation offset of the windowed generator / surrogate is plausible and untested (E03_null60 box k = 1.001, same statistics limit).
Closure power (r2, ~1080 region tracks, ~10.7/bin): sigma_k 3.0 %, so a 3-sigma detectable deficit is 9 %; a shape error is detectable at 3 sigma only above ~20 % rms; dipole se (per unit tan, in Poisson sigma) tx 0.62, ty 2.18, r^2 2.87. A 0.63-type (E07) failure would be a 12 sigma effect and is excluded; a 5 % error is not testable. This is a gross-failure test, not a 5 % validation (r2 review).

## (c) Paired a(L=4) (`paired_digi_nosmear.json`, `paired_digi.json`, inset window mask, template K(M(r0(R-1))) with the hard window mask)
| quantity | sigma_add 0 | sigma_add 3.46 mm |
|---|---|---|
| flips (vanish/appear/move) | 796 (264/354/178) | 790 (264/354/172) |
| MIP net (void - null) | +90 (1697 vs 1607) | +90 |
| a +- sigma_a | 1.50 +- 0.361 | 1.46 +- 0.358 |
| chi2/dof (p), rank | 0.83 (0.88), 93 | 1.00 (0.48), 94 |
| centroid offset to template (1 sigma) | 1.58 +- 1.19 deg (z_ty -2.0) | 2.12 +- 1.23 deg (z_ty -2.5) |
| measured centroid to R^T void direction | 2.73 deg | 3.26 deg |
| expected excess at a=1 / fitted | 65.3 / 98 tracks | 65.3 / 95 |
| flips per fitted excess track | 8.1 | 8.3 |
| paired gain g (report formula, design counts) | 0.116 (own template 0.118) | 0.118 (0.120) |
| gate (c) tolerance | 0.765 | 0.759 |
Verdict: **INCONCLUSIVE** (sigma_a 0.36 > 0.25, pre-registered). Informative only: a - 1.107 = +0.35 (+0.40 at sigma_add 0), inside the tolerance; a differs from 0 at 4.1 sigma. Full-grid mask gives a 1.44 +- 0.36 / 1.38 +- 0.36. The ty centroid offset is -2.0 / -2.5 sigma (one of two axes, not significant jointly); no localisation claim.
Pairing identity (`pairing_identity.json`, `_sigma0.json`; keyed): of 4308 common ntuple events, 3667 sim-identical; digitised-identical 1.000 and has_track identical 1.000 for them, at sigma_add 3.46 and 0. All flips are from void-touched events.
Expected sigma_a was 0.15 (Amendment A, 40 excess/1e6); measured 0.36, because the paired noise is 8 flips per excess track, g = 0.12 (not ~1).

## (d) F2: empirical flips in earlier paired analyses: YES
Flips are taken from the digitised `digi/tracks.npz` of both runs: `void_detection.py:flip_lists` (used by `excess_template` in `s01_anchors.py:measured_pair` L192-199 and `e03_anchor.py:measured_pair` L182-186) and `e07_void_anchor.py:flip_lists/measured_pair` (own copy, same logic). Those digitisations used the default unkeyed stream (S01_ref, S01_void_L4.0, E03_null60 summaries show no `keyed_rng`; `e07_digi.py` does not key), so the flips contain digitisation noise: valid but less powerful. a values are therefore comparable in definition to Stage 1; the keyed Stage 1 flips are all physical.

## (e) F3: kernel widths of the keyed null (`kernel_digi_nosmear.json`, `kernel_digi.json`)
| width (p68/1.51, deg) | standard sample (E02, n 5968) | E10 null r2+r3 (n 3040) |
|---|---|---|
| K reco-vs-arrival, sigma_add 0 | 2.347 +- 0.015 (fit 2.35) | 2.418 +- 0.024 (+3.0 %, 2.5 sigma; fit 2.38) |
| K, sigma_add 3.46 | same | 2.553 +- 0.026 (+8.8 %, as intended by the smearing) |
| M arrival-vs-sampled | 1.459 +- 0.025 (fit 0.86 = bound) | 1.361 +- 0.036 (-6.7 %, -2.2 sigma; digitisation independent) |
Keyed unsmeared K matches the standard K within 3 % (fit values 2.40/2.35 vs 2.35); the difference is not a keyed-RNG artefact visible beyond the window/X sample difference. M's fit pins at its 0.86 deg lower bound in every sample, so the p68 width is the usable comparison. Templates use the standard K, so smeared data are ~9 % wider than the kernel: a few-% second-order effect on a, not corrected.

## (f) F1: sigma_intr (`sigma_intr.json`) and sigma_add
- The Amendment C estimator is undefined for this tracker: layers are XYXY, so each projection has 2 hits and a 2-parameter line has 0 dof (leverage 1, residual identically 0; verified numerically, max 0).
- Substitute (truth-based, E_entry > 10 GeV, MIP, n = 697/layer): residual x_reco - u_true is bimodal (branches +-8.2 mm, the documented position3 step). RMS vs truth 9.7 (X) / 10.6 (Y) mm. Intra-branch core (MAD sigma): 1.50 (X), 2.19 (Y) mm; combined **sigma_intr = 1.88 mm**. Intra-branch RMS is tail-inflated (4.7/5.8 mm).
- sigma_add (total 3.5 / 4.0 / 4.5 mm): 2.95 / 3.53 / 4.09 mm with 1.88; 2.87 / 3.46 / 4.03 with the 2 mm default. The applied `digi` (3.46) differs by 0.07 mm. A 4 mm total is only meaningful in the core sense: the full hit RMS vs truth is already ~10 mm (PI decision: which definition the paper's 3.5-4.5 mm uses).

## (g) Stage 2 sizing (`stage2_digi.json`, `stage2_options.json`; g = 0.118, 3.348 ms/event at 32 thr; null at N(L2), seeds distinct)
| station | L2 N (h) | L3 N (h) | L4 N (h) | null N (h) | station h |
|---|---|---|---|---|---|
| sw_stairs | 28.8M (26.8) | 14.3M (13.3) | 5.7M (5.3) | 28.8M (26.8) | 72.2 |
| T06 L2-4 | 31.0M (28.8) | 15.8M (14.7) | 6.5M (6.0) | 31.0M (28.8) | 78.4 |
| T10 L3, L4 only | - | 16.9M (15.7) | 7.0M (6.5) | 16.9M (15.7) | 37.9 |
Total **188.5 h** vs 60 h budget (3.1x over); with T10 L2 (32.6M, +44.9 h) **233.4 h**. Options (h): drop L2 everywhere 105.3; drop T10 150.6; drop T10 and L2 67.3; all-as-specified fits 60 h only at sigma_a targets x1.77 (0.35/0.27/0.27). sigma_add = 0 gives 191.6 / 237.3 h. Per spec M2 the PI must ask the user before exceeding the budget.

VERDICT NOTE: gates (a),(b) pass (b at the lower k edge, weak power); (c) inconclusive; Stage 2 as specified is not launchable in budget.

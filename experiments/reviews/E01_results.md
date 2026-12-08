# E01 — results summary (analysis of the full runs R2–R5)

Date: 2026-12-04. Inputs: `runs/E01_R{2,3,4,5}/digi_{as_fitted,continuous}/`,
`runs/E01_analysis/{e01_defocus.json, maps_*/e01_maps.json}`, legacy
`runs/E00_sw_stairs_15m_az61`. Every number below is machine-readable in those
JSONs and in `experiments/results.jsonl`.

**Validity legend:** ✅ valid · ⚠️ BIASED — absolute rate/acceptance/
transmission invalid pending the generator fix · ⏳ pending.

**Runs.** R2 full/tunnel-off 2M, R3 full/tunnel-on 2M, R4 sky 2M, R5 tunnel-on
E_min 1 GeV 300k. Exposures 69 208.8 / 69 208.8 / 16 190.2 / 3 098.34 s.
Seeds 12345/67890, 32 threads.

## Selection and efficiency (R3, `as_fitted`)

| quantity | value | label |
|---|---|---|
| ntuple events / true 4-layer primary crossings | 124 525 / 22 538 | ✅ |
| signal tracks (primary-crossed 4-of-4) | 22 093 | ✅ |
| reconstruction efficiency (signal / 4-layer) | 0.980 | ✅ |
| MIP cut (Q_tot 2–25 kADC, r ≤ 0.5) efficiency / purity vs signal | 0.966 / 0.970 | ✅ |
| noise-only layer clusters / 4-fold tracks with a noise-only layer | 159 080 / 69.7 % | ⏳ model |
| 3-of-4 events (not fittable in X,Y,X,Y) | 31 | ✅ |

## Rate (R3) — ⚠️ BIASED (defocusing 1.5×)

| sample | tracks | rate [s⁻¹] |
|---|---|---|
| signal (baseline) | 22 093 | 0.3192 |
| all (background-inclusive bound) | 72 793 | 1.0518 |
| mip (reco-implementable) | 22 001 | 0.3179 |
| clean (four pairs) | 9 747 | 0.1408 |
| legacy E00 2-plane (`E00_sw_stairs_15m_az61`) | 3 158 | 0.4563 |

Full/legacy integral ratio **0.700** (not a same-selection efficiency).

## Transmission (R3/R4) — ⚠️ BIASED ≈2.3× high

Median per-bin **0.191** (relative error ~17 %/bin); 0.214 at θ = 2.5°,
0.196 at 22.5°, 0.184 at 47.5°. Estimated true value ≈0.08.

## Acceptance (R4 sky, signal) — ⚠️ BIASED low

Integral **243 cm² sr**; A(2.5°) = 319 cm², A(22.5°) = 178 cm²,
A(47.5°) = 12 cm². Straight-line geometric acceptance (✅ valid) is
1437 → 32 cm² over the same θ range.

## Angular resolution (R3, signal) — ✅ valid (bracket)

| mode | n | 68 % | 95 % | θ bias |
|---|---|---|---|---|
| `as_fitted` (baseline) | 22 093 | **3.05°** | **4.22°** | −0.05° |
| `as_fitted`, clean | 9 747 | 3.03° | 4.16° | +0.04° |
| `continuous` | 22 093 | **0.73°** | **2.14°** | −0.06° |
| `continuous`, clean | 9 747 | 0.58° | 1.09° | −0.02° |

Bracket **0.6–3.1° (68 %) / 1.1–4.3° (95 %)**; `all` sample 53.7° is the
noise model, not the detector. Uniform −0.81 cm phase shifts positions by
−0.810 cm and leaves angles bit-identical.

## Efficiency vs θ (R3) — ✅ valid (ratio)

0.977 (2.5°) · 0.975 (22.5°) · 0.957 (32.5°) · 0.922 (42.5°) ·
0.787 (47.5°) · 0.49 (52.5°); zero above 57.5°.

## Tunnel effect (R3/R2) — ✅ valid

Common-bin, rate-weighted integral **1.0296 ± 0.0099** vs prediction
**1.0737** on the same 366 bins (sim/pred **0.959**); vertical bin 1.085 vs
1.078. Mean rock/tunnel path 47.6 / 1.57 m. H1 confirmed in sign; the
straight-line model over-predicts by ~4 % (4σ).

## Legacy vs full — ratio valid, absolute ⚠️

Integral 0.700; per θ: 1.33, 0.89, 0.76, 0.56, 0.14 at 2.5/12.5/22.5/37.5/
47.5° (low-θ excess consistent with bin migration). Not a detector efficiency.

## Sim vs measured (R3 signal vs `position3`)

| observable | sim | measured | KS |
|---|---|---|---|
| Q_tot vertical median [ADC] | 10 156 | 10 911 | D = 0.215, p ≈ 0 |
| sharing r mean | 0.254 | 0.365 | D = 0.385, p ≈ 0 |
| multiplicity L0–L3 | 2.99/3.46/3.01/3.10 | 3.075/3.613/3.123/3.352 | χ²/ndf 189/52/164/76 |
| reco θ median | 21.73° | 21.75° | D = 0.0125, p = 0.070 |

## E_min truncation (R5) — ⚠️ BIASED (confounded)

R5/R3 integrated signal rate **1.024 ± 0.033** (each run with its own
exposure); R3's 7.45 GeV floor costs at most ~5 % → negligible.

## Generator defocusing (review r2 #1, blocker)

| quantity | value | label |
|---|---|---|
| geometric (straight-line) fraction reaching ≥1 layer | 0.2833 | ✅ |
| geometric fraction crossing all 4 layers | 0.0408 | ✅ |
| R4 sky observed ≥1 / all 4 | 0.0834 / 0.0135 | ⚠️ BIASED |
| loss factor, sky (≥1 / all 4) | 0.294 / 0.330 (3.4× / 3.0×) | ⚠️ |
| R3 4-of-4 truth rate / prediction | 0.3257 / 0.4837 Hz = **0.673** | ⚠️ |
| R3 loss vs opacity 59/68/89/109 m.w.e. | 0.685 / 0.678 / 0.642 / 0.678 | ⚠️ |
| sky deflection median / p68 | 0.073° / 0.110° (Highland air 0.86°/p) | ✅ |
| derived lateral displacement at 10.6 GeV | 0.41 m (beam spot 3.2 m/p) | ✅ |

Artifacts: `runs/E01_analysis/e01_defocus.json`,
`fig_defocus_{sky,lossmap,opacity}.png`, `maps_as_fitted/`, `maps_continuous/`.
Report: `reports/setup_report.html` (self-contained) + `reports/setup_report.md`.

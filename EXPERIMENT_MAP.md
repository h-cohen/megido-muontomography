# Experiment map — 2026-12-16

| ID | Question | Status | Key result | Evidence | Next |
|---|---|---|---|---|---|
| E00 | Migrated code + G4 11.4.3 trustworthy? | done | exact exposure, event-identical hits | `reviews/E00_baseline_comparison.md` | — |
| E01 | Baseline: tunnel + 92 bars + digitisation | done | resolution 0.73–3.05°; generator defocusing fixed in E02 | `reviews/E01_r2.md` | — |
| C01 | Flux calibration vs measured sky | OPEN | s = 0.864 ± 0.014; sim geometry = DAQ file; reco lever arm suspected | `reviews/C01_notes.md`, `C01_detector_params.md` | user: reco lever-arm line |
| E02 | Zenith void scan (L 0.3–2 m) | VALID | targeted L_min(3σ, 2 %) 1.5 m at 90 d | `reviews/E02_results.md` | — |
| S01 | Fast model (surrogate) validation | ACCEPTED | joint a = 1.107 ± 0.062 (9 anchors) | `reviews/S01_anchors.md` | carry ±10 % scale |
| E03 | Off-zenith single-station atlas | VALID (targeted, α ≤ 30°); Q2 provisional | L_min 90 d: 1.19 m (0°), 1.68 (30°), ≥ 2.2 (45°) | `reviews/E03_results.md`, `E03_atlas_r1.md` | — |
| E04 | Robust (blind) detection with systematics | PROVISIONAL | blind reach only for δ ≤ 1 % or ℓ = 10 m | `reviews/E04_results.md` | multi-station, external constraints |
| E06 | Tunnel station survey | VALID (geometry) | 142 candidates | `reviews/E06_notes.md` | — |
| E07 | Multi-station joint detection | closure NOT valid (r2) | shape consistent 2/8 stations; sw_stairs ~10σ dipole; T13 out of S(X); k ≈ 0.63 | `reviews/E07_closure.md`, `E07_closure_r1.md`, `E07_closure_r2.md` | regenerate closure.json → Phase C with per-station shape nuisance |
| E08 | 3D reconstruction (cafeteria SIRT/TV) | planned | — | PROGRAM §4 | re-choose anchor with rate term; hit smearing |
| E10 | 2–3 detectors, one air void L 1–4 m: detection, 3D localisation, surrogate validity | **VALID** (r2 APPROVE, 12-26) | joint a 1.243 ± 0.080 (θ<36°); L_min(3σ,90 d) sw+T06 1.18–1.66 m by floor; 3rd station ≤ 5.5 % → stop at 2 | `reviews/E10_results.md`, `E10_results_geant4.md`, `E10_capability.md` | accept conditional on 4 % shape floor; floor dominates; A₄ edge; T10 a +1.9σ |
| E09 | Deployment optimisation | planned | — | PROGRAM §4 | after E08 |

Stop rules: per spec. Viewer: V6 (`reports/scene_viewer.html`); V7 after E07/E08. Status report: `docs/status/` (ACCEPTED/VALID only).

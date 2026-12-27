# Research state (compact) — 2026-12-27

## Goal / phase
- Goal (user): analyse the real detector with Geant4 simulation normalised to the **calibrated flux** (measured open sky × simulated transmission), and quantify how well voids of different size and location are detected. Part 1 = one station; Part 2 = multiple stations + 3D reconstruction (cafeteria SIRT/TV method). Program: `experiments/specs/PROGRAM_void_capability.md`.
- Phase: Part 1 done for targeted detection (E02, S01, E03; E04 provisional). Part 2: E07 failure traced to a 0.479 m generator disk; E10 multi-station study redone and VALID (`experiments/reviews/E10_results.md`).

## Key evidence (validated)
- E02 zenith void scan — `experiments/reviews/E02_results.md` (VALID).
- S01 fast model (surrogate) — `experiments/reviews/S01_anchors.md`: ACCEPTED, joint a = 1.107 ± 0.062 (9 anchors); 1.108 ± 0.061 with 11 terms.
- E03 single-station atlas — `experiments/reviews/E03_results.md` + `E03_atlas_r1.md`: targeted L_min(3σ, 90 d, D/D_rock 0.5) 1.19 m zenith, 1.68 m at 30°; VALID for α ≤ 30° only.
- E06 station survey (VALID, geometry). Sim detector geometry = cafeteria DAQ file (`experiments/reviews/C01_detector_params.md`).
- Fig 1 like-for-like check (fast model, no systematics, vs Geant4; α = 0°, D/D_rock = 0.5): agree at 7 d (1.50 m), 90 d (1.00 m), 1 yr (~0.70 m); 30 d differs by one size-grid step (1.20 vs 1.50 m).

- E10 multi-station (VALID, 12-26) — `experiments/reviews/E10_results.md`: joint a 1.243 ± 0.080 (Geant4, 3 stations, θ_det < 36°, accept conditional on 4 % shape floor); L_min(3σ, 90 d, air) sw+T06 1.18 stat / 1.24 E04 / 1.66 diag4 m; 3rd station ≤ 5.5 % → recommend 2 stations; floor-limited.

## Provisional / open
- E10 open: null-shape floor 4–5 % (smooth) + k 0.92–1.06 dominate; analytic A₄ edge (use Geant4 acceptance); T10 a/ty offset.
- E07 closure: superseded by E10 (root cause: generator disk). T13 still outside S(X) v2 at X < 40 m.w.e.
- E04 blind detection: provisional (b′ linearisation floor).
- C01 slope scale s = 0.864 ± 0.014: hypothesis A (measured reco divides by ≈ 36.8–37.7 cm). **Awaiting user**: lever-arm line in the cafeteria reco.
- Hit smearing σ_add 3.53 mm implemented (E10, opt-in in digitisation).

## Status report (deliverable, user-facing)
- `bash scripts/make_status_report.sh` → `docs/status/status_report.{html,pdf}` (2 pages), archive `docs/status/archive/`, one line per build in `docs/status/GENERATION_LOG.md`. All text/captions/figure specs in `tools/report/report_config.yaml`; code `tools/report/build_status_report.py`; tests `tests/test_status_report.py` (8). Only ACCEPTED/VALID content; E07 appears automatically when a review `experiments/reviews/E07_closure_r*.md` says `VERDICT: APPROVE`.
- User-approved conventions: short "Y vs X" titles (Fig 1 title carries the case α = 0°, D/D_rock = 0.5), 1–2 sentence captions, legends name the source (fast model / Geant4), plain language.

## Pointers
- Next actions: `HANDOFF.md`. Decisions: `DECISIONS.md`. Experiments: `EXPERIMENT_MAP.md`. Run ledger: `experiments/results.jsonl`. Viewer: `reports/scene_viewer.html` (V6). Data provenance + private refs: `DATA.md`.

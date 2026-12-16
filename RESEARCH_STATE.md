# Research state (compact) — 2026-12-16

## Goal / phase
- Goal (user): analyse the real detector with Geant4 simulation normalised to the **calibrated flux** (measured open sky × simulated transmission), and quantify how well voids of different size and location are detected. Part 1 = one station; Part 2 = multiple stations + 3D reconstruction (cafeteria SIRT/TV method). Program: `experiments/specs/PROGRAM_void_capability.md`.
- Phase: Part 1 done for targeted detection (E02, S01, E03; E04 provisional). Part 2: Geant4 runs done (E07); per-station closure reviewed and NOT valid yet → Phase C must add a per-station shape nuisance.

## Key evidence (validated)
- E02 zenith void scan — `experiments/reviews/E02_results.md` (VALID).
- S01 fast model (surrogate) — `experiments/reviews/S01_anchors.md`: ACCEPTED, joint a = 1.107 ± 0.062 (9 anchors); 1.108 ± 0.061 with 11 terms.
- E03 single-station atlas — `experiments/reviews/E03_results.md` + `E03_atlas_r1.md`: targeted L_min(3σ, 90 d, D/D_rock 0.5) 1.19 m zenith, 1.68 m at 30°; VALID for α ≤ 30° only.
- E06 station survey (VALID, geometry). Sim detector geometry = cafeteria DAQ file (`experiments/reviews/C01_detector_params.md`).
- Fig 1 like-for-like check (fast model, no systematics, vs Geant4; α = 0°, D/D_rock = 0.5): agree at 7 d (1.50 m), 90 d (1.00 m), 1 yr (~0.70 m); 30 d differs by one size-grid step (1.20 vs 1.50 m).

## Provisional / open
- E07 closure (`experiments/reviews/E07_closure.md`, reviews r1/r2 CHANGES_REQUIRED): shape consistent at 2/8 stations, ~10σ ty-dipole at sw_stairs, T13 outside S(X) v2, k ≈ 0.63 generator normalisation, two-station anchor under-powered.
- E04 blind detection: provisional (b′ linearisation floor).
- C01 slope scale s = 0.864 ± 0.014: hypothesis A (measured reco divides by ≈ 36.8–37.7 cm). **Awaiting user**: lever-arm line in the cafeteria reco.
- Sim hit resolution ≈ 2 mm vs paper 3.5–4.5 mm → add realistic smearing before E08.

## Status report (deliverable, user-facing)
- `bash scripts/make_status_report.sh` → `docs/status/status_report.{html,pdf}` (2 pages), archive `docs/status/archive/`, one line per build in `docs/status/GENERATION_LOG.md`. All text/captions/figure specs in `tools/report/report_config.yaml`; code `tools/report/build_status_report.py`; tests `tests/test_status_report.py` (8). Only ACCEPTED/VALID content; E07 appears automatically when a review `experiments/reviews/E07_closure_r*.md` says `VERDICT: APPROVE`.
- User-approved conventions: short "Y vs X" titles (Fig 1 title carries the case α = 0°, D/D_rock = 0.5), 1–2 sentence captions, legends name the source (fast model / Geant4), plain language.

## Pointers
- Next actions: `HANDOFF.md`. Decisions: `DECISIONS.md`. Experiments: `EXPERIMENT_MAP.md`. Run ledger: `experiments/results.jsonl`. Viewer: `reports/scene_viewer.html` (V6). Data provenance + private refs: `DATA.md`.

# Research state (compact) — 2026-12-08

## Goal / phase
- Goal (user): analyse the real detector with Geant4 simulation events normalised to the **calibrated flux** (measured open sky × simulated transmission), and quantify how well voids of different size and location are detected: Part 1 one station, Part 2 multiple stations + 3D reconstruction (cafeteria SIRT/TV method). Program: `experiments/specs/PROGRAM_void_capability.md`.
- Phase: Part 1 mostly done (E02, S01, E03 targeted, E04 provisional); Part 2 Geant4 runs done (E07), analysis starting.

## Key evidence (validated)
- E02 zenith void scan — `experiments/reviews/E02_results.md` (VALID).
- S01 fast model (surrogate) — `experiments/reviews/S01_anchors.md`: ACCEPTED, joint a = 1.107 ± 0.062 over 9 Geant4 anchors.
- E03 single-station atlas — `experiments/reviews/E03_results.md` + `E03_atlas_r1.md`: targeted L_min(3σ, 90 d, D/D_rock 0.5) 1.19 m zenith, 1.68 m at 30°; VALID for α ≤ 30° (csv `viewer_safe`).
- E06 station survey (VALID, geometry). Detector geometry = cafeteria DAQ file `docs/reference/detector/parameters.data` (`experiments/reviews/C01_detector_params.md`).

## Provisional / open
- E04 blind detection: provisional; Q2 blind reach not claimable (b′ linearisation floor, threshold sensitivity).
- C01 calibration: slope scale s = 0.864 ± 0.014 — sim geometry confirmed; the measured-data reco divides by ≈ 36.8–37.7 cm instead of 31.5 cm (hypothesis A). **Awaiting user**: the lever-arm line in the cafeteria reco/HistsOut producer.
- Sim hit resolution ≈ 2 mm vs paper 3.5–4.5 mm → add realistic smearing before E08.

## Running / next
- task55: E07 record fix + per-station closure + two-station void anchor → `experiments/reviews/E07_closure.md`.
- Then E07 Phase C joint analysis (spec §Phase C; add second-order pose term to b′), E08 reconstruction, E09 deployment, viewer V7.
- Status report: `scripts/make_status_report.sh` → `docs/status/` (only ACCEPTED/VALID content).

## Pointers
- Decisions: `DECISIONS.md`; experiments: `EXPERIMENT_MAP.md`; handoff: `HANDOFF.md`; run ledger `experiments/results.jsonl`; viewer `reports/scene_viewer.html` (V6).

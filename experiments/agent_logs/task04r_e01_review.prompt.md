# Review E01 implementation (round 1) — independent reviewer

Follow `WORKFLOWS/experiment-review.md` and `PROMPTS/experiment-review.md`. Spec: `experiments/specs/E01_ready_baseline.md`. Implementation notes: `experiments/reviews/E01_implementation_notes.md`, `runs/E01_pilots_summary.json`. Calibration source: `docs/measured_data_characterization.md`. Code: `sim/` (DetectorConstruction, Actions, megiddo_sim.cc), `tools/geometry/g4check/g4check.cc`, `tools/analysis/{digitisation,digitise_reco,compare_pathlength,bar_edep_peak}.py`, `configs/digitisation/position3_v1.yaml`, `configs/geometry/sw_stairs_15m_az61_full.cfg`, `tests/`.

Check the checklist, and specifically these PI concerns (give evidence file:line for each):
1. **Pitch-phase / position convention.** Pilot gives 68 % containment 0.81° with one phase and 3.0° with the "next-cell" variant. In simulation the true local hit position is known (edep-weighted true position in `bars`). Is the reco position convention consistent with the bar geometry in `detector_bars.csv` / the G4 bars (bar index ↔ coordinate, apex orientation, layer z incl. apex-up offset, X/Y layer assignment, asic_to_layer)? Quantify per-layer mean and RMS of (reco − true) position on the pilot data for both phases. The correct convention is the one with ~zero mean bias; say which, and whether the 3.0° variant is simply wrong.
2. **Units/normalisation:** charge conversion (edep → ADC via 6545 ADC/cm MIP-equivalent), noise per layer via asic_to_layer, threshold, noise-hit Poisson rate; exposure-per-event identical across modes; site-frame rotation (azimuth 61°, clockwise from north convention as in legacy).
3. **Before-envelope rock/tunnel accumulation** correctness and the secondary-kill region rule (no double counting of edep, delta rays kept inside detector).
4. **Selection for maps:** rate/transmission/acceptance must use reconstructed tracks (4-of-4 default, 3-of-4 variant), with truth-angle maps alongside. Is the code ready for that?
5. Legacy mode untouched (S1) and anything that would invalidate the 2M runs (seeds, thread count, output size).
You may run quick read-only checks / small python on the pilot outputs in `runs/E01_pilot_*` (uv run). Do not edit code.

Write `experiments/reviews/E01_r1.md`. Final reply (<=20 lines): `VERDICT: APPROVE` or `VERDICT: CHANGES_REQUIRED` + numbered issues (severity, file:line, one sentence), plus the per-layer bias/RMS numbers for concern 1.

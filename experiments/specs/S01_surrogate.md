# S01 — Geant4-calibrated surrogate forward model for void signals

Part of the PROGRAM (§1.3, §2). Strategy amended 2026-12-06 after E02 (see DECISIONS): Geant4 paired templates for L ≤ 1 m are MC-limited.

## Question / decision
Can a fast forward model, built from Geant4 ingredients, predict a void's expected signal for any (location, size, station)? It must be accurate enough that the capability atlas (E03–E09) can be dense rather than limited to a few Geant4 points.

## Model
For station p and angular bin i:

μ_i(void) = Σ_j K_ij · r⁰_j · [S(X_j − ΔX_j) / S(X_j)]

- **r⁰_j:** the Geant4 null rate. Where Geant4 occupancy is low, use the smoothed null, or the ray-traced X with S(X).
- **X_j:** the opacity along bin j. ΔX_j = ρ × chord through the void, with the chord **averaged over the detector aperture** (sub-rays over W′ = W − D|t′|; cafeteria §6) and over the bin's solid angle (≥ 16 sub-directions).
- **S(X):** survival vs opacity, fitted to the Geant4 null (E02 `surrogate_inputs`, plus the 3e6 full-acceptance null), using a smooth monotone fit in log S. Also report the CSDA prediction for comparison.
- **K:** the angular migration kernel (multiple scattering + resolution), as a function of X. Estimate it from Geant4 truth vs reco directions on the null (high statistics), not from flips.
  - The parametrisation is free: e.g. a 2-D Gaussian with σ(X) and tails.
- **Average transmission, not chord.** Average exp-like survival ratios over the sub-rays before binning.

## Validation (the critical gate)
1. **Null closure.** On the 3e6 null and the E02 reference, the surrogate r⁰ prediction from ray-traced X + S + K must agree with Geant4 per bin: χ² p > 0.01 over occupied bins, no structured residual > 2%.
2. **Combined-amplitude test on E02.** Fit one common amplitude a, jointly across all six L, to the measured paired Δr maps, using the surrogate templates (correct the flip-noise variance for "moves"). Require a = 1 within 2σ, with σ_a ≤ 0.25.
3. **Large-ΔX anchors** (new Geant4, paired, standard generator, θ ≤ 17°):
   - L = 4 m and 3 m cubes at the E02 location;
   - one 1 × 1 × 6 m vertical chimney (large chord along the line of sight, small angular size).
   
   Each must have a measured/expected amplitude within 2σ, with σ ≤ 20%, and the matching shape (χ² p > 0.01).
   - Check the cover: a 4 m cube must keep ≥ 1 m of rock above it and below it (overburden 28.8 m). Size N so the paired 3×3 window error is ≤ 15%. Estimate from E02 scaling first.
   - **Budget:** ≤ 20 h at 32 threads, ≤ 10 GB.
4. **Off-axis anchors** are delegated to E03 (the angular-window generator), using the same criteria.

## Outputs
- `tools/surrogate/` (library + CLI), with tests
- `runs/S01_*` (fits, validation)
- `experiments/reviews/S01_notes.md`
- records in `results.jsonl`

The surrogate's speed target is ≤ 1 s per (void, station) map, for the E03 dense grid of ~10³ configurations.

## Accept / stop
- **Accept:** if 1–3 pass, templates are badged "surrogate, G4-validated".
- **Partial pass** (e.g. the amplitude is biased but stable): calibrate one scale factor with its error, and carry it as a systematic.
- **Failure:** the atlas is restricted to Geant4 anchors. The PI informs the user before spending any further compute.
- Independent review before the step-3 Geant4 runs.

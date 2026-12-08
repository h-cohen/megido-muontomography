# Review C01 pilot before the full run (round 1 of max 2) — independent reviewer

Follow `WORKFLOWS/experiment-review.md`. Do not edit code. No Geant4 runs longer than 20 min, at ≤ 8 threads (a shared machine; the E02 scan holds 32 threads, do not touch it). Short Python checks on existing outputs are fine.

## Inputs
- `experiments/specs/C01_flux_calibration.md`
- `experiments/specs/PROGRAM_void_capability.md` §1–2
- `experiments/reviews/C01_notes.md`
- `tools/analysis/flux_calibration.py`, `tests/test_flux_calibration.py`
- `scripts/run_c01.sh`
- `runs/C01_*` (fit.json, the audit, figures)
- `data/measured/HistsOutSkyRoofPos0_runs37-57.root`
- `docs/measured_data_characterization.md`, `docs/sim_chain_evidence.md`

## The PI's central concern
The pilot gives k = 1.274 ± 0.033: the data rate is 27% ABOVE the muon-only simulation. It also gives a large shape tilt, Δn = +3.55 ± 0.27, meaning the data are steeper or more vertical than the Guan muon model. C01's purpose is to scale the muon flux used UNDERGROUND (> 10 GeV muons through ~29 m of rock). If the excess is not muons, then applying k to underground predictions is wrong.

Assess these hypotheses, quantitatively where the data allow:
1. **Soft or non-muon component at sea level** passing 4-of-4 plus the cuts: electrons, positrons and gammas that convert, protons, and multi-particle air-shower events. This component is known to be steeper in zenith angle than muons. Use literature magnitudes and/or a ≤ 20 min Geant4 test with e± or p at sea-level spectra, and say whether it can explain +27% and Δn ≈ +3.5.
2. **Guan model error at low E** (E_min 0.2 GeV; the bulk of the sky rate is < 4 GeV).
3. **Selection or digitiser mismatch.** For example, the flag threshold (3.0–3.4 kADC), noise-fake tracks, the efficiency set to 1, or multiplicity.
4. **Live time or dead-time errors** (1257 × 0.4 h).
5. **Geometry and acceptance errors**: bar geometry, layer spacing, the rooftop surroundings.

Are there features in the measured file that discriminate between them? Look for anything in the 57 HistsOut objects: charge or position distributions, cluster multiplicity, the event-rate time profile, pressure correlation. Compare those features with the simulated muon sample.

## Also check
- **Fit validity:** the Barlow-Beeston-lite treatment, the bin exclusions, the stability tests, and the 68% coverage test.
- **Comparability:** the projection-angle convention and the bit-identical `mip_all` reproduction.
- **Full-run plan:**
  - Is the "MC ≤ ½ data error per bin" target necessary?
  - Is the tight disk (r = 0.479 m) acceptable for the open sky, given there is no rock-scattering halo?
  - Is the proposed 12.96 M-event plan sufficient?

## Recommendation required
What should C01 deliver for the underground capability program?

(a) k applied as is.
(b) k with a soft-component model, so that only a muon-only k* is applied underground.
(c) Calibrate only what transfers to the underground muons: the detector efficiency and acceptance. Keep the high-energy flux normalisation as a nuisance prior, from the literature spread of ±X%.
(d) Something else.

State the minimum extra simulation or analysis needed to decide.

## Output
Write `experiments/reviews/C01_r1.md`.

Reply in ≤ 15 lines:
- `VERDICT: APPROVE` or `VERDICT: CHANGES_REQUIRED`
- the ranked hypotheses, with evidence
- the recommendation (a/b/c/d) and the minimum next step

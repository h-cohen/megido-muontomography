# E04 — Systematics-robust detection: correlated systematics model + data-driven backgrounds

Part of PROGRAM §3. Status: spec, 2026-12-06. No new Geant4 transport; reweighting and toys only.

## Question / decision
E02 showed that a flat, uncorrelated per-bin σ_sys of 2% makes blind detection impossible for every L ≤ 2 m. The question: with a *physical* model of how the expected map can be wrong, and with detection methods that exploit the fact that real model errors are smooth while voids are local, what blind (Q2) and targeted (Q1) reach is honestly achievable?

This decides:
- the realistic blind atlas, for E03/V6;
- how much Part 2 (multi-station) has to buy back.

## Hypothesis
Most of the model error is smooth across the sky: normalisation, spectral slope, mean density, tilt, sky dipole. A method that fits a smooth background recovers most of the σ_sys = 0 reach. The residual limit is set by small-scale rock **inhomogeneity** (amplitude δ, correlation length ℓ). Voids comparable in size to ℓ are hard to tell from inhomogeneity.

## Systematics model
Each item is a nuisance field over the (tx, ty) map of a station. Values follow PROGRAM §3 and §1b.6.

| # | Nuisance | Implementation | Prior |
|---|---|---|---|
| 1 | Overall normalisation (> 10 GeV flux × efficiency) | global scale | ±15% |
| 2 | High-energy spectral index | per-event weight E^(−Δγ) on the Geant4 null (true E0 is in the ntuple); recompute the map | Δγ ±0.05 |
| 3 | Mean rock density | per-bin map via S(X·(1+δρ)) with the surrogate's S, or by reweighting | ±0.2 g/cm³ on 2.3 |
| 4 | Density inhomogeneity | Gaussian random field in 3D, with amplitude δ and correlation length ℓ. Project it along each bin's ray bundle (surrogate ray tracer) → opacity perturbation → rate perturbation | sweep δ ∈ {1, 3, 5}%, ℓ ∈ {1, 3, 10} m |
| 5 | LiDAR surface error | correlated vertical surface shift field (amplitude 0.2 m, ℓ = 5 m) → path-length change | — |
| 6 | Station pose | azimuth ±0.5°, tilt ±0.5°, position ±0.05 m → remap the bins | — |
| 7 | Sky azimuthal structure | dipole 6.4% peak-to-peak at tan θ = 0.5 (cafeteria measurement), × survival-weighted underground dilution, estimated | — |
| 8 | Template MC/model error | from S01, as in E02 | — |

## Detection methods (each calibrated on toys that include ALL of the systematics above)
- **(a) Flat σ_sys** (the E02 baseline), for reference.
- **(b) Profile likelihood** with nuisances 1–3, 5, 6, 7 as parametric templates (linearised, Gaussian priors). Inhomogeneity (#4) enters only through the toys, i.e. it is unmodelled. This shows the cost of ignoring it.
- **(b′)** As (b), plus #4 modelled as a Gaussian-process covariance on the map (the projected inhomogeneity covariance). This is the "correct model" upper bound.
- **(c) Data-driven smooth background.** Fit a low-order smooth surface to data/null in log space: 2D Legendre/Chebyshev order k ∈ {2, 4, 6}, or a thin-plate spline with a fixed smoothing. Search the residual map with the E02 blind scan (windows {1, 2, 4, 8}) or the targeted matched filter.
  - The order k, or the smoothing, is fixed *before* looking at the signal toys, from null toys only (registered).
  - Report the signal absorption by the background fit, as a function of L and location.

## Metrics
For each method × (δ, ℓ) scenario × L ∈ E02 sizes (E02 location; E03 locations when available):
- targeted Z_A(T) and T_det;
- blind 50/90% power T_det, with honest calibration: null-p uniformity, KS-gated;
- false-alarm rate;
- the signal absorption fraction (method c).

Output: the **realistic** L_min(T) per scenario, replacing the flat-σ rows as the atlas default. The flat-σ grid is kept as a reference.

## Implementation notes
- Reuse `tools/analysis/void_detection.py` (toys, scan, KS gate) and `tools/surrogate/` (ray bundles, S(X)).
- The inhomogeneity field: generate in 3D over the region of the hill seen by the station (FFT GRF on a 0.5 m grid), with ≥ 200 realisations per (δ, ℓ). Seeded.
- Toys: ≥ 10⁴ null toys per method/scenario for the global p (tail fit where sparse, as in E02); ≥ 10³ signal toys.
- Compute budget: CPU ≤ 16 threads, ≤ 24 h in total. No Geant4.

## Acceptance / stop
- **Calibration:** every method's null p-values are uniform under the full systematics model (KS α = 0.01), or the method is reported "not calibrated" and not used.
- **Absorption:** quantified, with a < 30% loss at L ≥ 1 m for the adopted method; otherwise lower the order.
- **Stop:** if (c) at its registered order recovers ≥ 80% of the σ = 0 blind reach for δ ≤ 1%, it becomes the atlas default. If no method is calibrated for δ ≥ 3%, report blind detection as "not achievable from one station" for that scenario. That result motivates Part 2.

## Artifacts
- `tools/analysis/systematics_model.py`, `tools/analysis/robust_detection.py`, with tests
- `runs/E04_*`
- `experiments/reviews/E04_results.md`
- figures `reports/figures/E04_*.png`
- records
- viewer manifest `tools/viewer/studies/E04.json` (systematics-scenario selector, V6)

Independent review of the implementation and toy calibration before the atlas numbers are adopted.

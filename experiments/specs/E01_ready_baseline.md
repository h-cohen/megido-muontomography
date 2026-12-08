# E01 — Ready baseline: tunnel-aware geometry + real 92-bar detector + measured-calibrated digitisation (sw_stairs_15m_az61)

## Decision this experiment informs
(1) Whether the setup is in order for the (deferred) void phase — user verifies via the setup report. (2) How much the legacy ideal model (no tunnel, 2 ideal planes) biases rate/transmission/acceptance; i.e. whether all later work must use the full model. (3) The baseline angular resolution, acceptance and reconstruction efficiency that the void phase will build on.

## Research question
For the installed position sw_stairs_15m_az61, with the tunnel included and the real detector digitised as measured: what are the expected rate map, transmission map, acceptance A(θ,φ), reconstruction efficiency and angular resolution, and how do they differ from the legacy ideal model?

## Hypotheses (falsifiable)
- H1: Including the tunnel raises the rate in directions crossing the gallery by ≳ the removed opacity predicts (straight-line opacity reduction from `pathlength.npz` vs no-tunnel), ~5 % vertically.
- H2: Angular resolution (68 % containment of reco–true space angle) is O(1–3°), dominated by bar pitch / layer lever arm (31.5 cm), not by multiple scattering in the detector.
- H3: Digitised simulated observables (charge-sum spectra, sharing ratio, multiplicity, position distribution) match measured `position3` distributions within shape (to be quantified; no tuning beyond spec parameters).

## Scope (no voids)
No void / anomaly injection (deferred by user). No change of flux model, E_min rule, rock material/density, or physics list except as stated below. Known limitations kept and documented: sea-level flux, homogeneous CaCO3 2.3 g/cm³, E_min truncation (quantified by S5 only).

## Method
### Geometry (C++ `sim/`)
- Keep legacy `Terrain` tessellated solid. Add `Tunnel` (air) from `tunnel.tmesh` (`tunnel_mesh` cfg key) as daughter of Terrain; detector envelope (air box, det_* keys) as daughter of Tunnel at the configured position/azimuth; 92 bars as `G4ExtrudedSolid` from `detector_bars.csv` (reuse g4check construction; material `G4_PLASTIC_SC_VINYLTOLUENE` in both sim and g4check — fix the polystyrene inconsistency). Remove the legacy `Cavity`/planes only in the new mode.
- Config switch `geometry_mode = legacy | full` (+ `tunnel = on|off` in full mode) so legacy results remain reproducible bit-for-bit (E00 must still pass).
- Overlap check at construction (`CheckOverlaps`) in full mode.
### Physics / transport
- FTFP_BERT unchanged. Production cut 1 m globally; G4Region "Detector" with cut 0.1 mm. Secondaries killed only if created outside the detector envelope (keep delta rays inside the detector for realistic edep).
### Generator
- Legacy Guan/Gaisser flux, E_min rule, θmax 81°, sphere + disk sampling unchanged. Verify disk radius ≥ envelope half-diagonal (it is 0.479 m legacy); same normalisation (exposure per event).
### Scoring (G4 output, ROOT via G4AnalysisManager)
- `events` ntuple: one row per generated event that deposits energy in ≥1 bar: event id, pdg, E0, θ0, φ0, true direction & position & Ekin at envelope entry, rock length and tunnel length accumulated **before** envelope entry (fixes legacy below-detector bias), opacity before entry.
- `bars` ntuple: event id, bar id (layer, asic, bar index), edep [MeV], step-length sum [cm], edep-weighted true local position.
### Digitisation + reconstruction (Python, `tools/analysis/`; separate from G4 so it can be recalibrated without rerun)
- Charge: Q = edep / (dE/dx_MIP·ρ path) mapped by the measured scale 6545 ADC/cm of MIP-equivalent path (define precisely in code: Q_ADC = edep / edep_per_cm_MIP × 6545; edep_per_cm_MIP derived from the simulated vertical-muon peak, documented), + per-ASIC Gaussian noise σ = 21/23/44/43 ADC (by asic_to_layer), 3σ threshold, clip 12.5 kADC; noise hits Poisson with the measured spurious rate per layer; per-layer efficiency ε (default 1.0; variant 0.95).
- Clustering + position: measured formulas from `docs/measured_data_characterization.md` (pair ratio r, singles at bar edge, z = zlayer + 1.7·f_apexup).
- Track: X layers → (x,z) line, Y layers → (y,z) line; require hit in all 4 layers (also report 3-of-4); direction → θ, φ in site frame (det azimuth 61°).
- All parameters in one YAML `configs/digitisation/position3_v1.yaml` citing the characterization doc.

## Runs (seeds fixed; same seeds across A/B)
| run | geometry | events | purpose |
|---|---|---|---|
| R1 legacy | legacy mode | 200k (seeds 12345/67890) | E00 regression must still pass |
| R2 full, tunnel off | full | 2M | isolate detector-model effect |
| R3 full, tunnel on | full | 2M | ready baseline |
| R4 sky | full, rock→air, emin 0.2 | 2M | transmission reference + acceptance |
| R5 E_min check | full tunnel on, emin = 1 GeV | 300k | quantify E_min truncation bias |
Use 32 threads. Estimate output size from a 20k pilot before the 2M runs; abort if projected > 20 GB total.

## Metrics
Rate & transmission maps (θ 5°, φ 10° bins; also tx–ty), acceptance A(θ,φ) [cm² sr] and total, reco efficiency vs θ, angular resolution (68/95 % containment of space angle; Δθ, Δφ bias) vs θ, tunnel effect (R3/R2 ratio vs straight-line expectation), legacy-vs-full ratio maps, sim-vs-measured distributions (Q_tot, r, multiplicity, θ of reco tracks) with KS/χ² shape stats.

## Sanity checks
S1 E00 regression passes. S2 0 overlaps, ray trace with tunnel matches `pathlength.npz` tunnel-carved lengths (median |Δ| < 0.2 m). S3 vertical-muon edep peak ≈ 1.7 cm × ~2 MeV/cm (report). S4 noise-only events produce ~measured multiplicity excess. S5 E_min truncation bias on total rate reported. S6 exposure per event identical in R2/R3/R5 normalisation logic.

## Acceptance
All runs complete; S1–S6 reported; every number in report traces to `experiments/results.jsonl` / run dirs. Failure of S1 or S2 → stop, report.

## Stop / failure
At most one recovery retry per run. No parameter tuning to make sim match measured — report mismatches.

## Deliverables
1. Code: sim full mode, digitiser/reco, analysis. 2. `runs/E01_*`. 3. `experiments/reviews/E01_results.md`. 4. **Setup verification report** `reports/setup_report.html` (self-contained, embedded figures) + `reports/setup_report.md`: environment & provenance; geometry (map, sections, tunnel, detector placement & bar layout, G4 pictures if offscreen vis works); overburden/opacity maps; flux model; detector model & calibration (with sim-vs-measured overlays); validation checks S1–S6; results (rate, transmission, acceptance, resolution, efficiency, tunnel & legacy comparisons); limitations & open questions for the user.

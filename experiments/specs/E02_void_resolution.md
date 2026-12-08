# E02 — Void detection threshold directly above the detector (sw_stairs, az 61°)

Status: approved by the user 2026-12-05 ("simulate voids directly above the detector, 2×2 m down to 30×30 cm, establish a detection procedure from the basics, start running"). The next phase (multiple detectors at non-zenith orientations, E03) builds on the procedure and tools defined here.

## Decision this experiment informs
1. The smallest void the current single detector can find, and the exposure time it needs. This sets whether E03 needs multiple detectors and tilted detectors, and how many.
2. A frozen, reusable detection procedure (statistics, thresholds, look-elsewhere) for all later void and multi-detector studies.

## Research question
For an air-filled cubic void centred on the vertical through the detector, what is the median exposure T_det(L) needed to detect it, for edge L ∈ {2.0, 1.5, 1.0, 0.7, 0.5, 0.3} m?
- Detection is defined statistically in §Method. It is reported both for a targeted search (void location known) and for a blind search (look-elsewhere included).
- The data are reco-level: as_fitted reconstruction with the reco-implementable selection.

## Hypothesis
- The muon excess scales roughly with the rock removed along the line of sight. For L = 2 m out of 28.8 m of vertical overburden, that gives a counts excess of order 10% inside the void's solid angle. For L = 0.3 m it gives about 1%, spread over a cone narrower than the as_fitted resolution (~3°, 68%).
- Expectation: L ≥ 1 m is detectable in days to weeks. L ≤ 0.5 m needs months or more, or is limited by the reference-model systematics before statistics.

## Claim this experiment can support/refute
"With one 4-layer detector at sw_stairs, a void of edge L at depth d above the detector is detected (blind, global ≥ 3σ, median) after T_det(L)."
Valid only under the stated systematic assumption on the no-void reference model, and only after the generator fix (stage 0) is validated.

## Data and protocol
### Stage 0 — generator fix (E01b; prerequisite; resolves the r2 blocker)
**(a) Air outside the rock.** Make the air outside the terrain/rock vacuum (G4_Galactic). The atmosphere's effect is already in the sea-level flux model.
- Why: 368 m of air is about 1.2 X0. Multiple scattering in it spreads the pencil beam by about 3 m, against a 0.48 m disk. This is the cause of the 3.4× sky / 1.5× rock loss.
- The tunnel interior and envelope stay air.
- Add this as a cfg switch `outside_air_material` (default unchanged for E00/E01 reproducibility). Record the energy loss this removes (≈ 0.1 GeV for 368 m of air) in the notes.

**(b) Disk radius for rock in-scatter.** Rock multiple scattering moves a few-GeV muon by ~1 m over 28 m, so the disk must be larger than the rock's scatter-in footprint.
- Pilots: tunnel on, vacuum outside, disk r ∈ {0.5, 1.0, 2.0, 3.0} m, same exposure each.
- Choose the smallest r at which the 4-of-4 reco-cut rate is stable within 2% (stat ≤ 1%) against the next larger r.

**(c) Validation.**
- Sky 4-of-4 rate ≈ straight-line geometric expectation (within 3%).
- Rock rate vs the analytic prediction per (θ,φ) bin: the loss factor is documented and flat in opacity.
- Re-measure the baseline at the fixed generator. Reference-run statistics come from stage 1; no separate R2–R4 rerun unless the review demands one.

### Stage 1 — void scan (paired runs)
**Geometry.**
- Void: axis-aligned cube (aligned to the detector azimuth 61°) of G4_AIR, placed as a daughter of the rock (no overlaps; g4check).
- Centre: on the vertical through the detector centre, at half the vertical rock overburden (≈ 14.4 m above the detector top; the exact value is computed from the meshes and recorded).
- Edges L = 2.0, 1.5, 1.0, 0.7, 0.5, 0.3 m. The cube must lie fully inside rock with ≥ 1 m cover; check this.
- New cfg keys: `void_shape=box`, `void_size_m`, `void_center_m` (sim frame), `void_material`. One cfg/run per L, plus the reference (no void).

**Pairing.**
- Identical seeds and events for the reference and every void run. Geant4 MT reseeds per event, so events not crossing the void are event-identical. The paired difference then isolates the void signal with very small MC noise.
- Verify: ≥ 99% of events identical away from the void cone.

**Generator.** Restrict to θ ≤ θ_cut (`gen_theta_max_deg`, normalisation via the existing flux integral). θ_cut = void half-angle (largest L) + 10° margin, ≈ 15° to 20°. A separate small full-acceptance null run (or the existing R3 sample) serves the blind-search look-elsewhere estimate.

**Statistics target.** Enough events that the expected per-bin excess template for L = 0.3 m has MC relative error ≤ 20% in its peak window. The implementer estimates N from pilot throughput.

**Sample.** Reco tracks, as_fitted (primary) and continuous (secondary), with the 4-of-4 reco-implementable MIP selection from E01 (not truth `signal`).
- The noise fake-track background is included as simulated.
- Report the truth-signal result alongside as a bound.

## Method — detection procedure (frozen here; reused in E03)
**1. Observable.** Reco direction histogram n_i over tan-angle bins (tx, ty) in the detector frame. Bin width ≈ the as_fitted 68% resolution (3°), with a 1.5° variant.

**2. Model.**
- Expectation at exposure T: μ_i(T) = r_i · T, where r_i is the per-bin rate from simulation.
  - Reference: r_i^0.
  - With void: r_i^L = r_i^0 + Δr_i^L. Δr_i^L comes from the paired difference.
- Reference-model systematic: each reference bin carries a fractional uncertainty σ_sys ∈ {0, 1%, 2%, 5%} (density / LiDAR / calibration), treated as Gaussian nuisance per bin. A correlated-normalisation nuisance is profiled.

**3. Targeted test (void location and size known; best case).**
- Likelihood-ratio test of H0 (reference) vs H1 (reference + template L).
- Asimov median significance Z_A(T, L, σ_sys). T_det^targeted(L) is defined by Z_A = 3 and Z_A = 5.

**4. Blind test (realistic).**
- Scan statistic: excess significance in sliding top-hat windows at radii {1, 2, 4, 8} bins over the full acceptance map. The local Z uses the Poisson + σ_sys likelihood.
- Global p-value: max local Z over all windows and positions, calibrated with ≥ 10⁴ null pseudo-experiments (Poisson draws from r^0 T, plus σ_sys draws).
- Detection means a global p below 3σ. T_det^blind(L) is the exposure at which ≥ 50% of void pseudo-experiments detect; also report T at 90% power.

**5. Localisation.**
- For detected pseudo-experiments: the reconstructed excess centroid direction vs the true void direction.
- Back-projection to the true depth: lateral position error in m.

**6. Validity checks.**
- Pseudo-experiment p-values under H0 are uniform (KS).
- Asimov Z agrees with the median toy Z within 10% where the toys are well populated.

## Parameters and seeds
- Seeds: one pair for all paired runs (recorded).
- Physics list: FTFP_BERT. Rock: 2.3 g/cm³.
- Range cut and E_min rule as in E01; E_min is checked against the void (the void lowers the threshold).
- Detector, digitisation and reco: `configs/digitisation/position3_v1.yaml`, unchanged.

## Compute/runtime budget
- Stage 0 pilots: ≤ 3 h wall on ≤ 32 threads.
- Stage 1: ≤ 30 h wall total on ≤ 48 threads (the machine is shared; check the load first).
- Output: ≤ 50 GB total. Store compact ntuples only (events plus bars for selected events).
- Toys: CPU-only Python, ≤ 2 h.

## Sanity checks
- g4check: 0 overlaps with the void. A ray through the void centre shows rock length reduced by exactly L.
- With L = 0 (reference vs reference, different label), the paired difference is identically 0.
- Excess sign: positive (more muons) in the void direction only. The excess is ≈ 0 outside the void cone plus the multiple-scattering halo.
- Analytic cross-check: Δr/r in the central window vs the flux model with opacity reduced by L·ρ (within MC and the resolution smearing).
- Monotonic: the excess and Z increase with L.

## Acceptance criteria
- Stage 0 passes its validation (above) before Stage 1 full runs are launched.
- Independent review (one round, max two) passes before the full Stage 1 runs.
- All six sizes produce T_det^targeted and T_det^blind with errors (or "not detectable within 10 years at σ_sys = x").

## Minimum discriminating experiment / information gain
The paired design makes the MC cost scale with the signal, not with the exposure. Detection versus exposure is then computed analytically and with toys, not by simulating months of data. Stop adding statistics once the template MC error for the smallest L is ≤ 20%.

## Failure / stop conditions
- Stage 0 cannot reach rate stability with r ≤ 3 m: stop and report to the user (consider biasing techniques).
- Pairing breaks (< 99% identical events): fall back to independent runs with 4× statistics, only if the budget allows; otherwise stop and report.
- Any overlap or void outside the rock: fix the geometry; do not run.

## Exact commands
Filled in by the implementer in `experiments/reviews/E02_implementation_notes.md` (pilot commands) and in `scripts/run_e02.sh` (full runs). Run records go to `experiments/results.jsonl`.

## Expected artifacts
- `runs/E02_*`: run outputs.
- `runs/E02_analysis/`:
  - templates;
  - Z(T) curves per L and σ_sys;
  - T_det table;
  - toy calibration;
  - figures.
- `experiments/reviews/E02_results.md`.
- Viewer v3 layers: void boxes, void-only muons, excess-significance map.

## Implementation contract
- Code: `sim/` (void option, outside-air material) and `tools/analysis/` (`void_detection.py`).
- Tests: `tests/` covering the likelihood, Asimov, scan and toy calibration on synthetic inputs.
- No silent changes to the E01 detector model. Defaults stay backward-compatible (E00/E01 reproduce).

## Amendment A (2026-12-05, after task10 pilots) — void-targeted importance sampling
**Evidence (from `experiments/reviews/E02_implementation_notes.md`):**
- Stage 0: disk r = 2.0 m is chosen. Rates for r = 0.5/1/2/3 m: 0.352/0.439/0.477/0.461 Hz (±4.6%). The analytic rock model closes to 6%. Sky gives 0.94 of the geometric expectation after decay. A rate normalisation systematic of ±5% is accepted and documented. The strict 1%-stat rule is replaced by the nested check below (PI decision).
- Pairing: 100% bit-identical events away from the void.
- With the standard generator, the full runs need about 2.5e8 events (about 8 days), and the pilot T_det table is MC-noise dominated (5 void-crossing tracks for L = 0.3 m). This is not acceptable.

**Change — targeted generator for void templates.** Muons whose trajectory never enters the void give exactly zero paired difference. So the template only needs muons that cross the void.
- **New generator option.** Disk centre `gen_disk_center_m` (default 0 0 0 = detector; unchanged behaviour). For templates, set it to the void centre, with disk radius R_t = half the void's space diagonal + margin m_s, where m_s covers multiple scattering in the rock above the void.
- **Direction range.** θ ≤ θ_t = the maximum angle at which a line through the void can reach the detector envelope + 2 m in-scatter margin. Exposure normalisation as before (A_disk × flux integral over the cone).
- **Paired runs.** Each template uses its own paired reference with the identical targeted generator and seeds, with no void. Δr_i = (n_i^void − n_i^ref)/T_exposure.
- **Validity checks:**
  - (i) Margin convergence: m_s ∈ {0.25, 0.5, 1.0} m gives the same Δr within MC error for L = 2.0 and 0.3.
  - (ii) For L = 2.0, the targeted template agrees with the standard-generator pilot template within its (large) MC error.
  - (iii) Excess outside the void cone (+ halo) is ≈ 0.

**Full-acceptance reference r_i^0** (blind-scan background and toys): standard generator with r = 2 m and vacuum outside, θ ≤ 40°, ≥ 3e6 events. Smooth/fit it if needed, and document how.

**Nested disk check:** in the r = 3 m Stage-0 run (or a new one), the fraction of detected tracks generated at disk radius 2–3 m must be < 3%. This needs the generation point stored per event; add it to the events ntuple if missing.

**Analysis fixes:**
- Include the template MC error in Z_A (propagate it, or report it as a band).
- Start the T grid at 1 h, log-spaced to 10 yr.
- Flag `mc_limited` per L when the template peak MC error is > 20%.
- T_det must be monotone in L. Treat a violation as a failure to investigate, not a result.

**Budget:** unchanged (≤ 30 h at ≤ 48 threads, ≤ 50 GB). The implementer re-estimates it after the targeted pilots.

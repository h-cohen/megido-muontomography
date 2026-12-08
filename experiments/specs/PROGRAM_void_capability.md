# PROGRAM — Void-detection capability of the Megiddo muon detector, from simulation alone

Owner: PI (Claude). Opened 2026-12-06 at the user's request.

Status: Phase 0 and E02 are running. Every other experiment is planned.

This document is the master plan. Each experiment gets its own spec in `experiments/specs/` before implementation, and an independent review before its full runs (max 2 rounds). Measured tunnel data are out of scope until more data exist (user, 2026-12-06). The only measured inputs are the open-sky flux calibration and the digitiser calibration.

## 0. The question and the final deliverable

**Question.** How well can the detector find air voids of a given size at a given location in the hill, and for a given exposure? Answer it first for one detector, then for several detectors (stations) in the tunnel, including how well a void can be reconstructed in 3D.

**Final deliverable: a "Capability Atlas"**, inside the viewer and as a written report.

1. **Single station: L_min(location, T).** The smallest detectable void side length at every location in the hill above the station, for T = 7 d, 30 d, 90 d and 1 yr. Plus T_det(location, L).
2. **Multi-station.** The same atlas for selected station layouts. Plus the 3D localisation error, the size-estimate error, and the reconstruction false-alarm rate.
3. **Deployment recommendation.** How many stations, where they go and how they are tilted, and how long each must expose, to reach a stated goal (for example "any 1 m void within region R at 3σ").

Every number in the atlas traces to a run record (`experiments/results.jsonl`) and carries a validity badge.

**Operating definitions** (fixed now, used everywhere):

- **Q1, targeted.** "Is there a void at this suspected spot?" A likelihood-ratio test of the void template against the null. It is *detectable* if the median Z ≥ 3 (evidence) and ≥ 5 (discovery).
- **Q2, blind.** "Find voids we don't know about." A scan statistic with a global false-alarm rate calibrated on toys. It is *detectable* if the global significance ≥ 3σ in 50% of pseudo-experiments (median); 90% power is reported too.
- **Q3, characterisation.** Position error (68%) and size error, given that the void was detected.
- **Exposure T** is detector live time. The rate is in **calibrated-flux** units once C01 is done; until then, results carry the badge "uncalibrated flux".

## 1. Method principles (apply to all experiments)

1. **Geant4 is the truth.** Every observable comes from full Geant4 transport through the LiDAR terrain and tunnel, followed by the calibrated digitiser and reconstruction.
2. **Paired same-seed runs.** A void run is an event-identical prefix of its reference run. The void signal is the exact per-event difference, with MC error √N_flips. This is what made E02 affordable.
3. **Surrogate for dense maps (S01), validated against Geant4.** A full Geant4 run for every (location × size × station) is impossible: E02 costs ~16 h for 6 sizes at 1 location. We therefore build a forward model *derived from Geant4*:
   - per-bin null rate r⁰ from Geant4;
   - survival vs opacity curve from Geant4;
   - scattering + resolution kernel from the Geant4 paired runs.
   
   It predicts Δr for any void by ray tracing. It is accepted only where it reproduces held-out Geant4 anchor runs (criteria in S01). Atlas cells outside validated ranges are badged "extrapolated".
4. **Systematics are physical and correlated, not a flat per-bin %.** E02-r2 showed that a flat uncorrelated σ_sys makes blind detection of small voids impossible. That treatment is too pessimistic for localised voids, because most real model errors are smooth over the sky (normalisation, spectral slope, mean density, tilt). E04 builds the systematics model properly. The flat-% grid is kept only as a reference sweep.
5. **Every claim has a stop rule.** If an experiment cannot change the next decision, it is not run.

## 1b. Adopted from the cafeteria two-view production analysis (same detector; `docs/reference/cafeteria_two_view_METHOD.md`, user-supplied 2026-12-06)

That analysis is the only end-to-end reconstruction we have with this exact detector. The program reuses its method so that the simulation study becomes a rehearsal of the real analysis.

1. **Observable = opacity relative to the same detector's open sky.**
   - λ_p(d) = −ln[n_p(d) / ((t_p/t_sky) · n_sky(d))]. This cancels acceptance and per-bin efficiency, and λ has no free normalisation.
   - In the simulation, every station map is divided by a **simulated open-sky map** (C01 sim) through the identical digitiser, so the pipeline is identical for simulation and data.
   - **Calibrated flux, defined precisely:** predicted counts at station p = measured sky rate per bin n_sky,meas(d)/t_sky × simulated transmission T_sim(d) = r_sim,under(d) / r_sim,sky(d).
     - Only the high-energy spectral shape and the muon fraction of the measured sky remain as flux systematics.
     - The C01 question becomes: what fraction of the measured open-sky rate is muons (soft component) vs. a flux-model error?
2. **Forward model with aperture.** Aperture-averaged path matrix A_ij: n² = 16 sub-rays over the sheared acceptance rectangle W′ = W − D|t′| (about 35 cm), not a single central ray. Parametric fits average **transmission**, not path, over the aperture (log-sum-exp).
3. **Design formula for depth resolution.**
   - δz ≈ √2 σ_t z²/b for two views (σ_t = angular error per bin, z = distance, b = baseline).
   - At Megiddo distances (z ≈ 15–40 m) this makes the baseline the dominant design variable. E06/E09 use it as the first-pass metric before full toys. With more than 2 stations, report the generalised version from the Fisher matrix.
4. **Solver.**
   - Weighted SIRT (ω = 1, whitened system) with non-negativity, on void-*deficit* opacity (Δλ ≤ 0 relative to the rock model; sign adapted).
   - TV denoising that is **never applied along the depth-resolving direction**. For tunnel stations this is the local mean viewing direction, not "z". The variants are registered: horizontal-only TV and along-view-free TV.
   - Iterate chosen by minimum χ² over 150 iterations.
   - **Multi-view support:** only voxels seen from ≥ 2 stations are unknowns.
   - No coverage damping, which the cafeteria study showed is harmful.
5. **Validation protocol.**
   - Phantoms with a known **empty-rock fraction**: report the fraction of reconstructed deficit outside the true void, which is the analogue of their "opacity in air".
   - Cross-station prediction: reconstruct from one station, predict the other.
   - Count-thinning folds.
   - Supports built from the **full row geometry**, never from training rows; their angular-fold test failed for that reason.
   - Synthetic recovery of known voids.
   - Registered variants (TV ×½ / ×2, voxel 0.5 / 1 / 1.5 m, iterations halved, support choice).
   - Statistical replicas and systematic shifts kept separate until the final budget.
6. **Systematics learned from data.**
   - **Open-sky azimuthal structure:** a 6.4% peak-to-peak dipole at tan θ = 0.5, geomagnetic-like. C01's pilot sees 7.9 ± 3.5%, consistent. It enters E04 as a sky-shape nuisance. The simulation has no geomagnetic field.
   - **Station pose error:** in the cafeteria study, the pose was the largest single uncertainty. Simulated poses are exact, so E04/E07 inject a survey error (±0.05 m, ±0.5°) as a nuisance. It is also a *recommendation*: survey every station.
   - **Per-channel gain spread** (6.8%) and **pedestal-based neighbour hit selection** (the DAQ flag is not a charge threshold). These are added to the digitiser as a variant in the C01 fix round; they move hits between angular bins, but don't change rates.
   - **Live-time sanity:** their run clock read 50× too high. Our C01 live time (1257 × 0.4 h = 502.8 h) matches their roof orientation A (502 h). Check it against wall time anyway.
7. **Detector geometry cross-check (open):** the cafeteria study uses active width W = 35.375 cm and outer-plane gap D = 38.9 cm (per-axis acceptance |t| < 0.909). Our simulation has layers at z = 0/6.2/31.5/37.7 cm (outer gap 37.7 cm). Reconcile the definitions; any real 1.2 cm difference changes the acceptance at large angles.
8. **Data requests (user)**, to be used when available:
   - the roof orientation B run (479 h, turned 90°);
   - event-level files with all channel charges;
   - the `cafetomo` code, for porting `forward.py`/`inversion.py`/`phantom.py` instead of re-implementing them.

   The cafeteria `DataCafePos0` histograms are already in `data/measured/`.

## 2. Phase 0 — Foundations (run in parallel with E02)

### C01 — Flux calibration from open-sky data (detailed spec: `experiments/specs/C01_flux_calibration.md`)
- **Reframed after §1b.1.** The measured sky map per bin is the flux reference, and the simulation supplies only the transmission ratio. C01 must therefore deliver:
  - (i) the muon fraction of the measured open-sky rate, which explains the pilot's +27% / Δn = +3.5;
  - (ii) the sky angular structure;
  - (iii) checks of the simulated detector response: acceptance and geometry against W/D, and efficiency.
  
  A single k is no longer the deliverable.
- **Discriminator available.** The cafeteria run (`DataCafePos0`) is under a concrete ceiling, at 0.906 × the roof rate. A large electromagnetic soft component would be strongly attenuated there. Use it to bound the soft fraction, given an estimate of the slab thickness.
- **Decision it informs:** the absolute rate scale for all T_det numbers. It also sets the size of the normalisation and shape systematics.
- **Data:** `HistsOutSkyRoofPos0_runs37-57.root` (503 h, 14.6 M events, `txtyN` map).
- **Simulation:** open-sky Geant4 with E_min 0.2 GeV, θ ≤ 81°, the same digitiser, cuts and binning.
- **Fit:** the normalisation k (flux × efficiency) and one shape parameter (a cos^n tilt of the angular distribution). The shape parameter is a correction to the Guan zenith dependence.
- **Output:** k ± σ_k, n ± σ_n, a goodness-of-fit, and a residual map.
- **Caveat recorded:** sky muons are 1–4 GeV, while muons under 29 m of rock are mostly > 10 GeV. The high-energy spectral slope is therefore *not* constrained by C01; it enters E04 as a separate nuisance (±0.05 on the spectral index γ, from the literature spread, `[NEEDS INPUT]` citation check).
- **Acceptance:** the fit converges; χ²/ndf < 2, or the residual structure is explained; k is stable to < 2% under binning and cut variations.

### S01 — Geant4-derived surrogate forward model
- **Decision:** whether the atlas can be dense (surrogate) or must be coarse (Geant4 grid only).
- **Inputs:** E02 full runs (reference, the six void sizes, and the 3e6 full-acceptance null) and the E03 anchors (held out).
- **Model:** Δr_i(void) = Σ_j K_ij · r⁰_j · [S(X_j − ΔX_j) / S(X_j) − 1], where:
  - X_j is the opacity along bin j;
  - ΔX_j = ρ × (chord through the void), from ray tracing on the tessellated meshes;
  - S(X) is the survival vs opacity curve, fitted to the Geant4 null;
  - K is the scattering + angular-resolution kernel, fitted to the E02 paired flips.
- **Validation:** on E02 sizes in-sample, and on E03 anchors out-of-sample. Per anchor:
  - χ² of the Geant4 Δr map vs the surrogate, within MC error (p > 0.01);
  - targeted Z_A agrees within 10%;
  - the localisation centroid agrees within 1 bin.
- **Fallback:** if validation fails, the atlas uses Geant4 anchors with interpolation only, badged coarse. That costs more anchors (budget in E03).

### E06 — Tunnel station survey (geometry only, no transport)
- **Decision:** the candidate station positions and tilts for Part 2.
- **Method:**
  - Sample accessible floor points along the tunnel mesh every ~5 m. For each candidate (position, azimuth, tilt ∈ {0°, 30°, 45°}), ray-trace the opacity map over the acceptance.
  - Expected rate per bin = calibrated flux × survival.
  - Coverage of a region-of-interest voxel grid (default: the hill volume within 40 m of the tunnel, 1 m voxels): the number of stations seeing each voxel above a rate threshold, and the angular diversity (maximum angle between viewing rays). Angular diversity is what gives depth resolution.
- **Output:** `runs/E06_survey/` (candidates.json, opacity maps, coverage grids) and figures.
- **Cost:** CPU-light (ray tracing, ≤ 8 threads, < 2 h).

## 3. Part 1 — Single detector (sw_stairs), voids of various sizes and locations

### E02 — Zenith void, sizes 2.0 → 0.3 m (RUNNING, ETA 2026-12-06 ~08:00 UTC)
- Already specified and reviewed: `experiments/specs/E02_void_resolution.md`.
- Post-run analysis:
  - T_det for Q1 and Q2 per size;
  - r2 post-run items;
  - backfill the missing run records (driver record step failed: KeyError 'threads');
  - rescale to the C01 calibrated flux when available.

### E03 — Void location scan, single station
- **Question:** how do detectability and localisation degrade as the void moves off the detector's zenith, and with distance or depth along the line of sight?
- **Parametrisation:** the void centre in detector-centred spherical coordinates: direction (α = zenith angle of the detector→void line, φ = azimuth) and range D along the line.
  - **Dense grid (surrogate):**
    - α ∈ {0, 10, 20, 30, 40, 50, 60}°
    - φ ∈ 8 azimuths (every 45°)
    - D ∈ {0.25, 0.5, 0.75} × the rock path along that direction
    - L ∈ {0.3, 0.5, 0.7, 1.0, 1.5, 2.0} m
    
    About 1000 configurations.
  - **Geant4 anchors (paired, held out for S01 validation):**
    - α ∈ {20, 40, 55}° × 2 azimuths (along the tunnel axis and across it) × L ∈ {1.0, 0.5} m, at D = 0.5;
    - plus range points D ∈ {0.25, 0.75} at α = 20°, L = 1.0 m.
    
    14 void runs and 6 references, one reference per (α, φ) window.
- **Generator: angular-window option.**
  - Sample the Guan flux restricted to a (θ, φ) window around the anchor direction, with a margin of 3 × the scattering + resolution kernel. Exposure = N / (Φ_window · A).
  - Unlike the rejected targeted-disk generator, the disk stays on the detector, so the normalisation is exact.
  - Requires a nested-window check: a widened window gives the same Δr within error.
  - Must be implemented and reviewed in the E03 spec.
- **Metrics:**
  - for every config: Q1 Z_A(T), Q2 power and T_det, Q3 angular localisation error (a single station cannot measure range);
  - the derived surface L_min(α, φ; T).
- **Expected physics, to test:**
  - Rate falls steeply with α, as cos^n plus a longer rock path.
  - The void's angular size shrinks as L/(distance), so for fixed L, distant voids get diluted into the angular resolution (3°).
  - The near-zenith zone near the detector should give the best L_min.
- **Budget:** ≤ 40 h at ≤ 32 threads, ≤ 20 GB. **Stop:** if S01 validates on the first 6 anchors, skip the remaining anchors.

### E04 — Systematics-robust detection (makes blind search realistic)
- **Question:** with a physical, correlated systematics model, and with detection that fits smooth backgrounds from the data themselves, what blind L_min is achievable?
- **Systematics model** (each item a nuisance field over the (tx, ty) map):

  | Nuisance | Treatment |
  |---|---|
  | Normalisation k | σ from C01 |
  | Sky angular shape n | from C01 |
  | High-energy spectral index | ±0.05; Geant4 reweighting of the reference by E-dependent weights |
  | Mean rock density | nominal 2.3 g/cm³ CaCO₃ ("basic Middle-East rock", user 2026-12-06, provisional), ±0.2 g/cm³ |
  | Density inhomogeneity | Gaussian random field: amplitude δ ∈ {1, 3, 5}%, correlation length ℓ ∈ {1, 3, 10} m. This is the physically limiting term; it is swept, not assumed |
  | LiDAR surface error | ±0.2 m vertical, correlated |
  | Detector alignment | azimuth ±0.5°, tilt ±0.5° |

- **Detection methods compared:**
  - (a) Flat σ_sys, as in E02.
  - (b) Profile likelihood with the smooth nuisances.
  - (c) Data-driven background: fit a low-order smooth surface to data/sim, then search for localised deficits. A void is a localised structure, while the nuisances are smooth.
  
  Each method is calibrated on toys that include the full systematics model, including inhomogeneity realisations. The false-alarm rate must be honest; a KS gate is required.
- **Output:** blind L_min(location, T) per (δ, ℓ). This is the honest Q2 atlas.
- **Budget:** mostly toys on existing Geant4 maps; Geant4 reweighting only (no new transport, or ≤ 10 h).

### E05 — Void shape and density contrast (secondary; run only if cheap via S01)
- Elongated chambers (1 × 1 × 4 m at three orientations), and partial fills (Δρ = 0.5, 1.0 g/cm³).
- Tests whether detectability collapses to a single variable, the opacity deficit ΔX = Δρ × chord, convolved with the kernel. If it does, the atlas generalises to any void type.
- 2 Geant4 anchors; the rest via the surrogate.

**Part 1 deliverable:** single-station atlas for Q1, Q2 and Q3, plus report section `reports/capability_part1.md`.

## 4. Part 2 — Multiple stations in the tunnel; joint detection and 3D reconstruction

### E07 — Multi-station joint detection
- **Stations:** from E06, choose 3 layouts:
  - (i) 2 stations;
  - (ii) 3–4 stations along the tunnel;
  - (iii) 4–6 stations including tilted (30–45°) detectors aimed at the region of interest.
- **For each station:** a Geant4 null map. The full Geant4 run is the anchor; the surrogate gives dense maps.
- **Joint likelihood** over stations, with *shared* nuisances (mean density, inhomogeneity field, spectral index), plus per-station alignment and normalisation.
- **Question:** how much of the systematic floor cancels through shared nuisances and multiple views, and how does L_min(3D location) improve over a single station at equal total live time?
- **Exposure accounting:** report both models:
  - (A) N detectors exposed simultaneously, total live time T each;
  - (B) one detector moved sequentially, with total time split.
  
  User 2026-12-06: one detector now, possibly two. Primary model: (B) one detector moved sequentially. Secondary: (A) with 2 detectors.
- **Geant4 anchors:**
  - 2 void positions (one between stations, one off the tunnel axis) × L ∈ {1.0, 0.5} m, seen from all stations of layout (ii);
  - paired per station, with the angular-window generator.

  About 8 void runs plus 4 references.

### E08 — 3D reconstruction
- **Methods:**
  - (a) Parametric void search: fit void position (x, y, z) and size L jointly over all stations. The likelihood is scanned on a 3D grid, then refined.
  - (a′) The parametric fit uses the cafeteria box model: an aperture-averaged *transmission* (log-sum-exp over sub-rays) and a smooth per-station background polynomial. Report results as conditional on the void-shape model.
  - (b) Opacity tomography with the cafeteria production solver (§1b.4):
    - observable: rows of λ relative to the simulated open sky, with replica-based weights (degenerate replicas get zero weight);
    - forward model: the aperture-averaged A matrix;
    - solver: weighted SIRT with non-negativity, multi-view support, TV that is never applied along the depth-resolving direction, and the iterate chosen by minimum χ².
    
    Tikhonov least squares is kept only as a registered comparison variant.
  - (c) Parallax and autofocus estimators for a void's range along the line of sight: the cafeteria triangulation and single-layer autofocus scan, generalised to oblique tunnel views. Calibrate the bias on phantoms; the cafeteria autofocus was biased by +0.26 m.
- **Validation:** cafeteria protocol §1b.5, including the phantom "deficit outside the true void" fraction and cross-station prediction.
- **Truth tests:** Geant4 pseudo-data from the E07 anchors, plus surrogate toys over the full region of interest.
- **Metrics:**
  - position error (68%, per axis; depth is expected to be the worst);
  - size error and bias;
  - resolution matrix and point-spread width per voxel;
  - false voids per km³ of region of interest at fixed threshold;
  - two-void separability (two 1 m voids at separations of 2, 4 and 8 m).
- **Acceptance:** reconstruction is unbiased on the Geant4 anchors within errors, and toy coverage of the 68% intervals is 0.68 ± 0.05.

### E09 — Deployment optimisation
- **Question:** the layout and exposure plan that meets user-chosen goals, for example:
  - "any ≥ 1 m void within 20 m of the tunnel at 3σ blind";
  - "localise to ±1 m in 3D".
- **Method:** greedy and exhaustive search over the E06 candidates, using the E07/E08 metrics (surrogate) as the objective. Report the Pareto front of {number of stations or total time} vs {coverage at L_min}.
- **Output:** the recommended plan and its expected atlas.

**Part 2 deliverable:** multi-station atlas, reconstruction performance, deployment recommendation, and `reports/capability_part2.md`.

## 5. Viewer — "Capability Explorer" (built incrementally; each experiment plugs in through its study manifest)

UX goals: a first-time user can answer "can we see a 1 m void here, and how long would it take?" within 1 minute, without reading docs. Every number shows its provenance and validity.

1. **Start screen with three question-driven modes.** Each comes with a 3-step guided tour (skippable, re-openable via "?").
   - **"Is a void detectable here?"** Click any point in the hill, or drag a void box, and set the size with a slider. You get a verdict card:
     - targeted and blind detectability at the chosen exposure (green / amber / red);
     - T_det;
     - which stations see it;
     - the expected deficit map from each station;
     - a "pseudo-experiment" button.
   - **"Where can we see?"** The atlas as a 3D detectability volume and draggable slice planes, coloured by L_min at the selected exposure. Toggles: Q1/Q2, exposure, systematics scenario (δ, ℓ), station layout.
   - **"Plan a deployment."** Pick stations from the E06 candidates (click in the tunnel, set tilt). Coverage, L_min and reconstruction error update live (surrogate-based, labelled so). Compare against the recommended plan.
2. **Reconstruction view.** Toy data → reconstructed 3D field vs truth, with the error ellipsoid; step through the methods.
3. **Spec sheet panel:**
   - detector specs, calibration status (C01 k ± σ), and the systematics budget table;
   - exposure assumptions and validity badges;
   - links to source files;
   - exportable to PDF/PNG.
4. **Kept from v4:** X-ray, point cloud, telemetry, the toggles and presets, and the studies manifest. E02/E03… each appear as studies. All new layers are toggleable.
5. **Help.**
   - Glossary tooltips (Z, T_det, opacity, MWE, blind vs targeted) on every term.
   - Units everywhere.
   - An "explain this number" popover that shows the formula, inputs and run IDs.
6. **Verification:**
   - headless checks (0 console errors, all toggles, offline, ≤ 25 MB);
   - plus a **task-based usability test**: an independent agent, given only the viewer, must complete 5 scripted tasks, such as "find T_det for a 0.5 m void 30° east of zenith". Each failure is a UX bug to fix.

**Viewer milestones:**
- V5: after E02 analysis — E02 final, the new UX shell and mode 1.
- V6: after E03/E04 — atlas mode 2.
- V7: after E06–E09 — mode 3 and reconstruction.

## 6. Order, dependencies, compute

| Stage | Items | Depends on | Geant4 compute (32 thr) |
|---|---|---|---|
| A (now) | E02 finishing; C01; E06 | — | C01 sky sim ≤ 6 h at ≤ 8 thr |
| B | E02 analysis; S01; V5 | E02, C01 | none |
| C | E03 anchors + dense; E04; E05 | S01 (needs anchors) | ≤ 40 h + ≤ 10 h |
| D | V6; Part 1 report | C | — |
| E | E07; E08; E09 | E06, S01, E04 | ≤ 40 h |
| F | V7; Part 2 report; final audit | E | — |

Total new Geant4 ≈ 100 h of wall time at 32 threads (the machine is shared; the cap is revisited at each gate). Disk is < 100 GB in total (each run > 50 GB requires approval).

**Gates:** for each experiment, a spec, then an independent review, then the full runs, then a results review. The surrogate validation (S01) is the critical gate: if it fails, Part 1 and Part 2 shrink to anchor-only atlases, and I tell the user before spending more compute.

**Inputs (user, 2026-12-06):**
- Detectors: 1 now, maybe 2. Optimise for sequential stations with one detector; also show the 2-detector case.
- Region of interest: none specified. Default: hill within 40 m of the tunnel.
- Rock: basic Middle-East limestone, 2.3 g/cm³ CaCO₃ ± 0.2, provisional. The inhomogeneity is swept. To be revised by the user later.

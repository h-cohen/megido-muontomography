# Sim-chain evidence report — generation → detection (read-only, 2026-12-05)

What the code does today, with file:line for every claim. Repo goal: analyse
REAL detector data with Geant4 events normalised to the CALIBRATED flux.
Verdict per section 9. Paths relative to repo root.

## 1. Primary generation

| item | value | evidence |
|---|---|---|
| flux model | Guan et al. 2015 modified Gaisser, sea level: I = 0.14·a⁻²·⁷·(1/(1+1.1·E·cs/115) + 0.054/(1+1.1·E·cs/850)), a = E(1+3.64/(E·cs^1.29)); curvature-corrected cs with P1=0.102573, P2=−0.068287, P3=0.958633, P4=0.0407253, P5=0.817285 | `sim/src/MuonFlux.cc:6-17`, `sim/include/MuonFlux.hh:3-6` |
| E range | 7.4499 – 10 000 GeV (cfg; sky reference uses `--emin 0.2`) | `configs/geometry/sw_stairs_15m_az61_full.cfg:30-31`, `sim/megiddo_sim.cc:8-9,55` |
| θ range | 0 – 81° (cfg); E02 scan restricts to 17°, null to 40° via `--theta-max` | cfg:29; `sim/megiddo_sim.cc:56-57`; `scripts/run_e02.sh:53-54` |
| sampling | tabulated-CDF inversion on a 360(θ)×400(logE) grid; NO accept/reject, NO weights (unweighted); within cell uniform in cosθ and in logE | `sim/src/MuonFlux.cc:19-41,43-52`; grid at `sim/src/Actions.cc:72-73` |
| charge ratio | P(μ⁺)=0.555, else μ⁻; both transported (same physics list) | cfg:32; `sim/src/PrimaryGeneratorAction.cc:20,55-57` |
| generation surface | disk **perpendicular to the sampled direction**, centre = disk centre + gen_radius along the reverse direction, radius `gen_disk_radius` = 0.479327 m (E00/E01) / 2.0 m (E02); start = C + sky·R_gen + r·(e₁cosα+e₂sinα); muon projected along u = −sky | `sim/src/PrimaryGeneratorAction.cc:40-53`; cfg:27-28; `scripts/run_e02.sh:52` |
| disk centre / height | default `0 0 0` = detector envelope centre (sim origin); disk sits gen_radius = 367.999 m up-direction from it (≈368 m for near-vertical) | cfg:27; `sim/src/PrimaryGeneratorAction.cc:23-30,47-53` |
| `gen_radius` 350 m | Amendment-A targeted runs put the disk centre at the void (z=14.6 m); 367.999 m would start at z=382.6 m, outside the world half-size 378.478 m, so the sphere radius is cut to 350 m — physics-neutral because outside-rock is vacuum (exposure = A_disk × flux integral, unchanged) | `experiments/reviews/E02_implementation_notes.md:360-365,544-545` |
| `gen_disk_center_m` | cfg key "x y z" [m], default absent = 0 0 0 (bit-identical E00/E01); CLI `--gen-disk-center`; used only by the Amendment-A targeted pilots, now a documented NEGATIVE result — NOT used by the launched scan | `sim/src/PrimaryGeneratorAction.cc:23-30`; `sim/megiddo_sim.cc:63-64`; `scripts/run_e02.sh:35-39,579` |
| seeds | master pair 12345/67890 via `/random/setSeeds` in the macro; full-acceptance extension 31415/27182; Geant4 MT derives per-event seeds deterministically (thread-count independent) | `sim/macros/production.mac:5`; `scripts/run_e02.sh:59-63,154-157`; `experiments/reviews/E02_r2.md:90-93` |

## 2. Exposure normalisation

- **Formula** (per run, master thread): T = N_gen / (Φ_int · A_disk),
  A_disk = π·r_disk², Φ_int = ∫ I(E,θ)dE dΩ over the *generated* range.
  `sim/src/Actions.cc:70-91` (written to `<out>.summary.txt`).
- **Integrated flux** (perpendicular-disk, full φ): θ≤81°, E 7.4499–10⁴ GeV:
  **0.00400364 cm⁻² s⁻¹** → rate = 0.00400364 × π(200 cm)² = 503.04 s⁻¹ at
  r=2 m; θ≤17° (scan): **3.30e-4 cm⁻² s⁻¹**; θ≤40° (null): **1.68e-3 cm⁻² s⁻¹**.
  `runs/E02_stage0/r2.0/sim/rock.root.summary.txt:2-4`;
  `experiments/reviews/E02_implementation_notes.md:357,368,463,599`;
  `experiments/reviews/E02_r2.md:107-108`.
- Example: 503 040 events at r=2 m → T = 999.856 s (`…summary.txt:1,4`);
  pilot scan runs 500k → 11 807.9 s (`E02_implementation_notes.md:164-165`).
- **±5 % systematic**: from the Stage-0 disk-radius choice — rate flat 0.4771
  (r=2) vs 0.4611 (r=3) Hz but the 1→2 m step (+8 %, 1.2σ) unresolved at pilot
  statistics; the formal 2 %/1 % spec rule was NOT demonstrated. Accepted as a
  rate-normalisation systematic ±5 % (PI decision) + nested-disk check
  (detected tracks generated at 2–3 m: 0 %, 95 % CL < 1.3 %).
  `experiments/specs/E02_void_resolution.md:136`; `E02_implementation_notes.md:86-115,370-384`; `DECISIONS.md:22`.

## 3. Calibration

**Measured data that exist** (`data/measured/`, provenance
`DATA.md:76-82`, all numbers `docs/measured_data_characterization.md`):

| set | exposure | tracks | angular binning |
|---|---|---|---|
| `HistsOutDataCafePos0.root` | 240.8 h, 7.388 Hz | 6.331 M events | `txty` 800×800 [−2,2]², `txtyN` 100×100, `altaz` 180×180 |
| `HistsOutMegiddoPos1.root` | 178.8 h, 0.654 Hz | 0.417 M | same 57-object schema |
| `HistsOutMegiddoPos1_66-101.root` | 442.8 h, 0.652 Hz | 1.030 M | idem |
| `HistsOutMegiddoPos1_66-108.root` | 610.8 h, 0.653 Hz | 1.422 M | idem |
| `HistsOutSkyRoofPos0_runs37-57.root` | 502.8 h, 8.157 Hz | 14.606 M | idem |
| `position3/` (real_pairs, tracks, output.root, fit_summary) | live time NOT derivable (rate profile partial) | 24 892 4-fold-coincidence clusters | θ median 21.75° (11.02–33.57°), max 54.36° |

(evidence: characterization §1, §8, §9 tables, lines 27-35, 292-299, 346-352.)

**What is calibrated** — the DIGITISER only: charge scale 6545 ADC/cm (Q_tot
median 11 127 ADC / 1.7 cm MIP path), per-ASIC noise σ = 20.7/23.1/44.1/42.7
ADC, 3σ thresholds, clip 12.5 kADC, spurious flags 1.075/1.613/1.123/1.352
per layer/event, position formulas (exact, residual 8e-15 cm), single-bar
estimator, z readout; per-layer efficiency NOT measurable → 1.0.
`configs/digitisation/position3_v1.yaml:21-59,90-133,135-140`;
characterization §11 (lines 409-431).
**NOT calibrated**: absolute flux normalisation, angular shape of the flux,
rock density (fixed 2.3 g/cm³), detection efficiency.
**Fitted values**: none of r0 / density / efficiency is fitted. The numbers
carried instead (PI correction 2026-12-05: the 0.9414 "sky residual" is a
sim-internal check — G4 4-of-4 rate vs geometric expectation incl. μ decay,
`E02_implementation_notes.md:120-130` — NOT measured/sim): **r0** = per-bin reference rate from the *simulation* null run
(raw generator units); **6 % figure** = sky 4-of-4 MIP residual 0.9414 ±
0.0058 (incl. μ decay) → `SYS_FLOOR_REF = 0.06` on r0; **CSDA** = survival
amplitude A(L) from the CSDA range at the pathlength opacity (2.74 % at
L=0.3 m, 11.34 % at L=2.0 m) with `SYS_FLOOR_TPL = 0.05`; **sky residual** =
the same 0.9414 (5.9 %). `tools/analysis/void_detection.py:73-79`;
`E02_implementation_notes.md:124-133,395-402`; r1 fix #7 (`E02_implementation_notes.md:581`).
**Applied where?** Digitisation parameters: YES, per event in
`tools/analysis/digitise_reco.py:126-145` (YAML → digitiser). Flux
normalisation: **NOT APPLIED anywhere** — no scale factor, no per-bin weights;
the 6 %/5 % figures enter only as σ_sys floors/nuisances in the detection
statistic (`void_detection.py:173-200` variance terms; T_det `floor` row).
**The E02 reference map is in RAW GENERATOR units** (Guan flux × disk area),
not "calibrated flux". Real data enter E01 only as digitiser parameters +
sim-vs-measured *shape* checks (KS on Q_tot, r, multiplicity, θ:
`experiments/reviews/E01_results.md:79-86`); **E02 uses no real data at all**.
Position attribution caveat: **no measured file is tied to sw_stairs**
(characterization §9, lines 383-388).

## 4. Geant4

| item | value | evidence |
|---|---|---|
| version | 11.4.3 (conda-forge `.g4env`); legacy baseline was 11.3.2 | `DECISIONS.md:7`; `scripts/run_e02.sh:173`; `DATA.md:56` |
| physics list | FTFP_BERT (default verbosity) | `sim/megiddo_sim.cc:27,86` |
| production cuts | global 1 m (macro); Detector G4Region 0.1 mm (`det_cut_mm`) | `sim/macros/production.mac:3`; `sim/src/DetectorConstruction.cc:445-451`; cfg:60-61 |
| step limits | NOT IMPLEMENTED (no user step limits anywhere in `sim/`) | grep: no `UserLimits`/`maximumStep` in `sim/` |
| secondaries | killed unless created inside the Detector region | `sim/src/Actions.cc:283-292` |
| threading | MT, `-t N`; E02 launched at 32 threads | `sim/megiddo_sim.cc:82-84`; `E02_implementation_notes.md:666-674` |
| world | G4Box half-size 378.478 m, material = outside air/vacuum | cfg:18; `sim/src/DetectorConstruction.cc:180-184` |
| rock | "Limestone" = Ca:C:O 1:1:3, density 2.3 g/cm³ (cfg value, homogeneous; NOT calibrated — kept by E01 scope) | cfg:16-17; `sim/src/DetectorConstruction.cc:129-152`; `experiments/specs/E01_ready_baseline.md:15` |
| tunnel + envelope | G4_AIR (tunnel as daughter of Terrain; envelope daughter of Tunnel) | `sim/src/DetectorConstruction.cc:244-260,350-355` |
| outside material | default G4_AIR (E00/E01); `--outside-air vacuum` → **G4_Galactic** (E02 mode: atmosphere already in the flux model) | `sim/src/DetectorConstruction.cc:162-178`; `sim/megiddo_sim.cc:65-66` |
| magnetic field | NOT IMPLEMENTED (none set; no field code in `sim/`) | grep: no `G4Mag`/field in `sim/` |

## 5. Geometry

- Meshes: `terrain.tmesh` (253 002 vertices / 506 000 facets, sha256
  c807bb…) and `tunnel.tmesh` (38 926 / 77 848, 76ac17…), read as
  `G4TessellatedSolid` of `G4TriangularFacet(ABSOLUTE)`, closed.
  `DATA.md:26-27`; `sim/src/DetectorConstruction.cc:33-62`;
  `runs/E02_stage0/r2.0/sim/run.log:22,24`.
- Frame/CRS: X east, Y north, Z up [m]; detector envelope centre = ITM
  (EPSG:2039) E 217397, N 721133, RTK alt 129.12 m.
  cfg:6-15; `configs/positions/sw_stairs_15m_az61.json:9-15` ("15 m from the
  foot of the SW stairs along the tunnel axis; +Y toward the shaft").
- Detector placement (sw_stairs): envelope centre at sim origin, +Y axis at
  azimuth 61° clockwise from north (`det_azimuth_y_deg`); bars rotated into
  this frame and validated against `detector_bars.csv` corners to < 0.1 mm.
  cfg:42; `sim/src/DetectorConstruction.cc:345-355,406-443`.

## 6. Void (E02)

| item | value | evidence |
|---|---|---|
| shape/material | axis-aligned cube (faces aligned to the detector azimuth), `G4_AIR`, daughter of Terrain, `pSurfChk=true` | `sim/src/DetectorConstruction.cc:267-343` |
| centre | (0, 0, 14.600919690150668) m — vertical through the detector, half the vertical overburden (28.768 m rock above detector top 0.217 m; 12.868 m above tunnel ceiling 1.733 m) | spec:41; `runs/E02_void_centre.json:3-8`; `E02_implementation_notes.md:63-69` |
| rotation | 61° about Z (default = `det_azimuth_y_deg`) | `sim/src/DetectorConstruction.cc:284-293` |
| sizes | L = 2.0/1.5/1.0/0.7/0.5/0.3 m, one cfg/run each + reference (no void) | spec:43; `scripts/run_e02.sh:77-85` |
| placement rationale | half-overburden on the vertical, cover ≥ 1 m verified: 11.87–12.72 m below, 14.90–15.75 m above for all L | `runs/E02_void_centre.json:9-40` |
| overlap/cover check | 8 corners inside terrain, outside tunnel, ≥ 1 m from both (terrain `DistanceToOut`; tunnel via 26-direction `DistanceToIn` sampling); fatal exception otherwise | `sim/src/DetectorConstruction.cc:296-332` |
| g4check chord validation | 0 overlaps; 17-ray fan through the void, navigator chord vs analytic oriented-box chord, fatal > 1 mm; measured max \|Δ\| = 7.0e-5 m, vertical chord 2.000 m, rock length reduced by exactly L (28.7678→26.7678 m at L=2) | `tools/geometry/g4check/g4check.cc:342-414` (r1 6b); `experiments/reviews/E02_r2.md:19`; `runs/E02_g4check/void_chord.json`; `E02_implementation_notes.md:71-74` |

## 7. Detector and reconstruction

- 4 layers × 23 triangular bars, pitch-interlocked: width 32 mm, height
  17 mm, length 400 mm, layers z = 0/6.2/31.5/37.7 cm, dirs XYXY,
  `G4_PLASTIC_SC_VINYLTOLUENE`, `G4ExtrudedSolid`; asic→layer 1 3 2 0.
  cfg:43-59; `sim/src/DetectorConstruction.cc:369-402`.
- Digitisation (Python, post-G4): Q = edep / 2.043 MeV/cm × 6545 ADC/cm
  (2.043 from the simulated vertical-muon peak); + per-ASIC Gaussian noise;
  3σ threshold; clip 12.5 kADC; spurious flags Poisson per layer (all layers,
  event-correlated); per-layer efficiency 1.0 (0.95 variant); sharing = pure
  partition of the *physically crossed* bar pair; position via the measured
  two-branch formula (`as_fitted` baseline, `continuous` bracket), single-bar
  at 1.6·(bar+1) cm; z from layer plane only.
  `configs/digitisation/position3_v1.yaml:21-59,62-74,90-133,135-149,160-174`;
  applied in `tools/analysis/digitise_reco.py:126-145`.
- Timing (thresholds in time, hit times, dT): **NOT IMPLEMENTED** (no time
  digitisation; measured `dT` histogram is empty anyway — characterization
  §9 line 341).
- Track reco: X layers → (x,z) line, Y layers → (y,z) line; ≥ 4 layers
  required (3-of-4 not fittable, counted); direction → θ, φ in the site
  frame, azimuth 61°. `configs/digitisation/position3_v1.yaml:160-174`;
  `sim/src/Actions.cc:118-120`.
- Tan-angle observable: tx = tanθ·sin(φ−61°), ty = tanθ·cos(φ−61°).
  `tools/analysis/void_detection.py:123-129`.
- Resolution (reco−true space angle, R3 signal): `as_fitted` 68 %/95 % =
  **3.05°/4.22°** (θ bias −0.05°); `continuous` 0.73°/2.14°; bracket
  0.6–3.1°. `experiments/reviews/E01_results.md:49-56`.
- Acceptance cuts (reco-implementable MIP): 4-of-4 AND every winning cluster
  Q_tot ∈ [2 000, 25 000] ADC AND sharing r ≤ 0.5.
  `configs/digitisation/position3_v1.yaml:175-184`; `digitise_reco.py:70`;
  `void_detection.py:106-120`.
- Ntuples (ROOT): `events` (15 cols: id, pdg, E0, θ0, φ0, true arrival
  θ/φ, entry pos/Ekin, rock/tunnel/opacity before entry, gen_disk_r) and
  `bars` (9 cols: id, layer, asic, bar, edep MeV, pathlen cm, edep-weighted
  local pos); one events row only if ≥ 1 bar has edep > 0; legacy `hits`
  ntuple separate. `sim/src/Actions.cc:32-58,166-214`. Digi output
  `tracks.npz`: truth + per-layer hits + θ/φ/slopes/intercepts + sample
  masks (mip_all, signal_all, …). `tools/analysis/digitise_reco.py:31-99`.

## 8. Analysis chain to the observable (E02)

- Binning: tan-angle (tx,ty) map, 3° bins (37/axis, odd, tanθ=0 at bin
  centre; 1.5° secondary), tan_max = 1.0.
  `tools/analysis/void_detection.py:63-64,132-157`.
- Reference/null: paired same-seed runs — one shared reference
  `E02_full_ref` (3.2e6, standard generator, disk r=2 m on the detector,
  θ≤17°, vacuum outside, seeds 12345 67890); each void run (0.6–3.2e6) is an
  event-identical prefix; Δr_i = (n_void − n_ref)/T isolates the signal
  (pairing verified bit-identical away from the cone: 574/574, 2790/2790).
  Blind null r⁰: full-acceptance 3.0e6 (1.2e6 existing + 1.8e6 extension,
  θ≤40°, different seeds), Nadaraya–Watson smoothed, σ = 2 bins, kernel
  variance propagated. `scripts/run_e02.sh:219-261`;
  `E02_implementation_notes.md:173-179`; `void_detection.py:562-620`;
  `experiments/reviews/E02_r2.md:14-16`.
- Statistics: μ_i(T) = r_i·T; per-bin σ_sys ∈ {0,1,2,5 %} + correlated
  normalisation nuisance (profiled); template MC error (σ_tpl·s)² in the
  variance; targeted Asimov Z_A; blind scan = top-hat windows {1,2,4,8} bins,
  global p from ≥ 1e4 null toys, KS-gated; T_det at global 3σ.
  `void_detection.py:173-200` et seq.; spec:57-99.
- Sim vs measured map: **NOT IMPLEMENTED** — no stage compares a simulated
  map to a measured `txtyN` map; E01 compares only 1-D distributions
  (Q_tot, r, multiplicity, θ: `E01_results.md:79-86`).
- Where real data enter: **E01 only** (digitiser calibration + shape
  checks, §3 above); the measured-only legacy tool
  `tools/analysis/transmission_ratio.py:1-22` (sky/tunnel HistsOut ratio)
  involves no simulation and is not part of the E01/E02 chain.

## 9. Gaps vs "real data + G4 events w.r.t. calibrated flux"

1. No absolute flux calibration is applied anywhere: rates are raw Guan-flux
   generator units; E02 reference map is NOT in calibrated-flux units.
   Fix: fit one normalisation scale to a real sw_stairs run and apply it as
   a scale factor / profiling nuisance in `void_detection.py`.
2. No measured dataset is attributable to sw_stairs: `position3` is an
   unrecorded third position; Megiddo HistsOut = position 1
   (`docs/measured_data_characterization.md:374-388`). Fix: obtain/record a
   sw_stairs exposure (logbook, position metadata) before any data claim.
3. Sim-vs-measured map comparison NOT IMPLEMENTED (only 1-D shapes in E01).
   Fix: add a stage comparing the simulated (tx,ty) rate map to a measured
   `txtyN` map in the same binning, acceptance-corrected.
4. The HistsOut producer (csvtoroot + ROOT macro) is not in the repo
   (`DATA.md:79-80`), so real-data maps cannot be regenerated from raw runs.
   Fix: port the producer or ingest the raw event csv.
5. Rock density/composition (CaCO₃, 2.3 g/cm³) is assumed, not calibrated;
   it sets opacity, A(L) and r⁰. Fix: profile ρ (or a per-bin opacity
   nuisance) against a measured transmission map.
6. Detection efficiency is not calibrated (not measurable from `position3`;
   YAML default 1.0). Fix: carry as a nuisance in σ_sys; a dedicated
   efficiency measurement needs an independent trigger.
7. Timing/dT is not digitised (measured dT empty). Fix: none until
   deadtime/exposure bookkeeping matters.
8. The position-phase ambiguity (one pitch, 1.6 cm; systematic
   −0.81 ± 0.50 cm) is carried, not resolved.
   `configs/digitisation/position3_v1.yaml:126-133`. Fix: resolve via a
   ≥3-layer study or a simulation-based phase calibration.
9. ±5 % generator normalisation (disk-radius choice) and 6 % sky residual
   are floors, not corrections; blind L≤0.3 detection is impossible at
   σ_sys ≥ 0.5 % for this reason (`E02_r2.md:38-42`). Fix: E03 designs that
   cancel model systematics (paired/self-normalising observables).

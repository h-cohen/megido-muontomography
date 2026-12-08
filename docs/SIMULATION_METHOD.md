# How simulated events are made and used — Megiddo muon tomography (one page)

**Goal of the repo.** Analyse the *real* detector's measured muon map using Geant4 events, normalised to the **calibrated flux**. The simulation supplies the expectation for each hypothesis (rock only, rock + void, …), and the measured map is tested against it. Evidence for every line below, with file:line: `docs/sim_chain_evidence.md`.

## 1. Event generation (primary muons)
- **Flux model.** Guan et al. (2015) modified Gaisser parametrisation of the sea-level muon flux I(E, θ), with Earth-curvature correction (`sim/src/MuonFlux.cc`).
- **Ranges and sampling.** E = 7.45 GeV–10 TeV; θ ≤ 81° (E02 scan ≤ 17°, null ≤ 40°). Sampled unweighted from a tabulated CDF (360 θ × 400 log E). μ⁺ fraction 0.555.
- **Launch geometry.** Each muon starts on a disk perpendicular to its direction, ~368 m up-sky from the detector, and is aimed at the detector. Disk radius r = 2 m (E02); the legacy run used 0.479 m, which clipped scattered tracks.
- **Atmosphere.** Outside the rock is vacuum, because the atmosphere is already in the flux model.
- **Exposure.** A run of N events equals a live time T = N / (Φ_int · πr²), where Φ_int is the flux integrated over the generated range: 3.30e-4 cm⁻²s⁻¹ for θ ≤ 17°. Generator normalisation systematic: ±5%.
- **Seeds.** Fixed (12345/67890) and recorded. Void runs reuse the reference seeds, so every void run is an event-for-event copy of the reference with only the void added.

## 2. Calibration against measured data
| Calibrated today (applied per event) | Status |
|---|---|
| Digitiser: charge scale 6545 ADC/cm, per-ASIC noise, 3σ thresholds, clipping, spurious hits, hit-position formula (from measured `position3` data) | **applied** (`configs/digitisation/position3_v1.yaml`) |
| Flux normalisation and angular shape vs the measured open sky. Data exist (SkyRoof: 503 h, 14.6 M events, 8.16 Hz) but **no sim-vs-measured comparison has been made** | **not calibrated** |
| Rock density (2.3 g/cm³ CaCO₃ assumed); detector efficiency (set to 1.0) | **not calibrated** |

The "6% floor" used in E02 is *not* a data calibration. It is a simulation self-check: Geant4's open-sky 4-of-4 rate is 0.9414 ± 0.006 of the straight-line geometric expectation (after μ decay). It enters only as a model-uncertainty floor.

**Consequence.** Today the simulated maps are in raw model-flux (Guan) units, not calibrated-flux units. This does not affect E02's paired void-minus-reference *signal*. It does affect every absolute statement, such as detection times or any comparison with real data. See §6.

## 3. Geant4 transport
- Geant4 11.4.3, FTFP_BERT, multithreaded.
- Production cut 1 m in the rock and 0.1 mm in the detector. Secondaries made outside the detector are dropped.
- No magnetic field.
- Energy loss, multiple scattering and decay are all simulated, so the angular smearing from the rock is included.

## 4. Rock, tunnel and void
- **Terrain and tunnel.** Built from the LiDAR meshes as closed tessellated solids (terrain 506k facets, tunnel 78k; checksums in `DATA.md`). The site frame is ITM (EPSG:2039), X east, Y north. Rock is homogeneous limestone at 2.3 g/cm³. The tunnel is air.
- **Detector placement.** The position is a config (`configs/positions/*.json`), and the analysis runs over many tunnel positions. E02 uses sw_stairs: 15 m from the foot of the SW stairs, detector +Y axis at azimuth 61°, with 28.8 m of rock overhead.
- **Void (E02).**

    - Shape: an air cube of side L = 2.0, 1.5, 1.0, 0.7, 0.5, 0.3 m, aligned with the detector at 61°.
    - Position: directly above the detector at half the overburden (centre z = 14.60 m, at least 11.9 m of rock on each side).
    - Validation: Geant4's own overlap check; ray tracing confirms the rock path is shortened by exactly L (error < 0.1 mm).

## 5. Detector and reconstruction
- **Detector.** 4 layers (X, Y, X, Y) × 23 triangular plastic-scintillator bars (32 × 17 × 400 mm).
- **Digitisation and fit.** Geant4 energy deposits pass through the calibrated digitiser (§2). One straight line is fitted per projection, and all 4 layers are required.
- **MIP selection.** Total charge Q_tot between 2 and 25 kADC, sharing r ≤ 0.5.
- **Angular resolution.** 3.05° (68%).
- **Observable.** A rate map in tan-angle (tx, ty) with 3° bins, 37 × 37, centred on the zenith.

## 6. From simulation to the real detector (the intended analysis)
1. **Flux calibration.** Fit the overall normalisation (and, if it is resolved, an angular-shape term) of simulated vs measured **open-sky** maps through the same digitiser and cuts. Apply it to every simulated map.
2. **Reference prediction.** Calibrated rate per bin, rock only: r⁰ᵢ. Rock density/opacity enters as a nuisance, constrained by the tunnel data in void-free regions.
3. **Compare with the measurement.** Test the measured tunnel map nᵢ against r⁰ᵢ·T with Poisson statistics plus model systematics σ_sys. Look for deficits or excesses with the E02 procedure (targeted Asimov test or blind window scan with toy-calibrated global p-value).
4. **Interpret.** Excesses are compared with the void templates (r⁰ + Δr(L)) to estimate size and location.

**Open gaps, to close before any claim about real data:**

- (a) Do the flux calibration (simulated vs measured SkyRoof map) and apply it. It does not exist yet.
- (b) Multiple positions. The analysis will cover many tunnel positions, each with its own config (`configs/positions/`: sw_stairs, deepest_floor so far) and its own Geant4 runs. Every measured dataset needs its position recorded. The Megiddo Pos1 data (1.4 M events, 611 h) have no coordinates or azimuth in the repo, and `position3` has no recorded location.
- (c) Add the simulated-vs-measured (tx, ty) map comparison. Only 1-D checks exist today.
- (d) The tool that produces the measured maps (HistsOut) is not in the repo.
- (e) Rock density and detector efficiency are uncalibrated.

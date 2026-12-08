# Megiddo muon tomography — setup verification report (E01)

**Position:** `sw_stairs_15m_az61` (detector in the tunnel under the Tel Megiddo hill)
**Date:** 2026-12-04 · **Experiment:** E01 "ready baseline"
**Scope:** tunnel-aware Geant4 geometry + the real 92-bar detector + measured-calibrated digitisation. No voids / density anomalies (deferred by the user).

> **How to read the numbers.** Every number carries the run it comes from
> (`R2`…`R5`, `E00`, `E01_pilot_*`) and one validity label:
> **✅ valid** — unaffected by the open issues; **⚠️ BIASED** — an absolute
> rate/acceptance/transmission that is known to be wrong until the generator
> stand-off is fixed (quantified in §4.3; the E_min check is §6.9); **⏳ pending** — not yet
> measured/settled. Definitions are copied into the JSON meta of every
> analysis output; the machine-readable ledger is `experiments/results.jsonl`.

## Contents

1. [Summary](#1-summary)
2. [Environment & provenance](#2-environment--provenance)
3. [Geometry](#3-geometry)
4. [Muon source](#4-muon-source)
5. [Detector model & calibration](#5-detector-model--calibration)
6. [Results (E01)](#6-results-e01)
7. [Limitations & open questions](#7-limitations--open-questions)

---

## 1. Summary

### 1.1 What is set up

* A self-contained Geant4 11.4.3 model of the Tel Megiddo hill built from the
  legacy LiDAR-derived meshes: the full terrain tessellated solid plus a
  separate air **tunnel** volume carved out of it, with the detector envelope
  placed at the installed position and azimuth (`sw_stairs_15m_az61`, detector
  +Y axis at 61° clockwise from north).
* The **real 92-bar detector**: 4 layers (X, Y, X, Y) × 23 triangular
  scintillator bars, 1.6 cm pitch, 3.2 cm width, 1.7 cm thickness, 40 cm
  length, layer z = 0 / 6.2 / 31.5 / 37.7 cm. Geometry from
  `detector_bars.csv`, built with the same construction as the legacy
  `g4check` and validated corner-by-corner (max deviation 0.62 µm, 0 overlaps).
* A **digitisation + reconstruction chain** driven by a single YAML
  (`configs/digitisation/position3_v1.yaml`) whose parameters are the measured
  values from `docs/measured_data_characterization.md` (charge scale, per-ASIC
  noise, threshold, spurious rates, sharing/position formulas). Two readings of
  the documented one-pitch phase are provided: `as_fitted` (baseline, the
  literal measured formula) and `continuous` (branches aligned at equal
  sharing).
* Reproduction of the legacy baseline (E00): identical exposures, 3158/3158
  hit rows for the primary position, KS p ≈ 1 on the generated distributions,
  a bit-identical 2880-ray navigator table and 0 overlaps.
* Three 2M-event production runs (R2–R4) plus the 300k E_min check (R5),
  digitised
  in both branch modes, and a complete analysis stage (rate, transmission,
  acceptance, efficiency, resolution, tunnel effect, legacy comparison,
  sim-vs-measured) with all outputs in `runs/E01_*` and `runs/E01_analysis/`.

### 1.2 What is validated

| item | evidence | label |
|---|---|---|
| Geometry navigation (terrain + tunnel + 92 bars) | `E00_sw_stairs_15m_az61` ray table: 2880 rays, max &#124;ΔL&#124; = 0.0 m vs legacy; 95 placement checks, 0 overlaps | ✅ valid |
| Legacy baseline reproduction | E00: exposure rel. diff 0.0, 3158 hits (z = +0.00σ), KS θ/φ/E p = 1.000 | ✅ valid |
| Tunnel carving in the ray trace | `E01_pilot_s2_g4check`: median &#124;ΔL&#124; = 7.7 cm vs `pathlength.npz`, tunnel 1.52 m vertically (legacy 1.52 m) | ✅ valid |
| Detector model | 92 bars built from the CSV, apex parity verified for all bars, 0 overlaps | ✅ valid |
| Digitised charge scale / MIP | vertical-muon per-layer edep 3.31 MeV over 1.62 cm = 2.043 MeV/cm (`E01_pilot_s3_vertical`) | ✅ valid |
| Angular resolution | 68 % containment 3.05° (`as_fitted`) / 0.73° (`continuous`), signal, R3 | ✅ valid (bracket) |
| Tunnel rate ratio | R3/R2 = 1.030 ± 0.010 vs 1.074 straight-line prediction | ✅ valid (both sides same E_cut) |
| Sim-vs-measured shapes | reco θ KS D = 0.0125, p = 0.070; multiplicity means within 8 %; Q_tot 7 % low | ✅ valid (mismatch reported) |
| Absolute rate / acceptance / transmission | suppressed 1.5–3.4× by the 368 m generation stand-off | ⚠️ BIASED |
| Noise / fake-track model | random-in-time flags over-predict 4-fold coincidences | ⏳ pending |

### 1.3 What is pending

* **Generator fix (blocker).** The muons are generated on a 0.479 m disk
  368 m above the detector and traverse ~1.21 radiation lengths of air
  (368 m to the detector centre) before entering the rock/detector. Multiple scattering defocuses the beam by
  0.86°/p(GeV) and displaces it by ≈3.2 m/p(GeV); this suppresses the rate by
  3.4× in the open-sky run and by 1.5× in the rock run. All absolute
  rates/acceptances/transmissions are therefore **BIASED — pending generator
  fix**; ratios (resolution, tunnel on/off, detector model, shapes) are valid.
* **Detector noise model / trigger.** The measured spurious-flag rates are
  applied per stored event; they reproduce the measured hit multiplicity but
  predict that ~70 % of 4-fold tracks contain a noise-only layer, which cannot
  be right for a real 4-fold trigger. A time-correlated (muon-triggered)
  cross-talk model needs raw event data not in the repository.
* **The one-pitch readout phase** cannot be settled from the measured files;
  the resolution is quoted as the 0.6–3.1° bracket.
* **Void / anomaly phase** — deliberately deferred until the user decides on
  the generator fix and the detector-noise model.

### 1.4 Open questions for the user

1. **Generator fix choice** (§7.3): small `gen_radius` re-run (cheap, changes
   the sampling solid angle / path-length weighting), a vacuum beam pipe from
   the disk to the hill, or an explicit per-event generator at the hill
   surface with the flux model applied there. Our recommendation: generate at
   the hill surface (few metres stand-off) and keep the analytic flux × disk
   normalisation, which removes the artefact at the source.
2. **Is the installed detector really at `sw_stairs_15m_az61`?** E00 and E01
   use this position; `deepest_floor_az281` exists as a second legacy position.
3. **Noise/trigger model**: do we have access to raw event files
   (`DET*_filter.csv`) to measure the time correlation of the spurious flags?
4. Acceptance of the **0.6–3.1° resolution bracket** as the baseline number
   for the paper, until a 3-point/rotated reference measurement resolves the
   phase.

---

## 2. Environment & provenance

### 2.1 Software

| item | value |
|---|---|
| Geant4 | 11.4.3 (conda-forge env `.g4env`, symlink into `/data`) |
| Physics list | `FTFP_BERT` (unchanged from legacy), production cut 1 m globally; region `Detector` cut 0.1 mm |
| Compiler / build | conda-forge gcc 15.3.0, C++17, `CMAKE_BUILD_TYPE=Release` |
| Python | 3.12.3 via `uv` (numpy 2.5.5, scipy 1.18.1, matplotlib 3.11.2, uproot 5.7.8, pandas 3.1.2, pyyaml) |
| Host | AMD EPYC 73F3, 64 cores, 220 GB RAM; runs used 32 threads each, two lanes |
| Code provenance | `sim/` (C++), `tools/analysis/` (Python), `configs/`; no git commit was made in this task |

### 2.2 Data provenance (`DATA.md`, sha256)

| file | sha256 (prefix) |
|---|---|
| `terrain.tmesh` | `c807bbc888b8bf07…` |
| `tunnel.tmesh` | `76ac172726d0697c…` |
| `detector_bars.csv` | `60cea1b183db8bd3…` |
| `pathlength.npz` | `b3761c96bc824242…` |
| `terrain.cfg` (legacy original) | `c5656c4133a21288…` |

All large data live outside git under `data/` and `runs/` (symlinks into
`/data/hadar/megido-muontomography/`); code uses repo-relative paths only.
Measured calibration inputs: `data/measured/position3/`
(`real_pairs.csv`, `tracks.xlsx`, `output.root`, fit summaries).

### 2.3 Repository layout

```
sim/            Geant4 application (geometry, generator, scoring, g4check)
configs/        geometry/ (position configs), digitisation/ (YAML), positions/
tools/analysis/ digitisation, reconstruction, maps, defocus, figures
data/ ->        staged geometry, reference outputs, measured files (DATA.md)
runs/ ->        E00_*, E01_R2..R5, E01_pilot_*, E01_analysis/  (gitignored)
experiments/    specs/, reviews/, configs/, logs/, results.jsonl
reports/        setup_report.html / .md, figures/
```

### 2.4 How to reproduce

```bash
source scripts/g4env.sh                       # Geant4 11.4.3
# production runs (two lanes, 32 threads each; ~2.8 h wall on the slower lane)
nohup scripts/run_e01.sh laneA > experiments/logs/E01_driver_laneA.out 2>&1 &
nohup scripts/run_e01.sh laneB > experiments/logs/E01_driver_laneB.out 2>&1 &
# digitise + reconstruct (both branch modes)
uv run python tools/analysis/digitise_reco.py runs/E01_R3/sim/megiddo_rock.root \
    --bars data/geometry/sw_stairs_15m_az61/detector_bars.csv \
    --branch-mode as_fitted -o runs/E01_R3/digi_as_fitted
# maps, defocusing, figures, tests
uv run python tools/analysis/e01_maps.py --rock runs/E01_R3/digi_as_fitted/tracks.npz \
    --sky runs/E01_R4/digi_as_fitted/tracks.npz \
    --tunnel-off runs/E01_R2/digi_as_fitted/tracks.npz \
    --emin-check runs/E01_R5/digi_as_fitted/tracks.npz \
    --legacy runs/E00_sw_stairs_15m_az61/sim/megiddo_rock.root \
    -o runs/E01_analysis/maps_as_fitted
uv run python tools/analysis/e01_defocus.py --sky runs/E01_R4/digi_as_fitted/tracks.npz \
    --rock runs/E01_R3/digi_as_fitted/tracks.npz \
    --rays runs/E01_pilot_s2_g4check/rays_g4.csv -o runs/E01_analysis
uv run python tools/analysis/e01_setup_figures.py
uv run pytest tests/ -q                        # 23 passed
```

Run records: `experiments/results.jsonl` (one JSON object per line).
Configs per run: `experiments/configs/E01_R*.json` / `.mac`.

---

## 3. Geometry

### 3.1 Terrain, tunnel, detector position

The terrain mesh is a 500 m × 500 m LiDAR surface (253 002 vertices, 506 000
triangles), z from −20 m to +40.6 m in the detector frame (detector centre =
0,0,0; X east, Y north, Z up). The tunnel mesh (38 926 vertices) is a separate
air volume: x ∈ [−22.1, 45.3] m, y ∈ [−10.9, 26.9] m, z ∈ [−1.5, 15.3] m, i.e.
the gallery runs through the hill roughly NE–SW, its long axis near the
detector +Y azimuth (61°/241°), and rises slightly.

![Terrain top view with tunnel, detector and detector +Y axis (az 61°)](figures/fig_geometry_topview.png)

*Figure 3.1 — Terrain altitude (colours), tunnel footprint (blue), detector at
the origin (red star) and the detector +Y axis (61° clockwise from north). Data:
`data/geometry/sw_stairs_15m_az61/terrain.ply`, `tunnel.ply`, `terrain_full.cfg`.*

The detector sits **28.8 m of rock below the surface vertically** (66.2 m.w.e.
at ρ = 2.3 g/cm³) with **1.52 m of tunnel air above it** (legacy and G4 ray
trace agree to the centimetre).

![Vertical section along the detector +Y axis (az 61°)](figures/fig_section_along_az61.png)

![Vertical section across the detector +X axis (az 151°)](figures/fig_section_across_az61.png)

*Figures 3.2–3.3 — Vertical sections through the detector along and across the
detector axes; the ±3 m slab projection of the mesh is shown as points, the 90th
percentile per 0.5 m as the surface line, and the tunnel as blue points.*

### 3.2 Overburden and opacity maps

The straight-line ray trace from the detector (`rays_g4.csv`, 16 θ × 180 φ,
G4 `g4check`) gives, for every direction, the rock path and the tunnel path.

| quantity | value | label |
|---|---|---|
| vertical rock path | 28.6–28.9 m (median 28.8) | ✅ valid |
| vertical opacity | 66.2 m.w.e. | ✅ valid |
| median rock path over all directions | 36.0 m (82.8 m.w.e. at ρ = 2.3) | ✅ valid |
| maximum rock path / opacity | 184.3 m / 424 m.w.e. (θ ≈ 78°) | ✅ valid |
| tunnel path vertically | 1.52 m (3.5 m.w.e.) | ✅ valid |
| tunnel path median / maximum | 1.45 m / 15.9 m (36.6 m.w.e.) | ✅ valid |
| median &#124;ΔL&#124; G4 vs `pathlength.npz` | 7.7 cm (90 % within 18.3 cm, max 63.4 cm) | ✅ valid |

![Overburden maps with and without the tunnel](figures/fig_overburden_maps.png)

*Figure 3.4 — Rock path (top) and opacity (bottom) as a function of zenith and
azimuth, with the tunnel carved (left) and the tunnel removal (right). The
azimuthal structure at φ ≈ 60°/240° is the gallery; the thin ridge at
φ ≈ 290° is the stairway shaft. Run: `E01_pilot_s2_g4check/rays_g4.csv`.*

The tunnel removes 5.3 % of the vertical rock path and up to 36.6 m.w.e. along
the gallery axis; the median over all directions is only 1.45 m (3.3 m.w.e.),
so the expected vertical rate increase is ~7 % (§6.7).

### 3.3 Detector model

92 bars: 4 layers X, Y, X, Y (z = 0, 6.2, 31.5, 37.7 cm), 23 bars per layer,
bar 3.2 cm wide × 1.7 cm thick × 40 cm long, 1.6 cm pitch, interlocking
triangles (alternating apex up/down). The readout origin is 19.2 cm from the
bar end (`bar_origin_cm`), so the usable coordinate is
u = 100·(detector-frame x or y) + 19.2 cm. ASIC→layer = 1 3 2 0.

![92-bar detector layout](figures/fig_detector_layout.png)

*Figure 3.5 — Plan view in the simulation frame and XZ/YZ projections of the
92 bars (red/orange = X layers, blue/green = Y layers). Data:
`data/geometry/sw_stairs_15m_az61/detector_bars.csv`.*

### 3.4 Geant4 validation

| check | result | run | label |
|---|---|---|---|
| placement overlaps | 95 `OK!`, 0 overlaps | `E00_sw_stairs_15m_az61_g4check` | ✅ valid |
| built bars vs CSV corners | max deviation 0.62 µm (fatal > 0.1 mm) | E01 construction | ✅ valid |
| navigator rays | 2880/2880 rays, max &#124;ΔL&#124; = 0.0 m vs legacy | `E00_sw_stairs_15m_az61_g4check` | ✅ valid |
| ray trace with tunnel | median &#124;ΔL&#124; 7.7 cm vs `pathlength.npz` | `E01_pilot_s2_g4check` | ✅ valid |
| vertical tunnel length | 1.52 m (legacy 1.52 m) | `E01_pilot_s2_g4check` | ✅ valid |
| E00 regression | exposure 6920.88 s (diff 0.0), 3158/3158 hits, KS p = 1.000 | `E00_sw_stairs_15m_az61_sim` | ✅ valid |

---

## 4. Muon source

### 4.1 Flux model

Sea-level Guan et al. (2015) parametrisation, as implemented in
`sim/src/MuonFlux.cc`:

I(E, cosθ) = 0.14·a^−2.7·[1/(1+1.1E·cs/115) + 0.054/(1+1.1E·cs/850)],
a = E·(1 + 3.64/(E·cs^1.29)),
cs² = (cos²θ + P1² + P2·cos^P3θ + P4·cos^P5θ)/(1 + P1² + P2 + P4),
P = (0.102573, −0.068287, 0.958633, 0.0407253, 0.817285).

![Guan spectrum and zenith distribution](figures/fig_flux_model.png)

*Figure 4.1 — Spectrum at four zenith angles (left, scaled by E^2.7 for
display) and the zenith distribution with the generator range 0–81° (right).
This is the same formula re-implemented in `tools/analysis/e01_maps.py`; the
re-implementation reproduces the run summary flux integral to 1.4 × 10⁻⁶.*

### 4.2 Generator and normalisation

* Muons start on a **sphere of radius 367.999 m** (so the generation disk is
  368 m from the detector centre) and are displaced uniformly in a **disk of
  radius 0.479327 m** perpendicular to the sampled direction; they are launched
  toward the detector along −sky. θ is sampled from the flux (uniform in
  cos θ within a cell), φ uniform in [0, 2π), E uniform in log E in
  [E_min, 10 TeV].
* Normalisation: exposure = N_generated / (Φ·S_disk) with
  S_disk = π·0.479327² = 7217.95 cm². Every run uses its own flux integral and
  exposure.

| run | geometry | N gen | flux integral [cm⁻²s⁻¹] | exposure [s] | label |
|---|---|---|---|---|---|
| `E01_R2` | full, tunnel **off** | 2 000 000 | 0.00400364 | 69 208.8 | ⚠️ BIASED |
| `E01_R3` | full, tunnel **on** | 2 000 000 | 0.00400364 | 69 208.8 | ⚠️ BIASED |
| `E01_R4` | sky (rock → air), E_min 0.2 GeV | 2 000 000 | 0.0171145 | 16 190.2 | ⚠️ BIASED |
| `E01_R5` | full tunnel on, E_min 1 GeV | 300 000 | 0.0134146 | 3 098.34 | ⚠️ BIASED |
| `E00_sw_stairs_15m_az61` | legacy 2-plane, no tunnel | 200 000 | 0.00400364 | 6920.88 | ⚠️ BIASED |

Seeds 12345/67890 for R2/R3 (same A/B pair); 32 threads.

### 4.3 The generator-defocusing issue (blocker) — quantified

The 368 m air path is 1.21 radiation lengths (X0 = 304.9 m), independent of
zenith (the disk is on a sphere of radius 368 m around the detector). Multiple
Coulomb scattering gives a projected angle

σ_θ ≈ (13.6 MeV / p) · √(x/X0) = **0.86°/p(GeV)** (space angle ≈ √2 larger),

and a lateral random-walk displacement σ_x ≈ σ_θ·L/√3 ≈ **3.2 m/p(GeV)**
(σ_θ in radians).
At 10 GeV that is 0.32 m — larger than the 0.20 m detector half-size. The
generator therefore sprays most of the beam past the detector, and only the
high-energy tail survives; the observed rate is suppressed.

**(i) Open-sky run R4 (no rock: isolates the air).** A straight-line Monte
Carlo of the *same* generator (2 × 10⁶ lines through the four bar-layer
rectangles, no material) predicts:

| quantity | straight-line geometry | R4 sky observed | loss factor | label |
|---|---|---|---|---|
| fraction of generated muons reaching ≥1 layer | 0.2833 | 0.0834 (166 708 / 2 000 000) | 0.294 (3.4×) | ⚠️ BIASED (this *is* the bias) |
| fraction crossing all 4 layers | 0.0408 | 0.0135 (26 983 / 2 000 000) | 0.330 (3.0×) | ⚠️ BIASED |

Geometric impact-point radius at the detector plane: 68 % = 0.287 m, 95 % =
0.524 m. The geometric 4-layer acceptance falls from 1437 cm² at θ = 2.5° to
32 cm² at θ = 47.5° and ≈0 above 57.5°.

**(ii) Rock run R3 (absolute rate vs analytic prediction).** The prediction is
flux × S_disk × P_gen(bin) × geometric 4-layer crossing × P(E > E_cut), with
E_cut from the CSDA range at the straight-line rock length (`rays_g4.csv`) and
the R3 generation floor 7.45 GeV. The same E_cut model is used on both sides.

| quantity | simulation | prediction | ratio | label |
|---|---|---|---|---|
| 4-of-4 truth rate (all directions) | 0.3257 Hz (22 538 events / 69 208.8 s) | 0.4837 Hz | **0.673** | ⚠️ BIASED |
| median per-bin ratio | — | — | 0.678 | ⚠️ BIASED |

The R3 loss factor is *smaller* than the sky loss because rock scattering
(≈260 X0 of limestone) already dominates the angular spread of the muons that
survive to the detector; the air defocusing is an additional convolution.
It therefore cannot be separated from physical rock scattering with the
existing runs — the sky run is the clean measurement of the artefact.

Dependence on opacity / required energy (bins over all analysis cells):

| mean opacity [m.w.e.] | mean E_cut [GeV] | 4-of-4 truth / prediction | 4-of-4 events | label |
|---|---|---|---|---|
| 59.0 | 12.0 | 0.685 ± 0.013 | 3014 | ⚠️ BIASED |
| 67.8 | 13.8 | 0.678 ± 0.006 | 15 235 | ⚠️ BIASED |
| 88.6 | 18.1 | 0.642 ± 0.011 | 3663 | ⚠️ BIASED |
| 108.7 | 22.3 | 0.678 ± 0.028 | 571 | ⚠️ BIASED |
| 129.7 | 26.7 | 1.07 ± 0.16 | 45 | ⚠️ BIASED (statistics) |

The loss is essentially flat (0.64–0.69) over the well-populated opacity range
and shows no strong E_cut trend; the high-opacity points are statistics-limited.

![Defocusing: sky fraction and deflection](figures/fig_defocus_sky.png)

*Figure 4.2 — Left: fraction of generated muons reaching ≥1 / all four layers,
straight-line geometry (grey) vs R4 sky (red). Right: measured arrival-direction
deflection vs generated energy in R4 (no rock); the dashed line is the Highland
air expectation 0.86°/p.*

**(iii) Deflection and lateral-displacement evidence.**

* R4 sky (air only): median deflection 0.073°, 68 % 0.110°, 95 % 0.24°; the
  projected rms matches the Highland air prediction at 5–100 GeV (e.g. 0.092°
  vs 0.117° at 7.3 GeV, 0.058° vs 0.063° at 13.7 GeV, 0.032° vs 0.031° at
  27.8 GeV). At the lowest energies the observed deflection is *smaller* than
  Highland (0.46° vs 0.56° at 1.5 GeV) because the largest scatters miss the
  detector — the selection signature of the defocusing itself.
* Derived lateral displacement from the 68 % deflection at the median detected
  energy (10.6 GeV): **0.41 m**, comparable to the 0.479 m generation disk and
  twice the detector half-size. The analytic beam spot is 0.32 m at 10 GeV,
  0.48 m at 6.6 GeV, 1.6 m at 2 GeV.
* R3 rock+air: median deflection 0.692° — dominated by *physical* multiple
  scattering in the rock (e.g. 0.44° at 32 GeV), not by the generator.

![Defocusing loss map](figures/fig_defocus_lossmap.png)

*Figure 4.3 — R3 4-of-4 truth rate divided by the straight-line prediction,
per (θ, φ) bin, and the loss factor vs θ. BIASED quantities: this map
measures the bias; it does not correct it.*

![Loss vs opacity and E_cut](figures/fig_defocus_opacity.png)

*Figure 4.4 — Loss factor vs overburden opacity and vs the mean E_cut.*

**Consequences for the claims.**

* BIASED (must not be quoted as physics until fixed): absolute rate,
  acceptance A(θ,φ), rock/sky transmission, the R5 E_min truncation check, the
  absolute 4-of-4 truth rate.
* VALID: per-track angular resolution, the R3/R2 tunnel ratio (same E_cut on
  both sides), the detector model and all shape comparisons, the geometry and
  the overburden/opacity maps.
* The loss factors above (3.4× sky, 1.5× rock) are themselves the quantitative
  correction that a future generator fix must remove; they are reproducible
  from `runs/E01_analysis/e01_defocus.json`.

---

## 5. Detector model & calibration

### 5.1 Digitisation chain

For every `bars` row of the Geant4 ntuple (event id, layer, ASIC, bar, edep,
primary step length, edep-weighted position):

1. **Light**: Q = edep / 2.043 MeV/cm × 6545 ADC/cm (MIP-equivalent path).
   Delta rays keep their own bar/channel.
2. **Noise**: per-ASIC Gaussian σ (20.7/23.1/44.1/42.7 ADC); a channel is
   flagged above 3σ; amplitudes clipped at 12 500 ADC.
3. **Spurious flags**: Poisson with the measured excess rates
   (1.075/1.613/1.123/1.352 per layer per stored event), drawn in **every**
   layer including non-crossed ones.
4. **Clustering**: adjacent bar indices form a cluster; the primary cluster is
   the largest total charge; the primary bar is the largest charge; the partner
   is the adjacent crossed bar with the largest charge; r = Q_partner/(Q_p+Q_par).
5. **Position**: measured formulas, cell = higher-index bar,
   left d = 0.794508 − 1.594508 r, right d = 0.800000 + 1.594508 r (cm),
   single bar at 1.6(bar+1); z = z_layer + 1.7·(edep-weighted apex-up fraction).
6. **Track**: straight line through (x,z) and (y,z); 4-of-4 required (a 3-of-4
   *track* is geometrically impossible in the X,Y,X,Y layout); direction in the
   site frame (detector +Y = azimuth 61°).

### 5.2 Parameters (from the measured characterization)

| parameter | value | source |
|---|---|---|
| charge scale | 6545 ADC per cm of MIP path | characterization §3, §11 #1 |
| MIP edep scale | 2.043 MeV/cm | `E01_pilot_s3_vertical` (mean edep/path) |
| full scale | 12 500 ADC | §3, §11 #7 |
| noise σ per ASIC | 20.7 / 23.1 / 44.1 / 42.7 ADC | §2, §11 #5 |
| threshold | 3σ | §2, §11 #6 |
| spurious per layer/event | 1.075 / 1.613 / 1.123 / 1.352 | §6, §11 #8 |
| position formulas | as above | §4, §11 #10 |
| absolute phase | −0.81 ± 0.50 cm (systematic, not applied) | review r1 |
| MIP-cut (analysis) | Q_tot 2–25 kADC, r ≤ 0.5 | review r2 #3 |

### 5.3 Simulated vs measured observables

R3, signal sample, `as_fitted`:

| observable | simulation | measured | KS / χ² | label |
|---|---|---|---|---|
| Q_tot vertical (cos θ > 0.97), median | 10 156 ADC | 10 911 ADC | D = 0.215, p ≈ 0 | ✅ valid (7 % low) |
| sharing ratio r, mean | 0.254 | 0.365 | D = 0.385, p ≈ 0 | ✅ valid (mismatch reported) |
| multiplicity L0/L1/L2/L3 | 2.99/3.46/3.01/3.10 | 3.075/3.613/3.123/3.352 | χ²/ndf 189/52/164/76 | ✅ valid (reported) |
| reco θ, median | 21.73° | 21.75° | D = 0.0125, p = 0.070 | ✅ valid |
| single/pair/extra cluster fraction | 0.101/0.755/0.144 | 0.128/0.872/(n/a) | — | ✅ valid |

![Simulated vs measured observables](figures/fig_results_measured.png)

*Figure 5.1 — Q_tot (cos θ > 0.97), sharing ratio, multiplicity per layer and
reconstructed θ: simulation (R3, `as_fitted`, signal) vs measured `position3`.
Runs: `E01_R3_digi_as_fitted`, `data/measured/position3`.*

The simulation is 7 % low in Q_tot, narrower in r (the geometric path split
has a low-r tail the measured threshold truncates), and 3–7.5 % low in
multiplicity (largest in L3). These are reported, not tuned (spec: no parameter tuning).

### 5.4 The −0.81 cm phase

The measured formula family is internally inconsistent by half a pitch: at
equal sharing the left branch gives 1.6m + 0.0 and the right branch 1.6m + 1.6.
Applied to the physical pair this produces reco − true = ∓0.8 cm depending on
which bar is the primary. A **uniform** −0.81 cm offset applied to every layer

* shifts every position and the extrapolated intercepts by −0.810 cm
  (`E01_pilot_digi_fix_phase_off`),
* leaves the angles **bit-identical** (Δθ = 0.00°, 68/95 % unchanged),

so it is a pure position-offset systematic and cannot explain an angular bias.
What matters is the relative branch step: `as_fitted` 3.0°, `continuous`
0.4–1.5°. This is why the resolution is quoted as a bracket.

### 5.5 Noise, fake tracks and the trigger question

With the measured spurious rates drawn in every layer, 159 080 layer clusters
on R3 have no physical light, and **69.7 %** of the 4-of-4 tracks contain at
least one noise-only layer (the `all` sample). In the model these fake layers
are filled by random-in-time flags, so the `all`-sample rate (1.052 Hz) is
3.3× the `signal` rate (0.319 Hz). This cannot be right for the real detector:
the measured multiplicity histogram describes the *already 4-fold-triggered*
sample, so its flags are presumably correlated with the muon (cross-talk),
which the random-in-time model does not capture. The measured files cannot
settle it.

Handling: physics maps use the truth-level `signal` sample; the `all` sample is
reported as a **background-inclusive bound**; `clean` is used only for
resolution. A time-correlated noise model requires raw event files.

---

## 6. Results (E01)

### 6.0 Run summary

| run | geometry | N gen | exposure [s] | ntuple events | 4-of-4 primary | signal tracks | label |
|---|---|---|---|---|---|---|---|
| `E01_R2` | full, tunnel off | 2 000 000 | 69 208.8 | 120 681 | 21 840 | 21 458 | ⚠️ BIASED |
| `E01_R3` | full, tunnel on | 2 000 000 | 69 208.8 | 124 525 | 22 538 | 22 093 | ⚠️ BIASED |
| `E01_R4` | sky | 2 000 000 | 16 190.2 | 167 016 | 26 982 | 26 470 | ⚠️ BIASED |
| `E01_R5` | tunnel on, E_min 1 GeV | 300 000 | 3 098.34 | 5 612 | 1 030 | 1 013 | ⚠️ BIASED |

"4-of-4 primary" = events where the primary muon crossed all four layers
(`n_layers_primary = 4`); this is the correct efficiency denominator.

### 6.1 Rate maps and integrated rate (R3)

| sample | tracks | rate [s⁻¹] | label |
|---|---|---|---|
| signal (baseline) | 22 093 | **0.3192** | ⚠️ BIASED |
| all (background-inclusive) | 72 793 | 1.0518 | ⚠️ BIASED |
| mip (reco-implementable cut) | 22 001 | 0.3179 | ⚠️ BIASED |
| clean (four pairs) | 9 747 | 0.1408 | ⚠️ BIASED |

The MIP cut (every cluster Q_tot in band, r ≤ 0.5) has **96.6 % efficiency**
and **97.0 % purity** relative to the truth `signal` (R3, `E01_R3_digi_as_fitted`);
it is the selection to use on real data.

![Rate maps](figures/fig_results_rate_map.png)

*Figure 6.1 — Reconstructed rate per (θ, φ) bin (left), track tangents in the
detector frame (middle) and rate vs θ (right). R3, signal sample. The absolute
normalisation is BIASED by the generator defocusing; the shape is valid.*

Peak rate is at θ ≈ 17.5–22.5° (0.052 Hz per 5° bin); the vertical bin has
0.013 Hz, and the rate falls to 0.0035 Hz at 47.5° and zero above ~55°.

### 6.2 Transmission (R3/R4)

Per-bin transmission = rate_rock/rate_sky with Poisson errors; the rock run's
E_min is a physical cut and the sky run keeps the full flux.

| quantity | value | label |
|---|---|---|
| median per-bin transmission | 0.191 (relative error ~17 % per bin) | ⚠️ BIASED (≈2.3× high) |
| transmission at θ = 2.5° / 22.5° / 47.5° | 0.214 / 0.196 / 0.184 | ⚠️ BIASED |

The ratio is biased **high** because both the numerator and the denominator are
suppressed, but the sky run (E_min 0.2 GeV) loses 3.4× of its beam while the
rock run (E_min 7.45 GeV) loses only 1.5×. Using the loss factors of §4.3 the
true transmission is estimated as 0.191 × (0.294 / 0.673) = **0.083**,
consistent with the earlier 20k pilot (0.078). Do not quote 0.19 as the
physical transmission. The tangent-plane (tan θx–tan θy) transmission map shows
the elliptical beam footprint projected through the detector.

![Transmission map](figures/fig_results_transmission.png)

*Figure 6.2 — Transmission per (θ, φ) bin, in the tangent plane (tan θx–tan θy)
and the per-bin relative Poisson error (R3/R4, signal). BIASED — the
defocusing correction is not applied.*

### 6.3 Acceptance A(θ, φ)

A(bin) = N_reco(bin)·S_disk / N_gen(bin), N_gen(bin) = N_gen·P(bin) from the
re-implemented Guan flux. Integral **243 cm² sr** (signal, R4 sky).

| θ [deg] | 2.5 | 7.5 | 12.5 | 17.5 | 22.5 | 27.5 | 32.5 | 37.5 | 42.5 | 47.5 | 52.5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| A [cm²] | 319 | 271 | 227 | 215 | 178 | 140 | 109 | 82 | 45 | 12 | 0.9 |

All values ⚠️ BIASED low (the straight-line geometric acceptance, which is
valid, is 1437 → 32 cm² over θ = 2.5° → 47.5°, §4.3). The all-sample acceptance
integral is 1006 cm² sr (noise-inflated).

![Acceptance](figures/fig_results_acceptance.png)

*Figure 6.3 — Acceptance map and vs θ (sky run, signal). BIASED.*

### 6.4 Efficiency vs θ (R3)

Signal-track efficiency = signal tracks / true 4-layer primary crossings:

| θ [deg] | 2.5 | 12.5 | 22.5 | 32.5 | 42.5 | 47.5 | 52.5 |
|---|---|---|---|---|---|---|---|
| efficiency | 0.977 | 0.974 | 0.975 | 0.957 | 0.922 | 0.787 | 0.49 |

Integrated: **0.980** (`signal`), 0.964 (`mip`), 0.960 (clean). ✅ valid (the
efficiency is a ratio within the same run; ⚠️ note that the *number* of true
4-layer crossings is itself defocusing-suppressed).

![Efficiency and rate vs theta](figures/fig_results_efficiency.png)

*Figure 6.5 — Signal-track efficiency vs θ (left) and the rate vs θ for the
four samples (right), R3 `as_fitted`.*

### 6.5 Angular resolution vs θ

68/95 % containment of the reco−true space angle, signal sample, R3:

| branch mode | sample | n | 68 % | 95 % | θ bias |
|---|---|---|---|---|---|
| `as_fitted` (baseline) | signal | 22 093 | **3.05°** | **4.22°** | −0.05° |
| `as_fitted` | clean | 9 747 | 3.03° | 4.16° | +0.04° |
| `continuous` | signal | 22 093 | **0.73°** | **2.14°** | −0.06° |
| `continuous` | clean | 9 747 | 0.58° | 1.09° | −0.02° |

⚠️ The `all` sample (every 4-of-4 track, noise-promoted layers included) shows
53.7° — that is the noise model, not the detector; it is quoted only as the
background-inclusive bound.

![Resolution vs θ for both branch modes](figures/fig_results_resolution_modes.png)

*Figure 6.4 — 68 % (left) and 95 % (right) containment vs true θ for signal
(solid) and clean (dashed), `as_fitted` (red) and `continuous` (blue). R3.*

The resolution is flat at 3.0–3.2° up to θ ≈ 30° and improves slightly at large
θ in `as_fitted`; in `continuous` it degrades from 0.5° to 1.5° with θ. The
physics conclusion is the bracket **0.6–3.1° (68 %) / 1.1–4.3° (95 %)**, with
`as_fitted` as the number a real-data analysis would obtain with the measured
formula.

### 6.6 Reconstruction quality

| observable | value | run | label |
|---|---|---|---|
| 4-of-4 tracks with a fitted track | 0.9996 | `E01_R3_digi_as_fitted` | ✅ valid |
| 3-of-4 events not fittable (geometry) | 31 | `E01_R3_digi_as_fitted` | ✅ valid |
| position bias / rms per layer | −0.04…+0.06 cm / 0.95–1.10 cm | `E01_R3_digi_as_fitted` | ✅ valid |
| θ bias (signal) | −0.05° | `E01_R3_digi_as_fitted` | ✅ valid |

### 6.7 Tunnel effect (R3 vs R2)

Headline: common-bin, rate-weighted integral ratio over the 366 bins with
counts on both sides, compared with the same-weighted straight-line prediction
(official definition in `runs/E01_analysis/maps_as_fitted/e01_maps.json` meta):

| quantity | value | label |
|---|---|---|
| R3/R2 integrated rate ratio (common bins) | **1.0296 ± 0.0099** | ✅ valid |
| straight-line prediction, same bins | 1.0737 | ✅ (model) |
| simulation / prediction | **0.959** | ✅ valid |
| vertical-bin ratio | 1.085 vs 1.078 predicted | ✅ valid |
| mean rock / tunnel path | 47.6 m / 1.57 m | ✅ valid |

The tunnel raises the rate by 3.0 ± 1.0 %, i.e. H1 (tunnel raises the rate by
roughly the removed opacity) is confirmed in sign but the straight-line
prediction over-predicts by ~4 % (4σ). Candidate causes: the CSDA range and
homogeneous-limestone assumption in the prediction, the tunnel length
distribution, and the fact that the tunnel removes rock at the *end* of the
path where the muon already has low energy. The per-bin map and the θ profile
agree within statistics for θ < 45°.

![Tunnel effect](figures/fig_results_tunnel.png)

![Tunnel ratio vs θ](figures/fig_results_tunnel_ratio.png)

*Figures 6.6–6.7 — Per-bin R3/R2 ratio and straight-line expectation, and the
θ profile. The ratio is valid because both runs share the same generator and
E_cut.*

### 6.8 Legacy vs full model

| quantity | value | label |
|---|---|---|
| legacy E00 rate (2 ideal planes, no tunnel) | 0.4563 Hz (3158 hits / 6920.88 s) | ⚠️ BIASED |
| full R3 signal rate | 0.3192 Hz | ⚠️ BIASED |
| full / legacy | **0.700** | ratio valid |
| full / legacy at θ = 2.5° / 12.5° / 22.5° / 37.5° / 47.5° | 1.33 / 0.89 / 0.76 / 0.56 / 0.14 | ratio valid |

**Definition (important):** the numerator is the full analysis chain rate with
the signal selection; the denominator is every 2-plane crossing of the legacy
ideal cavity+planes model. This is *not* a same-selection detector efficiency
and must not be quoted as one (review r2 #4). It says the full chain is ~30 %
lower overall. It is ~33 % *higher* in the first 5° bin — consistent with bin
migration: the full chain's ~3° resolution moves events from the falling
spectrum into the lowest bin, while the ideal legacy planes have essentially
perfect resolution — and much less efficient at large θ, where the real bar
detector's 40 cm length and 37.7 cm lever arm limit the acceptance. The
per-bin ratio therefore mixes a selection difference with resolution-driven
migration; only the integrated ratio is a clean chain-vs-chain comparison.

![Legacy vs full](figures/fig_results_legacy.png)

*Figure 6.8 — Full R3 / legacy E00 rate ratio map and θ profiles.*

### 6.9 E_min truncation (R5)

| quantity | value | label |
|---|---|---|
| R5 exposure / flux integral | 3098.34 s / 0.0134146 cm⁻²s⁻¹ (3.35× R3) | ⚠️ BIASED |
| R5/R3 integrated signal rate | **1.024 ± 0.033** | ⚠️ BIASED (confounded) |
| R5 signal tracks | 1013 | ⚠️ BIASED |

The R3 generation floor of 7.45 GeV costs at most ~5 % of the reachable rate
(1.024 ± 0.033), consistent with zero at 0.7σ, because the rock's
E_cut (12–27 GeV in the populated bins; 9–93 GeV over all rays) already
excludes lower energies. The
check is confounded by the defocusing: sub-7.45 GeV muons would barely reach
the detector even if generated. The defocusing makes any *absolute* statement
about the E_min bias weak, but the conclusion "negligible at the few-% level"
is robust because both runs are affected the same way.

---

## 7. Limitations & open questions

1. **Generator defocusing (blocker).** Absolute rate, acceptance and
   transmission are biased by 3.4× (sky) / 1.5× (rock). Quantified in §4.3 and
   `runs/E01_analysis/e01_defocus.json`. Ratios and resolutions are valid.
2. **Noise model / trigger.** Random-in-time spurious flags predict that 69.7 %
   of 4-of-4 tracks have a noise-only layer; the measured multiplicity is from
   an already-triggered sample. Physics maps therefore use the truth-level
   signal selection; the `all` rate is an upper bound on the background.
3. **One-pitch readout phase.** Resolution bracket 0.6–3.1° (68 %); needs a
   3-point or rotated reference measurement.
4. **Light-sharing model.** The geometric path partition gives r mean 0.254 vs
   measured 0.365 and Q_tot 7 % low; the measured low-r truncation cannot be
   reproduced without changing the sharing model (not allowed by the spec).
5. **3-of-4 tracks impossible** in the X,Y,X,Y layout; only a rate variant.
6. **Homogeneous limestone at 2.3 g/cm³, sea-level flux, E_min rule** — all
   kept from the legacy model and documented; no density or material scan.
7. **Void/anomaly phase deferred** by the user; the simulation is not yet a
   sensitivity study.

### 7.1 What this means for the legacy question

The legacy ideal 2-plane, tunnel-less model is **not adequate** for absolute
rate/acceptance predictions: the full chain gives 0.70 of the legacy rate
overall and drops to 0.14 at 47.5°; the tunnel adds only 3 %. The tunnel-aware,
92-bar model is therefore the baseline for the void phase. The legacy model
remains useful as a fast cross-check of the zenith dependence below ~40°
(full/legacy 0.89–0.66 over 12.5–32.5°) and for reproducing the historical
baseline.

### 7.2 Reproducibility statement

Every number above is produced by the commands in §2.4 from
`runs/E01_R{2,3,4,5}/digi_{as_fitted,continuous}`,
`runs/E01_analysis/{e01_defocus.json,maps_*/e01_maps.json}` and the measured
files. Run records are in `experiments/results.jsonl` (single-line JSON).
`sim/` and `build/` were not modified in this task.

### 7.3 Next steps (generator fix options)

1. **Generate at the hill surface (recommended).** Launch muons a few metres
   above the terrain along the sampled direction, keep the analytic flux ×
   disk normalisation. Removes 1.21 X0 of air and the lateral walk; requires
   re-running R2–R5 (~3 h wall at 32 threads × 2 lanes) and re-digitising
   (~5 min).
2. **Vacuum beam path.** Keep the 368 m stand-off but make the world outside
   the terrain vacuum. Cheap in code, but unphysical if the beam is thought of
   as passing through air; removes the artefact cleanly for a controlled
   comparison.
3. **Small `gen_radius`.** Same effect as (2) but keeps air; the disk still
   subtends the detector, and the flux normalisation is unchanged (exposure per
   event is independent of the stand-off).
4. **Efficiency correction vs (E, θ).** Only if a re-run is impossible: use the
   measured loss maps, but this is model-dependent and not recommended for
   absolute claims.

After the fix: re-run R2–R5, re-digitise, re-run `e01_maps.py` and
`e01_defocus.py`, and update §6.1–6.3 and §6.9. The tunnel ratio, resolution
and legacy comparison should not move (they are already valid).

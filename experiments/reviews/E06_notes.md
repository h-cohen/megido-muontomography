# E06 — tunnel station survey: implementation notes and results

Spec: `experiments/specs/E06_station_survey.md` (Part 2 of
`PROGRAM_void_capability.md` §2/§4). Status: **done**, 2026-12-06.
Everything below traces to `runs/E06_survey/` (log `run.log`,
`candidates.json`, `opacity/`, `coverage/`, `validation.json`,
`survey_summary.json`), the figures in `reports/figures/E06_*.png`, and one
record in `experiments/results.jsonl` (`E06_survey`).

No particle transport. Nothing in `sim/`, `scripts/run_e02.sh`,
`tools/viewer/`, the specs or the state files was touched. The E02 reference
ntuples were opened read-only; the E02 Geant4 scan was still running during
this work and was not disturbed (the survey is single-core, 1.2 GB peak
RSS, 74–85 s wall).

**Validity badges.** `✅` exact/validated · `⚠️` uncalibrated or approximate,
reason stated.

---

## 1. Implementation (`tools/survey/`, tests `tests/test_survey*.py`)

| file | content |
|---|---|
| `mesh.py` | TMESH reader + exact triangle ray tracer: median-split BVH, Möller–Trumbore, vectorised over rays; parity-based inside-length, degenerate edge hits merged; `surface_z`, `vertical_intervals`. |
| `candidates.py` | tunnel floor raster from the tunnel mesh (vertical traces), wall-distance EDT, tilted-envelope clearance, geodesic centreline (weighted double Dijkstra, 5 m resampling), candidate JSON writer. |
| `flux.py` | Guan flux (reused from `tools/analysis/e01_maps.py`, one source of truth), solid angles, straight-line 4-of-4 acceptance, exact union of the four layer footprints ("any bar" acceptance), CSDA survival, **measured** survival from an E02 null. |
| `opacity.py` | 3°×3° sky grid (θ ≤ 81°), per-position opacity maps, world→detector rotation (azimuth + tilt), per-bin expected rates. |
| `coverage.py` | ROI voxels, station view lookup, `evaluate_layout` (the function E09 reuses): stations-seeing, max stereo angle, detectability proxy, threshold sweep. `load_stations(out_dir, ids)` rebuilds `Station` objects straight from `runs/E06_survey/` (candidates + sky maps + survival), so E09 need not re-derive anything. |
| `validation.py` | the two spec validations. |
| `run_survey.py`, `figures.py` | driver and the three figures. |

Tests: 23 (`uv run pytest tests/test_survey.py tests/test_survey_coverage.py`,
34 s). They cover exact box-geometry ray tracing (including a ray through a
shared mesh edge, which naive tracing double-counts), the flux quadrature
against the generator's own numbers, the acceptance formulas, the
azimuth/tilt rotation, the coverage/stereo/proxy definitions on a toy sky,
the stored-position reproduction, the `load_stations` round trip, and both
validations.

**Orientation convention** (matches the existing configs): `azimuth_y_deg` =
bearing of the detector +Y axis, as before. `tilt_deg` rotates the envelope
about its local X axis so the normal (+Z) leans towards +Y (`tilt_dir=+1`) or
−Y (`tilt_dir=−1`). At zero tilt the frame is bit-identical to
`build_geometry.det_rotation`. The tilted envelope centre is raised to
`floor + 0.05 m + z_half(tilt)` (z_half 0.217 → 0.309 m at 45°), so the
rotated box clears the floor.

---

## 2. Candidates

142 entries = **2 stored positions + 140 centreline orientations**
(14 positions × 10: two azimuths {along, across the local axis} ×
{0°, ±30°, ±45°}).

* Centreline: the tunnel mesh gives a walkable floor corridor of 64.5 m
  (footprint 237 m², 604 m³ cavity); the centreline is its weighted geodesic
  diameter, resampled every 5 m. The local tangent is the "along the axis"
  azimuth (≈ 241° ± 5° along the main leg — consistent with the 61°/241° axis
  of the stored configs; it swings to 186°/135° only at the SW stair foot).
* Clearance: the 40 × 40 × 38 cm envelope plus a 5 cm margin fits on
  **53 %** of the tunnel floor footprint (0.25 m raster). The rest of the
  tunnel is too narrow or too low, so the candidate set is the *accessible*
  half of the tunnel, not all of it.
* `candidates.json` entries use the `configs/positions/*.json` schema
  (`detector.position` = the ITM floor point, `azimuth_y_deg`) plus
  `tilt_deg`, `tilt_dir`, `floor_local_m`, `centre_local_m`,
  `sky_origin_local_m` and, for centreline stations, `arc_m`,
  `axis_bearing_deg`, `orient`. A `build_geometry.py` re-run reproduces each
  position to its own 0.2 m voxel grid.

Stored positions (`✅`):

| station | stored | reproduced |
|---|---|---|
| `sw_stairs_15m_az61` | ITM 217397.3, 721133.0; az 61° | local (0.30, 0.00), floor −0.267 m, centre 0.000 m (the config origin) |
| `deepest_floor_az281` | position null → auto; centre 217420.19, 721146.66, 128.12; az 281° | local (23.19, 13.66), floor −1.270 m, terrain 37.34 m, vertical overburden 38.61 m (reference `report.txt`: floor 127.85, ground 166.46, 38.6 m rock) |

Our independent auto rule (most rock above a floor point where the envelope
fits, 0.25 m raster) picks (22.38, 13.13) with 38.83 m overburden: 1.0 m
from the stored point in plan and +0.22 m in overburden — the maximum is
flat and the legacy search ran on a 0.2 m voxel grid, so this is a
consistency check, not a discrepancy.

---

## 3. Opacity maps, survival and rates

16 station positions × 3240 rays (3° θ ≤ 81° × 3° φ), exact triangles.
Opacity range over the accepted sky: **51.7–141.2 m.w.e.** at sw_stairs
(median 69.9) and 66.5–142.6 (median 87.4) at the deepest station; over the
full 81° cap 42–483 m.w.e., median 84 m.w.e. ⇒ the detector always sits under
a genuinely thick overburden. No bin has a clear line of sight: the
tunnel is fully buried, so coverage cannot be faked by looking along the
passage.

Survival `S(X, cosθ)`: CSDA shape × a Geant4 correction `k(X)` measured from
`runs/E02_fullacc_ext` (1.8e6, θ ≤ 40°, 192 usable 3°×10° bins):
k = 0.98–1.06 (median 1.00) over X = 59–105 m.w.e. Beyond 105 m.w.e. the
CSDA shape continues with the measured normalisation (`⚠️` extrapolation,
**4.7 %** of accepted bins). Cross-check with `runs/E02_full_ref` (θ ≤ 17°)
gives k ≈ 0.91 — a ~9 % normalisation spread between the two references,
inside the ±5 % generator normalisation plus statistics.

Expected 4-of-4 rates `⚠️` (Guan-flux truth level, uncalibrated until C01):

| station | rate [Hz] | median X [m.w.e.] |
|---|---|---|
| `sw_stairs_15m_az61` | 0.480 | 69.9 |
| `deepest_floor_az281` | 0.358 | 87.4 |
| T12 (SW end, thinnest cover) | 0.821 | 49.0 |
| T04/T05 (mid-tunnel) | 0.360 | 86 |
| T00 (NE end) | 0.479 | 79.9 |

Independent cross-check: E01's truth-level 4-of-4 prediction at sw_stairs was
**0.4837 Hz** (`experiments/reviews/E01_results.md:101`); this survey gives
0.480 Hz (0.7 %). The whole chain (Guan flux → solid angle → 4-of-4
geometric acceptance → measured survival → rock opacity) therefore
reproduces the Geant4 normalisation it was not fitted to.

---

## 4. Validation (`runs/E06_survey/validation.json`) — both PASS

**(1) Vertical rock path at sw_stairs.** 28.76784 m against the E02 value
28.7678 m: **Δ = 3.9e-5 m** (tolerance 1 cm). Opacity 66.166 m.w.e.
Also asserted in `tests/test_survey.py::test_real_mesh_vertical_rock_path`.

**(2) Opacity map vs Geant4 `opacity before entry`** (`runs/E02_full_ref`,
θ ≤ 17°, 19 647 tracks; the map is traced from the exact E02 origin):

| metric | value |
|---|---|
| bins with ≥ 20 tracks | 459 (of 720) |
| median signed rel. difference | **−0.05 %** |
| median \|rel.\| | **0.34 %** |
| bins within 1 % | **93 %** (427/459) |
| worst bin | 2.0 %, at θ = 16.5° (acceptance edge) |
| per-θ median \|rel.\| | 0.27 % (7.5°) → 0.54 % (16.5°) |

Per-track check (ray trace from each recorded envelope entry point along the
recorded arrival direction): median signed Δrock **+0.0022 m**, median
|Δrock| 0.12 m (0.4 %), p90 0.76 m — the spread is multiple scattering
(the accumulated path is not a straight chord), not a tracing error.

Wider-angle cross-check on `runs/E02_fullacc_ext` (θ ≤ 40°): 35 bins,
**100 % within 1 %**, median |rel| 0.25 %, max 0.97 %. The 1 % agreement
therefore holds over the whole range where the null has usable occupancy;
the residual grows towards the acceptance edge, where a 3° bin averages a
steeply varying chord.

---

## 5. Coverage

ROI: 1 m voxels within 40 m of the tunnel and below the terrain surface —
**176 761 voxels**, of which **94 125 lie above the tunnel roof** (the
meaningful denominator; nothing below the tunnel can be seen from inside it).
Visibility = expected 4-of-4 rate > **1e-5 Hz** per 3°×3° bin = 26 truth
tracks in 30 d (≈17 after the E01 digitisation factor of 0.66 `⚠️`).

**Example layouts** (fractions of the 94 125 above-roof voxels):

| layout | stations | seen ≥1 | seen ≥2 | seen ≥3 | median max stereo |
|---|---|---|---|---|---|
| 2 stations | deepest-floor + T07 untilted | **57.5 %** | **31.2 %** | – | 28.6° |
| 4 stations incl. tilt | sw_stairs + deepest-floor + T02 tilt45 + T07 tilt30 | **85.7 %** | **61.6 %** | 32.6 % | 48.1° |
| (14 untilted, one per position) | – | 68.4 % | 66.3 % | – | – |
| (13 stations, best tilt per position) | – | **100 %** | 95.7 % | – | – |

Threshold sensitivity (4-station layout, above-roof voxels, seen ≥1 / ≥2):
1e-6 Hz → 83 704 / 60 034; 1e-5 → 80 628 / 58 020; 1e-4 Hz
(260 counts/30 d) → 60 916 / 45 637. Coverage is therefore robust to a 10×
increase of the rate cut, and only then starts to fall.

**Where coverage is good** (`by_height_above_roof`, 4-station layout):

| height above roof | 0–5 m | 5–10 m | 10–20 m | 20–30 m | 30–40 m |
|---|---|---|---|---|---|
| seen ≥1 | 59 % | 74 % | 90 % | 98 % | 100 % |
| seen ≥2 | 8 % | 29 % | 67 % | 95 % | 100 % |
| median stereo | 94° | 73° | 51° | 48° | 46° |

* **Stereo is good high up**: above 20 m over the roof, ≥2 stations see
  66 % (20–30 m) and 100 % (30–40 m) of the voxels with the 2-station layout
  (median stereo 30°/25°), and 95 %/100 % with the four-station layout
  (median stereo 48°/46°). The two-station layout is already usable there.
* **Single coverage is good high up, poor low down**: a pair of untilted
  stations sees only 4 % of the first 5 m above the roof (their ±47° cone
  cannot reach laterally at short height); adding the two tilted stations
  lifts that to 59 %.
  Tilted stations are essential for the shallow rock away from the tunnel —
  which is exactly where a hidden chamber would sit closest to the surface
  and be most visible.
* **Across the tunnel**: coverage is a lens around each station, ~±25 m
  laterally at 20–30 m height (figure, plan at z = +15 m). The far ends of
  the ROI stay single-covered by the four-station layout.
* **Tilt evidence, cleanest form**: at the *same* 13–14 positions, untilted
  stations reach 68 % of the above-roof voxels, tilted ones 100 %. Per
  station, the best single untilted candidate covers 46 % (T04); the best
  tilted one covers 78 % (T11, 45° towards the tunnel centre). Tilting is
  worth roughly a factor 1.5–2 in coverage per station, and it is the only
  way to see the 0–10 m layer.

`⚠️` These are *geometric/rate* coverages, not detectability. E07/E09 must
replace the rate cut with the void template (`ΔlnS·ΔX·√(rT)`); the
`proxy` grid (`ΔX·rate`, m.w.e.·Hz, per voxel) is stored for that.

---

## 6. What the simulation needs for tilt (not implemented here)

Tilt is a pure geometry transform; no physics changes.

1. **cfg keys** `det_tilt_deg` (0/30/45) and `det_tilt_dir` (±1), defaulting
   to 0/+1 so every existing run is unchanged.
2. **`tools/geometry/build_geometry.py`**: build the envelope and all 92 bars
   with `R = Rz(det_azimuth_y_deg) · Rx(−tilt_dir · tilt_deg)`. Today the
   bars are written to `detector_bars.csv` in the untilted detector frame and
   validated against the CSV to < 0.1 mm; the CSV must then hold the tilted
   corners. Envelope height: centre = floor + clearance + z_half(tilt)
   (0.267 m → 0.359 m at 45°); today it is fixed at `floor_clearance +
   half[2]`.
3. **`sim/src/DetectorConstruction.cc:345-355,406-443`**: replace the
   azimuth-only placement with that general rotation for the envelope and the
   bars.
4. **`sim/src/Actions.cc:118-120`**: `fDetInv` must be the inverse of the
   full rotation, otherwise the `(tx, ty)` observables and the `bars` ntuple
   local positions are wrong for tilted runs. The E02 void cube rotation can
   stay azimuth-only.
5. **`tools/analysis/void_detection.py:123-129`** (and any other world→
   detector map): apply the same rotation instead of the azimuth-only one.
6. **Acceptance**: the E01-validated placement must be bit-identical at
   tilt 0; a `g4check` ray set should confirm the tilted bar corners
   (`detector_bars.csv` vs navigator) to 0.1 mm before any tilted run.

The survey side already uses this convention (`opacity.rotation`,
`tilt_deg`/`tilt_dir` in `candidates.json`), so E07 can consume the
candidates unchanged.

---

## 7. Figures (`reports/figures/`)

| file | content |
|---|---|
| `E06_plan.png` | plan view of the tunnel floor (colour = floor height) with all 14 untilted centreline candidates and the 2 stored positions (stars); right: floor (min over y) and ceiling (max over y) versus x with the station heights — the tall blocks at both ends are the two stair shafts. |
| `E06_opacity.png` | θ–φ opacity maps of three representative candidates (sw_stairs, deepest-floor, a 45° tilted station), masked outside the 4-of-4 acceptance or with a vanishing rate. The thin window at φ ≈ 60–90° in the deepest map is the direction along the tunnel; the darkest band in the tilted map is the horizontal rock path (≈ 500 m.w.e., rate ≈ 0). |
| `E06_coverage.png` | coverage slices for the two layouts: stations-seeing at z = +15 m, max stereo angle where ≥2 stations see, and a vertical section at y = +10 m, with the stations marked. |

---

## 8. Issues and next actions

1. `⚠️` **Absolute scale uncalibrated** (C01): all rates are Guan-flux truth
   units. The coverage *threshold* is therefore in truth tracks; the
   digitised usable rate is ≈ 0.66 × that (E01 R4, itself biased low).
2. `⚠️` **Acceptance is geometric only** (straight-line 4-of-4, no
   digitisation, no per-layer efficiency, no noise). E01 measured the
   digitised 4-of-4 rate at 0.673 × the truth prediction.
3. `⚠️` **Survival anchored only to 105 m.w.e.**; 4.7 % of the accepted sky
   (the outer acceptance edge) uses the CSDA shape with the measured
   normalisation. Extending the anchor needs an E02-type null at larger θ.
4. `⚠️` The two E02 references differ by ≈ 9 % in the survival
   normalisation. We use `E02_fullacc_ext` (wider θ). If S01 later fits a
   survival curve from the blind null, E06 should be re-run with it — the
   driver takes `--g4-run`.
5. `⚠️` Visibility is a **rate cut**, not detectability. The stored `proxy`
   grid is the input for the real statistic (E07/E09).
6. The ROI includes the rock *below* the tunnel (unviewable); every quoted
   coverage fraction uses the above-roof denominator, and both are stored.
7. Tilted stations' sky maps are traced at the untilted centre (≤ 9 cm
   lower): the opacity change is < 0.3 %, and the rate error is far below
   the flux uncertainty.
8. The "best tilt" layout selection is greedy per position, not a joint
   optimum — E09 owns that optimisation. The 2- and 4-station layouts in
   `survey_summary.json` exist to show the coverage *pattern* and to exercise
   the E09 API.
9. The floor model takes the lowest air interval at each plan cell. In the
   SW stairwell there are up to 15 stacked intervals; the candidates there
   sit on the lowest one (T13 at x = −11.9, y = −10.6), which is a legitimate
   floor but is at the very foot of the stairs.
10. `candidates.json` is config-compatible but **not yet runnable** for
    tilted entries — see §6. Position/azimuth-only entries run today.

## 9. Reproduction

```bash
export OMP_NUM_THREADS=8
uv run python tools/survey/run_survey.py            # 76-85 s, 1.2 GB
uv run pytest tests/test_survey.py tests/test_survey_coverage.py -q
```

Options: `--spacing 5 --radius 40 --voxel 1.0 --threshold-hz 1e-5
--g4-run runs/E02_fullacc_ext --g4-check runs/E02_full_ref --no-g4`
(analytic survival only).

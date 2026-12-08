# E07 Phase A — tilted-detector support: implementation notes

Task 37. Spec: `experiments/specs/E07_multistation.md` (Phase A). Tilt
requirements: `experiments/reviews/E06_notes.md` §6. Build/bit-identity method:
`experiments/reviews/E03_implementation_notes.md` (§1.3 g4check, §2 bit
identity).

**Nothing was launched beyond the open-sky pilot.** The S01 anchor run
(`build/sim/megiddo_sim`, 16 threads) and the E03 driver (`sim/build_e03/`,
16 threads) were live throughout: every E07 build is in a *separate*
directory (`sim/build_e07/`, `tools/geometry/g4check/build_e07/`) and no E07
run used more than 8 threads. `tools/viewer/`, the specs, the state files and
`scripts/run_e02.sh` were not touched; the `sim/` edits are exactly the tilt
support in §2.1.

**Validity badges.** `✅` validated · `⚠️` approximation/limitation, stated.

---

## 1. Convention (one matrix, one Python implementation)

The tilt is a pure rigid transform — no physics changes. One matrix, used
everywhere: implemented once in Python
(`void_detection.detector_rotation`, imported by `build_geometry`,
`survey.opacity` and `surrogate.geometry.Station`) and once in C++
(`sim/include/DetectorFrame.hh`, shared by the simulation and g4check):

```
R = Rz(az) . Rx(-t),   t = det_tilt_dir * det_tilt_deg
  columns = detector X, Y, Z axes in the frame (X east, Y north, Z up)
  X = ( cos a, -sin a, 0)
  Y = ( sin a cos t,  cos a cos t, -sin t)
  Z = ( sin a sin t,  cos a sin t,  cos t)
```

`az = det_azimuth_y_deg` is the bearing of the detector +Y axis (clockwise
from north); the tilt leans the normal (+Z) towards the detector +Y axis
(`det_tilt_dir = +1`) or -Y (-1). At zero tilt this is exactly `Rz(-az)`, the
pre-E07 rotation, and the analysis keeps the historical arithmetic bit for
bit (`tan_coords`, `Station.theta_phi`, `digitisation.site_angles` all branch
on `tilt == 0`).

Consequences worth stating, because they are *not* obvious and they are what
the pilot measures:

* the world zenith is at detector-frame slopes `(0, -tan(tilt))` — the
  azimuth drops out;
* the Guan intensity and the survival curve depend on the **world** zenith,
  the four-layer acceptance and the tan-bin solid angle on the **detector**
  frame. `Station.theta_phi` (world) and the new `Station.theta_det`
  (detector) make that split explicit; before E07 one angle served both,
  which is exact only at zero tilt;
* the generator's `theta_max` window is a world-frame cut, so it too is
  applied to the world zenith.

Geant4 details: the envelope and the bars are placed with `G4Transform3D`,
which applies the matrix to the object's local coordinates
(`x_mother = R x_local`, verified: at zero tilt g4check recovers the committed
`detector_bars.csv` corners to 0.6 µm); `actions`' `fDetInv` and the CSV
comparison in `ReadBarCsv` use `R.inverse()`. The E02/E03 void cube keeps its
`G4RotationMatrix*` placement (frame rotation) unchanged.

---

## 2. Changes

### 2.1 Simulation (C++)

| change | where |
|---|---|
| `DetectorRotation(cfg)` — the matrix above, `det_tilt_deg` (default 0, must be in [0,90)), `det_tilt_dir` (default +1; sign only). Zero tilt returns the historical `rotateZ(-az)` matrix and skips the tilt branch. | `sim/include/DetectorFrame.hh:1-58` (new) |
| envelope placement uses it; prints `Detector tilt: ... deg towards ±Y` | `sim/src/DetectorConstruction.cc:402-410` |
| `ReadBarCsv` takes the world -> detector matrix (`rdet.inverse()`) instead of the azimuth; the CSV now carries the tilted corners | `sim/src/DetectorConstruction.cc:90-95,416` |
| `fDetInv` = inverse of the *full* rotation (was azimuth only) | `sim/src/Actions.cc:143-147` |
| CLI `--det-tilt X`, `--det-tilt-dir ±1` | `sim/megiddo_sim.cc:28-31,56,102-105` |
| g4check: same rotation for the envelope and the bars; new bar-corner fan (below) | `tools/geometry/g4check/g4check.cc:18,95-106,212-263,485-560` |

Nothing else in the transport chain changed: the voxelisation, cuts,
stepping and ntuple schema are untouched, which is what makes the bit
identity claim possible.

### 2.2 Geometry

| change | where |
|---|---|
| `detector.tilt_deg` / `tilt_dir` defaults (0/+1) | `tools/geometry/build_geometry.py:121-131` |
| `det_rotation(az, tilt, dir)` and `envelope_extent(half, tilt)` -> `(r_xy, z_half)`; `r_xy`/`z_half` drive the cavity fit | `:836-865` |
| envelope centre raised to `floor + clearance + z_half(tilt)` (`0.217 -> 0.309 m` at 45°); the bar table uses the tilted `Rdet` | `:866-905,1036-1041` |
| cfg keys `det_tilt_deg`, `det_tilt_dir` written (so a re-run of the LiDAR pipeline produces a runnable tilted station) | `:1160-1163,1186-1191` |
| **new** `build_tilt_station.py`: writes a tilted station (bars, meshes, cfg) from an existing station directory | `tools/geometry/build_tilt_station.py` (new) |

`build_tilt_station.py` exists because the raw LiDAR inputs are not in the
repository (`DATA.md`), so `build_geometry.py` cannot be re-run here. It
rebuilds the 92 bars from the cfg's own detector numbers, **refuses to write
anything unless they reproduce the station's `detector_bars.csv` to 2 µm**
(measured 0.5 µm), and then applies `R_det(tilt)` plus the `z_half` raise:
the frame origin moves up by `z_half(tilt) - z_half(0)` (0.081 m at 30°,
0.092 m at 45°) so the floor keeps its world height, which is implemented by
translating the terrain and tunnel vertices down by that amount. At tilt 0 it
reproduces the station's CSV **byte for byte** and the meshes bit for bit
(asserted in `tests/test_tilt.py`).

### 2.3 Analysis

| change | where |
|---|---|
| `detector_rotation`, `to_detector_frame`, `sky_directions`; `tan_coords(..., tilt_deg, tilt_dir)` (raw `u_det,x/u_det,z`; historical arithmetic at tilt 0) | `tools/analysis/void_detection.py:123-200` |
| `bin_map` / `rate_map` take the station orientation | `:218-231` |
| `crossing_fraction` (true line vs the E02 cube) takes the tilt | `:1186-1216` |
| `det_orientation(cfg)`, `site_angles(..., tilt_deg, tilt_dir)`; both call sites in the vectorised and the per-track reconstruction | `tools/analysis/digitisation.py:325-360,406,910` |
| `digitise_reco.py --det-tilt-deg/--det-tilt-dir` (+ recorded in `inputs`) | `tools/analysis/digitise_reco.py:133-138,159-162,184-185` |
| `Station.rotation` delegates to the one implementation; **new** `theta_det` (detector zenith) and `local_slopes` (world point -> detector slopes); `theta_phi` returns the *world* zenith (tilt-aware) | `tools/surrogate/geometry.py:86-142` |
| `acceptance_map` uses `theta_det`, `null_rate_map`/`flux_per_bin` keep the world zenith (flux, survival, generator window), `void_ratio_map` uses the world zenith for `S` | `tools/surrogate/model.py:66-95,201` |
| `void_template` direction fix (see §4) | `tools/surrogate/model.py:225-229` |
| `kernel.null_tracks` accepts the station orientation | `tools/surrogate/kernel.py:48-80` |
| `validate.measured_maps` maps truth/reco through the station frame | `tools/surrogate/validate.py:74-92` |
| `survey.opacity.rotation` delegates to `void_detection.detector_rotation` (one source of truth for E06/E09 too) | `tools/survey/opacity.py:81-99` |

The survey side was already tilt-aware (`opacity.rotation`, `bin_rates`,
`coverage.load_stations`); it now shares the implementation instead of
duplicating it. `tools/survey` rates use the detector-frame acceptance and the
world-frame flux, as before.

### 2.4 New tools and driver

* `tools/geometry/g4check/check_det_tilt.py` — runs g4check per tilted
  station, writes `runs/E07_g4check/det_tilt.json` (overlaps, corner fan,
  chord fan).
* `tools/analysis/e07_pilot_check.py` — the pilot closure (§3.3).
* `scripts/run_e07.sh` — stages `E07_BUILD`, `E07_BITTEST`, `E07_G4CHECK`,
  `E07_PILOT` (all opt-in; the default is a dry run; there is no full-run
  stage).
* `tests/test_tilt.py` — 39 tests (§5), 2 of which read the pilot/g4check
  artifacts and pass on them.

---

## 3. Evidence

### 3.1 Bit identity at tilt 0 (`runs/E07_bittest/`) ✅

Same seeds (12345/67890), 8 threads, 2000 events, reference binary
`sim/build_e07/megiddo_sim_pre_e07` (the tree before the E07 edits, saved
first):

| config | events rows/cols | bars rows/cols | summary | verdict |
|---|---|---|---|---|
| default (`sw_stairs_15m_az61_full.cfg`) | 130 / 130, 15/15 | 568 / 568, 9/9 | byte-identical | **bit-identical** |
| E02 void (`E02_geom_void.cfg`, theta<=17, r=2 m, vacuum) | 11 / 11, 15/15 | 57 / 57, 9/9 | byte-identical | **bit-identical** |

`tools/analysis/ntuple_bitcompare.py`, output in
`runs/E07_bittest/bitcompare_{default,void}.txt`.

### 3.2 g4check at 30° and 45° (`runs/E07_g4check/det_tilt.json`) ✅

The stations are `runs/E07_stations/sw_stairs_t{30,45}/` (built by
`build_tilt_station.py`; the same ones the pilot uses). Three checks per
station:

| check | 30° | 45° |
|---|---|---|
| overlap checks, all `OK!` | 95 / 95 (Terrain, Tunnel, Detector, 92 bars) | 95 / 95 |
| parametric bar corners (world frame) vs `detector_bars.csv` | **0.80 µm** | **0.77 µm** |
| corner fan: 552 probes (92 bars x 6 corners), 1 mm inside -> its own bar | 552/552 | 552/552 |
| corner fan: 1 mm outside -> the same bar | 0 | 0 |
| void chord fan (E03 tool, 2 m cube on the vertical, 25 rays) | pass, max \|Δ − analytic\| 1.0e-4 m, vertical chord 2.0000 m | pass, same |

The 45°/`tilt_dir = -1` station was checked the same way (0.77 µm,
552/552, 0 outside) and is kept in `runs/E07_g4check/t45m/`. The corner
deviation is the 1 µm rounding of `detector_bars.csv` (written with `%.6f`)
plus the 0.5 µm rebuild residual — *not* a geometry error. This is the check
E06 §6.6 asked for ("`detector_bars.csv` vs navigator to 0.1 mm"): it also
pins the rotation *sign and composition*: a transposed or order-swapped
tilt moves the outermost bar corners by up to ~0.5 m.

The corner fan is the detector analogue of the E03 void fan; the void chord
fan is run on the same tilted configs so "the tilted station did not break
the rock/tunnel geometry" is tested too.

### 3.3 Tilted open-sky pilot (`runs/E07_pilot_t45/`) ✅

`sw_stairs` tilted 45° towards +Y (`runs/E07_stations/sw_stairs_t45/`,
built by `build_tilt_station.py`), `--sky` (terrain = air), G4_Galactic
outside, `E_min = 0.2 GeV`, `theta <= 81°`, generation disk r = 0.479 m
(the C01 "tight disk"), seeds 20261206/1017, 8 threads, 150000 events.

| quantity | value |
|---|---|
| events generated | 150000 |
| simulated wall time | **232 s** at 8 threads (cap 900 s) |
| ntuple rows (any bar) | 37148 |
| geometrically 4-of-4 | 4483 (digitised 4476) |
| exposure | 1214.27 s (20.2 min of live time) |
| reconstructed 4-of-4 MIP tracks | **4263** |
| angular resolution (signal, 68 %) | **3.04°** (95 % 4.21°, n = 4316) |

Closure against `I(theta_world) x dOmega x A_4of4` in the tilted frame
(`runs/E07_pilot_t45/pilot_6deg.json`, `pilot_3deg.json`):

| bins | n bins | n tracks | ratio | chi2/dof | max\|pull\| | k_fit |
|---|---|---|---|---|---|---|
| 6° | 361 | 4263 | **0.917** | **1.12** (184.2/164) | 2.90 | 0.916 |
| 3° | 1369 | 4263 | **0.920** | **1.04** (329.7/318) | 3.33 | 0.913 |

Ratio in detector-zenith rings (6° bins, counts/model):

| theta_det | 0–10° | 10–20° | 20–30° | 30–40° | 40–50° |
|---|---|---|---|---|---|
| bins | 9 | 28 | 55 | 54 | 18 |
| counts | 552 | 1170 | 1424 | 740 | 134 |
| model | 636.2 | 1349.6 | 1466.7 | 799.5 | 137.3 |
| ratio | 0.868 | 0.867 | 0.971 | 0.926 | 0.976 |

(3° bins: 0.852 / 0.913 / 0.936 / 0.939 for 0–40°.) No trend with angle:
the remaining ~10 % spread is the digitisation efficiency's own angular
dependence plus the MIP selection, not a frame error.

The ratio is flat in detector-zenith rings, which is the statement the tilt
has to satisfy: at 45° the sky zenith sits 45° away from the detector normal,
so a wrong sign, a transposed rotation or an azimuth-only frame would show up
as a large ring-dependent factor and a huge chi2 (the unit test checks that a
wrong-sign model gives chi2/dof > 3 on the same data). The single scale
(`k_fit` ≈ 0.9) is the uncalibrated digitisation/selection efficiency
relative to the straight-line 4-of-4 acceptance — `⚠️` C01 owns the absolute
normalisation.

`⚠️` The generation disk (0.479 m) is the C01 "tight disk". The 4-of-4
nozzle (half-extents ≤ 0.28 m at the vertical, smaller at large slope) is
well inside it, so the *4-of-4* acceptance is not truncated by the finite
disk; the "any-bar" single-layer sample would be (that is why C01 used
r = 2 m for its map). The digitised 4-of-4 sample only needs the nozzle.

`⚠️` Resource note: the node's load average was ~160 (64 cores; S01 and E03
hold 32 threads, 11 users), so the wall time is contention-limited: the same
configuration measured 2.8 ms/event in a 20k-event probe and 1.5 ms/event in
the 150k run. The pilot was first launched with N = 200000 and stopped after
109 s when the projected time exceeded the 15 min cap (record
`E07_pilot_t45_attempt1`, status `aborted`, in
`experiments/results.jsonl`; both attempts are in
`experiments/logs/E07_pilot_t45.log`, the run directory holds only the
150k run). The completed run is record `E07_pilot_t45`.

---

## 4. Issues found and fixed

1. **`void_template` used the wrong rotation direction.** It computed the
   void's detector-frame direction as `R @ d` instead of `R^T @ d`
   (`tools/surrogate/model.py`, pre-E07). On-axis voids (all E02/E03
   templates so far, `x = y = 0`) are invisible to this, but an *off-axis*
   void — every E07 station view, and E03's `a30cross`/`a50cross` anchors,
   whose analysis is still pending — would have been placed in the wrong
   bin. Fixed via the new `Station.local_slopes`, regression-tested against
   the analytic azimuth/tilt mapping (`tests/test_tilt.py::
   test_local_slopes_is_the_inverse_mapping`). No template artifact with an
   off-axis void exists in `runs/` (E03's anchor analysis is still pending),
   so nothing produced so far is invalidated — but that analysis must run
   with this fix.
2. **Two angles served one purpose.** `Station.theta_phi` returned the
   detector-frame zenith and fed both the Guan intensity (world) and the
   acceptance (detector). Exact at zero tilt, wrong by up to 45° when
   tilted. Split into `theta_phi` (world: flux, survival, generator window)
   and `theta_det` (detector: acceptance, kernel groups).
3. **`digitisation.site_angles` was azimuth-only**, so the *reconstructed*
   world direction of a tilted station was rotated by the tilt; the
   analysis then could not recover the detector-frame slope. Fixed with the
   tilt (default 0 = unchanged).
4. The five world->detector maps are now one function
   (`detector_rotation` + `to_detector_frame`); `survey.opacity.rotation` and
   `Station.rotation` delegate to it. A test asserts the three are
   `array_equal` (bit-equal) for a grid of orientations.
5. `build_geometry.py` cannot be re-run in this checkout (no raw LiDAR
   inputs), so the tilted bars are produced by `build_tilt_station.py` from
   the committed station products, with the 2 µm rebuild guard above. If the
   raw inputs return, `build_geometry.py --config <position>.json` with
   `tilt_deg` set writes exactly the same station (same matrix, same
   arithmetic), and `tests/test_tilt.py` checks the two agree.

## 5. Tests

`uv run pytest -q tests/` — **198 passed** (two runs: 390 s on a loaded node,
214 s after the pilot finished; 2 pre-existing numpy warnings). The 39 tests
of `tests/test_tilt.py` are ~9 s of that.

`tests/test_tilt.py` (new): the rotation is identical in all four
implementations and orthonormal; zero tilt equals the historical matrix and
the historical `tan_coords`/`theta_phi`/`site_angles` bit for bit;
`tan_coords` inverts the detector frame for 7 orientations; `bin_map` puts the
world zenith at `(0, -tan tilt)`; `local_slopes` fixes issue 1;
`site_angles` -> `tan_coords` round trip; the digitisation cfg keys; the
tilted-station tool (bars vs CSV ≤ 2 µm, byte-identical CSV and meshes at
tilt 0, the mesh shift and the cfg keys at 45°); the pilot checker closes on
its own Poisson model (chi2/dof ~ 1, ratio ~ 1) and rejects a wrong-sign
tilt; and, when the artifacts exist, the pilot closure and the g4check JSON.

## 6. Reproduction

```bash
E07_BUILD=1 bash scripts/run_e07.sh        # ~1 min each, separate build dirs
E07_BITTEST=1 bash scripts/run_e07.sh      # 2 x 2000 events, 8 threads
E07_G4CHECK=1 bash scripts/run_e07.sh      # stations + 4 g4check runs (~4 min)
E07_PILOT=1 bash scripts/run_e07.sh        # tilted open-sky pilot
uv run pytest -q tests/
```

## 7. Not done here (Phase B)

* The E06 candidate stations (14 positions x orientations) are not built;
  `build_tilt_station.py` takes an untilted station directory and a tilt, so
  Phase B needs the per-position products first (`data/geometry/<pos>/`),
  which exist only for the two stored positions.
* No multi-station nulls, no joint likelihood, no layout optimisation.
* The tilted sky opacity maps still use the untilted centre (E06 issue 7,
  < 0.3 % in X); the pilot is open sky, so this does not enter it.
* `survey.flux.acceptance_area` is called with the detector zenith
  everywhere (E06 unchanged); for the tilted stations the *world* zenith is
  the physically correct projection factor for a horizontal nozzle, but the
  nozzle here is in the detector tan plane, so `cos(theta_det)` is right
  (checked: the pilot closure is flat in rings, §3.3).

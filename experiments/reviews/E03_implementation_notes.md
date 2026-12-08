# E03 — sim extensions and run plan: implementation notes

Task 29. Spec: `experiments/specs/E03_location_scan.md`. Inputs read:
`scripts/run_s01.sh` (which build/binary the S01 anchors use),
`experiments/reviews/S01_r1.md` (cut-edge mechanism, acceptance limit,
S(X) range), `docs/sim_chain_evidence.md` §1/§6.

**Nothing was launched beyond the pilot.** The full runs need
`E03_ALLOW_LAUNCH=1` and PI approval. The S01 anchor run in progress uses
`build/sim/megiddo_sim` (16 threads); every E03 build is in a *separate*
directory (`sim/build_e03/`, `tools/geometry/g4check/build_e03/`) and no E03
run used more than 8 threads.

---

## 1. What changed

### 1.1 Angular-window generator (chosen form: a (theta, phi) rectangle)

| change | where |
|---|---|
| `FluxWindow` (theta/phi rectangle, site frame), `WindowFromConfig` (cfg keys `gen_window_theta_min_deg`, `gen_window_theta_max_deg` (default `gen_theta_max_deg`), `gen_window_phi_min_deg`, `gen_window_phi_max_deg`; validated) | `sim/include/MuonFlux.hh:28-45`, `sim/src/MuonFlux.cc:21-42` |
| tabulated CDF restricted to the theta window; the exact window solid angle `dOmega = dPhi (cos t_i - cos t_{i+1})`, `Integral()` = `Phi_window` | `sim/src/MuonFlux.cc:50-90` |
| sampling: CDF cell → uniform in cos(theta) and log E → uniform phi inside the window (same number and order of random draws as before) | `sim/src/MuonFlux.cc:92-103` |
| generator uses the window; the ntuple's `phi0_deg` is the site-frame azimuth (from north towards east), i.e. the window's phi | `sim/src/PrimaryGeneratorAction.cc:14-24,35-42`, `sim/include/PrimaryGeneratorAction.hh:36-43` |
| exposure `T = N / (Phi_window A_disk)` with `Phi_window` integrated exactly (same quadrature, no accept/reject) | `sim/src/Actions.cc:73-92` |
| window + `Phi_window` in the summary and in the ntuple metadata sidecar `<out>.meta.json` | `sim/src/Actions.cc:91-116` |
| CLI `--window-theta "t1 t2"`, `--window-phi "p1 p2"` | `sim/megiddo_sim.cc:25-27,48-51,89-107` |

Why a rectangle and not a cone: the anchors need a window that can be
widened by a fixed angle for the nested-window check and whose analysed
region is a simple inset of the edges. A rectangle also keeps the
normalisation exact without a 2-D angular grid: the Guan intensity is
azimuth independent, so the window enters as the exact factor `dPhi`, while
the theta range restricts the existing tabulated CDF. A cone would require a
masked (theta, phi) CDF and would make "5 deg inside the edge" ambiguous.

**Metadata**: G4 11.4.3's analysis manager has no annotation API, so the
window, `Phi_window`, disk area, N and exposure are written to
`<out>.meta.json` next to the ntuple instead. The `.root` schema is
untouched, which is what allows the bit-identity claim below.

### 1.2 Non-cubic, rotated voids

| change | where |
|---|---|
| `void_size_xyz_m "sx sy sz"` (overrides `void_size_m`), validated positive; `G4Box(hx,hy,hz)` | `sim/src/DetectorConstruction.cc:275-295,380-381` |
| cover/overlap check over all 8 corners of the actual (non-cubic, rotated) box | `sim/src/DetectorConstruction.cc:340-371` |
| `void_rot_xyz_deg "rx ry rz"` Euler set (world axes: yaw `-rz` first so that `rz` is the bearing of the box's local +Y, then `ry`, then `rx`); `void_rot_deg` unchanged when the Euler key is absent | `sim/src/DetectorConstruction.cc:296-331` |
| CLI `--void-size-xyz`, `--void-rot-xyz` | `sim/megiddo_sim.cc:19-24,79-88` |

**Convention found and documented**: `G4PVPlacement`'s `G4RotationMatrix` is
the *frame* rotation (world → local), so the box's world axes are the
transpose of the matrix passed in. The E02 `void_rot_deg` path is left
exactly as it was (bit-identity; the E02/E03 anchors are cubes, where the
sign is invisible, and the surrogate `BoxVoid(yaw)` uses the same effective
orientation). The Euler form is built from the world rotation and is
verified against the navigator (§3). Non-cubic boxes should use
`void_rot_xyz_deg`.

### 1.3 g4check

| change | where |
|---|---|
| reads `void_size_xyz_m` and `void_rot_xyz_deg` (same two forms as the sim) | `tools/geometry/g4check/g4check.cc:86-135` |
| void solid with per-axis half sizes | `tools/geometry/g4check/g4check.cc:167-179` |
| chord fan extended to boxes: for each box axis a 3x3 grid in the perpendicular mid-plane plus the 8 interior corners (26–27 rays), analytic chord with per-axis half sizes; the analytic chord now uses the frame rotation (world → local) | `tools/geometry/g4check/g4check.cc:342-425` |
| `check_void_chord.py`: accepts `void_size_xyz_m`, reports `size_m`, and refuses to run a no-void copy whose relative mesh paths do not resolve (the no-void cfg must live at the same directory depth) | `tools/geometry/g4check/check_void_chord.py:70-100` |

### 1.4 Analysis-side machinery

| artefact | content |
|---|---|
| `tools/surrogate/window.py` | `Window` (validation, widening, analysed inset), `anchor_window`, `window_flux_integral` (same quadrature as the C++), `analyse_slice` (bins >= `MARGIN_DEG` inside every edge), `nested_window_check` (chi2/p/max\|z\| of two Δr maps in the analysed bins), `rate_and_variance` |
| `tools/analysis/e03_plan.py` | the dry run: void centres from the E06 ray tracer, cover checks, window flux, N sizing, budget, run list |
| `tools/analysis/e03_pilot_check.py` | the pilot: window normalisation and the four rate/nested comparisons |
| `tools/analysis/ntuple_bitcompare.py` | column-by-column bit comparison keyed by event (and event/layer/bar) |
| `scripts/run_e03.sh` | dry run / `E03_G4CHECK=1` / `E03_PILOT=1` / `E03_ALLOW_LAUNCH=1`; isolated run dirs, records with a schema check |

The spec's margin rules are implemented in one place: `MARGIN_DEG = 8 deg`
inset for the analysed region (the spec asks >= 5 deg inside the window edge
*and* >= 8 deg beyond the analysed region; 8 satisfies both) and
`INSET_DEG = 5 deg` kept as the S01-r1 number for reference.

---

## 2. Bit identity of the default path

The default (no window, `void_size_m` only) path must be unchanged. Two
independent comparisons of the *same seeds* (12345/67890 in the repo tests,
31415/27182 in the pilot), 8 threads, default full geometry:

| comparison | events rows | events columns | bars rows | bars columns | exposure | verdict |
|---|---|---|---|---|---|---|
| 4k: `build/sim` (pre-E03) vs `sim/build_e03` | 257 / 257 | 15/15 | 1164 / 1164 | 9/9 | 138.418 s both | **bit-identical** |
| pilot 2k inside `run_e03.sh` | 124 / 124 | 15/15 | 604 / 604 | 9/9 | 69.2088 s both | **bit-identical** |
| final binary 2k vs the pre-E03 binary (`runs/E03_bittest/final2.root`, built after the last source edit) | 124 / 124 | 15/15 | 604 / 604 | 9/9 | 69.2088 s both | **bit-identical** |
| E02 void cube L = 2 (`E02_geom_void.cfg`, theta<=17, r=2, vacuum), old vs new | 11 / 11 | 15/15 | 57 / 57 | 9/9 | equal | **bit-identical** |

The last row covers the non-cubic/rotation change: the E02 void path (cube
from `void_size_m`, yaw only) is reproduced bit for bit, so the new void
code is inert for the default.

`flux integral (gen range) 0.00400364 cm^-2 s^-1` and
`equivalent exposure 138.418 s` are reproduced exactly; the pre-existing
summary lines are byte-identical and the new lines are appended
(`generator window ...`, `flux integral (window) ...`, `exposure basis ...`).

How identity is achieved: with the default window `fDPhi` is set to
`2*M_PI` exactly (not recomputed from 360 deg), the theta grid expression
reduces to the old `tmax * i / nT`, and the generator draws the same four
uniforms in the same order.

---

## 3. Tests

**Full suite**: `uv run pytest -q tests/` -> **126 passed** (51 s), of which
13 are the new `tests/test_window.py`.

**Unit tests** (`uv run pytest tests/test_window.py`, 13 tests): a full-sky
window reproduces `e01_maps.flux_integral`; a phi slice scales exactly by
`dphi/360`; a theta window equals the difference of two unrestricted
integrals; the solid angle; the anchor-window margins and the +5 deg
widening; window validation; the analysed slice (inset from every edge,
maximal); the nested-window statistic (passes for equal rates, rejects a
10-sigma bin, refuses a wide window that does not cover) and the Poisson
rate/variance helper.

**g4check chord tests** (`E03_G4CHECK=1`, tolerance 1 mm), fan of 26–27
rays through the box from the detector:

| box | size [m] | rotation | fan rays | max \|rock(no void) - rock(void) - analytic chord\| | vertical chord | pass |
|---|---|---|---|---|---|---|
| chimney | 1 x 1 x 6 | yaw 61 | 26 | **5.0e-5 m** | 6.0000 m (= analytic) | yes |
| rotated | 1 x 1 x 6 | rx 20, rz 61 | 27 | **8.0e-5 m** | 3.3429 m (= analytic) | yes |
| cube (control) | 3 x 3 x 3 | yaw 61 | 26 | 9.0e-5 m | 3.0000 m (= analytic) | yes |

The rotated box is the test that pins the rotation convention: before the
fix (analytic chord using the transpose) it disagreed by 2.4 m.

**Pilot: window normalisation** (`runs/E03_pilot/pilot.json`, 6000 events
per run, 8 threads; full sky theta<=60, narrow window theta [20,50] x phi
[90,200], wide window +5 deg):

| check | result |
|---|---|
| `Phi_window` C++ (meta.json) vs repo quadrature | 5.9827556e-4 vs 5.9827556e-4 cm^-2 s^-1; the pilot's meta.json has 6 digits (7.3e-7 = rounding), a 2-event probe with the final binary (12 digits) agrees to **7.1e-13** |
| exposure ratio `T_win/T_full` | 5.2207 (= `Phi_full/Phi_window` = 5.2207) |
| detected rows in the window: full-sky restricted 7, windowed run 39 | expected 36.5, ratio 1.067, z = +0.16 |
| detected rows in the analysed region (8 deg inset): 3 vs 20 | expected 15.7, ratio 1.28, z = +0.43 (weak: 3 counts) |
| per-bin rate, sampled directions, full vs narrow | 20 bins, chi2/dof 1.05, p 0.40, max\|z\| 1.41 |
| per-bin rate, sampled, narrow vs wide (nested) | 24 bins, chi2/dof 0.99, p 0.48, max\|z\| 1.41 |
| per-bin rate, detected (arrival), full vs narrow | 21 bins, chi2/dof 1.03, p 0.42, max\|z\| 1.41 |
| per-bin rate, detected, narrow vs wide (nested) | 28 bins, chi2/dof 1.00, p 0.46, max\|z\| 1.41 |

Every windowed event was generated inside its window (0 outside), and the
exposure formula reproduces the full-sky rate in the same directions.

**Cover-check smokes**: 100 events per anchor cfg with the sim's own
26-direction check (all four accepted):

| anchor | surrogate cover above / below | sim `min rock cover` |
|---|---|---|
| a30up | 14.7 m / no tunnel below | 13.10 m |
| a30cross | 13.6 m / no tunnel below | 10.11 m |
| a50up | 16.5 m / no tunnel below | 16.25 m |
| a50cross | 13.7 m / no tunnel below | 10.01 m |

(100 events each with the final binary; 0 detected rows, so no ntuple file -
the point of the smoke is the geometry check, which the sim prints before
transport. Rule: >= 1 m; the surrogate's vertical estimate is conservative
for the slanted directions, so the sim's check is the binding one.)

---

## 4. The plan (`runs/E03_plan/plan.json`, dry run)

Void centre = detector + D u(alpha, phi), D = 0.5 D_rock, with u and D_rock
from the E06 ray tracer (`survey/mesh.py`): up-slope phi = 104 deg is the
bearing of the terrain summit (x 100, y -25, z 40.4 m); cross-slope = 194 deg.
Cube L = 3 m, yaw 61 deg. Window: anchor +-20 deg in theta and phi, analysed
region +-12 deg (>= `MARGIN_DEG` = 8 deg inside).

Sizing: `N = N0 (s0/s)^2 (A2/A_L) (C0/C)` with N0 = 6e5 events and
s0 = 0.542 (the E02 L = 2 m flip-noise measurement), A2/A_L = 0.112/0.203,
and C = p_patch S(X) A_rel (detected counts per generated event in the 3x3
bin window; p_patch from the flux quadrature, S the CSDA survival, A_rel the
straight-line 4-layer acceptance relative to the zenith). C0 is the same
quantity for the E02 zenith reference, so the formula reproduces the S01
L = 3 m sizing (4.3e6 for 15 %).

| anchor | rock path | X | D | A_rel | p_patch | S | N_req (sigma=15 %) | h/run @32 | cover |
|---|---|---|---|---|---|---|---|---|---|
| a30up | 40.8 m | 94 mwe | 20.4 m | 0.320 | 0.071 | 0.275 | **27.5e6** | 122 h | OK (13.1 m) |
| a30cross | 28.3 m | 65 mwe | 14.2 m | 0.319 | 0.071 | 0.473 | **16.1e6** | 71 h | OK (10.1 m) |
| a50up | 57.9 m | 133 mwe | 29.0 m | 0.023 | 0.020 | 0.187 | **2.0e9** | 8900 h | OK (16.3 m) |
| a50cross | 33.3 m | 76 mwe | 16.6 m | 0.022 | 0.020 | 0.424 | **9.5e8** | 4200 h | OK (10.0 m) |

Pilot-measured cost (8 threads, scaled to 32): **15.9 ms/event** for the
window runs, 8.2 ms/event for the theta<=60 deg null (E02 measured 4.06 for
theta<=17). Disk 55 B/event.

**null60** (theta <= 60 deg, `Phi` = 3.1234e-3 cm^-2 s^-1): N = 3.0e6 (the
spec's floor; the bin statistics need far less), 6.8 h, 0.17 GB.
`>= 50 tracks per 3 deg bin at tan(theta) <= 1.019`: **19e3 events**
sufficient; at **tan(theta) = 1.5 (theta 56.3 deg): 48e3 events** would do it
at the truth level, but the **detection level is unreachable**: the untilted
station has zero 4-of-4 acceptance beyond tan(theta) = W/D = 0.384/0.377 =
1.019 (theta 45.5 deg), so no reco bin exists there and a theta<=60 deg
*detection-level* null needs the Part-2 tilted station. The 3e6 null is still
worth running: it extends S(X) to the long paths (up to ~150 m.w.e. at 60 deg).

**Recommended run list** (fits the caps: 28.9 h at 32 threads, 0.44 GB):

| run | kind | N | hours @32 | GB |
|---|---|---|---|---|
| `E03_null60` | null, theta<=60 | 3.0e6 | 6.83 | 0.165 |
| `E03_ref_a30cross` | reference, a30cross window | 2.3e6 | 10.16 | 0.127 |
| `E03_void_a30cross` | void, same window/seeds | 2.3e6 | 10.16 | 0.127 |
| `E03_ref_a30cross_w25` | reference, window +5 deg | 0.20e6 | 0.88 | 0.011 |
| `E03_void_a30cross_w25` | void, window +5 deg | 0.20e6 | 0.88 | 0.011 |

Achieved `sigma_tpl` ≈ 0.40 on the a30cross amplitude (the cap, not the
statistics, is the limit). For comparison: the a30cross pair alone at
`sigma_tpl` = 15 % needs 141.9 h, at 20 % 79.8 h, at 25 % 51.1 h.

The full spec list (4 anchors, 4 references, the nested pair and the null)
costs **26632 h and 331 GB** at the measured cost, i.e. ~900x the cap.

The other three spec anchors are **dropped**: a30up and both alpha = 50
anchors are over the cap (2–4 orders of magnitude). The alpha = 50 anchors
are additionally outside the S01 S(X) fit range (X = 133 m.w.e. > 106) and at
2.3 % of the zenith acceptance, i.e. they would test at ~2 % of the rate.
This is a PI decision: E03 can anchor alpha ~ 30 deg only; the atlas beyond
~35-40 deg stays "surrogate unvalidated" (the spec's failure path).

`scripts/run_e03.sh` (dry run) prints all of this, writes the cfg files for
every planned void, the two g4check cfgs and the launch list. Records use the
E02 schema *plus* a validation step (`record_schema_check`), which is the fix
for the E02 `KeyError`: the params handed to the record writer are merged
with `threads`/`events`/`seeds` first, and a record that lacks any required
key (`run_id`, `exp_id`, `timestamp`, `hardware.host`,
`hardware.threads_per_run`, `params.threads`, `metrics.*`) is refused
instead of silently killing the append.

---

## 5. Pilot cost measurements (`runs/E03_pilot/timings.json`)

| run | N | wall @8 threads | ms/event @8 | ms/event @32 (linear) |
|---|---|---|---|---|
| bit_old (default cfg, pre-E03 binary) | 2000 | 135 s | 67.5 | 16.9 |
| bit_new (default cfg) | 2000 | 99 s | 49.5 | 12.4 |
| pilot_full (theta<=60, r=2, vacuum) | 6000 | 197 s | 32.8 | 8.2 |
| pilot_narrow (window 20-50/90-200) | 6000 | 382 s | 63.7 | 15.9 |
| pilot_wide (window +5 deg) | 6000 | 239 s | 39.8 | 10.0 |

Pilot wall time: 135 + 99 + 197 + 382 + 239 = **1052 s (17.5 min) at 8
threads**, i.e. slightly over the 15 min target: the S01 anchor run held 16
threads of the same 64-core node during the pilot, so the wall-clock
ms/event figures are conservative. The plan uses the worst window cost
(15.9 ms/event, the narrow run) for the anchors and 8.2 ms/event (the
theta <= 60 deg run) for the null - "configuration" costs, not one global
number. The window runs are 2-4x the E02 theta<=17 cost because the
muons cross 30-60 m of rock instead of ~29 m.

---

## 6. Issues / open items

1. **alpha = 50 anchors are not affordable** (see §4). Also X = 133 m.w.e. is
   beyond the S01 S(X) fit (106); even with unlimited time they would be
   extrapolations. Decide: anchor at alpha <= 30 only, or budget a longer
   campaign, or accept the spec's failure path.
2. **The theta<=60 null cannot reach tan(theta) = 1.5 at the detection
   level** with the untilted station (zero 4-of-4 acceptance beyond
   tan(theta) = 1.019). It is still useful for S(X) (truth-level opacities);
   a detection-level long-path null needs the Part-2 tilted station.
3. **The anchor precision is budget-limited to sigma_tpl ~ 0.4** with the
   measured cost and the 30 h cap. The nested-window pair is at N/8, so it
   only has power against a width-dependence larger than ~2x the anchor's
   own error - state this in the results.
4. **The void yaw sign (E02 heritage)**: `void_rot_deg` gives the *frame*
   rotation, i.e. the box's world +Y points at bearing -vrot, not +vrot as
   the E02 notes say. It is invisible for the E02/E03 cubes and the surrogate
   uses the same effective orientation, so nothing was recomputed; the Euler
   form fixes the semantics for non-cubic boxes. If a non-cubic box is ever
   run with `void_rot_deg` alone, its yaw is effectively -vrot.
5. **Metadata is a sidecar** (`<out>.meta.json`), because G4 11.4.3 has no
   analysis-annotation API. Downstream tools must read the sidecar (or the
   summary) for the window; the ntuple's `theta0_deg`/`phi0_deg` are already
   in the window's convention.
6. **Pilot statistics are thin** in the analysed region of the full-sky run
   (3 detected rows): the window-level closure (39 vs 36.5 expected) and the
   per-bin map tests carry the evidence. A 3x longer pilot run would tighten
   it to ~3 % if the PI wants a stronger normalisation statement.
7. The `E03_bit_old`/`E03_bit_new` records appear twice in
   `experiments/results.jsonl`: the first pilot invocation aborted (rc 134,
   `G4ENSDFSTATEDATA` missing - `scripts/g4env.sh` was not sourced), which is
   fixed in the driver. The two `status: error` records are kept as the
   failed-run record; their successful counterparts are the next pair.
8. Five `stage: launch` records written by a driver self-test (the launch
   loop exercised with `SIM=/bin/echo`) were removed from
   `experiments/results.jsonl` - they were not runs. The launch loop was
   verified end to end that way (run list, budget abort, cfg/CLI wiring,
   digitisation call, record schema); nothing was actually launched.

---

## 7. Launch (Task 31, 2026-12-06)

Pre-launch fixes applied per `E03_r1`: the `_w25` nested pair reseeded
**73311 90210** (distinct from the anchor pair 31415/27182; recorded in
`plan.json` `recommended.seeds_*`, in `launch.list` field 4 and in each
record's `params.seeds`); the stale pre-pilot `runs/E03_plan/{launch.list,
budget.txt}` removed (regenerated at launch); the `void_rot_deg` yaw-sign
doc fixed (`E02_implementation_notes.md`: frame rotation, world +Y at
bearing −vrot); S(X)-range badge added to the template outputs
(`void_detection.py`: `s_range_badge()` / `s_valid_range()` from
`runs/S01_validation/validation.json`, attached as `meta["voids"][tag]
["s_range"]`, badge `S-IN-RANGE` / `S-EXTRAPOLATED`; a30cross 3 m cube at
X = 65.1 → X−ΔX = 58.2 m.w.e., in-range at the nominal column, the
surrogate `check_range` flags the aperture sub-directions below the 58.1
floor). Dry run: N 3.0e6 / 2.3e6×2 / 0.2e6×2, 28.95 h at 32 threads,
0.44 GB, within cap.

- **Command**: `nohup env E03_ALLOW_LAUNCH=1 THREADS=16 bash scripts/run_e03.sh > experiments/logs/E03_driver.log 2>&1 &` (started 12:59:20 UTC 2026-12-06)
- **PIDs**: driver `experiments/pids/E03_driver.pid` = 3381688; per-run PID files `experiments/pids/E03_<tag>.pid` written at each run's start (first: `E03_null60` = 3381911).
- **Threads**: 16 (1-min load 34.9 < 45, the S01 driver holds 16); the plan/budget stay quoted at 32 threads (`PLAN_THREADS=32`), so the budget check passed unchanged (28.95 h ≤ 30 h).
- **Wall scaling**: linear thread scaling (pilot) → ≈ 2× the plan hours at 16 threads ≈ **58 h**.
- **ETA (UTC)**: driver end ≈ **2026-12-08 22:55**. Per run (start 12:59 UTC Dec 6): `E03_null60` 3.0e6 ≈ +13.7 h → Dec 7 02:40; `E03_ref_a30cross` + `E03_void_a30cross` 2.3e6 ≈ +20.3 h each → Dec 7 23:00 and Dec 8 19:20; `E03_ref_a30cross_w25` + `E03_void_a30cross_w25` 0.2e6 ≈ +1.8 h each → Dec 8 21:10 and Dec 8 22:55.
- **Seeds**: anchor pair + null 31415/27182; `_w25` pair 73311/90210.
- **Startup verified** (13:06 UTC): driver alive 7 min; `E03_null60` sim alive (16 worker threads, 1525 % CPU), workers transporting (`Run 0 starts` on all workers), no errors in the log; ntuple `runs/E03_null60/sim/rock.root` created. Records: each run's END appends a schema-checked record (`record_schema_check`), as verified in the task-29 launch self-test; the first real record appears when `E03_null60` ends.
- Next: anchor Δr + nested-window check + null60 reco-map closure (Amendment A acceptance).

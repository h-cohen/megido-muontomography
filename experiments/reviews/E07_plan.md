# E07 Phase B — station layouts and the per-station null-run plan

Task 39. Spec: `experiments/specs/E07_multistation.md` (Phase B). Inputs:
`runs/E06_survey/` (142 candidates, 16 positions, sky maps, ROI), the
`survey.coverage.load_stations` / `evaluate_layout` API, and the E07 Phase A
notes (`E07_implementation_notes.md`). Traces to `runs/E07_layouts/`
(`prep.npz`, `layouts.json`, `null_plan.json`), `experiments/configs/E07_*.json`
(8 station configs), `reports/figures/E07_layouts_{plan,coverage,dz}.png`,
`tools/analysis/{e07_layouts,e07_null_plan}.py`, `tests/test_e07_layouts.py`
(5 tests) and the new run record `E07_pilot_null_t45` in
`experiments/results.jsonl` (beside Phase A's `E07_pilot_t45`).

**Nothing was launched beyond one 65 s pilot.** The S01 and E03 Geant4 runs
were live throughout; the pilot used `sim/build_e07/megiddo_sim` and 8
threads. No spec, state file, viewer file or `sim/` source was touched.

**Validity badges.** `✅` exact/validated · `⚠️` approximation/limitation.

---

## 1. Layouts (`runs/E07_layouts/layouts.json`)

### 1.1 Metric (one number + its parts)

Every number is computed over the E06 ROI voxels **above the tunnel roof**
(94 125 of 176 761, 1 m grid, within 40 m of the cavity), with the E06 rate cut
1e-5 Hz (26 truth counts in 30 d):

* **coverage** — fraction of those voxels seen by ≥ 1 / ≥ 2 / ≥ 3 stations
  (`survey.coverage.evaluate_layout`, unchanged);
* **stereo** — largest angle between the viewing rays of two stations that
  both see the voxel; the median over the ≥ 2 voxels is quoted;
* **δz** — cafeteria `docs/reference/cafeteria_two_view_METHOD.md` §11,
  `δz = √2 σ_t z² / b`, generalised to a pair that is not symmetric: `z` is the
  mean range from the voxel to the two stations and `b` their baseline. For a
  target at height `z` over a symmetric baseline with `z ≫ b` the mean range is
  `z` and this *is* the cafeteria form; at finite `z/b` the range is the honest
  quantity. Per voxel the **best pair** is used.
  `σ_t = 3.05° = 0.0532 rad` is the Phase A pilot's measured 68 % angular
  resolution. `⚠️` This is a two-independent-views depth resolution: it does
  not model the "one detector moved" exposure split, and it is a localisation
  proxy, not a detection significance.
* **F** (the search objective) — mean over *all* above-roof voxels of
  `1[n≥2] · sin(stereo) / (1 + δz/1 m)`. Zero where fewer than two stations
  see; rises with coverage and stereo, falls with δz.

Siting: **all 142 candidates pass the E06 clearance check** (envelope + 5 cm
margin on the 0.25 m floor raster, `survey.candidates.fits`), re-verified here,
so every selected station sits on the accessible tunnel floor. Distinct
positions are required within a layout.

### 1.2 The three layouts

| # | layout | stations | ≥2 | ≥1 | ≥3 | stereo (med) | δz med (IQR) | δz ≤ 2 m | F |
|---|---|---|---|---|---|---|---|---|---|
| (i) | 2 stations | `sw_stairs` + `T00_along_t45p` | **34.9 %** | 77.2 % | – | **63.1°** | 2.48 (1.92–2.95) | 28 % | 0.094 |
| (ii) | 4 along the tunnel | `sw_stairs` + `T00/T03/T06_along_t0` | **49.8 %** | 62.8 % | 30.7 % | **47.6°** | 2.85 (2.16–3.56) | 20 % | 0.102 |
| (iii) | 5 with tilt | `sw_stairs` + `T00_along_t45p` + `T10_along_t45m` + `T01_across_t45m` + `T13_along_t45m` | **85.6 %** | 98.2 % | 47.5 % | **83.2°** | 2.03 (1.50–2.62) | 48 % | 0.262 |

(`sw_stairs` is in all three, as the reference station; it is the stored,
E01/E02-validated position at ITM 217397.3, 721133.0, az 61°.)

* **(iii) is the science layout.** Four of its five stations are 45° tilts
  (three `tilt_dir = −1`, one `+1`), and it is the only layout that reaches
  the first layer above the roof: **58 %** of the 0–5 m voxels are seen by
  ≥ 2 (vs 0.1 % for (ii) and 2.5 % for (i)). By height (0–5 / 5–10 / 10–20 /
  20–30 / 30–40 m) ≥ 2 coverage is 58/71/92/99/100 %. E06's hand-built
  4-station example has 8/29/67/95/100 % on the same bands (61.6 % overall,
  48° median stereo), so the optimised layout triples-to-sevenfolds the
  shallow coverage while improving stereo and δz.
* **(ii) is the "no tilt" fallback** the user can deploy with the current
  hardware knowledge: one station every ~12 m along the main tunnel leg, a
  ~48 m total baseline, and a 30.7 % ≥ 3 fraction (the best of the untilted
  options; (iii) reaches 47.5 %).
* **(i)** shows what a single move buys: adding one 45° tilted station at the
  NE end to sw_stairs takes ≥ 2 from 0 % (one station) to 35 % at 63° stereo.
  The best **untilted** partner is `T03_along_t0` with F = 0.038 (2.5× lower),
  so the tilt is doing the work; if the PI wants (i) untilted, that is the
  fallback pair.

### 1.3 How they were chosen, and why they are near the best found

| layout | search | size |
|---|---|---|
| (i) | **exhaustive** over all 141 partners of `sw_stairs` (any orientation) | 141 |
| (ii) | **exhaustive** over every untilted multi-station combination (distinct positions) | 392 (3) + 3 276 (4) |
| (iii) | greedy forward selection from 7 seeds + 1-swap local search (re-optimising orientation and position), plus a random control | 7 × 3 + 6 local optima |

Evidence that the found layouts are near the best:

* (i) and (ii) are **exact** optima of their (exhaustive) search spaces.
* (iii): best of 7 independent greedy+local-search restarts, F = 0.2615. The
  k = 4 and k = 6 local optima are F = 0.2309 / 0.2843, i.e. the search is
  converged in size; a **random control of 3 000 five-station layouts**
  (distinct positions) gives median F = 0.087, p95 = 0.168, **max 0.225** —
  below the chosen 0.262, i.e. no random draw found a competitive layout.
* Size rule (spec's stop clause) applied to the geometric objective: add a
  station only if it buys ≥ 10 % of F. (ii): 3 → 4 stations gains +33 % (so
  4). (iii): 4 → 5 gains +13.2 %, 5 → 6 gains +8.7 % (so stop at 5).
  `⚠️` F is monotone in the number of stations (more stations never hurt
  geometrically), whereas the real objective at fixed total time is not; the
  exposure split is Phase C's decision.
* **Threshold robustness** (`layouts.json: threshold_sensitivity`): at
  2e-5 / 5e-5 / 1e-4 Hz the ranking is unchanged — (iii) 78/66/54 % ≥ 2,
  (ii) 48/44/37 %, (i) 33/29/21 %. `⚠️` only *upward* re-thresholding is
  exact (the cached rate is stored per voxel above the nominal cut); lower
  cuts would need the views re-derived.

Figures: `E07_layouts_plan.png` (the three layouts on the floor raster; filled
= tilted), `E07_layouts_coverage.png` (stations-seeing at z = +15 m + ≥ 2
coverage vs height), `E07_layouts_dz.png` (δz map at z = +15 m + δz vs height).

---

## 2. Per-station Geant4 null plan (`runs/E07_layouts/null_plan.json`)

The union of the three layouts is **8 stations at 7 positions** (T00 is used
twice, untilted in (ii) and 45° in (i)/(iii)). One null run per unique
station/orientation.

### 2.1 Generator window

Standard generator (Guan flux, `E_min = 7.4499 GeV`, C01 tight disk
r = 0.479327 m, `A_disk = 7217.95 cm²`). The window is the site-frame
`(θ, φ)` rectangle containing **every sky bin the station's own (tilted)
frame accepts** (4-of-4 acceptance from the E06 per-bin maps), plus one 3°
bin of margin, and **capped at θ = 81°** — the E06 sky map's cap — so the
simulation and the analytic model cover exactly the same directions. Results:

| station type | window |
|---|---|
| untilted (`sw_stairs`, `T00/T03/T06_along_t0`) | θ 0–57° or 0–60°, φ full |
| 45° tilt (`T00_along_t45p`, `T10/T13_along_t45m`, `T01_across_t45m`) | θ 0–81°, φ full |

The tilted window is the wide one the spec asks for; it is *wider than the
untilted null60* (θ ≤ 60°), so the pilot on a tilted station is the
conservative cost.

`⚠️` Two consequences, both inherited from E06: (a) the part of a tilted
station's acceptance above 81° world zenith is outside the map and is not
generated; (b) the E06 4-of-4 acceptance is the straight-line *layer-gap*
criterion, which extends to tan θ ≈ 1.22 rather than the strict bar-level
1.02, so the outermost 3° cells are model-optimistic. Both are edge cells and
are flagged, not silently used.

### 2.2 N per station ("≥ 50 tracks per 3° bin wherever reachable")

The E06 rate per 3° × 3° **detector-frame** bin is the expected 4-of-4 rate
`rate_bin`; with `Φ_window` (same quadrature as the C++ generator) the tracks
per generated event are `p_bin = rate_bin / (Φ_window A_disk)`, so
`N = 50 / min p_bin` over the reachable bins.

"Reachable" is the binding definition, and it is documented explicitly:

| reachable = bins with rate ≥ | bins (sw example) | N for 50/bin | h/station @32 | total, 8 stations |
|---|---|---|---|---|
| 1e-6 Hz (faintest bin E06 ever used) | 1 965 | **1.04e9** | 1 570 h | **13 483 h** |
| 1e-5 Hz (E06 visibility cut, 26 counts/30 d) | 1 922 | 1.05e8 | 158 h | ≈1 270 h |
| 1e-4 Hz (260 counts/30 d) | 1 558 | 1.05e7 | 15.8 h | 121 h |

**Under the detected-track reading this requirement is unaffordable**: at the
1e-5 Hz cut it is 30× the cap, and even the aggressive 1e-4 Hz cut is 3×.
Physically that is expected — a 3° bin holding 26 counts in 30 d cannot be
characterised to 50 tracks without a null ~35× longer than the 3e6 events the
spec budgets.

**The E03 convention gives the opposite verdict.** E03 sized its null60 at
19e3 events for "50 tracks per 3° bin", which counted *generated* muons (the
flux fraction `I dΩ / Φ_window`), not detected ones. On that reading
`N = 50 / min p_gen` = **4.1e5 for a 45° station and 1.8e6 for an untilted
one** (the binding bins are the faint high-θ edge of the window), so the
spec's 3e6 exceeds the requirement by 1.8× (untilted) to 7× (tilted). Both
numbers are stored per station (`N_for_50_generated_per_bin`,
`N_for_50_per_bin`). The plan adopts **N = 3e6**, which satisfies the
generated criterion everywhere and leaves a usable detected map (median 21–42
tracks per bin).

**What fits the cap** is the spec's own `N = 3e6` per station, which is also
the E03 null floor:

| station | window | N | h @32 | GB | tracks/bin p5 / p50 | bins ≥ 50 |
|---|---|---|---|---|---|---|
| `sw_stairs_15m_az61` | 0–57° | 3e6 | 4.5 | 0.17 | 4 / 37 | 24 % |
| `T00_along_t45p` | 0–81° | 3e6 | 4.5 | 0.17 | 1 / 26 | 19 % |
| `T00_along_t0` | 0–60° | 3e6 | 4.5 | 0.17 | 3 / 31 | 15 % |
| `T03_along_t0` | 0–60° | 3e6 | 4.5 | 0.17 | 3 / 26 | 0 % |
| `T06_along_t0` | 0–60° | 3e6 | 4.5 | 0.17 | 3 / 28 | 1 % |
| `T10_along_t45m` | 0–81° | 3e6 | 4.5 | 0.17 | 1 / 23 | 15 % |
| `T01_across_t45m` | 0–81° | 3e6 | 4.5 | 0.17 | 1 / 21 | 8 % |
| `T13_along_t45m` | 0–81° | 3e6 | 4.5 | 0.17 | 2 / 42 | 45 % |
| **total** | | **24e6** | **36.1** | **1.32** | | |

**It fits the cap with 10 % headroom** (36.1 h ≤ 40 h, 1.3 GB ≤ 20 GB). GB is
never binding (55 B/event, E03's measurement; the pilot produced 44 B/event).
`⚠️` 50 tracks/bin is met only in the bright core: the median accepted bin has
21–42 tracks and 70–82 % of bins have ≥ 10; 50/bin is reached for bins with
rate ≥ **4.8e-4 Hz**. For a *validation/background* null (null closure, the
S(X) tail, the surrogate cross-check — the spec's role for these runs) that is
adequate; it is not enough to measure the shape of the faint large-θ tail.
Raising the per-bin floor to the 1e-4 Hz cut needs 15.8 h/station: 2 stations
fit the cap, 3 do not.

If the PI prefers statistics over station count, the natural alternative is
the (iii) five stations at N = 5.0e6 each (37.6 h): 1.67× the per-bin counts
(median 35–70 tracks), 50/bin down to 2.9e-4 Hz, but no null for layouts
(i)/(ii) as separate stations.

### 2.3 Station configs

`experiments/configs/E07_<station_id>.json` — the `configs/positions/` schema
(position in ITM, `azimuth_y_deg`) plus `tilt_deg`/`tilt_dir` (the E07 sim's
`det_tilt_deg`/`det_tilt_dir`) and an `e07` block with the window, N, hours,
GB and the exact **rebase** shift. `buildable_from_committed_products` is true
only for `sw_stairs`; `data/geometry/` holds only the sw_stairs and
deepest-floor products.

`⚠️` **Pre-launch implementation item.** The other six positions need a
rigid **rebase** of the committed meshes: translate `terrain.tmesh` /
`tunnel.tmesh` by `−shift` (the candidate's `centre_local_m − (0.3, 0, 0)`),
move `origin_x/y/z` by the same shift and rebuild the 92 bars at the cfg
azimuth/tilt (`build_geometry.bar_corners` + `det_rotation`). This is exact
(one rigid transform of the same surfaces; the tunnel mesh spans −22…45 m and
the terrain ±250 m, so every layout station is well inside). The shift and the
new origin are written per station in the config. The launch stage therefore
aborts today unless `E07_ALLOW_LAUNCH=1` is set *and* a station builder exists
— by design.

### 2.4 Driver

`scripts/run_e07.sh` (dry run by default):

```
E07_NULL_PLAN=1     layouts (if missing) + station sizing + cap check; no Geant4
E07_NULL_PILOT=1    one tilted station in rock, <= 15 min, <= 8 threads
E07_NULL_LAUNCH=1   prints the launch list and the cap check; launches only with
                    E07_ALLOW_LAUNCH=1, and refuses a plan that fails the cap
```

Records are schema-checked (`record_schema_check`) before being appended, as in
E03. The dry run prints the 8-run list above.

---

## 3. Pilot cost

`E07_pilot_null_t45` (record + `runs/E07_pilot_null_t45/`):
`runs/E07_stations/sw_stairs_t45/terrain.cfg` (45° tilt, the only buildable
tilted station), rock geometry, window θ 0–81° / φ full, C01 disk, E_min
7.4499 GeV, 3000 events, seeds 20261206/4242, 8 threads.

| quantity | value |
|---|---|
| wall time | **65 s** (cap 900 s) |
| events | 3000 |
| **cost** | **21.67 ms/event at 8 threads** → 5.42 ms/event at 32 (linear) |
| exposure | 103.8 s; ntuple 0.13 MB (44 B/event) |
| node load during the pilot | 1-min average ≈ 160 (64 cores) — wall time is contention-limited, so the cost is conservative |

Cross-check: E03 measured 32.8 ms/event at 8 threads for its θ ≤ 60° null on
the same geometry (under a heavier load); the plain-sky Phase A pilot measured
1.55 ms/event. The 3e6-event null therefore costs 4.5 h at 32 threads, below
the E03 6.8 h estimate, and 8 stations fit the 40 h cap at 36.1 h. `⚠️` The
margin is 10 %: if the launch-time cost is ≥ 11 % higher (a busier node), the
plan must drop a station (the driver aborts rather than overrun).

---

## 4. Issues and next actions

1. `⚠️` **50 tracks per 3° bin is not affordable** anywhere near the E06
   visibility cut (§2.2). The plan is per-bin counts of 21–42 (median, p5
   1–4) at N = 3e6; state this wherever the null is used.
2. `⚠️` Six of seven positions need the rigid rebase (§2.3) before any launch.
3. `⚠️` The δz metric treats the stations as independent views with σ_t each;
   the (real) sequential-time penalty and the shared systematics are Phase C's.
4. `⚠️` T13 sits at the foot of the SW stairs; E06's floor model puts its floor
   1.93 m *above* the sw_stairs floor (the lowest of up to 15 stacked air
   intervals at that column, E06 §8.9). It passes the clearance check and is
   the highest-value single station of (iii) (45 % of bins ≥ 50 tracks), but
   that 1.9 m step should be confirmed on site before the station is built —
   a wrong floor height would show up as a g4check overlap/cover failure.
5. The optimal exposure split over stations is not optimised here; the layout
   size rule used F (geometric) as a proxy for the spec's 10 % marginal-gain
   rule. Phase C owns the split and may change the size.
6. E06 issue 7 (tilted stations' sky maps traced at the untilted centre,
   < 0.3 % in X) and the 81° map cap propagate here.
7. `tools/viewer` was not touched (V7 manifest still to write, E09's task).

## 5. Reproduction

```bash
uv run python tools/analysis/e07_layouts.py --stage prep      # ~90 s
uv run python tools/analysis/e07_layouts.py --stage search    # ~8 min
uv run python tools/analysis/e07_layouts.py --stage sweep
uv run python tools/analysis/e07_layouts.py --stage figures
E07_NULL_PILOT=1 bash scripts/run_e07.sh                      # 65 s, 8 threads
E07_NULL_PLAN=1 bash scripts/run_e07.sh                       # sizing + configs
E07_NULL_LAUNCH=1 bash scripts/run_e07.sh                     # dry run
uv run pytest tests/test_e07_layouts.py -q                    # 5 tests
```

---

## 6. r1 fixes (Task 41) — E07_r1 issues 1–7 implemented; launch prepared, not launched

Inputs: `experiments/reviews/E07_r1.md`, the spec's **Amendment A**. Nothing was
launched except g4check and two ≤ 20-event smokes (2 threads); S01/E03 were live
throughout. New artefacts: `tools/geometry/rebase_station.py`,
`tools/analysis/{e07_badges,e07_anchor,e07_run_plan}.py`,
`tests/test_e07_r1.py` (12 tests), `runs/E07_rebase/*.json`,
`runs/E07_g4check/stations.json`, `runs/E07_layouts/{overburden,run_plan}.json`,
`runs/E07_anchor/anchor.json`, the 7 rebased stations and the two anchor cfgs.
`DATA.md` records the shifts and sha256 per station; no spec, state or viewer
file was touched.

### 6.1 Mesh rebase (issue 1) — **PASS, max |ΔL| = 0.0 m**

`tools/geometry/rebase_station.py` translates the committed
`data/geometry/sw_stairs_15m_az61` terrain/tunnel meshes by `-shift`, rebuilds
the 92 bars at the station's azimuth/tilt and rewrites `origin_*`. The shift is
recomputed from the source cfg origin and the target ITM position and
cross-checked against the config (no config number is trusted blindly).
**Identity gate**: rock path lengths through the *written* rebased meshes cast
from the new origin vs the originals cast from `origin + shift`, 3240 sky rays
(3°) + 500 random rays, `|ΔL| ≤ 1e-6 m`. Result on all seven stations:
**max |ΔL| = 0.0 m (bit-identical)**. A 1 mm shift error fails the gate
(`test_rebase_identity_gate_passes_and_catches_a_shift_error`); a zero-shift,
zero-tilt rebase reproduces the committed meshes and `detector_bars.csv` byte
for byte (`test_rebase_zero_shift_reproduces_committed_bits`) — the
translation analogue of the tilt-0 bit identity. Bars vs `build_geometry`:
0.5–0.8 µm. Checksums: `DATA.md` §"E07 rebased stations".

A **bug found and fixed**: `e07_null_plan._buildable()` returned true once a
station directory existed, so a second plan run dropped the rebase block from
the configs (and with it the shift). It now tests the *committed* positions
only; `station_built` reports the rebased directory separately. The config
`shift_local_m` is the exact envelope-centre shift including the tilt raise
(`z_half(t)−z_half(0)`, 0.0920 m at 45°), and `detector.position` is
`source origin + shift`, so cfg, bars and meshes are mutually exact to ≤1e-6 m.
(The E06 stored `sw_stairs` entry is 0.3 m east of the committed products —
stored config vs legacy build; only raster offsets are used for the rebase.)

### 6.2 Per-station g4check — **3 of 8 stations pass; 5 do not fit the tunnel**

`check_det_tilt.py` now also runs a navigator-free fit check (552 bar corners
inside the tunnel solid, nearest-surface penetration) and places the chord-fan
cube at half the station's vertical rock path.

| station | overlaps | bar corner fan | corner dev. | chord fan | corners outside tunnel |
|---|---|---|---|---|---|
| sw_stairs_15m_az61 | 95/95 | 552/552 | 0.62 µm | pass (25 rays, ≤7e-5 m) | 0 |
| T03_along_t0 | 95/95 | 552/552 | 2.61 µm | pass (25 rays, ≤9e-5 m) | 0 |
| T10_along_t45m | 95/95 | 552/552 | 0.97 µm | pass (26 rays, ≤9e-5 m) | 0 |
| T00_along_t45p | 95/94 | 530/552 | 2.59 µm | not reached | 23 (3.3 cm) |
| T00_along_t0 | 95/94 | 483/552 | 2.01 µm | not reached | 69 (10.8 cm) |
| T01_across_t45m | 95/94 | 519/552 | 1.49 µm | not reached | 33 (5.6 cm) |
| T06_along_t0 | 95/94 | 388/552 | 1.80 µm | not reached | 164 (25.3 cm) |
| T13_along_t45m | 95/94 | 440/552 | 3.03 µm | not reached | 112 (20.4 cm) |

The failures are **physical, not numerical**: the tilted (and, at T00/T06,
untilted) envelope and bars protrude into the tunnel wall at the modelled
floor. The envelope overlap is reported by Geant4 (`Overlap with mother
volume`), the bar corners independently by the exact mesh tracer, and the bar
corner fan fails at the same stations — three independent indicators agree.
Cause: E06/E07 siting used a 0.25 m floor raster and a 5 cm margin; the exact
mesh gives 0.24–0.28 m to the NW wall at T00 where the 45° envelope needs
0.379 m in plan. This is exactly the "5 cm margin is thin vs the floor-model
error" caveat of E07_r1, now measured.

Minimal lateral nudge that puts all 552 corners inside (5 cm grid, z ≥ −0.10 m):
`T00_along_t45p` **(−0.05, −0.05, 0) m**, `T01_across_t45m` (0, −0.10, 0) m,
`T00_along_t0` (−0.15, −0.05, 0) m, `T13_along_t45m` (0, +0.25, 0) m,
`T06_along_t0` (+0.10, +0.30, 0) m. The first three are below the 0.25 m
siting raster (a deployable nudge); T13/T06 need re-siting. **Moving a station
is a position decision (user authority)** and changes the anchor's local void
coordinates, so it was not applied: stage 2 stays gated until the PI/user
decides. *Resolved in Task 42 (§7): the positions were applied and all 8
stations now pass.* The 5 failing stations' chord fan is not reached because g4check
aborts at the bar fan; the rebase identity (0.0 m) covers the rock/tunnel/void
translation independently, and the chord fan passes on the 3 stations that
load.

### 6.3 Seeds (issue 2) — fixed, unique, paired

`seed1 = 20261206 + i`, `seed2 = 31011 + 1009·i`, `i` = index in the canonical
`STATION_ORDER` (independent of launch order). Each anchor run reuses its
station null's master seeds exactly (paired prefix, E02 §A.5). Recorded in
`runs/E07_layouts/run_plan.json` and in each committed
`experiments/configs/E07_<station>.json` (`e07.seeds`, `e07.run_tags`).

| stage | run | station | N | seeds | h @32 | GB |
|---|---|---|---|---|---|---|
| 1 | null | sw_stairs_15m_az61 | 2e6 | 20261206 / 31011 | 3.01 | 0.11 |
| 1 | void anchor | sw_stairs_15m_az61 | 2e6 | 20261206 / 31011 | 3.01 | 0.11 |
| 2 | null | T00_along_t45p | 2e6 | 20261207 / 32020 | 3.01 | 0.11 |
| 2 | void anchor | T00_along_t45p | 2e6 | 20261207 / 32020 | 3.01 | 0.11 |
| 2 | null | T13_along_t45m | 2e6 | 20261210 / 35047 | 3.01 | 0.11 |
| 2 | null | T10_along_t45m | 2e6 | 20261208 / 33029 | 3.01 | 0.11 |
| 2 | null | T01_across_t45m | 2e6 | 20261209 / 34038 | 3.01 | 0.11 |
| 2 | null | T03_along_t0 | 1e6 | 20261212 / 37065 | 1.50 | 0.06 |
| 2 | null | T06_along_t0 | 1e6 | 20261213 / 38074 | 1.50 | 0.06 |
| 2 | null | T00_along_t0 | 1e6 | 20261211 / 36056 | 1.50 | 0.06 |

**Total 17e6 events, 25.6 h at 32 threads, 0.94 GB** (cost 5.42 ms/event from
the pilot; caps 40 h / 20 GB). The review's "26e6" total is an arithmetic slip
for 5·2e6 + 3·1e6 + 2·2e6 = 17e6; its 25.5 h is consistent with 17e6.

### 6.4 Overburden badges (issue 3) — computed; every station has extrapolated bins

`tools/analysis/e07_badges.py`: X = rock×2.3 over the station's *own* rebased
meshes, accepted bins inside the generator window, compared with the S01 fitted
range 58.1–105.8 m.w.e.

| station | X min–max (median) [m.w.e.] | below 58.1 | above 105.8 | badge |
|---|---|---|---|---|
| sw_stairs_15m_az61 | 49.7–140.9 (69.7) | 10 | 150 | S-EXTRAPOLATED |
| T00_along_t45p | 60.5–336.2 (89.2) | 0 | 422 | S-EXTRAPOLATED |
| T00_along_t0 | 24.7–133.8 (79.9) | 206 | 198 | S-EXTRAPOLATED |
| T03_along_t0 | 62.9–144.6 (87.2) | 0 | 247 | S-EXTRAPOLATED |
| T06_along_t0 | 72.1–152.9 (83.5) | 0 | 160 | S-EXTRAPOLATED |
| T10_along_t45m | 58.1–480.8 (84.3) | 0 | 482 | S-EXTRAPOLATED |
| T01_across_t45m | 63.0–445.6 (96.2) | 0 | 556 | S-EXTRAPOLATED |
| T13_along_t45m | 5.3–406.3 (52.2) | 854 | 251 | S-EXTRAPOLATED |

Every station has bins outside the fitted range, so r⁰ must be flagged there
wherever it is used (as E03 already does). T13 is the extreme: its origin sits
at the SW-stair foot where E06's floor model has stacked air intervals, and it
sees 5–60 m.w.e. sky — 854/1425 accepted bins below the S floor. Its null
validates the *modelled* station but is a weak closure test in exactly those
bins; the on-site floor check (r1 issue 6) is now a hard deployment gate.
T00_along_t0 (206 bins below 58.1) is the second outlier (it sees back up the
tunnel/stairs). Badges are stored in `overburden.json` and each config
(`e07.overburden_badge`).

### 6.5 E08 multi-station void anchor — chosen, configs written, launch gated

`tools/analysis/e07_anchor.py` searches the 94 125 above-roof E06 voxels for a
point in the 4-of-4 acceptance of both stations (5–40 m, own detector frames),
X ≥ 20 m.w.e. and X−Lρ ≥ 15 m.w.e., cover ≥ 1 m above and below the box
(`surrogate.geometry.cover_check`), and scores
`min_v S(X−ρ·chord)/S(X) − 1 × sin(stereo)`.

**Chosen: 3 m box at (18.125, 8.125, 19.5) m** in the committed frame
(ITM 217415.125, 721141.125, 148.62), yaw 61°, G4_AIR.
Views: sw_stairs X = 58.3 m.w.e. (deficit 30.8 %, chord 4.28 m),
T00_along_t45p X = 61.4 (32.7 %, 4.39 m); **stereo 96.9°**, cover 16.1 m above
/ 16.9 m below, 28.5 m / 28.3 m range. Both view opacities are inside the S(X)
fitted range (choice rule: highest score with both X in range; the global-best
point at 15.125/10.125/17.5 scored 3.5 % higher at X = 52.9/61.5, below the S
floor). The void column X−Lρ = 51.4/54.5 m.w.e. is an S extrapolation and is
badged (same situation as E03 `a30cross` at 58.2). The sim's own 26-direction
check reports "void 3 m cube ..., min rock cover 15.16 m", all overlaps OK
(20-event smoke, 2 threads). Configs: `experiments/configs/
E07_geom_void_anchor_{sw_stairs_15m_az61,T00_along_t45p}.cfg`, the same world
box expressed in each station frame (`test_anchor_cfgs_hold_...`).

The T00 anchor is **gated** by T00's fit failure (§6.2).

### 6.6 Driver and launch order (issue 7 + Amendment A)

`scripts/run_e07.sh` keeps the Phase A stages and adds `E07_REBASE`,
`E07_STATION_G4CHECK`, `E07_BADGES`, `E07_ANCHOR`, `E07_RUN_PLAN` and
`E07_NULL_LAUNCH` with `E07_STAGE=1|2`. Stage 1 = sw_stairs null + anchor (no
rebase); stage 2 = the other seven stations, **refused unless every run's
station has a passing rebase record and a passing g4check** (`e07_run_plan.py
--check`). The stage prints N/seeds/hours/GB/gate status before the check.
`PILOT_THREADS` is hard-clamped at 8 and `NULL_THREADS` (default 32) at 32
(issue 7); the launch stages use `NULL_THREADS`. Every run is recorded with the
schema check, and a startup check aborts a run that dies in the first 180 s.

Dry run (`E07_STAGE=1`): **2 runs, 4e6 events, 6.0 h, 0.22 GB, gates OK**.
Dry run (`E07_STAGE=2`): 8 runs, 13e6 events, 19.6 h, 0.71 GB, **aborts** —
ungated: T00_along_t45p null+anchor, T13, T01, T06, T00_along_t0 (T03 and T10
pass). Total plan 17e6, 25.6 h, 0.94 GB, fits the 40 h / 20 GB caps.
*After Task 42 (§7) the same dry run passes with all gates green.*

### 6.7 Remaining issues

1. **Station fit (blocker for 5 of 8 runs).** §6.2; needs a position decision
   (nudges listed) before stage 2. Stage 1 is unaffected. *Resolved in Task 42
   (§7): the nudges/re-sites are applied and 8/8 stations pass.*
2. T13 / T00_along_t0 S(X) coverage (§6.4) — flag r⁰ there; T13's floor is a
   deployment gate (r1 issue 6).
3. The chord fan is not reached on stations that fail the bar fan (fail-fast);
   the rebase identity covers the geometry independently.
4. Pilot "no trend with angle" wording (r1 issue 5): the 3° rings run
   0.852–0.939; the k + ring profile are carried as a per-station
   normalisation nuisance (Amendment A), measured by each null.
5. `build_geometry.det_rotation` remains a second implementation (r1 issue 4):
   it is the writer of `detector_bars.csv` and cannot import the analysis
   module without a circular dependency; equality with
   `void_detection.detector_rotation` is pinned bit-equal by
   `tests/test_tilt.py:81-91`, and the rebaser uses the shared one via
   `det_rotation`+bar corners only.
6. The review's 26e6 total vs 17e6 (§6.3).
7. `tests/test_e07_r1.py` (12 tests) passes; the rebase tests take ~90 s under
   load (two mesh BVHs each).

---

## 7. Task 42 — the station nudges / re-sites applied, and the re-gate (nothing launched)

Inputs: the Task 42 PI decision (last `DECISIONS.md` entry) and §6.2. Applied to
the **simulation candidates**; real deployment positions remain the user's
on-site call. Only `check_det_tilt.py` g4checks were run (no Geant4 production,
<= 8 threads); no spec, state file or viewer file was touched.

### 7.1 Positions (original -> new; local frame = committed frame, ITM-axes x/y)

| station | original ITM (E, N) | new ITM (E, N) | delta (E, N, Up) [m] | new centre z | tunnel floor at the new point |
|---|---|---|---|---|---|
| `T00_along_t45p` | 217433.875, 721152.625 | **217433.775, 721152.525** | **−0.10, −0.10, 0.00** | 2.092006 (unchanged) | 1.733 (unchanged) |
| `T00_along_t0` | 217433.875, 721152.625 | **217433.675, 721152.575** | **−0.20, −0.05, 0.00** | 2.000 (unchanged) | 1.533 (the floor drops 0.20 m at the new x) |
| `T01_across_t45m` | 217429.807, 721150.875 | **217429.657, 721150.825** | **−0.15, −0.05, 0.00** | −0.507994 (unchanged) | −1.067 (drops 0.20 m) |
| `T06_along_t0` | 217409.513, 721139.513 | **217409.513, 721139.463** | **0.00, −0.05, +0.400** | −0.200 | −0.467 (z follows the floor) |
| `T13_along_t45m` | 217385.125, 721122.375 | **217384.825, 721122.675** | **−0.30, +0.30, −0.400** | 2.292006 -> 1.892006 | 1.533 (z follows the floor) |

The three "nudge" stations keep their z (a lateral move only); T06/T13 are
**re-sited** with `z = floor(x, y) + 0.05 + z_half(tilt)` on a 5 cm plan grid,
nearest first, orientation and tilt unchanged — exactly the PI rule. T06 moves
5 cm onto the 0.40 m-high floor step there (the original station straddled it:
164/552 bar corners were in rock); T13 moves 0.42 m onto the 0.40 m-lower floor
patch, and the tilt keeps its frame (`det_tilt_dir = −1`).

**The PI's exact nudges were extended where the *envelope* (22 cm half-size,
2 cm larger than the bars that the r1 search used) still did not clear:**

| station | PI nudge | why it was insufficient | applied |
|---|---|---|---|
| `T00_along_t0` | (−0.15, −0.05) | 4 envelope face samples still protrude through a floor facet | (−0.20, −0.05) |
| `T00_along_t45p` | (−0.05, −0.05) | bars clear, but the envelope clearance is < 1 cm (marginal on the tessellated surface) | (−0.10, −0.10) |
| `T01_across_t45m` | (0, −0.10) | 9 envelope face points up to ~3 cm inside the NE floor bump | (−0.15, −0.05) |

The criterion used (and the reason for the margin): all 552 bar corners **and**
a 9×9-per-face envelope sample set, inflated by **2 cm**, must be inside the
tunnel solid. At 1 cm inflation T00_t45p/T00_t0 and the no-margin T13
nearest point still fail; the no-margin T13 point (−0.25, +0.25) produced a
Geant4 **0-fm** overlap with the tunnel (a tangent contact), which is exactly
why a sub-cm clearance is not accepted. All moves stay below the 0.25 m siting
raster except T13 (0.42 m), which is a re-site by the PI's rule.

Original positions, new positions and the shift are stored in each station
config (`e07.position_change`, `e07.rebase_from_committed`), in
`runs/E07_stations/<s>/station.json` and `runs/E07_rebase/<s>.json` (the
rebaser now carries `position_change` through), consolidated in
`runs/E07_layouts/task42_positions.json`, and in `DATA.md`'s checksum table.

### 7.2 Gates — all pass

Rebase identity after the move: **max |ΔL| = 0.0 m** on all five changed
stations (3740 rays, tol 1e-6 m). Full g4check (one station per invocation,
merged into `runs/E07_g4check/stations.json`, per-station records in
`runs/E07_g4check/recheck/`):

| station | overlaps | bar corner fan | corner dev. | chord fan |
|---|---|---|---|---|
| `T00_along_t45p` | 95/95 | 552/552 | 2.59 µm | pass (25 rays, ≤8e-5 m) |
| `T00_along_t0` | 95/95 | 552/552 | 2.01 µm | pass (25 rays, ≤8e-5 m) |
| `T01_across_t45m` | 95/95 | 552/552 | 1.49 µm | pass (25 rays, ≤8e-5 m) |
| `T06_along_t0` | 95/95 | 552/552 | 1.80 µm | pass (25 rays, ≤9e-5 m) |
| `T13_along_t45m` | 95/95 | 552/552 | 3.03 µm | pass (26 rays, ≤9e-5 m) |

The unchanged `sw_stairs`, `T03` and `T10` records are retained: **8/8 stations
pass** (was 3/8).

### 7.3 Layout metrics with the new positions — negligible

Recomputed with the same E06 sky maps (origin = the new untilted centre; a
5–42 cm move changes the sky bin negligibly), the same above-roof ROI
(94 125 voxels) and the same 1e-5 Hz cut. The old values are reproduced exactly
by the new evaluator (F, ≥2 and δz agree with `layouts.json` to 1e-6).

| layout | F | ≥1 | ≥2 | ≥3 | stereo med | δz med | δz ≤ 2 m |
|---|---|---|---|---|---|---|---|
| (i) 2 stations | 0.094214 -> **0.094128** (−0.09 %) | 77.16 -> 77.01 % | 34.856 -> **34.856 %** (0) | – | 63.09 -> 62.95° | 2.475 -> 2.476 m | 28.24 % (0) |
| (ii) 4 untilted | 0.101781 -> **0.100948** (−0.82 %) | 62.76 -> 62.43 % | 49.848 -> **49.366 %** (−0.48 pp) | 30.72 -> 30.47 % | 47.56 -> 47.70° | 2.847 -> 2.847 m | 19.96 -> 20.05 % |
| (iii) 5 with tilt | 0.261510 -> **0.260593** (−0.35 %) | 98.23 -> 98.24 % | 85.552 -> **85.404 %** (−0.15 pp) | 47.48 -> 47.45 % | 83.17 -> 82.92° | 2.034 -> 2.040 m | 48.32 -> 48.07 % |

The (iii) shallow band (0–5 m, ≥2) is 58.13 -> **57.79 %**. Every delta is
≤ 0.01 in F and ≤ 0.5 pp in coverage; the layout ranking and the science
conclusions are unchanged. `layouts.json` still holds the E06 search positions;
`runs/E07_layouts/task42_positions.json` holds the new positions and this
old/new table.

### 7.4 E08 void anchor — moved with T00, world position unchanged

`T00_along_t45p` moved (−0.10, −0.10) m, so its anchor cfg's local void centre
moved (+0.10, +0.10) m to (−18.65, −11.40, 17.407994) and the cfg origin to
217433.775, 721152.525. World void = origin + local centre =
**(ITM 217415.125, 721141.125, 148.62)**, i.e. **Δ = 0.0 m** from Task 41
(checked numerically; `tests/test_e07_r1.py -k anchor` passes). The anchor's
selection record (`anchor.json`) is unchanged, as instructed (the same world
void; only its coordinates in the T00 frame moved).

### 7.5 Dry run — all stages pass

`E07_NULL_LAUNCH=1 E07_STAGE=2 bash scripts/run_e07.sh`: all 8 runs
`rebase pass, g4check pass`; stage 2 = 8 runs, 13e6 events, 19.6 h, 0.71 GB;
total 17e6 / 25.6 h / 0.94 GB, fits the 40 h / 20 GB cap. **DRY RUN**.
`E07_STAGE=1`: 2 runs, 4e6 events, 6.0 h, 0.22 GB, gates OK. Nothing was
launched.

### 7.6 Stage-1 launch (Task 45) — LAUNCHED

`E07_NULL_LAUNCH=1 E07_STAGE=1 E07_ALLOW_LAUNCH=1 NULL_THREADS=16 nohup bash
scripts/run_e07.sh > experiments/logs/E07_stage1_launch.log 2>&1 &` (driver
PID 1471753, 2026-12-07 18:10 UTC). Dry run first: all stage-1 gates OK (2
runs, 4e6 events, 0.22 GB; rebase committed, g4check pass, badge
S-EXTRAPOLATED). 1-min load 69.7 < 80 → 16 threads (NULL_THREADS clamp 32; S01
untouched). Runs launch sequentially from the run plan:

| tag | kind | N | seeds | PID |
|---|---|---|---|---|
| `E07_null_sw_stairs_15m_az61` | null | 2e6 | 20261206/31011 | 1471819 |
| `E07_void_anchor_sw_stairs_15m_az61` | void_anchor | 2e6 | 20261206/31011 (paired prefix) | (after the null) |

Startup verified at +90 s: sim alive (17 threads incl. master, ~14 cores),
workers running, no fatal exceptions. At 5.42 ms/event (32-thr pilot cost,
×2 at 16 threads) each run ≈ 6.0 h; stage 1 sequential ETA ≈ **2026-12-08
06:15 UTC**. Stage 2 NOT launched.

### 7.7 Stage-2 launch (Task 48) — LAUNCHED

Stage 1 was still healthy at launch time (driver 1471753, null
`E07_null_sw_stairs_15m_az61` at ~1.5e6/2e6 events after 3 h 23 m, ~4.6 h per
2e6 events at 16 threads; anchor still to run). Stage 1 was **not touched**.

Dry run (`E07_NULL_LAUNCH=1 E07_STAGE=2 NULL_THREADS=16 bash scripts/run_e07.sh`,
no `E07_ALLOW_LAUNCH`) → *gates OK for stage 2*: 8 runs, 13e6 events, 19.6 h at
32 threads, 0.71 GB. Per-station gates re-checked independently:
`runs/E07_rebase/*.json` pass for all 7 rebased stations; all 8 stations in
`runs/E07_g4check/stations.json` pass (overlaps 95/95, corner fan 552/552,
chord fan); seeds fixed in `run_plan.json`; every station badge
S-EXTRAPOLATED (a badge, not a blocker — spec Amendment A). **No station held
back.**

Threads: `uptime` 1-min load 50.3 (≥ 40; S01 has finished) → **16 threads**
(`NULL_THREADS` clamp 32). Stage 1 keeps its 16. Command:

```bash
E07_NULL_LAUNCH=1 E07_STAGE=2 E07_ALLOW_LAUNCH=1 NULL_THREADS=16 \
  nohup bash scripts/run_e07.sh > experiments/logs/E07_stage2_launch.log 2>&1 &
```

Driver PID **1751155** (2026-12-07 21:38 UTC). Runs launch sequentially from
the run plan (→ `runs/E07_<tag>/sim/rock.root`, `experiments/{configs,logs,pids}/E07_*`):

| tag | kind | N | seeds | station |
|---|---|---|---|---|
| `E07_null_T00_along_t45p` | null | 2.0e6 | 20261207/32020 | T00_along_t45p |
| `E07_void_anchor_T00_along_t45p` | void_anchor | 2.0e6 | 20261207/32020 (paired) | T00_along_t45p |
| `E07_null_T13_along_t45m` | null | 2.0e6 | 20261210/35047 | T13_along_t45m |
| `E07_null_T10_along_t45m` | null | 2.0e6 | 20261208/33029 | T10_along_t45m |
| `E07_null_T01_across_t45m` | null | 2.0e6 | 20261209/34038 | T01_across_t45m |
| `E07_null_T03_along_t0` | null | 1.0e6 | 20261212/37065 | T03_along_t0 |
| `E07_null_T06_along_t0` | null | 1.0e6 | 20261213/38074 | T06_along_t0 |
| `E07_null_T00_along_t0` | null | 1.0e6 | 20261211/36056 | T00_along_t0 |

First run PID **1751187**. Startup verified at +110 s: sim alive, 17 threads
(16 workers + master), ~13 cores, geometry + ntuples initialised, "Run 0 starts
on worker thread 9", 0 `G4Exception`/fatal lines; 45 s CPU-time delta 71 391
ticks ≈ 15.9 cores busy (all workers simulating).

ETA (UTC): 13e6 events; the plan's 19.6 h at 32 threads doubles to 39 h at 16,
while the measured stage-1 rate (~4.6 h per 2e6 events at 16 threads) gives
~30 h → **2026-12-09 ~04:00–13:00 UTC**, later if stage 1 + the other machine
load (~15 cores of python) persist. Output 0.71 GB under `runs/` (symlink to
`/data`), ≪ 50 GB.

Notes: (a) the overburden badges were not recomputed; T06/T13 moved ±0.40 m in
z (≈ ∓0.9 m.w.e.) and both remain S-EXTRAPOLATED, so no badge changes class;
(b) `T01`/`T00_t0` now stand 0.20 m above the local floor at their new x (the
floor steps down there) — a simulation-only lateral nudge; the on-site position
is the user's; (c) the anchor's `stereo`/`X` values in `anchor.json` are the
Task 41 numbers (the 0.1 m move changes them well below their uncertainties).

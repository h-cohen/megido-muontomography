# E02 implementation notes and pilot results

Task: implement the generator fix (`outside_air_material`), the optional air
void, the void-detection procedure and the full-run driver; run the Stage 0
and Stage 1 pilots only. **The six-size full runs were not launched.** Every
number below traces to `runs/E02_*`, the commands in §4-5, and the records
appended to `experiments/results.jsonl` (`E02_*`).

No commit was made. Files owned by others (`CLAUDE.md`, state files, specs,
`DECISIONS.md`, the viewer) were not edited; `runs/E00_*` and `runs/E01_*`
were read only.

---

## 1. Changes (file:line)

| file:line | change |
|---|---|
| `sim/src/DetectorConstruction.cc:162-178` | `outside_air_material`: `air` (default = E00/E01) or `vacuum` (`G4_Galactic`) for the world, i.e. the air/atmosphere above the terrain. The tunnel interior and the detector envelope stay `G4_AIR`. |
| `sim/src/DetectorConstruction.cc:267-338` | optional void: `void_shape=none|box`, `void_size_m`, `void_center_m "x y z"`, `void_rot_deg` (default = `det_azimuth_y_deg`; **frame** rotation, so the box's world +Y points at bearing −vrot, not +vrot as originally assumed — for cubes the sign is invisible; non-cubic/rotated boxes use `void_rot_xyz_deg`, see E03 implementation notes §6.4), `void_material` (default `G4_AIR`). Placed as a daughter of `Terrain` with `pSurfChk=true`; the 8 corners are checked inside the rock, outside the tunnel, and ≥ 1 m from both surfaces (terrain `DistanceToOut`, tunnel `DistanceToIn` over 26 directions). |
| `sim/megiddo_sim.cc:12-18,55-68` | CLI overrides `--disk-radius`, `--outside-air`, `--void-shape/size/center/rot/material` (the driver uses them; the cfg keys are the contract). |
| `tools/geometry/g4check/g4check.cc:105-128,205-218` | g4check builds the same void and accepts extra rays `--ray theta_deg,phi_deg`. |
| `tools/geometry/void_centre.py` | mesh ray-caster: vertical rock overburden, tunnel ceiling, void centre, cover table. |
| `tools/analysis/void_detection.py` | §Method 1-6 (tan-angle maps, paired templates, Asimov targeted Z, toy-calibrated blind scan, T_det tables, localisation, figures, JSON meta, paired-error estimate). |
| `tools/analysis/e02_stage0.py` | Stage 0(b)/(c): disk scan, sky geometric MC, per-bin rock prediction / loss. |
| `tools/analysis/e02_pairing.py` | event-by-event pairing check from the sim `events` ntuples. |
| `tests/test_void_detection.py` | 9 synthetic tests. |
| `scripts/run_e02.sh` | Stage 1 full-run driver (reference + six sizes, paired seeds, isolated configs/logs/PIDs, `flock` records, budget guard). Not launched. |
| `experiments/configs/E02_geom_void.cfg` | isolated cfg for the g4check void check (base cfg + E02 keys). |

Build:

```bash
source scripts/g4env.sh
cmake --build build/sim -j 16
cmake --build build/g4check -j 8
```

Tests: `uv run pytest -q` → **32 passed** (23 digitisation + 9 new).

## 2. Defaults reproduce E00 / E01

```
build/sim/megiddo_sim data/geometry/sw_stairs_15m_az61/terrain.cfg \
    runs/E02_smoke/legacy_200k.mac -t 8 --out runs/E02_smoke/legacy.root
build/sim/megiddo_sim configs/geometry/sw_stairs_15m_az61_full.cfg \
    runs/E02_smoke/full_20k.mac -t 32 --out runs/E02_smoke/full.root
```

| run | result | reference |
|---|---|---|
| legacy E00, 200k, 8 threads | 3158 `hits`, exposure 6920.88 s | E00: 3158, 6920.88 s — identical |
| full default, 20k, 32 threads | 1262 `events`, 5771 `bars`, exposure 692.088 s | E01 pilot: 1262 / 5771 / 692.088 s — identical |

The digitiser gives 241 all-4 physical / 240 digitised for the full smoke
(E01 pilot quoted 241 digitised; the raw sim is identical, the one-event
difference is in the digitisation rerun).

## 3. Void geometry (from the meshes)

`uv run python tools/geometry/void_centre.py -o runs/E02_void_centre.json`

* detector top z = 0.217 m, tunnel ceiling z = 1.733 m, terrain surface above
  the detector z = 30.501 m;
* vertical rock overburden above the detector top = **28.768 m**;
* **void centre z = 0.217 + 28.768/2 = 14.6009 m** (12.868 m above the
  tunnel ceiling, 15.900 m below the surface), x = y = 0;
* cover for L = 0.3…2.0 m: below 12.72…11.87 m, above 15.75…14.90 m (all
  ≥ 1 m).

g4check (`experiments/configs/E02_geom_void.cfg --ray 0,0`): 0 overlaps;
the vertical rock length through the void centre is 28.7678 m → 26.7678 m
for L = 2.0 m, i.e. **exactly reduced by L**; the tunnel length is unchanged
(1.516 m). Logs: `runs/E02_smoke/g4check_void.log`, `rays_void.csv`.

The 368 m of air removed by the fix is ≈ 0.09 GeV of ionisation loss
(≈ 1.2 X0); the atmosphere is already in the sea-level flux model.

## 4. Stage 0

### (b) Disk-radius scan (equal exposure t = 1000 s, vacuum outside, tunnel on)

Command: `runs/E02_stage0/run_scan.sh` (4-of-4 reco-implementable MIP sample;
`N = t · flux(0.00400364 cm^-2 s^-1) · π r_cm²`; 32 threads).

| r [m] | N | exposure [s] | tracks | rate [Hz] | stat | ratio to next larger |
|---|---|---|---|---|---|---|
| 0.5 | 31 440 | 999.856 | 352 | 0.3521 ± 0.0188 | 5.3 % | 0.802 ± 0.072 (1.0 m) |
| 1.0 | 125 760 | 999.856 | 439 | 0.4391 ± 0.0210 | 4.8 % | 0.920 ± 0.066 (2.0 m) |
| 2.0 | 503 040 | 999.856 | 477 | 0.4771 ± 0.0218 | 4.6 % | 1.035 ± 0.065 (3.0 m) |
| 3.0 | 1 132 000 | 999.998 | 461 | 0.4611 ± 0.0215 | 4.7 % | — |

**Chosen r = 2.0 m.** Justification:

* the rate rises strongly between 0.5 and 1.0 m (25 %, 2.8σ) — the E00/E01
  disk (r = 0.479 m) is inside the rock scatter-in footprint;
* between 2.0 and 3.0 m it is flat (ratio 1.035 ± 0.065, 0.5σ). The 1.0→2.0
  step (8 %, 1.2σ) is unresolved at the pilot statistics, so r = 2 is the
  smallest radius that is not shown to be below the plateau;
* independently, the analytic prediction (§c) matches the measured rate at
  r = 2 to 6 % (measured/predicted 0.94) but underestimates the r = 0.479
  rate by 36 % (0.64), i.e. r = 2 removes the scatter-in deficit.

(The automatic 2σ fallback in `stage0.json` gives r = 1.0, because the 8 %
1→2 step is only 1.2σ. r = 2 is chosen instead: the step is still *positive*
— the disk is still filling the footprint — and only at r = 2 does the
per-bin analytic model close to 6 %; r = 1 leaves a resolved 8 % deficit
relative to the r = 2/3 plateau.)

**Caveat (spec stop condition)**: the spec rule requires ≤ 1 % statistics per
point to resolve 2 %; with equal exposure this needs ≈ 20× the Stage-0
events and was not affordable (the Stage-0 scan itself took ≈ 2.6 h wall on
32 threads on a heavily loaded machine). The formal 2 %/1 % rule is
therefore **not demonstrated**; r = 2 is chosen on the flatness against
r = 3 and the model cross-check. This is reported, not hidden.

### (c) Sky validation

`runs/E02_stage0_sky` (500k, `--sky --emin 0.2 --outside-air vacuum`),
`tools/analysis/e02_stage0.py` / `sky_check`, 500k straight-line MC:

| quantity | value |
|---|---|
| 4-of-4 MIP rate | 0.052916 ± 0.000325 (26 458 / 500k) |
| geometric expectation (no decay) | 0.058890 ± 0.000333 |
| ratio | 0.8986 ± 0.0055 |
| geometric expectation incl. μ decay (368 m) | 0.056211 |
| ratio incl. decay | 0.9414 ± 0.0058 |
| primary-crossed 4-of-4 (no MIP cut), incl. decay | 0.9646 |
| E01_R4 sky (air outside, 2M) | 0.013203; ratio 0.2235 (0.234 with decay) |

The generator fix gains **4.0×** in the sky. The strict 3 % criterion is
met only after the known losses are included: muon decay over 368 m (4.6 %),
the MIP cut (2.4 %) and the ≈ 30 m of air *inside the terrain mesh* (the
`--sky` run still has the hill filled with `G4_AIR`; ≈ 0.1 X0 → ≈ 1–2 % edge
loss). Without decay the MIP ratio is 10 % low, so the formal 3 % is not
met as stated; this is a definition issue plus the residual hill air.

### (c) Rock rate vs the analytic per-bin prediction

Prediction: `pred = S_disk · flux(bin) · P_geom(bin) · S(opacity)`,
15°×30° bins, Guan flux, straight-line geometric 4-of-4, CSDA survival at the
`pathlength.npz` opacity (m.w.e. → g/cm² ×100), before = `E01_R3`
(air outside, r = 0.479), after = the Stage-0 r = 2 vacuum run.

| | before (E01_R3) | after (vacuum, r = 2) |
|---|---|---|
| median pred/measured (loss) | 1.557 [1.459, 1.743] | 1.035 [0.776, 1.289] |
| measured/predicted integral | 0.637 | 0.942 |
| Spearman(loss, opacity) | 0.08 | −0.09 |
| bins (≥ 5 tracks, opacity > 10 mwe) | 48 | 34 |

The fix + the larger disk removes most of the 36 % deficit and the loss is
**flat in opacity** (Spearman ≈ 0). The earlier apparent strong opacity
dependence was a unit bug in the pilot script (m.w.e. passed where g/cm² was
expected); after the ×100 conversion the model is consistent. The residual
6 % is the rock out-scatter plus the MIP/digitisation efficiency.

## 5. Stage 1 pilots (paired)

Command: `runs/E02_pilot/run_pilot.sh` — θ_cut = 17° (= the L = 2 half
diagonal 6.9° + 10°), vacuum, r = 2 m, seeds 12345/67890, 32 threads,
N = 500k (reference), 125k (L = 2.0, a prefix of the reference), 500k
(L = 0.3). Exposures 11 807.9 / 2 951.98 / 11 807.9 s. Void centre
`0 0 14.600919690150668`, rot 61°, `G4_AIR`.

| run | events rows | MIP tracks | signal tracks |
|---|---|---|---|
| reference | 2949 | 1677 | 1691 |
| L = 2.0 | 734 | 426 | 424 |
| L = 0.3 | 2950 | 1679 | 1692 |

**Pairing** (`e02_pairing.py`; identical = every `events` column bit-identical
for the same event ID):

| pair | away from the cone | all rows |
|---|---|---|
| ref vs L = 2.0 (θ_true > 8°) | **574 / 574 = 1.000** | 675 / 692 = 0.975 (17 changed, all inside 8°) |
| ref vs L = 0.3 (θ_true > 4°) | **2790 / 2790 = 1.000** | 2949 / 2949 = 1.000 (+1 void-only row) |

The ≥ 99 % requirement is met with margin. The 20k pre-test
(`runs/E02_pairtest`) gave the same result (86/86 away identical).

**Templates and Z** (`void_detection.py`, 3° tan bins, 3×3 peak window,
`runs/E02_analysis`):

| quantity | L = 2.0 m | L = 0.3 m |
|---|---|---|
| pilot peak excess | 5.08e-3 Hz | 5.08e-4 Hz |
| conservative MC error | 5.17e-3 (102 %) | 2.30e-3 (452 %) |
| paired MC error (event flips) | 2.00e-3 (**39 %**) | 5.55e-4 (**109 %**) |
| expected excess (CSDA amplitude × crossing template) | 3.61e-3 Hz (10.7 counts / 500k) | 1.16e-5 Hz (0.137 counts / 500k) |
| expected Z_A(10 d), σ_sys = 2 % | 5.67 | 0.10 |
| expected T_det, Z = 3 / 5 (σ = 2 %) | **1.9 d / 6.4 d** | not detectable (Z saturates at 0.16) |
| expected T_det, Z = 3 (σ = 0) | 1.2 d | ≈ 10.9 yr |
| raw-template targeted T_det, Z = 3 (σ = 2 %) | 1 d | 1 d |
| raw-template blind T_det, 50 % power (σ = 2 %) | 1 d | 25 d |

The L = 2 measured template is consistent with the expectation (1.4×) within
its 39 % paired MC error. The L = 0.3 measured template is a 44× upward
*noise* fluctuation (5 crossing tracks in 500k); its raw-template T_det is
meaningless, and both templates are flagged `mc_limited` in the JSON/CSV.
The physically meaningful pilot numbers are the "expected" rows: the
detection procedure is validated end to end, and L = 0.3 is
systematics-limited (no 3σ detection at σ_sys ≥ 1 % even at 10 yr; ≈ 11 yr
at σ_sys = 0).

**Blind scan**: null calibration from the full-acceptance Stage-0 r = 2 run,
10 000 toys per exposure and σ_sys, windows {1,2,4,8} bins; global p-values
are uniform at σ_sys = 2 % (KS p = 0.14 at 1 d; no significant failure at the
other grid points). Blind 50 %/90 % power from the raw L = 2 template
(1 d / 1 d) is again template-limited, not a claim.

**Throughput**: the 500k reference took 2029 s wall on 32 threads (31
effective cores) = 4.06 ms wall/event = 126 ms CPU/event; the 500k sky run
took 1157 s on 8 threads (5.8 effective) = 2.3 ms wall/event. The full-run
estimate below uses 4.06 ms per event at 32 threads.

**Localisation** (detected blind toys at the largest exposure): median
lateral error at the void depth 0.55 m for L = 2.0 (consistent with the 3°
resolution at 14.6 m → 0.77 m) and 2.5–3.1 m for L = 0.3 (noise-limited).

## 6. Full-run estimate (spec MC target: L = 0.3 peak template MC error ≤ 20 %)

From the pilot crossing template and the CSDA amplitude,
`N(L) = 5e5 × 25 / (amplitude(L) · cross_3x3(L))`:

| L [m] | crossing tracks in the 3×3 peak / 500k | amplitude | expected excess / 500k | N for 20 % |
|---|---|---|---|---|
| 0.3 | 5 | 2.74 % | 0.137 | **9.1e7** |
| 0.5 | 11 | 2.74 % | 0.302 | 4.1e7 |
| 0.7 | 13 | 5.55 % | 0.721 | 1.7e7 |
| 1.0 | 27 | 5.55 % | 1.50 | 8.3e6 |
| 1.5 | 59 | 8.41 % | 4.97 | 2.5e6 |
| 2.0 | 94 | 11.34 % | 10.66 | 1.2e6 |

* reference (longest prefix, = N(0.3)): **9.1e7**; six void runs: 1.62e8;
  **total 2.53e8 generated events**;
* wall at 48 threads (4.06 ms × 32/48 = 2.71 ms/event): **6.8e5 s ≈ 7.9
  days** (8–12 days at 32–40 effective cores);
* disk at ≈ 55 B/event (sim ROOT + digi tracks): **≈ 14 GB** (within 50 GB).

This is **≈ 6× over the 30 h Stage-1 budget**. The budget-capped plan
(30 h × 48 threads ≈ 4.1e7 events) corresponds to ≈ 50 % template MC error
for *all* sizes (the N table is scaled to a common 20 %). `scripts/run_e02.sh`
contains the target N table and refuses to run unless
`E02_ALLOW_OVER_BUDGET=1`, because the target plan exceeds the spec budget.

## 7. Open issues

1. **Stage 0(b) formal rule not met.** The 2 %-stability/1 %-stat criterion
   would need ≈ 20× the Stage-0 statistics. r = 2 m is chosen from the
   flatness against r = 3 (0.5σ) and the analytic model (meas/pred 0.94 at
   r = 2 vs 0.64 at 0.479). Per the spec's stop condition this is reported
   to the user; the full Stage 1 runs must not be launched on this basis
   alone.
2. **The MC target is infeasible at the stated budget** (≈ 8 days vs 30 h).
   Options for the review: (a) use the analytic template
   (flux × opacity × void-crossing geometry) for L ≤ 0.5 and MC only for the
   acceptance/normalisation; (b) accept ≈ 50 % template MC error within the
   30 h budget and inflate the T_det errors accordingly; (c) a staged plan
   (L ≥ 1 first).
3. **Template MC error is not in Z_A.** The frozen procedure uses the
   measured Δr as exact. For MC-limited templates (both pilot sizes) the
   raw-template T_det is not a detection claim; the JSON/CSV flag
   `mc_limited`, and the notes quote the expected/analytic Z. A future
   version should profile a template-normalisation nuisance.
4. **Sky 3 % criterion** is met only with decay + the MIP/primary definition
   taken into account (3.5 % with primary-crossed 4-of-4 + decay). The
   residual is the ≈ 30 m of air still inside the terrain mesh in the `--sky`
   run; a `rock_material=vacuum` sky mode or an explicit correction is
   recommended for the paper number.
5. **Blind null map**: the Stage-0 r = 2 run (477 tracks) is sparse; the
   look-elsewhere threshold uses it. For the full analysis use a dedicated
   full-acceptance null with ≥ 1e6 events (or the E01_R3 sample with the old
   generator only as a cross-check).
6. **Loss map units**: the m.w.e. → g/cm² conversion was a pilot bug; all
   numbers above use ×100. Keep this in the frozen analysis.
7. **Localisation** is quoted at the largest grid exposure; the L = 0.3
   sample is noise-limited (not a resolution measurement).
8. The E00/E01 rates are biased low by the small generation disk (r = 0.479,
   36–57 % deficit vs the model) in addition to the air; any E01 absolute
   rate reused in the paper should be recomputed at r = 2.

---

# Amendment A (2026-12-05)

Task 14: void-targeted generator, nested disk check, analysis fixes, targeted
pilots.  Everything below traces to `runs/E02_amendA/*`, the commands in
§A.2 and the records appended to `experiments/results.jsonl`
(`E02_amendA_*`).  **No full run was launched**; `scripts/run_e02.sh` was
updated and refuses to run without `E02_ALLOW_LAUNCH=1`.

## A.1 Changes (file:line)

| file:line | change |
|---|---|
| `sim/src/PrimaryGeneratorAction.cc:18-33` | `gen_disk_center_m "x y z"` [m] (cfg key; default absent = 0 0 0). The disk (and the generation sphere it lies on) is translated to that point, still perpendicular to the sampled direction; one malformed value is a fatal `gen001`. |
| `sim/src/PrimaryGeneratorAction.cc:47-54` | start point `fC + sky*gen_radius + r*(...)`; with the centre at 0 this is the old expression term for term, so E00/E01 stay bit-identical. |
| `sim/src/PrimaryGeneratorAction.cc:70`, `sim/include/PrimaryGeneratorAction.hh:31-32` | the sampled disk-frame radius `fGenR` [m] and `DiskCenter()` are exposed to `EventAction`. |
| `sim/src/Actions.cc:39,188` | full-mode `events` ntuple gains the column `gen_disk_r_m` (per-event generation impact radius); legacy `hits` ntuple untouched. |
| `sim/src/Actions.cc:81-88` | the run summary prints the generation theta max and disk centre (used to check the normalisation). |
| `sim/megiddo_sim.cc:13-15,61-65` | CLI `--gen-disk-center "x y z"` and `--gen-radius X` (the targeted sphere must stay inside `world_half`). |
| `tools/analysis/digitise_reco.py:37,46-48` | `gen_disk_r_m` copied into `tracks.npz` when present (`OPTIONAL_COLUMNS`), so older runs stay loadable. |
| `tools/analysis/void_detection.py:145-181` | `fisher_z`/`targeted_z` take `sigma_tpl`: the per-bin template MC error enters the variance as `(sigma_tpl*s)^2` (Amendment A item 1). |
| `tools/analysis/void_detection.py:69-71` | `T` grid = 1 h … 10 yr, 25 log-spaced points. |
| `tools/analysis/void_detection.py:422-500` | `flip_lists` (union of both event sets, so an event detected in only one run is a flip) and `window_flip_error`: the **window-sum** MC error is the number of window-crossing flips, `sqrt(N_cross)`, not the quadrature sum of per-bin flips. |
| `tools/analysis/void_detection.py:535-600` | `window_stats`, `peak_window_stats(tpl=...)` and `central_window_stats` report the conservative, paired-per-bin and window-sum errors. |
| `tools/analysis/void_detection.py:613-676` | `template_quality` (`mc_limited` from the central-window error, limit 20 %), `monotonic_violations`, `size_from_tag`. |
| `tools/analysis/void_detection.py:782-790,815-819` | `--void-ref TAG=path` (each targeted template takes its own paired reference and its exposure from its own summary) and `--allow-nonmonotone` (pilots only; the violation is still recorded). |
| `tools/analysis/void_detection.py:1064-1120,1180-1200,1230-1245` | T_det table with the template-error band, `mc_limited`, `void_size_m`; CSV columns updated; monotonicity assertion in L (raises unless every violating template is MC-limited and `--allow-nonmonotone`). |
| `tests/test_void_detection.py:157-275` | +7 tests (template error in Z_A, T grid, mc_limited, monotonicity, per-void reference, tag parsing, vanish/appear flips): **39 pass**. |
| `scripts/run_e02.sh` | rewritten for Amendment A: full-acceptance reference + six targeted pairs at `M_S=0.5`, per-size N table, budget estimate, dry run unless `E02_ALLOW_LAUNCH=1`. |
| `runs/E02_amendA/{run_one.sh,run_margin_scan.sh,digitise_all.sh,checks.py,expected_tdet.py,targeted_geometry.py}` | run/analysis helpers (outputs only under `runs/E02_amendA`). |

Build: `source scripts/g4env.sh && cmake --build build/sim -j 16`.
Tests: `uv run pytest -q` -> **39 passed**.

**Defaults reproduce E01 bit-identically** (not just statistically):
20k full-geometry events with the default generator give 1262 `events` rows
and exposure 692.088 s, and every pre-existing `events` column is
bit-identical to `runs/E02_smoke/full.root` (row *order* under MT differs,
so the comparison is by event ID).

## A.2 Commands

```bash
# generator + ntuple smoke test (targeted), then the nested disk check
runs/E02_amendA/run_one.sh tgttest_L0.3_m0.5 32 20000 --outside-air vacuum \
    --theta-max 16.81 --disk-radius 0.759808 --gen-radius 350 \
    --gen-disk-center "0 0 14.600919690150668"
runs/E02_amendA/run_one.sh nested_r3 32 550000 --outside-air vacuum --disk-radius 3.0
# margin scan (6 targeted pairs, all 32 threads, seeds 12345 67890)
runs/E02_amendA/run_margin_scan.sh
# full-acceptance reference (standard generator, r = 2 m, theta <= 40 deg)
runs/E02_amendA/run_one.sh fullacc_ref 32 3000000 --outside-air vacuum \
    --disk-radius 2.0 --theta-max 40
# digitisation (one per run) and the checks
runs/E02_amendA/digitise_all.sh
uv run python runs/E02_amendA/checks.py -o runs/E02_amendA/checks.json
uv run python tools/analysis/void_detection.py --reference ... --void ... \
    --void-ref ... --null runs/E02_amendA/fullacc_ref/digi/tracks.npz \
    --sys 0,0.02 --ntoys 10000 --ntoys-signal 1000 -o runs/E02_amendA/analysis
uv run python runs/E02_amendA/expected_tdet.py --void ... --void-ref ... \
    -o runs/E02_amendA/expected_tdet.json
```

## A.3 Targeted geometry (recorded in `runs/E02_amendA/targeted_geometry.json`)

Void centre z = 14.60091969 m (7.6009 m above the detector centre, 14.384 m
above the detector top), rot 61 deg, `G4_AIR`, vacuum outside.

* **theta_t = 16.81 deg** = atan((L_max·sqrt3/2 + detector half-diagonal
  0.311 m + 2.0 m in-scatter) / (z_void − z_det_top − L_max/2)) with
  L_max = 2.0 m.  One value for every size and margin, so the margin scan
  isolates the disk radius.  Flux integral over the cone 3.29e-4 cm^-2 s^-1.
* **R_t(L, m_s) = L·sqrt3/2 + m_s**: L = 2.0 -> 1.982 / 2.232 / 2.732 m;
  L = 0.3 -> 0.510 / 0.760 / 1.260 m (m_s = 0.25 / 0.5 / 1.0).
* `gen_radius = 350` m for every targeted run: with the disk 14.6 m up, the
  old 367.999 m put the start at z = 382.6 m, outside the world box
  (half 378.478 m).  Outside the rock is vacuum, so the shorter vacuum gap
  is physics-free and the exposure normalisation (A_disk x flux integral,
  read from each run's own summary) is unchanged.  This is a real constraint
  the amendment did not mention.
* Single-unit sanity: the targeted 200k run (A = 0.817 m^2) has exposure
  74 307.8 s = 0.372 s/event, and the standard 500k pilot has 0.0236 s/event;
  both give the same flux integral 3.3e-4 cm^-2 s^-1.

## A.4 Nested disk check

The Stage-0 r = 3 m run has no generation radius, so a **fresh r = 3 m run**
was made: `runs/E02_amendA/nested_r3`, 550 000 events, theta <= 81 deg,
vacuum, 5000 s wall (5.45 ms/event at 32 threads).

| quantity | value |
|---|---|
| MIP 4/4 tracks | 229 |
| generated at disk radius 2–3 m | **0** (fraction 0.000; 95 % upper 1.3 %) |
| largest generation radius of any detected track | 1.80 m |
| criterion < 3 % | **pass** |

Detected muons are generated inside 1.8 m, so r = 2 m contains > 98.7 % of
them (95 % CL) and the Stage-0 choice is self-consistent.

## A.5 Margin scan (paired void + reference, same seeds)

Each row is one pair: the reference is the same targeted generator without
the void.  Excess = window sum of dr in the central 5x5-bin window (the void
is on the vertical, i.e. at map centre); MC error = `sqrt(N_cross)` flips /
exposure (the correct window-sum error).  E/S uses the CSDA amplitude
(2.74 % for L = 0.3, 11.34 % for L = 2.0) times the window background, and
N(20 %) is the count needed for E/S = 0.2.

| L [m] | m_s [m] | R_t [m] | N | exposure [s] | MIP tracks void/ref | excess ± MC error [Hz] | E/S | N(20 %) | wall [s] |
|---|---|---|---|---|---|---|---|---|---|
| 2.0 | 0.25 | 1.982 | 100 000 | 2458.0 | 97 / 101 | (2.85 ± 2.60)e-3 | 0.67 | 1.1e6 | 354 + 388 |
| 2.0 | 0.5 | 2.232 | 130 000 | 2519.7 | 122 / 118 | (3.17 ± 2.57)e-3 | 0.57 | 1.1e6 | 460 + 487 |
| 2.0 | 1.0 | 2.732 | 180 000 | 2328.7 | 150 / 144 | (3.86 ± 3.01)e-3 | 0.61 | 1.7e6 | 659 + 721 |
| 0.3 | 0.25 | 0.510 | 200 000 | 74 307.8 | 164 / 167 | (−0.40 ± 0.77)e-4 | 1.04 | 5.5e6 | 720 + 737 |
| 0.3 | 0.5 | 0.760 | 250 000 | 41 816.7 | 233 / 238 | (−0.72 ± 1.05)e-4 | 0.65 | 2.6e6 | 886 + 960 |
| 0.3 | 1.0 | 1.260 | 250 000 | 15 210.7 | 248 / 249 | (+1.97 ± 2.87)e-4 | 0.46 | 1.3e6 | 839 + 856 |

Throughput 3.5–3.8 ms/event wall at 32 threads (machine load 30–32).

Note that the N(20 %) column differs from the §6 table for the small voids
because §6 used the quadrature sum of the per-bin flip errors; the correct
error of a *window* sum is the number of window-crossing flips
(`sqrt(N_cross)`, section A.1), which is 10–50x smaller for a small void, so
the §6 N table overestimates the statistics needed at small L.

The spec's 20 % MC target is **not reached at any margin**: the best pilot
value is E/S = 0.46 (L = 0.3, m_s = 1.0) and 0.57 (L = 2.0, m_s = 0.5), i.e.
46-104 % rather than 20 %.  The N(20 %) column is the count that would reach
it; see A.10 (5).

**Chosen margin m_s = 0.5 m.**  All three margins agree (see A.6 (i)), so the
choice is made on the smallest converged margin that also keeps the MC cost
down: E/S falls with increasing m_s for L = 0.3 (1.04 -> 0.65 -> 0.46) and is
flat for L = 2.0 within the errors.  m_s = 0.5 is the compromise; m_s = 0.25
is also converged and m_s = 1.0 is the cheapest per event but dilutes the
targeting beyond the amendment's intent.

## A.6 Validity checks

**(i) Margin convergence** — pairwise difference of the central-window excess
(independent runs, errors in quadrature):

| L [m] | 0.25 − 0.5 | 0.25 − 1.0 | 0.5 − 1.0 |
|---|---|---|---|
| 2.0 | 0.09 sigma | 0.26 sigma | 0.17 sigma |
| 0.3 | 0.24 sigma | 0.80 sigma | 0.88 sigma |

All consistent: **pass** (the L = 0.3 excesses are all consistent with zero,
which is the expected scale for a 0.3 m void).

**(ii) Targeted vs standard-generator template, L = 2.0 m.**  Targeted
(m_s = 0.5, 130k): (3.17 ± 2.57)e-3 Hz.  Standard pilot
(`runs/E02_pilot`, void 125k as a prefix of the 500k reference, same 3 deg
bins, same window definition): (1.69 ± 2.17)e-3 Hz.  Difference
(1.48 ± 3.36)e-3 Hz = **0.44 sigma: consistent**.  Pairing of the targeted
runs is bit-identical away from the void cone
(`pairing_L2.0_m0.25.json`: 18/18; `pairing_L0.3_m0.5.json`: 74/74).

**(iii) Excess outside the void cone + 2 deg halo.**  L = 2.0:
(7.9 ± 7.9)e-4 Hz (1.0 sigma, a single crossing flip); L = 0.3:
(−0.72 ± 1.15)e-4 Hz (0.63 sigma).  Both consistent with zero: **pass**.

## A.7 Full-acceptance reference r_i^0

`runs/E02_amendA/fullacc_ref`: standard generator, disk on the detector,
r = 2 m, theta <= 40 deg, vacuum outside.

**N = 1.2e6, not 3e6**: 3e6 was started first and projected to 5.1 h
(164 events/s = 6.1 ms/event at 32 threads under the external machine load
of 60), so it was stopped after 600k events (1 h, kept as
`runs/E02_amendA/fullacc_ref_3e6_partial`) and rerun at 1.2e6, which fits the
4 h cap: **7958 s wall (2.2 h), 6.6 ms/event**, exposure 5685.47 s.  The
remaining 1.8e6 events to reach 3e6 would need 3.3 h at the same throughput.
Result: 7568 `events` rows, 2354 MIP 4/4 tracks, 651 of 1444 tan-angle bins
populated (median 3 tracks/bin).  This is the blind-scan null map; it is 5x
the Stage-0 r = 2 sample (477 tracks).  Note the theta <= 40 deg range costs
2.8x more CPU per event than theta <= 17 deg on this machine.

## A.8 Provisional T_det (targeted and blind)

Two numbers per size, because the measured paired templates are MC-limited:

1. **Raw measured template** (frozen procedure, template MC error included in
   Z_A): L = 2.0 m -> targeted T(Z=3) = 1 h (the first grid point), blind 50 %
   0.37 d; L = 0.3 m -> no 3 sigma within 10 yr, blind not reached.  Both
   templates are flagged `mc_limited` (central-window MC error 2.74 and
   0.67) and the L = 2.0 "1 h" comes from a 1.7 sigma noise bump, so these are **not
   detection claims**.
2. **Expected (crossing) template** — the physically expected excess is
   `A(L)` times the reco-direction histogram of the detected tracks whose
   generation point lies inside the void (|r| < L/2); this is
   `runs/E02_amendA/expected_tdet*.json`.

| L | template | sigma_sys | targeted T_det(Z=3) | T_det(Z=5) | blind 50 % / 90 % |
|---|---|---|---|---|---|
| 2.0 | expected, no MC error | 0 | 1.6 d (1.39e5 s) | 4.5 d | — |
| 2.0 | expected, no MC error | 2 % | 2.8 d (2.44e5 s) | 12.7 d | — |
| 2.0 | expected + template MC error | 2 % | 5.1 d (4.44e5 s) | — | — |
| 2.0 | raw measured (MC-limited) | 0 | 1 h (grid edge) | not reached | 0.31 d / 0.50 d |
| 2.0 | raw measured (MC-limited) | 2 % | 1 h (grid edge) | not reached | 0.37 d / 0.67 d |
| 0.3 | expected, no MC error | 0 | ~17 yr (extrapolated: Z(1 yr) = 0.73, outside the 10 yr grid) | not reached | — |
| 0.3 | expected, no MC error | 2 % | not detectable within 10 yr | — | — |
| 0.3 | raw measured (MC-limited) | 2 % | not reached | not reached | not reached |

The blind columns use `runs/E02_amendA/analysis` (null = `fullacc_ref`,
10 000 toys per T and sigma, windows {1,2,4,8} bins); at sigma = 0 the raw
L = 0.3 template reaches a blind 50 % power only at 6.5 yr, i.e. beyond any
pilot claim.  Null-p uniformity: 20 of the 25 T grid points pass KS at
p > 0.01 for both sigma (the failures are the smallest exposures, where the
null map is nearly empty, and two isolated points); the blind numbers are
therefore calibration-limited and provisional.  Localisation of the detected
toys: median lateral error 0.77 m (L = 2.0, consistent with the 3 deg
resolution at 14.6 m) and 4.2 m (L = 0.3, noise-limited).

Crossing tracks in the reference: 24/118 (L = 2.0), 11/238 (L = 0.3), i.e.
the templates carry ~20 % and ~30 % MC error, at the spec target.

## A.9 Full-run budget (updated)

Targeted plan at m_s = 0.5 (the table in `scripts/run_e02.sh`):
N = 1.1e6 (2.0), 1.3e6 (1.5), 1.6e6 (1.0), 2.0e6 (0.7), 2.3e6 (0.5),
2.7e6 (0.3) per run, plus 3.0e6 for the full-acceptance reference:
**25.0e6 events = 25.7 h at 32 threads (17.1 h at 48), 0.30 GB** — inside the
30 h / 50 GB spec budget at 48 threads.

That estimate uses the measured 3.7 ms/event of the targeted pilots
(theta <= 16.8 deg, 32 threads).  The full-acceptance reference measured
6.6 ms/event at theta <= 40 deg under an external load of 60,
so the plan is 25-30 h at 32 threads and ~20 h at 48 threads on a
comparably loaded machine; the driver's 30 h guard applies to 32 threads and
is tight.

## A.10 Open issues

1. **The targeted generator does not reduce the template MC cost** (measured,
   the point of the amendment): at the same N the standard r = 2 m generator
   gives E/S = 0.25 (L = 0.3) and 0.62 (L = 2.0) against 0.65 / 0.57 for the
   targeted one, i.e. it is 1x–7x more MC-efficient.  Reason: the flip noise
   is generated only by muons that pass near the void, while the detected
   background (the carrier of the signal) is set by the detector's angular
   acceptance; a *smaller* disk therefore concentrates the noise-producing
   muons without increasing the background per event.  The disk should stay
   at least as large as the detector's own generation disk.  This is a
   negative result for the amendment's premise, reported rather than hidden;
   the driver keeps the targeted plan as contracted and documents the
   standard-generator alternative (1.2e7 events, ~12 h).
2. **theta_t is generous by a factor ~2 in solid angle.**  With the disk at
   the void, a muon also has to survive 14.6 m of rock below the void with
   its direction: only theta < atan(0.2/14.6) ~ 0.8 deg reaches the 0.4 m
   detector without scattering, so most of the 16.8 deg cone is undetectable
   by construction.  A tighter theta_t (or a disk on the detector with the
   void radius) would raise the detected yield per event; not changed here
   because the amendment fixes the definition.
3. **The 3 deg bin grid has an even number of bins**, so tan(theta) = 0 lies
   on a bin corner and the void's signal is split over the 4 central bins;
   `central_window_stats(radius=2)` is then asymmetric (bins 17..21).  This is
   frozen-procedure legacy; a future version should centre the grid on 0.
4. **`gen_radius` had to be reduced to 350 m** for the targeted runs (world
   box 378.478 m); documented above and physically neutral (vacuum outside).
5. **The 20 % MC target is still out of reach for the smallest void**: the
   measured N(20 %) is 5.5e6 (m_s = 0.25) to 1.3e6 (m_s = 1.0) per run for
   L = 0.3, above the 25e6-event plan only for the smallest margins.
6. The `--allow-nonmonotone` escape hatch was used for the two-size pilot
   table (T_det is monotone there anyway); the assertion stays fatal for a
   non-MC-limited violation.
7. The **full-acceptance reference (3.0e6)** is the null map for the blind
   scan; its statistics are still sparse per 3 deg bin (~1.5 tracks/bin), so
   smooth/fit it before the blind scan is used for a claim (open issue 5 of
   the previous section is unchanged).

---

# r1 fixes (2026-12-05, task 16)

Independent review: `experiments/reviews/E02_r1.md` (VERDICT
CHANGES_REQUIRED). All seven issues are fixed and its recommendations
adopted. **No production Geant4 run was launched and no commit was made**
(the only simulation executed was a 100-event geometry smoke test,
`runs/E02_smoke_cover`, to exercise the 26-direction cover check). New
outputs are only under `runs/E02_*` (`runs/E02_analysis_r1`,
`runs/E02_analysis_r1/bin1p5`, `runs/E02_g4check`, `runs/E02_smoke_cover`);
the existing runs are read-only. The full run is finalised in
`scripts/run_e02.sh` and dry-run only.

## R.1 Issue → fix

| # | fix | file:line | evidence |
|---|---|---|---|
| 1 | **Plan switched to the standard generator.** One shared paired reference `E02_full_ref` (disk r = 2 m on the detector, vacuum outside, theta <= 17 deg, seeds 12345 67890) + six void runs (same seeds, each an event-identical prefix) + a full-acceptance extension in a NEW dir. The targeted generator code and its pilots stay as the documented negative result (A.10(1)) and are not used. | `scripts/run_e02.sh:1-61,70-135,220-260` | dry run below |
| 2 | **Null map smoothed and its MC error propagated.** Normalised Gaussian kernel (sigma = 2 bins), Poisson variance through the kernel (`Var(num)=sum K^2 n`), per-bin relative error added to the local-Z variance and drawn in every null toy. Repeatable `--null` sums the 1.2e6 reference and the 1.8e6 extension. Validation: residual pulls rms 0.788, mean -0.094, chi2/dof 0.62 (slightly below 1 because the kernel is fitted to the same data). | `void_detection.py:562-620,1125-1145,1214-1226,1371-1445` | `runs/E02_analysis_r1/void_detection.json` -> `null.map.residual_pulls` |
| 3 | **KS gating.** `calibration_gate` gates on the two-sample KS of the calibration/validation max-Z samples (exact null); the one-sample KS of the p-values is anti-conservative because the CDF is empirical and is reported only. Randomised tie-break p-values (`randomized_pvalues`) for the discrete max-Z. `t_det_gated` reports `not calibrated` / `not reached`; CSV/JSON carry the status. | `void_detection.py:318-346,498-560,1440-1545,1573-1605` | 75/75 T points calibrated at alpha = 0.01 in both re-analyses |
| 4 | **Template MC error in the blind toys and in `targeted_score`.** `targeted_score` uses `(sigma_tpl s)^2` in its weights and Fisher denominator; `poisson_toys` draws `s (1+delta)` and adds `(sigma_tpl s)^2` to the local-Z variance; the blind power and localisation calls pass the per-bin template error. | `void_detection.py:212-255,348-440` | `test_targeted_score_includes_template_error`, `test_template_error_in_z_a` |
| 5 | **Provenance corrected.** `run_one` builds a per-run params JSON from the actual CLI values (generator, disk radius, theta_max, outside air, void geometry, seeds, events, threads, config, command), writes `runs/E02_<tag>/run.json`, and appends the same dict to `results.jsonl`. There is no `margin_m` key anywhere (`grep margin scripts/run_e02.sh` is empty); `--gen-disk-center` is not used by this plan. | `scripts/run_e02.sh:144-218` | `grep -n margin scripts/run_e02.sh` -> none |
| 6 | **Re-centred odd bins and fixed windows.** `bin_edges` returns an odd number of bins with tan(theta)=0 at a bin centre (`central_bin`); 3 deg primary (37 bins/axis), 1.5 deg secondary (75). `central_window_stats` radius 1 = the a-priori 3x3 window (used for `mc_limited`), radius 2 = the 5x5 spill check, both reported. Targeted Z_A stays the full-map matched filter; blind windows stay {1,2,4,8}. A.5's "5x5" text was in fact a 3x3 (`checks.py:123` used radius 1); the two windows are now explicit and separate. | `void_detection.py:132-165,818-880` | `test_bin_edges_and_detector_frame`, `test_central_window_is_symmetric_and_3x3`, `T_det.csv` |
| 7 | **Systematic-floor row.** The T_det table gains a `floor` row: 6 % on r0 (the sky 4-of-4 MIP residual 0.9414 = 5.9 %, taken as the reference-normalisation floor) and 5 % on the CSDA amplitude A(L) in quadrature with the per-bin template error; the same floor is in the blind scan. It is stated in `meta.sys_floor` and in the CSV. | `void_detection.py:70-80,1181-1190,1297-1345,1371-1374,1573-1605` | `runs/E02_analysis_r1/T_det.csv` (rows `floor`) |
| 6b | **g4check.** The world material honours `outside_air_material` (air|vacuum). With a void it traces a 17-ray fan through the void automatically, measures the void chord in the navigator and compares it with the analytic oriented-box chord (fatal above 1 mm). `--rays-in` lets the wrapper repeat the same fan in the identical geometry without the void. | `tools/geometry/g4check/g4check.cc:127-140,342-414`; `tools/geometry/g4check/check_void_chord.py` | 17 rays, max abs(reduction - analytic) = 7.0e-5 m (CSV rounding), vertical chord 2.000 m, 0 overlaps: `runs/E02_g4check/void_chord.json` |
| 6c | **Cover-sample count.** The void cover check now samples exactly the 26 directions the notes claim (6 axes + 8 cube corners + 12 edge midpoints); the extra toward-origin ray is removed. | `sim/src/DetectorConstruction.cc:311-325` | build; g4check void config 0 overlaps |

## R.2 Full-run plan and dry run

The driver is `scripts/run_e02.sh`; the dry run prints (48 threads default):

```
E02_full_ref              3200000  standard r=2 m on detector, theta<=17, vacuum
E02_void_L2.0              600000  same generator/seeds; void 2.0 m; prefix
E02_void_L1.5              800000  ... 1.5 m
E02_void_L1.0             1000000  ... 1.0 m
E02_void_L0.7             1300000  ... 0.7 m
E02_void_L0.5             1600000  ... 0.5 m
E02_void_L0.3             3200000  ... 0.3 m
E02_fullacc_ext           1800000  standard r=2 m, theta<=40, seeds 31415 27182
full-acceptance null: 1.2e6 (existing) + 1.8e6 (new) = 3.0e6
total new events: 13.5e6 (scan 11.7e6 + extension 1.8e6)
wall: ~11.0 h at 48 threads (scan 31 668 s + extension 7 920 s); ~16.5 h at 32
output: ~0.74 GB sim+digi  (spec: <= 30 h at <= 48 threads, <= 50 GB)
```

**N sizing.** From the standard-generator pilot (`runs/E02_pilot`, 500k, same
generator and seeds), with the recentred 3x3 central window, the L = 0.3 m
pair has E/S = 0.506 at N = 5e5 (`sqrt(7 window-crossing flips)/11807.9 s`
over `A(L) = 2.74 % x 191 window counts / 11807.9 s`), so E/S = 0.20 needs
N = 5e5 (0.506/0.20)^2 = **3.2e6**. That fixes both the reference length and
the L = 0.3 run; the larger sizes are scaled down from the pilot 5x5 spill
check (the 3x3 truncates the image for L >= 0.7). The table is 1.17e7 scan
events, i.e. the reviewer's ~1.2e7 / ~12 h. Reusing seeds 12345 67890 makes
the existing pilot events prefixes of the new runs (a free consistency
check).

## R.3 Re-analysis of the existing pilots (pipeline end to end)

Commands (outputs in `runs/E02_analysis_r1`, 3 deg; `.bin1p5` for 1.5 deg):

```bash
uv run python tools/analysis/void_detection.py \
  --reference runs/E02_pilot/ref/digi/tracks.npz \
  --null runs/E02_amendA/fullacc_ref/digi/tracks.npz \
  --void L2.0=runs/E02_pilot/L2.0/digi/tracks.npz \
  --void L0.3=runs/E02_pilot/L0.3/digi/tracks.npz \
  --bin-deg 3.0 --sys 0,0.02 --ntoys 10000 --ntoys-signal 500 \
  --allow-nonmonotone -o runs/E02_analysis_r1
```

* 37 bins/axis, tan(theta)=0 at the centre of the central bin (index 18);
  the L = 0.3 template's central 3x3 is symmetric and the 5x5 spill is 0.66
  relative MC for L = 2.0 (3x3 0.66), 1.29 for L = 0.3 (3x3 2.65).
* Smoothed 1.2e6 null: residual pulls rms 0.788, mean -0.094 (1369 bins);
  the null-p KS gate passes 75/75 T points (3 deg) and 75/75 (1.5 deg).
* Both pilot templates are still MC-limited, so the targeted rows are not a
  claim (as before). The `floor` row is produced: L = 2.0 T(Z=3) 1 h [grid
  edge], L = 0.3 T(Z=3) 4 681 s at sigma_sys = 6 % -- dominated by the
  template noise, not the floor.
* **Blind T_det is "not reached" within 10 yr for both pilot templates.**
  With the 1.2e6 null and its own MC error propagated (r1 #2), the null-MC
  term dominates the local-Z variance at large T: the pilot blind power stays
  below 5 % at 10 yr for L = 2.0, versus the previous (targeted-template,
  non-propagated) "0.37 d". This is the correct, calibration-limited answer
  and is the quantitative reason the 3.0e6 null is mandatory before a blind
  claim.
  **[CORRECTED, task 24 — see R.6(d).]** The attribution in this bullet is wrong:
  the null-MC term does *not* dominate the local-Z variance at large T. At the
  claim exposures it is comparable to the 2 % reference-model row (its share of the
  3×3 blind-window variance is 40 % at 1e6 s and ~2 % at radius 8, and its sd at the
  peak window is 1.5× the 2 % row), and the blind *limit* is set by the per-bin
  reference-model error versus a faint extended excess (saturation Z ≈ frac/σ_sys),
  not by MC statistics. The 3.0e6 null remains mandatory for a different reason: the
  term is reducible by compute (×2.7 in blind T_det at σ_sys = 0 when propagated),
  so it must be mapped and reported, not hidden.
* 1.5 deg secondary (75 bins): same 75/75 gate. The L = 0.3 image is smaller
  than one 1.5 deg bin, so its 1.5 deg 3x3 central window is empty (rel MC
  formally huge); the 5x5 spill has rel MC 1.0 -- the expected resolution
  effect, not a bug.

## R.4 Tests

`uv run pytest -q` -> **43 passed** (39 before). New/updated:
`test_bin_edges_and_detector_frame` (odd recentred grid, 0 at a bin centre),
`test_central_window_is_symmetric_and_3x3`,
`test_null_map_smoothing_variance_and_pulls` (rate bias, propagated variance,
pull rms vs the raw map),
`test_ks_gate_and_gated_t_det` (two-sample gate, anti-conservative one-sample
KS, randomised ties, "not calibrated"/"not reached"),
`test_targeted_score_includes_template_error`; the centroid/flip tests are
updated for the new grid.

## R.5 launch (2026-12-05, task 17)

Launched the reviewed r2 plan exactly (no code/`run_e02.sh` changes):

```
nohup env E02_ALLOW_LAUNCH=1 THREADS=32 scripts/run_e02.sh \
    > experiments/logs/E02_driver.log 2>&1 &
```

32 threads chosen per the shared-machine rule (load 19–23 > 16; 64 cores).
Startup verified ~90 s: driver PID 330485 (`experiments/pids/E02_driver.pid`),
first run `E02_fullacc_ext` alive (sim PID 330511), Run 0 started on 32 worker
threads, no errors. Expected wall ~16.5 h (13.5e6 events, ~0.74 GB).

**Pre-defined top-up rule (decided before the scan, per review r2 #5).** After
the scan, if the L = 0.3 central-window (3×3, 3 deg) template MC error exceeds
20 %, ONE top-up of the paired runs (reference `E02_full_ref` + `E02_void_L0.3`
and only those needed to keep the prefix property, same seeds 12345 67890) is
allowed, sized to reach 20 %; the top-up is capped at +50 % of the original
event count of each extended run (i.e. ≤ 1.6e6 additional events per 3.2e6
run). If 20 % is not reached within the cap, report the result as MC-limited.

---

# R.6 Full-scan analysis (2026-12-06, task 24/24b)

Deliverables: `experiments/reviews/E02_results.md` (tables, figures, findings),
`runs/E02_analysis_final/` (analysis runs, report assets, S01 inputs),
`reports/figures/E02_*.png`, 8 + 5 records in `experiments/results.jsonl`.
No simulation was run, `scripts/run_e02.sh` and `sim/` were not touched, no commit.

## R.6.1 Record backfill (r2 #4) — bug, fix, verification

All eight scan runs failed to record: `KeyError: 'threads'` in the inline Python of
the record step (`scripts/run_e02.sh:198-217`). Cause: `run_one` passes the per-run
`P_*` params JSON (generator, disk, theta, void, `extends`, purpose) to the record
step, but the record body reads `p["threads"]`; `threads` is only merged into
`run.json` (`scripts/run_e02.sh:168-179`), never into the `P_*` JSON.

**One-line fix** (in the record body, replaces the `hardware` line; add `import os`
to the heredoc's import line):

```python
"hardware": {"host": os.uname().nodename, "threads_per_run":
             int(json.load(open(f"runs/E02_{tag}/run.json"))["params"]["threads"])},
```

It reads the `run.json` that already carries `threads` and, at the same time,
removes the hard-coded `"host": "hpc-node9"` (r2 #4). Equivalent alternative:
append `"${THREADS}"` to the argument list and unpack it. **Second defect found:**
`echo "... rc=$?"` after `$(date ...)` reports the status of the command
substitution, so every run logs `rc=0`; capture `local rc=$?` before the echo.

Backfill: `runs/E02_analysis_final/backfill_records.py` (parameters read from
`run.json` / `run.mac` / `summary.txt` / driver config; sha-relevant sizes and wall
times) → `records_backfill.jsonl` → appended to `experiments/results.jsonl`:
`E02_full_ref`, `E02_void_L{2.0,1.5,1.0,0.7,0.5,0.3}`, `E02_fullacc_ext` (8, all
flagged `backfilled: true`). Verified: all 8 present as single records, none
duplicated, no other record touched. `hostname` on this machine **is** `hpc-node9`,
so the backfilled host values are correct; the defect is only that the driver
hard-codes it. Pre-existing nit (not introduced here): four `E02_amendA_*` entries
reuse a `run_id` for two distinct attempts (`results.jsonl` 54/64, 55/65, 70/71 — a
pilot re-run and a failed→ok pair); the records differ, the ids do not.

## R.6.2 Sanity (task 24 #2)

`runs/E02_analysis_final/sanity.py` → `sanity.json`. Pairing by event id, void cone
= geometric half-angle asin(L/2) + a 2.0° scattering allowance (L2.0: 10.68°,
L0.3: 4.30°; `sanity.json` stores both the geometric and the threshold angle):

| L [m] | cone [°] | common | identical away | identical inside | void-only rows |
|---|---|---|---|---|---|
| 2.0 | 10.7 | 3476 | 2250/2250 (100 %) | 1083/1226 (88.3 %) | 162 |
| 1.5 | 8.7 | 4766 | 3622/3622 (100 %) | 1054/1144 (92.1 %) | 97 |
| 1.0 | 6.8 | 6077 | 5199/5199 (100 %) | 825/878 (94.0 %) | 59 |
| 0.7 | 5.7 | 7936 | 7106/7106 (100 %) | 796/830 (95.9 %) | 40 |
| 0.5 | 5.0 | 9839 | 9045/9045 (100 %) | 773/794 (97.4 %) | 22 |
| 0.3 | 4.3 | 19635 | 18464/18464 (100 %) | 1160/1171 (99.1 %) | 12 |

All 14 generator/geometry columns are identical away from the cone for every L
(spec: ≥ 99 %). Flips (void − reference): 412/340/292/296/324/572 total; vanish
106/72/41/30/18/15; appear 139/85/51/31/17/15; move 167/183/200/235/289/542. Small
voids change directions (scattering), they do not create/destroy tracks.

**Top-up rule §R.5: TRIGGERED** — the L = 0.3 central 3×3 window MC error is 6.31
(631 % > 20 %); the window excess is −1.6e-5 Hz, i.e. a null-level bump, so the
relative error is large by construction. Reported, **not launched** (task 24). The
expected-template amplitude error at L = 0.3 is 23.5 % (22 crossing tracks), so the
Amendment-A 20 % target is also marginally missed at the smallest size.

## R.6.3 Analysis (task 24 #3) and code changes

Command: `runs/E02_analysis_final/run_analysis.sh` (3° pair → 1.5° pair → the
σ_norm = 0.15 row), plus `run_norm15_targeted.sh` (all σ rows with the PI's 15 %
normalisation nuisance, 20 toys — targeted only) and `run_secondary.sh` (1.5°
relaunch). 3° pair 07:42–07:56 UTC; settings exactly as reviewed (3° primary,
1.5° secondary, σ_sys 0/1/2/5 % + floor, 10⁴ null toys, 10³ signal toys, seed
20261205, 4 threads × 2 processes).

Three code changes, all analysis-side (`tools/analysis/void_detection.py`):

1. **Blind threshold (r2 #2).** `tail_threshold` fitted Gumbel-ML to the *exceedances*
   of the null max-Z, which is mis-specified (the exceedances of a Gumbel maximum are
   exponential): it fitted `n_tail = 5000` exceedances and returned a tail threshold of
   1.2–2.8 instead of ≈5 (flagged invalid, so every blind cell fell back to the
   empirical quantile). Replaced by a one-parameter exponential
   peaks-over-threshold fit above the 98 % quantile with
   `t = u + σ ln(k/(n p))`, KS-tested on the exceedances, and an independent
   calibration/validation-half exceedance count (`tf["validation"]`). Valid at
   12–13 of 25 exposure points per σ row (elsewhere the empirical q(1−1.35e-3) is
   used, and the cell is marked `blind_threshold = empirical` in
   `T_det_table.csv`). The two thresholds agree to ≤ 8 % in T_det.
2. **Null-MC sufficiency (r2 #2).** `null_mc_sufficiency` was called with the *rate*
   map, i.e. it compared the null-MC variance with a 1 s Poisson variance and
   returned a meaningless 1.3e-6 share. The call now uses counts at a representative
   exposure (1e6 s) and records `exposure_s`. The archived 3° JSONs predate this
   change (the 3° pair was re-launched for it but killed externally, R.6.4); the
   report quotes the same function recomputed from `templates.npz` by
   `report_assets.null_mc_share` (`runs/E02_analysis_final/null_mc_share.json`).
   Result: share 40 % (r=1), 28 % (2), 10 % (4), 2 % (8) at 2 % σ_sys.
3. **Report assets.** `report_assets.py` had a run-key bug (`bin3p0_prop`), a
   negative-`yerr` crash, and `min_detectable` returned the wrong end of the L grid;
   fixed, plus: per-cell `blind_threshold` provenance, brackets for the minimal
   detectable L, min-L for σ ∈ {0, 1, 2 %, floor} × {nominal, optimistic}, Z_A
   curves for every σ row + the saturation panel, and a 2 %-systematic Z map.

Blind-null treatments: `known` (smoothed 3e6 map = known expectation, σ_sys = model
uncertainty; r2 §2 — the claim) and `propagated` (null-map MC error in the local-Z
variance; conservative bracket, and the correct treatment inside the toy
calibration). Both are in the table; the null-MC error is reported separately.

## R.6.4 External interruption of the 1.5° pass

At 08:08:55Z, while the 3° re-run and the 1.5° pair were running, an **external
actor** (not this session; no `pkill` was issued from here) SIGKILLed all four
`void_detection.py` workers and removed `runs/E02_analysis_final/bin1p5_known`,
`bin1p5_propagated`, their logs and `run_analysis.log` — the same pattern as the
stale cleanup command recorded in the previous session's transcript. The survivor
(`run_analysis.sh`) advanced to its last step (the σ_norm = 0.15 row). The 1.5° pass
was relaunched under `setsid` as `run_secondary.sh` (identical command, real exit
codes); the 3° re-run was **not** repeated (deterministic; only the null-MC
sufficiency meta field differs and is recomputed by the report assets). Outcome of the
relaunched pass: R.6.8.

A **second, concurrent agent session** (`opencode run … --title task24c-e02-report`, started
~08:50Z) is working on the same report deliverable. It appended the six analysis records at
08:51:25Z (verified: unique ids, JSON/npz sha256 match the artifacts) — `analysis_records.py`
is now idempotent (it skips `run_id`s already present) so a re-run cannot duplicate them. The
1.5° pass and the 3° re-run interruption above were *not* caused by this session.

## R.6.5 Rate and exposure convention (PI decision 2026-12-06)

Nominal = the Guan flux as generated with a ±15 % high-energy normalisation nuisance
added as a *profiled* correlated term (`run_norm15_targeted.sh`; the shift against
the reviewed σ_norm = σ_sys setting is 11–25 % in T_det, largest at L = 2.0 m, and
≤ 0.2σ in Z_sat). Optimistic bracket = the sky-scaled rate at sw_stairs ×1.637(`runs/C01_slope`: 0.2172 vs 0.1327 Hz); signal and background both scale, so
T_det → T_det/1.637. The blind table uses the reviewed σ_norm = σ_sys (i.e. a
normalisation self-calibrated to the σ_sys level); with the 15 % prior *and no
self-calibration*, the top-hat test saturates at frac/0.15 ≈ 0.5σ for L = 2.0 m — a
normalisation treatment that must be chosen before any blind claim. The dedicated
σ_sys = 2 % + 15 % run (`bin3p0_known_norm15`) confirms that the 2 % blind row is
unchanged by the normalisation treatment ("not reached" for every L); the 15 %
prior only removes the σ_sys ≤ 1 % rows, which are the only blind rows that have any
reach. Absolute rates
remain conditional on the open detector-geometry question (lever arm s = 0.86, DAQ
vs sim; `C01_notes.md` §7); paired/relative signals are unaffected.

## R.6.6 Corrected attribution (r2 major)

R.3 above now carries an in-place `[CORRECTED]` note. The blind limit is
physics/systematics-limited: a top-hat window cannot use the template shape, so its
S/N saturates at frac/σ_sys, with frac = 7.1/3.2/1.1/0.5/0.2/0.03 % for
L = 2.0→0.3 m (σ_sys needed: 1.6/0.7/0.26/0.10/0.04/0.01 %). Against the nominal 2 %
no void in range is blind-detectable at any exposure. The null-MC term is comparable
(40 % of the 3×3 window variance at 1e6 s) but *reducible*; the measured-template
MC error (54–742 %) is a third, separate limitation of the data-driven channel. The
targeted matched filter keeps the shape information and reaches 3σ for L ≥ 1 m at
σ_sys = 0 (60 d at L = 1.0 m) and for L ≥ 1.5 m at 2 % (15.9 d).

## R.6.7 Provenance

`runs/E02_analysis_final/`: `bin3p0_known`, `bin3p0_propagated`, `bin1p5_*`,
`bin3p0_known_norm15`, `bin3p0_known_norm15all` (each `void_detection.json`,
`templates.npz`, `T_det.csv`, figures); `T_det_table.{json,csv}`,
`min_detectable_L.json`, `crosscheck.json`, `null_mc_share.json`, `sanity.json`,
`surrogate_inputs/` (S01), scripts (`backfill_records.py`, `sanity.py`,
`analysis_records.py`, `report_assets.py`, `make_report_tables.py`,
`run_analysis.sh`, `run_secondary.sh`, `run_norm15_targeted.sh`). Analysis records
(`E02_analysis_*`) carry the settings, the KS gate, monotonicity, localisation and
the sha256 of the JSON and templates.

## R.6.8 Secondary binning (1.5°) — outcome

Relaunched `run_secondary.sh` under `setsid` at 08:10:17Z: `bin1p5_known` rc=0 at 08:42:14Z,
`bin1p5_propagated` rc=0 at 08:49:40Z (32 min each, 2 threads). KS gate 124/125, monotonicity ok
for both template families, null pulls mean −0.037 / rms 0.808 / χ²/dof 0.65 over 5300 bins.
Targeted T_det(3σ) vs the 3° pass, expected template, nominal rate:

| L [m] | 1.5° σ=0 | 3° σ=0 | 1.5° σ=2 % | 3° σ=2 % |
|---|---|---|---|---|
| 2.0 | 1.3 d | 1.4 d | 1.6 d | 1.9 d |
| 1.5 | 6.0 d | 6.7 d | 7.8 d | 15.8 d |
| 1.0 | 41.8 d | 53.5 d | 267 d | – |
| 0.7 | 244 d | 350 d | – | – |
| 0.5 | 3.3 yr | 5.5 yr | – | – |
| 0.3 | – (Z_sat 1.3) | – (Z_sat 0.9) | – | – |

Same settings in both runs (σ_norm = σ_sys; the 3° column is `bin3p0_known`, not the 15 % run). The
finer grid shortens T_det by 7–40 % (less smearing of the void image) and lifts L = 1.0 m into reach
at σ_sys = 2 % (Z_sat 3.3 vs 1.5). **The 1.5° blind rows are not usable**: 10.2 % of its 5625
bins have < 1 expected count at 10 yr (minimum 1e-4), so the Gaussian local-Z form,
Z = (n − b)/√var, returns ~100 for a single Poisson count in such a bin; the global 3σ threshold
inflates to 36.5 (3°: 4.87) and the L2.0 power collapses to ≤ 0.40. At 3° only 0.4 % of bins are in
that regime (minimum 0.14 counts), so the primary blind results are unaffected. **Follow-up before
any 1.5° blind claim**: mask windows with a minimum expected count (e.g. b ≥ 1) or use a Poisson
likelihood-ratio scan statistic on fine grids. The secondary pass is reported as a targeted-channel
cross-check only.

## R.7 Results report and figures (task 24c, 2026-12-06)

Deliverable: `experiments/reviews/E02_results.md` (200 lines) — headline, six
tables, the r2 post-run items (a)–(e) each addressed, caveats (absolute rates
conditional on the geometry question and the flux normalisation; relative
signals robust). No new simulation, no new toy run: every number is read from
the frozen outputs in `runs/E02_analysis_final/`.

Tables are regenerated (never transcribed by hand) by
`runs/E02_analysis_final/report_r3.py` → `report_tables.md`. The script also
applies one new analysis rule, recorded here because it changes the
interpretation of the optimistic column: the ×1.637 sky-scaled rate is applied
as T/1.637 **only in the statistics-limited regime**, defined as
σ_sys²·b_win(T_det) ≤ 0.3 (systematic term < 30 % of the Poisson variance at the
detection exposure). At the nominal σ_sys = 2 % this holds for the targeted
cells with T_det ≲ 2 d only; beyond that T_det falls more slowly than 1/rate, the
cell is labelled (SYS), and T/1.637 is a lower bound. At 5 % / the floor T_det is
effectively rate independent.

Figures: the report cites exactly six (`E02_tdet`, `E02_minL`, `E02_z_curves`,
`E02_dr_maps`, `E02_z_maps`, `E02_diagnostics`), all generated by
`report_r3.figures()` and inspected. The earlier 13-figure output of
`report_assets.py` (measured/expected duplicates, separate blind-power,
smoothing-bias and localisation panels) was superseded; `report_assets.py`
still reproduces it and is unchanged.

Path defect found while doing this (fixed in `report_r3.py`, not in
`report_assets.py`): `report_assets` derives `ROOT` from `__file__`, and because
`runs/` is a symlink to `/data/hadar/megido-muontomography/runs`, importing it
as a module resolves `ROOT` to `/data/...`, i.e. figures go to
`/data/.../reports/figures` instead of the repository. Running it as a script
from the repo root does not show this. `report_r3.py` pins

```python
sys.path.insert(0, os.path.join(os.getcwd(), "tools/analysis"))   # import void_detection
ra.FIG = os.path.join(os.getcwd(), "reports", "figures")          # never via runs/__file__
```

and must be run from the repository root. The stray `/data/.../reports` tree
created by the earlier invocations was removed (it held only the six E02
figures). The same ROOT issue probably affects any `report_assets.py` run made
through an import; worth fixing at its `HERE` line if it is used again.

Records: the 8 backfilled scan records are present in `results.jsonl` exactly
once (`E02_full_ref`, `E02_void_L{2.0,1.5,1.0,0.7,0.5,0.3}`,
`E02_fullacc_ext`; verified by run_id count and by diffing the file before/after
— the 89-line file is otherwise byte-identical), and the 6 analysis records
(`E02_analysis_bin3p0_{known,propagated}`, `bin1p5_{known,propagated}`,
`bin3p0_known_norm15{,all}`) were appended by `runs/E02_analysis_final/
analysis_records.py`; no `run_id` appears twice except the four pre-existing
`E02_amendA_*` pairs (distinct attempts, one failed — see R.6.1).

Driver `KeyError: 'threads'` (r2 #4), restated for the record: the per-run
params JSON passed to the inline record step (`scripts/run_e02.sh:198-217`)
carries generator/disk/theta/void fields but not `threads`, which is merged only
into `run.json` (`:168-179`), so `p["threads"]` raises and no record is written.
One-line fix (record body; add `import os` to the heredoc imports):

```python
"hardware": {"host": os.uname().nodename, "threads_per_run":
             int(json.load(open(f"runs/E02_{tag}/run.json"))["params"]["threads"])},
```

which also removes the hard-coded `"host": "hpc-node9"`. Second, independent
defect in the same block: `echo "... rc=$?"` follows a `$(date ...)` command
substitution, so every run logs `rc=0`; capture `local rc=$?` before the echo.

Concurrency note: the six analysis records were appended once, and
`analysis_records.py` now skips `run_id`s already present, because a second
agent session started on this same task while this one was running (R.6.4).
`E02_results.md` and these notes are the shared deliverables; if both sessions
write them, the later version wins — the tables are deterministic from the same
JSONs, so only prose can differ.

# E10 Stage 0 — implementation notes (2026-12-20)

Scope: spec items 1-5 only. No science run was launched. One smoke run (2000 events, 45 s, 8 threads) was done in `runs/E10_smoke/`; it also has a record in `experiments/results.jsonl` (stage `smoke`).

## What changed
| File | Change |
|---|---|
| `tools/analysis/disk_radius.py` (new) | Reads the disk radius from `<sim>.meta.json` (what the generator used) or from a cfg's `gen_disk_radius`; CLI prints the radius. |
| `scripts/run_e07.sh` | `DISK_R` now comes from the base cfg (override via env). The two run records read the radius back from each run's meta (`meta_disk_r`). |
| `tools/analysis/e07_null_plan.py` | `DISK_R_M` read from the committed cfg, so it is still 0.479327 for E07. |
| `tools/analysis/e07_records.py` | `disk_radius_m` read from the run's `rock.root.meta.json`. |
| `tools/analysis/e07_closure.py` | `disk_radius_m` and `this_run_disk_m` read from the run meta, passed to `disk_crosscheck`. |
| `tools/analysis/digitisation.py` | `smear_hits(cl, sigma_mm, seed)`: Gaussian on every finite layer position (cm), separate RNG stream `[seed, 0xE10]`; sigma = 0 returns untouched. |
| `tools/analysis/digitise_reco.py` | `--sigma-hit-mm` (default 0). `inputs.sigma_hit_mm` is written only when it is non-zero, so sigma = 0 output is unchanged. |
| `configs/e10/e10.json` (new) | All E10 settings: void centre and yaw, stations, disk 2.0 m, margin 8 deg, seeds, stage 1 settings, cost basis and budgets. |
| `tools/analysis/e10_plan.py` (new) | Window geometry and verification, port of the generator flux integral, planner, run preparation, run records. |
| `scripts/run_e10.sh` (new) | `--plan`, `--smoke`, `--launch`; env passed as shell-quoted `KEY='VALUE'` lines. |
| `tests/test_e10_stage0.py` (new) | 17 tests, listed below. |

`tools/analysis/e02_stage0.py` still has `0.479327` as a default (`disk_radius_m` argument, `--before-r`). This is the E02 analysis, outside the E07/E10 code paths named in the task, and I did not touch it.

## Window mechanism (no C++ change)
The generator's existing theta/phi box (`--window-theta`, `--window-phi`, site frame, phi from north towards east) is enough. A cone needs no C++ change either: the window is the **bounding box of the margin cone**. Consequences:
- **Box vs cone:** the box has a larger solid angle than the cone (about 1.6x for sw_stairs), so slightly more events fall outside the cone. I judged this cheaper than a C++ change plus a second build.
- **phi range above 360 deg:** the sw_stairs window has phi in [332.6, 487.1]. The generator accepts this (phi_min >= 0, span <= 360). Sampled `phi0_deg` in the smoke run is unwrapped, up to 474 deg. Analysis that bins by phi must take this modulo 360.
- **No build or binary change:** `sim/build_e07/megiddo_sim` is used as is. `build/` and the E07 binary are untouched.

Construction (`box_window`):
1. Take 9x9 grid points on all faces of the L = 4 m cube, for yaw +61 and -61 (so the box orientation sign convention cannot matter), seen from the station origin. The origin is the generator disk centre (default 0 0 0).
2. theta range = footprint theta range +/- margin. phi half-width at each footprint point = asin(sin(margin) / sin(theta)), relative to the centre phi, unwrapped. A margin cap that reaches the zenith gives full phi (not needed for any of the three stations).
3. Bounds are rounded outwards at 1e-4 deg. The printed window is the verified one.

Verification (`verify_window`, independent of the construction):
- For every footprint point, directions at 0.5x and 1.0x the margin, at 180 azimuths, are tested against the box. Result: 349920 directions per station, 0 outside, footprint inside.
- The unit test adds a volume Monte Carlo (20000 points per yaw sign, random perturbation up to 8 deg). A window shrunk by 1 deg in theta_min fails the check (negative control).

Meta carries, per run (generator `rock.root.meta.json`): window theta/phi, `phi_window_cm2_s` (Phi), `disk_radius_m`, events, exposure. The run dir `plan.json` adds seeds, world and detector-frame window, tan-slope footprint, void position, command. The planned Phi from the Python port equals the generator's to 1e-6 (E03_null60 and the smoke meta).

## Per-station windows (margin 8 deg, L = 4 m footprint)
| Station | void dist | world theta/phi (deg) | theta_det | footprint max angle from centre | window theta | window phi | Phi (cm^-2 s^-1) | fraction of 0-60 deg |
|---|---|---|---|---|---|---|---|---|
| sw_stairs_15m_az61 | 15.40 m | 19.64 / 52.85 | 19.64 | 13.0 deg | [1.41, 40.23] | [332.60, 487.14] | 7.270e-4 | 0.233 |
| T06_along_t0 | 17.25 m | 31.56 / 248.30 | 31.56 | 11.6 deg | [12.43, 51.01] | [212.93, 284.91] | 4.625e-4 | 0.148 |
| T10_along_t45m | 17.10 m | 33.80 / 60.04 | 11.65 | 11.7 deg | [14.76, 53.16] | [26.27, 93.63] | 4.484e-4 | 0.144 |

Centre directions match `runs/E10_design/recommended.json` (theta_world, theta_det) to 1e-6 (tested).

Difference from the design file: the design cone radius was footprint (circumscribed sphere, 10.4 deg) + 2 deg = 12.4 deg. The spec says an 8 deg margin beyond the footprint, which I implemented. The real footprint of the yawed cube is up to 13 deg from the centre (near-face corners). So the windows are about 2.8x larger in flux than the design cones (sw: 0.233 vs 0.084 of the 0-60 deg flux). This matters for cost (below).

## Cost basis (measured, `E03_null60`, 2.0 m disk)
3e6 events, 16 threads, 44675 s = 14.89 ms/event at 16 threads = 238 core-ms/event. Assumed linear thread scaling to 32 threads (7.45 ms/event, not measured at 32 threads). Cross-check: the smoke run (8 threads, includes start-up) was 22 ms/event, consistent with the 8-thread expectation of ~30 ms/event. Output: null60 measured 2.25 B/event (sim) + 1.1 B/event (digi); the planner budgets a conservative 55 B/event (E03 plan figure). Windowed events point at the detector, so the measured B/event is likely higher than null60's; the conservative figure covers that.

## Estimates
**Stage 1** (sw_stairs, null + L4 at r = 2 and r = 3, N = 2e6 each, 32 threads):
- 4.14 h per run, **16.5 h total**, output <= 0.44 GB. This **exceeds the spec's 6 h cap** at N = 2e6.
- `--fit-hours 6` gives N = 725000 per run (6.0 h total).
- The 7.2e5-event runs carry 0.1 d of exposure at r = 2 m. The spec's pilot statistics (`a(4 m)` within 2 sigma of 1.107) need to be re-checked against that N before launch (PI decision).

**Stage 2** (design placeholder N = `events_2m_gT00` x window flux fraction x counts(L2)/counts(L); null N = N(L = 2)):
- sw_stairs null/L2/L3/L4 = 48.4M / 48.4M / 13.5M / 5.4M events; T06 37.6M / 37.6M / 10.7M / 4.4M; T10 71.0M / 71.0M / 20.7M / 8.5M.
- **Total 3.8e8 events, 780 h wall at 32 threads, output <= 20.8 GB.** This **exceeds the 60 h budget by about 13x.**
- With the design's 2 deg margin the total is still 324 h (`--margin-deg 2`).

The main driver is the 2.0 m disk: the design's tight-disk (0.479 m) wall estimates were about 17x cheaper per event (area ratio (2/0.479)^2). The spec's fall-back order (drop T10, then L = 2 at T10/T06) leaves sw_stairs and T06 alone at about 310 h for the planned N. Stage 2 is not launchable within budget as specified; the spec requires asking the user.

## Deviations / decisions to confirm
1. **Box instead of cone** (no C++ change); box is about 1.6x the cone solid angle for sw_stairs.
2. **Margin 8 deg on the true cube footprint** (spec) rather than the design file's footprint + 2 deg; windows are larger than the design cones, so the design's `events_cone` numbers do not apply.
3. **`--outside-air vacuum`** is passed (config `generator.outside_air`), as in `E03_null60` (the S(X) calibration reference and the spec's sanity-check run). The E07 launch commands did not pass it (air above the hill). The effect on a 85 m.w.e. overburden should be small, but the E07-vs-E10 comparison is not strictly like for like. Change in `configs/e10/e10.json` if you prefer air.
4. **The same seeds are used for void runs and their null** (pairing, spec). Between r = 2 and r = 3 the seeds differ (independent samples for the disk-convergence ratio).
5. **Stage 1 default N = 2e6** per spec; see the cost over-run above.
6. **Launch gate:** `--launch` needs `E10_ALLOW_LAUNCH=1` and `experiments/reviews/E10_r1.md` to exist (spec: review before Stage 1). Without the env var it prints the plan (dry run).
7. **Void orientation:** yaw 61 deg for all stations (the same single void; the design used `yaw_deg = 61`). The footprint uses both yaw signs.
8. **Detector offset:** the window is computed from the station origin (the generator disk centre); the detector centre is about 0.3 m away, well inside the 8 deg margin at 15-17 m.

## E07 tab-field lesson
E07's launch loop split `run_plan.py --list` output on tabs; an empty or space-containing field broke the params JSON and lost ten records. E10 never splits fields: `e10_plan.py --emit-env` prints `KEY='VALUE'` (shlex-quoted) lines that bash `eval`s; the command is a quoted string re-evaluated into an array. The record is built in Python (`build_record`) from `plan.json` and the run's meta, and checked by `check_record` (same fields as E07's `record_schema_check`) before it is appended. Failed runs still get a schema-valid record (`status: error`, null metrics). Test `test_emit_env_round_trips_through_bash` uses values with spaces, quotes, `$HOME` and an empty argument.

## Tests (`tests/test_e10_stage0.py`, 17 tests, all pass)
- sigma = 0 is bit-identical to the stored `runs/E03_null60/digi/tracks.npz` (every array, byte for byte) and the summary JSON (apart from the path fields). Run: `digitise_reco.py runs/E03_null60/sim/rock.root --config configs/digitisation/position3_v1.yaml --bars data/geometry/sw_stairs_15m_az61/detector_bars.csv --sigma-hit-mm 0`, seed 12345.
- Smearing: width 4 mm gives std 0.4 cm, NaN preserved, deterministic per seed, sigma < 0 rejected.
- Window contains footprint + margin per station (verify + Monte Carlo); shrunk window fails; centre matches design file; planned Phi equals the generator's.
- Disk radius: E03 meta = 2.0, E07 meta = 0.479327, cfg = 0.479327, smoke meta = 2.0 and window matches `plan.json`; no `0.479327` string in the E07/E10 code paths; E07 null plan unchanged (0.479327).
- Driver: round trip, schema check of ok and failed records, pairing seeds, plan prints without creating run dirs, launch refused without the env var.

Full suite: `uv run pytest tests -q` gives 249 passed (132 s). The E07 closure tests (`tests/test_e07_closure.py`) and digitisation tests pass.

## Smoke run (`runs/E10_smoke`)
sw_stairs L = 4 m void, N = 2000, 8 threads, 45 s. Meta: `disk_radius_m` 2, window theta [1.4102, 40.2253], phi [332.6022, 487.1443], `phi_window_cm2_s` 7.27022e-4, exposure 21.89 s (= N / (Phi * A)). The 12 detected events have theta0 14.1-37.1 deg and phi0 338.5-474.5 deg, inside the window. Command, seeds (20261221, 1001), void block (`void_center_m = 4.125 3.125 14.5`, `void_size_m = 4`, rot 61) are in `runs/E10_smoke/plan.json`, `geom.cfg`, and `experiments/logs/E10_smoke.log`.

## Next action
PI decision needed on the over-budget plans (Stage 1 N, Stage 2 scope: disk radius, N sizing, T10, margin). Then the independent review `experiments/reviews/E10_r1.md`, then `E10_ALLOW_LAUNCH=1 scripts/run_e10.sh --launch stage1 [-N ...]`.


## Amendment A applied (2026-12-20, PI) — supersedes the 8 deg / 2e6 / 6 h numbers above

Config `configs/e10/e10.json`; planner `e10_plan.py`. Tests: 17 pass (+ E07 closure, digitisation).

- **Margin 5 deg.** Re-verified by sampling (349920 directions per station, 0 outside; a 1 deg shrink still fails):

| Station | theta window | phi window | Phi_win (cm^-2 s^-1) | fraction of 0-60 deg |
|---|---|---|---|---|
| sw_stairs_15m_az61 | [4.41, 37.23] | [358.73, 468.90] | 4.462e-4 | 0.143 |
| T06_along_t0 | [15.43, 48.01] | [220.99, 277.45] | 3.127e-4 | 0.100 |
| T10_along_t45m | [17.76, 50.16] | [33.38, 87.44] | 3.101e-4 | 0.099 |

- **Stage 1** = 3 runs on sw_stairs: null r2 N=1e6, L4 r2 N=1e6 (same seeds, paired), null r3 N=2e6 (independent seeds). 48 threads default (clamp 48), cap 12 h. Estimate: 1.38 + 1.38 + 2.76 = **5.5 h** at 4.96 ms/event (linear scaling from 16 thr, unmeasured at 48), <= 0.22 GB. Within the cap even if real scaling is 2x worse.
- **Stage 2** (placeholder sizing, `stage2_sizes`): N = (1/sigma_target^2) / counts(L) x T_surrogate(90 d) x Phi_win x A_disk, sigma targets 0.20 (L2), 0.15 (L3/L4), T10 only L3, L4; null N = max over sizes. 11 runs, 24.2M events: sw null/L2 3.4M, L3 1.7M, L4 0.7M; T06 3.7M / 3.7M / 1.9M / 0.8M; T10 null/L3 2.0M, L4 0.9M. **33.4 h at 48 threads = 50.1 h at 32 thread-equivalents** (limit 60 h), <= 1.3 GB. Caveat: the surrogate-count scaling gives about 60 excess tracks per 1e6 L4 events at sw_stairs, versus about 40 in the amendment, and N(L2) = 3.4M versus the amendment's ~1e7; the placeholder is probably optimistic by 1.5-3x (counts are not truncated to window - 1.5 deg and carry no reconstruction efficiency). Stage 1 replaces it; do not launch Stage 2 on these N.

## ms/event for E03_null60 resolved
`experiments/logs/E03_null60.log`: `START ... threads=16 ... -t 16` 2026-12-06T12:59:23Z, `END ... duration=44675s rc=0` (also `experiments/results.jsonl` line 108, `duration_sec` 44675, `threads_per_run` 16). 44675 s / 3e6 events = **14.9 ms/event at 16 threads (238 core-ms/event)**. The "7643 s" is not wall time: it is `exposure_s` = 7643.3 s of *simulated live time* (N / (Phi A)) in `runs/E03_null60/sim/rock.root.meta.json`. (An earlier 32-thread START line in the log has duration 0 s, status error: a `/bin/echo` dry run.) The 2.5 ms figure has no support in the log; Stage 1 will measure it.

## r1 fixes (review `experiments/reviews/E10_r1.md`, spec Amendment B)
Tests: `tests/test_e10_r1.py` (new) plus the existing suites; full `uv run pytest tests -q` passes.

| Item | Change | Test |
|---|---|---|
| M1 digitised pairing | `digitisation.digitise(..., keyed=True)`: every random draw (efficiency, charge noise, spurious count/bar/charge) is a pure function of (seed, event id, layer, bar, index) via a splitmix64 hash (`keyed_uniform`); `smear_hits(..., event_ids=...)` keyed by (seed, event, layer). CLI `digitise_reco.py --keyed-rng` (keys written to the summary only in this mode). Default stream untouched (bit-identity test vs `E03_null60` still passes). `e10_digi.py` always uses keyed mode. New diagnostic `tools/analysis/e10_pairing.py` (fraction of sim-identical events whose digitised row differs). | `test_keyed_rng_pairs_events_across_different_row_sets` (E03_null60 subsets with different stored rows: identical iff keyed), `test_keyed_default_off_leaves_default_stream_untouched`, `test_keyed_uniform_is_uniform_and_key_pure`, `test_s01_pair_digitised_identity_before_after` |
| M1 measured | S01_ref vs S01_void_L4.0, 17998 common events, 14046 sim-identical, 3.5 mm added smearing: digitised-identical fraction **before 0.0000 (0.021 % without smearing; x_reco_L0 identical 8.7 %, as the reviewer found) -> after 1.0000** (has_track identical 1.0). | same test |
| M2 Stage-1 report | `tools/analysis/e10_stage1_report.py`: gate (c) verdict (INCONCLUSIVE if sigma_a > 0.25, tolerance 2*sqrt(sigma_a^2 + 0.062^2 + (0.1*1.107)^2)), paired gain g, flips per excess track, N needed per size/station for the Stage-2 sigma targets, pairing identity fraction, measured ms/event slot. | `test_stage1_report_gate_and_needed_n` (g = 1 reproduces the planner N exactly) |
| M3 launch gate | `scripts/run_e10.sh`: latest `E10_r<N>.md` (version sort) must have a line `^VERDICT: APPROVE`; `--check-gate` mode; `E10_REVIEW_DIR` override for tests. Currently refused (r1 = CHANGES_REQUIRED). | `test_gate_requires_approve_in_latest_review`, `test_launch_refused_when_review_does_not_approve` |
| M4 per-station digitisation | `e10_plan.write_digi_cfg` (azimuth, tilt, tilt sign from the station cfg; bars CSV path) called by `prepare_run` -> `runs/E10_*/digi_cfg.yaml` + `plan.json` (`digi_cfg`, `digi_frame`, `bars`); `digitise_reco.py --det-azimuth-deg` added; `tools/analysis/e10_digi.py` runs the keyed chain per run (unsmeared pass in `digi_nosmear/`, smeared in `digi/`, total 4 mm nominal, `--sigma-total-mm`, `--out-name` for 3.5/4.5 variants). | `test_per_station_digitisation_config[sw_stairs, T06, T10]` (config azimuth/tilt = station cfg, bars exist, `digitise_reco` summary records that azimuth), `test_stations_have_distinct_azimuths` |
| M5 closure tool | `tools/analysis/e10_closure.py`: region = 4-of-4 acceptance ∩ box inset 1.5 deg (phi mod 360, phi inset = 1.5 deg/sin theta) ∩ pred >= 5; prediction K(M(r0 * hard window mask)); measured tracks restricted to sampled (theta0, phi0 mod 360) inside the hard box; reports k, chi2/dof at k, p, dipole; `window_masks()` returns the same hard mask for `void_template(window_mask=...)`. Opacity caches are copied (read-only use) from the E07 cache into `runs/E10_closure/`. | `test_closure_on_e03_null60_restricted_to_the_sw_stairs_box`, `test_closure_detects_a_wrong_normalisation`, `test_window_masks_and_phi_mod_360` |
| m1 smearing | `sigma_add_mm(total, intr) = sqrt(total^2 - intr^2)`; `digitise_reco.py --sigma-hit-total-mm T --sigma-intr-mm I`. **Open point:** `position_vs_truth` rms is ~9 mm (it contains the branch step and the +-0.8 cm absolute phase), so sigma_intr cannot be read off the null that way; `e10_digi.py` uses the spec value 2 mm (config `sigma_intr_mm_default_if_unmeasured`), labelled in `e10_digi.json`, overridable with `--sigma-intr-mm`. A PI-defined intrinsic-resolution estimator is needed to "measure" it. | `test_sigma_add_in_quadrature_and_cli` |
| m3 threads | config default 32 (clamp 48, `--threads` to raise). Stage 1 now 8.3 h (cap 12 h). | `test_defaults_threads_and_stage2_seeds_distinct` |
| m4 seeds | Stage-2 master seed 20261222 vs Stage-1 20261221. | same test |
| m2/m5 (review minors) | not changed: the r3 null keeps independent seeds (Amendment A/B); failed-startup records already covered by `test_build_record_ok_and_failed`. | existing |

Closure sanity on `E03_null60` restricted to the sw_stairs E10 box (2027 tracks sampled in the box, 704 MIP tracks mapped, 308 in the region, 43 bins): k = 1.001, chi2/dof at k = 0.82, p = 0.79. With exposure mis-scaled by 1/0.63 the gate fails (k < 0.70).

Smoke run `runs/E10_smoke` was repeated with the 5 deg window (its meta/plan.json had been written at 8 deg); it has a second `E10_smoke` record in `experiments/results.jsonl`.

Current estimates (32 threads, 4.96 ms/event scaled linearly from 16 thr is now 7.45 ms): Stage 1 = 8.3 h (2.07 + 2.07 + 4.14); Stage 2 placeholder = 24.2M events, 50.1 h at 32 threads (limit 60 h). The Stage-2 N still assume g = 1 only for the *placeholder*; Stage 1 (keyed digitisation, pairing identity 1.0) supplies g.

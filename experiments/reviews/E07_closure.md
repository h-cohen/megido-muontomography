# E07 Phase B — per-station null closure and the two-station void anchor

Task 55, 2026-12-08. Inputs: the 10 Amendment-A Geant4 runs (`runs/E07_*`, 2026-12-07/08, 16 threads), digitised with the standard chain (`digitise_reco.py`, `position3_v1`, `as_fitted`, seed 12345) in each station's **own** frame (azimuth, tilt, sign) — `e07_digi.py` writes a per-run config copy because the digitisation YAML carries the sw_stairs azimuth. Analysis `tools/analysis/e07_closure.py` → `runs/E07_closure/`, `e07_void_anchor.py` → `runs/E07_void_anchor/`; records `E07_records_backfill`, `E07_closure_stations`, `E07_void_anchor_2view`. No Geant4; nothing under `sim/`, the specs, the state files or the viewer touched.

## 0. The record step — root cause, fix, backfill

`e07_run_plan.py --list` printed the theta window as **one** space-separated field (`"0 57"`); the driver read the line with `IFS=$'\t'` into `th0 th1`, so `th1` was empty and every params JSON became `"window_theta": [0 57, ]` → `JSONDecodeError: Expecting ',' delimiter` at `json.loads(params)`, and `record_schema_check` rejected all 10 records. **Fixed at the source**: `--list` now emits theta0/theta1 as two tab-separated fields (9 fields); `tests/test_e07_closure.py` pins both the parsing and the pre-fix failure mode. The runs themselves are unaffected (argparse received `0 57` as one argument). Records backfilled by `e07_records.py` from each run's log/summary/cfg (`status ok`, N, seeds, exposure, 16 threads, wall time, paths + sha256 of `rock.root`/summary/meta/mac/cfg/station meshes): 61 315 s = 17.0 h total wall.

## 1. Per-station closure (3° bins, tan_max 1.5, station frame)

Region = straight-line 4-of-4 acceptance ∩ generator window (−1.5°) ∩ pred ≥ 5 counts. Reference = surrogate r⁰ = Φ·A₄(detector zenith)·S(X)·W (world zenith for Φ/S/W), truth = M r⁰, reco = K(M r⁰). k = Σmeas/Σpred; χ²/dof at k = the same after one normalisation (Pearson, as `E03_null60`).

| station | tilt | N | MIP | bins | k | χ²/dof | **at k** | K σ₂d [°] | M σ₂d [°] |
|---|---|---|---|---|---|---|---|---|---|
| sw_stairs_15m_az61 | 0 | 2e6 | 29 789 | 938 | 0.707 | 4.57 | **1.18** | 2.38 | 0.96 |
| T00_along_t45p | +45 | 2e6 | 10 085 | 632 | 0.694 | 2.75 | **1.12** | 2.39 | 0.78 |
| T13_along_t45m | −45 | 2e6 | 20 527 | 749 | 0.260 | 65.1 | **35.9** | 2.42 | 0.83 |
| T10_along_t45m | −45 | 2e6 | 8 767 | 618 | 0.639 | 3.44 | **1.19** | 2.42 | 0.79 |
| T01_across_t45m | −45 | 2e6 | 7 233 | 592 | 0.578 | 4.06 | **1.18** | 2.40 | 0.74 |
| T03_along_t0 | 0 | 1e6 | 9 305 | 669 | 0.624 | 3.51 | **1.06** | 2.39 | 0.85 |
| T06_along_t0 | 0 | 1e6 | 10 274 | 686 | 0.651 | 3.23 | **1.03** | 2.40 | 0.90 |
| T00_along_t0 | 0 | 1e6 | 13 107 | 699 | 0.653 | 3.95 | **1.09** | 2.39 | 0.90 |

**Shape closes at every station except T13**: χ²/dof 1.03–1.19 after one k, median 9–18 tracks/bin, no dipole in the detector-frame residual map (the signature a wrong frame would give; a mild radial structure remains, issue 4), and a flat residual vs the world zenith (sw_stairs 0.68–0.74 over 3–42°). **Per-station K and M** (68 % radial width of reco−arrival and arrival−sampled slopes in the station frame, ÷1.51) match the standard kernels: K 2.38–2.42° vs 2.35°, M 0.74–0.96° vs 0.86°.

**k ≈ 0.63 is a generator normalisation, not a surrogate bias.** All ten runs used the C01 tight disk (r = 0.479 m); every earlier closure run (E02, E03 null60, S01) used r = 2.0 m. `E03_null60` is the *same station* and closes against this same r⁰ at k = 0.973, χ²/dof 0.957, 231 bins (reproduced exactly here). The measured E07/E03 rate ratio in the *same* bins is **0.667** overall, 0.71 (0–30°), 0.58 (30–40°), 0.32 (40–46°): the tight disk truncates the *scattering-fed* 4-of-4 acceptance, which grows with the rock path (θ and X). The frame, rebase, window and X are tested by the *shape*; the paired anchor (§4) cancels the disk exactly.

## 2. The tilt frame — first Geant4 test in rock

Negative control: the same r⁰ with each tilted station seen through the pre-E07 (azimuth-only, tilt 0) frame. Correct frame vs tilt 0, χ²/dof at k: T00_t45p **1.12 vs 1.75** (k 0.694 vs 0.561), T10 **1.19 vs 2.24** (0.639 vs 0.535), T01 **1.18 vs 1.92** (0.578 vs 0.478) — Δχ² ≈ 400–650 over ~600 bins, k shifting by 12–25 %. The four tilted stations validate the R/Rᵀ tilt frame in rock, at 45°, both signs, off-axis.

## 3. Overburden badges vs S(X) v2 (58.1–119.4 m.w.e.)

All 8 stations carry `S-EXTRAPOLATED` (computed against the *v1* range 58.1–105.8). Against **v2** the fraction of analysed bins outside is 0 (sw_stairs, T03, T06), 18 % (T00_t45p), 33 % (T10), 38 % (T01), **68 % (T13)**. Closure in-range / out-of-range: 0.707/–, 0.687/0.772, 0.660/0.574, 0.595/0.546, 0.664/0.626 — **closure holds inside the fitted X range everywhere**; outside it the prediction is 3–12 % low (T10, T01, T00_t45p, whose extrapolated tails reach 800–900 m.w.e. through the hill).

**T13 fails, as its badge predicted**: k = 0.26, χ²/dof at k = 35.9, driven by the 510/749 bins outside v2 where k = 0.207 (in-range 0.657). The failure is the 5–60 m.w.e. sky it sees from the SW-stair foot (E07_r1 §6.4, Task 42 re-site) — the blue patch at the low-X direction in `E07_closure_stations.png`. T13 stays a deployment gate; its null validates the modelled station only in-range.

## 4. Two-station void anchor (3 m cube at ITM 217415.125, 721141.125, 148.62)

Paired null/anchor runs, same seeds and N (prefix = whole null). Template K(M(r⁰(R−1))), S v2, Rᵀ direction; GLS amplitude with the exact flip covariance (moves −1/+1).

| view | θ_det | pred. excess | a ± σ | χ²/dof | centroid offset | excess z |
|---|---|---|---|---|---|---|
| sw_stairs | 45.5° | **0.6 counts** | −1.94 ± 13.81 | 1.01 | (42 ± 90)° | −1.05 |
| T00_t45p | 8.9° | 13.4 counts | **1.51 ± 1.09** | 1.01 | (0.43 ± 1.94)° | +1.28 |

Joint (2 views) **a = 1.49 ± 1.08**, χ²/dof 0.06. Added to the S01 nine-term joint: **1.108 ± 0.061** (was 1.107 ± 0.062; χ²/dof 0.26, 11 terms) — the E07 terms carry 0.3 % of the weight, so the global anchor is unchanged. The void direction is 34.0 bins (sw) and 20.6 bins (T00) from the pre-E07 R·d direction: the anchor *would* be a decisive Rᵀ test, but it has no statistics.

**3D check.** Design δz = √2 σ_t z²/b = √2·0.0532·21.5²/41.69 = **0.83 m** (z = 21.5 m mean range, b = 41.69 m). The *model* centroids intersect at (−0.80, −0.30, **+0.83**) m from the true centre — the method recovers the depth to the formula's own σ. The *measured* centroids intersect at δz = **−12.0 m** with a 12.9 m ray separation; the realised centroid precision is 90° (sw) / 1.9° (T00), i.e. a depth uncertainty of 12.5 m, so δz is consistent with zero at the *realised* precision (z = −0.96) but 14σ from the design — it carries no information. Both measured rays are noise; the predicted rays meet at the cube.

**The anchor as chosen cannot answer the question.** sw_stairs sees the cube at θ_det = 45.5°, exactly at the 4-of-4 acceptance edge (A₄ 36× below the vertical; 0 measured tracks in the void bin, 1.1 expected from r⁰), so its template integrates to 0.6 counts (σ_a = 13.8). T00_t45p is at a good direction but predicts 13 counts; σ_a = 0.2 there needs ~30× the exposure (6e7 events, ~30 h at 32 threads). Re-choosing a void with a good A₄·S·Φ product in *both* stations is cheaper — the E08 selection score (deficit × sin stereo) contained no rate.

## 5. Issues

1. `⚠️` The tight-disk (0.479 m) normalisation k = 0.63 ± 0.05 must be quoted with every per-station rate: it is a generator/acceptance effect, not a surrogate calibration. Future nulls should use the disk of the closed samples (2 m) or carry k as a generated nuisance.
2. `⚠️` T13 does not close outside S(X) v2 (68 % of its region) — as badged; the deployment gate stands.
3. `⚠️` The anchor is under-powered by ~15–30× and its sw view sits at the acceptance edge; its 3D localisation is unconstrained (only the design formula is validated).
4. `⚠️` k has a residual X trend *inside* the E07 sample (sw_stairs 0.74 at X < 70 → 0.55 at 106–112), the same sign as the halo growth; with one disk per sample it cannot be separated from an S(X) slope error.
5. K/M use the standard kernels grouped by the *detector* zenith (as E03/S01): exact at tilt 0, second-order for the tilted stations.

Figures: `reports/figures/E07_closure_stations.png` (measured/(k·r⁰) in each detector frame), `E07_closure_residuals.png` (k, χ²/dof, residual vs X), `E07_closure_anchor.png` (templates, 3D rays). Reproduce: `uv run python tools/analysis/e07_records.py`, `e07_digi.py`, `e07_closure.py [--only S]`, `e07_void_anchor.py`; `uv run pytest tests/test_e07_closure.py -q` (9 tests).

# E10 — Single void, several sizes, seen by 2–3 tunnel detectors

Status: spec draft, 2026-12-20 (PI). Supersedes the E07 two-station anchor and the E08 anchor choice. Delegation: Claude subagents (Haiku/Sonnet), user directive 2026-12-20.

## Decision this experiment informs
- Is a 2- or 3-detector deployment worth it, and from what void size can it detect and localise (3D) an air void at the chosen site?
- Is the fast model (surrogate) valid for multi-station, off-axis, size-varying void templates? It is validated only for 3 m cubes at 21–28 m.
- Without a Geant4 confirmation, no multi-station capability number can go into the status report or the paper.

## Research question
For one void at a fixed location seen by sw_stairs + T06 (+ T10), what are:
- the per-view and joint detection significance versus void size L and exposure;
- the 3D localisation (δz) versus L;
- and does Geant4 agree with the surrogate templates per view and per size?

## Hypotheses
- H1: per-view Geant4 amplitude a(L) agrees with the S01 joint value 1.107 ± 0.062, within 2σ_stat ⊕ 10 % scale, for L = 2, 3, 4 m in every view.
- H2: two views at 51° stereo localise the void depth to δz ≈ √2 σ_t z²/b; the design value is 1.4 m.

## What went wrong in E07, and how E10 fixes it
| E07 failure | Root cause (evidence) | E10 fix |
|---|---|---|
| k ≈ 0.63, shape χ² excess, sw_stairs ty-dipole −10σ | 0.479 m generator disk truncates the scattering halo; θ/X-dependent (`runs/E10_diag/`, DECISIONS 2026-12-20) | disk r ≥ 2 m; radius read from run meta, no literals; disk-convergence gate in Stage 1 |
| anchor had 0.6 predicted counts | selection score had no rate term; void at the acceptance edge | void chosen by min-view z with a rate term, θ_det ≤ 40.5°, X inside S(X) v2 (`runs/E10_design/`) |
| T13 fails | X < 40 m.w.e. sky: generator floor 7.45 GeV or the surrogate low-X extrapolation | T13 excluded; open item |
| under-powered anchor | N fixed a priori | N sized from a measured Stage-1 paired gain |
| closure.json patched by hand | ad-hoc script | every artifact produced by a shipped tool (done 2026-12-20) |
| sim hit resolution 2 mm vs paper 3.5–4.5 mm | digitisation | Gaussian hit smearing, nominal 4 mm, 3.5 and 4.5 as variants (digitisation only, no Geant4 rerun) |

## Configuration
- **Void:** air cube (D = 0), axis-aligned like E03/E07. Centre at ITM (217401.125, 721136.125, 143.62), committed frame (4.125, 3.125, 14.5) m. Sizes:
  - Geant4: L = 2, 3, 4 m;
  - surrogate only: L = 1, 1.5, and D/D_rock = 0.5.
- **Stations** (existing E07 rebased meshes, g4check passed):
  - sw_stairs_15m_az61: θ_det 19.6°, X 85.1 m.w.e.
  - T06_along_t0: θ_det 31.6°, X 72.5 m.w.e.
  - T10_along_t45m: θ_det 11.6°, X 97.4 m.w.e. (third detector).
  - Stereo angles: sw–T06 51°, T06–T10 65°, sw–T10 15°.
- **Generator:**
  - disk r = 2.0 m (or 3.0 m if the Stage-1 gate fails), centred at the detector;
  - E0 floor as in E03;
  - per-station θ/φ window = a cone of 12.5° half-angle around the station→void line, plus a ≥ 8° margin beyond the void footprint at L = 4. The same window is used for the null and the void runs.
  - The window must be verified against the generator's actual window parametrisation. Implement a θ/φ box if no cone exists; no silent change of flux normalisation (the Φ integral over the window is recorded).
- **Pairing:** per station, one null with N_max. Each void run reuses the null seeds; the null prefix of equal N is used as its pair (E07 §4 method, exact flip covariance).
- **Digitisation:** the standard chain (`digitise_reco.py`, `position3_v1`, `as_fitted`, seed 12345) plus hit smearing σ_hit = 4 mm.

## Stage 0 — implementation (no science runs)
1. Remove the disk-radius literals (`scripts/run_e07.sh`, `tools/analysis/e07_null_plan.py`, `e07_records.py`, `e07_closure.py`). The E10 driver takes the radius from its config; analysis tools read `disk_radius_m` from `rock.root.meta.json`.
2. Per-station cone/box window around a target direction in the generator config (both world and detector frames recorded).
3. Hit smearing in digitisation (configurable σ; σ = 0 reproduces the current output bit-identically).
4. E10 run planner + driver: isolated `runs/E10_*` directories, seeds recorded, a record for each run in `experiments/results.jsonl`, and the output-size estimate printed.
5. Tests:
   - σ = 0 identity;
   - the window contains the void footprint;
   - the disk radius propagates to meta and is read back by analysis;
   - E07 tests still pass.

## Stage 1 — pilot on sw_stairs (cheap; decides Stage 2)
Runs (cone window): null and void at L = 4 m with r = 2 m; null and void at L = 4 m with r = 3 m. N = 2e6 each (adjust to ≤ 6 h total at 32 threads).
Measures:
- (a) disk convergence: rate(r = 3)/rate(r = 2) in the window bins;
- (b) the null closure in the window vs surrogate r⁰ (k, χ²/dof, dipole);
- (c) a(L = 4) and its σ, i.e. the paired gain g = z_paired / z_surrogate-unpaired at equal exposure;
- (d) wall time per event and tracks per event.

Gate:
- |rate ratio − 1| ≤ 2 % (else r = 3 m, re-check r = 4 m once);
- null k within 0.90–1.05 and χ²/dof p ≥ 0.01;
- a(4 m) within 2σ of 1.107.

If the null fails, stop and diagnose (no Stage 2).

## Stage 2 — production
- Per station, the null at N_max plus void runs at L = 2, 3, 4 m. N per L is sized from the Stage-1 g so that σ_a ≤ 0.15 per view (z_paired ≈ 7) at each L.
- Order: sw_stairs, T06, then T10.
- **Budget:**
  - ≤ 60 h wall at 32 threads total, ≤ 50 GB output. The planner prints the estimate before launch.
  - If the estimate exceeds the budget, drop T10 first, then L = 2 at T10/T06, and ask the user before exceeding.

## Phase C — analysis (no Geant4)
- Per view and size: GLS amplitude a(L) with the exact flip covariance; centroid offset; χ²/dof.
- Joint over views and sizes: a common a vs an a(L) slope (size trend). This is the H1 test.
- Capability from the surrogate, scaled by the joint a with a ±10 % scale nuisance:
  - z and L_min(3σ, 5σ) vs exposure (30 d, 90 d, 1 yr; simultaneous detectors, each live the full T);
  - for 1, 2 and 3 stations;
  - for D = 0 and 0.5;
  - with no systematics and with the E04 systematics floor (labelled).
- 3D: localisation from the per-view centroids (measured Geant4 and model) with smearing 4 mm; δz vs L compared with the design formula (H2).
- Sequential deployment (one detector moved, T split): reported as a secondary curve.

## Sanity checks
- The void-run minus null signal sits at the Rᵀ direction (E03/E07 convention).
- Untouched events are bit-identical between pairs.
- Track rates are consistent with E03_null60 (sw_stairs, 2 m disk) in the overlapping bins.

## Acceptance / failure / stop
- **Accept** a view×size when a is within 2σ_stat ⊕ 10 % of 1.107 and χ²/dof p ≥ 0.01.
- **Fail:** any view with a off by > 3σ → report it, with no capability claim for that view. At most one recovery retry, only for a diagnosed implementation fault.
- **Stop** adding Geant4 sizes once L = 2/3/4 agree. Do not add L < 2 m in Geant4 unless the size trend is significant (> 2σ).
- Stop at T10 if it adds < 10 % to the joint L_min at 90 d.

## Artifacts
- `runs/E10_*` (pilot, production, analysis);
- records in `experiments/results.jsonl`;
- `experiments/reviews/E10_results.md`;
- figures in `reports/figures/E10_*`.
- Reviews: `experiments/reviews/E10_r1.md` (spec + implementation, before Stage 1).

## Minimum discriminating experiment
- Stage 1 alone decides the generator settings and the Geant4 event cost. The Stage-2 N is not fixed a priori.
- Three Geant4 sizes are the minimum to test a size trend. Smaller sizes come from the validated surrogate.
- A null per station is needed in any case for the pairing, and it doubles as the closure check at the fixed disk.

## Amendment A (2026-12-20, PI, after Stage 0)
Stage 0 found the cost estimate dominated by the 2 m disk (E03_null60 basis; ms/event figure disputed between 2.5 and 14.9 ms at 16 threads, so Stage 1 measures it). Changes:
- **Window margin 8° → 5°** beyond the L = 4 m footprint. The paired analysis restricts to window − 1.5° (E07 convention) and the templates are computed with the same truncation; K σ = 2.4°, so 5° keeps > 95 % of the L = 4 smeared signal inside. Re-verify the footprint containment by sampling.
- **Stage 1 = 3 runs on sw_stairs:** null r = 2 (N = 1e6), void L = 4 r = 2 (paired, N = 1e6), null r = 3 (N = 2e6, independent seeds). Up to 48 threads if the machine load allows (≤ 12 h wall cap).
- **Disk gate** (statistics-limited): the r3/r2 window rate ratio must be within 2σ of 1 **and** have |central − 1| ≤ 3 %. Otherwise r = 3 m is used, and r = 4 m is re-checked once.
- **Expected signal**, from the surrogate counts scaled to the simulated live time T = N/(Φ_win·A_disk): L = 4 gives ≈ 40 excess tracks per 1e6 events at sw_stairs, so σ_a ≈ 0.15 is expected from Stage 1. L = 2 m needs ≈ 1e7 events per run per station for σ_a ≈ 0.15.
- **Stage 2 targets:**
  - σ_a ≤ 0.20 (z ≥ 5) at L = 2 and ≤ 0.15 at L = 3/4.
  - T10: L = 3 and 4 only.
  - Budget unchanged (≤ 60 h at 32 thread-equivalents, ≤ 50 GB); ask the user before exceeding it.
- **Kept from Stage 0:** `--outside-air vacuum`, as in E03_null60 (the S(X) v2 calibration sample). One void yaw (61°) for all stations: it is a single physical object.

## Amendment B (2026-12-20, PI, after review E10_r1 CHANGES_REQUIRED)
- **M1, pairing at the digitised level:** add an opt-in event-keyed RNG to digitisation (seed = f(run seed, event ID)) for the base chain and the smearing. The default stream must stay bit-identical. Test: paired null/void runs give identical digitised tracks for events the void does not touch. E10 uses keyed mode for every run. Open check, not blocking: whether the S01/E03/E07 paired covariances used empirical flips (these include digitisation noise, so they are valid but less powerful) — to be confirmed.
- **M2, pre-registered pilot outcome:**
  - σ_a(L = 4) > 0.25 → gate (c) INCONCLUSIVE; no Stage 2 sizing from (c) alone.
  - Stage 1 must report the measured paired gain, flips per excess track, and the N needed per size and station.
  - If L = 2 needs more than the 60 h budget, the PI asks the user (options: drop L = 2 in Geant4, drop T10, raise the budget).
- **M3:** the launch gate requires a line `^VERDICT: APPROVE` in the latest E10 review.
- **M4:** per-run digitisation config with the station azimuth/tilt/sign (as `e07_digi.py`), tested for all three stations.
- **M5, window closure tool `e10_closure.py`:**
  - region = straight-line 4-of-4 acceptance ∩ (θ/φ box inset by 1.5° on every side, φ mod 360) ∩ pred ≥ 5;
  - reports k, χ²/dof at k, p, the dipole;
  - templates are restricted to the same mask.
- **Minor fixes:**
  - Smearing target = total resolution 4 mm: σ_add = √(4² − σ_intr²), with σ_intr measured from the null (≈ 2 mm → σ_add ≈ 3.5 mm). The 3.5 and 4.5 mm totals are variants.
  - Default threads = 32, raised only if the measured load allows.
  - Stage 2 nulls use seeds distinct from Stage 1.
  - The disk gate stays coarse (σ ≈ 2 %); a failure → r = 3 m.

## Amendment C (2026-12-21, PI)
- **σ_intr definition:** the RMS of the per-layer hit residual to the straight-line 4-layer track fit on the Stage-1 null, matching the paper's hit-resolution definition (3.5–4.5 mm). σ_add = √(4² − σ_intr²) is fixed from it after Stage 1. Smearing is post-processing on the digitised hits, so the Stage-1 Geant4 runs do not depend on it; the Stage-1 gates are evaluated at σ_add = 0 and at the fixed σ_add.
- **Amendment C revised (r2 F1):** σ_intr = per-layer residual RMS divided by √(1 − h_ℓ), where h_ℓ is the leverage of layer ℓ in the 4-point line fit (layer z 0/6.2/31.5/37.7 cm). It is computed on null tracks with E_arrival > 10 GeV (to suppress multiple scattering) and reported per projection. The r2 follow-ups F2 (state the closure power next to gate (b); resolve the empirical-flip question before comparing a values) and F3 (check the keyed-null reco-kernel width against the standard K) are required in the Stage 1 report.

## Amendment D (2026-12-21, user decisions after Stage 1)
- **Budget raised by the user** to run the full Stage 2 plan at the target precision (σ_a 0.20 at L = 2; 0.15 at L = 3/4):
  - sw_stairs and T06 at L = 2/3/4; T10 at L = 3/4;
  - N per run from `experiments/reviews/E10_stage1.md` (g)
  - ≈ 188 h at 32 threads (≈ 125 h wall at 48 threads); ≈ 10 GB.
  - Order: sw_stairs → T06 → T10; nulls at the L = 2 N (T10: the L = 3 N); seeds distinct from Stage 1.
  - The Stage-1 L4 pair may be pooled with the Stage-2 L4 pair as an independent sample.
- **Smearing (user):** the paper's 3.5–4.5 mm is read as the Gaussian core width. σ_intr ≈ 1.9 mm (truth-residual core, `E10_stage1.md` §f) → σ_add = 3.53 mm nominal, 2.95/4.09 mm variants. Analysis runs at σ_add = 0 and nominal.
- **Stage-1 outcomes carried forward:**
  - k = 0.930 ± 0.022 is carried inside the ±10 % scale nuisance and re-measured with the Stage-2 nulls (3× more statistics);
  - the sw_stairs centroid ty offset (−2 to −2.5σ) is re-checked with Stage 2;
  - the keyed K width is 2.42° vs 2.35°: templates use the measured keyed kernel.

## Amendment E (2026-12-26, PI, after review E10_results_r1; post hoc, declared as such)
- **Geant4 Phase C primary region is θ_det < 36°.** This was adopted *after* seeing the Phase C nulls: the analytic A₄ under-predicts near the acceptance edge (T06 null +47 % at θ_det 44–46°, 36 % rms). Because the cut is post hoc, every Geant4 result also reports the full-mask value (joint a 1.234 ± 0.079 vs 1.243 ± 0.080 at 36°). The cut affects only T06, which keeps ≥ 88 % of the template weight.
- **The capability (fast-model) analysis keeps the 40.5° acceptance.** The 36° cut changes L_min by < 0.4 %.
- **Closure gate (b) failed on all three Stage 2 nulls.** Acceptance of the void terms is therefore conditional on the Amendment D shape floor. The common-a σ is statistical only; k spans 0.92–1.06 and anticorrelates with a.
- **Capability L_min is reported as a bracket over floor models:** stat-only, E04, poly (detrended-residual rms per view), and diag4 (4 % per-bin diagonal floor, bin-size dependent), plus a correlated-between-stations sensitivity. Deployment δz values are statistical-only and asymptotic. They exclude the template-vs-Rᵀ centroid shift (0.3–0.4 m) and the T10 ty offset.

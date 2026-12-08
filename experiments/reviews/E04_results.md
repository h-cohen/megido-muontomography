# E04 results — correlated systematics and systematics-robust blind detection

**APPROVED r2 (2026-12-06) — PROVISIONAL (systematics model)**

**Round 2** (r1 blocker + 6 issues fixed). 11-scenario grid on the **E02 station**, no Geant4;
10^4 null and 10^3 signal toys per exposure, 4 methods, 6 sizes, 11 exposures (6 h - 10 yr). Traces
to `runs/E04_main_r1/`, `runs/E04_systematics_r1/`, the registration
`runs/E04_registered_r1_20261206T1643Z.json`, the window study `runs/E04_window_r1/`, the record
`E04_main_r1`, figures `reports/figures/E04_*.png` (5, regenerated). Round-1 dirs kept unchanged.

## Headline
* **Blind detection survives only where the corrected inhomogeneity is weak.** Adopted (b′):
  L_min = 1.70-2.00 m at 30 d, 1.72-1.76 m at 90 d, 1.70-1.75 m at 1 yr for δ = 1 % (any ℓ) and
  δ = 3-5 % at ℓ = 10 m. For **δ ≥ 3 % with ℓ ≤ 3 m it reaches nothing at any exposure** (power at
  L = 2 m ≤ 0.37, peaked at 90-180 d and falling after).
* **The r1 "inhomogeneity ≤ 0.11 m, not limiting" claim does not survive.** #4 is sub-dominant for
  δ ≤ 1 % (ΔL_min ≤ 0.2 m at 30 d, ≤ 0.05 m at 1 yr) and for δ ≤ 5 % at ℓ = 10 m, but is *the*
  limiting systematic at δ ≥ 3 %, ℓ ≤ 3 m: 0.68-1.11 % projected rms per 1 % δ against a 2 m
  void's 6.9 % central signal (9.5 % peak), and the 3 % field's pooled per-bin p99 is 5.8 % (per-realisation peak p99 = 8.8-9.8 % — the void-like scale).
* **Blind power is non-monotonic in exposure** (δ3ℓ3, L = 2 m): (b) 0.15 (30 d) → 0.64 (90 d) →
  0.89 (1 yr) → 0.15 (10 yr); (b′) 0.03 (30 d) → 0.26 (90 d) → 0.37 peak (180 d) → 0.34 (1 yr) →
  0.075 (3 yr) → 0.006 (10 yr); (c) 0.53 (30 d) → 0.41 (1 yr). The null threshold keeps
  rising (b′: 6.9 → 8.2 → 10.5 → 13.8 at 30 d / 1 yr / 3 yr / 10 yr) from a residual model-error
  floor, so **no blind reach is quoted beyond 1 yr** — the blind reach is flat from ~90 d
  (systematics-limited saturation), so exposure beyond ~3-6 months buys nothing from one station.
* **Targeted channel survives**: Z_A(2 m, 1 yr) = 16.4 (b), 10.9 (b′), 13.9 (c) vs 27.4 at σ = 0;
  T_det(3σ) 2 m in 2-3 d, 1.5 m in 11-20 d, 1 m in 4-8 mo, 0.7 m in 2.4-8.5 yr (**Asimov model
  extrapolation, optimistic beyond ~1 yr** — the residual model-error floor is not in V; the
  "no reach beyond 1 yr" scope applies to the blind channel only).
* **σ = 0** 1.47 / 1.22 / 0.91 m (30 d / 90 d / 1 yr); recovery at 1 yr 0.53 (b), 0.53 (b′), 0.55 (c)
  on the smooth scenario (no-reach cells excluded, so the δ ≥ 3 % loss is understated).

## Round-1 fixes
**Projection (issue 1, blocker).** Columns were `ix + nx(iy + ny*iz)` while `project` flattens C
order — a permutation of the 201x201x103 box that summed quasi-independent voxels. Now C order with
a shape assertion; three regression tests pin it (direct 3-index line integral, exact to 1e-9 on a
non-cubic box; slab amplitude vs the finite-path Gaussian formula; real E02 station rms):

| ℓ [m] | dX rms centre [m.w.e.] | analytic ρ√(2Lℓ√(π/2)) | per 1 % δ map rms | centre bin | r1 (scrambled) |
|---|---|---|---|---|---|
| 1 | 16.5 | 20.1 | 0.385 % | 0.397 % | 0.171 % |
| 3 | 27.9 | 34.8 | 0.675 % | 0.672 % | 0.193 % |
| 10 | 54.4 | 63.6 | 1.113 % | 1.311 % | 0.341 % |

0.80-0.86 of the continuum formula is the expected 0.5 m discretisation. #4 is **2.3-3.3x** the r1
value; r1's re-estimate (0.39/0.65/1.16 %) was right. **Truncation (issue 4):** (b′) carries #4 at
**99.9 %** (rank 488/201/28 for ℓ = 1/3/10 m, from 512 independent fields) and #5 at 99.9 % (rank
128, was 78); the remainder enters as a diagonal covariance in the blind *and* targeted channel
(per-bin sd 0.04-0.09 % + 0.03 %). The 10 yr (b′) threshold falls by 0-25 % (18.0σ → 13.8σ in
d3ℓ3, 24.0σ → 22.2σ in d5ℓ1): damped, not removed — hence no reach beyond 1 yr.

## The systematics model as implemented (per-toy 1σ amplitudes)
Global norm 15 %; spectral (per-event `E^-Δγ`, ±0.05) 17 % mean rate change; density (δρ = 0.2 g/cm³
through S(X)) 12 %; #4 0.39/0.68/1.11 % map rms per 1 % δ (ℓ = 1/3/10 m, 16 sub-rays, 0.5 m grid);
#5 LiDAR (0.2 m GRF, ℓ = 5 m, 128 modes) 0.6 % median per bin; pose (az/tilt ±0.5°, pos ±0.05 m)
4.6/4.2/1.3 %; dipole (6.4 % p-p, dilution 0.513) 1.5 %; template MC 5.7 % (L=2) to 41 % (L=0.3).
Smooth "26 % block" = √(0.15² + 0.17² + 0.12²) = 0.25.

## Registration (null toys only)
`runs/E04_registered_r1_20261206T1643Z.json` (16:44Z, 300 toys/config, code sha256). Re-registered
because the fixed towers change (c)'s null fields; **k = 6** again by the fallback
(ρ₁ = 0.307/0.237/0.178, v/v_Poisson = 13.7/8.1/4.8 for k = 2/4/6). Supersedes
`runs/E04_registered.json` (13:55Z) and its two invalid null-only attempts.

## Calibration (484 gates, α = 0.01)
**3 fail** (0.6x the 4.8 expected): d1ℓ3 (a, 3 d), d1ℓ10 (b′, 1100 d), d5ℓ3 (a, 180 d); **no
adopted-method failure at 30 d / 90 d / 1 yr** (r1's statement was wrong: its records had 7 —
d1ℓ1 b/b′ at 180 d, d3ℓ10 c at 1 yr, d5ℓ3 b and b′ at 30 d, b′ at 180 d, a at 10 yr — incl. the
adopted method at a measurement exposure). Thresholds at 30 d / 1 yr:
(a) 5.3-63.3 / 4.5-62.0; (b) 5.2-12.6 / 5.2-31.5; (b′) 5.2-7.0 / 5.2-10.5; (c) 5.0-8.5 / 4.5-11.7.
(b′) is the most stable (null p90 4.6-4.9 vs 4.6-7.7 for (b)); (a) is insensitive, not
miscalibrated. Below 1 d (b′) is degenerate (columns ≈ masked bins; d3ℓ3 at 6 h: null max-Z 112).

## Blind reach (50 % power) [m], adopted (b′), (b) in brackets
| scenario | 30 d | 90 d | 1 yr |
|---|---|---|---|
| none, σ = 0 | 1.47 | 1.22 | 0.91 |
| smooth, no #4 | 1.80 | 1.72 | 1.72 |
| δ1 %, ℓ1 m | 1.95 [1.84] | 1.76 [1.73] | 1.75 [1.70] |
| δ1 %, ℓ3 m | 2.00 [1.88] | 1.74 [1.73] | 1.73 [1.71] |
| δ1 %, ℓ10 m | 1.80 [1.81] | 1.73 | 1.70 [1.71] |
| δ3 %, ℓ1 m | nr | nr | nr |
| δ3 %, ℓ3 m | nr | nr [1.88] | nr [1.76] |
| δ3 %, ℓ10 m | 1.83 [nr] | 1.73 [1.76] | 1.72 [1.73] |
| δ5 %, ℓ1 m | nr | nr | nr |
| δ5 %, ℓ3 m | nr | nr | nr |
| δ5 %, ℓ10 m | 1.85 [nr] | 1.73 [nr] | 1.71 [1.78] |

`nr` = calibrated but power < 50 % at L = 2 m. Blind detection from this station is possible for
δ ≤ 1 % (any ℓ) and δ ≤ 5 % at ℓ = 10 m; for δ = 3 %, ℓ = 1 m only through (c), for ℓ = 3 m through
(c) or (b); **nothing** for δ = 5 %, ℓ ≤ 3 m (the Part 2 case). (b) is no fallback where #4 is
strong: 31.5σ at 1 yr (d5ℓ1).

## Targeted reach (3σ, expected templates, d3ℓ3, template MC included)
| L [m] | a flat 2 % | b | b′ | c | σ = 0 |
|---|---|---|---|---|---|
| 0.5 | nr | nr | nr | nr | 5.0 yr |
| 0.7 | nr | 2.4 yr | 8.5 yr | nr | 11 mo |
| 1.0 | nr | 4 mo | 8 mo | nr | 2 mo |
| 1.5 | 17 d | 11 d | 20 d | 10 d | 7 d |
| 2.0 | 2 d | 2 d | 3 d | 2 d | 1 d |

Z_A(2 m, 1 yr): a 9.3, b 16.4, b′ 10.9, c 13.9, σ = 0 27.4. The correct #4 covariance now costs
~33 % of the targeted significance (r1's buggy covariance had no overlap with the signal).

## Window study (r1 Q3: does a wider fit window buy reach?)
`runs/E04_window_r1/` — d3ℓ3, 30 d, 3000 null toys, fit and scan limited to tan θ ≤ tan(window):

| window | signal inside | Z_A(2 m) b / b′ | thr b / b′ | Z_A/wide | thr/wide | reach/wide |
|---|---|---|---|---|---|---|
| 11° | 0.967 | 7.99 / 6.00 | 6.47 / 5.02 | 0.95 / 0.93 | 0.71 / 0.83 | 1.34 / 1.12 |
| 17° | 0.977 | 8.20 / 6.32 | 8.03 / 5.37 | 0.97 / 0.98 | 0.88 / 0.89 | 1.11 / 1.10 |
| 30° | 1.000 | 8.38 / 6.41 | 8.78 / 5.72 | 1.00 / 0.99 | 0.96 / 0.95 | 1.03 / 1.05 |
| 44° | 1.000 | 8.43 / 6.45 | 9.11 / 6.03 | 1 / 1 | 1 / 1 | 1 / 1 |

Widening 17° → 44° recovers only +2-3 % of Z_A (98 % of the signal is already inside 17°) while the
look-elsewhere threshold rises 11-14 %: the blind reach is ~10 % *worse* at the full window (r1 saw
13 %). A narrow window helps only when the search region is known. **The E03 θ ≤ 60° map will not
buy back reach; the levers are external constraints on the 26 % norm/spectral/density block (flux,
spectrum, geophysics) and multiple stations.**

## Signal absorption and stop criteria
(c) absorption: k = 2: 0.20, k = 4: 0.32, k = 6 (registered): 0.45-0.46 central / 0.44-0.47 median
over locations; a pure order-≤2 field is absorbed 1.00 (the k = 2 grid was not re-run). The spec's
literal stop clause "no method calibrated for δ ≥ 3 %" is **not** triggered (every method passes its
KS gate), but the reach clause is: with the adopted method δ ≥ 3 %, ℓ ≤ 3 m gives no blind
detection; only the non-adopted (c) (45 % absorption; 1.83-1.87 m at ℓ = 1, 1.97-1.98 m at ℓ = 3)
and, at ℓ = 3 m, (b) (1.76-1.88 m) reach there. Report "not achievable from one station" for
δ ≥ 5 %, ℓ ≤ 3 m, marginal for δ = 3 %, ℓ ≤ 3 m. (c) recovers 86 / 73 / 55 % of the σ = 0 reach.

Figures: `E04_calibration.png` (null max-Z at 30 d) · `E04_blind_power.png` (power vs T) ·
`E04_Lmin.png` (L_min vs T for (b′), recovery) · `E04_targeted.png` (T_det vs L) ·
`E04_absorption.png` (absorption, post-fit pulls).

## Caveats
* **Projection and estimator**: the smoothed null map is the expectation and its MC error is not
  propagated (E02's claim-grade treatment); Z_A is the matched-filter value while the blind scan
  uses top-hat windows (radius 1-8 bins), whose realised median max-Z is 0.55-0.65 of Z_A for
  L ≤ 2 m. Blind tables use the toys.
* **Opacity**: per-bin mesh vs Geant4 `opacity_before_mwe` agrees to ≤ 1 % in every tan ring
  (0.996/0.998/0.995/1.003/1.000/0.996); the earlier "20 % at tan θ > 0.7" was an
  unweighted-vs-track-weighted ring-mean artefact (r1 Q4), not a mesh error.
* **Mask and grid**: bins with ≥ 1 expected count (95 % at 30 d); L_min interpolated in log L
  (bracket ≤ 1.33x); #4 uses 200 unit-δ realisations per ℓ shared across δ (cells not independent).

## Issues / next actions
1. δ ≥ 3 %, ℓ ≤ 3 m is the wall: it needs multiple stations (Part 2) or an external density prior
   that lowers δ, not more exposure. 2. Propagate the null-map MC error for one end-to-end row.
3. The rising (b′) threshold at T > 1 yr is a residual model-error floor (linearisation + 0.1 %
   truncated variance); resolve before a 3-10 yr claim. 4. The V6 manifest
   `tools/viewer/studies/E04.json` is still not written (task forbids touching `tools/viewer`).

# E03 results — dense single-station atlas (surrogate only, no Geant4)

Task 49, 2026-12-07; r1 fixes 2026-12-08. Station `sw_stairs`, horizontal (az 61°), 3° bins, tan θ ≤ 0.9695 (the
E02/E04/null60 37×37 grid). Reference null **r⁰ = surrogate** `K(M(Φ A S(X)))`, S(X) **v2** (valid 58.07–119.4
m.w.e.), the `validate.py` step-1 chain (null60 reco closure 0.973/3° bin); r⁰ = 0.4386 Hz over the grid vs 0.4198
measured (+4.5 % carried template-scale nuisance). Written: `tools/analysis/e03_atlas.py`, `runs/E03_atlas/`,
`reports/figures/E03_atlas_*`, this file, `results.jsonl` (records `E03_atlas_*`).

## 1. Grid computed

α ∈ {0, 10, 20, 30, 40, 45}°, φ ∈ 8 site-frame azimuths (α = 0 azimuth-free, stored once), D/D_rock ∈ {0.25, 0.5,
0.75}, L ∈ {0.3, 0.5, 0.7, 1.0, 1.5, 2.0} m + 3.0 m: **123 (α,φ,D) cells, 868 templates** (861 atlas + 7 for the
E02 cross-check cell). α = 50/60° **not computed** (no acceptance for a horizontal station; W′ → 0 at tan θ ≈ 1.02,
the Part-2 tilted-station case). **Cover ≥ 1 m: nothing dropped** (min 4.71 m to surface, 1.47 m to tunnel
ceiling). D_rock = 28.1–54.0 m, X = 53.7–142.1 m.w.e.

## 2. Method (per configuration)

* **Q1 targeted** — Asimov median Z of the void template against the null with the **E04 (b′)** variance
  `diag(b + b²·resid) + U Uᵀ` (b = r⁰T, U = parametric nuisances + truncated #4 eigenbasis); the surrogate template
  is deterministic (no template-MC term), the amplitude enters as a = 1.107. T_det(3σ, 5σ) by log-T interpolation.
* **Q2 blind** — E04 method (b′): 3° grid, top-hat radii {1,2,4,8} bins, mask b ≥ 1, **global 3σ threshold** from
  KS-gated null toys (5000 for the 120 main rows, **2×10⁴** for the 66-row representative subset); power from 150
  signal toys per (config, L, T) at {30 d, 90 d, 1 yr} + the ×1.637 flux-optimistic points (exact, T → 1.637T).
* **Q3** — 2-parameter CRLB of a template position fit under the same V (radial 1σ), gated on Z_A ≥ 3, and the
  line-of-sight ambiguity ΔD = the range of D′ with Z_A(D′) ≥ Z_A(D) − 1.

**Thresholds** (b′, δ = 1 %, ℓ = 3 m, **N = 2×10⁴**, tail fit valid with 200 exceedances rather than ~7):
8.33 [8.18–8.49], 9.22 [9.09–9.35], 13.56 [13.28–13.79]σ at 30 d/90 d/1 yr (surrogate map); 6.61 [6.52–6.70], 7.02
[6.92–7.13], 8.86 [8.68–8.98]σ (E02 measured null `r0_null`, E04's known-null projection, 6°-smoothed). Brackets
are 68 % percentile-bootstrap intervals of the estimator, covering toy sampling only: the 90 d surrogate value moved
8.95 → 9.22 from 5000 to 2×10⁴ toys (~3 % method scatter; at 5000 toys the empirical quantile rested on ~7 tail
toys). Flat rows, 90 d: 4.90 [4.86–4.94] (0 %), 4.64 (1 %), 4.65 (2 %), 4.50 (5 %), 4.25σ (6 % floor); 0/66 high-N
and 1/102 5000-toy rows fail KS.

## 3. Q1 targeted atlas — L_min(3σ) at 90 d [m], median over φ (n/8 azimuths reaching)

| D/D_rock | α=0 | 10 | 20 | 30 | 40 | 45 |
|---|---|---|---|---|---|---|
| 0.25 | 0.83 | 0.88 | 0.97 | 1.14 | 1.53 | 2.07 (8/8) |
| 0.50 | 1.19 | 1.27 | 1.42 | 1.68 | 1.85 (7/8) | 2.22 (4/8) |
| 0.75 | 1.60 | 1.62 | 1.82 | 2.07 | 2.00 (4/8) | 2.36 (2/8) |

The φ spread is large (α = 30, D = 0.5: 1.17–2.19 m); full L_min(α,φ,D;T) in the table. L_min(3σ) at the zenith,
D = 0.5: 1.47/1.19/1.04 m at 30 d/90 d/1 yr (0.3 m row bin-average limited, Z ∝ L²·⁵–³). Flat-σ, 90 d, D = 0.5,
α = 0/30/45°: σ = 0 → 1.03/1.43/2.05 m; 1 % → 1.14/1.49/2.07; 2 % → 1.36/1.65/2.10; 5 % → 1.91/2.05/2.26; 6 %
floor → 2.04/2.18/2.32 (saturation).

## 4. Q2 blind atlas — the threshold, not the signal, sets the reach

With the **surrogate** null the blind reach is flat and saturated: L_min(50 %, δ = 1 %, ℓ = 3 m, 90 d) = 2.38
[2.36–2.39] m at the zenith, 2.43 (10°), 2.42 (20°), 2.44 (30°), 2.54 m (40°), not reached at 45° — only the 3 m
context size is blindly detectable in 90 d anywhere in the acceptance. Power at L = 3 m (90 d): D = 0.5: 1.00 (0°),
1.00 (10°), 0.90 (20°), 0.47 (30°), < 0.01 (40–45°); D = 0.75: 1.00, 0.91, 0.52, 0.08; D = 0.25 ≤ 0.32 (top-hat
radii cannot match a 12–24° footprint). Power at fixed L is a near step in the threshold: the +0.27σ tail-fit
correction at 90 d moved azimuths across the detection edge, so no Q2 reach is a claim.

**The gap is a (b′) linearisation floor, not the null shape.** Surrogate r⁰ stays the validated reference (E07
Amendment A). The E02 measured null (`r0_null`, **Gaussian-smoothed σ = 2 bins = 6°**) is E04's map and reproduces
E04 — L_min(50 %) = 2.34 [2.32–2.37] / **1.82 [1.80–1.83]** / 1.73 m at 30 d / 90 d / 1 yr vs 2.00 / 1.74 / 1.73 m
— so the **E02-null branch is the optimistic one**; its threshold is 26–53 % lower than the surrogate's (30–58 %
at 5000 toys), costing +0.56 m in L_min at 90 d. Mechanism: the pose nuisance columns are the map's own
log-gradient ∇ln b (amplitude ×1.30 of the measured 5.4/5.0 %) and the toys' nonlinear remaps (bilinear pose,
nonlinear S(X)) leave residuals outside the linearised nuisance span, so the floor grows with map steepness and T.
Controlled 300-toy tests (90 d, d1l3): surrogate median max-Z 4.07 vs measured 3.68; surrogate smoothed at
r₀_null's own 6° → 3.56 (below measured); *linear* Gaussian draws from the same covariance → 3.56 vs 3.44, gap
gone. Threshold ratios 1.26/1.31/1.53 (30 d/90 d/1 yr) and the faster T-rise (sur ×1.63 vs meas ×1.34) are the
floor's signature (E04 issue 3). Flat rows (90 d, D = 0.5): σ = 0 → 1.22/1.43/1.73/1.85/2.49 m at
α = 0/20/30/40/45°; 1 % → 1.89/2.20/2.05/2.05/2.45; 2 % → 2.45 flat; 5 %/floor → nr. **Flux:** ×1.637 buys Q1
L_min −0.08/−0.15/−0.21 m and Q2 nothing (2.38→2.36 m); **a = 1.107** (S01): T_det ×1/1.30 → L_min −4 %.

## 5. Q3 localisation (90 d, D = 0.5, (b′) variance)

σ_α (68 %, radial) for a *detected* L = 2 m void: 0.38° (α = 0), 0.43 (10°), 0.53 (20°), 0.49 (30°), 0.60 (40°),
0.80 (45°), i.e. 0.10–0.32 m lateral; L = 1 m is not detected at 90 d (Z_A ≤ 1.8). **The line-of-sight ambiguity is
the single-station wall:** ΔD(ΔZ_A ≤ 1) = 12.2 (L = 2 m, α = 0) to 30.4 m (45°), 24–33 m for L = 1 m — 0.8–1.0 of
the whole D_rock range.

## 6. Hypotheses

* **H1 (rate ~ cosⁿα × survival, L_min steep beyond 40°) — SUPPORTED, other mechanism.** The reco null rate at 45°
  is **0.87 % [0.48–1.78 %] of the zenith rate** (factor 110), i.e. cosⁿ with n ≈ 12–17, far steeper than cos²α ×
  S(91)/S(66) ≈ 0.34, because the **contiguous four-layer acceptance (W − D|t|)** collapses at tan θ → 1; the rate
  and n are model predictions, not measurements. L_min(3σ, 90 d, D = 0.5) 1.19 → 1.68 (30°) → 2.22 m (45°); 4/8
  azimuths reach 3σ at 45°; steep part α ≳ 35–40° (blind power at 3 m 0.90 → 0.47 → < 0.01, 20°→40°).
* **H2 (closer voids easier; very close hurt by aperture/kernel) — SUPPORTED (Q1), REVERSED (Q2).** At fixed L the
  deficit grows as the footprint solid angle ∝ L²/D²: Z_A (L = 2 m, 90 d, α = 0) = 49.2 (D = 0.25), 19.1 (0.5),
  10.0 (0.75) → L_min 0.83/1.19/1.60 m, compressed w.r.t. the 1/D law at both ends (35 cm aperture + 2.35° kernel
  near; 3° bin far). Blind prefers D = 0.5–0.75 (power at 3 m 0.32 vs 1.00 at D = 0.25).
* **H3 (azimuth matters through the terrain) — SUPPORTED.** α = 30°, D = 0.5, L = 2 m, 90 d: Z_A 4.95 (φ = 0, N) to
  16.2 (φ = 225, SW), factor 3.3, ordered by D_rock; the polar maps show the reachable region skewed to SW/W.

## 7. Acceptance checks

* **Monotone in L:** Z_A — **0 violations in 5952** (config × T); power has 7 (cell, T) decreases in 1116, all at
  the L = 2 → 3 m step with D/D_rock = 0.25 (footprint > 24° top-hat, max −0.18) — a scan artefact, not a reversal.
* **Smooth in α:** max |ΔL_min| between adjacent α is **0.84 m (40 → 45°)**, 20/138 pairs > 0.5 m, all at α ≥ 40
  where the rate drops ×23 per 10° and the model is least validated (issue 3); no other structure.
* **E02 cross-check (α = 0 at the E02 geometry, 14.60 m): consistent at L ≥ 1.5 m; L ≤ 1.0 m inconclusive.**
  Template sums vs E02: 1.02, 1.17, 0.92, 1.18 for L = 2.0, 1.5, 1.0, 0.7 m (shape corr 0.79–0.95; 1.7, 3.1 at
  L = 0.5/0.3 m, baseline MC-limited). T_det(3σ, σ = 0): 1.72 d (E02 1.40), 7.09 (6.70), 92.7 (53.5), 352 (350),
  1056 (2009); all ratios (1.23/1.06/1.73/1.01/0.53) sit inside the carried **±0.47 S01 template scale** (~factor
  2 in T), so only L ≥ 0.7 m passes; **L = 1.0 m (1.7× in T) and 0.5 m (1.9×) are cross-check-inconclusive**.
  Blind: 1.22/0.88 m at 90 d/1 yr vs E02's 1.2/0.85 (σ = 0); 1.35 vs 1.4 m at 30 d.
* **E04 cross-check (measured null): 2.34 / 1.82 / 1.73 m vs E04's 2.00 / 1.74 / 1.73 m at 30 d / 90 d / 1 yr.**
* Analytic Φ(Z_top − threshold) vs the toys: bias −0.03, rms 0.21, 19 924 cells — a cross-check only.

## 8. Badges and issues

Per template (868): **748 in-range, 99 with X − ΔX < 58.07 m.w.e., 21 with X > 119.4 m.w.e.** (S v2); **336 at
α ≥ 40°** (MSc kernel from θ_sampled ≤ 40° events); **251 touching the grid edge** (57×57 re-check to ≤ 5 %).

1. **The blind atlas is (b′)-linearisation-limited, not null-shape-limited** (§4): surrogate r⁰ stays the
   validated reference (E07 Amendment A), the E02 6°-smoothed null is the optimistic branch. Resolve with the E07
   per-ring and per-bin-gradient closures and 2nd-order/orthogonalised pose columns, not a per-station Geant4 null.
   Q2 L_min has 68 % bootstrap intervals, the threshold 68 %/90 %; the reach is still not a claim.
2. S(X) v2 extrapolated above 119.4 and below 58.07 m.w.e. (21 cell centres, 99 templates; the 90–100 m.w.e.
   two-sample 32 % discrepancy, E03_null60 §2, propagates to α > 38°). α = 40–45°: the null60 closure shows
   +26.5 % at 42–45.5° (acceptance-edge background) missed by the model → those L_min are lower limits.
3. The Q2 top-hat radii mismatch extended footprints (D = 0.25, Z_A up to 2.7× the realised top-hat Z); a
   template-matched scan statistic would sharpen the blind map.
4. No range from one station (§5); the two-view design formula (PROGRAM §1b.3) is the Part-2 answer.
5. Projection only: r⁰ 4.5 % high vs the measured acceptance, a = 1.107 ± 0.062, S 15–20 % above 90 m.w.e.

## r1 fixes (2026-12-08)

* §4 and issue 1 rewritten: the Q2 gap is a (b′) linearisation floor (pose columns ∇ln b, nonlinear toy remaps
  outside the linear nuisance span), not a null-shape problem; surrogate r⁰ stays the reference (E07 Amendment A).
* Q2 thresholds re-estimated at N = 2×10⁴ for the 66 representative-subset rows (`nulls_hi.json`; tail fit valid,
  200 exceedances) with 68 %/90 % bootstrap intervals; `e03_atlas.csv` gains `value_lo`/`value_hi` (68 % bootstrap
  on Q2 L_min, from the 100–150 signal toys) and `viewer_safe` (22 453/76 234 true: Q1 α ≤ 30° 22 272, Q3 detected
  181, Q2 0), both documented in `schema.json`.
* Records and wording: `E03_atlas_nulls_hi` added, `E03_atlas_q2`/`_results` re-run, `E03_atlas_q3`
  `sigma_deg_median` NaN → null (3.55°; 2/372 singular Fisher rows), `nulls.json` kept for non-representative
  rows; ±0.47 S01 scale named, L ≤ 1.0 m cross-check inconclusive, 34–58 % → 26–53 %, "T_det 1.47 m" → L_min(3σ).

Figures `reports/figures/E03_atlas_*.png` (L_min 3σ polar, blind L_min 50 % + power, L_min vs α, localisation).
Table `runs/E03_atlas/e03_atlas.csv` (76 234 rows, schema/badges/intervals/`viewer_safe` in `schema.json`) with
`checks.json`, `nulls.json`, `nulls_hi.json`, `configs.json`, `templates.npz`. Reproduce `--stage
build|q1|nulls|q2|q3|report` (≤ 8 procs, ~30 min including the high-N null subset).

# E03 anchor — first off-axis surrogate test (a30cross) + nested-window tripwire

Task 46, 2026-12-07. Inputs `runs/E03_{ref,void}_a30cross` (2.3e6 each, seeds 31415/27182, window θ 10–50°, φ 174–214°) and
`runs/E03_{ref,void}_a30cross_w25` (0.2e6, reseeded 73311/90210, +5° window), digitised with the standard chain (seed
12345); the four run records already existed (driver schema, status ok) and were not rewritten. **No Geant4, no edits to
`sim/`, the specs, the state files or the viewer, nothing committed.** Analysis `tools/analysis/e03_anchor.py` →
`runs/E03_anchor/`; records `E03_anchor_pairing`, `E03_anchor`, `E03_anchor_tripwire`.

Geometry: horizontal `sw_stairs` (az 61°), 3° tan grid, tan_max 1.0 (37×37); void L = 3 m at 14.16 m, tan (0.4222, −0.3938)
= (θ, φ) = (30.0°, 194.0°), radius 8.5°. Analysed region = bin centres ≥ 8° inside every window edge: **53 bins** (θ
18.6–41.7°, φ 182.6–205.5°; window 165 bins). Template = fixed chain `K(M(r0(R−1)W))`, S(X) **v2**, sampled-space window,
direction from `Station.local_slopes` (**Rᵀ**, E07 issue 1).

## 1. Pairing sanity — passes

| pair | common rows | generator columns | differ >15° from the axis | >12° |
|---|---|---|---|---|
| main | 15499 | **all bit-identical** (pdg, E0, θ₀, φ₀, disk r) | **0 / 5039** | 5 / 7989 |
| w25 | 1400 | all bit-identical | **0 / 640** | 0 / 886 |

The 5 main-pair events differing at 12° sit at 12.0–12.9° with median |Δrock| 1.45 m: they graze the cube through the
scattering tail, so the cone margin must be ~13° (an off-axis void also breaks the zenith-only criterion of
`e02_pairing.py`; the axis angle is used). Rows present in only one run are **98.9 % (ref) / 98.8 % (void)** inside 15° of
the axis (2295 / 3034): all pair-breaking is in the cone, and the `_w25` references share no rows with the main one. Paired
flips (whole window): **726 vanish, 889 appear, 422 move** (n = 2037); analysed-region MIP counts 1346 (ref) → 1484 (void) =
+138 net counts, the rock deficit.

## 2. Measured paired Δr vs the surrogate — agrees with the fixed model

- **Amplitude** (GLS, exact event-level flip covariance, moves −1/+1, separate exposures): **a = 1.24 ± 0.32** (3.9σ from
   zero). **Shape χ²/dof = 1.21** (60.5/50, p = 0.15, rank 51/53); the move-blind diagonal variance gives 1.21 ± 0.37. Whole
   window (137 bins): a = 1.13 ± 0.28, χ²/dof 1.14 — the inset rule does not bias the result.
- **Total excess** in the analysed region: **(1.93 ± 0.50)×10⁻³ Hz, z = 3.8** (1292 region-crossing flips) vs 1.47×10⁻³ Hz
   predicted → measured/predicted **1.31 ± 0.34**.
- The statistic the plan sized on (E03_r1 §3), 3×3 at the predicted bin: d = (5.2 ± 2.8)×10⁻⁴ Hz vs μ = 5.9×10⁻⁴ → a = 0.88
   ± 0.48 (realised σ_a 0.48 vs the plan's 0.40); 5×5: a = 1.35 ± 0.44.

## 3. Localisation — the excess sits at the fixed direction (the R/Rᵀ test)

- Template-weighted centroid: measured (25.62, 11.11) vs predicted (25.81, 10.63) bins → **offset (−0.18, +0.48) bins =
   (−0.010, +0.025) tan, z = (−0.6, +1.7)**, i.e. **1.22° ± 1.20°** (ratio delta method on the flip covariance). Shift scan
   (±5 bins): **best shift (0, 0)**, z = 4.15, Δz² per shifted bin 3.5 (tan x) / 2.0 (tan y) → position σ 0.3–0.7 bins.
- **Old (buggy) direction**, for the record: `R d` gives tan (−0.558, −0.149) = (30.0°, 316.0°), bin (7, 15) — **19.6 bins**
   from the fixed one. The pre-E07 code used it to place the evaluation window, so its template is identically zero there
   (max|R−1| = 0, max|μ_old| = 0): it would have predicted *no* signal anywhere, not a shifted one — decisive for issue 1.

## 4. Nested-window tripwire (w25 vs main, independent seeds) — does not fire

52 common analysed bins: **χ²/dof = 1.06 (55.0/52, p = 0.36)**, mean z = 0.03, **max|z| = 2.71 < 3** → **pass**. Σ Δr ratio
w25/main = 0.75; the w25 amplitude in the common bins is a = **0.28 ± 1.40** (σ 4.4× the anchor's) — as predicted (E03_r1
§1) it has no power against a 5–10 % edge bias; the edge guarantee remains the 8° inset plus the sampled-space window (+5°
never reaches the footprint).

## 5. Joint amplitude

E02's six sizes (S v2, `E03_null60_S01_recheck`) in inverse variance reproduce the S01 joint exactly (**1.670 ± 0.531**,
validating the combination); with the anchor **a = 1.356 ± 0.274** (7 terms). Off-axis vs zenith anchor: 1.24 ± 0.32 vs 1.67
± 0.53 → difference 0.43 ± 0.62, consistent, so the spec's ± 0.4 off-axis criterion is met within errors (the atlas carries
the ± 0.4–0.5 scale nuisance; T_det ∝ a⁻²). **S01 cubes pending**: L = 4 m finished but unanalysed, L = 3 m still running.

## 6. Verdict, badges, issues

**The first off-axis test passes**: the excess is at the predicted direction, its amplitude agrees with the surrogate within
0.25σ, the shape closes and the nested branches agree.

1. `⚠️` S(X) v2 is extrapolated below 58.1 m.w.e. in **3.0 %** of the template evaluations (X − ΔX ≈ 53–58 at X = 65.1) —
   E03_r1 issue 4 as predicted; a 0.4 m.w.e. lip, ~1 % on a.
2. `⚠️` Measured/predicted scale 1.31 ± 0.34 here and 1.67 ± 0.53 in E02: templates may be ~30–40 % low — the carried scale
   nuisance, not a shape error.
3. Pairing cone margin: ≥ 13° for a 3 m cube at 14 m. One direction only (α = 30°, cross-slope): no H3 azimuth statement, no
   α ≥ 40° (dropped in Amendment A).
4. Opacities reused from `runs/S01_validation/station_E02.npz` (identical grid and meshes, n_ap = 4; asserted).
   `nested_window_check` is a (θ, φ)-grid tool, applied here on the analysis (tan) grid with the same statistic and
   thresholds — a doc note, not a code change.

Figures: `E03_anchor_maps.png` (measured Δr, surrogate, per-bin z; fixed and old directions), `E03_anchor_localisation.png`
(shift scan, tan profiles), `E03_anchor_tripwire.png`. Reproduce: `uv run python tools/analysis/e03_anchor.py` (~5 s, ≤ 4
threads, no Geant4).

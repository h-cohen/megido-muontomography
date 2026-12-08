# E03 dense atlas — independent review, round 1 of 2

Scope: `experiments/reviews/E03_results.md`, `runs/E03_atlas/`, `tools/analysis/e03_atlas.py`, figures; checks run
inline (≤ 4 threads, 300-toy diagnostics; no edits, no git). **VERDICT: CHANGES_REQUIRED** — report-level fixes only;
the numbers and code path are sound, the priority-1 diagnosis and its remedy are not.

## Priority 1 — the null map

1. **Same closure-validated r⁰, with M and K.** `e03_atlas.py:173-175` builds r⁰ = `predicted_reco_map(st, S, opac.X, K,
   msc=M)` — bit-identical to `validate.py` step 1 (line 400), S(X) v2, aperture sub-ray mean X as in the closure.
   Nothing is un-smeared: K (arrival→reco, 2.35°) and M (sampled→arrival) are both applied. What *is* smoothed is the
   comparison map: `r0_null` is the E02 measured null Gaussian-smoothed with **σ = 2 bins = 6°** (E02 record
   `null_smooth_bins: 2.0`, 5967 MIP tracks). "The surrogate is steeper, un-smeared" (E03_results §4) is backwards.
2. **Shape difference (ratio per bin).** E02 region θ ≤ 17° (109 bins): sur/meas median **1.076**, p10–p90 1.02–1.17;
   shape-only (normalisation removed) **0.987 [0.94–1.07]**. Radial profile: 1.21 (0–3°) → 0.96 (30–33°) → 1.12
   (39–42°); global +4.5 %. Log-gradient rms/bin **0.430 (sur) vs 0.362 (meas), ×1.19** — the maps differ in gradient,
   not level or smooth shape. Consistent with the 0.973 closure (which, at ~15 counts/bin on 231 bins, validates ring
   structure, not bin-to-bin gradients).
3. **Mechanism — not the covariance scale.** Nuisance diag rms 27.35 % (sur) vs 26.89 % (meas); rescaling the level by
   0.956 changes nothing (median max-Z 3.94). It is the map *gradient*: (a) the pose nuisance columns are the map's own
   log-gradient (`systematics_model.pose_templates(b)`), amplitude ×1.30 (pose_x/y 6.98/6.48 % vs 5.36/4.97 %);
   (b) the toys' physical draws (bilinear `pose_remap`, nonlinear S(X)) leave residuals outside the linearised nuisance
   span, growing with steepness and T. Controlled tests (300 toys, 90 d, d1l3): surrogate median max-Z **4.07** vs
   measured **3.68**; surrogate smoothed at r₀_null's own 6° → **3.56** (below measured); *linear* Gaussian draws from
   the same covariance → gap vanishes (**3.56 vs 3.44**). Threshold ratios 1.30/1.32/1.58 (30 d/90 d/1 yr) and the
   faster T-rise (sur ×1.53 vs meas ×1.33, 30 d→1 yr) are the linearisation-floor signature (E04 issue 3).
4. **Bug or real?** No implementation bug: r⁰ is the validated chain; each null branch draws and scans on its own map
   (`_null_chunk` is self-consistent). The effect is real but it is a **(b′) linearisation/model-error floor acting on
   a steeper map**, not "the null shape moves the threshold" — and the surrogate branch is the physically honest one
   (real data compared to the un-smoothed forward model sees the same out-of-span pose residuals). E04's thresholds on
   the 6°-smoothed map are optimistic. The remedy "a Geant4 null per station" as reference contradicts E07 Amendment A
   (per-station nulls = closure only; surrogate r⁰ = the reference) and would swap a validated forward model for an
   over-smoothed MC map. Keep the surrogate as reference; get gradient validation from the E07 null closures
   (per-ring **and** per-bin-gradient residuals), and consider 2nd-order/orthogonalised pose columns to remove the
   artificial floor.

## Priority 2

- Q1/E02 cross-check: consistent where E02 is trustworthy (T_det ratios 1.23/1.06/1.73/1.01/0.53 at L = 2/1.5/1/0.7/0.5;
  template sums 1.02/1.17/0.92/1.18 → 1.73/3.10 at 0.5/0.3, MC-limited in E02). "PASS within the carried template scale"
  is true only against the ±0.47 (factor ~2 in T) S01 scale; the L = 1.0 (1.7× T) and 0.5 (1.9×) cells should read
  "cross-check-inconclusive". Flat-σ blind rows are consistent with E02/E04 (σ = 0: 1.22 m @ 90 d; 1 %: ~2.0 m, saturated).
- 8.5–9.6σ local for global 3σ: plausible for (b′) at ~1350 masked bins × 4 radii with a systematic-dominated tail (E04
  5.2–7.0; the meas branch 6.52–6.78 sits in range). But the 0.135 % quantile from 5000 toys rests on **~7 tail toys**
  (`tail_valid` false for 73/102 rows; threshold = empirical quantile) — carry an interval or N ≥ 10⁴ for headline rows.
- α = 40–45° caveat is properly badged and called lower limits (+26.5 % edge background, M from θ_sampled ≤ 40° events,
  336 badged templates, S v2 extrapolation). H1's n ≈ 12–17 and the 0.87 % rate are model predictions, not measurements —
  label them. H2-Q2 reversal is correctly attributed to the top-hat radius artefact; H3 is fine.

## Issues

1. **BLOCKER** — `experiments/reviews/E03_results.md` §4 + issue 1: mechanism ("steeper, un-smeared") and remedy ("blind
   atlas needs a Geant4 null per station") misdiagnosed; contradicts E07 Amendment A and would misdirect E07 and the
   paper. Rewrite as a linearisation-floor result; surrogate stays the reference; label the meas branch "E04
   reproduction (6°-smoothed map)".
2. **MAJOR** — `runs/E03_atlas/nulls.json` use in §2/§4: global-3σ thresholds from ~7 tail toys are quoted without
   uncertainty; add a quantile interval or raise N for the headline rows.
3. **MINOR** — §7: name the ±0.47 S01 template scale in the E02 cross-check verdict; mark L ≤ 1.0 cells inconclusive.
4. **MINOR** — `experiments/results.jsonl` `E03_atlas_q3`: `sigma_deg_median: NaN` is invalid JSON; use null.
5. **MINOR** — §2/§3: "34–58 % " is 30–58 % at the main exposures; "T_det ... 1.47 m at 30 d" is L_min, not T_det.

## Safe to show now (user-facing viewer)

Q1 L_min/T_det at α ≤ 30° (with the S v2 / template-scale badges), the Q3 line-of-sight wall (ΔD 12–30 m) and σ_α with
the CRLB caveat, rate/acceptance vs α, and the E02/E04 cross-check panels. **Not safe:** any Q2 blind reach/threshold as
a claim (null-map/linearisation-limited + tail noise — fine only as "conservative branch, not a reach claim"), α ≥ 40°
cells (badged lower limits only), D/D_rock = 0.25 blind power (top-hat artefact), L ≤ 0.5 m E02 cross-check.

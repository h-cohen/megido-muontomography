# E07 per-station closure — independent review (round 1 of 2)

Reviewer: independent (MiniMax M3.1 Flash). Date 2026-12-15. No code edits; checks ≤ 4 threads, all < 90 s.

**VERDICT: CHANGES_REQUIRED** — the analysis is sound and every number I could
re-derive reproduces exactly, but the *report text* contains wrong numbers and
over-strong claims that must be fixed before anything user-facing.

## What I verified (reproduced from artifacts, no new physics)

* `runs/E07_closure/closure.json`: every entry of the §1 table (N, MIP, bins,
  k, χ²/dof, χ²/dof at k, K/M widths) matches to the digit; χ²/dof at k is
  correctly Pearson with variance = k·pred and dof = n−1.
* Disk cross-check ratios (0.667 overall; 0.71 / 0.58 / 0.32 by θ) match;
  E03's own closure artifact gives k = 0.973 (1963/2017.6), χ²/dof 0.957, 231 bins.
* Tilt control: 1.12 vs 1.75, 1.19 vs 2.24, 1.18 vs 1.92; Δχ² = 396 / 648 / 441
  over ~600 bins; k shifts 16–19 % — all as stated.
* `runs/E07_void_anchor/anchor.json`: the whole §4 table, the 2-view joint
  (1.49 ± 1.08), the global 11-term joint (1.1083 ± 0.0614, χ²/dof 0.261,
  recomputed from the S01 9 terms + 2 E07 terms), δz design 0.83 m, model
  centroid (−0.80, −0.30, +0.83), measured δz −12.0 m, ray separation 12.9 m,
  z = −0.96, bin separations 34.0 / 20.6, A₄ 36× below vertical, 0.3 % weight — all as stated.
* Independent pairing check (not in the report): θ₀/φ₀/E₀/pdg are bit-identical
  for all 142 922 / 89 254 common events; the arrival direction differs for
  53 / 29 events (max 6.2° / 8.7°), only 2 / 1 beyond the void's angular radius → pairing sound.
* Records: 10 Amendment-A runs `status ok` (N, exposure, 16 threads, wall,
  sha256), total wall 61 315 s = 17.0 h; `uv run pytest tests/test_e07_closure.py -q` → 9 passed.
* The disk mechanism is right and quantitatively self-consistent: E03 (2 m disk)
  carries the scattering halo (its own residual vs the same r⁰ is 0.98 flat below
  30°, 1.24 at 30–40°, 3.03 at 40–46°; 1.05 → 6.1 with X), the implied
  accepted-area-inside-the-0.479 m-disk fraction is 0.713 vs the measured
  k-ratio 0.727 (2 %).

## Issues (blocker / major / minor — file and location)

1. **blocker** — `E07_closure.md` §1, §3: "shape closes at every station except
   T13" is reported as χ²/dof 1.03–1.19 with **no p-values**. With the tool's own
   `p_value_at_k`: sw_stairs 9.4e-5, T10 8.4e-4, T01 2.0e-3, T00_t45p 1.6e-2,
   T00_t0 4.3e-2 (5 of 8 reject at 5 %); only T03 (0.14) and T06 (0.29) pass.
   Quote p and name the identified structure instead of "closes".
2. **blocker** — §1: "no dipole in the detector-frame residual map" is false. A
   Poisson-weighted fit of (1, tx, ty, r²) to the residual gives sw_stairs
   ty-dipole z = **−10.3** (tx −2.6, radial +1.3); it is visible in
   `E07_closure_stations.png` (upper half blue, lower half red). For the tilted
   stations the same fit gives ty z = +3.5 / +3.3 / +1.5 / +4.1.
3. **blocker** — §3: the out-of-range statement is wrong in sign *and* magnitude.
   k_out/k_in: T10 0.574/0.660 (model 13 % **high**), T01 0.546/0.595 (8 % high),
   T00_t45p 0.772/0.687 (12 % **low**), T00_t0 0.626/0.664 (6 % high). The quoted
   "3–12 % low (T10, T01, T00_t45p)" matches none of these.
4. **blocker** — §3: "extrapolated tails reach 800–900 m.w.e. through the hill"
   does not exist in the artifacts: the largest analysed X is 239.2 m.w.e. (T10),
   209.2 (T01), 192.4 (T13), 147.3 (T00_t45p) and the X bins stop at 131 m.w.e.
5. **major** — §1 ("the frame, rebase, window and X are tested by the shape") and
   §5.4: the disk truncation is θ- **and** X-dependent (E07/E03 rate ratio
   0.714 → 0.577 → 0.312 by θ, 0.706 → 0.206 by X), so the E07 maps' X-shape is
   distorted by the same mechanism (sw_stairs residual 0.74 at X < 70 → 0.39 at
   X 112–119). S(X)'s X-dependence is therefore **not** validated by these runs;
   issue 4 must list the disk truncation as a third candidate besides the S(X) slope.
6. **major** — §1: "k ≈ 0.63 is a generator normalisation, not a surrogate bias"
   is too strong. The disk evidence is single-station (sw_stairs) and explains
   the *E03→E07 difference* (0.713 vs the measured 0.727), not the common deficit
   vs unity (E03 is 0.973 itself): the residual absolute deficit is the model's
   straight-line A₄ vs the digitised 4-of-4 loss (E01 R4 badge). The other seven
   stations (k 0.578–0.653) have no 2 m-disk counterpart, so their split is unknown.
7. **major** — §2: "the **four** tilted stations validate the R/Rᵀ tilt frame" —
   only three close; T13 fails (35.9 at k vs the tilt-0 control 50.3). Also state
   that the control reuses the tilted-frame opacities, i.e. it is a proxy for the
   pre-E07 azimuth-only pipeline, not a replay of it.
8. **minor** — §3: T00_along_t0 is missing from the out-of-range list (17.5 % of
   its bins outside v2; out-of-range k 0.626, χ²/dof at k 1.42 — the worst split
   of the closing stations), and the "closure in-range/out-of-range" numbers are
   k's, not χ² — label them.
9. **minor** — §1: "E03_null60 … (reproduced exactly here)" — the E07 tool does
   not recompute E03, and the quoted 0.957 is E03's *un-profiled* χ²/dof (dof = n)
   while the E07 headline is profiled (dof = n−1); E03's profiled value is 0.981.
   State the convention so the comparison is like-for-like.
10. **minor** — §4: add the pairing evidence (I verified it independently) and
    carry the S01 caveat that σ_joint is optimistic (ρ ≈ 0.3 → σ ≈ 0.065): the
    E07 terms share the sw_stairs station systematics with the S01/E02 anchors.
11. **minor** — §4: "σ_a = 0.2 there needs ~30× the exposure (6e7 events, ~30 h at
    32 threads)" — the T00_t45p null cost 3913 s at 16 threads for 2e6 events, so
    6e7 events ≈ 33 h at 16 threads ≈ 16 h at 32 threads per run, and the
    null+anchor pair doubles it (≈33 h at 32 threads).
12. **minor** — §1: "flat residual vs the world zenith (sw_stairs 0.68–0.74 over
    3–42°)" omits the 42–45° group, where the ratio jumps to 0.97 (35 bins,
    215 vs 222 counts) — the same acceptance-edge excess E03 shows (+26 % / +113 %).
13. **minor** — method (`e07_closure.py`, `MIN_PRED = 5`): the ≥5-count gate is
    applied to the *un-normalised* prediction, so the effective expected counts
    are k×5 ≈ 3 (≈1.3 at T13) — the Pearson χ² is marginal at that level; the gate
    should be on k·pred, or the convention stated.

## Report-safe (VALID) vs provisional

**VALID for a user-facing report**
* Per-station closure table as tabulated (k, χ²/dof, χ²/dof at k, bins, MIP
  counts, K 2.39–2.42° vs 2.35° nominal, M 0.74–0.96° vs 0.86°) — reproduces exactly.
* The tilt-frame control at the three closing tilted stations (45°, both signs,
  off-axis): correct frame 1.12/1.19/1.18 vs tilt-0 control 1.75/2.24/1.92,
  Δχ² = 400–650 over ~600 bins → the R/Rᵀ frame is validated at those three stations.
* The tight-disk normalisation is a generator effect, quantified: the 0.479 m
  disk retains 0.71 ± 0.02 of the accepted area the 2 m disk captures (E03 k = 0.973
  vs E07 k = 0.707 at sw_stairs) and the halo grows with the rock path
  (E03's own residual 0.98 → 1.24 → 3.03 by θ, 1.05 → 6.1 by X).
* T13 fails as badged: 510/749 bins outside S(X) v2 (k_out 0.207 vs in-range
  0.657); the deployment gate stands.
* The anchor cannot answer the question: sw_stairs sits at the acceptance edge
  (θ_det 45.5°, A₄ 36× below vertical, 0.6 expected counts, σ_a = 13.8); T00_t45p
  has 13.4 counts and a = 1.51 ± 1.09; the two-view joint a = 1.49 ± 1.08 is not
  significant; no 3D localisation (measured δz = −12.0 ± 12.5 m, z = −0.96; the
  method's own bias is +0.83 m in z, i.e. the design formula's σ).
* Global anchor: 1.108 ± 0.061 (11 terms, χ²/dof 0.26) — arithmetically correct
  and unchanged by the E07 terms (0.3 % weight).

**Must stay provisional**
* "Shape closes at 7/8 stations" (5/8 reject at 5 %; the misfit is a ~10σ
  detector-frame dipole at sw_stairs plus an X trend).
* "No dipole in the residual map".
* Any statement that S(X)'s X-dependence, or the per-station X-shape, is validated.
* The absolute level of k for the seven stations without a 2 m-disk counterpart.
* "The four tilted stations validate the frame" (three do).
* All §3 out-of-range statements and the "800–900 m.w.e." figure.
* "~30 h at 32 threads" for the powered anchor; the global σ (optimistic, S01 caveat).

**Blockers for a user-facing report:** issues 1–4 (shape/p-value wording, the
dipole denial, the out-of-range sign and the 800–900 m.w.e. number), plus the
narrowing in issues 5–7. Issues 8–13 are editorial/clarification.

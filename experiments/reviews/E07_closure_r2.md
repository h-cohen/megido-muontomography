# E07 per-station closure — independent review (round 2 of 2, final)

Reviewer: independent (MiniMax M3.1 Flash). Date 2026-12-15. No code edits; checks ≤ 4
threads, all < 90 s. Scope: only that each r1 blocker is resolved correctly and that no
new overstatement was introduced (no scope expansion).

VERDICT: CHANGES_REQUIRED

Every r1 blocker and major is now resolved *correctly*
(all numbers independently recomputed from the artefacts), and the report text contains no
new overstatement; the single remaining item is a **provenance defect in the artefact the
report cites**: `runs/E07_closure/closure.json` was patched in place by a throw-away script,
so its new `dipole_fit` block is **not** the output of the shipped `dipole_fit()` and its
`created`/`wall_sec` metadata is stale. Fix = one 3 s command; no number changes.

## Independent recomputation (own code, from `closure_maps.npz` + `closure.json`)

* Shape p-values at k (Pearson, var = k·pred, dof = n−1), recomputed for all 8 stations and
  matching the new `shape` block to < 1e-12 relative: sw_stairs 9.40e-5, T00_t45p 1.61e-2,
  T13 0, T10 8.40e-4, T01 1.97e-3, T03 0.138, T06 0.289, T00_t0 4.31e-2 → **2/8 pass at 5 %**
  (T03, T06), 5 of the 7 non-T13 reject. Report table, k, χ²/dof at k, bins, MIP, N, K/M all
  reproduce to the digit.
* Detector-frame dipole, recomputed on the station grid: sw_stairs tx −2.62, **ty −10.26**,
  radial +1.32; T00_t45p +3.46, T10 +3.27, T01 +1.54, T06 +4.06, T03 −1.94, T00_t0 +1.11,
  T13 +53.38 (ty) — identical to the report and to the shipped `dipole_fit()` output.
  Note the r1 attribution of "+4.1 to a tilted station" was wrong; the revised attribution
  (T06, untilted) is the correct one.
* §3 split: out-of-range k = T00_t45p 0.772, T10 0.574, T01 0.546, T00_t0 0.626 (χ²/dof at k
  1.419), T13 0.207 (χ²/dof at k 47.77, 510/749 bins); in-range k 0.687/0.660/0.595/0.664/0.657
  → **signs and magnitudes now correct** (T00_t45p model 12 % low; T10 13 % high; T01 8 % high;
  T00_t0 6 % high). Largest analysed X 239.2 (T10), 209.2, 192.4, 147.3 ✓; "800–900 m.w.e." gone.
* §2 tilt control: 1.12/1.19/1.18 vs 1.75/2.24/1.92 (T13 35.85 vs 50.30) ✓, k shifts 16–19 % ✓.
* §1 disk cross-check 0.667 overall, 0.713/0.710/0.714/0.577/0.316 by θ, 0.706→0.206 by X ✓;
  E03 convention verified against `runs/E03_null60/analysis/null60_closure.json` (k 0.9729,
  χ²/dof 0.9572 unprofiled, 0.9815 profiled) ✓; zenith 42–45° group 0.969 (35 bins) ✓;
  anchor cost 3913 s → 32.6 h at 16 threads → 16.3 h at 32 threads/run, 32.6 h for the pair ✓.
* `uv run pytest tests/test_e07_closure.py -q` → **9 passed**.

## r1 items — status

| # | sev | status |
|---|---|---|
| 1 p-values | blocker | **resolved** — p quoted per station, "2/8 pass, not all" correct |
| 2 dipole | blocker | **resolved** — denial removed, all 8 dipoles quoted, values reproduce |
| 3 out-of-range signs | blocker | **resolved** — signs/magnitudes now correct (see above) |
| 4 800–900 m.w.e. | blocker | **resolved** — removed; max analysed X 239.2 m.w.e. |
| 5 S(X) not validated | major | **resolved** — statement made, disk truncation added as 3rd candidate |
| 6 k attribution | major | **resolved** — narrowed to the E03→E07 difference, 1 station, 7 unknown |
| 7 tilted stations | major | **resolved** — "three", T13 fails, proxy caveat stated |
| 8–13 | minor | **resolved** — T00_t0 added and labelled as k; E03 convention; pairing + σ_joint caveat; 16 h/run at 32 threads; 42–45° group; ≥5 gate on un-normalised pred stated |

## Issues (file and location)

1. **major** — `runs/E07_closure/closure.json` (whole file; mtime 2026-12-15 19:43, but
   `created` = 2026-12-08T18:42:04, `wall_sec` = 3.38): the file was patched in place by an
   ad-hoc snippet (`experiments/agent_logs/task59_e07_closure_fix.out` l.672–702) that
   injected `shape` and `dipole_fit` on an `np.linspace(-1.5, 1.5, 58)` grid, while the
   shipped `tools/analysis/e07_closure.py::dipole_fit()` uses the station grid
   (`step = tan 3°`). Consequence: the shipped `beta`/`se` differ from the tool's output by
   0.43 % / 0.86 % (sw_stairs tx −0.19036 vs −0.19117), the tool was never re-run, and the
   top-level `r1_fixes` key would be lost on the next run — so the report's "Reproduce:
   `uv run python tools/analysis/e07_closure.py`" does **not** reproduce the cited artefact.
   All *quoted* values are unaffected (the z values are invariant under the grid rescaling:
   −10.263 in both). Fix: re-run the tool (cached opacities, ≈ 3 s) and commit the
   regenerated `closure.json`; keep the `r1_fixes` provenance list in this review file.
2. **minor** — `experiments/reviews/E07_closure.md` §1: "**Poisson-weighted** OLS" — the code
   does an *unweighted* OLS of the Poisson-standardised residual (code docstring says so);
   that is the correctly calibrated choice (var(y) = 1 per bin), but the label must match.
3. **minor** — `E07_closure.md` §1/§5 issue 4: the quoted trend endpoint "0.39 at X 112–119"
   is a **single bin with 2 measured counts vs 5 predicted**; quote the 106–112 group
   (0.545, 35 bins) instead. The trend itself (0.736 at 58–70 → 0.545 at 106–112) is solid.
4. **minor** — `E07_closure.md` §3: "the X bins stop at 131 m.w.e." refers to the
   residual-vs-X *grouping* edges; individual analysed bins reach 239.2 m.w.e. — add the
   qualifier.
5. **minor** — `E07_closure.md` §1: "5/8 reject at 5 %" — T13 also rejects, so it is 6/8
   (5 of the 7 non-T13 + T13); and "a mild radial structure remains" is not supported —
   sw_stairs radial z = +1.32 (< 2 σ).
6. **minor** — `tools/analysis/e07_closure.py::disk_crosscheck` docstring still claims E03 is
   "reproduced exactly by this tool" (the report correctly says it is not).
7. **minor** — `E07_closure.md` §1 headline "**The tight disk explains the E03→E07
   difference**" is firmer than the body (single-station evidence, seven stations unknown).

**Required before publication:** issue 1 (one command) and issues 2–5 (one-line edits).
**No re-analysis and no new number is needed**; the scientific content is approved as it
stands.

**Report-safe one-liner:** per-station closure is measured with its statistics quoted —
the shape passes at only 2/8 stations (p-values 9.4e-5 … 0.29), a real ~10 σ detector-frame
dipole is present at sw_stairs, the tight-disk normalisation explains the E03→E07 difference
at sw_stairs only, T13 fails as badged, and the two-station void anchor remains
under-powered (~30× exposure) and uninformative for 3D localisation.

## r1_fixes provenance

Carried over from the pre-regeneration `closure.json` (`runs/E07_closure/closure.prepatch.json`); the regenerated artifact no longer carries this top-level key:

- added per-station shape block (n_bins, dof, chi2/dof_at_k, p_value_at_k)
- added per-station residual dipole_fit (OLS on standardized residual, 1/tx/ty/r^2)

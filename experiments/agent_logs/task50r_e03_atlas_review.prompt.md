# Review: E03 dense atlas (round 1 of max 2) — independent reviewer

Follow `WORKFLOWS/experiment-review.md`. No code edits; short checks are allowed (≤ 4 threads, nice 10; Geant4 runs active). Every command < 90 s. Never use `pkill -f`/`pgrep -f`. No git. No subagents.

## Inputs
- `experiments/reviews/E03_results.md`, `runs/E03_atlas/` (csv, schema, checks.json, nulls.json, npz), `reports/figures/E03_atlas_*.png`
- the atlas code the implementer wrote (find it from the records in `experiments/results.jsonl`, tag E03_atlas)
- `experiments/specs/E03_location_scan.md`, `experiments/reviews/S01_anchors.md`, `experiments/reviews/E03_null60.md`, `experiments/reviews/E04_results.md`, `experiments/reviews/E02_results.md`, `experiments/specs/E07_multistation.md` Amendment A

## Check — priority 1 (the key validity question)
The implementer reports that using the surrogate r⁰ as the null map ("steeper, un-smeared") instead of the E02 Geant4 known-null raises the blind (Q2) toy threshold 34–58 % and L_min by +0.6 m, and concludes that the blind atlas needs a Geant4 null per station.
- But the null60 closure of the surrogate r⁰ vs Geant4 was χ²/dof 0.96, and E07 Amendment A makes the surrogate r⁰ the reference map. A closure-validated r⁰ should not have a materially different shape.
- Determine: is the r⁰ used in the atlas the same closure-validated r⁰ (with sampled→arrival migration M, aperture sub-rays, K) as in E03_null60/S01? Or a version missing migration/smearing? Quantify the shape difference between the atlas null and the Geant4 null in the E02 region (ratio per bin).
- Explain mechanically why the null shape moves the threshold (the threshold should depend on the covariance/nuisance model, not much on a smooth mean). Is this a bug, or real?

## Priority 2
- Q1 numbers and the E02 cross-check (α = 0 vs E02 T_det): consistent?
- The 8.5–9.6σ local thresholds for global 3σ: plausible for (b′) + look-elsewhere at this binning?
- The α = 40–45° acceptance-edge (+26.5 %) caveat; the top-hat radii mismatch; H1–H3 statements.
- Is anything not solid enough to show in a user-facing viewer?

## Output
Write `experiments/reviews/E03_atlas_r1.md`. Reply ≤ 12 lines: `VERDICT: APPROVE` / `CHANGES_REQUIRED`; the answer to priority 1 with numbers; required fixes; what is safe to show now.

# Review: E07 per-station closure (round 1 of max 2) — independent reviewer

Follow `WORKFLOWS/experiment-review.md`. No code edits; short checks allowed (≤ 4 threads, nice 10, each command < 90 s). Never use `pkill -f`/`pgrep -f`. No git. No subagents.

## Inputs
`experiments/reviews/E07_closure.md`, `runs/E07_closure/`, `runs/E07_void_anchor/`, `reports/figures/E07_closure_*.png`, `tools/analysis/e07_*.py`, `experiments/specs/E07_multistation.md` (Amendment A), `experiments/reviews/E03_null60.md`, `experiments/reviews/S01_anchors.md`.

## Check
1. Is the per-station shape closure (χ²/dof 1.03–1.19, 7/8 stations; T13 fails outside S(X) v2) sound and correctly computed? Is the tilt-frame validation claim (correct frame vs tilt-0 control) supported?
2. The normalisation k ≈ 0.63 explained as tight-disk generator normalisation (scattering halo): is the evidence adequate? Does it affect any shape-based conclusion?
3. Anchor: is "under-powered, no 3D localisation" the right reading? Is the global a = 1.108 ± 0.061 update correct?
4. Which statements are solid enough for a user-facing report as VALID, and which must stay provisional?

## Output
Write `experiments/reviews/E07_closure_r1.md`. Reply ≤ 10 lines: `VERDICT: APPROVE` / `CHANGES_REQUIRED`; the report-safe statements (with numbers); blockers.

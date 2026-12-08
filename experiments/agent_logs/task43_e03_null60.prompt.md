# Task 43 — E03: digitise and analyse the finished null60 (closure + S(X) extension)

## Read
- `CLAUDE.md`
- `experiments/specs/E03_location_scan.md` (incl. Amendment A: the null60 closure acceptance item)
- `experiments/reviews/E03_r1.md`
- `experiments/reviews/S01_notes.md` §10 (the surrogate, M/K, S(X) valid range)
- `experiments/reviews/E07_implementation_notes.md` §4.1 (the `void_template` R/Rᵀ fix; use the fixed code)
- `tools/surrogate/`

## Input
`runs/E03_null60` (finished: N = 3e6, θ ≤ 60°, T = 7643.3 s). Digitise and reconstruct it with the standard chain, if that hasn't already been done.

## Do
1. **Null60 closure vs the surrogate**, per 3° bin out to θ = 45.5°, binned in X including 106–122 m.w.e. (spec Amendment A). Report χ²/dof, the ratio, and the residual vs X and vs θ.
2. **Extend the S(X) fit** with null60 combined with the existing nulls.
   - Update the surrogate's valid range, and report the new range.
   - Check that the E02-location results are unchanged within errors: re-run S01 validation steps 1–2 quickly.
   - Version the fit; do not overwrite the old one.
3. Write `experiments/reviews/E03_null60.md` (≤ 80 lines, ≤ 3 figures `reports/figures/E03_null60_*.png`) and the records.

## Rules
- **The machine is heavily oversubscribed** (load ~95–160 on 64 cores; S01 and E03 Geant4 runs are active): use ≤ 4 threads, nice 10.
- Do not touch the running jobs. Every command < 90 s, or nohup + polling. Never use `pkill -f`/`pgrep -f`.
- No edits to `sim/`, the specs, the state files or the viewer. No git. No subagents.

## Report (≤ 8 lines)
- the closure numbers
- the new S(X) range
- the E02-location stability
- issues

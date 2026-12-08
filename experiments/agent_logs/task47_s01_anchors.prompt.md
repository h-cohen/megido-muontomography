# Task 47 — S01 large-void anchors (L4, L3): amplitude/shape/localisation + surrogate-decision evidence

## Read
- `CLAUDE.md`
- `experiments/specs/S01_surrogate.md` (incl. the strategy amendment: large-ΔX anchors, joint amplitude)
- `experiments/reviews/S01_notes.md` §10, `experiments/reviews/S01_r1.md`
- `experiments/reviews/E03_anchor.md` (method to reuse: flip covariance incl. moves, centroid test, joint a)
- `experiments/reviews/E03_null60.md` (use S_fit_v2 and its valid range)
- `experiments/reviews/E07_implementation_notes.md` §4.1: use the FIXED `void_template` (Rᵀ)
- `tools/surrogate/`, `tools/analysis/void_detection.py`

## Inputs (finished; the S01 driver exited 2026-12-07 21:36 UTC)
- the S01 cube anchors L4 and L3 (paired vs `S01_ref`, same seeds); configs `experiments/configs/S01_geom_*.cfg`, logs `experiments/logs/S01_driver.log`.
Digitise and reconstruct with the standard chain if not done. Write the schema-checked run records if the driver did not.

## Do
1. Pairing sanity per cube (identical events away from the void cone; vanish/appear/move counts).
2. Per cube: measured paired Δr vs the surrogate template (fixed code, S_fit_v2): a ± σ (flip covariance incl. moves), shape χ²/dof, centroid offset, signal z.
3. Joint amplitude: E02 (six sizes) + E03 anchor + L4 + L3. Report a_joint ± σ, its χ²/dof (consistency across anchors), and a vs ΔX / void size (is any mismatch a constant scale or size/ΔX-dependent?).
4. Apply the S01 spec's acceptance criteria literally and state which outcome the evidence supports: ACCEPTED (a consistent with 1), SCALE-CALIBRATED (constant a ≠ 1, consistent across anchors), or REJECTED (shape failure or size-dependent a). Do not decide beyond the evidence; give the numbers.
5. Write `experiments/reviews/S01_anchors.md` (≤ 80 lines, ≤ 3 figures `reports/figures/S01_anchors_*.png`; look at them) and the records.

## Rules
- ≤ 8 threads, nice 10 (E07 Geant4 runs are active). Every command < 90 s, or nohup + polling.
- Never use `pkill -f`/`pgrep -f`.
- No edits to `sim/`, the specs, the state files or the viewer. No git. No subagents.

## Report (≤ 10 lines)
- pairing
- per cube: a ± σ, χ²/dof, centroid offset, z
- joint a ± σ, consistency χ², trend vs ΔX
- which acceptance outcome the evidence supports
- issues

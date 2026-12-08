# Task 46 — E03 anchor analysis: first off-axis surrogate test + nested-window tripwire

## Read
- `CLAUDE.md`
- `experiments/specs/E03_location_scan.md` (incl. Amendment A)
- `experiments/reviews/E03_r1.md`, `experiments/reviews/E03_null60.md`
- `experiments/reviews/S01_notes.md` §10
- `experiments/reviews/E07_implementation_notes.md` §4.1: you MUST use the FIXED `void_template` (Rᵀ)
- `tools/surrogate/`, `tools/analysis/void_detection.py`

## Inputs (all finished)
- `runs/E03_ref_a30cross`, `runs/E03_void_a30cross` (paired, 2.3e6 each, seeds 31415/27182, window ±20°)
- `runs/E03_ref_a30cross_w25`, `runs/E03_void_a30cross_w25` (paired, 0.2e6, reseeded, window ±25°)
- `runs/E03_null60`

Digitise and reconstruct with the standard chain if not done. Write the run records (schema-checked) if the driver did not.

## Do
1. **Pairing sanity.** Identical events away from the void cone; the flip counts (vanish/appear/move).
2. **Measured paired Δr** in the analysed region (≥ 5° inside the window edge), against the surrogate template (fixed code, S_fit_v2). Report:
   - the amplitude a ± σ (flip covariance with moves, as in S01);
   - the shape χ²/dof;
   - the centroid offset in bins (the localisation test of the R/Rᵀ fix: the measured deficit must sit at the predicted detector-frame direction).
   - Also show what the OLD (buggy) template direction would have predicted, for the record.
3. **Nested-window tripwire.** Δr in the common analysed bins, w25 vs the main pair (independent seeds). Report the χ² and whether the tripwire fires.
4. **Joint amplitude** across E02 (six sizes) + E03 anchor. Also with the S01 cubes when they finish: just state that they are pending.
5. Write `experiments/reviews/E03_anchor.md` (≤ 80 lines, ≤ 3 figures `reports/figures/E03_anchor_*.png`; look at them) and the records.

## Rules
- ≤ 8 threads, nice 10 (S01 and E07 Geant4 runs are active). Every command < 90 s, or nohup + polling.
- Never use `pkill -f`/`pgrep -f`.
- No edits to `sim/`, the specs, the state files or the viewer. No git. No subagents.

## Report (≤ 10 lines)
- pairing
- a ± σ, χ², and the centroid offset (fixed vs old direction)
- the tripwire
- the joint a
- issues

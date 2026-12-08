# Task 55 — E07: record backfill, per-station null closure, and the two-station void anchor

All 10 E07 Geant4 runs finished (stage 1 + 2). The driver's record step failed the schema check for every stage-2 run (`JSONDecodeError: Expecting value` — see `experiments/logs/E07_stage2_launch.log`).

## Read
- `CLAUDE.md`, `WORKFLOWS/experiment-execution.md`
- `experiments/specs/E07_multistation.md` (Amendment A: nulls are closure-only; surrogate r⁰ is the reference)
- `experiments/reviews/E07_plan.md` (§7 positions, seeds, badges), `experiments/reviews/E07_implementation_notes.md` (tilt frame; FIXED `void_template` Rᵀ)
- `experiments/reviews/S01_anchors.md`, `experiments/reviews/E03_anchor.md` (anchor method: flip covariance incl. moves, centroid, joint a), `experiments/reviews/E03_null60.md` (S_fit_v2)
- `tools/surrogate/`, `tools/analysis/e07_*.py`, `tools/analysis/void_detection.py`

## Do
1. **Fix the record step bug** (root cause, minimal fix in the E07 tooling) and backfill schema-checked records for all 10 runs in `experiments/results.jsonl` (completed status, N, seeds, exposure, threads, wall time, paths, checksums).
2. **Digitise + reconstruct** each run with the standard chain (tilted frame where applicable).
3. **Per-station closure** (8 stations): Geant4 null vs surrogate r⁰ in that station's detector frame, per 3° bin within the analysed region; χ²/dof, the ratio k (normalisation), residual vs X and vs θ, and K/M per station. Flag stations whose overburden falls outside S(X) v2 (badges) and say whether closure still holds there. Tilted stations are the first Geant4 test of the tilt frame in rock.
4. **Two-station void anchor** (3 m void at ITM 217415.125, 721141.125, 148.62, seen from sw_stairs and T00_along_t45p; paired with each station's null, same seeds): per station a ± σ, χ²/dof, centroid offset, z; joint a; then add to the global anchor joint (S01_anchors: 1.107 ± 0.062). Check both views point to the same 3D location (ray intersection; δz vs the design formula δz ≈ √2·σ_t·z²/b).
5. Write `experiments/reviews/E07_closure.md` (≤ 90 lines, ≤ 3 figures `reports/figures/E07_closure_*.png`; look at them).

## Rules
≤ 16 threads, nice 10. Every command < 90 s or nohup + polling. Never use `pkill -f`/`pgrep -f`. No edits to `sim/`, specs, state files, viewer. Code edits only in `tools/analysis/e07_*`, `scripts/run_e07.sh` (record step) and tests. No git. No subagents.

## Report (≤ 12 lines)
record bug + fix; closure per station (χ²/dof, k); badges; anchor per view + joint a; 3D intersection and δz; issues.

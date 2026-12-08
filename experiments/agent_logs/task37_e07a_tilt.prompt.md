# Task 37 — E07 Phase A: tilted-detector support (implementation only; no science runs)

## Read
- `CLAUDE.md`
- `WORKFLOWS/code-standards.md`
- `experiments/specs/E07_multistation.md` (Phase A)
- `experiments/reviews/E06_notes.md` (the tilt requirements list)
- `experiments/reviews/E03_implementation_notes.md` (how the separate build dir and bit-identity checks were done; reuse that approach)

## IMPORTANT: Geant4 runs are active
S01 uses `build/sim/megiddo_sim`; E03 uses `sim/build_e03/megiddo_sim`.
- Build ONLY in a new dir, `sim/build_e07/`. Never touch the other binaries or build dirs.
- ≤ 8 threads.

## Implement (spec Phase A)
- The tilt cfg keys and rotation in geometry + sim + Actions inverse, and the tilt-aware tx/ty in `void_detection.py`, `tools/surrogate/` and `tools/survey/`.
- Bit-identical at tilt 0, on the default and E02-void configs, using the E03 bitcompare tool.
- g4check at tilt 30° and 45° (overlaps, chord fan).
- A tilted open-sky pilot (≤ 15 min, ≤ 8 threads): the reconstructed rate map vs analytic acceptance × Guan flux in the tilted frame (χ²/dof, ratio).
- Tests for all of the above. Full test suite passing.
- Write `experiments/reviews/E07_implementation_notes.md`: changes (file:line), evidence.

## Rules
- No launches beyond the pilot. No edits to the specs, the state files or the viewer.
- Every command < 90 s, or nohup + polling. Never use `pkill -f`/`pgrep -f`. No git. No subagents.

## Report (≤ 10 lines)
- the changes
- bit-identity
- g4check
- the pilot closure
- tests
- issues

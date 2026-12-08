# Task 38 — URGENT check: is the running E03 anchor correctly placed? (read-only, fast)

## Context
Task 37 (`experiments/reviews/E07_implementation_notes.md`) found and fixed a latent bug in `void_detection.void_template`: R was used instead of Rᵀ. It is invisible for on-axis voids, and the notes say it is wrong for E03's off-axis anchors.

E03 Geant4 runs are RUNNING (`scripts/run_e03.sh`; driver PID in `experiments/pids/E03_driver.pid`):
- null60;
- then the a30cross ref + void pair;
- then the `_w25` pair.

## Determine, with numbers
1. Did the buggy code influence the E03 run configs? Specifically:
   - the void centre in `experiments/configs/E03_geom_a30cross*.cfg`;
   - the generator window (θ, φ) in the E03 macros or configs.
   
   Trace how each was computed (`tools/analysis/e03_plan.py`, `tools/surrogate/`, `tools/survey/`).
2. Independently recompute, from the cfg void centre and the detector position: the void direction (zenith angle α, azimuth) in the world/site frame and in the detector frame. Check that:
   - α ≈ 30° and the azimuth is cross-slope, as intended;
   - the generator window (with its margins) covers the void's angular footprint plus the 8° margin, in the frame the generator uses (world θ/φ).
3. Did the bug affect anything already reported? Check:
   - the E03 pilot checks;
   - S01 (on-axis; it should be unaffected);
   - E04 (E02 location, on-axis).

## Rules
- Read-only. Do NOT stop or modify any running process. ≤ 4 threads. Every command < 90 s. No git.

## Report (≤ 8 lines)
Verdict: the E03 anchor configs are CORRECT, or INCORRECT. If incorrect, say what is wrong and which runs are affected (null60 is direction-independent; say so if that is true).

# Review E07 Phases A+B before the per-station Geant4 nulls (round 1 of max 2) — independent reviewer

Follow `WORKFLOWS/experiment-review.md`. No code edits, no Geant4. Short checks are fine (≤ 4 threads; the Geant4 runs are active and the machine is heavily loaded).

## Inputs
- `experiments/specs/E07_multistation.md`
- `experiments/reviews/E07_implementation_notes.md` (tilt; incl. the `void_template` R/Rᵀ fix)
- `experiments/reviews/E07_plan.md`
- `runs/E07_layouts/*`, `experiments/configs/E07_*.json`
- `scripts/run_e07.sh`
- `tests/test_tilt.py` and the E07 tests
- `experiments/reviews/S01_notes.md` §10, `experiments/reviews/E04_results.md`

## Check
1. **Tilt implementation.** Rotation convention consistency across the sim, digitisation, surrogate and survey (one shared implementation?); the bit-identity evidence; g4check; the pilot closure (ratio 0.92: explained?).
2. **Layouts.** Is the objective sensible: ≥ 2-view coverage, stereo angle, δz? Is the search adequate? Is it fine for the sw_stairs anchor to always be included? Are the siting checks sound? T13's floor sits 1.93 m higher: a problem?
3. **Run plan.** 8 stations × 3e6 events (36 h, fits the 40 h cap); the median bin gets only 21–42 detected tracks.
   - PI question: should the per-station Geant4 null be the *reference* map, or only a *closure test* of the surrogate's r⁰ for that station? The surrogate's r⁰ is smooth and has no MC noise.
   - If closure-only, what N per station is sufficient? Could the saved compute buy one multi-station void anchor (needed by E08) instead?
   - Recommend the run list.
4. **Mesh rebase.** 6 of 7 new positions need an exact mesh rebase before launch. Is the documented procedure exact and verifiable (e.g. a rebased-vs-original ray-trace identity)?
5. Anything that would invalidate the runs.

## Output
Write `experiments/reviews/E07_r1.md`.

Reply in ≤ 15 lines:
- `VERDICT: APPROVE` or `VERDICT: CHANGES_REQUIRED`
- the answer to 3, with the recommended run list (N, hours)
- blockers

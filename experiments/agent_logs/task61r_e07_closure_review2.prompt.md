# Review: E07 per-station closure — round 2 of max 2 (final)

Follow `WORKFLOWS/experiment-review.md`. No code edits; short checks allowed (≤ 4 threads, nice 10, each command < 90 s). Never `pkill -f`/`pgrep -f`. No git. No subagents.

Inputs: your round-1 review `experiments/reviews/E07_closure_r1.md` (7 blockers), the revised `experiments/reviews/E07_closure.md` ("r1 fixes" section), `runs/E07_closure/closure.json` (new `shape`, `dipole_fit`), `tools/analysis/e07_closure.py` (`dipole_fit()`), `tests/test_e07_closure.py`.

Check only that each r1 blocker is resolved correctly (recompute the p-values and the sw_stairs dipole independently), and that no new overstatement was introduced. Do not expand scope.

Write `experiments/reviews/E07_closure_r2.md` with a line `VERDICT: APPROVE` or `VERDICT: CHANGES_REQUIRED`. Reply ≤ 6 lines: verdict; blocker-by-blocker status; the report-safe one-line summary.

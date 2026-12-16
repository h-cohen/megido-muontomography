# Task 59 — E07 closure: apply review r1 (text/claims only)

Read `experiments/reviews/E07_closure_r1.md` (CHANGES_REQUIRED; analysis reproduces exactly) and `experiments/reviews/E07_closure.md`.
Fix every blocker in `E07_closure.md` and in `runs/E07_closure/closure.json` (add fields, don't remove):
1. Add per-station p-values of the shape χ² (and n_bins); state plainly that 5/8 reject at 5 % (e.g. sw_stairs p = 9.4e-5) — the shape agrees at the 10–20 % χ² excess level, not statistically perfectly.
2. Replace "no dipole" with the measured dipoles (sw_stairs ty-dipole z = −10.3 etc.).
3. Correct §3 out-of-range signs/magnitudes per station (T10, T01 model-high; T00_t45p low).
4. Remove "800–900 m.w.e."; max analysed X = 239.2.
5. Drop "X tested by the shape" (disk truncation is X-dependent).
6. Narrow the k-level attribution to the E03→E07 difference (0.713 vs 0.727 area/k ratio).
7. "Four tilted stations validate" → three (1.12/1.19/1.18 vs 1.75/2.24/1.92).
Append an "r1 fixes" list. Keep ≤ 100 lines. Code edits only if needed for (1)/(2), in `tools/analysis/e07_*`. ≤ 4 threads, nice 10, commands < 90 s. Never `pkill -f`/`pgrep -f`. No git. No subagents.
Report ≤ 6 lines: p-values per station, dipoles, files changed.

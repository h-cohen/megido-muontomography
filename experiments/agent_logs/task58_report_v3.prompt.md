# Task 58 — Status report v3 (user feedback round 2)

Builder: `scripts/make_status_report.sh`, `tools/report/build_status_report.py`, `tools/report/report_config.yaml`, tests `tests/test_status_report.py`, outputs `docs/status/`. Keep everything regenerable from artifacts (no hard-coded numbers); keep the ACCEPTED/VALID filter.

## User feedback → changes
1. **Output folder + log.** Outputs stay in `docs/status/` (current `status_report.{html,pdf}`, `figures/`, dated `archive/`). On every build, append one line to `docs/status/GENERATION_LOG.md` (UTC time, git commit, dirty flag, output paths, which experiments were included/excluded and why, any PENDING items) and print the same summary to stdout. Document it in `docs/status/README.md`.
2. **Figure 1 Geant4 points.** The E02 Geant4 points currently look like "a line ending with a dot" (open circle with a grid-spacing bar). Make them simple: plain filled markers, no bars, legend "full Geant4 simulation (check)". Caption one sentence: the markers are independent full-simulation results at the tested sizes; they agree with the curve within the size grid.
3. **Short figure titles**, plain "Y vs X": "Void size vs exposure", "Void size vs direction", "Void size vs depth", "Fast model vs Geant4" (plus the multi-station figure, item 5). Shorten all captions to ≤ 2 plain sentences; definitions live in the Definitions box.
4. **Explain the fast model in the text** (Data/Method section, 2–3 lines, numbers from artifacts): what it is (predicts the muon count per direction from the rock thickness along each line of sight through the LiDAR model, using a survival curve fitted to Geant4 empty-rock runs, including the detector response), why (a map in ~0.1 s instead of hours of Geant4, so thousands of void positions can be scanned), and how it was checked (N Geant4 test voids, joint scale a ± σ from the latest records — now 11 terms, 1.108 ± 0.061, per `experiments/reviews/E07_closure.md`). Add "fast model" to the Definitions box.
5. **Multi-station results (E07).** Add E07 per-station checks from `experiments/reviews/E07_closure.md` / `runs/E07_closure/`: a table row ("E07 — multi-station: station checks", key number "7 of 8 stations agree with the fast model (χ²/dof 1.03–1.19)") and a simple figure "Station check vs station": χ²/dof per station (bar or dot), tilted vs untilted marked, the failing station shown with its reason (outside the fitted rock-thickness range). Put E07's status in the config as `VALID` gated on the review file `experiments/reviews/E07_closure_r1.md` containing `VERDICT: APPROVE`; otherwise status `PENDING REVIEW` and it is filtered out automatically. (A reviewer is running now; do not wait for it — implement the gate.) Do NOT include the normalisation k ≈ 0.63 or the two-station anchor as results; they may appear only as one "open items" bullet.
6. Keep ≤ 2 pages if possible (≤ 3 if the E07 figure needs it). Same visual style.

## Verify
Regenerate; render the PDF to PNG and look at every page; fix clutter; update tests (log line written; E07 gate both ways); `uv run pytest tests/test_status_report.py -q` passes.

## Rules
≤ 4 threads, nice 10. Each command < 90 s. Never use `pkill -f`/`pgrep -f`. Write only `tools/report/**`, `scripts/make_status_report.sh`, `docs/status/**`, `tests/test_status_report.py`. No git. No subagents.

## Report (≤ 8 lines)
changes per item; pages; tests; E07 gate state.

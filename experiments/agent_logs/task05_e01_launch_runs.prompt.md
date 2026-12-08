# Task 05 — Launch E01 full Geant4 runs (ops; launch + verify startup only)

Read: `CLAUDE.md`, `WORKFLOWS/experiment-execution.md`, `experiments/specs/E01_ready_baseline.md` (§Runs), `experiments/reviews/E01_implementation_notes.md` (exact pilot commands/flags), `experiments/reviews/E01_r1.md` (G4 side approved; issue 5: R5 uses its own exposure).

Runs (sim already built in `build/sim`; do NOT modify or rebuild code):
- R2 full tunnel off, 2,000,000 events; R3 full tunnel on, 2,000,000; R4 sky (full, rock→air, emin 0.2), 2,000,000; R5 full tunnel on, emin 1 GeV, 300,000.
- Seeds: use the same seed pair for R2 and R3 (A/B), record all seeds. Use exactly the same flags as the corresponding pilots except event count.
- Check `uptime`/free cores first. Plan: two lanes of 32 threads (lane A: R3 then R5; lane B: R2 then R4), via one driver script `scripts/run_e01.sh` launched with nohup; each run has its own config copy `experiments/configs/E01_R<n>.json|mac`, log `experiments/logs/E01_R<n>.log`, PID `experiments/pids/E01_lane<A|B>.pid`, output `runs/E01_R<n>/`. On each run's completion the driver appends a record to `experiments/results.jsonl` (use flock) with status ok/error, duration, events, exposure from summary.txt, output size.
- Verify startup after ~60 s: processes alive, logs show run start and event progress, no errors. Then RETURN — do not wait for completion.

Rules: no code edits outside `scripts/run_e01.sh`; no git; no subagents.
Report back (<=10 lines): exact commands, PIDs, startup status, expected finish time.

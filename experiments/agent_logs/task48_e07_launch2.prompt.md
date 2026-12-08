# Task 48 — Launch E07 stage 2 (ops: launch + verify startup only)

## Read
- `CLAUDE.md`, `WORKFLOWS/experiment-execution.md`
- `experiments/specs/E07_multistation.md` (Amendment A)
- `experiments/reviews/E07_plan.md` §7 (task42 positions, §7.6 stage-1 launch)
- `scripts/run_e07.sh`

## Do
1. Confirm stage 1 (sw_stairs null + anchor) is still running healthily; do not touch it.
2. Dry-run stage 2 (the remaining stations: per Amendment A). Confirm every per-station gate passes (rebase identity, g4check, seeds, S(X) badge). A station whose gate fails is NOT launched; report it.
3. Threads: S01 has finished. Check `uptime`: if the 1-min load < 40 use 24 threads, else 16. Stage 1 keeps its threads.
4. Launch stage 2 with nohup, `E07_ALLOW_LAUNCH=1`, `E07_STAGE=2`, isolated `experiments/{configs,logs,pids}/E07_*`, the `sim/build_e07` binary. Check output size estimate (must be ≪ 50 GB, under `runs/`).
5. Verify after ~90 s: processes alive, events progressing, no errors.
6. Append "stage-2 launch" to `experiments/reviews/E07_plan.md`: command, PIDs, threads, ETA (UTC), seeds, any station held back.

## Rules
- Every command < 90 s. Never use `pkill -f`/`pgrep -f`.
- No code edits. No git. No subagents.

## Report (≤ 6 lines)
- command, PIDs, threads
- stations launched / held
- ETA
- startup status

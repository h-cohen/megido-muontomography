# Task 45 — Launch E07 stage 1 (ops: launch + verify startup only)

## Read
- `CLAUDE.md`
- `WORKFLOWS/experiment-execution.md`
- `experiments/specs/E07_multistation.md` (Amendment A)
- `experiments/reviews/E07_plan.md` §7 (task42)
- `scripts/run_e07.sh`

## Do
1. Dry-run stage 1 (the sw_stairs null + the sw_stairs void anchor, 2e6 each, paired seeds). Confirm that the gates pass.
2. Check `uptime`: the S01 run (16 threads) is still active. Use 16 threads if the 1-min load is < 80, otherwise 8.
3. Launch stage 1 ONLY, with nohup, `E07_ALLOW_LAUNCH=1` and isolated `experiments/{configs,logs,pids}/E07_*`, using the `sim/build_e07` binary.
4. Verify after ~90 s: processes alive, events progressing, no errors.
5. Append "stage-1 launch" to `experiments/reviews/E07_plan.md`: the command, PIDs, threads, the ETA (UTC) and the seeds.

## Rules
- Do NOT launch stage 2.
- Do not touch S01. Every command < 90 s. Never use `pkill -f`/`pgrep -f`.
- No code edits. No git. No subagents.

## Report (≤ 6 lines)
- the command
- PIDs
- threads
- ETA
- startup status

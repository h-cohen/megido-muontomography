# Task 17 — Launch the E02 full scan (ops: launch + verify startup only)

**Read first:**
- `CLAUDE.md`
- `WORKFLOWS/experiment-execution.md`
- `scripts/run_e02.sh`
- `runs/E02_plan_dryrun.txt`
- `experiments/reviews/E02_r2.md` (APPROVED)

Run the reviewed plan exactly; do NOT modify code or `run_e02.sh`:
- the paired standard-generator reference
- the six void runs (L = 2.0, 1.5, 1.0, 0.7, 0.5, 0.3), seed-identical prefixes
- the full-acceptance null extension (1.8e6, new seeds) into `runs/E02_fullacc_ext`

**Before launching:**
- Check `uptime` and free cores; the machine is shared.
- Use up to 48 threads if the load is below 16; otherwise 32.
- Check the free disk on the runs symlink target.

**Launch** with nohup through the driver, using its isolated configs, logs and PIDs (`experiments/{configs,logs,pids}/E02_*`).

**Verify after ~90 s:**
- processes are alive
- the logs show the run start and event progress
- there are no errors

Then RETURN. Do not wait for completion.

**Pre-defined top-up rule** (record it in `experiments/reviews/E02_implementation_notes.md` under "launch"): after the scan, if the L = 0.3 central-window flip MC error exceeds 20%, one top-up of all paired runs is allowed, sized to reach 20%. The top-up is capped at +50% of the original events. Otherwise, report the result as MC-limited.

**Rules:**
- No code edits.
- No git.
- No subagents.

**Report back (≤ 8 lines):**
- the exact command
- PIDs
- threads
- startup status
- expected finish time (UTC)

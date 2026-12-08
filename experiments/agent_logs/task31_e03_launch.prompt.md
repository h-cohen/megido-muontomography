# Task 31 — E03: apply the r1 pre-launch fixes, then launch

## Read
- `CLAUDE.md`
- `WORKFLOWS/experiment-execution.md`
- `experiments/reviews/E03_r1.md`
- `experiments/specs/E03_location_scan.md` (incl. Amendment A)
- `experiments/reviews/E03_implementation_notes.md`
- `scripts/run_e03.sh`

## Do
1. **Fixes.**
   - Reseed the `_w25` nested pair with new recorded seeds, distinct from the anchor pair.
   - Remove the stale `launch.list`.
   - Fix the `void_rot_deg` yaw-sign doc.
   - Add the S(X)-range badge to the template outputs.
   - Regenerate the plan and dry-run it: N, seeds, hours, GB.
2. **Launch** the full E03 list through `scripts/run_e03.sh`: null60 3.0e6; the a30cross ref + void 2.3e6 each; the reseeded `_w25` pair 0.2e6 each.
   - Use the E03 build dir (do not touch the binary the S01 runs use).
   - The machine is shared and the S01 runs hold 16 threads. Check `uptime`: use 16 threads if the 1-min load is < 45, otherwise 8.
   - nohup; isolated `experiments/{configs,logs,pids}/E03_*`.
   - Verify after ~90 s: processes alive, events progressing, no errors, records step OK.
   - Do NOT wait for completion.
3. Append a "launch" section to the implementation notes: the command, PIDs, threads, the ETA (UTC), and the seeds.

## Rules
- Do not touch the S01 runs. Never use `pkill -f`/`pgrep -f`. Every command < 90 s.
- No spec or state-file edits. No git. No subagents.

## Report (≤ 8 lines)
- the fixes
- the launch command, PIDs, threads, and ETA
- the startup status

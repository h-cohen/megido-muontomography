# Task 28 — S01: launch the cube anchors + fix the surrogate source map (review r1)

## Read first
- `CLAUDE.md`
- `WORKFLOWS/experiment-execution.md`
- `experiments/reviews/S01_r1.md` (CHANGES_REQUIRED; follow its recommendations)
- `experiments/specs/S01_surrogate.md`
- `experiments/reviews/S01_notes.md`
- `scripts/run_s01.sh`

## PI decisions
- **Step-3 runs:**
  - `S01_ref` 4.5e6;
  - `S01_void_L4.0` 3.5e6;
  - `S01_void_L3.0` 4.5e6.
  
  Same seeds (paired prefixes), standard generator (r = 2 m, θ ≤ 17°, vacuum outside), as in E02. **Drop the chimney.** The optional θ ≤ 60° null is deferred to the E03 spec.
- The 15% target is defined on the template amplitude. The decision rests on the joint amplitude a, using E02 + the anchors.

## Do
1. **Launch.**
   - Edit `scripts/run_s01.sh` to remove the chimney. Make sure its per-run record step works: the E02 driver failed with `KeyError: 'threads'`; do not copy that bug.
   - Dry-run and check N, seeds, flags and the cover checks.
   - Check `uptime` and the free cores: the machine is shared. Use 32 threads (16 if the load is > 40).
   - Launch with nohup and `S01_ALLOW_LAUNCH=1`, using isolated configs/logs/pids (`experiments/{configs,logs,pids}/S01_*`).
   - Verify the startup after ~90 s: processes alive, events progressing, no errors.
   - Do NOT wait for completion.
2. **Surrogate fix** (r1 major, while the runs proceed; ≤ 8 threads).
   - Make the r⁰ source map consistent with the generator: either convolve the analytic r⁰ with the multiple-scattering migration from *sampled* to arrival direction, or use a K from sampled → reco directions. Choose based on r1, and document why.
   - Hard generator edges must be handled correctly for arbitrary angular windows (E03).
   - Re-run validation step 1 (null closure on the 3e6 null AND the E02 reference, including the bins near the 17° cut) and step 2 (the combined amplitude).
   - Extend S(X) beyond 106 m.w.e. only if the existing data allow it; otherwise state the valid X range explicitly in the surrogate API (raise or flag outside it).
3. Tests updated, all passing. Append "r1 fixes + launch" to `S01_notes.md`.

## Rules
- Write only: `tools/surrogate/`, its tests, `scripts/run_s01.sh`, `experiments/configs/S01_*`, `runs/S01_*`, `S01_notes.md`, and record appends.
- Do not edit `sim/`, `tools/viewer`, the specs, or the state files.
- Every command < 90 s, or nohup + polling. Never use `pkill -f`/`pgrep -f`. No git. No subagents.

## Report (≤ 12 lines)
- the exact launch command, PIDs, threads, and expected finish (UTC)
- the closure before and after the fix (reference near the cut, and the null)
- the new amplitude a ± σ
- the valid X range
- the tests

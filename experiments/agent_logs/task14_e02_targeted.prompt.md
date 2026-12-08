# Task 14 — E02 Amendment A: void-targeted generator, nested disk check, analysis fixes, targeted pilots

## Read first
- `CLAUDE.md`
- `experiments/specs/E02_void_resolution.md`, especially **Amendment A** at the end (the contract)
- `experiments/reviews/E02_implementation_notes.md` (your predecessor's notes: commands, pilots, open issues)
- `scripts/run_e02.sh`
- `tools/analysis/void_detection.py`
- `sim/src/PrimaryGeneratorAction.cc` and `sim/src/Actions.cc`

Check `uptime` first; the machine is shared. Use ≤ 32 threads, one G4 process at a time.

## Implement
1. **sim:** `gen_disk_center_m` cfg key plus CLI flag. Default `0 0 0`, which keeps current behaviour exactly; re-verify by checking a small run's summary exposure against before.
   - The disk is perpendicular to each sampled direction, centred at the given point; the line is extended back to the generation sphere.
   - Store the per-event generation impact point (disk-frame radius) in the events ntuple if it isn't there already.
   - Rebuild.
2. **Nested disk check (Amendment A).** Report the fraction of detected MIP 4/4 tracks with generation radius 2–3 m, ± stat. Use a fresh r = 3 m run if the old one lacks the impact point, sized ≤ 1 h.
3. **Targeted template pilots.** Geometry: void centre z = 14.6009 m (from the notes), rot 61°, vacuum outside.
   - Compute θ_t and R_t(L) as in the amendment and record them.
   - Margin scan m_s ∈ {0.25, 0.5, 1.0} m for L = 2.0 and L = 0.3. Each is a paired void + ref run with the same targeted generator and seeds.
   - Size the runs so the L = 0.3 template peak MC error is ≤ 20% where possible. Report events, exposure and wall time.
   - Checks (i)–(iii) from the amendment. Check (ii) uses the existing `runs/E02_pilot` L2.0 / ref outputs.
4. **Full-acceptance reference.** Pilot r_i^0 with the standard generator (r = 2 m, vacuum, θ ≤ 40°), ≥ 3e6 events if it fits ≤ 4 h wall; otherwise a smaller N plus the estimate for the rest.
5. **`void_detection.py`:**
   - template MC error in Z_A
   - T grid from 1 h to 10 yr, log-spaced
   - `mc_limited` flag
   - monotonicity assertion in L
   - accept targeted-template inputs (exposure from each run's summary)

   Update the tests; all must pass.
6. **Driver.** Update `scripts/run_e02.sh` for the full plan: targeted paired templates for all six L at the chosen m_s, plus the full-acceptance reference. Add a budget estimate. Do NOT launch it.
7. **Analysis.** Run the analysis on the targeted pilots (L = 2.0 and L = 0.3) and produce a provisional T_det table.

## Write-up
Append an "Amendment A" section to `experiments/reviews/E02_implementation_notes.md` covering:
- changes (file:line)
- commands
- nested-check result
- θ_t and R_t
- the margin-scan table: L, m_s, excess ± MC error, events, wall time
- checks (i)–(iii)
- the null-map run
- the provisional T_det table
- the full-run budget
- open issues

## Rules
- Outputs only under `runs/E02_*`.
- Do not modify `runs/E00_*`, `runs/E01_*`, existing `runs/E02_pilot*` or `runs/E02_stage0*` (read-only).
- Do not edit specs, state files or `tools/viewer`.
- No git. No subagents.

## Report back (≤ 20 lines)
- nested check
- margin choice
- checks (i)–(iii)
- L = 2.0 and 0.3 template excess ± MC
- provisional T_det (targeted/blind, σ_sys 0/2%)
- full-run budget
- tests
- blockers

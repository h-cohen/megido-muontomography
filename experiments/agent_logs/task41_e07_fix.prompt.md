# Task 41 — E07: implement the r1 gates (rebaser, identity gate, seeds, badges); prepare the launch (do NOT launch)

## Read
- `CLAUDE.md`
- `experiments/reviews/E07_r1.md`
- `experiments/specs/E07_multistation.md` (incl. Amendment A)
- `experiments/reviews/E07_plan.md`, `experiments/reviews/E07_implementation_notes.md`
- `scripts/run_e07.sh`

## Do
1. **Exact mesh rebaser** for the new station positions. The rebase gate is the identity: ray-traced path lengths through the rebased meshes equal those through the originals, for a fan of rays from each station (tolerance 1e-6 m). Also run g4check per station (overlaps, chord fan).
2. **Seeds.** Fix and record them for every null and anchor run. Each anchor pair shares the seeds of its station's null (paired prefix design, as in E02).
3. **Overburden badges.** Compute each station's opacity range over its acceptance and compare it with the S(X) validity range (58.1–105.8 m.w.e., to be extended by E03 null60). Store the badge per station.
4. **The E08 multi-station void anchor.**
   - Choose one off-axis void, L = 3 m (large ΔX, so the signal is measurable), visible from both sw_stairs and T00_along_t45p, with ≥ 1 m cover. Ideally choose it where the two views differ strongly.
   - Write the configs, with void runs paired to each station's null.
5. **Update `scripts/run_e07.sh`** to the Amendment-A run list and launch order:
   - stage 1: the sw_stairs null + the sw_stairs anchor;
   - stage 2: the remaining stations, each gated on its rebase/g4check pass.
   
   Also fix the thread clamp and the minor issues from r1. Dry-run it and print N, seeds, hours and GB.
6. Tests, all passing. Append "r1 fixes" to `E07_plan.md`.

## Rules
- Do NOT launch Geant4 runs other than g4check/smoke tests (≤ 8 threads; S01 and E03 are running on a heavily loaded machine).
- Use `sim/build_e07` only. No edits to the specs, the state files or the viewer.
- Every command < 90 s, or nohup + polling. Never use `pkill -f`/`pgrep -f`. No git. No subagents.

## Report (≤ 10 lines)
- the rebase identity results
- g4check per station
- seeds
- the badges
- the anchor void choice
- the dry-run plan
- issues

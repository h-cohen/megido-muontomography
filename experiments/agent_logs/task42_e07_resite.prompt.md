# Task 42 — E07: apply the station nudges/re-siting, then re-gate (no launches)

## Read
- `experiments/reviews/E07_plan.md` ("r1 fixes" section)
- `DECISIONS.md` (last entry)
- `tools/geometry/rebase_station.py`
- `scripts/run_e07.sh`

## PI decision (simulation candidates)
- Apply the minimal nudges:
  - T00_along_t45p: (−0.05, −0.05) m;
  - T01: (0, −0.10) m;
  - T00_along_t0: (−0.15, −0.05) m.
- Re-site T06 and T13 to the nearest floor point that passes the full g4check (envelope fit, overlaps, bar fan, chord fan), searching outward in 5 cm steps. Keep each station's orientation and tilt.
- Record the original and new positions and the shift in the station JSON and in `E07_plan.md`.

## Then
- Re-run the rebase identity gate and g4check for all changed stations.
- Recompute the layout metrics for (i)–(iii) with the new positions, to confirm the changes are negligible (report the deltas).
- Re-run the dry-run of `run_e07.sh`: all stages should now pass their gates.
- Move the T00_t45p void anchor config if its station moved, keeping the same world void position.

## Rules
- Only g4check/smokes, ≤ 8 threads (S01/E03 are running). `sim/build_e07` only.
- No edits to the specs, the state files or the viewer. Every command < 90 s. Never use `pkill -f`/`pgrep -f`. No git. No subagents.

## Report (≤ 8 lines)
- the new positions
- the gate results
- the metric deltas
- the dry-run status

# Task 20 — E06 tunnel station survey (geometry only)

## Read first
- `CLAUDE.md`
- `experiments/specs/E06_station_survey.md` (your spec; implement it fully)
- `experiments/specs/PROGRAM_void_capability.md` §2 and §4
- `docs/sim_chain_evidence.md` §4–§6
- `configs/positions/*.json`
- `configs/geometry/sw_stairs_15m_az61_full.cfg`
- the existing mesh loaders in `tools/geometry/`

## Do
- Implement `tools/survey/` and its tests.
- Run the survey.
- Produce the figures.
- Do both validations from the spec:
  - the vertical rock path at sw_stairs;
  - ray-trace opacity vs the Geant4 `opacity before entry` from `runs/E02_full_ref`. That run is read-only and may still be being written by E02; if so, use `runs/E02_pilot` or the E01 reference.
- Write `experiments/reviews/E06_notes.md`. Append a record to `experiments/results.jsonl`.

## Rules
- CPU ≤ 8 threads (a shared machine; the E02 Geant4 scan holds 32 threads, do not touch it).
- ≤ 3 h. Outputs under `runs/E06_survey/`.
- Do not edit `sim/`, `scripts/run_e02.sh`, `tools/viewer`, or the specs and state files.
- Python via uv. No git. No subagents.

## Report (≤ 15 lines)
- the number of candidates and the tunnel coverage
- the validation numbers
- the key coverage findings (where single vs stereo coverage is good)
- what the sim needs for tilt
- the figures
- issues

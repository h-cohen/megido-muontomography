# Task 39 — E07 Phase B: choose station layouts + plan the per-station null runs (dry-run only)

## Read
- `CLAUDE.md`
- `experiments/specs/E07_multistation.md` (Phase B)
- `experiments/reviews/E06_notes.md`, `runs/E06_survey/` (`candidates.json`, coverage, the `evaluate_layout` function)
- `experiments/reviews/E07_implementation_notes.md` (tilt support, `scripts/run_e07.sh`)
- `experiments/reviews/E03_implementation_notes.md` (null60 sizing, cost per event)
- `experiments/reviews/E04_results.md`
- `docs/reference/cafeteria_two_view_METHOD.md` §11 (δz ≈ √2 σ_t z²/b)

## Do
1. **Choose three layouts** from the 142 E06 candidates (sw_stairs is always included, as the reference station):
   - (i) 2 stations;
   - (ii) 3–4 stations along the tunnel;
   - (iii) 4–6 stations including 30–45° tilts.
   
   **Objective:** maximise coverage of the region of interest (hill within 40 m of the tunnel) seen by ≥ 2 stations, plus the stereo angle, plus the δz metric. Use σ_t = 3.05° resolution as the angular error; the distance z and baseline b come from the geometry.
   - Respect the siting envelope (the clearance check).
   - Greedy or exhaustive search: document the method and show that the chosen layouts are near the best you found.
   - Write `runs/E07_layouts/layouts.json` and figures `reports/figures/E07_layouts*.png` (≤ 3): plan view, coverage, and a δz map.
2. **Plan the Geant4 null per station** (union of the stations in all layouts):
   - standard generator, θ window wide enough for the station's acceptance in its own (tilted) frame;
   - size N so there are ≥ 50 tracks per 3° bin wherever they are reachable;
   - give N, hours at 32 threads and GB per station, and the total.
   - **Cap:** ≤ 40 h at 32 threads and ≤ 20 GB for all the stations together. If it is over the cap, propose a prioritised subset.
   - Add the station configs (position-config schema + tilt) under `configs/positions/E07_*.json` or `experiments/configs/E07_*`.
   - Extend `scripts/run_e07.sh` (dry-run by default; `E07_ALLOW_LAUNCH=1`; schema-checked records).
   - Pilot ≤ 15 min at ≤ 8 threads for one tilted station, to measure its cost.
3. Write `experiments/reviews/E07_plan.md`: the layouts and their metrics, the run plan, and the pilot cost.

## Rules
- The S01 and E03 Geant4 runs are active: use `sim/build_e07` only; ≤ 8 threads.
- No launches beyond the pilot. No edits to the specs, the state files or the viewer.
- Every command < 90 s, or nohup + polling. Never use `pkill -f`/`pgrep -f`. No git. No subagents.

## Report (≤ 12 lines)
- the layouts and their metrics
- the run plan (N, h, GB)
- whether it fits the cap
- the pilot cost
- issues

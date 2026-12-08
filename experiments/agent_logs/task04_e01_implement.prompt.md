# Task 04 — Implement E01 (full geometry + bars + digitisation) and run pilots only

Read first: `CLAUDE.md`, `experiments/specs/E01_ready_baseline.md` (THE spec — follow it exactly), `docs/legacy_code_review.md` §3, §6.3, `docs/measured_data_characterization.md`, `WORKFLOWS/code-standards.md`, `WORKFLOWS/experiment-execution.md`, `README.md`.

## Do
1. Implement spec §Method: sim `geometry_mode = legacy|full` (+ tunnel on/off), tunnel + envelope + 92 bars from `detector_bars.csv`, detector G4Region cuts, secondaries-kill rule, new `events` and `bars` ntuples with before-envelope rock/tunnel lengths; fix g4check scintillator material to vinyltoluene. Legacy mode must stay output-identical.
2. Write config `data/geometry/sw_stairs_15m_az61/terrain_full.cfg` (or a repo `configs/` overlay, repo-relative mesh paths per Config::Resolve rule) for full mode.
3. Implement digitiser + reconstruction in `tools/analysis/` (module + CLI) with all parameters in `configs/digitisation/position3_v1.yaml` (each value cites the characterization doc section). Add focused pytest tests (`uv add --dev pytest`): position formula round-trip, charge sharing partition, track fit on a synthetic straight line returns exact angles, site-frame rotation for azimuth 61°.
4. Pilots only (NO 2M runs): S1 = rerun E00 legacy 200k sw_stairs and confirm identical to E00 (row count + KS); full tunnel-on 20k pilot, full tunnel-off 20k, sky 20k (32 threads). Report runtime/event and output size/event, projected for 2M; S2 ray trace with tunnel vs `pathlength.npz` (median/max |Δ|); S3 vertical-muon edep peak in a bar; run digitiser+reco on the pilot and report reco efficiency, 4-of-4 fraction and a first angular-resolution estimate (with its low stats caveat).
5. Records in `experiments/results.jsonl`; logs/PIDs per workflow; outputs `runs/E01_pilot_*`.
6. Write `experiments/reviews/E01_implementation_notes.md`: what changed (file:line), design choices where spec was ambiguous, pilot numbers, projections, open issues.

## Rules
- Do not edit: CLAUDE.md, DECISIONS.md, RESEARCH_STATE.md, HANDOFF.md, EXPERIMENT_MAP.md, AGENT_ROUTING.md, WORKFLOWS/, PROMPTS/, specs, docs/*.md written by others. No git commits. No subagents. No void/anomaly code. No tuning of digitisation to match measured data.
- At most one recovery retry per failing run. If S1 or S2 fails: stop and report.

## Report back (<=20 lines)
Changed files; tests result; S1, S2, S3 numbers; pilot rates/eff/resolution; runtime + size projections for 2M runs; deviations from spec; blockers.

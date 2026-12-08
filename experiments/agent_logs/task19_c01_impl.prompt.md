# Task 19 — C01 flux calibration: comparability, implementation, pilot (do NOT run the full sim)

## Read first
- `CLAUDE.md`
- `WORKFLOWS/experiment-execution.md`
- `experiments/specs/C01_flux_calibration.md` (your spec)
- `experiments/specs/PROGRAM_void_capability.md` §1–2
- `docs/measured_data_characterization.md`
- `docs/sim_chain_evidence.md`
- `DATA.md`

## Do
1. **Comparability (spec "Data", blocking).**
   - Work out from the HistsOut file contents what enters `txtyN`/`txty`/`altaz`: the selection, the angle conventions and the live time.
   - Decide the matching simulated selection.
   - Write `experiments/reviews/C01_notes.md` §1 with evidence. If the outcome is "selection-limited", stop after this step and report.
2. **Implement.**
   - Open-sky simulation config: G4_Galactic outside, E_min 0.2 GeV, θ ≤ 81°, disk 2 m, plus a nested 3 m check. Reuse the existing `--sky` path and E02 flags; no new physics.
   - The digitise/reco/selection that matches step 1.
   - The fitter `tools/analysis/flux_calibration.py`: Poisson likelihood, k and Δn, an optional azimuth nuisance, sim MC error, and stability variations.
   - Tests in `tests/test_flux_calibration.py`: recover injected k and Δn on toys; coverage sanity.
3. **Pilot.**
   - ≤ 45 min wall at ≤ 8 threads (a shared machine; E02 holds 32 threads, do not touch it).
   - Run the full chain end to end and fit k on the pilot.
   - Measure the time per selected track.
   - Size the full run (N for MC error ≤ ½ the data error per used bin): N, wall time and disk.
4. **Driver.** Add `scripts/run_c01.sh`, dry-run by default, launching only with `C01_ALLOW_LAUNCH=1`, using isolated configs/logs/pids. Do NOT launch the full run.
5. **Notes.** Append the implementation, the pilot result (k_pilot ± stat) and the full-run plan to `experiments/reviews/C01_notes.md`.

## Rules
- Do not touch the E02 processes, `scripts/run_e02.sh`, `runs/E02_*` (read-only), `tools/viewer`, or the specs and state files.
- Outputs only under `runs/C01_*`. Python via uv. No git. No subagents.

## Report (≤ 15 lines)
- the comparability verdict and the matched selection
- the pilot k ± stat, and the plain rate ratio
- the full-run plan
- the tests
- open issues and `[NEEDS INPUT]` items

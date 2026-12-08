# Task 24 — E02 full-scan analysis, record backfill, results report

## Read first
- `CLAUDE.md`
- `WORKFLOWS/experiment-execution.md`
- `experiments/specs/E02_void_resolution.md` (incl. Amendment A)
- `experiments/reviews/E02_r2.md` (APPROVED; its post-run items are mandatory)
- `experiments/reviews/E02_implementation_notes.md` (incl. "r1 fixes" and "launch" §R.5)
- `scripts/run_e02.sh` (do not edit; read only the analysis command it prints at the end)
- `DECISIONS.md` (the last 4 entries: the rate decision and the geometry question)

## Inputs (complete)
- `runs/E02_full_ref`
- `runs/E02_void_L{2.0,1.5,1.0,0.7,0.5,0.3}`
- `runs/E02_fullacc_ext` + `runs/E02_amendA/fullacc_ref` (the null: 3e6 events)
- driver log `experiments/logs/E02_driver.log`

## Do
1. **Backfill the run records.**
   - The driver's record step failed with `KeyError: 'threads'` for every run.
   - Append one record per run (8 runs) to `experiments/results.jsonl`, using the existing record schema with the actual parameters from the run.mac/summary/driver config: N, seeds, flags, T_exposure, wall time, host, threads, the output paths and checksums.
   - Explain the bug in the notes. Do not edit `run_e02.sh`; propose the one-line fix in the notes.
2. **Sanity.**
   - Pairing check: identical events outside the void cone, for every L.
   - Flip counts per L.
   - The L = 0.3 central-window flip MC error. Apply the top-up rule §R.5 by *reporting* whether a top-up is triggered; do NOT launch one.
3. **Analysis.** Run `void_detection.py` with the reviewed settings: 3° primary, 1.5° secondary, σ_sys ∈ {0, 1, 2, 5}% plus the floor row, 10⁴ null toys, 10³ signal toys. Then apply the r2 post-run items:
   - **(a) Blind sensitivity, physics projection.** Use the smoothed 3e6 null as a *known expectation*, with σ_sys as the model uncertainty. Report the null-MC error separately, as a sufficiency check.
   - **(b)** Re-check the smoothing bias at 3e6 (pull mean and rms, especially near steep opacity gradients).
   - **(c)** Use a tail-fitted blind threshold where the toys are sparse.
   - **(d)** Correct the misattribution of the blind limit in the notes (r2 major comment).
   - **(e)** Fix the host-string and record nits.
4. **Exposure / rate convention** (PI decision, 2026-12-06):
   - **Nominal** = the Guan flux as generated, with a ±15% high-energy normalisation nuisance (add it as a correlated normalisation term).
   - Also give an **optimistic bracket** at the sky-scaled rate: ×1.64 at sw_stairs, from `runs/C01_slope` (0.2172 vs 0.1327 Hz).
   - State that the absolute rates are conditional on the open detector-geometry question (lever arm s = 0.86, DAQ vs sim; `experiments/reviews/C01_notes.md` §7). Relative signals are unaffected.
5. **Deliverables per L** (all six sizes):
   - Δr maps and Z maps;
   - targeted Z_A(T) curves for each σ_sys;
   - T_det at 3σ and 5σ (targeted);
   - blind T_det at 50% and 90% power (KS-gated; "not calibrated" where the gate fails);
   - the localisation error.
   
   Combine these into one **T_det table**: L × {targeted, blind} × σ_sys {0, 1, 2, 5%, floor} × {nominal, optimistic}.
   - Monotonicity in L must hold. Any violation is reported, not hidden.
   - Mark MC-limited cells.
   
   Plus a minimal-detectable-L vs exposure summary at T = 7 d, 30 d, 90 d and 1 yr.
6. **Report.** Write `experiments/reviews/E02_results.md` (≤ 200 lines: the tables, figures under `reports/figures/E02_*.png`, and the key findings). Append the analysis records to results.jsonl.
7. **S01 groundwork** (no new runs): from these runs, extract and save:
   - the per-bin survival vs opacity S(X);
   - the scattering + resolution kernel estimated from the flips;
   
   to `runs/E02_analysis_final/surrogate_inputs/`. A later task builds the surrogate.

## Rules
- ≤ 16 threads.
- Outputs under `runs/E02_analysis_final/` (do not overwrite older analysis dirs), `reports/figures/E02_*`, `experiments/reviews/E02_results.md`, and notes appended to `E02_implementation_notes.md`.
- Do not edit `sim/`, `scripts/run_e02.sh`, `tools/viewer`, the specs, or the state files (except appending to results.jsonl).
- Python via uv. No git. No subagents.

## Report (≤ 15 lines)
- the records backfilled
- the pairing and flip sanity checks; whether a top-up is triggered
- the T_det headline table (targeted and blind; nominal; σ_sys 0 and 2%; floor)
- the minimal detectable L at 30 d and 1 yr
- the smoothing-bias result
- issues

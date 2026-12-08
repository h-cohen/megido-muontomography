# Task 24c — Write the E02 results report from the FINISHED analysis outputs (no new long computations)

All analysis runs are complete in `runs/E02_analysis_final/`:
- `bin3p0_{known,propagated}`, `bin3p0_known_norm15`, `bin3p0_known_norm15all`
- `bin1p5_{known,propagated}`
- `sanity.json`, `records_backfill.jsonl`, `surrogate_inputs/`
- `report_assets.py`, `analysis_records.py`

Spec of what to deliver: `experiments/agent_logs/task24_e02_analysis.prompt.md`, items 2–7. Context:
- `experiments/reviews/E02_r2.md`
- `DECISIONS.md` (last entries: nominal = Guan with a ±15% normalisation; optimistic = ×1.64 sky-scaled; the geometry question s = 0.86)

## Do (every command must finish in < 90 s; anything longer runs with nohup and is polled briefly; never `pkill -f`)
1. Verify that the backfilled records are in `experiments/results.jsonl` exactly once each. Append the analysis records (`analysis_records.py`) if they are not there yet.
2. Build the tables from the JSON/CSV outputs:
   - **T_det table:** L × {targeted 3σ, targeted 5σ, blind 50%, blind 90%} × σ_sys {0, 1, 2, 5%, floor}, for the known-null ("physics projection") treatment, nominal rate.
     - Add an optimistic column (rate × 1.64 → T / 1.64 where the result is statistics-limited). Say where that scaling is not valid (the systematic-limited regime).
     - Add the ±15% normalisation variant (norm15).
     - Mark MC-limited and "not calibrated" cells.
   - **Minimum detectable L** at T = 7 d, 30 d, 90 d and 1 yr (targeted 3σ / 5σ, blind 50%), at σ_sys 0 and 2%.
   - **Comparisons:** known vs propagated null; 3° vs 1.5° binning.
   - **Sanity:** pairing, flips, the L = 0.3 MC error, and whether the top-up rule §R.5 is triggered.
   - The smoothing-bias check at 3e6, and the localisation results.
3. Make the figures (`report_assets.py` or similar) → `reports/figures/E02_*.png`, at most 6. Look at each one.
4. Write `experiments/reviews/E02_results.md` (≤ 200 lines):
   - the tables;
   - the key findings, in plain words;
   - the r2 post-run items, each addressed;
   - the caveats: absolute rates conditional on the geometry question and on the flux normalisation; relative signals robust.
   
   Append the notes to `E02_implementation_notes.md`, including the driver `KeyError` explanation and the proposed one-line fix.

## Rules
- Write only: the files above, `reports/figures/E02_*`, and appends to `results.jsonl` and the notes.
- Do not edit `sim/`, `tools/viewer`, the specs, or the state files. No git. No subagents. Python via uv.

## Report (≤ 15 lines)
- the headline T_det table (targeted and blind, σ 0 and 2%, floor; nominal)
- the minimum detectable L at 30 d and 1 yr
- the top-up verdict
- the smoothing bias
- issues

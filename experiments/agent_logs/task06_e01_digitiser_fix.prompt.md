# Task 06 — Fix E01 digitiser per review r1 + add map/acceptance/resolution analysis

Read: `experiments/specs/E01_ready_baseline.md`, `experiments/reviews/E01_r1.md` (issues 1–6 — fix ALL), `experiments/reviews/E01_implementation_notes.md`, `docs/measured_data_characterization.md`, `configs/digitisation/position3_v1.yaml`.

Note: full G4 runs (R2–R5) are running concurrently from `build/sim` into `runs/E01_R*`. Do NOT touch `sim/`, `build/`, `scripts/run_e01.sh`, or those run dirs. Develop and test on `runs/E01_pilot_*` only.

## Fix
1. Charge sharing from the PHYSICAL bars actually crossed (per-bar edep/path from the `bars` ntuple), not virtual cells.
2. Single-bar fallback position per the measured formula (+0.8 cm cell convention, same_cell); keep delta-ray light physically (it is real light) but make clustering pick the primary cluster correctly (adjacent-bar clusters; if >1 cluster in a layer, document the choice rule; real data analysis rule from characterization doc if stated).
3. Use same_cell convention only; remove the next_cell variant from defaults. Record the measured-formula absolute phase vs physical bars (−0.81 ± 0.50 cm, review) as a documented calibration systematic and quantify its effect on angular bias/resolution (run both with and without a −0.81 cm offset applied to all layers; report Δ in angle bias).
4. Implement `track.require_layers` (4-of-4 default, 3-of-4 variant) properly; spurious noise hits in all layers (incl. non-crossed); move origin/parity constants into the YAML; store truth columns in `tracks.npz` (event join).
5. Per-run exposure from each run's summary.txt (R5 has its own).
6. New analysis CLI `tools/analysis/e01_maps.py`: from tracks (reco angles) + truth: rate map (θ 5°, φ 10°; and tx–ty), transmission = rock/sky with Poisson errors, acceptance A(θ,φ) [cm² sr] from sky run (generated flux × disk area normalisation), reco efficiency vs θ, angular resolution (68/95 % containment, Δθ/Δφ bias) vs θ, tunnel effect R3/R2 vs straight-line expectation from `pathlength.npz` (with and without tunnel carve), legacy (E00) vs full comparison, sim-vs-measured overlays (Q_tot, r, multiplicity per layer, reco θ distribution vs measured tracks.xlsx) with KS/χ² stats. Outputs JSON + PNG figures into a given out dir. Test on pilots.
7. Update/add pytest tests for 1, 2, 4. All tests pass.

Write `experiments/reviews/E01_digitiser_fix_notes.md` (changes file:line, pilot numbers before/after: per-layer bias/RMS, 68/95 % resolution, clean vs all).
Rules: no tuning to measured data; do not edit state files/specs/reviews by others; no git; no subagents.
Report back (<=20 lines).

# Task 32 — E04: implement the systematics model and robust detection; run on E02 (no Geant4)

## Read first
- `CLAUDE.md`
- `experiments/specs/E04_robust_detection.md` (your spec; implement it fully)
- `experiments/reviews/E02_results.md`
- `tools/analysis/void_detection.py`
- `tools/surrogate/` (incl. `S01_notes.md` §10: the S(X) valid range)
- `docs/reference/cafeteria_two_view_METHOD.md` §4.2 (sky dipole)

## Do
1. **Implement** `tools/analysis/systematics_model.py` (nuisances 1–8) and `tools/analysis/robust_detection.py` (methods a, b, b′, c), with tests:
   - nuisance maps have the right size and sign;
   - the GRF has the right variance and correlation length;
   - the smooth-background fit absorbs a smooth injected field and not a localised one;
   - toy p-values are uniform under the null.
2. **Register before the signal toys.** Choose method (c)'s order or smoothing from NULL toys only. Write the choice to `runs/E04_registered.json`, with a timestamp, before generating any signal toys.
3. **Run on the E02 location**, with the E02 final templates (expected/surrogate family) and the E02 reference and null maps: all methods × δ ∈ {1, 3, 5}% × ℓ ∈ {1, 3, 10} m × the six L. Use the toy counts from the spec.
   - Calibration: KS gate.
   - Report: T_det targeted and blind; the absorption; L_min at 7 d / 30 d / 90 d / 1 yr.
4. Write `experiments/reviews/E04_results.md` (≤ 150 lines; figures `reports/figures/E04_*.png`, at most 5; look at them) and the records.

## Rules
- CPU ≤ 16 threads; long jobs go under nohup with brief polling; every command < 90 s.
- Never use `pkill -f`/`pgrep -f`.
- The Geant4 runs S01 and E03 are active: do not touch them or the sim builds.
- Outputs under `runs/E04_*`. Do not edit `sim/`, the specs, the state files or `tools/viewer`.
- Python via uv. No git. No subagents.

## Report (≤ 15 lines)
- the registered choice
- the calibration status per method
- the headline L_min table (best calibrated method vs flat 2%) per (δ, ℓ)
- the absorption
- issues

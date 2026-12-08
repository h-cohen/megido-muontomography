# Task 25 — S01 surrogate: implement, plus validation steps 1–2 (no new Geant4 runs)

## Read first
- `CLAUDE.md`
- `experiments/specs/S01_surrogate.md` (your spec)
- `experiments/specs/PROGRAM_void_capability.md` §1, §1b
- `experiments/reviews/E02_results.md`
- `experiments/reviews/E02_implementation_notes.md` (only the sections on the template, flips and smoothing)
- `docs/reference/cafeteria_two_view_METHOD.md` §6 (the aperture sub-ray model)
- `tools/survey/` (E06 ray tracer: reuse it)
- `tools/analysis/void_detection.py` (binning and conventions: reuse them)

## Do
1. **Implement `tools/surrogate/`.** Ray-traced X per bin with aperture sub-rays; S(X) fit; kernel K(X) from truth vs reco on the null; void chord averaging; template μ_i for arbitrary void boxes (centre, size, rotation) and arbitrary stations (E06 candidate schema).
   - Inputs: `runs/E02_analysis_final/surrogate_inputs`, the E02 null `tracks.npz` (truth + reco directions), and the meshes.
   - Write tests: geometry identities, a zero-size void gives zero signal, the vertical chord equals L, a monotone S, and the speed target.
2. **Validation step 1 (null closure)** and **step 2 (combined amplitude across the six E02 sizes, with the variance corrected for moves).**
   - Report the numbers and make figures: `reports/figures/S01_*.png`, at most 4.
3. **Prepare step 3.**
   - Write configs for L = 4 m, L = 3 m and a 1 × 1 × 6 m chimney at the E02 centre, with cover checks.
   - Estimate N per run from the E02 flip-noise scaling for a 15% window error.
   - Write `scripts/run_s01.sh`: dry-run by default, launching only with `S01_ALLOW_LAUNCH=1`, paired with a new reference (or a reuse of `E02_full_ref` if it is long enough; check that).
   - Do NOT launch.
4. **Notes.** Write `experiments/reviews/S01_notes.md` and append the records.

## Rules
- ≤ 16 threads. Every command < 90 s, or nohup + brief polling.
- NEVER use `pkill -f`/`pgrep -f`; kill only by an exact PID after inspecting `ps -eo pid,args`.
- Do not edit `sim/` (the config files for step 3 go under `experiments/configs/S01_*`), `tools/viewer`, the specs, or the state files.
- `runs/E02_*` is read-only. Python via uv. No git. No subagents.

## Report (≤ 15 lines)
- the null closure numbers
- the combined amplitude a ± σ (and per L)
- the speed
- the step-3 plan (N, hours, GB)
- issues

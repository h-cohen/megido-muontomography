# Review E02 before full runs (round 1 of max 2) — independent reviewer

Follow `WORKFLOWS/experiment-review.md`. Do not edit code, and do not run Geant4. Short Python checks on existing outputs are allowed.

## Inputs
- `experiments/specs/E02_void_resolution.md`, including Amendment A
- `experiments/reviews/E02_implementation_notes.md` (all sections, incl. A.1–A.10)
- `sim/src/{DetectorConstruction,PrimaryGeneratorAction,Actions}.cc` (outside-air vacuum, void, `gen_disk_center`)
- `tools/analysis/void_detection.py`
- `tests/test_void_detection.py`
- `scripts/run_e02.sh`
- outputs in `runs/E02_stage0*`, `runs/E02_pilot*`, `runs/E02_amendA/`

## Check
1. **Generator fix.**
   - Is vacuum outside the rock physically valid, given the sea-level flux model and that the tunnel and envelope stay air?
   - Is r = 2 m justified (Stage-0 scan + nested check: 0/229 tracks beyond 1.8 m)?
   - Is the exposure normalisation correct for a disk centred off-origin (`gen_disk_center`) and for `gen_radius` = 350 m?
   - Is any rate systematic missing?
2. **Void geometry.** Placement, material, overlap, the exact −L ray check, and the rotation.
3. **Pairing.** Is the paired-difference error estimate (`sqrt(N_flips)` over the window) correct? Is the window definition unbiased, given that the 3° grid has a bin corner at tan θ = 0 (open issue 3)?
4. **Statistics.**
   - Asimov Z_A with σ_sys nuisance and template MC error.
   - Blind scan and toy calibration: null p uniformity; the max-Z look-elsewhere; and the sparse null map at ~1.5 tracks per bin. Smoothing must not bias the result.
   - T_det definitions and the monotonicity guard.
   - Is the "expected crossing template" (A(L) × crossing-track histogram, CSDA amplitude) a valid stand-in, and what does it miss? Think of scattering halo and the energy dependence of the amplitude.
5. **Run plan.** Targeted generator (25 h) vs standard generator (~12 h, open issue 1) vs a per-L tightened θ_t (open issue 2): which gives the most reliable templates for all six L within budget? Is any choice biased?
6. **Showstoppers.** Anything else that would invalidate the full scan.

## Output
Write `experiments/reviews/E02_r1.md`.

Reply in ≤ 20 lines:
- `VERDICT: APPROVE` or `VERDICT: CHANGES_REQUIRED`
- numbered issues, each with severity, file:line, and one sentence
- your recommended generator, binning and window choices for the full run

# Task 22 — C01: fix review r1 and deliver the reframed calibration product (no full Geant4 run)

## Read first
- `CLAUDE.md`
- `experiments/reviews/C01_r1.md` (fix everything it requires)
- `experiments/specs/C01_flux_calibration.md`
- `experiments/specs/PROGRAM_void_capability.md` §1b and §2 (the reframed C01)
- `experiments/reviews/C01_notes.md`
- `docs/reference/cafeteria_two_view_METHOD.md` §2–4 (same detector; W, D, acceptance, hit selection, gain spread, sky dipole)

## PI decisions (adopt as given)
- **Reviewer recommendation (c), amended, is accepted.**
  - Underground predictions use: **calibrated expected rate** = measured sky rate per bin × simulated transmission T_sim(d) = r_sim,under(d) / r_sim,sky(d). Both simulated maps go through the identical digitiser, selection and binning.
  - k_sky (1–4 GeV) is reported but NOT applied underground.
  - The > 10 GeV flux normalisation is a ±10–15% nuisance prior. Cite the literature spread, or mark it `[NEEDS INPUT]`.
  - Δn is withheld until the edge issue is resolved.

## Do
1. **Detector geometry reconciliation.** The cafeteria analysis uses active width W = 35.375 cm, an outer-plane gap D = 38.9 cm, and an acceptance |tan| < W/D = 0.909 per axis. Our sim has layers z = 0/6.2/31.5/37.7 cm, 23 bars, pitch 1.6 cm.
   - Establish what each D means: bar centres, fibre planes, or the outer faces of the triangles.
   - Determine whether a real geometric difference exists, using the measured slope marginals from the SkyRoof file and the acceptance edge positions in tan.
   - Report the evidence. If the sim geometry is wrong, propose the corrected config values. Do NOT edit `sim/` or configs; the PI decides.
2. **Measured-only edge diagnostic** (r1 minimum step):
   - the XYTop/XYBot slope marginals;
   - the edge-bar (0/22) deletion share vs |tan|;
   - data/sim vs |tan|, in 1-D and 2-D.
3. **Re-digitise the existing C01 pilots:**
   - with the matched flag cut;
   - with edge-bar single-hit deletion as measured;
   - as a variant, with a per-channel gain spread of 6.8% and pedestal-based neighbour hit selection (cafeteria §3.3–3.4).
   
   Refit k and Δn in the clean region (|tan| ≤ 0.6–0.7, per r1). Report how much of the large-angle data/sim fall-off (1.75 → 0.14) is explained.
4. **Calibrated-rate product.**
   - Implement `tools/analysis/calibrated_rate.py`: measured sky map → calibrated expected rate map at any station, given a simulated station map plus the simulated sky map.
   - Use the same 3° tan binning as E02, with errors from the data, sim-under and sim-sky counts; replicas are fine.
   - Apply it to sw_stairs, using `runs/E02_full_ref` if finished, else the E02 pilot reference.
   - Report the calibrated vs raw-Guan total rate and the per-bin ratio map.
   - Make the transmission ratio's sensitivity to the edge mismatch explicit: the ratio should cancel most of the acceptance error. Show this by computing it with and without the r1 edge fixes.
5. **Spec amendment proposal** (write it in the notes; the PI edits specs):
   - replace the unaffordable "MC ≤ ½ data error" rule;
   - give the rebalanced full-run size for the sim sky map needed by item 4. Use the tight disk if justified (r1 says 2.4–4 M events suffice).
   
   Do NOT launch.
6. **Tests.** Cover `calibrated_rate.py` (identity cases, error propagation) and the edge-deletion digitiser option. All tests pass.
7. **Notes.** Append an "r1 fixes" section to `experiments/reviews/C01_notes.md`.

## Rules
- ≤ 8 threads; no Geant4 run over 20 min. Do not touch the E02 processes or `scripts/run_e02.sh`. `runs/E02_*` is read-only.
- Do not edit `sim/`, `configs/`, `tools/viewer`, the specs, or the state files.
- Outputs under `runs/C01_*`. Python via uv. No git. No subagents.

## Report (≤ 15 lines)
- the geometry verdict
- the edge diagnosis
- the clean-region k and Δn
- the sw_stairs calibrated vs raw rate
- the robustness of the transmission ratio to the edge mismatch
- the full-run proposal
- the tests

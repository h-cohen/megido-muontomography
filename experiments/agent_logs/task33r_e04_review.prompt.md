# Review E04 (round 1 of max 2) — independent reviewer

Follow `WORKFLOWS/experiment-review.md`. No code edits, no Geant4. Short Python checks are fine (≤ 8 threads; the Geant4 runs S01/E03 are active, do not touch them).

## Inputs
- `experiments/specs/E04_robust_detection.md`
- `experiments/reviews/E04_results.md`
- `tools/analysis/systematics_model.py`, `robust_detection.py`, `e04_*`, and their tests
- `runs/E04_*` (including `E04_registered.json`; check its timestamp against the signal-toy outputs)
- `experiments/reviews/E02_results.md`, `experiments/reviews/E06_notes.md`

## Results to scrutinise
- **Adopted method (b′),** the profile + GP inhomogeneity covariance: the blind L_min is ≈ 1.65–1.75 m at 30 d–1 yr for every (δ, ℓ). It is flat after ~30 d. Recovery vs σ = 0: 0.82 / 0.70 / 0.51 at 30 d / 90 d / 1 yr.
- **Method (c):** absorbs 45% / 32% / 20% at k = 6 / 4 / 2 and was rejected.
- **The agent's claims:**
  - the inhomogeneity is NOT limiting (≤ 0.11 m across the grid); the 26% normalisation/spectral/density block is;
  - the mesh vs ntuple opacity differs by 20% at tan θ > 0.7;
  - the covariances are truncated at 99%.

## Check
1. **Calibration validity.** Are the null toys generated with ALL nuisances, including inhomogeneity realisations drawn independently of the GP covariance used in the fit? Is the KS gating honest? Was the order/smoothing registration done before the signal toys?
2. **Is the "inhomogeneity not limiting" result physical?** Averaging a 1–10 m field along ~30 m paths and over 3° bins is plausible. Verify the GRF amplitude after projection: the per-bin opacity perturbation rms vs δ, ℓ. Check the units, and whether δ is applied to density, or wrongly to the opacity of the whole path.
3. **Why does the smooth-nuisance block limit a local void?**
   - PI hypothesis: the E02 data window is only θ ≤ 17°, so the void signal (cone up to ~11°) fills much of the window and is degenerate with radial-gradient nuisances (spectral index, density).
   - A wider field of view (the E03 θ ≤ 60° null, due ~Dec 7 02:40 UTC in `runs/E03_null60`) should constrain the smooth nuisances from the surroundings.
   - Test this quickly if possible, e.g. by restricting or enlarging the analysed window in the existing E02 full-acceptance null (θ ≤ 40°) maps.
4. **The 20% opacity discrepancy** at tan θ > 0.7. E06 found ray-trace vs Geant4 opacity within 1% out to θ ≤ 40°. Which is right? Is this an E04 implementation bug?
5. **The covariance truncation at 99%,** and the "threshold rises after ~1 yr" artefact: is it acceptable, or must it be fixed?
6. Is (b′) the right default for the atlas? What must change before E04 numbers go into the viewer and atlas?

## Output
Write `experiments/reviews/E04_r1.md`.

Reply in ≤ 15 lines:
- `VERDICT: APPROVE` or `VERDICT: CHANGES_REQUIRED`
- the answers to 2–4
- the required fixes

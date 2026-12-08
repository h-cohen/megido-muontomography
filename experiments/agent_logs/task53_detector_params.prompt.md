# Task 53 — Compare the user-supplied detector parameters with the simulation; test the slope-scale (s = 0.86) hypotheses

New user input (2026-12-08):
- `docs/reference/detector/parameters.data`: the DAQ/reconstruction parameter file. "Detector 3": zlayer0..3 = 0, 6.2, 31.5, 37.7 cm (bottom-up X_bot, Y_bot, X_up, Y_up); 23 bars/layer; triangular bars width 3.2, side 2.3345, height 1.7, length 40 cm; alpha = 43.08°; offsets 0; ASIC→bar lookup tables; asic_to_layer = [1,3,2,0]; "Y axis is pointed 281 degrees WRT true north"; origin bottom-left.
- `docs/reference/detector/benhammou2022_arXiv2205.03722.txt` (text of the detector paper; PDF at `data/13bb2a10-2205.03722v1.pdf`): bars 3.3 × 1.7 × 40 cm, hit resolution 3.5–4.5 mm by charge sharing x/(a−x) = n/N, adjustable layer separation (angular resolution 15–40 mrad), 65 × 65 × 80 cm box.

## Read
- `CLAUDE.md`
- `experiments/reviews/C01_notes.md` §6–7 (s = 0.864 ± 0.014; s_x 0.853, s_y 0.883; measured edge 0.958/0.953 vs sim populated 1.037/1.042, geometric 1.14; effective lever arm 36.6 ± 0.9 cm), `experiments/reviews/C01_r1.md`
- `docs/sim_chain_evidence.md`, `docs/SIMULATION_METHOD.md`
- the sim geometry (`sim/src/DetectorConstruction*`, `build_geometry` CSV), the digitisation/reconstruction code, and `configs/positions/*.json` (azimuth convention: sim uses "detector +Y at azimuth 61°" for sw_stairs)

## Do
1. **Geometry diff table**: sim vs parameters.data vs paper, for every quantity (z of each layer, X/Y order, bar width/pitch/height/side, bars per layer, length, offsets, origin, orientation). Flag every mismatch with its size.
2. **Reconstruction convention**: what lever arm and hit-position formula does our digitisation use? Does it match the file (incl. alpha, charge-sharing formula, pitch)? Hit resolution vs the paper's 3.5–4.5 mm.
3. **Slope-scale hypotheses, quantitatively** against s_x = 0.853, s_y = 0.883 (and the bulk dilation 0.864 ± 0.014, and the edge ratios 0.92 / 0.84):
   - (A) the reconstruction that produced the measured tangents divides Δx by a lever arm L_reco larger than the physical one (e.g. outer-layer 37.7, pair centres, other combinations from the file) — predict s_x, s_y for each combination;
   - (B) the physical separation differs from the file (adjustable stand) while the reco uses the file — predict s and the measured support edge; is (B) compatible with the measured edge 0.958?
   - (C) pitch/bar-width mismatch (3.2 vs 3.3 cm) or the charge-sharing position scale — size of the effect;
   - (D) layer-mapping mix-up via asic_to_layer.
   Use simple toy re-binning of the existing sim tracks where useful (≤ 8 threads, nice 10). State which hypotheses survive and what single measurement or file would decide between them.
4. **Orientation**: 281° (file) vs 61° (sim sw_stairs). Determine both conventions (bearing of +Y? clockwise from N?). Is it the same orientation, 180°/220° apart, or a different deployment? What would change in E02–E07 if 281° applied to sw_stairs (e.g. the atlas is azimuth-dependent)?
5. Write `experiments/reviews/C01_detector_params.md` (≤ 80 lines). Do NOT change sim/configs.

## Rules
Every command < 90 s or nohup + polling. Never use `pkill -f`/`pgrep -f`. E07 Geant4 runs are active. No edits outside the review file and scratch under `runs/C01_detector_params/`. No git. No subagents.

## Report (≤ 12 lines)
mismatches; our reco convention; hypotheses surviving with predicted s; orientation verdict; the decisive question to ask the user.

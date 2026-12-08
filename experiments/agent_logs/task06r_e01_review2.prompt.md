# Review E01 digitiser + maps (round 2 of max 2) — independent reviewer

Follow `WORKFLOWS/experiment-review.md`. Inputs: `experiments/reviews/E01_r1.md` (your round-1 issues), `experiments/reviews/E01_digitiser_fix_notes.md`, `tools/analysis/{digitisation,digitise_reco,e01_maps}.py`, `configs/digitisation/position3_v1.yaml`, `tests/`, pilot outputs `runs/E01_pilot_*`, `runs/E01_pilot_maps_*`. Do NOT touch `runs/E01_R*` (live runs), `sim/`, `build/`. Do not edit code.

Check:
1. Each r1 issue 1–6 resolved (evidence file:line).
2. Noise model: measured "spurious" ~1.2 hits/layer/event ≫ Gaussian 3σ expectation (~0.03/layer). Is the implementation conditional on a real event, and how are noise-only/grazing-plus-noise 4-fold "tracks" produced (68 % of 4-of-4)? Is the `signal` sample definition (truth-matched) unbiased for rate/transmission/acceptance (i.e. no dependence on truth beyond what a real tracker quality cut could achieve)? Recommend the cleanest defensible baseline definition.
3. `as_fitted` (measured formula, 3.08° 68 %) vs `continuous` (0.77°): verify the ±0.9 cm branch step is a property of the measured formula itself and not an implementation artefact; state which is the right "what real data analysis would give" estimate.
4. `e01_maps.py` correctness: acceptance normalisation (flux × disk area, sr, cm²), transmission errors, tunnel straight-line expectation (how is 1.04 computed — opacity ratio or predicted rate ratio via the flux/E_threshold model? it must be a rate prediction to compare with the measured 1.17), legacy/full ratio definition (0.757 — which over which, same selection?), resolution containment computation, per-run exposure.
5. Anything that would make the full-run analysis invalid.

Write `experiments/reviews/E01_r2.md`. Reply (<=20 lines): `VERDICT: APPROVE` or `VERDICT: CHANGES_REQUIRED` + numbered issues (severity, file:line, one sentence) + recommended baseline sample definition.

# Task 60 — Status report v3b: like-for-like Figure 1, tidy Definitions, honest E07 key

Builder: `tools/report/build_status_report.py`, `tools/report/report_config.yaml`, `tests/test_status_report.py`, outputs `docs/status/`. Keep regenerable, keep the filter and the GENERATION_LOG.

1. **Figure 1 compares unlike things.** The blue curve is the E03 fast-model L_min with realistic rock errors (b′, δ = 1 %, ℓ = 3 m), but the orange Geant4 markers are E02 at σ_sys = 0, so they sit off the curve (1 yr: 0.7 vs 1.0 m). Fix: keep the blue realistic curve + band; add a thin grey dashed curve "fast model, no systematics" (E03 `flat_0` variant at α = 0, D/D_rock matching the E02 void) and plot the Geant4 markers against THAT curve, legend "full Geant4 simulation, no systematics". Caption (2 sentences): blue = expected with realistic rock-model errors; grey + dots = same analysis without systematics, fast model vs full Geant4 (they should agree). If the E02 void depth fraction differs from 0.5, use the matching D/D_rock for the grey curve and say so. Check the dots lie on the grey curve within the size grid; if not, report it rather than hiding it.
2. **Definitions box:** remove the "Figure 4 —" and "Station check" lines from the box (move them into the figure captions); keep only term definitions (L_min, D/D_rock, α, exposure, 3σ, fast model, rock density).
3. **E07 key number** (shown only when the gate opens): read from `runs/E07_closure/closure.json`: "shape χ²/dof 1.03–1.19 at 7/8 stations; small residuals significant at N/8 (p < 0.05)". The figure annotates p-values. If the p-value fields are absent, show "PENDING". Gate stays: `experiments/reviews/E07_closure_r*.md` (latest round) containing `VERDICT: APPROVE`.
4. Regenerate, render PNG, look, fix clutter; tests pass (add one for the like-for-like curve presence).

Rules: ≤ 4 threads, nice 10, commands < 90 s, never `pkill -f`/`pgrep -f`. Write only `tools/report/**`, `docs/status/**`, `tests/test_status_report.py`. No git. No subagents.
Report ≤ 6 lines: do the Geant4 dots sit on the grey curve (numbers); pages; tests.

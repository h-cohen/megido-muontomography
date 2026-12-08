# Task 26 — Viewer V5: "Capability Explorer" UX shell + E02 final results

## Read first
- `experiments/specs/PROGRAM_void_capability.md` §5 (the UX goals; implement milestone V5)
- `tools/viewer/README.md` and the code (v4: `LAYERS`, studies manifest `tools/viewer/studies/E02.json`, toggles, presets)
- `experiments/reviews/E02_results.md`
- `runs/E02_analysis_final/` (`bin3p0_known` is primary; `bin1p5_known` is secondary)
- `runs/E06_survey/` (candidate stations)

## Goal
A first-time user can answer "can we see a 1 m void above the detector, and how long would it take?" within 1 minute, without reading docs. Everything from v4 is kept: the X-ray, point cloud, telemetry, toggles, presets and the studies manifest.

## Build
1. **E02 refresh** via the manifest:
   - final templates for all 6 sizes;
   - Z_A(T) curves computed from the **expected (validated-model) templates** and the measured Geant4 templates, drawn distinctly (measured with its MC-error band, badged "MC-limited");
   - the T_det table (targeted 3σ/5σ, blind 50/90%, σ_sys 0/1/2/5%/floor; nominal + optimistic bracket);
   - minimum-L vs exposure;
   - the toy pseudo-experiment from the final template;
   - Δr/Z maps on the dome.
   
   Remove the pilot curves. Every number gets a VALID / PROVISIONAL / MC-LIMITED / PENDING badge, plus its provenance: run id, file, N, exposure.
2. **Start screen / mode bar** with three modes:
   - **"Is a void detectable here?"** (active now). Click or drag a void box in the hill and set its size with a slider (0.3–2 m). The verdict card shows:
     - targeted and blind detectability at the chosen exposure (slider 1 d – 10 yr), as green/amber/red;
     - T_det;
     - the σ_sys scenario selector;
     - the expected deficit map;
     - a "pseudo-experiment" button.
     
     Only the E02 location (directly above sw_stairs) has results now. Elsewhere the card says plainly "not yet simulated — coming with E03 (off-zenith scan)" and offers to snap to the computed location. Do not extrapolate.
   - **"Where can we see?"** and **"Plan a deployment"**: present but disabled, with a one-line explanation and the expected milestone.
     - Plan a deployment may already show the E06 candidate stations and coverage as a preview, labelled "geometry only".
3. **Guided tour** (3–5 steps per active mode). Skippable, re-openable via "?", remembered in localStorage.
4. **Glossary tooltips** on every technical term: Z, σ, T_det, targeted vs blind, σ_sys, opacity, transmission, MC-limited, exposure.
5. **"Explain this number" popover** on each result: the formula in words, the inputs, and the run ids/files.
6. **Spec sheet panel:**
   - detector specs: 4 × 23 bars, resolution 3.05°, acceptance;
   - calibration status: C01, the s = 0.86 open question, the nominal vs optimistic rate;
   - the systematics scenarios;
   - the exposure assumptions;
   - export to PNG/print.
7. **Layout:** a clean visual hierarchy. Mode bar on top; verdict card on the right; 3D centre; advanced toggles collapsed under "Layers & visuals". Must be usable on a phone (stacked).

## Verify (headless, offline, ≤ 4 threads)
- 0 console errors; all prior checks pass; every new control exercised (pixel diff); HTML ≤ 25 MB.
- **Task-based usability script** (automated Playwright, recorded in `tools/viewer/verify_viewer.py`). It must complete, with the shown answers matching `E02_results.md`:
  - (1) find T_det for a 1.0 m void at 3σ targeted;
  - (2) find the smallest void detectable in 30 days;
  - (3) run a pseudo-experiment at T = 90 d for L = 1.5 m;
  - (4) open "explain" on a T_det number and see its run id;
  - (5) click an off-zenith location and get the "not yet simulated" message.
- Screenshots replace the old ones (≤ 10): start screen, verdict card, tour step, spec sheet, phone. Look at them and fix what looks cluttered.

## Rules
- Write only `tools/viewer/**`, `reports/scene_viewer.html` and `reports/figures/viewer_*.png`. Read-only everywhere else.
- Every command < 90 s, or nohup + polling. Never use `pkill -f`. No git. No subagents.

## Report (≤ 12 lines)
- the size
- what is in each mode
- the verification results (checks + 5 tasks)
- the screenshots
- known gaps

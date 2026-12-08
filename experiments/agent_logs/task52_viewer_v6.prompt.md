# Task 52 — Viewer V6: "Where can we see?" mode (E03 single-station atlas) + experiments-panel update

## Read
- `tools/viewer/README.md` and the code (V5.1: modes, verdict card, Simulation Experiments panel, manifests, tour, glossary, explain popovers)
- `experiments/specs/PROGRAM_void_capability.md` §5 (UX goals; mode "Where can we see?")
- `experiments/reviews/E03_results.md` (incl. r1 fixes), `experiments/reviews/E03_atlas_r1.md`, `runs/E03_atlas/` (`e03_atlas.csv`, `schema.json`, the `viewer_safe` column, `value_lo/hi`)
- `experiments/reviews/S01_anchors.md` (surrogate ACCEPTED, joint a = 1.107 ± 0.062)

## Do
1. **Mode "Where can we see?"** (enable the existing mode slot):
   - A 3D detectability field above sw_stairs: one glyph (sphere/cone sample) per atlas cell (α, φ, D), coloured by Q1 L_min at the selected exposure; plus a draggable vertical slice plane (choose φ) showing L_min(α, D) as a coloured fan. Colour scale with a legend in metres; cells where nothing ≤ 3 m is detected shown grey; α = 50/60° shown as a hatched cone "needs a tilted station (Part 2)".
   - Controls: exposure (30 d / 90 d / 1 yr), significance (3σ / 5σ), void depth fraction, flux scenario (nominal / optimistic).
   - Q2 (blind) toggle: present but shows the blind values ONLY as "provisional" with their intervals, clearly styled differently (dashed/striped), with a one-line reason (from E03_atlas_r1). Rows with `viewer_safe = false` must never be shown as validated numbers; α ≥ 40° cells are badged "lower limit / provisional".
   - Hover/click a cell: a card with L_min, T_det curve, localisation σ_α, rock path X, the S(X) badge, and "explain" (source csv row, run record).
   - One sentence at the top answering the mode's question in plain words, generated from the data (e.g. "At 90 days this detector finds a 1.2 m void straight above, 1.7 m at 30°.").
2. **Simulation Experiments panel:** update E03 (badge VALID for Q1 ≤ 30° / PROVISIONAL for Q2) with its headline table and figures; update S01 (badge ACCEPTED, joint a and the per-anchor table, replacing the old a = 1.67 ± 0.53); E07 stays PLANNED/RUNNING (runs in progress, ETA Dec 9).
3. Tour: add one step for the new mode. Glossary: add "line-of-sight ambiguity", "lower limit", "viewer-safe/provisional".
4. Keep all V5/V5.1 behaviour unchanged.

## Verify (headless, offline, ≤ 4 threads, nice 10; E07 Geant4 active)
- 0 console errors; the prior checks and usability tasks 1–8 still pass.
- New scripted tasks: (9) in "Where can we see?" read Q1 L_min at α = 30°, 90 d, D = 0.5 for some azimuth and match it to the csv; (10) toggle Q2 and confirm the values are styled provisional with intervals; (11) a 50° cell shows "needs a tilted station".
- HTML ≤ 25 MB. Screenshots: the new mode (desktop) and a phone view, plus the updated experiments panel; replace old ones so ≤ 10 remain. Look at them and fix clutter.

## Rules
Write only `tools/viewer/**`, `reports/scene_viewer.html`, `reports/figures/viewer_*.png`. Read-only elsewhere. Every command < 90 s or nohup + polling. Never use `pkill -f`/`pgrep -f`. No git. No subagents.

## Report (≤ 10 lines)
size; what the mode shows; how provisional values are styled; verification; screenshots; anything left out and why.

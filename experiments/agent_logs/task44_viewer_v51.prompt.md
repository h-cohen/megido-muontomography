# Task 44 — Viewer V5.1: a "Simulation Experiments" section showing each finished experiment with its results

User request: an updated viewer with the existing results, **only if solid and easily integrated**. It goes in a separate part called "Simulation Experiments". Each experiment can be selected; when selected, its visuals display in the scene and its results appear right next to it.

## Read first
- `tools/viewer/README.md` and the code (V5: modes, verdict card, studies manifests, `LAYERS`, tour, glossary, explain popovers, spec sheet)
- the results docs listed below; use only their numbers

## Experiments to include
Status badge per experiment; numbers only from these files.

| ID | Title | Badge | Source | Scene visuals | Results panel |
|---|---|---|---|---|---|
| E02 | Zenith void scan | VALID (model template) | `experiments/reviews/E02_results.md`, `runs/E02_analysis_final/bin3p0_known` | the 6 void boxes; deficit map on the dome | T_det table; min-L vs exposure; the "measured templates MC-limited" caveat |
| E04 | Realistic rock-model errors | PROVISIONAL (systematics model, approved r2) | `experiments/reviews/E04_results.md`, `runs/E04_*_r1` | optional: one GRF inhomogeneity realisation as a translucent density field / projected map on the dome, if easy; otherwise none | the blind L_min table per (δ, ℓ) at 30 d / 90 d / 1 yr; the method note |
| E06 | Tunnel station survey | VALID (geometry only) | `experiments/reviews/E06_notes.md`, `runs/E06_survey` | 142 candidate stations; coverage slice | coverage numbers |
| E07 | Multi-station layouts | PLANNED (geometry only; runs pending) | `experiments/reviews/E07_plan.md` (incl. task42 re-sited positions), `runs/E07_layouts` | the 3 layouts (i)/(ii)/(iii) with tilted detector boxes at their re-sited positions; the E08 anchor void (3 m) | coverage / stereo / δz table; the run plan |
| S01 | Fast model validation | PARTIAL / IN PROGRESS | `experiments/reviews/S01_notes.md` §10 | none required | null closure; joint amplitude a = 1.67 ± 0.53; S(X) range v2; "large-void anchors running" |
| E03 | Off-zenith scan | IN PROGRESS | `experiments/reviews/E03_null60.md` | the a30cross anchor void (3 m at α = 30°, cross-slope) and its generator window cone | null60 closure numbers; atlas scope (α ≲ 45° for a horizontal station); "anchor runs pending" |
| C01 | Flux calibration | OPEN QUESTION | `experiments/reviews/C01_notes.md` §6–7 | none | s = 0.86 slope-scale finding; nominal vs optimistic rate; "awaiting plane-spacing info" |

## UX
- A new collapsible panel section "Simulation Experiments", separate from the mode bar and the layers drawer: a list of experiment cards, each with the ID, title, badge and a one-line purpose.
- **Selecting a card:**
  - shows that experiment's scene visuals (hides the other experiments' visuals by default; a "keep others" toggle allows overlay);
  - opens its results panel **adjacent to the card**: tables and small inline charts, each number with "explain" (source file, run id).
- Multiple selection with "keep others" on. The selection persists in localStorage.
- **Existing V5 behaviour unchanged:** modes, the verdict card, the tour (add one tour step for the new section), the glossary (add terms: GRF / inhomogeneity, stereo angle, δz, closure).
- Things that are not solid are shown only as status/plan, never as numbers implying validation. Where in doubt, leave it out and list it in the report.

## Integration
- Data-driven via manifests (`tools/viewer/studies/*.json`); add one per experiment. A missing source shows as PENDING. Document this in the README.

## Verify (headless, offline, ≤ 4 threads, nice 10: the machine is heavily loaded and Geant4 runs are active)
- 0 console errors; the prior checks and the 5 V5 usability tasks still pass.
- New scripted tasks:
  - (6) select E04 and read the blind L_min for δ = 1%, ℓ = 3 m at 90 d;
  - (7) select E07 and see layout (iii) with 5 stations and its coverage number;
  - (8) select C01 and see "open question".
- HTML ≤ 25 MB.
- Screenshots: the experiments panel with E02 selected, E07 selected, and phone. Replace old ones so ≤ 10 remain. Look at them and fix clutter.

## Rules
- Write only `tools/viewer/**`, `reports/scene_viewer.html` and `reports/figures/viewer_*.png`. Read-only elsewhere.
- Every command < 90 s, or nohup + polling. Never use `pkill -f`/`pgrep -f`. No git. No subagents.

## Report (≤ 10 lines)
- the size
- the experiments included and their badges
- anything left out and why
- verification
- screenshots

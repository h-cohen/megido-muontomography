# Task 15 — Viewer v4: "Studies" section with the E02 void study fully toggleable (data-driven, refreshable)

User request: every element of the void study should be toggleable as a study in the viewer.

## Read first
- `tools/viewer/README.md`, `tools/viewer/{build_viewer.py, viewer.js, template.html, verify_viewer.py}` (v3.2, with the `LAYERS` dict and the Visual section)
- `experiments/specs/E02_void_resolution.md` (incl. Amendment A)
- `experiments/reviews/E02_implementation_notes.md` (all sections; it names every output path)

The data lives in:
- `runs/E02_stage0/`
- `runs/E02_stage0_sky/`
- `runs/E02_pilot/`
- `runs/E02_amendA/` (`targeted_geometry.json`, `checks.json`, `expected_tdet*.json`, pairing json, `nested_r3`, `tgt*_L*_m*`, `fullacc_ref`)
- `runs/E02_analysis/`
- `runs/E02_void_centre.json`

Read only. Some runs, such as `fullacc_ref`, may still be in progress. Include whatever has finished and mark the rest "pending".

## Design
1. **Study manifest.** Add `tools/viewer/studies/E02.yaml` (or json). It declares the study's layers and their source files. `build_viewer.py` reads every manifest in `tools/viewer/studies/` and, for each source file, embeds the data if the file exists or marks the layer "pending" if it does not. When the full E02 runs land (new run dirs such as `runs/E02_full/...`), refreshing the viewer is just editing the manifest paths and rebuilding. Document this in the README.
2. **Panel.** New collapsible "Studies" section:
   - A study selector: Baseline (E01) / E02 void scan.
   - Selecting a study shows its layer toggles. Every toggle is independent and persisted.
   - Each layer has a provenance tooltip: source file, run id, N events and exposure.
   - Every derived number is labelled with a status badge: VALID / PROVISIONAL (MC-limited) / PENDING.

## E02 layers (each toggleable)
- **Voids:** one box per size L ∈ {2.0, 1.5, 1.0, 0.7, 0.5, 0.3}, at the exact sim placement (centre z 14.6009 m, rot 61°), in a "show sizes" multi-select. Sizes without runs are drawn dashed and labelled pending.
- **Generator geometry:**
  - old disk r 0.479 m and the chosen disk r 2 m at the detector
  - stage-0 scan disks r 0.5/1/2/3, each labelled with its measured rate ± stat
  - targeted disks at the void, R_t per L and margin
  - θ_t cone
- **Nested check:** generation points of detected tracks on the disk (all ≤ 1.8 m) and the 2 m circle.
- **Paired muons per L (pilot runs):**
  - reference tracks
  - void-run tracks
  - "flip" tracks (detected only with the void or only without), highlighted
  - void-crossing tracks

  Use true directions and reco directions.
- **Excess map per L:** Δr and Z per (tx, ty) bin, on a dome or skymap centred on the detector, or on a horizontal plane at the void depth via back-projection; let the user choose. Plus the full-acceptance null map (r_i^0) and its occupancy. Colour legend with units.
- **Detection panel (2D overlay, collapsible):**
  - Z_A(T) curves per L for σ_sys ∈ {0, 1, 2, 5}%, with the 3σ/5σ lines
  - the T_det table
  - all from the analysis JSON, with badges
- **Exposure slider (T, 1 h → 10 yr, log).**
  - Shows expected Z per L at that T.
  - A "pseudo-experiment" button draws one Poisson toy map at T, from r^0 + Δr^L for the selected L. It shows the toy deficit/excess significance map in the dome/plane, so the user sees what the detector would actually see. Seeded and reproducible; label it "toy from simulated template".
- **Telemetry hook:** void count/size and the selected L.

The E01 baseline layers already in the viewer move under "Baseline (E01)". The default view and existing toggles are unchanged.

## Verify (headless; offline; ≤ 4 CPU threads — a Geant4 run is active)
- 0 console errors; checks 14/14; every new toggle exercised (pixel diff).
- The manifest rebuild works with a missing source, which shows as pending.
- Screenshots (replace old ones so ≤ 10 remain):
  - void boxes + targeted disks
  - excess map on the dome
  - detection panel
  - a pseudo-experiment at T = 7 d
  - phone
- Look at them. HTML ≤ 15 MB.

## Rules
- Write only `tools/viewer/**`, `reports/scene_viewer.html` and `reports/figures/viewer_*.png`.
- Read-only everywhere else. No git. No subagents.

## Report back (≤ 12 lines)
- size
- layers added (pending vs embedded)
- the refresh procedure
- verification
- screenshots
- issues

# Task 01 — Legacy code review (read-only)

## Objective
Read EVERY source/config/macro/text file in the legacy folder `../megido-yan` (Python, C++, CMake, .mac, .json, .cfg, README, report.txt, summary.txt, sim.log heads) and produce a complete technical map so we can migrate it into this clean repo.

## Scope / rules
- READ-ONLY on `../megido-yan`. Do not modify, build, or run anything there.
- Do not read binary/large data (ROOT, png, jpg, pdf, pptx, xlsx, ply/tmesh contents beyond first ~20 lines of header, csv beyond first 5 lines).
- Only file you may write: `docs/legacy_code_review.md` in the current repo (create `docs/`).
- In that document refer to the legacy folder only as "legacy source" with paths RELATIVE to its root (e.g. `fullchain/src/Actions.cc`). Never write `../megido-yan` or absolute paths.

## Document contents (`docs/legacy_code_review.md`)
1. Inventory table: file | purpose | inputs | outputs | external deps | needed for migration? (yes/no/maybe + why).
2. Pipelines: how the parts connect end-to-end. Distinguish the `fullchain/` pipeline, the `mapping/g4geom/` LiDAR->Geant4 pipeline, `mapping/0626/mapping.py`, `claude_megido.py`, and the `position3/` data products. Which is newest/most complete? Are they duplicates of each other?
3. Physics & simulation details (with file:line): world/geometry construction (how terrain & tunnel meshes become G4 solids, tessellated?), materials & densities, muon generator (flux model, energy range, angular distribution, generation surface), physics list, detector model (bars/planes, dimensions, positions, orientation az/el), what is scored/written (ntuple columns), event counts, seeds, run macros.
4. Analysis: what `analyse_hits.py`, `make_report.py`, `run_position.py` compute (path length/opacity maps, transmission, acceptance, etc.).
5. Data requirements: which raw inputs are referenced but MISSING from the legacy source (e.g. raw LiDAR OBJ/LAS, Model Export, DET*_filter.csv). List exact expected filenames/paths and which script needs them. Also: coordinate systems (ITM/EPSG?), georeferencing, RTK points usage.
6. Hard-coded paths, absolute paths, platform assumptions, bugs or physics questionable choices you notice (be concrete, file:line).
7. Python dependencies actually imported (package list) and Geant4 features/modules required (e.g. GDML, analysis/ROOT output, vis drivers, multithreading).
8. Recommended clean layout for the new repo (which files go where) and exact build/run commands to reproduce the baseline simulation for the newest position config.

## Acceptance
- Every non-binary file in legacy source appears in the inventory.
- Claims cite file:line.

## Report back (<=20 lines, stdout)
Path of document; newest/most complete pipeline; missing raw inputs; top 5 issues; recommended baseline command sequence.

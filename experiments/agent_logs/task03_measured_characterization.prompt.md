# Task 03 — Characterize measured detector data for digitisation calibration (read-only analysis)

Context: muon tracker = 4 layers × 23 triangular scintillator bars (3.2 × 1.7 × 40 cm, pitch 1.6 cm, alternating apex up/down; layers X,Y,X,Y; 4 ASICs, `asic_to_layer = 1 3 2 0`). Geometry: `data/geometry/sw_stairs_15m_az61/detector_bars.csv`, `terrain.cfg` (det_* keys). We will add a realistic detector response (digitisation) to the Geant4 sim and need calibration parameters from MEASURED data. See `docs/legacy_code_review.md` §1.6, §2.D, §5 for what is known.

Inputs (read-only): `data/measured/position3/*` (real_pairs.csv, output.root, fit_summary_3.0sigma.xlsx, tracks.xlsx, rejected_edge_single_hits.xlsx, PNGs — look at PNGs only if needed), `data/measured/HistsOut*.root` (list objects only).

## Objective
Determine what each file contains (columns, units, row counts, ROOT object names/types) and extract, where possible, the calibration quantities needed for a digitisation model:
1. Per-bar (per ASIC/channel) MIP response: charge MPV/mean, width, pedestal and noise sigma; the 3σ threshold in charge units; channels dead/noisy.
2. Charge sharing between neighbouring triangular bars and the position reconstruction formula used (`position_cm`); intrinsic position resolution per layer if derivable (e.g. residuals of tracks).
3. Hit multiplicity per layer per event; cluster size distribution.
4. Per-layer detection efficiency (e.g. from tracks with hits in the other 3 layers), if derivable.
5. Track definition and reconstructed angle distributions in tracks.xlsx; angular residuals if any.
6. HistsOut*.root: object names, binning, axes meanings (tx, ty?), live time; which position/run they belong to (filenames suggest Pos0 sky roof, Pos1 Megiddo, cafe). Is any of it sw_stairs? Report evidence only.
State clearly what is NOT derivable and what assumptions would be required.

## Rules
- Write only: `tools/analysis/characterize_measured.py` (uv run), outputs to `runs/T03_measured/` (figures, json), and the report `docs/measured_data_characterization.md` (numbers with units, tables, file/column citations, figures referenced by relative path). You may `uv add pandas openpyxl` if needed.
- Do not modify data, sim code, or state files (CLAUDE.md, DECISIONS.md, RESEARCH_STATE.md, HANDOFF.md, EXPERIMENT_MAP.md). No git commits. No subagents. Never invent numbers; every number must come from the data.

## Report back (<=20 lines)
File contents summary; extracted calibration numbers (threshold, MIP, noise, sharing/position resolution, efficiency, multiplicity) with units; what is missing; recommended digitisation model parameters + confidence.

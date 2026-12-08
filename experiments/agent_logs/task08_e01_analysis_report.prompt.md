# Task 08 — Analyse E01 full runs + build the setup verification report

Read: `CLAUDE.md`, `experiments/specs/E01_ready_baseline.md` (§Deliverables 4 = report contents), `experiments/reviews/E01_r1.md`, `experiments/reviews/E01_r2.md`, `experiments/reviews/E01_digitiser_fix_notes.md`, `experiments/reviews/E00_baseline_comparison.md`, `docs/legacy_code_review.md`, `docs/measured_data_characterization.md`, `DATA.md`, `README.md`.
Runs: `runs/E01_R2` (full, tunnel off, 2M), `R3` (full, tunnel on, 2M), `R4` (sky, 2M), `R5` (tunnel on, emin 1 GeV, 300k), `runs/E00_sw_stairs_15m_az61` (legacy). Do not modify or rerun G4 (`sim/`, `build/`).

## Part A — analysis-side fixes from review r2 (no G4 changes)
- r2 #2: tunnel headline = ratio of total (or exposure-weighted) rates over common bins vs the same-weighted analytic prediction; keep per-bin maps.
- r2 #3: `signal` = 4-of-4 with all four winning clusters from primary-muon-crossed bars (close delta-ray loophole); add reco-implementable cut (cluster Q_tot in MIP band, r ≤ 0.5) and report its efficiency/purity vs `signal`.
- r2 #4/#5/#6: document definitions in output meta (legacy/full ratio selection; drop or relabel the non-independent cross-check; truth-position definition).
- Update tests; all pass.

## Part B — digitise + analyse R2–R5 (signal = baseline, `all` = background-inclusive bound, `clean` = resolution); both `as_fitted` (measured formula) and `continuous` reco.
Outputs to `runs/E01_analysis/`: JSON + figures. Metrics per spec §Metrics.
**Generator-defocusing quantification (review r2 #1, blocker):** WITHOUT new runs, quantify the loss: (i) sky R4: fraction of generated muons crossing all 4 layers vs pure geometric expectation (straight lines, same generator disk) ; (ii) rock R3: absolute simulated 4-of-4 truth rate per (θ,φ) bin vs the analytic prediction (flux × ∫_{E>E_cut(opacity)} × geometric acceptance from straight lines) → loss factor map and its dependence on opacity/E; (iii) the deflection/lateral-displacement evidence. Clearly label every absolute quantity (rate, acceptance, transmission) as "BIASED — pending generator fix" and every unaffected one (resolution, tunnel ratio R3/R2, detector model, sim-vs-measured shapes, geometry) as valid.

## Part C — setup verification report
`reports/setup_report.html` (single self-contained file, figures embedded base64, readable on a phone and desktop, clean typography, table of contents) + `reports/setup_report.md` (same text, figures by relative path in `reports/figures/`). Sections:
1. Summary: what is set up, what is validated, what is pending (generator fix), open questions for the user.
2. Environment & provenance: Geant4 11.4.3, physics list, Python/uv, data provenance (DATA.md hashes), repo layout, how to reproduce (commands).
3. Geometry: terrain map with tunnel & detector position/azimuth (from existing pathlength/georef figures and data; regenerate figures from data where possible, e.g. top view of terrain mesh with tunnel outline and detector marker + az 61° arrow; vertical sections through the detector along and across az 61°), tunnel model, 92-bar detector layout (end view, layer z, X/Y orientation), G4 validation (overlaps, ray trace vs pathlength with tunnel, E00 reproduction). Overburden: rock length and opacity maps (θ,φ) with/without tunnel.
4. Muon source: flux model (Guan/Gaisser formula, spectrum & zenith plots), generator (sphere+disk, E_min rule, normalisation) + the defocusing issue with quantified evidence.
5. Detector model & calibration: digitisation chain, parameters table (from YAML, with citations), sim-vs-measured overlays (Q_tot, r, multiplicity, reco θ) with KS stats; the −0.81 cm phase; noise-hit/fake-track finding and the trigger question.
6. Results (E01): rate & transmission maps (θ–φ, tx–ty), acceptance, efficiency vs θ, angular resolution vs θ (as_fitted vs continuous; 68/95 %), tunnel effect (sim vs prediction), legacy vs full comparison, E_min truncation (R5). Every number with its run id; validity label on each.
7. Limitations & open questions (list), next steps (generator fix options; void phase deferred to discussion with user).
Every number must trace to `runs/` outputs / `experiments/results.jsonl`. No invented numbers. Append analysis records to results.jsonl. Write `experiments/reviews/E01_results.md` (compact results table).

Rules: no edits to state files/specs/reviews by others, `sim/`, `build/`; no git; no subagents.
Report back (<=20 lines): headline numbers with validity labels, defocusing loss numbers, report paths, size of HTML.

## Also
- `experiments/results.jsonl` contains pretty-printed multi-line records (invalid JSONL). Rewrite it so every record is exactly one line (preserve all content and order; validate every line parses), and make the driver `scripts/run_e01.sh` emit single-line records (`jq -c` or python json.dumps without indent).

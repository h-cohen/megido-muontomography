# Task 49 — E03 dense single-station atlas (surrogate only, no Geant4)

## Read
- `CLAUDE.md`
- `experiments/specs/E03_location_scan.md` (Design + Amendment A: atlas scope α ≲ 45° for a horizontal station; S(X) badges)
- `experiments/specs/PROGRAM_void_capability.md` §0 (Q1/Q2/Q3 definitions)
- `experiments/reviews/S01_anchors.md` (surrogate ACCEPTED; joint a = 1.107 ± 0.062)
- `experiments/reviews/E03_null60.md` (S_fit_v2, valid range), `experiments/reviews/E03_anchor.md`
- `experiments/reviews/E04_results.md` (method (b′): profile + GP covariance; the (δ, ℓ) grid; T ≤ 1 yr)
- `experiments/reviews/E02_results.md` (T_det machinery, known-null projection)
- `tools/surrogate/` (use the FIXED `void_template`, Rᵀ), `tools/analysis/robust_detection.py`, `tools/analysis/systematics_model.py`

## Grid
- α ∈ {0, 10, 20, 30, 40, 45}°; α = 50/60° listed as "no acceptance — tilted stations (Part 2)", not computed.
- φ ∈ 8 site-frame directions; D/D_rock ∈ {0.25, 0.5, 0.75}; L ∈ {0.3, 0.5, 0.7, 1.0, 1.5, 2.0} m (plus 3.0 m for context).
- Drop configs violating the ≥ 1 m cover rule (surface or tunnel); list them.
- Station: sw_stairs, horizontal; reference r⁰ = surrogate (validated by null60 closure).

## Metrics (per config)
- Q1 targeted: T to median Z = 3 and Z = 5.
- Q2 blind: E04 method (b′) at (δ, ℓ) ∈ the E04 grid; power at global 3σ for T ∈ {30 d, 90 d, 1 yr}; KS-gated toys, as in E04. If the full toy budget is too heavy, run (b′) on a representative subset (state which) and the flat σ_sys {0, 1, 2, 5%} + floor curves on all configs.
- Q3 localisation: angular centroid error (deg) and, where defined, the along-line-of-sight ambiguity.
- L_min(α, φ, D; T) for Q1 and Q2 (interpolated in L).
- Flux: nominal (Guan > 10 GeV ±15%); also optimistic ×1.64 for L_min only.
- Templates at a = 1 (conservative); report the L_min shift for a = 1.107 as a sensitivity.
- Badge every config whose X − ΔX or X falls outside the S(X) v2 valid range.

## Do
1. Time one config first; estimate the total; keep wall time ≤ 6 h (nohup + polling, ≤ 8 threads, nice 10).
2. Outputs: `runs/E03_atlas/` (one table, machine-readable, one row per config × T × metric; schema documented), records in `experiments/results.jsonl`.
3. Checks (spec acceptance): monotone in L; smooth in α; explain violations. α = 0 must reproduce E02 within errors.
4. Write `experiments/reviews/E03_results.md` (≤ 120 lines) with ≤ 4 figures `reports/figures/E03_atlas_*.png`: L_min(α, φ) polar maps at 90 d (Q1 and Q2 at δ = 1%, ℓ = 3 m), L_min vs α per D, and localisation vs α. Look at the figures and fix clutter.
5. Test H1–H3 explicitly in the results.

## Rules
- E07 Geant4 runs are active (32 threads): ≤ 8 threads, nice 10. Every command < 90 s, or nohup + polling.
- Never use `pkill -f`/`pgrep -f`.
- No edits to `sim/`, the specs, the state files or the viewer. No git. No subagents.

## Report (≤ 12 lines)
- the grid actually computed, and what was dropped
- headline L_min at 90 d: zenith vs α = 30° vs α = 45° (Q1, Q2 at δ = 1%/ℓ = 3 m and δ = 3%/ℓ = 1 m)
- H1–H3 verdicts; the E02 cross-check
- badges; issues

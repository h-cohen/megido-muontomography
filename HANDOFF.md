# HANDOFF

## NEXT ACTION (for a fresh agent) — 2026-12-27
Read order: `CLAUDE.md` → this file → `RESEARCH_STATE.md` → `EXPERIMENT_MAP.md` → `DECISIONS.md` (latest entries at the bottom) → `experiments/reviews/E10_results.md`.

**State:** nothing is running; the working tree is clean and pushed to origin/main. E10 (multi-station, single air void L 1–4 m, stations sw_stairs/T06/T10) is **VALID** (reviews `experiments/reviews/E10_results_r1.md` CHANGES_REQUIRED → `E10_results_r2.md` APPROVE). Status report v4 (`docs/status/status_report.pdf`, 2 pages) includes E10 and no E07. E07 is superseded (root cause: a 0.479 m generator disk reused in-rock; fixed, disk radius now read from run meta).

**Key results (detail in `E10_results.md`):**
- Geant4 joint fast-model scale a = 1.243 ± 0.080 (stat, θ_det < 36°, post hoc, spec Amendment E), accepted conditional on the 4 % shape floor.
- L_min (3σ, 90 d, air): sw+T06 1.18 m (stat) to 1.66 m (4 % floor).
- A third station gains ≤ 5.5 %, so the recommendation is two stations, simultaneous.
- The limit is the systematic floor, not exposure.

**Delegation:** the CLAUDE.md rule (OpenCode agents only) applies again. The Claude-subagent exception (user, 2026-12-20) covered the E10 study only; ask the user before using Claude subagents for new work.

**Candidate next studies (user picks; write a spec first, per CLAUDE.md):**
1. **Null-shape floor + k normalisation** (the dominant limitation): the 4.2–5.4 % rms residual is mostly smooth (detrended 1.3–2.5 %), T06's projects onto the void template, and k spans 0.92–1.06. Model it as a smooth per-station nuisance, or measure it, then recompute the L_min bracket (`tools/analysis/e10_capability.py`).
2. **Acceptance:** replace the analytic A₄ near the acceptance edge with a Geant4 acceptance map (T06 null +47 % at θ_det 44–46°); then the 36° cut can be dropped.
3. **Smaller items:**
   - T10 a = 1.50 (+1.9σ) and ty +2.6σ offset (unexplained);
   - Fisher/paired δz ratio 2.0–3.2 (expected ~2);
   - T13 outside S(X) v2 at X < 40 m.w.e. (7.45 GeV emin floor);
   - E04 floor simplified (PROVISIONAL).

**Awaiting user:** the lever-arm constant in the cafeteria reco (closes s = 0.86; `experiments/reviews/C01_detector_params.md`).
**Tooling:** runs `scripts/run_e10.sh` + `configs/e10/e10.json`; analysis `tools/analysis/e10_*.py`; tests `tests/test_e10_*.py` (47 pass); report `bash scripts/make_status_report.sh` (E10 gated on a `VERDICT: APPROVE` review). Run data live under `runs/E10_*` (gitignored symlink to /data).
**Escalate if:** the user wants deployment numbers (resolve the floor first); a new result changes a = 1.24 by > 2σ.

## Log (newest first)
- 2026-12-20 – 12-27: E10 multi-station study (Claude subagents per user directive): E07 root cause (generator disk) fixed; keyed RNG + 3.53 mm smearing; Stage 1 pilot + 11 Stage 2 Geant4 runs (user approved ~188 h budget); Phase C Geant4 + fast-model capability; reviews r1/r2 APPROVE; status report v4; committed and pushed.
- 2026-12-16: report Fig 1 finalised (title carries the case, legend names the source, 2-sentence caption); user approved. Repo tidy + README refresh (task62). State files rewritten.
- 2026-12-15: report v3 (short titles, fast-model text, like-for-like Fig 1, GENERATION_LOG). E07 closure review r2 → not valid as agreement; Phase C needs per-station shape nuisance (DECISIONS).
- 2026-12-08: surrogate ACCEPTED → E03 atlas → V6 viewer; detector parameters = cafeteria DAQ file; status report generator (task54); E07 Geant4 all done; closure (task55).
- 2026-12-04 – 12-07: setup, E00–E02, C01, E04, E06, S01; details in `DECISIONS.md` and `experiments/reviews/`.

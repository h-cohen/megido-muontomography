# HANDOFF

## NEXT ACTION — 2026-12-26 (E10 complete)
E10 VALID: `experiments/reviews/E10_results.md` (reviews `E10_results_r1/r2.md`). Nothing committed.
**Next (await user):** (1) commit E10 artifacts if requested (explicit paths; see git status); (2) optionally add E10 to the status report (`tools/report/report_config.yaml`, then `bash scripts/make_status_report.sh`); (3) next study candidates: model/measure the null-shape floor and k (dominant limitation), Geant4 acceptance instead of analytic A₄ at the edge.
**Escalate if:** the user wants deployment numbers — these need the floor resolved first.

## NEXT ACTION (for a fresh agent) — 2026-12-16
Read order: `CLAUDE.md` → this file → `RESEARCH_STATE.md` → `EXPERIMENT_MAP.md` → `DECISIONS.md` (latest entries at the bottom).

**State:** Status report v3 is final and approved by the user (`docs/status/`); nothing is running. Uncommitted work since commit 02cae77: report v3, E07 closure fixes and reviews, state files, repo tidy (task62). Commit/push only when the user asks; never commit `docs/reference/` or the cafeteria METHOD (repo is public; see `DATA.md`).

**Ordered next steps:**
1. **E07 housekeeping** (OpenCode implement agent): regenerate `runs/E07_closure/closure.json` with the shipped `tools/analysis/e07_closure.py` (`dipole_fit()`; it was patched in place) and apply the r2 wording edits listed in `experiments/reviews/E07_closure_r2.md`. Expected: identical numbers, reproducible artifact. Escalate if numbers change.
2. **E07 Phase C** (joint multi-station analysis, spec `experiments/specs/E07_multistation.md` §Phase C, plan `experiments/reviews/E07_plan.md`): add a per-station shape nuisance (dipole + radial, sized from the closure residuals) or refit S(X) per station; exclude T13 unless S(X) is extended; add the second-order pose term to b′. Independent review before any claim (max 2 rounds).
3. **E08 anchor:** re-choose the test void with a rate term (A·S·Φ in both views) before any new Geant4 run; add realistic hit smearing (paper 3.5–4.5 mm vs sim 2 mm).
4. **Report:** rerun `bash scripts/make_status_report.sh` after any new ACCEPTED/VALID result; E07 enters automatically on a review with `VERDICT: APPROVE`.

**Awaiting user:** the lever-arm constant in the cafeteria reco (closes s = 0.86; `experiments/reviews/C01_detector_params.md`).
**Open, not blocking:** k ≈ 0.63 generator normalisation (resolve before any absolute-rate claim); `AGENT_ROUTING.md` model update was offered and not confirmed (`.opencode/agent/` and `scripts/delegate.sh` do not exist in this repo).

## Log (newest first)
- 2026-12-16: report Fig 1 finalised (title carries the case, legend names the source, 2-sentence caption); user approved. Repo tidy + README refresh (task62). State files rewritten.
- 2026-12-15: report v3 (short titles, fast-model text, like-for-like Fig 1, GENERATION_LOG). E07 closure review r2 → not valid as agreement; Phase C needs per-station shape nuisance (DECISIONS).
- 2026-12-08: surrogate ACCEPTED → E03 atlas → V6 viewer; detector parameters = cafeteria DAQ file; status report generator (task54); E07 Geant4 all done; closure (task55).
- 2026-12-04 – 12-07: setup, E00–E02, C01, E04, E06, S01; details in `DECISIONS.md` and `experiments/reviews/`.

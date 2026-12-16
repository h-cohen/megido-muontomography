# Task 62 — Repo tidy: code hygiene + README (no behaviour changes)

Goal: leave the repo clean so a fresh agent can pick up. This is a NON-BEHAVIOURAL tidy.

1. **Code hygiene (`tools/`, `scripts/`, `tests/`, `sim/` Python only):** run `uv run --with ruff ruff check --select F401,F841,E711,E712,F541 tools tests` and fix only those (unused imports/variables, trivial comparisons, f-strings without placeholders). Do NOT reformat whole files, rename, move, or delete any file, and do not change numerics, defaults, CLI flags or output paths (run records and specs reference them).
2. **Stray files:** list (do not delete) any untracked junk in the repo tree (e.g. `__pycache__`, `*.tmp`, editor backups, empty dirs) outside `data/`, `runs/`, `build/`, `.g4env`. Add missing ignore patterns to `.gitignore` only if they are generic junk patterns.
3. **README.md** — rewrite to be current and short (≤ 120 lines):
   - what the project is (Megiddo muon tomography, Geant4 11.4.3 + LiDAR hill/tunnel, scintillator tracker in tunnel);
   - quick start: `uv sync`, `source scripts/g4env.sh`, build of `sim/` (copy the existing instructions if present, don't invent);
   - repo map: one line per top-level dir and per `tools/` subpackage (analysis, geometry, report, surrogate, survey, viewer), plus `scripts/run_*.sh` = one launcher per experiment (S01, C01, E01–E04, E07);
   - "Status report": `bash scripts/make_status_report.sh` → `docs/status/status_report.{html,pdf}`, log in `docs/status/GENERATION_LOG.md`, config `tools/report/report_config.yaml`;
   - "Viewer": `reports/scene_viewer.html`;
   - "Where to start (agents)": `CLAUDE.md` → `HANDOFF.md` → `RESEARCH_STATE.md` → `EXPERIMENT_MAP.md` → `DECISIONS.md`; data provenance in `DATA.md`;
   - note that `data/`, `runs/`, `.g4env` are symlinks to /data and are not in Git; some reference files under `docs/reference/` are private and gitignored.
   Verify every path you mention exists. Do not mention any path outside this repo.
4. Acceptance: `uv run pytest -q` — all tests that passed before still pass (run before and after; report counts). Commands < 90 s each, ≤ 4 threads, nice 10; never `pkill -f`/`pgrep -f`. No git commands. No subagents. Write only: files in `tools/`, `tests/`, `scripts/` (hygiene fixes only), `README.md`, `.gitignore`. Do NOT touch `*.md` state files (HANDOFF, RESEARCH_STATE, EXPERIMENT_MAP, DECISIONS, DATA, CLAUDE, AGENT_ROUTING), `docs/`, `experiments/`, `configs/`.

Report ≤ 12 lines: ruff counts before/after; files changed; pytest before/after; stray files listed; README sections.

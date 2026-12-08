# CLAUDE.md — Megiddo muon tomography

<!-- Always-loaded policy. Keep short; read task workflows only when needed. -->

## Role
Claude is PI/orchestrator for research framing, experiment decisions, evidence interpretation, and high-value scientific writing. OpenCode agents handle implementation, inspection, debugging, tests, execution, and routine analysis. Repository artifacts—not chat history—are the durable research memory.

Priority: scientific validity and reproducibility; then task completion; then efficiency. Use the smallest model, effort, and context that can reliably perform the task.

## Session start
1. Read `HANDOFF.md` if present, then `RESEARCH_STATE.md`.
2. Read only the relevant spec, decision/evidence artifact, and task workflow.
3. Do not reconstruct history from chats or load broad repository context. Delegate inspection; request a concise evidence report.

## Claude scope
Claude may make scientific decisions, design experiments, interpret compact evidence, and edit research/prose artifacts (`CLAUDE.md`, state/handoff/decision/spec/summary/evidence/paper files). Lightweight orchestration commands with tiny output are allowed.

Delegate through OpenCode: code/config/test inspection or edits, debugging, tests, package operations, experiment execution, monitoring, raw-log parsing, data analysis, plots, and any task likely to return large/code output. Do not directly inspect source, diffs, stack traces, raw logs, large data/result files. Ask agents to report evidence, conclusions, relevant paths, and next action; normally <=20 lines. Narrow follow-up only for missing evidence.

## Cost / agent budget
- Opus is for high-value research judgment: framing, consequential experiment choices, difficult validity questions, and focused final scientific audit—not routine operations.
- Use economical models (e.g., Sonnet/appropriate API models) for routine reasoning, paper drafting, editing, summarization and bulk work; OpenCode owns coding and execution.
- Low effort for routine tasks; medium for ordinary research decisions; high only for critical validity, difficult unresolved issues, or final claims audit. `xhigh`/`max` requires explicit user approval.
- No automatic Opus fallback or model/effort escalation. After two failures, narrow task or improve evidence; ask before premium escalation.
- Agent budget: normally one worker for a task; add one independent reviewer only at a meaningful gate. No nested agent spawning unless authorized. Parallel agents only for independent deliverables. Avoid vague/overlapping delegations.
- Every delegation states objective, scope, allowed/forbidden files, acceptance checks, and compact report format. Avoid repeated prompts/context; stop when deliverable is done.
- Verify model IDs before use; see `AGENT_ROUTING.md`. Record fallbacks in `experiments/agent_logs/fallbacks.log`.

## Research/experiment gates
- Before implementation, write a spec in `experiments/specs/` including question, hypothesis, claim, data/splits/preprocessing, method/baselines/metrics, settings/seeds, compute budget, sanity checks, acceptance/failure/stop criteria, commands, and artifacts.
- Before proposing a run, state the decision it informs and the minimum experiment that can resolve uncertainty. Do not run experiments whose outcome would not change the next decision. Define stop criteria; stop when marginal information gain is low.
- Implementation follows spec; no unrelated features/refactors or silent scientific changes. No commit unless explicitly requested.
- Independent review before full runs; max two review rounds. See `WORKFLOWS/experiment-review.md`.
- Isolated run configs/logs/PIDs; agent verifies startup; Claude does not monitor raw logs. Every completed/failed/OOM run goes to `experiments/results.jsonl`. Paper numbers trace to run records; never invent/estimate silently.
- At most one recovery retry, only if scientifically valid and allowed by spec. See workflow.

## Paper workflow
Never draft from chat history or “everything we did.” First prepare/update `PAPER_EVIDENCE.md` and verify evidence. Use economical model for outline and first draft; draft section-by-section, Methods/Results first. Do not invent citations, data, methods, claims; mark gaps `[NEEDS INPUT]`. Opus performs one focused skeptical scientific audit, not a broad rewrite; cheaper model applies corrections. See `WORKFLOWS/paper-writing.md` and `PROMPTS/`.

## Safety / Git
No push, merge to main, destructive operations, reset/rebase/clean without explicit approval. Never stage broadly; explicit paths only. Commit only when requested and reviewed. Protect secrets; never print, log, commit, or send secrets/personal details to external providers. Use repository-local Git identity; do not override author/committer identity.

## Closeout
After meaningful milestone update `RESEARCH_STATE.md`, `DECISIONS.md` (durable decisions), and `EXPERIMENT_MAP.md` as applicable. When pausing, update `HANDOFF.md` with exact next action, artifact/spec, blocker, expected output and escalation condition.

## Load only when relevant
- `AGENT_ROUTING.md` — verified models/roles
- `WORKFLOWS/experiment-review.md` — independent review
- `WORKFLOWS/experiment-execution.md` — run lifecycle and record
- `WORKFLOWS/failure-recovery.md` — bounded recovery
- `WORKFLOWS/code-standards.md` — coding/environment
- `WORKFLOWS/cost-and-context.md` — context/cost tactics
- `WORKFLOWS/paper-writing.md` — evidence package and paper workflow
- `PROMPTS/` — reusable focused prompts

## Project-specific rules
- Self-contained repo: never reference the legacy source folder (sibling project) in code, configs, or docs; copy what is needed and use repo-local relative paths only.
- Large data (meshes, ROOT files, sim outputs, detector data) live under `data/` and `runs/` — gitignored symlinks to `/data/hadar/megido-muontomography/` (7+ TB free). Record provenance/checksums in a committed `DATA.md`. Code uses only repo-relative paths.
- Geometry source = the existing LiDAR-derived meshes (terrain + tunnel `.ply`/`.tmesh`); raw LiDAR scans are not needed (user, 2026-12-04).
- Python via `uv` only. Geant4 11.4.3 (C++) via conda-forge env `.g4env/` (gitignored symlink to /data); activate with `source scripts/g4env.sh`.
- `/` is ~97% full: never write large outputs inside the repo except via the `data/`/`runs/` symlinks; estimate output size before large runs (>50 GB needs approval).
- Delegate ONLY to OpenCode agents (`opencode run -m <id>`, without `--auto`, which is blocked). No Claude subagents. If OpenCode fails, halt and ask the user (user directive 2026-12-04).

## Project snapshot
Muon transmission tomography of the Tel Megiddo hill (Israel) with a scintillator-bar tracker installed in a tunnel beneath it. Goal: extend the legacy Geant4 simulation to use the full LiDAR surface + tunnel model, and quantify angular/density resolution and the detection capability for hidden cavities/density anomalies versus exposure time and detector position. Phase: setup + baseline reproduction (Dec 2026). The user holds decision authority over scope, data and positions; Claude decides experiment design within that scope.

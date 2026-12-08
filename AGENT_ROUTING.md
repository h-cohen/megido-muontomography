# Agent routing — verify model IDs before use

Use the least expensive capable model. Model IDs/availability change; verify live provider catalogs. Do not leave placeholders active or invent model names.

| Role | Primary | Fallback 1 | Fallback 2 | Effort guidance |
|---|---|---|---|---|
| Implementation | `opencode-go/deepseek-v4.1-flash#high` | `opencode-go/glm-5.3-flash#high` | `opencode-go/minimax-m3.1-flash#high` | low/simple; high default for small DS experiments |
| Independent review | `opencode-go/mimo-v2.6-pro` | `opencode-go/glm-5.3#high` | `opencode-go/qwen4-max#high` | default effort; high for critical correctness |
| Debugging | `opencode-go/glm-5.3#high` | `opencode-go/mimo-v2.6-pro` | `opencode-go/deepseek-v4-pro#high` | start with focused evidence; escalate only after it |
| Ops/launch/monitor | `opencode-go/glm-5.3-flash#low` | `opencode-go/mimo-v2.6-flash` | `opencode-go/deepseek-v4.1-flash#low` | low |
| Log/result parsing | `opencode/hy4-flash-free` | `opencode-go/mimo-v2.6-flash` | `opencode-go/qwen3.8-flash#low` | low |
| Plot/report | `opencode-go/mimo-v2.6-flash` | `opencode-go/qwen3.8-flash#low` | `opencode-go/deepseek-v4.1-flash#low` | low/medium |
| Paper first draft/edit | Claude Sonnet (economical) | `[NEEDS INPUT]` | — | medium drafting; low editing |
| Scientific audit | Opus / premium model (only when justified) | user-approved alternative | — | high, focused single pass |

Model IDs use opencode format `provider/model#variant` (`opencode run -m ...`). Note: `hy4-flash-free` is under provider `opencode/`, not `opencode-go/`.

## Policy
- Premium interactive subscription usage is reserved for scientific decisions and focused final audit; routine work goes to agents/economical models/API credits.
- No automatic premium fallback or effort escalation. Ask the user before escalating.
- Prefer one worker; add independent reviewer only at meaningful gate. No nested agents unless approved.
- Parallelize only independent deliverables. Keep output compact.
- Reviewer different model family from implementer when practical.
- Log fallbacks: timestamp, role, original, replacement, reason in `experiments/agent_logs/fallbacks.log`.

Verified on: 2026-12-04 | catalog/source: `opencode models` (opencode v2.4.4); every listed model returned a reply to a trivial `opencode run -m <id>` smoke test.

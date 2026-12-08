# E00 — Migration + legacy baseline reproduction

## Decision this experiment informs
Whether the migrated code + Geant4 11.4.3 environment is a trustworthy base for the "advanced" simulation (tunnel-aware geometry, real 92-bar detector, resolution studies). If baseline does not reproduce, we stop and debug before any physics change.

## Research question
Does the clean-repo port, with only path/build changes, reproduce the legacy simulation outputs (Geant4 11.3.2) for both detector positions?

## Hypothesis
Exposure normalisation reproduces exactly (deterministic flux integral); hit counts agree within Poisson statistics; G4 navigator ray table agrees with the legacy `rays_g4.csv` to < 1 cm.

## Data and protocol
- Source: legacy derived geometry products (terrain/tunnel `.tmesh`, `detector_bars.csv`, `pathlength.npz`, `terrain.cfg`) for `sw_stairs_15m_az61` (primary) and `deepest_floor_az281`. Legacy reference outputs (`megiddo_rock.root`, `.summary.txt`, `sim.log`, `rays_g4.csv`, `g4check.log`, `report.txt`) copied to `data/reference/<pos>/`.
- Raw LiDAR not used (user decision 2026-12-04).
- See `docs/legacy_code_review.md` §8 for layout and commands.

## Method
Faithful port. NO physics, geometry, generator, scoring or analysis changes. Allowed changes: paths (repo-relative), build glue, CLI conveniences that do not alter outputs, removing absolute developer paths from configs.

## Parameters and seeds
Legacy `sim_run.mac`: 200 000 events, seeds 12345/67890, cut 1 m, 8 threads (same thread count as legacy to maximise comparability). Sky reference: `--sky --emin 0.2` as legacy README.

## Compute budget
64 cores host; ≤ 1 h wall per position. Output < 2 GB total, under `runs/` (symlink to /data).

## Sanity checks / acceptance
1. Build of `sim` and `g4check` succeeds with `.g4env` toolchain; no warnings promoted to errors ignored silently.
2. `summary.txt`: generated events = 200000; equivalent exposure equals legacy (6920.88 s sw_stairs; 10987.5 s deepest_floor) to ≤ 0.01 %.
3. `hits` row count within 3σ (Poisson, combined) of legacy row count for the same position; KS test on θ, φ, E0 distributions vs legacy rows p > 0.01 (report p-values).
4. `g4check`: no overlaps (all `OK!`), 2880 rays traced; max |Δrock_m| and |Δtunnel_m| vs legacy `rays_g4.csv` reported (expect < 0.01 m).
5. `analyse_hits.py` produces transmission/opacity maps without error.

## Failure / stop conditions
Any acceptance failure → stop, report evidence; no physics "fixes". At most one recovery retry for build/environment errors.

## Expected artifacts
`runs/E00_<pos>/` (sim outputs, logs, maps, comparison json), records appended to `experiments/results.jsonl`, comparison summary `experiments/reviews/E00_baseline_comparison.md`.

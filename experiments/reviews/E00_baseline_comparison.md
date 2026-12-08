# E00 — baseline reproduction review

Spec: `experiments/specs/E00_migration_baseline.md`
Date: 2026-12-04. Implementer: `opencode-go/deepseek-v4.1-flash#high`.
Reviewer: none (self-check against the spec's acceptance criteria).

## Environment

| item | value |
|---|---|
| Geant4 | 11.4.3 (conda-forge, `.g4env`); legacy reference 11.3.2 |
| CMake / compiler | 4.5.1 / conda-forge gcc 15.3.0, C++17, `CMAKE_BUILD_TYPE=Release` |
| Python | 3.12.3 (`uv` 0.13.12; numpy 2.5.5, scipy 1.18.1, matplotlib 3.11.2, uproot 5.7.8, pillow 13.0.0) |
| host | AMD EPYC 73F3, 64 cores, 220 GB RAM, 8 worker threads per run |

Geometry inputs are the staged legacy products in `data/geometry/<pos>/`
(sha256 in `DATA.md`; the four unchanged `sw_stairs_15m_az61` geometry hashes
and the recorded legacy `terrain.cfg` hash match review §8.2).
Commands and parameters per run: `experiments/configs/E00_*.json`; records:
`experiments/results.jsonl`.

## Acceptance checks

### `sw_stairs_15m_az61` (primary)

| # | check | criterion | run | legacy | result |
|---|---|---|---|---|---|
| 1 | build `sim` + `g4check` (Release) | succeeds, no warnings | exit 0, 0 warnings in both build logs | — | **PASS** |
| 2 | generated events | = 200000 | 200000 | 200000 | **PASS** |
| 2 | equivalent exposure | ≤ 0.01 % from 6920.88 s | 6920.88 s (rel. diff 0.0e+00) | 6920.88 s | **PASS** |
| 2 | flux integral | (same generator range) | 0.00400364 cm⁻² s⁻¹ (diff 0.0) | 0.00400364 cm⁻² s⁻¹ | **PASS** |
| 3 | `hits` rows | within 3σ Poisson (combined) of 3158 | 3158, z = +0.00 (σ = 79.5) | 3158 | **PASS** |
| 3 | KS θ (generated) | p > 0.01 | D = 0.0006, p = 1.000 | — | **PASS** |
| 3 | KS φ (generated) | p > 0.01 | D = 0.0003, p = 1.000 | — | **PASS** |
| 3 | KS E0 (generated) | p > 0.01 | D = 0.0003, p = 1.000 | — | **PASS** |
| 4 | g4check overlaps | all `OK!`, none detected | 95 `OK!`, 0 overlaps | 95 `OK!`, 0 overlaps | **PASS** |
| 4 | g4check rays | 2880 traced | 2880 | 2880 | **PASS** |
| 4 | max abs Δrock_m | < 0.01 m | 0.0000 m (same 2880-ray grid) | — | **PASS** |
| 4 | max abs Δtunnel_m | < 0.01 m | 0.0000 m | — | **PASS** |
| 5 | `analyse_hits.py` | runs without error, maps written | 5-panel PNG + NPZ, 203 finite transmission bins | no legacy map | **PASS** |

The ray table is bit-identical to the legacy `rays_g4.csv` (all 2880 rows,
max |Δ| = 0.0 m for both `rock_m` and `tunnel_m`): the tessellated terrain and
tunnel solids plus the 92-bar detector navigate identically in 11.4.3.

### `deepest_floor_az281`

| # | check | criterion | run | legacy | result |
|---|---|---|---|---|---|
| 1 | build | succeeds, no warnings | same binaries as above | — | **PASS** |
| 2 | generated events | = 200000 | 200000 | 200000 | **PASS** |
| 2 | equivalent exposure | ≤ 0.01 % from 10987.5 s | 10987.5 s (rel. diff 0.0e+00) | 10987.5 s | **PASS** |
| 2 | flux integral | — | 0.00252185 cm⁻² s⁻¹ (diff 0.0) | 0.00252185 cm⁻² s⁻¹ | **PASS** |
| 3 | `hits` rows | within 3σ of 3305 | 3300, z = −0.06 (σ = 81.3) | 3305 | **PASS** |
| 3 | KS θ | p > 0.01 | D = 0.0010, p = 1.000 | — | **PASS** |
| 3 | KS φ | p > 0.01 | D = 0.0009, p = 1.000 | — | **PASS** |
| 3 | KS E0 | p > 0.01 | D = 0.0013, p = 1.000 | — | **PASS** |
| 4 | g4check overlaps | all `OK!`, none detected | 95 `OK!`, 0 overlaps | no legacy log | **PASS** |
| 4 | g4check rays | 2880 traced | 2880 | no legacy table | **PASS** (count only) |
| 4 | max abs Δrock_m / Δtunnel_m | < 0.01 m | **not measurable** — the legacy tree has no `rays_g4.csv` for this position | — | **n/a** |
| 5 | `analyse_hits.py` | runs without error, maps written | 5-panel PNG + NPZ, 214 finite transmission bins | no legacy map | **PASS** |

Machine-readable values: `runs/E00_<pos>/comparison.json`
(`all_passed: true` for both positions; the only non-gated item is the
missing deepest-floor ray reference).

### Notes on the statistical tests

* The KS p-values are 1.000 to four digits because D is ~10⁻³ at n ≈ 3.2 k —
  the generated (θ, φ, E0) samples agree far better than the 0.01 threshold.
  This is a consistency check on the generator, not an independent sample:
  both runs draw from the same seeded Guan-spectrum sampler.
* The exposure is deterministic (analytic flux integral × disk area), so the
  0.0 relative difference is expected to machine precision; it confirms that
  the generator range (`gen_emin_gev`, `gen_theta_max_deg`) and the disk
  radius were ported unchanged.

## Runtimes and output sizes

| run | wall time | output |
|---|---|---|
| `E00_sw_stairs_15m_az61_sim` | 1422 s (23.7 min), 8 threads | 385 KB ntuple + summary |
| `E00_sw_stairs_15m_az61_sky` | 147 s | 469 KB |
| `E00_sw_stairs_15m_az61_g4check` | 20 s | 76 KB rays CSV + log |
| `E00_sw_stairs_15m_az61_analyse` | ~1 s | 154 KB PNG + NPZ |
| `E00_deepest_floor_az281_sim` | 1092 s (18.2 min), 8 threads | 400 KB |
| `E00_deepest_floor_az281_sky` | 99 s | 464 KB |
| `E00_deepest_floor_az281_g4check` | 18 s | 76 KB + log |
| `E00_deepest_floor_az281_analyse` | ~1 s | 150 KB |

Total `runs/` footprint 2.3 MB (budget: < 2 GB). Builds: both targets compiled
with `-j16` and 0 warnings (`experiments/logs/E00_build_*.log`). The two
production runs were executed concurrently (8 threads each on 64 cores); the
legacy logs do not record a wall time, so no runtime comparison is possible.

Sky reference: 3962 coincidences in 1619.02 s (sw) and 3926 in 1619.02 s
(deep); median transmission over the 5° × 10° bins 0.161 (sw) and 0.118
(deep), consistent with the much larger overburden of the deepest-floor
position (102.95 vs 88.69 m.w.e. median expected opacity).

## Deviations from the legacy run

1. **Geant4 11.3.2 → 11.4.3**, `find_package(Geant4 11.0)` → `11.4`. Physics
   list `FTFP_BERT(0)`, cut 1 m, kill-secondaries, materials and generator are
   unchanged. No visible effect: exposures identical, ray table bit-identical,
   row counts within Poisson noise.
2. **Macro renamed** `run.mac` → `sim/macros/production.mac`; content is
   identical to the legacy `mapping/g4geom/sim_run.mac` (200 000 events, seeds
   12345/67890, cut 1 m, `printProgress 20000`).
3. **Thread → seed assignment differs** from the legacy log (the initial seed
   pair `(90153808, 27728213)` lands on a different worker index), so the
   event-by-event RNG stream is not the same even though the seeds are. This
   is why individual rows differ (e.g. deepest floor 3300 vs 3305) while the
   totals and distributions agree. Any exact row-by-row comparison with the
   legacy ntuple is therefore not meaningful.
4. **`terrain.cfg` header comment**: the developer-machine absolute input path
   was replaced by a repo-relative note (review §6.1 item 1). The key/value
   body is byte-identical after `grep -v '^#'` for both positions.
5. **`deepest_floor_az281` has no legacy `g4check.log` or `rays_g4.csv`**, so
   acceptance 4 for that position could only verify overlaps and the ray count;
   the ≤ 0.01 m ray agreement is demonstrated for `sw_stairs_15m_az61` only.
   A dedicated run of `g4check` for the deepest-floor geometry was performed
   (95 `OK!`, 0 overlaps, 2880 rays) and is recorded.
6. **No legacy open-sky run or transmission map exists**, so acceptance 5 is a
   "runs and writes maps" check, not a numerical comparison.
7. **Layout/path changes only** (no physics or logic): geometry products moved
   to `data/geometry/<pos>/`, configs to `configs/positions/<pos>.json`,
   binaries to `build/`, runs to `runs/E00_<pos>/`, environment via
   `scripts/g4env.sh`. `run_position.py` and `make_report.py` were adapted to
   this layout (not exercised here: geometry regeneration still needs the
   missing raw OBJ / `parameters.data`, review §5.1).

## Warnings

None. Zero compiler warnings in both Release builds; zero
`warning`/`exception`/`error` lines in the six Geant4 run logs. All overlap
checks report `OK!`.

## Verdict

The migrated code + Geant4 11.4.3 environment reproduces the legacy baseline
for both detector positions: identical deterministic exposure (0.0 %
deviation), hit counts within Poisson noise, generator distributions
indistinguishable (KS p ≈ 1), and a bit-identical navigator ray table. E00
acceptance is met; the migration is a trustworthy base for the tunnel-aware
and real-detector simulation work. The only unverified acceptance element is
the deepest-floor ray-by-ray comparison, for which no legacy reference exists.

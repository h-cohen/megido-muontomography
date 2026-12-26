# E10 results — multi-station detection of a single air void, L = 1–4 m (2026-12-26)

Status: **VALID** (independent review r1 CHANGES_REQUIRED → fixes → r2 `VERDICT: APPROVE`, `E10_results_r2.md`).
Spec: `experiments/specs/E10_multistation_void_size.md` (Amendments A–E). Details: `E10_results_geant4.md` (Geant4), `E10_capability.md` (fast model). Run ledger: `experiments/results.jsonl` (last E10_capability record supersedes earlier ones).

## What went wrong in E07 (fixed)
E07 scripts hard-coded the C01 open-sky generator disk (0.479 m) for in-rock stations. That truncated the halo and produced k ≈ 0.63–0.71 plus a ~10σ ty dipole (the X gradient) at sw_stairs. With a 2 m disk read from run meta: disk gate PASS (r3/r2 = 1.003 ± 0.036). Also fixed: event-keyed digitisation RNG (100 % pairing), rate-based void placement, and realistic hit smearing (σ_add 3.53 mm).

## Geant4 (3 stations sw_stairs / T06 / T10; 11 paired runs; live time 1.2–9.1 d per view×size)
- Fast-model scale a, primary region θ_det < 36° (post hoc, Amendment E):
  - joint a = 1.243 ± 0.080 (stat; p 0.78), vs S01 1.107 ± 0.062; full mask 1.234 ± 0.079;
  - no size dependence (slope −0.032 ± 0.102 /m);
  - per view: sw 1.167 ± 0.121, T06 1.148 ± 0.143, T10 1.499 ± 0.161 (+1.9σ, look-elsewhere p 0.16).
- All 8 view×size terms ACCEPT. This is **conditional** on the Amendment D 4 % shape floor, because null gate (b) failed at all three stations. The null shape residual is 4.2–5.4 % rms and mostly smooth. Null k = 0.958 / 1.059 / 0.919 (sw/T06/T10); T06 lies just outside the 0.90–1.05 escalation band, and a anticorrelates with k.
- The analytic A₄ under-predicts near the acceptance edge (T06 +47 % at θ_det 44–46°), hence the 36° cut.
- Localisation: the void geometry matches the template. The sw "offset" was the Rᵀ-vs-template-centroid convention (0.3–0.4 m), so template-matched centroids are an optimistic floor. The T10 ty +2.6σ offset is unexplained.

## Capability (fast model, air void, 3σ, D = 0, a = 1.107, which is ~4 % conservative vs Geant4 a)
L_min [m], shown as stat / E04 / poly-detrended / diag4 floor:

| layout | 90 d | 1 yr |
|---|---|---|
| sw_stairs | 1.31 / 1.38 / 1.71 / 1.97 | 1.02 / 1.16 / 1.65 / 1.94 |
| sw + T06 | 1.18 / 1.24 / 1.37 / 1.66 | 0.91 / 1.02 / 1.23 / 1.62 |
| 3 stations | 1.14 / 1.20 / 1.35 / 1.62 | 0.87 / 0.99 / 1.22 / 1.59 |

- **A third station is not worth it:** max gain 5.5 % under every floor, and 0 % with a fully correlated floor (stop criterion < 10 %). **Recommendation: two stations, sw_stairs + T06, exposed simultaneously** (sequential exposure is worse).
- **The systematic floor, not exposure, limits detection.** Under diag4, 90 d → 1 yr gains < 3 %. If the floor is shared between stations (ρ = 1), the second station adds nothing.
- **Depth uncertainty** (sw+T06, 90 d, L = 2 m): 0.24 m stat-only, 0.64 m with the floor. These are statistical and asymptotic, and they exclude a ≥ 0.2–0.4 m model-centroid systematic. Fisher vs paired Geant4: 2.0–3.2× (~2× expected from pairing).

## Open
- The null-shape floor (4–5 %, smooth) and k normalisation (0.92–1.06) are now the dominant limitation; model them or measure them.
- Replace the analytic A₄ near the edge with Geant4 acceptance.
- T10 a and ty offset.
- T13 at low X (emin floor).
- E04 floor simplified (PROVISIONAL).
- C01 lever-arm question awaits the user.

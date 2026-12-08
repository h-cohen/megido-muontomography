# S01 anchors — L4/L3 large-ΔX amplitude, shape and localisation

Task 47, 2026-12-07. Inputs `runs/S01_{ref,void_L4.0,void_L3.0}` (4.5/3.5/4.5e6 events, seeds 12345/67890,
θ ≤ 17°, disk r = 2 m, E02 centre, yaw 61°), digitised by the driver with the standard chain; the three run
records already existed (status ok) and were not rewritten. Analysis `tools/analysis/s01_anchors.py` →
`runs/S01_anchors/`; records `S01_anchors_{pairing,amplitude,joint}`.
Template = fixed `K(M(r0(R−1)))` chain, S(X) **v2** (valid 58.07–119.4 m.w.e.), `Rᵀ` direction (E07 §4.1),
generator cut on the sampled map; paired estimator identical to `validate.py` step 2 (prefix via
`n_events_void`, `C = V Vᵀ/T²`, moves −1/+1). No Geant4, nothing committed; independent review
(mimo-v2.6-pro) **SOUND**, numbers reproduced machine-exactly.

## 1. Pairing — sound; the literal tripwire fires only through hard scatters

Generator columns (pdg, E0, θ₀, φ₀, disk r) are **bit-identical**; every difference is in the transport
columns of events aimed at the cube.

| pair | common | arrival >12°/15° differing | sampled >13°/15° differing | one-run-only <15° | flips v/a/m | net counts |
|---|---|---|---|---|---|---|
| L4 (cone 15°) | 17 998 | 77/10 945, 4/5 324 | 11/9 079, **0/4 886** | 98.0 / 98.6 % | 2608/3761/2478 | +1153 |
| L3 (cone 12°) | 25 188 | 1/14 290, 1/6 895 | **0/11 722**, 0/6 253 | 98.7 / 98.7 % | 1797/2441/2044 | +644 |

The 4 (L4) + 1 (L3) arrival-space exceptions have sampled θ₀ = 6.6–12.4° (3/4 inside the 10.96° cube
radius, 1 clipping the corner at 2.76 < 3.46 m), |Δrock| 0.2–4.0 m, Δopacity 0.46–9.3 m.w.e.: hard
scatters through the void (the E03 §1 mechanism), not a pairing break. On the sampled direction — the
criterion that decides whether an event can see the void — **0 differ above each cone**, and all
one-run-only rows sit inside it. Pairing passes.

## 2. Per cube: measured paired Δr vs the surrogate

| quantity | L4 (4.0 m) | L3 (3.0 m) |
|---|---|---|
| **a ± σ (GLS, moves included)** | **1.074 ± 0.075** | **1.140 ± 0.116** |
| shape χ²/dof, p (rank/support) | 0.92 (200.4/217), p 0.78 (218/342) | 1.01 (200.2/198), p 0.44 (199/296) |
| centroid offset (bins; °; z) | (−0.15, +0.04); **0.46 ± 0.45°**; (−1.4, +0.3) | (+0.08, −0.17); **0.56 ± 0.50°**; (+0.7, −1.4) |
| shift scan ±5 bins | best (0, 0), z 12.51, σ 0.30/0.31 bins | best (0, −1), z 8.93 vs 8.85 at (0,0), σ 0.31/0.38 |
| region excess, z, meas/pred | (1.395 ± 0.097)×10⁻² Hz, **z 14.4**, 1.10 | (6.06 ± 0.61)×10⁻³ Hz, **z 9.9**, 1.15 |
| X centre, ΔX eff.; S v2 outside | 66.3, 9.20 m.w.e.; 3.3 % (~1 % on a) | 66.3, 6.90 m.w.e.; 1.1 % |
| flips (v/a/m); counts ref→void | 8847; 12 337 → 13 490 | 6282; 15 853 → 16 497 |

The excess sits at the predicted direction (sub-bin centroid, best shift 0–1 bin), the shape closes at both
sizes, and the region signal is 10–14σ; the move-blind cross-check (1.073 ± 0.099 / 1.143 ± 0.157) agrees.

## 3. Joint amplitude and the ΔX/size trend

Nine terms in inverse variance: six E02 sizes (ΔX 0.69–4.6), the E03 off-axis anchor (7.97), L4 (9.20)
and L3 (6.90 m.w.e.). **a_joint = 1.107 ± 0.062** (χ²/dof **0.30** = 2.42/8, p 0.97 → mutually consistent;
without E03 1.102 ± 0.063). The E02-only joint stays 1.67 ± 0.53 with 11 % of the weight, so the
large-ΔX anchors dominate as planned.

Trend: a = a₀ + k(ΔX − 4.21), **k = −0.049 ± 0.053 per m.w.e. (0.93σ)**; χ²(constant) 2.42/8 vs χ²(linear)
1.56/7, Δχ² = 0.86 (σ_a < 1.5 terms only: k = −0.045 ± 0.054). **No resolved ΔX or size dependence**; if the
excess is real it is a constant scale, a − 1 = **0.107 ± 0.062** (1.74σ).

## 4. Acceptance criteria, applied literally

| criterion | L4 | L3 | joint (S01 crit. 2) |
|---|---|---|---|
| \|a−1\|/σ ≤ 2 | 0.99 | 1.21 | **1.74** |
| σ_a ≤ 0.20 (anchors) / ≤ 0.25 (joint) | 0.075 | 0.116 | **0.062** |
| shape p > 0.01 | 0.78 | 0.44 | — |

**Outcome: ACCEPTED** — consistent with unity at 1.74σ, shapes close at both anchors, no size/ΔX
dependence. The central value is 11 % high; the data do not resolve it, so no scale calibration is
justified, but the surrogate carries ±0.06 (statistical) plus the existing ~8–10 % S-normalisation
systematic (T_det ∝ a⁻²). Nothing supports REJECTED: no shape failure, no size-dependent a. Criterion 1
is unchanged from S01/`E03_null60` (null reco p 0.095; the reference per-bin p stays at the ~4 %
normalisation nuisance).

## 5. Issues

1. `⚠️` L4 extrapolates S(X) v2 below 58.07 m.w.e. in 3.3 % of evaluations (X_c 66.3, ΔX 9.2): ~1 % on
   a, below σ_a, but the cell stays badged extrapolated.
2. `⚠️` σ_joint is mildly optimistic: L4/L3 share `S01_ref` with overlapping prefixes (and the six E02
   sizes share a reference); ρ ≈ 0.3 → σ ≈ 0.065, 1.68σ. Not decision-changing.
3. The pairing tripwire must be stated on the **sampled** cone (arrival angle leaks 4+1 Molière events);
   ΔX is 2.3 × the central chord — aperture averaging is inside the template, not a correction to it.

Figures: `reports/figures/S01_anchors_maps.png` (measured Δr, template, per-bin z for both cubes),
`S01_anchors_amplitude.png` (a vs ΔX, nine terms, joint band, fits), `S01_anchors_localisation.png`
(shift-scan z, tan profiles). Reproduce: `uv run python tools/analysis/s01_anchors.py` (~6 s, 4 threads).

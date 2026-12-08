# C01 — flux calibration: comparability, implementation, pilot

Spec: `experiments/specs/C01_flux_calibration.md`. Task 19, 2026-12-06.
Everything below comes from files in this repository; the audit numbers are
reproducible with

```bash
uv run python tools/analysis/flux_calibration.py --audit -o runs/C01_audit
```

(`runs/C01_audit/measured_audit.json` holds every object of the measured file
with its class, cycle, `fEntries`, and the derived identities.)

## 1. Comparability with the measured map (blocking step)

### 1.1 What the measured file contains

`data/measured/HistsOutSkyRoofPos0_runs37-57.root`, 58 keys (57 objects + a
second cycle of `txtyR`). The producer is not in the repo, so every statement
below is derived from object counts and shapes.

| object group | entries | reading |
|---|---|---|
| `dT` | 14 606 449 | one fill per stored event (the event count) |
| `ADCAllHits_ASIC0..3` | 4.674e8 = 32 × 14.606e6 | 32 channels per ASIC, one fill per event per channel |
| `Polar angle`, `azimuthal angle`, `altaz`, `txty`, `txtyN`, `txtyCoarse`, `XYTop`, `XYBot`, `XY01m…XY10m` | **14 606 031** each | 418 events (0.0029 %) have no reconstructed track; all the other maps carry exactly the same events |
| `Hit Position cm Layer0..3` | **14 606 031** each | exactly *one* selected hit per layer per event — no event is missing a layer |
| `Hit Multiplicity on Layer0..3` | 14 606 470 | one fill per event (the 439-event difference to `Hit Position` is bookkeeping) |
| `bar hits Layer0..3` | 26.27 / 27.08 / 25.95 / 25.19 M | all flagged bars, 1.72–1.85 per event per layer |
| `XYV` | 1 509 381 | 10.3 % subset (inferred: vertex of the two projection lines); it does not propagate to any other object, so it is not a cut |
| `lower/upper X bar hits for zenith 0` | 243 418 | the producer's special study of the near-zero-slope events; 243 418 is exactly the content of the a_x ∈ [0, 0.25°) bin |

So the sample is **"every trigger with one hit in each of the four layers and
a straight-line track"**: a 4-fold coincidence, one clustered position per
layer, one track per event. One reconstruction artefact to know about: the
[0, 0.25°) bin of the projection-angle histograms holds 243 418 (x) and
239 503 (y) events, 1.7 %, against ≈97 000 in its neighbours — a pile-up at a ≈ 0 (the
"zenith 0" study above). It maps to |tan| < 0.005, i.e. inside a single
0.04-wide bin of `txtyN`, so it is invisible to an angular *fit* and does not
affect the rate. `txtyN` is **exactly** the 8×8 rebin of `txty`
(bit-identical, checked) — the same events at 100×100 bins on [−2, 2]²; only
17 events lie outside |tan| < 2, and the physical support ends at
|tx|, |ty| ≲ 1.15 (99.9 % radial quantile 1.02), i.e. at the detector's own
geometric acceptance 36.8 cm / 31.5 cm = 1.17, **not** at the histogram edge.

### 1.2 Angle convention (decisive test)

The two 1-D angle histograms are *not* zenith and azimuth: both are symmetric
about 0 with support ±43° and an identical marginal shape. Comparing their
`tan` transform with the marginals of `txtyN` (bin-wise L1 distance, 100 bins;
means in tan units) fixes the convention:

| comparison | L1 mismatch | mean | s.d. |
|---|---|---|---|
| `txtyN` x-marginal **vs tan(Polar angle)** | **0.0218** | 0.00249 vs 0.00211 | 0.2850 vs 0.2851 |
| `txtyN` x-marginal vs tan(azimuthal angle) | 0.0470 | — | — |
| `txtyN` y-marginal **vs tan(azimuthal angle)** | **0.0218** | −0.00666 vs −0.00636 | 0.2867 vs 0.2868 |
| `txtyN` y-marginal vs tan(Polar angle) | 0.0430 | — | — |

Therefore

```
tx = tan(a_x)   ("Polar angle" = atan(dx/dz) in the detector frame)
ty = tan(a_y)   ("azimuthal angle" = atan(dy/dz))
altaz = the joint (a_y, a_x)   [1° bins]
tan(theta) = hypot(tx, ty)      phi_det = atan2(tx, ty)
```

which is exactly the E01/E02 convention of
`void_detection.tan_coords` (tx = tanθ·sin(φ−61°), ty = tanθ·cos(φ−61°)).
The detector-frame azimuth is φ − 61°; no world azimuth is needed for C01.
The mean offsets (2.5e-3, −6.7e-3 in tan = 0.14°/0.38°) bound any detector
tilt to < 0.4°.

### 1.3 Selection: what does *not* enter, and what does

* **Charge/flag threshold.** `Hit Multiplicity on LayerN` has mean
  1.798 / 1.854 / 1.776 / 1.724 with P(m=1) = 0.32/0.28/0.32/0.35,
  P(m=2) = 0.60/0.62/0.61/0.59, P(m≥3) = 0.088/0.100/0.074/0.061.
  The calibrated 3σ threshold of the digitiser gives **2.97/3.48/3.01/3.11**
  flags per layer (`runs/E02_stage0_sky/digi`), matching position3's
  output.root (3.08/3.61/3.12/3.35). The HistsOut production therefore used a
  **higher per-channel flag cut** (≈3.0–3.4 kADC ≈ 0.27–0.31 MIP, T03 §3)
  than the 3σ cut (2.2 kADC ≈ 0.20 MIP). Its per-layer cluster is
  "the two physically crossed bars, or one" (mean 1.8).
* **Edge bars.** Bars 0/22 carry 4.8–7.1 % of the layer hits, ~25–40 % below
  their neighbours — the same edge-bar single-hit deletion documented for
  position3 (T03 §7). Same downstream offline-selection family.
* **No MIP-band cut is visible.** The measured sample has no global charge
  cut beyond the per-channel flag: the sample size is set by the 4-fold
  coincidence only.
* **Vertex subset.** `XYV` (10.3 %) does not propagate to any other object, so
  it is not a selection.
* **418 events (0.003 %)** have no track: negligible.

### 1.4 Live time

`rate` is a TProfile with 1257 filled bins × 0.4 h = **502.8 h**; mean
8.1596 Hz; `n_events/(3600 × 502.8 h) = 8.0695 Hz` (0.99 of the profile
mean). The alternative "events / mean rate" gives 497.25 h. Primary value
**T = 502.8 h** (three independent checks in T03 §9); the 1.1 % difference is
carried as the live-time systematic.

### 1.5 Matched simulated selection

The measured event selection is matched by the frozen E01/E02 reco selection
`mip_all` = `digitisation.mip_cut_mask`:

```
4-of-4 reconstructed track
AND every winning cluster:   2000 <= Q_tot <= 25000 ADC   AND   r <= 0.5
```

re-derived in the fitter from the per-layer columns (verified to reproduce
`mip_all` bit-for-bit on `runs/E02_stage0_sky`):

* the 4-of-4 requirement is the hardware coincidence — for a muon that
  crosses the four layers the *primary* bar always carries ≥ 0.5 MIP ≈
  5.5 kADC > the measured 3.2 kADC flag, so the coincidence is a *geometric*
  acceptance, not a charge cut, and the higher partner threshold cannot lose
  a trigger (it only turns a pair into a single-bar cluster, i.e. it changes
  the position, not the rate);
* a charge requirement is nevertheless mandatory on the simulated side
  because a digitised 3σ flag can be produced by noise: without it 67 % of
  the 4-of-4 tracks are noise fakes (82 791 tracks vs 27 549 real 4-of-4 in
  `runs/E02_stage0_sky`). `Q_tot >= 2000 ADC` (0.18 MIP) removes them;
* the `r <= 0.5` cut is a no-op on real muons (the primary is the larger
  charge by construction); the variation table in §3 shows what a real
  sharing cut would cost, which is why the baseline value 0.5 must stay;
* the upper end of the band is a no-op too: 0 of 9 918 pilot `mip` events
  have `Q_tot > 25 kADC` (99th percentile 20.6 kADC), so only
  `Q_tot >= 2000 ADC` acts — and it removes exactly the 69 % noise-fake
  4-of-4 tracks.

### 1.6 Unmatched elements and their estimated size

| # | element | sim side | data side | size on k | how estimated |
|---|---|---|---|---|---|
| S1 | per-channel flag threshold: 0.3 vs 0.2 MIP | 3σ | ≈3.2 kADC | **~1–2 %** (rate impact ≈0, because a trigger needs only one bar per layer; singles 10 % → 32 % change the *position*, not the rate) | stability variation: charge-scale ±10 %, `branch_mode` continuous (§3) |
| S2 | `Q_tot <= 25 kADC` upper cut exists only in the sim (would remove stopping muons the data keep) | applied | absent | **0.00 %** (0 of 9 918 `mip` events in the two pilot maps; 99th percentile of `Q_tot` = 20.4–20.7 kADC) | measured on `C01_pilot_r2`/`r0p48` |
| S3 | trigger / dead-time efficiency | 1.0 by definition | unknown, absorbed in k | in k | — |
| S4 | roof overburden and detector orientation on the roof | none (open sky) | unknown | in k and Δn; a slab would harden and narrow the spectrum (and a tilt would shift the map's mean, which is < 0.4°) | `[NEEDS INPUT]` roof slab material/thickness. No evidence for a thick slab: 8.07 Hz is a normal open-sky rate (cf. the cafe's 7.39 Hz) |
| S5 | live-time convention | T_sim from the run summary | 502.8 h vs 497.25 h | 1.1 % | propagated |
| S6 | azimuth sign/reflection | — | untestable with an axisymmetric flux; absorbed by the symmetric azimuth nuisance | 0 on k | §3 azimuth 0/1/2 comparison |

**Verdict: comparable, not selection-limited.** The event-level selection is
fixed to 0.003 % by the file contents (4 layers, one hit per layer, one
track), the angle convention is pinned by the marginal test, and every
remaining ambiguity is a few-percent effect on the *rate*, well below the
10 % stop threshold. C01 proceeds to the fit.

## 2. Implementation

### 2.1 Simulation

Open-sky runs reuse the existing `--sky` path with the E02 flags — no new
physics, no code change:

```
build/sim/megiddo_sim configs/geometry/sw_stairs_15m_az61_full.cfg <mac> -t 8 \
    --sky --emin 0.2 --theta-max 81 --disk-radius <R> --outside-air vacuum \
    --out runs/C01_*/sim/sky.root
```

`--sky` replaces the rock by `G4_AIR`, `--outside-air vacuum` makes the world
`G4_Galactic`; the atmosphere is already in the Guan flux model. Three disk
radii: 2 m (calibration map), 3 m (nested check, 10 % of N) and the E02
default 0.479327 m (truncation cross-check: if a *smaller* disk returns the
same rate, the acceptance is fully captured). Seeds are recorded per run in
`runs/C01_*/run.json` and `experiments/results.jsonl`.

**Known residual** (already recorded in `E02_implementation_notes.md` §(c)):
`--sky` leaves the hill itself filled with air, so a sky muon still crosses
≈30 m of air (≈0.1 X0, ≈1–2 % rate loss at 0.2–1 GeV) inside the terrain
mesh. It is not removed here (it would need a new `rock_material=vacuum`
mode); the nested/tight disk check does not test it, so it is carried as a
normalisation systematic of ≈1–2 %.

### 2.2 Digitisation and reconstruction

`tools/analysis/digitise_reco.py`, unmodified: `configs/digitisation/position3_v1.yaml`
(as_fitted, `require_layers=4`, 3σ threshold, spurious flags, MIP band
2000–25 000 ADC, r ≤ 0.5). `--branch-mode continuous` is run separately as
the position-formula bracket.

### 2.3 Fitter

`tools/analysis/flux_calibration.py`:

* maps: measured `txtyN` (or its integer downsample for the pilot) and the
  simulated tracks in the identical binning; detector-frame tangents;
* model: μ_i = k·w·n_i^sim·cos^Δn θ_i / ⟨cos^Δn⟩_sim with w = T_meas/T_sim,
  θ from the bin centre, optional azimuth nuisance
  1 + Σ_m a_m cos mφ + b_m sin mφ (order 0/1/2; φ = atan2(tx,ty));
* likelihood: Poisson for `--mc poisson`; default `bb` = Barlow-Beeston-lite
  with Var_i = μ_i + μ_i²/n_i^sim; `--mc none` for comparison;
* used bins: n_data ≥ 10, n_sim > 0, |tan| ≤ 1.10 (the acceptance edge is cut
  because the measured and simulated edge profiles differ by a few % there);
* covariance from the numerical Hessian of the NLL; χ²/ndf from the same
  variance; residual and pull maps, θ and φ projections;
* stability variations (§3), nested-disk fit, and the plain rate ratio.

Tests: `tests/test_flux_calibration.py` — injected-k/Δn recovery, azimuth
recovery, MC-error necessity, 68 % coverage on 60 toys, exposure-ratio
scaling, bin/convention identities, and the measured-file audit identities.

## 3. Pilot

### 3.1 Runs (8 threads, shared machine; E02 held 32 threads throughout)

| run | disk | N gen | wall | T_sim | ntuple | all-4 | `mip` | rate | file |
|---|---|---|---|---|---|---|---|---|---|
| `C01_pilot_r2` | 2.0 m | 700 000 | 651 s | 325.48 s | 11 439 | 2 186 | **2 078** | 6.384 Hz | 4.2 MB |
| `C01_pilot_r3` | 3.0 m | 70 000 | 81 s | 14.47 s | 516 | 114 | 109 | 7.535 Hz | 0.26 MB |
| `C01_pilot_r0p48` | 0.479 m | 150 000 | 184 s | 1214.27 s | 42 100 | 24 821 | **7 844** | 6.460 Hz | 15.3 MB |

Total wall 916 s = **15.3 min** (budget 45 min); digitisation 3 s; fit 10 s.
(A 20 000-event probe at r = 2 m first measured 1.97 ms/event and produced
`runs/C01_throughput`; it is superseded by the pilot numbers below.)
Records appended to `experiments/results.jsonl` (3 lines, status `ok`).

Selection fraction and cost per **selected track**: 0.297 % and **0.313 s**
at r = 2 m; 0.156 % / 0.74 s at r = 3 m; 5.23 % / **0.0235 s** at r = 0.479 m.
Wall time per generated event: 0.93 / 1.16 / 1.23 ms.
The measured 6.38–6.46 Hz versus the measured 8.069 Hz is the whole k.

### 3.2 Fit result (`runs/C01_fit_pilot/fit.json`)

20×20 bins (pilot statistics), |tan| ≤ 1.10, n_data ≥ 10 → 84 used bins,
2078 simulated tracks, exposure ratio w = T_meas/T_sim = 5561:

```
k     = 1.2738 +- 0.0286     (stat + sim MC; the MC term dominates)
dn    = +3.552 +- 0.267      (cos^dn tilt of the sim map)
chi2/ndf = 101.3/80 = 1.27   (p = 0.054)
plain rate ratio (measured Hz / simulated Hz):
        total 1.2639, used bins 1.2685
azimuth dipole (order 1): a1 = -0.058 +- 0.029, b1 = +0.053 +- 0.031
        amplitude 7.9 +- 3.5 % at phi ~ 137 deg; k moves by < 0.1 % when it
        is switched off
```

Systematic budget (`fit.json → systematics_rel`, quadrature of the columns of
§3.3):

```
k = 1.2738 +- 0.0286 (stat + sim MC) +- 0.0149 (selection) +- 0.0054 (analysis)
  = 1.2738 +- 0.0327         (disk: not resolved at pilot statistics, §3.4;
                              live time 1.1 %, sky air 1-2 % carried separately)
```

Figure: `runs/C01_fit_pilot/C01_fit_pilot.png` (maps, data/model, pulls, θ and
φ projections).  The spec's `reports/figures/C01_*.png` path was not used
because this task restricts writes to `runs/C01_*`; the figure can be copied
there unchanged.

The fitted tilt corresponds to a measured tan-angle width 0.880× the
simulated one (s.d. 0.285 vs 0.324); the simulation's own 3° reconstruction
resolution (0.045 rms in tan) accounts for only 0.003 of the 0.039
difference, so the shape difference is a property of the flux model, not of
the reconstruction: the Guan model is too wide in θ at these energies and
too low in normalisation by k.

### 3.3 Stability variations

| variation | k | Δn | χ²/ndf |
|---|---|---|---|
| **baseline** | **1.2738 ± 0.0286** | +3.55 | 1.27 |
| charge cut ×0.9 / ×1.1 | 1.2887 / 1.2790 | +3.50 / +3.58 | 1.28 / 1.26 |
| `radius_max` 0.90 / 1.30 | 1.2792 / 1.2745 | +2.94 / +3.64 | 1.09 / 1.27 |
| bins: n_data ≥ 5 / ≥ 30 | 1.2738 / 1.2738 | +3.55 | 1.27 |
| normalisation `used` | 1.2785 | +3.55 | 1.27 |
| azimuth order 0 / 2 | 1.2747 / 1.2739 | +3.51 / +3.56 | 1.32 / 1.25 |
| `continuous` position branch | 1.2669 | +3.60 | 1.03 |
| `Q_tot` band removed (`all4`) | 0.4043 | +8.74 | 4.51 |
| r ≤ 0.4 instead of 0.5 | 2.967 | +3.89 | 1.41 |
| MC error off (`poisson`) | 1.2659 ± 0.0003 | +3.58 | 5970 |
| tight disk 0.479 m, same fit | 1.2577 ± 0.0147 | +3.59 | 1.68 |

Legitimate variations span **1.2669–1.2887, i.e. ±0.9 % around the
baseline** (the `all4` and r ≤ 0.4 rows are *deliberately mismatched* with
the data selection and are not stability estimates: they measure what a real
charge/ sharing cut would cost — which is why `Q_tot ≥ 2000 ADC` and
r ≤ 0.5 must be kept).  The `poisson` row shows why the sim MC error is
mandatory: without it the fit is 100× over-confident and χ²/ndf explodes.

### 3.4 Disk check

* r = 0.479 m vs r = 2 m: rate ratio 1.0119 ± 0.0245; k ratio
  0.9874 ± 0.0253 (0.5σ) → **no truncation**; the acceptance is fully
  captured even by the small disk.  This is the sensitive direction (a
  too-small disk must show a deficit), and it validates the tight disk as a
  legitimate, 13× cheaper configuration.
* r = 3 m vs r = 2 m: rate ratio 1.18 ± 0.11 (109 tracks), k ratio
  0.824 ± 0.089 (2.0σ).  The spec's 10 %-of-N nested check cannot resolve
  < 10 % at this statistics, which is itself the result to record: neither
  check resolves the disk systematic at pilot statistics (1.3 % ± 2.6 % and
  17.6 % ± 9 %), so the E02 ±5 % working number stands until the full run,
  where the tight-disk sample will bound it to ~1 %.

## 4. Full-run plan (NOT launched)

### 4.1 The spec's sizing criterion cannot be met

Used bins at the production binning (100×100, |tan| ≤ 1.10, n_data ≥ 10):
**2116 bins, 6901 measured events per bin, N_data(used) = 1.46e7, per-bin
data error 1.20 %**.  "MC error ≤ ½ the data error per used bin" therefore
needs **N_sel ≥ 4 × 1.46e7 = 5.8e7 selected tracks** (independent of the
binning), i.e.

| at | wall (8 threads) | disk |
|---|---|---|
| r = 2 m (0.313 s/track) | ~5 100 h | ~118 GB |
| r = 0.479 m (0.0235 s/track) | **~380 h** | ~114 GB |

Both exceed the spec's ≤ 8 h / ≤ 5 GB by two orders of magnitude.  The
"≥ 2 M selected tracks" clause alone needs 13 h at the tight disk (173 h at
r = 2 m).  This is a spec/cost inconsistency to be resolved by the PI, not
silently worked around: C01's *statistical* error is not the limiting factor
(σ_k = 1/√N_data = 0.026 % from the measurement alone); the few-percent
systematic floor (§1.6, §3.3) dominates at any affordable N.

### 4.2 Affordable plan in `scripts/run_c01.sh full` (dry run by default)

| run | N gen | est. wall | N_sel | σ_k(MC) | per-bin MC err |
|---|---|---|---|---|---|
| `C01_sky_r2` (2.0 m) | 9 600 000 | 2.5 h | ~28 500 | 0.59 % | 27 % |
| `C01_sky_r3` (3.0 m) | 960 000 | 0.3 h | ~1 500 | 2.6 % | — |
| `C01_sky_r0p48` (0.479 m) | 2 400 000 | 0.8 h | ~125 500 | 0.28 % | 13 % |
| **total** | **12 960 000** | **3.6 h** (5.4 h at the ×1.6 margin) | ~1.55e5 | 0.28–0.59 % | |

Disk: ~0.3 GB measured scaling (the driver prints a conservative 1.4 GB
bound) plus ~0.4 GB of `tracks.npz` at the measured 182 B per ntuple row.  Seeds 20261206/1017,
20261207/1018, 20261208/1019.  The fit runs on the r = 2 m map (spec) with
the r = 3 m nested check, plus a separate fit of the tight-disk map as the
high-statistics cross-check.

**Recommendation.** The r = 2 m row is spec-literal but MC-limited
(27 % per bin).  Since the tight disk is validated (§3.4) and 13× cheaper per
track, spending the same 5.4 h at r = 0.479 m would give ~8.3e5 selected
tracks (σ_k(MC) = 0.11 %, 5 % per bin, so Δn resolved at 100×100 too).  Options for the PI:
(a) accept the spec-literal plan above (adequate for k, weak for Δn at
100×100); (b) spend the same wall time at r = 0.479 m and keep r = 2 m +
r = 3 m as 10 % cross-checks; (c) if the strict criterion is required, allow
a smoothing kernel on the simulated map (σ = 1–2 bins) or a coarser
production binning — both need PI approval because they add a method.

### 4.3 What k means downstream

k = 1.27 ± 0.03 means the measured open-sky rate with the `mip` selection is
27 % higher than Guan-flux × geometry × efficiency predicts, and the
simulated θ distribution is too wide by Δn = +3.6.  Applying k to E02
multiplies its raw-generator maps by 1.27 (and Δn enters as the sky-shape
nuisance); this assumes the flux normalisation is energy-independent, which
is exactly the C01 caveat (sky muons 1–4 GeV vs 10+ GeV under the hill).

## 5. Open issues and `[NEEDS INPUT]`

1. `[NEEDS INPUT]` roof slab material/thickness and the detector orientation
   on the open-sky roof (S4).  A slab would harden/narrow the spectrum and
   change k by more than the fit error; a tilt > 0.4° is excluded by the
   map mean, a slab is not.
2. `--sky` leaves ≈30 m of air inside the terrain mesh (≈1–2 % normalisation,
   `E02_implementation_notes.md` §(c)).  Removing it needs a
   `rock_material=vacuum` sky mode — a sim change, out of scope here.
3. The measured per-channel flag threshold is only bounded to 3.0–3.4 kADC
   (single-bar fraction 28–35 %); the sim's 10 % single-bar fraction is the
   largest unmatched element, but it changes the position, not the rate.
4. The fitting of Δn at 100×100 bins is MC-limited at the affordable N;
   smoothing would help but needs approval (§4.2).
5. The rate of the r = 3 m nested check is 1.18 ± 0.11 of r = 2 m; a
   higher-statistics check would need ~10⁶ events at r = 2 m vs 3 m.
6. The measured map's 7.9 ± 3.5 % azimuth dipole is unexplained (roof
   shadowing? bar-level efficiency?); it does not affect k at the 0.1 %
   level but should be watched when k is applied to E02 (same detector).


## 6. r1 fixes (Task 22, 2026-12-06)

No new Geant4 run was made (r1 §7: the decision needs none). Everything below is
recomputed from the existing pilots, from the measured file, and from four new
re-digitisation variants of the same pilot simulation output. Reproduce with

```bash
uv run python tools/analysis/digitise_reco.py runs/C01_pilot_<R>/sim/sky.root \
    --bars data/geometry/sw_stairs_15m_az61/detector_bars.csv \
    --flag-floor-adc 1056 [--edge-delete-single] [--gain-spread 0.068 \
    --pedestal-neighbour] -o runs/C01_pilot_<R>/digi_r1<variant>
uv run python tools/analysis/c01_edge_diag.py --sim base=<...> --sim r1edge=<...> -o runs/C01_edge_r1
uv run python tools/analysis/flux_calibration.py --sim runs/C01_pilot_r0p48/digi*/tracks.npz \
    --bin-n 20 --radius-max 0.7 -o runs/C01_fit_r1/<tag>
uv run python tools/analysis/calibrated_rate.py --under runs/E02_full_ref/digi/tracks.npz \
    --sky runs/C01_pilot_r2/digi/tracks.npz --t-max 0.3057 -o runs/C01_cal_sw_stairs
```

### 6.1 Detector geometry reconciliation (r1 §2.7, PROGRAM §1b.7)

**Verdict: no real geometric difference; the sim geometry is confirmed and no
config change is proposed.** Evidence, all from the measured file (14.6 M events):

| quantity | measured | simulation | geometric expectation |
|---|---|---|---|
| hit-position support, q0.001/q0.999 (all 4 layers) | 1.563 / 36.813 cm | cells 1.6 … 36.8 cm | 23 cells × 1.6 cm |
| acceptance edge, `txty` \|tx\| marginal (linear-aperture extrapolation) | **1.185 ± 0.132** | 1.104 ± 0.264 (base), 1.127 ± 0.245 (edge-fixed) | 36.8/31.5 = **1.168** |
| same, \|ty\| | 1.202 ± 0.135 | — | 1.168 |
| independent estimator `XY02m` (positions at 2 m ÷ 2 m) | 1.241 ± 0.146 | — | 1.168 |
| independent estimator `XY10m` (10 m) | 1.225 ± 0.125 | — | 1.168 |
| populated support (\|t\| where the map ends) | 0.975 | 1.075 | — |

**What each D means.**
* The per-axis acceptance is set by the *projection-pair separation*: tx is
  formed from the two X layers (z = 0 and 31.5 cm), so |tx| < W/31.5 = 1.17.
  That is what the measured map shows, by three independent estimators.
* The cafeteria's D = 38.9 cm is the **outer-plane gap**. Our outer bar-centre
  planes are 37.7 cm apart and the outer faces 39.4 cm apart, so 38.9 is either
  a different (CAD/envelope) definition of the same stack or 1.2 cm of extra
  spacing; in neither case can it be the X-pair separation, which is the
  quantity that sets the acceptance. Their W/D = 35.375/38.9 = 0.909 is
  therefore a *conservative per-axis cut*, not the physical edge: with the pair
  separation their own numbers give 35.375/31.5 = 1.123, and our W gives
  36.8/38.9 = 0.946. Nothing in the measured map ends at 0.91.
* Independent lever-arm test: the producer quantises the charge centroid on a
  **0.4 cm grid = pitch/4** (a 4-level sharing ratio; visible as a 0.4 cm comb
  in `Hit Position` and as a 0.0108 tangent comb in `txty`). The tangent comb
  period is 0.4/D → D = 37 ± 7 cm (limited by the 0.005 histogram resolution),
  inconclusive between 31.5 and 38.9; the edge test gives D = 36.8/1.185 =
  31.1 ± 3.5 cm, consistent with 31.5 and 2σ from 38.9.

Recorded as a *producer* difference, not geometry: the measured positions are
quantised at 0.4 cm (0.0127 in tan = 0.7°, well inside the 3° resolution, but it
puts ±10–20 % structure into 0.02-wide marginals — do not read those by eye).

### 6.2 Which measured selection effects are real (and repeatable in the sim)

* **The DAQ flag is a charge cut, not 3σ.** A per-channel floor of 1056 ADC
  above the 3σ threshold (= pedestal + 3.2 kADC, T03 §3) reproduces the measured
  per-layer multiplicity almost exactly: sim 1.83/1.86/1.82/1.74 vs measured
  1.80/1.85/1.78/1.72 (singles 0.22/0.20/0.22/0.26 vs 0.32/0.28/0.32/0.35).
  The `mip` sample is **unchanged** (2078 of 2078 tracks at r = 2 m, 7841 of
  7844 at the tight disk): this cut moves hits between angular bins, it does not
  change rates.
* **Edge bars 0/22** carry 0.78–0.81 (X layers) and 0.52–0.61 (Y layers) of the
  inner-bar yield — the documented single-bar deletion. In the sim, an edge-bar
  *single* hit occurs in 4.8 % of `mip` tracks at 3σ and **16.8 %** with the
  matched flag cut (the higher cut turns pairs into singles). Deleting them as
  the measured selection does removes 16.8 % of the tracks (7841 → 6502) and
  raises k by 20 % (§6.3). The deletion share vs |tan| is mild: 0.21 at
  |t| < 0.1, 0.15–0.17 for 0.3–0.8, 0.43 at 0.93.
* Gain spread 6.8 % + pedestal-neighbour selection (cafeteria §3.3–3.4) add back
  2 % of tracks (6625 of 6502) and change nothing else within the statistics.

### 6.3 Clean-region refit and the large-angle fall-off (r1 §2.1, §4)

`runs/C01_fit_r1/` — pilot `r0p48`, |tan| ≤ 0.6–0.7, Barlow–Beeston-lite:

| variant | k (20²) | k (50²) | k (100²) | Δn (20²/50²/100²) | χ²/ndf (20²/50²/100²) |
|---|---|---|---|---|---|
| baseline | 1.263 ± 0.016 | 1.274 ± 0.015 | 1.307 ± 0.014 | 3.14 / 3.08 / 3.32 | 1.19 / 1.23 / 1.31 |
| matched flag cut | 1.264 ± 0.016 | — | — | 3.21 | 1.08 |
| + edge deletion | 1.515 ± 0.021 | 1.557 ± 0.020 | 1.549 ± 0.018 | 3.51 / 3.18 / 3.98 | 1.40 / 1.53 / 1.24 |
| + gain & neighbour | 1.490 ± 0.021 | — | — | 3.36 | 1.25 |

* **k_clean = 1.28 ± 0.02 (stat) ± 0.02 (model spread)** for the *unmatched*
  selection, and **1.54 ± 0.02 ± 0.02** once the measured edge-bar/flag selection
  is applied to the simulation. The 20 % difference is the honest size of the
  selection systematic on k; both are sky-only numbers (1–4 GeV).
* **Δn = +3.1 … +4.0 and is *not* reduced by the fixes** (it grows slightly), so
  the shape parameter stays withheld from downstream use, as decided.
* Fall-off accounting: the data/sim |tx| ratio, normalised at |t| = 0.075, is
  1.00 / 0.96 (0.18) / 0.68 (0.47) / 0.57 (0.62) / 0.13 (0.97) for the baseline;
  with the full r1 fixes it changes by ≤ 0.05 at every |t| (0 % to −14 %
  "explained" between |t| = 0.47 and 0.88). **The 1.75 → 0.14 fall-off is not a
  measured-production edge/flag artefact.** The r1 hypothesis 1 explains the
  *normalisation* (k +20 %), not the shape; the residual is a flux-shape
  difference at 1–4 GeV (±10–15 % prior `[NEEDS INPUT]` for the >10 GeV
  normalisation) or an acceptance shape that is not the quadratic aperture.
  `χ²/ndf` stays 1.2–1.5 at 100², i.e. the one-parameter tilt is still
  misspecified; that is why Δn is withheld.

### 6.4 Calibrated-rate product for sw_stairs (PROGRAM §1b.1)

`tools/analysis/calibrated_rate.py` implements

  rate(d) = [n_sky,meas(d)/t_sky] · T_sim(d),  T_sim(d) = (n_under(d)/t_under) / (n_sky,sim(d)/t_sky,sim)

on the E02 3° grid (37 × 37 bins, tan θ = 0 at a bin centre), with errors from
200 Poisson replicas of all three count maps; bins without simulated sky counts
are masked (`nan`), never zero.

Applied to `sw_stairs` with `runs/E02_full_ref` (3.2 M events, T = 75 570.7 s,
11 256 `mip` tracks, E_min 7.45 GeV, disk 2 m, θ ≤ 17°) and the C01 r = 2 m sky
pilot (2078 `mip` tracks, T = 325.5 s, E_min 0.2 GeV, disk 2 m — same disk, so
the two maps share their acceptance):

| quantity (|tan| ≤ 0.3057, 109 bins = 46 % of the measured sky rate) | value |
|---|---|
| calibrated expected rate | **0.2626 ± 0.0218 Hz** (stat, replicas) |
| raw Guan rate (same bins) | 0.1327 Hz |
| calibrated / raw | **1.98** |
| T_sim per bin | median 0.055 (0.011 – 0.44) |
| per-bin calibrated/raw map | median 1.57, 0.81 – 11 (tail = 1-count sky bins) |
| per-bin error budget | measured 0.04 %/bin, station 1 %/bin, **sky 38 %/bin** (765 tracks in 109 bins) |

The per-bin ratio map is *identical* to the sky data/sim ratio per bin
(calibrated/raw = [n_meas/t_sky] / [n_sky,sim/t_sky,sim]); the station map cancels
exactly. That is the reframed product: the measured sky fixes the scale and the
shape locally, the simulation supplies only the transmission.

**Sensitivity to the edge mismatch (explicit).** Re-digitising *both* simulated
maps with the r1 fixes (`--under-variant digi_under_r1full`,
`--sky-variant digi_r1full`): the sky map loses 14.9 % of its counts
(×0.851) and the station map 14.5 % (×0.855); the *integrated transmission*
changes by **+0.5 %** (0.855/0.851) and the calibrated total by **+2.8 %**
(0.2700 Hz; per-bin T median change +3.4 %). Applying the fix to one side only
(the failure mode) moves T by −14 % and the calibrated total to 0.2225 Hz
(−15.3 %). The ratio *to raw Guan* moves to 2.41 because raw itself loses the
15 % — which is exactly why the product is quoted as a calibrated rate, not as a
correction factor on the raw atlas. **The acceptance error cancels to 0.5 % when
the identical digitiser/selection is used on both simulated maps, and does not
cancel at all otherwise.**

### 6.5 Proposed spec amendment (PI edits the spec; not edited here)

Replace the unaffordable sizing rule (`C01_flux_calibration.md` §Simulation:
"MC statistical error per used bin ≤ ½ the data error", which needs 5.8e7 selected
tracks ≈ 380 h) by a rule written for the product that C01 now delivers:

> **N (sky map).** The simulated sky map must reach **≥ 100 selected tracks in
> every 3° bin used by the transmission ratio** (≤ 10 % MC per bin), i.e.
> ≥ 5.6e4 selected tracks inside |tan| ≤ 0.7 (561 bins), ≥ 9.3e4 for |tan| ≤ 0.9
> (933 bins). The measured map is never limiting (0.04 %/bin).

**Rebalanced full run (not launched):**

| run | N gen | N sel | per-bin MC (|t|≤0.7) | wall @8 thr | disk |
|---|---|---|---|---|---|
| `C01_sky_r0p48` (0.479 m, tight disk) | 2.4e6 | ~1.25e5 | **7 %** | 0.8 h | ~0.3 GB |
| `C01_sky_r3` (3.0 m, 10 % nested check) | 2.4e5 | ~3.7e2 | — | 0.1 h | ~0.03 GB |
| total | 2.64e6 | 1.25e5 | | **~0.9 h** (×1.6 margin: 1.4 h) | ~0.35 GB |

Fits the ≤ 8 h / ≤ 5 GB envelope with a factor 5 of headroom. The tight disk is
justified (§3.4: rate ratio r0.48/r2 = 1.012 ± 0.025, no truncation; r1 §5
agrees). If the 3° map is required out to |tan| < 1.0 (1125 bins): 4.3e6
generated, 1.5 h. Two further amendments to the same spec: §Fit "used bins =
|tan| ≤ 0.6–0.7" (not 1.10) and Δn explicitly *not* delivered until the shape
mechanism is resolved; the > 10 GeV normalisation enters downstream as a
±10–15 % nuisance prior.

### 6.6 Files, tests, scope

* `tools/analysis/calibrated_rate.py` (new) — `transmission`, `calibrated_rate`,
  `totals`, `analytic_error`, `e02_edges`; `tests/test_calibrated_rate.py`
  (9 tests: identity, scaling, exposure, masks, station-independence of the
  ratio, replica vs analytic error, total-error quadrature, region mask).
* `tools/analysis/c01_edge_diag.py` (new) — measured-only diagnostic and the
  variant comparison; writes `runs/C01_edge_r1/edge_diag_*.json` + PNG.
* `tools/analysis/digitisation.py` — four **opt-in** options
  (`flag_floor_adc`, `gain_spread`, `pedestal_neighbour`, `edge_delete_single`);
  defaults reproduce the previous output bit-for-bit (tested).
  `digitise_reco.py` gained the matching CLI flags and records them in
  `summary["inputs"]`. `tests/test_digitisation.py`: 6 new tests (defaults
  unchanged, flag floor, edge deletion of bar 0/22 vs interior bars, gain spread
  and its seeding, pedestal neighbour and its adjacency restriction).
  **90/90 tests pass.**
* Artefacts: `runs/C01_pilot_{r2,r0p48}/digi_r1{flag,edge,full}/`,
  `runs/C01_fit_r1/`, `runs/C01_edge_r1/`,
  `runs/C01_cal_sw_stairs/{digi_under_r1edge,digi_under_r1full,calibrated_sw_stairs*}`
  (incl. the `_mismatch` run). All under `runs/C01_*`; `runs/E02_*`, `sim/`,
  `configs/`, the specs and the state files were not modified.
* `[NEEDS INPUT]` Guan-2015 vs measurements above 10 GeV (the ±10–15 % prior);
  e±/μ at 0.2–4 GeV for the soft-fraction bound (r1 §7.3).

# C01 — task 23: the slope-scale hypothesis (H*)

Question (PI): are the DAQ tangents computed with a different lever arm than the
simulation geometry — `t_meas = (Z_x/L)·t_true` with `Z_x = 31.5 cm` (the X-layer
pair) and `L ≠ 31.5`? That would compress the measured angular map by
`s = Z_x/L` and explain the zenith excess (`~1/s²`), the large-|tan| deficit and
`Δn ≈ +3.5` in one stroke. No Geant4 was run; everything below uses the existing
pilots, the measured file and the E02 station map. Reproduce with

```bash
uv run python runs/C01_slope/slope_checks.py                     # margins/edge/comb (25 s)
uv run python runs/C01_slope/make_profiles.py                    # radial profiles
uv run python tools/analysis/flux_calibration.py \
    --sim runs/C01_pilot_r0p48/digi_r1full/tracks.npz \
    --bin-n 50 --radius-max 0.70 --fit-slope -o runs/C01_slope/fit_clean50_matched
uv run python tools/analysis/flux_calibration.py \
    --sim runs/C01_pilot_r0p48/digi_r1full/tracks.npz \
    --bin-n 50 --radius-max 0.70 --fit-slope \
    --calibrated-rate-under runs/E02_full_ref/digi/tracks.npz \
    --calibrated-rate-sky runs/C01_pilot_r2/digi/tracks.npz \
    --calibrated-rate-s 1.0 0.86 -o runs/C01_slope/fit_clean50_matched
uv run pytest tests/test_flux_calibration_slope.py      # 7 tests; 97/97 suite
```

## 7.1 The scale from the shape alone (model-free, binning-free)

The measured tangents are compressed: the whole measured radial distribution is
the simulated one dilated by a constant factor, with no residual trend.

| handle | value | note |
|---|---|---|
| radial dilation `s(q) = R_meas(q)/R_sim(q)`, q = 0.3 … 0.99 | **0.857 → 0.896, median 0.864 ± 0.014** | matches a pure dilation to 5 % over the whole range: the data are the sim compressed, with no tilt needed |
| per-axis width ratio `sd(meas)/sd(sim)` | tx **0.853**, ty **0.883** | `sd` from the full signed marginal (0.2847 vs 0.3339 / 0.2864 vs 0.3242) |
| populated support `max(|t|)` | meas **0.958 / 0.953**, sim 1.037 / 1.042, geometric 1.14 | ratio 0.84 against the geometric edge, 0.92 against the MC-populated one |
| binned fit, `Δn = 0` (below) | **s_x = 0.84–0.90, s_y = 0.84–0.91** | over binning, region and selection |

**Why the dilation is not a fit artefact.** `P_data(r > R) = P_sim(r > R/s)` with
`R = 0.3, 0.5, 0.7, 0.9, 0.99` quantiles gives 0.857 / 0.851 / 0.862 / 0.866 /
0.896 — one number over two decades of count rate, including the edge region.
Nothing in the flux model can do that by accident; a tilt cannot (it is a shape
family, not a scale).

**The gap in the map is closed by the dilation, and the corner is suppressed.**
The measured map has 23 events with both `|tx|,|ty| ∈ [0.9,1.0)`, 355 at
`[0.8,0.9)`, 2965 at `[0.7,0.8)`, 219 808 at `[0.3,0.4)` — the support edge is an
aperture-like edge, not a rectangular software cut with an undiminished corner.

**The quantisation comb does not measure the lever arm (this corrects §6.1).**
The tangent comb at the 0.005 histogram binning sits at 2.15 bins/period, i.e. at
the Nyquist mirror: the data give period 0.00926 (tx) and 0.01081 (ty) — the
mirror pair `f ↔ 1/Δ − f` of one physical period. For the documented 0.4 cm
centroid grid that is `L = 0.4/p = 37–43 cm`, and `L = 31.5` (p = 0.0127) is
disfavoured — **but** the same estimator applied to the simulation (whose lever
arm *is* 31.5) returns the same 0.0094/0.0106 cluster. The estimator is therefore
measuring its own model noise, not the comb, and the task-22 value
"`D = 37 ± 7 cm` from the comb" is not supported. The comb is inconclusive and is
not used in the verdict.

## 7.2 The binned fit with `(k, s_x, s_y)`

Additive option `--fit-slope` (defaults unchanged; `s = 1` reproduces the
standard fit). The simulated tracks are re-binned at `(s_x t_x, s_y t_y)` at every
likelihood evaluation, with a cloud-in-cell deposit so that the map is a smooth
function of `s` (a plain histogram is a step function of `s` and stalls every
numerical gradient). Bins that the scaled template cannot reach are treated as
`0.5 ± 0.7` simulated tracks with a *fixed* mask, so the optimiser cannot lower
the likelihood by shrinking the template support.

Matched selection (r1 `flag + edge + gain`), clean region `|t| ≤ 0.70`,
50 × 50 bins, 248 used bins (`fit_clean50_matched/fit.json`):

| fit | parameter | k | Δn | χ²/ndf |
|---|---|---|---|---|
| task 22 (no s) | — | 1.5159 ± 0.0191 | **+3.14 ± 0.23** | 330.0/244 = **1.35** |
| `Δn = 0` | s_x, s_y free | **0.8435 ± 0.0171 / 0.8753 ± 0.0084** | 1.4494 ± 0.0181 | 166.3/243 = **0.68** |
| `Δn` free, s = 0.86 | — | 1.4477 ± 0.0175 | **+0.44 ± 0.22** | 176.5/244 = 0.72 |
| `Δn` free, s free | 0.966 ± 0.014 / 0.996 ± 0.012 | 1.4676 | +3.20 ± 0.29 | 139.9/242 = 0.58 |

Ridge (`s` fixed, `k, Δn` fitted — the honest statement of what the map alone
can say):

| s | 0.80 | 0.85 | 0.90 | 0.95 | 1.00 |
|---|---|---|---|---|---|
| Δn | −1.52 ± 0.23 | +0.14 ± 0.22 | +1.53 ± 0.22 | +2.62 ± 0.22 | +3.51 ± 0.22 |
| χ²/ndf | 0.72 | 0.73 | 0.65 | 0.60 | 0.59 |

**`s` and `Δn` are degenerate on the shape** (`Δχ² < 3` along the whole ridge):
both narrow the map. The two-parameter fit therefore slides to `s ≈ 1,
Δn ≈ +3.2` and cannot, by itself, choose between "compressed with no tilt" and
"uncompressed with a +3.3 tilt". The tie is broken by the model-free handles of
§7.1, which are not shape-family-limited: they give `s = 0.86 ± 0.02`, and at that
scale the tilt is **`Δn = +0.44 ± 0.22`, i.e. gone** (it was +3.14 ± 0.23).

Cross-checks (same 50-bin binning):

| configuration | no s | `Δn = 0`, s free |
|---|---|---|
| clean, unmatched (`digi`) | k = 1.274 ± 0.015, Δn = +3.08, 1.23 | s = 0.866 / 0.843, k = 1.229, **0.63** |
| full acceptance `|t| ≤ 1.05`, matched | k = 1.510, Δn = +3.89, 1.32 | s = 0.896 / 0.909, k = 1.442, **0.65** |
| clean, matched, 100 × 100 | k = 1.530, Δn = +3.86, 1.26 | s = 0.85–1.00 (flat), **0.74–0.80** |

`k` does **not** move (1.52 → 1.45, −4 %): a tangent dilation conserves counts, so
it cannot produce the 27–50 % normalisation excess. **H\* explains the shape (the
`Δn` tilt), not the normalisation.**

Profile after the fit (`runs/C01_slope/profiles.json`, `|t|` in 0.05 bins,
data/model):

| \|t\| | 0.48 | 0.53 | 0.58 | 0.63 | 0.68 | 0.73 | 0.78 | 0.83 | 0.88 | 0.93 | 0.98 | 1.02 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| task 22 (no s) | 1.00 | 1.00 | 0.93 | 1.03 | 0.95 | 0.78 | 1.00 | 0.85 | 0.75 | 0.61 | 0.75 | 0.62 |
| s = 0.86, Δn free | 1.00 | 1.07 | 1.03 | 0.97 | 1.05 | 1.17 | 1.16 | 1.53 | 1.47 | 0.84 | 0.73 | 0.24 |

flat to ±5 % inside `|t| ≤ 0.68` (where the task-22 fit already fell to 0.75–0.85),
then a rise at 0.83–0.88 and a collapse beyond 1.0. The rise is a **pilot MC
artefact**: with 6 625 selected tracks the simulated tail is populated only to
`|t| = 1.04`, so compressing it by 0.86 puts the model edge at 0.89 instead of the
data's 0.96. The full run (1.25e5 tracks) is needed to fit the edge in the map;
it does not affect the `|t| ≤ 0.7` conclusion.

## 7.3 The acceptance edge in tan

The cafeteria form `(W − D|t|)` times a free smooth flux (`exp` of a quadratic in
`t`), convolved with a Gaussian resolution (`sigma` free), fitted to the measured
and simulated `|tx|,|ty|` marginals over `|t| ∈ [0.75, 1.12]`:

| | \|tx\| `t_e` | \|ty\| `t_e` | χ²/dof |
|---|---|---|---|
| measured | 0.963 ± 0.020 | 0.959 ± 0.023 | **9 464 / 68** |
| simulation (control) | 0.971 ± 0.033 | 0.79 ± huge | 33 / 68 |

**The fit fails for the data** (χ²/dof ≈ 140 per bin, and `sigma` runs to its
lower bound): near the edge the measured marginal is *flat* (a factor 1.4 from
0.88 to 0.955) and then stops, whereas the linear aperture requires it to fall by
a factor ≈ 8 over the same stretch. The map's edge is therefore not
aperture-shaped in the marginal; the fit returns the support edge because that is
where the model is forced to vanish. The reliable statement is the **support
edge**, which is sharp in both axes: **`|t|_max = 0.958 ± 0.005` (tx),
`0.953` (ty)**, versus 1.14 in the simulation geometry.

Consequences for the two reference values:

* **0.909 (cafeteria W/D)**: too small — the map is populated well beyond it
  (5 264 + 850 events in the 0.90–1.00 band, 23 in the `[0.9,1.0)²` corner).
  This confirms §6.1: their W/D is a conservative per-axis cut, not the edge.
* **1.168 (our 36.8/31.5)**: excluded — 7 (tx) / 8 (ty) events in 14.6 M lie
  beyond `|t| = 1.0`.
* The map's own edge, 0.958, is where H\* puts it: `0.81–0.86 × 1.14 = 0.92–0.98`.

**Why the task-22 estimate `1.185 ± 0.132` does not discriminate.** It is a
straight-line extrapolation of the marginal over `[0.55, 0.85]`. That window is
far from the edge and the marginal there is not linear (it is the flux fall-off),
so the zero crossing measures the *curvature of the flux*, not the acceptance.
Shifting the window by ±0.1 moves it by ±0.12:

| window | 0.45–0.75 | 0.55–0.85 | 0.65–0.95 | 0.70–1.00 |
|---|---|---|---|---|
| data | 1.293 ± 0.238 | 1.185 ± 0.131 | 1.147 ± 0.257 | 1.088 ± 0.281 |
| sim (true edge 1.14) | 1.247 ± 0.281 | 1.067 ± 0.391 | 1.007 ± 0.587 | 1.069 ± 0.432 |

The model error (±0.12) is as large as the statistical error (±0.13) and the
estimator is biased low by 0.07 on a map whose edge it should return exactly. It
is consistent with 0.95 at 1.7σ and with 1.168 at 0.1σ: **no discrimination**, as
the notes suspected. It should not be quoted as an acceptance edge.

## 7.4 The per-layer position maps (do they measure the lever arm?)

`XYTop`, `XYBot`, `XYV`, `XY01m…XY10m` and `Hit Position cm Layer0..3` are all
*position* maps; the file contains no event-level top/bottom pair, so the joint
distribution needed to form `Δx/t` per event does not exist. Their statistics:

| map | mean (cm) | sd (cm) |
|---|---|---|
| XYTop x / y | 19.15 / 19.22 | 10.47 / 9.94 |
| XYBot x / y | 19.40 / 19.14 | 9.89 / 10.36 |
| XYV x / y | 19.19 / 19.20 | 10.62 / 10.63 |
| per-layer hit positions | 1.56 … 36.81 (q0.001/q0.999) | 10.3 |

Every one is the **aperture** distribution (`35.2/√12 = 10.2 cm`): a hit in any
plane is inside the bar array, so the angular spread does not appear in a
position *variance* and the variance-difference test is null (`var_top −
var_bot = 12 cm²`, consistent with zero). `XYTop/XYBot` extend to 59/74 cm because
they are extrapolated beyond the array, so their supports are not aperture edges
either. **Conclusion: the position maps cannot separate `Δx/31.5` from
`Δx/38.9`; the only position-based handle that could (the quantisation comb) is
Nyquist-limited at this binning (§7.1).**

One latent defect found on the way (not fixed here, defaults unchanged):
`tan_map` returns `[tx, ty]` while `geometry_grid` returns `[ty, tx]`, so the
existing fitter multiplies the simulated map by a transposed geometry grid. The
radius (`cos θ`) and hence `k` are unaffected at the 0.1 % level, but the azimuth
harmonics are fitted at `φ → 90° − φ` (the §3.2 dipole direction is wrong), and
`Δn` moves by 0.16 (3.14 with the transposed pairing, 3.30 with the correct one).
Recommended as a separate, tested change.

## 7.5 Verdict and the recalibrated rate

**H\* confirmed, with `s = 0.86 ± 0.02` (not 0.81), i.e. a lever arm of
`L = 31.5/0.86 = 36.6 ± 0.9 cm` — 37.7 cm (our outer bar-centre planes) and
38.9 cm (the cafeteria D) are both compatible, 31.5 cm is excluded.** The measured
tangents are a compressed copy of the true ones; the compression is what the
`Δn = +3.1…+3.9` tilt was absorbing, and after it `Δn = +0.44 ± 0.22`. The
normalisation is *not* explained: `k = 1.45 ± 0.02` (matched) / `1.23 ± 0.01`
(unmatched) remains.

Calibrated `sw_stairs` rate, measured tangents mapped to true directions
(`recompute_calibrated_rate`; true region `|t| ≤ 0.3057`, same sim maps, same
selection):

| s | calibrated rate | per-bin coverage | measured counts in the region |
|---|---|---|---|
| 1.00 (r1 value) | **0.2626 ± 0.0218 Hz** | 109 bins | 6.77 M |
| 0.86 (this work) | **0.2172 ± 0.0177 Hz** (−17 %) | 109 bins | 5.51 M |
| 0.90 | 0.2287 ± 0.0188 Hz (−13 %) | 109 bins | 5.81 M |

The drop has two parts: the measured sky rate *inside the station's true
angular region* is 19 % lower than the r1 sum (which mixed in measured bins whose
true directions reached 0.36), and the transmission is evaluated at the correct
(larger) true angle. Applying `s` to one side only (scaling the station map and
not the sky map, or the reverse) is the failure mode and must not be done.

**What this changes downstream.** Any use of the measured tangent scale against
the simulation (E02/E04 sky-to-station ratios, opacities built from the measured
map) must apply `s`; the r1 numbers were computed in inconsistent coordinates. The
magnitude (17 % on the calibrated rate) is larger than the r1 systematic budget
on that product. The full-run plan (§6.5) is unchanged in size, but the slope must
be in the reported products, and the 100×100 fits need the MC tail out to
`|t| = 1.2` to fit the edge in the map rather than at the support.

Files: `tools/analysis/flux_calibration.py` (`slope_map`, `fit_map_slope`,
`nll_from_mu`, `run_fit_slope`, `recompute_calibrated_rate`, `radial_ratio`,
`make_slope_figure`, `--fit-slope` / `--slope-x` / `--slope-y` / `--slope-ridge`
/ `--calibrated-rate-*`; defaults unchanged); `tests/test_flux_calibration_slope.py`
(7 tests); `runs/C01_slope/{slope_checks.py, make_profiles.py, slope_checks.json,
profiles.json, fit_clean50_matched, fit_clean50_unmatched, fit_full50_matched}`.
No Geant4 run; 8 threads not used; `runs/E02_*`, `sim/`, `configs/` untouched.

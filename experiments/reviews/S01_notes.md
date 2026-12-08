# S01 — Geant4-derived surrogate forward model

Implementation, validation steps 1–2 and the step-3 preparation. Task 25,
2026-12-06. **No Geant4 was run.** `runs/E02_*` was read only, `sim/` and the
specs were not edited, and nothing was committed.

Deliverables:

* `tools/surrogate/` — `geometry.py` (stations, aperture sub-rays, mesh
  opacity, box chords, cover check), `survival.py` (S(X) fit), `kernel.py`
  (K), `model.py` (null rate, void ratio, template), `validate.py` (steps 1–2
  driver), `__init__.py`
* `tests/test_surrogate.py` — 12 tests (geometry identities, a zero-size void,
  the vertical chord, a monotone S, kernel conservation, the speed target).
* `runs/S01_validation/` — `validation.json`, `templates_and_maps.npz`,
  `station_E02.npz` (cached aperture rays).
* `reports/figures/S01_{SX,null_closure,amplitude,templates}.png`
* `experiments/configs/S01_geom_{L4.0,L3.0,chimney_1x1x6}.cfg`,
  `scripts/run_s01.sh` (dry run by default; **not launched**).
* records `S01_surrogate_fit`, `S01_validation` in `results.jsonl`.

## 1. The model as implemented

For a station (origin, azimuth, optional tilt) and an odd tan grid:

```
r0_i(true)       = Phi_i * A_i * S(X_i)
mu_i(reco, void) = sum_j K_ij r0_j [ <S(X-dX)/S(X)>_j - 1 ]
```

* `Phi_i`: Guan flux in the bin, `I(theta) dOmega`, `E_min = 7.4499 GeV`
  (the E02 generator cut); `A_i`: straight-line four-layer acceptance
  `(W-|tx|D)(H-|ty|D) cos theta` with `W,H,D = 0.384, 0.400, 0.377 m`.
* `X_i`: rock opacity from the two tessellated meshes, exact triangle
  intersections, `inside(terrain) - inside(tunnel)` times 2.3 g/cm3.
* Aperture (cafeteria METHOD §6): `n_ap x n_ap = 16` parallel sub-rays over
  `W' = W - D|t'|` (and the same in y).  The void chord is additionally
  sampled over `4 x 4` sub-directions inside each angular bin and the
  **survival ratio is averaged over the sub-rays**, not the chord.
* `S(X)`: a monotone log-S fit to the E02 null survival table (quadratic in
  `log X` when its derivative stays negative), with a `cos theta` efficiency
  term available (off in the production fit, because it did not transfer from
  the null's theta range to the reference).  CSDA x k is the comparison.
* `K`: the empirical 2-D distribution of `(reco - truth)` slopes from the
  3e6 null, binned at the station's bin width (so the bin average is already
  in the kernel) and selected by the source-bin zenith-angle group.  The
  `sigma(X)` slope and a core+tail parametrisation are reported as
  diagnostics; the slope is negligible (`dsigma/dX = 5.5e-6` per m.w.e.).

Conventions, frames and the E02 station reproduce `void_detection` and the
E06 ray tracer exactly (vertical rock 28.7678 m; mesh and
`pathlength.npz` agree to 0.3 %).

## 2. Fitted ingredients

| quantity | value |
|---|---|
| S(X) fit | quadratic, `x0 = 71.86`, `a,b,c = -1.023, -1.490, 0.668` |
| S fitted range | 59–111 m.w.e.; S(60), S(66), S(80), S(100) = 0.481, 0.410, 0.309, 0.236 |
| CSDA comparison | one `k = 1.050`, chi2/dof 7.0 (the null bins scatter) |
| null-bin effective log error | 0.56 (median relative error 0.21, over-dispersed by 2.6) |
| K events | 5968 MIP tracks from the two E02 null ntuples |
| K width | `sigma_2d = 0.0410 tan = 2.35 deg`; `dsigma/dX = 5.5e-6` per m.w.e. |
| K tail diagnostic | 0.75 % at `sigma = 1.0 tan` (the applied kernel is the empirical histogram, not this fit) |

The large effective S error is important: the 5x10 deg null bins at counts
>= 5 have 20–50 % Poisson errors, so the *shape* of S is mostly the CSDA
shape and the null only calibrates its normalisation to ~8 %.

## 3. Validation step 1 — null closure

`r0` from ray-traced X, S and K, compared with the Geant4 reco map bin by bin
(3 deg grid, `predicted counts >= 5`; the model is truncated at the
generator's true-direction cut before K).

| sample | bins | chi2/dof | p | meas/pred | after one norm | by-theta residual |
|---|---|---|---|---|---|---|
| 3e6 null (theta<38) | 393 | **1.12** | **0.048** | **1.008** | 1.12, p=0.058 | -4.0 % … +4.3 % |
| E02 reference (theta<15) | 89 | 2.12 | 4e-9 | 0.932 | 1.75, p<1e-10 | -2.1 % … -16 % |

K-only closure (measured truth map -> K -> compare with the measured reco
map) isolates the kernel: null **chi2/dof 0.98, p = 0.62**; reference
**1.43, p = 0.005**.

Reading:

* On the 3e6 null the full surrogate closes: p = 0.048 (> 0.01), total
  normalisation 0.8 % low, K-only p = 0.62.  The by-theta residual is
  -4.0 % (0–5 deg) to +4.3 % (14–17 deg), so the spec's "no structured
  residual > 2 %" sub-clause is **not** met.
* The high-statistics E02 reference fails the per-bin chi2.  K-only is close
  to acceptable (p = 0.005), so the residual is *not* a template-shape/K
  problem: it is a smooth, theta-dependent acceptance/normalisation (7 %
  total, growing to ~16 % in the 14–15 deg bins).  The contiguous-area
  acceptance misses the detector's bar-pattern response, and the null and the
  reference differ by ~7 % at 10–15 deg although they are the same physics
  (the two generators differ only in `theta_max`; a generator normalisation
  systematic is possible).  This is a normalisation nuisance, to be carried
  as such (PROGRAM §1.4), not a failure of the void templates.

**Step 1 verdict: partial pass.**  The 3e6 null passes the chi2 and
normalisation criteria; the stricter structured-residual clause and the
reference per-bin chi2 fail for a smooth acceptance/normalisation reason.

## 4. Validation step 2 — combined amplitude over the six E02 sizes

The measured paired `Delta r` maps (`void - reference` over the same event
prefix) are compared with the surrogate templates.  One common amplitude `a`
is fitted over all six sizes with the **exact event-level flip covariance**:
a move `a -> b` contributes `-1` to its source bin and `+1` to its
destination, so the covariance has the negative off-diagonal that a
diagonal "flip count" variance misses.  The covariance is built from the
flip list, `C = V V^T / T^2`, and the fit uses its pseudo-inverse on the
support (rank ~90–160 of 373–586 bins).

| L [m] | flips (vanish/appear/move) | a (map GLS) | chi2/ndof | 3x3 z |
|---|---|---|---|---|
| 2.0 | 412 (106/139/167) | 1.56 +- 0.62 | 90/92 | +0.58 |
| 1.5 | 340 (72/85/183) | 1.20 +- 0.84 | 97/101 | -0.19 |
| 1.0 | 292 (41/51/200) | 3.30 +- 2.14 | 118/109 | +1.02 |
| 0.7 | 296 (30/31/235) | -0.18 +- 2.66 | 127/123 | -0.56 |
| 0.5 | 324 (18/17/289) | 1.18 +- 2.96 | 94/126 | -0.39 |
| 0.3 | 572 (15/15/542) | 1.10 +- 4.76 | 157/156 | -0.28 |

**Joint (move-corrected map GLS): `a = 1.46 +- 0.47`.**  Window cross-checks
with the window-crossing flip error: 3x3 `1.22 +- 0.59`, 5x5 `1.41 +- 0.52`.
All agree; the map GLS is the most sensitive.

Reading:

* `a = 1` is inside 1 sigma (`|a-1|/sigma = 0.99`).  There is **no resolved
  amplitude bias**.
* The per-size map chi2/dof is 0.75–1.08: the **template shape** is
  consistent with the paired data at every size, including the smallest
  voids (where the template is tiny and the fit is noise-dominated).
* `sigma_a = 0.47` does **not** reach the spec's `sigma_a <= 0.25`.  This is
  a statistics limit, not a model failure: the L = 2 m 3x3 window alone has
  a 54 % flip error at its E02 exposure, and the smaller sizes add almost
  nothing.  Reaching 0.25 needs about 5x the E02 information at L = 2–1.5 m.

**Step 2 verdict: partial pass.**  Amplitude consistent with unity and shape
validated; the precision target is not met.  Carry a template scale
systematic of **+-0.47** (the joint fit; `+-0.52` with the 5x5 window) until
the step-3 anchors reduce it.

## 5. Speed

| case | time |
|---|---|
| one (void, station) template, station map cached | **0.05–0.14 s** (load) |
| cold: 225-bin window ray-traced, then template | ~1.8 s (1.64 s derived rays) |
| full 37x37 station opacity map (nominal load) | ~10 s |

The <= 1 s target holds for the E03 dense grid (one station, map cached) and
for E06/E09 once each station's map is built (budget ~10 s per station).

## 6. Validation step 3 — prepared, not launched

`scripts/run_s01.sh` (dry run by default; `S01_ALLOW_LAUNCH=1` to launch).
All runs are at the E02 centre, yaw 61 deg, `theta <= 17`, disk r = 2 m,
vacuum outside, seeds `12345 67890`, so every void run is an event prefix of
the reference.

| run | N | wall (32 thr) |
|---|---|---|
| `S01_ref` (new reference) | 4.5e6 | |
| `S01_void_L4.0` | 3.5e6 | |
| `S01_void_L3.0` | 4.5e6 | |
| `S01_void_chimney_1x1x6` | 3.0e6 | **blocked** |
| total | 15.5e6 | **17.5 h** (35 h at 16 threads), 0.85 GB |

**N sizing.**  From the measured E02 flip noise: the L = 2 m 3x3 relative
error is 0.542 at `N = 6e5`, so 15 % needs `6e5 (0.542/0.15)^2 = 7.8e6` at
the L = 2 m amplitude `A(2) = S(X-4.6)/S(X)-1 = 0.112`.  Scaling by the
measured amplitude, `N(L) = 7.8e6 A(2)/A(L)`: `A(3) = 0.203` -> 4.3e6,
`A(4) = 0.267` -> 3.3e6.  The chimney (1 m footprint, 6 m chord) has the
move noise of a 1 m void scaled by `A(6)/A(1) = 0.438/0.056` -> 3.0e6.

**Reference reuse.**  `E02_full_ref` has 3.2e6 events; the L = 3 m run needs
4.5e6, so it is **not long enough**.  The new `S01_ref` uses the same config
and seeds as `E02_full_ref`, so `E02_full_ref` is a prefix of `S01_ref`.

**Cover checks** (`tools/surrogate.geometry.cover_check` on the LiDAR
meshes; all >= 1 m):

| void | rock above [m] | rock below (above tunnel ceiling) [m] |
|---|---|---|
| 4 m cube | 12.39 | 10.67 |
| 3 m cube | 13.26 | 11.17 |
| 1x1x6 chimney | 12.48 | 9.87 |

**Configs.**  `experiments/configs/S01_geom_L4.0.cfg`,
`S01_geom_L3.0.cfg`, `S01_geom_chimney_1x1x6.cfg` are full copies of
`E02_geom_void.cfg` with only the void keys changed.

**Blocker.**  The committed sim builds the void as `G4Box(L/2,L/2,L/2)` from
the scalar `void_size_m` and the CLI only exposes `--void-size`.  A 1x1x6 m
box is therefore not runnable; the chimney cfg records `void_size_xyz_m =
1 1 6` and deliberately omits `void_size_m`, so the current sim fails on the
missing key instead of silently building a 1 m cube.  The driver refuses or
skips that run until a reviewed sim change (three half sizes in
`DetectorConstruction.cc` and the corner cover check over them) exists.  The
two cubes need no sim change.

## 7. Tests

`uv run python -m pytest tests/test_surrogate.py -q` — 12 tests.  Covered:
mesh ray lengths in a synthetic box (vertical and 45 deg), the station
inverse transform, the aperture shear `W' = W - D|t|`, the vertical chord =
box side and the chimney chord = 6 m, a zero-size void (zero chord, exactly
zero template), a missed void, a monotone S and S(X)/CSDA, the zero-dX ratio
and the extrapolation badge, kernel conservation, the E02 cover check, and
the warm-template speed target (< 1 s).

## 8. Issues / risks

1. **Reference per-bin closure fails** (chi2/dof 2.12, p ~ 1e-10).  K-only
   is p = 0.005, so the kernel shape is close; the failure is a smooth
   theta-dependent acceptance/normalisation: the contiguous-area acceptance
   misses the bar pattern, and the null and reference differ by ~7 % at
   10–15 deg.  Treat the rate normalisation as a nuisance (±7 %, correlated
   in theta); do not use the surrogate for a blind absolute-rate claim.
2. **`sigma_a = 0.47 > 0.25`.**  E02 cannot reach the precision target;
   step 3 is the fix if its N scaling holds.  Until then, the template
   amplitude carries a ±0.47 (5x5: ±0.52) scale systematic.
3. **Structured residual > 2 %** (4.3 % in the null theta strata).  The
   spec's stricter sub-clause is not met.
4. **S(X) is weakly constrained** (effective log error 0.56; CSDA chi2/dof
   7.0).  The fit is essentially the CSDA shape with an 8 % normalisation
   adjustment; the *local slope* that sets the void amplitude is the CSDA
   one.  A measured `a = 1.46` could be a real ~1.5x CSDA underprediction of
   the local survival ratio or a 1-sigma fluctuation.  Step 3's larger
   `Delta X` (L = 3–4 m) will separate these.
5. **Correlated sizes.**  The six fits share the reference and the void
   flip sets are nested, so the quoted `sigma_a` (which treats sizes as
   independent) is a lower bound.
6. **Chimney blocked** by the cube-only sim; needs a reviewed sim change
   before launch.
7. **Generator normalisation.**  The 3e6 null and the E02 reference disagree
   by ~7 % at 10–15 deg after the same flux/acceptance model; this is not
   explained by the kernel and may be the `theta_max` generator
   normalisation.  Resolve with C01 or an E03 nested-window check.
8. **Cold station cost.**  A new station's 225-bin window costs 1.6 s of ray
   tracing; a full 37x37 map ~10 s (nominal).  Cache station maps for E03;
   budget ~10 s per new station in E06/E09.

## 9. Records

`S01_surrogate_fit` and `S01_validation` in `experiments/results.jsonl`,
written idempotently by `tools/surrogate/validate.py`.  The frozen numbers
above are the ones in `runs/S01_validation/validation.json`.

## 10. r1 fixes + launch (task 28, 2026-12-06)

Review r1 (CHANGES_REQUIRED, issue 1) fixed; the step-3 anchors are **running**.
`tools/surrogate/`, its tests and `scripts/run_s01.sh` changed; `sim/`, the
specs and the state files were not touched; nothing committed.

### 10.1 The MSc fix (review r1 issue 1)

**Option chosen: convolve the analytic r0 with a sampled -> arrival kernel M,
then keep the existing arrival -> reco K.**  Reason: the generator cut is hard
in the SAMPLEd direction (`MuonFlux::Sample`) while `theta_true_deg` is the
arrival direction after ~66 m.w.e.; M is measurable directly from the null
ntuple columns `theta0_deg`/`phi0_deg` -> `theta_true_deg`/`phi_true_deg`, and
keeping the chain two-step (a) leaves the already-validated K-only diagnostic
intact (K-only p = 0.62 on the null), (b) puts the hard window where physics
puts it (sampled space), which is what E03's arbitrary angular windows need,
and (c) keeps each kernel separately measurable and testable.  Using a
sampled -> reco K instead would have merged two kernels of very different
width (M ~1.5 deg, K ~2.35 deg per axis) and made the truth-space check impossible.

* `kernel.py`: `null_tracks` now also returns the sampled slopes; new
  `build_msc_kernel()` returns M (`kind="sampled-arrival"`, events selected by
  the sampled zenith angle); `Kernel` takes a generic `theta_group_deg`.
  Measured on the same 5968 MIP null tracks: **M sigma_2d = 0.026 tan
  (1.5 deg Gaussian-equivalent per axis; 0.86 deg core + 30 % tail),
  K sigma_2d = 0.041 tan (2.35 deg)**.
* `model.py`: new `sampled_rate_map` / `predicted_reco_map`; `null_rate_map`
  applies the generator window in sampled space; `void_template` applies
  `K (M (r0 (R-1)))` and accepts `window_mask` (E03) and `strict_range`.
* Hard edges: the cut/window is applied to the sampled map *before* M and K in
  both the null prediction and the template source, so any angular window
  (E03) rolls off through the measured MSc + resolution kernels instead of
  being truncated.

### 10.2 Closure before / after (same two samples, 3 deg grid)

| sample | space | chi2/dof | p | meas/pred |
|---|---|---|---|---|
| 3e6 null | truth, **no M** (old) | 1.012 | 0.42 | 1.001 |
| 3e6 null | truth, with M | 1.020 | 0.38 | 1.007 |
| 3e6 null | reco, old/new | 1.124 | 0.045 | 1.014 |
| E02 reference | truth, **no M** (old) | **1.558** | **6e-4** | **0.930** |
| E02 reference | truth, with M | **1.086** | **0.27** | 0.964 |
| E02 reference | reco, old -> new | **2.12 -> 1.725** | 4e-9 -> 2.6e-5 | 0.932 -> 0.964 |

Fine 1.5 deg profile across the 17 deg cut (aggregated ratio meas/pred,
reference; truth space): 13.5-15 0.88 -> **0.97**, 15-16.5 **0.73 -> 0.82**,
16.5-18 0.87 -> 0.88, 18-19.5 0.87, 19.5-21 0.87.  The deficit just below the
cut and the reco excess just above it (old 19.5-21 reco: 1.95) are gone; the
remaining 0.82-0.88 at 15-21 deg is a ~1-1.5 sigma fluctuation of annuli with
~100-300 tracks each, not a structured edge (no crossover at 17 deg any more).

Reading: the truth-space closure, which is exactly what issue 1 was about, now
passes on both samples.  The reference *reco* per-bin chi2 still fails
(1.725, p = 2.6e-5, profiled 1.66) but is unchanged in origin: K-only is 1.424
(p = 0.005), i.e. the measured detector response differs between the two runs
by a smooth ~4 % normalisation, which K (measured on the null) cannot
reproduce.  Keep it as the carried normalisation nuisance (issue 1 of §8), not
a cut-edge defect.

### 10.3 Amplitude (step 2 re-run with M)

Joint move-corrected GLS over the six E02 sizes: **a = 1.51 +- 0.48** (was
1.46 +- 0.47; 1.07 sigma from unity).  Per-size map chi2/dof 0.75-1.09, so the
template shape is still consistent at every size; per-size a = 1.10-1.63 for
L >= 1.5 and noise-dominated below.  The sigma lower-bound caveat (§8.5) stays.

### 10.4 S(X) valid range (review r1 issue 2)

No extension is possible: the survival table's occupied bins end at
**105.8 m.w.e.** and the null ntuples themselves at 110.6 m.w.e.  The API now
states it: `SurvivalModel.valid_range` = **(58.1, 105.8) m.w.e.**,
`check_range()` returns the counts/fraction outside, `to_dict()` carries
`x_valid_mwe` + the policy, `strict=True` raises, and every template reports
`x_range` (`status`, `outside_fraction`).  In the E02 templates nothing is
extrapolated (L = 4 at 6.6 m removes ~9 m.w.e. from X ~ 70-80, still above
58.1).  E03 cells above 105.8 m.w.e. remain extrapolated and must be badged.

### 10.5 Speed

The template now evaluates only the void footprint + kernel margin (outside it
R = 1 exactly): full-station 3 deg template **0.07-0.17 s** (was 13.8 s when
the whole 39x39 station grid was ray-chorded).  The <= 1 s E03 target holds
without a cached window.

### 10.6 Launch

`scripts/run_s01.sh` updated: chimney removed (review r1 #4), thread-aware wall
estimate, and the per-run record step fixed — the E02 driver re-parsed the raw
`params` JSON argument, which never contains `threads`, so the record step
died with `KeyError: 'threads'` *after* the run; the S01 driver now reads
`runs/S01_<tag>/run.json` (which holds the actual threads/events/seeds) and
appends under `flock`.

Command (16 threads: 1-min load was 55-60 on 64 cores):

```
THREADS=16 S01_ALLOW_LAUNCH=1 nohup bash scripts/run_s01.sh \
  > experiments/logs/S01_driver.log 2>&1 &
```

| run | N | seeds | config |
|---|---|---|---|
| `S01_ref` | 4.5e6 | 12345 67890 | `configs/geometry/sw_stairs_15m_az61_full.cfg` |
| `S01_void_L4.0` | 3.5e6 | 12345 67890 | `experiments/configs/S01_geom_L4.0.cfg` |
| `S01_void_L3.0` | 4.5e6 | 12345 67890 | `experiments/configs/S01_geom_L3.0.cfg` |

All at the E02 centre, yaw 61 deg, disk r = 2 m, theta <= 17 deg, vacuum
outside; every void run is an event prefix of the reference.  12.5e6 events,
0.69 GB, ~14.1 h at 32 threads.  At 16 threads the driver estimates 28.2 h;
startup verified (16 workers, ~15.3 cores, no errors).  Dry-run cover checks:
L4 12.39 m above / 10.67 m below, L3 13.26 / 11.17 (both OK).

### 10.7 Tests

`uv run python -m pytest tests/test_surrogate.py -q` — **16 passed** (was 12).
New: the measured M kernel (width, selection space, X range), a hard 2-10 deg
sampled window rolling off through M (conservation + flux above the edge, no
step), the S(X) valid-range API (flag, raise, dx below the range), and the
MSc-labelled template chain.

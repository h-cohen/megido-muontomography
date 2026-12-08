# E01 digitiser fix — review r1 issues 1–6 + map/acceptance/resolution stage

Task: fix the E01 digitiser per `experiments/reviews/E01_r1.md` (issues 1–6),
add the map/acceptance/resolution analysis CLI, update tests. Developed and
tested on `runs/E01_pilot_*` only. `sim/`, `build/`, `scripts/run_e01.sh` and
the running `runs/E01_R{2,3,4,5}` were not modified. No git, no commit.

Every number below traces to `runs/E01_pilot_*/{digi_*,sim}`,
`runs/E01_pilot_maps*/e01_maps.json` or the measured files; commands are in §9.
Files written by others (state files, specs, `E01_r1.md`, the previous
`E01_implementation_notes.md`) were not edited — where issues 3 and 5 ask for
corrections inside that notes file, the correction is recorded in §2.3/§2.5
here instead.

---

## 1. What changed

| file:line | change |
|---|---|
| `configs/digitisation/position3_v1.yaml:77-95` | new `clustering` block: adjacent bars (consecutive index) form one cluster, primary cluster = largest total charge (ties → lowest first bar), delta rays keep their own bar. The measured pipeline keeps exactly ONE cluster-layer per event (§1/§6 of the characterization) but does not record which cluster won, so this is the documented choice rule. |
| `...yaml:90-134` | `position`: `same_cell` only (the `next_cell` variant is gone), `branch_mode: as_fitted` (+ documented `continuous`), `phase_offset_cm: 0.0` and the measured `phase_systematic_cm: -0.81 ± 0.50`. |
| `...yaml:142-158` | `geometry`: `layer_asic`, `apex_up_rule: even_bar_apex_up`, `bar_origin_cm` (already present) — no origin/parity constant is hard-coded in the code any more. |
| `...yaml:160-174` | `track.require_layers: 4`, `require_projection_points: 2`, `single_point_fallback: none`. |
| `tools/analysis/digitisation.py:132-160` | `apex_up_array`/`apex_up_of`/`readout_u`: origin and parity from the YAML (issue 6). |
| `digitisation.py:231-254` | `position_from_pair`: primary = higher-charge PHYSICAL bar, partner = the other crossed bar, cell = higher-index bar, `r` = partner share (characterization §4). |
| `digitisation.py:263-323` | `cluster_from_bars`: scalar reference of the clustering + position rules (used by the tests). |
| `digitisation.py:512-764` | `digitise`: vectorised pipeline — per-bar charge from the `bars` ntuple, noise/threshold/clip per ASIC, **spurious flags in every layer including non-crossed layers**, channel merge, adjacent-bar clustering, primary-cluster rule, pair selection, position/z. No virtual-cell splitting (`split_layer` deleted). |
| `digitisation.py:766-831` | `reconstruct`: vectorised 2-point fit, `require_layers` gate, flagged `single_point_fallback`. |
| `digitisation.py:875-1027` | `summarise`: per-layer bias/RMS vs the edep-weighted true crossing, cluster composition, resolution for all/signal/no-single/clean, noise-only layer count, efficiencies. |
| `tools/analysis/digitise_reco.py:31-74` | `tracks.npz` = one row per `events`-ntuple event with all truth columns, per-layer digitised hits and the track (event join); `signal_all`/`clean_all`/`no_single_all` flags. |
| `digitise_reco.py:77-140` | CLI `--branch-mode`, `--phase-offset-cm`, `--efficiency-0p95`, `--summary`; exposure/events/flux/disk area from the run's own `summary.txt`. |
| `tools/analysis/e01_maps.py` | new analysis CLI (rate, transmission, acceptance, resolution, tunnel, legacy, measured overlays) — §6. |
| `tests/test_digitisation.py` | 20 tests (§7). |

---

## 2. Issue-by-issue

### 2.1 Issue 1 (major) — sharing from the physical bars

The sharing no longer uses the virtual cell `floor(u/1.6) ± 1`. For each
(event, layer) the primary is the bar with the largest charge and the partner
the **adjacent crossed bar** with the largest charge of the cluster
(`digitisation.py:231-254, 628-680`); `r = Q_partner/(Q_primary+Q_partner)` is
the measured definition. Because the physical bars are 3.2 cm wide and
interleaved by 1.6 cm (`u = lx/ly·100 + 19.2`, bar *b* covers
`[1.6b, 1.6b+3.2]`, apex at `1.6(b+1)`), a crossing always lights exactly two
bars, which is what the ntuple stores. The measured "primary > neighbour in
99.86 %" and "partner = ±1" properties are reproduced by construction.

The old virtual-cell model was the *mirror* of the physical split (review:
corr(model r, physical minor-bar share) = −0.98). That is now gone: the
simulated partner share follows the physical path fraction, r ∈ [0.006, 0.50],
mean 0.253, and 75.5 % of the signal clusters are two-bar pairs, 10.6 %
single-bar, 13.9 % have an extra delta-ray bar (measured: 87.2 % paired,
12.8 % single; the measured files keep only primary+neighbour, so a third bar
cannot appear there).

### 2.2 Issue 2 (major) — single-bar fallback, delta rays, clustering

* Single-bar fallback = the measured estimator `1.6·(bar+1)`, i.e. the **apex
  (= centre) of that bar** (`position_from_sharing`, side `none`). In the
  physical geometry (`detector_bars.csv`, bar b spans `[1.6b, 1.6b+3.2]`) that
  is the bar centre; the characterization's "+0.8 cm from the bar centre"
  refers to its 1.6 cm readout cell, not to the physical bar. This estimator
  is consistent with the pair branch only in the `continuous` reading (§4).
* Delta-ray light stays on its own channel: a delta-ray bar far from the muon
  bar forms its own cluster and is never merged into the pair
  (`q_tot` = pair sum only); an adjacent delta-ray bar joins the cluster and
  can be the partner only if it has more charge than the real partner, which
  the test `test_delta_ray_keeps_own_bar` verifies.
* More than one cluster in a layer: the primary is the largest-total-charge
  cluster (documented rule, §1). The measured downstream analysis keeps
  exactly one cluster-layer per event but does not record the winner, so the
  rule cannot be taken from the measured files; it is stated as a choice, not
  as a measurement.

Consequence for the resolution: the *as-fitted* measured formula applied to
the physical pair leaves a ±0.8 cm branch step (the review's −0.81 ± 0.50 cm),
which is now the dominant resolution term (68 % 3.0°) — §3/§4. With the
branches aligned (`continuous`) the pair closure is 0.3 % and the resolution
is 0.6–0.8°.

### 2.3 Issue 3 (major) — `next_cell` dropped, factor-3.7 claim withdrawn

Only the exact fitted `same_cell` formulas are implemented
(`position_from_sharing`, `branch_mode: as_fitted`). `--pitch-phase next_cell`
and the `split_layer` virtual-cell function are removed; `digitise_reco.py`
accepts only `--branch-mode as_fitted|continuous`.

**Correction to `E01_implementation_notes.md` §4/§6.1** (that file belongs to
the previous agent and is left untouched): the "68 % 3.00° / factor 3.7
systematic from the unresolved readout phase" is withdrawn. `next_cell` was a
misreading of the garbled §4 pseudocode; it added exactly one pitch
(`atan(1.6/31.5) = 2.91°`) to every right-branch hit and was not a
systematic. The real, documented systematic is the half-pitch phase (§4).

### 2.4 Issue 4 (major) — selection, spurious-in-all-layers, YAML, truth

* `track.require_layers` is a real gate (`_track_settings`, `reconstruct`,
  `fit_track`). The layer layout is X,Y,X,Y, so a line fit needs 2 points per
  projection and **a 3-of-4 *track* is geometrically impossible**: with one
  layer lost, one projection keeps a single point. The code therefore
  (a) gates on `n_layers >= require_layers`, (b) requires
  `require_projection_points` per projection, (c) counts 3-of-4 events
  (`n_events_3of4_digitised`, `n_3of4_not_fittable`) so the 3-of-4 *rate*
  variant is available, and (d) offers `single_point_fallback: slope0` (off by
  default) as a bias-carrying estimator, flagged `fallback_axis`
  (`test_require_layers_3of4_is_counted_not_fitted`,
  `test_single_point_fallback_is_flagged`).
* Spurious flags are drawn in **every layer of every stored event**, including
  layers the muon did not cross (`digitisation.py:578-590`), so a fake layer
  can be promoted by noise; the amplitude is sampled exactly from a |N(0,σ)|
  threshold crossing (closed form, no rejection loop). The number of spurious
  flags per layer remains the measured excess.
* Origin (19.2 cm) and apex-up parity now come from the YAML
  (`bar_origin_cm`, `apex_up_rule`), plus `layer_asic` for the noise of
  non-crossed layers; `digitise_reco.py --bars` validates the parity against
  `detector_bars.csv`.
* `tracks.npz` carries every truth column of the `events` ntuple
  (`theta_true_deg`, `phi_true_deg`, `theta0_deg`, `phi0_deg`, `E0_GeV`,
  `Ekin_entry_GeV`, `rock_before_m`, `tunnel_before_m`, `opacity_before_mwe`,
  `lx/ly_entry_m`, `pdg`), the per-layer hits and the reco direction, one row
  per event (event-id join).

### 2.5 Issue 5 (minor) — per-run exposure

`read_run_summary` parses each run's own `summary.txt` (events, flux integral,
disk area, exposure); `digitise_reco.py` and `e01_maps.py` both use it and
never re-use another run's exposure. R5 (E_min 1 GeV) therefore has its own
normalisation.

**Correction to `E01_implementation_notes.md` §6.7** (not edited): S6
"exposure per event identical in R2/R3/R5" is wrong — the R5 `--emin 1.0`
changes the flux integral and hence the exposure per event. The claim is
replaced by "each run is normalised with its own summary exposure", which the
code now does.

### 2.6 Issue 6 (minor) — constants and noise-promoted layers

See 2.4. `n_noise_only_layer_clusters` now counts clusters in layers with no
physical light (1593 on the R3 pilot), i.e. S4-style noise promotion is
evaluable.

---

## 3. Pilot numbers before / after (R3 pilot, 20k events, seeds 12345)

`runs/E01_pilot_full_tunnel_on/digi` = old digitiser (reference);
`.../digi_as_fitted`, `.../digi_continuous`, `.../digi_phase_off`,
`.../digi_eff0p95` = new.

### 3.1 Per-layer (reco − edep-weighted true crossing), mean/rms [cm]

| run | L0 | L1 | L2 | L3 |
|---|---|---|---|---|
| old (virtual cell, review table) | +0.016/1.23 | −0.048/1.07 | +0.038/0.65 | +0.048/1.26 |
| new `as_fitted` (n = 723/722/707/682) | −0.03/0.99 | +0.03/1.13 | +0.06/0.96 | +0.02/0.95 |
| new `as_fitted`, −0.81 cm phase | −0.84/0.99 | −0.78/1.13 | −0.75/0.96 | −0.79/0.95 |
| new `continuous` | −0.03/0.50 | −0.03/0.77 | +0.00/0.44 | −0.00/0.42 |

The means are ~0 in both modes; the difference is the branch step. Split by
branch (`as_fitted`): left −0.90…−0.96, right +0.86…+0.90 (±0.9 cm ≈ the
measured one-pitch branch offset of 0.8 cm plus the 0.3 % slope); single-bar
(“none”) −0.07…+0.05 with rms 0.74–0.88 (those are near-apex crossings, so the
apex estimator is right on average but has the natural ±0.8 cm spread). In
`continuous` the pair branches collapse to −0.16…−0.10 (left) and
+0.06…+0.10 (right) and only the single-bar spread remains.

### 3.2 Angular resolution (R3 pilot; 68 / 95 % containment, Δθ bias)

| sample | n | as_fitted 68/95 % | continuous 68/95 % | phase −0.81 cm |
|---|---|---|---|---|
| all 4-of-4 tracks | 750 | 54.35 / 82.57° (−2.68°) | 54.38 / 82.32° (−1.34°) | 54.35 / 82.57° (−2.68°) |
| signal (4 layers with physical light) | 239 | **3.08 / 5.29°** (−0.16°) | **0.77 / 3.90°** (−0.07°) | 3.08 / 5.29° (−0.16°) |
| signal, no single-bar cluster | 181 | 3.10 / 4.65° (−0.02°) | 0.68 / 2.68° (−0.02°) | identical |
| clean (all four pairs, no extra bars) | 100 | 3.02 / 4.31° (−0.12°) | **0.62 / 1.26°** (−0.03°) | identical |

Old: 0.81 / 6.13° (n = 241) for the virtual-cell model, and 0.13 / 0.49°
(n = 142) for the "no singles, no extra bars" subset. That 0.81° was the
closure of the inverse model, not a resolution; it is superseded.

The `all` row is dominated by noise-only layers (§5), not by muons: 68.1 % of
the 4-of-4 tracks on this pilot have at least one layer whose cluster carries
no physical light. The physics resolution is the `signal`/`clean` rows.

### 3.3 Charge, sharing, multiplicity, clusters (vs measured)

| quantity | old digitiser | new (as_fitted) | measured |
|---|---|---|---|
| Q_tot vertical median [ADC] (paired only) | 9985 | 10207 | 10911 (recomputed, paired, cosθ>0.97); 11127 (doc §3) |
| sharing r mean [min, max] | 0.263 [0.005, 0.50] | 0.253 [0.006, 0.50] | 0.365 [0.15, 0.50] |
| multiplicity L0–L3 (4-fold events) | 2.91/3.39/2.93/3.14 (any-flag mean) | 2.95/3.45/3.10/3.11 | 3.075/3.613/3.123/3.352 |
| multiplicity χ²/ndf (p) L0–L3 | — | 2.13 (0.004) / 1.19 (0.25) / 1.24 (0.22) / 0.91 (0.58) | — |
| signal-cluster single/pair/extra-bar | — | 0.106 / 0.755 / 0.139 | 0.128 / 0.872 / (n/a) |
| reco θ median | 21.6° | 21.34° | 21.75° |
| KS Q_tot / r / θ (D, p) | — | 0.21 / 9e-8; 0.38 / 3e-117; 0.041 / 0.82 | — |

H3 is therefore a **partial** match: multiplicity and the θ distribution agree,
Q_tot is 6 % low and narrower, and the partner share is significantly lower
(r mean 0.253 vs 0.365). The simulated physical path split has a long low-r
tail down to r ≈ 0, whereas the measured sample is threshold-truncated below
r ≈ 0.15 and peaks at 0.35–0.45 — i.e. the real light sharing is not a pure
geometric path partition. Reported, not tuned.

### 3.4 Efficiency variant and rates

`--efficiency-0p95`: 4-layer fraction 0.963 (noise refills lost layers),
signal-track efficiency 0.834 ≈ 0.95⁴ = 0.815, signal tracks 201/241.
Integrated signal-track rate on the R3 pilot: **0.345 Hz** (239 tracks /
692.09 s), i.e. 0.757 of the legacy 2-plane rate (0.456 Hz) — unchanged from
the old 0.76 result and reproduced by `e01_maps.py --legacy`.

---

## 4. Absolute-phase calibration systematic (issue 3 quantification)

The measured formula family is internally inconsistent by half a pitch: at
equal sharing the left branch gives `1.6m + 0.0` and the right branch
`1.6m + 1.6`, i.e. the two branches are one full pitch apart exactly where a
physical pair has its midpoint (characterization §4 consequence 1: "a
one-pitch ambiguity of the absolute offset cannot be excluded"). With the
physical pair assignment this shows up as `reco − true = ∓0.8 cm` depending on
which bar is the primary.

Two well-defined readings are therefore run (**both use only the measured fit
numbers, no tuning**):

* `as_fitted` (baseline): the exact fitted expressions, left
  `d = 0.794508 − 1.594508 r`, right `d = 0.8 + 1.594508 r`, single
  `1.6(bar+1)`.
* `continuous`: the same fitted slope applied to the higher-index bar's share,
  `x = 1.6·cell + 1.594508·s`. This is the reading in which the two branches
  meet at equal sharing (the pair spans exactly one pitch) and in which the
  pair branch joins the measured single-bar estimator at the apex. It is a
  self-consistency requirement of the measured formula, not a fit to data.

Uniform absolute phase: applying **−0.81 cm to all layers** shifts every
position by −0.81 cm (−0.84/−0.78/−0.75/−0.79 per layer), the extrapolated
intercept `x_at_z0` and `y_at_z0` by **−0.810 cm**, and leaves the angles
**bit-identical**: Δθ bias = 0.00°, max |Δθ| = 0.0° over all 750 tracks,
68/95 % unchanged. So the *uniform* half-pitch phase is a pure position-offset
systematic: it cancels in slopes and therefore **cannot** explain an angular
bias. What does matter is the *relative* offset between the two pair branches
and the single-bar branch: `as_fitted` gives 3.0°, `continuous` 0.6–0.8°.

Recommended wording for the paper: angular resolution 68 % = 0.6–3.1°
depending on how the documented one-pitch readout phase is resolved
(0.6–0.8° if the branches are aligned at equal sharing, 3.0° for the literal
fitted branches); the absolute phase contributes a 0.81 cm position offset and
no angular bias. A 3-point or rotated reference measurement is the only way to
settle it (characterization §10).

---

## 5. Consequence of drawing the spurious flags in every layer (new finding)

With the measured spurious rates (1.08/1.61/1.12/1.35 per layer per event)
drawn in every layer, an event in which the muon crossed only 1–2 layers often
gets noise flags in the other layers. On the R3 pilot 68.1 % of the 4-of-4
tracks have at least one layer whose primary cluster carries no physical
light, and they dominate the `all` sample (54° "resolution").

That is a genuine prediction of the *model*, but it cannot be right for the
real detector: the measured 4-fold sample would then be dominated by random
coincidences, and the measured multiplicity histogram (3.1–3.6 flags/layer)
describes the *already 4-fold triggered* sample, so its flags are presumably
correlated with the muon in time (cross-talk), which the random-in-time model
does not capture; the measured files cannot tell us (characterization §11 #8).

Handling (documented in the YAML and in `e01_maps.py`):
* physics maps use the `signal` sample — 4-of-4 tracks whose four layer
  clusters all contain physical light (a truth-level cut available only in the
  simulation);
* the `all`-sample rate (noise background) is reported alongside, so the
  background prediction is not hidden. Pilot: signal 0.345 Hz vs all 1.084 Hz
  (R3), i.e. the random-coincidence background is 2.1× the signal in this
  model;
* `--sample all|clean` switches the sample for systematic checks.

This is flagged for the PI as the main remaining detector-model issue; a
time-correlated (muon-triggered) cross-talk model would need the raw event
data (`DET*_filter.csv`), which is not in the repository.

---

## 6. `tools/analysis/e01_maps.py` (new analysis stage)

```
uv run python tools/analysis/e01_maps.py --rock runs/E01_R3/digi/tracks.npz \
    --sky runs/E01_R4/digi/tracks.npz --tunnel-off runs/E01_R2/digi/tracks.npz \
    --emin-check runs/E01_R5/digi/tracks.npz \
    --legacy runs/E00_sw_stairs_15m_az61/sim/megiddo_rock.root \
    --paths data/geometry/sw_stairs_15m_az61/pathlength.npz \
    --rays runs/E01_pilot_s2_g4check/rays_g4.csv \
    --measured data/measured/position3 -o runs/E01_maps
```

Outputs `e01_maps.json` + `fig_rate.png`, `fig_transmission.png`,
`fig_acceptance.png`, `fig_resolution.png`, `fig_tunnel.png`, `fig_legacy.png`,
`fig_measured.png`. All definitions are repeated in the JSON `meta`:

* **rate** = `N_reco(bin)/T_run`, T from that run's `summary.txt`; θ bins 5°,
  φ bins 10°; also a tx–ty map (detector frame, as the measured `txty`).
* **transmission** = `rate_rock/rate_sky` with Poisson errors
  `sqrt(1/N_rock + 1/N_sky)`; the rock E_min is a physical cut, the sky run
  keeps the full flux, so the ratio is the true transmission.
* **acceptance** `A(bin) = N_reco(bin)·S_disk/N_gen(bin)`, with
  `N_gen(bin) = N_gen·P(bin)` and `P(bin)` from the same Guan/Gaisser flux
  model as `sim/src/MuonFlux.cc` (re-implemented, checked against the run
  summary: flux integral 0.0171145 vs 0.0171145, rel. diff 0). `A` is the
  projected effective area [cm²]; `A·ΔΩ` [cm² sr] is the bin contribution and
  the integral is quoted as well. Independent cross-check `rate/(flux·ΔΩ)`
  included.
* **resolution vs θ**: 68/95 % containment of the space angle, Δθ and Δφ bias,
  for the signal and clean samples, 5° bins.
* **efficiency vs θ**: reconstructed signal tracks / all-4-physical events.
* **tunnel effect**: `rate(R3)/rate(R2)` versus the straight-line expectation
  `T_exp(carved)/T_exp(uncarved)`, with `T_exp = ∫_{E>E_cut} I(E,cosθ)dE /
  ∫ I dE`, `E_cut` from a CSDA range in standard rock (a = 2.0e-3 GeV/(g cm²),
  b = 4.5e-6 (g cm²)⁻¹, ρ = 2.3) and the rock/tunnel lengths from
  `rays_g4.csv` (falls back to `pathlength.npz`, where the tunnel is already
  carved, so the expectation then degenerates to 1 — documented).
* **legacy vs full**: E00 `hits` → directions from the two ideal planes, rate
  with the E00 exposure, ratio map and θ profile.
* **sim vs measured**: Q_tot (paired, cosθ>0.97), sharing r (paired),
  multiplicity per layer (χ² vs the measured histograms) and reco θ (KS vs
  `tracks.xlsx`).

Pilot smoke test (`runs/E01_pilot_maps_signal/`, R3/R2/R4 pilots, 20k):
rate 0.345 Hz, acceptance integral 268 cm² sr (signal; 401 → 10 cm² per bin
from θ = 2.5° to 50°), transmission median 0.078, tunnel ratio 1.17 vs 1.04
expected (pilot Poisson, unresolved — the 2M runs are needed), full/legacy
0.757, KS Q_tot/r/θ p = 9e-8 / 3e-117 / 0.82. `--sample all` and
`--sample clean` also run.

---

## 7. Tests

`uv run pytest tests/test_digitisation.py -q` → **20 passed**.

New/updated (issues 1, 2, 4):
1. `test_sharing_from_physical_bars` — primary/partner/side/r/Q_tot from the
   physical paths, both halves of the cell.
2. `test_delta_ray_keeps_own_bar` — delta-ray channel kept, not merged into
   the pair, adjacent delta ray does not replace the real partner.
3. `test_primary_cluster_is_largest_charge` — documented tie/choice rule.
4. `test_single_bar_fallback_at_apex` — 1.6(bar+1) exactly.
5. `test_vectorised_digitise_matches_scalar_reference` — `digitise` reproduces
   `cluster_from_bars` on random multi-cluster layers.
6. `test_q_tot_vertical_is_partition_of_path` — total light = 6545 ADC/cm ×
   path, no loss.
7. `test_physical_pair_position_phase` — `continuous` closes onto the crossing
   (0.3 %), `as_fitted` shows the documented ±0.8 cm step.
8. `test_require_layers_4of4`,
   `test_require_layers_3of4_is_counted_not_fitted`,
   `test_single_point_fallback_is_flagged` — the real gate, the geometric
   impossibility of a 3-of-4 track and the flagged fallback.
9. `test_tracks_npz_truth_columns` — truth columns + event join in
   `tracks.npz`.
10. `test_spurious_flags_in_uncrossed_layers` — noise in a non-crossed layer
    makes a cluster with no physical light.
11. Existing formula/roundtrip/z/site-frame/threshold/clip tests kept.

---

## 8. Limitations / open issues

1. **Noise model** (§5): random-in-time flags over-predict 4-fold
   coincidences; physics maps use the truth-level `signal` sample until a
   time-correlated cross-talk model is available. This is the main open item.
2. **The one-pitch readout phase** (§4) is not resolvable from the measured
   files; the resolution is quoted as a bracket 0.6–3.1°.
3. **r / Q_tot shape mismatch** (H3): the geometric path split gives a harder
   sharing ratio and 6 % less light than measured. Report, do not tune.
4. **3-of-4**: no unbiased track is possible in the X,Y,X,Y layout; the
   3-of-4 variant is a rate/efficiency variant only.
5. Acceptance and tunnel numbers from the 20k pilots are Poisson-limited;
   `e01_maps.py` is ready for the 2M runs (no G4 rerun needed).
6. The digitiser produces the `r`/`Q_tot` distributions *after* threshold, so
   the measured low-r truncation cannot be reproduced without changing the
   light-sharing model (not allowed by the spec).

---

## 9. Reproduction

```bash
# digitiser variants on the R3 pilot (exposure from the run's own summary)
uv run python tools/analysis/digitise_reco.py \
    runs/E01_pilot_full_tunnel_on/sim/megiddo_rock.root \
    --bars data/geometry/sw_stairs_15m_az61/detector_bars.csv \
    -o runs/E01_pilot_full_tunnel_on/digi_as_fitted
uv run python tools/analysis/digitise_reco.py \
    runs/E01_pilot_full_tunnel_on/sim/megiddo_rock.root \
    --branch-mode continuous -o runs/E01_pilot_full_tunnel_on/digi_continuous
uv run python tools/analysis/digitise_reco.py \
    runs/E01_pilot_full_tunnel_on/sim/megiddo_rock.root \
    --phase-offset-cm -0.81 -o runs/E01_pilot_full_tunnel_on/digi_phase_off
uv run python tools/analysis/digitise_reco.py \
    runs/E01_pilot_full_tunnel_on/sim/megiddo_rock.root \
    --efficiency-0p95 -o runs/E01_pilot_full_tunnel_on/digi_eff0p95
# R2 / R4 pilots
uv run python tools/analysis/digitise_reco.py \
    runs/E01_pilot_full_tunnel_off/sim/megiddo_rock.root \
    -o runs/E01_pilot_full_tunnel_off/digi_as_fitted
uv run python tools/analysis/digitise_reco.py \
    runs/E01_pilot_sky/sim/sky.root -o runs/E01_pilot_sky/digi_as_fitted
# maps (pilot smoke test)
uv run python tools/analysis/e01_maps.py \
    --rock runs/E01_pilot_full_tunnel_on/digi_as_fitted/tracks.npz \
    --sky runs/E01_pilot_sky/digi_as_fitted/tracks.npz \
    --tunnel-off runs/E01_pilot_full_tunnel_off/digi_as_fitted/tracks.npz \
    --legacy runs/E00_sw_stairs_15m_az61/sim/megiddo_rock.root \
    -o runs/E01_pilot_maps_signal
uv run pytest tests/test_digitisation.py -q
```

# Measured detector data — characterization for the digitisation model (T03)

Read-only characterization of the measured tracker data in `data/measured/`, produced by
`tools/analysis/characterize_measured.py` (run with `uv run python
tools/analysis/characterize_measured.py`). All numbers below are computed from the files
cited next to them; nothing is taken from the legacy prose. Outputs of the script:

| artefact | content |
|---|---|
| `runs/T03_measured/calibration_summary.json` | every number in this report, with the exact field names |
| `runs/T03_measured/per_channel_fit.csv` | 128 channels: `mu`, `sigma`, `threshold`, `n_selected`, `active`, `class` |
| `runs/T03_measured/per_bar_charge.csv` | 92 (layer, bar) rows: hits, charge, single-bar fraction |
| `runs/T03_measured/efficiency_by_layer.csv` | per-layer occupancy, edge-single removal and the union check (§7) |
| `runs/T03_measured/adc_peaks_per_asic.csv` | per-ASIC charge-spectrum percentiles |
| `runs/T03_measured/histsout_inventory.csv` | per-file exposure / rate / occupancy |
| `runs/T03_measured/fig_*.png` | figures referenced below |

---

## 1. What each input file contains

`data/measured/position3/` — one detector, one (unrecorded) measurement position, one offline
selection. `data/measured/HistsOut*.root` — the same histogram producer for five other
exposures.

| file | size | content | rows / objects |
|---|---|---|---|
| `position3/real_pairs.csv` | 9.6 MB | CSV, one row per **(cluster, layer) hit**: primary bar + charge, adjacent bar + charge, side, case label, layer, reconstructed position | 95 217 rows × 13 cols |
| `position3/rejected_edge_single_hits.xlsx` | 232 kB | same schema; the 4 351 **single-bar hits of the edge bars (bar 0 and bar 22) that were removed** from `real_pairs.csv` — the two tables are disjoint | 4 351 rows × 13 |
| `position3/tracks.xlsx` | 2.2 MB | per-cluster 2-point track: slopes, intercepts at z = 0, θ, φ | 24 892 rows × 9 |
| `position3/fit_summary_3.0sigma.xlsx` | 17 kB | per-**channel** Gaussian fit of the pedestal: `mu`, `sigma`, `n_selected`, `threshold` | 128 rows × 10 (4 ASIC × 32 ch) |
| `position3/output.root` | 510 kB | 57 histograms (same schema as `HistsOut*.root`) | see §9 |
| `position3/charge_hg_fit_asic_N.png` | 4 files | per-channel pedestal fit, x-axis 1500–2450 ADC, title "ASIC N — CHARGE_HG Gaussian fit per channel" | — |
| `position3/hits_per_event_per_asic.png` | 1 | "Number of HIT flags per event (among selected channels) per ASIC", mode = 2 | — |
| `HistsOut*.root` | 5 files, 1.1–2.0 MB | the same 57 objects as `output.root` | 57 objects each |

**Row accounting (exact).** `real_pairs` rows per layer = 23 812 (z = 0), 24 283 (z = 6.2),
23 969 (z = 31.5), 23 153 (z = 37.7), sum 95 217. The two hit tables share **no**
(cluster, layer) key (0 of 4 351), and their union is **exactly 4 rows for every one of the
24 892 clusters**. This fixes three facts at once:

1. the parent sample requires **one hit in every one of the 4 layers** — the trigger/selection
   is a 4-fold coincidence, so the sample is 100 % efficient *by construction* (§7);
2. `rejected_edge_single_hits.xlsx` is not extra data: it holds the single-bar hits of bars 0 and
   22 that were *deleted* from `real_pairs.csv`, which is why some clusters appear to lack a
   layer in `real_pairs.csv` alone (4 040 clusters, 4 351 hits = 4.4 % of all layer hits);
3. `n_x_points = 0` for 1 912 clusters in `tracks.xlsx` is the same effect — 1 912 clusters have
   no `real_pairs` row in layer 0 or layer 2 (91 of them lose both), and 2 269 have none in
   layer 1 or 3 (79 both), matching the `tracks.xlsx` counts exactly.

The `bar hits LayerN` histograms reproduce the `real_pairs` per-layer counts exactly
(23 812 / 24 283 / 23 969 / 23 153), i.e. they describe the same filtered sample.

**Units.** Charge = ADC counts, high gain, integer, 2 ADC per bin (histograms are 10 000 bins
over 0–20 000 ADC). Positions and layer heights in cm. θ, φ in degrees. The files contain no
energy calibration (no MeV anywhere).

**Clusters vs triggers.** `ID_CLUSTER` runs from 746 to 13 715 445 with a median gap of 383 and
splits into 14 blocks of 10⁶ (i.e. `run·10⁶ + event`); only ~0.18 % of the id range is present.
A hardware/offline selection is therefore folded into every number derived here.

---

## 2. Per-channel pedestal, noise and threshold

Source: `fit_summary_3.0sigma.xlsx` (columns `mu`, `sigma`, `threshold`, `n_selected`), which
describes `n_entries = 24 892` entries per channel (the same 24 892 clusters).

`threshold ≡ mu + 3·sigma` is verified exactly for all 128 channels (max deviation
9 × 10⁻¹³ ADC).

| quantity | all 128 ch | ASIC0 → L1 (Y) | ASIC1 → L3 (Y) | ASIC2 → L2 (X) | ASIC3 → L0 (X) |
|---|---|---|---|---|---|
| pedestal `mu` [ADC] | 2021.6 – 2303.0 (median 2144.1) | 2182.0 | 2193.3 | 2095.1 | 2097.7 |
| noise `sigma` [ADC] | 10.1 – 51.2 (median 30.0) | **20.7** | **23.1** | **44.1** | **42.7** |
| 3σ threshold [ADC] | 2147.7 – 2333.4 (median 2234.7) | 2244.9 | 2264.0 | 2228.1 | 2226.3 |
| active channels | 92 | 23 | 23 | 23 | 23 |

The two X-layer ASICs are ~2× noisier than the two Y-layer ASICs (42.7/44.1 vs 20.7/23.1 ADC);
this is a per-ASIC property that a digitisation model should keep.

**Live / dead channels (measured, unambiguous).** The `n_selected` distribution splits into two
disjoint groups: 23 channels per ASIC with 2 361–4 684 selected hits, and 9 per ASIC with 169–1 276.
Exactly **23 active channels per ASIC = 92 total**, matching `det_n_bars = 23` in
`terrain.cfg:40`. Of the 36 inactive channels, one (ASIC2 ch1) has `n_selected = 33`, statistically
identical to the 3σ noise expectation 24 892 × Φ(−3) = **33.6** → a genuinely dead channel; the
other 35 show 169–1 276 (cross-talk / pickup, not noise). See
`../runs/T03_measured/fig_channel_pedestal_noise.png`.

**Which channel is which bar is NOT derivable** (see §10).

---

## 3. Charge scale: MIP response

There is **no single-bar MIP peak** in the data, because a muon crossing a layer deposits its
light in two interlocking triangular bars and the split is broad. The per-channel
`ADCHit_ASICn` spectrum is therefore the *sharing distribution*, not a MIP peak
(`../runs/T03_measured/fig_adc_spectra.png`):

| ASIC | hits | hits/event | 5 % / 16 % / 50 % / 84 % / 95 % of the flagged-hit charge [ADC] | filled range [ADC] |
|---|---|---|---|---|
| 0 (L1) | 48 372 | 1.94 | 3 439 / 4 089 / 6 251 / 8 827 / 10 949 | 579 – 12 669 |
| 1 (L3) | 44 988 | 1.81 | 3 473 / 4 117 / 6 261 / 8 887 / 10 937 | 565 – 12 879 |
| 2 (L2) | 45 331 | 1.82 | 3 407 / 3 983 / 5 825 / 8 049 / 10 023 | 433 – 12 539 |
| 3 (L0) | 45 875 | 1.84 | 3 373 / 3 957 / 5 903 / 8 287 / 10 439 | 429 – 12 515 |

The physical MIP scale is obtained from the **pair sum** `Q_tot = primary_charge +
neighbor_charge` (`real_pairs.csv`), which is the total light of one layer hit:

| quantity (cos θ > 0.97, n = 42 823) | value |
|---|---|
| `Q_tot` mode | **10 550 ADC** |
| `Q_tot` median | **11 127 ADC** |
| `Q_tot` mean ± s.d. | 11 628 ± 2 291 ADC |
| `Q_tot` 16–84 % | 9 757 – 13 468 ADC |
| (q84 − q16)/median | **0.334** |
| path through the 1.7 cm slab | 1.7 cm |
| **light yield** | **6 545 ADC/cm of scintillator path** |

`../runs/T03_measured/fig_light_yield.png` (left) shows this distribution: a peak at 10.5 kADC
with a high-charge tail (Landau + path-length geometry). The θ dependence is weak: median
`Q_tot` = 11 153 ADC at cos θ = 0.99 and 12 989 ADC at cos θ = 0.69, i.e. a fit
`Q_tot = 6 510 + 4 693/cos θ` [ADC]; a pure geometric 1/cos law would have given 16 300 ADC at
cos θ = 0.69. The most likely reason for the shortfall is that at large θ part of the light goes
to a *third* bar that the two-bar sum does not include.

**Single-channel ADC range/saturation.** The flagged-hit spectra end at 12 515–12 879 ADC with a
pile-up spike at ≈ 12 400 ADC; 0–20 000 ADC is the storage range, so the effective full scale is
≈ 12.5 kADC and the charge must be clipped there.

**Two different thresholds exist and must not be confused:**

1. the 3σ charge threshold of `fit_summary` (2 148–2 333 ADC) — defines `n_selected`, the
   multiplicity histogram, and the acceptance of the partner charge in `real_pairs.csv`
   (minimum partner charge recorded = 2 148 ADC, no zeros among pairs);
2. the "hit flag" (`flag=1`) used for the `ADCHit_ASICn` spectra, whose 5th percentile is
   3.37–3.47 kADC — i.e. an effective single-channel cut near 3.0–3.4 kADC.

If a threshold is quoted in MIP units: 2 235 ADC / 11 127 ADC ≈ **0.20 MIP**.

---

## 4. Charge sharing and the position formula

Source: `real_pairs.csv`, columns `primary_charge`, `neighbor_charge`, `neighbor_side`,
`position_cm`.

* Pairing: **83 005 rows (87.2 %) are `paired`**, 12 212 (12.8 %) are `single_bar_no_sharing`;
  the partner is the lower bar index for `neighbor_side = left` (41 364) and the higher index
  for `right` (41 641) — symmetric, as expected for a charge-sharing design.
* The partner is *not* a random neighbour: `neighbor_bar − primary_bar = ±1` in 100 % of the
  paired rows, and `primary_charge > neighbor_charge` in 99.86 % of them.
* Sharing ratio `r = Q_neigh/(Q_prim+Q_neigh)` ∈ **[0.150, 0.760]**, mean 0.365; the
  complementary fraction in the lower-index bar `f_left` ∈ **[0.152, 0.850]**. Extreme splits
  are absent because the partner falls below the 3σ threshold.

**Reconstruction formula (exact, residual = 0).** With `d = position_cm − 1.6·bar`:

| branch | fit | n | max \|residual\| |
|---|---|---|---|
| neighbour on the left | `d = +0.794508 − 1.594508·r` | 41 364 | 8.3 × 10⁻¹⁵ cm |
| neighbour on the right | `d = +0.800000 + 1.594508·r` | 41 641 | 8.0 × 10⁻¹⁵ cm |

i.e. the code does exactly

```
position_cm = 1.6·bar + 1.594508·(1 − f_primary)   (partner on the left)
position_cm = 1.6·bar + 1.6    + 1.594508· f_neighbor  (partner on the right)
```

so the position moves by 1.5945 cm (one pitch, to 0.3 %) when the light moves entirely from
one bar of the pair to the other, and the cell used is **the cell of the higher-index bar of
the pair** in both branches. Consequences to carry into any comparison with simulation:

1. the two branches are one full pitch apart at equal sharing — the reconstructed coordinate
   grid is offset by ~1.6 cm with respect to a "bar *b* occupies [1.6 b, 1.6 (b+1)]" reading;
   a one-pitch ambiguity of the absolute offset cannot be excluded from these files;
2. single-bar hits (12.8 %) sit **exactly** at `1.6·(bar+1)` (offset +0.8000 cm from the bar
   centre, s.d. 1.6 × 10⁻¹⁵ cm), i.e. the code uses the cell-edge estimator when the partner is
   below threshold. The single-bar hits of the two edge bars (0 and 22), 4 351 rows, are the ones
   exported to `rejected_edge_single_hits.xlsx` and deleted from `real_pairs.csv`; the 12 212
   single-bar rows that remain in `real_pairs.csv` are all on bars 1–21;
3. because of the threshold, position is reconstructed over only ~65 % of the 1.6 cm cell
   (`f_left` 0.15–0.85).

See `../runs/T03_measured/fig_charge_sharing_position.png` (middle panel: the two branches,
one pitch apart, with zero scatter around the fitted lines).

**The sharing is a pure partition.** `Q_tot` is flat over the whole split range
(11.7–11.9 kADC for `f_left` = 0.25–0.75; the ~15 % rise in the two outermost bins is a
threshold-truncation artefact, since there the minor bar sits at the 3σ threshold). Same figure,
right panel.

**Intrinsic position resolution is NOT derivable.** `position_cm` is a deterministic linear
function of the charge ratio (residual 8 × 10⁻¹⁵ cm), and no projection has more than 2 hits
(§6), so no residual distribution exists. The electronic noise alone maps to
σ_r ≈ r(1−r)·√2·(σ_Q/Q) with σ_Q ≈ 30 ADC and Q ≈ 11 000 ADC, i.e. σ_x < 0.01 cm — negligible;
the physical resolution must come from a simulation or a ≥3-point layer.

---

## 5. `z_cm` — hit height inside the layer

`z_cm` is not an independent measurement: it is a second, redundant function of the same charge
split.

```
z_cm = zlayer + 1.7 · (light fraction in the apex-up bar of the pair)
```

residual max 0.0043 cm, rms 0.0027 cm over 83 005 paired rows; mean `dz = z_cm − zlayer` is
1.082 cm when the primary is an apex-up bar and 0.621 cm when it is an apex-down bar; for the
12 212 single-bar rows `dz` takes only the two values **0.0 and 1.7 cm**. The two bars of a pair
therefore report complementary heights (`dz` and `1.7 − dz`), i.e. `z_cm` is mirror-ambiguous by
1.7 cm and must **not** be used as an independent z measurement in a track fit.

The layer plane heights are `zlayer` = 0, 6.2, 31.5, 37.7 cm (`det_layer_z_0..3` = 0, 0.062,
0.315, 0.377 m in `terrain.cfg:52-55`), and the ASIC↔layer map read off the data
(`ASIC 0→6.2, 1→37.7, 2→31.5, 3→0`) reproduces `det_asic_to_layer = 1 3 2 0` exactly.

---

## 6. Hit multiplicity per layer (cluster size)

Source: `output.root` objects `Hit Multiplicity on LayerN` (23 bins, 0.5–23.5, one entry per
event, no zero bin).

| layer | ASIC | mode | mean | P(m=1) | P(m=2) | P(m≥3) |
|---|---|---|---|---|---|---|
| 0 (z = 0, X) | 3 | **3** | **3.075** | 2.1 % | 23.4 % | 74.5 % |
| 1 (z = 6.2, Y) | 0 | **3** | **3.613** | 1.9 % | 16.8 % | 81.3 % |
| 2 (z = 31.5, X) | 2 | **3** | **3.123** | 2.0 % | 22.2 % | 75.8 % |
| 3 (z = 37.7, Y) | 1 | **3** | **3.352** | 2.2 % | 20.9 % | 76.9 % |

**Decisive cross-check.** For all four layers, Σ *m·N(m)* of this histogram equals the sum of
`n_selected` over the 23 **active** channels of the corresponding ASIC *exactly*
(e.g. layer 0: 76 543 both). This proves (a) the histogram counts 3σ channel flags per event per
layer, and (b) the 23-channel-per-ASIC split of §2.

A muon physically crosses **2** bars per layer (apex-up + apex-down), so the mean 3.1–3.6 flags
contains ≈ 1–1.6 extra 3σ channels per event per layer (cross-talk/noise). The downstream
selection keeps **exactly one hit per layer per event** (one row per cluster-layer, §1), i.e.
about one of every three flags. See
`../runs/T03_measured/fig_multiplicity_efficiency.png` (left). The bundled PNG
`hits_per_event_per_asic.png` shows the same quantity for a slightly different sample (its mode
is 2, its tail above 3 is smaller than in the ROOT histogram), one more sign of version drift
between the files of this folder.

---

## 7. Per-layer efficiency — NOT derivable

Building the (cluster × layer) presence matrix from `real_pairs.csv` alone gives 95.66 / 97.55 /
96.29 / 93.01 % occupancy, and "P(hit | other 3 layers)" = 95.78 / 97.64 / 96.43 / 93.08 %.
**This is not an efficiency measurement.** With the union of `real_pairs.csv` and
`rejected_edge_single_hits.xlsx` the occupancy is 24 892 / 24 892 for *every* layer, i.e. 100 %,
because the event selection requires all four layers (§1). The 93–98 % numbers are exactly the
probability that a layer hit was **not** an edge-bar (bars 0/22) single-bar hit that the upstream
analysis deleted:

| layer | z [cm] | hit rows in `real_pairs` | edge singles removed | fraction removed | occupancy of the union |
|---|---|---|---|---|---|
| 0 | 0 | 23 812 | 1 080 | 4.34 % | 100 % |
| 1 | 6.2 | 24 283 | 609 | 2.45 % | 100 % |
| 2 | 31.5 | 23 969 | 923 | 3.71 % | 100 % |
| 3 | 37.7 | 23 153 | 1 739 | 6.99 % | 100 % |

So: no per-layer and no per-bar efficiency can be extracted — the sample is defined by having a
hit in all four layers, and the "reference track" is built from the same hits. What *is*
measurable is that the edge bars behave differently: 4 351 of 99 568 layer hits (4.4 %) are
single-bar hits on bars 0 and 22 and were discarded (7.0 % of layer 3, 2.4 % of layer 1).

Projections: 22 980 clusters have both X hits and 22 623 both Y hits; 20 852 have both
projections. `n_x_points`/`n_y_points` take only the values 0 or 2 (never 1) — a "track" needs
both layers of a projection.

---

## 8. Tracks and angular distributions

Source: `tracks.xlsx`. The "track" is a straight line through the **two** hits of a projection
(0 degrees of freedom); the intercept is quoted at z = 0.

Verified identities (to 1.4 × 10⁻¹⁴ deg):

```
theta_deg = atan( hypot(x_slope, y_slope) )        (from the detector normal)
phi_deg   = atan2( y_slope, x_slope )              (detector frame, NOT azimuth from north)
```

| quantity | value |
|---|---|
| tracks / clusters | 24 892 |
| tracks with both projections | 20 852 (83.8 %) |
| θ median (16–84 %) | **21.75° (11.02° – 33.57°)** |
| θ mean / min / max | 22.23° / 0.08° / **54.36°** |
| φ median (min, max) | −4.89° (−179.98°, 180.0°) |
| x_slope median (16–84 %) | +0.079 (−0.253, +0.421) |
| y_slope median (16–84 %) | −0.014 (−0.346, +0.316) |

See `../runs/T03_measured/fig_angles.png`. Interpretation caveat: φ is measured in the rotated
detector frame (azimuth of the +Y axis = 61° clockwise from north, `det_azimuth_y_deg`), so a
world azimuth needs the 61° rotation.

**`tracks.xlsx` is not exactly reproducible from `real_pairs.csv`.** Recomputing the slopes from
the `position_cm` values of the two layers of a projection (Δz = 31.5 cm) gives a difference of
rms 0.0064 (X) / 0.0060 (Y) in slope and 0.326 cm (X) / 0.313 cm (Y) in the extrapolated upper
position; the intercept differs from `position_cm` at z = 0 by −0.065 ± 0.317 cm (X) and
+0.013 ± 0.316 cm (Y). This is an **inter-file reconstruction inconsistency** (two different
position conventions/iterations, producing an apparent angular scatter of ~0.35°), **not** a
resolution measurement. Angular **residuals do not exist** (one 2-point track per event), so
neither the intrinsic position nor the angular resolution can be extracted from these files.

---

## 9. `HistsOut*.root` — objects, binning, live time, attribution

All five files contain the **same 57 objects**, with the same names, classes and ranges as
`position3/output.root`; axis titles are empty everywhere, so the axis meanings below are
inferred from the names and from entry counts (flagged as inference).

Key objects and binning (identical in all files):

| object | class | binning | meaning (inferred) |
|---|---|---|---|
| `rate` | TProfile | 20 000 bins over [0, 8000], bin width 0.4 | rate [counts/s]; bin width 0.4 **h** |
| `txty` | TH2F | 800 × 800, [−2, 2]² | the two track tangents tan θx, tan θy |
| `txtyN` | TH2F | 100 × 100, [−2, 2]² | normalisation/acceptance version of `txty` |
| `txtyCoarse` | TH2F | 50 × 50, [−1, 1]² | coarse `txty` |
| `txtyR` | TH2F | 100 × 100, [−2, 2]² | sparse ratio map (contents 55–394) |
| `altaz` | TH2F | 180 × 180, [−90, 90]² | altitude vs azimuth [deg] |
| `Polar angle`, `azimuthal angle` | TH1F | 720 bins, [−90, 90] | θ, φ [deg] |
| `XYTop`, `XYBot`, `XYV` | TH2F | 720 × 720, [−15, 75]² | x,y [cm] in upper/lower plane / vertex |
| `XY01m` … `XY10m` | TH2F | 800 × 800, [−2, 2]² | tangents extrapolated to 0.1–10 m |
| `bar hits LayerN` | TH1F | 23 bins, 0.5–23.5 | hits per bar (bars 0–22) |
| `Hit Position cm LayerN` | TH1F | 720 bins, [−15, 75] cm | reconstructed position |
| `Hit Multiplicity on LayerN` | TH1F | 23 bins, 0.5–23.5 | 3σ channel flags per event |
| `ADCAllHits/ADCNoHit/ADCHit_ASICn` | TH1F | 10 000 bins, 0–20 000 ADC | 2 ADC/bin, all/no/flagged channels |
| `ASIC0_ADCHits_Chan0..5` | TH1F | same | only 6 channels are stored per file |
| `dT` | TH1F | 10 000 bins, [0, 500] | time since previous event (empty in `output.root`) |

**Live time** (from the `rate` profile: filled bins × 0.4 h; the unit is inferred, and confirmed
by the consistency check below):

| file | events (`ADCAllHits`/32) | filled `rate` bins | live time | mean rate | events / (rate·live) |
|---|---|---|---|---|---|
| `HistsOutDataCafePos0.root` | 6.331 M | 602 | **240.8 h** | 7.388 Hz | 0.99 |
| `HistsOutMegiddoPos1.root` | 0.417 M | 447 | **178.8 h** | 0.654 Hz | 0.99 |
| `HistsOutMegiddoPos1_66-101.root` | 1.030 M | 1 107 | **442.8 h** | 0.652 Hz | 0.99 |
| `HistsOutMegiddoPos1_66-108.root` | 1.422 M | 1 527 | **610.8 h** | 0.653 Hz | 0.99 |
| `HistsOutSkyRoofPos0_runs37-57.root` | 14.606 M | 1 257 | **502.8 h** | 8.157 Hz | 0.99 |

Three independent facts fix the 0.4 **hour** bin width: (i) `n_events ≈ rate × live × 3600`
holds to 1 % in all five files; (ii) `66-108` − `66-101` = exactly 420 bins = **168 h = 7.00 d**,
and the extra 391 629 events give 0.648 Hz, the same measured rate; (iii) the legacy review
already quotes "rate TProfile (0.4 h bins)".

`../runs/T03_measured/fig_histsout_rate.png` shows the five profiles (0–1100 h).

Two sample-definition differences to be aware of: (a) the same `bar hits LayerN` histogram is
filled differently in the two productions — 1.71–1.84 bars per event per layer in the five
`HistsOut` files (consistent with *both* bars physically crossed, i.e. an all-bar selection) but
0.93–0.98 per event in `position3/output.root` (primary only); (b) θ/φ are filled for ~100 % of
triggers in `HistsOut` but for 83.8 % of clusters in `output.root` (and `output.root` has
`azimuthal angle` filled 12 421 times vs `Polar angle` 20 852 times, and an empty `dT`), i.e.
`output.root` was produced by an older/stricter version of the macro.

**Per-file MIP-region agreement.** The smoothed mode of the summed `ADCHit_ASICn` distributions
is 3 651–3 793 ADC in all five files (and 3 623–4 147 in `output.root`), and the pedestal mixture
modes 2 187–2 231 ADC — the gain was stable across positions, so the per-channel calibration of
§2–§3 is transferable.

**Position/run attribution (evidence only).** Only the filenames identify a position; no file
contains position metadata. `DataCafePos0` = "cafe", position 0; `MegiddoPos1` = Megiddo,
position 1 (two nested day ranges 66-101 and 66-108); `SkyRoofPos0_runs37-57` = open-sky
reference on the sky roof, runs 37-57. The rates support this reading: the two "roof/cafe"
files run at 7.4–8.2 Hz (little overburden) while all three Megiddo files sit at 0.65 Hz.
`position3/output.root` has 24 892 clusters and a nominal rate of 0.055 Hz; its 118 filled `rate`
bins (47.2 h) would only produce ~9 300 events, so its `rate` profile is partial and its live
time is not derivable.

**Is any of it sw_stairs?** **No evidence, and no way to establish it.** Nothing is named for
`sw_stairs_15m_az61`, and no object carries position metadata. The only link is that all files
share the hardware of the sw_stairs model (4 layers × 23 bars, layer z = 0/6.2/31.5/37.7 cm,
`asic_to_layer = 1 3 2 0`) — same detector, not same site. In particular `position3/` is a third
position whose absolute location is unrecorded; its 0.055 Hz rate (20× below Megiddo position 1)
is consistent with a well-shielded tunnel position, but that is not proof.

---

## 10. What is NOT derivable, and what it would take

| quantity | why not | what would be needed |
|---|---|---|
| per-bar (per-channel) MIP MPV/width | no channel→bar map in any file. Spearman(`n_selected`, bar occupancy) = 0.44 / 0.39 / 0.14 / −0.16 for ASIC 0–3, i.e. not rank-preserving | raw per-channel event data (`DET*_filter.csv`) or `parameters.data` |
| unbiased single-bar MIP | tables keep only the larger of the two charges | per-channel charges of every event |
| intrinsic position resolution | position is a deterministic function of the charge ratio; 2 points per projection | 3-point projection, or a Geant4 study |
| angular resolution | one 2-point track per event, no reference direction | two independent estimates or truth |
| per-bar efficiency, and per-layer efficiency | the reference track is made from the same hits **and** the sample requires all 4 layers (union = 4 rows/cluster) | a sample triggered independently of the layer under study, or simulation |
| absolute efficiency, trigger | only ~0.18 % of cluster ids present | trigger/selection code or raw event list |
| charge → MeV | no calibration source / dE/dx reference | one Geant4 job giving the MIP energy deposit in the same bar |
| sign of `z_cm` | the two bars of a pair give `dz` and `1.7 − dz` | truth from simulation or the reconstruction code |
| absolute site / run list of `position3` | no metadata inside any file | upstream pipeline / logbook |
| live time of `position3/output.root` | `rate` partial (118 bins), `dT` empty | run list |

---

## 11. Recommended digitisation parameters

Model: a Geant4 hit gives the path length in each bar; convert to charge, split by geometry,
add per-ASIC pedestal + Gaussian noise, apply thresholds, clip at full scale, then apply the
reconstruction formulas of §4–§5. Values, with the basis and
confidence:

| # | parameter | value | basis | confidence |
|---|---|---|---|---|
| 1 | charge scale | **6 545 ADC per cm** of scintillator path (≈ 3.2 kADC/MeV *if* 2.06 MeV/cm for PVT is assumed — that conversion is **not** measured here) | `Q_tot` median 11 127 ADC for 1.7 cm, cos θ > 0.97 | medium-high (no absolute energy anchor) |
| 2 | normal-incidence MIP | **Q_tot = 10 550 (mode) / 11 127 (median) ADC**, (q84−q16)/median = 0.334 | 42 823 layer hits | high |
| 3 | sharing | **pure partition, no loss**: Q₁ = f·Q_tot, Q₂ = (1−f)·Q_tot | `Q_tot` flat within 2 % over f = 0.25–0.75 | high |
| 4 | pedestal | per ASIC: 2 182 (L1) / 2 193 (L3) / 2 095 (L2) / 2 098 (L0) ADC, per-channel spread 2 022–2 303 | `fit_summary` `mu` | high |
| 5 | electronic noise | **σ = 21 / 23 / 44 / 43 ADC** for ASIC 0/1/2/3 (per channel 10–51) | `fit_summary` `sigma` | high |
| 6 | threshold | 3σ per channel: 2 148–2 333 ADC (median 2 235 ≈ 0.20 MIP); **plus** an effective hit-flag cut ≈ 3.0–3.4 kADC for "flagged" hits | `fit_summary` `threshold`; `ADCHit` 5th percentile | high for 3σ, medium for the flag cut |
| 7 | full scale | clip at ≈ **12 500 ADC** | top of `ADCHit` spectra + pile-up spike at 12.4 kADC | medium |
| 8 | multiplicity / noise hits | **2 physical + (1.1–1.6) spurious** 3σ flags per event per layer (mean 3.08/3.61/3.12/3.35) | `Hit Multiplicity on LayerN` | measured rate (high), mechanism unknown (low) |
| 9 | per-layer efficiency | **not measurable** (the sample is 100 % by construction). Do *not* apply the 0.96/0.98/0.96/0.93 numbers — they are the edge-bar-single-hit removal fraction, not an efficiency | §7 | — |
| 9b | edge-bar behaviour to reproduce | 4.4 % of layer hits are single-bar hits on bars 0/22 (7.0 % in layer 3); a digitisation model with the measured thresholds should produce a comparable fraction, which is a useful validation handle | union of the two hit tables | medium |
| 10 | position readout | `x = 1.6·bar + 0.7945 − 1.5945·r` (partner left) / `+0.8 + 1.5945·r` (partner right); cell of the higher-index bar | exact fit, residual 8e-15 cm | high for the formula, medium for the absolute phase (1-pitch ambiguity) |
| 11 | single-bar fallback | `x = 1.6·(bar+1)` (+0.8 cm from the bar centre) | 12 212 rows, s.d. 1.6e-15 cm | high |
| 12 | z readout | `z = zlayer + 1.7·f_apexup` | residual 0.004 cm | high (but mirror-ambiguous) |
| 13 | position resolution | **not measurable**; electronic part < 0.01 cm → take the physical part from Geant4 | §4 | — |

**Smallest next experiment that would raise confidence**: one Geant4 run of vertical 4 GeV muons
through a single 3.2 × 1.7 × 40 cm bar (i) to convert 6 545 ADC/cm into ADC/MeV and to obtain the
intrinsic Landau-plus-geometry width, and (ii) to verify that the triangular-bar light sharing
reproduces the observed `Q_tot` flatness and the 0.8 cm single-bar offset. A 3-layer (or rotated)
track reference is the only way to measure the position resolution that this dataset cannot give.

# E01 implementation notes and pilot results

Task: implement `experiments/specs/E01_ready_baseline.md` §Method and run the
spec's pilots only (no 2M runs). All numbers below trace to
`experiments/results.jsonl` (run ids `E01_pilot_*`), `runs/E01_pilot_*`,
`runs/E01_pilots_summary.json` and `experiments/configs/E01_pilot_*.json`.

No commit was made. Files written by others (`CLAUDE.md`, `DECISIONS.md`,
`RESEARCH_STATE.md`, `HANDOFF.md`, `EXPERIMENT_MAP.md`, `AGENT_ROUTING.md`,
`WORKFLOWS/`, `PROMPTS/`, specs, `docs/*.md`) were not edited.

---

## 1. What changed

### Simulator (C++)

| file:line | change |
|---|---|
| `sim/src/DetectorConstruction.cc:169-177` | `geometry_mode = legacy|full` dispatch (absent key -> `legacy`, so every existing config keeps its old behaviour); unknown modes are fatal |
| `sim/src/DetectorConstruction.cc:183-221` | `BuildLegacy()` = the previous body verbatim (World > Terrain > Cavity > 2 planes). **Legacy output-identical** (verified by S1) |
| `sim/src/DetectorConstruction.cc:223-357` | `BuildFull()`: Terrain > Tunnel (air, `tunnel_mesh`, `tunnel = on|off`) > Detector envelope (air box, rotated to `det_azimuth_y_deg`) > 4 x 23 `G4ExtrudedSolid` bars; no Cavity, no planes |
| `sim/src/DetectorConstruction.cc:89-119` | `ReadBarCsv()`: parses `detector_bars.csv` (92 rows, corners in the **simulation** frame) and rotates the corners into the detector frame with `Rz(+det_azimuth_y_deg)` |
| `sim/src/DetectorConstruction.cc:264-337` | bars built with the exact parametric (g4check) construction; every overlap checked (`pSurfChk = true`) |
| `sim/src/DetectorConstruction.cc:309-347` | validation: the 6 corners of every built bar must coincide with the 6 CSV corners; measured max deviation **0.62 um** (CSV rounding), fatal above 0.1 mm |
| `sim/src/DetectorConstruction.cc:349-353` | `G4Region "Detector"` (envelope + bar daughters) with production cut `det_cut_mm = 0.1` (1 m stays global) |
| `sim/src/Actions.cc:28-50` | full mode creates the `events` and `bars` ntuples instead of `hits` |
| `sim/src/Actions.cc:139-158` | envelope entry (position, direction, Ekin at the `Tunnel|Terrain` -> `Detector` boundary), per-bar edep/path/position accumulators |
| `sim/src/Actions.cc:160-215` | `events` row per event with edep in >= 1 bar: event, pdg, E0, theta0, phi0, **true theta/phi at entry** (arrival direction), detector-frame entry position, Ekin, **rock and tunnel length and opacity before entry**; `bars` row per bar crossed: event, layer, asic, bar, edep, path, detector-frame edep-weighted position |
| `sim/src/Actions.cc:236-266` | stepping: `events` accumulation stops at envelope entry (fixes the legacy below-detector bias); **bar edep is accumulated for the primary *and* for secondaries inside the envelope** (delta rays), path/position only from the primary |
| `sim/src/Actions.cc:277-287` | secondaries: legacy = old kill-all rule; full = keep if created inside region `Detector`, kill otherwise (the primary is always kept) |
| `sim/src/Actions.cc:297-302` | the mode is passed to the stacking action |
| `sim/megiddo_sim.cc:43-45` | CLI overrides `--theta-max` (used by S3) and `--tunnel on|off` (used by the R2 proxy) |
| `tools/geometry/g4check/g4check.cc:86` | scintillator fixed `G4_POLYSTYRENE` -> `G4_PLASTIC_SC_VINYLTOLUENE` (matches the sim; review §6.3 item 22) |

### Configs

- `configs/geometry/sw_stairs_15m_az61_full.cfg` — committed full-mode config
  (mesh/tunnel/bars paths relative to the file, i.e. into the `data/` symlink,
  per `Config::Resolve`).
- `data/geometry/sw_stairs_15m_az61/terrain_full.cfg` — the same key/value set
  in the data tree (all pilots used this path). Key/value content is identical
  (`diff` of the non-comment lines with the path prefix stripped: empty).
- `configs/digitisation/position3_v1.yaml` — all digitisation and
  reconstruction parameters, each citing `docs/measured_data_characterization.md`
  (§2, §3, §4, §5, §6, §7, §8, §11).

### Digitisation / reconstruction (Python)

| file | content |
|---|---|
| `tools/analysis/digitisation.py` | charge from edep, measured light sharing, per-ASIC noise, 3 sigma threshold, full-scale clip, Poisson spurious flags, clustering, position/z formulas, 2-point track fit, site-frame angles, summaries |
| `tools/analysis/digitise_reco.py` | CLI: sim output -> `digitisation_summary.json` + `tracks.npz`; `--pitch-phase` selects the phase variant |
| `tools/analysis/compare_pathlength.py` | S2: g4check navigator table vs `pathlength.npz` |
| `tools/analysis/bar_edep_peak.py` | S3: vertical-muon edep peak and the MIP scale |
| `tests/test_digitisation.py`, `tests/conftest.py` | 11 pytest tests (see §2) |
| `pyproject.toml`, `uv.lock` | `uv add pyyaml`, `uv add --dev pytest` |

Nothing in the repository references the legacy source folder; raw data stays
under the `data/` symlink.

---

## 2. Tests

`uv run pytest tests/test_digitisation.py -q` -> **11 passed**.

1. `test_position_formula_matches_fit` — both branches reproduce the
   characterization §4 coefficients (abs 1e-12) and the single-bar cell edge.
2. `test_position_formula_roundtrip` — x -> r -> x identity on both branches;
   the two branches are exactly one pitch (1.6 cm) apart at equal sharing.
3. `test_split_layer_closure` — the light-sharing model inverts the position
   formula over the whole interior (max 55 um, the 0.8/0.7945 intercept
   mismatch).
4. `test_z_from_sharing` — z = zlayer + 1.7 f_apexup.
5. `test_charge_partition` — Q is a pure partition of `adc_per_cm * path`
   (total invariant under the split, ratio = path ratio).
6. `test_track_fit_exact_angles` — a synthetic straight line returns the exact
   slopes/theta.
7. `test_track_fit_roundtrip_through_site_frame` — a true (theta 30, az 20)
   direction is reconstructed to 1e-9 deg through the detector frame.
8. `test_track_fit_needs_both_projections` — 3 points in one projection only
   do not make a track.
9. `test_site_frame_rotation_azimuth_61` — detector +Y -> site azimuth 61 deg,
   +X -> 151 deg, arbitrary detector azimuths shift by exactly +61 deg.
10. `test_threshold_drops_empty_bar` — zero edep with zero noise gives no hit.
11. `test_full_scale_clip` — the per-channel charge is clipped at 12.5 kADC.

---

## 3. Sanity checks (pilots)

### S1 — E00 regression in legacy mode: **PASS**

`runs/E01_pilot_s1_legacy` (200k, seeds 12345/67890, 8 threads — the same
thread count as E00 because the MT RNG streams depend on it):

| quantity | E01 rerun | E00 |
|---|---|---|
| `hits` rows | **3158** | **3158** (z = 0.00) |
| equivalent exposure | 6920.88 s | 6920.88 s (rel. diff 0.0) |
| flux integral | 0.00400364 cm^-2 s^-1 | same |
| KS theta0 / phi0 / E0 | D = 6.3e-4 / 3.2e-4 / 3.2e-4, p = 1.0 | — |
| KS rock_m / opacity / Ekin | D = 6.3e-4, p = 1.0 | — |

Wall 1608 s (inflated: three 32-thread pilots ran concurrently).

### S2 — navigator ray trace vs `pathlength.npz`: **PASS**

`runs/E01_pilot_s2_g4check` (`terrain_full.cfg`, tunnel on), 20.5 s:

- 95 placement `OK!`, **0 overlaps**, 2880 rays traced.
- rock length vs `pathlength.npz` `L` (tunnel already carved): median |delta|
  **7.7 cm**, 90 % within 18.3 cm, max 63.4 cm, median relative 0.18 %
  (spec: median < 0.2 m).
- tunnel length: median 1.45 m, max 15.9 m along the gallery; vertical
  g4check value 1.52 m matches the legacy 1.52 m.
- Cross-check of the new `events` ntuple: for theta_true < 5 deg, median
  rock-before-entry = 28.13 m and tunnel = 1.52 m, opacity 64.7 m.w.e., vs
  `pathlength.npz` (theta 0.5, phi 0.5) L = 28.75 m, opacity 66.1 m.w.e.

### S3 — vertical-muon edep peak: **reported, as expected**

`runs/E01_pilot_s3_vertical` (open sky, `--emin 0.2 --theta-max 3`, 20k, 20.6 s):

- per-bar edep median 1.59 MeV; the per-bar path is **uniform** over
  [0, 1.7] cm for a vertical muon (the interlocking triangles tile the layer),
  so a per-bar "peak" is not a physical MIP peak.
- per-layer (two interlocking bars) edep: mean **3.31 MeV**, mode 2.98 MeV,
  16-84 % 2.74-3.94 MeV, mean path 1.621 cm.
- MIP scale used by the digitiser: **2.043 MeV/cm** (mean edep / mean path);
  for 1.7 cm this is 3.47 MeV, i.e. the spec's "1.7 cm x ~2 MeV/cm".

An implementation defect was found and fixed during S3: the `bars` ntuple
first counted only the primary's energy loss, which gave 1.63 MeV/cm. Secondaries
created inside the envelope (0.1 mm production cut) are now scored, restoring
2.04 MeV/cm. All pilots were rerun after the fix.

---

## 4. Pilot numbers (20k events, 32 threads)

| run | events rows | bars rows | wall | runtime/event | bytes | bytes/event |
|---|---|---|---|---|---|---|
| full, tunnel on (R3) | 1262 | 5771 | 131.2 s | 5.71 ms | 616 868 | 30.8 |
| full, tunnel off (R2) | 1217 | 5631 | 100.7 s | 4.19 ms | 593 100 | 29.7 |
| full, sky (R4) | 1623 | 7352 | 29.1 s | 0.61 ms | 745 366 | 37.3 |

Geometry initialisation (full geometry incl. tunnel) is 16.9 s and is already
subtracted from the per-event numbers (measured with a 100-event run).
`bars/event` = 4.6 (4 layers, ~1.1 bars per layer plus delta-ray spots).

### Projections for the full runs (32 threads)

| | wall | output |
|---|---|---|
| R2 2M, tunnel off | 2.3 h | 59 MB |
| R3 2M, tunnel on | 3.2 h | 62 MB |
| R4 2M, sky | 0.35 h | 75 MB |
| R5 300k, tunnel on, emin 1 GeV | 0.48 h (same ms/event as R3) | 9 MB |
| **total** | **6.3 h** | **~0.2 GB** |

Digitiser + reco: 1.4 s per 20k events (70 us/event) -> ~140 s per 2M run.
Output is far below the 20 GB abort threshold.

### Digitised observables (R3 pilot, `configs/digitisation/position3_v1.yaml`)

| quantity | pilot | measured (`characterization`, §) |
|---|---|---|
| events with all 4 layers physically crossed | 241 / 1262 (19.1 %) | sample is 4-fold by construction |
| 4-of-4 after digitisation | 241 (fraction 1.000) | — |
| 3-of-4 | 241 (fraction 1.000) | — |
| reco efficiency (track \| all-4) | 1.000 | — |
| multiplicity per layer (L0-L3) | 2.91 / 3.39 / 2.93 / 3.14 | 3.075 / 3.613 / 3.123 / 3.352 (§6) |
| Q_tot, cos(theta_true) > 0.97 | median 9985, mean 10136, 16-84 % 8577-12658 ADC | median 11127, mean 11628 +- 2291, 16-84 % 9757-13468 (§3) |
| sharing ratio r | mean 0.263, range 0.005-0.50 | mean 0.365, range 0.15-0.76 (§4) |
| reco position - true crossing | median 4e-5 cm, 68 % 0.0086 cm | position is a deterministic function of r (§4) |
| angular resolution (space angle) | median 0.21 deg, **68 % 0.81 +- 0.16 deg, 95 % 6.13 +- 2.61 deg** (n = 241) | not derivable from `position3` (§8, §10) |

Uncertainties are 1000-sample bootstrap standard deviations. **Low-statistics
caveat**: 241 tracks, 164 within the 68 % containment; the 95 % value rests on
~12 tracks, hence +-2.6 deg. The sample only spans theta_true 0.5-51.8 deg (the
all-4 selection rejects larger angles), so no theta dependence of the
resolution can be quoted yet.

**Share-capacity caveat (important)**: the 0.81 deg value is the resolution of
this readout *model*, not an independent measurement. The light-sharing model
is the exact inverse of the measured position formula, so the closure is exact
by construction (position residual 86 um) and the observed width comes from
charge noise plus single-bar hits (r below the 3 sigma threshold, which fall
back to the cell-edge estimator, a 0.8 cm step). That is also what produces the
6 deg tail.

The characterization §4 leaves the absolute position phase ambiguous by one
pitch ("cannot be excluded from these files"). Re-running the same pilot with
the alternative phase (`--pitch-phase next_cell`, the §4 pseudocode / §11 #10
reading, which adds one pitch for a right-hand partner) gives
**68 % 3.00 +- 0.13 deg, 95 % 6.61 deg** — i.e. exactly the bar pitch / lever
arm scale `atan(1.6 cm / 31.5 cm) = 2.9 deg` that hypothesis H2 expected.
So the E01 angular resolution is **O(1-3 deg)** with a factor 3.7 systematic
from the unresolved readout phase. This has to be resolved (from the
reconstruction code or a dedicated 3-point/rotated measurement) before any
resolution number is quoted in the paper.

### Tunnel and legacy comparisons (pilot, indicative only)

- Events rows, tunnel on / off = 1.037 +- 0.042; 4-of-4 tracks = 1.008 +- 0.092.
  The vertical tunnel removal is 1.52 m of 28.75 m of rock = 5.3 % of the
  opacity, so the pilot is consistent with H1 but cannot resolve it (the 2M
  runs will).
- Legacy 2-plane rate 3158 / 200k = 1.579e-2 per generated event vs full
  4-of-4 rate 241 / 20k = 1.205e-2 -> the legacy ideal detector overestimates
  the 4-layer coincidence rate by **1.31x** (0.76 of legacy). This is a
  detector-acceptance effect, not a tunnel effect (tunnel off gives the same
  239 all-4 events).
- The `events` ntuple (spec: >= 1 bar) contains mostly grazing events: only
  19.1 % have all 4 layers, 54 % have 1-2 layers, and their median theta0 is
  44 deg (vs 22 deg for the all-4 subset). **The rate map built from `events`
  rows is therefore not a 4-fold coincidence rate**; for the 2M runs the rate
  used for transmission must be the 4-of-4 (or >= 3-layer) subset. This is
  flagged as a decision for the E01 analysis, not changed silently.

---

## 5. Design choices where the spec was ambiguous

1. **Bars "from detector_bars.csv" vs "reuse g4check construction".** The CSV
   corners are rounded to 1e-6 m; adjacent interlocking bars then share their
   slant faces only within rounding, and Geant4 reports ~200 nm overlaps (and
   would take sliver steps). The bars are therefore built with the exact
   parametric g4check construction and the CSV corners are validated against
   the built solids (max 0.62 um) at construction time. Geometry is exactly the
   g4check geometry; 0 overlaps.
2. **CSV frame.** `detector_bars.csv` corners are in the *simulation* frame
   (azimuth 61 deg already applied, as the file header says). They are rotated
   into the detector frame (`Rz(+61 deg)`) for the daughters of the rotated
   envelope.
3. **Light sharing.** The physical path is in one triangular bar (the
   triangles tile the layer), but 87 % of the measured hits are two-bar
   partitions. The digitisation therefore treats the layer total light
   `Q_layer = adc_per_cm * sum(path)` as a pure partition (§11 #3) between the
   crossing readout cell and one neighbour, with the partition ratio obtained
   by inverting the measured position formula (§4), so that r and position are
   consistent and the closure is exact (86 um). Consequences are reported, not
   tuned: the simulated r range [0, 0.5] is narrower than the measured
   [0.15, 0.76], and the charge sums are ~10 % low.
4. **Pitch phase.** The exact fit in §4 (`d = 0.7945 - 1.5945 r` left,
   `d = 0.8 + 1.5945 r` right, residual 8e-15 cm) is the baseline
   (`same_cell`); the §4 pseudocode / §11 #10 reading (one extra pitch for a
   right-hand partner) is `next_cell`. Both are implemented and the resolution
   from both is quoted.
5. **z_cm.** Implemented as `z = zlayer + 1.7 f_apexup` (§5) but, as §5
   requires, it is *not* used as an independent z in the fit: the fit uses the
   layer planes `0, 6.2, 31.5, 37.7 cm`. z_cm is only a diagnostic. Note the
   readout cell index used for the pair is `floor(u/pitch)`; the physical bar
   index is not propagated into the cluster label, so z_cm is indicative only.
6. **edep_per_cm_MIP.** Taken from the *mean* per-layer edep per cm
   (2.043 MeV/cm), not from the mode: the per-bar path of a vertical muon is
   uniform (flat edep), so the mode of the distribution is not a MIP peak; the
   mode of the layer sum (2.98 MeV) is a thin-slab Landau MPV below the mean.
7. **`events` content.** Reported exactly as the spec lists it (>= 1 bar), with
   the true direction taken as the *arrival* direction (the muon travels
   upwards; `-momentum`), the entry position in the detector frame, and the
   before-entry lengths accumulated only up to the envelope boundary.
8. **Spurious hits.** The measured multiplicitiy means are reproduced
   (2.91-3.39 vs 3.075-3.613). The *amplitudes* of the spurious flags are not
   derivable from `position3` (§10), so each is drawn as an electronic
   threshold crossing (`|N(0,sigma)| > 3 sigma`). That is a limitation, not a fit.

---

## 6. Open issues / what blocks the 2M runs

1. **Angular resolution is model-dependent** (0.81 vs 3.00 deg, see §4). Needs
   a decision: quote both, or resolve the phase from a 3-point/rotated
   reference. Do not quote a single resolution number in the paper yet.
2. **Rate definition.** `events` rows (>= 1 bar) are dominated by grazing
   events (81 %). The rate/transmission analysis of R2-R4 must use the
   trackable (>= 3 or 4 layer) subset; otherwise the rate is 5x too high at
   large theta. Needs a decision + an analysis-side filter (the digitiser
   already provides `n_layers` per event, so no rerun is needed).
3. **Per-layer efficiency** is not measurable (§7); the baseline uses 1.0 and
   the 0.95 variant has not been run. The 4-of-4 fraction is 1.000 by
   construction, so it is *not* an efficiency measurement.
4. **Sharing ratio / charge scale**: r is narrower and Q_tot ~10 % low compared
   with the measured sample. This is within the documented calibration
   uncertainty of the light yield (no absolute energy anchor, §3) and must be
   reported as a mismatch (H3), not tuned away.
5. **S4 (noise-only multiplicity)** cannot be evaluated from this ntuple: only
   events with bar energy are stored. It needs a separate trigger-less run or
   an analytic estimate; the spurious-flag rate is already validated by the
   multiplicity match.
6. **S5 (E_min truncation)** still needs the R5 300k run (not a pilot).
7. **S6 (exposure per event identical)** holds by construction: the same
   generator and `gen_disk_radius` are used in R2/R3/R5, so the summary
   exposure per event is identical (same flux integral).
8. `terrain_full.cfg` lives in the gitignored data tree; the committed
   authoritative copy is `configs/geometry/sw_stairs_15m_az61_full.cfg`
   (identical key/values). Use the latter for the 2M runs.

## 7. Ready-to-run commands for the 2M phase (not executed)

```bash
source scripts/g4env.sh
CFG=configs/geometry/sw_stairs_15m_az61_full.cfg
# R3 full, tunnel on
build/sim/megiddo_sim $CFG runs/E01_R3/sim/run.mac -t 32 --out runs/E01_R3/sim/megiddo_rock.root
# R2 full, tunnel off
build/sim/megiddo_sim $CFG runs/E01_R2/sim/run.mac -t 32 --tunnel off --out runs/E01_R2/sim/megiddo_rock.root
# R4 sky
build/sim/megiddo_sim $CFG runs/E01_R4/sim/run.mac -t 32 --sky --emin 0.2 --out runs/E01_R4/sim/sky.root
# R5 E_min check
build/sim/megiddo_sim $CFG runs/E01_R5/sim/run.mac -t 32 --emin 1.0 --out runs/E01_R5/sim/megiddo_rock.root
# digitiser
uv run python tools/analysis/digitise_reco.py runs/E01_R3/sim/megiddo_rock.root -o runs/E01_R3/digi
```

Run macros are copies of `sim/macros/production.mac` with `beamOn` set to
2000000 (R2-R4) or 300000 (R5), seeds 12345/67890.

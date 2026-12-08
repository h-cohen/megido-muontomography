# C01 — Flux calibration from the open-sky measurement

Part of `experiments/specs/PROGRAM_void_capability.md` §2. Status: spec, 2026-12-06.

## Question / decision
What absolute scale k (flux × detector efficiency × selection) and angular-shape correction must the Guan sea-level flux model be multiplied by so that simulation reproduces the measured open-sky detector map? Every T_det in the capability atlas will be quoted in calibrated-flux units using k, and σ_k becomes the normalisation nuisance.

## Hypothesis
After the calibrated digitiser and the same cuts, the simulated open-sky rate agrees with the measurement within ~10%, with a smooth zenith-dependent residual absorbable in one shape parameter.

## Data
- `data/measured/HistsOutSkyRoofPos0_runs37-57.root`: 502.8 h, 14.6 M events, 8.157 Hz. Objects used: `txtyN` (100×100 on [−2, 2]²), `txty`, `altaz` (see `docs/measured_data_characterization.md`).
- **Comparability first (blocking).** The HistsOut producer is not in the repo. Establish from the file contents and characterisation which events enter `txtyN`: the coincidence requirement (4-of-4?), the charge cuts, the angle definition (tx, ty sign and axis convention vs layer XY), and dead time. Choose the simulated selection to match as closely as possible. Every unmatched element is listed as a systematic with an estimated size. If the measured selection cannot be pinned down well enough for an absolute rate (residual ambiguity > 10%), report k as "selection-limited" and STOP, before any fitting.
- Unknowns to flag: roof-position overburden (roof slab material and thickness?) and detector orientation on the roof. `[NEEDS INPUT]` if not derivable. Default: open sky, with the azimuth fitted as a nuisance from the map's φ asymmetry, or marginalised.

## Simulation
- Open-sky mode: the existing `--sky` path, with nothing above the detector. Outside air: **G4_Galactic**, because the atmosphere is in the flux model. This matches E02.
- E_min = 0.2 GeV, θ ≤ 81°. Disk r = 2 m. Run a nested disk check (r = 3 m on 10% of N) to show that the disk captures the acceptance.
- Same digitiser: `configs/digitisation/position3_v1.yaml` (as_fitted). The same reconstruction and the selection that matches the measured one. Binning identical to `txtyN`.
- N: enough that the MC statistical error per used bin is ≤ ½ the data error, and the total is ≥ 2 M selected tracks. Estimate the time first. ≤ 8 threads (E02 holds 32 on a shared machine), ≤ 8 h wall, ≤ 5 GB.
- Seeds recorded. Isolated config/log/pid under `experiments/{configs,logs,pids}/C01_*`; outputs in `runs/C01_*`.

## Fit
- Model: μ_i = T_meas · k · r_i^sim · (cos θ_i)^Δn / ⟨(cos θ)^Δn⟩_sim. Δn is the shape tilt.
  - If the orientation is uncertain, add an azimuthal nuisance.
- Poisson likelihood over bins with adequate occupancy. Exclude bins near the edge of acceptance (sensitivity to geometry). Fit using sim MC error, by Barlow-Beeston-lite or by adding sim variance.
- Report:
  - k ± σ_k (stat, selection syst, disk syst, Δn correlation);
  - Δn ± σ;
  - χ²/ndf;
  - a residual map (data/model) and the 1-D projections in θ and φ;
  - stability across variations: as_fitted vs continuous position mode; charge-cut ±10%; bins excluded vs kept.
- Also report the plain rate ratio (measured total Hz / simulated total Hz) as a cross-check.

## Acceptance
- The comparability section is complete.
- The fit converges, and χ²/ndf < 2 or the residual structure is explained.
- k is stable to < 2% across variations, or the spread is carried as a systematic.
- Writing the records is mandatory (`experiments/results.jsonl`).

## Failure / stop
- If the selection is ambiguous by > 10%, use the "selection-limited" outcome above.
- If the shape residuals show structure beyond one parameter, report it and do not add more parameters without PI approval.
- One recovery retry at most.

## Known limitation (recorded, not fixed here)
Sky muons are mostly 1–4 GeV, while muons under the hill are mostly > 10 GeV. C01 therefore does **not** constrain the high-energy spectral slope. That slope enters E04 as a separate nuisance.

## Artifacts
- `runs/C01_sky_sim/`, `runs/C01_fit/fit.json`, figures `reports/figures/C01_*.png`
- notes `experiments/reviews/C01_notes.md`
- records in `experiments/results.jsonl`

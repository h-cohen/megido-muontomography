# E07 — Multi-station joint detection (Part 2)

Part of PROGRAM §4. Status: spec, 2026-12-06. Depends on: S01 (surrogate accepted), E04 (systematics model, r2 APPROVED), E06 (candidates).

## Question / decision
By combining several stations (one detector moved sequentially is primary, per the user; two detectors at once is secondary), how much better are blind and targeted detection over a single station, as a function of void location and total live time?
- E04 showed a single zenith station is limited by smooth flux/spectrum/density nuisances, whose radial patterns mimic a zenith void, and by small-scale (ℓ ≤ 3 m) inhomogeneity.
- **Hypothesis:** views from different angles break the radial degeneracy, because a void is a localised 3D object while the nuisances are station-correlated in known ways. Shared nuisances (density, spectrum, the inhomogeneity field itself) are then constrained jointly.

## Phase A — tilted-detector support (implementation, no science runs)
- Sim: `det_tilt_deg` / `det_tilt_dir` cfg keys. R = Rz(az) · Rx(∓tilt) applied to the envelope and the bars (`build_geometry` CSV and `DetectorConstruction`); the full inverse in `Actions` (`fDetInv`); envelope centre raised to floor + 0.05 m + z_half (E06 notes).
- Analysis: detector-frame tx/ty with tilt, in `void_detection.py` and in the surrogate/E06 tools.
- Requirements:
  - bit-identical at tilt 0;
  - g4check overlap/chord checks at tilt 30° and 45°;
  - an open-sky tilted pilot reproduces the analytic acceptance × flux;
  - a separate build dir (Geant4 runs are active).

## Phase B — layouts and Geant4 inputs
- **Layouts from E06:**
  - (i) 2 stations;
  - (ii) 3–4 stations along the tunnel;
  - (iii) 4–6 stations including 30–45° tilts aimed at the region of interest.
  
  Pick them by the E06 coverage plus the δz ≈ √2 σ_t z²/b baseline metric (cafeteria §11), maximising stereo angle over the region within 40 m.
- **Per station:** a Geant4 null map (wide window), the surrogate for the void templates, and per-station validation by null closure only. The void anchors remain the S01/E03 ones; one multi-station void anchor is added in E08.
- **Budget:** the null runs, ≈ 3e6 events per station, ≤ 6 stations → estimate from the E03 null60 cost. Cap ≤ 40 h at 32 threads, ≤ 20 GB. Independent review before launch.

## Phase C — joint analysis (no Geant4)
- Joint likelihood over stations.
- **Shared nuisances:** mean density, spectral index, normalisation (if the same detector), and **the 3D inhomogeneity field**: one GRF realisation projected into all stations (E04 machinery, fixed projection).
- **Per-station nuisances:** pose, and the sky dipole orientation.
- **Methods:** (b′) extended jointly; a targeted joint matched filter; a blind 3D scan over void position, calibrated on joint toys (look-elsewhere in 3D).
- **Exposure:** (B) sequential, total time T split over N stations (optimise the split); (A) 2 detectors.
- **Metrics:** L_min(x, y, z; T) over the region of interest at T = 30 d / 90 d / 1 yr total, per layout and per (δ, ℓ), compared with the single station at equal total time. Also the 3D localisation (feeds E08).

## Acceptance / stop
- Phase A: all requirements pass.
- Phase C: calibrated (KS-gated) joint toys.
- Stop adding stations when the marginal L_min gain is < 10% per extra station at fixed total time.

## Artifacts
- `runs/E07_*`
- `experiments/reviews/E07_results.md`
- viewer manifest (mode 3 "Plan a deployment", V7)

## Amendment A (2026-12-06, after review E07_r1)
- **Role of the per-station nulls: closure only.** They validate the surrogate r⁰ per station (frame, rebase, window, overburden) and measure per-station K/M and the normalisation k. The reference map is the surrogate r⁰, which is smooth and MC-free.
- **Run list** (≈ 25.5 h at 32 threads, ≤ 40 h cap; 8 stations allowed, superseding "≤ 6"):
  - nulls for the 5 stations of layout (iii), including sw_stairs, N = 2e6 each;
  - nulls for the 3 untilted stations of (ii), N = 1e6 each;
  - a **multi-station void anchor** for E08: one off-axis void seen from sw_stairs and T00_along_t45p, paired with their nulls (same seeds), N = 2e6 each. This is the first Geant4 test of the R/Rᵀ fix off-axis.
- **Launch order:** the sw_stairs null + anchor first (no rebase); the other stations after their rebase gates pass.
- **Gates before each station launches:**
  - an exact mesh rebaser, with a rebased-vs-original ray-trace identity gate;
  - per-station g4check;
  - fixed and recorded seeds;
  - the per-station overburden range checked against the S(X) validity range (badge it if outside).
- The 0.92 pilot normalisation and its ring profile are carried as a per-station nuisance. T13's floor height is a deployment gate (confirm on site), not a run blocker.

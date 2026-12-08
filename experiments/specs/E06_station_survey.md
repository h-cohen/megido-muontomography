# E06 — Tunnel station survey (geometry only)

Part of `experiments/specs/PROGRAM_void_capability.md` §2. Status: spec, 2026-12-06.

## Question / decision
Where in the tunnel can a detector station sit, and with what azimuth and tilt? What region of the hill does each candidate, and each combination of candidates, view with usable flux and angular diversity? This informs the station layouts chosen for E07/E08 and the candidate set for E09.

## Method (no particle transport)
1. **Candidate stations.** Sample the tunnel floor every ~5 m along its axis. Detector centre at the existing envelope height above the floor, with clearance checked against the tunnel mesh for the 40 × 40 × 38 cm detector envelope plus a margin.
   - Orientations: azimuth along the local tunnel axis and perpendicular to it. Tilt ∈ {0°, 30°, 45°}, toward each of the tunnel sides.
   - Existing positions `configs/positions/{sw_stairs_15m_az61,deepest_floor_az281}.json` must be included and reproduce their stored coordinates.
   - Write each candidate as a position-config-compatible JSON entry: the same schema as `configs/positions/*.json`, plus tilt. Tilt is NOT yet supported by the sim; flag what the sim needs: a rotation of the detector envelope; implement only in a later spec.
2. **Opacity maps.** For each candidate, ray-trace the terrain/tunnel meshes over its acceptance (tan-angle grid as in E02, 3° bins; tilted detectors use the detector-frame grid) → rock path length and opacity X (ρ = 2.3 g/cm³).
3. **Expected rate.** Rate per bin = Guan flux × survival(X). The survival curve is S(X) from the E02/E01 Geant4 null where available; otherwise an analytic CSDA/Groom-table approximation, clearly labelled. Use the open-sky acceptance from the geometry. Absolute scale stays uncalibrated until C01 is done.
4. **Coverage of the region of interest.**
   - Voxel grid: 1 m voxels over the hill volume within 40 m of the tunnel and below the terrain surface.
   - For every candidate and voxel: whether the voxel is inside the acceptance, the expected rate in the bin(s) through it, and the solid angle.
   - Combined metrics for any set of stations:
     - the number of stations seeing a voxel with rate > threshold;
     - the maximum stereo angle between viewing rays (depth resolution proxy);
     - a single-station "detectability proxy" for a 1 m void: (chord-based ΔX) × rate.
   - Provide a function that evaluates these for an arbitrary set of candidates. E09 will reuse it.
5. **Figures.**
   - Plan view of the tunnel with the candidates.
   - Opacity maps for 3 representative candidates.
   - Coverage slices (number of stations and stereo angle) for 2 example layouts: 2 stations, and 4 stations including tilts.

## Validation
- The sw_stairs opacity along the vertical must reproduce the E02 rock path (28.768 m above the detector top) within 1 cm.
- Ray-trace opacity maps must agree with the per-track Geant4 `opacity before entry` from the E02 reference ntuple (binned mean), within 1% where the occupancy is adequate.

## Budget / rules
- CPU only: ≤ 8 threads, ≤ 3 h, ≤ 5 GB.
- Outputs under `runs/E06_survey/`, code under `tools/survey/`, tests under `tests/test_survey*.py`.

## Artifacts
- `runs/E06_survey/{candidates.json, opacity/, coverage/}`
- `reports/figures/E06_*.png`
- `experiments/reviews/E06_notes.md`
- a record in `experiments/results.jsonl`

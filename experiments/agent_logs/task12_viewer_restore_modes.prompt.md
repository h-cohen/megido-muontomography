# Task 12 — Viewer v3.1: restore X-ray, point cloud, heatmap modes and live telemetry; enhance them

**User correction:** the X-ray, point-cloud and live simulated telemetry features "added a lot". Keep them and enhance them. Everything else from task 11 stays as it is:
- the offline bundle
- the `LAYERS` dict
- the compact panel
- the removal of rays, survey, sphere and world box

**Source:** the v2 code was overwritten. It was recovered exactly in `tools/viewer/_v2_recovered/{viewer.js, template.html, verify_viewer.py, README.md}`. Read these against the current `tools/viewer/{build_viewer.py, viewer.js, template.html, verify_viewer.py, README.md}`.
- Port the v2 features onto the v3 code base. v3 is the base; do not revert to v2 wholesale.
- Data the v2 features need that v3 no longer embeds (e.g. vertex arrays for the points, opacity per vertex): add it back via `build_viewer.py` and the `LAYERS` dict.

## Restore (from v2)
- The 4 visual modes for terrain and tunnel, as a compact segmented control in the Scene section:
  - LiDAR Rock Surface
  - X-Ray Cavern Shell
  - Density/Overburden Heatmap, with the elevation option
  - Point Cloud, labelled "mesh vertices"
- The live Subterranean Telemetry panel. Make it collapsible, open by default on desktop and collapsed on phone. It shows:
  - mesh vertex/triangle counts
  - bounding dimensions
  - vertical overburden in m and m.w.e.
  - live overburden toward the camera
  - rock density
  - live camera XYZ and elevation
- Subtle UnrealBloom + ACES, depth fog and the contour floor grid. These were in the user's original style spec. Keep them subtle, with one "Effects" checkbox (default on) so the scene can be viewed plain.
- The Muon Flux Simulation animation, using the real simulated R3/R4 4-of-4 muons, as in v2.

## Enhance (data-faithful only; label every derived number with its source)
1. **Cursor probe.** Hover or tap on the terrain or tunnel to get a probe readout:
   - the picked point in sim-frame coordinates
   - the direction (θ, φ) from the detector to that point
   - the rock length and opacity (m.w.e.) along that line, from `pathlength.npz` with the tunnel carve
   - the simulated R3 4-of-4 rate in that (θ,φ) bin, from `runs/E01_analysis`, labelled "BIASED — pre generator fix"

   Draw the detector→point line while hovering.
2. **Flux animation clock.** Muons replay at the real simulated rate: event times are drawn from the R3 exposure, with a speed multiplier. The telemetry shows "equivalent exposure time" and the running count of 4/4 tracks.
3. **Point cloud.** Point-size slider; colour by elevation or by overburden; optional depth-attenuated size.
4. **X-ray.** Fresnel/rim shading with adjustable intensity; tunnel and detector stay visible through the shell; additive blending without z-fighting.
5. **Heatmap.** Legend with units; isolines at fixed m.w.e. steps in heatmap mode.
6. **Telemetry extra.** Fps and draw-call count. When a void layer exists later, the void count and size; leave a hook only.

## Verify (headless, as before)
- 0 console errors
- checks 14/14
- offline load
- screenshots, ≤ 8 total in `reports/figures/viewer_*.png`:
  - each of the 4 modes
  - a probe hover
  - flux running
  - phone
- Look at them and fix any overlap or clutter. The panel stays compact.
- HTML ≤ 10 MB.
- After the port, delete `tools/viewer/_v2_recovered/` and its contents (only that directory).

## Chromium libraries
Copy the Chromium system libs the verification needs from `/tmp/opencode/pwlibs` to `.cache/pwlibs` inside the repo, and add `.cache/` to `.gitignore` if it isn't there. Update the README and `verify_viewer.py` to use that path, not `/tmp`.

## Rules
- Write only `tools/viewer/**`, `reports/scene_viewer.html`, `reports/figures/viewer_*.png`, `.gitignore` (the `.cache/` line) and `.cache/`.
- Do not touch `sim/`, `runs/` (read-only), `data/` or state files.
- A Geant4 E02 pilot is running. Do not use more than 4 CPU threads; do not kill other processes.
- No git. No subagents.

## Report back (≤ 12 lines)
- size and offline status
- what was restored and added
- checks
- screenshot paths
- issues

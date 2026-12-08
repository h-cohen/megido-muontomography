# Task 13 — Viewer v3.2: make the visuals user-configurable (toggles)

User request: "make more things toggleable so I can choose the visual".

Base: the current `tools/viewer/**` after task 12, which restored the X-ray, point-cloud and heatmap modes plus telemetry. Read `tools/viewer/README.md` and the code first.

Add a collapsible **"Visual"** section to the panel, collapsed by default so the panel stays compact. Each control is independent, persists in `localStorage`, and has a "Reset visuals" button.

## Effects (each its own toggle and/or slider)
- bloom on/off + strength slider
- fog on/off + density
- contour floor grid on/off
- tone mapping (ACES / none) + exposure slider
- background (deep void / plain black / light grey for printing)
- vignette/radial glow on/off (if present)

## Terrain
- mode, already exists (Surface / X-ray / Heatmap / Points)
- opacity
- wireframe overlay on/off
- flat vs smooth shading
- colour by: none / elevation / overburden (m.w.e.)
- heatmap isolines on/off + step

## Tunnel
- show
- mode (Surface / X-ray / Points)
- colour
- opacity

## Detector
- envelope on/off
- bars on/off, per layer X1/Y1/X2/Y2
- bar colour by layer vs single colour
- acceptance cone on/off
- azimuth arrow on/off

## Muons
- true tracks / reco tracks / sky sample, each on/off
- colour by: category / energy / zenith
- line width or opacity
- max tracks shown (slider)
- flux animation: on/off, speed, trail length

## Overlays
- north arrow
- scale bar
- axes gizmo
- probe line on/off
- legend on/off
- telemetry panel on/off
- checks badge on/off

## Camera
- FOV slider
- auto-rotate on/off + speed
- damping on/off

## Presets
- "Presentation" (effects on, HUD minimal)
- "Analysis" (effects off, plain shading, legend + telemetry)
- "Print" (light background, no bloom)

## Constraints
- Panel on a phone: sections are collapsible accordions; nothing overlaps at 390×844 or 1440×900.
- Performance: toggling does not rebuild geometry where avoidable. Switch materials and visibility instead.

## Verify (headless)
- 0 console errors
- checks 14/14
- offline
- exercise every toggle programmatically. Assert no errors and that visible state changes, for example a pixel diff when toggling.
- screenshots: Presentation, Analysis and Print presets, plus phone with the Visual section open. Replace older ones so ≤ 8 remain.
- Look at them.

## Rules
- Write only `tools/viewer/**`, `reports/scene_viewer.html` and `reports/figures/viewer_*.png`.
- At most 4 CPU threads; a Geant4 run is active.
- No git. No subagents.

## Report back (≤ 10 lines)
- size
- toggles added
- verification
- screenshots
- issues

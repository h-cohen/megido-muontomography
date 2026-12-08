# Task 11 — Viewer v3: declutter, minimal, self-contained, simulated data only; ready for void layers

User feedback on v2: "amazing, but clear it from stuff and keep it contained … shouldn't be as crowded, minimalistic, only real (simulated) data".

**Read first:**
- `tools/viewer/README.md`
- `tools/viewer/{build_viewer.py, viewer.js, template.html, verify_viewer.py}`
- `experiments/specs/E02_void_resolution.md` (§Expected artifacts: viewer layers come later)

## Changes

### 1. Self-contained / offline
- Inline three.js 0.169 and the needed addons into the single HTML, so it opens offline by double-click.
- Options:
  - Bundle a small ESM entry with esbuild via `npx esbuild --bundle --minify` (node is fine for the build only).
  - Or inline the modules as Blob URLs in an import map.
- Pin the version and record the sha256 in the README.
- Delete the unused r128 files in `tools/viewer/vendor/` (user-approved) and replace them with whatever the bundle needs.
- Target ≤ 8 MB HTML.

### 2. Content: only simulation inputs/outputs
**Remove:**
- the "X-Ray Cavern Shell" and "Point Cloud Scan" modes
- the decorative depth fog
- the radial glow
- heavy bloom
- the live telemetry panel. Keep a 3-line static info line: overburden m.w.e., rock density, mesh counts.
- the G4 navigator rays
- the generation sphere and world box (move them into the checks panel as text)
- the survey points

**Keep:**
- terrain (solid, with opacity slider; optional colouring by overburden from `pathlength.npz`)
- tunnel
- detector (envelope + 92 bars, one toggle; per-layer toggles inside a collapsed sub-list)
- acceptance cone
- simulated muons (R3 rock: true + reco, toggle; sky muons off by default)
- XYZ clipping
- a north arrow
- a scale bar
- the camera presets
- the HUD-free screenshot

### 3. UI
- One compact collapsible left panel with sections:
  - **Scene:** a few checkboxes
  - **Data:** muons; later, voids
  - **Section:** clipping
  - **View:** presets
- A tiny legend appears only when a coloured layer is visible.
- Checks: a single "Geometry checks 14/14 ✓" badge that expands on click.
- The cyan/amber glass style can stay, but it must be subtle.
- Nothing overlaps on a 390×844 phone or a 1440×900 laptop.

### 4. Extensibility for E02
Restructure the builder so that scenario layers are declared in a small data dict, for example:

```
layers = [{id, group, label, kind: mesh|lines|points|box|map, data, default_on}]
```

Adding the void boxes, void-only muons and excess map later is then just a data addition. Document this in the README. Do NOT add void data now; it doesn't exist yet.

## Verify (headless; same harness as before)
- 0 console errors
- the existing geometry checks still 14/14
- screenshots of desktop and phone overview, a clipped section through the detector, and the muons view → `reports/figures/viewer_*.png`
- Delete stale v2 screenshots that no longer correspond to the viewer. Keep ≤ 6.
- Look at the screenshots and fix anything broken or crowded.

## Rules
- Write only `tools/viewer/**`, `reports/scene_viewer.html` and `reports/figures/viewer_*.png`.
- Do not touch `sim/`, `runs/`, `data/` or state files.
- No git. No subagents.

## Report back (≤ 12 lines)
- HTML size and offline status
- what was removed and kept
- check results
- screenshot paths
- issues

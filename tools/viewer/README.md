# Scene viewer — `reports/scene_viewer.html`

One self-contained HTML file (all scene data and three.js inlined) that shows
the simulated Megiddo scenario on a laptop or a phone. It opens offline by
double-click: no server, no network, no external file.

It draws only simulation inputs and run outputs — terrain, tunnel, detector,
the 4/4 acceptance cone, the sampled R3/R4 muons and the reconstructed tracks,
with the `pathlength.npz` overburden table, the terrain height field and the
E01 R3 4-of-4 rate map. The simulation frame is exact: detector envelope centre
at `(0,0,0)`, X east, Y north, Z up, metres.

**v4** adds a **Studies** section: a data-driven study manifest per experiment
(E02 void scan first), with every study element an independent, persisted layer
toggle, provenance tooltips and VALID / PROVISIONAL / MC-LIMITED / PENDING
badges. The
Baseline (E01) layers are unchanged and remain the default view.

**v5** adds the **Capability Explorer** UX shell on top: a question-driven start
screen and mode bar, a live verdict card for "Is a void detectable here?", the
E02 final analysis (all six sizes, expected vs measured templates, blind + T_det
+ minimum-L), a guided tour, glossary tooltips, "explain this number"
popovers, a spec sheet with PNG/print export, and a geometry-only E06
deployment preview. See **Capability Explorer (v5)**.

**v5.1** adds the **Simulation Experiments** section: one card per experiment
(E02, E04, E06, E07, S01, E03, C01) with a validity badge, the experiment's
scene visuals and its results (tables and inline charts) under the card, each
number with an "explain" carrying the source file and run id. See
**Simulation Experiments (v5.1)**.

**v6** activates mode 2, **"Where can we see?"**: the E03 single-station
detectability volume (one glyph per α, φ, D atlas cell, coloured by L_min at
the selected exposure), a draggable vertical slice fan, a metre colour scale,
and a per-cell card with L_min, the T_det curve, localisation σ_α, rock path X
and the S(X) badge. Q2 blind values are present only as **provisional** values
with their 68 % intervals, styled dashed/striped; α = 50/60° is a hatched
"needs a tilted station (Part 2)" cone. The Simulation Experiments panel now
carries the E03 headline atlas tables/figures and the accepted S01 anchors.
See **Where can we see? (v6)**.

## three.js (inlined, pinned)

| file (in `tools/viewer/vendor/`) | sha256 |
|---|---|
| `three.module.min.js` (three.js **0.169.0**, official minified ES build) | `f7cee3c7533449a1505cc12cb5128b89e3d4fd3d7ea62b05f9f5464a217472ee` |
| `OrbitControls.js` (three.js 0.169.0, `examples/jsm/controls/`) | `80efaadea4f8a636a65fb0bd08bfef62f3d93a0bb94e2e7500f23176c5c07f4e` |

The version is pinned by `THREE_VERSION` in `build_viewer.py`; the hashes are
printed into the page (`meta.three.files`) and listed in the checks panel.

`build_viewer.py` concatenates the two files into **one ES module** that it
inlines in the page:

* the single `export{…}` statement of the minified build is rewritten into a
  `const THREE = {…}` namespace object;
* the addon's bare `import … from 'three'` is replaced by a destructuring of
  the same names from that namespace.

The result has no imports, no import map and no `<script src>`, so there is
nothing to fetch at run time.

**Bloom and effects.** The three.js addon chain (`EffectComposer` /
`UnrealBloomPass` / `OutputPass`) is *not* vendored. The viewer implements the
same effect in about 80 lines: the scene renders into a half-float render target
(where three disables tone mapping and sRGB output), a bright-pass extracts
highlights into a half-resolution target, two separable gaussian blur passes
run, and a composite pass adds the bloom, applies ACES filmic or linear tone
mapping with the exposure setting, a radial vignette and sRGB, as `OutputPass`
would. Bloom, vignette, fog, tone mapping and the contour floor are now
independent switches in the **Visual** panel; the post chain is only used when
bloom or the vignette is on, so a plain render stays cheap.

## Build

From the repository root:

```bash
uv run python tools/viewer/build_viewer.py
```

It reads (repo-relative, never modified):

* `configs/geometry/sw_stairs_15m_az61_full.cfg`: frame, detector placement,
  azimuth, envelope, generator settings, world size, rock material/density;
* `data/geometry/sw_stairs_15m_az61/{terrain.tmesh,tunnel.tmesh,detector_bars.csv,pathlength.npz}`;
* `runs/E01_R3/sim/megiddo_rock.root` + `runs/E01_R3/digi_as_fitted/tracks.npz`;
* `runs/E01_R4/sim/sky.root` + `runs/E01_R4/digi_as_fitted/tracks.npz`;
* `runs/E01_analysis/e01_defocus.json` (R3/R4 4-of-4 truth rate map, exposure);
* every study manifest in `tools/viewer/studies/*.json` and the E02 run
  outputs named there (see **Studies**);
* `runs/E02_analysis_final/bin3p0_known/{templates.npz,void_detection.json}`,
  `runs/E02_analysis_final/summary/{T_det_table,min_detectable_L}.json`,
  `runs/E02_void_centre.json` (the capability payload, `study_capability.py`);
* `runs/E06_survey/{candidates,survey_summary}.json` and `coverage/*.npz`
  (mode 3, geometry-only preview);
* every experiment manifest in `tools/viewer/studies/*.json` with
  `"panel": "experiments"` and the run outputs named there
  (`study_experiments.py`, see **Simulation Experiments (v5.1)**);
* `runs/E03_atlas/e03_atlas.csv` (and `schema.json`) for mode 2
  (`study_atlas.py`, see **Where can we see? (v6)**).

Two files are read only to compute checks and are **not** embedded:
`runs/E01_pilot_s2_g4check/rays_g4.csv` (G4 ray table vs `pathlength.npz`) and
the RTK survey `.dbf` (points against the terrain surface).

It writes `reports/scene_viewer.html` — about **10.9 MB** (limit 25 MB), of which
0.7 MB is three.js, about 2 MB the terrain mesh, about 1.9 MB the R3+R4 4/4
muon sets, 0.5 MB the per-vertex overburden values, about 0.6 MB the E02 layer
payloads, about 0.5 MB the capability payload (six sizes × two template
families, curves, T_det table, E06 stations), about 0.13 MB the E03 atlas
payload, about 0.6 MB the E03/S01 experiment figures and about 60 kB the
experiment payload.

Geometry fidelity:

* Bar corners are the exact `detector_bars.csv` values; the tunnel mesh is exact.
* The terrain keeps every triangle inside the ±60 m box around the detector.
  Beyond it, vertices are clustered on a 2.5 m grid (115 214 rendered
  triangles). The maximum float32 vertex error near the detector is 1.9 µm.

## Capability Explorer (v5)

The v5 shell answers "can we see a 1 m void above the detector, and how long
would it take?" without reading docs. The page opens on a **start screen** with
three question-driven modes; a **mode bar** stays on top afterwards.

| mode | state | what it does |
|---|---|---|
| **1. Is a void detectable here?** | **active** | Click or drag the void box in the hill, set its size (0.3–2 m, snapped to the six measured sizes) and the exposure (1 d – 10 yr). The verdict card shows targeted and blind detectability as green/amber/red, the T_det table, the σ_sys selector (0/1/2/5 % + floor), the expected deficit map and a seeded pseudo-experiment. |
| **2. Where can we see?** | **active (v6)** | The E03 single-station atlas: one glyph per (α, φ, D) cell coloured by Q1 L_min at 30 d / 90 d / 1 yr, 3σ / 5σ, nominal / optimistic flux; a draggable φ slice fan; Q1/Q2 with Q2 provisional only; a cell card and the metre legend. α = 50/60° is a hatched "needs a tilted station (Part 2)" cone. |
| **3. Plan a deployment** | **geometry-only preview** | Draws the 142 E06 candidate stations (5 m spacing, tilts 0/30/45°) over the X-ray tunnel, highlights the existing sw_stairs station, and shows the ray-traced 2-/4-station coverage fractions. Labelled **GEOMETRY ONLY**: no muon transport and no detection claim. Full mode with E06–E09 — viewer V7. |

### Where can we see? (v6)

Mode 2 reads `D.atlas`, built by `study_atlas.py` from
`runs/E03_atlas/e03_atlas.csv` (76 234 rows; schema in
`runs/E03_atlas/schema.json`). One glyph per atlas cell (123 cells:
α ∈ {0,10,20,30,40,45}°, 8 site azimuths, D/D_rock ∈ {0.25,0.5,0.75}) sits at
its true void position `D·(sinα sinφ, sinα cosφ, cosα)` and is coloured by the
selected Q1 L_min (3σ stored; 5σ derived by the atlas' own log-L interpolation
of `T_det_5σ(L)`), on a 0.5–2.6 m scale. Grey = nothing ≤ 3 m. α ≥ 40° cells
carry a dashed ring and are printed `≥ L_min` with a **LOWER LIMIT** badge.
α = 50/60° was not computed (no horizontal-station acceptance); a hatched cone
and label say *"needs a tilted station (Part 2)"*.

The **draggable φ slider** rotates a vertical slice plane through the field,
drawn as a coarse coloured fan in (α, D). Clicking a sphere (or the fan) opens
the cell card: L_min, T_det(3σ/5σ) at L = 2 m, σ_α and ΔD at 90 d, rock path
X, the S(X) badge, a T_det(L) mini-chart and **explain** (the exact csv row,
`runs/E03_atlas` and the records). Every value is recomputed for the selected
exposure (30 d / 90 d / 1 yr), significance (3σ / 5σ), depth fraction and flux
scenario (nominal or ×1.637 optimistic).

**Q2 (blind).** The toggle is present, but every Q2 row is `viewer_safe=false`
and the page shows it only as **PROVISIONAL**: `≈ L_min [68 % interval]`, the
table has a striped `.prov` style, a dashed reason box quoting
`E03_atlas_r1` (a (b′) linearisation floor, not a null-shape problem), and the
3-D glyphs are wireframe. A Q2 value is never printed as a validated number.

The one-line answer at the top is generated from the field, e.g. *"At 90 d
this detector finds a 1.2 m void straight above and 1.7 m at 30°; at 45° the
reach is 2.2 m in 4/8 azimuths; the grey cells see nothing under 3 m."*

### The verdict card

The card is bound to the **E02 location only** (directly above sw_stairs,
14.60 m up the vertical). Clicking the hill moves the void box; a location more
than 5° off the vertical replaces every number with *"Not yet simulated in this
card — see mode 2"* (the E03 atlas) and a **Snap to the computed E02 location**
button. Nothing is extrapolated.

* **Size** — six measured sizes; the slider snaps to the grid and says so.
* **Exposure** — detector live time, 1 d … 10 yr (log slider).
* **σ_sys** — 0 / 1 / 2 % (nominal) / 5 % / floor; every T_det and status
  recomputes.
* **Template family** — *expected* (the claim family) or *measured*
  (badged **MC-LIMITED**, shown but not a claim). The mini deficit map and the
  3D dome map follow the selection.
* **T_det table** — targeted 3σ/5σ, blind 50 %/90 %, and the optimistic
  ×1.637-rate column with a **SYS** flag wherever the optimistic bracket is a
  lower bound (systematics-dominated).
* **Pseudo-experiment** — one seeded Poisson realisation of the final template
  at the chosen T, with counts, max |Z| and bins above 3σ; the map is also
  drawn on the dome.

Everything numeric carries a badge and an **explain** link. The popover shows
the formula in words, the inputs, and the run id/file (e.g.
`runs/E02_analysis_final/bin3p0_known` → `summary/T_det_table.json`).

### Guided tour, glossary, spec sheet

* **Tour** — 6 steps in mode 1 (the last one highlights the Simulation
  Experiments panel), 1 step in mode 2 and 3 in mode 3; skippable,
  re-openable with **?**, and `tourSeen`/`startSeen` are remembered in
  `localStorage['megiddo.viewer.cap.v1']`.
* **Glossary** — 18 dotted-underlined terms (Z, σ, T_det, targeted, blind,
  σ_sys, opacity, transmission, MC-limited, exposure, deficit, GRF /
  inhomogeneity, stereo angle, δz, closure, line-of-sight ambiguity, lower
  limit, viewer-safe/provisional) with a hover/focus
  tooltip; the same text is in the spec sheet.
* **Spec sheet** — detector (4 × 23 bars, 3.05° as_fitted, acceptance
  46.1°/55.8°), C01 status (nominal 0.1327 Hz, optimistic 0.2172 ± 0.0177 Hz,
  s = 0.86 ± 0.02 open question), the systematics scenarios, exposure
  assumptions, validity badges and per-size run provenance. **Print** uses the
  browser print dialog; **PNG** draws a 1240 × 1750 slide and downloads it.

### Layout

Mode bar on top; verdict card on the right; the 3D scene in the centre; the
left panel is now the **Layers & visuals** drawer (the old Scene, Studies,
flux, section, Visual and View sections, unchanged). On a phone the mode bar
wraps and the verdict card becomes a scrollable bottom sheet; opening the
Layers panel hides the shell so the controls are not blocked.

## Simulation Experiments (v5.1)

A separate collapsible panel (right of the layers drawer, also toggled by the
**Experiments** button in the mode bar) lists one card per experiment. A card
shows the id, the title, a validity badge and a one-line purpose. Selecting a
card:

* shows that experiment's **scene visuals** in the 3D view. Only the selected
  experiments' objects are visible; with **keep others** on, several overlay.
  The selection, the keep flag and the active layout per experiment persist in
  `localStorage['megiddo.viewer.experiments.v1']`.
* opens its **results under the card**: tables, notes and an inline chart.
  Every numeric cell is an *explain* button: the popover shows the method, the
  inputs, the source document and the run id (`runs/...`). Blocks carry their
  own provenance line.

Selecting a card also restores a documented camera and, for the underground
experiments, a low terrain opacity / X-ray tunnel, because the stations and
voids are inside the hill. Nothing else in v5 changes: modes, the verdict card,
the spec sheet and the E01/E02 study layers behave as before. The tour gained
one step and the glossary four terms (GRF / inhomogeneity, stereo angle, δz,
closure).

| id | title | badge | scene visuals | results |
|---|---|---|---|---|
| E02 | Zenith void scan | VALID (model template) | six void boxes + the expected Δr dome (R 18 m) | T_det table, minimum-L vs exposure table + chart, the measured-templates-MC-limited caveat |
| E04 | Realistic rock-model errors | PROVISIONAL (approved r2) | none (the GRF cubes are not embedded) | blind L_min per (δ, ℓ) at 30 d / 90 d / 1 yr, method note |
| E06 | Tunnel station survey | VALID (geometry only) | 142 candidate stations + the 4-station coverage slice at z = 15.5 m | coverage table, mesh-vs-Geant4 validation |
| E07 | Multi-station layouts | RUNNING (Geant4) | layouts (i)/(ii)/(iii) with tilted detector boxes at the re-sited positions + the E08 anchor void | coverage / stereo / δz table, layout switch, run plan |
| S01 | Fast model validation | ACCEPTED | none | nine-term joint a = 1.107 ± 0.062, per-anchor table (L4/L3), amplitude figure |
| E03 | Off-zenith atlas | VALID (Q1 ≤ 30°) / PROVISIONAL (Q2) | the a30cross anchor void + its generator window | Q1 L_min(3σ) headline table + Q2 provisional table with intervals + three atlas figures |
| C01 | Flux calibration | OPEN QUESTION | none | s = 0.86 finding, nominal vs calibrated rate, plane-spacing question |

**Manifest.** Each experiment is one file `tools/viewer/studies/<id>.json` with
`"panel": "experiments"` (E02's card is `E02_experiment.json`, because
`E02.json` is the v4 study manifest):

```json
{"id": "E07", "panel": "experiments", "order": 40,
 "title": "Multi-station layouts", "badge": "RUNNING",
 "badge_note": "geometry only · runs pending", "badge_class": "planned",
 "purpose": "...", "status": "...", "doc": "experiments/reviews/E07_plan.md",
 "run": "runs/E07_layouts", "sources": ["experiments/reviews/E07_plan.md",
 "runs/E07_layouts/layouts.json", "runs/E07_layouts/task42_positions.json"],
 "scene": {"builder": "e07"}, "camera": {"pos": [35.7, -52.9, 132.3], "target": [-8, 4, 0]},
 "reveal": {"terrainOpacity": 0.12, "tunnelMode": "xray", "tunnelOpacity": 0.25},
 "results": [{"type": "note", "text": "..."},
             {"type": "gen", "name": "e07_layouts"}]}
```

`build_viewer.py` separates these manifests from the study manifests, and
`study_experiments.py` builds the scene items and the result blocks from the
run outputs (`gen` names map to generators: `e02_tdet`, `e02_minl`,
`e02_minl_chart`, `e04_lmin`, `e06_coverage`, `e06_validation`, `e07_layouts`,
`s01_checks`, `e03_closure`, `c01_findings`). `scene.builder` is one of `e02`,
`e06`, `e07`, `e03` or `null`.

**Missing sources → PENDING.** If any path in `sources` is absent, the card is
drawn with a **PENDING** badge, the missing path and no scene or numbers. A
generator that fails is skipped and reported as "no data (PENDING)" — nothing is
invented. The verifier writes a throwaway experiment manifest with a missing
source and asserts this in a temporary rebuild (the shipped page is untouched).

**Numbers.** Every value in a results block comes from the run file or the
review document named in that block; the E02 tables read
`T_det_table.json` / `min_detectable_L.json`, E04 `E04_summary.json`
(`lmin.*.bp_gp`), E06 `validation.json` + `coverage/*.npz`, E07
`layouts.json`, S01 `validation.json` (+ the E03 S(X) v2 recheck), E03
`null60_closure.json` / `S_fit_v2.json`. C01's numbers are the review's §6–7
values. Values that the sources call unreachable are printed `nr` / `—`, and
nothing is extrapolated off-zenith or from a geometry proxy.

**Refresh.** Edit the manifest's `sources`/`doc`/`run` (or add a new manifest)
and rebuild; a new frozen analysis becomes visible without touching the viewer
code.

## Visual panel (v3.2) — user-configurable look
A collapsible **Visual** section at the bottom of the left panel (collapsed by
default, so the panel stays compact) holds every appearance control. Each row
is independent, writes to one `VIS` object and persists in `localStorage`
under `megiddo.viewer.visual.v2`; **Reset visuals** restores the defaults.
Sub-groups are themselves collapsible accordions (Effects, Terrain, Tunnel,
Detector, Muons, Overlays, Camera), which keeps the phone layout usable.

| group | controls |
|---|---|
| Effects | bloom on/off + strength; fog on/off + density; contour floor; tone mapping ACES/none + exposure; background deep void / plain black / light grey; vignette on/off + strength |
| Terrain | mode Surface/X-ray/Heatmap/Points; opacity; wireframe overlay; smooth/flat shading; colour by none/elevation/overburden (m.w.e.); heatmap isolines on/off + step |
| Tunnel | show; mode Surface/X-ray/Points; colour; opacity |
| Detector | envelope; all bars; per-layer X1/Y1/X2/Y2; bar colour by layer or single; 4/4 acceptance cone; detector +Y azimuth arrow |
| Muons | true R3 / reconstructed / R4 sky; colour by category/energy/zenith; line opacity; max tracks shown (draw range); flux on/off, speed, trail length |
| Overlays | north arrow; scale bar; axes gizmo; probe line; legend; telemetry; checks badge |
| Camera | FOV; auto-rotate + speed; damping |

The three **visual presets** (Presentation, Analysis, Print) only write into
that same object: Presentation = bloom/fog/vignette on, HUD minimal; Analysis =
effects off, flat shading, axes + legend + telemetry; Print = light grey
background, no bloom, no vignette. Toggles change materials, uniforms,
`visible` flags and draw ranges — no geometry is rebuilt.


## Visual modes (terrain; the tunnel has its own mode)

A compact 2×2 segmented control in the Scene section selects one of four
terrain modes; the Visual panel's Tunnel mode (Surface / X-ray / Points) is
independent. All are data-faithful:

* **LiDAR rock surface** — the lit terrain and tunnel meshes, elevation ramp
  with a 2 m band/grain shading (visual only, labelled).
* **X-ray shell** — additive Fresnel/rim shader with an intensity slider. The
  tunnel, detector and tracks stay visible through the rock; no depth writes,
  so no z-fighting.
* **Heatmap** — per-vertex line-of-sight opacity from the detector in m.w.e.
  (bilinear read of `pathlength.npz`, which has the tunnel carved out), or
  elevation. Legend with units; grey = below the horizon (no table), lilac =
  ray leaves the 500 m crop (lower bound); white isolines at 100/200/400/600
  m.w.e.
* **Point cloud** — the mesh vertices (LiDAR-derived, *not* the raw scan) for
  both meshes; point-size slider, colour by elevation or overburden, optional
  depth-attenuated size.

## Cursor probe

Hover (or tap on a phone) on the terrain or tunnel. A line is drawn from the
detector to the picked point and a read-out appears at the top:

* the point in sim-frame coordinates and altitude;
* the detector→point direction θ, φ;
* the rock length [m] and opacity [m.w.e.] along that line from
  `pathlength.npz` (tunnel carved);
* the simulated R3 4-of-4 truth rate in that (θ, φ) bin from
  `runs/E01_analysis/e01_defocus.json`, **labelled BIASED — pre generator
  fix** (the absolute rate predates the generator-defocusing fix in
  `DECISIONS.md`; the map is 5° × 10° bins).

## Muon flux replay

The **Muon flux** switch animates the real simulated R3 (rock) or R4 (sky)
**4-of-4 truth muons** — every event with `n_layers_primary == 4`, not a
hand-picked subset. Each track runs from its true terrain exit to the envelope
entry point and on through the bars along its true arrival direction.

Every event carries an arrival time drawn uniformly from that run's exposure
(R3: 22 538 events / 69 208.8 s = 0.3257 Hz; R4: 26 983 / 16 190.2 s = 1.667
Hz). The clock therefore replays **at the simulated rate × the speed slider**;
the telemetry and the flux line show the equivalent exposure time and the
running count of 4/4 tracks, and how many of the drawn tracks crossed bars in
all four layers (geometric check, ~99 %).

## Layers (`LAYERS` in `build_viewer.py`)

Everything in the scene is declared in one small list; the viewer builds one
object per entry and generates its checkbox from the same entry:

```python
{"id": "terrain", "group": "Scene", "label": "Terrain", "kind": "mesh",
 "data": "terrain", "default_on": True, "swatch": "#b9a67e"}
```

| key | meaning |
|---|---|
| `id` | unique key, also the checkbox element id (`ly-<id>`) |
| `group` | panel section, `Scene` or `Data` |
| `label` | checkbox text |
| `kind` | builder: `mesh`, `map`, `group`, `lines`, `box`, `floor` |
| `data` | payload key (`D.mesh…`) |
| `default_on` | initial visibility (the Visual panel may override it) |
| `swatch`, `legend` | optional legend colour / legend items (`{"items":[…]}`) |

`kind` maps to a builder in `viewer.js` (the `BUILD` object): `mesh` is a lit
vertex-coloured mesh, `map` a mesh coloured by a scalar field, `group` the
detector, `lines` the cone / north arrow / muon sets, `box` an axis-aligned
wireframe box from `data.center`/`data.size`, and `floor` the contour floor
built from `data` (the terrain height grid). The detector bar layers and the
terrain colouring live in the Visual panel now, so the layer list stays short.

**Studies.** The E01 layers above are the Baseline study. Each further study is
declared in `tools/viewer/studies/*.json`; see **Studies (v4)** below.

## Studies (v4) — data-driven experiment layers

The left panel has a collapsible **Studies** section. A segmented selector
switches between **Baseline (E01)** and **E02 void scan**. The Baseline pane
holds the same Scene/Data layer rows as before (the default view is unchanged);
the E02 pane holds every void-study element as an independent toggle. The
Scene-context rows (terrain, tunnel, detector, cone, north, floor) are repeated
at the top of the E02 pane and share state with the Baseline rows, so the rock
context stays available in both studies.

### Manifest and refresh procedure

`tools/viewer/studies/E02.json` declares the study:

```json
{"id": "E02", "label": "E02 void scan", "builder": "e02_void_scan",
 "controls": [ {"id": "L", "type": "select", "options": [2.0, 1.5, 1.0, 0.7, 0.5, 0.3]} ],
 "layers": [
   {"id": "e02_void_L2.0", "group": "Voids", "label": "Void L = 2.0 m",
    "kind": "box", "badge": "VALID", "show_if": {"size_in": "sizes"},
    "prov": {"run": "runs/E02_void_L2.0", "n_events": 2095,
             "exposure_s": 14169.5, "source": "..."},
    "sources": ["runs/E02_void_centre.json"]}
 ]}
```

For every manifest in `tools/viewer/studies/`, `build_viewer.py` checks the
`sources` of each layer. If all files exist, the layer's builder
(`tools/viewer/study_e02.py`) runs and its payload is embedded; if any source
is missing, the row is still created but disabled, with a **PENDING** badge and
the missing path in its tooltip. A layer with `"kind": "none"` is a pure
placeholder row (the current `runs/E03_void_scan/...` off-zenith entry).

**Refreshing the viewer** after new runs land is only this:

1. point the manifest's `sources` (and `prov.run/n_events/exposure_s`) at the
   new run directories, e.g. `runs/E02_void_L1.5/digi/tracks.npz`;
2. `uv run python tools/viewer/build_viewer.py`;
3. reload the page. New sizes stop being PENDING automatically once their
   files exist; no viewer-code change is needed. The capability payload reads
   `runs/E02_analysis_final/` and `runs/E06_survey/` directly
   (`study_capability.py`), so a new frozen analysis is a rebuild too.

### E02 layers

| group | layers |
|---|---|
| Voids | one box per L ∈ {2.0, 1.5, 1.0, 0.7, 0.5, 0.3} m at the exact sim placement (centre z 14.6009 m, rot 61°), all six with final paired runs (solid, VALID); a **show sizes** multi-select hides individual boxes |
| Generator | old disk r 0.479 m, chosen disk r 2.0 m, Stage-0 scan disks r 0.5/1/2/3 m (each 3D-labelled with its measured 4/4 rate ± stat), targeted disks R_t(L, m_s = 0.5 m) at the void, θ_t = 16.81° cone |
| Nested check | generation impact radii of the 229 detected tracks of `nested_r3` (all ≤ 1.80 m) and the 2 m circle. The generation azimuth is not stored in the ntuple, so the points use the entry azimuth: the radial distribution is exact, the angle is the entry one |
| Paired muons | reference, void-run, flip (detected in one run only / bin changed) and void-crossing tracks, all MIP 4/4, for the selected L; a **directions** selector switches true ↔ reco |
| Excess map | Δr and Z per 3° (t_x, t_y) bin for **all six final sizes**, measured **and** expected (the *template family* control); plus the smoothed full-acceptance null r⁰ map and its occupancy; drawn on a dome at 18 m or back-projected onto the plane at the void depth; a colour legend shows the units, the family and its badge |
| Pseudo-experiment | the seeded Poisson toy map (see below) |
| Detection | the collapsible 2D overlay with Z_A(T), the two-family T_det table and the minimum-L chart |
| Location scan | the E03 off-zenith placeholder (PENDING, disabled) |

Every row carries a badge — **VALID** (measured/model, not MC-limited),
**PROVISIONAL** (pilot/diagnostic or superseded), **MC-LIMITED** (measured
template MC error > 20 %, not a detection claim) or **PENDING** (no run) — and
a tooltip with the source file, run id, N events and exposure. The E02 study
now uses the final paired runs for all six sizes; the pilot curves are gone. The selection (sizes, L, directions,
projection, σ_sys, template family, exposure) persists in `localStorage` under
`megiddo.viewer.studies.v1`; layer visibility persists with the other layers
under `megiddo.viewer.visual.v2`.

### Detection panel and pseudo-experiment (final analysis)

The detection panel (toggle in the **Detection** group) is a 2D overlay driven
by `runs/E02_analysis_final/bin3p0_known`:

* **Z_A(T)** for all six sizes and the selected σ_sys ∈ {0, 1, 2, 5} %: the
  **expected** (validated-model) curves are solid; the **measured** Geant4
  curves are dashed with their ±relative-MC band and are badged
  **MC-LIMITED**; the selected size is drawn thicker and the current exposure
  is a vertical marker.
* the **T_det table** in two blocks (expected / measured) with targeted
  3σ/5σ, blind 50/90 % and the optimistic 3σ column, plus the blind status.
* **minimum detectable L vs exposure** (7 d, 30 d, 90 d, 1 yr) for targeted
  3σ (nominal and optimistic) and blind 50 %, from
  `summary/min_detectable_L.json`.

The **exposure** slider spans 1 h → 10 yr log-spaced and prints the expected Z
per size at that T. **Pseudo-experiment** draws one Poisson toy map at that T
from `r0 + dr` of the selected family, converts each bin to a significance
`(n − b)/√(b + (σ_sys b)² + (σ_tpl s)²)` and replaces the smooth template map
with the toy. The seed is shown and reproducible (toy #n uses
`seed + 7919 n`); the legend says *toy from <family> template*.

The telemetry panel's `study` and `voids` rows show the active study, the void
count, their total volume and the selected L.

## What is on screen

* **Terrain** — solid LiDAR-derived surface, transparency slider; the Visual
  panel selects smooth/flat shading, a wireframe overlay, and colour by
  elevation or by overburden (m.w.e.) without leaving the rock surface.
* **Tunnel** — the exact LiDAR cavity mesh; its own Surface / X-ray / Points
  mode, colour and opacity.
* **Detector** — envelope plus all 92 bars in their true corners; the envelope
  and each bar layer (X1, Y1, X2, Y2) can be hidden independently, and the bars
  are coloured by layer or with one colour.
* **4/4 acceptance cone** — the geometric limit θmax(ψ) from the bar layout:
  46.1° along the detector axes, 55.8° on the diagonals.
* **Detector +Y azimuth arrow** — a 15 m arrow with the cfg azimuth, toggleable
  independently of the north arrow.
* **Muons R3 rock** — 400 sampled events, coloured by category, energy or
  zenith; still drawn from the envelope entry point along the true arrival
  direction for the recorded terrain+tunnel step length.
* **Reconstructed** — 150 signal tracks from `digi_as_fitted`.
* **Muons R4 sky** — the open-sky sample, off by default.
* **Contour floor** — terrain elevation contours (2 m, bold every 10 m) and a
  10 m grid from the build-time height grid, at the terrain base; an
  independent toggle in the Visual panel.
* **Section** — X, Y and Z planes (slider, exact number box, flip), with the
  cut interior filled by the terrain back faces.
* **View** — overview, top, up axis, tunnel, detector, void, reset, plan,
  side, POV.
* **North arrow**, **scale bar**, **axes gizmo**, **probe read-out**, **3-line
  info line** — each toggleable in the Visual panel.
* **Subterranean telemetry** — collapsible panel (open on desktop, collapsed on
  phones, `Tel` button): mesh vertex/triangle counts, bounding dimensions,
  vertical overburden in m and m.w.e., live overburden toward the camera, rock
  density, camera XYZ and elevation, fps and draw calls, flux clock and the
  void hook.
* **Legend** — only when a coloured layer/mode is visible (cone, muons, reco,
  heat ramp with units, elevation or overburden colouring, point-cloud ramp,
  energy/zenith muon ramp); independently toggleable.
* **Screenshot** — "Shot" downloads a PNG of the canvas only (no HUD); key `H`
  hides and restores all HUD elements.
* **Layout** — one compact left panel, a telemetry panel bottom right, a checks
  badge top right. Nothing overlaps at 390×844 or 1440×900 (asserted by the
  verifier).

In Baseline the generator sphere/disk and the Geant4 world box are **not
drawn**; they are described in text in the checks panel. The E02 study draws
the generator disks, the targeted disks and the θ_t cone as study layers.

## Build-time checks (also shown in the viewer)

All 14 checks are computed from the same inputs in `build_viewer.py` and shown
by clicking the `Geometry checks 14/14 ✓` badge:

* closedness of both meshes;
* vertical rock cover above the tunnel;
* envelope clearance inside the tunnel;
* all 92 bars inside the envelope;
* detector azimuth from the bar layout against the cfg;
* generator-disk coverage of the envelope over θ = 0–81°;
* bar layer z from the CSV;
* the G4 ray table against `pathlength.npz`;
* sha256 of the four `DATA.md` geometry files (the hashes are verified, not
  copied);
* terrain inside the world box;
* RTK points against the terrain surface;
* `pathlength.npz` density against the cfg rock density;
* reco vertex on the true track (bias < 3 mm).

## Verification (headless Chromium, offline)

```bash
uv run --with playwright python -m playwright install chromium
uv run --with playwright python tools/viewer/verify_viewer.py
```

The browser context is created with `offline=True`, so a pass also proves the
page needs no network; any failed request is an error.

Chromium's system libraries (`libnspr4.so`, `libnss3.so`, `libnssutil3.so`,
`libasound.so.2`, …) are expected in **`.cache/pwlibs/usr/lib/x86_64-linux-gnu`**
inside the repository (copied from `/tmp/opencode/pwlibs`; `.cache/` is
gitignored). The script adds that directory to `LD_LIBRARY_PATH` by default;
set `PW_LIBS=/path/to/libs` to override it.

What the script does:

* asserts the HTML has no `<script src>`, `<link>`, `@import`, import map or
  CDN reference and is ≤ 25 MB;
* loads the page, waits for the first frames, asserts 0 console errors, the
  `Geometry checks 14/14 ✓` badge, 14 passing checks and 10 embedded files;
* writes a throwaway manifest whose only source is missing, rebuilds the viewer
  to a temporary file and asserts that the layer is embedded as `pending:true`
  (the real `reports/scene_viewer.html` is untouched); the shipped page also
  carries the `runs/E03_void_scan` placeholder as a live PENDING example;
* **capability start/tour**: asserts the start screen, the three mode cards,
  mode 2 enabled with its atlas/provisional note, walks the tour (step 1 → 2,
  progress dots), skips it, checks `tourSeen`/`startSeen` in localStorage and
  re-opens it with **?**;
* **mode 1**: default state, the glossary (11 terms), the size/exposure
  sliders (live labels + pixel change), the σ_sys and template-family
  selectors, the MC-LIMITED badge on the measured map, the deficit map on the
  dome, the pseudo-experiment (T = 90 d, L = 1.5 m: counts, seed, layer on),
  the "explain" popover (run id `runs/E02_analysis_final/bin3p0_known`), the
  glossary tooltip, and the verdict/top-right/telemetry/mode-bar non-overlap at
  1440 × 900;
* **mode 2**: activates the E03 atlas, checks the answer/legend, tasks 9–11,
  all five controls, the slice rotation and the provisional styling;
* **mode 3**: activates the geometry-only preview, checks the X-ray scene, the
  142 candidates, the 57.5 % / 85.7 % coverage numbers and the GEOMETRY ONLY
  label;
* **spec sheet**: all required values (4 × 23 bars, 3.05°, acceptance, C01,
  s = 0.86, nominal/optimistic rate, systematics, badges), the PNG download,
  and close;
* asserts the Visual section starts collapsed, opens it, finds all 50 controls
  and exercises every one through `viewerApi` with a canvas hash; exercises the
  three visual presets, all four terrain modes, the section planes, the view
  presets, the probe, the 4/4 flux replay, the HUD-free screenshot and the
  desktop/phone layouts;
* **Studies**: switches Baseline ↔ E02, asserts the pane swap, the 24 E02 rows
  and four badge classes, the disabled E03 row and the provenance tooltip; then
  toggles every active E02 layer with a canvas hash, the selected-L and
  true/reco switches, the show-sizes multi-select, the dome/plane projection,
  σ_sys, the exposure slider and the seeded toy; opens the detection panel and
  checks both charts and the two-family T_det table;
* **mode 2 (E03 atlas)**: the field, 123 cells, the generated answer, the
  metre legend, tasks 9–11 below, the Q1 cell card and T_det canvas, the Q2
  provisional table/intervals/reason, the α ≥ 40° lower-limit badge, the
  hatched tilted-station card, all five controls and the slice rotation, the
  mode-2 tour and the desktop shot;
* **eleven-task usability script**, with the shown answers checked against
  `experiments/reviews/E02_results.md` and `runs/E03_atlas/e03_atlas.csv`:
  1. T_det for a 1.0 m void at targeted 3σ: **53.5 d** (σ_sys = 0);
  2. smallest void detectable in 30 d at the nominal 2 %: **1.5 m**
     (blind: none in the grid);
  3. pseudo-experiment at T = 90 d, L = 1.5 m: a seeded toy with > 10³ counts,
     the layer on and the read-out showing 90 d;
  4. "explain" on that T_det: the popover shows
     `runs/E02_analysis_final/bin3p0_known`;
  5. a real mouse click on an off-zenith hill point: `α ≈ 41°`, the card says
     *"not yet simulated in this card — see mode 2"* and the snap button
     returns to E02;
  6. select **E04** and read the blind L_min for δ = 1 %, ℓ = 3 m at 90 d:
     **1.74 m** (the row also shows 2.00 m at 30 d and 1.73 m at 1 yr), with
     the explain naming `experiments/reviews/E04_results.md` and
     `runs/E04_main_r1/summary/E04_summary.json`;
  7. select **E07**, switch to layout (iii): **5 stations**, coverage ≥ 2 =
     **85.6 %**, and the scene changes;
  8. select **C01**: **OPEN QUESTION**, s = 0.86 ± 0.02, calibrated
     0.2172 Hz, "awaiting the real plane-spacing measurement";
  9. in **Where can we see?** read Q1 L_min at α = 30°, 90 d, D/D_rock = 0.5,
     φ = 0: **1.872 m**, identical to the csv row, badged VALID;
  10. toggle Q2: the values become `≈ L_min [interval]`, the table is striped,
      the reason quotes `E03_atlas_r1`, and no Q2 row is viewer-safe;
  11. the α = 50–60° hatched cone opens the card **"needs a tilted station
      (Part 2)"** and the atlas reports no cells there.

  plus the experiments-section checks: 7 cards in order with their badges,
  E02's six boxes and deficit dome, E03's Q1/Q2 tables + three figures and
  S01's accepted anchors, the multi-select with **keep others**, the
  localStorage persistence, the collapse/mode-bar toggle, the PENDING
  rebuild probe and the experiments tour step;
* writes `reports/figures/viewer_*.png` and deletes older `viewer_*.png`
  first, so exactly these remain (≤ 10):

| file | content |
|---|---|
| `viewer_start.png` | the start screen with the three question-driven modes |
| `viewer_verdict.png` | the E02 verdict card: sliders, status, T_det table, deficit map |
| `viewer_tour.png` | guided-tour step 2 with the size-slider highlight |
| `viewer_spec.png` | the spec sheet (detector, C01, systematics, provenance) |
| `viewer_atlas.png` | mode 2: the E03 field, the SW slice fan, the metre legend and the answer |
| `viewer_experiments_e02.png` | the experiments panel with E02 selected: T_det, min-L chart, the six void boxes and the deficit dome |
| `viewer_experiments_e03.png` | E03: Q1 headline table, Q2 provisional table, the atlas figures |
| `viewer_experiments_e07.png` | E07, layout (iii): five tilted stations, the E08 anchor and the coverage table |
| `viewer_rock.png` | LiDAR rock surface, desktop 1440 × 900 |
| `viewer_phone.png` | phone 390 × 844: mode 2 with the atlas legend, field and verdict sheet |

It exits non-zero on any console error, failed request or failed assertion.

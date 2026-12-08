# Legacy code review — full technical map

Read-only audit of the legacy source (referred to below only as **legacy source**, with all
paths relative to its root). Produced 2026-12-04 for the migration into this repo.

Scope of reading: every non-binary file (54 files: 7 Python, 7 C++ sources, 5 headers,
2 CMake, 5 macros, 2 JSON configs, 2 `terrain.cfg`, run logs/reports, survey text,
2 MTL, 4 CSV). Binary/large assets (ROOT, PNG, PDF, PPTX, XLSX, PLY/TMesh, NPZ, OBJ)
were not read beyond headers and are listed separately in §1.8 with their migration value.

---

## 1. Inventory

### 1.1 Python (7 files)

| file | purpose | inputs | outputs | external deps | needed? |
|---|---|---|---|---|---|
| `claude_megido.py` | Data-driven transmission-ratio void search on **measured** data histograms (not simulation) | two ROOT files with `rate` (TProfile) and `txtyN` (TH2) | `muography_result.png`, stdout candidate list | numpy, uproot, matplotlib, scipy.ndimage | **maybe** — useful method (sky self-residual veto), but its inputs are produced by a pipeline that is *not* in the legacy source (§5) |
| `fullchain/analyse_hits.py` | Turns `megiddo_sim` output into rate / transmission / opacity maps | `hits` ntuple (.root or CSV) + `<out>.summary.txt`, optional sky run, `pathlength.npz` | `muography_maps.png`, `muography_maps.npz` | numpy, matplotlib (uproot for .root) | **yes** — the only simulator-side analysis; port nearly as is |
| `fullchain/make_terrain.py` | DEM/point cloud → closed `terrain.tmesh`, `terrain.cfg`, `pathlength.npz` | `.asc`, `.npz`, GeoTIFF, LAS/LAZ, xyz/csv | `terrain.tmesh`, `terrain.cfg`, `pathlength.npz/.png`, `overview.png` | numpy, scipy.ndimage, matplotlib; optional rasterio, laspy | **yes as a library** (`build_mesh`, `check_mesh`, `write_tmesh`, `e_threshold` are imported by `megiddo_geometry.py:965-966`); its CLI path is superseded for Megiddo |
| `mapping/0626/mapping.py` | Generic OBJ inspection/QC tool (docstring name `lidar_obj_tool.py`): chunked OBJ parse, extents, area, edge length, normal stats, stair-tread check, height grids, decimated PLY | `.obj` + `.mtl` + textures | `*_report.txt`, `*_top.asc`, `*_bottom.asc`, `*_grid.npz`, `*_views.png`, `*_treads.png`, `*_decimated_3cm.ply` | numpy, pillow, matplotlib | **yes** — it is the only producer of the decimated PLY that the PDF report consumes; also the QC of the raw scan. Not needed if we drop the PDF |
| `mapping/g4geom/megiddo_geometry.py` | THE geometry builder: OBJ → georeference → DEM → tunnel cavity → detector → `.tmesh`/`.cfg`/`pathlength`/figures | `0626/Megido_Combined.obj`, `Model Export/Tel Megiddo 2017.obj`, RTK `.dbf`, `parameters.data`, `fullchain/make_terrain.py` | `terrain.tmesh`, `tunnel.tmesh`, `terrain.cfg`, `detector_bars.csv`, `pathlength.npz/.png`, `overview/tunnel/georef.png`, `.ply`, `report.txt` | numpy, scipy (ndimage, cKDTree, signal) | **yes** — core; needs path cleanup and the missing raw inputs (§5) |
| `mapping/g4geom/run_position.py` | One-command chain per detector position: geometry → g4check → pictures → sim → PDF | `positions/<name>/config.json` | everything in `positions/<name>/out/` | stdlib only (subprocess) | **yes** — becomes the pipeline driver |
| `mapping/g4geom/make_report.py` | 9-page A4 PDF report (LiDAR figures, geometry, sim results) | position `out/`, `work/`, decimated PLY, ROOT ntuple | `Megiddo_LiDAR_Geant4_report.pdf`, `report_figures/*.png` | numpy, matplotlib (PdfPages), uproot, `megiddo_geometry` (imported, unused) | **maybe** — good provenance artifact, but hard-codes numbers and a 250 MB PLY path; port last, or replace with a summary notebook |

### 1.2 C++ / build (12 C++ files + 2 CMake)

| file | purpose | inputs | outputs | external deps | needed? |
|---|---|---|---|---|---|
| `fullchain/megiddo_sim.cc` | `main`: arg parsing, run-manager/threads, FTFP_BERT, macro or interactive session | `terrain.cfg`, macro | ntuple + summary | Geant4 11 | **yes** |
| `fullchain/include/Config.hh` | `key = value` config reader interface; `Resolve()` for paths relative to the cfg | – | – | – | **yes** |
| `fullchain/src/Config.cc` | Implementation (strips `#`, `stod`, fatal on missing key) | cfg file | map | Geant4 exception | **yes** |
| `fullchain/include/DetectorConstruction.hh` | Declares World > Terrain > Cavity > Plane stack | – | – | – | **yes** |
| `fullchain/src/DetectorConstruction.cc` | Reads TMESH, builds `G4TessellatedSolid`, materials, air cavity, 2-plane telescope | `terrain.tmesh`, cfg | G4 geometry | G4TessellatedSolid, G4TriangularFacet, NIST | **yes** (tunnel + real bars must be merged in, §8) |
| `fullchain/include/Actions.hh` + `fullchain/src/Actions.cc` | Run/Event/Stepping/Stacking actions, ntuple schema, exposure summary, secondary killing | cfg, tracks/steps | `hits` ntuple, `<out>.summary.txt` | G4AnalysisManager | **yes** |
| `fullchain/include/MuonFlux.hh` + `fullchain/src/MuonFlux.cc` | Guan et al. (2015) sea-level intensity + CDF sampler | θmax, Emin, Emax | (θ, E) samples, `Integral()` | Randomize | **yes** |
| `fullchain/include/PrimaryGeneratorAction.hh` + `fullchain/src/PrimaryGeneratorAction.cc` | Particle gun from flux on a sphere + perpendicular disk | cfg | primary vertices | G4ParticleGun | **yes** |
| `fullchain/CMakeLists.txt` | `find_package(Geant4 11.0 ui_all vis_all)`, glob `src/*.cc`, C++17, copies macros | – | `megiddo_sim` | CMake ≥3.16 | **yes** (bump to 11.4) |
| `mapping/g4geom/g4check/g4check.cc` | Loads **full** geometry (terrain + tunnel + envelope + 92 bars), overlap checks, navigator ray trace, offscreen pictures, GPS source | `terrain.cfg`, `tunnel.tmesh`, detector `det_*` keys, macro | `rays_g4.csv`, PNGs, log | G4ExtrudedSolid, G4GeneralParticleSource, G4GeomTools, G4Navigator, TSG | **yes** — this is the geometry the simulation must eventually use |
| `mapping/g4geom/g4check/CMakeLists.txt` | Builds `g4check` reusing `fullchain/src/Config.cc` via `FULLCHAIN` cache var | – | `g4check` | CMake | **yes** |

### 1.3 Macros (5)

| file | purpose | inputs | outputs | needed? |
|---|---|---|---|---|
| `fullchain/macros/run.mac` | batch production macro: cut 1 m, `/random/setSeeds 12345 67890`, `beamOn 1000000` | – | – | **yes** |
| `fullchain/macros/vis.mac` | interactive OGL viewer, axes 10 m | – | – | **maybe** (dev convenience) |
| `mapping/g4geom/sim_run.mac` | production macro used by `run_position.py`: same seeds, `beamOn 200000` | – | – | **yes** (the baseline config) |
| `mapping/g4geom/g4check/pictures.mac` | 7 offscreen TSG pictures + GPS muons (50 and 12 events), aliases for view targets | aliases from `pictures_run.mac` | `g4_1..7_*.png` | **maybe** (documentation/QA only) |
| `mapping/g4geom/g4check/vis.mac` | interactive viewer for g4check | – | – | no |

### 1.4 Position configs and run records (text), 14 files

| file | purpose | needed? |
|---|---|---|
| `mapping/g4geom/README.txt` | pipeline overview: usage, positions, inputs (incl. the missing OBJ/2017-model/RTK/`parameters.data`), outputs, g4check build, limits | **yes** (best prose description of the chain; contains the missing-input list at lines 31-47) |
| `mapping/g4geom/positions/deepest_floor_az281/config.json` | first test position (auto deepest floor point, +Y 281°) | **yes** (reference case) |
| `mapping/g4geom/positions/sw_stairs_15m_az61/config.json` | newest position: ITM (217397.3, 721133.0), +Y 61°, 500 m crop, 1 m DEM, 20 cm tunnel voxels, limestone 2.3 | **yes** — this is the baseline config |
| `mapping/g4geom/positions/deepest_floor_az281/out/report.txt` | human-readable geometry report (georef, DEM, tunnel, detector, path length, E_min) | **yes** (records provenance: yaw 117.619°, tilt 1.730°, ICP rms 0.739 m, RTK shift −40.83 m) |
| `mapping/g4geom/positions/sw_stairs_15m_az61/out/report.txt` | same for the newest position (30.8 m rock vertically, 42.5–543.9 m.w.e., E_min 7.45 GeV) | **yes** |
| `mapping/g4geom/positions/deepest_floor_az281/out/terrain.cfg` | generated Geant4 config (origin 217420/721147/128.12, `gen_emin` 11.4275) | **yes** |
| `mapping/g4geom/positions/sw_stairs_15m_az61/out/terrain.cfg` | generated Geant4 config (origin 217397/721133/129.12, `gen_emin` 7.4499, `det_*` keys) | **yes** — copy into `data/geometry/` |
| `mapping/g4geom/positions/deepest_floor_az281/out/sim/megiddo_rock.root.summary.txt` | exposure summary: 200 000 events, flux integral 0.00252185 cm⁻² s⁻¹, disk 7217.95 cm², 10 987.5 s = 0.1272 d | **yes** |
| `mapping/g4geom/positions/sw_stairs_15m_az61/out/sim/megiddo_rock.root.summary.txt` | same: flux integral 0.00400364 cm⁻² s⁻¹, 6920.88 s = 0.0801 d | **yes** (baseline reference) |
| `mapping/g4geom/positions/deepest_floor_az281/out/sim/sim.log` | full G4 11.3.2 MT run log, 8 workers | **maybe** |
| `mapping/g4geom/positions/sw_stairs_15m_az61/out/sim/sim.log` | full G4 11.3.2 MT run log (overlap checks OK, 8 workers) | **maybe** (baseline reference log) |
| `mapping/g4geom/positions/sw_stairs_15m_az61/out/g4check.log` | 95 placements OK, `traced 2880 rays` | **maybe** (QA reference) |
| `mapping/g4geom/positions/sw_stairs_15m_az61/out/g4_pictures/pictures.log` | offscreen rendering log | no |
| `mapping/g4geom/positions/sw_stairs_15m_az61/out/g4_pictures/pictures_run.mac` | generated alias file — contains a **developer-machine absolute path** to `pictures.mac` | no (example of the path bug, §6.1) |

### 1.5 Survey / reference text (6)

| file | purpose | needed? |
|---|---|---|
| `mapping/Archive/Tel Megiddo RTK Points - 20170814_183407.csv` | 9 RTK points, **WGS84 lat/lon + Alt**, descriptions, timestamps | **yes** (only human-readable record of the height control) |
| `mapping/Archive/Tel Megiddo RTK Points - 20170814_183407_ITM.prj` | Israel TM Grid (EPSG:2039) projection definition | **yes** (defines the target CRS) |
| `mapping/Archive/Tel Megiddo RTK Points - 20170814_183407.prj` | WGS84 (EPSG:4326) definition | **yes** |
| `mapping/Archive/Tel Megiddo RTK Points - 20170814_183407_ITM.shp.xml` | ArcGIS provenance of the WGS84→ITM projection (ArcGIS 10.5, 2017-08-16) | **maybe** (provenance) |
| `mapping/0626/Megido_Combined.mtl` | 3 materials: `Megido_Combined`, `Megido_Combined1` (textured hill), `Solid` (untextured tunnel) | **yes** (the tunnel/hill split key) |
| `mapping/0626/Meggidp_subterain_Systeml.obj.mtl` | 12 materials, textures under `textures/` — MTL of the *subterranean-system* scan whose OBJ is missing | no (orphan) |

### 1.6 Output tables that are text (4 files)

| file | purpose | needed? |
|---|---|---|
| `mapping/g4geom/positions/deepest_floor_az281/out/detector_bars.csv` | 92 bars for the first position (`detector_bars.csv`, 95 lines) | **yes** (detector geometry, first position) |
| `mapping/g4geom/positions/sw_stairs_15m_az61/out/detector_bars.csv` | 92 bars for the newest position (same schema: layer, asic, dir, bar, apex_up, centre, 6 corners) | **yes** — highest-value detector asset |
| `mapping/g4geom/positions/sw_stairs_15m_az61/out/rays_g4.csv` | 2880 navigator rays (θ 0.5–79.5° step 2°, φ step 5°) with `rock_m`, `tunnel_m` | **yes** (validation reference: 28.83 m rock + 1.52 m tunnel vertically) |
| `position3/real_pairs.csv` | 95 217 rows of measured hit pairs (cluster, ASIC, bar, charge, neighbour, side, `zlayer`, `position_cm`) — real-data reconstruction output, not simulation | **maybe** (real-data benchmark; producer missing) |

### 1.7 Repo-level text files (3)

| file | purpose | needed? |
|---|---|---|
| `.gitignore` | documents what was too large/raw to commit: `work/`, `0626/*.obj`, `0626/out/*.ply`, `*.asc`, `DET*_filter.*`, `position3/reorganized_by_asic.csv`, `position3/selected_hits_3.0sigma.csv` — the authoritative missing-input list | **yes** (provenance of the gaps; read as a manifest, not copied) |
| `fullchain/README.txt` | the simulator's own documentation: requirements, mesh/cfg conventions, run/analysis commands, FTFP_BERT + Guan-spectrum description, `kill_secondaries`, and the limits (homogeneous rock, air-cube cavity, no overhangs) | **yes** (rewrite as `docs/simulation.md`, correcting nothing) |
| `test.txt` | unrelated 1-paragraph graphene-electrode proposal text | **no** — junk, do not migrate |

### 1.8 Binary / large assets (not read; listed for completeness)

| path | what | migration value |
|---|---|---|
| `positions/*/out/terrain.tmesh` (12 144 072 B), `tunnel.tmesh` (1 868 424 B) | TMESH01 binary meshes actually used in the runs | **essential** — baseline is reproducible from these alone |
| `positions/*/out/terrain.ply`, `tunnel.ply` | same meshes for MeshLab/CloudCompare | nice-to-have (visual QA) |
| `positions/*/out/pathlength.npz` | 90×360 straight-line rock length/opacity grid | **essential** (analysis + report) |
| `positions/*/out/sim/megiddo_rock.root` | 200 k-event ntuple (≈3.1 k rows) | **essential** reference output |
| `positions/*/out/*.png` (overview, tunnel, georef, pathlength, g4_pictures/*, report_figures/*) | figures | nice-to-have |
| `positions/*/out/Megiddo_LiDAR_Geant4_report.pdf` | generated PDF | documentation only |
| `HistsOut*.root` (5 files at legacy root) | sky/rock histogram inputs of `claude_megido.py` (`rate`, `txtyN`) | **needs producer** — the ROOT macro/csvtoroot code is not in the legacy source |
| `muography_result.png` | output of `claude_megido.py` | evidence only |
| `position3/output.root`, `position3/*.png`, `position3/*.xlsx`, `position3/real_pairs.csv` | real-data position-3 analysis products (charge spectra, fits, tracks) | **maybe** — detector calibration evidence; producer missing |
| `mapping/0626/Megido_Combined{,1}.jpg` (7.3/8.1 MB) | textures of the hill | no (only for colour figures) |
| `mapping/0626/out/*.png`, `*_report.txt` | QC outputs of `mapping.py` (report read: 7 369 483 verts, 14 684 894 tris) | provenance |
| `maps.pptx`, `meggido_map2.pdf`, `megiddo_map.pdf`, `megido_site.pptx` | site maps / presentations | reference only |

---

## 2. Pipelines: what connects to what

There are **three distinct chains plus one analysis script**. They are not duplicates, but two
of them overlap in the middle.

### A. `fullchain/` — "synthetic hill" simulator (oldest, self-contained)
```
DEM / point cloud ──make_terrain.py──► terrain.tmesh + terrain.cfg + pathlength.npz
                                        │
                    megiddo_sim ◄────────┘  (FTFP_BERT, 2-plane telescope, air cube)
                       │
                       ├─ hits ntuple + .summary.txt
                       └─ analyse_hits.py (+ optional --sky run) ─► rate/transmission maps
```
- No georeferencing, no tunnel, no real detector: a *homogeneous hill* with a square
  telescope of `n_planes` boxes (`fullchain/README.txt:56-66` lists exactly these limits).
- Still the only code that produces an exposure-normalised transmission map from the
  simulation (`fullchain/analyse_hits.py:107-139`).

### B. `mapping/0626/mapping.py` — raw-scan QC / gridding (upstream, site-agnostic)
```
Megido_Combined.obj + .mtl + jpgs ──► report, *_top.asc / *_grid.npz, *_views.png,
                                       *_treads.png, *_decimated_3cm.ply
```
- Written to inspect an unknown phone/ARKit scan (hence `--up`, scale checks via stair
  risers, "bbox recentred → georeference lost" warnings, `mapping.py:468-504`).
- Its `.asc`/`.npz` products were the intended input of `make_terrain.py:20-21,72-84`.
- The decimated PLY is consumed only by `make_report.py:33,60-74` for true-colour figures.
- Its older sibling artifact is `mapping/0626/Meggidp_subterain_Systeml.obj.mtl` (12 materials),
  whose OBJ is gone.

### C. `mapping/g4geom/` — LiDAR → Geant4 production chain (newest, most complete)
```
0626/Megido_Combined.obj (hill + tunnel, y-up)
   │ read_obj, y-up→z-up  (megiddo_geometry.py:177-266)
Model Export/Tel Megiddo 2017.obj (ITM) + RTK .dbf
   │ FFT yaw search → trimmed 3D ICP → RTK height tie (megiddo_geometry.py:360-486)
   ▼ georeferenced cloud (ITM E, N, altitude)
   │ 10th-percentile 1 m DEM + progressive morphological filter (502-537)
   │ tunnel scan → 20 cm voxels → inside/outside → manifold → clipped 30 cm below ground (648-743)
   │ parameters.data → 92 triangular bars + envelope (759-810)
   │ detector snapped to tunnel floor (830-875)
   ▼ terrain.tmesh + tunnel.tmesh + terrain.cfg + detector_bars.csv + pathlength.npz
   ├─► g4check   : overlap checks, navigator ray trace, 7 offscreen pictures
   ├─► megiddo_sim: **unchanged fullchain binary** with the 2-plane stand-in, tunnel NOT carved
   └─► make_report.py: PDF
```
- `run_position.py` wires all five steps and stores one directory per position
  (`run_position.py:34,145-161`).
- This is the **newest and most complete** pipeline: last touched 2026-10-28 (commit `9600b34`,
  "Per-position detector setups; new position 15 m from the SW stairs, az 61 deg"), i.e. one
  day after everything else, and it contains the only code that has the real tunnel, the real
  bar geometry and real-world coordinates.

### D. `claude_megido.py` — measured-data void search (separate consumer)
```
DET*_filter.csv ──(csvtoroot, MISSING)──► histograms ──(ROOT macro, MISSING)──► HistsOut*.root
                                                                                    │
                                                            claude_megido.py ◄──────┘
                                                            └─► muography_result.png
```
- Completely independent of the simulation; it needs two ROOT files that contain a `rate`
  TProfile (0.4 h bins) and a 100×100 `txtyN` TH2 (`claude_megido.py:26-35,49-51`).
- Nothing in the legacy source writes those objects → the upper half of this chain is lost (§5).
- `position3/` is the *other* real-data branch (charge/position fits, `real_pairs.csv`,
  `tracks.xlsx`, `fit_summary_3.0sigma.xlsx`) producing the per-bar calibration that ultimately
  feeds `parameters.data` and `DET*_filter.csv`; no code for it is in the legacy source.
  `real_pairs.csv` confirms the layer heights used by the simulation (`zlayer` 0.0/6.2/31.5/37.7).

### Which is newest / duplicates?
- **Newest & most complete: C** (`mapping/g4geom/` + `fullchain/` as its simulator), with
  `positions/sw_stairs_15m_az61` as the reference case.
- **Superseded: A's CLI path.** `megiddo_geometry.py` re-implements the mesh/DEM/pathlength
  logic and imports the primitives from A. Two independent `path_map` implementations survive
  (`make_terrain.py:249-286` without tunnel, `megiddo_geometry.py:882-917` with tunnel) —
  a real duplication with small semantic drift (§6.3 item 24).
- **Upstream, not duplicated: B.** It is the only tool that reads the raw scan for QC and the
  only producer of the decimated PLY.
- **Orthogonal: D and `position3/`.** Measured-data analysis, no simulation code paths.

---

## 3. Physics and simulation details

> Path note: `terrain.cfg`, `report.txt`, `sim.log`, `config.json` and `rays_g4.csv`
> cited without a directory refer to the baseline case
> `mapping/g4geom/positions/sw_stairs_15m_az61/`. `terrain.cfg:NN` line numbers apply to the
> generated configs of both positions (identical key order, see §1.4).

### 3.1 Geometry construction (terrain & tunnel → G4 solids)

| item | detail | citation |
|---|---|---|
| Mesh container | custom binary `TMESH01\0` + `<QQ` (nv, nt) + float64 xyz + int32 triangles | `make_terrain.py:236-241`; `DetectorConstruction.cc:28-38` |
| Surface→solid | every triangle becomes a `G4TriangularFacet(..., ABSOLUTE)` added to one `G4TessellatedSolid("Terrain")`; no GDML, no voxel file, no trimesh | `DetectorConstruction.cc:41-48` |
| Closedness | `SetSolidClosed(true)`; closedness is validated **in Python** (each directed edge has its reverse, positive volume, no degenerate facet) before writing | `DetectorConstruction.cc:49`; `make_terrain.py:217-233` |
| Terrain mesh shape | top surface from the 1 m DEM + 4 vertical side walls + flat base at −20 m below the detector, triangulated `(a,b,d)/(a,d,c)` | `make_terrain.py:185-214`; `megiddo_geometry.py:1014-1017` |
| Terrain extent | 500 m × 500 m crop (`crop_half = 250 m`), 253 002 vertices / 506 000 facets, volume 10.60×10⁶ m³ (sw_stairs) | `positions/sw_stairs_15m_az61/out/report.txt:17`; `config.json:4-5` |
| Hierarchy (sim) | `World` (air box, half 378.478 m) > `Terrain` (rock) > `Cavity` (air cube, half 0.4293 m) > `Plane_0/1` | `DetectorConstruction.cc:89-125` |
| Hierarchy (g4check) | `World` > `Terrain` > `Tunnel` (air, 38 926 v / 77 848 f, **604.1 m³**) > `Detector` (air box, half 0.22/0.22/0.217 m, rotated) > 92 `Bar` (`G4ExtrudedSolid`, triangular cross-section) | `g4check.cc:96-153`; `report.txt:13,18` |
| Tunnel reconstruction | voxelise scan at 0.20 m, classify ±1.5 m band by area-weighted nearest-triangle normals, fill holes, opening/closing, drop <2 m³, clip 0.30 m below `min(Z,3×3)`, make 2-manifold (edge + vertex contact removal), keep components | `megiddo_geometry.py:648-743`, LUT `552-610` |
| Tunnel mesh | boundary quads of the voxel set → 2 triangles each, closed & outward | `megiddo_geometry.py:613-645` |
| Tunnel containment | verified: min rock above 0.62 m, all vertices inside the crop and above the base, else abort | `megiddo_geometry.py:1030-1033` |
| Georeferencing | coarse FFT cross-correlation of DEM gradients over yaw 0–360° (3° then 0.25°), then 40-iteration trimmed rigid ICP on 200 k points; scale estimated but **not** applied | `megiddo_geometry.py:360-445` |
| Achieved registration | yaw 117.619°, tilt 1.730°, 76.2 % inliers, rms 0.739 m, median 0.698 m, scale 0.99945 | `positions/sw_stairs_15m_az61/out/report.txt:5-7` |
| Absolute height | median of (RTK altitude − 10th percentile of surface within 0.75 m) → **−40.83 m** shift, 8 of 9 points (point 5 rejected, +6.71 m) | `megiddo_geometry.py:467-486`; `report.txt:8-9` |

### 3.2 Materials and densities

| material | definition | citation |
|---|---|---|
| Rock, default | `"limestone"` = `G4Material("Limestone", ρ, 3)` with **element counts Ca 1 : C 1 : O 3** (i.e. CaCO₃), ρ from config (2.3 g/cm³) | `DetectorConstruction.cc:62-66`; `terrain.cfg:9-10` |
| Rock, alternatives | `"silica"` SiO₂; `"standard"` standard rock Z=11, A=22 g/mol; `"air"` = `G4_AIR` (open-sky calibration) | `DetectorConstruction.cc:60,67-73` |
| Rock in g4check | **always** limestone from `rock_density`, ignoring `rock_material` | `g4check.cc:87-90` |
| Scintillator (sim) | `G4_PLASTIC_SC_VINYLTOLUENE` | `DetectorConstruction.cc:84` |
| Scintillator (g4check) | `G4_POLYSTYRENE` — inconsistent with the sim | `g4check.cc:86` |
| Air | `G4_AIR` for world, cavity, tunnel, detector envelope | `DetectorConstruction.cc:83,101`; `g4check.cc:85,109` |
| Physical assumption | one homogeneous rock for the whole tell (archaeological fill + bedrock) — the stated main limitation | `fullchain/README.txt:57-59`; `make_report.py:503` |

### 3.3 Muon generator

| item | detail | citation |
|---|---|---|
| Flux model | Guan et al. 2015 (arXiv:1509.06176) modified Gaisser: Earth-curvature-effective cos θ with P1..P5, `0.14 a^-2.7 (1/(1+1.1Ecs/115) + 0.054/(1+1.1Ecs/850))` | `MuonFlux.cc:6-17` |
| Units / reference surface | cm⁻² s⁻¹ sr⁻¹ GeV⁻¹, **sea level** (no altitude correction for the ~160 m a.s.l. hill) | `MuonFlux.hh:3-16` |
| Energy range | `gen_emin_gev` … `gen_emax_gev` = 7.4499 / 11.4275 (per position, from path length) … 10 000 GeV | `terrain.cfg:22-23` |
| E_min rule | `0.8 × e_threshold(min opacity within θ_max)`, `e_threshold(X)=a/b·(e^{bX}−1)`, a=0.217 GeV/mwe, b=4×10⁻⁴/mwe | `megiddo_geometry.py:1072`; `make_terrain.py:289-292` |
| Angular range | θ ∈ [0, `gen_theta_max_deg` = 81°], φ uniform 0–2π; grid 360 θ × 400 log-E bins | `MuonFlux.cc:19-41`; `PrimaryGeneratorAction.cc:25` |
| Angular distribution | intensity × sin θ (solid angle `2π(cosθ_i − cosθ_{i+1})`); sampling uniform in cos θ inside the chosen cell | `MuonFlux.cc:31,48-50` |
| Charge | μ⁺ fraction 0.555 (⇒ μ⁺/μ⁻ = 1.25) | `PrimaryGeneratorAction.cc:18,37-39`; `fullchain/README.txt:48` |
| Generation surface | sphere of radius `gen_radius` = 368.0 m around the detector centre, in the sky direction, plus a uniform **perpendicular disk** of radius `gen_disk_radius` = 0.4793 m | `PrimaryGeneratorAction.cc:27-35`; `terrain.cfg:19-20` |
| Start point rule | `rgen = 1.02·sqrt(2·half² + zmax²) + 5`, `rdisk = ‖envelope half‖ + 0.1`, `world = rgen+rdisk+10` | `megiddo_geometry.py:1073-1077`; `make_terrain.py:423-426` |
| Energy→kinetic | `Ekin = max(E_tot, 1.0001 m_μ) − m_μ` | `PrimaryGeneratorAction.cc:40-43` |
| Normalisation | 1 event ≡ `A_disk · Φ_integral` seconds of exposure; `rate = Φ(θmax,Emin,Emax)·π·r_disk²` | `Actions.cc:47-58` |

### 3.4 Physics list, cuts, secondaries

- `FTFP_BERT(0)` — reference physics list, no extra options (`megiddo_sim.cc:49`, `g4check.cc:188`).
- Production cut `/run/setCut 1 m` (`run.mac:6`, `sim_run.mac:3`, `pictures.mac:13`).
- All secondaries killed: `StackingAction::ClassifyNewTrack` returns `fKill` for `parentID > 0`
  when `kill_secondaries != 0` (default 1) (`Actions.cc:121-124,138`). Continuous + discrete
  energy loss of the primary is unaffected; no delta rays, no EM shower, no neutron transport.
- Consequence: **no detector response is simulated** — a "hit" is a geometric boundary crossing
  with a kinetic energy, not a scintillation signal or a charge.

### 3.5 Detector model

| item | detail | citation |
|---|---|---|
| Real detector (g4check) | 4 layers × 23 triangular bars, 3.2 × 1.7 × 40 cm, pitch 1.6 cm (w/2), active width 38.4 cm, layer z = 0, 6.2, 31.5, 37.7 cm, alternating apex up/down | `megiddo_geometry.py:776-810`; `terrain.cfg:39-55`; `make_report.py:460` |
| Bar orientation | layers read out X, Y, X, Y (bars across x for X layers), `asic_to_layer = 1 3 2 0` | `terrain.cfg:44-45` |
| Detector frame | origin = bottom-left of layer 0 as in `parameters.data`; offset to envelope centre −0.192, −0.192, −0.197 m | `terrain.cfg:49-51` |
| Orientation | +Y axis at `det_azimuth_y_deg`, clockwise from north: `R_det = [X=(cos a, −sin a, 0), Y=(sin a, cos a, 0), Z]` | `megiddo_geometry.py:822-827`; `g4check.cc:111-115` |
| Sim stand-in | **2 square planes** 0.384 × 0.384 m, 0.079 m thick, 0.315 m apart, `plane 0` lowest; they represent the X/Y layer *pairs* (pair centres 3.95 cm and 35.45 cm) | `megiddo_geometry.py:1092-1110`; `DetectorConstruction.cc:104-125` |
| Telescope axis (sim) | `rot.rotateX(−zenith)` then `rotateZ(−azimuth)`; with `tel_zenith_deg = 0` the axis is +Z, i.e. **vertical only** | `DetectorConstruction.cc:112-115`; `terrain.cfg:17-18` |
| Cavity | air cube, half 0.4293 m (`‖envelope half‖ + 0.05`) vs 0.25 m margin in `make_terrain.py` | `megiddo_geometry.py:1103`; `make_terrain.py:382-395` |

### 3.6 Scoring / ntuple

`RunAction` creates ntuple `"hits"` ("muons crossing all telescope planes") with
`CreateNtupleDColumn` on **every** column (event id and PDG are doubles) — `Actions.cc:25-33`:

| column | meaning | filled from |
|---|---|---|
| `event` | Geant4 event ID | `Actions.cc:87` |
| `pdg` | ±13 | `Actions.cc:88` |
| `E0_GeV` | generated **total** energy | `Actions.cc:89` |
| `theta0_deg`, `phi0_deg` | generated zenith / azimuth-from-north | `Actions.cc:90-91` |
| `rock_m` | Σ step length in `Terrain` | `Actions.cc:92,111-114` |
| `opacity_mwe` | `Σ (len/m)·ρ[g/cm³]` | `Actions.cc:93,114` |
| `Ekin_plane0_GeV` | kinetic energy at the first boundary crossing of plane 0 | `Actions.cc:79,94,115-116` |
| `x0_m…z1_m` (3·n_planes) | entry point on every plane (pre-step point at `fGeomBoundary`) | `Actions.cc:95-99,115-116` |

Event selection: written **only if all planes were hit** (`Actions.cc:82-84`); one row per muon.
ROOT ntuple merging is enabled for `.root` outputs (`Actions.cc:23-24`), CSV mode otherwise.
`<output>.summary.txt` records generated events, flux integral, disk area and equivalent
exposure (`Actions.cc:53-61`).

### 3.7 Event counts, seeds, macros (baseline = newest position)

| run | macro | events | seeds | threads | result |
|---|---|---|---|---|---|
| production (sw_stairs) | `sim_run.mac` copied to `out/sim/run.mac` | 200 000 | 12345 / 67890 | 8 | 6 920.88 s = 0.0801 d exposure, ≈1 640 muons/h (README) |
| production (deepest_floor) | same | 200 000 | 12345 / 67890 | 8 | 10 987.5 s = 0.1272 d, ≈1 080 muons/h |
| full-scale example | `run.mac` | 1 000 000 | 12345 / 67890 | user | not run in the legacy tree |
| pictures | `pictures.mac` | 50 + 12 | Geant4 default | 1 | 7 PNGs |

`sim_run.mac` = cut 1 m, seeds, `printProgress 20000`, `beamOn 200000`
(`mapping/g4geom/sim_run.mac:1-7`); `run_position.py:111-119` substitutes the event count and
name. Both logs show Geant4 **11.3.2 MT** and all overlap checks OK
(`positions/sw_stairs_15m_az61/out/sim/sim.log:3-4`, `g4check.log:3-4`, 95 `OK!` lines from 14).

### 3.8 Path-length / opacity model

- Straight-line march from the detector centre on a 1° × 1° (θ, φ) grid, step 0.25 m
  (`path_step`), counted while `z < surface(x,y)`, `z > base` and **not** inside the tunnel
  voxel set; `truncated` flags rays that leave the crop sideways underground
  (`megiddo_geometry.py:882-917`).
- Published range for sw_stairs: 18.5–236.5 m of rock = 42.5–543.9 m.w.e. within θ < 81°,
  28.8 m vertically (`report.txt:19`).
- Cross-checked against the Geant4 navigator over 2880 directions; the PDF quotes median 8 cm,
  90 % within 0.18 m (`make_report.py:453`; raw data `rays_g4.csv`).

---

## 4. What the analysis scripts compute

| script | quantity | how | citation |
|---|---|---|---|
| `fullchain/analyse_hits.py` | **direction reconstruction** | from first and last plane hit positions, `v = p_last − p_first`, sign fixed to +z, θ = arccos(vz), φ = atan2(vx, vy) mod 360 | `72-82` |
| | **rate map** | 2D histogram (Δθ = 5°, Δφ = 10° by default) divided by the run's equivalent exposure | `96-108` |
| | **transmission** | `T = (h/t)_rock / (h_sky/t_sky)`, relative error `√(1/h + 1/h_sky)`, bins with `h_sky < 10` masked; acceptance/efficiency assumed to cancel bin-by-bin | `109-118` |
| | **expected opacity map** | `pathlength.npz` `opacity_mwe` (NaN where `truncated`) averaged onto the analysis bins | `119-133` |
| | **true opacity of detected muons** | count-weighted mean of `opacity_mwe` per bin | `134-139` |
| | **outputs** | multi-panel PNG + `npz` with `theta_edges`, `phi_edges`, `panel{i}`, `titles` | `155-159` |
| `mapping/g4geom/make_report.py` | **LiDAR figures** | true-colour orthographic top view from the decimated PLY (highest point per 0.5 m / 0.1 m pixel), tunnel points coloured by height, oblique "x-ray" view | `60-194` |
| | **simulation figure** | arrival θ/φ of detected muons; overburden from `pathlength.npz` indexed by generated θ,φ (integer cast); generated vs at-telescope energy; rate per hour vs zenith | `197-252` |
| | **PDF** | 9 pages with hard-coded summary numbers (registration, facets, bars, placements, ray-test medians) | `350-522` |
| `mapping/g4geom/run_position.py` | **chain control** | geometry → `g4check` (abort if any "Overlap is detected") → pictures → sim → report; `--create E N AZ` writes a config; `--only/--skip/--events/-t` | `62-161` |
| `mapping/g4geom/megiddo_geometry.py` | **geometry-derived quantities** | DEM stats, tunnel volume, detector clearance/rock above, bar table, opacity map, E_min | §3 |
| `claude_megido.py` | **measured transmission-ratio void search** | live time = (nonzero bins of `rate`) × bin width × 3600; rebin 100×100 → 50×50; `T = (H_t/l_t)/(H_s/l_s)`; weighted deg-4 polynomial fit to `ln T` with 3 iterations of 3σ clipping; significance `z=(T−T_fit)/σ_T`; coherent clusters `z>3` with ≥2 bins; each candidate re-checked against the sky run's own median-filtered self-residual, labelled `SKY-RUN SHADOW ARTIFACT` if `shadow < −1 %`, else `VOID CANDIDATE` | `26-108` |

Notes worth carrying over: `claude_megido.py`'s **sky self-residual veto** is a genuinely useful
idea (it distinguishes a real excess in the rock run from a deficit caused by roofs/structures
in the calibration run, `75-93`), and the unweighted 6th-degree sky fit + 3×3 median filter
to suppress bar-pitch aliasing (`69-81`) is a real analysis decision that should be preserved
and tested.

---

## 5. Data requirements

### 5.1 Raw inputs referenced but **missing** from the legacy source

| expected path (relative to legacy root) | needed by | why it is missing | impact |
|---|---|---|---|
| `mapping/0626/Megido_Combined.obj` (7.37 M verts, 14.68 M tris, ~1.2 GB) | `megiddo_geometry.py:84`, `0626/mapping.py` CLI | `.gitignore` `mapping/0626/*.obj` | **cannot regenerate** terrain/tunnel/georef. Baseline still reproducible from the committed `.tmesh` (see §8) |
| `mapping/Model Export/Tel Megiddo 2017.obj` | `megiddo_geometry.py:86` (georeferencing) | `.gitignore` `mapping/Model Export/` | no ITM registration, no compass bearing |
| `csvtoroot/parameters.data` (**three levels above the legacy root**) | `megiddo_geometry.py:90` | outside the repo entirely | **no real detector geometry** (bar sizes, layer z, asic map). Must be recovered or reconstructed from `detector_bars.csv` |
| `mapping/g4geom/work/{split.npz,ref_points.npy,georef.json,dem.npz,tunnel.npz}` | all geometry stages | `.gitignore` `mapping/g4geom/work/` | regenerable, but only with the missing OBJ |
| `mapping/0626/out/Megido_Combined_decimated_3cm.ply` (249.6 MB) | `make_report.py:33` | `.gitignore` `mapping/0626/out/*.ply` | PDF LiDAR figures fail (the report is otherwise independent) |
| `mapping/0626/out/Megido_Combined_top.asc`, `Megido_Combined_grid.npz` | documented input for `make_terrain.py:12,20-21,72-84` | `.gitignore:13,17` (`*.asc`, `mapping/0626/out/*.npz`) | only relevant for pipeline A |
| `mapping/0626/Lidar- Meggido-*/` (raw scan folder) | the original phone/LiDAR export that `0626/Megido_Combined.obj` was assembled from | `.gitignore:11` | provenance only |
| `DET*_filter.csv`, `DET*_filter.data` | upstream of `claude_megido.py` (not referenced in code; only in `.gitignore:18-19`) | gitignored raw detector data | measured-data analysis unavailable |
| `position3/reorganized_by_asic.csv`, `position3/selected_hits_3.0sigma.csv` | position-3 real-data analysis | `.gitignore` | only `real_pairs.csv` survives |
| `HistsOut*.root` **producer** (csvtoroot + ROOT macro) | `claude_megido.py:6-8,47-51` | not in the legacy source at all | the 5 `HistsOut*.root` files are un-reproducible |
| Geant4 install tree at `../../../../geant4/geant4-install` | `run_position.py:30-31` | outside the repo | replaced by this repo's `.g4env` |
| `mapping/0626/Meggidp_subterain_Systeml.obj` | only its `.mtl` survives | absent | orphan MTL; ignore |

Present (and needed) despite being binary: `mapping/Archive/Tel Megiddo RTK Points - 20170814_183407_ITM.dbf`
(9 records, fields `name, x, y, altitude`) — the only survey input consumed by code
(`megiddo_geometry.py:448-464`, hand-rolled dBase parser); `mapping/Archive/..._ITM.shp/.shx/.sbn/.sbx`
are redundant copies of the same 9 points.

### 5.2 Coordinate systems, georeferencing, RTK

| item | detail |
|---|---|
| Target CRS | **Israel TM Grid, EPSG:2039** — GRS80 Transverse Mercator, false easting 219 529.584, false northing 626 907.39, CM 35.204516944°, k₀ 1.0000067, lat₀ 31.734393611° (`mapping/Archive/..._ITM.prj`; `..._ITM.shp.xml`) |
| Source CRS | WGS84 geographic, EPSG:4326, **heights in the RTK CSV are ellipsoidal/orthometric as delivered** (`...183407.prj`, `RTK ...csv` header `Lat,Lon,Alt`) |
| Projected RTK | 9 points, `_ITM.shp` (MultiPoint) + `.dbf` fields `name, x, y, altitude`; orthometric vs ellipsoidal is **not** documented anywhere → the −40.83 m tie absorbs any datum offset |
| Scan frame | y-up, metres, bounding box recentred by the exporter (bbox centre ≈ origin, x −419.6…81.8, y −102.1…−37.6, z −286.7…499.1) (`0626/out/Megido_Combined_report.txt:10-13`); converted `(x,y,z) → (x,−z,y)` (`megiddo_geometry.py:259`) |
| Georeferencing | rigid R,t from FFT-yaw + trimmed ICP; **scale 0.99945 not applied**; tilt 1.73° absorbed in R (`report.txt:5-7`) |
| Height tie | single vertical shift −40.83 m from 8/9 RTK points, spread 0.59 m (`megiddo_geometry.py:467-486`; `report.txt:8`) |
| Simulation frame | detector/envelope centre = (0,0,0), **X east, Y north, Z up**, metres; azimuth clockwise from north, zenith from vertical (`fullchain/README.txt:24-25`; `terrain.cfg:3`) |
| Frame record | `origin_x/y/z` in `terrain.cfg` = detector centre in ITM E, N, altitude (217397, 721133, 129.12 for the newest position) |

---

## 6. Hard-coded paths, absolute paths, platform assumptions and defects

### 6.1 Absolute / developer-machine paths baked into committed artifacts
1. `positions/*/out/terrain.cfg:2` — `# input <developer-home>/.../mapping/0626/Megido_Combined.obj`
   (a macOS home directory; leaks the author's absolute path into every generated config).
2. `positions/*/out/report.txt:3` — same absolute path, plus
   `Detector from <developer-home>/.../csvtoroot/parameters.data: 4 layers x 23 bars` (line 13 of the report).
3. `positions/sw_stairs_15m_az61/out/g4_pictures/pictures_run.mac:10` —
   `/control/execute <developer-home>/.../g4check/pictures.mac`, i.e. the pictures step is not
   relocatable.
4. `mapping/g4geom/megiddo_geometry.py:90` — `"parameters": "../../../csvtoroot/parameters.data"`
   escapes the repository root (three levels) and points into a sibling project.
5. `mapping/g4geom/run_position.py:30-31` — `G4SH` default
   `<here>/../../../../geant4/geant4-install/bin/geant4.sh`; `:33` sim binary
   `<here>/../../fullchain/build/megiddo_sim`; `:37-39` hard-coded ITM picture targets
   (217510, 721187 / 217411, 721140 / 217410, 721143).
6. `mapping/g4geom/make_report.py:30-33` — `OUT = HERE/out`, `WORK = HERE/work`,
   `PLY = HERE/../0626/out/Megido_Combined_decimated_3cm.ply` (module-level globals patched
   in `__main__`, so importing the module for reuse silently uses the wrong directories).
7. `mapping/g4geom/g4check/CMakeLists.txt:8` — `FULLCHAIN` defaults to `../../../fullchain`.

### 6.2 Stale/incorrect artifacts
8. `positions/deepest_floor_az281/out/report.txt:22` says
   `Outputs in <legacy>/mapping/g4geom/out` although the files live in
   `positions/deepest_floor_az281/out` → that report was produced before the per-position
   refactor (commit `9600b34`) and was not regenerated.
9. `mapping/g4geom/megiddo_config.json` was the pre-refactor config; it was deleted in
   `9600b34` but `make_report.py:512` still tells the reader to "enter the real detector
   positions in megiddo_config.json".
10. `claude_megido.py:6` documents `python megiddo_muography.py SKY.root TUNNEL.root`, but the
    file is `claude_megido.py` → stale usage line.
11. `mapping/0626/out/Megido_Combined_report.txt` says the decimated PLY is 249.6 MB, but
    `.gitignore` excludes it and it is absent → the PDF step is currently broken.

### 6.3 Model / physics defects and questionable choices
12. **The simulation does not contain the tunnel.** `megiddo_sim` reads only `mesh`, `n_planes`,
    `plane_size`, … (`DetectorConstruction.cc:95-125`); `tunnel_mesh`, `det_bars_file` and all
    `det_*` keys are written by `megiddo_geometry.py:1115-1149` but never consumed. A ray at
    θ=0.5° crosses 28.83 m of rock of which 1.52 m is tunnel air (`rays_g4.csv:2`) → the
    simulated overburden is ~5 % too large vertically and much more for shallow directions
    along the gallery. Acknowledged (`make_report.py:483,508`) but it is the largest known bias.
13. **No detector response.** Bars are absent from the simulation; hits are geometric crossings
    of two 38.4 × 38.4 cm planes with no charge sharing, threshold, efficiency, or light yield
    (`DetectorConstruction.cc:104-125`; `Actions.cc:115-116`). All "acceptance" statements are
    therefore ideal-detector statements.
14. **Angular resolution is not simulated:** the reconstructed direction comes from two plane
    centres 0.315 m apart with exact hit positions and no scattering smearing in the readout;
    it reproduces the generated angle to ~10⁻³ rad, so the ntuple cannot answer the resolution
    question in the brief (`analyse_hits.py:72-82`; the report lists this as a next step,
    `make_report.py:513`).
15. **Rock length includes rock *below* the detector** — `rock_m`/`opacity_mwe` accumulate all
    `Terrain` steps of the primary, including the 20 m below the base plane
    (`Actions.cc:111-114`, acknowledged at `make_report.py:216`). Use `pathlength.npz` for
    overburden, not `rock_m`.
16. **Step-level bookkeeping bias:** the length is taken as the full `GetStepLength()` whenever
    the *pre-step* volume is `Terrain` (`Actions.cc:110-114`), so a geometrically limited step
    at the Terrain/Cavity boundary is attributed entirely to rock. For a 0.86 m cavity this is a
    centimetre-level effect, but it is systematic.
17. **Generator/energy truncation:** E_min = 0.8 × range threshold of the *thinnest* rock
    (`megiddo_geometry.py:1072`) removes the low-energy tail that could still reach the detector
    through Landau fluctuations; the README calls this safe (`fullchain/README.txt:52-54`) but
    it biases the simulated rate low and the bias is direction-dependent (7.45 GeV for
    sw_stairs vs 11.43 GeV for deepest_floor).
18. **Sea-level flux for a hill top at ~160 m a.s.l.** — no altitude correction (a few % in
    normalisation), and no muon decay (irrelevant at these energies/paths).
19. **Spatial sampling is a pencil beam:** every muon is generated towards a 0.48 m disk at the
    detector, so the "rate map" is a directional scan, not an aperture integral; the effective
    area is the plane∩disk projection, which shrinks as cos θ and is only correct if the plane
    stack is the true aperture. Consequence: the simulation cannot validate an acceptance
    model, only relative transmission.
20. **Homogeneous limestone** for fill + bedrock (`fullchain/README.txt:57-59`) — intended as the null
    hypothesis, fine, but must never be quoted as a prediction of the real rock.
21. **Cavity margin inconsistency:** `make_terrain.py:382-395` computes `cav = r_env + 0.25`
    and *aborts* if the cavity would leave the rock; `megiddo_geometry.py:1103` uses
    `r_env + 0.05` and performs no shallow-detector check → a detector placed close to the
    surface can produce a cavity poking through the terrain unnoticed.
22. **Material mismatch between validation and production:** `g4check.cc:86-90` always uses
    `G4_POLYSTYRENE` and limestone, while `megiddo_sim` uses
    `G4_PLASTIC_SC_VINYLTOLUENE` and honours `rock_material` → the "no overlaps, rays agree"
    validation does not certify the production materials.
23. **`SetSolidClosed(true)` comment is wrong** (`DetectorConstruction.cc:49`: "also builds the
    facet voxelisation"). It only marks the solid closed; the voxelisation is built lazily, and
    for 506 000 facets it is the dominant memory/initialisation cost. No guard on a
    non-manifold file (only the Python pre-check protects us).
24. **Two divergent path-length implementations:** `make_terrain.py:249-286` (no tunnel,
    `truncated` uses `under`) vs `megiddo_geometry.py:882-917` (tunnel carved, `truncated` uses
    `rock`). Same name, same output format, different semantics on the truncation flag.
25. **Duplicated constants:** `e_threshold` coefficients (`make_terrain.py:291`), path step,
    1° grid, E_min factor 0.8 and `mu+/mu- = 0.555` are repeated in
    `make_terrain.py:447`, `megiddo_geometry.py:1113` and `fullchain/README.txt:47-48`; the sign of
    `gen_mu_plus_fraction` semantics (fraction of μ⁺) is only clear from the C++.

### 6.4 Code-level bugs / fragilities
26. `make_terrain.py:48-61` reads the ESRI ASCII header by assuming at most 6 whitespace-split
    lines and stops at the first unrecognised key — a header with extra keys, CRLF quirks or
    reordered fields silently shifts into the data block.
27. `make_terrain.py:413-415`: `theta_safe = th[np.argmax(bad_rows)] - 0.5` takes the *first*
    truncated row; if the 0.5° row itself is truncated the result is 0° and no warning is
    emitted (the `--theta-max > theta_safe` warning is conditioned on a user-supplied value).
28. `megiddo_geometry.py:759-773` (`read_parameters`) `eval()`s lines of an external data file
    with empty `__builtins__` and **silently discards every exception** → a typo surfaces much
    later as a bare `KeyError`, and `eval` on a data file is an unnecessary code-execution
    surface.
29. `megiddo_geometry.py:130-153`: the default output directory is `<config dir>/out`
    (`:141`), but `out` is also one of the `paths` keys (`:135,149-150`), so a config may
    redirect it — while `run_position.py:142` and `make_report.py:526-530` hard-code
    `<position>/out`. The chain then silently keeps reading the old files (this is exactly how
    the stale `mapping/g4geom/out` report arose, §6.2).
30. `run_position.py:111-120` rewrites the macro by string replacement
    (`"/run/beamOn 200000"`); if `sim_run.mac` ever changes the event count the replacement
    silently does nothing.
31. `run_position.py:150-155` decides success by counting the substrings `"Overlap is
    detected"` / `"OK!"` in the log — any Geant4 wording change makes the check vacuous.
32. `make_report.py:56` recovers the RTK shift with the regex
    `"shift ([+-][\d.]+) m"` from `report.txt`, and `:358-359` recovers the rock range with a
    long regex from the same file; `:397,441,452-453` hard-code "8 of 9 RTK points
    (spread 0.59 m)", "506,000 facets", "92 bars", "95 placements", "2,880 directions",
    "median 8 cm". Regenerating for another position silently yields wrong prose.
33. `make_report.py:27` imports `megiddo_geometry as mg` and never uses it; `:25` imports
    `LogNorm` unused; `:31` `WORK` stays `HERE/work` in `__main__` (only `OUT`, `FIG` are
    re-pointed), so a position config that sets `work` would make the PDF read the wrong cache.
34. `g4check.cc:219` traces θ from 0.5° to **79.5°** whereas the production generator uses
    θ ≤ 81° → the validation leaves the 80–81° band uncertified.
35. `g4check.cc:177` writes `rays_g4.csv` in the CWD by default (run_position passes no path,
    `run_position.py:150`), so the file lands in `out/` only because the CWD is `out/`.
36. `Config::Resolve` is applied to `mesh` only (`DetectorConstruction.cc:95`); `output` is used
    raw relative to the CWD (`Actions.cc:37,60`) → runs work only because the driver sets
    `cwd = out/sim`.
37. `analyse_hits.py:115-118` masks `hs < 10` *after* computing `tr`/`err`; a bin with `h = 0`
    and `hs ≥ 10` gets `tr = 0` with `err = inf`, which then propagates into plots without an
    explicit invalid marker.
38. `claude_megido.py:26-30` equates live time with `(#nonzero rate bins) × bin width`; any
    run shorter than one 0.4 h bin is over-counted (and the "0.4 h" assumption comes only from
    the docstring).
39. `claude_megido.py:33-35` `rebin2` hard-codes `k=2` and a square array — a 50×50 or
    rectangular `txtyN` raises `ValueError`; `:76` hard-codes degree 6 for the sky fit.
40. `analyse_hits.py:58-63` (CSV path) assumes Geant4's `<out>_nt_hits[_tN].csv` naming; a
    change in the analysis-manager file naming yields an empty `glob` and a confusing error.

### 6.5 Platform assumptions
41. POSIX/bash only: `run_position.py:44-47` builds
    `bash -c 'source "<g4sh>" >/dev/null 2>&1; <cmd>'`; `source` is bash-specific.
42. The reports/configs were produced on macOS with Python 3.12 (`mapping/g4geom/README.txt:27`), Geant4
    11.3.2 built at a private `geant4-install` tree (`sim.log:3`), and a case-preserving filesystem; the
    legacy `.gitignore` also lists `DET*_filter.csv` at top level, implying the raw data lived
    next to the code.
43. No `pyproject.toml`/lockfile anywhere → dependency versions are unknown (only "Python 3
    with numpy, scipy, matplotlib", `fullchain/README.txt:5-7`).

### 6.6 Top five (for the report-back)
1. Tunnel not in the simulation (`DetectorConstruction.cc:95-125` vs `g4check.cc:100-103`).
2. Real bars not in the simulation; no detector response (`Actions.cc:115-116`).
3. `parameters.data` and the raw OBJ/2017 model are outside/gone → geometry not regenerable.
4. Absolute developer paths in committed configs/reports/macros.
5. Two divergent path-length implementations + hard-coded numbers in the PDF text.

---

## 7. Dependencies

### 7.1 Python packages actually imported

| package | used by | for |
|---|---|---|
| **numpy** | all 7 scripts | arrays, OBJ parsing, meshing, resampling |
| **scipy** | `megiddo_geometry.py` (`ndimage`, `spatial.cKDTree`, `signal.fftconvolve`), `make_terrain.py` (`ndimage.distance_transform_edt`), `claude_megido.py` (`ndimage.label`, `generic_filter`) | morphology, KD-trees, FFT registration, labelling |
| **matplotlib** (Agg) | `make_terrain.py`, `megiddo_geometry.py`, `make_report.py` (+`backend_pdf.PdfPages`, `colors.LogNorm`), `analyse_hits.py`, `claude_megido.py`, `mapping.py` | figures, PDF |
| **uproot** | `make_report.py:198`, `analyse_hits.py:44`, `claude_megido.py:21` | ROOT I/O |
| **pillow** (`PIL.Image`) | `mapping.py:201-217` (texture sampling) | texture colours |
| rasterio (optional) | `make_terrain.py:88-105` | GeoTIFF input |
| laspy (optional) | `make_terrain.py:125-136` | LAS/LAZ input |

Standard library only elsewhere: `argparse, glob, json, math, os, re, shutil, struct,
subprocess, sys, textwrap, time`. No `trimesh`, no `scikit-image`, no pandas in the sim chain
(pandas/XLSX appear only in the missing `position3` producer).

### 7.2 Geant4 features/modules required

- **Geometry:** `G4TessellatedSolid` + `G4TriangularFacet` (large meshes: 506 k and 78 k facets),
  `G4Box`, `G4ExtrudedSolid`, `G4PVPlacement`, `G4Transform3D`, `G4RotationMatrix`,
  `G4GeometryManager`, `G4Navigator`, `G4TransportationManager`, `G4GeomTools::PolygonArea`.
- **Physics:** `FTFP_BERT` (standard EM + hadronic), `G4MuonPlus/Minus`, `G4ParticleGun`,
  `G4GeneralParticleSource` (pictures only), `G4NistManager` (G4_AIR, G4_PLASTIC_SC_VINYLTOLUENE,
  G4_POLYSTYRENE, elements).
- **Framework:** `G4RunManagerFactory` + multithreading (8 workers used), `G4UserRunAction`,
  `G4UserEventAction`, `G4UserSteppingAction`, `G4UserStackingAction`, `G4VUserActionInitialization`,
  `G4VUserPrimaryGeneratorAction`, `G4Exception`.
- **Output:** `G4AnalysisManager` with the **ROOT** backend (ntuple merging) *and* the **CSV**
  backend (fallback), plus a plain-text summary written by hand.
- **UI/vis:** `G4UImanager`, `G4UIExecutive`, `G4VisExecutive`, offscreen **TSG**
  (`/vis/open TSG_OFFSCREEN`), **OpenGL** for interactive (`/vis/open OGL`), trajectory
  filtering/models, `/vis/tsg/offscreen/set/file`.
- **Build:** CMake ≥ 3.16 with components `ui_all` and `vis_all`; C++17.
- **Not required:** GDML/Xerces, HepMC, Pythia8, Python bindings, ROOT itself (only uproot on
  the Python side), any external geometry library.

---

## 8. Recommended layout for this repo and baseline commands

### 8.1 What to copy (and what not)

Committed **code** (small, text):
```
sim/                                  <- from fullchain/ (C++ + macros), tunnel-aware
  CMakeLists.txt  megiddo_sim.cc
  include/{Config,Actions,DetectorConstruction,MuonFlux,PrimaryGeneratorAction}.hh
  src/{Config,Actions,DetectorConstruction,MuonFlux,PrimaryGeneratorAction}.cc
  macros/{production.mac,vis.mac}     <- production.mac = mapping/g4geom/sim_run.mac
tools/geometry/
  build_geometry.py                   <- megiddo_geometry.py (paths made repo-relative)
  build_terrain.py                    <- make_terrain.py (kept as the mesh/cfg library)
  run_position.py                     <- run_position.py (drop G4SH; use scripts/g4env.sh)
  make_report.py                      <- make_report.py (optional, last)
  scan_qc.py                          <- 0626/mapping.py (optional upstream QC)
  g4check/{g4check.cc,CMakeLists.txt,pictures.mac,vis.mac}
tools/analysis/
  analyse_hits.py                     <- fullchain/analyse_hits.py
  transmission_ratio.py               <- claude_megido.py (needs its hist producer first)
configs/positions/
  sw_stairs_15m_az61.json             <- positions/sw_stairs_15m_az61/config.json
  deepest_floor_az281.json            <- positions/deepest_floor_az281/config.json
docs/
  legacy_code_review.md               (this file)
```
Data products from the generated `out/` (large, into the symlinked store — **not** the repo):
```
data/geometry/sw_stairs_15m_az61/{terrain.tmesh,tunnel.tmesh,detector_bars.csv,
                                  pathlength.npz,terrain.cfg}
data/geometry/deepest_floor_az281/{...same...}
data/reference/{rays_g4.csv,g4check.log,sim.log,report.txt,
                Megiddo_LiDAR_Geant4_report.pdf, *.png}
data/survey/{RTK...csv, *_ITM.prj, *_ITM.shp.xml, Megido_Combined.mtl,
             0626/out/Megido_Combined_report.txt}
```
Do **not** migrate: `test.txt` (unrelated proposal), `Meggidp_subterain_Systeml.obj.mtl`
(orphan), `HistsOut*.root` (no producer), `position3/*` binaries (separate data-analysis
branch), the `*.pptx`/`*.pdf` site maps.

Note the mesh-path rule: `Config::Resolve()` resolves `mesh` **relative to the config file's
directory** (`Config.cc:50-52`), while `output` is relative to the CWD (`Actions.cc:37`).
So `terrain.cfg` and `terrain.tmesh` must stay together in `data/geometry/<pos>/`, and every
command below is therefore run **from the repo root** (never `cd` into `data/`: it is a symlink,
so `../..` would resolve in the target filesystem, not in the repo).

### 8.2 Baseline reproduction (newest position: `sw_stairs_15m_az61`)

The committed `.tmesh` + `detector_bars.csv` + `pathlength.npz` + `terrain.cfg` are sufficient —
**the missing raw OBJ is not needed** for the baseline (it is only needed to regenerate geometry).

```bash
# 0. environment (repo-root, Geant4 11.4.3 + compiler from the conda-forge env)
source scripts/g4env.sh
uv sync                              # numpy, scipy, matplotlib, uproot, pillow

# 1. stage the committed geometry products (LEGACY = legacy source root)
POS=sw_stairs_15m_az61
mkdir -p data/geometry/$POS
cp "$LEGACY"/mapping/g4geom/positions/$POS/out/{terrain.tmesh,tunnel.tmesh,\
detector_bars.csv,pathlength.npz,terrain.cfg} data/geometry/$POS/

#    record provenance (sha256 of the files actually used)
sha256sum data/geometry/$POS/*
#   terrain.tmesh     c807bbc888b8bf07d34efb3349e7d9dd24e5eceab1d37be7ad5c532159e14f0a
#   tunnel.tmesh      76ac172726d0697c0501e59e3caee3909ebf8cd466cfde2173052a23f8f69eae
#   detector_bars.csv 60cea1b183db8bd32f0c9806d5fb893073b3f037c4cf903c3ed6614df7e4f328
#   terrain.cfg       c5656c4133a212883e9f43b90e94008bd8465d1bfb614876557667eb0d074945
#   pathlength.npz    b3761c96bc82424226c39c15669d4ec82d69dc531ebb2c87d817b186623d8af8

# 2. build the simulator (tunnel-aware version to be added; today = legacy fullchain)
cmake -S sim -B build/sim -DCMAKE_BUILD_TYPE=Release
cmake --build build/sim -j

# 3. production run (200k muons, 8 threads, seeds 12345/67890, cut 1 m)
mkdir -p runs/2026-12-04_$POS/sim
cp sim/macros/production.mac runs/2026-12-04_$POS/sim/run.mac   # 200000, seeds 12345/67890
build/sim/megiddo_sim data/geometry/$POS/terrain.cfg \
    runs/2026-12-04_$POS/sim/run.mac -t 8 \
    --out runs/2026-12-04_$POS/sim/megiddo_rock.root

# expected: "events generated 200000", exposure 6920.88 s (0.0801 d),
# ~3.1 k rows in "hits", ≈1 640 muons/h; cf. data/reference/megiddo_rock.root.summary.txt

# 4. open-sky reference (same geometry/mesh, rock -> air, low E_min)
build/sim/megiddo_sim data/geometry/$POS/terrain.cfg \
    runs/2026-12-04_$POS/sim/run.mac -t 8 --sky --emin 0.2 \
    --out runs/2026-12-04_$POS/sim/sky.root

# 5. analysis (transmission map + expected opacity)
uv run python tools/analysis/analyse_hits.py \
    runs/2026-12-04_$POS/sim/megiddo_rock.root \
    --sky runs/2026-12-04_$POS/sim/sky.root \
    --paths data/geometry/$POS/pathlength.npz \
    -o runs/2026-12-04_$POS/muography_maps.png

# 6. geometry validation (tunnel + 92 bars, overlaps + navigator ray trace)
cmake -S tools/geometry/g4check -B build/g4check -DFULLCHAIN="$PWD/sim"
cmake --build build/g4check -j
build/g4check/g4check data/geometry/$POS/terrain.cfg \
    runs/2026-12-04_$POS/rays_g4.csv
#   expect 95 "OK!" lines, "traced 2880 rays"; compare rock_m/tunnel_m to pathlength.npz
```

Geometry regeneration (needs the missing raw inputs of §5.1) would be:
`uv run python tools/geometry/build_geometry.py --config configs/positions/sw_stairs_15m_az61.json`,
then steps 2–6. Geant4 version note: the legacy baseline is **11.3.2** (`sim.log:3`), this repo
uses **11.4.3**; the first task after migration is to re-run steps 3 and 6 and confirm the
200 k-event rate and the 2880-ray table are unchanged within statistics before any new
physics is added.

# DATA.md — data store provenance

All large data live outside Git under `data/` and `runs/`, which are symlinks
into `/data/hadar/megido-muontomography/`. Code uses only repo-relative paths
(`data/...`, `runs/...`); nothing here is committed.

Provenance of everything below: **legacy project export, 2026-12-04**
(read-only copy of the previous project tree). See
`docs/legacy_code_review.md` for what each file is and which upstream raw
inputs are missing.

Total staged size ≈ 105 MB; per directory (`du -sh`, rounded up):
`geometry` 49 MB, `reference` 22 MB, `measured` 21 MB, `docs` 14 MB,
`survey` 1.2 MB.

## `data/geometry/<pos>/` — Geant4 geometry products (baseline input)

One directory per detector position, staged from the legacy generated
`out/` directory. `terrain.cfg` resolves `mesh = terrain.tmesh` relative to
its own directory, so config and meshes must stay together. The `.ply` copies
are the same surfaces for MeshLab/CloudCompare (visual QA only, not read by
the code).

| position | file | sha256 |
|---|---|---|
| sw_stairs_15m_az61 | terrain.tmesh | `c807bbc888b8bf07d34efb3349e7d9dd24e5eceab1d37be7ad5c532159e14f0a` |
| sw_stairs_15m_az61 | tunnel.tmesh | `76ac172726d0697c0501e59e3caee3909ebf8cd466cfde2173052a23f8f69eae` |
| sw_stairs_15m_az61 | detector_bars.csv | `60cea1b183db8bd32f0c9806d5fb893073b3f037c4cf903c3ed6614df7e4f328` |
| sw_stairs_15m_az61 | pathlength.npz | `b3761c96bc82424226c39c15669d4ec82d69dc531ebb2c87d817b186623d8af8` |
| sw_stairs_15m_az61 | terrain.cfg (staged) | `a357db01f7ce3f74d75af47047eeb87145e9e82cd637bb8775411cf6985e8500` |
| sw_stairs_15m_az61 | terrain.cfg (legacy original) | `c5656c4133a212883e9f43b90e94008bd8465d1bfb614876557667eb0d074945` |
| sw_stairs_15m_az61 | terrain.ply | `84678750190c9e0c04925a77b79e915c6b176d5f997e247797537bdd6e138f31` |
| sw_stairs_15m_az61 | tunnel.ply | `d9d4cb92b06f1ffe68acd79394c3474670f92a83807a06144357dd9a9d0b1144` |
| deepest_floor_az281 | terrain.tmesh | `fff3978b83c01059191a187c67029e9b6f053bc87e8559fcb7d83398b9311e43` |
| deepest_floor_az281 | tunnel.tmesh | `ebbf67e4142f24571ed801ee235c0f8c744d308f2d02f1e72ff897ab29d26c38` |
| deepest_floor_az281 | detector_bars.csv | `3e0756b0074a16c21c58e8d50b2daf4ac3c487933db100f89e5dd29dd606333f` |
| deepest_floor_az281 | pathlength.npz | `54ae05e8bd14b3c1a90723cfef1dbf331468a76bb285cdeb1145486aa12eb74f` |
| deepest_floor_az281 | terrain.cfg (staged) | `2409f5dbf8aa9181d269f7a6445679e43192c63fad7f8e5d44dfe10ed70b5141` |
| deepest_floor_az281 | terrain.cfg (legacy original) | `da03353e0ebf7d6669641246ecb6ed86a0e64bd9d37793f2b19c9a2319f2dc19` |
| deepest_floor_az281 | terrain.ply | `d6dbe9f562503f23fb304fa9b4871a8bcbfeedb1f23f856cabd153ccfaaf1e93` |
| deepest_floor_az281 | tunnel.ply | `edcc78bf96c0f705945e4f1890af9189099b3d642c9a5773aa87d72a7e256025` |

The four staged geometry files whose hashes are unchanged
(`terrain.tmesh`, `tunnel.tmesh`, `detector_bars.csv`, `pathlength.npz`) and
the recorded *legacy original* `terrain.cfg` hash match
`docs/legacy_code_review.md` §8.2 exactly. The staged `terrain.cfg` differs
from the legacy hash **only** in the header comments: the developer-machine
absolute input path was replaced by a repo-relative note (see review §6.1
item 1). No key or value changed — verified by diffing the key/value body
(`grep -v '^#'`) of staged and legacy files, which is identical for both
positions.

## `data/reference/<pos>/` — legacy baseline outputs (E00 comparison target)

`megiddo_rock.root` (200 k-event `hits` ntuple), `megiddo_rock.root.summary.txt`
(exposure record), `sim.log` (Geant4 11.3.2 MT run), `report.txt` (geometry
report), `Megiddo_LiDAR_Geant4_report.pdf`, `overview.png`, `tunnel.png`,
`georef.png`, `pathlength.png`, `report_figures/`.
`sw_stairs_15m_az61` additionally has `rays_g4.csv` (2880 navigator rays) and
`g4check.log` (95 placement overlap checks + ray trace).

`report.txt` still contains the original developer-machine paths as historical
record; it is not read by any code path except `make_report.py`'s regexes.

## `data/survey/` — survey / registration inputs

- `Tel Megiddo RTK Points - 20170814_183407*` — RTK control points: `.csv`
  (WGS84 lat/lon/alt), `.prj` (EPSG:4326), `_ITM.prj` (EPSG:2039 Israel TM
  Grid), `_ITM.shp/.shx/.dbf/.sbn/.sbx/.shp.xml` (projected shapefile used by
  `build_geometry.py`'s dBase reader), plus the delivered `.zip`.
- `Megido_Combined.mtl` — material split (hill vs tunnel `Solid`) of the raw
  scan; the `.obj` itself is missing (review §5.1).
- `Megido_Combined_report.txt`, `Megido_Combined_{grid,views,treads}.png` —
  QC outputs of the raw-scan tool (`tools/geometry/scan_qc.py`).

## `data/measured/` — real detector data (kept for later, not used by E00)

- `HistsOut*.root` (5 files) — measured histogram inputs of
  `tools/analysis/transmission_ratio.py` (`rate` TProfile + `txtyN` TH2).
  Their producer (csvtoroot + ROOT macro) is not in the legacy source.
- `position3/` — position-3 real-data analysis products (`output.root`,
  `real_pairs.csv`, charge/position/track figures, `.xlsx` fit summaries).

## `data/docs/` — site maps and legacy documents

`maps.pptx`, `megido_site.pptx`, `meggido_map2.pdf`, `megiddo_map.pdf`
(site maps / presentations), `muography_result.png` (measured-data void-search
result), `Megiddo_LiDAR_Geant4_report_<pos>.pdf` (legacy generated reports,
duplicates of `data/reference/<pos>/`).

## Not migrated

`test.txt` (unrelated text), the orphan `Meggidp_subterain_Systeml.obj.mtl`,
the raw scan `.obj`/textures and `parameters.data` (absent from the legacy
tree — see review §5.1), and the `work/` caches (regenerable only with the
missing raw inputs).

## `runs/` — experiment outputs

Written by this project, not legacy. Layout: `runs/E00_<pos>/` for the
baseline reproduction, `runs/geometry/` for geometry regeneration caches.

## E07 rebased stations (`runs/E07_stations/<station>/`)

E07 Phase B (spec Amendment A) needs stations at seven tunnel positions for
which no LiDAR rebuild is possible (the raw inputs are absent).  They are
produced by the **exact rigid rebase** `tools/geometry/rebase_station.py`:
the committed `data/geometry/sw_stairs_15m_az61` terrain/tunnel meshes are
translated by `-shift` and the 92 bars are rebuilt at the station's own
azimuth/tilt with `build_geometry`'s functions.  The transform is gated by a
ray-trace identity: rock path lengths through the written rebased meshes,
cast from the new origin, must equal those through the originals cast from
`origin + shift` (3740 rays, tolerance 1e-6 m).  Measured: **max |dL| = 0.0 m
on all seven stations** (records `runs/E07_rebase/<station>.json`).
Task 42 re-sited five stations (T00_t45p, T00_t0, T01, T06, T13; the shifts
below are the Task 42 values, the other two are unchanged) and re-ran the
gate: still **0.0 m** on every station.  See `experiments/reviews/E07_plan.md`
§7 for the position changes and the Gate4 fit evidence.

`shift` is the envelope-centre displacement from the committed frame origin
(ITM 217397, 721133, 129.12), including the `z_half(tilt) - z_half(0)` raise
of a tilted station so the tunnel floor keeps its world height.

| station | shift (E, N, Up) [m] | origin ITM | terrain.tmesh sha256 | detector_bars.csv sha256 |
|---|---|---|---|---|
| T00_along_t45p | 36.775, 19.525, 2.09201 | 217433.775, 721152.525, 131.212 | `8c860d0ab8a51e4faf50d03427615064ef7159cc3512c8634e3662110e0b87a5` | `46d394aff107e332eb1e8b3d8b68272638ded7c6dfc13638a2562cf983efab0b` |
| T00_along_t0 | 36.675, 19.575, 2.000 | 217433.675, 721152.575, 131.120 | `1b600fd52d03e51ec11dd25ec23344775bdde806f3cc9f083d829a5f590168c5` | `96778ac3a242cbb92b9ecd662a28b04bdb7ffc86f3cfda6fcad4503f9fa29719` |
| T03_along_t0 | 24.584, 13.584, -0.800 | 217421.584, 721146.584, 128.320 | `90f4a787fdf8b24c027775931a63978f3ceda3de5f0fdecbf302ee4ec3074d30` | `a5803b12dbc91617e76e8fbc38d14538754376275ef470b2894bf17b07af1864` |
| T06_along_t0 | 12.513, 6.463, -0.200 | 217409.513, 721139.463, 128.920 | `8ec28d24a3da34d3d1c542f25042a1322fd1c884e6bb26e184cbcbbfabb17f29` | `fc89924ede1b44ec828cddeb15df70a816116fc8db122eaa0414bd29d218e995` |
| T10_along_t45m | -4.116, -1.625, 0.292 | 217392.884, 721131.375, 129.412 | `8dd58f8c249cfe449b53a37572e4a37d586bc1d9bf6f59dc660c2b3012d267cf` | `1c21f0f4105f6553e93aac641ba7bbd0d6f65179bbc97508bfefb25efbef1b78` |
| T01_across_t45m | 32.657, 17.825, -0.507994 | 217429.657, 721150.825, 128.612 | `b83c229a78c21ec2ff6f7f436cf7880ae3c79c20f6db9265847c93d7d1de0e6f` | `0a156f3df1d4b9bb45d9ee727c4a2534836dab0ffd9f55180038cefe9e3cb7e2` |
| T13_along_t45m | -12.175, -10.325, 1.89201 | 217384.825, 721122.675, 131.012 | `43989650c6a194c4b701f789310311e9239f776bd6f6f08f44573ee232e974d2` | `1b40b6dccdad212dc6a93286aa2621ab5100b4d53ff5153793183bc0ba3032b6` |

`tunnel.tmesh` sha256 per station and the `terrain.cfg` sha256 are in the
same records.  The bars are byte-stable against `build_geometry`'s own
construction (<= 2 um, measured 0.5-0.8 um; `tests/test_e07_r1.py`).

## Private user references (local only, gitignored — do not publish; repo is public)
- `docs/reference/cafeteria_two_view_METHOD.md` — cafeteria two-view production method (user, 2026-12-06), sha256 48817490b778c6ff…
- `docs/reference/detector/parameters.data` — cafeteria DAQ parameter file "Detector 3" (user, 2026-12-08), sha256 1c901946c3057486…
- `docs/reference/detector/benhammou2022_arXiv2205.03722.txt` — text of arXiv:2205.03722 (detector paper); PDF at `data/13bb2a10-2205.03722v1.pdf`, sha256 41614828827acdc6…

# C01 — detector parameters vs simulation; slope-scale hypotheses (task 53, 2026-12-08)

Inputs: `docs/reference/detector/parameters.data` (new, user-supplied; replaces the missing
`data/raw/parameters.data` — the regenerated cfg matches it on every value), the detector paper,
C01_notes §6–7, sim cfg/code, positions jsons. Toy: `runs/C01_detector_params/toy_checks.{py,json}`.

## 1. Geometry diff

| quantity | sim (cfg/bars.csv) | parameters.data | paper | verdict |
|---|---|---|---|---|
| layer z [cm] | 0/6.2/31.5/37.7 | 0/6.2/31.5/37.7 | — | match (sim built from this file) |
| order bottom-up | XYXY | XYXY | 2+2 perp layers | match |
| bar width [cm] | 3.2 | 3.2 | **3.3** | **paper +3.1 %** (file+sim agree; if paper right, W/positions carry +3 %) |
| pitch / side / h / L [cm] | 1.6 (=w/2) / 2.3345 (=√(1.6²+1.7²)) / 1.7 / 40 | 1.6 implied (0.4 grid = pitch/4) / same | —/—/1.7/40 | match |
| bars/layer | 23 | 23 (+9 spare ch) | 23 | match |
| alpha | unused (geometry exact from w,h) | **43.08°** | — | **file off by 0.18°** (geometric 43.26°); ≤0.4 % effect |
| offsets / origin | 0 per layer; bottom-left L0 | 0; bottom-left | — | match (cfg det_origin_offset = envelope centring only) |
| enclosure | air 44×44×43.4 cm | — | box 65×65×**80** cm | box/Al frame unmodelled (muon-negligible); 80 cm = stand headroom (stack 39.4 cm) |
| azimuth of +Y | 61° cw from N | **281°** | — | §4 |

## 2. Reconstruction convention (ours) vs file/paper

* **Lever arm = the file's pair separations, 31.5 cm both axes** (X: z 0→31.5, Y: 6.2→37.7;
  `digitisation.py:879-899`); every pair/centre combination in the file gives 31.5 (symmetric
  stack; legacy `plane_spacing = 0.315` = pair-centre distance).
* Position = the measured two-branch fit (pitch 1.6, slopes ±1.594508, residual 8e-15 cm,
  `position3_v1.yaml:90-133`); the `continuous` branch ≡ the paper's n/N = x/(a−x) mapped to the
  horizontal (slope 1.6 to 0.35 %); `as_fitted` (baseline) adds a 1.6 cm branch step at r = 0.5.
* Hit resolution: paper 3.5–4.5 mm → ours ≈ 2 mm in continuous mode (sim ~×2 optimistic); baseline
  3.05° = 53 mrad is the branch-step artefact (paper 15–40 mrad; their 15 mrad best case implies
  D = √2·4 mm/0.015 ≈ 37.7 cm — they quote the outer gap as the lever arm).

## 3. Slope-scale hypotheses (handles: s_bulk 0.864±0.014; s_x 0.853, s_y 0.883; support edges
0.9575/0.9525 sharp ±0.005; sim sd 0.3339/0.3242; reachable geometric edge = 35.2/31.5 = 1.117)

**Decisive relation**: a reco divisor D predicts s = 31.5/D *and* measured edge = W/D — edge and
bulk co-scale (edge/s_bulk = 1.10–1.12 ≈ 1.117 both axes ✓). A physical separation change (B)
leaves the measured edge at W/31.5 = 1.117, independent of L_phys.

| hypothesis | prediction | verdict |
|---|---|---|
| A, D = 31.5 (file pairing) | s = 1; edge 1.117 | excluded (edge 0.958) |
| A, D = 37.7 (outer gap, global) | s_x = s_y = 0.8355; edge 0.934 | survives ~2σ (s 2σ low, edge 2.4 % low vs ±2 % W-definition); plausible one-line bug |
| A, D = 36.8 (active width 23×1.6) | s_x = s_y = **0.857**; edge **0.957** | **best single-constant fit** (s 0.5σ, edge exact); width/lever-arm constant mix-up plausible |
| A + C (DAQ position constants on 3.3-family pitch, real 3.2) | s = 0.861; edge 0.963 | fits both handles; speculative |
| A, other z combos (pair centres 31.5; 25.3; 6.2) | s = 1.0/1.245/5.1 | excluded |
| B (as-built ≠ file, reco uses file) | s = L_phys/31.5 < 1 needs L_phys < 31.5; **edge stays 1.117** | **refuted** — 0.958 ≠ 1.117 (≫3σ; task's question: NO) |
| C alone (width/alpha mismatch) | s = 0.97–1.03 | excluded as the 14 % mechanism; keep as ≤3 % systematic |
| D (asic_to_layer mix-up) | divisors only ∈ {31.5, 37.7, 25.3, 6.2}; transpose bug → (1.245, 0.8355) | excluded; mapping self-consistent (ASIC_A/B/C/D→layers 1/3/2/0) and validated by per-layer multiplicities |

Edge-inverted divisors D_x = 35.2/0.9575 = 36.8, D_y = 35.2/0.9525 = 37.0 — **per-axis equal**, so
the sd split s_y − s_x = +0.031 (2–3σ) is *not* a per-axis lever arm: it is a ty-marginal shape
effect (ty bulk wider than the dilation, its edge not); re-check with the full-stat C01 run.

**Surviving: A — the producer divides by ≈36.8 cm (active-width or outer-gap constant), not the
31.5 pair separation; predicted s_x = s_y ≈ 0.857 (D = 36.8) or 0.8355 (D = 37.7). The notes'
L_eff = 36.6 ± 0.9 is confirmed and sharpened to 36.6–37.0.**

## 4. Orientation: 281° (file) vs 61° (sim)

Same convention (bearing of +Y, clockwise from true north, RH frame, origin bottom-left);
values differ by 220° — not the same, not a 180° flip. LiDAR tunnel axis at the sw_stairs
placement: **bearing 63.7°/243.7°** (PCA, 11 883 vertices within 15 m, axis ratio 6.3) → the
sim's 61° is the along-tunnel bearing (±3°); 281° is 37° off the tunnel axis, so it cannot
describe an along-tunnel sw_stairs deployment. Either Detector 3's 281° belongs to another
deployment (roof/other site — the roof C01 file is azimuth-insensitive, so C01's k and s stand
either way), or the tunnel detector was really skewed 37° in the gallery — then E02–E07 must
re-run with `det_azimuth_y_deg = 281` (the atlas is azimuth-dependent: gallery structure at site
φ ≈ 60/240; E02's cube rotates with the detector; E03/E07 directions relabel;
`deepest_floor_az281.json` inherits the same doubt).

## 5. Decisive input

**One line of the HistsOut producer code**: which z pair / lever-arm constant (and pitch
constant) divides Δx, Δy for the `Polar angle`/`azimuthal angle` histograms? It decides A-36.8 vs
A-37.7 vs A+C outright and closes the s = 0.86 question — no new measurement needed. Second ask
(orientation): does the 281° docstring describe the Megiddo tunnel deployment or another one —
what does the logbook say the +Y bearing was in the tunnel?

Provenance: `runs/C01_detector_params/toy_checks.{py,json}`; read-only elsewhere; no Geant4/git.

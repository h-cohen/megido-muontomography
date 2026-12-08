# E03 — Void location scan, single station (sw_stairs)

Part of the PROGRAM §3. Status: spec draft, 2026-12-06. Depends on S01 acceptance (or scale-calibrated acceptance).

## Question / decision
How do detectability (Q1 targeted, Q2 blind) and angular localisation (Q3) change as a void moves off the detector's zenith, and with its distance along the line of sight? The answer is the single-station atlas L_min(α, φ, D; T). It decides whether Part 2 needs tilted stations, and where.

## Hypotheses
- **H1.** The rate falls roughly as cos^n α × survival(longer path), so L_min grows steeply beyond α ≈ 40°.
- **H2.** For fixed L, closer voids (small D) are easier, because they have a larger angular size relative to the 3° resolution. Very close voids may suffer from the aperture (35 cm) and the kernel.
- **H3.** Azimuth matters through the terrain: rock paths are shorter toward the slope.

## Design
- **Coordinates:** void centre = detector + D · û(α, φ), where α is the zenith angle and φ the azimuth in the site frame. The cube is aligned to the detector axes (61°).
  - α ∈ {0, 10, 20, 30, 40, 50, 60}°
  - φ ∈ 8 directions
  - D/D_rock ∈ {0.25, 0.5, 0.75}
  - L ∈ {0.3, 0.5, 0.7, 1.0, 1.5, 2.0} m
  
  Configurations violating the ≥ 1 m cover rule (to the surface or the tunnel) are dropped and listed.
- **Dense grid via the S01 surrogate.** Each configuration gives the expected template. Q1, Q2 and Q3 are computed with the E02 machinery: 3° primary bins; σ_sys {0, 1, 2, 5%} + floor; the known-null projection; T ∈ {7 d, 30 d, 90 d, 1 yr} plus the full curves.
- **Null map.** r⁰ for θ up to 60° is needed. **New Geant4 null, θ ≤ 60°**: standard generator, about 3e6 events. It also extends S(X) to the long paths; S01-r1 notes S(X) is unconstrained beyond 106 m.w.e. Size it by the requirement of ≥ 50 tracks per 3° bin out to tan θ = 1.5, or report where that is unreachable.
- **Geant4 anchors** (surrogate validation off-axis; same criteria as S01; large ΔX so the signal is measurable):
  - α = 30° and α = 50°, at φ = up-slope and cross-slope;
  - L = 3 m, at D = 0.5;
  
  4 void runs plus their references.
  - **Angular-window generator:** sample the Guan flux in a (θ, φ) window around the anchor direction. Exposure = N / (Φ_window · A_disk), with the disk on the detector, r = 2 m.
  - **Window margin:** S01-r1 showed that hard generator cuts deplete reco bins up to ~3° inside the cut and fill bins up to ~15° outside. The analysis therefore uses only bins ≥ 5° inside the window edge, and the window extends ≥ 8° beyond the analysed region. The surrogate must reproduce the edge (sampled→reco K).
  - **Nested-window check:** one anchor with the window widened by +5° must give the same Δr in the analysed bins, within error.
  - **Budget:** estimate from the S01 anchor cost scaling. Cap ≤ 30 h at 32 threads, ≤ 20 GB.
- **Sim work required** (implementation, reviewed):
  - (a) the angular-window generator, plus its normalisation unit test (exposure reproduced against the analytic Φ_window);
  - (b) `void_size_xyz_m` and a general void rotation, also needed by E05;
  - (c) record the window and the exposure in the ntuple and the summary.
  
  Tilted detectors (E06 requirements list) are NOT part of E03; they belong to the Part-2 spec.

## Outputs
- `runs/E03_*` (null60, anchors, atlas grid)
- `experiments/reviews/E03_results.md`
- figures:
  - L_min(α, φ) polar maps per T and per σ_sys;
  - T_det vs α for L = 1 m;
  - the localisation error vs α
- the viewer study manifest `tools/viewer/studies/E03.json`, which activates mode 2 for a single station (V6)

## Acceptance / failure / stop
- **Accept:** the anchors pass the S01 criteria; the nested-window check passes; the atlas is monotone in L and smooth in α (violations explained).
- **Failure:** if the anchors fail, restrict the atlas to α ≤ 20° (the E02-like regime) and flag the rest "surrogate unvalidated".
- **Stop:** do not add anchors beyond the 4 unless one fails and a single retry is scientifically justified.
- Independent review before the Geant4 runs (max 2 rounds).

## Amendment A (2026-12-06, after review E03_r1)
- **Run list:**
  - null60 3.0e6;
  - the α = 30° cross-slope anchor pair, L = 3 m, 2.3e6 each;
  - the nested-window pair `_w25`, 0.2e6 each, **reseeded** with seeds distinct from the anchor pair.
  
  α = 50° is dropped (infeasible).
- **Nested-window test:** a tripwire only, since at N/8 it has no power against a 5–10% edge bias. The edge guarantee rests on the 8° margins plus the sampled-space window in the surrogate.
- **New acceptance item:** a null60 reco-map closure against the surrogate per 3° bin out to θ = 45.5°, binned in X including 106–122 m.w.e. (needed because X reaches 121.7 m.w.e. up-slope within α ≤ 45°). The S(X) fit is extended with null60.
- **Atlas scope:** horizontal station, tan θ ≲ 1 (α ≲ 45°). α = 50/60° shown as "no acceptance — tilted stations, Part 2".
- **S(X) badges:** flag any template whose X − ΔX falls below the fitted S range.

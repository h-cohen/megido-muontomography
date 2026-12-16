# Research decisions log

Record only durable decisions that future sessions should not re-derive. Keep entries brief; link evidence/specs. Do not use as a chronological chat diary.

## Decision entries
<!-- Format: date | decision | alternatives | rationale/evidence | implications -->
- 2026-12-04 — Geant4 11.4.3 (GDML, MT, Qt) installed from conda-forge into `/data/hadar/megido-muontomography/g4env`, symlinked as `.g4env` (gitignored); alternatives: source build (no cmake/X11 dev libs on host), system packages (none); rationale: reproducible pinned binary incl. datasets, no root needed; implications: C++ builds use `.g4env` toolchain; Python stays on uv (code-standards conda exception justified by C++ toolkit).
- 2026-12-04 — Repo is self-contained; legacy source is copied, never referenced by path; large/raw data gitignored.
- 2026-12-04 — Geometry uses the existing LiDAR-derived meshes (terrain/tunnel ply+tmesh); raw LiDAR not required (user decision).
- 2026-12-04 — Agents: OpenCode only (user directive); halt if OpenCode unavailable.
- 2026-12-04 — E00 accepted: migrated code reproduces legacy baseline (see `experiments/reviews/E00_baseline_comparison.md`); legacy code is now frozen as reference, physics changes only via specs E01+.
- 2026-12-04 — Primary position = `sw_stairs_15m_az61` (user). Detector response calibrated from measured `data/measured/position3` (user). Void phase (user-injected simulated voids, resolution/detection tests) DEFERRED until discussed with user; no void work before then.
- 2026-12-04 — Deliverable before void phase: "ready baseline" (E01: tunnel-aware geometry + real 92-bar detector + measured-calibrated digitisation, no voids) + a setup verification report for the user.
- 2026-12-04 — Position reco convention = same_cell (review r1: ~0 bias/layer; next_cell 3.0° was an artefact). Maps use reconstructed 4-of-4 tracks (3-of-4 variant), truth maps alongside.
- 2026-12-04 — Review r2 blocker (generator defocusing: 368 m air stand-off + 0.48 m pencil disk → MCS losses; also no in-scatter in rock) affects ALL absolute rate/acceptance/transmission incl. legacy. Valid now: per-track resolution, R3/R2 tunnel ratio, geometry, detector model. Fix design is a user-facing decision (options in setup report); review rounds exhausted.
- 2026-12-04 — Exception (user): viewer verification + UI upgrade done by an Opus Claude subagent, not OpenCode. Viewer visual modes must stay data-faithful (no invented density/void structure).
- 2026-12-04 — Scene viewer v2 (`reports/scene_viewer.html`, build `tools/viewer/build_viewer.py`, verify `tools/viewer/verify_viewer.py`): Opus-verified, 14/14 geometry checks PASS; computed 4-of-4 acceptance cone θmax 46.1° (axes) / 55.8° (diagonals). Uses three.js 0.169 from unpkg (needs internet).
- 2026-12-05 — User opened the void phase (E02): cubic air voids directly above the detector, L = 2.0→0.3 m; detection procedure from first principles; results into viewer. Next phase E03 = multiple / tilted detectors.
- 2026-12-05 — PI decision: the generator fix is folded into E02 as Stage 0, because absolute rates are needed for exposure-to-detection: vacuum outside the rock (the sea-level flux already includes the atmosphere) + disk radius chosen by in-scatter convergence pilots. Paired same-seed runs (reference vs void) isolate the void signal; T_det comes from Asimov + toys, not from simulating months of exposure.
- 2026-12-05 — Viewer v3: declutter per user ("minimalistic, only simulated data"), offline self-contained bundle; r128 vendor deletion approved.
- 2026-12-05 — User correction: keep X-ray, point-cloud, heatmap modes + live telemetry (+ enhancements: probe, flux clock); declutter applies only to rays/survey/sphere/world box. v2 source recovered from the Opus agent transcript.
- 2026-12-05 — E02 Amendment A: void templates via void-targeted generator (disk at void centre, paired targeted ref) — standard generator needed ~8 days; disk r=2 m accepted with ±5% normalisation systematic + nested check.
- 2026-12-05 — Viewer v4: 'Studies' section, manifest-driven (tools/viewer/studies/*.yaml) so E02 full-run results refresh by rebuild; every study element toggleable (user request).
- 2026-12-05 — E02 review r1 CHANGES_REQUIRED accepted in full: full scan uses STANDARD generator (r=2 m, θ≤17°, paired prefix seeds, ~1.2e7 ev ~12 h); targeted generator kept as documented negative result; recentred odd 3° bins, symmetric 3×3 window; smoothed null map + gating KS for blind T_det.
- 2026-12-05 — E02 r2 APPROVE. Full scan launched 15:04 UTC (32 thr, ETA ~07:40 UTC Dec 6). Blind-sensitivity physics projection: smoothed null treated as known expectation, σ_sys = model uncertainty, null-MC reported separately as sufficiency check (reviewer agreed with PI). Key finding (r2): blind L=0.3 saturates far below threshold at σ_sys≥2% → systematic-limited, not exposure-limited; motivates E03 designs that cancel model systematics.

## 2026-12-05 — Repo goal restated; flux calibration is a required stage (user + PI)
- User: the goal of the repo is to analyse the REAL detector with Geant4 events normalised to the CALIBRATED flux.
- Audit (`docs/sim_chain_evidence.md`, task18): only the digitiser is calibrated from data. NO sim-vs-measured flux calibration exists. All sim maps, E02 included, are in raw Guan-flux units. The "6 % floor" (0.9414) is a sim-internal geometric check, not data.
- Method one-pager: `docs/SIMULATION_METHOD.md` (PDF `reports/SIMULATION_METHOD.pdf`).
- Decision: add a flux-calibration stage (sim vs measured SkyRoof map, same digitiser and cuts → normalisation [+ shape]) before any absolute/real-data claim. E02 relative (paired) signals are unaffected; absolute T_det will be rescaled by the calibration.

## 2026-12-05 — Tunnel analysis is multi-position (user)
- The real-data analysis will use many detector positions along the tunnel, each simulated separately with the same chain. Positions are configs (`configs/positions/*.json`). The flux calibration (open sky) is position-independent and is shared by all of them.
- Requirement: each measured dataset must map to a position config (coordinates, depth, azimuth). Missing today: Megiddo Pos1 and position3.

## 2026-12-06 — Capability program opened (user request)
- User: a detailed experiment plan that ends in how well the detector, from simulation alone, detects voids of different sizes at different locations. Part 1: single detector. Part 2: multiple stations in the tunnel, with reconstruction. All results go into the viewer with good UX. Pos1/real tunnel data are out until more data exist.
- Plan: `experiments/specs/PROGRAM_void_capability.md` (C01 flux calibration, S01 Geant4-validated surrogate, E03 location scan, E04 correlated systematics + robust blind detection, E05 shape/contrast, E06 station survey, E07 joint multi-station detection, E08 3D reconstruction, E09 deployment optimisation, V5–V7 Capability Explorer viewer).
- Key design choices:
  - The surrogate is derived from Geant4 and accepted only where it validates against held-out Geant4 anchors.
  - Systematics are modelled as correlated physical fields, not a flat % (E02-r2 showed the flat treatment is too pessimistic and blocks blind detection).
  - The angular-window generator keeps the disk on the detector, so normalisation is exact.
- Started: C01 implementation and pilot (task19); E06 survey (task20).
- E02 driver issue: the per-run record step fails (KeyError 'threads'), so records were not appended. The runs are unaffected. Backfill after the scan; do not edit the driver while it runs.
- 2026-12-06 user inputs: 1 detector (maybe 2) → E07/E09 primary = sequential relocation of one detector, secondary = 2 simultaneous; no ROI (default 40 m around tunnel); rock = basic Middle-East limestone, 2.3 g/cm³ ±0.2 provisional (user may revise).

## 2026-12-06 — E06 done; C01 pilot raises a physics question
- E06 (`experiments/reviews/E06_notes.md`): 142 candidates, 5 m spacing over 64.5 m, 10 orientations each. Both validations pass: vertical rock Δ 4e-5 m; ray-trace vs G4 opacity median 0.34%.
  - Coverage: 2 stations 57%; 4 stations including tilt 86% (≥2 views 62%, stereo 48°).
  - Tilted detectors are the only way to see the rock within 5 m above the tunnel roof. Tilt support in the sim is needed for Part 2 (requirements listed in the notes).
- C01 pilot: k = 1.274 ± 0.033 (data 27% above the muon-only sim), Δn = +3.55 ± 0.27 (data steeper), χ²/ndf 1.27. The full run as specced (MC ≤ ½ data error) is infeasible; the agent proposes 13M events / ~5 h instead.
  - PI concern: the excess may be the sea-level soft/non-muon component, which does not reach underground. If so, applying k underground would be wrong.
  - C01 full run is held pending independent review r1 (task21r).

## 2026-12-06 — Cafeteria two-view method adopted (user-supplied reference)
- `docs/reference/cafeteria_two_view_METHOD.md` (sha256 48817490b778c6ff…): the production analysis with the same detector. Folded into PROGRAM §1b:
  - the observable is λ relative to the same detector's open sky;
  - the aperture-averaged forward model;
  - weighted SIRT with non-negativity, multi-view support, and no TV along the depth direction;
  - phantom and validation protocol;
  - pose and sky-dipole systematics;
  - δz design formula.
- "Calibrated flux" redefined: measured sky per bin × simulated transmission (under/sky). C01's deliverable is now the muon fraction of the measured sky, plus the sky structure and detector-response checks, not a single k.
- Open: detector geometry W = 35.375 / D = 38.9 cm (cafeteria) vs the sim's layer z 0–37.7 cm, to reconcile. Data requests to the user: roof orientation B, event-level files, cafetomo code.
- 2026-12-06 C01 r1 (CHANGES_REQUIRED): the one-tilt model is misspecified. Data/sim runs 1.75 at the zenith down to 0.14 at 42°, dominated by a selection/acceptance mismatch at large angles (edge bars, flag cut), not by flux. A soft component explains ≤ 15% of the excess and none of the tilt. Accepted recommendation (c): calibrated rate = measured sky × sim transmission; k_sky is not applied underground; the >10 GeV normalisation is a ±10–15% prior. task22 fixes this (no full Geant4).
- 2026-12-06 C01 slope test (task23): the measured sky is a compressed copy of the sim in tangent, s = 0.86 ± 0.02 (effective lever arm 36.6 ± 0.9 cm vs the sim X-pair 31.5 cm). Fitting s removes the tilt (Δn 3.1 → 0.44 ± 0.22) and halves χ² (1.35 → 0.68). Measured acceptance edge |t| = 0.958 (sim 1.168).
  - Two explanations remain that the sky data cannot separate: (A) the DAQ tangent lever arm differs from the true plane spacing, so all measured angles are off by 0.86, including the cafeteria analysis; (B) the sim layer z is wrong and the real X-pair spacing is ~37–38 cm. Asked the user for the real plane positions and the DAQ formula.
  - The residual sky excess k = 1.45 does not transfer underground: a perfect-efficiency sim cannot be exceeded by detector effects, so the excess is low-E/soft flux. The Guan vertical integral above 1 GeV is 60.5 m⁻²s⁻¹sr⁻¹ vs PDG ~70.
  - **Nominal underground rate = Guan (>10 GeV) × detector response from the sim, with a ±15% high-E normalisation prior. The sky-scaled product (0.217 Hz at sw_stairs vs 0.133 Hz) is reported only as an optimistic bracket.**
  - C01 full run held until the geometry is resolved.

## 2026-12-06 — E02 results accepted, with a key limitation (`experiments/reviews/E02_results.md`)
- **Targeted 3σ (nominal Guan rate, expected template):** 2.0 m in 1.4 d; 1.5 m in 6.7 d; 1.0 m in 54 d; 0.7 m in 350 d; 0.5 m in 5.5 yr; 0.3 m unreachable.
- **Blind 50%:** reachable only at σ_sys = 0 (2.0 m 6 d … 0.7 m 2.9 yr). Nothing at 2%.
- **Limitation:** the Geant4-measured paired templates are MC-limited at every size (measured/expected 1.69 ± 0.92 at 2 m … −2.9 ± 21 at 0.3 m), so the T_det values rest on the CSDA-based expected template. The paired design is less efficient than planned: once a muon enters the void its random stream diverges, and "moved" tracks (bin migration) dominate the flips (41% at 2 m → 95% at 0.3 m).
- **Decision:** the top-up (§R.5, triggered) is NOT run. Reaching 20% at L ≤ 1 m would need ~10²–10³× the events, which is pointless.
- **Program change (S01):** validate the surrogate where Geant4 can measure it:
  - (i) the survival curve S(X) and the kernel on the high-statistics null;
  - (ii) large-ΔX anchors (L = 2–4 m voids, or stacked/elongated voids), where the paired signal is measurable;
  - (iii) a combined-L amplitude fit across all six sizes.
  
  Small-void templates are then model-based (Geant4-calibrated survival × ray-traced chord), labelled "model, G4-validated at large ΔX".
- 2026-12-06 S01 (task25): PARTIAL pass.
  - Null closure on the 3e6 null passes (χ²/dof 1.12, ratio 1.008). The E02 reference shows a ~7% θ-dependent residual (suspected edge effect of the θ ≤ 17° generation cut).
  - Combined amplitude a = 1.46 ± 0.47 (shapes OK; σ_a > 0.25 target). Speed 0.05–0.14 s per map.
  - Step-3 G4 anchors (15.5e6 events, 17.5 h) prepared; the chimney needs a non-cubic void in the sim. Independent review task27r runs before launch.
- 2026-12-06 Viewer V5 (task26) delivered: Capability Explorer shell, mode 1 active on E02, modes 2/3 gated (E06 preview), tour, glossary, explain popovers, spec sheet; 0 console errors, 14/14 checks, 5/5 scripted usability tasks; 9.9 MB.
- 2026-12-06 S01 r1 (CHANGES_REQUIRED, analysis-side): the 7% residual is confirmed as a generator-cut edge effect. The surrogate r⁰ is not convolved with sampled→arrival multiple scattering; this must be fixed before the anchor analysis and E03. Step 3 reduced to ref 4.5e6 + L4 3.5e6 + L3 4.5e6 (12.5e6, ~14 h); chimney dropped; the θ ≤ 60° null is deferred to the E03 spec. Launched with the fix in parallel (task28).
- 2026-12-06 11:20 UTC (task28): S01 anchors launched at 16 threads (the machine load is high). Driver PID 3204537; ETA 2026-12-07 ~16:15 UTC.
  - Surrogate edge fix (sampled→arrival migration M): reference truth closure p 6e-4 → 0.27; joint amplitude a = 1.51 ± 0.48.
  - S(X) is valid only for 58–106 m.w.e. and is now enforced in the API.
  - Residual ~4–7% reference acceptance normalisation carried as a nuisance.
- 2026-12-06 E03 implementation (task29):
  - Angular-window generator and non-cubic/rotated voids added; the default path is bit-identical; 126 tests pass.
  - Window cost is 4× E02 per event.
  - α = 50° anchors are infeasible (≥ 1e9 events; X = 133 m.w.e.; 2.3% acceptance). A horizontal station can't see beyond tan θ ≈ 1, so large α needs tilted stations (Part 2).
  - Proposed: null60 + one α = 30° anchor (σ_tpl ≈ 0.4), 28.9 h. Under review (task30r).
- 2026-12-06 E03 r1 (CHANGES_REQUIRED, minor). Amendment A adopted: reseed the nested pair; nested test is a tripwire only; null60 closure to 122 m.w.e. added; atlas scope α ≲ 45° for a horizontal station. Launch null60 + a30cross now; `_w25` after the reseed.
- 2026-12-06 13:00 UTC E03 launched (task31): 16 threads, driver 3381688, ETA 2026-12-08 ~23:00 UTC; w25 reseeded 73311/90210.
- 2026-12-06 E04 (task32): adopted method (b′) (profile + GP inhomogeneity) gives a blind L_min of ≈ 1.65–1.75 m at 30 d–1 yr for every (δ, ℓ), vs nothing at a flat 2%. The smooth-background method (c) over-absorbs (45/32/20% at k = 6/4/2) and is rejected. The agent claims inhomogeneity is not limiting and the normalisation/spectral/density block is. Flags: a 20% mesh-vs-ntuple opacity discrepancy at tan θ > 0.7, and 99% covariance truncation. Under review (task33r); not yet adopted for the atlas.
- 2026-12-06 E04 r1 (CHANGES_REQUIRED). Blocker: a GRF projection index-order bug understated the projected inhomogeneity 2.3–4.2× in rms. Corrected: 0.4–1.4% per-bin rms per 1% δ, so at δ = 5%, ℓ = 10 m it is ~7%, comparable to the void signal. The "inhomogeneity not limiting" claim is withdrawn.
  - The 20% opacity caveat was an artefact (per-bin ≤ 1%).
  - Window study: widening 17° → 44° buys only +3% Z_A and raises the look-elsewhere threshold. The levers are external constraints on the norm/spectral/density block, and multiple stations (different view angles break the radial-mode degeneracy).
  - Fix and re-run: task34.
- 2026-12-06 E04 r1 fixes (task34): the corrected projected inhomogeneity is 0.39/0.68/1.11% map rms per 1% δ (ℓ = 1/3/10 m).
  - Blind L_min (b′) ≈ 1.7–2.0 m for δ ≤ 1% (any ℓ) and for δ ≤ 5% at ℓ = 10 m. Nothing blind-detectable for δ ≥ 3% at ℓ ≤ 3 m. σ = 0 reference 1.47/1.22/0.91 m.
  - 3 of 484 gates fail (chance level). Blind power is non-monotonic in T.
  - Final review round 2 (task35r).
- 2026-12-06 E04 r2 APPROVE. Numbers go into the atlas/viewer as "PROVISIONAL (systematics model)" after wording fixes (task36).
  - The non-monotonic blind power is genuine: Z_A saturates on the modelled floor while the null threshold drifts with residual model error. Power peaks at ~180 d and collapses at 3–10 yr.
  - The blind L_min is quoted only up to 1 yr and is flat from ~90 d.
  - Physics: low-rank, large-ℓ inhomogeneity is profiled out; ℓ ≤ 3 m inhomogeneity is void-like and kills blind detection at δ ≥ 3%.
- 2026-12-06 E07 Phase A (task37) done: tilt support is bit-identical at 0; g4check passes at 30°/45°; the tilted sky pilot gives χ²/dof 1.04–1.12. It also found and fixed a latent `void_template` R vs Rᵀ bug, which affects only off-axis analysis templates.
  - task38 verified that the E03 run configs are CORRECT (void at α = 30.000°, azimuth 194° cross-slope; window covers the footprint + 8°). S01/E04 are unaffected (on-axis). The E03 anchor analysis must use the fixed code.
- 2026-12-06 E07 Phase B plan (task39). Layouts, ≥ 2-view coverage of the region of interest:
  - (i) sw + T00 tilt 45°: 34.9%, δz 2.5 m;
  - (ii) 4 untilted along the tunnel: 49.8%, δz 2.9 m;
  - (iii) 5 incl. tilts: 85.6%, stereo 83°, δz 2.0 m.
  - Run plan: 8 station nulls × 3e6 = 36 h. The median bin gets only 21–42 detected tracks. 6 positions need a mesh rebase before launch.
  - Review task40r: is a per-station null a reference, or only a closure test?
- 2026-12-06 E07 r1 (CHANGES_REQUIRED) → Amendment A: the nulls are closure-only (the surrogate r⁰ is the reference); 8 nulls (2e6/1e6) plus a 2-station off-axis void anchor (E08 input, first G4 test of the R/Rᵀ fix), ≈ 25.5 h. Rebaser + identity gate, g4check, seeds and S(X)-range badges are required before each launch. Launch the sw_stairs pieces after S01 frees threads.
- 2026-12-06 E07 gates (task41):
  - The rebase identity passes exactly on all 7 stations; seeds are fixed.
  - The E08 anchor is a 3 m box with 96.9° stereo between sw_stairs and T00_t45p.
  - Stage 1 (sw_stairs null + anchor, 6 h) is launch-ready.
  - 5 stations fail the detector-envelope fit (the E06 clearance check was too lenient). PI decision for SIMULATION candidates: apply the minimal nudges (T00_t45p −5/−5 cm; T01 0/−10 cm; T00_t0 −15/−5 cm) and re-site T06/T13 to the nearest point passing g4check (≥ 25 cm). Real deployment positions are confirmed on site by the user.
  - All stations are S-EXTRAPOLATED (X spans 5–481 m.w.e.). The per-station nulls double as the S(X) extension both below 58 and above 106 m.w.e.
- 2026-12-06 21:30 UTC E07 re-siting (task42): 8/8 stations pass the full g4check and the rebase identity (shifts 5–40 cm; T06/T13 also adjusted in height). Layout metrics change < 1%. Stages 1+2 are gated OK (25.6 h). Launch after S01 frees threads.
- 2026-12-07 E03 null60 (task43). The surrogate closes to θ = 45.5°: χ²/dof 0.96, ratio 0.973; X > 106 m.w.e. ratio 0.977.
  - S(X) extended to 58.1–119.4 m.w.e. (`S_fit_v2`). Above ~90 m.w.e., S carries a 15–20% systematic (the nulls differ by 2.9σ at 90–100 m.w.e.).
  - E02 joint amplitude unchanged: a = 1.67 ± 0.53. E02 T_det shift up to +25% at X = 66, inside the template systematic. Quote the S version with all numbers from now on.
- 2026-12-07 Viewer V5.1 (task44) sent: a 'Simulation Experiments' panel with 7 manifest-driven experiment cards (E02 VALID, E04 PROVISIONAL, E06 VALID, E07 PLANNED, S01 PARTIAL, E03 IN PROGRESS, C01 OPEN); 10.07 MB; 0 console errors; 8/8 scripted tasks. Left out: the E04 GRF scene object, and any E03/E07 detection numbers.
- 2026-12-07 18:15 UTC E07 stage 1 launched (task45): driver 1471753, 16 threads, sw_stairs null + anchor, ETA 2026-12-08 ~06:15 UTC. Stage 2 waits for S01.
- 2026-12-07 E03 anchor (task46): first off-axis Geant4 test.
  - a = 1.24 ± 0.32 (z = 3.8 signal), χ²/dof 1.21. The localisation lands at the fixed Rᵀ direction (offset 1.2° ± 1.2°); the old code would have predicted zero signal, 19.6 bins away.
  - The nested-window tripwire does not fire. Pairing is clean beyond 13°.
  - Joint a (E02 + anchor) = 1.36 ± 0.27. The surrogate may be ~30% low, to be decided with the S01 cubes; it is carried as a scale nuisance.
- 2026-12-07 S01 anchors (task47) → **surrogate ACCEPTED** (S01 criteria, literal). L4: a = 1.074 ± 0.075 (χ²/dof 0.92, z 14.4, centroid 0.46° ± 0.45°); L3: a = 1.140 ± 0.116 (χ²/dof 1.01, z 9.9). Joint over 9 anchors (E02 ×6, E03 a30cross, L4, L3): a = 1.107 ± 0.062, consistency χ²/dof 0.30, no ΔX/size trend (0.9σ). The earlier 1.36 ± 0.27 hint was a fluctuation of the low-signal anchors. Use: templates at a = 1 (conservative for detection), carry a scale nuisance ±10% (stat 0.06 + S normalisation ~8%). Badges: S(X) v2 extrapolation flagged per config. Next: E03 dense atlas (task49), then V6.
- 2026-12-07 E07 stage 2 launched (task48): 8 runs, 13e6 events, 16 threads, all gates passed, none held; all stations badged S-EXTRAPOLATED (badge, not blocker). ETA Dec 9 04:00–13:00 UTC. Stage 1 ETA ~Dec 8 04:00.
- 2026-12-07 E03 dense atlas (task49) + review r1 (task50r, CHANGES_REQUIRED, report-only). Q1 at 90 d, D/D_rock = 0.5, δ = 1%/ℓ = 3 m: L_min 1.19 m (zenith), 1.68 (30°), 2.22 (45°). The Q2 sensitivity to the null map is a (b′) linearisation floor on a steeper map (pose ∇ln b; nonlinear toy remaps), not a null-shape problem and not a bug. The surrogate r⁰ stays the reference (E07 Amendment A); the E02-null branch is optimistic. Viewer-safe: Q1 at α ≤ 30°, Q3, rate/acceptance. Not shown as claims: Q2 blind reach, α ≥ 40°, D = 0.25 blind. Fixes in task51 (≥ 2e4 toys, intervals). Method follow-up for Part 2: a second-order pose term in (b′).
- 2026-12-08 E03 atlas r1 fixes (task51): Q2 thresholds from 2e4 toys with intervals; Q2 remains provisional (threshold moved 3% between 5e3 and 2e4 toys, beyond the toy CI; reach is a step in the threshold). Viewer V6 (task52, 10.93 MB) delivered: mode "Where can we see?" (Q1 viewer-safe ≤ 30°, Q2 wireframe/provisional, α ≥ 40° lower limits, 50/60° "needs tilted station"); S01 ACCEPTED and E03 in the experiments panel.
- 2026-12-08 Detector parameters (user: `docs/reference/detector/parameters.data`, the cafeteria DAQ file; paper arXiv:2205.03722). task53 (`experiments/reviews/C01_detector_params.md`): the sim geometry IS this file (z 0/6.2/31.5/37.7 cm, XYXY, 23 bars, 3.2 cm triangles, mapping). Slope scale s = 0.86: hypothesis B (physical spacing differs) REFUTED by the edge co-scaling (measured edge 0.958 = s·1.117); A survives: the measured-data reconstruction divides by ≈ 36.8 cm (s 0.857, best) or 37.7 cm (0.836, ~2σ). Decisive: the lever-arm constant in the cafeteria reco/HistsOut producer (asked of the user). Consequence if A: our sim is right; measured tangents need ×1/0.86 before comparison, and the cafeteria heights inherit the same ~14% scale. Orientation 281° = cafeteria (user), so not a Megiddo input; cafeteria METHOD says azimuth unrecorded → 281° may be nominal. Sim hit resolution ≈ 2 mm vs the paper's 3.5–4.5 mm → follow-up: realistic hit smearing in digitisation (minor for 3° detection bins; matters for E08 δz and angular resolution).
- 2026-12-08 Status report generator (task54): `scripts/make_status_report.sh` → `docs/status/status_report.{html,pdf}` (2 pages, numbers read from artifacts via `tools/report/report_config.yaml`, PENDING on missing). E04 key labelled "optimistic null". E07: all 10 Geant4 runs finished early (load dropped); record step failed schema check → task55 fix + backfill + per-station closure + two-station anchor.
- 2026-12-08 E07 closure (task55, `experiments/reviews/E07_closure.md`). Record bug fixed (theta window field split) and 10 records backfilled. Per-station null closure vs surrogate r⁰: χ²/dof 1.03–1.19 for 7/8 stations, incl. the tilted ones (first in-rock validation of the tilt frame; tilt-0 control 1.75–2.24). T13 FAILS (χ²/dof 35.9): 68% of its bins are outside S(X) v2 → T13 excluded from Phase C unless S(X) is extended. Normalisation k ≈ 0.63 is the tight-disk generator normalisation (scattering halo), not a surrogate bias → open item: resolve before any absolute-rate statement (shape analyses unaffected). Two-station void anchor under-powered (sw view 0.6 predicted counts; joint a = 1.49 ± 1.08; global a unchanged 1.108 ± 0.061; no 3D localisation) → re-choose the E08 anchor with a rate term (A·S·Φ in both views) before any new Geant4 run.
- 2026-12-15 E07 closure review r2 (final, `E07_closure_r2.md`): CHANGES_REQUIRED on reproducibility/wording only; numbers verified. PI decision: E07 per-station closure is NOT valid as "agreement": shape consistent at 2/8 stations (p ≥ 0.05; T03 0.14, T06 0.29), χ²/dof excess 3–20 % elsewhere, ~10σ detector-frame ty-dipole at sw_stairs, T13 out of S(X) range. Consequence for Phase C: carry a per-station shape nuisance (dipole + radial) sized from these residuals, or extend/refit S(X) per station, before any joint claim. Housekeeping: regenerate `runs/E07_closure/closure.json` with the shipped `dipole_fit()` (it was patched in place) + r2 wording edits. Report v3 (docs/status) keeps E07 as an open item only.
- 2026-12-16 Status report conventions (user-approved, v3 final): only ACCEPTED/VALID experiments; short "Y vs X" titles, with the fixed case in the title when a figure shows one case (Fig 1: α = 0°, D/D_rock = 0.5); legends name the source (fast model vs Geant4); 1–2 sentence captions; fast model explained in text + Definitions. Every build logged in `docs/status/GENERATION_LOG.md`. Keep these when regenerating.

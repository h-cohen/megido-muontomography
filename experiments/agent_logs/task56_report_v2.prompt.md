# Task 56 — Status report v2 (user feedback)

The user reviewed `docs/status/status_report.pdf` (built by `scripts/make_status_report.sh`, `tools/report/build_status_report.py`, `tools/report/report_config.yaml`). Apply their feedback. Keep everything regenerable from artifacts (no hard-coded numbers) and keep the tests passing (update/add tests).

## User feedback → required changes
1. **Only ACCEPTED and VALID experiments** in the "What was tested" table and the figures. Current set: E02 (VALID), S01 (ACCEPTED), E06 (VALID), E03 **targeted detection at α ≤ 30° only** (VALID per review `experiments/reviews/E03_atlas_r1.md`; use only `viewer_safe` rows). Remove C01 (OPEN), E04 (PROVISIONAL), E07 (running) from the table; nothing provisional (blind/Q2, α ≥ 40°) may appear in any figure. Make the filter a config rule (status in {ACCEPTED, VALID}), so newly validated experiments appear automatically. The Data section keeps ONE line on the calibration status (flux normalised to measured open sky, ±15%; the slope-scale item open).
2. **Page 2 starts with a short "Definitions" box** (plain words, 4–6 lines):
   - L_min = the smallest void edge length (cube, metres) detected with ≥ 3σ significance in the stated exposure, when the analysis looks at the void's known location (targeted).
   - D / D_rock = how far along the line of sight the void sits: the void's distance from the detector divided by the total rock thickness along that direction (0.25 = close to the detector/tunnel, 0.75 = close to the surface). Also give the typical metres.
   - zenith angle α (0° = straight up), exposure (live time of one detector), 3σ, the rock: 2.30 g/cm³.
3. **Figure 1 (size vs exposure):** remove the blind-50 %-power curve. Show the targeted 3σ L_min vs exposure as a curve with an **uncertainty band**, derived from artifacts: flux normalisation ±15 % and the model scale (a = 1.107 ± 0.062, S01) propagated to L_min (state the method in the caption). Use a continuous T axis (from the E03 α = 0 rows / T_det curves), not the coarse E02 step grid; overlay the E02 Geant4 grid points as markers as a cross-check if they agree.
4. **Figure 3 (depth) — must be self-explanatory.** Redesign: x-axis in plain words ("void position along the line of sight: fraction of the rock thickness from the detector", with metres as a secondary axis or in tick labels); y = L_min at 90 d; one line per zenith angle with a legend titled "direction (zenith angle)"; error bars explained in the caption (min–max over azimuths); add a small inset schematic (detector in tunnel, rock column, void at D, surface) drawn with matplotlib patches. Remove the in-plot text box; move the "one station gives no range → multi-station" note to the caption.
5. **Figure 4 (model validation) — replace** with a figure a non-expert understands: "Predicted vs measured muon deficit". x = fast-model predicted deficit (counts or %), y = Geant4 measured deficit, one point per test void with error bars, labelled by void size/location; the y = x line ("perfect agreement") and the fitted joint scale line. Drop points whose measurement is not significant (z < 2) or show them faded and say so. Caption in one plain sentence ("Points on the line mean the fast model predicts the Geant4 signal correctly; joint scale 1.11 ± 0.06").
6. Figure 2 (direction): only α ≤ 30° (viewer_safe); caption explains the band (min–max over 8 azimuths).
7. Every caption: what the lines, markers, bands and colours mean, in plain words. Same visual style for all figures; ≤ 2 pages.

## Verify
Regenerate; render the PDF pages to PNG and look at them; fix clutter; tests pass (`uv run pytest tests/test_status_report.py -q`).

## Rules
≤ 4 threads, nice 10. Every command < 90 s. Never use `pkill -f`/`pgrep -f`. Write only `tools/report/**`, `scripts/make_status_report.sh`, `docs/status/**`, `tests/test_status_report.py`. No git. No subagents.

## Report (≤ 8 lines)
what changed per item; how the band is computed; tests; pages.

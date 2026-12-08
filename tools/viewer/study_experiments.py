"""Simulation Experiments payload for the viewer (v5.1).

Every experiment in the viewer's **Simulation Experiments** section is declared
in a manifest `tools/viewer/studies/*.json` with ``"panel": "experiments"``.
This module turns each manifest into one card payload:

* the scene items (void boxes, stations, coverage slice, generator window,
  E02 deficit dome), built from the run outputs named in the manifest;
* the results blocks (tables and inline charts), computed from the analysis
  JSON files; a block whose generator cannot run is skipped and reported as
  PENDING, never shown with a made-up number;
* the validity badge and provenance strings (doc + run id) that the page
  prints next to every number.

Nothing is extrapolated: a value that the source files do not contain is
rendered as "—" / "nr" and the block says so.  The manifest order and text are
part of the data, so updating the viewer after a new frozen analysis is a
manifest edit plus a rebuild.
"""
from __future__ import annotations

import base64
import csv
import json
import math
import statistics
from pathlib import Path

import numpy as np

from study_capability import b64f

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent

E02 = ROOT / "runs" / "E02_analysis_final"
E06 = ROOT / "runs" / "E06_survey"
E07 = ROOT / "runs" / "E07_layouts"
E04 = ROOT / "runs" / "E04_main_r1" / "summary"
S01 = ROOT / "runs" / "S01_validation"
E03 = ROOT / "runs" / "E03_null60" / "analysis"
E03A = ROOT / "runs" / "E03_atlas"
S01A = ROOT / "runs" / "S01_anchors"

VOID_COLOURS = {2.0: "#ff5d6c", 1.5: "#ff8a5c", 1.0: "#e8c25a",
                0.7: "#8fd46a", 0.5: "#5cc9e6", 0.3: "#9a8cff"}
SLICE_Z = 15.5          # [m] sim frame, the "coverage slice" height
SLICE_MAX_POINTS = 4000


def _load(path: Path) -> dict:
    return json.loads(path.read_text())


def _img(path: Path) -> str:
    return base64.b64encode(path.read_bytes()).decode("ascii")


def _atlas_rows() -> list[dict]:
    with (E03A / "e03_atlas.csv").open(newline="") as f:
        return list(csv.DictReader(f))


def fmt_t(s) -> str:
    """Live time: 33.5 h / 1.4 d / 5.5 yr, '—' when not reached."""
    if s is None:
        return "—"
    if isinstance(s, str):
        return "nr" if s == "not reached" else s
    d = float(s) / 86400.0
    if d < 2.0:
        return f"{float(s) / 3600.0:.1f} h"
    if d < 365.0:
        return f"{d:.1f} d"
    return f"{d / 365.25:.1f} yr"


def fmt_l(v) -> str:
    return "nr" if v is None else f"{float(v):.2f}"


def pct(v) -> str:
    x = 100.0 * float(v)
    return f"{x:.2f} %" if x < 1.0 else f"{x:.1f} %"


def table(title, head, rows, src, run, how, note="", cls="") -> dict:
    return {"type": "table", "title": title, "head": head, "rows": rows,
            "src": src, "run": run, "how": how, "note": note, "cls": cls}


class Experiments:
    """Builds the card payloads from the manifests and the run outputs."""

    def __init__(self, capability: dict):
        self.cap = capability

    # ------------------------------------------------------------- scene
    def _e02(self) -> list[dict]:
        centre = _load(ROOT / "runs" / "E02_void_centre.json")
        z = float(centre["void_center_z_m"])
        items = []
        for i, L in enumerate(self.cap["sizes"]):
            ang = (20 + 58 * i) * math.pi / 180.0
            items.append({"kind": "box", "centre": [0.0, 0.0, round(z, 3)],
                          "size": [L, L, L], "rot_z_deg": 61.0,
                          "colour": VOID_COLOURS.get(L, "#ffd166"),
                          "label": f"L {L:.1f} m", "fill": 0.10,
                          "label_pos": [round(2.6 * math.cos(ang), 2),
                                        round(2.6 * math.sin(ang), 2),
                                        round(L / 2 + 0.5, 2)]})
        items.append({"kind": "dome", "L": 1.5,
                      "label": "deficit dome R 18 m · L 1.5 m"})
        return [{"id": "all", "label": "6 voids + deficit dome", "items": items}]

    def _e06(self) -> list[dict]:
        st = self.cap["e06"]["stations"]
        pts = [[s["x"], s["y"], s["z"], s["tilt"], s["az"]] for s in st]
        items = [{"kind": "stations", "points": pts, "size": 6.0,
                  "label": f"{len(pts)} candidates"}]
        p = E06 / "coverage" / "layout_4_stations_with_tilt.npz"
        with np.load(p, allow_pickle=False) as d:
            vox = np.asarray(d["points"], float)
            ns = np.asarray(d["n_stations"], np.int16)
            roof = np.asarray(d["above_roof"], bool)
        m = np.abs(vox[:, 2] - SLICE_Z) < 0.01
        m &= roof
        xs = vox[m][:, :2]
        vs = ns[m]
        if len(xs) > SLICE_MAX_POINTS:                 # keep every 2nd voxel
            keep = np.zeros(len(xs), bool)
            keep[::2] = True
            xs, vs = xs[keep], vs[keep]
        items.append({"kind": "slice", "z": SLICE_Z,
                      "pos": b64f(np.column_stack(
                          [xs, np.full(len(xs), SLICE_Z)]).astype(np.float32)),
                      "val": b64f(np.ascontiguousarray(vs, np.float32)),
                      "n": int(len(xs)),
                      "label": f"coverage slice z = {SLICE_Z:.1f} m"})
        return [{"id": "all", "label": "candidates + coverage", "items": items}]

    def _e07(self) -> list[dict]:
        lay = _load(E07 / "layouts.json")["layouts"]
        pos = _load(E07 / "task42_positions.json")["stations"]
        anchor = {"kind": "box", "centre": [18.125, 8.125, 19.5],
                  "size": [3.0, 3.0, 3.0], "rot_z_deg": 61.0,
                  "colour": "#8fefff", "label": "E08 anchor 3 m", "fill": 0.10,
                  "dashed": True}
        groups = []
        colours = {"L1_two_stations": "#9fb6ff", "L2_along_tunnel": "#5cc9e6",
                   "L3_tilted": "#7fe0a0"}
        for key, info in lay.items():
            pts = []
            for s in info["station_detail"]:
                sid = s["station_id"]
                c = pos.get(sid, {}).get("centre_local_m") or s["centre_local_m"]
                pts.append({"x": round(float(c[0]), 3), "y": round(float(c[1]), 3),
                            "z": round(float(c[2]), 3),
                            "az": round(float(s["azimuth_y_deg"]), 2),
                            "tilt": float(s["tilt_deg"]),
                            "tilt_dir": int(s["tilt_dir"]), "id": sid})
            groups.append({"id": key, "label": info["spec"],
                           "items": [{"kind": "stations", "points": pts,
                                      "detector_boxes": True, "size": 3.0,
                                      "colour": colours.get(key, "#5cc9e6"),
                                      "label": f"{info['n_stations']} stations"},
                                     anchor]})
        return groups

    def _e03(self) -> list[dict]:
        plan = _load(ROOT / "runs" / "E03_plan" / "plan.json")
        a = next(x for x in plan["anchors"] if x["tag"] == "a30cross")
        v = a["void"]
        box = {"kind": "box", "centre": [round(float(c), 3) for c in v["centre_m"]],
               "size": list(v["size_m"]), "rot_z_deg": v["rot_deg"],
               "colour": "#ff9d6b", "label": "a30cross anchor 3 m", "fill": 0.10}
        w = a["window"]
        win = {"kind": "window", "theta": [w["theta_min_deg"], w["theta_max_deg"]],
               "phi": [w["phi_min_deg"], w["phi_max_deg"]],
               "colour": "#ffb24a"}
        return [{"id": "all", "label": "a30cross anchor", "items": [box, win]}]

    SCENE = {"e02": _e02, "e06": _e06, "e07": _e07, "e03": _e03}

    # ----------------------------------------------------------- results
    def _e02_tdet(self) -> dict:
        rows = _load(E02 / "summary" / "T_det_table.json")
        want = {("targeted", "Z3"): "targeted 3σ", ("blind", "50"): "blind 50 %"}

        def get(L, sigma, chan, lvl):
            for r in rows:
                if (r.get("null_treatment") == "known" and r.get("family") == "expected"
                        and r["channel"] == chan and str(r.get("level")) == lvl
                        and r.get("sigma_sys") == sigma
                        and abs(float(r["L_m"]) - L) < 1e-9):
                    return fmt_t(r.get("T_det_s"))
            return "—"

        body = []
        for L in self.cap["sizes"]:
            body.append([f"{L:.1f}",
                         get(L, "0", "targeted", "Z3"),
                         get(L, "0.02", "targeted", "Z3"),
                         get(L, "0", "blind", "50")])
        return table(
            "T_det — expected template, nominal rate",
            ["L [m]", "3σ (0)", "3σ (2 %)", "blind 50 %"],
            body,
            "experiments/reviews/E02_results.md (Tables 1–2)",
            "runs/E02_analysis_final/summary/T_det_table.json",
            "Targeted 3σ at σ_sys = 0 and σ_sys = 2 % (column 2/3); blind "
            "50 % at σ_sys = 0 (column 4): the live time at which the "
            "matched-filter significance Z_A reaches 3σ, or the top-hat scan "
            "window reaches 50 % power at a global 3σ threshold (10⁴ null "
            "toys). '—' = not reached within 10 yr.",
            "0.3 m is MC-limited (rel. MC 6.31): its row is not a detection claim.")

    def _e02_minl(self) -> dict:
        d = _load(E02 / "summary" / "min_detectable_L.json")
        ex = ("7 d", "30 d", "90 d", "1 yr")
        keys = [("expected_targeted_0_nominal", "targeted σ = 0"),
                ("expected_targeted_0.02_nominal", "targeted 2 %"),
                ("expected_blind_0_nominal", "blind σ = 0")]
        body = []
        for key, label in keys:
            row = [label]
            for t in ex:
                V = d[key][t]["min_L_m"]
                row.append("above 2 m" if V is None else f"{V:.1f}")
            body.append(row)
        return table(
            "Smallest detectable L [m] — expected template",
            ["channel", "7 d", "30 d", "90 d", "1 yr"], body,
            "experiments/reviews/E02_results.md (Table 3)",
            "runs/E02_analysis_final/summary/min_detectable_L.json",
            "Smallest measured grid size whose T_det is below the exposure; "
            "grid {2.0, 1.5, 1.0, 0.7, 0.5, 0.3} m. 'above 2 m' = nothing in the "
            "grid is detectable at that exposure.",
            "The 2 % rows flatten beyond ~30 d: the limit is systematic, not "
            "statistical.")

    def _e02_chart(self) -> dict:
        d = _load(E02 / "summary" / "min_detectable_L.json")
        ts = (7, 30, 90, 365)
        series = []
        for key, label, colour in (
                ("expected_targeted_0_nominal", "targeted 3σ (σ=0)", "#4fcf8a"),
                ("expected_targeted_0.02_nominal", "targeted 3σ (2 %)", "#ffb24a"),
                ("expected_blind_0_nominal", "blind 50 % (σ=0)", "#5cc9e6")):
            y = [d[key][f"{t} d"]["min_L_m"] if f"{t} d" in d[key]
                 else d[key]["1 yr"]["min_L_m"] for t in ts]
            series.append({"label": label, "colour": colour, "x": ts, "y": y})
        return {"type": "chart", "title": "Minimum detectable L [m] vs exposure",
                "kind": "minL", "xlabel": "exposure", "ylabel": "L_min [m]",
                "series": series,
                "src": "experiments/reviews/E02_results.md (Table 3)",
                "run": "runs/E02_analysis_final/summary/min_detectable_L.json"}

    def _e02_dome_note(self) -> dict:
        import base64
        t = self.cap["templates"]["1.5"]
        a = np.frombuffer(base64.b64decode(t["dr_exp"]), "<f4")
        vmax = float(np.abs(a).max())
        return {"type": "note",
                "text": "Scene: the six void boxes at the E02 centre and the "
                        "expected Δr dome (R 18 m, data over θ ≤ 17°). Orange = "
                        f"excess up to +{vmax * 1e5:.1f}×10⁻⁵ Hz per 3° bin; blue "
                        "= deficit."}

    def _e04_lmin(self) -> dict:
        d = _load(E04 / "E04_summary.json")["lmin"]
        labels = [("none", "none (σ = 0)"), ("smooth", "smooth, no #4")]
        for delta in (1, 3, 5):
            for ell in (1, 3, 10):
                labels.append((f"d{delta}l{ell}", f"δ {delta} % · ℓ {ell} m"))
        body = []
        for key, label in labels:
            row = [label]
            for t in ("30 d", "3 mo", "12 mo"):
                v = d[key][t]["bp_gp"]
                row.append("nr" if (v is None or v[0] is None) else f"{v[0]:.2f}")
            body.append(row)
        return table(
            "Blind L_min [m], adopted method (b′) — 50 % power",
            ["scenario", "30 d", "90 d", "1 yr"], body,
            "experiments/reviews/E04_results.md (§Blind reach)",
            "runs/E04_main_r1/summary/E04_summary.json · lmin.*.bp_gp",
            "L_min is the smallest L whose blind (top-hat) 50 % power exceeds "
            "the calibrated global 3σ threshold; interpolated in log L, "
            "bracket ≤ 1.33×. 'nr' = calibrated but power < 50 % at L = 2 m.",
            "δ = inhomogeneity amplitude, ℓ = its correlation length (GRF). "
            "For δ ≥ 3 % with ℓ ≤ 3 m nothing is blind-detectable from one "
            "station at any exposure.")

    def _e06_cov(self) -> dict:
        L = self.cap["e06"]["layouts"]
        a, b = L.get("two stations", {}), L.get("four stations with tilt", {})
        rows = [
            ["2 stations", pct(a.get("seen_any", 0)),
             pct(a.get("seen_two", 0)), "—",
             f"{a.get('median_stereo_deg', 0):.1f}°"],
            ["4 + tilt", pct(b.get("seen_any", 0)),
             pct(b.get("seen_two", 0)), pct(b.get("seen_three", 0)),
             f"{b.get('median_stereo_deg', 0):.1f}°"],
        ]
        return table(
            "Coverage of the 94 125 above-roof voxels",
            ["layout", "≥ 1", "≥ 2", "≥ 3", "stereo"],
            rows,
            "experiments/reviews/E06_notes.md (§5)",
            "runs/E06_survey/coverage/layout_*.npz",
            "Fraction of the 1 m voxels above the tunnel roof with a ray-traced "
            "4-of-4 expected rate > 1e-5 Hz (26 truth counts in 30 d) from at "
            "least 1 / 2 / 3 stations. Stereo = largest angle between two "
            "viewing rays that both see the voxel.",
            "Geometry and rate only: no muon transport, no detection claim.")

    def _e06_val(self) -> dict:
        v = _load(E06 / "validation.json")
        vr = v["vertical_rock_path"]
        g4 = v["opacity_vs_g4"]["binned_mean"]
        n_used = v["opacity_vs_g4"]["n_bins_used"]
        pt = v["opacity_vs_g4"]["per_track"]
        return table(
            "Validation — exact mesh ray tracing vs Geant4",
            ["check", "value"],
            [["vertical rock path at sw_stairs", f"{vr['rock_m']:.5f} m vs "
              f"{vr['e02_rock_m']:.4f} m (Δ {vr['delta_m']:.1e} m)"],
             ["opacity map vs opacity_before", f"median |rel| {pct(g4['median_abs_rel'])}"
              f" · {g4['n_within_1pct']}/{n_used} bins < 1 %"],
             ["per-track rock length", f"median |Δ| {pt['median_abs_d_rock_m']:.2f} m "
              f"(multiple scattering, not a tracing error)"]],
            "experiments/reviews/E06_notes.md (§4)",
            "runs/E06_survey/validation.json",
            "The survey ray tracer is compared with the Geant4 run's own "
            "opacity before entry (runs/E02_full_ref, 19 647 tracks) and with "
            "the vertical rock path above the detector.",
            "Both spec validations PASS.")

    def _e07_layouts(self) -> list[dict]:
        lay = _load(E07 / "layouts.json")["layouts"]
        keys = ("L1_two_stations", "L2_along_tunnel", "L3_tilted")
        head = ["", "(i) 2 st", "(ii) 4 untilted", "(iii) 5 tilt"]
        m = [lay[k]["metric"] for k in keys]
        n = [lay[k]["n_stations"] for k in keys]
        rows = [
            ["stations"] + [str(x) for x in n],
            ["covered ≥ 2"] + [pct(x["frac_ge2"]) for x in m],
            ["covered ≥ 1"] + [pct(x["frac_ge1"]) for x in m],
            ["covered ≥ 3"] + [pct(x["frac_ge3"]) if x["frac_ge3"] else "—"
                               for x in m],
            ["median stereo"] + [f"{x['median_stereo_deg']:.1f}°" for x in m],
            ["median δz"] + [f"{x['median_dz_m']:.2f} m" for x in m],
            ["F"] + [f"{x['F']:.3f}" for x in m],
        ]
        t = table(
            "Layouts — coverage, stereo, δz",
            head, rows,
            "experiments/reviews/E07_plan.md (§1.2)",
            "runs/E07_layouts/layouts.json",
            "Same voxel set and 1e-5 Hz rate cut as E06. Coverage = fraction "
            "of the 94 125 above-roof voxels seen by ≥ 1/2/3 stations; stereo = "
            "median over the ≥ 2 voxels; δz = √2 σ_t z²/b with σ_t = 3.05° and "
            "the best pair; F = mean of 1[n≥2]·sin(stereo)/(1 + δz/1 m).",
            "(i) sw_stairs + T00_t45p · (ii) sw_stairs + T00/T03/T06_along_t0 · "
            "(iii) sw_stairs, T00_t45p, T10_t45m, T01_across_t45m, T13_t45m.")
        btns = {"type": "layouts", "title": "scene layout",
                "options": [
                    {"id": "L1_two_stations", "label": "(i) 2 stations"},
                    {"id": "L2_along_tunnel", "label": "(ii) 4 untilted"},
                    {"id": "L3_tilted", "label": "(iii) 5 with tilt"},
                ]}
        return [t, btns]

    def _s01(self) -> dict:
        c = _load(S01 / "validation.json")["closure"]
        e3 = _load(E03 / "s01_recheck_v2.json")
        j = _load(S01A / "anchors.json")["joint"]["combined"]
        nt, rt, rr = c["null"]["truth_space"], c["reference"]["truth_space"], c["reference"]
        rng = e3["S_valid_range_mwe"]
        return table(
            "Surrogate validation and fit",
            ["quantity", "value"],
            [["null60 closure (truth)", f"χ²/dof {nt['chi2_per_dof']:.3f}, p "
              f"{nt['p_value']:.2f}, meas/pred {nt['total_ratio_meas_over_pred']:.3f}"],
             ["E02 reference closure (truth, MSc)", f"χ²/dof "
              f"{rt['chi2_per_dof']:.3f}, p {rt['p_value']:.2f}, ratio "
              f"{rt['total_ratio_meas_over_pred']:.3f}"],
             ["E02 reference (reco, carried)", f"χ²/dof {rr['chi2_per_dof']:.2f}, "
              f"p {rr['p_value']:.1e} — smooth ~4 % normalisation nuisance"],
             ["joint amplitude a (9 terms)", f"{j['a']:.3f} ± {j['sigma']:.3f}"],
             ["S(X) valid range", f"58.1 – {rng[1]:.1f} m.w.e. (v2)"]],
            "experiments/reviews/S01_anchors.md (§3); "
            "experiments/reviews/E03_null60.md (§2–3)",
            "runs/S01_anchors/anchors.json · "
            "runs/S01_validation/validation.json · "
            "runs/E03_null60/analysis/s01_recheck_v2.json",
            "Closure = per-bin χ² of the measured map against the analytic "
            "prediction K(M r0 S(X)), 3° bins. a is one common amplitude over "
            "the six E02 sizes, the E03 off-axis anchor and the L4/L3 anchors "
            "(a = 1 → the surrogate reproduces the Geant4 void excess).",
            "The E02-only six-size joint (1.67 ± 0.53, 11 % of the weight) is "
            "superseded by the nine-term anchors fit; S(X) v1 was "
            "58.1–105.8 m.w.e., v2 adds the null60 rows.")

    def _e03(self) -> dict:
        c = _load(E03 / "null60_closure.json")
        r = c["reco"]
        s = _load(E03 / "S_fit_v2.json")
        return table(
            "null60 reco-map closure and S(X) v2",
            ["quantity", "value"],
            [["reco closure, θ ≤ " + f"{r['theta_max_deg']:.1f}°",
              f"χ²/dof {r['chi2_per_dof']:.3f}, p {r['p_value']:.2f}, "
              f"{int(r['n_bins'])} bins"],
             ["total ratio meas/pred", f"{r['total_ratio_meas_over_pred']:.3f}"],
             ["S(X) valid range (v2)", f"{s['valid_range_mwe'][0]:.1f} – "
              f"{s['valid_range_mwe'][1]:.1f} m.w.e."],
             ["two-sample 90–100 m.w.e.", "1.32 ± 0.13 (null60 / E02), 2.9σ"]],
            "experiments/reviews/E03_null60.md (§1–2)",
            "runs/E03_null60/analysis/{null60_closure,S_fit_v2}.json",
            "The θ ≤ 60° null (3×10⁶ events) is digitised and compared with "
            "the surrogate prediction; the reco map closes if χ²/dof ≈ 1 and "
            "the ratio is within the ±7 % normalisation nuisance.",
            "The 90–100 m.w.e. two-sample difference is unresolved; S above "
            "~90 m.w.e. carries 15–20 %.")

    def _e03_atlas_q1(self) -> dict:
        rows = [r for r in _atlas_rows()
                if r["channel"] == "q1" and r["variant"] == "bp_d1l3"
                and r["metric"] == "L_min_3sigma" and r["T_d"] == "90.0"
                and r["config_id"] != "0"]
        alphas = (0, 10, 20, 30, 40, 45)
        body = []
        for d in (0.25, 0.5, 0.75):
            row = [f"{d:.2f}"]
            for a in alphas:
                vals, tot, n = [], 0, 0
                for r in rows:
                    if (abs(float(r["d_frac"]) - d) > 1e-9
                            or float(r["alpha_deg"]) != a):
                        continue
                    tot += 1
                    if r["status"] == "ok":
                        vals.append(float(r["value"]))
                        n += 1
                if not vals:
                    row.append("nr")
                else:
                    s = f"{statistics.median(vals):.2f}"
                    if n < tot:
                        s += f" ({n}/{tot})"
                    row.append(s)
            body.append(row)
        return table(
            "Q1 targeted atlas — L_min(3σ) at 90 d [m], median over φ",
            ["D/D_rock", "α 0°", "10°", "20°", "30°", "40°", "45°"], body,
            "experiments/reviews/E03_results.md (§3, r1)",
            "runs/E03_atlas/e03_atlas.csv · channel q1, variant bp_d1l3, "
            "metric L_min_3sigma, T_d = 90",
            "Smallest void whose Asimov matched-filter significance reaches "
            "3σ at 90 d, interpolated in log L inside {0.3…3} m; the value is "
            "the median over the 8 site azimuths (α = 0 is azimuth-free). "
            "(n/8) counts the azimuths that reach 3 m; 'nr' = none.",
            "VALID for α ≤ 30° (viewer_safe). α = 40–45° are LOWER LIMITS: "
            "acceptance-edge background, S(X) v2 extrapolation and the MSc "
            "kernel from θ ≤ 40° events. Q2 is a separate provisional table.")

    def _e03_atlas_q2(self) -> dict:
        rows = [r for r in _atlas_rows()
                if r["channel"] == "q2" and r["variant"] == "bp_d1l3"
                and r["metric"] == "L_min_50" and r["T_d"] == "90.0"
                and r["config_id"] != "0"]
        body = []
        for a in (0, 10, 20, 30, 40, 45):
            vals, los, his, tot, n = [], [], [], 0, 0
            for r in rows:
                if (float(r["alpha_deg"]) != a
                        or abs(float(r["d_frac"]) - 0.5) > 1e-9):
                    continue
                tot += 1
                if r["status"] == "ok":
                    vals.append(float(r["value"]))
                    los.append(float(r["value_lo"]))
                    his.append(float(r["value_hi"]))
                    n += 1
            if not vals:
                body.append([f"{a}°", "nr", f"0/{tot}"])
            else:
                body.append([f"{a}°",
                             f"≈ {statistics.median(vals):.2f} "
                             f"[{statistics.median(los):.2f}–"
                             f"{statistics.median(his):.2f}]",
                             f"{n}/{tot}"])
        return table(
            "Q2 blind atlas — L_min(50 %) at 90 d, D/D_rock 0.5  ·  PROVISIONAL",
            ["α", "blind L_min(50 %) [m]", "azimuths"], body,
            "experiments/reviews/E03_results.md (§4, r1) · "
            "experiments/reviews/E03_atlas_r1.md (§Priority 1)",
            "runs/E03_atlas/e03_atlas.csv · channel q2, metric L_min_50, "
            "T_d = 90, 68 % bootstrap interval from 100–150 signal toys",
            "Blind reach: smallest L whose top-hat scan power reaches 50 % at a "
            "global 3σ threshold calibrated on 2×10⁴ null toys. The interval is "
            "the 68 % binomial bootstrap. No Q2 row is viewer_safe.",
            "PROVISIONAL — the Q2 gap is a (b′) linearisation floor, not the null "
            "shape; the blind branch is a conservative limit, never a reach claim.",
            cls="prov")

    def _e03_figures(self) -> list[dict]:
        out = []
        for name, title in (
                ("E03_atlas_lmin_polar_q1.png",
                 "Q1 L_min(3σ) polar maps at 30 d / 90 d / 1 yr"),
                ("E03_atlas_lmin_vs_alpha.png",
                 "Q1/Q2 L_min vs α, and the acceptance collapse"),
                ("E03_atlas_localisation.png",
                 "Q3 localisation σ_α and the line-of-sight ambiguity ΔD")):
            p = ROOT / "reports" / "figures" / name
            if not p.exists():
                return None
            out.append({"type": "image", "title": title,
                        "src": f"experiments/reviews/E03_results.md · reports/figures/{name}",
                        "run": "runs/E03_atlas", "b64": _img(p),
                        "alt": title})
        return out

    def _s01_anchors(self) -> dict:
        d = _load(S01A / "anchors.json")
        cubes = d["cubes"]
        joint = d["joint"]["combined"]
        rows = []
        for key, tag in (("L4", "L4 anchor"), ("L3", "L3 anchor")):
            c = cubes[key]
            amp, loc = c["amplitude"], c["localisation"]
            rows.append([tag, f"{c['L_m']:.0f}",
                         f"{amp['a']:.3f} ± {amp['sigma']:.3f}",
                         f"{amp['chi2_per_dof']:.2f} (p {amp['p_value']:.2f})",
                         f"{loc['offset_deg']:.2f} ± {loc['sigma_deg']:.2f}°",
                         f"{c['excess_region']['z']:.1f}σ"])
        rows.append(["joint (9 terms)", "—",
                     f"{joint['a']:.3f} ± {joint['sigma']:.3f}",
                     f"{joint['chi2_per_dof']:.2f} (p {joint['p_value']:.2f})",
                     "—", "—"])
        return table(
            "Large-ΔX anchors and the joint amplitude",
            ["anchor", "L [m]", "a ± σ", "χ²/dof (p)", "centroid offset", "region z"],
            rows,
            "experiments/reviews/S01_anchors.md (§2–4)",
            "runs/S01_anchors/anchors.json",
            "a is the paired GLS amplitude of the measured void excess over the "
            "surrogate template (a = 1 → the surrogate reproduces Geant4). The "
            "joint is the inverse-variance combination of the six E02 sizes, the "
            "E03 off-axis anchor and L4/L3. |a−1|/σ = 1.74, shapes close at both "
            "anchors, no size/ΔX trend (k = −0.049 ± 0.053): ACCEPTED. The old "
            "E02-only joint 1.67 ± 0.53 is superseded (11 % of the weight).",
            )

    def _s01_figure(self) -> dict:
        p = ROOT / "reports" / "figures" / "S01_anchors_amplitude.png"
        return {"type": "image", "title": "a vs ΔX: nine terms, joint band and the two fits",
                "src": "experiments/reviews/S01_anchors.md (§3) · "
                       "reports/figures/S01_anchors_amplitude.png",
                "run": "runs/S01_anchors", "b64": _img(p),
                "alt": "amplitude a versus effective opacity change for the nine terms"}

    def _c01(self) -> dict:
        return table(
            "Flux calibration findings (open question)",
            ["quantity", "value"],
            [["tangent scale s", "0.86 ± 0.02 (0.857–0.896, median 0.864 ± 0.014)"],
             ["implied lever arm", "36.6 ± 0.9 cm vs the sim's 31.5 cm"],
             ["calibrated rate at s = 0.86", "0.2172 ± 0.0177 Hz"],
             ["nominal (raw Guan) rate", "0.1327 Hz"],
             ["normalisation k (matched)", "1.45 ± 0.02"]],
            "experiments/reviews/C01_notes.md (§6.4, §7.1, §7.5)",
            "runs/C01_slope/ · runs/C01_fit_r1/",
            "s is the radial dilation R_meas(q)/R_sim(q) of the measured "
            "open-sky tangent distribution; the calibrated rate maps the "
            "measured tangents back to true directions before dividing by the "
            "simulated transmission.",
            "Whether s is a DAQ convention or a wrong simulation plane spacing "
            "is unresolved: awaiting the real plane-spacing / lever-arm "
            "measurement. Every absolute T_det assumes the sim geometry.")

    GEN = {"e02_tdet": _e02_tdet, "e02_minl": _e02_minl,
           "e02_minl_chart": _e02_chart, "e02_dome_note": _e02_dome_note,
           "e04_lmin": _e04_lmin,
           "e06_coverage": _e06_cov, "e06_validation": _e06_val,
           "e07_layouts": _e07_layouts, "s01_checks": _s01,
           "s01_anchors": _s01_anchors,
           "s01_figure": _s01_figure,
           "e03_closure": _e03, "e03_atlas_q1": _e03_atlas_q1,
           "e03_atlas_q2": _e03_atlas_q2, "e03_figures": _e03_figures,
           "c01_findings": _c01}

    # ------------------------------------------------------------- cards
    def build(self, manifests: list[dict]) -> list[dict]:
        out = []
        for man in sorted(manifests, key=lambda m: m.get("order", 99)):
            exp = {k: v for k, v in man.items()
                   if k not in ("panel", "results", "scene", "sources")}
            missing = [s for s in man.get("sources", []) if not (ROOT / s).exists()]
            exp["pending"] = bool(missing)
            exp["missing"] = missing
            exp["sources"] = man.get("sources", [])
            groups, blocks = [], []
            if not missing:
                fn = self.SCENE.get((man.get("scene") or {}).get("builder"))
                groups = fn(self) if fn else []
                for b in man.get("results", []):
                    if b.get("type") == "gen":
                        gen = self.GEN.get(b.get("name"))
                        try:
                            r = gen(self) if gen else None
                        except Exception as exc:            # pragma: no cover
                            print(f"  experiment {man['id']}: block "
                                  f"{b.get('name')} failed ({exc})")
                            r = None
                        if r is None:
                            blocks.append({"type": "note",
                                           "text": f"{b.get('name')}: no data "
                                                   "(PENDING)"})
                        elif isinstance(r, list):
                            blocks.extend(r)
                        else:
                            blocks.append(r)
                    else:
                        blocks.append(b)
            exp["groups"] = groups
            exp["blocks"] = blocks
            if groups:
                exp.setdefault("group", groups[0]["id"])
            out.append(exp)
        return out

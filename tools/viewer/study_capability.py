"""Capability payload for the v5 "Capability Explorer" shell.

Reader only: converts the frozen E02 analysis (`runs/E02_analysis_final/`) and
the E06 geometry survey (`runs/E06_survey/`) into the small JSON object
``window.DATA.capability`` that the viewer renders.  Float32 maps are base64;
everything else is plain JSON so every number keeps a traceable path back to a
run record.

Sources
-------
* ``runs/E02_analysis_final/bin3p0_known/templates.npz`` - final paired
  templates for all six sizes (measured) and the physics-expectation family;
* ``.../void_detection.json`` - Z_A(T) curves (targeted), blind power curves,
  per-size run metadata and template quality;
* ``runs/E02_analysis_final/summary/T_det_table.json`` - T_det table (targeted
  3/5 sigma; blind 50/90 %; sigma_sys 0/1/2/5 %/floor; nominal + optimistic);
* ``.../min_detectable_L.json`` - smallest detectable L vs exposure;
* ``runs/E02_void_centre.json`` - the E02 void location;
* ``runs/E06_survey/{candidates,survey_summary}.json`` and
  ``coverage/*.npz`` - candidate stations and the geometry-only preview.

Nothing here extrapolates: the UI shows "not yet simulated" outside E02.
"""

from __future__ import annotations

import base64
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
BIN = ROOT / "runs" / "E02_analysis_final" / "bin3p0_known"
SUM = ROOT / "runs" / "E02_analysis_final" / "summary"
E06 = ROOT / "runs" / "E06_survey"

SIZES = (2.0, 1.5, 1.0, 0.7, 0.5, 0.3)
TAGS = {L: f"L{L:.1f}" for L in SIZES}
SIGMA_KEYS = ("0", "0.01", "0.02", "0.05", "floor")
FAMILIES = ("expected", "measured")

# a T point is "optimistic-valid" only where the report says the x1.637
# sky-scaled rate is statistics-limited (not systematics-limited)
def optimistic_valid(sigma: str, L: float) -> bool:
    return sigma == "0" or (sigma == "0.01" and L <= 1.5)


def b64f(a) -> str:
    return base64.b64encode(
        np.ascontiguousarray(a, dtype="<f4").tobytes()).decode("ascii")


def _load(path: Path) -> dict:
    return json.loads(path.read_text())


def _num(v):
    """JSON-safe T_det value: None for 'not reached', str for 'not calibrated'."""
    if v is None:
        return None
    if isinstance(v, (int, float)):
        return float(v)
    return str(v)


def _tdet_rows(path: Path) -> dict:
    """(family, sigma, L) -> targeted/blind crossings, known null only."""
    out: dict = {}
    for r in _load(path):
        if r.get("null_treatment") != "known":
            continue
        key = (r["family"], r["sigma_sys"], round(float(r["L_m"]), 3))
        row = out.setdefault(key, {
            "L": float(r["L_m"]), "sigma": r["sigma_sys"],
            "family": r["family"], "mc_limited": bool(r.get("mc_limited")),
        })
        lvl = str(r.get("level"))
        if r["channel"] == "targeted":
            row[f"targeted_{lvl}_s"] = _num(r.get("T_det_s"))
            row[f"targeted_{lvl}_opt_s"] = _num(r.get("optimistic"))
        elif r["channel"] == "blind":
            row[f"blind_{lvl}_s"] = _num(r.get("T_det_s"))
            row[f"blind_{lvl}_opt_s"] = _num(r.get("optimistic"))
            row.setdefault("blind_status", {})[lvl] = (
                "calibrated" if isinstance(r.get("T_det_s"), (int, float))
                else ("not reached" if r.get("T_det_s") is None
                      else str(r.get("T_det_s"))))
    rows = []
    for key in sorted(out, key=lambda k: (-k[2], k[0], SIGMA_KEYS.index(k[1]))):
        row = out[key]
        row["optimistic_valid"] = optimistic_valid(row["sigma"], row["L"])
        rows.append(row)
    return rows


class Capability:
    def __init__(self, az_deg: float = 61.0):
        self.az = float(az_deg)

    # ------------------------------------------------------------- inputs
    def _templates(self) -> tuple[dict, list, int, dict]:
        with np.load(BIN / "templates.npz", allow_pickle=False) as d:
            meta = json.loads(str(d["meta"][0]))
            edges = [round(float(e), 7) for e in d["edges"]]
            n = int(meta["n_bins_per_axis"])
            out = {}
            for L in SIZES:
                tag = TAGS[L]
                out[str(L)] = {
                    "L": L,
                    "r0": b64f(d["r0"]),
                    "n0": b64f(d["n0"]),
                    "nv": b64f(d[f"nv_{tag}"]),
                    "dr": b64f(d[f"dr_{tag}"]),
                    "err": b64f(d[f"err_{tag}"]),
                    "dr_exp": b64f(d[f"dr_{tag}_exp"]),
                    "err_exp": b64f(d[f"err_{tag}_exp"]),
                }
            out["_null"] = {"r0": b64f(d["r0_null"]), "n": b64f(d["n_null"]),
                            "rel_err": b64f(d["null_rel_err"])}
        meta["edges"] = edges
        meta["n"] = n
        return out, edges, n, meta

    def _curves(self, an: dict) -> dict:
        curves: dict = {}
        for L in SIZES:
            tag = TAGS[L]
            curves[str(L)] = {}
            for fam in FAMILIES:
                key = tag + ("_exp" if fam == "expected" else "")
                curves[str(L)][fam] = {}
                for s in SIGMA_KEYS:
                    row = an.get("targeted", {}).get(key, {}).get(s)
                    if not row:
                        continue
                    curves[str(L)][fam][s] = {
                        "T": [float(v) for v in row["T_s"]],
                        "Z": [float(v) for v in row["Z"]],
                        "Z_no_tpl_err": [float(v) for v in row.get(
                            "Z_no_template_error", row["Z"])],
                        "T3_s": _num(row.get("T_det_Z3_s")),
                        "T5_s": _num(row.get("T_det_Z5_s")),
                        "T3_band_s": [_num(v) for v in
                                      (row.get("T_det_Z3_band_s") or [None, None])],
                        "rel_mc": float(row.get("template_rel_mc_error_used") or 0.0),
                    }
        return curves

    def _blind(self, an: dict) -> dict:
        out: dict = {}
        for s in SIGMA_KEYS:
            b = an.get("blind", {}).get(s)
            if not b:
                continue
            by_L = {fam: {} for fam in FAMILIES}
            for L in SIZES:
                tag = TAGS[L]
                for fam in FAMILIES:
                    key = tag + ("_exp" if fam == "expected" else "")
                    row = b.get("by_void", {}).get(key)
                    if row:
                        by_L[fam][str(L)] = [float(v) for v in row["power"]]
            out[s] = {
                "T": [float(v) for v in b["T_s"]],
                "calibrated": [bool(v) for v in b.get("calibrated", [])],
                "threshold_local_z": [float(v) for v in
                                      b.get("threshold_local_z", [])],
                "power": by_L,
            }
        return out

    def _e06(self) -> dict:
        man = _load(E06 / "candidates.json")
        summ = _load(E06 / "survey_summary.json")
        cands = man["candidates"]
        stations = [{
            "id": c["station_id"], "kind": c["kind"],
            "x": round(float(c["centre_local_m"][0]), 3),
            "y": round(float(c["centre_local_m"][1]), 3),
            "z": round(float(c["centre_local_m"][2]), 3),
            "tilt": float(c["detector"].get("tilt_deg", 0.0)),
            "az": round(float(c["detector"].get("azimuth_y_deg", 0.0)), 2),
        } for c in cands]
        layouts = {}
        names = {"layout_2_stations.npz": "two stations",
                 "layout_4_stations_with_tilt.npz": "four stations with tilt"}
        for fname, label in names.items():
            p = E06 / "coverage" / fname
            if not p.exists():
                continue
            with np.load(p, allow_pickle=False) as d:
                ar = np.asarray(d["above_roof"], bool)
                ns = np.asarray(d["n_stations"])[ar]
                stereo = np.asarray(d["max_stereo_deg"])[ar]
                layouts[label] = {
                    "file": str(p.relative_to(ROOT)),
                    "n_above_roof": int(ar.sum()),
                    "seen_any": round(float((ns >= 1).mean()), 4),
                    "seen_two": round(float((ns >= 2).mean()), 4),
                    "seen_three": round(float((ns >= 3).mean()), 4),
                    "median_stereo_deg": round(float(np.median(stereo[ns >= 1])), 2),
                }
        return {
            "n_candidates": int(summ["n_candidates"]),
            "n_positions": int(summ["n_positions"]),
            "spacing_m": float(man["_meta"].get("spacing_m", 5.0)),
            "centreline_length_m": round(float(summ["centreline_length_m"]), 2),
            "roi_n_voxels": int(summ["roi"]["n_voxels"]),
            "roi_voxel_m": float(summ["roi"]["voxel_m"]),
            "stations": stations,
            "layouts": layouts,
            "source": "runs/E06_survey/candidates.json, coverage/*.npz",
            "note": "geometry only: ray-traced opacity and station coverage; "
                    "no muon transport, no void detection",
        }

    def _spec(self, an: dict, cfg: dict) -> dict:
        return {
            "detector": {
                "layers": "4 × 23 bars",
                "n_bars": int(an["_n_bars"]),
                "bar_pitch_m": 0.032,
                "envelope_m": [2 * float(cfg["det_envelope_half_x"]),
                               2 * float(cfg["det_envelope_half_y"]),
                               2 * float(cfg["det_envelope_half_z"])],
                "resolution_deg": 3.05,
                "resolution_alt_deg": 0.73,
                "acceptance_axis_deg": 46.1,
                "acceptance_diag_deg": 55.8,
                "sample": an["meta"]["sample_definition"],
                "note": "as_fitted digitisation; 3.05° is the 68 % space-angle "
                        "containment of the signal sample",
            },
            "calibration": {
                "experiment": "C01 (open-sky flux calibration) — in progress",
                "nominal_hz": 0.1327,
                "optimistic_hz": 0.2172,
                "optimistic_err_hz": 0.0177,
                "scale": 1.637,
                "s": 0.86,
                "s_err": 0.02,
                "lever_arm_m": 36.6,
                "open_question": "the measured sky map is a compressed copy of "
                                 "the simulation in tangent, s = 0.86 ± 0.02 "
                                 "(lever arm 36.6 vs the sim's 31.5 cm): a DAQ "
                                 "convention or a wrong sim layer spacing. All "
                                 "T_det assumes the sim geometry; a calibration "
                                 "rescales every absolute T_det by 1/k.",
                "status": "PROVISIONAL",
            },
            "systematics": [
                {"key": "0", "label": "0 %", "desc": "Poisson only (reference sweep)"},
                {"key": "0.01", "label": "1 %", "desc": "flat per-bin model error"},
                {"key": "0.02", "label": "2 %", "desc": "nominal flat per-bin model error"},
                {"key": "0.05", "label": "5 %", "desc": "pessimistic flat per-bin error"},
                {"key": "floor", "label": "floor", "desc": "6 % on r0 (sky 4/4 MIP "
                 "residual) + 5 % CSDA amplitude floor; blind rows not calibrated"},
            ],
            "exposure": {
                "definition": "detector live time",
                "range": "1 d – 10 yr",
                "note": "T_det is the live time at which the median Z reaches "
                        "3σ/5σ (targeted) or the blind power reaches 50/90 % at "
                        "a global 3σ threshold. Rate = nominal Guan flux as "
                        "generated (0.1327 Hz at sw_stairs_15m_az61).",
            },
            "validity": {
                "VALID": "a measured quantity, not MC-limited at the quoted use",
                "PROVISIONAL": "pilot/diagnostic, or superseded by E03/E04",
                "MC-LIMITED": "the measured paired template has a 3×3-window MC "
                              "error > 20 %; not a detection claim",
                "PENDING": "no run/simulation yet",
            },
            "rules": [
                "Targeted (Q1): shape-aware matched filter; detectable at median "
                "Z ≥ 3 (evidence) / ≥ 5 (discovery).",
                "Blind (Q2): scan statistic with a global false-alarm rate; "
                "detectable at 50 % / 90 % power.",
                "The E02 location is the only simulated one. Everywhere else the "
                "card says 'not yet simulated — E03'.",
            ],
        }

    # ------------------------------------------------------------- payload
    def payload(self) -> dict:
        an = _load(BIN / "void_detection.json")
        cfg = {}
        for line in (ROOT / "configs" / "geometry" /
                     "sw_stairs_15m_az61_full.cfg").read_text().splitlines():
            line = line.split("#", 1)[0].strip()
            if "=" in line:
                k, v = line.split("=", 1)
                cfg[k.strip()] = v.strip()
        templates, edges, n, tmeta = self._templates()
        an["_n_bars"] = int(cfg["det_n_layers"]) * int(cfg["det_n_bars"])
        voids = an["meta"]["voids"]
        centre = _load(ROOT / "runs" / "E02_void_centre.json")

        provenance = {}
        for L in SIZES:
            tag = TAGS[L]
            v = voids.get(tag, {})
            q = an["meta"].get("template_quality", {}).get(tag, {})
            provenance[str(L)] = {
                "run": v.get("path"),
                "reference": v.get("reference"),
                "n_tracks": v.get("n_tracks"),
                "events_generated": v.get("events_generated"),
                "exposure_s": v.get("exposure_s"),
                "reference_exposure_s": v.get("reference_exposure_s"),
                "rel_mc": q.get("rel_mc_error_used"),
                "mc_limited": bool(q.get("mc_limited")),
            }

        return {
            "meta": {
                "version": "v5",
                "bin_deg": float(an["meta"]["bin_width_deg"]),
                "n_bins_per_axis": int(an["meta"]["n_bins_per_axis"]),
                "depth_m": float(an["meta"]["depth_m"]),
                "location": "E02 — directly above the sw_stairs detector",
                "analyses": {
                    "primary": "runs/E02_analysis_final/bin3p0_known",
                    "secondary": "runs/E02_analysis_final/bin1p5_known",
                    "table": "runs/E02_analysis_final/summary/T_det_table.json",
                    "minL": "runs/E02_analysis_final/summary/min_detectable_L.json",
                },
                "reference": an["meta"]["reference"],
                "reference_exposure_s": float(an["meta"]["exposure_reference_s"]),
                "null": an["meta"]["null"],
                "null_exposure_s": float(an["meta"]["exposure_null_s"]),
                "null_treatment": "known (smoothed 3e6 full-acceptance null)",
                "toys": {"null": 10000, "signal": 1000, "seed": 20261205},
                "rate": {"nominal_hz": 0.1327, "optimistic_hz": 0.2172,
                         "scale": 1.637,
                         "note": "nominal Guan flux as generated; x1.637 is "
                                 "the C01 s = 0.86 optimistic bracket"},
                "created": an["meta"]["created"],
            },
            "sizes": list(SIZES),
            "sigma": list(SIGMA_KEYS),
            "edges": edges,
            "n": n,
            "templates": {k: v for k, v in templates.items() if k != "_null"},
            "null_map": templates["_null"],
            "curves": self._curves(an),
            "blind": self._blind(an),
            "tdet": _tdet_rows(SUM / "T_det_table.json"),
            "minL": _load(SUM / "min_detectable_L.json"),
            "provenance": provenance,
            "void": {
                "centre": [0.0, 0.0, round(float(centre["void_center_z_m"]), 4)],
                "z_m": round(float(centre["void_center_z_m"]), 4),
                "surface_z_m": round(float(centre["terrain_surface_z_m"]), 4),
                "cover_above_m": round(float(centre["cover"]["1.0"]["above_m"]), 3),
                "cover_below_m": round(float(centre["cover"]["1.0"]["below_m"]), 3),
                "centre_above_ceiling_m": round(
                    float(centre["void_center_above_tunnel_ceiling_m"]), 3),
            },
            "e06": self._e06(),
            "spec": self._spec(an, cfg),
        }


def build_capability(az_deg: float = 61.0) -> dict:
    return Capability(az_deg).payload()

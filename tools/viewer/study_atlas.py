"""E03 single-station atlas payload for the viewer (mode 2, V6).

Reads ``runs/E03_atlas/e03_atlas.csv`` (the frozen dense atlas, schema in
``runs/E03_atlas/schema.json``) and turns it into one small payload:

* one record per (alpha, phi, D/D_rock) atlas cell: the void distance and the
  aperture-mean rock opacity, the Q1 targeted L_min(3 sigma) at 30 d / 90 d /
  1 yr (nominal and the x1.637 flux-optimistic point), the Q2 blind L_min(50 %)
  with its 68 % bootstrap interval, the T_det(L) curves and the Q3
  localisation / line-of-sight ambiguity;
* the per-row validity flags exactly as the review set them
  (``viewer_safe`` / ``badge``), so the page can never print a Q2 reach as a
  validated number and must badge alpha >= 40 deg as a lower limit.

Nothing is extrapolated beyond the computed grid.  The Q1 3 sigma numbers are
the stored ``L_min_3sigma`` / ``L_min_3sigma_opt`` rows.  The 5 sigma reach is
not stored as an L_min row; it is obtained with the atlas' own log-L
interpolation of the stored ``T_det_5sigma(L)`` curves (same method as the
stored L_min), and is labelled as derived in the payload.

    uv run python tools/viewer/build_viewer.py
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
E03 = ROOT / "runs" / "E03_atlas"
CSV = E03 / "e03_atlas.csv"
SCHEMA = E03 / "schema.json"

EXPOSURES = ("30.0", "90.0", "365.25")
ALPHAS = (0.0, 10.0, 20.0, 30.0, 40.0, 45.0)
PHIS = (0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0, 315.0)
DFRACS = (0.25, 0.5, 0.75)
VARIANT = "bp_d1l3"
TILT_ALPHAS = (50.0, 60.0)


def _key(r):
    return (float(r["alpha_deg"]), float(r["phi_deg"]), float(r["d_frac"]))


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _interp_lmin(tdet: dict[float, float], T_s: float):
    """Smallest L with T_det(L) <= T_s, log-L interpolation inside the grid.

    ``tdet`` maps L -> T_det in seconds (only rows whose status is ok).
    Returns (L, status).  status 'ok' inside the grid, 'nr' when even the
    largest computed L is not reached, 'below-grid' when the smallest one is
    already reached.
    """
    xs = sorted(tdet)
    if not xs:
        return None, "nr"
    if T_s >= tdet[xs[0]]:
        return xs[0], "below-grid"
    for i in range(len(xs) - 1):
        t0, t1 = tdet[xs[i]], tdet[xs[i + 1]]
        if t0 >= T_s >= t1:
            w = (math.log(T_s) - math.log(t0)) / (math.log(t1) - math.log(t0))
            return math.exp(math.log(xs[i]) + w *
                            (math.log(xs[i + 1]) - math.log(xs[i]))), "ok"
    return None, "nr"


def _sx_state(badge: str) -> str:
    if "x-above" in badge:
        return "above"
    if "x-minus-dx-below" in badge:
        return "below"
    return "in-range"


def build_atlas() -> dict:
    if not CSV.exists():
        return {"pending": True, "missing": [str(CSV.relative_to(ROOT))]}

    rows = list(csv.DictReader(CSV.open(newline="")))
    schema = json.loads(SCHEMA.read_text()) if SCHEMA.exists() else {}

    meta_rows = {}
    q1 = {}
    q1opt = {}
    q2 = {}
    q2opt = {}
    tdet3 = {}
    tdet5 = {}
    loc = {}

    for r in rows:
        if r["config_id"] == "0":
            continue                       # the E02 cross-check cell
        if r["variant"] != VARIANT:
            continue
        k = _key(r)
        meta_rows.setdefault(k, r)
        if r["channel"] == "q1":
            if r["metric"] == "L_min_3sigma":
                q1[(k, r["T_d"])] = r
            elif r["metric"] == "L_min_3sigma_opt":
                q1opt[(k, r["T_d"])] = r
            elif r["metric"] == "T_det_3sigma" and r["status"] == "ok":
                tdet3.setdefault(k, {})[float(r["L_m"])] = float(r["value"])
            elif r["metric"] == "T_det_5sigma" and r["status"] == "ok":
                tdet5.setdefault(k, {})[float(r["L_m"])] = float(r["value"])
        elif r["channel"] == "q2":
            if r["metric"] == "L_min_50":
                q2[(k, r["T_d"])] = r
            elif r["metric"] == "L_min_50_opt":
                q2opt[(k, r["T_d"])] = r
        elif r["channel"] == "q3":
            L = float(r["L_m"])
            key = str(int(L)) if L == int(L) else r["L_m"]
            rec = loc.setdefault(k, {}).setdefault(
                key, {"sigma": None, "damb": None, "st": r["status"],
                      "safe": r["viewer_safe"] == "True"})
            if r["metric"] == "sigma_ang":
                rec["sigma"] = _f(r["value"])
            elif r["metric"] == "D_ambiguity":
                rec["damb"] = _f(r["value"])
            rec["st"] = r["status"]
            rec["safe"] = r["viewer_safe"] == "True"

    cells = []
    for a in ALPHAS:
        phis = (0.0,) if a == 0.0 else PHIS
        for p in phis:
            for d in DFRACS:
                k = (a, p, d)
                m = meta_rows.get(k)
                if m is None:
                    continue
                cell = {
                    "a": a, "p": p, "d": d,
                    "D": round(float(m["D_m"]), 4),
                    "X": round(float(m["X_centre_mwe"]), 3),
                    "badge": m["badge"],
                    "sx": _sx_state(m["badge"]),
                    "safe": m["viewer_safe"] == "True",
                    "q1": {}, "q1o": {}, "q5": {}, "q5o": {},
                    "q2": {}, "q2o": {},
                    "t3": [], "t5": [],
                    "loc": loc.get(k, {}),
                }
                t3 = tdet3.get(k, {})
                t5 = tdet5.get(k, {})
                cell["t3"] = [round(t3[L], 3) if L in t3 else None
                              for L in (0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0)]
                cell["t5"] = [round(t5[L], 3) if L in t5 else None
                              for L in (0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0)]
                for T in EXPOSURES:
                    r = q1.get((k, T))
                    cell["q1"][T] = (
                        [round(float(r["value"]), 6), r["status"],
                         r["viewer_safe"] == "True"]
                        if r else [None, "nr", False])
                    r = q1opt.get((k, T))
                    cell["q1o"][T] = (
                        [round(float(r["value"]), 6), r["status"],
                         r["viewer_safe"] == "True"]
                        if r else [None, "nr", False])
                    r = q2.get((k, T))
                    if r:
                        cell["q2"][T] = [
                            round(float(r["value"]), 6),
                            _f(r["value_lo"]), _f(r["value_hi"]),
                            r["status"], r["viewer_safe"] == "True"]
                    else:
                        cell["q2"][T] = [None, None, None, "nr", False]
                    r = q2opt.get((k, T))
                    cell["q2o"][T] = (
                        [round(float(r["value"]), 6), r["status"]] if r else
                        [None, "nr"])
                    # 5 sigma is derived from the stored T_det_5sigma curve
                    v, st = _interp_lmin(t5, float(T) * 86400.0)
                    cell["q5"][T] = [None if v is None else round(v, 6), st,
                                     cell["safe"]]
                    v, st = _interp_lmin(t5, 1.637 * float(T) * 86400.0)
                    cell["q5o"][T] = [None if v is None else round(v, 6), st,
                                      cell["safe"]]
                cells.append(cell)

    return {
        "pending": False,
        "meta": {
            "run": "runs/E03_atlas",
            "csv": "runs/E03_atlas/e03_atlas.csv",
            "schema": "runs/E03_atlas/schema.json",
            "records": ["E03_atlas_q1", "E03_atlas_q2", "E03_atlas_q3",
                        "E03_atlas_nulls_hi"],
            "station": "sw_stairs_15m_az61",
            "station_note": "horizontal (az 61°), 3° bins, tan theta <= 0.9695",
            "exposures": [30.0, 90.0, 365.25],
            "alphas": list(ALPHAS),
            "phis": list(PHIS),
            "dfracs": list(DFRACS),
            "L_grid": [0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0],
            "sx_valid_mwe": [58.075, 119.436],
            "sx_version": "v2",
            "q1_safe_alpha_max": 30.0,
            "tilt_alphas": list(TILT_ALPHAS),
            "n_cells": len(cells),
            "n_rows": schema.get("n_rows"),
            "derived_5sigma": "L_min(5σ) is the log-L crossing of the stored "
                              "T_det_5σ(L) curve at the selected exposure; the "
                              "3σ values are the stored L_min(3σ) rows.",
            "q2_reason": "Q2 blind reach is a conservative branch limited by the "
                         "(b′) linearisation floor, not a null-shape problem "
                         "(E03_atlas_r1 §Priority 1.3–4; E03_results r1 §4). "
                         "No Q2 row is viewer-safe.",
        },
        "cells": cells,
    }

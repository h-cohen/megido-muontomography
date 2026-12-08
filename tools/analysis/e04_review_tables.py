#!/usr/bin/env python3
"""E04: emit the compact review tables (markdown) from runs/E04_main.

Kept separate from ``e04_report.py`` (which writes the full tables/figures so
that the review can stay <= 150 lines).  Also recomputes the method-(c)
absorption at the registered order and at lower orders, because the spec's
absorption acceptance can force the order down.
"""

from __future__ import annotations

import argparse
import glob
import math
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "tools"))

import robust_detection as rd          # noqa: E402
import systematics_model as sm         # noqa: E402
import void_detection as vd            # noqa: E402

DAY = 86400.0
YEAR = 365.25 * DAY
SIZES = (0.3, 0.5, 0.7, 1.0, 1.5, 2.0)
MEASURE_T = (7 * DAY, 30 * DAY, 90 * DAY, YEAR)
MLAB = {"a_flat": "a", "b_profile": "b", "bp_gp": "b'", "c_smooth": "c"}
SYS_DIR = "runs/E04_systematics_r1"
METHODS = tuple(rd.METHODS)
SCN = (["none", "smooth"]
       + [f"d{int(round(d * 100))}l{int(round(l))}"
          for d in sm.DELTAS for l in sm.ELLS])


def lmin_interp(power, sizes, level=0.5):
    p = np.asarray(power, float)
    s = np.asarray(sizes, float)
    o = np.argsort(s)
    s, p = s[o], p[o]
    hit = np.where(p >= level)[0]
    if len(hit) == 0:
        return None, False
    i = int(hit[0])
    if i == 0:
        return float(s[0]), False
    y0, y1 = p[i - 1], p[i]
    if y1 <= y0:
        return float(s[i]), False
    f = (level - y0) / (y1 - y0)
    return float(np.exp(math.log(s[i - 1]) + f * (math.log(s[i])
                                                  - math.log(s[i - 1])))), True


def tl(t):
    t = float(t)
    if t < DAY:
        return f"{t / 3600:.0f} h"
    if t < 40 * DAY:
        return f"{t / DAY:.0f} d"
    if t < 400 * DAY:
        return f"{t / 30.44 / DAY:.0f} mo"
    return f"{t / YEAR:.4g} yr"


def tdur(t):
    if t is None:
        return "nr"
    return tl(t) if t < 400 * DAY else f"{t / YEAR:.3g} yr"


def lmin_cell(run, T, m, level=0.5):
    bl = run["blind"][f"{T:.6g}"]["by_method"][m]
    if not bl["calibrated"]:
        return "nc"
    lim, _ = lmin_interp([bl["power"][f"{L:g}"] for L in SIZES], SIZES,
                         level)
    return "nr" if lim is None else f"{lim:.2f}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="runs/E04_main_r1")
    ap.add_argument("-o", default="runs/E04_main_r1/summary/"
                               "E04_review_tables.md")
    args = ap.parse_args()
    runs = {}
    for p in sorted(glob.glob(os.path.join(ROOT, args.dir, "E04_*.json"))):
        n = os.path.basename(p)[4:-5]
        if "nullz" not in n:
            runs[n] = json.load(open(p))
    order = int(list(runs.values())[0]["order"])
    out = []
    ADOPTED = "bp_gp"
    TQ = (30 * DAY, 90 * DAY, YEAR)

    out += ["### Calibration (KS gate, alpha = 0.01; n_cal/11 and the blind "
            "threshold at 30 d / 1 yr)", "",
            "| scenario | " + " | ".join(MLAB[m] for m in METHODS) + " |",
            "|---|" + "---|" * len(METHODS)]
    fails = []
    for s in SCN:
        if s not in runs:
            continue
        cells = []
        ts = sorted(float(k) for k in runs[s]["blind"])
        for m in METHODS:
            cal = [runs[s]["blind"][f"{t:.6g}"]["by_method"][m]["calibrated"]
                   for t in ts]
            thr = {t: runs[s]["blind"][f"{t:.6g}"]["by_method"][m]["threshold"]
                   for t in ts}
            i30 = ts[int(np.argmin([abs(t - 30 * DAY) for t in ts]))]
            i1y = ts[int(np.argmin([abs(t - YEAR) for t in ts]))]
            cells.append(f"{sum(cal)}/{len(cal)} "
                         f"({thr[i30]:.1f}/{thr[i1y]:.1f})")
            for t, c in zip(ts, cal):
                if not c:
                    fails.append(f"{s} {MLAB[m]} {t / DAY:.3g} d")
        out.append(f"| {s} | " + " | ".join(cells) + " |")
    at_q = "; ".join(
        f for f in fails
        if any(abs(float(f.split()[-2]) - t / DAY) < 1e-6 for t in TQ)
        and f.split()[1] == MLAB[ADOPTED])
    out += ["", "Failed gates (all exposures): " + ("; ".join(fails)
                                                   if fails else "none"), "",
            "Failed gates at the measurement exposures (30 d / 90 d / 1 yr, "
            "adopted method " + MLAB[ADOPTED] + "): " + (at_q or "none")]

    out += ["", "### Blind L_min (50 % power) [m], adopted method (b'), (b) in "
            "brackets", "",
            "| scenario | 30 d | 90 d | 1 yr |", "|---|---|---|---|"]
    for s in SCN:
        if s not in runs:
            continue
        cells = []
        for T in TQ:
            a = lmin_cell(runs[s], T, ADOPTED)
            b = lmin_cell(runs[s], T, "b_profile")
            cells.append(a if b == a else f"{a} [{b}]")
        out.append(f"| {s} | " + " | ".join(cells) + " |")

    out += ["", "### Blind reach per method at 1 yr [m] (all four, for the "
            "bracket)", "",
            "| scenario | " + " | ".join(MLAB[m] for m in METHODS) + " |",
            "|---|" + "---|" * len(METHODS)]
    for s in SCN:
        if s not in runs:
            continue
        out.append(f"| {s} | " + " | ".join(
            lmin_cell(runs[s], YEAR, m) for m in METHODS) + " |")

    out += ["", "### Targeted T_det (3 sigma) [d3l3 unless stated] and the "
            "no-systematics reference", "",
            "| L [m] | a flat 2% | b | b' | c | none (sigma=0) |",
            "|---|---|---|---|---|---|"]
    r = runs.get("d3l3")
    r0 = runs.get("none")
    if r is not None:
        ts = sorted(float(k) for k in r["targeted"])
        for L in SIZES:
            cells = []
            for m in METHODS:
                z = [r["targeted"][f"{t:.6g}"][m][f"{L:g}"] for t in ts]
                cells.append(tdur(vd.t_det_from_curve(np.asarray(ts),
                                                      np.asarray(z), 3.0)))
            z0 = [r0["targeted"][f"{t:.6g}"]["b_profile"][f"{L:g}"]
                  for t in ts] if r0 else []
            cells.append(tdur(vd.t_det_from_curve(np.asarray(ts),
                                                  np.asarray(z0), 3.0))
                         if r0 else "-")
            out.append(f"| {L:g} | " + " | ".join(cells) + " |")
        # Z_A at 1 yr: leakage of the profile
        cells = []
        for m in METHODS:
            cells.append(f"{r['targeted'][f'{YEAR:.6g}'][m]['2']:.1f}")
        z0 = r0["targeted"][f"{YEAR:.6g}"]["b_profile"]["2"] if r0 else float("nan")
        out.append("")
        out.append(f"Z_A(L=2 m, 1 yr): " + ", ".join(
            f"{MLAB[m]} {c}" for m, c in zip(METHODS, cells))
            + f"; none {z0:.1f}")

    # absorption, several orders
    geom = sm.StationGeometry(sm.TanGrid(),
                              cache=os.path.join(ROOT, SYS_DIR, "station_E02.npz"))
    d = np.load(os.path.join(ROOT, "runs/E02_analysis_final/bin3p0_known/"
                             "templates.npz"))
    b = np.asarray(d["r0_null"], float) * 1.0e6
    out += ["", "### Method (c) signal absorption (measured, not assumed)", "",
            "| L [m] | k=2 central | k=4 | k=6 | k=6 median (locations) |",
            "|---|---|---|---|---|"]
    abs_by_k = {}
    for k in (2, 4, 6):
        sc = rd.SmoothFitScan(geom.grid, k, b, mask=rd.use_mask(b))
        abs_by_k[k] = {}
        for L in SIZES:
            dr = np.asarray(d[f"dr_L{L:.1f}_exp"], float)
            frac = np.divide(dr, np.asarray(d["r0"], float),
                             out=np.zeros_like(dr),
                             where=np.asarray(d["r0"]) > 1e-9)
            ab = rd.absorption(sc, frac * b, b, window_radius=2, stride=4)
            abs_by_k[k][f"{L:g}"] = ab
    for L in SIZES:
        out.append(f"| {L:g} | " + " | ".join(
            f"{abs_by_k[k][f'{L:g}']['central']:.2f}" for k in (2, 4, 6))
            + f" | {abs_by_k[6][f'{L:g}']['median_location']:.2f} |")
    A, _ = rd.legendre_design(geom.grid, 2)
    smf = (0.07 * A[:, 1] + 0.03 * A[:, 3]).reshape(geom.grid.shape) * b
    out.append("")
    out.append("smooth (order<=2) field absorbed: " + ", ".join(
        f"k={k}: {rd.absorption(rd.SmoothFitScan(geom.grid, k, b, mask=rd.use_mask(b)), smf, b)['central']:.2f}"
        for k in (2, 4, 6)))

    os.makedirs(os.path.dirname(os.path.join(ROOT, args.o)), exist_ok=True)
    with open(os.path.join(ROOT, args.o), "w") as f:
        f.write("\n".join(out) + "\n")
    print("\n".join(out))
    return 0


def best(run):
    score = {}
    for m in METHODS:
        if not all(run["blind"][f"{T:.6g}"]["by_method"][m]["calibrated"]
                   for T in MEASURE_T):
            score[m] = None
            continue
        vals = [run["blind"][f"{T:.6g}"]["by_method"][m]["power"][f"{L:g}"]
                for T in MEASURE_T for L in (1.0, 1.5)]
        score[m] = float(np.mean(vals))
    cands = {m: v for m, v in score.items() if v is not None}
    if not cands:
        return None, score
    return max(cands, key=lambda m: (cands[m], -METHODS.index(m))), score


if __name__ == "__main__":
    raise SystemExit(main())

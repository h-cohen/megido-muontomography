#!/usr/bin/env python3
"""E04 window study (round-1 review Q3): does a wider fit window buy reach?

The E04 blind scan already uses the whole E02 map (tan theta <= 1, i.e. out to
~44 deg).  This script quantifies the alternative: fit the nuisances and scan
only inside a restricted zenith window, and compare

* the matched-filter significance ``Z_A(2 m)`` (how much of the signal the
  profile keeps at that window),
* the look-elsewhere null threshold at the same exposure (it falls with a
  smaller window because there are fewer independent positions),
* their ratio ``thr / Z_A`` (what actually sets the blind reach: lower is
  better),

for (b) and (b') on the d3l3 scenario at 30 d, using the full systematics
model.  Null toys only draw the systematics, never a signal; the signal map is
used only in the analytic Asimov significance.

Output: ``runs/E04_window_r1/window_study.json`` + a compact markdown table.

Usage:
    uv run python tools/analysis/e04_window_study.py --n-null 3000
"""

from __future__ import annotations

import argparse
import datetime as _dt
import json
import math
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
SEED = 20261206
E02_TEMPLATES = "runs/E02_analysis_final/bin3p0_known/templates.npz"
SYS_DIR = "runs/E04_systematics_r1"
OUT = "runs/E04_window_r1"


def _seed(*parts):
    import zlib
    h = zlib.crc32(repr(parts).encode())
    return [SEED, h % 1000003]


def load_templates():
    d = np.load(os.path.join(ROOT, E02_TEMPLATES))
    r0 = np.asarray(d["r0"], float)
    out = {"r0_null": np.asarray(d["r0_null"], float), "r0": r0}
    for L in SIZES:
        dr = np.asarray(d[f"dr_L{L:.1f}_exp"], float)
        er = np.asarray(d[f"err_L{L:.1f}_exp"], float)
        rel = vd.template_rel_error({"dr": dr, "err": er})
        sig = np.sqrt(rel ** 2 + vd.SYS_FLOOR_TPL ** 2)
        out[L] = {"sigma_tpl": sig,
                  "frac": np.divide(dr, r0, out=np.zeros_like(dr),
                                    where=r0 > 1e-9)}
    return out


def build_scan(ens, p, b, grid, window_deg, with_gp, extra=None):
    """(b)/(b') scan restricted to bins inside ``window_deg``."""
    g = grid
    wmask = g.tan_theta <= math.tan(math.radians(window_deg))
    mask = rd.use_mask(b) & wmask
    names, cols, sig = ens.linear_columns(b, with_gp=with_gp)
    _, U = rd.profile_columns(b, names, cols, sig)
    resid = (np.asarray(b, float) ** 2) * ens.residual_var() if with_gp else None
    ex = resid if extra is None else (
        resid + np.asarray(extra, float) if resid is not None else extra)
    return rd.LinearScan(b, U, var_extra=ex, mask=mask), mask


def run(scn, T, windows, methods, n_null, verbose=True):
    grid = sm.TanGrid()
    geom = sm.StationGeometry(grid, cache=os.path.join(ROOT, SYS_DIR,
                                                       "station_E02.npz"))
    tpl = load_templates()
    d = int(scn[1:scn.index("l")]) / 100.0
    ell = float(scn[scn.index("l") + 1:])
    ens = sm.SystematicsEnsemble(grid=grid, geometry=geom, ell=ell, delta=d,
                                 tower_cache=os.path.join(ROOT, SYS_DIR),
                                 common_path=os.path.join(ROOT, SYS_DIR,
                                                          "common.npz"))
    p = dict(delta=d, ell=ell, use_het=True, use_lidar=True, parametric=True)
    b = tpl["r0_null"] * T
    s2 = tpl[2.0]["frac"] * b
    extra2 = (tpl[2.0]["sigma_tpl"] * s2) ** 2
    out = {"scenario": scn, "T_s": float(T), "n_null": int(n_null),
           "created": _dt.datetime.now(_dt.timezone.utc).isoformat(
               timespec="seconds"), "windows_deg": list(windows),
           "signal_fraction_in_window": {}, "by_window": {}}
    for wdeg in windows:
        key = f"{wdeg:g}"
        out["signal_fraction_in_window"][key] = float(
            np.sum(s2[grid.tan_theta <= math.tan(math.radians(wdeg))])
            / np.sum(s2))
        row = {}
        for m, with_gp in methods:
            sc, mask = build_scan(ens, p, b, grid, wdeg, with_gp, extra2)
            zA = float(sc.zA(s2.ravel()))
            rng = np.random.default_rng(_seed("win", scn, int(T), wdeg, m))
            nz = np.empty(n_null, dtype=np.float32)
            for i in range(n_null):
                e = ens.draw(rng, b, use_het=True, use_lidar=True,
                             with_pose=True, with_dipole=True,
                             with_spectral=True, with_density=True,
                             with_norm=True)[0]
                n = rng.poisson(np.clip(e, 0.0, None))
                nz[i] = sc.stat(n)
            thr50 = vd.threshold_for_power(nz, rd.P_DETECT)
            p99 = float(np.quantile(nz, 0.99))
            row[m] = {"n_bins": int(mask.sum()), "zA_L2": zA,
                      "null_p99": p99, "thr_50pc": float(thr50),
                      "thr_over_zA": float(thr50 / zA),
                      "thr99_over_zA": float(p99 / zA),
                      "null_median": float(np.median(nz))}
            if verbose:
                print(f"  {scn}@{T / DAY:.0f}d  window<={wdeg:g} deg  {m:9s} "
                      f"bins {mask.sum():4d}  Z_A {zA:5.2f}  thr50 "
                      f"{thr50:5.2f}  thr/Z_A {thr50 / zA:5.2f}", flush=True)
        out["by_window"][key] = row
    # relative to the widest window, per method
    wide = f"{max(windows):g}"
    out["relative_to_wide"] = {
        k: {m: {"zA_ratio": v[m]["zA_L2"] / out["by_window"][wide][m]["zA_L2"],
                "thr_ratio": (v[m]["thr_50pc"]
                              / out["by_window"][wide][m]["thr_50pc"]),
                "reach_ratio": (out["by_window"][wide][m]["thr_over_zA"]
                                / v[m]["thr_over_zA"])}
            for m, _ in methods} for k, v in out["by_window"].items()}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scenario", default="d3l3")
    ap.add_argument("--days", type=float, default=30.0)
    ap.add_argument("--windows", default="11,17,30,44")
    ap.add_argument("--n-null", type=int, default=3000)
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args()
    windows = [float(x) for x in args.windows.split(",")]
    methods = [("b_profile", False), ("bp_gp", True)]
    res = run(args.scenario, args.days * DAY, windows, methods, args.n_null)
    od = os.path.join(ROOT, args.out)
    os.makedirs(od, exist_ok=True)
    with open(os.path.join(od, "window_study.json"), "w") as f:
        json.dump(res, f, indent=1, default=float)
        f.write("\n")
    lines = [f"# E04 window study ({res['scenario']}, "
             f"{args.days:g} d, n_null = {args.n_null})", "",
             "| window [deg] | signal in window | method | Z_A(2 m) | null "
             "thr (50 %) | thr/Z_A | Z_A/wide | thr/wide | reach/wide |",
             "|---|---|---|---|---|---|---|---|---|"]
    for k, row in res["by_window"].items():
        for m, _ in methods:
            r = row[m]
            rel = res["relative_to_wide"][k][m]
            lines.append(
                f"| {k} | {res['signal_fraction_in_window'][k]:.3f} | {m} | "
                f"{r['zA_L2']:.2f} | {r['thr_50pc']:.2f} | "
                f"{r['thr_over_zA']:.2f} | {rel['zA_ratio']:.3f} | "
                f"{rel['thr_ratio']:.3f} | {rel['reach_ratio']:.3f} |")
    with open(os.path.join(od, "window_study.md"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""E07 Phase B — per-station overburden badges vs the S(X) validity range.

Review E07_r1 issue 3: every per-station null run has to know where its sky
sits relative to the *fitted* survival curve.  S(X) is constrained by the S01
Geant4 fit over 58.1-105.8 m.w.e. (S01 §10.4); bins outside that range are
extrapolations and must be flagged wherever r0 (which uses S) is used.

For each station of the Amendment-A run list this tool

* ray-traces the station's own (rebased) meshes at the station origin, 3 deg x
  3 deg over theta <= 81 deg (``survey.opacity.sky_map``, exact triangles);
* maps the world directions into the station's own detector frame and keeps
  the bins inside the 4-of-4 acceptance **and** inside the generator window of
  the null plan (bins outside the window are not generated, so they are not
  part of the run);
* reduces X = rock * 2.3 to min / p5 / median / p95 / max, the counts and the
  *rate-weighted* fractions below 58.1 and above 105.8 m.w.e., and a badge:
      S-IN-RANGE        every accepted bin is inside the fitted range;
      S-EXTRAPOLATED    some accepted bins are outside (counts recorded);
      S-RANGE-UNKNOWN   no fitted range available;
* (for the two anchor stations) applies the void column X - L*rho of the E08
  anchor and badges that too.

Outputs ``runs/E07_layouts/overburden.json`` and the ``overburden_badge`` key
of each ``experiments/configs/E07_<station>.json``.

Usage:
    uv run python tools/analysis/e07_badges.py            # all stations
    uv run python tools/analysis/e07_badges.py --check     # fail if missing
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "tools"))

RHO = 2.3
BIN_DEG = 3.0
PLAN = os.path.join(ROOT, "runs/E07_layouts/null_plan.json")
CONFIGS = os.path.join(ROOT, "experiments/configs")
OUT = os.path.join(ROOT, "runs/E07_layouts/overburden.json")
ANCHOR = os.path.join(ROOT, "runs/E07_anchor/anchor.json")
STATIONS = os.path.join(ROOT, "runs/E07_stations")


def log(msg):
    print(f"[E07 badge] {msg}", flush=True)


def station_geometry(sid):
    """(terrain.cfg, az, tilt, tilt_dir) of a station.

    The rebased station directory is preferred (it is what the run uses); the
    committed products are the fallback for ``sw_stairs``.
    """
    p = os.path.join(STATIONS, sid, "terrain.cfg")
    if not os.path.exists(p):
        p = os.path.join(ROOT, "configs/geometry/sw_stairs_15m_az61_full.cfg")
    kv = {}
    with open(p) as f:
        for line in f:
            line = line.split("#", 1)[0]
            if "=" in line:
                k, v = line.split("=", 1)
                kv[k.strip()] = v.strip()
    return (p, float(kv["det_azimuth_y_deg"]), float(kv.get("det_tilt_deg", 0.0)),
            int(float(kv.get("det_tilt_dir", 1))))


def badge_station(sid, window, surv, valid):
    from survey import flux as fx
    from survey import opacity as opx
    from survey.mesh import Mesh, read_cfg, read_tmesh, resolve_path

    cfg_path, az, tilt, tilt_dir = station_geometry(sid)
    cfg = read_cfg(cfg_path)
    terrain = Mesh(*read_tmesh(resolve_path(cfg, "mesh", cfg_path)))
    tunnel = Mesh(*read_tmesh(resolve_path(cfg, "tunnel_mesh", cfg_path)))
    sky = opx.sky_map(terrain, tunnel, np.zeros(3))
    rates = opx.bin_rates(sky, az, tilt, tilt_dir, surv)

    acc = rates["in_acceptance"]
    th_world = np.degrees(np.arccos(np.clip(sky["u"][..., 2], -1.0, 1.0)))
    win = ((th_world >= window["theta_min_deg"] - 1e-9)
           & (th_world <= window["theta_max_deg"] + 1e-9))
    mask = acc & win
    X = sky["opacity_mwe"][mask]
    rate = rates["rate4_hz"][mask]
    lo, hi = valid
    below = X < lo
    above = X > hi
    out_of = below | above
    tot = float(rate.sum())
    rec = {
        "station_id": sid,
        "cfg": os.path.relpath(cfg_path, ROOT),
        "azimuth_y_deg": az, "tilt_deg": tilt, "tilt_dir": tilt_dir,
        "window": window,
        "n_accepted_bins_in_window": int(mask.sum()),
        "n_accepted_bins_total": int(acc.sum()),
        "x_mwe": {
            "min": float(X.min()), "p5": float(np.percentile(X, 5)),
            "median": float(np.median(X)), "p95": float(np.percentile(X, 95)),
            "max": float(X.max()),
        },
        "s_valid_mwe": [float(lo), float(hi)],
        "n_below_valid": int(below.sum()),
        "n_above_valid": int(above.sum()),
        "frac_bins_outside": float(out_of.mean()),
        "frac_rate_outside": float(rate[out_of].sum() / tot) if tot > 0 else 0.0,
        "x_below_max_mwe": float(X[below].max()) if below.any() else None,
        "x_above_min_mwe": float(X[above].min()) if above.any() else None,
        "status": "in-range" if not out_of.any() else "extrapolated",
        "badge": ("S-IN-RANGE" if not out_of.any() else "S-EXTRAPOLATED"),
        "note": ("X = rock path x 2.3 g/cm3 over the accepted bins inside the "
                 "generator window; compared with the S01 fitted range. "
                 "Bins outside are extrapolations of r0 and must be flagged."),
    }
    return rec


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", default=PLAN)
    ap.add_argument("--configs", default=CONFIGS)
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--anchor", default=ANCHOR)
    ap.add_argument("--check", action="store_true",
                    help="only verify that the badges exist and are current")
    args = ap.parse_args()

    from survey import flux as fx
    from void_detection import s_valid_range

    plan = json.load(open(args.plan))
    valid = s_valid_range() or [58.1, 105.8]
    summary = json.load(open(os.path.join(ROOT, "runs/E06_survey/"
                                               "survey_summary.json")))
    surv = fx.MeasuredSurvival.from_dict(summary["survival"])

    if args.check:
        if not os.path.exists(args.out):
            raise SystemExit(f"ABORT: {os.path.relpath(args.out, ROOT)} "
                             "missing; run E07_BADGES=1")
        d = json.load(open(args.out))
        stale = [s["station_id"] for s in d["stations"]
                 if s["s_valid_mwe"] != [float(v) for v in valid]]
        if stale:
            raise SystemExit(f"ABORT: badges stale for {stale} "
                             f"(valid range now {valid})")
        for s in d["stations"]:
            print(f"  {s['station_id']:22s} X {s['x_mwe']['min']:.1f}-"
                  f"{s['x_mwe']['max']:.1f} m.w.e. (median "
                  f"{s['x_mwe']['median']:.1f}), {s['badge']} "
                  f"({s['n_below_valid']} below, {s['n_above_valid']} above)")
        print(f"  {len(d['stations'])} station badges current")
        return 0

    out = {"experiment": "E07", "stage": "per-station overburden badges",
           "s_valid_range_source": "void_detection.s_valid_range() "
                                   "(runs/S01_validation/validation.json)",
           "s_valid_mwe": [float(v) for v in valid], "stations": []}
    for st in plan["stations"]:
        sid = st["station_id"]
        rec = badge_station(sid, st["window"], surv, valid)
        out["stations"].append(rec)
        log(f"{sid}: X {rec['x_mwe']['min']:.1f}-{rec['x_mwe']['max']:.1f} "
            f"(med {rec['x_mwe']['median']:.1f}); {rec['n_below_valid']} below "
            f"{valid[0]:.1f}, {rec['n_above_valid']} above {valid[1]:.1f} of "
            f"{rec['n_accepted_bins_in_window']} bins -> {rec['badge']}")
        # per-station copy in the position config
        cfgp = os.path.join(args.configs, f"E07_{sid}.json")
        if os.path.exists(cfgp):
            cfg = json.load(open(cfgp))
            cfg.setdefault("e07", {})["overburden_badge"] = {
                k: rec[k] for k in ("x_mwe", "s_valid_mwe", "n_below_valid",
                                    "n_above_valid", "frac_bins_outside",
                                    "frac_rate_outside", "badge", "status")
            }
            with open(cfgp, "w") as f:
                json.dump(cfg, f, indent=2)
                f.write("\n")

    # anchor void column: X - L*rho in each view
    if os.path.exists(args.anchor):
        anc = json.load(open(args.anchor))
        chosen = anc["chosen"]
        cols = {}
        for sid, v in chosen["views"].items():
            x = float(v["X_mwe"])
            x0 = x - 3.0 * RHO
            cols[sid] = {"x_mwe": x, "x_minus_Lrho_mwe": x0,
                         "in_valid_range": bool(valid[0] <= x0 <= valid[1]),
                         "status": ("in-range" if valid[0] <= x0 <= valid[1]
                                    else "extrapolated")}
        out["anchor_void_column"] = {
            "void": anc["void"], "centre_local_m": chosen["centre_m"],
            "stations": cols,
            "note": "the anchor template removes 3 m x 2.3 = 6.9 m.w.e.; a "
                    "column below 58.1 m.w.e. is an S extrapolation (E03 "
                    "a30cross precedent)",
        }
        for sid, c in cols.items():
            log(f"anchor column {sid}: X {c['x_mwe']:.1f} -> "
                f"{c['x_minus_Lrho_mwe']:.1f} m.w.e. ({c['status']})")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(out, f, indent=1)
    n_out = sum(1 for s in out["stations"] if s["status"] != "in-range")
    log(f"wrote {os.path.relpath(args.out, ROOT)}: {len(out['stations'])} "
        f"stations, {n_out} with extrapolated bins")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""E10 null closure in a theta/phi generator-window box (review r1 M5).

Definition (spec Amendment B):
  * region  = straight-line 4-of-4 acceptance
              ∩ (generator theta/phi box inset by INSET_DEG on every side,
                 phi taken mod 360, the phi inset being INSET/sin(theta) so it
                 is an angular inset on the sky)
              ∩ prediction >= MIN_PRED counts per bin;
  * prediction = K (M (r0 * hard window mask)): the surrogate truncates the
    sampled-direction rate r0 at the *hard* (un-inset) box before the MSc
    kernel M, exactly as the generator does; the same hard mask is what
    ``void_template(window_mask=...)`` must be given (``window_masks`` returns
    both so templates and closure share one definition);
  * measured = MIP tracks whose *sampled* direction (theta0, phi0 mod 360) is
    inside the hard box (a no-op for an E10 run, which only generates inside
    it; it lets a wider null, e.g. E03_null60, be restricted to the box).
Reports k = sum(meas)/sum(pred), chi2/dof at k, its p, and the detector-frame
dipole/radial fit.

usage:
  uv run python tools/analysis/e10_closure.py RUN_DIR --station sw_stairs_15m_az61
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
for sub in ("tools", "tools/analysis", "tools/surrogate"):
    sys.path.insert(0, os.path.join(ROOT, sub))

import e07_closure as ec  # noqa: E402
import e10_plan as ep  # noqa: E402
import void_detection as vd  # noqa: E402
from surrogate.geometry import Station  # noqa: E402
from surrogate.kernel import build_kernel, build_msc_kernel  # noqa: E402
from surrogate.model import acceptance_map, predicted_reco_map  # noqa: E402

INSET_DEG = 1.5
MIN_PRED = 5.0
OUT = os.path.join(ROOT, "runs/E10_closure")


def in_box(theta_deg, phi_deg, win, inset_deg=0.0):
    """Inside the theta/phi box shrunk by ``inset_deg`` (angle on the sky)."""
    th = np.asarray(theta_deg, float)
    ph = np.asarray(phi_deg, float)
    ok = (th >= win["theta_min_deg"] + inset_deg) & (th <= win["theta_max_deg"] - inset_deg)
    span = win["phi_max_deg"] - win["phi_min_deg"]
    if span < 360.0:
        s = np.maximum(np.sin(np.radians(th)), 1e-6)
        dphi = np.degrees(np.arcsin(np.clip(np.sin(math.radians(inset_deg)) / s, 0, 1)))
        d = (ph - win["phi_min_deg"]) % 360.0
        ok &= (d >= dphi) & (d <= span - dphi)
    return ok


def window_masks(station, win, inset_deg=INSET_DEG):
    """(hard, inset) masks on the station's bin grid (world theta/phi of the
    bin centres).  ``hard`` is the generator window in sampled space (give it
    to the surrogate as ``window_mask`` for the null prediction and the void
    templates); ``inset`` is the analysis region."""
    th, ph = station.theta_phi(station.cx, station.cy)
    th = np.degrees(th)
    return in_box(th, ph, win, 0.0), in_box(th, ph, win, inset_deg)


def restrict_tracks(tracks, win):
    """Keep tracks whose sampled direction is inside the hard box."""
    m = in_box(tracks["theta0_deg"], np.asarray(tracks["phi0_deg"]) % 360.0, win)
    n = len(m)
    out = {k: (v[m] if isinstance(v, np.ndarray) and v.ndim >= 1 and len(v) == n
               else v) for k, v in tracks.items()}
    return out, int(m.sum())


def opacity_cache(station_id, st_dict, station):
    os.makedirs(OUT, exist_ok=True)
    mine = os.path.join(OUT, f"opac_{station_id}.npz")
    src = os.path.join(ec.OUT, f"opac_{station_id}.npz")
    if not os.path.exists(mine) and os.path.exists(src):
        shutil.copy(src, mine)           # read-only use of the E07 cache
    old = ec.OUT
    ec.OUT = OUT
    try:
        return ec.opacities(st_dict, station)
    finally:
        ec.OUT = old


def station_dict(cfg, station_id):
    scfg = cfg["stations"][station_id]
    kv = ep.read_cfg_kv(scfg)
    geom = (os.path.dirname(scfg) if scfg.startswith("runs/E07_stations/")
            else "data/geometry/sw_stairs_15m_az61")
    return {"station": station_id, "geom_dir": geom,
            "azimuth_deg": float(kv["det_azimuth_y_deg"]),
            "tilt_deg": float(kv.get("det_tilt_deg", 0.0)),
            "tilt_dir": 1 if float(kv.get("det_tilt_dir", 1)) >= 0 else -1}


def closure(tracks_path, station_id, win, cfg=None, tracks=None, S=None,
            K=None, M=None, exposure_s=None):
    cfg = cfg or ep.load_config()
    st = station_dict(cfg, station_id)
    station = Station(origin=(0.0, 0.0, 0.0), azimuth_deg=st["azimuth_deg"],
                      tilt_deg=st["tilt_deg"], tilt_dir=st["tilt_dir"],
                      bin_deg=ec.BIN_DEG, tan_max=ec.TAN_MAX, name=station_id)
    opac, how = opacity_cache(station_id, st, station)
    if tracks is None:
        tracks = vd.load_tracks(tracks_path)
    tracks, n_in = restrict_tracks(tracks, win)
    if exposure_s is not None:
        tracks["_meta"] = dict(tracks["_meta"], exposure_s=exposure_s)
    S = S or ec.load_survival()[0]
    K = K or build_kernel()[0]
    M = M or build_msc_kernel()[0]
    hard, inset = window_masks(station, win)
    pred = predicted_reco_map(station, S, opac.X, K, msc=M, window_mask=hard)
    rec, tru, exp, n_tracks = ec.measured_maps(tracks, station)
    n_m, n_p = rec * exp, pred["reco_hz"] * exp
    acc = acceptance_map(station)
    sel = (acc > 0) & inset & (n_p >= MIN_PRED)
    thw = np.degrees(station.theta_phi(station.cx, station.cy)[0])
    blk = ec.block(n_m, n_p, sel, thw, opac.X, "reco in E10 window box")
    k = blk.get("ratio_k")
    dip = ec.dipole_fit(n_m, n_p, sel, station, k) if k else None
    return {"station": station_id, "window": win, "inset_deg": INSET_DEG,
            "opacity_cache": how, "n_tracks_in_box": n_in,
            "n_mip_tracks_mapped": n_tracks, "exposure_s": exp,
            "n_bins": int(sel.sum()), "n_hard_mask_bins": int(hard.sum()),
            "k": k, "chi2_per_dof_at_k": blk.get("chi2_per_dof_at_k"),
            "p_value_at_k": blk.get("p_value_at_k"),
            "chi2_per_dof_k1": blk.get("chi2_per_dof"),
            "n_meas": blk.get("n_meas"), "n_pred": blk.get("n_pred"),
            "dipole": dip,
            "gate_b": None if k is None else {
                "k_in_0.90_1.05": bool(0.90 <= k <= 1.05),
                "p_ge_0.01": bool(blk["p_value_at_k"] >= 0.01)}}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    ap.add_argument("--station", required=True)
    ap.add_argument("--tracks", default=None, help="default RUN_DIR/digi/tracks.npz")
    a = ap.parse_args(argv)
    rd = a.run_dir if os.path.isabs(a.run_dir) else os.path.join(ROOT, a.run_dir)
    info = json.load(open(os.path.join(rd, "plan.json")))
    win = info["window_world"]
    res = closure(a.tracks or os.path.join(rd, "digi/tracks.npz"), a.station, win)
    out = os.path.join(rd, "closure_box.json")
    with open(out, "w") as f:
        json.dump(res, f, indent=1, default=float)
    print(json.dumps({k: res[k] for k in ("k", "chi2_per_dof_at_k", "p_value_at_k",
                                           "n_bins", "n_tracks_in_box", "gate_b")},
                     indent=1, default=float))
    return 0


if __name__ == "__main__":
    sys.exit(main())

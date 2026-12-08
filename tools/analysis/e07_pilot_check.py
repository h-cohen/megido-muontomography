#!/usr/bin/env python3
"""E07 Phase A: tilted open-sky pilot closure of the reconstructed rate map.

The pilot is an open-sky Geant4 run (``--sky``: rock = air) of a *tilted*
station.  With no rock the expected rate in every detector-frame slope bin is
analytic:

    r_i = I(theta_world(u_i)) * dOmega_i * A4of4(tx_i, ty_i) * 1e4   [s^-1]

with ``u_i = R_det (tx_i, ty_i, 1) / |.|`` the world direction of the bin, so
theta_world is the *sky* zenith seen by a tilted station, ``dOmega`` the exact
tan-plane solid angle ``dtx dty / (1+t^2)^1.5``, ``A4of4`` the straight-line
four-layer acceptance (detector frame, E06 ``survey.flux``) and ``I`` the
energy-integrated Guan intensity above the generator's E_min.

The reconstructed counts are compared bin by bin:

* ``chi2_dof``      Pearson chi2 of (data - model) / sqrt(model), model = r T
* ``ratio``         sum(data) / sum(model), a single scale (digitisation and
                    4-of-4 selection efficiency, uncalibrated until C01)
* ``ratio_by_theta`` the same in detector-zenith rings: a tilt-convention or
                    flux-frame error would show up here as a systematic trend
* ``k_fit``, ``chi2_dof_at_k``  the scale that minimises chi2 and the
                    goodness of fit after it, i.e. shape only

Usage:
    uv run python tools/analysis/e07_pilot_check.py \
        --tracks runs/E07_pilot_t45/digi/tracks.npz \
        --cfg runs/E07_stations/sw_stairs_t45/terrain.cfg \
        --bin-deg 6 -o runs/E07_pilot_t45/pilot.json
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "tools"))

import void_detection as vd  # noqa: E402
from survey import flux as fx  # noqa: E402
from surrogate.model import intensity  # noqa: E402

E_MIN_GEV = 0.2                 # the open-sky pilot generator cut (C01 style)


def read_cfg(path):
    kv = {}
    lines = open(path).read().splitlines()
    for line in lines:
        k, sep, v = line.partition("=")
        if sep and not k.lstrip().startswith("#"):
            kv[k.strip()] = v.strip()
    # a terrain.cfg names the meshes relative to itself; the detector tilt and
    # azimuth are the keys we need here
    return kv


def analytic_map(az, tilt, tilt_dir, edges, exposure_s, e_min_gev=E_MIN_GEV):
    """Expected counts per tan bin for an open-sky tilted station."""
    n = len(edges) - 1
    c = 0.5 * (edges[:-1] + edges[1:])
    tx, ty = np.meshgrid(c, c, indexing="ij")
    step = edges[1] - edges[0]
    t2 = tx ** 2 + ty ** 2
    domega = step * step / (1.0 + t2) ** 1.5
    u = np.stack([tx, ty, np.ones_like(tx)], axis=-1)
    u = u / np.linalg.norm(u, axis=-1, keepdims=True)
    world = u @ vd.detector_rotation(az, tilt, tilt_dir).T
    theta_world = np.arccos(np.clip(world[..., 2], -1.0, 1.0))
    theta_det = np.arctan(np.hypot(tx, ty))
    flux = intensity(theta_world.ravel(), e_min_gev=e_min_gev).reshape(theta_world.shape)
    # The nozzle is an area in the *detector* tan plane (perpendicular to the
    # detector normal), so the projection factor of the rate formula is
    # cos(theta_det): A_perp = A_nozzle cos(theta_det).  The generator is
    # uniform per unit area perpendicular to the track and the exposure uses
    # the disk area, so the two conversions are consistent.
    a4 = fx.acceptance_area(tx, ty, theta_det)                 # m^2
    rate = flux * domega * a4 * 1.0e4                          # s^-1
    return {"tx": tx, "ty": ty, "counts": rate * exposure_s,
            "rate_hz": rate, "theta_det_deg": np.degrees(theta_det),
            "theta_world_deg": np.degrees(theta_world), "n_bins": n}


def poisson_chi2(data, model, min_model=5.0):
    """Pearson chi2 over the bins with a usable model expectation.

    The variance is taken as the model (Pearson), which is unbiased for
    Poisson data when the model is the truth and keeps the statistic usable at
    small counts; bins with model < ``min_model`` are excluded (they carry no
    shape information and destabilise the ratio).
    """
    m = model >= min_model
    d, e = data[m], model[m]
    r = (d - e) / np.sqrt(e)
    return float(np.sum(r ** 2)), int(m.sum()), r


def scale_mle(data, model, mask):
    """Poisson maximum-likelihood (and least-squares) single scale factor."""
    d, e = data[mask], model[mask]
    with np.errstate(divide="ignore", invalid="ignore"):
        mle = float(np.sum(d) / np.sum(e)) if np.sum(e) > 0 else float("nan")
    ls = float(np.sum(d * e) / np.sum(e * e)) if np.sum(e * e) > 0 else float("nan")
    return mle, ls


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tracks", required=True, help="digitised tracks.npz")
    ap.add_argument("--cfg", required=True,
                    help="the station cfg the run used (det_azimuth_y_deg, "
                         "det_tilt_deg, det_tilt_dir)")
    ap.add_argument("--bin-deg", type=float, default=6.0)
    ap.add_argument("--tan-max", type=float, default=1.0)
    ap.add_argument("--sample", default="mip",
                    choices=("mip", "signal", "all4", "clean"))
    ap.add_argument("--min-model", type=float, default=5.0,
                    help="minimum model counts for the chi2")
    ap.add_argument("--e-min-gev", type=float, default=E_MIN_GEV)
    ap.add_argument("-o", "--out", default=None)
    args = ap.parse_args()

    kv = read_cfg(args.cfg)
    az = float(kv["det_azimuth_y_deg"])
    tilt = float(kv.get("det_tilt_deg", 0.0))
    tilt_dir = 1 if float(kv.get("det_tilt_dir", 1)) >= 0 else -1

    tr = vd.load_tracks(args.tracks)
    exposure = float(tr["_meta"]["exposure_s"])
    edges = vd.bin_edges(args.bin_deg, args.tan_max)
    mask = vd.sample_mask(tr, args.sample)
    counts = vd.bin_map(tr, mask, edges, az, tilt, tilt_dir).astype(float)

    pre = analytic_map(az, tilt, tilt_dir, edges, exposure, args.e_min_gev)
    model = pre["counts"]
    chi2, dof, r = poisson_chi2(counts, model, args.min_model)
    k_mle, k_ls = scale_mle(counts, model, model >= args.min_model)
    chi2_k = float(np.sum(((counts - k_mle * model)[model >= args.min_model])
                          ** 2 / (k_mle * model)[model >= args.min_model]))
    tot_d, tot_m = float(counts.sum()), float(model.sum())

    # ratio in detector-zenith rings (a frame/tilt error would tilt this)
    td = pre["theta_det_deg"]
    rings = []
    for lo, hi in ((0, 10), (10, 20), (20, 30), (30, 40), (40, 50)):
        m = (td >= lo) & (td < hi) & (model >= args.min_model)
        if not m.any():
            continue
        rings.append({"theta_det_deg": [lo, hi], "n_bins": int(m.sum()),
                      "counts": float(counts[m].sum()),
                      "model": float(model[m].sum()),
                      "ratio": float(counts[m].sum() / model[m].sum()),
                      "k_mle": scale_mle(counts, model, m)[0]})

    res = {
        "tracks": os.path.relpath(os.path.abspath(args.tracks), ROOT),
        "station_cfg": os.path.relpath(os.path.abspath(args.cfg), ROOT),
        "azimuth_y_deg": az, "tilt_deg": tilt, "tilt_dir": tilt_dir,
        "sample": args.sample, "bin_deg": args.bin_deg,
        "tan_max": args.tan_max, "n_bins_per_side": pre["n_bins"],
        "n_bins_grid": pre["n_bins"] ** 2,
        "exposure_s": exposure, "e_min_gev": args.e_min_gev,
        "n_tracks": int(mask.sum()),
        "counts_total": tot_d, "model_total": tot_m,
        "ratio": (tot_d / tot_m) if tot_m > 0 else None,
        "chi2": chi2, "dof": dof, "chi2_dof": (chi2 / dof) if dof else None,
        "max_abs_pull": float(np.max(np.abs(r))) if len(r) else None,
        "k_fit_mle": k_mle, "k_fit_ls": k_ls,
        "chi2_at_k": chi2_k,
        "chi2_dof_at_k": (chi2_k / dof) if dof else None,
        "ratio_by_theta_det": rings,
        "min_model": args.min_model,
        "criterion": ("open sky: the reco rate map must equal Guan flux x "
                      "solid angle x straight-line 4-of-4 acceptance, with the "
                      "tilted detector frame; the single scale is the "
                      "uncalibrated digitisation/selection efficiency"),
    }
    txt = json.dumps(res, indent=2)
    if args.out:
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        with open(args.out, "w") as f:
            f.write(txt + "\n")
    print(txt)
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""E04 pre-computation: E02 station geometry, nuisance towers, GRF covariance.

Writes everything the toy driver needs once, into ``runs/E04_systematics``:

* ``station_E02.npz`` (+ ``_A.npz``) -- rock opacity X, LiDAR surface
  crossing points, ray-bundle matrix of the E02 station;
* ``grf_ell{1,3,10}.npz`` -- projected unit-amplitude inhomogeneity
  realisations (>= 200 per correlation length), the truncated eigenbasis of
  their covariance (method b-prime) from an independent set of fields;
* ``common.npz`` -- LiDAR tower and parametric basis, dipole maps,
  spectral slope, survival slope, dilution.

Usage:
    uv run python tools/analysis/e04_precompute.py [--n-field 200]
"""

from __future__ import annotations

import argparse
import datetime as _dt
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "tools"))

import systematics_model as sm


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(ROOT,
                                                  "runs/E04_systematics"))
    ap.add_argument("--n-field", type=int, default=200)
    ap.add_argument("--n-ind", type=int, default=512,
                    help="independent GRF fields for the (b') covariance "
                         "(default 512; >= 4x the largest basis rank so the "
                         "99.9%% truncation is meaningful)")
    ap.add_argument("--gp-target", type=float, default=0.999)
    ap.add_argument("--ell", default="1,3,10")
    ap.add_argument("--seed", type=int, default=20261206)
    ap.add_argument("--n-lidar", type=int, default=256)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    t0 = time.time()
    grid = sm.TanGrid()
    geom = sm.StationGeometry(grid,
                              cache=os.path.join(args.out, "station_E02.npz"),
                              verbose=True)
    print(f"geometry done {time.time() - t0:.0f} s", flush=True)
    common = None
    info = {"created": _dt.datetime.now(_dt.timezone.utc).isoformat(
        timespec="seconds"), "grid": grid.as_dict(), "n_field": args.n_field,
        "n_ind_gp": args.n_ind, "gp_target": args.gp_target,
        "lidar_target": 0.999,
        "ell": [float(x) for x in args.ell.split(",")], "ell_units": "m",
        "aperture_subrays": geom.n_sub, "vox_shape": list(geom.vox_shape),
        "vox_dx_m": geom.dx, "sigma_dgamma": sm.SIGMA_DGAMMA,
        "sigma_norm": sm.SIGMA_NORM, "sigma_drho_g_cm3":
            sm.SIGMA_DRHO_G_CM3, "lidar_amp_m": sm.LIDAR_AMP_M,
        "lidar_len_m": sm.LIDAR_LEN_M, "groups": {}}
    # the lidar tower is common: build it once with a dummy ell
    ens0 = sm.SystematicsEnsemble(grid=grid, geometry=geom,
                                  n_lidar=args.n_lidar, verbose=True)
    np.savez_compressed(
        os.path.join(args.out, "common.npz"),
        lidar_rel=ens0.lidar_rel,
        lidar_basis=np.stack([np.asarray(c) for c in ens0.lidar_basis]),
        lidar_sigma=np.asarray(ens0.lidar_prior["sigma"]),
        dip_cos=ens0.dipole["cos"], dip_sin=ens0.dipole["sin"],
        dip_amp=ens0.dipole["amp"], dip_pp=ens0.dipole["peak_to_peak_at_ref"],
        spec_slope=ens0.spec_slope, dilution=ens0.dilution["dilution"],
        x_mwe=geom.X, dlns_dlnx=sm.dlnS_dlnX(geom.X),
        dlns_dx=sm.dlnS_dX(geom.X))
    info["dipole_dilution"] = ens0.dilution
    print(f"common tower done {time.time() - t0:.0f} s; "
          f"dilution {ens0.dilution['dilution']:.3f}", flush=True)
    for ell in [float(x) for x in args.ell.split(",")]:
        t1 = time.time()
        ens = sm.SystematicsEnsemble(grid=grid, geometry=geom,
                                     ell=ell, delta=1.0,
                                     n_field=args.n_field,
                                     n_lidar=4, tower_cache=args.out,
                                     common_path=os.path.join(args.out,
                                                              "common.npz"),
                                     gp_target=args.gp_target,
                                     gp_n_ind=args.n_ind,
                                     verbose=True)
        het = ens.het
        rv = ens.residual_var()
        info["groups"][f"{ell:g}"] = {
            "het_rms_per_unit_delta": float(np.std(het)),
            "het_rms_at_1pct": float(np.std(het) * 0.01),
            "het_rms_at_3pct": float(np.std(het) * 0.03),
            "het_rms_at_5pct": float(np.std(het) * 0.05),
            "het_p99_at_3pct": float(np.percentile(np.abs(het) * 0.03, 99)),
            "het_centre_rms_at_1pct": float(het[:, grid.central,
                                                grid.central].std() * 0.01),
            "gp_rank": ens.gp["rank"],
            "gp_captured": ens.gp["captured"],
            "gp_target": ens.gp.get("target"),
            "gp_n_ind": ens.gp["n_ind"],
            "gp_sd_mode1": float(np.sqrt(ens.gp["eigvals"][0])),
            "gp_total_sd": float(np.sqrt(ens.gp["total_var"])),
            "gp_resid_sd_norm_at_3pct": float(np.sqrt(np.sum(
                ens.gp["resid_var"])) * 0.03),
            "gp_resid_sd_per_bin_at_3pct": float(np.sqrt(np.median(
                ens.gp["resid_var"])) * 0.03),
            "lidar_rank": ens.lidar_modes["rank"],
            "lidar_captured": ens.lidar_modes["captured"],
            "lidar_resid_sd_norm": float(np.sqrt(np.sum(
                ens.lidar_modes["resid_var"]))),
            "lidar_resid_sd_per_bin": float(np.sqrt(np.median(
                ens.lidar_modes["resid_var"]))),
            "residual_sd_median": float(np.median(np.sqrt(rv))),
            "residual_sd_p99": float(np.percentile(np.sqrt(rv), 99)),
            "residual_sd_note": "truncated #4+#5 diagonal, fractional rate; "
                                "the large values sit in bins with no expected "
                                "counts (excluded by the b >= 1 mask)",
            "seconds": round(time.time() - t1, 1)}
        print(f"  ell {ell:g}: rms/unit-delta {np.std(het):.4f}, "
              f"3% rms {100 * np.std(het) * 0.03:.2f} %, "
              f"GP rank {ens.gp['rank']} "
              f"({100 * ens.gp['captured']:.2f} %, n_ind "
              f"{ens.gp['n_ind']}), #5 rank {ens.lidar_modes['rank']} "
              f"({100 * ens.lidar_modes['captured']:.2f} %), "
              f"{time.time() - t1:.0f} s", flush=True)
    with open(os.path.join(args.out, "precompute.json"), "w") as f:
        json.dump(info, f, indent=2)
        f.write("\n")
    print(f"done in {time.time() - t0:.0f} s -> {args.out}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

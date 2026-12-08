#!/usr/bin/env python3
"""Compare the Geant4 navigator ray trace with the straight-line march in
pathlength.npz (E01 sanity check S2).

The navigator table (g4check) lists, per direction, the length inside the
rock volume ``Terrain`` (tunnel excluded) and inside the air volume
``Tunnel``.  ``pathlength.npz`` holds the rock length ``L`` and the opacity
on a 1 deg x 1 deg (theta, phi) grid, with the tunnel already carved out of
``L``.  The two must agree to well below the 1 deg grid step.

Usage:
    uv run python tools/analysis/compare_pathlength.py \
        runs/E01_pilot_s2_g4check/rays_g4.csv \
        data/geometry/sw_stairs_15m_az61/pathlength.npz [-o out.json]
"""

import argparse
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


def read_rays(path):
    d = np.genfromtxt(path, delimiter=",", names=True)
    return {k: np.atleast_1d(d[k]) for k in d.dtype.names}


def nearest_index(grid, value):
    """Index of the grid node closest to ``value`` (grid = bin centres)."""
    return int(np.argmin(np.abs(np.asarray(grid) - value)))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rays", help="rays_g4.csv from g4check")
    ap.add_argument("paths", help="pathlength.npz")
    ap.add_argument("-o", "--out", default=None, help="optional json output")
    ap.add_argument("--tol-m", type=float, default=0.2,
                    help="acceptance: median |delta rock length| [m] (spec S2)")
    args = ap.parse_args()

    rays = read_rays(args.rays)
    p = np.load(args.paths)
    theta, phi = p["theta"], p["phi"]
    L = p["L"]
    trunc = p["truncated"] if "truncated" in p else np.zeros_like(L, bool)

    i = np.array([nearest_index(theta, t) for t in rays["theta_deg"]])
    j = np.array([nearest_index(phi, f) for f in rays["phi_deg"]])
    l_npz = L[i, j]
    ok = np.isfinite(l_npz) & ~trunc[i, j]
    d = rays["rock_m"][ok] - l_npz[ok]
    rel = d / np.where(l_npz[ok] > 0, l_npz[ok], np.nan)

    out = {
        "rays": os.path.relpath(args.rays, ROOT),
        "paths": os.path.relpath(args.paths, ROOT),
        "n_rays": int(len(rays["theta_deg"])),
        "n_compared": int(ok.sum()),
        "n_truncated_or_nan": int((~ok).sum()),
        "median_abs_d_rock_m": float(np.median(np.abs(d))),
        "max_abs_d_rock_m": float(np.max(np.abs(d))),
        "median_rel_d": float(np.median(np.abs(rel))),
        "p90_abs_d_rock_m": float(np.percentile(np.abs(d), 90)),
        "median_tunnel_m": float(np.median(rays["tunnel_m"])),
        "max_tunnel_m": float(np.max(rays["tunnel_m"])),
        "tunnel_at_vertical_m": float(
            rays["tunnel_m"][np.argmin(rays["theta_deg"] + rays["phi_deg"])]),
        "tolerance_median_abs_d_m": args.tol_m,
        "pass": bool(np.median(np.abs(d)) < args.tol_m),
    }
    print(f"S2 navigator vs pathlength.npz: {out['n_compared']} rays compared "
          f"({out['n_truncated_or_nan']} truncated)")
    print(f"  |delta rock|: median {out['median_abs_d_rock_m'] * 100:.2f} cm, "
          f"90% {out['p90_abs_d_rock_m'] * 100:.2f} cm, "
          f"max {out['max_abs_d_rock_m'] * 100:.2f} cm")
    print(f"  median relative: {out['median_rel_d'] * 100:.3f} %")
    print(f"  tunnel length (median / max): {out['median_tunnel_m']:.2f} / "
          f"{out['max_tunnel_m']:.2f} m")
    print(f"  {'PASS' if out['pass'] else 'FAIL'} (median < {args.tol_m} m)")
    if args.out:
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        with open(args.out, "w") as f:
            json.dump(out, f, indent=2)
            f.write("\n")
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

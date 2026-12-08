#!/usr/bin/env python3
"""Vertical rock overburden above the detector and the E02 void centre.

Reads the LiDAR terrain and tunnel meshes named in a simulation config,
casts the vertical line through the detector-top centre (simulation frame
x = y = 0) and reports

* the terrain surface and tunnel ceiling heights [m],
* the vertical rock overburden (rock only, tunnel excluded) above the
  detector top,
* the E02 void centre z = detector_top + overburden / 2 (the spec's
  "half the vertical rock overburden above the detector-top centre"),
* the rock cover below and above the cube faces for each edge L.

The same value is used in the pilot/full-run commands (`--void-center`).

Usage:
    uv run python tools/geometry/void_centre.py \
        [configs/geometry/sw_stairs_15m_az61_full.cfg] [-o runs/E02_void_centre.json]
"""

from __future__ import annotations

import argparse
import json
import math
import os
import struct
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


def read_cfg(path):
    out = {}
    with open(path) as f:
        for line in f:
            line = line.split("#", 1)[0]
            if "=" not in line:
                continue
            k, v = line.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def read_tmesh(path):
    with open(path, "rb") as f:
        magic = f.read(8)
        if not magic.startswith(b"TMESH01"):
            raise ValueError(f"{path}: not a TMESH01 file")
        nv, nt = struct.unpack("<QQ", f.read(16))
        v = np.frombuffer(f.read(8 * 3 * nv), dtype="<f8").reshape(nv, 3)
        t = np.frombuffer(f.read(4 * 3 * nt), dtype="<i4").reshape(nt, 3)
    return v, t


def vertical_hits(v, t, x=0.0, y=0.0):
    """z of every triangle crossing the vertical line through (x, y)."""
    a, b, c = v[t[:, 0]], v[t[:, 1]], v[t[:, 2]]
    d = ((b[:, 1] - c[:, 1]) * (a[:, 0] - c[:, 0])
         + (c[:, 0] - b[:, 0]) * (a[:, 1] - c[:, 1]))
    ok = np.abs(d) > 1e-14
    l1 = ((b[:, 1] - c[:, 1]) * (x - c[:, 0])
          + (c[:, 0] - b[:, 0]) * (y - c[:, 1])) / np.where(ok, d, np.nan)
    l2 = ((c[:, 1] - a[:, 1]) * (x - c[:, 0])
          + (a[:, 0] - c[:, 0]) * (y - c[:, 1])) / np.where(ok, d, np.nan)
    l3 = 1.0 - l1 - l2
    inside = ok & (l1 >= -1e-12) & (l2 >= -1e-12) & (l3 >= -1e-12)
    z = l1 * a[:, 2] + l2 * b[:, 2] + l3 * c[:, 2]
    return np.sort(z[inside])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("config", nargs="?",
                    default=os.path.join(ROOT, "configs/geometry/"
                                               "sw_stairs_15m_az61_full.cfg"))
    ap.add_argument("--sizes", default="0.3,0.5,0.7,1.0,1.5,2.0",
                    help="void edges [m] for the cover table")
    ap.add_argument("-o", "--out", default=None)
    args = ap.parse_args()

    cfg = read_cfg(args.config)
    base = os.path.dirname(os.path.abspath(args.config))

    def resolve(name):
        p = cfg[name]
        return p if os.path.isabs(p) else os.path.normpath(os.path.join(base, p))

    vt, tt = read_tmesh(resolve("mesh"))
    zt = vertical_hits(vt, tt)
    ztop = float(cfg.get("det_envelope_half_z", 0.217))
    surface = float(zt[zt > ztop].max())
    out = {"config": os.path.relpath(os.path.abspath(args.config), ROOT),
           "detector_top_z_m": ztop, "terrain_surface_z_m": surface}

    tunnel_z = None
    if cfg.get("tunnel", "on") == "on":
        vu, tu = read_tmesh(resolve("tunnel_mesh"))
        zu = vertical_hits(vu, tu)
        tunnel_z = float(zu[zu > ztop].min()) if (zu > ztop).any() else ztop
        out["tunnel_ceiling_z_m"] = tunnel_z
    rock = surface - (tunnel_z if tunnel_z is not None else ztop)
    centre = ztop + rock / 2.0
    out["vertical_rock_overburden_m"] = rock
    out["void_center_z_m"] = centre
    out["void_center_above_tunnel_ceiling_m"] = centre - (
        tunnel_z if tunnel_z is not None else ztop)
    cover = {}
    for L in [float(s) for s in args.sizes.split(",")]:
        cover[f"{L:.1f}"] = {
            "below_m": centre - (tunnel_z if tunnel_z is not None else ztop) - L / 2,
            "above_m": surface - centre - L / 2,
            "ok_1m": bool(centre - (tunnel_z if tunnel_z is not None else ztop)
                          - L / 2 >= 1.0 and surface - centre - L / 2 >= 1.0),
        }
    out["cover"] = cover
    text = json.dumps(out, indent=2)
    print(text)
    if args.out:
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        with open(args.out, "w") as f:
            f.write(text + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())

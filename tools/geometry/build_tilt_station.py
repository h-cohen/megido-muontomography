#!/usr/bin/env python3
"""Write a tilted station from an existing (untilted) station directory.

E07 Phase A.  The tilt is a pure rigid transform of the detector: the envelope
and the 92 bars are rotated about the detector X axis by ``tilt_deg`` so the
normal (+Z) leans towards the detector +Y axis (``tilt_dir = +1``) or -Y
(-1).  The envelope centre is raised to ``floor + clearance + z_half(tilt)``
so the rotated box still clears the tunnel floor (E06 notes §1), which in the
station frame means translating the terrain and tunnel meshes down by
``z_half(tilt) - z_half(0)``: the floor keeps its world height and the
detector centre is the frame origin.

Inputs are the *committed* station products (``data/geometry/<pos>/``): the
cfg carries every detector number ``build_geometry.py`` wrote, and the meshes
are already in the station frame.  The raw LiDAR inputs are not needed, so a
tilted station can be produced without re-running the geometry pipeline.

The tool refuses to write anything unless the bars it rebuilds from the cfg
reproduce the station's own ``detector_bars.csv`` corners (<= 2 um), i.e. the
tilt is applied to a geometry that is consistent with the validated untilted
one.  At ``--tilt 0`` the output is the input, bit for bit (checked).

Usage:
    uv run python tools/geometry/build_tilt_station.py \
        --cfg configs/geometry/sw_stairs_15m_az61_full.cfg \
        --tilt 45 --tilt-dir 1 --out runs/E07_stations/sw_stairs_t45
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)

from build_geometry import (bar_corners, build_detector, det_rotation,  # noqa: E402
                           envelope_extent)

CORNER_TOL_M = 2e-6        # detector_bars.csv is written with %.6f
CFG_TOL_M = 1e-5


def read_cfg(path):
    """(ordered list of raw lines, {key: value}) of a sim cfg."""
    lines = open(path).read().splitlines()
    kv = {}
    for line in lines:
        k, sep, v = line.partition("=")
        if sep and not k.lstrip().startswith("#"):
            kv[k.strip()] = v.strip()
    return lines, kv


def read_bar_csv(path):
    """{(layer, bar): 6 world corners [m]} from detector_bars.csv."""
    out = {}
    for line in open(path):
        if line.startswith("#") or line.startswith("layer") or not line.strip():
            continue
        f = line.strip().split(",")
        if len(f) < 26:
            continue
        c = np.array([[float(f[8 + 3 * i]), float(f[9 + 3 * i]),
                       float(f[10 + 3 * i])] for i in range(6)])
        out[(int(f[0]), int(f[3]))] = c
    return out


def write_bar_csv(path, rows):
    hdr = ["layer", "asic", "dir", "bar", "apex_up", "cx", "cy", "cz"] + \
        [f"{a}{i}" for i in range(6) for a in "xyz"]
    with open(path, "w") as f:
        f.write("# bar corners in the simulation frame [m] (detector centre = "
                "0,0,0; X east, Y north, Z up)\n"
                "# corners 0-2: triangle at one end, 3-5: other end\n")
        f.write(",".join(hdr) + "\n")
        for r in rows:
            f.write(",".join(str(v) if isinstance(v, (str, int)) else f"{v:.6f}"
                             for v in r) + "\n")


def read_tmesh(path):
    raw = open(path, "rb").read()
    if raw[:7] != b"TMESH01" or raw[7:8] != b"\0":
        raise SystemExit(f"{path}: not a TMESH01 file")
    nv, nt = np.frombuffer(raw[8:24], dtype="<u8")
    off = 24
    V = np.frombuffer(raw[off:off + 24 * nv], dtype="<f8").reshape(nv, 3)
    T = np.frombuffer(raw[off + 24 * nv:off + 24 * nv + 12 * nt],
                      dtype="<i4").reshape(nt, 3)
    return V, T


def write_tmesh(path, V, T):
    with open(path, "wb") as f:
        f.write(b"TMESH01\0")
        f.write(np.array([len(V), len(T)], dtype="<u8").tobytes())
        f.write(np.ascontiguousarray(V, dtype="<f8").tobytes())
        f.write(np.ascontiguousarray(T, dtype="<i4").tobytes())


def params_from_cfg(kv):
    """The detector numbers of build_geometry.py, read back from the cfg."""
    nl = int(kv["det_n_layers"])
    par = {"width_of_bar": float(kv["det_bar_width"]) * 100.0,
           "height_of_bar": float(kv["det_bar_height"]) * 100.0,
           "length_of_bar": float(kv["det_bar_length"]) * 100.0,
           "number_of_bars": int(kv["det_n_bars"]),
           "number_of_layers": nl,
           "asic_to_layer": [int(s) for s in kv["det_asic_to_layer"].split()]}
    for k in range(nl):
        par[f"zlayer{k}"] = float(kv[f"det_layer_z_{k}"]) * 100.0
    return par


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cfg", required=True,
                    help="untilted station cfg (e.g. configs/geometry/"
                         "sw_stairs_15m_az61_full.cfg)")
    ap.add_argument("--tilt", type=float, required=True, help="tilt [deg]")
    ap.add_argument("--tilt-dir", type=int, default=1, choices=(1, -1),
                    help="+1: normal +Z leans towards the detector +Y axis")
    ap.add_argument("--out", required=True, help="output station directory")
    ap.add_argument("--no-mesh-copy", action="store_true",
                    help="only write detector_bars.csv + terrain.cfg (the mesh "
                         "keys then point at the source station)")
    args = ap.parse_args()

    if not (args.tilt >= 0.0 and args.tilt < 90.0):
        raise SystemExit("tilt must be in [0, 90) deg")
    src_cfg = os.path.abspath(args.cfg)
    src_dir = os.path.dirname(src_cfg)
    lines, kv = read_cfg(src_cfg)

    # ---- 1. rebuild the untilted bars from the cfg and check them -----------
    par = params_from_cfg(kv)
    bars, centre, half0 = build_detector(par, 0.0)
    # the cfg stores half = (hi - lo)/2 + margin, so the margin is recoverable
    hx = float(kv["det_envelope_half_x"])
    margin = hx - half0[0]
    bars, centre, half_chk = build_detector(par, margin)
    half = half_chk
    off = -centre
    for name, got, want in (("det_origin_offset_x", off[0],
                             float(kv["det_origin_offset_x"])),
                            ("det_origin_offset_y", off[1],
                             float(kv["det_origin_offset_y"])),
                            ("det_origin_offset_z", off[2],
                             float(kv["det_origin_offset_z"]))):
        if abs(got - want) > CFG_TOL_M:
            raise SystemExit(f"{name} = {want} in the cfg but {got} from the "
                             "bar construction (per-layer offsets?)")
    for name, got, want in (("det_envelope_half_x", half_chk[0], hx),
                            ("det_envelope_half_y", half_chk[1],
                             float(kv["det_envelope_half_y"])),
                            ("det_envelope_half_z", half_chk[2],
                             float(kv["det_envelope_half_z"]))):
        if abs(got - want) > CFG_TOL_M:
            raise SystemExit(f"{name} = {want} in the cfg but {got} rebuilt")

    az = float(kv["det_azimuth_y_deg"])
    bars_csv = os.path.join(src_dir, kv.get("det_bars_file",
                                            "detector_bars.csv"))
    ref = read_bar_csv(bars_csv)
    R0 = det_rotation(az)
    worst0 = 0.0
    for bar in bars:
        cw = (bar_corners(bar) / 100.0 + off) @ R0.T
        key = (bar["layer"], bar["bar"])
        if key not in ref:
            raise SystemExit(f"{bars_csv} has no row for bar {key}")
        d = np.abs(cw - ref[key]).max()
        worst0 = max(worst0, float(d))
    if worst0 > CORNER_TOL_M:
        raise SystemExit(f"the bars rebuilt from the cfg differ from "
                         f"{bars_csv} by {worst0*1e6:.2f} um (> {CORNER_TOL_M*1e6} "
                         f"um): refusing to tilt")

    # ---- 2. tilted rotation, raised centre, mesh shift ----------------------
    R1 = det_rotation(az, args.tilt, args.tilt_dir)
    _, z0 = envelope_extent(half, 0.0)
    _, z1 = envelope_extent(half, args.tilt)
    dz = z1 - z0

    out = os.path.abspath(args.out)
    os.makedirs(out, exist_ok=True)

    # ---- 3. detector_bars.csv (tilted corners, frame origin = new centre) ---
    rows = []
    for bar in bars:
        cw = (bar_corners(bar) / 100.0 + off) @ R1.T
        cen = cw.mean(0)
        rows.append([bar["layer"], bar["asic"], bar["dir"], bar["bar"],
                     int(bar["apex_up"]), *cen, *cw.ravel()])
    write_bar_csv(os.path.join(out, "detector_bars.csv"), rows)

    # ---- 4. meshes: the frame origin moves up by dz (floor unchanged) -------
    meshes = {}
    for key in ("mesh", "tunnel_mesh"):
        src = os.path.normpath(os.path.join(src_dir, kv[key]))
        name = os.path.basename(src)
        if args.no_mesh_copy:
            meshes[key] = os.path.relpath(src, out)
            continue
        V, T = read_tmesh(src)
        V = V - np.array([0.0, 0.0, dz])
        write_tmesh(os.path.join(out, name), V, T)
        meshes[key] = name

    # ---- 5. cfg ------------------------------------------------------------
    origin_z = float(kv.get("origin_z", 0.0)) + dz
    out_lines = []
    for line in lines:
        k, sep, _ = line.partition("=")
        key = k.strip()
        if sep and key == "mesh":
            out_lines.append(f"mesh = {meshes['mesh']}")
        elif sep and key == "tunnel_mesh":
            out_lines.append(f"tunnel_mesh = {meshes['tunnel_mesh']}")
        elif sep and key == "det_bars_file":
            out_lines.append("det_bars_file = detector_bars.csv")
        elif sep and key == "origin_z":
            out_lines.append(f"origin_z = {origin_z:.6f}")
        elif sep and key in ("det_azimuth_y_deg", "det_tilt_deg",
                             "det_tilt_dir"):
            continue                     # rewritten below
        else:
            out_lines.append(line)
    out_lines += ["",
                  "# ---- E07 Phase A tilt (build_tilt_station.py) ----",
                  f"det_azimuth_y_deg = {az:g}",
                  f"det_tilt_deg = {args.tilt:g}",
                  f"det_tilt_dir = {int(args.tilt_dir)}"]
    cfg_out = os.path.join(out, "terrain.cfg")
    with open(cfg_out, "w") as f:
        f.write("\n".join(out_lines) + "\n")

    # ---- 6. a tilt of 0 must reproduce the input CSV bit for bit ----------
    back = read_bar_csv(os.path.join(out, "detector_bars.csv"))
    worst_round = 0.0
    if args.tilt == 0.0:
        for key in ref:
            worst_round = max(worst_round,
                              float(np.abs(ref[key] - back[key]).max()))
    same_text = (open(os.path.join(out, "detector_bars.csv")).read()
                 == open(bars_csv).read()) if args.tilt == 0.0 else None
    if args.tilt == 0.0 and not same_text:
        raise SystemExit("tilt 0 does not reproduce detector_bars.csv exactly")

    info = {
        "source_cfg": os.path.relpath(src_cfg, ROOT),
        "source_bars": os.path.relpath(bars_csv, ROOT),
        "out_dir": os.path.relpath(out, ROOT),
        "tilt_deg": args.tilt, "tilt_dir": int(args.tilt_dir),
        "azimuth_y_deg": az,
        "envelope_z_half_m": [z0, z1], "centre_raise_dz_m": dz,
        "origin_z_m": origin_z,
        "bars_rebuilt_vs_csv_max_m": worst0,
        "bar_corner_roundtrip_max_m": (worst_round if args.tilt == 0.0 else None),
        "tilt0_bit_identical_csv": same_text,
        "criterion": "the tilt is applied to a detector whose untilted bars "
                     "reproduce the station's own detector_bars.csv "
                     f"(<= {CORNER_TOL_M*1e6:.0f} um)",
    }
    with open(os.path.join(out, "station.json"), "w") as f:
        json.dump(info, f, indent=2)
        f.write("\n")
    print(json.dumps(info, indent=2))
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

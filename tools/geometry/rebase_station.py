#!/usr/bin/env python3
"""Exact rigid rebase of the committed station geometry to a new position.

E07 Phase B gate (review E07_r1 issue 1).  The raw LiDAR inputs are not in the
repository, so a station at another tunnel position cannot be rebuilt by
``build_geometry.py``.  It does not need to be: the terrain and tunnel meshes
are one and the same pair of closed surfaces, only expressed in a frame whose
origin is the detector envelope centre.  Moving that origin is a pure
translation of the vertices by ``-shift``; the 92 bars are rebuilt at the
target azimuth/tilt with ``build_geometry.build_detector`` +
``build_geometry.det_rotation`` (the E07 Phase A convention, shared with the
simulation and the analysis).

What this tool adds over ``build_tilt_station.py`` is the *gate*: the rebase is
only accepted when ray-traced rock path lengths through the **written** rebased
meshes, cast from the new origin, equal those through the **original** meshes,
cast from the old origin + shift, for a fan of rays (default tolerance
1e-6 m).  That is the tilt-0 bit-identity analogue for a translation and it is
the evidence E07_r1 issue 1 asked for (the transform was "asserted, not
verified").  A 1 mm error in the shift fails the gate (tests/test_e07_r1.py).

Outputs (per station):
    <out>/terrain.tmesh, tunnel.tmesh    translated meshes
    <out>/detector_bars.csv             92 bars at the target az/tilt
    <out>/terrain.cfg                   sim cfg: origin_* = new frame origin
    <out>/station.json                  shift, origins, gate result, sha256
    <json>                              the same record (default
                                        runs/E07_rebase/<station>.json)

Usage:
    uv run python tools/geometry/rebase_station.py \
        --station-cfg experiments/configs/E07_T00_along_t45p.json \
        --out runs/E07_stations/T00_along_t45p
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "tools"))

from build_geometry import (bar_corners, build_detector, det_rotation,  # noqa: E402
                            envelope_extent)
from build_tilt_station import (read_bar_csv, read_cfg, read_tmesh,  # noqa: E402
                                write_bar_csv, write_tmesh,
                                params_from_cfg)

SOURCE_DEFAULT = "data/geometry/sw_stairs_15m_az61"
SOURCE_CFG_DEFAULT = "configs/geometry/sw_stairs_15m_az61_full.cfg"
CORNER_TOL_M = 2e-6            # detector_bars.csv is written with %.6f
CFG_TOL_M = 1e-5
GATE_TOL_M = 1e-6              # rebased-vs-original path-length identity


# --------------------------------------------------------------- utilities

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_cfg_kv(path):
    _, kv = read_cfg(path)
    return kv


def resolve(cfg_path, value):
    p = str(value)
    if os.path.isabs(p):
        return p
    return os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(cfg_path)), p))


def rock_length(terrain, tunnel, origins, dirs, tmax=400.0):
    """Rock path [m] = inside(terrain) - inside(tunnel), exact triangles."""
    lt = terrain.inside_length(origins, dirs, tmax, starts_inside=True)
    tt = tunnel.inside_length(origins, dirs, tmax, starts_inside=True)
    return np.maximum(lt - tt, 0.0)


def fan_dirs(step_deg=3.0, theta_max_deg=81.0, n_random=500, seed=20261206):
    """A fan of upward rays: the survey 3 deg sky grid + a random control."""
    th_e = np.arange(0.0, theta_max_deg + 1e-9, step_deg)
    ph_e = np.arange(0.0, 360.0 + 1e-9, step_deg)
    th_c = np.radians(0.5 * (th_e[:-1] + th_e[1:]))
    ph_c = np.radians(0.5 * (ph_e[:-1] + ph_e[1:]))
    T, P = np.meshgrid(th_c, ph_c, indexing="ij")
    grid = np.stack([np.sin(T) * np.sin(P), np.sin(T) * np.cos(P), np.cos(T)],
                    axis=-1).reshape(-1, 3)
    rng = np.random.default_rng(seed)
    z = rng.uniform(0.0, math.cos(math.radians(theta_max_deg)), n_random)
    a = rng.uniform(0.0, 2.0 * math.pi, n_random)
    r = np.sqrt(np.maximum(1.0 - z * z, 0.0))
    rnd = np.stack([r * np.sin(a), r * np.cos(a), z], axis=-1)
    return np.vstack([grid, rnd]), grid.shape[0]


def identity_gate(terrain, tunnel, shift, out_dir, dirs, tol=GATE_TOL_M,
                  tmax=400.0):
    """Rebased-vs-original path-length identity over a ray fan.

    The original meshes are cast from ``shift`` (the new origin expressed in
    the source frame); the rebased meshes are read back from disk and cast
    from their own origin (0, 0, 0).  A correct rigid rebase makes the two
    identical per ray up to float64 rounding.
    """
    from survey.mesh import Mesh
    t_out = Mesh(*read_tmesh(os.path.join(out_dir, "terrain.tmesh")))
    u_out = Mesh(*read_tmesh(os.path.join(out_dir, "tunnel.tmesh")))
    n = len(dirs)
    o_src = np.broadcast_to(np.asarray(shift, float), dirs.shape)
    o_out = np.zeros_like(dirs)
    L_src = rock_length(terrain, tunnel, o_src, dirs, tmax)
    L_out = rock_length(t_out, u_out, o_out, dirs, tmax)
    d = L_out - L_src
    ad = np.abs(d)
    return {
        "n_rays": int(n),
        "max_abs_dL_m": float(ad.max()),
        "p99_abs_dL_m": float(np.percentile(ad, 99)),
        "tol_m": float(tol),
        "pass": bool(ad.max() <= tol),
        "path_range_m": [float(L_src.min()), float(L_src.max())],
        "n_rays_with_rock": int(np.sum(L_src > 1e-6)),
    }


# ------------------------------------------------------------------ rebase

def rebase(station_cfg, out_dir, source=SOURCE_DEFAULT,
           source_cfg=SOURCE_CFG_DEFAULT, tol=GATE_TOL_M, step_deg=3.0,
           write=True, quiet=False):
    """Build one station by rigid rebase and check the identity gate.

    ``station_cfg`` is the E07 position config (``experiments/configs/
    E07_<station>.json``): the detector's ITM position, azimuth and tilt, plus
    the ``e07.rebase_from_committed`` block with the shift and the new frame
    origin.  The shift is recomputed here from the source cfg origin and the
    target ITM position and cross-checked against the config; the config's
    numbers are never trusted blindly.
    """
    target = json.load(open(station_cfg))
    det = target["detector"]
    reb = (target.get("e07") or {}).get("rebase_from_committed") or {}
    src_dir = os.path.abspath(reb.get("source") or source)
    src_cfg = os.path.abspath(reb.get("source_cfg") or source_cfg)
    if not os.path.exists(src_cfg):
        raise SystemExit(f"{src_cfg}: source cfg not found")

    lines, kv = read_cfg(src_cfg)
    if float(kv.get("det_tilt_deg", 0.0)) != 0.0:
        raise SystemExit(f"{src_cfg}: the source station is already tilted; "
                         "chain the tilt into the target instead")
    origin = np.array([float(kv["origin_x"]), float(kv["origin_y"]),
                       float(kv["origin_z"])])

    az = float(det["azimuth_y_deg"])
    tilt = float(det.get("tilt_deg", 0.0))
    tilt_dir = int(det.get("tilt_dir", 1))

    par = params_from_cfg(kv)
    margin = float(kv["det_envelope_half_x"]) - build_detector(par, 0.0)[2][0]
    bars, centre, half = build_detector(par, margin)
    off = -centre
    # the source bars must reproduce the committed CSV before anything is
    # transformed (the same 2 um guard as build_tilt_station.py)
    src_bars = read_bar_csv(resolve(src_cfg, kv.get("det_bars_file",
                                                    "detector_bars.csv")))
    R0 = det_rotation(float(kv["det_azimuth_y_deg"]))
    worst0 = 0.0
    for bar in bars:
        cw = (bar_corners(bar) / 100.0 + off) @ R0.T
        worst0 = max(worst0, float(np.abs(cw - src_bars[(bar["layer"],
                                                        bar["bar"])]).max()))
    if worst0 > CORNER_TOL_M:
        raise SystemExit(
            f"the source bars rebuilt from {src_cfg} differ from "
            f"{src_dir}/detector_bars.csv by {worst0 * 1e6:.2f} um "
            f"(> {CORNER_TOL_M * 1e6:.0f} um): refusing to rebase")

    # ---- the shift: target envelope centre - source envelope centre -----
    # The config stores the *envelope-centre* shift (E06 centre_local_m plus
    # the tilt raise: the envelope centre is z_half(tilt) - z_half(0) higher
    # than the untilted one so the tunnel floor keeps its world height).
    z_raise = envelope_extent(half, tilt)[1] - envelope_extent(half, 0.0)[1]
    shift_local = reb.get("shift_local_m")
    if shift_local is None:
        raise SystemExit(f"{station_cfg}: e07.rebase_from_committed."
                         "shift_local_m is required")
    new_origin = np.array([float(det["position"][0]),
                           float(det["position"][1]),
                           origin[2] + float(shift_local[2])])
    shift = new_origin - origin
    centre_local = None
    for k in ("centre_local_m", "centre_local"):
        if reb.get(k) is not None:
            centre_local = np.asarray(reb[k], float)
    want_shift = np.asarray(shift_local, float)
    if np.abs(want_shift - shift).max() > 1e-6:
        raise SystemExit(
            f"{station_cfg}: shift_local_m {shift_local} is inconsistent with "
            f"the ITM position (shift {shift.tolist()})")
    if centre_local is not None:
        expect = np.array([centre_local[0], centre_local[1],
                           centre_local[2] + z_raise])
        if np.abs(expect - shift).max() > 1e-6:
            raise SystemExit(
                f"{station_cfg}: shift_local_m {shift_local} != E06 centre "
                f"{centre_local.tolist()} + tilt raise {z_raise:.6f} m")

    # cross-check against the config's own numbers (they are derived from the
    # E06 raster and must agree with this recomputation)
    want = reb.get("new_frame_origin_itm_m")
    if want is not None:
        dwant = np.abs(np.asarray(want, float) - new_origin).max()
        if dwant > 1e-6:
            raise SystemExit(
                f"{station_cfg}: the config's new_frame_origin_itm_m {want} "
                f"disagrees with the recomputed {new_origin.tolist()} by "
                f"{dwant:.3e} m")
    wshift = reb.get("shift_local_m")
    if wshift is not None:
        dsh = np.abs(np.asarray(wshift, float) - shift).max()
        if dsh > 1e-6:
            raise SystemExit(
                f"{station_cfg}: shift_local_m {wshift} disagrees with the "
                f"exact shift {shift.tolist()} by {dsh:.3e} m")

    # ---- write the station ------------------------------------------------
    out_dir = os.path.abspath(out_dir)
    os.makedirs(out_dir, exist_ok=True)
    if write:
        rows = []
        R = det_rotation(az, tilt, tilt_dir)
        for bar in bars:
            cw = (bar_corners(bar) / 100.0 + off) @ R.T
            cen = cw.mean(0)
            rows.append([bar["layer"], bar["asic"], bar["dir"], bar["bar"],
                         int(bar["apex_up"]), *cen, *cw.ravel()])
        write_bar_csv(os.path.join(out_dir, "detector_bars.csv"), rows)

        meshes = {}
        for key in ("mesh", "tunnel_mesh"):
            src = resolve(src_cfg, kv[key])
            name = os.path.basename(src)
            V, T = read_tmesh(src)
            write_tmesh(os.path.join(out_dir, name), V - shift, T)
            meshes[key] = name

        out_lines = []
        for line in lines:
            k, sep, _ = line.partition("=")
            key = k.strip()
            if sep and key in ("mesh", "tunnel_mesh"):
                out_lines.append(f"{key} = {meshes[key]}")
            elif sep and key == "det_bars_file":
                out_lines.append("det_bars_file = detector_bars.csv")
            elif sep and key in ("origin_x", "origin_y", "origin_z"):
                out_lines.append(f"{key} = {new_origin[{'origin_x': 0,
                                                        'origin_y': 1,
                                                        'origin_z': 2}[key]]:.6f}")
            elif sep and key in ("det_azimuth_y_deg", "det_tilt_deg",
                                 "det_tilt_dir"):
                continue
            else:
                out_lines.append(line)
        out_lines += ["",
                      "# ---- E07 Phase B rigid rebase (tools/geometry/"
                      "rebase_station.py) ----",
                      f"det_azimuth_y_deg = {az:g}",
                      f"det_tilt_deg = {tilt:g}",
                      f"det_tilt_dir = {tilt_dir:d}"]
        with open(os.path.join(out_dir, "terrain.cfg"), "w") as f:
            f.write("\n".join(out_lines) + "\n")

    # ---- the gate: same surfaces, same rays ------------------------------
    from survey.mesh import Mesh
    terrain = Mesh(*read_tmesh(resolve(src_cfg, kv["mesh"])))
    tunnel = Mesh(*read_tmesh(resolve(src_cfg, kv["tunnel_mesh"])))
    dirs, n_grid = fan_dirs(step_deg=step_deg)
    gate = identity_gate(terrain, tunnel, shift, out_dir, dirs, tol=tol)
    gate["n_grid_rays"] = int(n_grid)
    gate["n_random_rays"] = int(len(dirs) - n_grid)

    info = {
        "station_cfg": os.path.relpath(os.path.abspath(station_cfg), ROOT),
        "source": os.path.relpath(src_dir, ROOT),
        "source_cfg": os.path.relpath(src_cfg, ROOT),
        "out_dir": os.path.relpath(out_dir, ROOT),
        "station_id": (target.get("e07") or {}).get("station_id"),
        # Task 42: original/new position + shift of a re-sited station, so the
        # change is carried by station.json and runs/E07_rebase/<s>.json.
        "position_change": (target.get("e07") or {}).get("position_change"),
        "itm_position_m": [float(det["position"][0]), float(det["position"][1])],
        "azimuth_y_deg": az, "tilt_deg": tilt, "tilt_dir": tilt_dir,
        "source_origin_itm_m": origin.tolist(),
        "new_frame_origin_itm_m": new_origin.tolist(),
        "shift_m": shift.tolist(),
        "tilt_centre_raise_m": z_raise,
        "bars_rebuilt_vs_source_csv_max_m": worst0,
        "bars_recompute_after_write": None,
        "identity_gate": gate,
        "pass": bool(gate["pass"]),
        "criterion": ("rebased meshes, cast from origin 0, equal the source "
                      "meshes cast from origin shift: per-ray path length "
                      f"|dL| <= {tol:g} m"),
    }
    if write:
        out_bars = read_bar_csv(os.path.join(out_dir, "detector_bars.csv"))
        R = det_rotation(az, tilt, tilt_dir)
        worst1 = 0.0
        for bar in bars:
            cw = (bar_corners(bar) / 100.0 + off) @ R.T
            worst1 = max(worst1, float(np.abs(
                cw - out_bars[(bar["layer"], bar["bar"])]).max()))
        info["bars_recompute_after_write"] = worst1
        info["sha256"] = {
            n: sha256(os.path.join(out_dir, n))
            for n in ("terrain.tmesh", "tunnel.tmesh", "detector_bars.csv",
                      "terrain.cfg")}
        with open(os.path.join(out_dir, "station.json"), "w") as f:
            json.dump(info, f, indent=2)
            f.write("\n")
    if not quiet:
        g = gate
        print(f"{info['station_id']}: shift {np.round(shift, 3).tolist()} m, "
              f"origin {np.round(new_origin, 3).tolist()}; gate "
              f"{g['n_rays']} rays, max|dL| {g['max_abs_dL_m']:.3e} m "
              f"(tol {tol:g}) -> {'PASS' if g['pass'] else 'FAIL'}")
    return info


# -------------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--station-cfg", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--source", default=SOURCE_DEFAULT)
    ap.add_argument("--source-cfg", default=SOURCE_CFG_DEFAULT)
    ap.add_argument("--tol", type=float, default=GATE_TOL_M)
    ap.add_argument("--fan-deg", type=float, default=3.0)
    ap.add_argument("--json", default=None,
                    help="record path (default runs/E07_rebase/<station>.json)")
    args = ap.parse_args()

    info = rebase(args.station_cfg, args.out, source=args.source,
                  source_cfg=args.source_cfg, tol=args.tol,
                  step_deg=args.fan_deg)
    rec = args.json or os.path.join(
        ROOT, "runs/E07_rebase",
        f"{info['station_id'] or os.path.basename(args.out)}.json")
    os.makedirs(os.path.dirname(os.path.abspath(rec)), exist_ok=True)
    with open(rec, "w") as f:
        json.dump(info, f, indent=2)
        f.write("\n")
    print(f"wrote {os.path.relpath(os.path.abspath(rec), ROOT)}")
    return 0 if info["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())

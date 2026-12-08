#!/usr/bin/env python3
"""Automatic -L chord check for the E02 void, over a fan of rays (r1 #6).

Runs g4check twice on the same config, once with the void and once with
`void_shape = none`, for the same fan of rays through the void.  For every
ray it checks

    rock(no void) - rock(void) = void_m(navigator) = analytic box chord

so the statement "the rock along the ray is reduced by exactly the void
chord" is verified over the whole fan (the vertical ray gives exactly L),
not on one hand-picked ray.

The fan itself is generated and checked against the analytic box chord by
g4check (`rays_void_fan.csv`); this script adds the independent no-void
comparison.  Outputs go under `runs/E02_g4check` by default.

Usage:
    source scripts/g4env.sh
    uv run python tools/geometry/g4check/check_void_chord.py \
        --cfg experiments/configs/E02_geom_void.cfg \
        -o runs/E02_g4check/void_chord.json
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))


def read_rows(path):
    rows = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            try:
                th = float(r["theta_deg"])
                ph = float(r["phi_deg"])
            except (KeyError, ValueError):
                continue
            rows[(round(th, 9), round(ph, 9))] = {
                "rock_m": float(r["rock_m"]),
                "tunnel_m": float(r["tunnel_m"]),
                "void_m": float(r.get("void_m", 0.0)),
            }
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cfg", default=os.path.join(
        ROOT, "experiments/configs/E02_geom_void.cfg"))
    ap.add_argument("--g4check", default=os.path.join(
        ROOT, "build/g4check/g4check"))
    ap.add_argument("-o", "--out", default=os.path.join(
        ROOT, "runs/E02_g4check/void_chord.json"))
    ap.add_argument("--tol-m", type=float, default=1e-3)
    args = ap.parse_args()

    outdir = os.path.dirname(os.path.abspath(args.out))
    os.makedirs(outdir, exist_ok=True)
    with open(args.cfg) as f:
        text = f.read()
    if "void_shape" not in text or ("void_size_m" not in text
                                    and "void_size_xyz_m" not in text):
        raise SystemExit(f"{args.cfg} has no void configuration")
    L = None
    for line in text.splitlines():
        k, _, v = line.partition("=")
        if k.strip() == "void_size_m":
            L = float(v.strip())
    size = [L, L, L] if L is not None else None
    for line in text.splitlines():           # E03: non-cubic boxes
        k, _, v = line.partition("=")
        if k.strip() == "void_size_xyz_m":
            size = [float(s) for s in v.split()]
    if size is None:
        raise SystemExit("cannot read void_size_m / void_size_xyz_m")

    # 1. g4check with the void: writes rays_void.csv + rays_void_fan.csv
    run_void = os.path.join(outdir, "with_void")
    os.makedirs(run_void, exist_ok=True)
    subprocess.run([args.g4check, os.path.abspath(args.cfg),
                    os.path.join(run_void, "rays_void.csv")], cwd=run_void,
                   check=True)
    fan_csv = os.path.join(run_void, "rays_void_fan.csv")

    # 2. the same fan in the identical geometry without the void
    novoid_cfg = os.path.join(outdir, "no_void.cfg")
    lines = []
    for line in text.splitlines():
        if line.split("=")[0].strip() == "void_shape":
            lines.append("void_shape = none")
        else:
            lines.append(line)
    with open(novoid_cfg, "w") as f:
        f.write("\n".join(lines) + "\n")
    # the cfg's file paths are relative to the cfg's own directory (Config::
    # Resolve), so the no-void copy must live at the same depth or its mesh
    # paths break: check before running
    for line in lines:
        k, _, v = line.partition("=")
        if k.strip() in ("mesh", "tunnel_mesh", "det_bars_file"):
            p = os.path.normpath(os.path.join(os.path.dirname(
                os.path.abspath(novoid_cfg)), v.strip()))
            if not os.path.exists(p):
                raise SystemExit(
                    f"{novoid_cfg}: {k.strip()} = {v.strip()} does not resolve "
                    f"to {p}; put the output at the same directory depth as "
                    "the cfg (runs/<EXP>/...) or use absolute paths")
    run_novoid = os.path.join(outdir, "no_void")
    os.makedirs(run_novoid, exist_ok=True)
    rays = os.path.join(run_novoid, "rays.csv")
    subprocess.run([args.g4check, novoid_cfg, rays, "--rays-in", fan_csv,
                    "--no-void-fan"], cwd=run_novoid, check=True)
    novoid_rows = read_rows(rays)

    # 3. compare over the fan: reduction = navigator void chord = analytic
    with open(fan_csv, newline="") as f:
        fan = list(csv.DictReader(f))
    deltas, reductions, check_rows = [], [], []
    vertical = None
    for r in fan:
        key = (round(float(r["theta_deg"]), 9), round(float(r["phi_deg"]), 9))
        if key not in novoid_rows:
            continue
        rock_v = float(r["rock_m"])
        rock_n = novoid_rows[key]["rock_m"]
        vd = float(r["void_m"])
        ana = float(r["chord_expected_m"])
        red = rock_n - rock_v
        deltas.append(abs(red - ana))
        reductions.append(red)
        check_rows.append({"theta_deg": key[0], "phi_deg": key[1],
                           "rock_no_void_m": rock_n, "rock_void_m": rock_v,
                           "reduction_m": red, "navigator_void_m": vd,
                           "analytic_chord_m": ana})
        if key[0] < 1e-6:
            vertical = {"theta_deg": key[0], "reduction_m": red,
                        "void_m": vd, "analytic_m": ana, "size_m": size}
    if not deltas:
        raise SystemExit("no fan ray could be compared")
    maxd = max(deltas)
    ok = bool(maxd <= args.tol_m)
    res = {"cfg": os.path.relpath(args.cfg, ROOT),
           "size_m": size, "n_fan_rays": len(deltas),
           "max_abs_reduction_minus_analytic_m": maxd,
           "tol_m": args.tol_m, "pass": ok,
           "vertical": vertical,
           "reduction_range_m": [min(reductions), max(reductions)],
           "criterion": "rock(no void) - rock(void) == analytic box chord "
                        "for every fan ray (E03: non-cubic and rotated boxes included)",
           "rows": check_rows}
    with open(args.out, "w") as f:
        json.dump(res, f, indent=2)
        f.write("\n")
    print(json.dumps({k: res[k] for k in
                      ("n_fan_rays", "max_abs_reduction_minus_analytic_m",
                       "pass", "vertical")}, indent=2))
    print("wrote", os.path.relpath(args.out, ROOT))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

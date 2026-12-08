#!/usr/bin/env python3
"""
run_position.py - whole chain for one detector position in the tunnel.

Each position is a JSON file configs/positions/<name>.json (detector position
and azimuth, any other key of build_geometry.DEFAULTS); the geometry products
go to data/geometry/<name>/ (gitignored data store, see DATA.md) and the run
outputs to runs/geometry/<name>/. The LiDAR caches in runs/geometry/work/ are
shared.

    # new position: E N in ITM metres, bearing of the detector +Y axis
    uv run python tools/geometry/run_position.py shaft_10m --create 217430 721150 61 \\
        --where "10 m from the shaft stairs"
    # geometry, Geant4 checks, pictures, 200k-muon run, PDF report
    uv run python tools/geometry/run_position.py shaft_10m
    uv run python tools/geometry/run_position.py shaft_10m --skip sim --events 50000

Steps: geometry (build_geometry.py) -> check (g4check overlaps and rays)
-> pictures (g4check/pictures.mac) -> sim (sim/megiddo_sim) -> report.
Geant4 comes from scripts/g4env.sh; build the binaries first (see README.md).
"""

import argparse
import json
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
PY = sys.executable
G4SH = os.environ.get("G4SH", os.path.join(ROOT, "scripts", "g4env.sh"))
G4CHECK = os.path.join(ROOT, "build", "g4check", "g4check")
SIM = os.path.join(ROOT, "build", "sim", "megiddo_sim")
CONFIGS = os.path.join(ROOT, "configs", "positions")
GEOM = os.path.join(ROOT, "data", "geometry")
STEPS = ["geometry", "check", "pictures", "sim", "report"]

# picture view targets in ITM (see g4check/pictures.mac)
TELL = (217510.0, 721187.0)
TUNNEL_MID = (217411.0, 721140.0, 140.0)
TUNNEL_VIEW = (217410.0, 721143.0, 133.0)


def run(cmd, cwd, log=None, g4=False):
    print(f"  $ {cmd}" + (f"  > {os.path.relpath(log, cwd)}" if log else ""), flush=True)
    if g4:
        cmd = f'source "{G4SH}" >/dev/null 2>&1; {cmd}'
    out = open(log, "w") if log else None
    r = subprocess.run(["bash", "-c", cmd], cwd=cwd, stdout=out,
                       stderr=subprocess.STDOUT if out else None)
    if r.returncode:
        sys.exit(f"failed ({r.returncode}): {cmd}" + (f", see {log}" if log else ""))


def read_cfg(path):
    kv = {}
    for line in open(path):
        line = line.split("#", 1)[0]
        if "=" in line:
            k, v = (s.strip() for s in line.split("=", 1))
            kv[k] = v
    return kv


def create(name, e, n, az, where):
    path = os.path.join(CONFIGS, name + ".json")
    if os.path.exists(path):
        sys.exit(f"{path} exists already")
    os.makedirs(CONFIGS, exist_ok=True)
    cfg = {
        "_comment": "Detector position for build_geometry.py / run_position.py. Paths are "
                    "relative to this file; outputs go to data/geometry/<name>. Any key of "
                    "DEFAULTS in build_geometry.py can be set here.",
        "rock_material": "limestone",
        "rock_density": 2.3,
        "detector": {
            "_comment": "position = [E, N] in ITM metres (snapped to the tunnel floor), or null "
                        "for the deepest spot of the tunnel floor; azimuth_y_deg = bearing of "
                        "the detector +Y axis, clockwise from north",
            "position": [e, n],
            "azimuth_y_deg": az,
            "_where": where,
        },
    }
    with open(path, "w") as f:
        json.dump(cfg, f, indent=2)
        f.write("\n")
    print(f"wrote {path}")


def pictures(pos, tcfg):
    det = [float(tcfg[k]) for k in ("origin_x", "origin_y", "origin_z")]
    a = math.radians(float(tcfg["det_azimuth_y_deg"]))
    alias = {
        "tell_x": TELL[0] - det[0], "tell_y": TELL[1] - det[1],
        "tun_x": TUNNEL_MID[0] - det[0], "tun_y": TUNNEL_MID[1] - det[1],
        "tun_z": TUNNEL_MID[2] - det[2],
        "sec_x": TUNNEL_VIEW[0] - det[0], "sec_y": TUNNEL_VIEW[1] - det[1],
        "sec_z": TUNNEL_VIEW[2] - det[2],
        "ax_e": math.sin(a), "ax_n": math.cos(a),
    }
    pdir = os.path.join(pos, "g4_pictures")
    os.makedirs(pdir, exist_ok=True)
    mac = os.path.join(pdir, "pictures_run.mac")
    with open(mac, "w") as f:
        f.write("# written by run_position.py\n")
        for k, v in alias.items():
            f.write(f"/control/alias {k} {v:.4f}\n")
        f.write(f"/control/execute {os.path.join(HERE, 'g4check', 'pictures.mac')}\n")
    run(f'"{G4CHECK}" "{os.path.join(pos, "terrain.cfg")}" --macro "{mac}"', ROOT,
        os.path.join(pdir, "pictures.log"), g4=True)


def sim(pos, events, threads):
    sdir = os.path.join(pos, "sim")
    os.makedirs(sdir, exist_ok=True)
    with open(os.path.join(ROOT, "sim", "macros", "production.mac")) as f:
        mac = f.read()
    with open(os.path.join(sdir, "run.mac"), "w") as f:
        f.write(mac.replace("/run/beamOn 200000", f"/run/beamOn {events}"))
    run(f'"{SIM}" "{os.path.join(pos, "terrain.cfg")}" "{os.path.join(sdir, "run.mac")}" '
        f'-t {threads} --out "{os.path.join(sdir, "megiddo_rock.root")}"', ROOT,
        os.path.join(sdir, "sim.log"), g4=True)
    print(open(os.path.join(sdir, "megiddo_rock.root.summary.txt")).read())


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("position", help="position name, e.g. sw_stairs_15m_az61 "
                                     "(configs/positions/<name>.json)")
    ap.add_argument("--create", nargs=3, type=float, metavar=("E", "N", "AZ"),
                    help="write a new configs/positions/<name>.json and stop")
    ap.add_argument("--where", default="", help="description stored with --create")
    ap.add_argument("--only", nargs="*", choices=STEPS, help="run only these steps")
    ap.add_argument("--skip", nargs="*", default=[], choices=STEPS, help="skip these steps")
    ap.add_argument("--events", type=int, default=200000, help="muons for the sim step")
    ap.add_argument("-t", "--threads", type=int, default=8)
    args = ap.parse_args()

    name = os.path.basename(os.path.abspath(args.position))
    if args.create:
        create(name, *args.create, args.where)
        return
    conf = os.path.join(CONFIGS, name + ".json")
    if not os.path.exists(conf):
        sys.exit(f"no {conf} (make one with --create E N AZ)")
    pos = os.path.join(GEOM, name)
    os.makedirs(pos, exist_ok=True)
    steps = [s for s in (args.only or STEPS) if s not in args.skip]

    for s in steps:
        print(f"[{name}] {s}", flush=True)
        if s == "geometry":
            run(f'"{PY}" "{os.path.join(HERE, "build_geometry.py")}" --config "{conf}"',
                ROOT)
        elif s == "check":
            log = os.path.join(pos, "g4check.log")
            run(f'"{G4CHECK}" "{os.path.join(pos, "terrain.cfg")}" '
                f'"{os.path.join(pos, "rays_g4.csv")}"', ROOT, log, g4=True)
            txt = open(log).read()
            bad = txt.count("Overlap is detected")
            print(f"  overlaps: {txt.count('OK!')} OK, {bad} detected")
            if bad:
                sys.exit("overlaps detected, see " + log)
        elif s == "pictures":
            pictures(pos, read_cfg(os.path.join(pos, "terrain.cfg")))
        elif s == "sim":
            sim(pos, args.events, args.threads)
        elif s == "report":
            run(f'"{PY}" "{os.path.join(HERE, "make_report.py")}" "{pos}"', ROOT)


if __name__ == "__main__":
    main()

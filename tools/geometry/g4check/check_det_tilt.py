#!/usr/bin/env python3
"""E07 Phase A: g4check the tilted stations (overlaps, corner fan, chord fan).

For every tilted station directory written by
``tools/geometry/build_tilt_station.py`` this runs g4check three times and
collects the evidence required by ``experiments/specs/E07_multistation.md``
(Phase A) and E06 notes §6:

1. **overlaps** - every "Checking overlaps for volume ... OK!" line must be
   OK (a tilted envelope that intersects the floor, a bar or the tunnel shows
   up here);
2. **corner fan** - g4check probes the world corners of all 92 placed bars
   with the navigator against ``detector_bars.csv`` (1 mm in/out probes) and
   compares the parametric corners with the CSV (that pins the azimuth +
   tilt rotation sign and its composition on a non-symmetric object);
3. **chord fan** - the E03 ``check_void_chord.py`` fan: a 2 m air cube on the
   vertical through the (tilted) detector, rock(no void) - rock(void) equal to
   the analytic box chord for every fan ray.

Usage:
    source scripts/g4env.sh
    uv run python tools/geometry/g4check/check_det_tilt.py \
        --station t30=runs/E07_stations/sw_stairs_t30/terrain.cfg \
        --station t45=runs/E07_stations/sw_stairs_t45/terrain.cfg \
        -o runs/E07_g4check/det_tilt.json
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))

CORNER_RE = re.compile(
    r"detector corners vs detector_bars\.csv: max deviation = ([0-9.eE+-]+) um")
FAN_RE = re.compile(
    r"detector corner fan: (\d+)/(\d+) inside probes locate their bar, "
    r"(\d+) outside probes locate it")
TILT_RE = re.compile(r"Detector tilt: ([0-9.eE+-]+) deg towards ([+-]Y)")
OVERLAP_RE = re.compile(r"Checking overlaps for volume (\S+)")


def run_g4check(g4check, cfg, outdir, log_name="g4check.log"):
    os.makedirs(outdir, exist_ok=True)
    log = os.path.join(outdir, log_name)
    with open(log, "w") as f:
        rc = subprocess.call([os.path.abspath(g4check), os.path.abspath(cfg),
                              os.path.join(outdir, "rays.csv"),
                              "--no-void-fan"], cwd=outdir, stdout=f,
                             stderr=subprocess.STDOUT)
    return rc, open(log).read()


def check_overlaps(text):
    lines = [ln for ln in text.splitlines() if "Checking overlaps" in ln]
    bad = [ln for ln in lines if not ln.rstrip().endswith("OK!")]
    detected = text.count("Overlap is detected")
    return {"n_checks": len(lines), "n_bad": len(bad),
            "n_overlap_detected": detected,
            "bad_lines": bad[:5], "pass": bool(lines) and not bad
            and detected == 0}


def survey_fit(cfg_path):
    """Navigator-free fit check: are the bar corners inside the tunnel air?

    The g4check overlap report names the *envelope* box; the bars are what
    matters.  This counts, with the same exact-triangle tracer the survey
    uses, how many of the 552 bar corners lie outside the tunnel solid, and
    how deep (distance to the surface along 26 directions).  A positive count
    is a physical interference at the modelled floor, not a rounding issue.
    """
    sys.path.insert(0, os.path.join(ROOT, "tools"))
    sys.path.insert(0, os.path.join(ROOT, "tools", "geometry"))
    import numpy as np
    from survey.mesh import Mesh, read_cfg, read_tmesh, resolve_path
    from build_tilt_station import read_bar_csv
    cfg = read_cfg(cfg_path)
    tun = Mesh(*read_tmesh(resolve_path(cfg, "tunnel_mesh", cfg_path)))
    csv = cfg.get("det_bars_file", "detector_bars.csv")
    bars = read_bar_csv(resolve_path(cfg, "det_bars_file", cfg_path)
                        if csv else os.path.join(os.path.dirname(cfg_path), csv))
    P = np.vstack([c for c in bars.values()])
    o = P
    d = np.tile([0.0, 0.0, 1.0], (len(P), 1))
    r, t = tun.ray_crossings(o, d, np.full(len(P), 400.0))
    cnt = np.bincount(r, minlength=len(P))
    out = cnt != 1
    if not out.any():
        return {"n_corners": int(len(P)), "n_outside": 0,
                "max_penetration_m": 0.0, "pass": True}
    # penetration: for outside points cast the 26 neighbour directions and
    # take the smallest distance to the tunnel boundary (surface distance)
    dirs = []
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                if dx or dy or dz:
                    v = np.array([dx, dy, dz], float)
                    dirs.append(v / np.linalg.norm(v))
    dirs = np.array(dirs)
    Pout = P[out]
    oo = np.repeat(Pout, len(dirs), axis=0)
    dd = np.tile(dirs, (len(Pout), 1))
    r2, t2 = tun.ray_crossings(oo, dd, np.full(len(oo), 20.0))
    first = np.full(len(oo), np.inf)
    for a, tt in zip(r2, t2):
        if tt < first[a]:
            first[a] = tt
    # nearest surface distance per outside corner = min over the probe
    # directions (directions that miss the closed solid stay inf and are
    # ignored); the station needs a nudge of at least this much
    first = first.reshape(len(Pout), len(dirs))
    pen = np.min(np.where(np.isfinite(first), first, np.inf), axis=1)
    return {"n_corners": int(len(P)), "n_outside": int(out.sum()),
            "max_penetration_m": float(np.max(pen[np.isfinite(pen)]))
            if np.isfinite(pen).any() else None,
            "median_penetration_m": float(np.median(pen[np.isfinite(pen)]))
            if np.isfinite(pen).any() else None,
            "pass": False,
            "note": "corners outside the tunnel solid = the bars physically "
                    "do not fit at the modelled floor"}


def vertical_rock(cfg_path):
    """Rock length [m] on the vertical from the station origin (survey tracer)."""
    sys.path.insert(0, os.path.join(ROOT, "tools"))
    from survey.mesh import Mesh, read_cfg, read_tmesh, resolve_path
    import numpy as np
    cfg = read_cfg(cfg_path)
    terr = Mesh(*read_tmesh(resolve_path(cfg, "mesh", cfg_path)))
    tun = Mesh(*read_tmesh(resolve_path(cfg, "tunnel_mesh", cfg_path)))
    o = np.zeros((1, 3))
    u = np.array([[0.0, 0.0, 1.0]])
    return float(terr.inside_length(o, u, 400.0)[0]
                 - tun.inside_length(o, u, 400.0)[0])


def add_void_cfg(station_cfg, outdir, size_m=2.0, z_m=14.600919690150668):
    """The same station with a 2 m air cube on the vertical (absolute paths)."""
    src = open(station_cfg).read().splitlines()
    base = os.path.dirname(os.path.abspath(station_cfg))
    lines = []
    for line in src:
        k, sep, v = line.partition("=")
        key = k.strip()
        if sep and key in ("mesh", "tunnel_mesh", "det_bars_file"):
            p = v.strip()
            lines.append(f"{key} = {p if p.startswith('/') else os.path.join(base, p)}")
        elif sep and key.startswith("void_"):
            continue
        else:
            lines.append(line)
    lines += ["", "# E07 tilt chord fan: 2 m air cube on the vertical",
              "void_shape = box", f"void_size_m = {size_m:g}",
              f"void_center_m = 0 0 {z_m:.9f}", "void_rot_deg = 61",
              "void_material = G4_AIR"]
    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, "void_test.cfg")
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--station", action="append", required=False,
                    metavar="LABEL=CFG", help="tilted station cfg (repeatable)")
    ap.add_argument("--g4check", default=os.path.join(
        ROOT, "tools/geometry/g4check/build_e07/g4check"))
    ap.add_argument("--outdir", default=os.path.join(ROOT, "runs/E07_g4check"))
    ap.add_argument("--corner-tol-um", type=float, default=10.0)
    ap.add_argument("--survey-only", action="store_true",
                    help="only add the survey fit check to an existing "
                         "stations.json (no Geant4)")
    ap.add_argument("--void-z", default="auto",
                    help="chord-fan void height on the vertical [m], or 'auto' "
                         "= half the station's vertical rock path (E07 Phase B "
                         "stations sit under 27-35 m of rock)")
    ap.add_argument("-o", "--out", default=os.path.join(
        ROOT, "runs/E07_g4check/det_tilt.json"))
    args = ap.parse_args()

    res = {"g4check": os.path.relpath(os.path.abspath(args.g4check), ROOT),
           "stations": {}, "pass": True}
    if args.survey_only:
        old = json.load(open(args.out))
        for label, st in old["stations"].items():
            st["survey_fit"] = survey_fit(
                os.path.join(ROOT, st["cfg"]) if not os.path.isabs(st["cfg"])
                else st["cfg"])
        with open(args.out, "w") as f:
            json.dump(old, f, indent=2)
            f.write("\n")
        for label, st in old["stations"].items():
            sf = st["survey_fit"]
            print(f"{label}: bar corners outside the tunnel {sf['n_outside']}/"
                  f"{sf['n_corners']}"
                  + (f", max penetration {sf['max_penetration_m'] * 100:.1f} cm"
                     if sf["n_outside"] else ""))
        return 0
    for item in args.station:
        label, _, cfg = item.partition("=")
        cfg = os.path.abspath(cfg)
        rundir = os.path.abspath(os.path.join(args.outdir, label))
        rc, text = run_g4check(args.g4check, cfg, rundir)
        ov = check_overlaps(text)
        m = CORNER_RE.search(text)
        corner_um = float(m.group(1)) if m else None
        f = FAN_RE.search(text)
        fan = ({"n_in": int(f.group(1)), "n_probe": int(f.group(2)),
                "n_out_bad": int(f.group(3))} if f else None)
        t = TILT_RE.search(text)
        ok_corner = (corner_um is not None
                     and corner_um <= args.corner_tol_um)
        ok_fan = bool(fan) and fan["n_in"] == fan["n_probe"] \
            and fan["n_out_bad"] == 0

        # chord fan (E03 tool) on the same station with a void added; the
        # height defaults to half the vertical rock path so the cube is
        # buried for every station of the run list
        if args.void_z == "auto":
            vz = 0.5 * vertical_rock(cfg)
        else:
            vz = float(args.void_z)
        vcfg = add_void_cfg(cfg, rundir, z_m=vz)
        chord_out = os.path.join(rundir, "void_chord.json")
        chord_log = os.path.join(rundir, "void_chord.log")
        with open(chord_log, "w") as lf:
            rc2 = subprocess.call(
                [sys.executable, os.path.join(ROOT, "tools/geometry/g4check/"
                                              "check_void_chord.py"),
                 "--cfg", vcfg, "--g4check", os.path.abspath(args.g4check),
                 "-o", chord_out], cwd=rundir, stdout=lf,
                stderr=subprocess.STDOUT)
        chord = (json.load(open(chord_out))
                 if os.path.exists(chord_out) else {"pass": False})
        chord["rc"] = rc2
        if not chord.get("pass"):
            chord["log_tail"] = open(chord_log).read()[-800:]
        chord_ok = bool(chord.get("pass")) and rc2 == 0

        station = {
            "cfg": os.path.relpath(os.path.abspath(cfg), ROOT),
            "g4check_rc": rc,
            "tilt": ({"deg": float(t.group(1)), "dir": t.group(2)} if t else None),
            "overlaps": ov,
            "corner_max_um": corner_um, "corner_tol_um": args.corner_tol_um,
            "corner_pass": ok_corner,
            "corner_fan": fan, "corner_fan_pass": ok_fan,
            "survey_fit": survey_fit(cfg),
            "chord_fan": {
                "pass": chord_ok,
                "n_fan_rays": chord.get("n_fan_rays"),
                "max_abs_reduction_minus_analytic_m":
                    chord.get("max_abs_reduction_minus_analytic_m"),
                "vertical_chord_m": (chord.get("vertical") or {}).get("void_m"),
            },
        }
        station["pass"] = bool(rc == 0 and ov["pass"] and ok_corner and ok_fan
                               and chord_ok)
        res["stations"][label] = station
        res["pass"] = res["pass"] and station["pass"]

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(res, f, indent=2)
        f.write("\n")
    for label, s in res["stations"].items():
        print(f"{label}: tilt {s['tilt']} overlaps {s['overlaps']['n_checks']}"
              f"/{s['overlaps']['n_checks']-s['overlaps']['n_bad']} OK, "
              f"corner {s['corner_max_um']:.2f} um, fan "
              f"{s['corner_fan']}, chord {s['chord_fan']} -> pass {s['pass']}")
    print("PASS" if res["pass"] else "FAIL")
    return 0 if res["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())

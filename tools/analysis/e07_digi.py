#!/usr/bin/env python3
"""E07 Phase B — digitise + reconstruct the 10 Amendment-A runs.

Each run is digitised with the standard chain
(``tools/analysis/digitise_reco.py``, ``configs/digitisation/position3_v1.yaml``,
``as_fitted``, seed 12345) in the *station's own* frame: the tilt and its sign
are read from the geometry cfg the run used (``det_tilt_deg`` /
``det_tilt_dir``), the bar CSV is the one the simulation loaded, and the
exposure comes from the run's own ``summary.txt``.  Output:
``runs/<tag>/digi/{digitisation_summary.json,tracks.npz}``.

usage:
    uv run python tools/analysis/e07_digi.py [--jobs 3] [--only TAG ...]
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
PLAN = os.path.join(ROOT, "runs/E07_layouts/run_plan.json")
DIGI = os.path.join(ROOT, "tools/analysis/digitise_reco.py")
CFG = "configs/digitisation/position3_v1.yaml"


def read_cfg(path):
    kv = {}
    with open(os.path.join(ROOT, path)) as f:
        for line in f:
            k, sep, v = line.partition("=")
            if sep and not k.lstrip().startswith("#"):
                kv[k.strip()] = v.strip()
    return kv


def orientation(cfg_rel):
    """(azimuth, tilt, tilt_dir, bars csv) of the station geometry cfg."""
    kv = read_cfg(cfg_rel)
    az = float(kv["det_azimuth_y_deg"])
    tilt = float(kv.get("det_tilt_deg", 0.0))
    tdir = 1 if float(kv.get("det_tilt_dir", 1)) >= 0 else -1
    bars = kv["det_bars_file"]
    if not os.path.isabs(bars):
        bars = os.path.join(os.path.dirname(os.path.join(ROOT, cfg_rel)), bars)
    return az, tilt, tdir, os.path.relpath(bars, ROOT)


def station_config(tag, az, tilt, tdir):
    """Per-run copy of the digitisation config with the station's frame.

    ``digitise_reco.py`` accepts ``--det-tilt-deg/--det-tilt-dir`` but reads the
    detector azimuth from the YAML (``geometry.det_azimuth_y_deg``, 61 deg for
    the committed sw_stairs station).  Every other E07 station has its own
    azimuth, so the copy carries it: the *world* direction of a reconstructed
    track, and therefore the world zenith that the flux/survival and the
    generator window refer to, is wrong without it.  Nothing else is changed.
    """
    import yaml
    cfg = yaml.safe_load(open(os.path.join(ROOT, CFG)))
    g = cfg["geometry"]
    g["det_azimuth_y_deg"] = float(az)
    g["det_tilt_deg"] = float(tilt)
    g["det_tilt_dir"] = int(tdir)
    g["frame_source"] = (f"E07 station frame from the run's geometry cfg "
                         f"(e07_digi.py); all other values are {CFG}")
    out = os.path.join(ROOT, "runs", tag, "digi_config.yaml")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as f:
        yaml.safe_dump(cfg, f, sort_keys=False)
    return os.path.relpath(out, ROOT)


def main(argv=None):
    import json
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", default=None)
    args = ap.parse_args(argv)
    plan = json.load(open(PLAN))
    runs = [r for r in plan["runs"] if not args.only or r["tag"] in args.only]
    t_all = time.time()
    for r in runs:
        tag = r["tag"]
        out = os.path.join(ROOT, "runs", tag, "digi")
        az, tilt, tdir, bars = orientation(r["cfg"])
        digi_cfg = station_config(tag, az, tilt, tdir)
        if os.path.exists(os.path.join(out, "tracks.npz")):
            print(f"  {tag}: already digitised", flush=True)
            continue
        cmd = ["uv", "run", "--quiet", "python", DIGI,
               f"runs/{tag}/sim/rock.root", "--config", digi_cfg,
               "--bars", bars,
               "--det-tilt-deg", f"{tilt:g}", "--det-tilt-dir", str(tdir),
               "-o", f"runs/{tag}/digi"]
        t0 = time.time()
        p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
        dt_s = time.time() - t0
        with open(os.path.join(ROOT, "experiments/logs", f"{tag}.digi.log"),
                  "w") as f:
            f.write(" ".join(cmd) + "\n\n" + p.stdout + "\n" + p.stderr)
        if p.returncode != 0:
            print(f"  {tag}: FAILED rc {p.returncode}\n{p.stderr[-2000:]}",
                  flush=True)
            return 1
        tail = [ln for ln in p.stdout.splitlines()
                if "4-of-4" in ln or "angular resolution" in ln]
        print(f"  {tag}: az {az:.3f} tilt {tilt:g} dir {tdir}, "
              f"tracks {bars.split('/')[-2]}, {dt_s:.0f} s", flush=True)
        for ln in tail:
            print("    " + ln.strip(), flush=True)
    print(f"done in {time.time() - t_all:.0f} s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())

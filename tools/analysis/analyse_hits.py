#!/usr/bin/env python3
"""
analyse_hits.py - turn megiddo_sim output into muography maps.

Directions are reconstructed from the hit positions on the first and last
telescope plane (as the real detector would), binned in zenith/azimuth and
divided by the run's equivalent exposure. With a second (open-sky) run the
script forms the transmission map rock/sky, and with pathlength.npz from
build_terrain.py it plots the expected straight-line opacity alongside.

Input: the .root file (needs uproot) or the .csv file(s) written by Geant4
(in multithreaded CSV mode one file per thread; pass them all or a glob).

Example:
  uv run python tools/analysis/analyse_hits.py runs/E00_<pos>/sim/megiddo_rock.root \
      --sky runs/E00_<pos>/sim/sky.root --paths data/geometry/<pos>/pathlength.npz
"""

import argparse
import glob
import os
import re
import sys

import numpy as np


def read_csv(files):
    cols, rows = None, []
    for f in files:
        names = []
        with open(f) as fh:
            for line in fh:
                if line.startswith("#column"):
                    names.append(line.split()[-1])
                elif not line.startswith("#") and line.strip():
                    rows.append([float(x) for x in line.strip().split(",")])
        cols = cols or names
    a = np.array(rows) if rows else np.zeros((0, len(cols)))
    return {c: a[:, i] for i, c in enumerate(cols)}


def read_root(path):
    try:
        import uproot
    except ImportError:
        sys.exit("ROOT input needs uproot (pip install uproot), or run with "
                 "a .csv output")
    t = uproot.open(path)["hits"]
    return {k: np.asarray(v) for k, v in t.arrays(library="np").items()}


def load(spec):
    files = sorted(glob.glob(spec)) or [spec]
    if files[0].endswith(".root"):
        d = read_root(files[0])
        base = files[0]
    else:
        # Geant4 CSV naming: <out>_nt_hits[_tN].csv
        if not any("_nt_" in f for f in files):
            stem = os.path.splitext(spec)[0]
            files = sorted(glob.glob(stem + "_nt_hits*.csv"))
        d = read_csv(files)
        base = re.sub(r"_nt_hits(_t\d+)?\.csv$", ".csv", files[0])
    summ = base + ".summary.txt"
    if not os.path.exists(summ):
        sys.exit(f"missing {summ} (written by the master thread at run end)")
    txt = open(summ).read()
    t = float(re.search(r"equivalent exposure\s+([0-9.eE+-]+) s", txt).group(1))
    return d, t


def directions(d):
    planes = sorted({int(m.group(1)) for k in d for m in [re.match(r"x(\d+)_m", k)] if m})
    lo, hi = planes[0], planes[-1]
    v = np.column_stack([d[f"x{hi}_m"] - d[f"x{lo}_m"],
                         d[f"y{hi}_m"] - d[f"y{lo}_m"],
                         d[f"z{hi}_m"] - d[f"z{lo}_m"]])
    v /= np.linalg.norm(v, axis=1)[:, None]
    v[v[:, 2] < 0] *= -1                       # point to the sky
    th = np.degrees(np.arccos(v[:, 2]))
    ph = np.degrees(np.arctan2(v[:, 0], v[:, 1])) % 360
    return th, ph


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("hits", help="rock run (.root, or .csv / glob)")
    ap.add_argument("--sky", help="open-sky run with the same telescope")
    ap.add_argument("--paths", help="pathlength.npz from build_terrain.py / data/geometry/<pos>/")
    ap.add_argument("--dtheta", type=float, default=5.0)
    ap.add_argument("--dphi", type=float, default=10.0)
    ap.add_argument("-o", "--out", default="muography_maps.png")
    args = ap.parse_args()

    tb = np.arange(0, 90 + 1e-9, args.dtheta)
    pb = np.arange(0, 360 + 1e-9, args.dphi)

    def rate_map(spec):
        d, t = load(spec)
        th, ph = directions(d)
        h, _, _ = np.histogram2d(th, ph, bins=[tb, pb])
        print(f"{spec}: {len(th):,} coincidences, exposure {t:.4g} s "
              f"({t/86400:.3g} d), rate {len(th)/t:.4g} Hz")
        return h, t, d

    h, t, d = rate_map(args.hits)
    panels = [("rate [Hz/bin]", h / t, "viridis")]
    if args.sky:
        hs, ts, _ = rate_map(args.sky)
        with np.errstate(invalid="ignore", divide="ignore"):
            tr = (h / t) / (hs / ts)
            # relative statistical error of the ratio
            err = np.sqrt(1 / h + 1 / hs)
        tr[hs < 10] = np.nan
        panels.append(("transmission rock/sky", tr, "magma"))
        panels.append(("relative stat. error of transmission",
                       np.where(np.isfinite(tr), err, np.nan), "cividis"))
    if args.paths:
        p = np.load(args.paths)
        th0, ph0, X = p["theta"], p["phi"], np.where(p["truncated"], np.nan,
                                                       p["opacity_mwe"])
        # average onto the analysis bins
        it = np.digitize(th0, tb) - 1
        ip = np.digitize(ph0, pb) - 1
        Xb = np.full((len(tb) - 1, len(pb) - 1), np.nan)
        for i in range(len(tb) - 1):
            for j in range(len(pb) - 1):
                m = X[np.ix_(it == i, ip == j)]
                if np.isfinite(m).any():
                    Xb[i, j] = np.nanmean(m)
        panels.append(("expected opacity [m.w.e.] (straight lines)", Xb,
                       "viridis"))
    # simulated (true) mean opacity of detected muons per bin, for comparison
    th, ph = directions(d)
    s, _, _ = np.histogram2d(th, ph, bins=[tb, pb], weights=d["opacity_mwe"])
    with np.errstate(invalid="ignore", divide="ignore"):
        panels.append(("mean true opacity of detected muons [m.w.e.]",
                       s / h, "viridis"))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(len(panels), 1, figsize=(10, 3.2 * len(panels)))
    axs = np.atleast_1d(axs)
    for a, (title, m, cmap) in zip(axs, panels):
        im = a.imshow(m, origin="lower", aspect="auto", cmap=cmap,
                      extent=[pb[0], pb[-1], tb[0], tb[-1]])
        a.set_title(title)
        a.set_ylabel("zenith [deg]")
        fig.colorbar(im, ax=a)
    axs[-1].set_xlabel("azimuth from north [deg]")
    fig.tight_layout()
    fig.savefig(args.out, dpi=110)
    np.savez_compressed(os.path.splitext(args.out)[0] + ".npz",
                        theta_edges=tb, phi_edges=pb,
                        **{f"panel{i}": m for i, (_, m, _) in enumerate(panels)},
                        titles=np.array([p[0] for p in panels]))
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()

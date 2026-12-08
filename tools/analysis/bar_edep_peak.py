#!/usr/bin/env python3
"""Vertical-muon energy-deposit peak in a bar (E01 sanity check S3).

Run on a near-vertical open-sky pilot of the full geometry
(`--sky --emin 0.2 --theta-max 3`).  The most probable energy deposit of a
minimum-ionising muon in one bar is read from the per-bar `edep_MeV`
distribution: the layer total is ~1.7 cm of scintillator, split between the
two interlocking bars, so both the per-bar and the per-layer (X layers 0+2,
Y layers 1+3) distributions are reported.  The per-layer peak per cm of
vertical path gives `edep_per_cm_MIP` for the digitisation.

Usage:
    uv run python tools/analysis/bar_edep_peak.py runs/E01_pilot_s3_vertical/sim/megiddo_rock.root \
        [-o runs/E01_pilot_s3_vertical/edep_peak.json]
"""

import argparse
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


def mode_hist(values, lo, hi, nbins=200):
    """Histogram mode (bin centre) and median of a distribution."""
    h, edges = np.histogram(values, bins=nbins, range=(lo, hi))
    i = int(np.argmax(h))
    return 0.5 * (edges[i] + edges[i + 1]), edges


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sim", help="simulation output with a bars ntuple")
    ap.add_argument("-o", "--out", default=None)
    args = ap.parse_args()

    import uproot

    with uproot.open(args.sim) as f:
        ev = f["events"].arrays(library="np")
        bars = f["bars"].arrays(library="np")
    edep = bars["edep_MeV"]
    path = bars["pathlen_cm"]
    layer = bars["layer"].astype(int)

    per_bar_mode, _ = mode_hist(edep, 0.0, 6.0)
    per_bar_med = float(np.median(edep))

    # per-layer total edep: sum the bars of the same (event, layer)
    key = bars["event"].astype(np.int64) * 10 + layer
    ukey, inv = np.unique(key, return_inverse=True)
    lay_sum = np.zeros(len(ukey))
    np.add.at(lay_sum, inv, edep)
    lay_path = np.zeros(len(ukey))
    np.add.at(lay_path, inv, path)
    lay_layer = np.zeros(len(ukey), dtype=int)
    lay_layer[inv] = layer
    per_layer_mode, _ = mode_hist(lay_sum, 0.0, 8.0)
    path_med = float(np.median(lay_path[lay_path > 0]))
    # mean-based dE/dx: the mode of a thin-slab Landau is below the mean and
    # the per-bar path is uniform (flat edep), so the mean ratio is used for
    # the digitisation scale; the mode is reported as a cross-check.
    per_cm_mean = float(lay_sum.sum() / lay_path.sum())

    out = {
        "sim": os.path.relpath(os.path.abspath(args.sim), ROOT),
        "n_bar_hits": int(len(edep)),
        "n_events": int(len(ev["event"])),
        "vertical_theta_max_deg": float(np.max(ev["theta0_deg"])),
        "per_bar_edep_mode_MeV": float(per_bar_mode),
        "per_bar_edep_median_MeV": per_bar_med,
        "per_layer_edep_mode_MeV": float(per_layer_mode),
        "per_layer_median_path_cm": path_med,
        "per_layer_mean_edep_MeV": float(lay_sum.mean()),
        "per_layer_mean_path_cm": float(lay_path.mean()),
        "per_layer_edep_16_84_MeV": [float(np.percentile(lay_sum, 16)),
                                     float(np.percentile(lay_sum, 84))],
        "edep_per_cm_mip_MeV": per_cm_mean,
        "note": "per-layer = sum over the bars of one layer (two interlocking "
                "bars split the 1.7 cm path); edep_per_cm_mip is the mean "
                "edep per cm of path, used as the digitisation MIP scale",
    }
    print(json.dumps(out, indent=2))
    if args.out:
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        with open(args.out, "w") as fh:
            json.dump(out, fh, indent=2)
            fh.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

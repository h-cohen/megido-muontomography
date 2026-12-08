#!/usr/bin/env python3
"""E02 pairing check: are events away from the void cone identical?

The paired runs use the same seeds and the same number of threads.  For
every event ID present in both simulation `events` ntuples, compare all
columns; events whose true arrival direction is outside the void cone
(``--threshold-deg``) must be identical.  Reports the identical fraction,
the per-column differences and the number of events present in only one
run.

Usage:
    uv run python tools/analysis/e02_pairing.py \
        --ref runs/E02_pilot_ref/sim/rock.root \
        --void runs/E02_pilot_L2.0/sim/rock.root \
        --max-event 250000 --threshold-deg 8 -o runs/E02_pilot/pairing_L2.0.json
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys

import numpy as np
import uproot

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


def read_events(path):
    with uproot.open(path) as f:
        t = f["events"]
        d = {k: t[k].array(library="np") for k in t.keys()}
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--void", required=True)
    ap.add_argument("--max-event", type=int, default=None,
                    help="compare only event IDs < max-event (the void run's "
                         "generated range)")
    ap.add_argument("--threshold-deg", type=float, default=8.0,
                    help="events with theta_true above this are 'away from "
                         "the void cone'")
    ap.add_argument("-o", "--out", default=None)
    args = ap.parse_args()

    r = read_events(args.ref)
    v = read_events(args.void)
    iev_r = np.asarray(r["event"], dtype=np.int64)
    iev_v = np.asarray(v["event"], dtype=np.int64)
    if args.max_event is not None:
        keep = iev_v < args.max_event
        iev_v = iev_v[keep]
        for k in v:
            v[k] = v[k][keep]
    # index the reference by event
    order = np.argsort(iev_r)
    iev_r = iev_r[order]
    for k in r:
        r[k] = r[k][order]
    pos = np.searchsorted(iev_r, iev_v)
    ok = (pos < len(iev_r)) & (iev_r[np.clip(pos, 0, len(iev_r) - 1)] == iev_v)
    common = iev_v[ok]
    pos = pos[ok]
    cols = [k for k in r if k != "event"]
    diff_cols = {}
    identical = np.ones(len(common), dtype=bool)
    for k in cols:
        a = np.asarray(r[k])[pos]
        b = np.asarray(v[k])[ok]
        eq = (a == b) | (np.isnan(a) & np.isnan(b))
        diff_cols[k] = int(np.sum(~eq))
        identical &= eq
    theta = np.asarray(v["theta_true_deg"])[ok]
    away = theta > args.threshold_deg
    out = {
        "ref": os.path.relpath(args.ref, ROOT),
        "void": os.path.relpath(args.void, ROOT),
        "max_event": args.max_event,
        "threshold_deg": args.threshold_deg,
        "n_ref_rows": int(len(iev_r)),
        "n_void_rows": int(len(iev_v)),
        "n_common_rows": int(len(common)),
        "n_only_ref_below_cut": int(np.sum(iev_r < (args.max_event or 1e18))
                                    - len(common)),
        "n_identical_all": int(identical.sum()),
        "fraction_identical_all": (float(identical.mean())
                                   if len(common) else None),
        "n_away": int(away.sum()),
        "n_identical_away": int(identical[away].sum()),
        "fraction_identical_away": (float(identical[away].mean())
                                    if away.sum() else None),
        "n_away_not_identical": int(np.sum(away & ~identical)),
        "per_column_differences": diff_cols,
        "definition": "identical = every 'events' column (E0, theta0/phi0, "
                      "arrival theta/phi, entry position/energy, rock/tunnel/"
                      "opacity before entry) is bit-identical for the same "
                      "event ID; 'away' = theta_true > threshold",
        "pass": (bool(identical[away].mean() >= 0.99)
                 if away.sum() else None),
    }
    text = json.dumps(out, indent=2)
    print(text)
    if args.out:
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        with open(args.out, "w") as f:
            f.write(text + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())

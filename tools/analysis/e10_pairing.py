#!/usr/bin/env python3
"""E10 pairing diagnostic: do sim-identical events digitise identically?

For a null and a void run (same seeds) most events are bit-identical in the
simulation.  The paired analysis only profits from that if the digitiser and
the smearing also give identical output for them (E10 review r1 M1).  This
tool digitises both runs and reports, over the common event ids whose
simulated rows are identical, the fraction whose digitised layer positions and
track are identical.  Stage 1 reports it (``--keyed-rng`` should give 1.0).

usage:
    uv run python tools/analysis/e10_pairing.py SIM_A SIM_B --bars CSV [--keyed]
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

import digitisation as dg  # noqa: E402


def _event_signature(data):
    """Per-event hash of the simulated content (truth row + bar rows)."""
    ev = data["events"]
    ids = np.asarray(ev["event"], dtype=np.int64)
    cols = [np.asarray(ev[k], dtype=np.float64) for k in ev
            if k != "event"]
    sig = np.zeros(len(ids), dtype=np.float64)
    for i, c in enumerate(cols):
        sig += np.nan_to_num(c) * (1.0 + 0.137 * i)
    b = data["bars"]
    bev = np.asarray(b["event"], dtype=np.int64)
    pos = np.searchsorted(np.sort(ids), bev)
    order = np.argsort(ids, kind="stable")
    own = order[np.clip(pos, 0, len(ids) - 1)]
    w = (np.asarray(b["edep_MeV"], float)
         * (1.0 + np.asarray(b["layer"]) * 7.0 + np.asarray(b["bar"]) * 0.011))
    sig += np.bincount(own, weights=w, minlength=len(ids)) * 3.7
    sig += np.bincount(own, minlength=len(ids)) * 1e-3
    return ids, sig


def digitised(sim, cfg, keyed, seed=12345, sigma_add_mm=0.0):
    data = dg.read_sim(sim)
    cl = dg.digitise(data["events"], data["bars"], cfg, seed=seed, keyed=keyed)
    dg.smear_hits(cl, sigma_add_mm, seed=seed,
                  event_ids=data["events"]["event"] if keyed else None)
    tr = dg.reconstruct(cl, cfg)
    ids, sig = _event_signature(data)
    return ids, sig, cl.x, tr.has_track, tr.theta_deg if hasattr(tr, "theta_deg") else tr.theta


def pairing_identity(sim_a, sim_b, cfg, keyed, sigma_add_mm=0.0, seed=12345):
    ia, sa, xa, ha, ta = digitised(sim_a, cfg, keyed, seed, sigma_add_mm)
    ib, sb, xb, hb, tb = digitised(sim_b, cfg, keyed, seed, sigma_add_mm)
    common, ja, jb = np.intersect1d(ia, ib, return_indices=True)
    same_sim = np.isclose(sa[ja], sb[jb], rtol=0, atol=1e-9)
    xs_a, xs_b = xa[ja], xb[jb]
    same_x = np.all((xs_a == xs_b) | (np.isnan(xs_a) & np.isnan(xs_b)), axis=1)
    same_h = ha[ja] == hb[jb]
    ident = same_x & same_h
    n_s = int(same_sim.sum())
    return {"n_common_events": int(len(common)), "n_sim_identical": n_s,
            "keyed": bool(keyed),
            "frac_digitised_identical": float(ident[same_sim].mean()) if n_s else None,
            "frac_digitised_differs": float(1 - ident[same_sim].mean()) if n_s else None,
            "frac_has_track_identical": float(same_h[same_sim].mean()) if n_s else None,
            "frac_x_reco_L0_identical": float(
                np.mean((xs_a[:, 0] == xs_b[:, 0]) | (np.isnan(xs_a[:, 0]) & np.isnan(xs_b[:, 0])))[()])
            if len(common) else None}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("sim_a")
    ap.add_argument("sim_b")
    ap.add_argument("--config", default="configs/digitisation/position3_v1.yaml")
    ap.add_argument("--keyed", action="store_true")
    ap.add_argument("--sigma-add-mm", type=float, default=0.0)
    a = ap.parse_args(argv)
    cfg = dg.load_config(os.path.join(ROOT, a.config))
    print(json.dumps(pairing_identity(a.sim_a, a.sim_b, cfg, a.keyed,
                                      a.sigma_add_mm), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())

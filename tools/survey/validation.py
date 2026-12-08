#!/usr/bin/env python3
"""E06 validations.

1. ``vertical_path``: the rock path along the vertical through sw_stairs must
   reproduce the E02 value 28.768 m (rock above the detector top) to 1 cm.
2. ``opacity_vs_g4``: ray-traced opacity maps against the per-track
   ``opacity_before_mwe`` of an E02 reference ntuple, both the binned mean
   (spec) and a per-track check from the recorded envelope entry point.

E02 ndtuples are read-only: nothing here writes outside ``out``.
"""

from __future__ import annotations

import math

import numpy as np

from . import opacity as op

E02_VERTICAL_ROCK_M = 28.7678
E02_VERTICAL_TOL_M = 0.01


def vertical_path(terrain, tunnel, x=0.0, y=0.0):
    """Rock and opacity along the upward vertical through (x, y)."""
    o = np.array([[x, y, 0.0]])
    u = np.array([[0.0, 0.0, 1.0]])
    rock = float(terrain.inside_length(o, u, 400.0)[0] -
                 tunnel.inside_length(o, u, 400.0)[0])
    return {"x_m": x, "y_m": y, "rock_m": rock,
            "opacity_mwe": rock * op.RHO_ROCK_G_CM3,
            "e02_rock_m": E02_VERTICAL_ROCK_M,
            "delta_m": rock - E02_VERTICAL_ROCK_M,
            "tol_m": E02_VERTICAL_TOL_M,
            "pass": bool(abs(rock - E02_VERTICAL_ROCK_M) <= E02_VERTICAL_TOL_M)}


def read_g4(run_dir):
    """Per-track arrival direction, opacity and entry point of an E02 run."""
    import uproot
    t = uproot.open(f"{run_dir}/sim/rock.root")["events"]
    d = t.arrays(["theta_true_deg", "phi_true_deg", "opacity_before_mwe",
                  "rock_before_m", "lx_entry_m", "ly_entry_m", "lz_entry_m",
                  "E0_GeV"], library="np")
    return {k: np.asarray(v, dtype=float) for k, v in d.items()}


def opacity_vs_g4(run_dir, terrain, tunnel, sky, azimuth_y_deg=61.0,
                  min_counts=20):
    """Compare the ray-traced opacity map with the Geant4 per-track opacity.

    ``sky`` is the station sky map (same 3 deg x 3 deg edges).
    """
    d = read_g4(run_dir)
    th_e = sky["theta_edges_deg"]
    ph_e = sky["phi_edges_deg"]
    h, _, _ = np.histogram2d(d["theta_true_deg"], d["phi_true_deg"],
                             bins=[th_e, ph_e])
    with np.errstate(invalid="ignore"):
        num, _, _ = np.histogram2d(d["theta_true_deg"], d["phi_true_deg"],
                                   bins=[th_e, ph_e],
                                   weights=d["opacity_before_mwe"])
    mean = np.where(h > 0, num / np.maximum(h, 1), np.nan)
    mine = sky["opacity_mwe"]
    ok = (h >= min_counts) & np.isfinite(mean) & np.isfinite(mine)
    with np.errstate(invalid="ignore", divide="ignore"):
        relmap = (mine - mean) / mean
    rel = relmap[ok]
    by_theta = []
    for i in range(len(th_e) - 1):
        m = ok[i]
        if not m.any():
            continue
        by_theta.append({
            "theta_deg": float(0.5 * (th_e[i] + th_e[i + 1])),
            "n_bins": int(m.sum()),
            "median_abs_rel": float(np.median(np.abs(relmap[i][m]))),
            "max_abs_rel": float(np.max(np.abs(relmap[i][m]))),
        })
    # per-track: ray trace from the recorded envelope entry point
    m = op.rotation(azimuth_y_deg)
    entry = np.column_stack([d["lx_entry_m"], d["ly_entry_m"],
                             d["lz_entry_m"]]) @ m.T
    th = np.radians(d["theta_true_deg"])
    ph = np.radians(d["phi_true_deg"])
    u = np.column_stack([np.sin(th) * np.sin(ph),
                         np.sin(th) * np.cos(ph),
                         np.cos(th)])
    good = (d["theta_true_deg"] < 60) & (np.abs(u[:, 2]) > 1e-6)
    o = entry[good]
    uu = u[good]
    rock = terrain.inside_length(o, uu, 400.0) - tunnel.inside_length(o, uu, 400.0)
    per_track = (rock - d["rock_before_m"][good])
    rel_t = per_track / np.maximum(d["rock_before_m"][good], 1e-9)
    return {
        "run": run_dir,
        "n_events": int(len(d["theta_true_deg"])),
        "n_events_checked": int(good.sum()),
        "n_bins": int(h.size),
        "n_bins_used": int(ok.sum()),
        "min_counts": min_counts,
        "binned_mean": {
            "median_rel": float(np.median(rel)),
            "median_abs_rel": float(np.median(np.abs(rel))),
            "p90_abs_rel": float(np.percentile(np.abs(rel), 90)),
            "max_abs_rel": float(np.max(np.abs(rel))),
            "n_within_1pct": int((np.abs(rel) <= 0.01).sum()),
            "fraction_within_1pct": float((np.abs(rel) <= 0.01).mean()),
            "pass": bool(np.median(np.abs(rel)) <= 0.01),
        },
        "by_theta": by_theta,
        "per_track": {
            "median_d_rock_m": float(np.median(per_track)),
            "median_abs_d_rock_m": float(np.median(np.abs(per_track))),
            "p90_abs_d_rock_m": float(np.percentile(np.abs(per_track), 90)),
            "median_rel": float(np.median(rel_t)),
        },
        "map_vs_binned_scatter": {
            "median_abs_diff_mwe": float(np.nanmedian(np.abs(
                mine[ok] - mean[ok]))),
        },
    }

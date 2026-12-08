#!/usr/bin/env python3
"""E06 figures: tunnel plan with candidates, opacity maps, coverage slices."""

from __future__ import annotations

import os

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                     # noqa: E402
from matplotlib.colors import LogNorm                 # noqa: E402

from . import flux as fx                              # noqa: E402


def fig_plan(path, raster, entries, positions, rates):
    """Plan view of the tunnel with every candidate station."""
    fig, ax = plt.subplots(1, 2, figsize=(13.5, 6.2),
                           gridspec_kw={"width_ratios": [1.25, 1]})
    x, y = raster["x"], raster["y"]
    fl = raster["floor"]
    im = ax[0].pcolormesh(x, y, np.ma.masked_invalid(fl).T, cmap="viridis",
                          shading="nearest", vmin=-1.6, vmax=8.0)
    ax[0].set_aspect("equal")
    ax[0].set_xlabel("x east of sw_stairs [m]")
    ax[0].set_ylabel("y north [m]")
    cb = fig.colorbar(im, ax=ax[0], shrink=0.85)
    cb.set_label("tunnel floor z [m]")
    seen = set()
    for e in entries:
        if e["kind"] != "centreline":
            continue
        x0, y0, _ = e["centre_local_m"]
        if (round(x0, 2), round(y0, 2)) in seen:
            continue
        seen.add((round(x0, 2), round(y0, 2)))
        ax[0].plot(x0, y0, "o", ms=6, mfc="none", mec="w", mew=1.2)
        ax[0].annotate(e["station_id"][:3], (x0, y0), textcoords="offset points",
                       xytext=(6, 4), color="w", fontsize=7)
    for e in entries:
        if not e["kind"].startswith("required"):
            continue
        x0, y0, _ = e["centre_local_m"]
        ax[0].plot(x0, y0, "*", ms=17, mec="k", mew=0.7,
                   color="#ff4d4d" if "sw" in e["station_id"] else "#ffd24d")
        ax[0].annotate(e["station_id"].split("_")[0], (x0, y0),
                       textcoords="offset points", xytext=(8, -12), fontsize=8)
    ax[0].set_title("E06 candidates: tunnel floor sample every 5 m\n"
                    "(circles: centreline positions; stars: stored positions)")

    # along-axis section: floor/ceiling and station heights
    ax[1].plot(x, np.nanmax(fl, axis=1), color="0.6", lw=0.7)
    ax[1].plot(x, np.nanmin(fl, axis=1), color="0.4", lw=0.9,
               label="floor (min over y)")
    ax[1].plot(x, np.nanmax(raster["ceil"], axis=1), color="#8a5a00", lw=0.9,
               label="ceiling (max over y)")
    ax[1].plot(x, np.nanmin(raster["ceil"], axis=1), color="#c98a00", lw=0.6)
    for e in entries:
        x0, y0, z0 = e["centre_local_m"]
        ax[1].plot(x0, z0, "o", ms=3, color="#1f77b4")
    ax[1].set_xlabel("x east [m]")
    ax[1].set_ylabel("z [m]")
    ax[1].set_title("tunnel floor and ceiling: min/max over y at each x\n"
                    "(the tall blocks at both ends are the stair shafts)")
    ax[1].legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


def fig_opacity(path, picks, entries_by_id, positions, rates, sky_key):
    """theta-phi opacity maps of three representative candidates."""
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6))
    for a, sid in zip(ax, picks):
        e = entries_by_id[sid]
        c = tuple(e["sky_origin_local_m"])
        sky = positions[c]
        r = rates[(sid, c)]
        vis = r["in_acceptance"] & (r["rate4_hz"] > 1e-8)
        X = np.ma.masked_where(~vis, sky["opacity_mwe"])
        th = sky["theta_deg"]
        ph = sky["phi_deg"]
        im = a.pcolormesh(sky["phi_edges_deg"], sky["theta_edges_deg"], X,
                          cmap="magma_r", shading="flat",
                          norm=LogNorm(vmin=40, vmax=600))
        a.set_xlabel("sky azimuth phi [deg] (east of north)")
        a.set_ylabel("sky zenith angle theta [deg]")
        a.invert_yaxis()
        a.set_title(f"{sid}\ntilt {e['detector']['tilt_deg']} deg, "
                    f"median X "
                    f"{np.median(sky['opacity_mwe'][r['in_acceptance']]):.0f} "
                    f"m.w.e.", fontsize=9)
        cb = fig.colorbar(im, ax=a, shrink=0.9)
        cb.set_label("rock opacity [m.w.e.]")
    fig.suptitle("E06 opacity maps: masked = outside the 4-of-4 detector "
                 "acceptance or a vanishing rate", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


def fig_coverage(path, out_dir, layouts, pts, threshold_note="", station_xy=None):
    """Coverage slices: plan at z = +15 m and a vertical section."""
    station_xy = station_xy or {}
    fig, axes = plt.subplots(2, 3, figsize=(16.0, 8.6))
    zc = 15.0
    for row, (name, lay) in enumerate(layouts.items()):
        d = np.load(os.path.join(out_dir, "coverage", f"layout_{name}.npz"))
        P = d["points"]
        s = lay["summary"]
        m = np.abs(P[:, 2] - zc) < 0.55
        a = axes[row, 0]
        sc = a.scatter(P[m, 0], P[m, 1], c=d["n_stations"][m], s=9,
                       cmap="viridis", vmin=0, vmax=len(lay["stations"]),
                       marker="s", linewidths=0)
        a.set_aspect("equal")
        a.set_title(f"{name}: stations seeing each voxel, z = {zc:.0f} m\n"
                    f"{s['n_seen_any_above_roof']}/{s['n_voxels_above_roof']}"
                    f" above-roof voxels seen by >=1", fontsize=8)
        a.set_xlabel("x [m]")
        a.set_ylabel("y [m]")
        for sid in lay["stations"]:
            xy = station_xy.get(sid)
            if xy is not None:
                a.plot(xy[0], xy[1], "*", ms=13, color="w", mec="k", mew=0.6)
        cb = fig.colorbar(sc, ax=a, shrink=0.9)
        cb.set_label("stations")

        a = axes[row, 1]
        st = np.where(d["n_stations"][m] >= 2, d["max_stereo_deg"][m], np.nan)
        sc = a.scatter(P[m, 0], P[m, 1], c=st, s=9, cmap="plasma",
                       vmin=0, vmax=90, marker="s", linewidths=0)
        a.set_aspect("equal")
        a.set_title(f"{name}: max stereo angle where >=2 stations see\n"
                    f"median {s['median_stereo_deg_above_roof']:.0f} deg",
                    fontsize=8)
        a.set_xlabel("x [m]")
        for sid in lay["stations"]:
            xy = station_xy.get(sid)
            if xy is not None:
                a.plot(xy[0], xy[1], "*", ms=13, color="w", mec="k", mew=0.6)
        cb = fig.colorbar(sc, ax=a, shrink=0.9)
        cb.set_label("max stereo angle [deg]")

        a = axes[row, 2]
        ms = np.abs(P[:, 1] - 10.0) < 0.55
        sc = a.scatter(P[ms, 0], P[ms, 2], c=d["n_stations"][ms], s=9,
                       cmap="viridis", vmin=0, vmax=len(lay["stations"]),
                       marker="s", linewidths=0)
        for sid in lay["stations"]:
            xy = station_xy.get(sid)
            if xy is not None and abs(xy[1] - 10.0) < 12.0:
                a.plot(xy[0], xy[2], "*", ms=13, color="w", mec="k", mew=0.6)
        a.set_title(f"{name}: vertical section at y = +10 m "
                    f"(stars: stations within 12 m)", fontsize=8)
        a.set_xlabel("x [m]")
        a.set_ylabel("z [m]")
        a.set_aspect("equal")
        cb = fig.colorbar(sc, ax=a, shrink=0.9)
        cb.set_label("stations")
    fig.suptitle("E06 coverage, 1 m voxels within 40 m of the tunnel; "
                 f"{threshold_note}", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


def make_all(figdir, out_dir, raster, entries, positions, rates, stations,
             layouts, pts, summary):
    by_id = {e["station_id"]: e for e in entries}
    out = []
    out.append(fig_plan(os.path.join(figdir, "E06_plan.png"), raster, entries,
                        positions, rates))
    picks = []
    for sid in ("sw_stairs_15m_az61", "deepest_floor_az281"):
        if sid in by_id:
            picks.append(sid)
    tilts = [e["station_id"] for e in entries
             if e["detector"]["tilt_deg"] == 45 and e["kind"] == "centreline"]
    if tilts:
        picks.append(tilts[len(tilts) // 2])
    while len(picks) < 3:
        picks.append(entries[len(picks)]["station_id"])
    out.append(fig_opacity(os.path.join(figdir, "E06_opacity.png"), picks[:3],
                           by_id, positions, rates, None))
    out.append(fig_coverage(os.path.join(figdir, "E06_coverage.png"), out_dir,
                            layouts, pts, summary["threshold_note"],
                            station_xy={sid: st.origin for sid, st in
                                        stations.items()}))
    return out

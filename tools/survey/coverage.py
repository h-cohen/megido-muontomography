#!/usr/bin/env python3
"""Region-of-interest voxels and multi-station coverage metrics.

ROI (spec): 1 m voxels over the hill volume within 40 m of the tunnel and
below the terrain surface.  A voxel is seen by a station when the ray from
the station centre to the voxel falls in a sky bin whose expected rate is
above the threshold.

Metrics per voxel for a layout:

* ``n_stations``  - stations seeing the voxel with rate > threshold;
* ``max_stereo_deg`` - largest angle between the viewing rays of any two of
  those stations (the depth-resolution proxy);
* ``proxy_max``   - single-station detectability proxy
  ``DeltaX x rate`` (m.w.e. x Hz), maximised over the stations that see it,
  with ``DeltaX`` = 2.3 g/cm3 x the chord of a 1 m cube along the ray
  (= 2.3 m.w.e. / max|u_i|).

``evaluate_layout`` is the function E09 reuses.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage

RHO_ROCK_G_CM3 = 2.3
VOID_SIDE_M = 1.0
ROI_RADIUS_M = 40.0


# ------------------------------------------------------------------- ROI

def roi_voxels(terrain, tunnel, raster, radius=ROI_RADIUS_M, voxel=1.0,
               z_floor=-20.0):
    """1 m voxel centres within ``radius`` of the tunnel and below the surface.

    ``raster`` is the 0.25 m floor raster from candidates.floor_raster; the
    tunnel cavity is rasterised from it at 1 m (``floor``/``ceil`` of the
    lowest interval) and the 3-D distance to that cavity is a distance
    transform, so "within 40 m of the tunnel" is measured to the cavity
    volume, not to its centreline.  Returns ``(points, floor_z)``: the local
    tunnel floor height at each voxel's (x, y) (NaN outside the footprint),
    so callers can separate the hill volume above the tunnel from the rock
    below it (which no upward-looking station can see).
    """
    x = raster["x"]
    y = raster["y"]
    h = raster["h"]
    inside = raster["inside"]
    # nearest cavity cell (in plan) and its floor/ceiling: also gives the
    # reference height for voxels outside the tunnel footprint
    dist2d, (ni, nj) = ndimage.distance_transform_edt(~inside,
                                                      return_indices=True)
    dist2d = dist2d * h
    floor_near = raster["floor"][ni, nj]
    ceil_near = raster["ceil"][ni, nj]
    xs = np.arange(x[0], x[-1] + 1e-9, voxel)
    ys = np.arange(y[0], y[-1] + 1e-9, voxel)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    surf = terrain.surface_z(X.ravel(), Y.ravel()).reshape(X.shape)
    ix = np.clip(((X - x[0]) / h).astype(int), 0, len(x) - 1)
    iy = np.clip(((Y - y[0]) / h).astype(int), 0, len(y) - 1)
    floor = raster["floor"][ix, iy]
    ceil = raster["ceil"][ix, iy]
    d2 = dist2d[ix, iy]
    cell = []
    fcell = []
    ccell = []
    for k, (xv, yv, sv) in enumerate(zip(X.ravel(), Y.ravel(), surf.ravel())):
        if not np.isfinite(sv):
            continue
        z0 = max(z_floor, np.floor(sv) - 60.0)
        zs = np.arange(z0 + 0.5 * voxel, sv, voxel)
        if zs.size == 0:
            continue
        fl = floor_near[ix.ravel()[k], iy.ravel()[k]]
        ce = ceil_near[ix.ravel()[k], iy.ravel()[k]]
        # 3-D distance to the cavity: horizontal distance to the nearest
        # cavity column plus the vertical gap to its floor/ceiling interval
        dz = np.zeros_like(zs)
        if np.isfinite(fl):
            dz = np.where(zs < fl, fl - zs, np.where(zs > ce, zs - ce, 0.0))
        d3 = np.hypot(d2.ravel()[k], dz)
        keep = d3 <= radius
        # the cavity itself is air, not hill: drop voxels inside the lowest
        # tunnel interval (upper stair intervals are a ~50-voxel corner case)
        if np.isfinite(fl):
            keep &= ~((zs >= fl) & (zs <= ce))
        if keep.any():
            cell.append(np.column_stack([np.full(keep.sum(), xv),
                                         np.full(keep.sum(), yv),
                                         zs[keep]]))
            fcell.append(np.full(keep.sum(), fl))
            ccell.append(np.full(keep.sum(), ce))
    pts = np.concatenate(cell) if cell else np.zeros((0, 3))
    flo = np.concatenate(fcell) if fcell else np.zeros(0)
    cei = np.concatenate(ccell) if ccell else np.zeros(0)
    return pts, flo, cei


def voxels_in_rock(points, terrain, tunnel):
    """Mask of voxels inside the rock (terrain, tunnel air excluded)."""
    o = np.asarray(points, float)
    u = np.tile([0.0, 0.0, 1.0], (len(o), 1))
    tmax = np.full(len(o), 500.0)
    in_terrain = terrain.inside_length(o, u, tmax, starts_inside=True) > 0.5
    in_tunnel = tunnel.inside_length(o, u, tmax, starts_inside=True) > 0.5
    return in_terrain & ~in_tunnel


# --------------------------------------------------------------- coverage

def bin_index(sky, theta_deg, phi_deg):
    """Nearest sky bin index for each direction (theta, phi) [deg]."""
    th_e = sky["theta_edges_deg"]
    ph_e = sky["phi_edges_deg"]
    i = np.clip(np.searchsorted(th_e, theta_deg, side="right") - 1,
                0, len(th_e) - 2)
    j = np.clip(np.searchsorted(ph_e, phi_deg % 360.0, side="right") - 1,
                0, len(ph_e) - 2)
    return i, j


def vertex_directions(origin, points):
    """Unit direction and range from a station centre to each voxel."""
    d = np.asarray(points, float) - np.asarray(origin, float)
    r = np.linalg.norm(d, axis=1)
    return d / np.maximum(r[:, None], 1e-12), r


def void_chord(unit_dirs, side=VOID_SIDE_M):
    """Chord of a cube of side ``side`` through its centre along each ray."""
    return side / np.maximum(np.abs(unit_dirs).max(axis=1), 1e-6)


class Station:
    """A station's geometry + sky map, ready for coverage evaluation."""

    def __init__(self, station_id, origin, sky, rates, azimuth_y_deg,
                 tilt_deg=0, tilt_dir=1):
        self.id = station_id
        self.origin = np.asarray(origin, float)
        self.sky = sky
        self.rates = rates
        self.azimuth_y_deg = azimuth_y_deg
        self.tilt_deg = tilt_deg
        self.tilt_dir = tilt_dir

    def view(self, points):
        """Per-voxel rate, solid angle, unit direction and channel."""
        u, r = vertex_directions(self.origin, points)
        th = np.degrees(np.arccos(np.clip(u[:, 2], -1, 1)))
        ph = np.degrees(np.arctan2(u[:, 0], u[:, 1])) % 360.0
        i, j = bin_index(self.sky, th, ph)
        rate = self.rates["rate4_hz"][i, j]
        acc = self.rates["in_acceptance"][i, j]
        dom = self.rates["d_omega_sr"][i, j]
        x = self.sky["opacity_mwe"][i, j]
        return {"u": u, "range_m": r, "rate_hz": np.where(acc, rate, 0.0),
                "d_omega_sr": np.where(acc, dom, 0.0),
                "opacity_mwe": x, "th": th, "ph": ph, "i": i, "j": j}


def evaluate_layout(stations, points, threshold_hz=0.0, side=VOID_SIDE_M):
    """Coverage metrics for an arbitrary set of stations over ``points``.

    Returns a dict of per-voxel arrays plus a summary.  E09 reuses this:
    pass any subset of E06 :class:`Station` objects.
    """
    pts = np.asarray(points, float)
    n = len(pts)
    n_see = np.zeros(n, dtype=np.int16)
    proxy = np.zeros(n)
    best_rate = np.zeros(n)
    min_rate_seeing = np.full(n, np.inf)
    dirs = np.full((len(stations), n, 3), np.nan, dtype=np.float32)
    seen = np.zeros((len(stations), n), bool)
    for k, st in enumerate(stations):
        v = st.view(pts)
        ok = v["rate_hz"] > threshold_hz
        seen[k] = ok
        n_see += ok
        dirs[k] = v["u"]
        proxy = np.maximum(proxy, np.where(
            ok, RHO_ROCK_G_CM3 * void_chord(v["u"], side) * v["rate_hz"], 0.0))
        best_rate = np.maximum(best_rate, np.where(ok, v["rate_hz"], 0.0))
        min_rate_seeing = np.where(ok, np.minimum(min_rate_seeing,
                                                  v["rate_hz"]), min_rate_seeing)
    max_stereo = np.zeros(n)
    for a in range(len(stations)):
        for b in range(a + 1, len(stations)):
            both = seen[a] & seen[b]
            if not both.any():
                continue
            cosang = np.einsum("ij,ij->i", dirs[a], dirs[b])
            ang = np.degrees(np.arccos(np.clip(cosang, -1, 1)))
            max_stereo = np.maximum(max_stereo, np.where(both, ang, 0.0))
    min_rate_seeing[~np.isfinite(min_rate_seeing)] = 0.0
    summary = {
        "n_voxels": int(n),
        "n_seen_any": int((n_see > 0).sum()),
        "n_seen_ge2": int((n_see >= 2).sum()),
        "n_seen_ge3": int((n_see >= 3).sum()),
        "n_stations": len(stations),
        "threshold_hz": float(threshold_hz),
        "mean_stereo_deg": float(max_stereo[n_see >= 2].mean())
        if (n_see >= 2).any() else 0.0,
        "median_stereo_deg": float(np.median(max_stereo[n_see >= 2]))
        if (n_see >= 2).any() else 0.0,
        "proxy_sum": float(proxy.sum()),
    }
    return {"n_stations": n_see, "max_stereo_deg": max_stereo,
            "proxy": proxy, "best_rate_hz": best_rate,
            "min_rate_seeing_hz": min_rate_seeing,
            "seen": seen, "summary": summary}


def load_stations(out_dir, station_ids=None):
    """Rebuild :class:`Station` objects from an E06 run directory.

    E09 (and the viewer) reuse this instead of re-deriving the survey: the
    candidate JSON gives positions and orientations, ``opacity/`` holds one
    sky map per position and ``survey_summary.json`` holds the survival curve
    the rates were built with.  ``station_ids=None`` loads every candidate.
    """
    import json
    import os

    from . import flux as fx
    from . import opacity as opx

    with open(os.path.join(out_dir, "candidates.json")) as f:
        cand = json.load(f)
    with open(os.path.join(out_dir, "survey_summary.json")) as f:
        summ = json.load(f)
    surv = fx.MeasuredSurvival.from_dict(summ["survival"])
    want = None if station_ids is None else set(station_ids)
    skies = {}
    out = {}
    for e in cand["candidates"]:
        sid = e["station_id"]
        if want is not None and sid not in want:
            continue
        c = e["sky_origin_local_m"]
        key = (round(c[0], 3), round(c[1], 3), round(c[2], 3))
        if key not in skies:
            path = os.path.join(out_dir, "opacity",
                                f"sky_{c[0]:+.2f}_{c[1]:+.2f}_{c[2]:+.2f}.npz")
            d = dict(np.load(path))
            d["u"] = d.pop("u")
            skies[key] = d
        sky = skies[key]
        det = e["detector"]
        rates = opx.bin_rates(sky, det["azimuth_y_deg"], det["tilt_deg"],
                              det["tilt_dir"], surv)
        out[sid] = Station(sid, c, sky, rates, det["azimuth_y_deg"],
                           det["tilt_deg"], det["tilt_dir"])
    return out

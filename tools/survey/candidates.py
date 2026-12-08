#!/usr/bin/env python3
"""Tunnel floor model and candidate detector stations.

Everything is derived from the tunnel mesh (the air volume Geant4 places
inside the rock) and the terrain mesh:

* the floor of the *lowest* air interval at every plan cell (a detector sits
  on the floor, so the stairs' upper passages do not qualify);
* the walkable corridor: cells where the 40 x 40 x 38 cm envelope plus a
  margin fits once tilted;
* the tunnel centreline: the weighted geodesic diameter of the corridor,
  resampled every ``spacing`` metres.  Its local tangent is the station's
  "along the tunnel axis" azimuth; the perpendicular is the other option;
* the two existing positions (``configs/positions/*.json``) are added
  explicitly and must reproduce their stored coordinates.

Orientation convention (what the simulation would have to implement):
``azimuth_y_deg`` is the bearing of the detector +Y axis, unchanged.  A tilt
of ``tilt_deg`` rotates the envelope about its local X axis, so the detector
normal (+Z) leans towards +Y for ``tilt_dir = +1`` and towards -Y for
``tilt_dir = -1``.  The envelope centre is raised so the rotated box keeps
``FLOOR_CLEARANCE`` above the floor; at zero tilt that is the existing
0.05 + 0.217 m.
"""

from __future__ import annotations

import json
import math
import os

import numpy as np
from scipy import ndimage
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))

FLOOR_CLEARANCE = 0.05     # m, build_geometry.py default
MARGIN = 0.05              # m, spec: envelope + margin
TILTS = (0, 30, 45)


# ------------------------------------------------------------------ floor

def floor_raster(tunnel, half_x=(-26.0, 50.0), half_y=(-15.0, 31.0), h=0.25,
                 z_top=40.0):
    """Floor and ceiling of the lowest tunnel air interval on a plan raster.

    Returns a dict of 2-D arrays (indexed [ix, iy]): ``floor``, ``ceil``,
    ``xc``, ``yc`` and ``inside`` (a finite floor exists).
    """
    xs = np.arange(half_x[0], half_x[1], h) + 0.5 * h
    ys = np.arange(half_y[0], half_y[1], h) + 0.5 * h
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    r, pos, z, cnt = tunnel.vertical_intervals(X.ravel(), Y.ravel(),
                                               z_top=z_top)
    first = np.concatenate(([0], np.cumsum(cnt)[:-1]))
    floor = np.full(len(X.ravel()), np.nan)
    ceil = np.full(len(X.ravel()), np.nan)
    for i in np.flatnonzero(cnt >= 1):
        zz = z[first[i]:first[i] + cnt[i]]
        floor[i] = zz[-1]                    # lowest crossing = floor
        ceil[i] = zz[-2] if cnt[i] > 1 else zz[-1]
    return {"x": xs, "y": ys, "h": h,
            "floor": floor.reshape(X.shape),
            "ceil": ceil.reshape(X.shape),
            "inside": np.isfinite(floor).reshape(X.shape)}


def wall_distance(raster):
    """Plan-view distance [m] from each cell to the nearest non-floor cell."""
    return ndimage.distance_transform_edt(raster["inside"]) * raster["h"]


def envelope_extent(tilt_deg):
    """Half extents of the tilted envelope: (r_xy, z_half) [m].

    Rotation about the detector X axis by ``tilt_deg``: the y half extent
    grows to ``hy cos + hz sin`` and the z half to ``hy sin + hz cos``.
    ``r_xy`` is the plan-view half diagonal (the horizontal clearance the
    envelope needs from the tunnel wall).
    """
    hx, hy, hz = 0.22, 0.22, 0.217
    a = math.radians(tilt_deg)
    y = hy * math.cos(a) + hz * math.sin(a)
    z = hy * math.sin(a) + hz * math.cos(a)
    return math.hypot(hx, y), z


def fits(raster, wdist, tilt_deg):
    """Envelope (plus margin) fits on the floor at every cell, with the
    centre at ``FLOOR_CLEARANCE + z_half`` above the floor."""
    r_xy, z_half = envelope_extent(tilt_deg)
    tall = raster["ceil"] - raster["floor"] >= 2 * z_half + 2 * FLOOR_CLEARANCE + MARGIN
    wide = wdist >= r_xy + MARGIN
    return np.isfinite(raster["floor"]) & tall & wide


# --------------------------------------------------------------- centreline

def corridor_centreline(raster, mask, spacing=5.0, prefer_shallow=2.0):
    """Weighted geodesic diameter of the corridor, sampled every ``spacing`` m.

    Edge weight is ``h / (0.25 m + wall distance)`` so the path keeps to the
    middle of the passage; the two Dijkstra sweeps pick the two extreme
    corridor cells.  Returns ``(xy (n, 2), tangent (n, 2) unit, arc (n,))``.
    """
    hx, hy, h = raster["h"], raster["h"], raster["h"]
    wdist = wall_distance(raster)
    m = mask & np.isfinite(raster["floor"]) & (raster["floor"] < prefer_shallow)
    idx = -np.ones(m.shape, dtype=np.int64)
    ij = np.argwhere(m)
    idx[ij[:, 0], ij[:, 1]] = np.arange(len(ij))
    rows, cols, data = [], [], []
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            if dx == 0 and dy == 0:
                continue
            a = ij
            b = ij + [dx, dy]
            ok = ((b[:, 0] >= 0) & (b[:, 0] < m.shape[0]) &
                  (b[:, 1] >= 0) & (b[:, 1] < m.shape[1]))
            a, b = a[ok], b[ok]
            j = idx[b[:, 0], b[:, 1]]
            ok = j >= 0
            a, j = a[ok], j[ok]
            step = h * math.hypot(dx, dy)
            w = step / (0.25 + wdist[a[:, 0], a[:, 1]])
            rows.append(idx[a[:, 0], a[:, 1]])
            cols.append(j)
            data.append(w)
    g = csr_matrix((np.concatenate(data),
                    (np.concatenate(rows), np.concatenate(cols))),
                   shape=(len(ij), len(ij)))
    d0 = dijkstra(g, directed=False, indices=0)
    finite = np.isfinite(d0)
    a = int(np.argmax(np.where(finite, d0, -1)))
    d, pred = dijkstra(g, directed=False, indices=a, return_predecessors=True)
    b = int(np.argmax(np.where(np.isfinite(d), d, -1)))
    path = [b]
    while path[-1] != a and pred[path[-1]] >= 0:
        path.append(int(pred[path[-1]]))
    path = path[::-1]
    xy = np.column_stack([raster["x"][ij[path, 0]], raster["y"][ij[path, 1]]])
    seg = np.linalg.norm(np.diff(xy, axis=0), axis=1)
    arc = np.concatenate(([0.0], np.cumsum(seg)))
    # resample at constant arc length
    s = np.arange(0.0, arc[-1] + 1e-9, spacing)
    if s.size < 2 or s[-1] < arc[-1] - 1e-9:
        s = np.append(s, arc[-1])
    out = np.column_stack([np.interp(s, arc, xy[:, 0]),
                           np.interp(s, arc, xy[:, 1])])
    tan = np.column_stack([np.gradient(out[:, 0]), np.gradient(out[:, 1])])
    tan /= np.maximum(np.linalg.norm(tan, axis=1, keepdims=True), 1e-12)
    return out, tan, s, arc[-1]


def bearing_deg(dx, dy):
    """Bearing clockwise from north of a plan vector (x east, y north)."""
    return math.degrees(math.atan2(dx, dy)) % 360.0


# --------------------------------------------------------------- candidates

def config_entry(position_itm, azimuth_y_deg, tilt_deg=0, tilt_dir=1,
                 station_id="", kind="", where="", floor_local=None,
                 center_local=None, extra=None):
    """One candidate in the schema of configs/positions/*.json (+ tilt)."""
    e = {
        "_comment": ("E06 candidate station. Same schema as "
                     "configs/positions/*.json; position is the [E, N] floor "
                     "point (ITM metres) so build_geometry.py reproduces it. "
                     "tilt_deg/tilt_dir are NOT yet supported by the sim: the "
                     "detector envelope and bars must be rotated about the "
                     "detector X axis by tilt_deg (normal leans towards +Y for "
                     "tilt_dir = +1) and the centre raised to clearance + "
                     "z_half(tilt)."),
        "dem_cell": 1.0,
        "crop_half": 250.0,
        "tunnel_voxel": 0.2,
        "rock_material": "limestone",
        "rock_density": 2.3,
        "detector": {
            "_comment": ("position = [E, N] ITM metres (floor point); "
                         "azimuth_y_deg = bearing of the detector +Y axis"),
            "position": [float(position_itm[0]), float(position_itm[1])],
            "azimuth_y_deg": float(azimuth_y_deg % 360.0),
            "tilt_deg": float(tilt_deg),
            "tilt_dir": int(tilt_dir),
            "_where": where,
        },
        "station_id": station_id,
        "kind": kind,
    }
    if floor_local is not None:
        e["floor_local_m"] = [float(v) for v in floor_local]
    if center_local is not None:
        e["centre_local_m"] = [float(v) for v in center_local]
    if extra:
        e.update(extra)
    return e


def build_candidates(cfg, terrain, tunnel, required=(), spacing=5.0,
                     half_x=(-26.0, 50.0), half_y=(-15.0, 31.0)):
    """All candidate stations.

    ``cfg`` is the geometry config dict; ``required`` is a list of
    ``(name, entry, local_xy)`` for the stored positions, which are added
    with their exact stored coordinates.  Returns ``(entries, info)``.
    """
    ox = float(cfg["origin_x"])
    oy = float(cfg["origin_y"])
    r = floor_raster(tunnel, half_x=half_x, half_y=half_y)
    wd = wall_distance(r)
    fit0 = fits(r, wd, 0)
    xy, tan, s, total = corridor_centreline(r, fit0, spacing=spacing)

    entries = []
    # required (stored) positions, exactly as recorded
    for name, entry, local_xy in required:
        e = dict(entry)
        e["station_id"] = name
        j = int(np.argmin((xy[:, 0] - local_xy[0]) ** 2 +
                          (xy[:, 1] - local_xy[1]) ** 2))
        e["centreline_anchor_m"] = [float(xy[j, 0]), float(xy[j, 1])]
        entries.append(e)

    # centreline stations
    for k in range(len(xy)):
        ax = bearing_deg(tan[k, 0], tan[k, 1])
        ix = int(np.argmin(np.abs(r["x"] - xy[k, 0])))
        iy = int(np.argmin(np.abs(r["y"] - xy[k, 1])))
        floor_z = float(r["floor"][ix, iy])
        for orient, az in (("along", ax), ("across", (ax + 90.0) % 360.0)):
            for tilt in TILTS:
                dirs = (0,) if tilt == 0 else (1, -1)
                for td in dirs:
                    _, z_half = envelope_extent(tilt)
                    cz = floor_z + FLOOR_CLEARANCE + z_half
                    sid = f"T{k:02d}_{orient}_t{tilt}" + (
                        "" if tilt == 0 else f"{'p' if td > 0 else 'm'}")
                    entries.append(config_entry(
                        (ox + xy[k, 0], oy + xy[k, 1]), az, tilt, td,
                        station_id=sid, kind="centreline",
                        where=(f"{orient} the tunnel axis (bearing "
                               f"{ax:.1f} deg), tilt {tilt} deg towards "
                               f"{'+Y' if td > 0 else '-Y'}"),
                        floor_local=(xy[k, 0], xy[k, 1], floor_z),
                        center_local=(xy[k, 0], xy[k, 1], cz),
                        extra={"arc_m": float(s[k]),
                               "axis_bearing_deg": float(ax),
                               "orient": orient}))
    info = {"centreline_xy_local": xy.tolist(),
            "centreline_tangent": tan.tolist(),
            "centreline_arc_m": s.tolist(),
            "centreline_length_m": float(total),
            "floor_fit_fraction": float(fit0.sum() / max(r["inside"].sum(), 1)),
            "raster_h_m": r["h"]}
    return entries, info, r, fit0


def auto_deepest_floor(cfg, terrain, tunnel, r=None, fit=None):
    """The deepest-floor rule of configs/positions/deepest_floor_az281.json:
    the floor cell that fits the vertical envelope and has the most rock
    above it.  Returns (local_xy, floor_z, surface_z, overburden)."""
    if r is None:
        r = floor_raster(tunnel)
    wd = wall_distance(r)
    fit = fits(r, wd, 0)
    ii, jj = np.nonzero(fit)
    x = r["x"][ii]
    y = r["y"][jj]
    surf = terrain.surface_z(x, y)
    over = surf - r["floor"][ii, jj]
    k = int(np.argmax(over))
    return (float(x[k]), float(y[k])), float(r["floor"][ii[k], jj[k]]), \
        float(surf[k]), float(over[k])


def write_candidates(path, entries, info, extra_meta=None):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    doc = {"_meta": {
        "experiment": "E06",
        "spec": "experiments/specs/E06_station_survey.md",
        "n_candidates": len(entries),
        "tilt_convention": ("tilt_deg rotates the envelope about the "
                            "detector X axis; the normal (+Z) leans towards "
                            "+Y for tilt_dir=+1, -Y for tilt_dir=-1. The sim "
                            "does not support tilt yet."),
        "floor_clearance_m": FLOOR_CLEARANCE,
        "margin_m": MARGIN,
        **info, **(extra_meta or {})},
        "candidates": entries}
    with open(path, "w") as f:
        json.dump(doc, f, indent=1)
        f.write("\n")
    return path

#!/usr/bin/env python3
"""Detector stations, angular bins, aperture sub-rays and rock/void geometry.

Frames and conventions are the repository's (``tools/analysis/void_detection``
and ``tools/survey``):

* simulation/world frame [m]: X east, Y north, Z up, detector envelope centre
  at the origin for the E02/E00 stations;
* the detector +Y axis is the bearing ``azimuth_deg`` clockwise from north;
* a detector-frame slope ``(tx, ty)`` is ``(tan(theta) sin(phi'), tan(theta)
  cos(phi'))`` with ``phi' = phi - azimuth_deg``.

Rock opacity along a ray uses the two tessellated meshes exactly:
``inside(terrain) - inside(tunnel)``, multiplied by the rock density.

The aperture is the cafeteria two-view model (METHOD §6): a row is a sheared
rectangular tube of widths ``W' = W - D |t'|`` on the reference plane,
sampled by ``n_ap x n_ap`` parallel sub-rays.  The void chord is sampled over
the same aperture *and* over ``n_ang x n_ang`` sub-directions inside the
angular bin, then the survival ratio is averaged ("average transmission, not
chord").
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, os.path.join(ROOT, "tools", "analysis"))

import void_detection as vd  # noqa: E402  (detector-frame convention)

# active detector rectangle and outer layer gap (survey/flux.py, E02 cfg)
ACTIVE_W = 0.384     # m, active width along detector X
ACTIVE_H = 0.400     # m, active length along detector Y
LAYER_GAP = 0.377    # m, layer 0 -> layer 3
DET_AZIMUTH_DEG = 61.0

__all__ = ["Station", "BoxVoid", "load_meshes", "rock_opacity_map",
           "aperture_offsets", "box_chord"]


# --------------------------------------------------------------- stations

class Station:
    """A detector station: origin, orientation and an odd square tan grid.

    ``edges`` are the same odd tan grid as ``void_detection.bin_edges``: the
    central bin is centred on tan(theta) = 0.
    """

    def __init__(self, origin=(0.0, 0.0, 0.0), azimuth_deg=DET_AZIMUTH_DEG,
                 tilt_deg=0.0, tilt_dir=1, bin_deg=3.0, tan_max=1.0,
                 name="station"):
        self.origin = np.asarray(origin, dtype=float).reshape(3)
        self.azimuth_deg = float(azimuth_deg) % 360.0
        self.tilt_deg = float(tilt_deg)
        self.tilt_dir = 1 if tilt_dir >= 0 else -1
        self.bin_deg = float(bin_deg)
        self.tan_max = float(tan_max)
        self.name = name
        self.edges = self._bin_edges(bin_deg, tan_max)
        self.n = len(self.edges) - 1
        c = 0.5 * (self.edges[:-1] + self.edges[1:])
        self.cx, self.cy = np.meshgrid(c, c, indexing="ij")
        self.central = self.n // 2

    @staticmethod
    def _bin_edges(bin_deg, tan_max):
        step = math.tan(math.radians(bin_deg))
        nmax = int(math.floor(2.0 * tan_max / step + 1e-9))
        n = nmax if nmax % 2 == 1 else nmax - 1
        if n < 1:
            raise ValueError("tan_max smaller than one bin")
        e = (np.arange(n + 1, dtype=float) - 0.5 * n) * step
        e[0], e[-1] = -0.5 * n * step, 0.5 * n * step
        return e

    # -- frames --------------------------------------------------------
    def rotation(self):
        """Detector -> world rotation: +Y to the azimuth, then the tilt."""
        return vd.detector_rotation(self.azimuth_deg, self.tilt_deg,
                                    self.tilt_dir)

    def world_dirs(self, tx, ty):
        """Unit world directions for detector-frame slopes."""
        R = self.rotation()
        tx = np.atleast_1d(np.asarray(tx, float))
        ty = np.atleast_1d(np.asarray(ty, float))
        local = np.stack([tx, ty, np.ones_like(tx)], axis=-1)
        u = local @ R.T
        u /= np.linalg.norm(u, axis=-1, keepdims=True)
        return u

    def world_points(self, ox, oy):
        """World points for detector-frame offsets (ox, oy, 0)."""
        R = self.rotation()
        ox = np.asarray(ox, float)
        oy = np.asarray(oy, float)
        local = np.stack([ox, oy, np.zeros_like(ox)], axis=-1)
        return self.origin + local @ R.T

    def theta_det(self, tx, ty):
        """Zenith angle in the *detector* frame (the acceptance angle), rad."""
        return np.arctan(np.hypot(np.asarray(tx, float),
                                  np.asarray(ty, float)))

    def theta_phi(self, tx, ty):
        """(zenith [rad], azimuth [deg]) of detector-frame slopes, world frame.

        The returned zenith is the *world* zenith (the Guan intensity and the
        survival curve are world-frame quantities), so a tilted station is
        mapped through the full rotation (E07); at zero tilt this is the
        historical ``arctan(hypot(tx, ty))`` and ``azimuth + atan2(tx, ty)``.
        """
        tx = np.asarray(tx, float)
        ty = np.asarray(ty, float)
        if self.tilt_deg == 0.0:
            th = np.arctan(np.hypot(tx, ty))
            ph = (self.azimuth_deg + np.degrees(np.arctan2(tx, ty))) % 360.0
            return th, ph
        u = self.world_dirs(tx, ty)
        th = np.arccos(np.clip(u[..., 2], -1.0, 1.0))
        ph = np.degrees(np.arctan2(u[..., 0], u[..., 1])) % 360.0
        return th, ph

    def local_slopes(self, point):
        """Detector-frame tan slopes of a world point from the station origin.

        ``d`` is the world vector station -> point; the detector-frame slopes
        are ``(R^T d)_x / (R^T d)_z``, ``(R^T d)_y / (R^T d)_z`` (E07: the
        pre-E07 code applied ``R`` instead of ``R^T`` here, which is only
        invisible for points on the detector axis).
        """
        d = np.asarray(point, float).reshape(3) - self.origin
        local = d @ self.rotation()          # = R^T d
        if local[2] <= 0:
            raise ValueError("point is not above the station reference plane")
        return local[0] / local[2], local[1] / local[2]

    def window(self, tx0, ty0, radius_bins):
        """Square bin window around a direction, clipped to the grid."""
        jx = int(np.argmin(np.abs(self.cx[:, 0] - tx0)))
        jy = int(np.argmin(np.abs(self.cy[0, :] - ty0)))
        r = int(max(radius_bins, 0))
        sx = slice(max(jx - r, 0), min(jx + r + 1, self.n))
        sy = slice(max(jy - r, 0), min(jy + r + 1, self.n))
        return sx, sy

    def as_dict(self):
        return {"name": self.name, "origin_m": self.origin.tolist(),
                "azimuth_deg": self.azimuth_deg, "tilt_deg": self.tilt_deg,
                "tilt_dir": self.tilt_dir, "bin_deg": self.bin_deg,
                "tan_max": self.tan_max, "n_bins": int(self.n),
                "central_bin": int(self.central)}


def station_from_candidate(cand, bin_deg=3.0, tan_max=1.0):
    """Build a :class:`Station` from an E06 candidate dict.

    E06 candidates store an ITM plan position in ``detector.position`` and
    the detector-frame ``centre_local_m`` / ``floor_local_m``.  For a
    simulation-frame station the local centre is what we need; the ITM
    origin is only used when no local centre is present.
    """
    d = cand.get("detector", cand)
    if "centre_local_m" in cand:
        origin = np.asarray(cand["centre_local_m"], float)
    elif "origin_m" in d:
        origin = np.asarray(d["origin_m"], float)
    else:
        origin = np.zeros(3)
    return Station(origin=origin, azimuth_deg=d.get("azimuth_y_deg",
                                                    d.get("azimuth_deg", 0.0)),
                   tilt_deg=d.get("tilt_deg", 0.0),
                   tilt_dir=d.get("tilt_dir", 1),
                   bin_deg=bin_deg, tan_max=tan_max,
                   name=str(cand.get("station_id", "candidate")))


# --------------------------------------------------------------- meshes

def load_meshes(geom_dir=None):
    """(terrain, tunnel) meshes of the committed LiDAR geometry."""
    from survey.mesh import Mesh, read_tmesh
    geom_dir = geom_dir or os.path.join(ROOT, "data/geometry/sw_stairs_15m_az61")
    terr = Mesh(*read_tmesh(os.path.join(geom_dir, "terrain.tmesh")))
    tun = Mesh(*read_tmesh(os.path.join(geom_dir, "tunnel.tmesh")))
    return terr, tun


def rock_opacity_map(station, origins, dirs, terrain, tunnel, density=2.3,
                     tmax=400.0):
    """Rock opacity [m.w.e.] of each ray: (inside terrain - inside tunnel)*rho."""
    o = np.asarray(origins, float).reshape(-1, 3)
    u = np.asarray(dirs, float).reshape(-1, 3)
    lt = terrain.inside_length(o, u, tmax, starts_inside=True)
    lu = tunnel.inside_length(o, u, tmax, starts_inside=True)
    return np.maximum(lt - lu, 0.0) * float(density)


def aperture_offsets(tx, ty, n_ap=4):
    """Aperture sub-ray offsets (detector frame) for slopes ``(tx, ty)``.

    Returns ``(ox, oy)`` arrays of shape ``(..., n_ap*n_ap)``: midpoints of
    an ``n_ap x n_ap`` grid over the sheared rectangle
    ``W' = W - D|t'|`` (clipped at zero).
    """
    tx = np.asarray(tx, float)
    ty = np.asarray(ty, float)
    wx = np.maximum(ACTIVE_W - LAYER_GAP * np.abs(tx), 0.0)
    wy = np.maximum(ACTIVE_H - LAYER_GAP * np.abs(ty), 0.0)
    g = (np.arange(n_ap) + 0.5) / n_ap - 0.5
    gx, gy = np.meshgrid(g, g, indexing="ij")
    gx, gy = gx.ravel(), gy.ravel()                 # (n_ap^2,)
    shape = tx.shape + (len(gx),)
    ox = wx[..., None] * gx + 0.0 * wy[..., None]
    oy = wy[..., None] * gy + 0.0 * wx[..., None]
    return ox.reshape(shape), oy.reshape(shape)


def station_subrays(station, n_ap=4, window=None, density=2.3,
                    terrain=None, tunnel=None):
    """Aperture sub-rays and their rock opacity for every bin (or a window).

    Returns ``(ix, iy, ox, oy, dirs, X)`` with one entry per bin and
    sub-ray; ``dirs`` and ``X`` have shape ``(nbin, n_ap*n_ap, ...)``.
    """
    if terrain is None or tunnel is None:
        terrain, tunnel = load_meshes()
    if window is None:
        ix = np.arange(station.n)
        iy = np.arange(station.n)
        TX, TY = station.cx, station.cy
    else:
        sx, sy = window
        ix = np.arange(sx.start, sx.stop)
        iy = np.arange(sy.start, sy.stop)
        TX, TY = station.cx[sx, sy], station.cy[sx, sy]
    ox, oy = aperture_offsets(TX, TY, n_ap)          # (nx, ny, nap2)
    shp = TX.shape + (ox.shape[-1],)
    O = station.world_points(ox.ravel(), oy.ravel()).reshape(shp + (3,))
    u1 = station.world_dirs(TX.ravel(), TY.ravel())  # (nx*ny, 3)
    U = np.broadcast_to(u1[:, None, :],
                        (u1.shape[0], ox.shape[-1], 3)).reshape(shp + (3,))
    X = rock_opacity_map(station, O.reshape(-1, 3), U.reshape(-1, 3),
                         terrain, tunnel, density=density)
    X = X.reshape(shp)
    return ix, iy, ox, oy, U, X


# --------------------------------------------------------------- void box

class BoxVoid:
    """An air box: centre [m], side lengths [m], yaw about Z [deg]."""

    def __init__(self, centre, size, yaw_deg=0.0, material="G4_AIR"):
        self.centre = np.asarray(centre, float).reshape(3)
        s = np.asarray(size, float).reshape(-1)
        if s.size == 1:
            s = np.repeat(s, 3)
        if s.size != 3:
            raise ValueError("void size must be 1 or 3 numbers")
        self.size = s
        self.half = 0.5 * s
        self.yaw_deg = float(yaw_deg)
        self.material = material
        a = math.radians(self.yaw_deg)
        self.R = np.array([[math.cos(a), -math.sin(a), 0.0],
                           [math.sin(a), math.cos(a), 0.0],
                           [0.0, 0.0, 1.0]])

    def chord(self, origins, dirs):
        """Chord length [m] of each ray through the box (slab intersection)."""
        o = np.asarray(origins, float).reshape(-1, 3)
        u = np.asarray(dirs, float).reshape(-1, 3)
        # world -> box frame
        oo = (o - self.centre) @ self.R
        uu = u @ self.R
        with np.errstate(divide="ignore", invalid="ignore"):
            inv = np.where(np.abs(uu) > 1e-15, 1.0 / uu, np.inf)
        t1 = (-self.half - oo) * inv
        t2 = (self.half - oo) * inv
        lo = np.minimum(t1, t2)
        hi = np.maximum(t1, t2)
        # rays parallel to a slab and outside it miss
        parallel = np.abs(uu) <= 1e-15
        outside = parallel & (np.abs(oo) > self.half)
        t_in = np.max(lo, axis=1)
        t_out = np.min(hi, axis=1)
        length = np.maximum(t_out - t_in, 0.0)
        length[outside.any(axis=1)] = 0.0
        return length

    def angular_radius(self, distance_m):
        """Rough half-angle [deg] of the box seen at ``distance_m``."""
        r = math.sqrt(sum((0.5 * s) ** 2 for s in self.size[:2]))
        return math.degrees(math.atan2(r, distance_m))

    def as_dict(self):
        return {"shape": "box", "centre_m": self.centre.tolist(),
                "size_m": self.size.tolist(), "yaw_deg": self.yaw_deg,
                "material": self.material}


def box_chord(origins, dirs, centre, size, yaw_deg=0.0):
    """Convenience wrapper around :class:`BoxVoid`."""
    return BoxVoid(centre, size, yaw_deg).chord(origins, dirs)


def cover_check(box, terrain=None, tunnel=None, surface_margin=0.0):
    """Vertical rock cover above and below every corner of a box.

    Returns ``(min_above_m, min_below_m, worst_corner)`` using the terrain
    surface and the tunnel ceiling at each corner's (x, y).  This is the
    repository's cover definition (the sim's 26-direction check is stronger;
    for these near-vertical boxes the vertical distances dominate).
    """
    import math as _m
    if terrain is None or tunnel is None:
        terrain, tunnel = load_meshes()
    # 8 corners in the box frame (yaw about Z, as the sim)
    signs = [(sx, sy, sz) for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)]
    P = np.array([[sx * box.half[0], sy * box.half[1], sz * box.half[2]]
                  for sx, sy, sz in signs])
    W = P @ box.R.T + box.centre
    surf = terrain.surface_z(W[:, 0], W[:, 1])
    r, pos, z, cnt = tunnel.vertical_intervals(W[:, 0], W[:, 1])
    first = np.concatenate(([0], np.cumsum(cnt)[:-1]))
    ceil = np.full(len(W), np.nan)
    for i in range(len(W)):
        zz = z[first[i]:first[i] + cnt[i]]
        if len(zz) >= 2:
            ceil[i] = zz[-2]            # topmost tunnel crossing = ceiling
    above = surf - W[:, 2]
    below = np.where(np.isfinite(ceil), W[:, 2] - ceil, np.inf)
    worst = int(np.argmin(np.minimum(above, below)))
    return (float(np.nanmin(above)), float(np.nanmin(below)),
            {"corner_m": W[worst].tolist(),
             "surface_z_m": float(surf[worst]),
             "tunnel_ceiling_z_m": float(ceil[worst])})

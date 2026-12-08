#!/usr/bin/env python3
"""Per-station sky opacity maps and expected bin rates.

A station's sky map is one ray per 3 deg x 3 deg bin over the detector's
upper hemisphere (theta < 81 deg, the generator cut).  The rock length is
exact triangle ray tracing through the terrain minus the tunnel, so the map
does not depend on the detector orientation: tilting only re-assigns which
sky bins fall inside the detector's own acceptance.  That is why the maps
are computed once per station position and then reused by every orientation.
"""

from __future__ import annotations

import os
import sys

import numpy as np

from . import flux as fx

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "tools", "analysis"))

import void_detection as _vd  # noqa: E402  (detector-frame convention)

THETA_MAX_DEG = 81.0
BIN_DEG = 3.0
RHO_ROCK_G_CM3 = 2.3


def sky_grid(theta_max_deg=THETA_MAX_DEG, step_deg=BIN_DEG):
    """Bin edges (theta, phi) and centres with unit direction vectors."""
    th_e = np.arange(0.0, theta_max_deg + 1e-9, step_deg)
    ph_e = np.arange(0.0, 360.0 + 1e-9, step_deg)
    th_c = np.radians(0.5 * (th_e[:-1] + th_e[1:]))
    ph_c = np.radians(0.5 * (ph_e[:-1] + ph_e[1:]))
    T, P = np.meshgrid(th_c, ph_c, indexing="ij")
    u = np.stack([np.sin(T) * np.sin(P), np.sin(T) * np.cos(P), np.cos(T)],
                 axis=-1).reshape(-1, 3)
    return th_e, ph_e, th_c, ph_c, u


def sky_map(terrain, tunnel, origin, theta_max_deg=THETA_MAX_DEG,
            step_deg=BIN_DEG, world_half=378.478):
    """Ray-trace rock / tunnel lengths for one station position.

    ``origin`` is the envelope centre in the simulation frame [m].
    ``truncated`` marks rays that leave the 500 m terrain crop sideways while
    still in rock (their path is a lower bound).
    """
    th_e, ph_e, th_c, ph_c, u = sky_grid(theta_max_deg, step_deg)
    o = np.broadcast_to(np.asarray(origin, float), u.shape)
    # distance at which the ray leaves the world box, per ray
    with np.errstate(divide="ignore"):
        inv = np.where(np.abs(u) < 1e-12, np.inf, 1.0 / np.where(u == 0, 1, u))
    t_exit = ((np.sign(u) * world_half - o) * inv).min(axis=1)
    tmax = np.minimum(t_exit, 400.0)
    rock, rock_cnt = terrain.inside_length(o, u, tmax - 1e-6,
                                           return_counts=True)
    tun = tunnel.inside_length(o, u, tmax - 1e-6)
    # a ray that is still inside the terrain at tmax has an unknown extra
    # path (the terrain mesh is closed, so this should never happen)
    trunc = (rock_cnt % 2 == 0)
    shape = (len(th_c), len(ph_c))
    return {
        "theta_edges_deg": th_e, "phi_edges_deg": ph_e,
        "theta_deg": np.degrees(th_c), "phi_deg": np.degrees(ph_c),
        "u": u.reshape(shape + (3,)),
        "rock_m": np.maximum(rock - tun, 0.0).reshape(shape),
        "tunnel_m": tun.reshape(shape),
        "opacity_mwe": (np.maximum(rock - tun, 0.0) * RHO_ROCK_G_CM3
                        ).reshape(shape),
        "truncated": trunc.reshape(shape),
        "n_rays": len(u),
    }


# ------------------------------------------------------- detector frame

def rotation(azimuth_y_deg, tilt_deg=0.0, tilt_dir=1):
    """World <- detector rotation: columns are detector X, Y, Z in the world.

    Rotation about Z by ``azimuth_y_deg`` (bearing of the detector +Y), then
    about the detector X axis so the normal +Z leans towards +Y by
    ``tilt_deg`` (sign ``tilt_dir``).  At zero tilt this is exactly the
    rotation used by build_geometry.py and the Geant4 detector placement.

    The implementation is ``void_detection.detector_rotation`` (E07 Phase A:
    one source of truth for the detector frame, shared with the analysis).
    """
    return _vd.detector_rotation(azimuth_y_deg, tilt_deg, tilt_dir)


def to_detector_frame(u_world, azimuth_y_deg, tilt_deg=0.0, tilt_dir=1):
    """Detector-frame directions ``(x, y, z)`` for world unit vectors."""
    m = rotation(azimuth_y_deg, tilt_deg, tilt_dir)
    return np.asarray(u_world, float) @ m          # = M^T u for each row


def detector_angles(u_det):
    """(theta', phi') [rad] in the detector frame, same phi convention."""
    z = np.clip(u_det[..., 2], -1.0, 1.0)
    th = np.arccos(z)
    ph = np.arctan2(u_det[..., 0], u_det[..., 1])
    return th, ph


def bin_rates(sky, azimuth_y_deg, tilt_deg, tilt_dir, survival,
              e_min_gev=fx.E_MIN_GEV):
    """Expected rate [s^-1] per sky bin for one station orientation.

    rate = dPhi_bin x A_4of4(theta') x S(X); ``dPhi_bin`` is the Guan flux
    through the bin, ``A_4of4`` the straight-line 4-layer geometric area (0
    outside the detector's angular acceptance) and S the survival curve.
    """
    th_e = sky["theta_edges_deg"]
    ph_e = sky["phi_edges_deg"]
    u = sky["u"]
    th, ph = detector_angles(to_detector_frame(u.reshape(-1, 3),
                                               azimuth_y_deg, tilt_deg,
                                               tilt_dir))
    th = th.reshape(u.shape[:-1])
    ph = ph.reshape(u.shape[:-1])
    cos_p = np.cos(th)
    tx = np.tan(np.minimum(th, np.pi / 2 - 1e-6)) * np.sin(ph)
    ty = np.tan(np.minimum(th, np.pi / 2 - 1e-6)) * np.cos(ph)
    a4 = fx.acceptance_area(tx, ty, th)             # m2
    a4 = np.where(cos_p > 0, a4, 0.0)
    a_any = np.where(cos_p > 0, fx.union_layer_area(tx, ty) * np.maximum(cos_p, 0), 0.0)
    d_omega = fx.bin_solid_angle(np.radians(th_e), np.radians(ph_e))
    inten = fx.bin_intensity(th_e, e_min_gev)       # cm^-2 s^-1 sr^-1
    flux_bin = inten[:, None] * d_omega             # cm^-2 s^-1 per bin
    cos_world = sky["u"][..., 2]
    s = survival(sky["opacity_mwe"], cos_world)
    rate4 = flux_bin * a4 * 1.0e4 * s               # s^-1
    rate_any = flux_bin * a_any * 1.0e4 * s
    in_acc = a4 > 0
    return {
        "theta_p_deg": np.degrees(th), "phi_p_deg": np.degrees(ph),
        "A4of4_m2": a4, "A_any_m2": a_any,
        "d_omega_sr": d_omega, "flux_bin_cm2_s": flux_bin,
        "survival": s, "rate4_hz": rate4, "rate_any_hz": rate_any,
        "in_acceptance": in_acc,
    }

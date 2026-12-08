#!/usr/bin/env python3
"""Forward-model pieces: absolute null rate, void survival ratio, templates.

The model is the one of PROGRAM §1 / S01 (S01 review r1 issue 1 applied):

    r0_j(sampled)         = Phi_j * A_j * S(X_j) * W_j
    r0_i(arrival)         = sum_j M_ij r0_j
    mu_i(reco, void)      = sum_j K_ij [M (r0 (R - 1))]_j

``Phi_j`` is the Guan flux in the sampled direction bin j, ``A_j`` the
straight-line four-layer acceptance, ``X_j`` the aperture-averaged rock
opacity from the meshes, ``W_j`` the generator's hard angular window (sampled
space), ``R = <S(X - dX)/S(X)>`` the void survival ratio averaged over the
aperture and over sub-directions, ``M`` the sampled -> arrival
multiple-scattering kernel and ``K`` the arrival -> reco detector kernel.

Why the extra ``M``: the generator cuts the *sampled* direction and the ntuple
``theta_true_deg`` is the *arrival* direction after ~66 m.w.e. of rock.  The
analytic rate is a sampled-space quantity, so it must be MSc-convolved before
it can be compared with (or fitted to) the measured truth/reco maps.  Without
``M`` the hard cut edge is mis-modelled: a ~13-22 % deficit just below the cut
and a ~10 % excess just above it (review r1 §1).  Applying the hard window in
sampled space and then ``M``/``K`` is also what E03's arbitrary angular
windows need.

The measured null rate absorbs one constant efficiency through S; all void
ratios are efficiency-free.
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "tools/analysis"))
sys.path.insert(0, os.path.join(ROOT, "tools"))

import e01_maps as em  # noqa: E402
from survey import flux as fx  # noqa: E402

E_MIN_GEV = 7.4499
DET_AZIMUTH_DEG = 61.0
__all__ = ["flux_per_bin", "null_rate_map", "sampled_rate_map",
           "predicted_reco_map", "void_ratio_map", "void_template",
           "StationOpacities"]


def intensity(theta_rad, e_min_gev=E_MIN_GEV, n_e=400):
    """Energy-integrated Guan intensity [cm^-2 s^-1 sr^-1]."""
    log_e = np.linspace(math.log(e_min_gev), math.log(1.0e4), n_e + 1)
    e0, e1 = np.exp(log_e[:-1]), np.exp(log_e[1:])
    emid = np.sqrt(e0 * e1)
    out = np.empty_like(np.asarray(theta_rad, float))
    flat = out.ravel()
    for i, t in enumerate(np.ravel(theta_rad)):
        flat[i] = float(np.sum(em.muon_intensity(emid, math.cos(t)) *
                               (e1 - e0)))
    return out


def flux_per_bin(station, e_min_gev=E_MIN_GEV):
    """Guan flux [cm^-2 s^-1] in every tan bin of the station."""
    th, ph = station.theta_phi(station.cx, station.cy)
    dtx = station.edges[1] - station.edges[0]
    dty = dtx
    t2 = station.cx ** 2 + station.cy ** 2
    domega = dtx * dty / (1.0 + t2) ** 1.5
    return intensity(th, e_min_gev) * domega


def acceptance_map(station):
    """Straight-line four-layer acceptance [m^2] per bin.

    The acceptance is a detector-frame quantity: it depends on the slope in
    the detector plane, not on where the sky is, so it uses ``theta_det``.
    """
    th = station.theta_det(station.cx, station.cy)
    return fx.acceptance_area(station.cx, station.cy, th)


def null_rate_map(station, survival, x_map, e_min_gev=E_MIN_GEV,
                  theta_max_deg=None):
    """Absolute *sampled-direction* null rate [Hz] per bin.

    The generator window ``theta_max_deg`` (on the sampled direction) is
    applied here, before any MSc/reco convolution.
    """
    phi = flux_per_bin(station, e_min_gev) * 1.0e4         # cm^-2 -> m^-2
    acc = acceptance_map(station)
    th, _ = station.theta_phi(station.cx, station.cy)
    rate = phi * acc * survival(x_map, np.cos(th))
    if theta_max_deg is not None:
        rate = np.where(np.degrees(th) < float(theta_max_deg), rate, 0.0)
    return rate


def sampled_rate_map(station, survival, x_map, msc=None, theta_max_deg=None,
                     window_mask=None, e_min_gev=E_MIN_GEV):
    """Null rate in the *arrival* (truth) space: M (r0_sampled * W).

    ``theta_max_deg``/``window_mask`` describe the generator's hard angular
    window in sampled space (applied before ``M``); ``msc`` is the
    sampled -> arrival :class:`~surrogate.kernel.Kernel`.
    """
    rate = null_rate_map(station, survival, x_map, e_min_gev=e_min_gev,
                         theta_max_deg=theta_max_deg)
    if window_mask is not None:
        rate = rate * np.asarray(window_mask, float)
    if msc is not None:
        rate = msc.apply(rate, station)
    return rate


def predicted_reco_map(station, survival, x_map, kernel, msc=None,
                       theta_max_deg=None, window_mask=None,
                       e_min_gev=E_MIN_GEV):
    """Surrogate prediction of the *reco* rate map: K (M r0_sampled)."""
    truth = sampled_rate_map(station, survival, x_map, msc=msc,
                             theta_max_deg=theta_max_deg,
                             window_mask=window_mask, e_min_gev=e_min_gev)
    out = kernel.apply(truth, station, x_map)
    return {"reco_hz": out, "truth_hz": truth}


class StationOpacities:
    """Cached aperture sub-rays and rock opacities for one station."""

    def __init__(self, station, terrain, tunnel, density=2.3, n_ap=4,
                 window=None):
        from .geometry import station_subrays
        self.station = station
        self.n_ap = int(n_ap)
        self.density = float(density)
        ix, iy, ox, oy, U, X = station_subrays(
            station, n_ap=n_ap, window=window, density=density,
            terrain=terrain, tunnel=tunnel)
        self.slices = (slice(ix[0], ix[-1] + 1), slice(iy[0], iy[-1] + 1))
        self.ox, self.oy, self.dirs, self.X_sub = ox, oy, U, X
        self.X = X.mean(axis=-1)                 # aperture-averaged opacity
        self.tx = station.cx[self.slices]
        self.ty = station.cy[self.slices]

    def origins(self):
        return self.station.world_points(self.ox.ravel(),
                                         self.oy.ravel()).reshape(
            self.X_sub.shape + (3,))

    def subset(self, sx, sy):
        """A shallow copy restricted to a slice of this window (local indices).

        Used by :func:`void_template` to evaluate only the void footprint plus
        the kernel margin; outside that window the removal ratio is exactly 1.
        """
        new = StationOpacities.__new__(StationOpacities)
        new.station = self.station
        new.n_ap = self.n_ap
        new.density = self.density
        new.ox, new.oy = self.ox[sx, sy], self.oy[sx, sy]
        new.dirs = self.dirs[sx, sy]
        new.X_sub, new.X = self.X_sub[sx, sy], self.X[sx, sy]
        gx, gy = self.slices
        new.slices = (slice(gx.start + sx.start, gx.start + sx.stop),
                      slice(gy.start + sy.start, gy.start + sy.stop))
        new.tx, new.ty = self.tx[sx, sy], self.ty[sx, sy]
        return new


def void_ratio_map(station, box, survival, opac, n_ang=4, rho=2.3,
                   strict_range=False):
    """<S(X - dX)/S(X)> per bin, averaged over aperture and sub-directions.

    All angles here are *sampled* directions (the void removes rock along the
    straight path).  ``opac`` is a :class:`StationOpacities` covering the void
    window (or the whole station).  Returns ``(R, dx_eff, rng)`` on the station
    grid, where ``rng`` is the S(X) range check of every evaluated X and
    X - dX (``strict_range`` raises when any is extrapolated).
    """
    tx = opac.tx[..., None, None]           # (nx, ny, 1, 1)
    ty = opac.ty[..., None, None]
    half = 0.5 * (station.edges[1] - station.edges[0])
    g = (np.arange(n_ang) + 0.5) / n_ang - 0.5
    gx, gy = np.meshgrid(g, g, indexing="ij")
    gx, gy = gx.ravel(), gy.ravel()
    shp = opac.X_sub.shape + (len(gx),)
    TX = np.broadcast_to(tx + half * gx, shp)
    TY = np.broadcast_to(ty + half * gy, shp)
    O = np.broadcast_to(opac.origins()[..., None, :],
                        shp + (3,)).reshape(-1, 3)
    # directions for the (aperture-free) angular sub-directions, same offset
    U = station.world_dirs(TX.reshape(-1), TY.reshape(-1))
    U = U.reshape(shp + (3,)).reshape(-1, 3)
    chord = box.chord(O, U).reshape(shp)
    dx = rho * chord
    Xs = np.broadcast_to(opac.X_sub[..., None], shp)
    # world zenith (E07: identical to the detector zenith at zero tilt)
    ct = np.cos(station.theta_phi(TX, TY)[0])
    rng = survival.check_range(Xs.ravel(), dx.ravel(),
                               warn_fraction=(0.0 if strict_range else None))
    ratio = survival.ratio(Xs.reshape(-1), dx.reshape(-1),
                           ct.reshape(-1)).reshape(shp)
    R = ratio.mean(axis=tuple(range(ratio.ndim - 2, ratio.ndim)))
    dx_eff = dx.mean(axis=tuple(range(dx.ndim - 2, dx.ndim)))
    return R, dx_eff, rng


def void_template(station, box, survival, kernel, opac, n_ang=4, rho=2.3,
                  r0=None, margin_bins=2, msc=None, window_mask=None,
                  strict_range=False):
    """Delta-rate template [Hz] on the reco grid for one void.

    The chain is ``K (M (r0_sampled (R - 1)))``: both kernels are applied, so
    the template lives in the same space as the measured paired maps.  ``msc``
    may be ``None`` (no MSc smearing; the old behaviour, flagged in the
    output).  ``window_mask`` is the generator's hard window in *sampled*
    space (for E03 windows); ``opac`` must cover at least the void's angular
    footprint plus the kernel margin; the returned map is on the full station
    grid.
    """
    # angular position of the void centre in the detector frame (E07: the
    # world -> detector map is R^T d; the pre-E07 code applied R, which is
    # only invisible for voids on the detector axis)
    tx0, ty0 = station.local_slopes(box.centre)
    dist = float(np.linalg.norm(box.centre - station.origin))
    rad_deg = box.angular_radius(dist)
    half_deg = 0.5 * station.bin_deg
    radius_bins = int(math.ceil((rad_deg + half_deg) / station.bin_deg)) \
        + margin_bins
    # evaluate only the void footprint + kernel margin: outside it the ratio
    # is exactly 1 (chord = 0), so this is a pure speed fix (E03 dense grid)
    wx, wy = station.window(tx0, ty0, radius_bins)
    ox, oy = opac.slices
    lx = slice(max(wx.start, ox.start), min(wx.stop, ox.stop))
    ly = slice(max(wy.start, oy.start), min(wy.stop, oy.stop))
    if lx.start >= lx.stop or ly.start >= ly.stop:
        raise ValueError("opacity window does not cover the void footprint")
    sub = opac.subset(slice(lx.start - ox.start, lx.stop - ox.start),
                      slice(ly.start - oy.start, ly.stop - oy.start))
    R, dx_eff, rng = void_ratio_map(station, box, survival, sub, n_ang=n_ang,
                                    rho=rho, strict_range=strict_range)
    full = np.ones((station.n, station.n))
    full[lx, ly] = R
    if r0 is None:
        r0 = null_rate_map(station, survival, opac_full_x(station, opac))
    src = r0 * (full - 1.0)
    if window_mask is not None:
        src = src * np.asarray(window_mask, float)
    if msc is not None:
        src = msc.apply(src, station)
    mu = kernel.apply(src, station, opac_full_x(station, opac))
    return {"mu_hz": mu, "ratio": full, "dx_eff_mwe": dx_eff,
            "window": (lx, ly), "radius_bins": radius_bins,
            "angular_radius_deg": rad_deg, "direction_tan": [tx0, ty0],
            "distance_m": dist,
            "msc": ("none (legacy: sampled-space source, no MSc convolution)"
                    if msc is None else
                    f"{msc.kind}: sigma {math.degrees(math.atan(msc.sigma0)):.2f}"
                    " deg 2-D at X0"),
            "x_range": rng}


def opac_full_x(station, opac):
    """Station X map with the un-sampled bins filled by the window median."""
    full = np.full((station.n, station.n), np.nan)
    sx, sy = opac.slices
    full[sx, sy] = opac.X
    med = np.nanmedian(full)
    return np.where(np.isfinite(full), full, med)

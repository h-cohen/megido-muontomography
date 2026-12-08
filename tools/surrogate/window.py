#!/usr/bin/env python3
"""E03 angular windows: generator window, analysed bins, nested-window check.

The Geant4 generator (``sim/src/MuonFlux.cc``, ``MuonFlux::Sample``) samples
the Guan flux restricted to

    theta in [theta_min, theta_max],  phi in [phi_min, phi_max]

in the *site* frame (X east, Y north, Z up; phi measured from north towards
east, the convention of the ntuple's ``theta0_deg``/``phi0_deg``), and the run
action normalises the exposure as

    T = N / (Phi_window * A_disk),   Phi_window = integral over the window

with the same quadrature as the unrestricted generator, so ``Phi_window`` is
exact for the tabulated flux model (no acceptance/rejection).

Why the window needs bookkeeping: S01 review r1 (issue 1) measured that a
hard generator cut depletes reco bins up to ~3 deg *inside* the cut (MSc
moves arrival directions across it) and fills bins up to ~15 deg *outside*
it.  The E03 analysis therefore keeps only bins well inside every window edge
and requires the window to extend beyond the analysed region.  This module
holds that rule (:data:`INSET_DEG`, :data:`MARGIN_DEG`), the bin selection
(:func:`analyse_slice`) and the nested-window consistency check
(:func:`nested_window_check`): the same anchor with the window widened by
``+5 deg`` must give the same paired difference Δr in the analysed bins.

Nothing here runs Geant4 or reads ntuples.
"""

from __future__ import annotations

import math
import os
import sys
from dataclasses import dataclass

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "tools", "analysis"))

import e01_maps as em  # noqa: E402  (single source for the flux model)

__all__ = ["Window", "anchor_window", "window_flux_integral", "analyse_slice",
           "nested_window_check", "rate_and_variance", "INSET_DEG",
           "MARGIN_DEG", "E_MIN_GEV"]

E_MIN_GEV = 7.4499          # generator cut of the E02/S01/E03 runs
E_MAX_GEV = 1.0e4

#: reco bins closer than this to a window edge are discarded (S01-r1 issue 1:
#: depletion extends ~3 deg inside the cut; 5 deg leaves margin).
INSET_DEG = 5.0
#: the window must extend at least this far beyond the analysed region
#: (S01-r1 issue 1: bins up to ~15 deg outside a cut are filled, so the
#: analysed region is kept well inside; the spec's planning number).
MARGIN_DEG = 8.0


@dataclass(frozen=True)
class Window:
    """A (theta, phi) rectangle of the site frame, degrees.

    ``phi_min_deg < phi_max_deg`` with no wrap-around; ``theta`` in
    ``[0, 90]``.  The same numbers are the generator window (cfg keys
    ``gen_window_theta_min_deg`` ...) and the analysis window.
    """

    theta_min_deg: float
    theta_max_deg: float
    phi_min_deg: float
    phi_max_deg: float

    def __post_init__(self):
        if not (0.0 <= self.theta_min_deg < self.theta_max_deg <= 90.0):
            raise ValueError("window needs 0 <= theta_min < theta_max <= 90 deg")
        if not (0.0 <= self.phi_min_deg < self.phi_max_deg <= 360.0):
            raise ValueError("window needs 0 <= phi_min < phi_max <= 360 deg "
                             "(no wrap-around)")

    # -- derived quantities ------------------------------------------------
    @property
    def is_default(self) -> bool:
        return (self.theta_min_deg == 0.0 and self.phi_min_deg == 0.0
                and self.phi_max_deg == 360.0)

    @property
    def dphi_deg(self) -> float:
        return self.phi_max_deg - self.phi_min_deg

    @property
    def solid_angle_sr(self) -> float:
        return (math.radians(self.dphi_deg)
                * (math.cos(math.radians(self.theta_min_deg))
                   - math.cos(math.radians(self.theta_max_deg))))

    def widened(self, deg: float) -> "Window":
        """The window grown by ``deg`` on every side (clipped to the sky)."""
        return Window(max(self.theta_min_deg - deg, 0.0),
                      min(self.theta_max_deg + deg, 90.0),
                      max(self.phi_min_deg - deg, 0.0),
                      min(self.phi_max_deg + deg, 360.0))

    def analysed(self, inset_deg: float = MARGIN_DEG) -> "Window":
        """The analysed region: ``inset_deg`` inside every window edge."""
        return Window(self.theta_min_deg + inset_deg,
                      self.theta_max_deg - inset_deg,
                      self.phi_min_deg + inset_deg,
                      self.phi_max_deg - inset_deg)

    def contains(self, theta_deg, phi_deg, inset_deg: float = 0.0):
        """Boolean mask of directions inside the window (optionally inset)."""
        t = np.asarray(theta_deg, float)
        p = np.asarray(phi_deg, float)
        return ((t >= self.theta_min_deg + inset_deg)
                & (t <= self.theta_max_deg - inset_deg)
                & (p >= self.phi_min_deg + inset_deg)
                & (p <= self.phi_max_deg - inset_deg))

    def as_dict(self) -> dict:
        return {"theta_min_deg": self.theta_min_deg,
                "theta_max_deg": self.theta_max_deg,
                "phi_min_deg": self.phi_min_deg,
                "phi_max_deg": self.phi_max_deg}

    @classmethod
    def from_dict(cls, d) -> "Window":
        return cls(float(d["theta_min_deg"]), float(d["theta_max_deg"]),
                   float(d["phi_min_deg"]), float(d["phi_max_deg"]))


def anchor_window(theta_c_deg, phi_deg, half_theta_deg=20.0,
                  half_phi_deg=20.0, widen_deg=0.0) -> Window:
    """Window around a direction, ``+-half`` in theta and phi (degrees).

    ``widen_deg`` grows it for the nested-window check (spec: +5 deg).
    """
    h = float(half_theta_deg) + float(widen_deg)
    hp = float(half_phi_deg) + float(widen_deg)
    return Window(max(theta_c_deg - h, 0.0), min(theta_c_deg + h, 90.0),
                  max(phi_deg - hp, 0.0), min(phi_deg + hp, 360.0))


def window_flux_integral(win: Window, e_min_gev: float = E_MIN_GEV,
                         e_max_gev: float = E_MAX_GEV, n_t: int = 360,
                         n_e: int = 400) -> float:
    """Flux through a perpendicular disk integrated over the window.

    Same quadrature as ``sim/src/MuonFlux.cc``: theta cells with the exact
    solid-angle factor ``dphi (cos t_i - cos t_{i+1})`` and log-E cells with
    the geometric mid-point.  Units: cm^-2 s^-1.
    """
    th = np.linspace(math.radians(win.theta_min_deg),
                     math.radians(win.theta_max_deg), n_t + 1)
    log_e = np.linspace(math.log(e_min_gev), math.log(e_max_gev), n_e + 1)
    e0, e1 = np.exp(log_e[:-1]), np.exp(log_e[1:])
    emid = np.sqrt(e0 * e1)
    dphi = math.radians(360.0) if win.is_default else math.radians(win.dphi_deg)
    total = 0.0
    for i in range(n_t):
        c0, c1 = math.cos(th[i]), math.cos(th[i + 1])
        spec = float(np.sum(em.muon_intensity(emid, math.cos(0.5 * (th[i] + th[i + 1])))
                            * (e1 - e0)))
        total += spec * (dphi * (c0 - c1))
    return float(total)


def analyse_slice(win: Window, theta_edges_deg, phi_edges_deg,
                  inset_deg: float = MARGIN_DEG):
    """Bin ranges ``((i0, i1), (j0, j1))`` of the analysed region.

    A bin is analysed when its centre is at least ``inset_deg`` inside every
    window edge (index ranges are half-open).  Raises ``ValueError`` when the
    window is too small, or when a window edge crosses the bin grid so that
    no bin satisfies the rule.
    """
    te = np.asarray(theta_edges_deg, float)
    pe = np.asarray(phi_edges_deg, float)
    tc = 0.5 * (te[:-1] + te[1:])
    pc = 0.5 * (pe[:-1] + pe[1:])
    mt = ((tc >= win.theta_min_deg + inset_deg)
          & (tc <= win.theta_max_deg - inset_deg))
    mp = (pc >= win.phi_min_deg + inset_deg) & (pc <= win.phi_max_deg - inset_deg)
    if not mt.any() or not mp.any():
        raise ValueError(
            f"window {win.as_dict()} has no bin centre >= {inset_deg} deg "
            "inside every edge; use a wider window or a finer grid")
    it = np.flatnonzero(mt)
    ip = np.flatnonzero(mp)
    return (int(it[0]), int(it[-1]) + 1), (int(ip[0]), int(ip[-1]) + 1)


def rate_and_variance(counts, exposure_s):
    """Poisson rate [1/s] and its variance for counts over an exposure."""
    n = np.asarray(counts, float)
    t = float(exposure_s)
    return n / t, n / (t * t)


def nested_window_check(dr_narrow, dr_wide, var_narrow, var_wide,
                        win_narrow: Window, win_wide: Window,
                        theta_edges_deg, phi_edges_deg,
                        inset_deg: float = MARGIN_DEG, n_sigma: float = 3.0,
                        max_chi2_dof: float = 1.5) -> dict:
    """Do two windows give the same Δr in the analysed bins?

    ``dr_narrow`` / ``dr_wide`` are per-bin paired differences (void minus
    reference, rate units) with variances ``var_narrow`` / ``var_wide`` on
    the (theta, phi) grid; the wide window must contain the accepted region
    of the narrow one.  Returns the chi-square of
    ``(dr_narrow - dr_wide) / sqrt(var_narrow + var_wide)`` over the analysed
    bins of the *narrow* window, its p-value, the largest single-bin |z| and
    a pass flag (chi2/dof <= ``max_chi2_dof`` and max |z| < ``n_sigma``).

    The requirement is deliberately loose on chi2/dof: the two exposures are
    independent samples, and a common systematic (rock density, flux
    normalisation) cancels in Δr only if both windows share it.
    """
    from scipy import stats

    (i0, i1), (j0, j1) = analyse_slice(win_narrow, theta_edges_deg,
                                       phi_edges_deg, inset_deg)
    # the wide window must analyse at least the same bins
    (k0, k1), (l0, l1) = analyse_slice(win_wide, theta_edges_deg, phi_edges_deg,
                                       inset_deg)
    if not (k0 <= i0 and k1 >= i1 and l0 <= j0 and l1 >= j1):
        raise ValueError("the wide window does not cover the analysed bins of "
                         "the narrow window")
    d = np.asarray(dr_narrow, float)[i0:i1, j0:j1]
    dw = np.asarray(dr_wide, float)[i0:i1, j0:j1]
    v = (np.asarray(var_narrow, float)[i0:i1, j0:j1]
         + np.asarray(var_wide, float)[i0:i1, j0:j1])
    use = np.isfinite(d) & np.isfinite(dw) & (v > 0)
    if not use.any():
        raise ValueError("no finite bin in the analysed region")
    z = (d[use] - dw[use]) / np.sqrt(v[use])
    chi2 = float(np.sum(z * z))
    dof = int(z.size)
    return {"n_bins": dof,
            "chi2": chi2,
            "dof": dof,
            "chi2_dof": chi2 / max(dof, 1),
            "p_value": float(stats.chi2.sf(chi2, dof)) if dof else float("nan"),
            "max_abs_z": float(np.max(np.abs(z))),
            "mean_z": float(np.mean(z)),
            "bins": [[i0, i1], [j0, j1]],
            "ok": bool(chi2 / max(dof, 1) <= max_chi2_dof
                       and np.max(np.abs(z)) < n_sigma)}

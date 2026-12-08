#!/usr/bin/env python3
"""Flux, geometric acceptance and survival for the E06 survey.

The physics inputs are reused, not re-implemented: the Guan et al. (2015)
sea-level intensity and its quadrature come from
``tools/analysis/e01_maps.py`` (update both together).  The Geant4 survival
curve is measured, not assumed, from an E02 reference ntuple: for a sky bin
the run gives the detected rate, the generator's angular probability gives
the number of muons that were thrown at the bin, and the ratio to the
geometric acceptance is the probability that a muon crosses the hill.

Nothing here is calibrated: rates are Guan-flux generator units until C01
(`experiments/specs/C01_flux_calibration.md`) fixes the normalisation.
"""

from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "tools", "analysis"))

import e01_maps as em  # noqa: E402  (single source for the flux model)

__all__ = ["flux_integral", "angular_probability", "acceptance_area",
           "bin_solid_angle", "bin_flux", "survival_csda",
           "survival_from_ntuple", "SurvivalCurve", "DET_HALF", "LAYER_GAP",
           "ACTIVE"]

# detector geometry used for the acceptance (configs/geometry/*.cfg)
DET_HALF = np.array([0.22, 0.22, 0.217])     # envelope half sizes [m]
LAYER_GAP = 0.377                            # layer 0 -> layer 3 [m]
LAYER_Z = np.array([0.0, 0.062, 0.315, 0.377])   # layer planes in the envelope
ACTIVE = np.array([0.384, 0.400])            # active width x bar length [m]


def union_layer_area(tx, ty):
    """Exact projected area [m^2] of the union of the four layer footprints.

    The ntuple records a row when *any* bar has edep > 0, so the relevant
    area is the union of the four 0.384 x 0.400 m layer sheets, displaced by
    tan(theta) x layer height along the track (their projections overlap
    partially).  Rectangles are identical and the displacements are
    collinear, so a 1-D sweep in x is exact: in each x strip the union of the
    y intervals is ``h + (max dy - min dy)`` over the active layers.
    """
    tx = np.asarray(tx, float)
    ty = np.asarray(ty, float)
    shape = tx.shape
    tx = tx.ravel()
    ty = ty.ravel()
    dx = tx[:, None] * LAYER_Z[None, :]                 # (n, 4)
    dy = ty[:, None] * LAYER_Z[None, :]
    w, h = ACTIVE
    n = len(tx)
    lo = np.sort(np.concatenate([dx, dx + w], axis=1), axis=1)   # (n, 8)
    width = np.diff(lo, axis=1)                                 # 7 strips
    mid = 0.5 * (lo[:, 1:] + lo[:, :-1])                        # (n, 7)
    act = ((dx[:, None, :] <= mid[:, :, None] + 1e-12) &
           (dx[:, None, :] + w >= mid[:, :, None] - 1e-12))     # (n,7,4)
    dys = np.sort(np.where(act, dy[:, None, :], np.inf), axis=2)
    with np.errstate(invalid="ignore"):
        gap = dys[:, :, 1:] - dys[:, :, :-1]
    gap = np.where(np.isfinite(gap), np.clip(gap, 0.0, h), 0.0)
    union_y = h + gap.sum(axis=2)
    area = (width * union_y).sum(axis=1)
    return area.reshape(shape) if shape else area[0]
E_MIN_GEV = 7.4499                           # generator cut of the E02 runs


def flux_integral(theta_max_deg, e_min_gev=E_MIN_GEV, e_max_gev=1.0e4):
    """Guan integral [cm^-2 s^-1] over theta < theta_max, same quadrature as
    sim/src/MuonFlux.cc."""
    return em.flux_integral(theta_max_deg, e_min_gev, e_max_gev)


def angular_probability(theta_edges_deg, phi_edges_deg, theta_max_deg,
                        e_min_gev=E_MIN_GEV):
    """P(bin) of the E02 generator: flux-weighted solid-angle fraction."""
    return em.angular_probability(theta_edges_deg, phi_edges_deg, e_min_gev,
                                  theta_max_deg)


def bin_solid_angle(theta_edges_rad, phi_edges_rad):
    """dOmega per (theta, phi) bin, shape (n_theta, n_phi)."""
    ct = np.cos(np.asarray(theta_edges_rad))
    d_omega = 2.0 * np.pi * (ct[:-1] - ct[1:])          # per theta ring
    d_phi = np.diff(np.asarray(phi_edges_rad))
    return d_omega[:, None] * (d_phi / (2.0 * np.pi))[None, :]


def bin_intensity(theta_edges_deg, e_min_gev=E_MIN_GEV):
    """[cm^-2 s^-1 sr^-1] energy-integrated intensity at each theta bin
    centre (depends on theta only; the flux is azimuthally symmetric)."""
    th = np.radians(np.asarray(theta_edges_deg, dtype=float))
    log_e = np.linspace(math.log(e_min_gev), math.log(1.0e4), 401)
    em_lo, em_hi = np.exp(log_e[:-1]), np.exp(log_e[1:])
    e_mid = np.sqrt(em_lo * em_hi)
    cos_t = np.cos(0.5 * (th[:-1] + th[1:]))
    return np.array([float(np.sum(em.muon_intensity(e_mid, c) * (em_hi - em_lo)))
                     for c in cos_t])


def acceptance_area_any(tx, ty, theta):
    """Projected area [m^2] for the ntuple's detection condition ("any bar
    has edep > 0"): the union of the four layer footprints, projected."""
    return union_layer_area(tx, ty) * np.cos(theta)


def acceptance_area(tx, ty, theta):
    """Straight-line 4-layer geometric acceptance [m^2].

    A straight track at slopes (tx, ty) in the detector frame enters layer 0
    and must still be inside the active area (0.384 x 0.400 m) one layer gap
    later; the overlap area, projected on the plane normal to the track, is
    the effective area.  This is the geometric part only: digitisation and
    the 4-of-4 selection are not applied (E01 R4 measured A_eff lower by a
    factor that E01 badges as biased; absolute rates stay uncalibrated).
    """
    dx = np.abs(np.asarray(tx, dtype=float)) * LAYER_GAP
    dy = np.abs(np.asarray(ty, dtype=float)) * LAYER_GAP
    overlap = np.maximum(ACTIVE[0] - dx, 0.0) * np.maximum(ACTIVE[1] - dy, 0.0)
    return overlap * np.cos(theta)


def survival_csda(x_mwe, cos_theta):
    """Analytic CSDA survival S(X) = flux above the range threshold.

    Used only where the Geant4 null has no data; labelled "analytic" in every
    artifact.  ``x_mwe`` in m.w.e. (= g/cm^2 / 100).
    """
    x = np.atleast_1d(np.asarray(x_mwe, dtype=float)) * 100.0     # g/cm2
    shape = x.shape
    x = x.ravel()
    c = np.broadcast_to(np.atleast_1d(np.asarray(cos_theta, dtype=float)),
                        shape).ravel()
    out = np.zeros(len(x))
    for k in range(len(x)):
        s = em.survival_probability(x[k], c[k], e_min_gev=E_MIN_GEV)
        out[k] = float(np.ravel(s)[0])
    return out.reshape(shape)


class MeasuredSurvival:
    """Survival S(X, cos theta) = CSDA shape x Geant4 correction k(X).

    ``k`` is the counts-weighted ratio of the per-bin survival measured in an
    E02 reference ntuple (``survival_from_ntuple``) to the analytic CSDA
    survival at the same X and theta, binned in X and interpolated.  Beyond
    the measured X range k is held constant, i.e. the shape is the analytic
    CSDA one and only its normalisation comes from Geant4.
    """

    def __init__(self, k_x, k_val, k_err, x_max_data, source_run, n_bins,
                 theta_max_deg):
        self.k_x = np.asarray(k_x, float)
        self.k_val = np.asarray(k_val, float)
        self.k_err = np.asarray(k_err, float)
        self.x_max_data = float(x_max_data)
        self.source_run = source_run
        self.n_bins = int(n_bins)
        self.theta_max_deg = float(theta_max_deg)

    def k(self, x_mwe):
        x = np.atleast_1d(np.asarray(x_mwe, float))
        return np.interp(x, self.k_x, self.k_val, left=self.k_val[0],
                         right=self.k_val[-1])

    def __call__(self, x_mwe, cos_theta=None):
        x = np.atleast_1d(np.asarray(x_mwe, float))
        c = 0.9 if cos_theta is None else cos_theta
        c = np.broadcast_to(np.asarray(c, float), x.shape)
        a = np.zeros(x.shape)
        for v in np.unique(c):
            m = c == v
            a[m] = survival_csda(x[m], v)
        return a * self.k(x)

    def source(self, x_mwe):
        x = np.atleast_1d(np.asarray(x_mwe, float))
        return np.where(x <= self.x_max_data, "geant4-anchored",
                        "analytic-extrapolated")

    def to_dict(self):
        return {"model": "csda_shape x geant4_correction",
                "k_x_mwe": self.k_x.tolist(),
                "k": self.k_val.tolist(), "k_err": self.k_err.tolist(),
                "x_max_data_mwe": self.x_max_data,
                "source_run": self.source_run,
                "n_survival_bins": self.n_bins,
                "theta_max_deg": self.theta_max_deg}

    @classmethod
    def from_dict(cls, d):
        """Rebuild from a ``survey_summary.json`` survival record."""
        return cls(d["k_x_mwe"], d["k"], d.get("k_err", [0] * len(d["k"])),
                   d["x_max_data_mwe"], d.get("source_run", ""),
                   d.get("n_survival_bins", 0), d.get("theta_max_deg", 0.0))


def measured_survival(run_dir, theta_edges_deg, phi_edges_deg, theta_max_deg,
                      disk_radius_m, n_gen, n_k_bins=6, min_counts=25,
                      e_min_gev=E_MIN_GEV):
    """Build a :class:`MeasuredSurvival` from an E02 reference run."""
    x, s, n, rows = survival_from_ntuple(
        f"{run_dir}/sim/rock.root", f"{run_dir}/sim/rock.root.summary.txt",
        theta_edges_deg, phi_edges_deg, theta_max_deg, disk_radius_m, n_gen,
        min_counts=min_counts, e_min_gev=e_min_gev)
    thc = np.radians(np.array([r["theta_deg"] for r in rows]))
    ana = survival_csda(x, np.cos(thc))
    ratio = s / np.maximum(ana, 1e-30)
    order = np.argsort(x)
    x, ratio, n, thc = x[order], ratio[order], n[order], thc[order]
    q = np.quantile(x, np.linspace(0, 1, n_k_bins + 1))
    kx, kv, ke = [], [], []
    for a, b in zip(q[:-1], q[1:]):
        m = (x >= a) & (x <= b)
        if m.sum() < 3:
            continue
        kx.append(float(np.average(x[m], weights=n[m])))
        kv.append(float(np.median(ratio[m])))
        ke.append(float(np.median(1.253 * np.abs(ratio[m] - np.median(ratio[m]))
                                   / np.sqrt(np.maximum(m.sum(), 1)))))
    return MeasuredSurvival(kx, kv, ke, float(x.max()), run_dir, len(rows),
                            theta_max_deg)


def survival_from_ntuple(root_path, summary_path, theta_edges_deg,
                         phi_edges_deg, theta_max_deg, disk_radius_m,
                         n_gen, min_counts=20, e_min_gev=E_MIN_GEV):
    """Measure S(X) from an E02 reference ntuple.

    Per sky bin: A_eff = N_det * A_disk / (N_gen * P_bin) [cm^2], and
    S = A_eff / A_geo.  Returns ``(table, rows)``; rows is a list of per-bin
    dicts for the notes and figures.
    """
    import uproot

    t = uproot.open(root_path)["events"]
    d = t.arrays(["theta_true_deg", "phi_true_deg", "opacity_before_mwe",
                  "rock_before_m"], library="np")
    th = d["theta_true_deg"]
    ph = d["phi_true_deg"]
    op = d["opacity_before_mwe"]
    h, _, _ = np.histogram2d(th, ph, bins=[theta_edges_deg, phi_edges_deg])
    p_bin = angular_probability(theta_edges_deg, phi_edges_deg, theta_max_deg,
                                e_min_gev)
    a_disk = math.pi * (disk_radius_m * 100.0) ** 2          # cm2
    thc = np.radians(0.5 * (theta_edges_deg[:-1] + theta_edges_deg[1:]))
    phc = np.radians(0.5 * (phi_edges_deg[:-1] + phi_edges_deg[1:]))
    T, P = np.meshgrid(thc, phc, indexing="ij")
    tx = np.tan(T) * np.sin(P)
    ty = np.tan(T) * np.cos(P)
    a_geo = acceptance_area_any(tx, ty, T) * 1.0e4           # m2 -> cm2
    rows = []
    op_bin = np.full(h.shape, np.nan)
    for i in range(len(thc)):
        for j in range(len(phc)):
            n = int(h[i, j])
            if n == 0:
                continue
            m = ((th >= theta_edges_deg[i]) & (th < theta_edges_deg[i + 1]) &
                 (ph >= phi_edges_deg[j]) & (ph < phi_edges_deg[j + 1]))
            op_bin[i, j] = float(np.mean(op[m]))
            if n < min_counts or p_bin[i, j] <= 0:
                continue
            a_eff = n * a_disk / (n_gen * p_bin[i, j])
            rows.append({"theta_bin": i, "phi_bin": j,
                         "theta_deg": float(np.degrees(thc[i])),
                         "phi_deg": float(np.degrees(phc[j])),
                         "n": n, "x_mwe": float(op_bin[i, j]),
                         "A_eff_cm2": float(a_eff),
                         "A_geo_cm2": float(a_geo[i, j]),
                         "S": float(a_eff / a_geo[i, j])})
    x = np.array([r["x_mwe"] for r in rows])
    s = np.array([r["S"] for r in rows])
    n = np.array([r["n"] for r in rows], dtype=float)
    return x, s, n, rows

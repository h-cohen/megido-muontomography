#!/usr/bin/env python3
"""Angular migration kernels measured on the Geant4 null ntuples.

Two kernels are needed, because the generator cuts the *sampled* direction and
the ntuple ``theta_true_deg`` is the *arrival* direction at the detector
envelope (after multiple scattering through the rock):

``K`` (arrival -> reco)
    digitisation/resolution.  Estimated from the 3e6 full-acceptance null (the
    two E02 null ntuples).  The kernel is the *empirical* distribution of
    ``reco - arrival`` slopes in detector-frame tan coordinates, binned at the
    station's own bin width (so the discrete kernel already contains the
    angular-bin average, which matters at the 3 deg scale where the resolution
    is ~2.3 deg).

``M`` (sampled -> arrival)
    multiple scattering through the rock.  Same construction from
    ``arrival - sampled`` slopes, selected by the *sampled* zenith angle.  The
    generator's hard angular cut must be applied in this (sampled) space before
    ``M``; convolving the analytic flux with ``M`` then puts the model in the
    same space as the measured ``theta_true_deg`` map and rolls the cut edge
    off exactly as Geant4 does (S01 review r1 issue 1).

Both widths are reported as a function of the opacity X (a linear fit);
``M``'s width is genuinely X-dependent, ``K``'s is not.
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "tools/analysis"))

import void_detection as vd  # noqa: E402

__all__ = ["build_kernel", "build_msc_kernel", "Kernel", "null_tracks"]

NULL_FILES = ("runs/E02_amendA/fullacc_ref/digi/tracks.npz",
              "runs/E02_fullacc_ext/digi/tracks.npz")


def null_tracks(paths=NULL_FILES, sample="mip", azimuth_deg=None,
                tilt_deg=0.0, tilt_dir=1):
    """Sampled, truth (arrival) and reco tan coords, and opacity.

    ``theta0_deg``/``phi0_deg`` are the generator's sampled direction
    (``MuonFlux::Sample``), ``theta_true_deg``/``phi_true_deg`` the arrival
    direction at the envelope, and ``theta_deg``/``phi_deg`` the reconstructed
    direction.  ``tilt_deg``/``tilt_dir`` describe the station whose ntuple
    this is (E07: the world -> detector map then includes the tilt); the
    defaults reproduce the historical azimuth-only mapping.
    """
    az = vd.DET_AZIMUTH_DEG if azimuth_deg is None else float(azimuth_deg)
    tx_t, ty_t, tx_r, ty_r, tx_s, ty_s, X = [], [], [], [], [], [], []
    exposure = 0.0
    for p in paths:
        tr = vd.load_tracks(os.path.join(ROOT, p))
        m = vd.sample_mask(tr, sample)

        def slopes(th_key, ph_key):
            a = np.radians(np.asarray(tr[th_key], float)[m])
            b = np.radians(np.asarray(tr[ph_key], float)[m])
            if tilt_deg == 0.0:
                b = b - math.radians(az)
                return np.tan(a) * np.sin(b), np.tan(a) * np.cos(b)
            u = np.stack([np.sin(a) * np.sin(b), np.sin(a) * np.cos(b),
                          np.cos(a)], axis=-1)
            d = vd.to_detector_frame(u, az, tilt_deg, tilt_dir)
            return d[..., 0] / d[..., 2], d[..., 1] / d[..., 2]

        a, b = slopes("theta_true_deg", "phi_true_deg")
        tx_t.append(a)
        ty_t.append(b)
        c, d = slopes("theta_deg", "phi_deg")
        tx_r.append(c)
        ty_r.append(d)
        e, f = slopes("theta0_deg", "phi0_deg")
        tx_s.append(e)
        ty_s.append(f)
        X.append(np.asarray(tr["opacity_before_mwe"], float)[m])
        exposure += float(tr["_meta"]["exposure_s"])

    def zenith(a, b):
        return np.degrees(np.arctan(np.hypot(np.concatenate(a),
                                             np.concatenate(b))))

    return {"tx_true": np.concatenate(tx_t), "ty_true": np.concatenate(ty_t),
            "tx_reco": np.concatenate(tx_r), "ty_reco": np.concatenate(ty_r),
            "tx_sampled": np.concatenate(tx_s),
            "ty_sampled": np.concatenate(ty_s),
            "x_mwe": np.concatenate(X),
            "theta_true_deg": zenith(tx_t, ty_t),
            "theta_sampled_deg": zenith(tx_s, ty_s),
            "exposure_s": exposure}


class Kernel:
    """Empirical stationary migration kernel on the station's tan grid."""

    def __init__(self, dtx, dty, sigma0, sigma1, x0, tail_frac, tail_sigma,
                 fit=None, theta_group_deg=None, kind="arrival-reco"):
        self.dtx = np.asarray(dtx, float)
        self.dty = np.asarray(dty, float)
        self.theta_group_deg = (None if theta_group_deg is None
                                else np.asarray(theta_group_deg, float))
        self.kind = str(kind)
        self.sigma0 = float(sigma0)
        self.sigma1 = float(sigma1)
        self.x0 = float(x0)
        self.tail_frac = float(tail_frac)
        self.tail_sigma = float(tail_sigma)
        self.fit = fit or {}
        self._cache = {}

    # backwards-compatible alias: the group is selected by a zenith angle
    @property
    def theta_true_deg(self):
        return self.theta_group_deg

    # -- widths --------------------------------------------------------
    def sigma(self, x_mwe):
        x = np.asarray(x_mwe, float)
        return np.maximum(self.sigma0 + self.sigma1 * (x - self.x0), 1e-4)

    def histogram(self, step, n_half=None, theta_range=None):
        """Normalised discrete kernel at bin width ``step`` (tan units).

        ``theta_range=(lo, hi)`` selects the null events by zenith angle
        (the stored ``theta_group_deg``: sampled for M, arrival for K), which
        captures the (mild) non-stationarity of the response.  ``None`` uses
        all events.
        """
        key = (float(step), n_half, theta_range)
        if key in self._cache:
            return self._cache[key]
        dtx, dty = self.dtx, self.dty
        if theta_range is not None and self.theta_group_deg is not None:
            m = ((self.theta_group_deg >= theta_range[0]) &
                 (self.theta_group_deg < theta_range[1]))
            if m.sum() >= 200:
                dtx, dty = dtx[m], dty[m]
        if n_half is None:
            span = max(float(np.max(np.abs(self.dtx))),
                       float(np.max(np.abs(self.dty))))
            r = int(math.ceil(span / step)) + 1
        else:
            r = int(n_half)
        r = min(max(r, 2), 200)
        ix = np.rint(dtx / step).astype(np.int64) + r
        iy = np.rint(dty / step).astype(np.int64) + r
        n = 2 * r + 1
        ok = (ix >= 0) & (ix < n) & (iy >= 0) & (iy < n)
        h = np.bincount(ix[ok] * n + iy[ok], minlength=n * n).reshape(n, n)
        h = h.astype(float)
        s = h.sum()
        if s <= 0:
            h[r, r] = 1.0
        else:
            h /= s
        self._cache[key] = h
        return h

    THETA_GROUPS = ((0.0, 10.0), (10.0, 20.0), (20.0, 30.0), (30.0, 45.0))

    def apply(self, rate, station, x_map=None):
        """Convolve a true-bin rate map with the empirical kernel.

        The kernel is selected by the source bin's zenith angle (the detector
        response is not perfectly stationary); each source bin uses exactly
        one kernel, so the total rate is conserved.
        """
        from scipy.signal import fftconvolve
        rate = np.asarray(rate, float)
        step = station.edges[1] - station.edges[0]
        theta = np.degrees(np.arctan(np.hypot(station.cx, station.cy)))
        out = np.zeros_like(rate)
        for lo, hi in self.THETA_GROUPS:
            mask = (theta >= lo) & (theta < hi)
            if not mask.any():
                continue
            h = self.histogram(step, theta_range=(lo, hi))
            out += fftconvolve(rate * mask, h, mode="same")
        return np.maximum(out, 0.0)

    # -- parametric alternative ---------------------------------------
    def gaussian_apply(self, rate, station, x_map=None):
        from scipy.ndimage import gaussian_filter
        rate = np.asarray(rate, float)
        if x_map is None:
            x_map = np.full_like(rate, self.x0)
        sig = float(np.median(self.sigma(x_map)))
        step = station.edges[1] - station.edges[0]
        out = gaussian_filter(rate, sigma=sig / step, mode="constant")
        if self.tail_frac > 0:
            out2 = gaussian_filter(rate, sigma=self.tail_sigma / step,
                                   mode="constant")
            out = (1 - self.tail_frac) * out + self.tail_frac * out2
        return out


def _radial_fit(dtx, dty, edges):
    """Core+tail fit to the 2-D radial CDF (circular diagnostic)."""
    r = np.hypot(dtx, dty)
    n = len(r)
    h, _ = np.histogram(r, bins=edges)
    cdf = np.cumsum(h) / max(n, 1)
    from scipy.optimize import least_squares

    def cdf_model(p):
        s, ft, st = np.abs(p[0]), p[1], np.abs(p[2])
        return ((1 - ft) * (1 - np.exp(-0.5 * (edges[1:] / s) ** 2)) +
                ft * (1 - np.exp(-0.5 * (edges[1:] / st) ** 2)))

    s2d = float(np.percentile(r, 68) / 1.51)
    p0 = [s2d, 0.08, 3.0 * s2d]
    res = least_squares(lambda p: cdf_model(p) - cdf, p0,
                        bounds=([0.015, 0.0, 0.04], [0.08, 0.4, 1.0]))
    s, ft, st = abs(res.x[0]), float(res.x[1]), abs(res.x[2])
    return s, ft, st, {"radial_edges": edges.tolist(), "hist": h.tolist(),
                       "p68_2d": s2d,
                       "cdf_rms": float(np.sqrt(np.mean(res.fun ** 2)))}


def _measure_kernel(d, key_a, key_b, theta_key, kind, n_x_bins=4,
                    max_radius_tan=0.25):
    """Generic empirical kernel from ``b - a`` slopes.

    ``theta_key`` selects the null events by the source-side zenith angle
    (``theta_sampled_deg`` for MSc, ``theta_true_deg`` for the detector
    resolution).
    """
    dtx = d[f"tx_{key_b}"] - d[f"tx_{key_a}"]
    dty = d[f"ty_{key_b}"] - d[f"ty_{key_a}"]
    X = d["x_mwe"]
    q = np.quantile(X, np.linspace(0, 1, n_x_bins + 1))
    rows = []
    for a, b in zip(q[:-1], q[1:]):
        m = (X >= a) & (X <= b)
        if m.sum() < 20:
            continue
        sx = float(np.percentile(np.abs(dtx[m]), 68))
        sy = float(np.percentile(np.abs(dty[m]), 68))
        s2d = float(np.percentile(np.hypot(dtx[m], dty[m]), 68) / 1.51)
        rows.append({"x_mwe": float(np.mean(X[m])), "n": int(m.sum()),
                     "sigma_tan_x": sx, "sigma_tan_y": sy,
                     "sigma_tan_2d": s2d})
    xm = np.array([r["x_mwe"] for r in rows])
    s2 = np.array([r["sigma_tan_2d"] for r in rows])
    w = np.array([math.sqrt(r["n"]) for r in rows])
    A = np.stack([np.ones_like(xm), xm - xm.mean()], axis=1)
    beta, *_ = np.linalg.lstsq(A * w[:, None], s2 * w, rcond=None)
    sigma0 = float(beta[0])
    sigma1 = float(beta[1])
    x0 = float(xm.mean())
    edges = np.linspace(0.0, max_radius_tan, 26)
    s_rad, ftail, stail, rad = _radial_fit(dtx, dty, edges)
    kernel = Kernel(dtx, dty, sigma0, sigma1, x0, ftail, max(stail, s_rad),
                    fit={"x_bins": rows, "sigma_fit": [sigma0, sigma1, x0],
                         "radial": {k: v for k, v in rad.items()
                                    if k != "hist"}},
                    theta_group_deg=d[theta_key], kind=kind)
    info = {"kind": kind, "n_events": int(len(dtx)),
            "x_range_mwe": [float(X.min()), float(X.max())],
            "sigma_tan_2d": sigma0, "dsigma_dx": sigma1, "x0_mwe": x0,
            "tail_fraction": ftail, "tail_sigma_tan": stail,
            "core_sigma_tan": s_rad, "p68_2d_tan": rad["p68_2d"],
            "sigma_deg_2d": math.degrees(math.atan(s_rad)),
            "anisotropy_sigma_x_over_y": (
                float(rows[0]["sigma_tan_x"] / rows[0]["sigma_tan_y"])
                if rows else None),
            "x_bins": rows,
            "theta_selection": theta_key,
            "note": ("sampled -> arrival: multiple scattering through the rock; "
                     "the generator cut is hard in this space"
                     if kind == "sampled-arrival" else
                     "arrival -> reco: detector resolution/digitisation") +
                    "; the applied kernel is the empirical 2-D histogram "
                    "binned at the station's bin width (contains the bin "
                    "average); core+tail and sigma(X) are diagnostics"}
    return kernel, info


def build_kernel(paths=NULL_FILES, n_x_bins=4, max_radius_tan=0.25):
    """Measure K (arrival -> reco) and return the kernel plus diagnostics."""
    d = null_tracks(paths)
    return _measure_kernel(d, "true", "reco", "theta_true_deg",
                           "arrival-reco", n_x_bins, max_radius_tan)


def build_msc_kernel(paths=NULL_FILES, n_x_bins=4, max_radius_tan=0.25):
    """Measure M (sampled -> arrival) and return the kernel plus diagnostics."""
    d = null_tracks(paths)
    return _measure_kernel(d, "sampled", "true", "theta_sampled_deg",
                           "sampled-arrival", n_x_bins, max_radius_tan)


def main():
    import json
    kernel, info = build_kernel()
    _, minfo = build_msc_kernel()
    print(json.dumps({"K": info, "M": minfo}, indent=2))

if __name__ == "__main__":
    main()

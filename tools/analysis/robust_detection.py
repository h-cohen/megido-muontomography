#!/usr/bin/env python3
"""E04 robust detection methods on the E02 map grid.

Four methods, all calibrated on toys that contain the full E04 systematics
model (``systematics_model``):

**(a) flat sigma_sys** -- the E02 baseline: independent per-bin model error
``sigma_sys`` (2 %) plus a correlated normalisation term, sliding square
top-hat windows, empirical look-elsewhere threshold.

**(b) profile likelihood** -- the expected map is
``b (1 + sum_k theta_k sigma_k col_k)`` with ``theta_k ~ N(0,1)`` for the
parametric nuisances of ``systematics_model.linear_columns`` (#1, #2, #3,
#5 low-order, #6, #7; #5 and #6 enter linearly with Gaussian priors).  The
covariance is ``V = diag(d) + U U^T`` with ``U[:, k] = b sigma_k col_k``
(counts).  The blind statistic of a window W is the profile-likelihood
ratio for a top-hat amplitude with every nuisance profiled:

    Z_W = (1_W^T V^-1 r) / sqrt(1_W^T V^-1 1_W),   r = n - b,

evaluated with the Sherman-Morrison/Woodbury inverse, and the scan takes the
maximum over the radii and positions.

**(b')** as (b) plus the projected inhomogeneity covariance (#4) as extra
columns (a truncated eigenbasis of the GRF-projected covariance, from an
independent set of realisations).  This is the "correct model" upper bound.

**(c) data-driven smooth background** -- a Poisson log-linear fit of a 2-D
Legendre surface of order ``k`` (registered from null toys only) to the data
itself, then the E02 top-hat scan on the residual map with a data-driven
per-bin excess variance ``sigma_res`` from the Pearson chi-square of the fit.
The signal absorption is the fraction of an injected signal removed by the
fit -- measured, not assumed.

Blind thresholds are empirical (tail-fitted, as E02) from null toys that
contain all systematics, so a method is "calibrated" when the KS gate on the
null p-values passes; the discriminating quantity between methods is the
threshold (i.e. the power at fixed false-alarm rate), not the uniformity.
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "tools"))

import void_detection as vd

__all__ = ["RADII", "SYS_FLAT", "SYS_NORM_FLAT", "legendre_design",
           "poisson_logfit", "FlatScan", "LinearScan", "SmoothFitScan",
           "absorption", "profile_columns", "maxz_of", "blind_summary",
           "l_min_from_power", "METHODS"]

Z3 = 3.0
P_DETECT = 0.5 * math.erfc(Z3 / math.sqrt(2.0))
KS_ALPHA = vd.KS_ALPHA
RADII = (1, 2, 4, 8)
SYS_FLAT = 0.02
SYS_NORM_FLAT = 0.02
METHODS = ("a_flat", "b_profile", "bp_gp", "c_smooth")


# ---------------------------------------------------------------- windows
def _win_sum(m, r):
    return vd._window_sum(m, r)


def _border(shape, r):
    return vd._border_mask(shape, r)


# --------------------------------------------------------- (a) flat sigma
def use_mask(b, min_counts=1.0):
    """Analysis mask: bins with at least ``min_counts`` expected counts.

    The profile-likelihood score of an additive excess weights every bin by
    ``1/b``, which is only Gaussian when ``b`` is not small: a single count in
    a bin with ``b << 1`` would give a standardised residual of ``1/sqrt(b)``
    and destroy the null tail.  Bins whose expectation is below one count are
    therefore excluded from every method's statistic (same mask for all
    methods, so the comparison is clean).
    """
    return np.asarray(b, float) >= float(min_counts)


class FlatScan:
    """Method (a): the E02 flat per-bin systematic scan."""

    name = "a_flat"

    def __init__(self, b, radii=RADII, sigma_sys=SYS_FLAT,
                 sigma_norm=SYS_NORM_FLAT, var_extra=None, mask=None):
        self.shape = np.shape(b)
        self.b = np.clip(np.asarray(b, float).ravel(), 0.0, None)
        self.radii = tuple(int(r) for r in radii)
        self.sigma_sys = float(sigma_sys)
        self.sigma_norm = float(sigma_norm)
        self.mask = (np.ones(self.b.size, bool) if mask is None
                     else np.asarray(mask, bool).ravel())
        self.var_extra = (np.zeros_like(self.b) if var_extra is None
                          else np.asarray(var_extra, float).ravel())
        self._rebuild()

    def _rebuild(self):
        bm = self.b * self.mask
        v = self.var_extra * self.mask
        self.bm = bm.reshape(self.shape)
        self._terms = [vd.window_terms(self.bm, r, v.reshape(self.shape))
                       for r in self.radii]

    def stat_full(self, counts, var_extra=None):
        counts = np.asarray(counts, float).ravel()
        excess = ((counts - self.b) * self.mask).reshape(self.shape)
        best = (-np.inf, None, None, None)
        for rr, (B, B2, V) in zip(self.radii, self._terms):
            S = _win_sum(excess, rr)
            var = B + self.sigma_sys ** 2 * B2 + self.sigma_norm ** 2 * B * B
            if V is not None:
                var = var + V
            valid = _border(self.shape, rr) & (var > 0)
            z = np.full(self.shape, -np.inf)
            z[valid] = S[valid] / np.sqrt(var[valid])
            if np.any(valid):
                k = int(np.argmax(z))
                ij = np.unravel_index(k, z.shape)
                if z[ij] > best[0]:
                    best = (float(z[ij]), rr, ij,
                            float(S[ij] / max(B[ij], 1e-12)))
        return best

    def stat(self, counts, var_extra=None):
        return self.stat_full(counts)[0]

    def zA(self, s, var_extra=None):
        """Asimov Z for the full-map matched filter (E02 formula)."""
        m = self.mask
        return vd.fisher_z(self.b[m], np.asarray(s, float).ravel()[m],
                           self.sigma_sys, self.sigma_norm)


# ------------------------------------------------- (b)/(b') profile scan
def profile_columns(b, names, cols, sigmas):
    """Counts-space nuisance columns ``U[:, k] = b * sigma_k * col_k``."""
    b = np.asarray(b, float).ravel()
    if not len(cols):
        return [], np.zeros((b.size, 0))
    U = np.stack([b * float(s) * np.asarray(c, float).ravel()
                  for c, s in zip(cols, sigmas)], axis=1)
    return names, U


class LinearScan:
    """Profile-likelihood blind scan with Gaussian linearised nuisances.

    ``V = diag(d) + U U^T``; the Woodbury inverse gives the window statistic
    ``Z_W = (1_W^T V^-1 r)/sqrt(1_W^T V^-1 1_W)`` and the matched-filter
    Asimov significance ``sqrt(s^T V^-1 s)``.
    """

    name = "linear"

    def __init__(self, b, U, radii=RADII, var_extra=None, eps=1e-12,
                 mask=None):
        self.shape = np.shape(b)
        self.b = np.clip(np.asarray(b, float).ravel(), 0.0, None)
        self.mask = (np.ones(self.b.size, bool) if mask is None
                     else np.asarray(mask, bool).ravel())
        U = np.asarray(U, float)
        self.U = U.reshape(self.b.size, -1) * self.mask[:, None]
        self.radii = tuple(int(r) for r in radii)
        self.var_extra0 = (np.zeros_like(self.b) if var_extra is None
                           else np.asarray(var_extra, float).ravel())
        self.eps = float(eps)
        self._build(self.var_extra0)

    def _build(self, var_extra):
        d = np.maximum(self.b + np.asarray(var_extra, float), self.eps)
        self.d = d
        invd = 1.0 / d
        self.invd = np.where(self.mask, invd, 0.0)
        K = self.U.shape[1]
        self.G = self.U * self.invd[:, None]                  # D^-1 U
        if K:
            A = np.eye(K) + self.U.T @ self.G
            self.Ainv = np.linalg.inv(A)
            self.M = self.G @ self.Ainv                       # D^-1 U A^-1
        else:
            self.Ainv = np.zeros((0, 0))
            self.M = np.zeros((self.b.size, 0))
        self.terms = []
        iv = self.invd.reshape(self.shape)
        for r in self.radii:
            q = _win_sum(iv, r)
            if K:
                gs = np.stack([_win_sum(self.G[:, k].reshape(self.shape), r)
                               for k in range(K)], axis=-1)
                den = q - np.einsum("ijk,kl,ijl->ij", gs, self.Ainv, gs,
                                    optimize=True)
            else:
                gs = np.zeros(self.shape + (0,))
                den = q.copy()
            self.terms.append((q, gs, den,
                               _border(self.shape, r) & (den > 0)))

    def rebuild(self, var_extra=None):
        self._build(self.var_extra0 if var_extra is None
                    else self.var_extra0 + np.asarray(var_extra, float))

    def _u(self, r):
        r = np.asarray(r, float) * self.mask
        Gi = self.G.T @ r
        return r * self.invd - self.M @ Gi

    def stat_full(self, counts):
        r = np.asarray(counts, float).ravel() - self.b
        u = self._u(r).reshape(self.shape)
        best = (-np.inf, None, None)
        for rr, (q, gs, den, valid) in zip(self.radii, self.terms):
            num = _win_sum(u, rr)
            z = np.full(self.shape, -np.inf)
            z[valid] = num[valid] / np.sqrt(den[valid])
            if np.any(valid):
                k = int(np.argmax(z))
                ij = np.unravel_index(k, z.shape)
                if z[ij] > best[0]:
                    best = (float(z[ij]), rr, ij)
        return best

    def stat(self, counts):
        return self.stat_full(counts)[0]

    def zA(self, s):
        s = np.asarray(s, float).ravel()
        keep = (self.b > 0) & np.isfinite(s) & self.mask
        d = self.d[keep]
        s = s[keep]
        q = float(np.sum(s * s / d))
        if self.G.shape[1]:
            g = (self.G[keep].T @ s)
            q -= float(g @ self.Ainv @ g)
        return math.sqrt(max(q, 0.0))


# --------------------------------------------------- (c) smooth background
def legendre_design(grid, order):
    """2-D Legendre design matrix of total degree <= ``order``.

    Coordinates are the normalised tan-angles in [-1, 1].  Returns
    ``(A, terms)`` with ``A`` of shape ``(n_bins, n_terms)``.
    """
    from numpy.polynomial import legendre as L
    u = grid.cx / (grid.edges[-1])
    v = grid.cy / (grid.edges[-1])
    terms, cols = [], []
    for i in range(int(order) + 1):
        for j in range(int(order) + 1 - i):
            terms.append((i, j))
            cols.append(L.legval(u, [0] * i + [1]) *
                        L.legval(v, [0] * j + [1]))
    A = np.stack([c.ravel() for c in cols], axis=1)
    return A, terms


def poisson_logfit(counts, A, n_iter=20, tol=1e-8, clip=(-45.0, 40.0),
                   offset=None):
    """Poisson log-linear fit ``log mu = offset + A c`` by IRLS (Newton).

    ``offset`` (optional, shape ``(n_bins,)``) is a fixed baseline in log
    space, e.g. ``log b0`` for a smooth *correction* fit.  Returns
    ``(mu, c, n_iter_used, pearson)``.
    """
    n = np.asarray(counts, float).ravel()
    A = np.asarray(A, float)
    off = (np.zeros(n.size) if offset is None
           else np.asarray(offset, float).ravel())
    y = np.log(np.maximum(n, 0.5)) - off
    c = np.linalg.lstsq(A, y, rcond=None)[0]
    used = 0
    for it in range(int(n_iter)):
        eta = np.clip(off + A @ c, *clip)
        mu = np.exp(eta)
        W = mu
        H = A.T @ (A * W[:, None])
        g = A.T @ (n - mu)
        try:
            ridge = 1e-9 * max(float(np.trace(H)) / max(H.shape[0], 1), 1e-30)
            step = np.linalg.solve(H + ridge * np.eye(H.shape[0]), g)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(H, g, rcond=None)[0]
        c = c + step
        used = it + 1
        if float(np.max(np.abs(step))) < tol:
            break
    mu = np.exp(np.clip(off + A @ c, *clip))
    pear = float(np.sum((n - mu) ** 2 / np.maximum(mu, 1e-12)))
    return mu, c, used, pear


class SmoothFitScan:
    """Method (c): smooth background fit + top-hat residual scan.

    ``order`` must be registered before the signal toys are generated.
    ``sigma_res`` is the data-driven per-bin *relative* excess variance
    ``(chi2_pearson - (N - p))/sum(mu)`` of the fit, clipped at zero; it is
    what carries the unabsorbed model error, so method (c) does not need a
    nominal sigma_sys.
    """

    name = "c_smooth"

    def __init__(self, grid, order, b, radii=RADII, sigma_norm=0.0,
                 sigma_res=None, extra=None, baseline=True, mask=None):
        self.grid = grid
        self.order = int(order)
        self.A, self.terms_lg = legendre_design(grid, order)
        self.b = np.clip(np.asarray(b, float), 0.0, None)
        self.baseline = bool(baseline)
        self.offset = (np.log(np.maximum(self.b.ravel(), 1e-6))
                       if self.baseline else None)
        self.radii = tuple(int(r) for r in radii)
        self.sigma_norm = float(sigma_norm)
        self.sigma_res = sigma_res
        self.extra = (None if extra is None else np.asarray(extra, float))
        self.mask = (np.ones(self.b.size, bool) if mask is None
                     else np.asarray(mask, bool))
        self.mask2 = self.mask.reshape(grid.shape)
        self.pearson = None
        self.mu = self.b.copy()

    def fit(self, counts):
        mu, c, it, pear = poisson_logfit(counts, self.A, offset=self.offset)
        self.mu = mu.reshape(self.grid.shape)
        # fit diagnostics on the usable bins only (sparse bins would
        # dominate the Pearson chi-square with a handful of counts)
        m = self.mask.reshape(-1)
        pear_m = float(np.sum(((np.asarray(counts, float).ravel()[m]
                                - mu[m]) ** 2) / np.maximum(mu[m], 1e-12)))
        self.pearson = pear_m
        ndof = max(int(m.sum()) - self.A.shape[1], 1)
        excess = max((pear_m - ndof) / max(float(np.sum(mu[m])), 1e-12), 0.0)
        self.sigma_res_fit = math.sqrt(excess)
        if self.sigma_res is None:
            self.sigma_res = self.sigma_res_fit
        return self.mu

    def var_map(self):
        mu = np.maximum(self.mu, 1e-12)
        v = mu + (self.sigma_res or 0.0) ** 2 * mu ** 2
        if self.extra is not None:
            v = v + self.extra
        return v * self.mask2

    def stat_full(self, counts, fit=True):
        if fit:
            self.fit(counts)
        r = (np.asarray(counts, float).reshape(self.grid.shape)
             - self.mu) * self.mask2
        v = self.var_map()
        best = (-np.inf, None, None)
        for rr in self.radii:
            num = _win_sum(r, rr)
            den = _win_sum(v, rr)
            valid = _border(self.mu.shape, rr) & (den > 0)
            z = np.full(self.mu.shape, -np.inf)
            z[valid] = num[valid] / np.sqrt(den[valid])
            if np.any(valid):
                k = int(np.argmax(z))
                ij = np.unravel_index(k, z.shape)
                if z[ij] > best[0]:
                    best = (float(z[ij]), rr, ij)
        return best

    def stat(self, counts, fit=True):
        return self.stat_full(counts, fit=fit)[0]

    def residuals(self, counts):
        return np.asarray(counts, float).reshape(self.grid.shape) - self.mu

    def zA(self, s, background=None, var_extra=None):
        """Matched-filter Asimov Z after projecting the fit out of the signal.

        The linearised influence of the Poisson/log-Legendre fit is
        ``P = A (A^T W A)^-1 A^T W`` with ``W = diag(1/v)``; the residual
        signal is ``(I - P) s``.
        """
        b = self.b if background is None else np.asarray(background, float)
        v = np.maximum(b + (self.sigma_res or 0.0) ** 2 * b ** 2, 1e-12)
        if var_extra is not None:
            v = v + np.asarray(var_extra, float)
        W = 1.0 / v.ravel() * self.mask.reshape(-1)
        A = self.A
        H = A.T @ (A * W[:, None])
        P = A @ np.linalg.solve(H + 1e-9 * max(float(np.trace(H))
                                              / max(H.shape[0], 1), 1e-30)
                               * np.eye(H.shape[0]), A.T * W[None, :])
        s = np.asarray(s, float).ravel()
        st = (s - P @ s) * self.mask.reshape(-1)
        return math.sqrt(max(float(np.sum(st * st * W)), 0.0)), st.reshape(
            self.grid.shape)


def absorption(scan, s, b, window_radius=2, stride=3, n_iter=12):
    """Signal absorption of the method-(c) background fit.

    The expectation ``b + s`` (noise free) is fitted; the absorption at a
    window is ``1 - sum_W(n - mu_hat)/sum_W s``.  Returns the central value
    and a location sweep (the template is re-placed on a coarse grid, so a
    void elsewhere in the sky is absorbed differently).
    """
    from scipy.ndimage import shift as ndshift
    g = scan.grid
    s = np.asarray(s, float).reshape(g.shape)
    b = np.asarray(b, float).reshape(g.shape)
    rr = int(window_radius)
    i = g.central
    sl = (slice(max(i - rr, 0), min(i + rr + 1, g.n)),
          slice(max(i - rr, 0), min(i + rr + 1, g.n)))
    scan.fit(b + s)
    r = (b + s) - scan.mu
    num = float(np.sum(s[sl]))
    central = (1.0 - float(np.sum(r[sl])) / num) if num else float("nan")
    loc = []
    pk = np.unravel_index(int(np.argmax(np.abs(s))), s.shape)
    for ix in range(2, g.n - 2, int(stride)):
        for iy in range(2, g.n - 2, int(stride)):
            sc = ndshift(s, (ix - pk[0], iy - pk[1]), order=1,
                         mode="constant", cval=0.0)
            scan.fit(b + sc)
            r = (b + sc) - scan.mu
            w = (slice(max(ix - rr, 0), min(ix + rr + 1, g.n)),
                 slice(max(iy - rr, 0), min(iy + rr + 1, g.n)))
            nw = float(np.sum(sc[w]))
            if nw <= 0.05 * float(np.sum(sc)):
                continue
            loc.append({"bin": [ix, iy],
                        "absorbed": float(1.0 - np.sum(r[w]) / nw),
                        "signal_sum": nw})
    return {"central": central, "window_radius": rr,
            "locations": loc,
            "median_location": (float(np.median([x["absorbed"] for x in loc]))
                                if loc else None),
            "p90_location": (float(np.percentile([x["absorbed"] for x in loc],
                                                 90)) if loc else None)}


# -------------------------------------------------------------- summaries
def maxz_of(scans, counts):
    """Max-Z per method for one toy (``scans``: name -> scan object)."""
    return {k: sc.stat(counts) for k, sc in scans.items()}


def blind_summary(maxz, T_s, p_detect=P_DETECT, ks_alpha=KS_ALPHA):
    """Threshold, tail fit and KS-gated calibration of a null max-Z sample."""
    from scipy.stats import ks_2samp
    x = np.asarray(maxz, float)
    half = len(x) // 2
    cal, val = x[:half], x[half:]
    thr_emp = vd.threshold_for_power(cal, p_detect)
    tf = vd.tail_threshold(cal, p_detect)
    thr = float(tf["threshold_tail"]) if tf.get("valid") else thr_emp
    pval = vd.randomized_pvalues(val, cal,
                                 np.random.default_rng(12345))
    ks = vd.calibration_gate(pval, ks_alpha, cal_maxz=cal, val_maxz=val)
    k2 = ks_2samp(cal, val)
    return {"T_s": float(T_s), "threshold": thr,
            "threshold_empirical": thr_emp, "tail_fit": tf,
            "ks_one_sample": ks["p_one_sample"], "ks_two_sample": float(
                k2.pvalue), "D_two_sample": float(k2.statistic),
            "calibrated": bool(k2.pvalue > ks_alpha),
            "p_mean": float(np.mean(pval)),
            "null_median": float(np.median(x)),
            "null_p90": float(np.quantile(x, 0.9)),
            "null_max": float(np.max(x))}


def l_min_from_power(power, sizes, level=0.5):
    """Smallest L with power >= level; returns ``(L, L_previous)``.

    ``sizes`` ascending, ``power`` per size; ``(None, None)`` if no size
    reaches ``level`` and ``(L, None)`` when the smallest size already does.
    """
    p = np.asarray(power, float)
    s = np.asarray(sizes, float)
    order = np.argsort(s)
    s, p = s[order], p[order]
    hit = np.where(p >= level)[0]
    if len(hit) == 0:
        return None, None
    i = int(hit[0])
    return float(s[i]), (None if i == 0 else float(s[i - 1]))

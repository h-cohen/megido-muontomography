#!/usr/bin/env python3
"""E02 void-detection statistics (frozen detection procedure).

Implements stages 1-6 of `experiments/specs/E02_void_resolution.md` §Method:

1. Observable: reco-direction histogram n_i over tan-angle bins
   (tx, ty) in the detector frame.
2. Model: mu_i(T) = r_i * T; reference r_i^0, void r_i^0 + dr_i^L from the
   paired difference.  Per-bin Gaussian systematic sigma_sys on the
   reference expectation plus a correlated normalisation nuisance
   (profiled; Gaussian-limit Fisher/Asimov form).
3. Targeted test: Asimov median significance Z_A(T, L, sigma_sys).
4. Blind test: sliding square top-hat windows of half-width
   {1,2,4,8} bins over the full-acceptance map; local Poisson + sigma_sys
   Z; global p from >= 1e4 null toys (Poisson draws from r0 T with
   independent per-bin and correlated normalisation nuisance draws).
5. Localisation: excess centroid of detected blind toys vs the true void
   direction, back-projected to the void depth (lateral error [m]).
6. Validity: null p-values uniform (KS), Asimov Z vs the median toy Z.

Inputs are `digitise_reco.py` tracks.npz files plus their exposures from
their own meta (run summary).  The selection is the E01 reco-implementable
4-of-4 MIP sample (`mip_all`) by default; `signal_all` is the truth bound.

Usage (pilots):
    uv run python tools/analysis/void_detection.py \
        --reference runs/E02_pilot_ref/digi/tracks.npz \
        --null runs/E02_stage0_r2/digi/tracks.npz \
        --void L2.0=runs/E02_pilot_L2.0/digi/tracks.npz \
        --void L0.3=runs/E02_pilot_L0.3/digi/tracks.npz \
        --depth-m 14.6009 -o runs/E02_analysis

Amendment A (targeted templates): each void run carries its own paired
reference with the same targeted generator and seeds, and every exposure is
read from that run's own summary:

    uv run python tools/analysis/void_detection.py \
        --reference runs/E02_amendA/tgtref_L2.0_m0.5/digi/tracks.npz \
        --null runs/E02_amendA/fullacc_ref/digi/tracks.npz \
        --void L2.0=runs/E02_amendA/tgt_L2.0_m0.5/digi/tracks.npz \
        --void-ref L2.0=runs/E02_amendA/tgtref_L2.0_m0.5/digi/tracks.npz \
        --void L0.3=runs/E02_amendA/tgt_L0.3_m0.5/digi/tracks.npz \
        --void-ref L0.3=runs/E02_amendA/tgtref_L0.3_m0.5/digi/tracks.npz \
        -o runs/E02_amendA/analysis
"""

from __future__ import annotations

import argparse
import datetime as _dt
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)

DET_AZIMUTH_DEG = 61.0         # configs/geometry/sw_stairs_15m_az61_full.cfg
DEFAULT_BIN_DEG = 3.0          # as_fitted 68 % resolution (E01 r2)
DEFAULT_TAN_MAX = 1.0
DEFAULT_SYS = (0.0, 0.01, 0.02, 0.05)
DEFAULT_RADII = (1, 2, 4, 8)
Z_DETECT = 3.0                 # global 3 sigma (one-sided)
P_DETECT = 0.5 * math.erfc(Z_DETECT / math.sqrt(2.0))
MC_LIMIT = 0.20                # template peak MC error limit (spec)
KS_ALPHA = 0.01                 # gating level for the null-p uniformity KS
CENTRAL_RADIUS = 1              # fixed a-priori 3x3 central window (r1)
SPILL_RADIUS = 2                # 5x5 spill check (r1)
# Review r1 issue 7: a few-percent systematic floor on r0 and A(L).
# sky 4-of-4 MIP ratio = 0.9414 +- 0.0058 (incl. decay); the whole residual
# is taken as the reference-normalisation floor.  A(L) (CSDA) carries a
# similar amplitude systematic from the energy dependence / reco selection.
SYS_FLOOR_REF = 0.06            # on r0 (reference normalisation)
SYS_FLOOR_TPL = 0.05            # on the template amplitude A(L)
FLOOR_KEY = "floor"
NULL_SMOOTH_SIGMA = 2.0        # bins; null map kernel smoothing (r1)
# Amendment A: 1 h .. 10 yr, log-spaced (25 points, ~2.1 per decade)
DEFAULT_T_GRID = tuple(3600.0 * np.logspace(0.0, math.log10(87660.0), 25))


# ------------------------------------------------------------------ inputs
def load_tracks(path):
    """Load a digitise_reco tracks.npz (arrays + JSON meta)."""
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    with np.load(path, allow_pickle=False) as d:
        out = {k: np.asarray(d[k]) for k in d.files}
    meta = json.loads(str(out.pop("meta")[0])) if "meta" in out else {}
    out["_meta"] = meta
    return out


def exposure_of(tr, override=None):
    if override is not None:
        return float(override)
    exp = tr.get("_meta", {}).get("exposure_s")
    if exp is None:
        raise ValueError("tracks.npz meta has no exposure_s; pass --exposure-*")
    return float(exp)


def sample_mask(tr, sample="mip"):
    """E01 reco-level selections.

    mip    4-of-4 track, every winning cluster in the MIP charge band and
           sharing r <= 0.5 (reco-implementable; E01 review r2 issue 3)
    signal truth-level 4-of-4 (primary muon crossed every winning cluster;
           oracle, quoted as a bound)
    all4   every 4-of-4 reconstructed track (background-inclusive)
    clean  signal with four pairs (resolution only)
    """
    key = {"mip": "mip_all", "signal": "signal_all", "all4": "has_track",
           "clean": "clean_all"}[sample]
    if key not in tr:
        raise KeyError(f"{key} missing from tracks.npz")
    return np.asarray(tr[key]) > 0


def detector_rotation(azimuth_deg=DET_AZIMUTH_DEG, tilt_deg=0.0, tilt_dir=1):
    """World <- detector rotation: columns are the detector X, Y, Z axes.

    One source of truth for the detector frame (E07 Phase A).  The convention
    is the one of ``build_geometry.det_rotation`` extended with the tilt, of
    the Geant4 placement (``sim/include/DetectorFrame.hh``) and of
    ``survey.opacity.rotation``:

    1. rotate about Z so the detector +Y axis points at ``azimuth_deg`` (a
       bearing, clockwise from north): X = (cos a, -sin a, 0),
       Y = (sin a, cos a, 0);
    2. rotate about the detector X axis so the normal (+Z) leans towards +Y
       (``tilt_dir = +1``) or -Y (``tilt_dir = -1``) by ``tilt_deg``.

    At ``tilt_deg = 0`` this is exactly ``Rz(-azimuth)``, i.e. the matrix the
    pre-E07 analysis used.
    """
    a = math.radians(azimuth_deg)
    m_z = np.array([[math.cos(a), math.sin(a), 0.0],
                    [-math.sin(a), math.cos(a), 0.0],
                    [0.0, 0.0, 1.0]])
    t = math.radians(tilt_deg) * (1 if tilt_dir >= 0 else -1)
    if t == 0.0:
        return m_z
    c, s = math.cos(t), math.sin(t)
    # R_x(-t): +Z -> (0, sin t, cos t), i.e. leaning towards +Y
    m_x = np.array([[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]])
    return m_z @ m_x


def to_detector_frame(u_world, azimuth_deg=DET_AZIMUTH_DEG, tilt_deg=0.0,
                      tilt_dir=1):
    """Detector-frame components of world directions (one row per vector)."""
    return np.asarray(u_world, float) @ detector_rotation(azimuth_deg, tilt_deg,
                                                          tilt_dir)


def sky_directions(tr, mask):
    """Unit world-space direction vectors of the tracks (row per track)."""
    th = np.radians(np.asarray(tr["theta_deg"], dtype=float)[mask])
    ph = np.radians(np.asarray(tr["phi_deg"], dtype=float)[mask])
    return np.stack([np.sin(th) * np.sin(ph), np.sin(th) * np.cos(ph),
                     np.cos(th)], axis=-1)


def tan_coords(tr, mask, azimuth_deg=DET_AZIMUTH_DEG, tilt_deg=0.0,
               tilt_dir=1):
    """Detector-frame tan angles (tx, ty) of the reconstructed direction.

    ``tilt_deg``/``tilt_dir`` are the station's tilt (E07): the world
    direction is rotated into the *tilted* detector frame, so
    ``tx = u_det,x / u_det,z``.  At zero tilt the arithmetic is the historical
    ``tan(theta) sin(phi - azimuth)``, bit for bit.
    """
    if tilt_deg == 0.0:
        th = np.radians(np.asarray(tr["theta_deg"], dtype=float)[mask])
        ph = np.radians(np.asarray(tr["phi_deg"], dtype=float)[mask])
        dph = ph - math.radians(azimuth_deg)
        t = np.tan(th)
        return t * np.sin(dph), t * np.cos(dph)
    d = to_detector_frame(sky_directions(tr, mask), azimuth_deg, tilt_deg,
                          tilt_dir)
    z = d[..., 2]
    with np.errstate(divide="ignore", invalid="ignore"):
        return d[..., 0] / z, d[..., 1] / z


def bin_edges(bin_deg=DEFAULT_BIN_DEG, tan_max=DEFAULT_TAN_MAX):
    """Tan-angle edges: odd bin count, tan(theta) = 0 at a bin *centre*.

    Review r1 issue 5: the old grid had an even number of bins, so the void
    direction (tan theta = 0) sat on a bin corner and the signal was split
    deterministically between the four central bins.  With n odd, the edges
    are at (j - n/2) * tan(bin_deg) and the central bin is centred on 0, so
    the a-priori central window is symmetric about the signal.
    """
    step = math.tan(math.radians(bin_deg))
    nmax = int(math.floor(2.0 * tan_max / step + 1e-9))
    n = nmax if nmax % 2 == 1 else nmax - 1
    if n < 1:
        raise ValueError("tan_max smaller than one bin")
    e = (np.arange(n + 1, dtype=float) - 0.5 * n) * step
    e[0] = -0.5 * n * step
    e[-1] = 0.5 * n * step               # kill round-off at the edges
    return e


def central_bin(edges):
    """Index of the bin whose centre is tan(theta) = 0 (odd grid)."""
    n = len(edges) - 1
    if n % 2 == 0:
        raise ValueError("the bin grid must have an odd number of bins")
    return n // 2


def bin_map(tr, mask, edges, azimuth_deg=DET_AZIMUTH_DEG, tilt_deg=0.0,
            tilt_dir=1):
    """2-D counts of the tracks in the tan grid (``tilt_*``: E07 station)."""
    tx, ty = tan_coords(tr, mask, azimuth_deg, tilt_deg, tilt_dir)
    ok = np.isfinite(tx) & np.isfinite(ty)
    H, _, _ = np.histogram2d(tx[ok], ty[ok], bins=(edges, edges))
    return H


def rate_map(tr, exposure, mask, edges, azimuth_deg=DET_AZIMUTH_DEG,
             tilt_deg=0.0, tilt_dir=1):
    H = bin_map(tr, mask, edges, azimuth_deg, tilt_deg, tilt_dir)
    return H / exposure, H


# --------------------------------------------------------------- statistics
def fisher_z(b, s, sigma_sys=0.0, sigma_norm=None, sigma_tpl=None):
    """Asimov median significance sqrt(s^T V^-1 s) for fixed signal s.

    V = diag(b + (sigma_sys b)^2 + (sigma_tpl s)^2) + sigma_norm^2 b b^T
    (Sherman-Morrison), the Gaussian-limit profile-likelihood variance of the
    signal amplitude with per-bin and correlated normalisation nuisances.

    sigma_tpl is the per-bin *relative* MC error of the template s (Amendment
    A): the signal model is s_i (1 + delta_i), delta_i ~ N(0, sigma_tpl_i), so
    its variance adds (sigma_tpl_i s_i)^2 to the diagonal.  This is the
    template-error propagation; with sigma_tpl=None the template is exact
    (the pre-Amendment behaviour).
    """
    b = np.asarray(b, dtype=float).ravel()
    s = np.asarray(s, dtype=float).ravel()
    if sigma_norm is None:
        sigma_norm = sigma_sys
    keep = np.isfinite(b) & np.isfinite(s) & (b > 0)
    b, s = b[keep], s[keep]
    if b.size == 0 or not np.any(s):
        return 0.0
    d = b + (sigma_sys * b) ** 2
    if sigma_tpl is not None:
        st = np.asarray(sigma_tpl, dtype=float).ravel()[keep]
        d = d + (np.nan_to_num(st, nan=0.0, posinf=0.0) * s) ** 2
    q = float(np.sum(s * s / d))
    if sigma_norm > 0:
        ib = float(np.sum(b * b / d))
        isb = float(np.sum(s * b / d))
        q -= sigma_norm ** 2 * isb ** 2 / (1.0 + sigma_norm ** 2 * ib)
    return math.sqrt(max(q, 0.0))


def targeted_z(r0, dr, T, sigma_sys=0.0, sigma_norm=None, sigma_tpl=None):
    """Asimov Z_A(T) for the template dr (rate units) on reference r0."""
    return fisher_z(np.asarray(r0, float) * T, np.asarray(dr, float) * T,
                    sigma_sys, sigma_norm, sigma_tpl)


def targeted_score(counts, b, s, sigma_sys=0.0, sigma_norm=None,
                   sigma_tpl=None):
    """Profile-likelihood score Z = s^T V^-1 (n-b) / sqrt(s^T V^-1 s).

    Its median under the signal model equals fisher_z(b, s) (Asimov).
    Review r1 issue 3: the template MC error enters the same variance as in
    fisher_z, i.e. both the denominator and the per-bin weights, so a
    MC-limited template cannot be scored as if it were exact.
    """
    if sigma_norm is None:
        sigma_norm = sigma_sys
    b = np.asarray(b, float).ravel()
    s = np.asarray(s, float).ravel()
    n = np.asarray(counts, float).ravel()
    keep = np.isfinite(b) & np.isfinite(s) & (b > 0)
    b, s, n = b[keep], s[keep], n[keep]
    den = fisher_z(b, s, sigma_sys, sigma_norm, sigma_tpl)
    if den <= 0:
        return 0.0
    d = b + (sigma_sys * b) ** 2
    if sigma_tpl is not None:
        st = np.asarray(sigma_tpl, float).ravel()[keep]
        d = d + (np.nan_to_num(st, nan=0.0, posinf=0.0) * s) ** 2
    y = (n - b) / d
    num = float(np.sum(s * y))
    if sigma_norm > 0:
        ib = float(np.sum(b * b / d))
        iy = float(np.sum(b * y))
        isb = float(np.sum(s * b / d))
        # V^-1 (n-b) = D^-1 y - sigma^2 D^-1 b (b^T D^-1 y)/(1+s^2 b^T D^-1 b)
        num -= sigma_norm ** 2 * isb * iy / (1.0 + sigma_norm ** 2 * ib)
    return num / den


def _window_sum(m, r):
    """Sum over a (2r+1)^2 square top-hat, zero outside the map."""
    from scipy.ndimage import uniform_filter
    k = 2 * r + 1
    return uniform_filter(np.asarray(m, float), size=k, mode="constant",
                          cval=0.0) * (k * k)


def _border_mask(shape, r):
    m = np.zeros(shape, dtype=bool)
    if r >= shape[0] or r >= shape[1]:
        return m
    m[r:shape[0] - r, r:shape[1] - r] = True
    return m


def window_terms(b, r, extra=None):
    """Pre-computed background sums for one window radius.

    Returns (sum b, sum b^2, sum extra) where extra is an optional per-bin
    variance map (e.g. the template MC error or the null-map MC error).
    """
    B, B2 = _window_sum(b, r), _window_sum(b * b, r)
    V = _window_sum(extra, r) if extra is not None else None
    return B, B2, V


def max_local_z(counts, b, sigma_sys=0.0, sigma_norm=None,
                radii=DEFAULT_RADII, terms=None, return_pos=True):
    """Max local excess Z over the window radii and positions.

    Z = (sum_w n - sum_w b) / sqrt(sum_w b + sigma_sys^2 sum_w b^2
                                  + sigma_norm^2 (sum_w b)^2 + sum_w v_extra)
    Only windows fully inside the map are scanned.  v_extra carries the
    null-map MC error (review r1 issue 2) and the template MC error of the
    signal toys (issue 3).
    """
    if sigma_norm is None:
        sigma_norm = sigma_sys
    counts = np.asarray(counts, float)
    b = np.asarray(b, float)
    excess = counts - b
    best = (-np.inf, None, None, None)
    for idx, r in enumerate(radii):
        if terms is not None:
            B, B2, V = terms[idx]
        else:
            B, B2, V = window_terms(b, r)
        S = _window_sum(excess, r)
        var = B + sigma_sys ** 2 * B2 + sigma_norm ** 2 * B * B
        if V is not None:
            var = var + V
        valid = _border_mask(b.shape, r) & (var > 0)
        z = np.full(b.shape, -np.inf)
        z[valid] = S[valid] / np.sqrt(var[valid])
        if np.any(valid):
            k = int(np.argmax(z))
            ij = np.unravel_index(k, z.shape)
            if z[ij] > best[0]:
                best = (float(z[ij]), int(r), ij, S[ij] / max(B[ij], 1e-12))
    zmax, r, ij, frac = best
    if not return_pos:
        return zmax
    return zmax, r, ij, frac


def global_p(observed, null_maxz):
    """Empirical global p-value with the +1 correction."""
    null = np.asarray(null_maxz, float)
    return (1.0 + np.sum(null >= observed)) / (1.0 + len(null))


def randomized_pvalues(observed, null_maxz, rng):
    """Randomised empirical p-values for the discrete max-Z statistic.

    p = (1 + #{null > z} + U #{null == z}) / (1 + n_null), U ~ U(0,1).
    Without the randomisation the p-values of a discrete statistic are not
    uniform (many ties at low exposure), and the KS gate would reject a
    perfectly calibrated null for the wrong reason.
    """
    obs = np.asarray(observed, float)
    null = np.sort(np.asarray(null_maxz, float))
    n = len(null)
    gt = n - np.searchsorted(null, obs, side="right")
    eq = (np.searchsorted(null, obs, side="right")
          - np.searchsorted(null, obs, side="left"))
    # exact random tie-break: the observed value's position among the (eq+1)
    # tied values is uniform on {0, ..., eq}
    v = np.array([rng.integers(0, int(e) + 1) for e in eq], dtype=float)
    return (1.0 + gt + v) / (1.0 + n)


def _draw_counts(rng, b, s, sigma_sys, sigma_norm):
    eta = (rng.normal(0.0, sigma_sys, size=b.shape) if sigma_sys > 0
           else 0.0)
    beta = rng.normal(0.0, sigma_norm) if sigma_norm > 0 else 0.0
    lam = b * (1.0 + eta) * (1.0 + beta)
    if s is not None:
        lam = lam + s
    return rng.poisson(np.clip(lam, 0.0, None))


def poisson_toys(b, sigma_sys, sigma_norm, radii, ntoys, rng, signal=None,
                 chunk=200, sigma_tpl=None, null_rel_err=None):
    """Max local Z of pseudo-experiments.

    Null: n_i ~ Poisson(b_i (1+eta_i)(1+beta)), eta_i ~ N(0,sigma_sys),
    beta ~ N(0,sigma_norm), plus an independent multiplicative draw of the
    null map itself with per-bin relative error `null_rel_err` (review r1
    issue 2: the smoothed null map's own MC error is propagated).

    With `signal`, b_i is replaced by b_i + s_i, and the signal is itself
    drawn as s_i (1 + delta_i), delta_i ~ N(0, sigma_tpl_i) (review r1
    issue 3: the template MC error is in the blind power toys), with
    (sigma_tpl_i s_i)^2 added to the local-Z variance.

    Returns (max_z, (radius, i, j)) per toy.
    """
    b = np.asarray(b, float)
    s = None if signal is None else np.asarray(signal, float)
    b = np.clip(b, 0.0, None)
    var_extra = np.zeros_like(b)
    if null_rel_err is not None:
        nr = np.nan_to_num(np.asarray(null_rel_err, float), nan=0.0,
                           posinf=0.0)
        var_extra += (b * nr) ** 2
    if s is not None and sigma_tpl is not None:
        st = np.nan_to_num(np.asarray(sigma_tpl, float), nan=0.0, posinf=0.0)
        var_extra += (st * s) ** 2
    terms = [window_terms(b, r, var_extra) for r in radii]
    nr = (None if null_rel_err is None else
          np.nan_to_num(np.asarray(null_rel_err, float), nan=0.0, posinf=0.0))
    st = (None if (s is None or sigma_tpl is None) else
          np.nan_to_num(np.asarray(sigma_tpl, float), nan=0.0, posinf=0.0))
    out = np.empty(ntoys, dtype=float)
    args = np.full((ntoys, 3), -1, dtype=int)
    done = 0
    while done < ntoys:
        k = min(chunk, ntoys - done)
        if sigma_sys > 0:
            eta = rng.normal(0.0, sigma_sys, size=(k,) + b.shape)
        else:
            eta = np.zeros((k,) + b.shape)
        beta = (rng.normal(0.0, sigma_norm, size=k) if sigma_norm > 0
                else np.zeros(k))
        lam = b[None, :, :] * (1.0 + eta) * (1.0 + beta)[:, None, None]
        if nr is not None:
            lam = lam * (1.0 + rng.normal(0.0, 1.0, size=(k,) + b.shape) * nr[None])
        if s is not None:
            stoy = s[None, :, :]
            if st is not None:
                stoy = stoy * (1.0 + rng.normal(0.0, 1.0, size=(k,) + b.shape)
                               * st[None])
            lam = lam + stoy
        counts = rng.poisson(np.clip(lam, 0.0, None))
        for j in range(k):
            z, r, ij, _ = max_local_z(counts[j], b, sigma_sys, sigma_norm,
                                      radii, terms=terms)
            out[done + j] = z
            if r is not None:
                args[done + j] = (r, ij[0], ij[1])
        done += k
    return out, args


def localisation_toys(b, s, sigma_sys, sigma_norm, radii, ntoys, rng,
                      threshold, edges, depth_m, chunk=100, sigma_tpl=None,
                      null_rel_err=None):
    """Lateral error of the excess centroid for detected pseudo-experiments."""
    b = np.asarray(b, float)
    s = np.asarray(s, float)
    var_extra = np.zeros_like(b)
    if null_rel_err is not None:
        nr = np.nan_to_num(np.asarray(null_rel_err, float), nan=0.0,
                           posinf=0.0)
        var_extra += (b * nr) ** 2
    if sigma_tpl is not None:
        st = np.nan_to_num(np.asarray(sigma_tpl, float), nan=0.0, posinf=0.0)
        var_extra += (st * s) ** 2
    terms = [window_terms(b, r, var_extra) for r in radii]
    st = (None if sigma_tpl is None else
          np.nan_to_num(np.asarray(sigma_tpl, float), nan=0.0, posinf=0.0))
    errs, angs = [], []
    done = 0
    while done < ntoys:
        k = min(chunk, ntoys - done)
        if sigma_sys > 0:
            eta = rng.normal(0.0, sigma_sys, size=(k,) + b.shape)
        else:
            eta = np.zeros((k,) + b.shape)
        beta = (rng.normal(0.0, sigma_norm, size=k) if sigma_norm > 0
                else np.zeros(k))
        lam = b[None] * (1.0 + eta) * (1.0 + beta)[:, None, None]
        if null_rel_err is not None:
            nr = np.nan_to_num(np.asarray(null_rel_err, float), nan=0.0,
                               posinf=0.0)
            lam = lam * (1.0 + rng.normal(0.0, 1.0, size=(k,) + b.shape)
                         * nr[None])
        stoy = s[None]
        if st is not None:
            stoy = stoy * (1.0 + rng.normal(0.0, 1.0, size=(k,) + b.shape)
                           * st[None])
        counts = rng.poisson(np.clip(lam + stoy, 0.0, None))
        for j in range(k):
            z, r, ij, _ = max_local_z(counts[j], b, sigma_sys, sigma_norm,
                                      radii, terms=terms)
            if z < threshold:
                continue
            cen = centroid_in_window(counts[j], b, ij, r, edges)
            if cen is None:
                continue
            errs.append(lateral_error_m(cen[0], cen[1], depth_m))
            angs.append(math.degrees(math.atan(math.hypot(*cen))))
        done += k
    return errs, angs


def threshold_for_power(null_maxz, p=P_DETECT):
    """Local-Z threshold whose null tail probability is p."""
    return float(np.quantile(np.asarray(null_maxz, float), 1.0 - p))


def t_det_from_curve(T, values, level):
    """First T where values >= level (log-T interpolation); None if never."""
    T = np.asarray(T, float)
    v = np.asarray(values, float)
    ok = np.isfinite(v) & (v >= level)
    if not np.any(ok):
        return None
    i = int(np.argmax(ok))
    if i == 0:
        return float(T[0])
    x0, x1 = math.log(T[i - 1]), math.log(T[i])
    y0, y1 = v[i - 1], v[i]
    if not np.isfinite(y0) or y1 == y0:
        return float(T[i])
    x = x0 + (level - y0) * (x1 - x0) / (y1 - y0)
    return float(math.exp(x))


def ks_uniform(pvals):
    """Kolmogorov-Smirnov distance and asymptotic p for U(0,1)."""
    from scipy.stats import kstest
    p = np.asarray(pvals, float)
    p = p[np.isfinite(p)]
    if len(p) < 2:
        return {"n": int(len(p)), "D": None, "p": None}
    r = kstest(p, "uniform")
    return {"n": int(len(p)), "D": float(r.statistic),
            "p": float(r.pvalue)}


def calibration_gate(pvals, alpha=KS_ALPHA, cal_maxz=None, val_maxz=None):
    """Gating KS test of the null calibration (review r1 issue 2).

    The p-values are computed against the *empirical* CDF of the calibration
    toys, so the one-sample KS test of the p-values (against a known U(0,1))
    is anti-conservative: it ignores the finite calibration sample.  The
    gating test is therefore the equivalent two-sample KS between the
    calibration and validation max-Z samples, whose null distribution is
    exact for independent samples.  Both are reported; the one-sample
    p-value is kept for continuity with the earlier pilot tables.
    """
    ks = ks_uniform(pvals)
    p = np.asarray(pvals, float)
    p = p[np.isfinite(p)]
    se = 1.0 / math.sqrt(12.0 * max(len(p), 1))
    out = {"n": ks["n"], "D_one_sample": ks["D"], "p_one_sample": ks["p"],
           "alpha": float(alpha),
           "p_mean": float(np.mean(p)) if len(p) else None,
           "p_mean_err": float(se),
           "p_mean_pull": (float((np.mean(p) - 0.5) / se)
                           if len(p) else None)}
    if cal_maxz is not None and val_maxz is not None:
        from scipy.stats import ks_2samp
        k2 = ks_2samp(np.asarray(cal_maxz, float),
                      np.asarray(val_maxz, float))
        out.update({"D": float(k2.statistic), "p": float(k2.pvalue),
                    "test": "two-sample KS of the calibration and validation "
                            "max-Z samples (exact null distribution)"})
    else:
        out.update({"D": ks["D"], "p": ks["p"],
                    "test": "one-sample KS of the p-values"})
    out["calibrated"] = bool(out["p"] is not None and out["p"] > alpha)
    return out


def t_det_gated(T, values, calibrated, level):
    """First T where values >= level, gated by the KS calibration.

    Returns (T_det, status).  status is "calibrated", "not calibrated" or
    "not reached".  Interpolation uses the same log-T rule as
    `t_det_from_curve`, but only if every grid point up to and including the
    crossing is calibrated.
    """
    T = np.asarray(T, float)
    v = np.asarray(values, float)
    cal = np.asarray(calibrated, bool)
    ok = np.isfinite(v) & (v >= level)
    if not np.any(ok):
        return None, ("not reached" if bool(np.all(cal))
                      else "not calibrated")
    i = int(np.argmax(ok))
    if not bool(np.all(cal[:i + 1])):
        return None, "not calibrated"
    if i == 0:
        return float(T[0]), "calibrated"
    x0, x1 = math.log(T[i - 1]), math.log(T[i])
    y0, y1 = v[i - 1], v[i]
    if not np.isfinite(y0) or y1 == y0:
        return float(T[i]), "calibrated"
    x = x0 + (level - y0) * (x1 - x0) / (y1 - y0)
    return float(math.exp(x)), "calibrated"


# ------------------------------------------------------ null map (review r1 #2)
def smooth_rate_map(counts, exposure, sigma_bins, mode="reflect"):
    """Kernel-smoothed null rate map and its per-bin relative MC error.

    Method (review r1 issue 2): normalised Gaussian kernel (Nadaraya-Watson
    local average), sigma = `sigma_bins` bins, truncated at 4 sigma.  This
    replaces the raw sparse map (69 % of bins had <= 1 track at 1.2e6) with
    a smooth expectation and removes the Poisson noise pattern from the
    look-elsewhere toys.  The numerator's Poisson variance is propagated
    through the same kernel, Var(num_j) = sum_i K_ji^2 n_i, giving the
    per-bin relative MC error of the smoothed map.  mode="reflect" keeps the
    local average unbiased at the map edges.
    """
    from scipy.ndimage import convolve
    c = np.asarray(counts, float)
    if sigma_bins is None or sigma_bins <= 0:
        rel = np.zeros_like(c)
        nz = c > 0
        rel[nz] = 1.0 / np.sqrt(c[nz])
        return c / float(exposure), rel
    rad = int(math.ceil(4.0 * float(sigma_bins)))
    x = np.arange(-rad, rad + 1, dtype=float)
    k1 = np.exp(-0.5 * (x / float(sigma_bins)) ** 2)
    k1 /= k1.sum()
    K = np.outer(k1, k1)
    ones = np.ones_like(c)
    num = convolve(c, K, mode=mode)
    den = convolve(ones, K, mode=mode)
    var = convolve(c, K * K, mode=mode)
    rate = num / np.maximum(den, 1e-12) / float(exposure)
    rel = np.zeros_like(rate)
    nz = (num > 0) & (den > 0)
    rel[nz] = np.sqrt(var[nz] / den[nz] ** 2) / (num[nz] / den[nz])
    return rate, rel


def null_map_pulls(counts, expected, rel_err=None):
    """Pearson residual pulls of the data against the smoothed null map.

    pulls_i = (n_i - b_i) / sqrt(b_i + (b_i rel_err_i)^2).  A good null model
    gives mean 0 and an r.m.s. near 1 (slightly below 1 because the kernel
    was fitted to the same data).
    """
    n = np.asarray(counts, float)
    b = np.asarray(expected, float)
    v = np.maximum(b, 0.0)
    if rel_err is not None:
        r = np.nan_to_num(np.asarray(rel_err, float), nan=0.0, posinf=0.0)
        v = v + (b * r) ** 2
    use = (b > 0) & np.isfinite(v)
    if not np.any(use):
        return {"n": 0}
    pull = (n[use] - b[use]) / np.sqrt(v[use])
    chi2 = float(np.sum(pull ** 2))
    ndof = int(np.sum(use))
    return {"n": ndof, "mean": float(np.mean(pull)),
            "rms": float(np.sqrt(np.mean(pull ** 2))),
            "std": float(np.std(pull)),
            "chi2": chi2, "chi2_per_dof": chi2 / max(ndof, 1),
            "p95_abs": float(np.percentile(np.abs(pull), 95))}


def null_map_pulls_by_gradient(counts, expected, rel_err=None, n_strata=4):
    """Smoothing-bias diagnostic stratified by the local rate gradient.

    Review r2 section 3: the Nadaraya-Watson bias is fixed while its sd
    shrinks as the null grows, so the pull-vs-gradient check must be repeated
    on the final (3e6) map.  The gradient is |grad b| / b per bin (relative
    change per bin), from the smoothed map itself; bins are split into
    quantile strata over the populated bins.  Per stratum: n, mean pull
    (= bias / sd), rms pull, and the mean relative residual (n-b)/b.
    """
    n = np.asarray(counts, float)
    b = np.asarray(expected, float)
    if rel_err is None:
        r = np.zeros_like(b)
    else:
        r = np.nan_to_num(np.asarray(rel_err, float), nan=0.0, posinf=0.0)
    gy, gx = np.gradient(np.clip(b, 0.0, None))
    grad = np.hypot(gx, gy) / np.maximum(b, 1e-12)
    v = np.maximum(b, 0.0) + (b * r) ** 2
    use = (b > 0) & np.isfinite(v) & np.isfinite(grad)
    if not np.any(use):
        return {"strata": [], "bias_vs_gradient_spearman": None}
    pull = (n[use] - b[use]) / np.sqrt(v[use])
    g = grad[use]
    rel = (n[use] - b[use]) / b[use]
    qs = np.quantile(g, np.linspace(0.0, 1.0, n_strata + 1))
    strata = []
    for k in range(n_strata):
        lo, hi = qs[k], qs[k + 1]
        m = (g >= lo) & (g <= hi if k == n_strata - 1 else g < hi)
        if not np.any(m):
            continue
        strata.append({
            "stratum": k, "grad_lo": float(lo), "grad_hi": float(hi),
            "n": int(m.sum()), "mean_pull": float(np.mean(pull[m])),
            "rms_pull": float(np.sqrt(np.mean(pull[m] ** 2))),
            "mean_rel_residual": float(np.mean(rel[m])),
            "median_rel_residual": float(np.median(rel[m])),
            "bias_over_sd": float(np.mean(pull[m])),
            "p95_abs_pull": float(np.percentile(np.abs(pull[m]), 95)),
        })
    from scipy.stats import spearmanr
    sp = spearmanr(g, pull) if len(g) > 10 else None
    return {"strata": strata,
            "bias_vs_gradient_spearman":
                (float(sp.statistic) if sp is not None else None),
            "definition": "gradient = |grad b|/b per bin on the smoothed map; "
                          "mean_pull = Nadaraya-Watson bias / pull sd "
                          "(review r2 section 3)"}


def null_mc_sufficiency(b, null_rel_err, radii=DEFAULT_RADII, sigma_sys=0.02,
                        sigma_norm=0.0):
    """Share of the blind local-Z window variance carried by the null MC.

    Review r2 section 2: the null-MC error must be *reported* as an
    MC-sufficiency check, not folded into the physics projection.  For each
    window radius this returns the median and maximum of
    V_nullMC / V_total over all windows fully inside the map, where
    V_total = sum_W b + sigma_sys^2 sum_W b^2 + sigma_norm^2 (sum_W b)^2
              + sum_W (b rel_err)^2.
    """
    b = np.clip(np.asarray(b, float), 0.0, None)
    if null_rel_err is None:
        rel = np.zeros_like(b)
    else:
        rel = np.nan_to_num(np.asarray(null_rel_err, float), nan=0.0,
                            posinf=0.0)
    vnull = (b * rel) ** 2
    out = []
    for r in radii:
        B, B2, V = window_terms(b, r, vnull)
        var = B + sigma_sys ** 2 * B2 + sigma_norm ** 2 * B * B + V
        valid = _border_mask(b.shape, r) & (var > 0) & (B > 0)
        if not np.any(valid):
            continue
        share = np.divide(V[valid], var[valid])
        out.append({"radius_bins": int(r),
                    "median_share": float(np.median(share)),
                    "max_share": float(np.max(share)),
                    "p90_share": float(np.percentile(share, 90))})
    return {"per_radius": out,
            "median_per_bin_rel_err": float(np.median(rel[b > 0]))
            if np.any(b > 0) else None,
            "definition": "V_nullMC = sum_W (b*rel_err)^2; reported separately "
                          "from the physics projection (review r2 section 2)"}


def tail_threshold(null_maxz, p=P_DETECT, min_tail=100, fit_frac=0.98):
    """Exponential peaks-over-threshold fit of the null max-Z tail (r2 #2).

    For a Gumbel-like maximum, the *exceedances* over u are exponential,
    S(u+t|u) = exp(-t/sigma), so a one-parameter exponential fit of the
    exceedances extrapolates the threshold beyond the ~13 toys that sit above
    the 1.35e-3 quantile of 1e4 toys:

        t = u + sigma * ln(k / (n p)),     sigma = mean(exceedances).

    Validated by a KS test of the exceedances against Exp(sigma) (this tests
    the tail *shape*, not the extrapolation) and, in main(), by an
    independent cal/val exceedance count.  `threshold_empirical` is always
    reported alongside; the empirical quantile is unbiased but rests on
    ~n*p toys.
    """
    from scipy.stats import expon, kstest
    x = np.asarray(null_maxz, float)
    x = np.sort(x[np.isfinite(x)])
    n = len(x)
    if n < 200:
        return {"valid": False, "reason": "too few toys", "n": int(n)}
    u = float(np.quantile(x, fit_frac))
    d = x[x >= u] - u
    k = len(d)
    if k < min_tail:
        return {"valid": False, "reason": "too few tail toys",
                "n": int(n), "n_tail": int(k)}
    sig = float(np.mean(d))
    thr = float(u + sig * math.log(k / (n * p))) if sig > 0 else None
    ks = kstest(d, "expon", args=(0.0, sig))
    emp_thr = threshold_for_power(x, p)
    return {"valid": bool(thr is not None and np.isfinite(thr)
                          and ks.pvalue > 0.01),
            "n": int(n), "n_tail": int(k), "u": u, "scale": sig,
            "threshold_tail": thr, "threshold_empirical": emp_thr,
            "ks_tail": {"D": float(ks.statistic), "p": float(ks.pvalue)},
            "expected_toys_above_tail_threshold": float(p * n),
            "observed_toys_above_tail_threshold":
                int(np.sum(x >= thr)) if thr is not None else None,
            "method": "exponential peaks-over-threshold fit of the max-Z "
                      f"exceedances over the {fit_frac:.0%} quantile; "
                      "threshold extrapolated to p = 1.35e-3"}


# ------------------------------------------------------------------ helpers
def paired_reference(tr_ref, n_events_void):
    """Restrict the reference to the first n_events_void generated events.

    The paired runs use identical seeds, so events 0..N_void-1 are the same
    and the difference cancels their statistical fluctuation.
    """
    if "event" not in tr_ref or not n_events_void:
        return tr_ref
    ev = np.asarray(tr_ref["event"], dtype=np.int64)
    keep = ev < int(n_events_void)
    out = dict(tr_ref)
    for k, v in list(out.items()):
        if k == "_meta":
            continue
        if isinstance(v, np.ndarray) and v.shape[:1] == ev.shape:
            out[k] = v[keep]
    return out


def _event_bin_index(tr, mask, edges):
    """Per-event flat 2D bin index (or -1 outside the map)."""
    tx, ty = tan_coords(tr, mask)
    e = np.asarray(edges, float)
    n = len(e) - 1
    ix = np.digitize(tx, e) - 1
    iy = np.digitize(ty, e) - 1
    flat = ix * n + iy
    ok = (ix >= 0) & (ix < n) & (iy >= 0) & (iy < n)
    ev = np.asarray(tr["event"], dtype=np.int64)
    out = np.full(len(ev), -1, dtype=np.int64)
    out[mask] = np.where(ok, flat, -1)
    return ev, out


def flip_lists(tr_ref, tr_void, edges, sample, n_events_void=None):
    """Flat (old, new) 2D bin indices of the events whose bin changed.

    The union of both event sets is used, so an event that is detected in
    only one of the two runs is a flip too (its missing side is -1).
    """
    mref = sample_mask(tr_ref, sample)
    mvoid = sample_mask(tr_void, sample)
    ev_r, br = _event_bin_index(tr_ref, mref, edges)
    ev_v, bv = _event_bin_index(tr_void, mvoid, edges)
    if n_events_void:
        keep = np.asarray(ev_r) < int(n_events_void)
        ev_r, br = ev_r[keep], br[keep]
    map_r = dict(zip(np.asarray(ev_r).tolist(), np.asarray(br).tolist()))
    map_v = dict(zip(np.asarray(ev_v).tolist(), np.asarray(bv).tolist()))
    ids = sorted(set(map_r) | set(map_v))
    a = np.array([map_r.get(e, -1) for e in ids], dtype=np.int64)
    b = np.array([map_v.get(e, -1) for e in ids], dtype=np.int64)
    ch = a != b
    return a[ch], b[ch]


def paired_error(tr_ref, tr_void, edges, sample, nbin, n_events_void):
    """Per-bin paired-difference variance from event-level flips.

    For an event whose bin changes a -> b, the difference n_void - n_ref
    contributes +1 to b and -1 to a; the variance of the difference in each
    of those bins is estimated by the number of such flips.  This is much
    smaller than the independent-Poisson error and is the relevant MC error
    of the paired template.
    """
    a, b = flip_lists(tr_ref, tr_void, edges, sample, n_events_void)
    c = np.zeros(nbin * nbin, dtype=float)
    np.add.at(c, a[a >= 0], 1.0)
    np.add.at(c, b[b >= 0], 1.0)
    return c.reshape(nbin, nbin)


def window_flip_error(a, b, shape, ij, radius, exposure):
    """MC error of the *window sum* of the paired difference.

    The sum over a window of n_void - n_ref changes by +-1 for every event
    that flips into or out of the window; flips between two bins inside the
    window cancel exactly.  Var(sum_W) = number of window-crossing flips, so
    this is smaller (and correct) compared with adding the per-bin flip
    errors in quadrature.
    """
    n = shape[0]
    i, j = ij
    W = np.zeros((n, n), dtype=bool)
    W[max(i - radius, 0):min(i + radius + 1, n),
      max(j - radius, 0):min(j + radius + 1, n)] = True
    Wf = W.ravel()
    a = np.asarray(a, np.int64)
    b = np.asarray(b, np.int64)
    ina = Wf[np.clip(a, 0, Wf.size - 1)] & (a >= 0)
    inb = Wf[np.clip(b, 0, Wf.size - 1)] & (b >= 0)
    d = inb.astype(np.int64) - ina.astype(np.int64)
    return {"crossers": int(np.count_nonzero(d)),
            "signed_flips": int(d.sum()),
            "err_hz": (math.sqrt(float(np.sum(d ** 2))) / float(exposure)
                       if exposure else None),
            "signed_hz": (float(d.sum()) / float(exposure)
                          if exposure else None)}


def excess_template(tr_ref, tr_void, edges, sample, exposure_ref,
                    exposure_void, n_events_void=None, pair=True,
                    paired_err=True):
    """r0, dr and their (conservative) Poisson errors per bin.

    When `pair` is used, the reference is restricted to the void run's event
    range and its exposure is scaled to that prefix (N_ref is proportional to
    exposure), so that r0 and r_void refer to the same event set.  With a
    dedicated paired reference run (Amendment A targeted templates) pass
    pair=False and n_events_void=None; the paired error is still computed.
    """
    m_ref = sample_mask(tr_ref, sample)
    m_void = sample_mask(tr_void, sample)
    exp_ref_used = float(exposure_ref)
    ref = tr_ref
    n_gen_ref = tr_ref.get("_meta", {}).get("events_generated")
    if pair and n_events_void and n_gen_ref:
        exp_ref_used = float(exposure_ref) * float(n_events_void) / float(n_gen_ref)
        ref = paired_reference(tr_ref, n_events_void)
    r0, n0 = rate_map(ref, exp_ref_used, sample_mask(ref, sample), edges)
    rv, nv = rate_map(tr_void, exposure_void, m_void, edges)
    dr = rv - r0
    # conservative (independent-Poisson) per-bin error; the paired error is
    # smaller (the same events appear in both runs)
    err = np.sqrt(n0 / exp_ref_used ** 2 + nv / float(exposure_void) ** 2)
    nbin = len(edges) - 1
    if paired_err:
        flip_a, flip_b = flip_lists(tr_ref, tr_void, edges, sample,
                                    n_events_void)
        c = np.zeros(nbin * nbin, dtype=float)
        np.add.at(c, flip_a[flip_a >= 0], 1.0)
        np.add.at(c, flip_b[flip_b >= 0], 1.0)
        flips = c.reshape(nbin, nbin)
        err_paired = np.sqrt(flips) / float(exposure_void)
    else:
        flips = np.zeros((nbin, nbin))
        err_paired = None
        flip_a = flip_b = None
    r0_full, n0_full = rate_map(tr_ref, exposure_ref, m_ref, edges)
    return {"r0": r0, "dr": dr, "err": err, "err_paired": err_paired,
            "flips": flips, "flip_a": flip_a, "flip_b": flip_b,
            "n0": n0, "nv": nv,
            "r0_full": r0_full, "n0_full": n0_full,
            "t_ref": exposure_ref, "t_ref_used": exp_ref_used,
            "t_void": exposure_void}


def window_stats(dr, err, err_paired=None, flip_a=None, flip_b=None,
                 exposure=None, radius_bins=2, ij=None):
    """Excess and MC error of the paired template in one window.

    ij defaults to the peak (largest |window sum|).  Three errors are given:
    conservative (independent Poisson), paired per-bin in quadrature, and the
    correct paired *window-sum* error from the window-crossing flips.
    """
    from scipy.ndimage import uniform_filter
    dr = np.asarray(dr, float)
    k = 2 * radius_bins + 1
    amp = uniform_filter(dr, size=k, mode="constant") * (k * k)
    if ij is None:
        ij = np.unravel_index(int(np.nanargmax(amp)), amp.shape)
    ij = (int(ij[0]), int(ij[1]))
    sl = tuple(slice(max(i - radius_bins, 0), min(i + radius_bins + 1, n))
               for i, n in zip(ij, dr.shape))
    excess = float(np.sum(dr[sl]))
    err_tot = float(math.sqrt(np.sum(np.asarray(err, float)[sl] ** 2)))
    out = {"window_center_bin": [ij[0], ij[1]],
           "window_bins": int(np.prod([s.stop - s.start for s in sl])),
           "excess_hz": excess, "excess_err_hz": err_tot,
           "relative_mc_error": (err_tot / abs(excess)) if excess else None}
    if err_paired is not None:
        ep = float(math.sqrt(np.sum(np.asarray(err_paired, float)[sl] ** 2)))
        out["excess_err_paired_hz"] = ep
        out["relative_mc_error_paired"] = (ep / abs(excess)) if excess else None
    if flip_a is not None and exposure:
        w = window_flip_error(flip_a, flip_b, dr.shape, ij, radius_bins,
                              exposure)
        out.update({"n_window_crossing_flips": w["crossers"],
                    "excess_err_window_hz": w["err_hz"],
                    "excess_signed_flips_hz": w["signed_hz"],
                    "relative_mc_error_window": (w["err_hz"] / abs(excess))
                    if excess and w["err_hz"] is not None else None})
    return out


def peak_window_stats(dr, err, err_paired=None, radius_bins=2, tpl=None):
    """Excess and MC error in the window with the largest |dr| (template peak)."""
    if tpl is not None:
        return window_stats(tpl["dr"], tpl["err"], tpl.get("err_paired"),
                            tpl.get("flip_a"), tpl.get("flip_b"),
                            tpl.get("t_void"), radius_bins)
    return window_stats(dr, err, err_paired, radius_bins=radius_bins)


def central_window_stats(tpl, radius_bins=CENTRAL_RADIUS):
    """The same statistics in the window at the void direction (map centre).

    The void is on the vertical through the detector, so the physical
    template peaks at tan(theta) = 0.  Review r1: with the recentred odd bin
    grid, 0 is a bin centre and this 3x3 window (radius 1) is symmetric
    about the signal; the 5x5 window (radius 2) is the a-priori spill check.
    """
    n = np.asarray(tpl["dr"]).shape[0]
    i = (n - 1) // 2                  # central bin of an odd recentred grid
    return window_stats(tpl["dr"], tpl["err"], tpl.get("err_paired"),
                        tpl.get("flip_a"), tpl.get("flip_b"),
                        tpl.get("t_void"), radius_bins, ij=(i, i))


def lateral_error_m(tx, ty, depth_m):
    return depth_m * float(math.hypot(tx, ty))


def template_rel_error(tpl):
    """Per-bin relative MC error of the template dr (paired where available)."""
    e = tpl.get("err_paired")
    if e is None:
        e = tpl["err"]
    e = np.asarray(e, float)
    d = np.abs(np.asarray(tpl["dr"], float))
    rel = np.zeros_like(d)
    ok = d > 0
    rel[ok] = e[ok] / d[ok]
    return np.nan_to_num(rel, nan=0.0, posinf=0.0, neginf=0.0)


def template_quality(tpl, limit=MC_LIMIT):
    """MC-error summary of one template and the mc_limited flag.

    Review r1: the flag uses the fixed a-priori 3x3 *central* window (radius
    1) and its correct paired window-sum error (window-crossing flips).  The
    5x5 central window is reported as the spill check.  Neither follows the
    wandering peak of a noise-dominated template.
    """
    rel = template_rel_error(tpl)
    c3 = tpl.get("central") or {}
    c5 = tpl.get("central_5x5") or {}
    p = tpl.get("peak") or {}
    r_c = c3.get("relative_mc_error_window")
    r_p = p.get("relative_mc_error_window")
    r = r_c if r_c is not None else r_p
    if r is None:                       # no flip lists (synthetic inputs)
        r = c3.get("relative_mc_error_paired",
                   p.get("relative_mc_error_paired"))
    if r is None:
        r = c3.get("relative_mc_error", p.get("relative_mc_error"))
    return {"rel_mc_error_window_central": r_c,
            "rel_mc_error_window_central_5x5":
                c5.get("relative_mc_error_window"),
            "rel_mc_error_window_peak": r_p,
            "rel_mc_error_paired": c3.get("relative_mc_error_paired"),
            "rel_mc_error_conservative": c3.get("relative_mc_error"),
            "rel_mc_error_used": r,
            "window_used": "central-3x3" if r_c is not None else "peak",
            "max_rel_per_bin": float(np.max(rel)) if rel.size else None,
            "mc_limited": bool(r is not None and r > limit),
            "mc_limit": float(limit)}


def monotonic_violations(sizes, values, level=""):
    """Pairs (L_i, L_j), L_i < L_j, where T_det is not non-increasing in L.

    values are T_det in seconds or None (never detected within the grid).
    A smaller void detected while a larger one is not, and a larger void
    detected *later* than a smaller one, are both violations.
    """
    out = []
    for i in range(len(sizes)):
        for j in range(i + 1, len(sizes)):
            li, lj = float(sizes[i]), float(sizes[j])
            if li >= lj:
                continue
            vi, vj = values[i], values[j]
            if vi is None and vj is None:
                continue
            if vi is None and vj is not None:
                continue                       # larger detected, smaller not
            if vi is not None and vj is None:
                out.append([li, lj])           # smaller detected, larger not
                continue
            if vi < vj * (1.0 - 1e-9):         # smaller detected sooner
                out.append([li, lj])
    return out


def size_from_tag(tag):
    """Parse a void size from a tag such as 'L2.0', 'L0.3', 'm0.5_L2.0'."""
    import re
    m = re.findall(r"L(\d+(?:\.\d+)?)", str(tag))
    return float(m[-1]) if m else None


# ------------------------------------------- expected (physics) template
Z_VOID_M = 14.600919690150668     # void centre above the detector plane
RHO_ROCK = 2.3                    # g/cm3
X_VOID_COLUMN_G_CM2 = 6649.0      # median opacity of the near-vertical
                                  # column in E02_full_ref (opacity_before_mwe)


def csda_amplitude(size_m, x_g_cm2=X_VOID_COLUMN_G_CM2, rho=RHO_ROCK,
                   e_min_gev=0.2, e_max_gev=1.0e4, n_e=60000):
    """Relative rate increase from removing `size_m` of rock at mid-depth.

    A(L) = S(X0 - L rho) / S(X0) - 1, with S the CSDA survival of the Guan
    sea-level spectrum above the energy whose range equals the column.

    The project helper `e01_maps.survival_probability` uses a 400-bin energy
    grid and a step at the cut energy, which quantises A(L) to ~4 % steps
    (4.16 / 8.46 / 12.90 % for L = 0.3-0.7 / 1.0-1.5 / 2.0 m); the earlier
    notes' amplitude table inherited that quantisation.  Here the cut is
    integrated with a partial-bin weight on a 6e4-bin grid, so A(L) is smooth
    (5.4 % per metre).
    """
    import e01_maps as em
    d_x = float(size_m) * 100.0 * rho
    log_e = np.linspace(math.log(e_min_gev), math.log(e_max_gev), n_e + 1)
    e0, e1 = np.exp(log_e[:-1]), np.exp(log_e[1:])
    emid = np.sqrt(e0 * e1)
    inten = em.muon_intensity(emid, 1.0)
    norm = float(np.sum(inten * (e1 - e0)))

    def surv(x):
        cut = float(em.energy_for_range_g_cm2(max(x, 1.0)))
        frac = np.clip((e1 - cut) / (e1 - e0), 0.0, 1.0)
        w = np.where(emid >= cut, 1.0, frac)
        return float(np.sum(inten * w * (e1 - e0)) / norm)

    s0 = surv(x_g_cm2)
    return surv(x_g_cm2 - d_x) / s0 - 1.0


def s_valid_range(path=None):
    """Fitted S(X) valid range [m.w.e.] from the S01 surrogate fit.

    Source: ``runs/S01_validation/validation.json`` (``survival.x_valid_mwe``;
    the S01 fit covers 58.1-105.8 m.w.e.).  ``None`` if the file is absent.
    """
    p = path or os.path.join(ROOT, "runs", "S01_validation", "validation.json")
    try:
        return [float(v) for v in
                json.load(open(p))["survival"]["x_valid_mwe"]]
    except Exception:
        return None


def s_range_badge(x_mwe, dx_mwe, valid=None):
    """S(X)-range badge for a template output (E03 Amendment A).

    Flags any template whose void column ``X - dX`` (dX = L * rho) falls
    outside the fitted S(X) range — below the 58.1 m.w.e. floor (a30cross
    3 m cube at X = 65.1) or above the 105.8 m.w.e. fit limit.  ``valid``
    is the range from :func:`s_valid_range` (badge "unknown" if missing).
    """
    valid = s_valid_range() if valid is None else valid
    x, d = float(x_mwe), float(dx_mwe)
    x0 = x - d
    if valid is None:
        return {"x_mwe": x, "x_minus_dx_mwe": x0, "status": "unknown",
                "badge": "S-RANGE-UNKNOWN",
                "note": "no fitted S(X) range available "
                        "(runs/S01_validation/validation.json absent)"}
    lo, hi = valid
    extrapolated = bool(x0 < lo or x > hi)
    return {"x_mwe": x, "x_minus_dx_mwe": x0, "x_valid_mwe": [lo, hi],
            "status": "extrapolated" if extrapolated else "in-range",
            "badge": "S-EXTRAPOLATED" if extrapolated else "S-IN-RANGE"}


def crossing_fraction(tr, mask, edges, size_m, z_void_m=Z_VOID_M,
                      rot_deg=DET_AZIMUTH_DEG, tilt_deg=0.0, tilt_dir=1):
    """Fraction of the tracks in each reco bin whose true line hit the cube.

    The cube is axis-aligned in the detector frame (void_rot_deg = the
    detector azimuth).  The true line is the entry point `lx_entry_m,
    ly_entry_m, lz_entry_m` (already in the detector frame) propagated with
    the true direction, which is rotated into the tilted detector frame
    (E07: ``tilt_deg``/``tilt_dir``; zero tilt is the historical arithmetic).
    Because the tracks are binned by their *reconstructed*
    direction, this map already contains the angular resolution: it is the
    probability that a track seen in bin i passed through the void.
    """
    n = len(edges) - 1
    _, flat = _event_bin_index(tr, mask, edges)
    if tilt_deg == 0.0:
        th = np.radians(np.asarray(tr["theta_true_deg"], float)[mask])
        ph = np.radians(np.asarray(tr["phi_true_deg"], float)[mask])
        dph = ph - math.radians(rot_deg)
        tx = np.tan(th) * np.sin(dph)
        ty = np.tan(th) * np.cos(dph)
    else:
        th = np.radians(np.asarray(tr["theta_true_deg"], float)[mask])
        ph = np.radians(np.asarray(tr["phi_true_deg"], float)[mask])
        u = np.stack([np.sin(th) * np.sin(ph), np.sin(th) * np.cos(ph),
                      np.cos(th)], axis=-1)
        d = to_detector_frame(u, rot_deg, tilt_deg, tilt_dir)
        tx, ty = d[..., 0] / d[..., 2], d[..., 1] / d[..., 2]
    lx = np.asarray(tr["lx_entry_m"], float)[mask]
    ly = np.asarray(tr["ly_entry_m"], float)[mask]
    lz = (np.asarray(tr["lz_entry_m"], float)[mask]
          if "lz_entry_m" in tr else np.full(len(lx), 0.2))
    X = lx + (z_void_m - lz) * tx
    Y = ly + (z_void_m - lz) * ty
    hit = (np.abs(X) <= 0.5 * size_m) & (np.abs(Y) <= 0.5 * size_m)
    hit_full = np.zeros(len(flat), dtype=bool)
    hit_full[mask] = hit
    ok = flat >= 0
    n_cross = np.bincount(flat[ok], weights=hit_full[ok], minlength=n * n)
    n_tot = np.bincount(flat[ok], minlength=n * n)
    g = np.divide(n_cross, n_tot, out=np.zeros(n * n), where=n_tot > 0)
    return {"g": g.reshape(n, n), "n_cross": n_cross.reshape(n, n),
            "n_tot": n_tot.reshape(n, n),
            "n_cross_total": float(np.sum(n_cross))}


def expected_template(tpl_ref, tr, mask, edges, size_m, amplitude=None,
                      z_void_m=Z_VOID_M, floor_tpl=SYS_FLOOR_TPL):
    """Physics expectation of the paired difference map and its error.

    dr_i = A(L) * r0_i * g_i, with r0 the paired-reference rate in bin i and
    g the fraction of that bin's tracks whose true line crossed the void
    (`crossing_fraction`).  The error combines the MC error of the total
    crossing count (correlated amplitude, taken as a uniform relative error,
    a conservative approximation) and the per-bin binomial error of g.
    """
    amp = float(amplitude) if amplitude is not None else csda_amplitude(size_m)
    cf = crossing_fraction(tr, mask, edges, size_m, z_void_m)
    g, nc, nt = cf["g"], cf["n_cross"], cf["n_tot"]
    r0 = np.asarray(tpl_ref["r0"], float)
    dr = amp * r0 * g
    n_ct = max(cf["n_cross_total"], 1.0)
    rel_amp = math.sqrt(1.0 / n_ct)                # MC error of the amplitude
    binom = np.sqrt(np.divide(g * (1.0 - g), np.maximum(nt, 1.0),
                              out=np.zeros_like(g), where=nt > 0))
    err = np.sqrt((rel_amp * dr) ** 2 + (amp * r0 * binom) ** 2)
    rel = np.divide(err, np.abs(dr), out=np.zeros_like(err),
                    where=dr != 0)
    # floor on the amplitude (CSDA / energy-scale systematic)
    rel = np.sqrt(rel ** 2 + (floor_tpl ** 2) * (dr != 0))
    return {"dr": dr, "err": err, "sigma_tpl": rel, "g": g,
            "amplitude": amp, "amplitude_rel_mc": rel_amp,
            "n_cross_total": cf["n_cross_total"],
            "expected": True}


def centroid_in_window(counts, b, ij, r, edges):
    i, j = ij
    i0, i1 = max(i - r, 0), min(i + r + 1, counts.shape[0])
    j0, j1 = max(j - r, 0), min(j + r + 1, counts.shape[1])
    w = np.clip(counts[i0:i1, j0:j1] - b[i0:i1, j0:j1], 0.0, None)
    if w.sum() <= 0:
        return None
    cx = 0.5 * (edges[i0:i1] + edges[i0 + 1:i1 + 1])
    cy = 0.5 * (edges[j0:j1] + edges[j0 + 1:j1 + 1])
    X, Y = np.meshgrid(cx, cy, indexing="ij")
    return float((w * X).sum() / w.sum()), float((w * Y).sum() / w.sum())


def _seconds_label(t):
    if t is None:
        return None
    return {"s": float(t), "days": float(t / 86400.0),
            "years": float(t / (365.25 * 86400.0))}


# ------------------------------------------------------------------- output
def _figures(outdir, result, templates, edges):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ext = [edges[0], edges[-1], edges[0], edges[-1]]
    for tag, tpl in templates.items():
        dr = tpl["dr"]
        fig, ax = plt.subplots(figsize=(6.4, 5.2))
        vmax = np.nanmax(np.abs(dr)) or 1e-12
        im = ax.imshow(dr.T, origin="lower", extent=ext, cmap="RdBu_r",
                       vmin=-vmax, vmax=vmax)
        ax.set(xlabel="tan $\\theta_x$ (detector frame)",
               ylabel="tan $\\theta_y$",
               title=f"E02 template {tag}: $\\Delta r$ [Hz/bin]")
        plt.colorbar(im, ax=ax, label="Hz")
        fig.tight_layout()
        fig.savefig(os.path.join(outdir, f"template_{tag}.png"), dpi=120)
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.0, 5.0))
    for tag, rows in result["targeted"].items():
        for sig, row in rows.items():
            ax.plot(row["T_s"], row["Z"],
                    label=f"{tag}, $\\sigma_{{sys}}$={sig}")
    ax.set(xscale="log", xlabel="exposure T [s]", ylabel="$Z_A$ (targeted)",
           title="E02 targeted Asimov significance")
    ax.axhline(3, color="0.4", ls="--", lw=1)
    ax.axhline(5, color="0.4", ls=":", lw=1)
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "z_targeted.png"), dpi=120)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    for sig, rows in result["blind"].items():
        for tag, row in rows["by_void"].items():
            ax.plot(rows["T_s"], row["power"], "-",
                    label=f"{tag}, $\\sigma_{{sys}}$={sig}")
    ax.set(xscale="log", xlabel="exposure T [s]",
           ylabel="blind detection power",
           title="E02 blind detection power (global p < 3$\\sigma$)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "blind_power.png"), dpi=120)
    plt.close(fig)

    h = result["null"]["maxz_hist"]
    if h is not None:
        fig, ax = plt.subplots(figsize=(6.4, 4.4))
        ax.stairs(h["counts"], h["edges"], label="null max local Z")
        ax.axvline(h["threshold_p_detect"], color="r", ls="--",
                   label=f"p={P_DETECT:.1e} threshold")
        ax.set(xlabel="max local Z", ylabel="toys", yscale="log",
               title=f"E02 look-elsewhere calibration "
                     f"($\\sigma_{{sys}}$={h['sigma_sys']:g}, "
                     f"T={h['T_s']:.3g} s)")
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(os.path.join(outdir, "null_maxz.png"), dpi=120)
        plt.close(fig)

    if result["localisation"].get("lateral_error_m"):
        fig, ax = plt.subplots(figsize=(6.4, 4.4))
        for tag, v in result["localisation"]["lateral_error_m"].items():
            ax.hist(v, bins=30, histtype="step",
                    label=f"{tag} (n={len(v)})")
        ax.set(xlabel="lateral error at void depth [m]",
               ylabel="detected toys", title="E02 blind localisation")
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(os.path.join(outdir, "localisation.png"), dpi=120)
        plt.close(fig)


# --------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reference", required=True,
                    help="paired reference tracks.npz (Stage 1)")
    ap.add_argument("--null", action="append", default=None,
                    help="full-acceptance null tracks.npz for the blind map "
                         "(repeatable: the counts and exposures are summed; "
                         "default: the reference)")
    ap.add_argument("--null-smooth-bins", type=float,
                    default=NULL_SMOOTH_SIGMA,
                    help="Gaussian kernel sigma [bins] for the null map "
                         "(review r1 #2; <= 0 disables the smoothing)")
    ap.add_argument("--void", action="append", default=[],
                    help="TAG=path for one void run (repeatable)")
    ap.add_argument("--void-ref", action="append", default=[],
                    help="TAG=path paired reference for one void run "
                         "(Amendment A targeted templates: each template has "
                         "its own reference run with the same targeted "
                         "generator and seeds; exposure from its summary)")
    ap.add_argument("--void-size", action="append", default=[],
                    help="TAG=L void edge [m] (default: parsed from the tag)")
    ap.add_argument("--expected-template", action="append", default=[],
                    help="TAG: also build the physics-expectation template "
                         "for this void (dr = A(L) r0 g, A from CSDA at "
                         "X=6649 g/cm2, g from the true line entering the "
                         "cube).  The tag must have a --void entry")
    ap.add_argument("--expected-opacity-g-cm2", type=float,
                    default=X_VOID_COLUMN_G_CM2,
                    help="column opacity for the CSDA amplitude")
    ap.add_argument("--exposure-reference", type=float, default=None)
    ap.add_argument("--exposure-null", type=float, default=None)
    ap.add_argument("--sample", default="mip",
                    choices=("mip", "signal", "all4", "clean"))
    ap.add_argument("--also-signal", action="store_true",
                    help="also compute the targeted Z for the truth sample")
    ap.add_argument("--bin-deg", type=float, default=DEFAULT_BIN_DEG)
    ap.add_argument("--tan-max", type=float, default=DEFAULT_TAN_MAX)
    ap.add_argument("--radius-bins", default="1,2,4,8")
    ap.add_argument("--sys", default="0,0.01,0.02,0.05")
    ap.add_argument("--sys-norm", type=float, default=None,
                    help="correlated normalisation nuisance "
                         "(default: same as sigma_sys)")
    ap.add_argument("--t-grid", default=None,
                    help="comma-separated exposures [s]")
    ap.add_argument("--ntoys", type=int, default=10000)
    ap.add_argument("--ntoys-signal", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261205)
    ap.add_argument("--ks-alpha", type=float, default=KS_ALPHA,
                    help="gating level of the null-p uniformity KS (r1 #2)")
    ap.add_argument("--floor-ref", type=float, default=SYS_FLOOR_REF,
                    help="systematic floor on r0 (sky residual), r1 #7")
    ap.add_argument("--floor-tpl", type=float, default=SYS_FLOOR_TPL,
                    help="systematic floor on the template amplitude A(L), "
                         "r1 #7")
    ap.add_argument("--depth-m", type=float, default=14.6009,
                    help="void centre depth above the detector top [m]")
    ap.add_argument("--no-pair-prefix", action="store_true",
                    help="do not restrict the reference to the void run's "
                         "event range")
    ap.add_argument("--null-calibration-T", type=float, default=None,
                    help="calibrate the look-elsewhere threshold at this "
                         "exposure only (default: at every T)")
    ap.add_argument("--null-known", action="store_true",
                    help="physics projection (review r2 section 2): treat the "
                         "smoothed null map as a KNOWN expectation with "
                         "sigma_sys as the model uncertainty.  The null-map MC "
                         "error is then not propagated into the local-Z "
                         "variance or the toys; its share is reported "
                         "separately as an MC-sufficiency check.  Without this "
                         "flag the null MC is propagated (conservative "
                         "calibration variant for gating)")
    ap.add_argument("--tail-fit", dest="tail_fit", action="store_true",
                    default=True,
                    help="use a Gumbel peaks-over-threshold fit of the max-Z "
                         "tail for the blind threshold (default; review r2 #2)")
    ap.add_argument("--no-tail-fit", dest="tail_fit", action="store_false",
                    help="use the empirical max-Z quantile only")
    ap.add_argument("--allow-nonmonotone", action="store_true",
                    help="downgrade a non-monotone T_det(L) to a warning when "
                         "every template involved is MC-limited (pilots only; "
                         "the violation is still recorded)")
    ap.add_argument("-o", "--out", default=os.path.join(ROOT,
                                                        "runs/E02_analysis"))
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    radii = tuple(int(s) for s in args.radius_bins.split(","))
    sysvals = tuple(float(s) for s in args.sys.split(","))
    T_grid = (np.array([float(s) for s in args.t_grid.split(",")])
              if args.t_grid else np.array(DEFAULT_T_GRID, float))

    ref = load_tracks(args.reference)
    t_ref = exposure_of(ref, args.exposure_reference)
    edges = bin_edges(args.bin_deg, args.tan_max)
    nbin = len(edges) - 1

    voids = []
    for spec in args.void:
        tag, path = spec.split("=", 1)
        tr = load_tracks(path)
        t = exposure_of(tr)
        n_gen = tr.get("_meta", {}).get("events_generated")
        voids.append({"tag": tag, "path": path, "tr": tr, "t": t,
                      "n_gen": n_gen, "ref": None, "ref_path": None,
                      "ref_t": None,
                      "n_tracks": int(sample_mask(tr, args.sample).sum())})
    # Amendment A: per-void paired reference runs (targeted generator)
    refs_by_tag = {}
    for spec in args.void_ref:
        tag, path = spec.split("=", 1)
        refs_by_tag[tag] = path
    sizes_by_tag = {}
    for spec in args.void_size:
        tag, lval = spec.split("=", 1)
        sizes_by_tag[tag] = float(lval)
    for v in voids:
        p = refs_by_tag.get(v["tag"])
        if p is not None:
            rtr = load_tracks(p)
            v["ref"] = rtr
            v["ref_path"] = p
            v["ref_t"] = exposure_of(rtr)
        L = sizes_by_tag.get(v["tag"], size_from_tag(v["tag"]))
        v["L"] = L

    r0_map, n0_map = rate_map(ref, t_ref, sample_mask(ref, args.sample), edges)

    # ---- null map for the blind scan (review r1 issue 2) ----------------
    # Repeatable --null: the full-acceptance reference and its extension are
    # independent samples (different seeds); their counts and exposures are
    # summed.  The map is then kernel-smoothed (a 2D fit in opacity is not
    # available at this sparsity): sigma = --null-smooth-bins, normalised
    # Gaussian kernel, Poisson variance propagated through the kernel.
    null_paths = list(args.null or [])
    if null_paths:
        counts_null = np.zeros((nbin, nbin), dtype=float)
        t_null = 0.0
        for p in null_paths:
            trn = load_tracks(p)
            e = (args.exposure_null
                 if (len(null_paths) == 1 and args.exposure_null is not None)
                 else exposure_of(trn))
            counts_null += bin_map(trn, sample_mask(trn, args.sample), edges)
            t_null += float(e)
    else:
        counts_null, t_null = n0_map.copy(), float(t_ref)
    r_null, null_rel = smooth_rate_map(counts_null, t_null,
                                       args.null_smooth_bins)
    null_diag = null_map_pulls(counts_null, r_null * t_null, null_rel)
    null_grad = null_map_pulls_by_gradient(counts_null, r_null * t_null,
                                           null_rel)
    # r2 section 2 sufficiency check: the null-MC variance share is
    # exposure dependent (Poisson ~ T, null-MC ~ T^2), so it is evaluated at a
    # representative exposure (1e6 s ~ the L = 2 m blind timescale) and the
    # exposure is recorded next to the number.
    T_SHARE = 1.0e6
    null_suff = null_mc_sufficiency(r_null * T_SHARE, null_rel, radii,
                                    sigma_sys=0.02)
    null_suff["exposure_s"] = T_SHARE
    null_suff["sigma_sys"] = 0.02
    null_rel_toy = None if args.null_known else null_rel

    meta = {
        "created": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
        "spec": "experiments/specs/E02_void_resolution.md",
        "observable": "reco direction histogram over tan-angle bins "
                      "(tx,ty) in the detector frame; tx=tan(theta)*sin(phi-61), "
                      "ty=tan(theta)*cos(phi-61)",
        "bin_width_deg": args.bin_deg,
        "bin_width_tan": math.tan(math.radians(args.bin_deg)),
        "tan_max": float(edges[-1]),
        "n_bins_per_axis": int(nbin),
        "binning": "odd bin count; the edges are at (j - n/2)*tan(bin_deg), "
                   "so tan(theta)=0 is a bin centre and the central window is "
                   "symmetric (review r1 #5); 3 deg primary, 1.5 deg secondary",
        "central_bin_index": int((nbin - 1) // 2),
        "sample": args.sample,
        "sample_definition": {
            "mip": "4-of-4 track, all clusters in the MIP charge band and "
                   "sharing r<=0.5 (reco-implementable)",
            "signal": "truth-level 4-of-4 (primary muon crossed every "
                      "cluster); bound",
            "all4": "every 4-of-4 reconstructed track",
            "clean": "signal with four pairs (resolution only)"}[args.sample],
        "reference": os.path.relpath(args.reference, ROOT),
        "null": ([os.path.relpath(p, ROOT) for p in null_paths]
                 if null_paths else "= reference"),
        "exposure_reference_s": t_ref, "exposure_null_s": t_null,
        "null_map": {
            "method": "normalised Gaussian kernel smooth of the summed "
                      "full-acceptance rate map (Nadaraya-Watson); a 2D fit "
                      "in opacity is not possible at this sparsity",
            "smooth_sigma_bins": args.null_smooth_bins,
            "smooth_sigma_deg": float(args.null_smooth_bins * args.bin_deg),
            "n_null_files": len(null_paths),
            "counts_total": float(np.sum(counts_null)),
            "residual_pulls": null_diag,
            "residual_pulls_by_gradient": null_grad,
            "mc_error": "per-bin relative error from Var(num)=sum K^2 n, "
                        "propagated into the local-Z variance and the toys",
            "mc_sufficiency": null_suff,
            "projection": ("physics projection: the smoothed null is a known "
                           "expectation, sigma_sys is the model uncertainty, "
                           "the null MC error is NOT propagated (review r2 "
                           "section 2)" if args.null_known else
                           "conservative calibration: the null-map MC error is "
                           "propagated into the local-Z variance and the toys "
                           "(review r1 #2)"),
        },
        "sigma_sys": list(sysvals),
        "sys_floor": {"r0": args.floor_ref, "template_amplitude": args.floor_tpl,
                      "definition": "reference-normalisation floor 6 % = the "
                                    "sky 4-of-4 MIP residual 0.9414 (5.9 %); "
                                    "template-amplitude (CSDA A(L)) floor 5 %; "
                                    "reported as the 'floor' row"},
        "sigma_norm": (args.sys_norm if args.sys_norm is not None
                       else "= sigma_sys"),
        "window_radii_bins": list(radii),
        "windows": {
            "central": "fixed a-priori symmetric 3x3 central window "
                       "(radius 1 bin) at tan(theta)=0, used for the "
                       "templates and mc_limited",
            "spill": "5x5 central window (radius 2), reported as the spill "
                     "check",
            "targeted": "full-map matched filter (no window selection)",
            "blind": f"sliding square top-hats, radii {list(radii)} bins",
        },
        "window_shape": "square top-hat of half-width r bins, fully inside "
                        "the map",
        "z_definition": "Z = (sum_w n - sum_w b) / sqrt(sum_w b + "
                        "sigma_sys^2 sum_w b^2 + sigma_norm^2 (sum_w b)^2 + "
                        "sum_w v_extra); v_extra = (b*rel_err_null)^2 + "
                        "(sigma_tpl*s)^2",
        "targeted": "Z_A = sqrt(s^T V^-1 s), V = diag(b+(sigma_sys b)^2+"
                    "(sigma_tpl s)^2) + sigma_norm^2 b b^T, s = dr*T, "
                    "b = r0*T; full-map matched filter",
        "blind": ("max local Z over all windows; global p from "
                  f"{args.ntoys} null toys per T (Poisson + nuisance draws + "
                  + ("no null-map MC error: known expectation"
                     if args.null_known else "null-map MC error")
                  + "); detection = global p < 3 sigma; the signal toys draw "
                  "the template with its per-bin MC error"),
        "blind_threshold": {
            "tail_fit": bool(args.tail_fit),
            "method": "Gumbel peaks-over-threshold fit of the null max-Z "
                      "distribution above its median (exceedances of a Gumbel "
                      "are exactly Gumbel(0, sigma)); threshold at the tail "
                      "probability p = 0.00135. Used when the fit validates "
                      "(KS p > 0.01, >= 100 tail toys); the empirical "
                      "quantile is reported alongside and used for the "
                      "secondary T_det columns (review r2 #2)",
            "empirical": "quantile(1-0.00135) of the max-Z toys",
        },
        "t_det": "targeted: log-T interpolation of Z_A=3,5; blind: log-T "
                 "interpolation of power=0.5,0.9 at the p<3sigma threshold, "
                 "gated on the KS uniformity of the null p-values",
        "ks_gate": {"alpha": args.ks_alpha,
                    "rule": "a T point is calibrated iff the two-sample KS of "
                            "the calibration and validation max-Z samples has "
                            "p > alpha (the p-values are computed against an "
                            "empirical CDF, so the one-sample KS of the "
                            "p-values is anti-conservative and is reported "
                            "only); blind T_det is reported only if every grid "
                            "point up to the crossing is calibrated, else "
                            "'not calibrated'"},
        "depth_m": args.depth_m,
        "depth_definition": "void centre above the detector top, from the "
                            "meshes (tools/geometry/void_centre.py)",
        "toys": {"null": args.ntoys, "signal": args.ntoys_signal,
                 "seed": args.seed},
        "validity": "Amendment A + review r1: the per-bin template MC error "
                    "(paired where available) is included in Z_A as "
                    "(sigma_tpl*s)^2 and in targeted_score and in the blind "
                    "signal toys; the smoothed null map's MC error is "
                    "propagated in the blind scan; T_det_Z3_band_s is the "
                    "+-1 sigma band from the central-window MC error applied "
                    "to the whole template, T_det_Z3_no_template_error_s is "
                    "the pre-Amendment value for comparison",
        "t_grid": "1 h .. 10 yr, 25 log-spaced points (3600 s .. 3.156e8 s)",
        "mc_limited": f"fixed central 3x3 window MC error > {MC_LIMIT:g}",
        "monotonicity": "T_det must be non-increasing in L; a violation is a "
                        "failure to investigate (see result.monotonicity)",
        "targeted_inputs": "each void run takes its exposure from its own "
                           "summary; --void-ref gives its paired reference "
                           "run with the same targeted generator and seeds",
        "disclaimer": "pilot statistics; templates for the smallest L are "
                      "MC-limited",
        "voids": {},
    }

    templates = {}
    meta["template_quality"] = {}
    s_valid = s_valid_range()
    for v in voids:
        tag = v["tag"]
        has_own_ref = v["ref"] is not None
        rtr = v["ref"] if has_own_ref else ref
        rtexp = v["ref_t"] if has_own_ref else t_ref
        prefix = (not has_own_ref) and (not args.no_pair_prefix)
        tpl = excess_template(rtr, v["tr"], edges, args.sample, rtexp, v["t"],
                              v["n_gen"] if prefix else None, pair=prefix,
                              paired_err=True)
        tpl["peak"] = peak_window_stats(tpl["dr"], tpl["err"],
                                        tpl.get("err_paired"),
                                        radius_bins=SPILL_RADIUS, tpl=tpl)
        tpl["central"] = central_window_stats(tpl, radius_bins=CENTRAL_RADIUS)
        tpl["central_5x5"] = central_window_stats(tpl,
                                                 radius_bins=SPILL_RADIUS)
        tpl["sigma_tpl"] = template_rel_error(tpl)
        meta["template_quality"][tag] = template_quality(tpl)
        meta["template_quality"][tag]["note"] = (
            "T_det from a template with mc_limited=True is not a detection "
            "claim; use the analytic/expected template")
        meta["template_quality"][tag]["central_3x3"] = tpl["central"]
        meta["template_quality"][tag]["central_5x5"] = tpl["central_5x5"]
        tpl["tag"] = tag
        templates[tag] = tpl
        meta["voids"][tag] = {
            "path": os.path.relpath(v["path"], ROOT),
            "exposure_s": v["t"], "events_generated": v["n_gen"],
            "n_tracks": v["n_tracks"], "peak": tpl["peak"],
            "central_3x3": tpl["central"], "central_5x5": tpl["central_5x5"],
            "reference": (os.path.relpath(v["ref_path"], ROOT)
                          if has_own_ref else
                          os.path.relpath(args.reference, ROOT)),
            "reference_exposure_s": rtexp,
            "paired_prefix": bool(prefix),
            "void_size_m": v.get("L"),
            # S(X)-range badge (E03 Amendment A): the void column X - L*rho
            # against the fitted S(X) valid range
            "s_range": s_range_badge(args.expected_opacity_g_cm2 / 100.0,
                                     (v.get("L") or 0.0) * RHO_ROCK, s_valid),
        }

    # ---- physics-expectation templates (same voids, analytic signal)
    expected_tags = []
    for tag in args.expected_template:
        v = next(x for x in voids if x["tag"] == tag)
        etag = f"{tag}_exp"
        base = templates[tag]
        exp = expected_template(base, ref, sample_mask(ref, args.sample),
                                edges, v["L"], amplitude=None,
                                z_void_m=args.depth_m,
                                floor_tpl=args.floor_tpl)
        tpl = {"dr": exp["dr"], "err": exp["err"], "err_paired": None,
               "flips": None, "flip_a": None, "flip_b": None,
               "r0": base["r0"], "n0": base["n0"], "nv": base["nv"],
               "r0_full": base["r0_full"], "n0_full": base["n0_full"],
               "t_ref": base["t_ref"], "t_ref_used": base["t_ref_used"],
               "t_void": base["t_void"], "sigma_tpl": exp["sigma_tpl"],
               "expected": True, "tag": etag}
        tpl["peak"] = peak_window_stats(tpl["dr"], tpl["err"], None,
                                        radius_bins=SPILL_RADIUS, tpl=tpl)
        tpl["central"] = central_window_stats(tpl, radius_bins=CENTRAL_RADIUS)
        tpl["central_5x5"] = central_window_stats(tpl, radius_bins=SPILL_RADIUS)
        meta["template_quality"][etag] = template_quality(tpl)
        meta["template_quality"][etag]["note"] = (
            "physics-expectation template: A(L) r0 g; not MC-limited by the "
            "paired template, only by the crossing-count amplitude")
        meta["template_quality"][etag]["central_3x3"] = tpl["central"]
        meta["template_quality"][etag]["central_5x5"] = tpl["central_5x5"]
        meta["voids"][etag] = dict(meta["voids"][tag])
        meta["voids"][etag].update({
            "expected": True,
            "amplitude_csda": exp["amplitude"],
            "amplitude_rel_mc": exp["amplitude_rel_mc"],
            "n_cross_total_ref": exp["n_cross_total"],
            "opacity_used_g_cm2": args.expected_opacity_g_cm2,
            "definition": "dr_i = A(L) * r0_i * g_i; g_i = fraction of the "
                          "reference tracks in reco bin i whose true line "
                          "entered the void (entry point + true direction, "
                          "cube axis-aligned in the detector frame)",
        })
        templates[etag] = tpl
        expected_tags.append(etag)

    np.savez(os.path.join(args.out, "templates.npz"),
             edges=edges, r0=r0_map, n0=n0_map,
             r0_null=r_null, n_null=counts_null,
             null_rel_err=null_rel,
             **{f"dr_{tag}": t["dr"] for tag, t in templates.items()},
             **{f"err_{tag}": t["err"] for tag, t in templates.items()},
             **{f"nv_{tag}": t["nv"] for tag, t in templates.items()},
             meta=np.array([json.dumps(meta)]))

    # ---- targeted Asimov
    def _targeted_row(tpl, sig, sn, stpl, eps):
        Z = np.array([targeted_z(tpl["r0"], tpl["dr"], T, sig, sn, stpl)
                      for T in T_grid])
        Z0 = np.array([targeted_z(tpl["r0"], tpl["dr"], T, sig, sn)
                       for T in T_grid])
        Zlo = np.array([targeted_z(tpl["r0"], tpl["dr"] * (1.0 - eps), T,
                                   sig, sn, stpl) for T in T_grid])
        Zhi = np.array([targeted_z(tpl["r0"], tpl["dr"] * (1.0 + eps), T,
                                   sig, sn, stpl) for T in T_grid])
        t_lo = t_det_from_curve(T_grid, Zhi, 3.0)   # template -1 sigma
        t_hi = t_det_from_curve(T_grid, Zlo, 3.0)   # template +1 sigma
        return {
            "sigma_sys": sig, "sigma_norm": sn,
            "T_s": [float(x) for x in T_grid],
            "Z": [float(x) for x in Z],
            "Z_no_template_error": [float(x) for x in Z0],
            "T_det_Z3_s": t_det_from_curve(T_grid, Z, 3.0),
            "T_det_Z5_s": t_det_from_curve(T_grid, Z, 5.0),
            "T_det_Z3_band_s": [t_lo, t_hi],
            "T_det_Z3_no_template_error_s":
                t_det_from_curve(T_grid, Z0, 3.0),
            "template_rel_mc_error_used": eps,
        }

    targeted = {}
    for tag, tpl in templates.items():
        rows = {}
        stpl = tpl.get("sigma_tpl")
        eps = meta["template_quality"][tag].get("rel_mc_error_used") or 0.0
        for sig in sysvals:
            sn = args.sys_norm if args.sys_norm is not None else sig
            rows[f"{sig:g}"] = _targeted_row(tpl, sig, sn, stpl, eps)
        # review r1 #7: systematic-floor row (sky residual + CSDA amplitude)
        if args.floor_ref > 0 or args.floor_tpl > 0:
            st_floor = (np.sqrt(np.asarray(stpl, float) ** 2
                                + args.floor_tpl ** 2)
                        if stpl is not None else None)
            rows[FLOOR_KEY] = _targeted_row(
                tpl, args.floor_ref, args.floor_ref, st_floor, eps)
            rows[FLOOR_KEY]["floor"] = {
                "sigma_ref": args.floor_ref, "sigma_tpl_amplitude":
                args.floor_tpl,
                "definition": "sky 4-of-4 MIP residual (0.9414 -> 6 %) on r0 "
                              "+ CSDA A(L) amplitude floor 5 % on the "
                              "template"}
        targeted[tag] = rows
    signal_bound = None
    if args.also_signal and args.sample != "signal":
        signal_bound = {}
        for v in voids:
            tag = v["tag"]
            has_own_ref = v["ref"] is not None
            rtr = v["ref"] if has_own_ref else ref
            rtexp = v["ref_t"] if has_own_ref else t_ref
            prefix = (not has_own_ref) and (not args.no_pair_prefix)
            tpl_s = excess_template(rtr, v["tr"], edges, "signal", rtexp,
                                    v["t"], v["n_gen"] if prefix else None,
                                    pair=prefix, paired_err=True)
            row = {}
            for sig in sysvals:
                sn = args.sys_norm if args.sys_norm is not None else sig
                Z = np.array([targeted_z(tpl_s["r0"], tpl_s["dr"], T, sig, sn,
                                         template_rel_error(tpl_s))
                              for T in T_grid])
                row[f"{sig:g}"] = {
                    "T_det_Z3_s": t_det_from_curve(T_grid, Z, 3.0),
                    "T_det_Z5_s": t_det_from_curve(T_grid, Z, 5.0),
                    "peak": peak_window_stats(tpl_s["dr"], tpl_s["err"],
                                              tpl_s.get("err_paired"),
                                              radius_bins=2),
                }
            signal_bound[tag] = row

    # ---- blind scan: per-T null calibration + signal power
    blind_keys = [(f"{s:g}", float(s))
                  for s in sysvals]
    if (args.floor_ref > 0 or args.floor_tpl > 0):
        blind_keys.append((FLOOR_KEY, float(args.floor_ref)))
    blind = {}
    null_hist = None
    loc = {"lateral_error_m": {}, "angular_error_deg": {}}
    for k, (sigkey, sig) in enumerate(blind_keys):
        sn = args.sys_norm if args.sys_norm is not None else sig
        rng_sig = np.random.default_rng([args.seed, 7919, k])
        rows = {}
        for j, T in enumerate(T_grid):
            b = r_null * T
            null_maxz, _ = poisson_toys(
                b, sig, sn, radii, args.ntoys,
                np.random.default_rng([args.seed, 104729, k, j]),
                null_rel_err=null_rel_toy)
            thr_emp = threshold_for_power(null_maxz)
            tf = tail_threshold(null_maxz, P_DETECT) if args.tail_fit else {
                "valid": False, "reason": "disabled"}
            thr = (float(tf["threshold_tail"]) if tf.get("valid")
                   else thr_emp)
            half = len(null_maxz) // 2
            cal, val = null_maxz[:half], null_maxz[half:]
            # independent tail-exceedance check: fit on the calibration half,
            # count exceedances in the validation half (review r2 #2)
            if args.tail_fit and tf.get("valid"):
                tfc = tail_threshold(cal, P_DETECT)
                tchk = (float(tfc["threshold_tail"])
                        if tfc.get("valid") else thr_emp)
                exp_ct = P_DETECT * len(val)
                obs_ct = int(np.sum(np.asarray(val) >= tchk))
                tf["validation"] = {
                    "threshold_cal_half": tchk,
                    "observed_val_exceedances": obs_ct,
                    "expected_val_exceedances": float(exp_ct),
                    "poisson_z": (float((obs_ct - exp_ct) / math.sqrt(exp_ct))
                                  if exp_ct > 0 else None),
                }
            pval = randomized_pvalues(
                val, cal, np.random.default_rng([args.seed, 4099, k, j]))
            ks = calibration_gate(pval, args.ks_alpha,
                                  cal_maxz=cal, val_maxz=val)
            if sigkey == "0.02" and abs(T / 1e7 - 1.0) < 0.5:
                h, he = np.histogram(null_maxz, bins=60)
                null_hist = {"counts": [int(x) for x in h],
                             "edges": [float(x) for x in he],
                             "threshold_p_detect": thr,
                             "threshold_empirical": thr_emp,
                             "sigma_sys": sig, "T_s": float(T)}
            rows.setdefault("sigma_sys", sig)
            rows.setdefault("T_s", []).append(float(T))
            rows.setdefault("threshold_local_z", []).append(thr)
            rows.setdefault("threshold_empirical", []).append(thr_emp)
            rows.setdefault("threshold_tail_fit", []).append(tf)
            rows.setdefault("null_p_ks", []).append(ks)
            rows.setdefault("calibrated", []).append(ks["calibrated"])
            rows.setdefault("null_p_mean", []).append(ks["p_mean"])
            rows.setdefault("local_z_median", [])
            for tag, tpl in templates.items():
                s_map = np.nan_to_num(tpl["dr"])
                stpl = tpl.get("sigma_tpl")
                if sigkey == FLOOR_KEY and stpl is not None:
                    stpl = np.sqrt(np.asarray(stpl, float) ** 2
                                   + args.floor_tpl ** 2)
                zt, _ = poisson_toys(
                    b, sig, sn, radii, args.ntoys_signal, rng_sig,
                    signal=s_map * T, sigma_tpl=stpl,
                    null_rel_err=null_rel_toy)
                rows.setdefault("by_void", {}).setdefault(tag, {
                    "power": [], "power_empirical_threshold": [],
                    "local_z_median": []})
                rows["by_void"][tag]["power"].append(
                    float(np.mean(zt >= thr)))
                rows["by_void"][tag]["power_empirical_threshold"].append(
                    float(np.mean(zt >= thr_emp)))
                rows["by_void"][tag]["local_z_median"].append(
                    float(np.median(zt)))
        blind[sigkey] = rows

        # localisation at the largest exposure
        T = float(T_grid[-1])
        b = r_null * T
        null_maxz, _ = poisson_toys(
            b, sig, sn, radii, args.ntoys,
            np.random.default_rng([args.seed, 5, k]),
            null_rel_err=null_rel_toy)
        thr = threshold_for_power(null_maxz)
        for tag, tpl in templates.items():
            stpl = tpl.get("sigma_tpl")
            if sigkey == FLOOR_KEY and stpl is not None:
                stpl = np.sqrt(np.asarray(stpl, float) ** 2
                               + args.floor_tpl ** 2)
            errs, angs = localisation_toys(
                b, np.nan_to_num(tpl["dr"]) * T, sig, sn, radii,
                args.ntoys_signal, np.random.default_rng([args.seed, 11, k]),
                thr, edges, args.depth_m, sigma_tpl=stpl,
                null_rel_err=null_rel_toy)
            if len(errs) >= 5:
                loc["lateral_error_m"][f"{tag}_s{sigkey}"] = errs
                loc["angular_error_deg"][f"{tag}_s{sigkey}"] = angs

    # ---- tables: T_det for targeted and blind
    blind_summary = {}
    for sigkey, rows in blind.items():
        sig = rows["sigma_sys"]
        out = {"sigma_sys": sig, "T_s": rows["T_s"],
               "threshold_local_z": rows["threshold_local_z"],
               "threshold_empirical": rows["threshold_empirical"],
               "threshold_tail_fit": rows["threshold_tail_fit"],
               "null_p_ks": rows["null_p_ks"],
               "calibrated": rows["calibrated"],
               "null_p_mean": rows["null_p_mean"], "by_void": {}}
        n_tail_ok = int(sum(1 for t in rows["threshold_tail_fit"]
                            if t.get("valid")))
        out["n_tail_fit_valid"] = n_tail_ok
        out["n_T"] = len(rows["T_s"])
        for tag, r in rows["by_void"].items():
            t50, st50 = t_det_gated(T_grid, r["power"], rows["calibrated"],
                                    0.5)
            t90, st90 = t_det_gated(T_grid, r["power"], rows["calibrated"],
                                    0.9)
            e50, es50 = t_det_gated(T_grid, r["power_empirical_threshold"],
                                    rows["calibrated"], 0.5)
            e90, es90 = t_det_gated(T_grid, r["power_empirical_threshold"],
                                    rows["calibrated"], 0.9)
            out["by_void"][tag] = {
                "power": r["power"],
                "power_empirical_threshold": r["power_empirical_threshold"],
                "local_z_median": r["local_z_median"],
                "T_det_50_s": t50, "T_det_50_status": st50,
                "T_det_90_s": t90, "T_det_90_status": st90,
                "T_det_50_empirical_threshold_s": e50,
                "T_det_50_empirical_threshold_status": es50,
                "T_det_90_empirical_threshold_s": e90,
                "T_det_90_empirical_threshold_status": es90,
            }
        blind_summary[sigkey] = out

    tdet = {}
    for tag, rows in targeted.items():
        tdet[tag] = {}
        for sig, r in rows.items():
            bs = blind_summary.get(sig, {}).get("by_void", {}).get(tag, {})
            st50 = bs.get("T_det_50_status")
            st90 = bs.get("T_det_90_status")
            tdet[tag][sig] = {
                "void_size_m": meta["voids"][tag].get("void_size_m"),
                "template_mc_limited": meta["template_quality"][tag][
                    "mc_limited"],
                "template_rel_mc_error_used": r.get(
                    "template_rel_mc_error_used"),
                "targeted_Z3": _seconds_label(r["T_det_Z3_s"]),
                "targeted_Z3_band": [_seconds_label(b) for b in
                                     r.get("T_det_Z3_band_s", [None, None])],
                "targeted_Z3_no_template_error": _seconds_label(
                    r.get("T_det_Z3_no_template_error_s")),
                "targeted_Z5": _seconds_label(r["T_det_Z5_s"]),
                "blind_50": (_seconds_label(bs.get("T_det_50_s"))
                             if st50 == "calibrated" else None),
                "blind_50_status": st50 or "not calibrated",
                "blind_90": (_seconds_label(bs.get("T_det_90_s"))
                             if st90 == "calibrated" else None),
                "blind_90_status": st90 or "not calibrated",
                "blind_50_empirical_threshold": (
                    _seconds_label(bs.get("T_det_50_empirical_threshold_s"))
                    if bs.get("T_det_50_empirical_threshold_status")
                    == "calibrated" else None),
                "blind_50_empirical_threshold_status":
                    bs.get("T_det_50_empirical_threshold_status")
                    or "not calibrated",
                "blind_90_empirical_threshold": (
                    _seconds_label(bs.get("T_det_90_empirical_threshold_s"))
                    if bs.get("T_det_90_empirical_threshold_status")
                    == "calibrated" else None),
                "blind_calibrated": bool(
                    all(blind_summary.get(sig, {}).get("calibrated", []))),
            }
            if FLOOR_KEY in sig:
                tdet[tag][sig]["systematic_floor"] = {
                    "on_r0": args.floor_ref,
                    "on_template_amplitude": args.floor_tpl,
                    "note": "sky 4-of-4 MIP residual (0.9414 -> 6 %) on r0 + "
                            "5 % CSDA amplitude floor on the template"}
    if signal_bound is not None:
        for tag in signal_bound:
            for sig, r in signal_bound[tag].items():
                tdet[tag].setdefault(sig, {})
                tdet[tag][sig]["targeted_Z3_signal_bound"] = _seconds_label(
                    r["T_det_Z3_s"])
                tdet[tag][sig]["targeted_Z5_signal_bound"] = _seconds_label(
                    r["T_det_Z5_s"])

    ks_all = [k for rows in blind.values() for k in rows["null_p_ks"]]
    n_cal = int(sum(1 for k in ks_all if k.get("calibrated")))
    result = {
        "meta": meta,
        "targeted": targeted,
        "targeted_signal_bound": signal_bound,
        "blind": blind_summary,
        "T_det": tdet,
        "null": {"maxz_hist": null_hist,
                 "map": meta["null_map"],
                 "gating": {"alpha": args.ks_alpha,
                            "n_T_points": len(ks_all),
                            "n_calibrated": n_cal,
                            "fraction_calibrated": (n_cal / len(ks_all)
                                                    if ks_all else None)}},
        "localisation": {
            "lateral_error_m": loc["lateral_error_m"],
            "angular_error_deg": loc["angular_error_deg"],
            "summary": {
                k: {"n": len(v), "median_m": float(np.median(v)),
                    "p68_m": float(np.percentile(v, 68))}
                for k, v in loc["lateral_error_m"].items()},
            "true_direction_tan": [0.0, 0.0],
            "definition": "lateral error = depth * |centroid tan direction|; "
                          "the void is on the vertical through the detector",
        },
        "templates_peak": {tag: t["peak"] for tag, t in templates.items()},
    }

    # ---- Amendment A: T_det must be monotone in L (failure, not a result)
    ordered = sorted((v for v in voids if v.get("L") is not None),
                     key=lambda v: v["L"])
    familes = {"measured": [v["tag"] for v in ordered]}
    if expected_tags:
        familes["expected"] = [f"{v['tag']}_exp" for v in ordered
                               if f"{v['tag']}_exp" in templates]
    mono = {"sizes_m": [v["L"] for v in ordered], "by_sigma": {}, "by_family": {},
            "policy": "T_det must be non-increasing in L; a violation is a "
                      "failure to investigate, not a result"}
    for fam, tags in familes.items():
        fam_out = {}
        for sig in sysvals:
            key = f"{sig:g}"
            vals = [targeted[t][key]["T_det_Z3_s"] for t in tags]
            viol = monotonic_violations(mono["sizes_m"], vals)
            involved = [t for t in tags
                        if any((size_from_tag(t) == pair[0])
                               for pair in viol)]
            limited = [t for t in involved
                       if meta["template_quality"][t]["mc_limited"]]
            fam_out[key] = {
                "T_det_Z3_s": vals,
                "violations": viol,
                "templates_involved": involved,
                "templates_involved_mc_limited": limited,
                "all_violating_mc_limited": bool(involved)
                and len(limited) == len(involved),
            }
        mono["by_family"][fam] = fam_out
    mono["by_sigma"] = mono["by_family"].get("measured", {})
    mono["ok"] = all(not r["violations"] for f in mono["by_family"].values()
                     for r in f.values())
    mono["ok_expected"] = (all(not r["violations"]
                               for r in mono["by_family"]["expected"].values())
                           if "expected" in mono["by_family"] else None)
    result["monotonicity"] = mono
    with open(os.path.join(args.out, "void_detection.json"), "w") as f:
        json.dump(result, f, indent=2, default=float)
        f.write("\n")

    # ---- CSV T_det table
    def _blind_cell(r, key, status_key):
        st = r.get(status_key) or "not calibrated"
        if st != "calibrated":
            return st
        v = r.get(key)
        return v["s"] if v else ""

    with open(os.path.join(args.out, "T_det.csv"), "w") as f:
        f.write("void,void_size_m,sigma_sys,template_mc_limited,"
                "template_rel_mc_error_used,targeted_Z3_s,targeted_Z3_lo_s,"
                "targeted_Z3_hi_s,targeted_Z3_no_tpl_err_s,targeted_Z5_s,"
                "blind_calibrated,blind_50_status,blind_50_s,"
                "blind_90_status,blind_90_s,"
                "blind_50_empirical_status,blind_50_empirical_s\n")
        for tag, rows in tdet.items():
            for sig, r in rows.items():
                band = r.get("targeted_Z3_band") or [None, None]
                f.write(",".join(str(x) for x in (
                    tag, r.get("void_size_m"), sig,
                    r.get("template_mc_limited"),
                    r.get("template_rel_mc_error_used"),
                    r["targeted_Z3"] and r["targeted_Z3"]["s"],
                    band[0] and band[0]["s"], band[1] and band[1]["s"],
                    r.get("targeted_Z3_no_template_error")
                    and r["targeted_Z3_no_template_error"]["s"],
                    r["targeted_Z5"] and r["targeted_Z5"]["s"],
                    r.get("blind_calibrated"),
                    r.get("blind_50_status", "not calibrated"),
                    _blind_cell(r, "blind_50", "blind_50_status"),
                    r.get("blind_90_status", "not calibrated"),
                    _blind_cell(r, "blind_90", "blind_90_status"),
                    r.get("blind_50_empirical_threshold_status",
                          "not calibrated"),
                    _blind_cell(r, "blind_50_empirical_threshold",
                                "blind_50_empirical_threshold_status")))
                      + "\n")

    _figures(args.out, result, templates, edges)

    # ---- compact console report
    print("void_detection: sample", args.sample, "bin", args.bin_deg, "deg",
          f"({nbin} bins/axis, odd, 0 at a bin centre), null smooth",
          args.null_smooth_bins, "bins")
    print(f"  reference {meta['reference']}  T={t_ref:.3g} s  "
          f"tracks={int(sample_mask(ref, args.sample).sum())}")
    print(f"  null map: {meta['null_map']['counts_total']:.0f} tracks, "
          f"{t_null:.3g} s; residual pulls rms "
          f"{null_diag.get('rms'):.3f}, mean {null_diag.get('mean'):.3f}")
    for tag, tpl in templates.items():
        p = tpl["central"]
        q = meta["template_quality"][tag]
        err = p.get("excess_err_window_hz")
        print(f"  {tag}: N={meta['voids'][tag]['n_tracks']}, central 3x3 "
              f"excess {p['excess_hz']:.3g} Hz"
              + ("" if err is None else f" +/- {err:.2g}")
              + f" (rel MC {q['rel_mc_error_used']}"
              f"{', MC-LIMITED' if q['mc_limited'] else ''}); 5x5 spill "
              f"rel MC {q['rel_mc_error_window_central_5x5']}")
        for sig in ("0.02", FLOOR_KEY):
            if sig in targeted[tag]:
                a = targeted[tag][sig]
                b = blind_summary.get(sig, {}).get("by_void", {}).get(tag, {})
                band = a.get("T_det_Z3_band_s") or [None, None]
                print(f"    {sig}: targeted T(Z=3)="
                      f"{_seconds_label(a['T_det_Z3_s'])} "
                      f"[{_seconds_label(band[0])}, "
                      f"{_seconds_label(band[1])}]  Z=5 "
                      f"{_seconds_label(a['T_det_Z5_s'])}")
                print(f"      blind 50% {_seconds_label(b.get('T_det_50_s'))}"
                      f" ({b.get('T_det_50_status')})  90% "
                      f"{_seconds_label(b.get('T_det_90_s'))}"
                      f" ({b.get('T_det_90_status')})")
    print(f"  KS gate: {n_cal}/{len(ks_all)} T points calibrated at "
          f"alpha={args.ks_alpha:g}")
    print(f"  wrote {os.path.relpath(args.out, ROOT)}/void_detection.json, "
          "templates.npz, T_det.csv + figures")
    if mono["ok"] is False:
        msg = ("T_det is not monotone in L: " +
               json.dumps({k: v["violations"] for k, v in
                           mono["by_sigma"].items() if v["violations"]}))
        all_limited = all(v["all_violating_mc_limited"]
                          for v in mono["by_sigma"].values() if v["violations"])
        if all_limited and args.allow_nonmonotone:
            print("WARNING (MC-limited templates, --allow-nonmonotone): " + msg)
        else:
            raise AssertionError(msg)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

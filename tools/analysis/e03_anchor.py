#!/usr/bin/env python3
"""E03 anchor: the first off-axis surrogate test + the nested-window tripwire.

Task 46.  Inputs are the two completed E03 anchor pairs of the horizontal
``sw_stairs`` station (spec ``E03_location_scan.md`` Amendment A):

  main  ``E03_ref_a30cross`` / ``E03_void_a30cross``      2.3e6 each, seeds
        31415/27182, generator window theta [10, 50] deg, phi [174, 214]
  w25   ``E03_ref_a30cross_w25`` / ``E03_void_a30cross_w25``  0.2e6 each,
        **reseeded** (73311/90210), the same window widened by +5 deg

The void is a 3 m air cube at (theta, phi) = (30, 194) deg, 14.16 m from the
detector (L = 3 m at D = 0.5 of the rock path).  Its detector-frame slope is
(0.4222, -0.3938) tan, i.e. bin (26, 10) of the 37 x 37 x 3 deg grid.

What is measured (all in the *analysed region*: bin centres >= ``INSET_DEG``
inside every window edge, ``surrogate.window``):

1. **Pairing.**  Same seeds and threads, so every event away from the void
   cone must be bit-identical in the two ``events`` ntuples.  Reported per
   pair, with the angle to the void axis as the cone criterion (an off-axis
   void breaks the zenith-only criterion of ``e02_pairing.py``), plus the
   event-level flip counts (vanish / appear / move) of the paired maps.
2. **Paired Δr vs the surrogate.**  The template is the fixed chain
   ``K (M (r0 (R - 1) W))`` of ``surrogate.model.void_template`` with the
   *fixed* R/R^T direction (E07 implementation notes issue 1, ``R^T d``) and
   the generator window applied in sampled space (S01 §10.1).  The amplitude
   is a GLS fit with the exact event-level flip covariance, moves
   contributing -1/+1 to their source/destination bin (S01 step 2).  The
   shape χ²/dof, the total excess with its region-flip error and the
   localisation (template-weighted centroid difference in bins, plus a
   matched-filter shift scan) are reported.  For the record the *old* (buggy)
   direction ``R d`` is evaluated too: its bin, and the template the pre-E07
   code would have produced.
3. **Nested-window tripwire.**  Δr of the independent-seed w25 pair in the
   common analysed bins vs the main pair, with the ``nested_window_check``
   statistic (z = ΔΔr / sqrt(var_n + var_w), chi2/dof <= 1.5 and max|z| < 3
   pass) evaluated on the analysis (tan) grid instead of a (theta, phi) grid.
   At N/8 it is a gross-failure tripwire, not a 5-10 % edge-bias test
   (E03_r1 §1).
4. **Joint amplitude.**  E02's six sizes (v2 S(X), ``E03_null60_S01_recheck``
   per-size values) combined in inverse variance with the anchor.

Outputs: ``runs/E03_anchor/anchor.json``, ``maps.npz``, ``pairing_*.json``,
at most three figures ``reports/figures/E03_anchor_*.png`` and the records
``E03_anchor_pairing`` / ``E03_anchor`` / ``E03_anchor_tripwire``.

usage: uv run python tools/analysis/e03_anchor.py [--skip-pairing]
"""

from __future__ import annotations

import os
# the repository's <= 8 thread rule for this task; set before numpy
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

import argparse
import datetime as dt
import hashlib
import json
import math
import os
import socket
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, os.path.join(ROOT, "tools/analysis"))
sys.path.insert(0, os.path.join(ROOT, "tools/surrogate"))

import void_detection as vd  # noqa: E402
from surrogate.geometry import BoxVoid, Station  # noqa: E402
from surrogate.kernel import (NULL_FILES as KERNEL_NULLS,  # noqa: E402
                              build_kernel, build_msc_kernel)
from surrogate.model import (StationOpacities, null_rate_map,  # noqa: E402
                             opac_full_x, void_ratio_map, void_template)
from surrogate.survival import SurvivalModel  # noqa: E402
from surrogate.window import MARGIN_DEG, Window  # noqa: E402

OUT = os.path.join(ROOT, "runs/E03_anchor")
FIG = os.path.join(ROOT, "reports/figures")
RESULTS = os.path.join(ROOT, "experiments/results.jsonl")
S_FIT_V2 = "runs/E03_null60/analysis/S_fit_v2.json"
S01_RECHECK_V2 = "runs/E03_null60/analysis/s01_recheck_v2.json"
OPAC_CACHE = "runs/S01_validation/station_E02.npz"   # same 37x37 az-61 station

BIN_DEG = 3.0
TAN_MAX = 1.0
AZ_DEG = 61.0
VOID_CENTRE = (-1.7129345992588991, -6.8702054311014615, 12.263833121036134)
VOID_L = 3.0
VOID_YAW = 61.0
WINDOW = Window(10.0, 50.0, 174.0, 214.0)
WIDEN_DEG = 5.0
INSET_DEG = MARGIN_DEG            # 8 deg, the S01/E03 rule (>= 5 deg asked)
CONE_DEG = 12.0                   # pairing: away = angle to the void axis
PAIRS = {
    "main": {"ref": "runs/E03_ref_a30cross", "void": "runs/E03_void_a30cross",
             "window": WINDOW, "seeds": [31415, 27182], "n_events": 2300000},
    "w25": {"ref": "runs/E03_ref_a30cross_w25",
            "void": "runs/E03_void_a30cross_w25",
            "window": WINDOW.widened(WIDEN_DEG), "seeds": [73311, 90210],
            "n_events": 200000},
}


def log(msg):
    print(f"[E03 anchor] {msg}", flush=True)


# --------------------------------------------------------------- model setup

def build_station():
    return Station(name="E03_a30cross", azimuth_deg=AZ_DEG, bin_deg=BIN_DEG,
                   tan_max=TAN_MAX)


def load_opacities(station):
    """Station aperture opacities: reuse the S01 cache (same grid/orientation)."""
    path = os.path.join(ROOT, OPAC_CACHE)
    if not os.path.exists(path):
        raise SystemExit(f"missing station opacity cache {OPAC_CACHE}; build "
                         "it with tools/surrogate/validate.py first")
    z = np.load(path)
    opac = StationOpacities.__new__(StationOpacities)
    opac.station, opac.n_ap, opac.density = station, 4, 2.3
    opac.ox, opac.oy, opac.dirs = z["ox"], z["oy"], z["dirs"]
    opac.X_sub, opac.X = z["X_sub"], z["X"]
    opac.slices = (slice(0, station.n), slice(0, station.n))
    opac.tx, opac.ty = station.cx, station.cy
    if opac.X.shape != (station.n, station.n):
        raise SystemExit("opacity cache grid does not match the station")
    return opac


def load_survival():
    d = json.load(open(os.path.join(ROOT, S_FIT_V2)))
    S = SurvivalModel.from_dict(d["fit_v2"])
    return S, {"version": d["version"], "x_valid_mwe": list(S.valid_range),
               "params": d["fit_v2"]["fit"]["params"],
               "source": S_FIT_V2}


def window_mask(station, win, inset_deg=0.0):
    """Boolean mask on the station grid: bin centre inside the window."""
    th, ph = station.theta_phi(station.cx, station.cy)
    return win.contains(np.degrees(th), ph, inset_deg)


def void_box():
    return BoxVoid(np.asarray(VOID_CENTRE, float), VOID_L, yaw_deg=VOID_YAW)


# --------------------------------------------------------------- measured maps

def flip_covariance(a, b, nbin, t_ref, t_void):
    """Exact covariance of the paired difference from the event-level flips.

    A vanish contributes -1/T_ref, an appear +1/T_void, a move -1/T_ref to
    its source bin and +1/T_void to its destination (S01 step 2, with the two
    exposures kept separate; they are equal for these runs).
    """
    n = nbin * nbin
    V = np.zeros((n, len(a)))
    a = np.asarray(a, np.int64)
    b = np.asarray(b, np.int64)
    k = np.flatnonzero(a >= 0)
    V[a[k], k] -= 1.0 / float(t_ref)
    k = np.flatnonzero(b >= 0)
    V[b[k], k] += 1.0 / float(t_void)
    return V @ V.T, V


def measured_pair(ref_path, void_path, station):
    """Paired Δr [Hz], its flip covariance and the counts, on the tan grid."""
    ref = vd.load_tracks(os.path.join(ROOT, ref_path))
    vo = vd.load_tracks(os.path.join(ROOT, void_path))
    t_ref = float(ref["_meta"]["exposure_s"])
    t_void = float(vo["_meta"]["exposure_s"])
    ex = vd.excess_template(ref, vo, station.edges, "mip", t_ref, t_void,
                            pair=False, paired_err=True)
    C, V = flip_covariance(ex["flip_a"], ex["flip_b"], station.n, t_ref, t_void)
    m_ref = vd.sample_mask(ref, "mip")
    m_void = vd.sample_mask(vo, "mip")
    n_ref = vd.bin_map(ref, m_ref, station.edges)
    n_void = vd.bin_map(vo, m_void, station.edges)
    a = np.asarray(ex["flip_a"], np.int64)
    b = np.asarray(ex["flip_b"], np.int64)
    return {
        "dr": ex["dr"], "C": C, "V": V, "flip_a": a, "flip_b": b,
        "n_ref": n_ref, "n_void": n_void,
        "counts_ref": int(m_ref.sum()), "counts_void": int(m_void.sum()),
        "t_ref": t_ref, "t_void": t_void,
        "exposure_ratio": t_void / t_ref,
        "flips": {"n": int(len(a)),
                  "vanish": int(np.sum((a >= 0) & (b < 0))),
                  "appear": int(np.sum((a < 0) & (b >= 0))),
                  "move": int(np.sum((a >= 0) & (b >= 0)))},
        "dr_meta": {"n_events_ref": int(ref["_meta"].get("events_generated",
                                                         0)),
                    "n_events_void": int(vo["_meta"].get("events_generated",
                                                         0))},
    }


def region_flip_error(a, b, mask, t_ref, t_void):
    """Variance of the summed Δr over a region, from the crossing flips."""
    mf = np.asarray(mask, bool).ravel()
    a = np.asarray(a, np.int64)
    b = np.asarray(b, np.int64)
    ina = np.zeros(len(a), bool)
    inb = np.zeros(len(b), bool)
    ka, kb = a >= 0, b >= 0
    ina[ka] = mf[a[ka]]
    inb[kb] = mf[b[kb]]
    d = inb.astype(float) / float(t_void) - ina.astype(float) / float(t_ref)
    return {"crossers": int(np.count_nonzero(d)),
            "signed_flips": int(round(np.sum(
                inb.astype(int) - ina.astype(int)))),
            "err_hz": float(math.sqrt(float(np.sum(d * d))))}


# --------------------------------------------------------------- inference

def _dchi2(support, C):
    """pinv(C) and the chi2 normalisation on the support."""
    Cs = C[np.ix_(support, support)]
    Ci = np.linalg.pinv(Cs, rcond=1e-6, hermitian=True)
    rank = int(np.linalg.matrix_rank(Cs))
    return Cs, Ci, rank


def gls_amplitude(dr, mu, C, mask, tag=""):
    """GLS amplitude of the template on the bins of ``mask`` that carry data."""
    dr = np.asarray(dr, float).ravel()
    mu = np.asarray(mu, float).ravel()
    m0 = np.abs(mu).max()
    support = np.flatnonzero(np.asarray(mask, bool).ravel()
                             & ((np.abs(C) > 0).any(axis=1)
                                | (np.abs(mu) > 1e-4 * m0)))
    if support.size < 3:
        return {"a": float("nan"), "sigma": float("nan"), "tag": tag}
    Cs, Ci, rank = _dchi2(support, C)
    d = dr[support]
    m = mu[support]
    den = float(m @ Ci @ m)
    num = float(m @ Ci @ d)
    a = num / den if den > 0 else float("nan")
    sig = 1.0 / math.sqrt(den) if den > 0 else float("nan")
    r = d - a * m
    chi2 = float(r @ Ci @ r)
    ndof = max(rank - 1, 1)
    from scipy.stats import chi2 as chi2dist
    out = {"a": a, "sigma": sig, "z_from_zero": a / sig if sig else None,
           "n_support": int(support.size), "rank": rank,
           "chi2": chi2, "ndof": ndof, "chi2_per_dof": chi2 / ndof,
           "p_value": float(chi2dist.sf(chi2, ndof)), "tag": tag}
    # diagonal (move-blind) cross-check
    dg = np.diag(C)[support]
    keep = dg > 0
    if keep.any():
        w = 1.0 / dg[keep]
        den_d = float(m[keep] @ (w * m[keep]))
        out["diag_a"] = float(m[keep] @ (w * d[keep])) / den_d
        out["diag_sigma"] = 1.0 / math.sqrt(den_d)
    return out


def region_excess(dr, mask, a, b, t_ref, t_void):
    """Total paired excess over a region with its flip-based error."""
    dr = np.asarray(dr, float)
    d = float(np.sum(dr[np.asarray(mask, bool)]))
    e = region_flip_error(a, b, mask, t_ref, t_void)
    return {"excess_hz": d, "err_hz": e["err_hz"],
            "z": d / e["err_hz"] if e["err_hz"] else None,
            "crossing_flips": e["crossers"],
            "signed_flips": e["signed_flips"]}


def localisation(dr, C, mu, mask, station):
    """Template-weighted centroid of the data vs the template's own centroid.

    Weights are the template (matched centroid): the data centroid is
    ``sum(w dr)/sum(w)`` with ``w = mu`` in the region, and its covariance is
    ``w^T C w / (sum w)^2`` from the exact flip covariance.  The offset is
    reported in bins, in tan units and as the angle between the two centroid
    directions (the localisation test of the R/R^T fix).
    """
    w = np.where(np.asarray(mask, bool), np.asarray(mu, float), 0.0)
    sw = float(w.sum())
    grid = np.mgrid[0:dr.shape[0], 0:dr.shape[1]]
    if sw == 0 or np.abs(w).sum() == 0:
        return {}
    c_pred = np.array([float((w * grid[k]).sum()) / sw for k in range(2)])
    den = float(np.sum(w * np.asarray(dr, float)))
    if den <= 0:
        return {"note": "non-positive matched excess; centroid undefined",
                "sum_weights": sw}
    c_meas = np.array([float((w * np.asarray(dr, float) * grid[k]).sum()) / den
                       for k in range(2)])
    wf = w.ravel()
    N = float(wf @ np.asarray(C, float) @ wf)
    # ratio estimator delta method: Var(c) = [Var(N_x) - 2 c Cov(N_x, D)
    # + c^2 Var(D)] / D^2, so a common amplitude fluctuation cancels
    sig = []
    for k in range(2):
        wk = (w * grid[k]).ravel()
        Nk = float(wk @ np.asarray(C, float) @ wk)
        Ckd = float(wk @ np.asarray(C, float) @ wf)
        v = (Nk - 2.0 * c_meas[k] * Ckd + c_meas[k] ** 2 * N) / (den * den)
        sig.append(math.sqrt(max(v, 0.0)))
    step = float(station.edges[1] - station.edges[0])

    def tan_of(c):
        return station.edges[0] + (np.asarray(c) + 0.5) * step

    u_m = station.world_dirs(*tan_of(c_meas))[0]
    u_p = station.world_dirs(*tan_of(c_pred))[0]
    ang = math.degrees(math.acos(float(np.clip(u_m @ u_p, -1.0, 1.0))))
    return {"centroid_bins_ij": {"meas": c_meas.tolist(),
                                 "pred": c_pred.tolist()},
            "offset_bins_ij": (c_meas - c_pred).tolist(),
            "offset_tan": ((c_meas - c_pred) * step).tolist(),
            "sigma_bins_ij": sig,
            "sigma_tan_ij": [s * step for s in sig],
            "offset_deg": ang,
            "sigma_deg": math.degrees(math.atan(math.hypot(*[s * step
                                                             for s in sig]))),
            "z_offset_per_axis": [float((c_meas[k] - c_pred[k]) / sig[k])
                                  for k in range(2) if sig[k]],
            "sum_weights": sw, "matched_excess": den}


def shift_scan(dr, C, mu, mask, r=5):
    """Matched-filter significance of the template shifted by (di, dj) bins."""
    w0 = np.where(np.asarray(mask, bool), np.asarray(mu, float), 0.0)
    dr = np.asarray(dr, float)
    rows = []
    best = (-np.inf, 0, 0)
    for di in range(-r, r + 1):
        for dj in range(-r, r + 1):
            w = np.roll(np.roll(w0, di, axis=0), dj, axis=1) * mask
            wf = w.ravel()
            var = float(wf @ C @ wf)
            if var <= 0:
                continue
            z = float(wf @ dr.ravel()) / math.sqrt(var)
            rows.append((di, dj, z))
            if z > best[0]:
                best = (z, di, dj)
    z0 = [row[2] for row in rows if row[0] == 0 and row[1] == 0]
    zmap = {(a, b): c for a, b, c in rows}
    curv = {}
    for axis, name in ((0, "tx"), (1, "ty")):
        vals = []
        for s in (-1, 1):
            key = (s, 0) if axis == 0 else (0, s)
            if key in zmap and z0:
                vals.append(z0[0] ** 2 - zmap[key] ** 2)
        if vals:
            curv[f"dz2_per_bin_{name}"] = float(np.mean(vals))
            curv[f"sigma_from_curvature_{name}_bins"] = (
                1.0 / math.sqrt(float(np.mean(vals)))
                if np.mean(vals) > 0 else None)
    return {"best_shift_bins": [best[1], best[2]], "best_z": best[0],
            "z_at_zero": z0[0] if z0 else None,
            "delta_z2": (best[0] ** 2 - z0[0] ** 2) if z0 else None,
            "curvature": curv,
            "scan": [[int(a), int(b), float(c)] for a, b, c in rows]}


def window_amplitude(dr, mu, a, b, ij, radius, station, t_ref, t_void,
                     tag=""):
    """Window sum of Δr around a bin (the E02/S01 planning statistic)."""
    n = station.n
    sl = (slice(max(ij[0] - radius, 0), min(ij[0] + radius + 1, n)),
          slice(max(ij[1] - radius, 0), min(ij[1] + radius + 1, n)))
    d = float(np.sum(np.asarray(dr, float)[sl]))
    m = float(np.sum(np.asarray(mu, float)[sl]))
    w = vd.window_flip_error(a, b, (n, n), ij, radius, t_void)
    return {"radius_bins": radius, "centre_bin": [int(ij[0]), int(ij[1])],
            "d_hz": d, "mu_hz": m, "sigma_hz": w["err_hz"],
            "crossers": w["crossers"],
            "z": (d - m) / w["err_hz"] if w["err_hz"] else None,
            "a": d / m if m else None, "tag": tag}


def old_direction(station, opac, S, K, M, r0, mask):
    """The pre-E07 template: the void direction as ``R d`` instead of ``R^T d``.

    ``R`` is the detector -> world rotation, so ``R d`` is the mirror of the
    true detector-frame direction.  The pre-fix code used it to place the
    evaluation window; the chord itself is computed per bin (geometry), so the
    visible effect is that the window is placed on the *wrong* sky patch.
    """
    R = station.rotation()
    d = np.asarray(VOID_CENTRE, float) - station.origin
    v = R @ d
    tx_old, ty_old = float(v[0] / v[2]), float(v[1] / v[2])
    box = void_box()
    dist = float(np.linalg.norm(d))
    rad = box.angular_radius(dist)
    radius_bins = int(math.ceil((rad + 0.5 * station.bin_deg)
                                / station.bin_deg)) + 2
    wx, wy = station.window(tx_old, ty_old, radius_bins)
    ox, oy = opac.slices
    lx = slice(max(wx.start, ox.start), min(wx.stop, ox.stop))
    ly = slice(max(wy.start, oy.start), min(wy.stop, oy.stop))
    sub = opac.subset(slice(lx.start - ox.start, lx.stop - ox.start),
                      slice(ly.start - oy.start, ly.stop - oy.start))
    Rr, _, _ = void_ratio_map(station, box, S, sub, n_ang=4)
    full = np.ones((station.n, station.n))
    full[lx, ly] = Rr
    src = r0 * (full - 1.0) * mask
    mu = K.apply(M.apply(src, station, opac_full_x(station, opac)), station,
                 opac_full_x(station, opac))
    th, ph = station.theta_phi(np.array([tx_old]), np.array([ty_old]))
    jx = int(np.argmin(np.abs(station.cx[:, 0] - tx_old)))
    jy = int(np.argmin(np.abs(station.cy[0, :] - ty_old)))
    tx_new, ty_new = station.local_slopes(np.asarray(VOID_CENTRE, float))
    jxn = int(np.argmin(np.abs(station.cx[:, 0] - tx_new)))
    jyn = int(np.argmin(np.abs(station.cy[0, :] - ty_new)))
    return {"tan": [tx_old, ty_old], "theta_phi_deg": [float(np.degrees(th[0])),
                                                      float(ph[0])],
            "bin": [jx, jy], "fixed_bin": [jxn, jyn],
            "separation_bins": float(math.hypot(jx - jxn, jy - jyn)),
            "radius_bins": radius_bins,
            "window": [[lx.start, lx.stop], [ly.start, ly.stop]],
            "max_abs_R_minus_1_in_window": float(np.abs(Rr - 1).max()),
            "mu_max_hz": float(mu.max()), "mu_sum_hz": float(mu.sum()),
            "mu_hz": mu}


# --------------------------------------------------------------- pairing

def _read_events(path):
    import uproot
    with uproot.open(path) as f:
        t = f["events"]
        return {k: t[k].array(library="np") for k in t.keys()}


def _unit_dirs(theta_deg, phi_deg):
    t = np.radians(np.asarray(theta_deg, float))
    p = np.radians(np.asarray(phi_deg, float))
    return np.stack([np.sin(t) * np.sin(p), np.sin(t) * np.cos(p),
                     np.cos(t)], axis=-1)


def pairing_check(ref_root, void_root, n_events, axis, thresholds=(10, 12, 15,
                                                                  20)):
    """Bit identity of the events away from the void cone, and the flips."""
    r = _read_events(ref_root)
    v = _read_events(void_root)
    iev_r = np.asarray(r["event"], np.int64)
    iev_v = np.asarray(v["event"], np.int64)
    keep = iev_v < n_events                       # the void run's prefix
    iev_v = iev_v[keep]
    order = np.argsort(iev_r)
    iev_r = iev_r[order]
    for k in r:
        r[k] = r[k][order]
    v = {k: (val[keep] if k != "event" else iev_v) for k, val in v.items()}
    pos = np.searchsorted(iev_r, iev_v)
    ok = (pos < len(iev_r)) & (iev_r[np.clip(pos, 0, len(iev_r) - 1)] == iev_v)
    pos = pos[ok]
    cols = [k for k in r if k != "event"]
    identical = np.ones(len(pos), bool)
    per_col = {}
    for k in cols:
        a = np.asarray(r[k], float)[pos]
        b = np.asarray(v[k], float)[ok]
        eq = (a == b) | (np.isnan(a) & np.isnan(b))
        per_col[k] = int(np.sum(~eq))
        identical &= eq
    u = _unit_dirs(v["theta_true_deg"][ok], v["phi_true_deg"][ok])
    cosang = np.clip(u @ axis, -1.0, 1.0)
    ang = np.degrees(np.arccos(cosang))
    away = ang > CONE_DEG
    by_cone = {}
    for th in thresholds:
        aw = ang > th
        by_cone[str(th)] = {
            "n_away": int(aw.sum()),
            "n_not_identical": int(np.sum(aw & ~identical)),
            "fraction_identical": (float(identical[aw].mean())
                                   if aw.sum() else None)}
    bad = np.flatnonzero(away & ~identical)
    # rows present in only one of the two runs (an event may gain or lose its
    # last bar hit): they must sit in the void cone
    ur = _unit_dirs(r["theta_true_deg"], r["phi_true_deg"])
    uv = _unit_dirs(v["theta_true_deg"], v["phi_true_deg"])
    ang_r = np.degrees(np.arccos(np.clip(ur @ axis, -1.0, 1.0)))
    ang_v = np.degrees(np.arccos(np.clip(uv @ axis, -1.0, 1.0)))
    only_r = np.setdiff1d(iev_r, iev_v)
    only_v = np.setdiff1d(iev_v, iev_r)
    out_only = {}
    for name, ids, angs in (("only_ref", only_r, ang_r),
                            ("only_void", only_v, ang_v)):
        m = np.isin(np.asarray(r["event"] if name == "only_ref"
                               else v["event"], np.int64), ids)
        a = angs[m]
        out_only[name] = {
            "n": int(m.sum()),
            "fraction_inside_15deg_of_axis": (float(np.mean(a < 15.0))
                                              if a.size else None),
            "median_angle_deg": float(np.median(a)) if a.size else None}
    d_rock = (np.asarray(r["rock_before_m"], float)[pos]
              - np.asarray(v["rock_before_m"], float)[ok])
    return {"ref": os.path.relpath(ref_root, ROOT),
            "void": os.path.relpath(void_root, ROOT),
            "n_events_void_range": int(n_events),
            "n_rows_ref": int(len(iev_r)), "n_rows_void": int(len(iev_v)),
            "n_common": int(len(pos)),
            "n_identical_all": int(identical.sum()),
            "fraction_identical_all": (float(identical.mean())
                                       if len(pos) else None),
            "cone_deg": CONE_DEG,
            "cone_definition": "angle between the arrival direction and the "
                               "void axis (a zenith-only criterion is invalid "
                               "off-axis); the cube subtends ~8.5 deg radius, "
                               "~10.5 deg to a corner",
            "by_cone": by_cone,
            "rows_in_one_run_only": out_only,
            "n_away": int(away.sum()),
            "n_away_not_identical": int(np.sum(away & ~identical)),
            "fraction_identical_away": (float(identical[away].mean())
                                        if away.sum() else None),
            "n_inside_cone": int((~away).sum()),
            "n_inside_cone_not_identical": int(np.sum(~away & ~identical)),
            "away_not_identical_angles_deg": np.round(ang[bad], 2).tolist(),
            "away_not_identical_median_abs_drock_m": (float(np.median(
                np.abs(d_rock[bad]))) if len(bad) else None),
            "per_column_differences": per_col,
            "pass": bool(by_cone["15"]["n_not_identical"] == 0)}


def seeds_independent(ref_a, ref_b, n=2000):
    """Are two reference runs RNG-independent?  Compare a continuous column."""
    a = _read_events(ref_a)
    b = _read_events(ref_b)
    k = "E0_GeV"
    n = min(n, len(a[k]), len(b[k]))
    same = float(np.mean(np.asarray(a[k])[:n] == np.asarray(b[k])[:n]))
    return {"run_a": os.path.relpath(ref_a, ROOT),
            "run_b": os.path.relpath(ref_b, ROOT),
            "column": k, "n_compared": int(n),
            "fraction_identical_rows_at_same_position": same,
            "note": "two runs sharing seeds would agree event by event; a "
                    "continuous column is used because the row *positions* "
                    "differ when a hit is added or lost"}


# --------------------------------------------------------------- joint amplitude

def joint_with_e02(a_anchor, sig_anchor):
    """Inverse-variance combination of the six E02 sizes and the anchor."""
    d = json.load(open(os.path.join(ROOT, S01_RECHECK_V2)))
    per = d["step2"]["per_L"]
    e02 = {L: {"a": float(v["a"]), "sigma": float(v["sigma"])}
           for L, v in per.items()}
    w = {L: 1.0 / v["sigma"] ** 2 for L, v in e02.items()}
    sw = sum(w.values())
    a_e02 = sum(w[L] * e02[L]["a"] for L in e02) / sw
    sig_e02 = 1.0 / math.sqrt(sw)
    w_a = 1.0 / sig_anchor ** 2
    a_j = (sw * a_e02 + w_a * a_anchor) / (sw + w_a)
    sig_j = 1.0 / math.sqrt(sw + w_a)
    return {"e02_per_size": e02,
            "e02_joint_from_per_size": {"a": a_e02, "sigma": sig_e02},
            "e02_joint_s01_recheck": d["step2"]["joint"],
            "combination_reproduces_s01": bool(
                abs(a_e02 - d["step2"]["joint"]["a"]) < 1e-3
                and abs(sig_e02 - d["step2"]["joint"]["sigma"]) < 1e-3),
            "anchor": {"a": a_anchor, "sigma": sig_anchor},
            "joint_e02_plus_anchor": {"a": a_j, "sigma": sig_j,
                                      "n_terms": len(e02) + 1},
            "s01_cubes": "pending (S01_void_L4.0 / L3.0 still running); not "
                         "included",
            "estimator": "inverse variance (reproduces the S01 joint exactly); "
                         "cross-size and cross-run correlations are neglected, "
                         "as in S01 step 2"}


# --------------------------------------------------------------- figures

def _figures(res, station, maps, fig_dir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(fig_dir, exist_ok=True)
    e = station.edges
    ext = [e[0], e[-1], e[0], e[-1]]
    dr = maps["dr_main"]
    mu = maps["mu_main"]
    an = maps["analysed_main"]
    var = np.diag(maps["C_main"]).reshape(station.n, station.n)
    with np.errstate(divide="ignore", invalid="ignore"):
        zmap = np.where(var > 0, dr / np.sqrt(var), np.nan)

    # 1. maps: measured, surrogate, per-bin z
    fig, axs = plt.subplots(1, 3, figsize=(12.6, 3.9))
    sc = 1e5
    vmax = max(np.abs(dr * sc).max(), np.abs(mu * sc).max())
    for ax, m, title, lim in (
            (axs[0], dr * sc, "measured paired Δr", (-vmax, vmax)),
            (axs[1], mu * sc, "surrogate (fixed R$^T$, S$_v2$)",
             (-vmax, vmax)),
            (axs[2], zmap, "per-bin z (diag flip)", (-4, 4))):
        # imshow fills (row, col) = (tan x, tan y): transpose so that the
        # horizontal axis is tan x
        im = ax.imshow(m.T, origin="lower", extent=ext, cmap="RdBu_r",
                       vmin=lim[0], vmax=lim[1])
        ax.contour(station.cx.T, station.cy.T, an.T.astype(float),
                   levels=[0.5], colors="k", linewidths=0.7,
                   linestyles=":")
        ax.plot(res["direction"]["tan"][0], res["direction"]["tan"][1], "ks",
                ms=5, mfc="none", label="fixed R$^T$")
        ax.plot(res["old_direction"]["tan"][0],
                res["old_direction"]["tan"][1], "kx", ms=7, mew=1.4,
                label="old R")
        ax.set_xlabel("tan x (detector)")
        ax.set_ylabel("tan y (detector)")
        ax.set_title(title, fontsize=9)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    axs[0].legend(fontsize=7, loc="upper left")
    fig.suptitle(f"E03 a30cross: a = {res['amplitude']['a']:.2f} ± "
                 f"{res['amplitude']['sigma']:.2f}, χ²/dof "
                 f"{res['amplitude']['chi2_per_dof']:.2f}", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "E03_anchor_maps.png"), dpi=150)
    plt.close(fig)

    # 2. localisation: shift scan + marginal profiles
    fig, axs = plt.subplots(1, 3, figsize=(12.6, 3.7))
    sc_scan = np.full((11, 11), np.nan)
    for (di, dj, zz) in res["shift_scan"]["scan"]:
        sc_scan[di + 5, dj + 5] = zz
    im = axs[0].imshow(sc_scan, origin="lower", extent=[-5.5, 5.5, -5.5, 5.5],
                       cmap="viridis")
    axs[0].plot(res["shift_scan"]["best_shift_bins"][0],
                res["shift_scan"]["best_shift_bins"][1], "r+", ms=12, mew=2)
    axs[0].plot(0, 0, "wo", ms=6, mfc="none")
    axs[0].set_xlabel("shift along tan y [bins]")
    axs[0].set_ylabel("shift along tan x [bins]")
    axs[0].set_title("matched-filter z vs template shift", fontsize=9)
    fig.colorbar(im, ax=axs[0], fraction=0.046, pad=0.03)
    dsel = np.where(an, dr, 0.0)
    msel = np.where(an, mu, 0.0)
    for ax, axis, lab in ((axs[1], 0, "tan x"), (axs[2], 1, "tan y")):
        prof_d = dsel.sum(axis=1 - axis) * sc
        prof_m = msel.sum(axis=1 - axis) * sc
        ax.step(e[:-1], prof_d, where="post", color="C3", label="measured")
        ax.step(e[:-1], prof_m, where="post", color="C0", label="surrogate")
        ax.axvline(res["direction"]["tan"][axis], color="k", ls="--", lw=0.8)
        ax.axhline(0, color="k", lw=0.6)
        ax.set_xlabel(f"{lab} (detector)")
        ax.set_ylabel("Δr profile [1e-5 Hz]")
        ax.set_title(f"{lab} profile in the analysed region", fontsize=9)
        ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "E03_anchor_localisation.png"), dpi=150)
    plt.close(fig)

    # 3. tripwire
    fig, axs = plt.subplots(1, 2, figsize=(8.6, 3.7))
    y = maps["dr_w25"][maps["tripwire_mask"]]
    x = maps["dr_main"][maps["tripwire_mask"]]
    vy = np.diag(maps["C_w25"]).reshape(station.n, station.n)[
        maps["tripwire_mask"]]
    vx = np.diag(maps["C_main"]).reshape(station.n, station.n)[
        maps["tripwire_mask"]]
    axs[0].errorbar(x * sc, y * sc, xerr=np.sqrt(vx) * sc,
                    yerr=np.sqrt(vy) * sc, fmt=".", ms=3, lw=0.6, alpha=0.8)
    lim = [min(x.min(), y.min()) * sc * 1.4, max(x.max(), y.max()) * sc * 1.4]
    axs[0].plot(lim, lim, "k--", lw=0.8)
    axs[0].set_xlabel("Δr main pair [1e-5 Hz]")
    axs[0].set_ylabel("Δr w25 pair [1e-5 Hz]")
    axs[0].set_title(f"common analysed bins ({int(maps['tripwire_mask'].sum())})",
                     fontsize=9)
    t = res["tripwire"]
    axs[1].hist(maps["tripwire_z"], bins=18, color="C0", alpha=0.8)
    axs[1].axhline(0, color="k", lw=0.6)
    axs[1].set_xlabel("z = (Δr$_{main}$ − Δr$_{w25}$)/σ")
    axs[1].set_ylabel("bins")
    axs[1].set_title(f"χ²/dof {t['chi2_per_dof']:.2f}, p {t['p_value']:.2f}, "
                     f"max|z| {t['max_abs_z']:.2f}", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "E03_anchor_tripwire.png"), dpi=150)
    plt.close(fig)


# --------------------------------------------------------------- records

REQUIRED = ("run_id", "exp_id", "timestamp", "kind", "hardware", "params",
            "metrics", "status", "artifacts", "notes")


def _sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_schema(rec):
    """Check a record against the schema of the existing results.jsonl lines."""
    missing = [k for k in REQUIRED if k not in rec]
    if missing:
        raise ValueError(f"record {rec.get('run_id')} missing {missing}")
    dt.datetime.fromisoformat(rec["timestamp"])
    for k in ("hardware", "params", "metrics", "artifacts"):
        if not isinstance(rec[k], dict):
            raise ValueError(f"{k} must be an object")
    if rec["status"] not in ("ok", "failed", "aborted"):
        raise ValueError("bad status")
    if not rec["run_id"].startswith("E03_"):
        raise ValueError("bad run_id")
    return True


def record(run_id, params, metrics, notes, artifacts_dir=OUT):
    rec = {"run_id": run_id, "exp_id": "E03",
           "timestamp": dt.datetime.now(dt.timezone.utc).isoformat(
               timespec="seconds"),
           "kind": "analysis (no particle transport)",
           "hardware": {"host": socket.gethostname(), "threads": 4},
           "params": params, "metrics": metrics, "status": "ok",
           "artifacts": dict(artifacts_dir=os.path.relpath(artifacts_dir,
                                                           ROOT)),
           "notes": notes}
    j = os.path.join(OUT, "anchor.json")
    if os.path.exists(j):
        rec["artifacts"]["anchor_json_sha256"] = _sha(j)
    check_schema(rec)
    import fcntl
    mode = "r+" if os.path.exists(RESULTS) else "w+"
    with open(RESULTS, mode) as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        try:
            f.seek(0)
            keep = []
            for line in f:
                try:
                    if json.loads(line).get("run_id") == run_id:
                        continue
                except json.JSONDecodeError:
                    pass
                keep.append(line)
            f.seek(0)
            f.truncate()
            f.writelines(keep)
            f.write(json.dumps(rec, default=float) + "\n")
            f.flush()
        finally:
            fcntl.flock(f, fcntl.LOCK_UN)
    check_schema(json.loads(json.dumps(rec)))
    return rec


# --------------------------------------------------------------- main

def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-pairing", action="store_true")
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args(argv)
    t_start = time.time()
    os.makedirs(args.out, exist_ok=True)
    paths = {"json": os.path.join(args.out, "anchor.json"),
             "maps": os.path.join(args.out, "maps.npz")}

    station = build_station()
    S, s_info = load_survival()
    opac = load_opacities(station)
    box = void_box()
    tx_v, ty_v = station.local_slopes(box.centre)
    dist = float(np.linalg.norm(box.centre - station.origin))
    log(f"void direction tan ({tx_v:.4f}, {ty_v:.4f}), distance {dist:.2f} m, "
        f"angular radius {box.angular_radius(dist):.2f} deg")

    K, k_info = build_kernel()
    M, m_info = build_msc_kernel()
    r0 = null_rate_map(station, S, opac.X)

    masks = {}
    for tag, meta in PAIRS.items():
        w = meta["window"]
        masks[tag] = {"window": window_mask(station, w),
                      "analysed": window_mask(station, w, INSET_DEG)}
    an = masks["main"]["analysed"]
    log(f"analysed region (main, inset {INSET_DEG:g} deg): "
        f"{int(an.sum())} bins")

    # ---- 1. pairing sanity ------------------------------------------------
    axis = box.centre / np.linalg.norm(box.centre)
    pairing = {}
    if not args.skip_pairing:
        for tag, meta in PAIRS.items():
            p = pairing_check(os.path.join(ROOT, meta["ref"], "sim/rock.root"),
                              os.path.join(ROOT, meta["void"], "sim/rock.root"),
                              int(meta.get("n_events", 2300000)),
                              axis)
            p["seeds"] = meta["seeds"]
            path = os.path.join(args.out, f"pairing_{tag}.json")
            with open(path, "w") as f:
                json.dump(p, f, indent=2)
                f.write("\n")
            pairing[tag] = p
            log(f"pairing {tag}: away>{CONE_DEG:g} deg "
                f"{p['fraction_identical_away']:.6f} identical "
                f"({p['n_away_not_identical']}/{p['n_away']} differ); "
                f"away>15 deg {p['by_cone']['15']['n_not_identical']} differ "
                f"of {p['by_cone']['15']['n_away']}; one-run-only rows: ref "
                f"{p['rows_in_one_run_only']['only_ref']['n']} "
                f"({100 * p['rows_in_one_run_only']['only_ref']['fraction_inside_15deg_of_axis']:.1f} % "
                f"inside 15 deg), void "
                f"{p['rows_in_one_run_only']['only_void']['n']} "
                f"({100 * p['rows_in_one_run_only']['only_void']['fraction_inside_15deg_of_axis']:.1f} %)")
        pairing["independence"] = seeds_independent(
            os.path.join(ROOT, PAIRS["main"]["ref"], "sim/rock.root"),
            os.path.join(ROOT, PAIRS["w25"]["ref"], "sim/rock.root"))

    # ---- 2. measured maps and templates ----------------------------------
    meas, tpl = {}, {}
    for tag, meta in PAIRS.items():
        meas[tag] = measured_pair(os.path.join(meta["ref"], "digi/tracks.npz"),
                                  os.path.join(meta["void"], "digi/tracks.npz"),
                                  station)
        t = void_template(station, box, S, K, opac, n_ang=4, msc=M, r0=r0,
                          window_mask=masks[tag]["window"])
        tpl[tag] = t
        log(f"{tag}: flips {meas[tag]['flips']}, T_ref {meas[tag]['t_ref']:.2f}"
            f" s, T_void {meas[tag]['t_void']:.2f} s, template sum "
            f"{t['mu_hz'].sum():.3e} Hz, S(X) outside "
            f"{100 * t['x_range']['outside_fraction']:.1f} %")

    # main: amplitude, shape, total excess, localisation
    amp = gls_amplitude(meas["main"]["dr"], tpl["main"]["mu_hz"],
                        meas["main"]["C"], an, tag="analysed")
    amp_all = gls_amplitude(meas["main"]["dr"], tpl["main"]["mu_hz"],
                            meas["main"]["C"], masks["main"]["window"],
                            tag="window")
    ex = region_excess(meas["main"]["dr"], an, meas["main"]["flip_a"],
                       meas["main"]["flip_b"], meas["main"]["t_ref"],
                       meas["main"]["t_void"])
    pred_total = float(np.sum(tpl["main"]["mu_hz"][an]))
    loc = localisation(meas["main"]["dr"], meas["main"]["C"],
                       tpl["main"]["mu_hz"], an, station)
    scan = shift_scan(meas["main"]["dr"], meas["main"]["C"],
                      tpl["main"]["mu_hz"], an)
    old = old_direction(station, opac, S, K, M, r0, masks["main"]["window"])
    ij_pred = tuple(int(round(c)) for c in
                    np.array([np.argmin(np.abs(station.cx[:, 0] - tx_v)),
                              np.argmin(np.abs(station.cy[0, :] - ty_v))]))
    win_amp = {f"{2 * r + 1}x{2 * r + 1}":
               window_amplitude(meas["main"]["dr"], tpl["main"]["mu_hz"],
                                meas["main"]["flip_a"],
                                meas["main"]["flip_b"], ij_pred, r, station,
                                meas["main"]["t_ref"],
                                meas["main"]["t_void"], tag=f"radius {r}")
               for r in (1, 2)}
    log(f"main: a = {amp['a']:.3f} +- {amp['sigma']:.3f}, chi2/dof "
        f"{amp['chi2_per_dof']:.2f} (p {amp['p_value']:.3f}); excess "
        f"{ex['excess_hz']:.3e} +- {ex['err_hz']:.3e} Hz (z {ex['z']:.1f}), "
        f"predicted {pred_total:.3e}")
    log(f"localisation: offset {np.round(loc['offset_bins_ij'], 2)} bins "
        f"(sigma {np.round(loc['sigma_bins_ij'], 2)}), angular "
        f"{loc['offset_deg']:.2f} +- {loc['sigma_deg']:.2f} deg; "
        f"z {np.round(loc['z_offset_per_axis'], 2)}; shift scan best "
        f"{scan['best_shift_bins']}")
    log(f"old R direction: bin {old['bin']} vs fixed {old['fixed_bin']} "
        f"({old['separation_bins']:.1f} bins), max|mu_old| "
        f"{old['mu_max_hz']:.2e} Hz")

    # ---- 3. nested-window tripwire ---------------------------------------
    com = an & masks["w25"]["analysed"]
    dr_n = meas["main"]["dr"]
    dr_w = meas["w25"]["dr"]
    v_n = np.diag(meas["main"]["C"]).reshape(station.n, station.n)
    v_w = np.diag(meas["w25"]["C"]).reshape(station.n, station.n)
    use = com & ((v_n + v_w) > 0) & np.isfinite(dr_n) & np.isfinite(dr_w)
    z = np.full(dr_n.shape, np.nan)
    z[use] = (dr_n[use] - dr_w[use]) / np.sqrt(v_n[use] + v_w[use])
    from scipy.stats import chi2 as chi2dist
    chi2v = float(np.nansum(z[use] ** 2))
    dof = int(use.sum())
    from statistics import NormalDist
    trip = {"n_bins": dof, "chi2": chi2v, "dof": dof,
            "chi2_per_dof": chi2v / max(dof, 1),
            "p_value": float(chi2dist.sf(chi2v, max(dof, 1))),
            "max_abs_z": float(np.nanmax(np.abs(z[use]))) if dof else None,
            "mean_z": float(np.nanmean(z[use])) if dof else None,
            "thresholds": {"chi2_per_dof": 1.5, "max_abs_z": 3.0},
            "fires": bool(dof and (chi2v / dof > 1.5
                                   or np.nanmax(np.abs(z[use])) >= 3.0)),
            "statistic": "nested_window_check (surrogate.window) evaluated on "
                         "the 3 deg tan grid instead of a (theta, phi) grid: "
                         "z = (dr_n - dr_w)/sqrt(var_n + var_w), the bins >= "
                         f"{INSET_DEG:g} deg inside the narrow window's edges "
                         "and inside the wide window's analysed region",
            "dr_ratio_common": float(np.sum(dr_w[use]) / np.sum(dr_n[use]))
            if np.sum(dr_n[use]) else None,
            "sum_main_hz": float(np.sum(dr_n[use])),
            "sum_w25_hz": float(np.sum(dr_w[use]))}
    amp_w = gls_amplitude(dr_w, tpl["w25"]["mu_hz"], meas["w25"]["C"], com,
                          tag="w25 common")
    trip["amplitude_w25"] = amp_w
    log(f"tripwire: {trip['n_bins']} bins, chi2/dof "
        f"{trip['chi2_per_dof']:.2f}, p {trip['p_value']:.3f}, max|z| "
        f"{trip['max_abs_z']:.2f} -> {'FIRES' if trip['fires'] else 'pass'}; "
        f"a_w25 = {amp_w['a']:.2f} +- {amp_w['sigma']:.2f}")

    # ---- 4. joint amplitude ----------------------------------------------
    joint = joint_with_e02(amp["a"], amp["sigma"])

    # ---- results ----------------------------------------------------------
    res = {
        "created": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "station": station.as_dict(), "void": box.as_dict(),
        "distance_m": dist, "angular_radius_deg": box.angular_radius(dist),
        "direction": {"tan": [tx_v, ty_v],
                      "theta_phi_deg": [float(np.degrees(
                          station.theta_phi(np.array([tx_v]),
                                            np.array([ty_v]))[0][0])),
                          float(station.theta_phi(
                              np.array([tx_v]), np.array([ty_v]))[1][0])],
                      "bin": [int(np.argmin(np.abs(station.cx[:, 0] - tx_v))),
                              int(np.argmin(np.abs(station.cy[0, :] - ty_v)))]},
        "windows": {t: {"window": PAIRS[t]["window"].as_dict(),
                        "window_bins": int(masks[t]["window"].sum()),
                        "analysed_bins": int(masks[t]["analysed"].sum()),
                        "seeds": PAIRS[t]["seeds"]} for t in PAIRS},
        "inset_deg": INSET_DEG,
        "survival": s_info, "kernel": {"K": k_info.get("sigma_deg_2d"),
                                       "M": m_info.get("sigma_deg_2d")},
        "pairing": pairing,
        "measured": {t: {"flips": meas[t]["flips"],
                         "t_ref_s": meas[t]["t_ref"],
                         "t_void_s": meas[t]["t_void"],
                         "counts_mip_ref": meas[t]["counts_ref"],
                         "counts_mip_void": meas[t]["counts_void"],
                         "exposure_ratio": meas[t]["exposure_ratio"]}
                     for t in meas},
        "amplitude": amp, "amplitude_window": amp_all,
        "excess_region": dict(ex, predicted_hz=pred_total,
                              ratio_meas_over_pred=(ex["excess_hz"] / pred_total
                                                    if pred_total else None)),
        "window_amplitudes": win_amp,
        "localisation": loc, "shift_scan": scan,
        "old_direction": {k: v for k, v in old.items() if k != "mu_hz"},
        "tripwire": trip, "joint": joint,
        "template": {t: {"sum_hz": float(tpl[t]["mu_hz"].sum()),
                         "x_range": tpl[t]["x_range"],
                         "radius_bins": tpl[t]["radius_bins"],
                         "msc": tpl[t]["msc"]} for t in tpl},
        "inputs": {"pairs": {t: {"ref": PAIRS[t]["ref"],
                                 "void": PAIRS[t]["void"]} for t in PAIRS},
                   "s_fit": S_FIT_V2, "opacities": OPAC_CACHE,
                   "kernels": list(KERNEL_NULLS)},
    }
    with open(paths["json"], "w") as f:
        json.dump(res, f, indent=2, default=float)
        f.write("\n")

    np.savez_compressed(
        paths["maps"], dr_main=dr_n, mu_main=tpl["main"]["mu_hz"],
        C_main_diag=np.diag(meas["main"]["C"]), dr_w25=dr_w,
        mu_w25=tpl["w25"]["mu_hz"], C_w25_diag=np.diag(meas["w25"]["C"]),
        analysed_main=an, analysed_w25=masks["w25"]["analysed"],
        window_main=masks["main"]["window"],
        window_w25=masks["w25"]["window"], tripwire_mask=use,
        tripwire_z=z, mu_old=old["mu_hz"],
        edges=station.edges, counts_ref=meas["main"]["n_ref"],
        counts_void=meas["main"]["n_void"])

    _figures(res, station,
             {"dr_main": dr_n, "mu_main": tpl["main"]["mu_hz"], "analysed_main":
              an, "C_main": meas["main"]["C"], "dr_w25": dr_w,
              "C_w25": meas["w25"]["C"], "tripwire_mask": use,
              "tripwire_z": z[use]}, FIG)

    # ---- records ----------------------------------------------------------
    if not args.skip_pairing:
        record("E03_anchor_pairing",
               {"command": "uv run python tools/analysis/e03_anchor.py",
                "cone_deg": CONE_DEG,
                "definition": "same seeds and threads: every event with an "
                              "arrival direction > cone from the void axis "
                              "must have every events column bit-identical"},
               {f"{t}_fraction_identical_away": pairing[t][
                   "fraction_identical_away"] for t in ("main", "w25")}
               | {f"{t}_n_away_not_identical": pairing[t][
                   "n_away_not_identical"] for t in ("main", "w25")}
               | {f"{t}_n_not_identical_beyond_15deg": pairing[t]["by_cone"][
                   "15"]["n_not_identical"] for t in ("main", "w25")}
               | {f"{t}_one_run_only_inside_15deg": pairing[t]
                  ["rows_in_one_run_only"]["only_ref"][
                      "fraction_inside_15deg_of_axis"]
                  for t in ("main", "w25")}
               | {"seeds_independent_fraction":
                  pairing["independence"][
                      "fraction_identical_rows_at_same_position"]},
               "E03 anchor pairing sanity: off-axis cone (angle to the void "
               "axis), both pairs; the w25 seeds are independent of the "
               "anchor pair")
    record("E03_anchor",
           {"command": "uv run python tools/analysis/e03_anchor.py",
            "template": "void_template K(M(r0(R-1)W)), fixed R^T direction "
                        "(E07 issue 1), S(X) v2, window in sampled space",
            "amplitude": "GLS, exact event-level flip covariance (moves "
                         "-1/+1, separate exposures)",
            "region": f"bin centres >= {INSET_DEG:g} deg inside the window"},
           {"a": amp["a"], "sigma_a": amp["sigma"],
            "chi2_per_dof": amp["chi2_per_dof"], "p_value": amp["p_value"],
            "ndof": amp["ndof"], "excess_hz": ex["excess_hz"],
            "excess_z": ex["z"],
            "excess_over_pred": (ex["excess_hz"] / pred_total
                                 if pred_total else None),
            "centroid_offset_bins": loc.get("offset_bins_ij"),
            "centroid_sigma_bins": loc.get("sigma_bins_ij"),
            "centroid_offset_deg": loc.get("offset_deg"),
            "shift_scan_best_bins": scan["best_shift_bins"],
            "old_direction_bin_separation": old["separation_bins"],
            "old_template_max_hz": old["mu_max_hz"],
            "n_flips": meas["main"]["flips"]["n"],
            "x_outside_fraction": tpl["main"]["x_range"]["outside_fraction"]},
           "E03 first off-axis surrogate test (a30cross, L = 3 m at alpha = "
           "30 deg cross-slope); S(X) v2 with ~3 % of the evaluations below "
           "58.1 m.w.e. (badged)")
    record("E03_anchor_tripwire",
           {"command": "uv run python tools/analysis/e03_anchor.py",
            "narrow": "runs/E03_ref_a30cross + E03_void_a30cross (2.3e6)",
            "wide": "runs/E03_ref_a30cross_w25 + E03_void_a30cross_w25 "
                    "(0.2e6, reseeded)",
            "statistic": "nested_window_check on the tan grid",
            "thresholds": trip["thresholds"]},
           {"chi2": trip["chi2"], "dof": trip["dof"],
            "chi2_per_dof": trip["chi2_per_dof"], "p_value": trip["p_value"],
            "max_abs_z": trip["max_abs_z"], "fires": trip["fires"],
            "a_w25": amp_w["a"], "sigma_a_w25": amp_w["sigma"],
            "dr_ratio_w25_over_main": trip["dr_ratio_common"], "n_bins":
            trip["n_bins"]},
           "E03 nested-window tripwire: gross-failure check only (E03_r1 §1: "
           "no power against a 5-10 % edge bias at N/8)")
    log("done in %.1f s" % (time.time() - t_start))
    return 0


if __name__ == "__main__":
    sys.exit(main())

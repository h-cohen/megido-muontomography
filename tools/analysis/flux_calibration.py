#!/usr/bin/env python3
"""C01 — flux calibration: fit the absolute scale k and a zenith tilt dn.

Model (experiments/specs/C01_flux_calibration.md, "Fit"):

    mu_i = T_meas * k * r_i^sim * (cos(theta_i))**dn / <(cos theta)**dn>_sim

with r_i^sim = n_i^sim / T_sim, so T_meas * k * r_i^sim = k * w * n_i^sim with
w = T_meas / T_sim (the exposure ratio).  An optional azimuthal nuisance
(1 + sum_m a_m cos m*phi + b_m sin m*phi) is fitted in the detector frame
(phi = atan2(tx, ty), consistent with tools/analysis/void_detection.py).

Both the measured and the simulated map use the same binning (default:
100 x 100 on [-2, 2]^2, identical to the measured `txtyN` object) and the
same detector-frame tan-angle convention, tx = tan(theta) sin(phi - 61 deg),
ty = tan(theta) cos(phi - 61 deg).

Selection: the simulated selection is re-derived here from the per-layer
digitisation columns (not read from the frozen `mip_all` flag) so that the
charge and sharing cuts can be varied without re-digitising.  The default
(2000 <= Q_tot <= 25000 ADC, r <= 0.5) reproduces `mip_all` exactly.

Usage:
  uv run python tools/analysis/flux_calibration.py \
      --sim runs/C01_sky_r2/digi/tracks.npz \
      --sim-alt runs/C01_sky_r3/digi/tracks.npz \
      --sim-continuous runs/C01_sky_r2_cont/digi/tracks.npz \
      -o runs/C01_fit
"""

import argparse
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)

import void_detection as vd  # noqa: E402  (tan_coords, load_tracks, exposure_of)

MEASURED_SKY = "data/measured/HistsOutSkyRoofPos0_runs37-57.root"
DET_AZIMUTH_DEG = 61.0
RATE_BIN_H = 0.4            # measured `rate` TProfile bin width [h] (T03 §9)
DEFAULT_BIN_N = 100         # txtyN is 100 x 100 on [-2, 2]^2
DEFAULT_QMIN, DEFAULT_QMAX, DEFAULT_RMAX = 2000.0, 25000.0, 0.5
DEFAULT_RADIUS_MAX = 1.10   # used bins: |tan| below the geometric acceptance edge
DEFAULT_MIN_DATA = 10.0     # used bins: at least this many measured events
LIVE_TIME_TAIL = 0.011      # events/(rate*live) = 0.99 (T03 §9): +/-1.1 %
NS_FLOOR = 0.5              # empty simulated bin = 0.5 +- 0.7 tracks (§7)
SLOPE_REFINE = 1            # internal refinement of the scaled-tangent deposit


# --------------------------------------------------------------- measured
def load_measured(path=MEASURED_SKY, live_time="profile"):
    """Measured open-sky map + live time from the HistsOut file itself.

    Everything is read from the file (no hard-coded numbers): `txtyN` is the
    100x100 count map and `rate` is the 0.4 h TProfile that defines the live
    time as (filled bins) x 0.4 h.  `live_time="events"` instead divides the
    event count by the profile's mean rate; the difference (1.1 %) is the
    live-time systematic carried in LIVE_TIME_TAIL.
    """
    import uproot

    f = uproot.open(path)
    h = f["txtyN"]
    edges = np.asarray(h.axes[0].edges(), dtype=float)
    H = np.asarray(h.values(flow=False), dtype=float)
    ev = f["dT"].member("fEntries")            # one entry per stored event
    cnt = np.asarray(f["rate"].counts(flow=False), dtype=float)
    val = np.asarray(f["rate"].values(flow=False), dtype=float)
    filled = float((cnt > 0).sum())
    rate_mean = float(np.nansum(val * cnt) / cnt.sum())
    live_profile = filled * RATE_BIN_H
    live_events = float(ev) / (rate_mean * 3600.0)
    live_h = live_profile if live_time == "profile" else live_events
    return {
        "path": os.path.relpath(os.path.abspath(path), ROOT),
        "H": H, "edges": edges,
        "n_events": float(ev), "n_map": float(H.sum()),
        "live_h": float(live_h),
        "live_h_profile": float(live_profile),
        "live_h_events": float(live_events),
        "rate_mean_hz": rate_mean,
        "rate_hz": float(ev) / (live_h * 3600.0),
        "edges_y": np.asarray(h.axes[1].edges(), dtype=float),
        "live_tail": LIVE_TIME_TAIL,
    }


def rebin_measured(meas, bin_n):
    """Coarsen the measured map by an integer factor (pilot statistics).

    `txtyN` is exactly the 8 x 8 rebin of `txty` (audit), so an integer
    downsample of the 100 x 100 map is the same map at coarser binning.
    """
    f = DEFAULT_BIN_N // int(bin_n)
    if f < 1 or DEFAULT_BIN_N % f:
        raise SystemExit(f"--bin-n must divide {DEFAULT_BIN_N} (got {bin_n})")
    H = meas["H"]
    ny, nx = H.shape
    H2 = H.reshape(ny // f, f, nx // f, f).sum((1, 3))
    e = meas["edges"][::f]
    out = dict(meas)
    out.update(H=H2, edges=e, edges_y=e, rebin_factor=f)
    return out


def audit_measured(path=MEASURED_SKY):
    """Object-level evidence used by experiments/reviews/C01_notes.md §1."""
    import uproot

    f = uproot.open(path)
    out = {"path": os.path.relpath(os.path.abspath(path), ROOT), "objects": {}}
    for key in f.keys():
        o = f[key]
        name = key.split(";")[0]
        cyc = int(key.split(";")[1])
        rec = {"class": o.classname, "cycle": cyc}
        for a in ("fEntries", "fTsumw"):
            try:
                rec[a] = float(o.member(a))
            except Exception:
                pass
        if isinstance(o, (uproot.behaviors.TH1.TH1, uproot.behaviors.TProfile.TProfile)):
            rec["axis"] = [[ax.low, ax.high, len(ax)] for ax in o.axes]
        out["objects"].setdefault(name, []).append(rec)

    # structural identities
    t800 = f["txty"].values(flow=False)
    t100 = f["txtyN"].values(flow=False)
    reb = t800.reshape(100, 8, 100, 8).sum((1, 3)) if t800.shape == (800, 800) else None
    out["txtyN_equals_8x8_rebin_of_txty"] = bool(reb is not None and np.array_equal(reb, t100))
    out["n_map_events"] = float(t100.sum())
    out["n_stored_events"] = float(f["dT"].member("fEntries"))
    out["map_efficiency"] = float(t100.sum() / f["dT"].member("fEntries"))
    # zero-track events (trigger without a reconstructible 4-layer track)
    out["n_no_track"] = float(f["dT"].member("fEntries") - f["Polar angle"].member("fEntries"))
    # one selected hit per layer per event
    out["hit_position_entries"] = [float(f[f"Hit Position cm Layer{i}"].member("fEntries"))
                                   for i in range(4)]
    out["multiplicity_mean"] = []
    out["single_bar_fraction"] = []
    for i in range(4):
        h = f[f"Hit Multiplicity on Layer{i}"]
        v = np.asarray(h.values(flow=False), float)
        c = np.asarray(h.axes[0].centers(), float)
        out["multiplicity_mean"].append(float((v * c).sum() / v.sum()))
        out["single_bar_fraction"].append(float(v[0] / v.sum()))
    out["bar_edge_fraction"] = []
    for i in range(4):
        b = np.asarray(f[f"bar hits Layer{i}"].values(flow=False), float)
        out["bar_edge_fraction"].append(float((b[0] + b[-1]) / b.sum()))
    # angle convention: txty marginals vs tan("Polar angle"), tan("azimuthal angle")
    m = load_measured(path)
    e = np.linspace(-90, 90, 721)
    cent = 0.5 * (e[:-1] + e[1:])
    te = m["edges"]
    ok = (np.tan(np.radians(cent)) > te[0]) & (np.tan(np.radians(cent)) < te[-1])
    conv = {}
    for nm, marg in (("tx", m["H"].sum(0)), ("ty", m["H"].sum(1))):
        for axis in ("Polar angle", "azimuthal angle"):
            v = np.asarray(f[axis].values(flow=False), float)
            hh, _ = np.histogram(np.tan(np.radians(cent[ok])), bins=te, weights=v[ok])
            if hh.sum() == 0:
                continue
            f_meas, f_ang = marg / marg.sum(), hh / hh.sum()
            conv[f"{nm}_vs_{axis}"] = float(np.abs(f_meas - f_ang)[np.isfinite(f_ang)].sum())
    out["marginal_L1_mismatch"] = conv
    out["live_time"] = {k: m[k] for k in ("live_h", "live_h_profile", "live_h_events",
                                          "rate_mean_hz", "rate_hz")}
    # radial occupancy of the accepted map
    xc = 0.5 * (te[:-1] + te[1:])
    X, Y = np.meshgrid(xc, xc)
    r = np.hypot(X, Y).ravel() if X.shape == m["H"].shape else None
    w = m["H"].ravel()
    o = np.argsort(r)
    cw = np.cumsum(w[o]) / w.sum()
    out["tan_radius_quantiles"] = {q: float(r[o][min(np.searchsorted(cw, q), len(o) - 1)])
                                   for q in (0.5, 0.9, 0.99, 0.999)}
    return out


# -------------------------------------------------------------- simulation
def load_sim(path):
    tr = vd.load_tracks(path)
    tr["_exposure_s"] = vd.exposure_of(tr)
    return tr


def sim_selection(tr, qmin=DEFAULT_QMIN, qmax=DEFAULT_QMAX, rmax=DEFAULT_RMAX,
                  sample="mip"):
    """Re-derive the reco-level selection from the per-layer columns.

    `mip` mirrors digitisation.mip_cut_mask: 4-of-4 track, every winning
    cluster with Q_tot in the band and (pair) r <= rmax; a single-bar cluster
    stores r = NaN and passes the sharing test.  `all4` keeps every 4-of-4
    track (no charge cut) - the background-inclusive bracket.
    """
    ht = np.asarray(tr["has_track"]) > 0
    if sample == "all4":
        return ht
    q = np.stack([tr[f"q_tot_L{i}"] for i in range(4)], axis=1).astype(float)
    r = np.stack([tr[f"r_L{i}"] for i in range(4)], axis=1).astype(float)
    okq = (q >= qmin) & (q <= qmax)
    okr = np.isnan(r) | (r <= rmax)
    return ht & np.all(okq & okr, axis=1)


def tan_map(tr, mask, edges):
    tx, ty = vd.tan_coords(tr, mask)
    ok = np.isfinite(tx) & np.isfinite(ty)
    H, _, _ = np.histogram2d(tx[ok], ty[ok], bins=(edges, edges))
    return H.astype(float)


def slope_map(tx, ty, edges, sx=1.0, sy=1.0, refine=None):
    """Simulated counts on the measured grid after scaling the tangents.

    `slope_map(..., sx, sy)` deposits (sx*tx, sy*ty) on the grid.  It is the
    *same* count vector as `tan_map` when sx = sy = 1 (up to the sub-bin
    deposit below), and it implements C01 §7: a measured tangent
    t_meas = s * t_true would be matched by the simulation if the simulated
    tangents are compressed by the same s.

    The deposit is cloud-in-cell (linear between the two neighbouring bin
    centres in each axis) rather than a plain histogram.  A histogram is a
    step function of s -- neighbouring s values give bit-identical maps -- and
    that stalls every numerical derivative and optimiser; CIC makes the map a
    continuous, piecewise-linear function of s.

    The deposit is made on a grid `refine` times finer and then summed back:
    CIC smooths with sigma = 0.41/refine of a fit bin.  The default refine = 1
    keeps the map a smooth function of s; refine = 4 removes the 0.41-bin
    smoothing but returns the map to a near step function of s, and chi2(s)
    then jumps bin to bin (checked: 100 x 100, chi2/ndf 1.57 / 2.10 / 1.32 at
    s = 0.85 / 0.90 / 0.95).  The difference between the two is the
    deposit-systematic on s (+-0.03) carried in C01_notes section 7.
    """
    ok = np.isfinite(tx) & np.isfinite(ty)
    u, v = sx * tx[ok], sy * ty[ok]
    nx = len(edges) - 1
    refine = int(SLOPE_REFINE if refine is None else refine)
    nf = nx * refine
    d = (edges[-1] - edges[0]) / nf
    # fractional index in *bin-centre* units: an integer lands at a centre
    fx = (u - edges[0]) / d - 0.5
    fy = (v - edges[0]) / d - 0.5
    inx = (fx >= 0) & (fx <= nf - 1)
    iny = (fy >= 0) & (fy <= nf - 1)
    m = inx & iny
    if not m.any():
        return np.zeros((nx, nx))
    fx, fy = fx[m], fy[m]
    ix, iy = np.floor(fx).astype(int), np.floor(fy).astype(int)
    wx, wy = fx - ix, fy - iy
    ix = np.minimum(ix, nf - 2)
    iy = np.minimum(iy, nf - 2)
    flat = np.zeros(nf * nf)
    for ox, oy, wgt in ((0, 0, (1 - wx) * (1 - wy)), (1, 0, wx * (1 - wy)),
                        (0, 1, (1 - wx) * wy), (1, 1, wx * wy)):
        idx = (iy + oy) * nf + (ix + ox)
        flat += np.bincount(idx, weights=wgt, minlength=nf * nf)
    return flat.reshape(nf, nf).reshape(nx, int(refine), nx, int(refine)).sum((1, 3))


def _centres(edges):
    return 0.5 * (edges[:-1] + edges[1:])


def geometry_grid(edges):
    """Bin-centre cos(theta) and detector-frame phi, shape (ny, nx)."""
    cx, cy = _centres(edges), _centres(edges)
    Tx, Ty = np.meshgrid(cx, cy)          # [row=y, col=x]
    t2 = Tx ** 2 + Ty ** 2
    cos_t = 1.0 / np.sqrt(1.0 + t2)
    phi = np.arctan2(Tx, Ty)              # phi - 61 deg (detector frame)
    return cos_t, phi


def harmonics(phi, coef, order):
    """1 + sum_m a_m cos(m phi) + b_m sin(m phi)."""
    out = np.ones_like(phi)
    for m in range(1, order + 1):
        out = out + coef[2 * (m - 1)] * np.cos(m * phi) \
                  + coef[2 * (m - 1) + 1] * np.sin(m * phi)
    return out


# -------------------------------------------------------------------- fit
def _unpack(p, azorder):
    return math.exp(p[0]), p[1], np.asarray(p[2:2 + 2 * azorder], float)


def predict(p, ns, w, cos_t, phi, azorder=0, norm_arrays=None):
    """Expected measured counts per bin."""
    k, dn, coef = _unpack(p, azorder)
    shape = cos_t ** dn
    if norm_arrays is None:
        nsn, cosn = ns, cos_t
    else:
        nsn, cosn = norm_arrays
    norm = float((nsn * cosn ** dn).sum() / nsn.sum())
    mu = k * w * ns * shape / norm
    if azorder:
        mu = mu * harmonics(phi, coef, azorder)
    return mu


def nll(p, nd, ns, w, cos_t, phi, azorder=0, norm_arrays=None, mc="bb"):
    mu = predict(p, ns, w, cos_t, phi, azorder, norm_arrays)
    if np.any(mu <= 0) or not np.all(np.isfinite(mu)):
        return 1e100          # keep the numerical gradient finite
    if mc == "poisson":
        return float(np.sum(mu - nd * np.log(mu)))
    if mc == "none":
        var = mu
    else:                                   # Barlow-Beeston-lite: add sim MC variance
        var = mu + mu ** 2 / np.maximum(ns, 1e-12)
    return float(np.sum(0.5 * ((nd - mu) ** 2 / var + np.log(var))))


def _hessian(fun, p, eps=1e-3):
    n = len(p)
    h = np.zeros((n, n))
    f0 = fun(p)
    for i in range(n):
        for j in range(i, n):
            pi = p.copy(); pj = p.copy()
            pi[i] += eps; pj[j] += eps
            pij = p.copy(); pij[i] += eps; pij[j] += eps
            mi = p.copy(); mi[i] -= eps
            mj = p.copy(); mj[j] -= eps
            mij = p.copy(); mij[i] -= eps; mij[j] -= eps
            h[i, j] = h[j, i] = (fun(pij) - fun(pi) - fun(pj) + f0
                                 + fun(mij) - fun(mi) - fun(mj) + f0) / (2 * eps * eps)
    return h


def fit_map(nd, ns, w, cos_t, phi, azorder=0, mc="bb", norm="all",
            used=None, starts=None, maxiter=4000):
    """Fit k, dn (and the azimuth coefficients) on the used bins.

    nd, ns : measured / simulated counts, same binning (2-D arrays)
    w      : T_meas / T_sim
    used   : boolean mask of bins entering the likelihood
    norm   : '<cos^dn>' normalisation set - 'all' (every simulated bin) or
             'used' (the fitted bins only)
    """
    used = np.ones(nd.shape, bool) if used is None else np.asarray(used, bool)
    ns_u, nd_u = ns[used].ravel(), nd[used].ravel()
    cs_u, ph_u = cos_t[used].ravel(), phi[used].ravel()
    if norm == "used":
        nmask = used & (ns > 0)
    else:
        nmask = ns > 0
    norm_arrays = (ns[nmask].ravel(), cos_t[nmask].ravel())

    def f(p):
        return nll(p, nd_u, ns_u, w, cs_u, ph_u, azorder, norm_arrays, mc)

    if starts is None:
        starts = [[math.log(1.0), 0.0] + [0.0] * (2 * azorder),
                  [math.log(1.3), 1.0] + [0.0] * (2 * azorder),
                  [math.log(0.8), -1.0] + [0.0] * (2 * azorder)]
    from scipy.optimize import minimize
    best = None
    for p0 in starts:
        r = minimize(f, np.asarray(p0, float), method="L-BFGS-B",
                     options={"maxiter": maxiter, "ftol": 1e-12, "gtol": 1e-8})
        # rank by NLL; a converged run wins ties within 1e-6
        key = (r.fun if r.success else r.fun + 1e-6, r.fun)
        if best is None or key < best[0]:
            best = (key, r)
    best = best[1]
    p = best.x
    k, dn, coef = _unpack(p, azorder)
    mu = predict(p, ns, w, cos_t, phi, azorder, norm_arrays)
    # covariance from the numerical Hessian of the NLL
    cov = None
    try:
        cov = np.linalg.inv(_hessian(f, p))
        if not np.all(np.isfinite(cov)) or np.any(np.diag(cov) < 0):
            cov = None
    except np.linalg.LinAlgError:
        cov = None
    err = (np.sqrt(np.diag(cov)) if cov is not None
           else np.full(len(p), np.nan))
    # goodness of fit on the used bins, with the same variance model
    nd_u, mu_u = nd[used].ravel(), mu[used].ravel()
    var = (mu_u if mc in ("poisson", "none")
           else mu_u + mu_u ** 2 / np.maximum(ns_u, 1e-12))
    chi2 = float(np.sum((nd_u - mu_u) ** 2 / var))
    ndf = int(used.sum() - len(p))
    from scipy.stats import chi2 as _chi2
    kerr = k * err[0]
    out = {
        "k": float(k), "k_err": float(kerr), "k_rel_err": float(err[0]),
        "dn": float(dn), "dn_err": float(err[1]),
        "azimuth_order": int(azorder),
        "azimuth_coef": coef.tolist(),
        "azimuth_err": err[2:2 + 2 * azorder].tolist(),
        "chi2": chi2, "ndf": ndf, "chi2_ndf": chi2 / ndf if ndf > 0 else float("nan"),
        "nll": float(best.fun), "converged": bool(best.success),
        "grad_norm": float(np.max(np.abs(best.jac))) if best.jac is not None else float("nan"),
        "p_val": float(_chi2.sf(chi2, ndf)) if ndf > 0 else float("nan"),
        "n_bins_used": int(used.sum()),
        "n_data_used": float(nd_u.sum()), "n_sim_used": float(ns_u.sum()),
        "mc": mc, "norm": norm, "exposure_ratio": float(w),
        "mu": mu, "used": used,
    }
    return out


# ------------------------------------------------------------ slope fit (C01 §7)
def fit_map_slope(nd, tx, ty, w, edges, cos_t, phi, azorder=0, mc="bb",
                  used=None, starts=None, maxiter=4000, dn_free=True,
                  fixed_sx=None, fixed_sy=None):
    """Fit k (and optionally dn, s_x, s_y) with the simulated tangents scaled.

    The simulated tracks are *not* pre-binned: at every likelihood evaluation
    they are histogrammed at (s_x t_x, s_y t_y) on the measured grid, so the
    model is

        mu_i = k w n_i^sim(s_x t_x, s_y t_y) cos^dn(theta_i) / <cos^dn>_sim

    and s = 1 reproduces the standard fit exactly.  `used` (the bin mask) is
    passed in from the caller and held fixed, so chi2/ndf is comparable with
    the no-slope fit even though the simulated support moves with s.
    Parameters: [log k, dn?, log s_x?, log s_y?, azimuth...].
    """
    used = np.ones(nd.shape, bool) if used is None else np.asarray(used, bool)
    free_s = [nm for nm, v in (("sx", fixed_sx), ("sy", fixed_sy)) if v is None]
    nd_u = nd[used].ravel()
    cs_u, ph_u = cos_t[used].ravel(), phi[used].ravel()

    def unpack(p):
        logk, i = p[0], 1
        dn = p[i] if dn_free else 0.0
        i += 1 if dn_free else 0
        sx, sy = fixed_sx or 1.0, fixed_sy or 1.0
        if "sx" in free_s:
            sx = math.exp(p[i]); i += 1
        if "sy" in free_s:
            sy = math.exp(p[i]); i += 1
        return logk, dn, sx, sy, np.asarray(p[i:], float)

    def f(p):
        logk, dn, sx, sy, coef = unpack(p)
        ns = slope_map(tx, ty, edges, sx, sy)
        # An empty template bin is treated as 0.5 +- 0.7 simulated tracks
        # (continuity correction): mu is finite and its MC variance is large,
        # so the bin neither drives nor blocks the fit.  Dropping such bins
        # instead would let the optimiser *lower* the likelihood by shrinking
        # the template support, i.e. it would pick s from the mask, not the
        # data.  The mask therefore stays fixed (set by the caller).
        ns_eff = np.where(ns > 0, ns, NS_FLOOR)
        cos_sim = 1.0 / np.sqrt(1.0 + (sx * tx) ** 2 + (sy * ty) ** 2)
        mu = predict(np.concatenate(([logk, dn], coef)), ns_eff, w, cos_t, phi,
                     azorder, (np.ones_like(cos_sim), cos_sim))
        mu_u, ns_u = mu[used].ravel(), ns_eff[used].ravel()
        if np.any(mu_u <= 0) or not np.all(np.isfinite(mu_u)):
            return 1e100
        return nll_from_mu(mu_u, nd_u, ns_u, mc)

    if starts is None:
        starts = [(1.0, 0.0, 1.0, 1.0), (1.5, 0.0, 0.85, 0.85),
                  (1.3, 2.0, 0.9, 0.9)]
    from scipy.optimize import minimize
    best = None
    for (k0, d0, sx0, sy0) in starts:
        p0 = [math.log(k0)]
        lo, hi = [math.log(0.05)], [math.log(20.0)]
        if dn_free:
            p0.append(d0); lo.append(-30.0); hi.append(30.0)
        if "sx" in free_s:
            p0.append(math.log(sx0)); lo.append(math.log(0.4)); hi.append(math.log(1.6))
        if "sy" in free_s:
            p0.append(math.log(sy0)); lo.append(math.log(0.4)); hi.append(math.log(1.6))
        p0 = np.asarray(p0 + [0.0] * (2 * azorder), float)
        lo = np.asarray(lo + [-2.0] * (2 * azorder), float)
        hi = np.asarray(hi + [2.0] * (2 * azorder), float)
        # The cloud-in-cell template is continuous but only piecewise smooth
        # (a track crossing a bin edge kinks the map), and the likelihood is
        # very flat, so the default finite-difference step (~1e-8) lands in the
        # round-off.  eps = 1e-3 then a derivative-free polish.
        r = minimize(f, p0, method="L-BFGS-B", bounds=list(zip(lo, hi)),
                     options={"maxiter": maxiter, "ftol": 1e-12, "gtol": 1e-8,
                              "eps": 1e-3})
        r2 = minimize(f, r.x, method="Nelder-Mead",
                      options={"maxiter": 4000, "xatol": 1e-5, "fatol": 1e-6,
                               "adaptive": True})
        if np.all(r2.x >= lo - 1e-9) and np.all(r2.x <= hi + 1e-9) and r2.fun <= r.fun:
            r = r2
        key = (r.fun if r.success else r.fun + 1e-6, r.fun)
        if best is None or key < best[0]:
            best = (key, r)
    best = best[1]
    p = best.x
    logk, dn, sx, sy, coef = unpack(p)
    ns = slope_map(tx, ty, edges, sx, sy)
    ns_eff = np.where(ns > 0, ns, NS_FLOOR)
    cos_sim = 1.0 / np.sqrt(1.0 + (sx * tx) ** 2 + (sy * ty) ** 2)
    mu = predict(np.concatenate(([logk, dn], coef)), ns_eff, w, cos_t, phi,
                 azorder, (np.ones_like(cos_sim), cos_sim))
    mfit = used
    cov = None
    for _eps in (1e-3, 5e-3, 2e-2):
        try:
            h = _hessian(f, p, eps=_eps)
            c = np.linalg.inv(h)
            if np.all(np.isfinite(c)) and np.all(np.diag(c) > 0):
                cov = c
                break
        except np.linalg.LinAlgError:
            pass
    if cov is None:
        # s_x and s_y are degenerate for an azimuthally symmetric map, so the
        # Hessian can be singular in that direction: the pseudo-inverse keeps
        # the constrained direction finite and returns a huge error along the
        # flat one, instead of discarding the whole covariance.
        try:
            c = np.linalg.pinv(_hessian(f, p))
            if np.all(np.isfinite(c)) and np.all(np.diag(c) >= 0):
                cov = c
        except np.linalg.LinAlgError:
            cov = None
    err = np.sqrt(np.diag(cov)) if cov is not None else np.full(len(p), np.nan)
    mu_u, ns_u = mu[mfit].ravel(), ns_eff[mfit].ravel()
    var = (mu_u if mc in ("poisson", "none")
           else mu_u + mu_u ** 2 / np.maximum(ns_u, 1e-12))
    chi2 = float(np.sum((nd[mfit].ravel() - mu_u) ** 2 / var))
    ndf = int(mfit.sum() - len(p))
    from scipy.stats import chi2 as _chi2
    # parameter covariance in a named block for the report
    names = ["logk"] + (["dn"] if dn_free else []) \
        + [f"log{nm}" for nm in free_s] + [f"a{m}" for m in range(1, azorder + 1)
                                           for _ in (0, 1)]
    idx = {n: i for i, n in enumerate(names)}
    def _err(nm, scale=1.0):
        i = idx.get(nm)
        return float(err[i] / scale) if i is not None else float("nan")
    k = math.exp(logk)
    out = {
        "k": float(k), "k_err": float(k * err[0]), "k_rel_err": float(err[0]),
        "dn": float(dn), "dn_free": bool(dn_free),
        "dn_err": (float(err[idx["dn"]]) if dn_free else 0.0),
        "sx": float(sx), "sy": float(sy),
        "sx_err": (_err("logsx") * sx),
        "sy_err": (_err("logsy") * sy),
        "azimuth_order": int(azorder), "azimuth_coef": coef.tolist(),
        "chi2": chi2, "ndf": ndf,
        "chi2_ndf": chi2 / ndf if ndf > 0 else float("nan"),
        "nll": float(best.fun), "converged": bool(best.success),
        "p_val": float(_chi2.sf(chi2, ndf)) if ndf > 0 else float("nan"),
        "n_bins_used": int(mfit.sum()), "n_data_used": float(nd[mfit].sum()),
        "n_sim_used": float(ns[mfit].sum()), "mc": mc,
        "n_data_outside_support": float(nd[used & (ns <= 0)].sum()),
        "n_bins_outside_support": int((used & (ns <= 0)).sum()),
        "exposure_ratio": float(w), "mu": mu, "used": used, "ns": ns,
        "param_names": names,
        "param_err": err.tolist(),
    }
    if cov is not None:
        corr = cov / np.sqrt(np.outer(np.diag(cov), np.diag(cov)))
        out["param_corr"] = corr.tolist()
    return out


def nll_from_mu(mu, nd, ns, mc="bb"):
    """Poisson / Barlow-Beeston-lite NLL from precomputed mu and ns."""
    if mc == "poisson":
        return float(np.sum(mu - nd * np.log(mu)))
    if mc == "none":
        var = mu
    else:
        var = mu + mu ** 2 / np.maximum(ns, 1e-12)
    return float(np.sum(0.5 * ((nd - mu) ** 2 / var + np.log(var))))


def recompute_calibrated_rate(under, sky, t_max=0.3057, sx=1.0, sy=1.0,
                              measured=None, sample="mip", replicas=200,
                              seed=20261206):
    """C01 §7: the calibrated sw_stairs rate with the measured tangents mapped
    to *true* directions (t_true = t_meas / s).

    The product of C01 r1 is  rate = [n_sky,meas/t_sky] * T_sim, with T taken
    from the same simulation on both sides.  If the producer's tangent is a
    compressed true tangent, the measured counts must be read at the true
    direction: for each true bin b the measured counts are those of the
    measured tangents in b*s.  The simulated maps are already in true
    coordinates, so they are untouched and T_sim is unchanged.  sx = sy = 1
    reproduces the r1 number.
    """
    import calibrated_rate as cr
    import uproot

    edges = cr.e02_edges()
    c = 0.5 * (edges[:-1] + edges[1:])
    X, Y = np.meshgrid(c, c)
    tmask = np.hypot(X, Y) <= float(t_max)
    meas, t_meas, mmeta = cr.measured_sky_counts(measured or MEASURED_SKY, edges)
    # re-bin the measured counts through the scale: a fine bin at t_meas lands
    # in the true bin that contains t_meas/s
    f = uproot.open(measured or MEASURED_SKY)["txty"]
    ef = np.asarray(f.axes[0].edges(), float)
    cf = 0.5 * (ef[:-1] + ef[1:])
    Xf, Yf = np.meshgrid(cf, cf)
    vf = np.asarray(f.values(flow=False), float)
    meas_s, _, _ = np.histogram2d((Xf / sx).ravel(), (Yf / sy).ravel(),
                                  bins=(edges, edges), weights=vf.ravel())
    und = cr._apply_sample(under, edges, sample)
    skyp = cr._apply_sample(sky, edges, sample)
    res = cr.calibrated_rate(meas_s, t_meas, und["counts"], und["exposure_s"],
                             skyp["counts"], skyp["exposure_s"], replicas)
    tot = cr.totals(res, tmask)
    tot.update({"t_max": t_max, "sx": sx, "sy": sy,
                "under": os.path.relpath(os.path.abspath(under), ROOT),
                "sky": os.path.relpath(os.path.abspath(sky), ROOT),
                "measured_sky_rate_hz_all": float(meas_s.sum() / t_meas),
                "measured_counts_in_region": float(meas_s[tmask].sum()),
                "measured_counts_in_region_unscaled": float(meas[tmask].sum()),
                "measured_counts_scaled_total": float(meas_s.sum()),
                "measured_counts_unscaled_total": float(meas.sum())})
    return tot


# -------------------------------------------------------------- stability
def default_variations(args):
    V = [("baseline", {})]
    for s in (0.9, 1.1):
        V.append((f"charge_scale_{s:.2f}",
                  {"qmin": DEFAULT_QMIN * s, "qmax": DEFAULT_QMAX * s}))
    V.append(("rmax_0.40", {"rmax": 0.4}))
    V.append(("rmax_0.60", {"rmax": 0.6}))
    V.append(("radius_0.90", {"radius_max": 0.90}))
    V.append(("radius_1.30", {"radius_max": 1.30}))
    V.append(("min_data_5", {"min_data": 5.0}))
    V.append(("min_data_30", {"min_data": 30.0}))
    V.append(("norm_used", {"norm": "used"}))
    V.append(("mc_poisson", {"mc": "poisson"}))
    V.append(("mc_none", {"mc": "none"}))
    V.append(("azimuth_0", {"azorder": 0}))
    V.append(("azimuth_2", {"azorder": 2}))
    V.append(("sample_all4", {"sample": "all4"}))
    return V


def run_fit(args, meas, tr=None, overrides=None, sim_path=None):
    """One fit configuration; returns the result dict (without the maps)."""
    o = dict(qmin=args.qmin, qmax=args.qmax, rmax=args.rmax,
             radius_max=args.radius_max, min_data=args.min_data,
             azorder=args.azimuth_order, mc=args.mc, norm=args.norm,
             sample=args.sample, live_time=args.live_time)
    if overrides:
        o.update(overrides)
    if sim_path is not None or tr is None:
        tr = load_sim(sim_path or args.sim)
    edges = meas["edges"]
    mask = sim_selection(tr, o["qmin"], o["qmax"], o["rmax"], o["sample"])
    ns = tan_map(tr, mask, edges)
    T_sim = tr["_exposure_s"]
    T_meas = meas["live_h"] * 3600.0
    w = T_meas / T_sim
    cos_t, phi = geometry_grid(edges)
    nd = meas["H"]
    xc = 0.5 * (edges[:-1] + edges[1:])
    X, Y = np.meshgrid(xc, xc)
    used = (nd >= o["min_data"]) & (ns > 0) & (np.hypot(X, Y) <= o["radius_max"])
    res = fit_map(nd, ns, w, cos_t, phi, azorder=o["azorder"], mc=o["mc"],
                  norm=o["norm"], used=used)
    res["selection"] = {k: o[k] for k in ("qmin", "qmax", "rmax", "sample",
                                          "radius_max", "min_data")}
    # plain rate ratios over the whole map and over the used bins
    res["rate_measured_hz"] = float(nd.sum() / T_meas)
    res["rate_sim_hz"] = float(ns.sum() / T_sim)
    res["rate_ratio_total"] = float(res["rate_measured_hz"] / res["rate_sim_hz"])
    res["rate_measured_hz_used"] = float(nd[used].sum() / T_meas)
    res["rate_sim_hz_used"] = float(ns[used].sum() / T_sim)
    res["rate_ratio_used"] = float(res["rate_measured_hz_used"] / res["rate_sim_hz_used"])
    res["t_sim_s"] = float(T_sim)
    res["t_meas_s"] = float(T_meas)
    res["n_sim_selected"] = int(mask.sum())
    res["sim_path"] = os.path.relpath(os.path.abspath(sim_path or args.sim), ROOT)
    res["time_per_selected_s"] = (float(args.sim_wall_s) / max(int(mask.sum()), 1)
                                  if getattr(args, "sim_wall_s", 0) else None)
    res["ns"] = ns
    return res


def sim_tangents(tr, mask):
    """Selected simulated tangents (unbinned), for the slope fit."""
    tx, ty = vd.tan_coords(tr, mask)
    ok = np.isfinite(tx) & np.isfinite(ty)
    return tx[ok], ty[ok]


def radial_ratio(nd, mu, ns, edges, rbins=None):
    """data/model and data/sim vs |tan| (the C01 §7 profile after a fit)."""
    rbins = np.arange(0.0, 1.3001, 0.05) if rbins is None else rbins
    xc = _centres(edges)
    X, Y = np.meshgrid(xc, xc)
    r = np.hypot(X, Y).ravel()
    out = []
    for a, b in zip(rbins[:-1], rbins[1:]):
        m = (r >= a) & (r < b)
        d, q, s = nd.ravel()[m].sum(), mu.ravel()[m].sum(), ns.ravel()[m].sum()
        out.append({"lo": float(a), "hi": float(b),
                    "data": float(d), "model": float(q), "sim": float(s),
                    "data_over_model": float(d / q) if q > 0 else None,
                    "data_over_sim": float(d / s) if s > 0 else None})
    return out


def run_fit_slope(args, meas, tr=None, overrides=None, sim_path=None,
                  dn_free=True, fixed_sx=None, fixed_sy=None):
    """One slope-scale fit (C01 §7); mirrors `run_fit` + s_x, s_y."""
    o = dict(qmin=args.qmin, qmax=args.qmax, rmax=args.rmax,
             radius_max=args.radius_max, min_data=args.min_data,
             azorder=args.azimuth_order, mc=args.mc, sample=args.sample)
    if overrides:
        o.update(overrides)
    if sim_path is not None or tr is None:
        tr = load_sim(sim_path or args.sim)
    edges = meas["edges"]
    mask = sim_selection(tr, o["qmin"], o["qmax"], o["rmax"], o["sample"])
    ns0 = tan_map(tr, mask, edges)
    tx, ty = sim_tangents(tr, mask)
    T_sim = tr["_exposure_s"]
    T_meas = meas["live_h"] * 3600.0
    w = T_meas / T_sim
    cos_t, phi = geometry_grid(edges)
    nd = meas["H"]
    xc = _centres(edges)
    X, Y = np.meshgrid(xc, xc)
    # the used-bin mask is fixed by the *unscaled* map: same bins as run_fit
    used = (nd >= o["min_data"]) & (ns0 > 0) & (np.hypot(X, Y) <= o["radius_max"])
    res = fit_map_slope(nd, tx, ty, w, edges, cos_t, phi, azorder=o["azorder"],
                        mc=o["mc"], used=used, dn_free=dn_free,
                        fixed_sx=fixed_sx, fixed_sy=fixed_sy)
    for k in ("mu", "ns", "used"):
        res.setdefault(k, None)
    res["radial"] = radial_ratio(nd, res["mu"], res["ns"], edges)
    res["selection"] = {k: o[k] for k in ("qmin", "qmax", "rmax", "sample",
                                          "radius_max", "min_data")}
    res["rate_measured_hz"] = float(nd.sum() / T_meas)
    res["rate_sim_hz"] = float(res["ns"].sum() / T_sim)
    res["rate_ratio_total"] = float(res["rate_measured_hz"] / res["rate_sim_hz"])
    res["rate_measured_hz_used"] = float(nd[used].sum() / T_meas)
    res["rate_sim_hz_used"] = float(res["ns"][used].sum() / T_sim)
    res["rate_ratio_used"] = float(res["rate_measured_hz_used"]
                                   / res["rate_sim_hz_used"])
    res["t_sim_s"] = float(T_sim)
    res["t_meas_s"] = float(T_meas)
    res["n_sim_selected"] = int(mask.sum())
    res["sim_path"] = os.path.relpath(os.path.abspath(sim_path or args.sim), ROOT)
    # the same fit *without* the slope: the task-22 reference on this mask
    base = fit_map(nd, ns0, w, cos_t, phi, azorder=o["azorder"], mc=o["mc"],
                   used=used)
    res["reference_no_slope"] = {k: v for k, v in base.items()
                                 if k not in ("mu", "used")}
    res["reference_no_slope"]["radial"] = radial_ratio(nd, base["mu"], ns0, edges)
    return res


# ---------------------------------------------------------------- figures
def systematic_budget(res, variants, alt=None):
    """k systematic budget from the stability variations (C01_notes §3.3).

    * stat      : the baseline fit error (statistics + sim MC)
    * selection : max |k_v - k| over the genuine selection/digitisation
                  variations (charge cut, sharing cut inside the matched set,
                  position branch, bin occupancy)
    * analysis  : max |k_v - k| over the analysis-choice variations
                  (radius_max, normalisation set, azimuth order)
    * disk      : |k_alt - k| from the nested/tight disk fit (if provided)
    """
    k = res["k"]
    sel = ("charge_scale_0.90", "charge_scale_1.10", "rmax_0.60",
           "continuous_branch", "min_data_5", "min_data_30")
    ana = ("radius_0.90", "radius_1.30", "norm_used", "azimuth_0",
           "azimuth_2")
    def spread(names):
        vals = [variants[n]["k"] for n in names if n in variants]
        return max((abs(v - k) / k for v in vals), default=0.0)
    out = {"stat": res["k_rel_err"],
           "selection": spread(sel), "analysis": spread(ana),
           "disk": (abs(alt["k"] - k) / k if alt else None)}
    if alt:
        # how significant is the disk difference? a statistics-limited alt
        # (e.g. the 10 %-of-N r = 3 m check) cannot bound the disk systematic
        sig = math.hypot(alt["k_err"], res["k_err"])
        out["disk_err"] = alt["k_rel_err"]
        out["disk_sigma"] = abs(alt["k"] - k) / sig if sig > 0 else None
    out["dn_err_abs"] = res["dn_err"]
    # a disk difference that is not resolved (|dk| < 3 sigma) is an upper
    # bound, not a systematic: it is not added to the quadrature
    use_disk = bool(out.get("disk_sigma")) and out["disk_sigma"] >= 3.0
    out["disk_in_total"] = use_disk
    tot = math.sqrt(out["stat"] ** 2 + out["selection"] ** 2
                    + out["analysis"] ** 2
                    + ((out["disk"] or 0.0) ** 2 if use_disk else 0.0))
    out["total_quadrature"] = tot
    return out


def make_figures(res, meas, outdir, tag="pilot"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(outdir, exist_ok=True)
    edges = meas["edges"]
    nd, mu, used = meas["H"], res["mu"], res["used"]
    ns = res.get("ns")
    ext = [edges[0], edges[-1], edges[0], edges[-1]]
    fig, ax = plt.subplots(2, 3, figsize=(15, 9))
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(mu > 0, nd / mu, np.nan)
    for a, m, t in ((ax[0, 0], nd, "measured txtyN"),
                    (ax[0, 1], mu, "model"),
                    (ax[0, 2], ratio, "data / model")):
        im = a.imshow(m, origin="lower", extent=ext, aspect="equal",
                      vmin=0 if t != "data / model" else 0.5,
                      vmax=(np.nanpercentile(nd, 99.5) if t == "measured txtyN"
                            else np.nanpercentile(mu, 99.5) if t == "model" else 1.5))
        a.set_title(t); a.set_xlabel("tx"); a.set_ylabel("ty")
        fig.colorbar(im, ax=a, fraction=0.046)
    # radial (theta) projection
    xc = 0.5 * (edges[:-1] + edges[1:])
    X, Y = np.meshgrid(xc, xc)
    r = np.hypot(X, Y)
    rb = np.linspace(0, 1.3, 40)
    a = ax[1, 0]
    a.hist(r[used], bins=rb, weights=nd[used], histtype="step", label="data")
    a.hist(r[used], bins=rb, weights=mu[used], histtype="step", label="model")
    a.set_yscale("log"); a.set_xlabel("tan(theta)"); a.legend(); a.set_title("radial")
    # azimuth projection
    a = ax[1, 1]
    ph = np.arctan2(X, Y)
    pb = np.linspace(-np.pi, np.pi, 37)
    a.hist(ph[used], bins=pb, weights=nd[used], histtype="step", label="data")
    a.hist(ph[used], bins=pb, weights=mu[used], histtype="step", label="model")
    a.set_xlabel("phi - 61 deg [rad]"); a.legend(); a.set_title("azimuth")
    # pulls
    a = ax[1, 2]
    var = np.maximum(mu, 1.0) + mu ** 2 / np.maximum(ns if ns is not None else mu, 1e-9)
    pull = np.where(used & (var > 0), (nd - mu) / np.sqrt(var), np.nan)
    im = a.imshow(pull, origin="lower", extent=ext, aspect="equal", cmap="coolwarm",
                  vmin=-4, vmax=4)
    a.set_title("pull (data-model)/sigma"); a.set_xlabel("tx"); a.set_ylabel("ty")
    fig.colorbar(im, ax=a, fraction=0.046)
    fig.suptitle(f"C01 flux calibration ({tag}): k = {res['k']:.4f} "
                 f"+- {res['k_err']:.4f}, dn = {res['dn']:+.2f} +- {res['dn_err']:.2f}, "
                 f"chi2/ndf = {res['chi2_ndf']:.2f}")
    fig.tight_layout()
    p = os.path.join(outdir, f"C01_fit_{tag}.png")
    fig.savefig(p, dpi=110)
    plt.close(fig)
    return p


# ------------------------------------------------------------------- main
def make_slope_figure(res, meas, outdir, tag="slope"):
    """Measured vs simulated marginals and the radial profile after the fit."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(outdir, exist_ok=True)
    edges = meas["edges"]
    xc = _centres(edges)
    nd = meas["H"]
    rb = np.array([d["lo"] for d in res["radial"]] + [res["radial"][-1]["hi"]])
    ref = res["reference_no_slope"]
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    for a, marg, msim, nm in ((ax[0], nd.sum(0), res["ns"].sum(0), "tx"),
                              (ax[1], nd.sum(1), res["ns"].sum(1), "ty")):
        a.step(xc, marg / marg.sum(), where="mid", lw=1,
               label="measured")
        a.step(xc, msim / msim.sum(), where="mid", lw=1,
               label=f"sim, s = ({res['sx']:.3f},{res['sy']:.3f})")
        a.set_yscale("log"); a.set_xlim(-1.3, 1.3)
        a.set_xlabel(nm); a.set_ylabel("fraction / bin")
        a.legend(fontsize=8); a.set_title(f"|{nm}| marginal")
    a = ax[2]
    y = [d["data_over_sim"] for d in res["radial"]]
    y0 = [d["data_over_sim"] for d in ref["radial"]]
    r = 0.5 * (rb[:-1] + rb[1:])
    a.plot(r, y0, "s--", ms=3, label="no s (task 22)")
    a.plot(r, y, "o-", ms=3, label="with s")
    a.set_yscale("log"); a.set_xlabel("|tan|")
    a.set_ylabel("data / sim"); a.legend(fontsize=8)
    a.set_title("radial data/sim")
    fig.suptitle(f"C01 slope scale: s_x = {res['sx']:.3f} +- {res['sx_err']:.3f}, "
                 f"s_y = {res['sy']:.3f} +- {res['sy_err']:.3f}, "
                 f"k = {res['k']:.4f}, dn = {res['dn']:+.2f}, "
                 f"chi2/ndf = {res['chi2_ndf']:.2f}")
    fig.tight_layout()
    p = os.path.join(outdir, f"C01_slope_{tag}.png")
    fig.savefig(p, dpi=110)
    plt.close(fig)
    return p


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--measured", default=MEASURED_SKY)
    ap.add_argument("--sim", required=False, help="main simulated tracks.npz")
    ap.add_argument("--sim-alt", default=None,
                    help="nested-disk check (e.g. r = 3 m): fitted separately, "
                         "k compared with the main fit")
    ap.add_argument("--sim-continuous", default=None,
                    help="same simulation digitised with branch_mode=continuous: "
                         "stability variation")
    ap.add_argument("--sim-wall-s", type=float, default=0.0,
                    help="wall seconds of the simulation run (time per track)")
    ap.add_argument("--bin-n", type=int, default=DEFAULT_BIN_N,
                    help="bins per axis; must divide 100 (the measured txtyN "
                         "grid); the edges are the measured ones")
    ap.add_argument("--qmin", type=float, default=DEFAULT_QMIN)
    ap.add_argument("--qmax", type=float, default=DEFAULT_QMAX)
    ap.add_argument("--rmax", type=float, default=DEFAULT_RMAX)
    ap.add_argument("--radius-max", type=float, default=DEFAULT_RADIUS_MAX)
    ap.add_argument("--min-data", type=float, default=DEFAULT_MIN_DATA)
    ap.add_argument("--sample", choices=("mip", "all4"), default="mip")
    ap.add_argument("--azimuth-order", type=int, default=1)
    ap.add_argument("--mc", choices=("bb", "poisson", "none"), default="bb")
    ap.add_argument("--norm", choices=("all", "used"), default="all")
    ap.add_argument("--live-time", choices=("profile", "events"), default="profile")
    ap.add_argument("--variations", action="store_true",
                    help="run the standard stability variations")
    ap.add_argument("--fit-slope", action="store_true",
                    help="C01 section 7: also fit tangent-scale factors s_x, s_y "
                         "(simulated tangents binned at s*t), with dn fixed at 0 "
                         "and with dn free; the standard fit is unchanged")
    ap.add_argument("--slope-x", type=float, default=None,
                    help="fix s_x instead of fitting it (needs --fit-slope)")
    ap.add_argument("--slope-y", type=float, default=None,
                    help="fix s_y instead of fitting it (needs --fit-slope)")
    ap.add_argument("--slope-ridge", type=float, nargs="*", default=None,
                    help="s values for the fixed-s (k, dn) profile")
    ap.add_argument("--calibrated-rate-under", default=None,
                    help="C01 section 7: station tracks.npz for the calibrated "
                         "rate recomputed with the measured tangents mapped to "
                         "true directions")
    ap.add_argument("--calibrated-rate-sky", default=None,
                    help="open-sky tracks.npz for the same product")
    ap.add_argument("--calibrated-rate-s", type=float, nargs="*", default=None,
                    help="slope scales to apply (default: 1 and the fitted s)")
    ap.add_argument("--calibrated-rate-tmax", type=float, default=0.3057,
                    help="region: |tan| <= tmax in *true* coordinates "
                         "(default 0.3057 = the station's 17 deg)")
    ap.add_argument("--audit", action="store_true",
                    help="write the measured-object audit (C01_notes §1) and exit")
    ap.add_argument("-o", "--out", default=None)
    args = ap.parse_args()

    meas = load_measured(args.measured, args.live_time)
    if args.bin_n != DEFAULT_BIN_N:
        meas = rebin_measured(meas, args.bin_n)
    if args.audit:
        out = audit_measured(args.measured)
        if args.out:
            os.makedirs(args.out, exist_ok=True)
            p = os.path.join(args.out, "measured_audit.json")
            with open(p, "w") as f:
                json.dump(out, f, indent=2, default=float)
                f.write("\n")
            print(f"wrote {p}")
        print(json.dumps({k: v for k, v in out.items() if k != "objects"}, indent=2,
                         default=float))
        return 0
    if not args.sim:
        raise SystemExit("--sim is required unless --audit")

    tr = load_sim(args.sim)
    res = run_fit(args, meas, tr)
    summary = {k: v for k, v in res.items() if k not in ("mu", "used", "ns")}
    print(f"selected sim tracks {res['n_sim_selected']}, T_sim {res['t_sim_s']:.1f} s, "
          f"T_meas {res['t_meas_s']:.1f} s, {res['n_bins_used']} bins used")
    print(f"measured {res['rate_measured_hz']:.3f} Hz, simulated {res['rate_sim_hz']:.3f} Hz, "
          f"plain ratio {res['rate_ratio_total']:.4f} (used bins {res['rate_ratio_used']:.4f})")
    print(f"k = {res['k']:.4f} +- {res['k_err']:.4f} (stat+MC), "
          f"dn = {res['dn']:+.3f} +- {res['dn_err']:.3f}, "
          f"chi2/ndf = {res['chi2']:.1f}/{res['ndf']} = {res['chi2_ndf']:.2f}, "
          f"p = {res['p_val']:.3g}")

    variants = {}
    if args.variations:
        for name, ov in default_variations(args):
            r = run_fit(args, meas, tr, ov)
            r.pop("mu", None); r.pop("used", None); r.pop("ns", None)
            variants[name] = r
            print(f"  {name:20s} k = {r['k']:.4f} +- {r['k_err']:.4f}  "
                  f"dn = {r['dn']:+.3f} +- {r['dn_err']:.2f}  "
                  f"chi2/ndf = {r['chi2_ndf']:.2f}")
        if args.sim_continuous:
            r = run_fit(args, meas, None, sim_path=args.sim_continuous)
            r.pop("mu", None); r.pop("used", None); r.pop("ns", None)
            variants["continuous_branch"] = r
            print(f"  {'continuous_branch':20s} k = {r['k']:.4f} +- {r['k_err']:.4f}  "
                  f"dn = {r['dn']:+.3f}")

    alt = None
    if args.sim_alt:
        alt = run_fit(args, meas, None, sim_path=args.sim_alt)
        alt.pop("mu", None); alt.pop("used", None); alt.pop("ns", None)
        print(f"nested disk: k = {alt['k']:.4f} +- {alt['k_err']:.4f} "
              f"(main {res['k']:.4f}), ratio {alt['k']/res['k']:.4f}, "
              f"sim rate {alt['rate_sim_hz']:.3f} Hz vs {res['rate_sim_hz']:.3f} Hz "
              f"({alt['rate_ratio_total']:.4f})")

    # C01 section 7: free tangent scale (s_x, s_y) ---------------------------------
    slope = {}
    slope_fig = None
    if args.fit_slope:
        for tag, dnfree in (("dn_fixed_0", False), ("dn_free", True)):
            r = run_fit_slope(args, meas, tr, dn_free=dnfree,
                              fixed_sx=args.slope_x, fixed_sy=args.slope_y)
            ref = r["reference_no_slope"]
            slope[tag] = {k: v for k, v in r.items()
                          if k not in ("mu", "used", "ns")}
            print(f"  slope[{tag}]: s_x = {r['sx']:.4f} +- {r['sx_err']:.4f}, "
                  f"s_y = {r['sy']:.4f} +- {r['sy_err']:.4f}, "
                  f"k = {r['k']:.4f} +- {r['k_err']:.4f}, "
                  f"dn = {r['dn']:+.2f} +- {r['dn_err']:.2f}, "
                  f"chi2/ndf = {r['chi2']:.1f}/{r['ndf']} = {r['chi2_ndf']:.2f} "
                  f"[no s: chi2/ndf = {ref['chi2']:.1f}/{ref['ndf']} = "
                  f"{ref['chi2_ndf']:.2f}]")
        # ridge: s fixed, (k, dn) fitted.  s and dn are degenerate on the binned
        # shape alone, so the profile is the honest statement of what the map
        # constrains (the edge and the comb break the degeneracy).
        ridge = {}
        for sfix in args.slope_ridge or (0.80, 0.85, 0.90, 0.95, 1.00):
            r = run_fit_slope(args, meas, tr, dn_free=True,
                              fixed_sx=sfix, fixed_sy=sfix)
            ridge[f"{sfix:.3f}"] = {k: r[k] for k in
                                    ("k", "k_err", "dn", "dn_err", "chi2", "ndf",
                                     "chi2_ndf", "nll")}
            print(f"  ridge s = {sfix:.3f}: k = {r['k']:.4f}, "
                  f"dn = {r['dn']:+.2f} +- {r['dn_err']:.2f}, "
                  f"chi2/ndf = {r['chi2']:.1f}/{r['ndf']} = {r['chi2_ndf']:.2f}")
        slope["ridge"] = ridge
        res_slope = run_fit_slope(args, meas, tr, dn_free=True,
                                  fixed_sx=args.slope_x, fixed_sy=args.slope_y)
        if args.out:
            slope_fig = make_slope_figure(res_slope, meas, args.out)

    # C01 section 7: calibrated rate with the measured tangents in true coordinates
    cal_rate = {}
    if args.calibrated_rate_under and args.calibrated_rate_sky:
        svals = args.calibrated_rate_s
        if not svals:
            svals = [1.0]
            sfit = slope.get("dn_fixed_0", {}) if slope else {}
            if sfit.get("sx"):
                svals.append(0.5 * (sfit["sx"] + sfit["sy"]))
        for sv in svals:
            tag = f"s{sv:.4f}"
            cal_rate[tag] = recompute_calibrated_rate(
                args.calibrated_rate_under, args.calibrated_rate_sky,
                t_max=args.calibrated_rate_tmax, sx=sv, sy=sv)
            print(f"  calibrated rate [{tag}]: "
                  f"{cal_rate[tag]['calibrated_rate_hz']:.4f} +- "
                  f"{cal_rate[tag]['calibrated_rate_err_hz_stat']:.4f} Hz "
                  f"vs raw {cal_rate[tag]['raw_rate_hz']:.4f} Hz over "
                  f"{cal_rate[tag]['n_bins_covered']} bins "
                  f"(measured counts in region "
                  f"{cal_rate[tag]['measured_counts_in_region']:.0f} vs "
                  f"{cal_rate[tag]['measured_counts_in_region_unscaled']:.0f} "
                  f"unscaled)")

    if args.out:
        os.makedirs(args.out, exist_ok=True)
        fig = make_figures(res, meas, args.out)
        sysb = systematic_budget(res, variants, alt)
        out = {"experiment": "C01", "measured": {k: v for k, v in meas.items()
                                                 if k not in ("H", "edges", "edges_y")},
               "fit": summary, "variations": variants, "nested_disk": alt,
               "systematics_rel": sysb,
               "figure": os.path.relpath(fig, ROOT),
               "sim": args.sim, "sim_alt": args.sim_alt}
        if slope:
            out["slope"] = slope
            out["slope_figure"] = (os.path.relpath(slope_fig, ROOT)
                                   if slope_fig else None)
        if cal_rate:
            out["calibrated_rate"] = cal_rate
        p = os.path.join(args.out, "fit.json")
        with open(p, "w") as f:
            json.dump(out, f, indent=2, default=float)
            f.write("\n")
        np.savez(os.path.join(args.out, "fit_maps.npz"),
                 nd=meas["H"], mu=res["mu"], used=res["used"], ns=res.get("ns"))
        if slope:
            np.savez(os.path.join(args.out, "slope_maps.npz"),
                     nd=meas["H"], mu=res_slope["mu"], ns=res_slope["ns"],
                     used=res_slope["used"])
        print("systematic budget (relative): " + " ".join(
            [f"{n}={100*sysb[n]:.2f}%" for n in
             ("stat", "selection", "analysis", "total_quadrature")]
            + ([f"disk={100*sysb['disk']:.2f}%"
                f"({sysb.get('disk_sigma', 0):.1f}sigma,"
                f"{'in' if sysb['disk_in_total'] else 'NOT in'} total)"] if alt else [])
            + [f"dn_err={sysb['dn_err_abs']:.3f}"]))
        print(f"wrote {p} and {os.path.relpath(os.path.join(args.out, 'fit_maps.npz'), ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

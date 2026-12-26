#!/usr/bin/env python3
"""E10 Stage 2, Geant4 views T06_along_t0 and T10_along_t45m (spec Phase C, Amend. A-D).

The sw_stairs pipeline of ``e10_sw_interim`` applied unchanged to another station
(its own azimuth/tilt/frame; keyed digitisation at sigma_add 0 and 3.53 mm,
measured keyed K per station), plus the joint, centroid-diagnosis, closure-residual
and triangulation analyses over all three views.

usage: uv run python tools/analysis/e10_views.py {station T06_along_t0|T10_along_t45m}
       uv run python tools/analysis/e10_views.py joint
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
for sub in ("tools", "tools/analysis", "tools/surrogate"):
    sys.path.insert(0, os.path.join(ROOT, sub))

import e07_closure as ec  # noqa: E402
import e10_closure as cl  # noqa: E402
import e10_plan as ep  # noqa: E402
import e10_sw_interim as si  # noqa: E402
import void_detection as vd  # noqa: E402
from surrogate import kernel as kk  # noqa: E402
from surrogate.geometry import Station  # noqa: E402
from surrogate.model import acceptance_map, null_rate_map  # noqa: E402

AN = os.path.join(ROOT, "runs/E10_stage2_analysis")
SIDS = {"sw": "sw_stairs_15m_az61", "T06": "T06_along_t0", "T10": "T10_along_t45m"}
SIZES = {"sw": (2, 3, 4), "T06": (2, 3, 4), "T10": (3, 4)}
VARIANTS = si.VARIANTS


def runs_of(sid, sizes):
    d = {"null": f"runs/E10_stage2_{sid}_null"}
    d.update({f"L{L}": f"runs/E10_stage2_{sid}_L{L}" for L in sizes})
    return d


def out_dir(sid):
    d = os.path.join(AN, "sw_stairs" if sid.startswith("sw_stairs") else sid)
    os.makedirs(d, exist_ok=True)
    return d


def station_of(sid):
    cfg = ep.load_config()
    stc = cl.station_dict(cfg, sid)
    st = Station(origin=(0.0, 0.0, 0.0), azimuth_deg=stc["azimuth_deg"], tilt_deg=stc["tilt_deg"],
                 tilt_dir=stc["tilt_dir"], bin_deg=ec.BIN_DEG, tan_max=ec.TAN_MAX, name=sid)
    return cfg, stc, st


def kernels(sid, runs, stc, variant):
    d2, _ = VARIANTS[variant]
    d = kk.null_tracks([os.path.join(runs["null"], d2, "tracks.npz")], azimuth_deg=stc["azimuth_deg"],
                       tilt_deg=stc["tilt_deg"], tilt_dir=stc["tilt_dir"])
    K, ki = kk._measure_kernel(d, "true", "reco", "theta_true_deg", "arrival-reco")
    M, mi = kk._measure_kernel(d, "sampled", "true", "theta_sampled_deg", "sampled-arrival")
    return K, M, ki["sigma_deg_2d"], mi["sigma_deg_2d"]


# ------------------------------------------------------------ closure residuals
def standardised(res_frac, var):
    return res_frac / np.sqrt(var)


def shape_rms(n_m, n_p, k):
    """rms fractional shape residual (excess over Poisson) of meas/(k pred) - 1.

    Returns (rms_raw, rms_shape) as fractions; rms_shape^2 = <r^2> - <1/(k pred)>
    (bins unweighted), floored at 0."""
    r = n_m / (k * n_p) - 1.0
    v = 1.0 / (k * n_p)
    raw = float(np.sqrt(np.mean(r ** 2)))
    sh = float(np.sqrt(max(np.mean(r ** 2) - np.mean(v), 0.0)))
    return raw, sh


def wls(cols, y, w):
    """Weighted LS; returns beta, cov, chi2."""
    A = np.stack(cols, 1)
    Aw = A * w[:, None]
    cov = np.linalg.inv(A.T @ Aw)
    beta = cov @ (Aw.T @ y)
    r = y - A @ beta
    return beta, cov, float((w * r * r).sum())


def residual_analysis(n_m, n_p, sel, thw, X, thdet):
    """Residual vs theta_world, X and theta_det (all in the closure region)."""
    m = np.asarray(sel, bool)
    nm, npp, th, x, td = n_m[m], n_p[m], thw[m], X[m], thdet[m]
    k = float(nm.sum() / npp.sum())
    raw, sh = shape_rms(nm, npp, k)
    r = nm / (k * npp) - 1.0
    w = k * npp                       # 1/var(r)
    out = {"k": k, "n_bins": int(m.sum()), "rms_raw_pct": 100 * raw, "rms_shape_pct": 100 * sh,
           "rms_poisson_pct": 100 * float(np.sqrt(np.mean(1 / w)))}
    z = lambda v: (v - np.average(v, weights=w)) / np.sqrt(np.average((v - np.average(v, weights=w)) ** 2, weights=w))
    zx, zt, zth = z(x), z(td), z(th)
    one = np.ones_like(r)
    chi_c = float((w * (r - np.average(r, weights=w)) ** 2).sum())
    out["chi2_const_only"] = chi_c
    out["dof_const_only"] = int(m.sum() - 1)
    fits = {}
    for name, cols in (("X", [one, zx]), ("theta_det", [one, zt]), ("theta_world", [one, zth]),
                       ("X+theta_det", [one, zx, zt])):
        b, cov, c2 = wls(cols, r, w)
        fits[name] = {"beta_pct": (100 * b).tolist(), "z": (b / np.sqrt(np.diag(cov))).tolist(),
                      "chi2": c2, "dchi2_vs_const": chi_c - c2}
    out["fits"] = fits
    out["corr_X_thetadet"] = float(np.corrcoef(x, td)[0, 1])
    out["corr_X_thetaworld"] = float(np.corrcoef(x, th)[0, 1])
    # X-dependence of the two-variable fit: unique contributions
    out["unique_dchi2_X_given_thetadet"] = fits["theta_det"]["chi2"] - fits["X+theta_det"]["chi2"]
    out["unique_dchi2_thetadet_given_X"] = fits["X"]["chi2"] - fits["X+theta_det"]["chi2"]
    # binned residual tables (equal-count bins)
    for key, v in (("by_X", x), ("by_theta_world", th), ("by_theta_det", td)):
        edges = np.quantile(v, np.linspace(0, 1, 7))
        rows = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            g = (v >= lo) & (v <= hi if hi == edges[-1] else v < hi)
            nmg, npg = float(nm[g].sum()), float(npp[g].sum())
            rows.append({"lo": float(lo), "hi": float(hi), "n_bins": int(g.sum()),
                         "resid_pct": 100 * (nmg / (k * npg) - 1), "sigma_pct": 100 / math.sqrt(nmg)})
        out[key] = rows
    return out


def closure_full(sid, runs, win, variant, cfg, stc, st, S, K, M):
    """cl.closure plus the residual analysis (same region definition)."""
    d2, _ = VARIANTS[variant]
    path = os.path.join(ROOT, runs["null"], d2, "tracks.npz")
    c = cl.closure(path, sid, win, cfg, S=S, K=K, M=M)
    opac, _ = cl.opacity_cache(sid, stc, st)
    tracks, _ = cl.restrict_tracks(vd.load_tracks(path), win)
    from surrogate.model import predicted_reco_map
    hard, inset = cl.window_masks(st, win)
    pred = predicted_reco_map(st, S, opac.X, K, msc=M, window_mask=hard)
    rec, tru, exp, nt = ec.measured_maps(tracks, st)
    n_m, n_p = rec * exp, pred["reco_hz"] * exp
    sel = (acceptance_map(st) > 0) & inset & (n_p >= cl.MIN_PRED)
    thw = np.degrees(st.theta_phi(st.cx, st.cy)[0])
    cx, cy = np.broadcast_arrays(st.cx, st.cy)
    thdet = np.degrees(st.theta_det(cx, cy))
    assert int(sel.sum()) == c["n_bins"], (int(sel.sum()), c["n_bins"])
    c["residuals"] = residual_analysis(n_m, n_p, sel, thw, opac.X, thdet)
    phw = st.theta_phi(st.cx, st.cy)[1]
    np.savez_compressed(os.path.join(out_dir(sid), f"closure_arrays_{variant}.npz"), n_m=n_m, n_p=n_p,
                        sel=sel, theta_world=thw, phi_world=phw, theta_det=thdet, X=opac.X,
                        cx=st.cx, cy=st.cy)
    return c


# ------------------------------------------------------------------ per station
def analyse_station(key):
    sid = SIDS[key]
    sizes = SIZES[key]
    runs = runs_of(sid, sizes)
    O = out_dir(sid)
    cfg, stc, st = station_of(sid)
    S = ec.load_survival()[0]
    pl_null = si.plan(runs["null"])
    win = pl_null["window_world"]
    res = {"station": sid, "station_frame": stc}
    # pairing identity
    import e10_pairing as pr
    import digitisation as dg
    dcfg = dg.load_config(os.path.join(ROOT, runs["null"], "digi_cfg.yaml"))
    res["pairing"] = {}
    for var, sig in (("sigma_add_3.53", 3.53), ("sigma_add_0", 0.0)):
        res["pairing"][var] = {f"L{L}": pr.pairing_identity(
            os.path.join(ROOT, runs["null"], "sim/rock.root"),
            os.path.join(ROOT, runs[f"L{L}"], "sim/rock.root"), dcfg, True, sig) for L in sizes}
    json.dump(res["pairing"], open(os.path.join(O, "pairing_identity.json"), "w"), indent=1, default=si._js)
    # closure + paired
    opac, how = cl.opacity_cache(sid, stc, st)
    hard, inset = cl.window_masks(st, win)
    acc = acceptance_map(st) > 0
    r0 = null_rate_map(st, S, opac.X)
    res["closure"], res["paired"] = {}, {}
    for var in VARIANTS:
        K, M, ks, ms = kernels(sid, runs, stc, var)
        c = closure_full(sid, runs, win, var, cfg, stc, st, S, K, M)
        c["K_sigma_deg_2d_measured_keyed"], c["M_sigma_deg_2d"] = ks, ms
        res["closure"][var] = c
        old = si.S2
        si.S2 = runs
        try:
            out = {"variant": var, "K_sigma_deg_2d": ks, "per_L": {}}
            boots = {}
            for L in sizes:
                r, b = si.paired_one(var, f"L{L}", st, S, K, M, opac, hard, inset, acc, r0)
                out["per_L"][f"L{L}"] = r
                boots[f"L{L}"] = b
        finally:
            si.S2 = old
        reps = si.bootstrap_corr(boots)
        tags = list(reps)
        Rm = np.array([reps[t] for t in tags])
        corr = np.corrcoef(Rm)
        out["bootstrap"] = {"n": si.NBOOT, "tags": tags, "corr": corr.tolist(),
                            "sigma_boot": {t: float(reps[t].std()) for t in tags},
                            "sigma_gls": {t: out["per_L"][t]["amp"]["sigma"] for t in tags}}
        a = np.array([out["per_L"][t]["amp"]["a"] for t in tags])
        sg = np.array([out["per_L"][t]["amp"]["sigma"] for t in tags])
        Sig = np.outer(sg, sg) * corr
        out["trend_inputs"] = {"a": a, "sigma": sg, "cov": Sig, "L": list(sizes)}
        out["common_a"] = si.fit_common(a, Sig)
        out["slope"] = si.fit_slope(a, Sig, list(sizes)) if len(sizes) > 2 else None
        out["common_a_uncorrelated_check"] = si.fit_common(a, np.diag(sg ** 2))
        res["paired"][var] = out
    json.dump(res["closure"], open(os.path.join(O, "closure.json"), "w"), indent=1, default=si._js)
    json.dump(res["paired"], open(os.path.join(O, "paired.json"), "w"), indent=1, default=si._js)
    return res


_WM = cl.window_masks


def restricted_masks(st, win, thdet_max):
    """window_masks with the analysis (inset) region also cut at theta_det < thdet_max."""
    hard, inset = _WM(st, win)
    cx, cy = np.broadcast_arrays(st.cx, st.cy)
    return hard, inset & (np.degrees(st.theta_det(cx, cy)) < thdet_max)


def paired_restricted(key, thdet_max=36.0, var="sigma_add_3.53"):
    """Paired a(L) with the region restricted to theta_det < thdet_max (templates unchanged)."""
    orig = cl.window_masks
    cl.window_masks = lambda st, win, inset_deg=cl.INSET_DEG: restricted_masks(st, win, thdet_max)
    try:
        if key == "sw":
            out = {var: si.paired(var)}
        else:
            sid = SIDS[key]
            sizes = SIZES[key]
            runs = runs_of(sid, sizes)
            cfg, stc, st = station_of(sid)
            S = ec.load_survival()[0]
            win = si.plan(runs["null"])["window_world"]
            opac, _ = cl.opacity_cache(sid, stc, st)
            hard, inset = cl.window_masks(st, win)
            acc = acceptance_map(st) > 0
            r0 = null_rate_map(st, S, opac.X)
            K, M, ks, ms = kernels(sid, runs, stc, var)
            o = {"variant": var, "thdet_max": thdet_max, "per_L": {}}
            boots = {}
            old = si.S2
            si.S2 = runs
            try:
                for L in sizes:
                    r, b = si.paired_one(var, f"L{L}", st, S, K, M, opac, hard, inset, acc, r0)
                    o["per_L"][f"L{L}"] = r
                    boots[f"L{L}"] = b
            finally:
                si.S2 = old
            reps = si.bootstrap_corr(boots)
            tags = list(reps)
            corr = np.corrcoef(np.array([reps[t] for t in tags]))
            a = np.array([o["per_L"][t]["amp"]["a"] for t in tags])
            sg = np.array([o["per_L"][t]["amp"]["sigma"] for t in tags])
            o["bootstrap"] = {"tags": tags, "corr": corr.tolist()}
            o["trend_inputs"] = {"a": a, "sigma": sg, "cov": np.outer(sg, sg) * corr, "L": list(sizes)}
            o["common_a"] = si.fit_common(a, np.outer(sg, sg) * corr)
            out = {var: o}
    finally:
        cl.window_masks = orig
    name = f"paired_thdet{int(thdet_max)}.json"
    json.dump(out, open(os.path.join(out_dir(SIDS[key]), name), "w"), indent=1, default=si._js)
    return out


def sw_residuals():
    """Closure residual analysis for sw_stairs (closure.json itself is untouched)."""
    sid = SIDS["sw"]
    runs = runs_of(sid, SIZES["sw"])
    cfg, stc, st = station_of(sid)
    S = ec.load_survival()[0]
    win = si.plan(runs["null"])["window_world"]
    out = {}
    for var in VARIANTS:
        K, M, ks, ms = kernels(sid, runs, stc, var)
        out[var] = closure_full(sid, runs, win, var, cfg, stc, st, S, K, M)
    json.dump(out, open(os.path.join(out_dir(sid), "closure_resid.json"), "w"), indent=1, default=si._js)


def main(argv=None):
    a = argv or sys.argv[1:]
    if a[0] == "restricted":
        for k in ("sw", "T06", "T10"):
            paired_restricted(k)
    elif a[0] == "sw":
        sw_residuals()
    elif a[0] in ("T06", "T10"):
        analyse_station(a[0])
    elif a[0] == "joint":
        import e10_joint
        e10_joint.main()
    return 0


if __name__ == "__main__":
    sys.exit(main())

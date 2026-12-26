#!/usr/bin/env python3
"""E10 Stage 2 interim analysis, station sw_stairs only (spec Phase C, Amendments A-D).

Paired amplitude a(L) for L = 2, 3, 4 against prefixes of the Stage-2 null
(same seeds, matched by event id), L4 pooled with the independent Stage-1 pair,
null closure, pairing identity, and the size trend with the L-L covariance from a
shared-weight Poisson block bootstrap over event-id blocks.

Outputs: runs/E10_stage2_analysis/sw_stairs/*.json
usage: uv run python tools/analysis/e10_sw_interim.py {pairing,closure,paired,trend,all}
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

import e03_anchor as ea  # noqa: E402
import e07_closure as ec  # noqa: E402
import e07_void_anchor as eva  # noqa: E402
import e10_closure as cl  # noqa: E402
import e10_plan as ep  # noqa: E402
import void_detection as vd  # noqa: E402
from surrogate import kernel as kk  # noqa: E402
from surrogate.geometry import BoxVoid, Station  # noqa: E402
from surrogate.model import acceptance_map, null_rate_map, void_template  # noqa: E402

OUT = os.path.join(ROOT, "runs/E10_stage2_analysis/sw_stairs")
SID = "sw_stairs_15m_az61"
S2 = {t: f"runs/E10_stage2_{SID}_{t}" for t in ("null", "L2", "L3", "L4")}
S1 = {"null": f"runs/E10_stage1_{SID}_null_r2", "L4": f"runs/E10_stage1_{SID}_L4_r2"}
# (stage-2 digi dir, stage-1 digi dir) per smearing variant
VARIANTS = {"sigma_add_3.53": ("digi", "digi_d"), "sigma_add_0": ("digi_nosmear", "digi_nosmear")}
A_REF, SIGMA_REF, SCALE = 1.107, 0.062, 0.10
SIG_TARGET = {2: 0.20, 3: 0.15, 4: 0.15}
BLK = 100_000
NBOOT = 4000


def _js(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    return float(o)


def dump(name, obj):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name), "w") as f:
        json.dump(obj, f, indent=1, default=_js)
    return obj


def plan(rd):
    return json.load(open(os.path.join(ROOT, rd, "plan.json")))


def station_obj():
    cfg = ep.load_config()
    st = cl.station_dict(cfg, SID)
    return cfg, st, Station(origin=(0.0, 0.0, 0.0), azimuth_deg=st["azimuth_deg"],
                            tilt_deg=st["tilt_deg"], tilt_dir=st["tilt_dir"],
                            bin_deg=ec.BIN_DEG, tan_max=ec.TAN_MAX, name=SID)


# --------------------------------------------------------------- pairing
def prefix_pair_maps(ref, vo, station, n_void, blk=BLK):
    """Per-event-id-block flat-bin counts of the null prefix (ids < n_void) and
    of the void run; ids are matched, so the prefix of the null is the same
    event stream as the void run.  Returns (R, V) of shape (n_blk, nbins)."""
    nb = (len(station.edges) - 1) ** 2
    nblk = n_void // blk
    out = []
    for tr, prefix in ((ref, True), (vo, False)):
        m = vd.sample_mask(tr, "mip")
        ev, b = eva.event_bin_index(tr, m, station.edges, station)
        keep = (b >= 0) & (ev < n_void)
        idx = (ev[keep] // blk) * nb + b[keep]
        out.append(np.bincount(idx, minlength=nblk * nb).reshape(nblk, nb).astype(float))
    return out[0], out[1]


def pairing_identity(sigma_tag):
    """Digitised identity on events whose simulated content (truth row + bar
    rows) is identical in the null prefix and the void run (e10_pairing, keyed)."""
    import e10_pairing as pr
    import digitisation as dg
    cfg = dg.load_config(os.path.join(ROOT, S2["null"], "digi_cfg.yaml"))
    sig = 3.53 if sigma_tag == "sigma_add_3.53" else 0.0
    res = {}
    for L in (2, 3, 4):
        r = pr.pairing_identity(os.path.join(ROOT, S2["null"], "sim/rock.root"),
                                os.path.join(ROOT, S2[f"L{L}"], "sim/rock.root"),
                                cfg, True, sig)
        res[f"L{L}"] = r
    return res


# ------------------------------------------------------------- closure
def kernels(variant):
    d2, _ = VARIANTS[variant]
    d = kk.null_tracks([os.path.join(ROOT, S2["null"], d2, "tracks.npz")], azimuth_deg=61.0)
    K, ki = kk._measure_kernel(d, "true", "reco", "theta_true_deg", "arrival-reco")
    M, mi = kk._measure_kernel(d, "sampled", "true", "theta_sampled_deg", "sampled-arrival")
    return K, M, ki["sigma_deg_2d"], mi["sigma_deg_2d"]


def closure(variant, cache={}):
    cfg = ep.load_config()
    S = ec.load_survival()[0]
    K, M, ks, ms = kernels(variant)
    cache[variant] = (K, M, ks, ms)
    d2, _ = VARIANTS[variant]
    p = plan(S2["null"])
    c = cl.closure(os.path.join(ROOT, S2["null"], d2, "tracks.npz"), SID, p["window_world"],
                   cfg, S=S, K=K, M=M)
    c["K_sigma_deg_2d_measured_keyed"] = ks
    c["M_sigma_deg_2d"] = ms
    return c


# -------------------------------------------------------------- paired
def gls_weights(dr, mu, C, mask):
    """Linear functional w with a = w . dr, replicating ea.gls_amplitude."""
    dr, mu = np.asarray(dr, float).ravel(), np.asarray(mu, float).ravel()
    m0 = np.abs(mu).max()
    support = np.flatnonzero(np.asarray(mask, bool).ravel()
                             & ((np.abs(C) > 0).any(axis=1) | (np.abs(mu) > 1e-4 * m0)))
    Cs, Ci, rank = ea._dchi2(support, C)
    m = mu[support]
    den = float(m @ Ci @ m)
    w = np.zeros(len(mu))
    w[support] = (Ci @ m) / den
    return w


def tol_of(sig):
    return 2.0 * math.sqrt(sig ** 2 + SIGMA_REF ** 2 + (SCALE * A_REF) ** 2)


def verdict(a, sig, p, L):
    tol = tol_of(sig)
    tot = math.sqrt(sig ** 2 + SIGMA_REF ** 2 + (SCALE * A_REF) ** 2)
    off = abs(a - A_REF)
    if off > 3 * tot:
        v = "FAIL (>3 sigma)"
    elif off <= tol and p >= 0.01:
        v = "ACCEPT"
    else:
        v = "NOT ACCEPTED (2-3 sigma or p<0.01)"
    return {"tolerance": tol, "a_minus_ref": a - A_REF, "dev_over_total_sigma": (a - A_REF) / tot,
            "sigma_target": SIG_TARGET.get(L), "sigma_meets_target": (sig <= SIG_TARGET[L]) if L in SIG_TARGET else None,
            "verdict": v}


def paired_one(variant, tag, st, S, K, M, opac, hard, inset, acc, r0, boot=None):
    """tag: 'L2','L3','L4' (stage 2) or 'L4s1' (stage 1)."""
    d2, d1 = VARIANTS[variant]
    if tag == "L4s1":
        refp, vop = os.path.join(S1["null"], d1, "tracks.npz"), os.path.join(S1["L4"], d1, "tracks.npz")
        pl = plan(S1["L4"])
    else:
        refp, vop = os.path.join(S2["null"], d2, "tracks.npz"), os.path.join(S2[tag], d2, "tracks.npz")
        pl = plan(S2[tag])
    L = pl["void_size_m"]
    n = pl["n_events"]
    box = BoxVoid(np.array(pl["void_local_m"], float), float(L), yaw_deg=61.0)
    tpl = void_template(st, box, S, K, opac, n_ang=4, msc=M, r0=r0, window_mask=hard)
    meas = eva.measured_pair(refp, vop, st, n)
    mu, dr, C = tpl["mu_hz"], meas["dr"], meas["C"]
    mask = inset & acc
    sm = eva.support_mask(mu, C, mask)
    amp = ea.gls_amplitude(dr, mu, C, mask)
    loc = ea.localisation(dr, C, mu, sm, st)
    tx0, ty0 = st.local_slopes(box.centre)
    res = {"tag": tag, "L_m": L, "n_events": n, "flips": meas["flips"], "t_void_s": meas["t_void"],
           "net_mip": meas["counts_mip_void"] - meas["counts_mip_ref"],
           "n_mip_void": meas["counts_mip_void"], "n_mip_null_prefix": meas["counts_mip_ref"],
           "n_support": int(sm.sum()), "amp": amp,
           "expected_excess_a1": float(mu[sm].sum() * meas["t_void"]),
           "void_tan_RT": [float(tx0), float(ty0)], **verdict(amp["a"], amp["sigma"], amp["p_value"], int(round(L)))}
    if loc and "centroid_bins_ij" in loc:
        _, tan_m = eva.centroid_direction(loc, st)
        sig = loc["sigma_tan_ij"]
        res["centroid_meas_tan"] = [float(v) for v in tan_m]
        res["centroid_minus_RTvoid_tan"] = [float(tan_m[0] - tx0), float(tan_m[1] - ty0)]
        res["centroid_minus_RTvoid_over_sigma"] = [float((tan_m[0] - tx0) / sig[0]),
                                                  float((tan_m[1] - ty0) / sig[1])]
        res["centroid_minus_template_z"] = loc["z_offset_per_axis"]
        res["centroid_sigma_tan"] = sig
        res["centroid_offset_deg_vs_template"] = [loc["offset_deg"], loc["sigma_deg"]]
    if tag != "L4s1":   # bootstrap blocks (Stage 2 only: shared event-id blocks)
        ref = vd.load_tracks(os.path.join(ROOT, refp))
        vo = vd.load_tracks(os.path.join(ROOT, vop))
        R, V = prefix_pair_maps(ref, vo, st, n)
        # consistency of block maps with measured_pair's maps
        chk = (np.abs(R.sum(0) - meas["n_ref"].ravel()).max(), np.abs(V.sum(0) - meas["n_void"].ravel()).max())
        res["block_map_check_maxabs"] = [float(chk[0]), float(chk[1])]
        w = gls_weights(dr, mu, C, mask)
        res["gls_weights_check_a"] = float(w @ dr.ravel())
        boot = {"R": R, "V": V, "w": w, "t_ev": meas["t_void"] / n}
    return res, boot


def bootstrap_corr(boots, seed=7):
    """Shared Poisson(1) block weights -> replicate amplitudes of all L."""
    rng = np.random.default_rng(seed)
    nblk = max(b["V"].shape[0] for b in boots.values())
    W = rng.poisson(1.0, size=(NBOOT, nblk)).astype(float)
    reps = {}
    for tag, b in boots.items():
        nb = b["V"].shape[0]
        w = W[:, :nb]
        ex = w.sum(1) * BLK * b["t_ev"]
        dr = (w @ b["V"] - w @ b["R"]) / ex[:, None]
        reps[tag] = dr @ b["w"]
    return reps


def pooled(a1, s1, a2, s2):
    w1, w2 = 1 / s1 ** 2, 1 / s2 ** 2
    return (a1 * w1 + a2 * w2) / (w1 + w2), 1 / math.sqrt(w1 + w2)


def fit_common(a, Sig):
    from scipy.stats import chi2
    Si = np.linalg.inv(Sig)
    one = np.ones(len(a))
    den = one @ Si @ one
    ac = float(one @ Si @ a / den)
    c2 = float((a - ac) @ Si @ (a - ac))
    return {"a": ac, "sigma": 1 / math.sqrt(den), "chi2": c2, "dof": len(a) - 1,
            "p": float(chi2.sf(c2, len(a) - 1)),
            "dev_from_1.107_sigma": (ac - A_REF) / math.sqrt(1 / den + SIGMA_REF ** 2 + (SCALE * A_REF) ** 2)}


def fit_slope(a, Sig, Ls):
    from scipy.stats import chi2
    Si = np.linalg.inv(Sig)
    A = np.stack([np.ones(len(a)), np.asarray(Ls, float) - 3.0], 1)
    cov = np.linalg.inv(A.T @ Si @ A)
    beta = cov @ A.T @ Si @ a
    r = a - A @ beta
    c2 = float(r @ Si @ r)
    return {"a_at_L3": float(beta[0]), "sigma_a_at_L3": math.sqrt(cov[0, 0]),
            "slope_per_m": float(beta[1]), "sigma_slope": math.sqrt(cov[1, 1]),
            "slope_z": float(beta[1] / math.sqrt(cov[1, 1])), "chi2": c2,
            "dof": len(a) - 2, "p": float(chi2.sf(c2, max(len(a) - 2, 1)))}


def paired(variant):
    cfg, stc, st = station_obj()
    S = ec.load_survival()[0]
    K, M, ks, ms = kernels(variant)
    opac, how = cl.opacity_cache(SID, stc, st)
    win = plan(S2["null"])["window_world"]
    hard, inset = cl.window_masks(st, win)
    acc = acceptance_map(st) > 0
    r0 = null_rate_map(st, S, opac.X)
    out = {"variant": variant, "K_sigma_deg_2d": ks, "per_L": {}}
    boots = {}
    for tag in ("L2", "L3", "L4", "L4s1"):
        res, b = paired_one(variant, tag, st, S, K, M, opac, hard, inset, acc, r0)
        out["per_L"][tag] = res
        if b:
            boots[tag] = b
    reps = bootstrap_corr(boots)
    tags = list(reps)
    R = np.array([reps[t] for t in tags])
    out["bootstrap"] = {"n": NBOOT, "block_events": BLK,
                        "sigma_boot": {t: float(reps[t].std()) for t in tags},
                        "sigma_gls": {t: out["per_L"][t]["amp"]["sigma"] for t in tags},
                        "corr": np.corrcoef(R).tolist(), "tags": tags}
    corr = np.corrcoef(R)
    # L4 pooled with Stage 1
    p4, p1 = out["per_L"]["L4"]["amp"], out["per_L"]["L4s1"]["amp"]
    ap, sp = pooled(p4["a"], p4["sigma"], p1["a"], p1["sigma"])
    out["L4_pooled"] = {"a": ap, "sigma": sp, "chi2_consistency": ((p4["a"] - p1["a"]) ** 2 / (p4["sigma"] ** 2 + p1["sigma"] ** 2)),
                        **verdict(ap, sp, 1.0, 4)}
    a = np.array([out["per_L"][f"L{L}"]["amp"]["a"] for L in (2, 3)] + [ap])
    sg = np.array([out["per_L"][f"L{L}"]["amp"]["sigma"] for L in (2, 3)] + [sp])
    wfrac = (sp / p4["sigma"]) ** 2          # weight of the Stage-2 L4 in the pool
    Sig = np.outer(sg, sg) * corr
    # corr rows are tags order L2,L3,L4; scale L4 entries for the pooled sample
    for i in (0, 1):
        Sig[i, 2] = Sig[2, i] = corr[i, 2] * out["per_L"][tags[i]]["amp"]["sigma"] * p4["sigma"] * wfrac
    Sig[2, 2] = sp ** 2
    out["trend_inputs"] = {"a": a, "sigma": sg, "cov": Sig, "L": [2, 3, 4]}
    out["common_a"] = fit_common(a, Sig)
    out["slope"] = fit_slope(a, Sig, [2, 3, 4])
    a0 = np.array([out["per_L"][f"L{L}"]["amp"]["a"] for L in (2, 3, 4)])
    s0 = np.array([out["per_L"][f"L{L}"]["amp"]["sigma"] for L in (2, 3, 4)])
    S0 = np.outer(s0, s0) * corr
    out["common_a_stage2_only"] = fit_common(a0, S0)
    out["slope_stage2_only"] = fit_slope(a0, S0, [2, 3, 4])
    out["common_a_uncorrelated_check"] = fit_common(a, np.diag(sg ** 2))
    return out


def main(argv=None):
    sub = (argv or sys.argv[1:] or ["all"])[0]
    res = {}
    if sub in ("pairing", "all"):
        res["pairing"] = {v: pairing_identity(v) for v in VARIANTS}
        dump("pairing_identity.json", res["pairing"])
    if sub in ("closure", "all"):
        res["closure"] = {v: closure(v) for v in VARIANTS}
        dump("closure.json", res["closure"])
    if sub in ("paired", "trend", "all"):
        res["paired"] = {v: paired(v) for v in VARIANTS}
        dump("paired.json", res["paired"])
    print(json.dumps(res, indent=1, default=_js)[:1500])
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""E10 Stage 1 analysis driver (spec Stage 1, Amendments A-C, review r2 F1-F3).

Uses only shipped primitives (e10_closure, e10_pairing, e10_stage1_report,
e07_void_anchor flip/GLS code).  Outputs ``runs/E10_stage1_analysis/*.json``.
Subcommands: disk, sigma_intr, closure, paired, kernel, stage2.

usage: uv run python tools/analysis/e10_stage1_analysis.py <sub> [--digi digi|digi_nosmear]
"""
from __future__ import annotations

import argparse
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
import e10_stage1_report as rep  # noqa: E402
import void_detection as vd  # noqa: E402
from disk_radius import area_cm2  # noqa: E402
from surrogate.geometry import BoxVoid, Station  # noqa: E402
from surrogate.kernel import build_kernel, build_msc_kernel  # noqa: E402
from surrogate.model import (acceptance_map, null_rate_map,  # noqa: E402
                             void_template)

OUT = os.path.join(ROOT, "runs/E10_stage1_analysis")
SID = "sw_stairs_15m_az61"
RUN = {"r2": "runs/E10_stage1_sw_stairs_15m_az61_null_r2",
       "L4": "runs/E10_stage1_sw_stairs_15m_az61_L4_r2",
       "r3": "runs/E10_stage1_sw_stairs_15m_az61_null_r3"}
MS_PER_EVENT = 3.348            # measured, 32 threads (3348 s / 1e6)


def dump(name, obj):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name), "w") as f:
        json.dump(obj, f, indent=1, default=float)
    return obj


def plan(tag):
    return json.load(open(os.path.join(ROOT, RUN[tag], "plan.json")))


def tracks_of(tag, digi):
    return vd.load_tracks(os.path.join(ROOT, RUN[tag], digi, "tracks.npz"))


def station_obj():
    cfg = ep.load_config()
    st = cl.station_dict(cfg, SID)
    s = Station(origin=(0.0, 0.0, 0.0), azimuth_deg=st["azimuth_deg"],
                tilt_deg=st["tilt_deg"], tilt_dir=st["tilt_dir"],
                bin_deg=ec.BIN_DEG, tan_max=ec.TAN_MAX, name=SID)
    return cfg, st, s


# ---------------------------------------------------------------- (a) disk
def disk(digi):
    t2, t3 = tracks_of("r2", digi), tracks_of("r3", digi)
    win = plan("r2")["window_world"]
    t2, _ = cl.restrict_tracks(t2, win)
    t3, _ = cl.restrict_tracks(t3, win)
    e2, e3 = float(t2["_meta"]["exposure_s"]), float(t3["_meta"]["exposure_s"])
    m2, m3 = vd.sample_mask(t2, "mip"), vd.sample_mask(t3, "mip")

    def ratio(a2, a3):
        r = (a3 / e3) / (a2 / e2)
        s = r * math.sqrt(1.0 / max(a2, 1) + 1.0 / max(a3, 1))
        return {"n_r2": int(a2), "n_r3": int(a3), "ratio": r, "sigma": s,
                "dev_over_sigma": (r - 1) / s}

    out = {"digi": digi, "exposure_s": {"r2": e2, "r3": e3},
           "disk_r_m": {"r2": plan("r2")["disk_radius_m"],
                        "r3": plan("r3")["disk_radius_m"]},
           "all_mip": ratio(m2.sum(), m3.sum())}
    # reco theta bands (world theta of the reconstructed track) and sampled
    for key, name in (("theta_deg", "reco_theta"), ("theta0_deg", "sampled_theta")):
        edges = [0, 12, 18, 24, 30, 90] if key == "theta_deg" else [4.41, 12, 18, 24, 30, 37.23]
        bands = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            a2 = (m2 & (t2[key] >= lo) & (t2[key] < hi)).sum()
            a3 = (m3 & (t3[key] >= lo) & (t3[key] < hi)).sum()
            bands.append({"theta": [lo, hi], **ratio(a2, a3)})
        out[name + "_bands"] = bands
    r = out["all_mip"]
    out["gate_a"] = {"within_2sigma": abs(r["ratio"] - 1) <= 2 * r["sigma"],
                     "dev_le_3pct": abs(r["ratio"] - 1) <= 0.03,
                     "verdict": "PASS" if (abs(r["ratio"] - 1) <= 2 * r["sigma"]
                                           and abs(r["ratio"] - 1) <= 0.03) else "FAIL"}
    return dump(f"disk_gate_{digi}.json", out)


# ------------------------------------------------------------ (f) sigma_intr
def sigma_intr():
    z = np.load(os.path.join(ROOT, RUN["r2"], "digi_nosmear/tracks.npz"), allow_pickle=True)
    E = z["Ekin_entry_GeV"]
    sel0 = (E > 10) & (z["mip_all"] > 0)
    out = {"selection": "r2 null, digi_nosmear, Ekin_entry_GeV > 10, mip sample",
           "spec_estimator": {
               "points_per_projection": 2,
               "note": "layers XYXY: each projection has 2 hits, the straight-line "
                       "fit has p=2 parameters -> zero dof, residual identically 0, "
                       "leverage h=1; the Amendment C estimator is undefined."},
           "layers": {}}
    # numeric demonstration on data: residual of the 2-point line is zero
    zl = np.array([0.0, 6.2, 31.5, 37.7])
    for d, (a, b) in (("X", (0, 2)), ("Y", (1, 3))):
        xa, xb = z[f"x_reco_L{a}"], z[f"x_reco_L{b}"]
        ok = np.isfinite(xa) & np.isfinite(xb)
        s = (xb - xa) / (zl[b] - zl[a])
        res = xa + s * (zl[a] - zl[a]) - xa
        out["spec_estimator"][f"max_abs_resid_{d}_cm"] = float(np.abs(res[ok]).max())
    allr = {"X": [], "Y": []}
    core = {"X": [], "Y": []}
    for L in range(4):
        proj = "XYXY"[L]
        x, u = z[f"x_reco_L{L}"], z[f"u_true_L{L}"]
        m = sel0 & np.isfinite(x) & np.isfinite(u)
        d = (x - u)[m] * 10.0   # mm
        pos, neg = d[d > 0], d[d < 0]
        mad = lambda v: 1.4826 * float(np.median(np.abs(v - np.median(v))))
        out["layers"][f"L{L}"] = {"proj": proj, "n": int(m.sum()),
                                  "rms_mm": float(d.std()), "mad_sigma_mm": mad(d),
                                  "branch_pos_median_mm": float(np.median(pos)),
                                  "branch_neg_median_mm": float(np.median(neg)),
                                  "intra_branch_mad_sigma_mm": 0.5 * (mad(pos) + mad(neg)),
                                  "intra_branch_rms_mm": float(np.sqrt(0.5 * (pos.var() + neg.var())))}
        allr[proj].append(d)
        core[proj].append(np.concatenate([pos - np.median(pos), neg - np.median(neg)]))
    out["per_projection"] = {}
    for p in "XY":
        d = np.concatenate(allr[p])
        c = np.concatenate(core[p])
        out["per_projection"][p] = {
            "n": int(len(d)), "rms_vs_truth_mm": float(d.std()),
            "rms_err_mm": float(d.std() / math.sqrt(2 * len(d))),
            "intra_branch_rms_mm": float(c.std()),
            "intra_branch_rms_err_mm": float(c.std() / math.sqrt(2 * len(c))),
            "intra_branch_mad_sigma_mm": 1.4826 * float(np.median(np.abs(c)))}
    s = {k: v["intra_branch_mad_sigma_mm"] for k, v in out["per_projection"].items()}
    out["sigma_intr_proxy_mm"] = float(math.sqrt(0.5 * (s["X"] ** 2 + s["Y"] ** 2)))
    out["sigma_intr_proxy_def"] = "intra-branch core MAD-sigma of (x_reco - u_true), mean of X,Y in quadrature"
    out["sigma_add_for_total_mm"] = {}
    for tot in (3.5, 4.0, 4.5):
        for nm, si in (("proxy_intra_branch_core", out["sigma_intr_proxy_mm"]),
                       ("spec_default_2mm", 2.0)):
            out["sigma_add_for_total_mm"][f"{tot}_{nm}"] = (
                math.sqrt(tot ** 2 - si ** 2) if tot > si else None)
    return dump("sigma_intr.json", out)


# ----------------------------------------------------------- (b) closure
def closure_power(c):
    nm = c["n_meas"]
    nb = c["n_bins"]
    nbar = nm / nb
    sk = 1.0 / math.sqrt(nm)
    dchi_3s = 3.0 * math.sqrt(2.0 * (nb - 1))
    eps = math.sqrt(dchi_3s / ((nb - 1) * nbar))
    se = c["dipole"]["se"]
    return {"sigma_k_rel": sk, "k_deficit_3sigma": 3 * sk,
            "shape_rms_detectable_3sigma_frac": eps, "n_per_bin_mean": nbar,
            "dipole_se_per_unit_tan": {"tx": se[1], "ty": se[2], "r2": se[3]},
            "note": "dipole beta is in units of Poisson sigma per unit tan; "
                    "a 3sigma dipole needs |beta| > 3 se"}


def closure(digi):
    cfg = ep.load_config()
    res = {}
    S = ec.load_survival()[0]
    K = build_kernel()[0]
    M = build_msc_kernel()[0]
    for tag in ("r2", "r3"):
        p = plan(tag)
        c = cl.closure(os.path.join(ROOT, RUN[tag], digi, "tracks.npz"), SID,
                       p["window_world"], cfg, S=S, K=K, M=M)
        c["power"] = closure_power(c)
        res[tag] = c
    return dump(f"closure_{digi}.json", res)


# ------------------------------------------------------------ (c) paired
def paired(digi):
    cfg, stc, st = station_obj()
    p4 = plan("L4")
    win = p4["window_world"]
    S = ec.load_survival()[0]
    K = build_kernel()[0]
    M = build_msc_kernel()[0]
    opac, how = cl.opacity_cache(SID, stc, st)
    hard, inset = cl.window_masks(st, win)
    box = BoxVoid(np.array(p4["void_local_m"], float), 4.0, yaw_deg=61.0)
    r0 = null_rate_map(st, S, opac.X)
    tpl = void_template(st, box, S, K, opac, n_ang=4, msc=M, r0=r0,
                        window_mask=hard)
    meas = eva.measured_pair(os.path.join(RUN["r2"], digi, "tracks.npz"),
                             os.path.join(RUN["L4"], digi, "tracks.npz"), st,
                             p4["n_events"])
    mu, dr, C = tpl["mu_hz"], meas["dr"], meas["C"]
    acc = acceptance_map(st) > 0
    out = {"digi": digi, "n_events": p4["n_events"], "flips": meas["flips"],
           "t_void_s": meas["t_void"],
           "mip_ref": meas["counts_mip_ref"], "mip_void": meas["counts_mip_void"],
           "net_mip": meas["counts_mip_void"] - meas["counts_mip_ref"]}
    tx0, ty0 = st.local_slopes(box.centre)
    out["void_tan_RT"] = [float(tx0), float(ty0)]
    for name, mask in (("inset_window", inset & acc), ("full_grid", np.ones_like(inset))):
        sm = eva.support_mask(mu, C, mask)
        amp = ea.gls_amplitude(dr, mu, C, mask)
        loc = ea.localisation(dr, C, mu, sm, st)
        # measured centroid direction vs the R^T void direction
        dirs = {}
        if loc and "centroid_bins_ij" in loc:
            u_m, tan_m = eva.centroid_direction(loc, st)
            u_v = st.world_dirs(tx0, ty0)[0]
            dirs["measured_centroid_tan"] = [float(v) for v in tan_m]
            dirs["angle_meas_centroid_to_RT_void_deg"] = math.degrees(
                math.acos(float(np.clip(u_m @ u_v, -1, 1))))
        t = meas["t_void"]
        exp_excess = float(mu[sm].sum() * t)
        fit_excess = amp["a"] * exp_excess
        out[name] = {"amp": amp, "n_support": int(sm.sum()),
                     "template_sum_hz": float(mu[sm].sum()),
                     "expected_excess_tracks_a1": exp_excess,
                     "fitted_excess_tracks": fit_excess,
                     "flips_per_excess_track": meas["flips"]["n"] / fit_excess
                     if fit_excess else None,
                     "localisation": loc, **dirs}
    # gate + gain on the shipped report (inset window = the spec region)
    a = out["inset_window"]["amp"]
    out["gate_c"] = rep.gate_c(a["a"], a["sigma"])
    out["_arrays"] = None
    np.savez_compressed(os.path.join(OUT, f"paired_maps_{digi}.npz"), dr=dr, mu=mu,
                        inset=inset, hard=hard)
    out.pop("_arrays")
    return dump(f"paired_{digi}.json", out)


# ------------------------------------------------------------ (e) kernels
def kernel(digi):
    from surrogate import kernel as kk
    k0, ki0 = build_kernel()
    m0, mi0 = build_msc_kernel()
    paths = [os.path.join(RUN["r2"], digi, "tracks.npz"),
             os.path.join(RUN["r3"], digi, "tracks.npz")]
    out = {"digi": digi, "standard": {"K_sigma_deg_2d": ki0["sigma_deg_2d"],
                                      "M_sigma_deg_2d": mi0["sigma_deg_2d"]}}
    for nm, ps in (("null_r2", paths[:1]), ("null_r3", paths[1:]), ("r2+r3", paths)):
        d = kk.null_tracks([os.path.join(ROOT, p) for p in ps], azimuth_deg=61.0)
        _, ki = kk._measure_kernel(d, "true", "reco", "theta_true_deg", "arrival-reco")
        _, mi = kk._measure_kernel(d, "sampled", "true", "theta_sampled_deg", "sampled-arrival")
        out[nm] = {"K_sigma_deg_2d": ki["sigma_deg_2d"], "K_n": ki.get("n_events"),
                   "M_sigma_deg_2d": mi["sigma_deg_2d"], "M_n": mi.get("n_events"),
                   "K_ratio_to_standard": ki["sigma_deg_2d"] / ki0["sigma_deg_2d"],
                   "M_ratio_to_standard": mi["sigma_deg_2d"] / mi0["sigma_deg_2d"],
                   "K_mean_x_mwe": ki.get("x_mean_mwe"), "keys": sorted(ki)}
    # robust p68/1.51 widths with bootstrap errors (the core fit of M sits on its
    # lower bound, 0.859 deg, for every sample, so it is not informative)
    rng = np.random.default_rng(1)

    def p68(a, b, ka, kb, d):
        r = np.hypot(d[f"tx_{kb}"] - d[f"tx_{ka}"], d[f"ty_{kb}"] - d[f"ty_{ka}"])
        f = lambda v: math.degrees(math.atan(np.percentile(v, 68) / 1.51))
        bs = [f(rng.choice(r, len(r))) for _ in range(300)]
        return f(r), float(np.std(bs)), len(r)

    d0 = kk.null_tracks(kk.NULL_FILES)
    de = kk.null_tracks([os.path.join(ROOT, p) for p in paths], azimuth_deg=61.0)
    out["p68_widths_deg"] = {}
    for nm, (ka, kb) in (("K", ("true", "reco")), ("M", ("sampled", "true"))):
        w0, e0, n0 = p68(0, 0, ka, kb, d0)
        w1, e1, n1 = p68(0, 0, ka, kb, de)
        out["p68_widths_deg"][nm] = {
            "standard": w0, "standard_err": e0, "standard_n": n0,
            "e10_null_r2+r3": w1, "e10_err": e1, "e10_n": n1,
            "ratio": w1 / w0, "ratio_err": (w1 / w0) * math.hypot(e0 / w0, e1 / w1),
            "dev_sigma": (w1 - w0) / math.hypot(e0, e1)}
    return dump(f"kernel_{digi}.json", out)


# ------------------------------------------------------------ (g) stage 2
def stage2(digi):
    cfg = ep.load_config()
    pa = json.load(open(os.path.join(OUT, f"paired_{digi}.json")))
    a = pa["inset_window"]["amp"]
    design = ep.load_design(cfg)
    s2 = cfg["stage2"]
    p = ep.build_plan(cfg, "stage2")
    phi = {s: g["phi_window_cm2_s_planned"] for s, g in p["geometry"].items()}
    cnt = {v["station"]: v["counts"] for v in design["views"]}
    area = area_cm2(2.0)
    n_ev = plan("L4")["n_events"]
    sizes = {k: list(v) for k, v in s2["sizes_by_station"].items()}
    sizes["T10_along_t45m"] = [2, 3, 4]
    r = rep.stage1_report(a["a"], a["sigma"], pa["flips"]["n"], pa["net_mip"],
                          cnt[SID]["L4"], n_ev, phi[SID], area,
                          s2["surrogate_exposure_s"], cnt, phi,
                          s2["sigma_a_target"], sizes, None, MS_PER_EVENT)
    g = r["paired_gain_g"]
    # own-template gain: sigma_a = 1/sqrt(g' * expected excess)
    exc = pa["inset_window"]["expected_excess_tracks_a1"]
    g_own = 1.0 / (a["sigma"] ** 2 * exc)
    need = r["n_events_needed"]
    tab, tot_wo, tot_w = {}, 0.0, 0.0
    for sid, d in need.items():
        nmax = max(d.values())
        row = {k: {"N": v, "h": v * MS_PER_EVENT / 1000 / 3600} for k, v in d.items()}
        row["null"] = {"N": nmax, "h": nmax * MS_PER_EVENT / 1000 / 3600}
        h = sum(x["h"] for x in row.values())
        h_woL2 = h
        tab[sid] = {"runs": row, "station_hours": h}
    t10_l2_h = tab["T10_along_t45m"]["runs"]["L2"]["h"]
    # T10 baseline = L3, L4 only, null at max(L3,L4)
    n3, n4 = need["T10_along_t45m"]["L3"], need["T10_along_t45m"]["L4"]
    t10_base = (max(n3, n4) + n3 + n4) * MS_PER_EVENT / 1000 / 3600
    t10_full = tab["T10_along_t45m"]["station_hours"]
    other = sum(v["station_hours"] for k, v in tab.items() if k != "T10_along_t45m")
    res = {"digi": digi, "g_report_design_counts": g, "g_own_template": g_own,
           "stage1_a": a["a"], "stage1_sigma_a": a["sigma"],
           "expected_excess_a1_inset": exc,
           "flips_per_excess_report": r["flips_per_excess_track"],
           "n_events_needed_all_sizes": need, "table": tab,
           "ms_per_event": MS_PER_EVENT,
           "total_h_without_T10_L2": other + t10_base,
           "total_h_with_T10_L2": other + t10_full,
           "t10_extra_h_for_L2": t10_full - t10_base,
           "budget_h": cfg["cost"]["budget_wall_h"], "t10_base_h": t10_base}
    # sensitivity: g_own
    return dump(f"stage2_{digi}.json", res)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("sub", choices=["disk", "sigma_intr", "closure", "paired", "kernel", "stage2"])
    ap.add_argument("--digi", default="digi_nosmear")
    a = ap.parse_args(argv)
    fn = {"disk": disk, "closure": closure, "paired": paired, "kernel": kernel,
          "stage2": stage2}.get(a.sub)
    res = sigma_intr() if a.sub == "sigma_intr" else fn(a.digi)
    print(json.dumps(res, indent=1, default=float)[:6000])
    return 0


if __name__ == "__main__":
    sys.exit(main())

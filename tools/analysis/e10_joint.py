#!/usr/bin/env python3
"""E10 Stage 2 joint analysis over the three Geant4 views (sw_stairs, T06, T10).

* joint a over 8 terms (sw L2, L3, L4 pooled with Stage 1; T06 L2, L3, L4; T10 L3, L4),
  block-diagonal covariance (within-view correlations from the shared-prefix block
  bootstrap, independent runs across views);
* centroid-offset diagnosis: common world-frame void displacement vs a fixed
  detector-frame bias vs null;
* direct check of the void centre / size / yaw in the sim geometry vs the template input;
* 3D triangulation of the per-view template-matched centroids.

Inputs: runs/E10_stage2_analysis/{sw_stairs,T06_along_t0,T10_along_t45m}/paired.json.
Output: runs/E10_stage2_analysis/joint.json
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
for sub in ("tools", "tools/analysis", "tools/surrogate"):
    sys.path.insert(0, os.path.join(ROOT, sub))

import e10_sw_interim as si  # noqa: E402
import e10_views as ev  # noqa: E402

AN = ev.AN
VIEWS = ("sw", "T06", "T10")
DIRS = {"sw": "sw_stairs", "T06": "T06_along_t0", "T10": "T10_along_t45m"}
VAR = "sigma_add_3.53"


# ---------------------------------------------------------------- generic GLS
def gls(y, cov, A):
    """GLS of y = A beta; returns beta, cov(beta), chi2, dof."""
    Ci = np.linalg.inv(cov)
    Cb = np.linalg.inv(A.T @ Ci @ A)
    b = Cb @ A.T @ Ci @ y
    r = y - A @ b
    return b, Cb, float(r @ Ci @ r), len(y) - A.shape[1]


def block_diag(blocks):
    n = sum(len(b) for b in blocks)
    out = np.zeros((n, n))
    i = 0
    for b in blocks:
        k = len(b)
        out[i:i + k, i:i + k] = b
        i += k
    return out


def load(view, fname="paired.json"):
    return json.load(open(os.path.join(AN, DIRS[view], fname)))


def look_elsewhere(a, sigma, n_views=3):
    """Deviation of a from 1.107 in sigma_tot (adds ref + scale), two-sided p and the
    Sidak-adjusted p over n_views; also the stat-only deviation."""
    tot = math.sqrt(sigma ** 2 + si.SIGMA_REF ** 2 + (si.SCALE * si.A_REF) ** 2)
    z = (a - si.A_REF) / tot
    p = math.erfc(abs(z) / math.sqrt(2))
    return {"a": a, "sigma": sigma, "dev_sigma_tot": z, "dev_sigma_stat": (a - si.A_REF) / sigma,
            "p_two_sided": p, "p_sidak_3views": 1 - (1 - p) ** n_views}


def template_weight_fraction(var=VAR):
    """Restricted / full template weight (expected excess at a=1) and support bins per run."""
    out = {}
    for v in VIEWS:
        f, r = load(v)[var]["per_L"], load(v, "paired_thdet36.json")[var]["per_L"]
        out[v] = {t: {"weight_frac": r[t]["expected_excess_a1"] / f[t]["expected_excess_a1"],
                      "n_support_full": f[t]["n_support"], "n_support_restricted": r[t]["n_support"]}
                  for t in f if t in r}
    return out


def joint_amplitude(var=VAR, fname="paired.json"):
    from scipy.stats import chi2 as c2
    terms, covs, a, L, vid = [], [], [], [], []
    per_view = {}
    for vi, v in enumerate(VIEWS):
        ti = load(v, fname)[var]["trend_inputs"]
        a += list(ti["a"])
        L += list(ti["L"])
        vid += [vi] * len(ti["a"])
        covs.append(np.array(ti["cov"]))
        terms += [f"{v}_L{l}" for l in ti["L"]]
        fc = si.fit_common(np.array(ti["a"]), np.array(ti["cov"]))
        per_view[v] = fc
    a, L, vid = np.array(a), np.array(L, float), np.array(vid)
    cov = block_diag(covs)
    out = {"terms": terms, "a": a, "sigma": np.sqrt(np.diag(cov)), "L": L, "per_view_common": per_view}
    ones = np.ones((len(a), 1))
    b, Cb, chi, dof = gls(a, cov, ones)
    ref_tot = math.sqrt(Cb[0, 0] + si.SIGMA_REF ** 2 + (si.SCALE * si.A_REF) ** 2)
    out["common_a"] = {"a": b[0], "sigma": math.sqrt(Cb[0, 0]), "chi2": chi, "dof": dof,
                       "p": float(c2.sf(chi, dof)), "dev_from_1.107_sigma_tot": (b[0] - si.A_REF) / ref_tot}
    A = np.stack([np.ones_like(L), L - 3.0], 1)
    b, Cb, chi, dof = gls(a, cov, A)
    out["common_a_slope"] = {"a_at_L3": b[0], "sigma_a_at_L3": math.sqrt(Cb[0, 0]),
                             "slope_per_m": b[1], "sigma_slope": math.sqrt(Cb[1, 1]),
                             "slope_z": b[1] / math.sqrt(Cb[1, 1]), "chi2": chi, "dof": dof,
                             "p": float(c2.sf(chi, dof))}
    A = np.stack([(vid == i).astype(float) for i in range(3)] + [L - 3.0], 1)
    b, Cb, chi, dof = gls(a, cov, A)
    out["perview_a_common_slope"] = {"a_at_L3": b[:3], "sigma": np.sqrt(np.diag(Cb))[:3],
                                     "slope_per_m": b[3], "sigma_slope": math.sqrt(Cb[3, 3]),
                                     "slope_z": b[3] / math.sqrt(Cb[3, 3]), "chi2": chi, "dof": dof,
                                     "p": float(c2.sf(chi, dof))}
    # per-view a (constant within view) and view-to-view consistency
    A = np.stack([(vid == i).astype(float) for i in range(3)], 1)
    b, Cb, chi, dof = gls(a, cov, A)
    out["perview_a"] = {"a": b, "sigma": np.sqrt(np.diag(Cb)), "chi2_within_view": chi, "dof": dof,
                        "p": float(c2.sf(chi, dof))}
    bj, Cj, _, _ = gls(b, Cb, np.ones((3, 1)))
    r = b - bj[0]
    chi_v = float(r @ np.linalg.inv(Cb) @ r)
    out["view_consistency"] = {"a_common": bj[0], "chi2": chi_v, "dof": 2, "p": float(c2.sf(chi_v, 2))}
    return out


# -------------------------------------------------------------- geometry/centroid
def geom_cfg(view):
    return ev.ep.read_cfg_kv(f"runs/E10_stage2_{ev.SIDS[view]}_L3/geom.cfg")


def view_geometry():
    """Per view: station object, ITM origin, void local centre/size/yaw (cfg vs plan)."""
    out = {}
    for v in VIEWS:
        sid = ev.SIDS[v]
        _, stc, st = ev.station_of(sid)
        row = {"sid": sid, "station": st, "frame": stc, "runs": {}}
        for L in ev.SIZES[v]:
            rd = f"runs/E10_stage2_{sid}_L{L}"
            kv = ev.ep.read_cfg_kv(os.path.join(rd, "geom.cfg"))
            pl = json.load(open(os.path.join(ROOT, rd, "plan.json")))
            cen = [float(t) for t in kv["void_center_m"].split()]
            org = np.array([float(kv["origin_x"]), float(kv["origin_y"]), float(kv["origin_z"])])
            row["runs"][f"L{L}"] = {
                "cfg_void_center_m": cen, "cfg_void_size_m": float(kv["void_size_m"]),
                "cfg_void_rot_deg": float(kv["void_rot_deg"]), "cfg_void_material": kv.get("void_material"),
                "cfg_det_azimuth_y_deg": float(kv["det_azimuth_y_deg"]),
                "cfg_det_tilt_deg": float(kv.get("det_tilt_deg", 0)), "cfg_det_tilt_dir": float(kv.get("det_tilt_dir", 0)),
                "plan_void_local_m": pl["void_local_m"], "plan_void_size_m": pl["void_size_m"],
                "plan_void_yaw_deg": pl["void_yaw_deg"], "plan_void_itm_m": pl["void_itm_m"],
                "origin_itm_m": org.tolist(),
                "cfg_center_plus_origin_minus_plan_itm_m": (org + np.array(cen) - np.array(pl["void_itm_m"])).tolist(),
                "cfg_minus_plan_local_m": (np.array(cen) - np.array(pl["void_local_m"])).tolist(),
                "template_input": {"centre": pl["void_local_m"], "size": pl["void_size_m"],
                                   "yaw": 61.0, "source": "plan.json (e10_sw_interim.paired_one: BoxVoid(plan void_local_m, L, yaw 61))"},
                "frame_cfg_vs_station": {"cfg_az": float(kv["det_azimuth_y_deg"]), "station_az": stc["azimuth_deg"],
                                         "digi_az": None}}
            row["origin_itm"] = org
            row["void_local"] = np.array(pl["void_local_m"], float)
            row["void_itm"] = np.array(pl["void_itm_m"], float)
        out[v] = row
    return out


def tan_jacobian(st, tx, ty):
    """d(unit world dir)/d(tx, ty), 3x2."""
    h = 1e-6
    J = np.zeros((3, 2))
    for k, (dx, dy) in enumerate(((h, 0), (0, h))):
        J[:, k] = (st.world_dirs(tx + dx, ty + dy)[0] - st.world_dirs(tx - dx, ty - dy)[0]) / (2 * h)
    return J


def design_matrix(st, tx, ty, d):
    """A (2x3): detector-frame tan offset produced by a world displacement D of the
    source at range d: dtan = J^+ (I - u u^T) D / d."""
    u = st.world_dirs(tx, ty)[0]
    J = tan_jacobian(st, tx, ty)
    P = np.eye(3) - np.outer(u, u)
    return np.linalg.pinv(J) @ P / d


def view_offsets(view, geo, ref="template", var=VAR):
    """Inverse-variance mean of the centroid offset (tan, detector frame) over sizes.
    ref: 'template' (measured minus template-matched centroid) or 'RT' (vs R^T void direction).
    Returns per-size dict and combined (mean, sigma)."""
    p = load(view)[var]["per_L"]
    rows = {}
    for tag, r in p.items():
        if "centroid_meas_tan" not in r:
            continue
        sig = np.array(r["centroid_sigma_tan"], float)
        if ref == "template":
            off = np.array(r["centroid_minus_template_z"], float) * sig
        else:
            off = np.array(r["centroid_minus_RTvoid_tan"], float)
        rows[tag] = {"off": off, "sig": sig, "meas_tan": np.array(r["centroid_meas_tan"], float),
                     "tpl_tan": np.array(r["centroid_meas_tan"], float) - np.array(r["centroid_minus_template_z"], float) * sig}
    w = np.array([1 / r["sig"] ** 2 for r in rows.values()])
    o = np.array([r["off"] for r in rows.values()])
    mean = (w * o).sum(0) / w.sum(0)
    return rows, mean, 1 / np.sqrt(w.sum(0))


def centroid_diagnosis(geo, ref):
    from scipy.stats import chi2 as c2
    res = {"reference": ref, "views": {}}
    Ys, Ss, As = [], [], []
    for v in VIEWS:
        st = geo[v]["station"]
        d = float(np.linalg.norm(geo[v]["void_local"]))
        rows, mean, sig = view_offsets(v, geo, ref)
        tx0, ty0 = st.local_slopes(geo[v]["void_local"])
        A = design_matrix(st, tx0, ty0, d)
        J = tan_jacobian(st, tx0, ty0)
        Rm = st.rotation()
        # world transverse displacement of the void implied by this view alone
        dworld = d * (J @ mean)
        res["views"][v] = {"range_m": d, "off_tan": mean, "sigma_tan": sig, "z": mean / sig,
                           "per_size": {t: {"off": r["off"], "sig": r["sig"]} for t, r in rows.items()},
                           "world_displacement_transverse_ENU_m": dworld,
                           "world_displacement_sigma_m": d * np.sqrt((J ** 2) @ sig ** 2),
                           "detector_axes_in_world": {"x": Rm[:, 0], "y": Rm[:, 1], "z": Rm[:, 2]}}
        Ys.append(mean)
        Ss.append(sig)
        As.append(A)
    y = np.concatenate(Ys)
    cov = np.diag(np.concatenate(Ss) ** 2)
    # H0 null
    chi0 = float(y @ np.linalg.inv(cov) @ y)
    # H_A: common world displacement D (3 params)
    A = np.vstack(As)
    bA, CA, chiA, dofA = gls(y, cov, A)
    # H_B: fixed detector-frame bias (2 params)
    B = np.vstack([np.eye(2)] * 3)
    bB, CB, chiB, dofB = gls(y, cov, B)
    res["null"] = {"chi2": chi0, "dof": 6, "p": float(c2.sf(chi0, 6))}
    res["common_world_displacement"] = {"D_ENU_m": bA, "sigma_m": np.sqrt(np.diag(CA)), "chi2": chiA, "dof": dofA,
                                        "p": float(c2.sf(chiA, dofA)), "cov": CA}
    res["fixed_detector_bias"] = {"b_tan": bB, "sigma": np.sqrt(np.diag(CB)), "chi2": chiB, "dof": dofB,
                                  "p": float(c2.sf(chiB, dofB))}
    res["dchi2_null_minus_A"] = chi0 - chiA
    res["dchi2_null_minus_B"] = chi0 - chiB
    # H_C: per-view detector-frame bias? (6 params -> trivially exact) not used
    return res


# ----------------------------------------------------------------- triangulation
def triangulate(stations, tans, sigs, dists):
    """WLS displacement D of the source from its true position, from the
    (template-referenced) tan offsets of >= 2 views.  Returns D, cov."""
    As, ys, ws = [], [], []
    for (st, v), off, sg, d in zip(stations, tans, sigs, dists):
        tx0, ty0 = st.local_slopes(v)
        As.append(design_matrix(st, tx0, ty0, d))
        ys.append(off)
        ws.append(1 / np.asarray(sg) ** 2)
    A = np.vstack(As)
    y = np.concatenate(ys)
    W = np.diag(np.concatenate(ws))
    C = np.linalg.inv(A.T @ W @ A)
    return C @ A.T @ W @ y, C


def design_dz(sigma_t, z, b):
    """Design depth uncertainty, delta z = sqrt(2) sigma_t z^2 / b (spec H2)."""
    return math.sqrt(2.0) * sigma_t * z * z / b


def triangulation(geo, ref="template"):
    from scipy.stats import chi2 as c2
    res = {}
    # per-size per-view offsets (sw L4: combine Stage-2 L4 and Stage-1 L4s1, independent)
    def view_size(v, L):
        rows, _, _ = view_offsets(v, geo, ref)
        tags = [f"L{L}"] + (["L4s1"] if (v == "sw" and L == 4) else [])
        tags = [t for t in tags if t in rows]
        if not tags:
            return None
        w = np.array([1 / rows[t]["sig"] ** 2 for t in tags])
        o = np.array([rows[t]["off"] for t in tags])
        return (w * o).sum(0) / w.sum(0), 1 / np.sqrt(w.sum(0))
    for L in (2, 3, 4):
        avail = [v for v in VIEWS if view_size(v, L) is not None]
        sets = [c for n in (2, 3) for c in itertools.combinations(avail, n)]
        for s in sets:
            stn = [(geo[v]["station"], geo[v]["void_local"]) for v in s]
            offs = [view_size(v, L)[0] for v in s]
            sgs = [view_size(v, L)[1] for v in s]
            dists = [float(np.linalg.norm(geo[v]["void_local"])) for v in s]
            # all stations share the world frame only through ITM: convert to a common
            # frame (the A matrices are direction-only, so the frame is the ENU axes)
            D, C = triangulate(stn, offs, sgs, dists)
            org = [geo[v]["origin_itm"] for v in s]
            bases = [np.linalg.norm(org[i] - org[j]) for i, j in itertools.combinations(range(len(s)), 2)]
            b = float(max(bases))
            z = float(np.mean([np.linalg.norm(geo[v]["void_itm"] - geo[v]["origin_itm"]) for v in s]))
            sig_t = float(np.sqrt(np.mean([np.mean(np.asarray(sg) ** 2) for sg in sgs])))
            ev_, evec = np.linalg.eigh(C)
            chi3 = float(D @ np.linalg.inv(C) @ D)
            res[f"L{L}_{'+'.join(s)}"] = {
                "views": list(s), "D_ENU_m": D, "sigma_ENU_m": np.sqrt(np.diag(C)),
                "dz_up_m": float(D[2]), "sigma_dz_up_m": math.sqrt(C[2, 2]),
                "D3_m": float(np.linalg.norm(D)), "chi2_D_3dof": chi3, "p": float(c2.sf(chi3, 3)),
                "sigma_major_m": math.sqrt(ev_[-1]), "major_axis_ENU": evec[:, -1],
                "z_mean_range_m": z, "baseline_max_m": b, "baselines_m": bases, "sigma_t_rms_tan": sig_t,
                "design_dz_m": design_dz(sig_t, z, b),
                "ratio_sigma_major_over_design": math.sqrt(ev_[-1]) / design_dz(sig_t, z, b),
                "ratio_sigma_up_over_design": math.sqrt(C[2, 2]) / design_dz(sig_t, z, b)}
    return res


def restricted_closure(view, thdet_max, var=VAR):
    """Closure statistics of the saved closure region restricted to theta_det < thdet_max."""
    from scipy.stats import chi2 as c2
    z = np.load(os.path.join(AN, DIRS[view], f"closure_arrays_{var}.npz"))
    m = z["sel"] & (z["theta_det"] < thdet_max)
    nm, npp = z["n_m"][m], z["n_p"][m]
    k = nm.sum() / npp.sum()
    chi = float(((nm - k * npp) ** 2 / (k * npp)).sum())
    dof = int(m.sum()) - 1
    raw, sh = ev.shape_rms(nm, npp, k)
    return {"thdet_max": thdet_max, "n_bins": int(m.sum()), "k": float(k), "chi2": chi, "dof": dof,
            "chi2_per_dof": chi / dof, "p": float(c2.sf(chi, dof)), "rms_raw_pct": 100 * raw,
            "rms_shape_pct": 100 * sh}


def main():
    geo = view_geometry()
    out = {"joint": joint_amplitude(), "joint_unsmeared": joint_amplitude("sigma_add_0")}
    out["geometry_check"] = {v: {"runs": geo[v]["runs"], "origin_itm": geo[v]["origin_itm"],
                                 "void_itm": geo[v]["void_itm"], "frame": geo[v]["frame"]} for v in VIEWS}
    out["T06_closure_thdet_lt_36"] = {v: restricted_closure("T06", 36.0, v) for v in ev.VARIANTS}
    out["T06_closure_thdet_lt_40"] = {v: restricted_closure("T06", 40.0, v) for v in ev.VARIANTS}
    out["joint_thdet36"] = joint_amplitude(VAR, "paired_thdet36.json")
    out["template_weight_thdet36"] = template_weight_fraction()
    out["T10_look_elsewhere_full"] = look_elsewhere(out["joint"]["perview_a"]["a"][2], out["joint"]["perview_a"]["sigma"][2])
    out["T10_look_elsewhere_thdet36"] = look_elsewhere(out["joint_thdet36"]["perview_a"]["a"][2], out["joint_thdet36"]["perview_a"]["sigma"][2])
    out["live_time_days"] = {v: {t: r["t_void_s"] / 86400 for t, r in load(v)[VAR]["per_L"].items()} for v in VIEWS}
    out["centroid_template_ref"] = centroid_diagnosis(geo, "template")
    out["centroid_RT_ref"] = centroid_diagnosis(geo, "RT")
    out["triangulation_template_ref"] = triangulation(geo, "template")
    out["triangulation_RT_ref"] = triangulation(geo, "RT")
    with open(os.path.join(AN, "joint.json"), "w") as f:
        json.dump(out, f, indent=1, default=si._js)
    print("written", os.path.join(AN, "joint.json"))


if __name__ == "__main__":
    main()

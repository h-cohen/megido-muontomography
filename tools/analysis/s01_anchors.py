#!/usr/bin/env python3
"""S01 large-void anchors: L = 4.0 m and 3.0 m cubes at the E02 location.

Task 47.  The two S01 step-3 Geant4 anchor runs are finished and digitised:

  runs/S01_ref          4.5e6 events, no void, seeds 12345/67890
  runs/S01_void_L4.0    3.5e6 events, 4 m air cube, same seeds (prefix of ref)
  runs/S01_void_L3.0    4.5e6 events, 3 m air cube, same seeds

The void is a ``BoxVoid((0, 0, 14.600919690150668), L, yaw_deg=61)`` on the
detector axis, so its arrival direction is the zenith (0, 0, 1).  Everything
else is the fixed chain of spec ``S01_surrogate.md`` criterion 3: station E02
(az 61 deg, 3 deg bins, tan_max 1.0, zero tilt; opacities reused from
``runs/S01_validation/station_E02.npz``), S(X) **v2**
(``runs/E03_null60/analysis/S_fit_v2.json``), K and M from the standard E02
null ntuples, and the template ``K (M (r0 (R - 1)))`` with the generator's
17 deg window applied to r0 in sampled space (S01 §10.1) and the fixed R^T
direction (E07 §4.1).  No window mask, no scaling.

Measured maps are exactly ``validate.py`` step 2: the reference is restricted
to the void run's event prefix (``pair=True``), the covariance is the exact
event-level flip covariance (moves contribute -1/+1 at source/destination),
and the GLS amplitude uses validate.py's support rule.

Deliverables (all in ``runs/S01_anchors``): ``anchors.json`` (with a top-level
``report`` block), ``maps.npz``, ``pairing_L4.json``, ``pairing_L3.json``;
at most three figures ``reports/figures/S01_anchors_*.png``; records
``S01_anchors_pairing`` / ``S01_anchors_amplitude`` / ``S01_anchors_joint``.

usage: uv run python tools/analysis/s01_anchors.py [--skip-pairing]
"""

from __future__ import annotations

import os
# the task's <= 4 thread rule; set before numpy
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

import argparse
import datetime as dt
import hashlib
import json
import math
import socket
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, os.path.join(ROOT, "tools/analysis"))
sys.path.insert(0, os.path.join(ROOT, "tools/surrogate"))

import e03_anchor as ea  # noqa: E402  (reused analysis primitives)
import void_detection as vd  # noqa: E402
from surrogate.geometry import BoxVoid, Station  # noqa: E402
from surrogate.kernel import (NULL_FILES as KERNEL_NULLS,  # noqa: E402
                              build_kernel, build_msc_kernel)
from surrogate.model import (StationOpacities, null_rate_map,  # noqa: E402
                             void_template)
from surrogate.survival import SurvivalModel  # noqa: E402

OUT = os.path.join(ROOT, "runs/S01_anchors")
FIG = os.path.join(ROOT, "reports/figures")
RESULTS = os.path.join(ROOT, "experiments/results.jsonl")
S_FIT_V2 = "runs/E03_null60/analysis/S_fit_v2.json"
S01_RECHECK_V2 = "runs/E03_null60/analysis/s01_recheck_v2.json"
E03_ANCHOR_JSON = "runs/E03_anchor/anchor.json"
OPAC_CACHE = "runs/S01_validation/station_E02.npz"

BIN_DEG = 3.0
TAN_MAX = 1.0
AZ_DEG = 61.0
RHO = 2.3                                   # g/cm3
GENERATOR_THETA_MAX_DEG = 17.0
VOID_Z = 14.600919690150668
REF_RUN = "runs/S01_ref"
CUBES = {
    "L4": {"L": 4.0, "run": "runs/S01_void_L4.0",
           "cfg": "experiments/configs/S01_geom_L4.0.cfg",
           "cone_deg": 15.0, "n_events": 3500000},
    "L3": {"L": 3.0, "run": "runs/S01_void_L3.0",
           "cfg": "experiments/configs/S01_geom_L3.0.cfg",
           "cone_deg": 12.0, "n_events": 4500000},
}
E03_ANCHOR_L = 3.0
E03_ANCHOR_ALPHA_DEG = 30.0                 # chord = L / cos(alpha)
ACCEPT = {"anchor_abs_a_minus_1_over_sigma_max": 2.0,
          "anchor_sigma_a_max": 0.20, "anchor_shape_p_min": 0.01,
          "joint_abs_a_minus_1_over_sigma_max": 2.0,
          "joint_sigma_a_max": 0.25}


def log(msg):
    print(f"[S01 anchors] {msg}", flush=True)


# --------------------------------------------------------------- model setup

def build_station():
    return Station(name="E02", origin=(0.0, 0.0, 0.0), azimuth_deg=AZ_DEG,
                   bin_deg=BIN_DEG, tan_max=TAN_MAX, tilt_deg=0.0)


def load_opacities(station):
    """Reuse the S01 E02 aperture-opacity cache (n_ap = 4, same grid)."""
    path = os.path.join(ROOT, OPAC_CACHE)
    if not os.path.exists(path):
        raise SystemExit(f"missing station opacity cache {OPAC_CACHE}")
    z = np.load(path)
    opac = StationOpacities.__new__(StationOpacities)
    opac.station, opac.n_ap, opac.density = station, 4, RHO
    opac.ox, opac.oy, opac.dirs = z["ox"], z["oy"], z["dirs"]
    opac.X_sub, opac.X = z["X_sub"], z["X"]
    opac.slices = (slice(0, station.n), slice(0, station.n))
    opac.tx, opac.ty = station.cx, station.cy
    if opac.X.shape != (station.n, station.n):
        raise SystemExit("opacity cache grid does not match the station")
    if opac.dirs.shape != (station.n, station.n, opac.n_ap ** 2, 3):
        raise SystemExit(f"opacity cache sub-ray grid {opac.dirs.shape} is not "
                         f"(n, n, {opac.n_ap ** 2}, 3)")
    return opac


def load_survival():
    d = json.load(open(os.path.join(ROOT, S_FIT_V2)))
    S = SurvivalModel.from_dict(d["fit_v2"])
    return S, {"version": d["version"], "x_valid_mwe": list(S.valid_range),
               "params": d["fit_v2"]["fit"]["params"], "source": S_FIT_V2}


def read_cfg(path):
    """Parse the simple 'key = value' void keys of an S01 geometry config."""
    kv = {}
    with open(os.path.join(ROOT, path)) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#") or "=" not in line:
                continue
            k, v = line.split("=", 1)
            kv[k.strip()] = v.strip()
    return kv


def void_box(cube):
    """Build the cube from its config, asserting the fixed S01 geometry."""
    cfg = read_cfg(cube["cfg"])
    centre = np.array([float(x) for x in cfg["void_center_m"].split()])
    size = float(cfg["void_size_m"])
    if not np.allclose(centre, [0.0, 0.0, VOID_Z], atol=0, rtol=0):
        raise SystemExit(f"{cube['cfg']}: void centre {centre.tolist()} is not "
                         f"(0, 0, {VOID_Z})")
    if size != cube["L"]:
        raise SystemExit(f"{cube['cfg']}: void_size_m {size} != {cube['L']}")
    if cfg.get("void_shape") != "box":
        raise SystemExit(f"{cube['cfg']}: void_shape is not box")
    if float(cfg["void_rot_deg"]) != 61.0:
        raise SystemExit(f"{cube['cfg']}: void_rot_deg is not 61")
    return BoxVoid(centre, size, yaw_deg=61.0), cfg


def total_exposure_events(run):
    d = json.load(open(os.path.join(ROOT, run, "run.json")))
    return int(d["params"]["events"]), d["params"]["seeds"]


# --------------------------------------------------------------- measured maps

def flip_covariance(a, b, nbin, exposure):
    """validate.py step-2 flip covariance (single pair exposure)."""
    n = nbin * nbin
    V = np.zeros((n, len(a)))
    a = np.asarray(a, np.int64)
    b = np.asarray(b, np.int64)
    ka, kb = a >= 0, b >= 0
    V[b[kb], np.flatnonzero(kb)] += 1.0
    V[a[ka], np.flatnonzero(ka)] -= 1.0
    return V @ V.T / float(exposure) ** 2, V


def measured_pair(ref_path, void_path, station, n_events_void):
    """Paired Δr exactly as validate.py step 2, plus the prefix-restricted maps.

    ``excess_template`` with ``pair=True`` restricts the reference to the void
    run's first ``n_events_void`` events and scales its exposure to that
    prefix, so ``t_ref_used == t_void`` (to the run.json rounding).
    """
    ref = vd.load_tracks(os.path.join(ROOT, ref_path))
    vo = vd.load_tracks(os.path.join(ROOT, void_path))
    t_ref = float(ref["_meta"]["exposure_s"])
    t_void = float(vo["_meta"]["exposure_s"])
    if int(vo["_meta"]["events_generated"]) != int(n_events_void):
        raise SystemExit(f"{void_path}: {vo['_meta']['events_generated']} "
                         f"events != run.json {n_events_void}")
    ex = vd.excess_template(ref, vo, station.edges, "mip", t_ref, t_void,
                            int(n_events_void), pair=True, paired_err=True)
    t_ref_used = float(ex["t_ref_used"])
    if abs(t_ref_used - t_void) > 1e-4 * t_void:
        raise SystemExit(f"prefix exposure mismatch: {t_ref_used} vs {t_void}")
    C, V = flip_covariance(ex["flip_a"], ex["flip_b"], station.n, t_void)
    ref_pref = vd.paired_reference(ref, int(n_events_void))
    m_ref = vd.sample_mask(ref_pref, "mip")
    m_void = vd.sample_mask(vo, "mip")
    n_ref = vd.bin_map(ref_pref, m_ref, station.edges, station.azimuth_deg,
                       station.tilt_deg, station.tilt_dir)
    n_void = vd.bin_map(vo, m_void, station.edges, station.azimuth_deg,
                        station.tilt_deg, station.tilt_dir)
    a = np.asarray(ex["flip_a"], np.int64)
    b = np.asarray(ex["flip_b"], np.int64)
    return {
        "dr": ex["dr"], "C": C, "V": V, "flip_a": a, "flip_b": b,
        "n_ref": n_ref, "n_void": n_void,
        "counts_mip_ref": int(m_ref.sum()), "counts_mip_void": int(m_void.sum()),
        "t_ref_full": t_ref, "t_ref_used": t_ref_used, "t_void": t_void,
        "exposure_ratio_used": t_ref_used / t_void,
        "n_events_ref": int(ref["_meta"]["events_generated"]),
        "n_events_void": int(vo["_meta"]["events_generated"]),
        "flips": {"n": int(len(a)),
                  "vanish": int(np.sum((a >= 0) & (b < 0))),
                  "appear": int(np.sum((a < 0) & (b >= 0))),
                  "move": int(np.sum((a >= 0) & (b >= 0)))},
    }


def support_mask(mu, C, mask):
    """validate.py's GLS support: a nonzero C column or |mu| > 1e-4 max|mu|."""
    mu = np.asarray(mu, float)
    m0 = np.abs(mu).max()
    sup = (np.abs(C) > 0).any(axis=1).reshape(mu.shape)
    sup |= np.abs(mu) > 1e-4 * m0
    return np.asarray(mask, bool) & sup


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


def pairing_check(ref_root, void_root, n_events, axis, cone_deg,
                  thresholds=(10, 12, 13, 15)):
    """Bit identity of the events away from the void cone (prefix-restricted).

    Adapted from ``e03_anchor.pairing_check``: ``cone_deg`` is a parameter
    (the E03 module constant is not used), the reference is restricted to the
    void run's event prefix before the one-run-only sets are formed, and the
    per-threshold table also reports the angle distribution of the
    one-run-only rows.
    """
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
    in_prefix = iev_r < n_events                  # ref rows outside: no pair
    n_ref_rows_outside_prefix = int((~in_prefix).sum())
    iev_r = iev_r[in_prefix]
    for k in r:
        if k != "event":
            r[k] = r[k][in_prefix]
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
    ang = np.degrees(np.arccos(np.clip(u @ axis, -1.0, 1.0)))
    by_cone = {}
    for th in thresholds:
        aw = ang > th
        by_cone[str(th)] = {
            "n_away": int(aw.sum()),
            "n_not_identical": int(np.sum(aw & ~identical)),
            "fraction_identical": (float(identical[aw].mean())
                                   if aw.sum() else None)}
    # the same table against the *sampled* direction (the generator's own
    # angle, i.e. the straight line to the detector); a hard scatter can move
    # the arrival direction far out of a void that the straight path crosses
    u0 = _unit_dirs(v["theta0_deg"][ok], v["phi0_deg"][ok])
    ang0 = np.degrees(np.arccos(np.clip(u0 @ axis, -1.0, 1.0)))
    by_cone_sampled = {}
    for th in thresholds:
        aw = ang0 > th
        by_cone_sampled[str(th)] = {
            "n_away": int(aw.sum()),
            "n_not_identical": int(np.sum(aw & ~identical)),
            "fraction_identical": (float(identical[aw].mean())
                                   if aw.sum() else None)}
    away = ang > cone_deg
    bad = np.flatnonzero(away & ~identical)
    gen_cols = ("pdg", "E0_GeV", "theta0_deg", "phi0_deg", "gen_disk_r_m")
    bad_events = []
    for i in bad:
        bad_events.append({
            "event": int(iev_v[ok][i]),
            "theta0_deg": float(v["theta0_deg"][ok][i]),
            "theta_true_deg": float(v["theta_true_deg"][ok][i]),
            "phi0_deg": float(v["phi0_deg"][ok][i]),
            "phi_true_deg": float(v["phi_true_deg"][ok][i]),
            "d_rock_before_m": float(
                np.asarray(r["rock_before_m"], float)[pos][i]
                - np.asarray(v["rock_before_m"], float)[ok][i]),
            "d_opacity_mwe": float(
                np.asarray(r["opacity_before_mwe"], float)[pos][i]
                - np.asarray(v["opacity_before_mwe"], float)[ok][i])})
    ur = _unit_dirs(r["theta_true_deg"], r["phi_true_deg"])
    uv = _unit_dirs(v["theta_true_deg"], v["phi_true_deg"])
    ang_r = np.degrees(np.arccos(np.clip(ur @ axis, -1.0, 1.0)))
    ang_v = np.degrees(np.arccos(np.clip(uv @ axis, -1.0, 1.0)))
    only_r = np.setdiff1d(iev_r, iev_v)
    only_v = np.setdiff1d(iev_v, iev_r)
    out_only = {}
    for name, ids, angs, ev in (("only_ref", only_r, ang_r, iev_r),
                                ("only_void", only_v, ang_v, iev_v)):
        m = np.isin(ev, ids)
        a = angs[m]
        out_only[name] = {
            "n": int(m.sum()),
            "fraction_inside_15deg_of_axis": (float(np.mean(a < 15.0))
                                              if a.size else None),
            "fraction_inside_12deg_of_axis": (float(np.mean(a < 12.0))
                                              if a.size else None),
            "fraction_inside_10deg_of_axis": (float(np.mean(a < 10.0))
                                              if a.size else None),
            "median_angle_deg": float(np.median(a)) if a.size else None,
            "p90_angle_deg": float(np.percentile(a, 90)) if a.size else None,
            "max_angle_deg": float(a.max()) if a.size else None}
    d_rock = (np.asarray(r["rock_before_m"], float)[pos]
              - np.asarray(v["rock_before_m"], float)[ok])
    n_away_bad = int(np.sum(away & ~identical))
    return {
        "ref": os.path.relpath(ref_root, ROOT),
        "void": os.path.relpath(void_root, ROOT),
        "n_events_void": int(n_events),
        "n_rows_ref": int(len(iev_r)), "n_rows_void": int(len(iev_v)),
        "n_rows_ref_outside_prefix": n_ref_rows_outside_prefix,
        "n_common": int(len(pos)),
        "n_identical_all": int(identical.sum()),
        "fraction_identical_all": (float(identical.mean())
                                   if len(pos) else None),
        "cone_deg": float(cone_deg),
        "cone_definition": "angle between the arrival direction "
                           "(theta_true_deg, phi_true_deg) and the void axis "
                           "(0, 0, 1); the cube is on the detector axis",
        "by_cone": by_cone,
        "by_cone_sampled": by_cone_sampled,
        "generator_columns_identical": bool(
            all(per_col.get(k, 0) == 0 for k in gen_cols)),
        "generator_columns": list(gen_cols),
        "away_not_identical_events": bad_events,
        "outside_prefix_definition": "reference rows with event >= "
                                     "n_events_void cannot be paired and are "
                                     "excluded from every set",
        "rows_in_one_run_only": out_only,
        "n_away": int(away.sum()),
        "n_away_not_identical": n_away_bad,
        "fraction_identical_away": (float(identical[away].mean())
                                    if away.sum() else None),
        "n_inside_cone": int((~away).sum()),
        "n_inside_cone_not_identical": int(np.sum(~away & ~identical)),
        "away_not_identical_angles_deg": np.round(ang[bad], 2).tolist(),
        "away_not_identical_median_abs_drock_m": (float(np.median(
            np.abs(d_rock[bad]))) if len(bad) else None),
        "per_column_differences": per_col,
        "pass": bool(n_away_bad == 0),
        "pass_statement": (f"{n_away_bad} differing events above "
                           f"{cone_deg:g} deg from the void axis"),
    }


# --------------------------------------------------------------- joint / fits

def joint_terms(per_cube):
    """The eight amplitude terms: E02 sizes, the E03 anchor, L4 and L3."""
    d = json.load(open(os.path.join(ROOT, S01_RECHECK_V2)))
    terms = []
    for L, v in d["step2"]["per_L"].items():
        Lf = float(L)
        terms.append({"name": f"E02_L{Lf:g}", "group": "E02 sizes",
                      "L_m": Lf, "dx_mwe": RHO * Lf,
                      "dx_definition": "2.3 x L (on-axis cube)",
                      "a": float(v["a"]), "sigma": float(v["sigma"])})
    an = json.load(open(os.path.join(ROOT, E03_ANCHOR_JSON)))
    terms.append({"name": "E03_a30cross", "group": "E03 anchor",
                  "L_m": E03_ANCHOR_L,
                  "dx_mwe": RHO * E03_ANCHOR_L
                  / math.cos(math.radians(E03_ANCHOR_ALPHA_DEG)),
                  "dx_definition": f"2.3 x {E03_ANCHOR_L:g}/cos"
                                   f"({E03_ANCHOR_ALPHA_DEG:g} deg) (off-axis)",
                  "a": float(an["amplitude"]["a"]),
                  "sigma": float(an["amplitude"]["sigma"])})
    for tag, cube in CUBES.items():
        t = per_cube[tag]["amplitude"]
        terms.append({"name": f"S01_{tag}", "group": "S01 anchors",
                      "L_m": float(cube["L"]), "dx_mwe": RHO * cube["L"],
                      "dx_definition": "2.3 x L (on-axis cube)",
                      "a": float(t["a"]), "sigma": float(t["sigma"])})
    return terms


def inverse_variance_joint(terms):
    w = np.array([1.0 / t["sigma"] ** 2 for t in terms])
    a = np.array([t["a"] for t in terms])
    sw = float(w.sum())
    aj = float((w * a).sum() / sw)
    sig = 1.0 / math.sqrt(sw)
    chi2 = float(np.sum(w * (a - aj) ** 2))
    dof = len(terms) - 1
    from scipy.stats import chi2 as chi2dist
    return {"a": aj, "sigma": sig, "n_terms": len(terms),
            "chi2": chi2, "dof": dof, "chi2_per_dof": chi2 / max(dof, 1),
            "p_value": float(chi2dist.sf(chi2, max(dof, 1))),
            "abs_a_minus_1_over_sigma": abs(aj - 1.0) / sig}


def weighted_fit(terms, key="dx_mwe"):
    """Weighted line a = a0 + k (x - <x>) with chi2 of the constant."""
    x = np.array([t[key] for t in terms], float)
    a = np.array([t["a"] for t in terms], float)
    s = np.array([t["sigma"] for t in terms], float)
    w = 1.0 / s ** 2
    mean = float(np.mean(x))
    xc = x - mean
    S = np.array([[w.sum(), (w * xc).sum()],
                  [(w * xc).sum(), (w * xc * xc).sum()]])
    b = np.array([(w * a).sum(), (w * xc * a).sum()])
    cov = np.linalg.inv(S)
    p = cov @ b
    a0, k = float(p[0]), float(p[1])
    sig_a0, sig_k = math.sqrt(cov[0, 0]), math.sqrt(cov[1, 1])
    r = a - (a0 + k * xc)
    chi2 = float(np.sum(w * r * r))
    dof = len(a) - 2
    a_c = float((w * a).sum() / w.sum())
    chi2c = float(np.sum(w * (a - a_c) ** 2))
    dofc = len(a) - 1
    from scipy.stats import chi2 as chi2dist
    return {"x_key": key, "x_centre": mean, "n_terms": len(a),
            "a0_at_x_centre": a0, "sigma_a0": sig_a0, "k_per_unit_x": k,
            "sigma_k": sig_k, "k_over_sigma": k / sig_k if sig_k else None,
            "chi2_linear": chi2, "dof_linear": dof,
            "p_linear": float(chi2dist.sf(chi2, max(dof, 1))),
            "a_constant": a_c, "chi2_constant": chi2c, "dof_constant": dofc,
            "p_constant": float(chi2dist.sf(chi2c, max(dofc, 1))),
            "delta_chi2_constant_minus_linear": chi2c - chi2,
            "terms": [t["name"] for t in terms]}


# --------------------------------------------------------------- figures

def _figures(res, station, maps, fig_dir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(fig_dir, exist_ok=True)
    n = station.n
    e = station.edges
    ext = [e[0], e[-1], e[0], e[-1]]
    sc = 1e5

    # 1. maps: measured, surrogate, per-bin z (one row per cube)
    fig, axs = plt.subplots(2, 3, figsize=(12.6, 7.2))
    for row, tag in enumerate(("L4", "L3")):
        m = maps[tag]
        dr = m["dr"]
        mu = m["mu"]
        var = np.diag(m["C"]).reshape(n, n)
        with np.errstate(divide="ignore", invalid="ignore"):
            zmap = np.where(var > 0, dr / np.sqrt(var), np.nan)
        vmax = max(np.abs(dr).max(), np.abs(mu).max()) * sc
        foot = np.abs(mu) > 1e-4 * np.abs(mu).max()
        for col, (img, title, lim) in enumerate((
                (dr * sc, f"L = {CUBES[tag]['L']:g} m: measured paired Δr",
                 (-vmax, vmax)),
                (mu * sc, "surrogate K(M(r0(R−1))), S$_{v2}$",
                 (-vmax, vmax)),
                (zmap, "per-bin z (diag flip)", (-4, 4)))):
            ax = axs[row, col]
            im = ax.imshow(img.T, origin="lower", extent=ext, cmap="RdBu_r",
                           vmin=lim[0], vmax=lim[1])
            ax.contour(station.cx.T, station.cy.T, foot.T.astype(float),
                       levels=[0.5], colors="k", linewidths=0.7,
                       linestyles=":")
            ax.set_xlabel("tan x (detector)")
            ax.set_ylabel("tan y (detector)")
            ax.set_title(f"{title}", fontsize=9)
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03,
                         label="1e-5 Hz" if col < 2 else "z")
    fig.suptitle("S01 large-void anchors: paired Δr vs the fixed surrogate",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "S01_anchors_maps.png"), dpi=150)
    plt.close(fig)

    # 2. amplitude vs ΔX for all eight terms
    j = res["joint"]
    terms = j["terms"]
    fig, ax = plt.subplots(1, 1, figsize=(7.6, 4.4))
    style = {"E02 sizes": ("C0", "o"), "E03 anchor": ("C1", "s"),
             "S01 anchors": ("C3", "D")}
    for grp, (c, mk) in style.items():
        sub = [t for t in terms if t["group"] == grp]
        if not sub:
            continue
        ax.errorbar([t["dx_mwe"] for t in sub], [t["a"] for t in sub],
                    yerr=[t["sigma"] for t in sub], fmt=mk, color=c, ms=6,
                    capsize=3, label=grp)
    for t in terms:
        ax.annotate(t["name"].replace("E02_", "").replace("S01_", ""),
                    (t["dx_mwe"], t["a"]), textcoords="offset points",
                    xytext=(4, 4), fontsize=7)
    ax.axhline(1.0, color="k", lw=0.8, ls="--", label="a = 1")
    aj, sj = j["combined"]["a"], j["combined"]["sigma"]
    ax.axhspan(aj - sj, aj + sj, color="0.7", alpha=0.5,
               label=f"joint {aj:.2f} ± {sj:.2f}")
    fit = j["fit_dx"]
    xs = np.linspace(0, max(t["dx_mwe"] for t in terms) * 1.05, 50)
    ax.plot(xs, fit["a0_at_x_centre"] + fit["k_per_unit_x"]
            * (xs - fit["x_centre"]), "C2-", lw=1.1,
            label=f"linear k = {fit['k_per_unit_x']:.3f} ± "
                  f"{fit['sigma_k']:.3f}")
    ax.set_xlabel("ΔX = 2.3 × central chord [m.w.e.]")
    ax.set_ylabel("amplitude a (measured / surrogate)")
    ax.set_xlim(0, max(t["dx_mwe"] for t in terms) * 1.08)
    ax.legend(fontsize=7)
    ax.set_title("S01 anchors + E02 sizes + E03 anchor: amplitude vs ΔX",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "S01_anchors_amplitude.png"), dpi=150)
    plt.close(fig)

    # 3. localisation: shift scan and the tan x profile
    fig, axs = plt.subplots(2, 2, figsize=(10.4, 7.0))
    for row, tag in enumerate(("L4", "L3")):
        scan = res["cubes"][tag]["shift_scan"]
        zmap = np.full((11, 11), np.nan)
        for (di, dj, zz) in scan["scan"]:
            zmap[di + 5, dj + 5] = zz
        im = axs[row, 0].imshow(zmap, origin="lower", extent=[-5.5, 5.5, -5.5,
                                                              5.5],
                                cmap="viridis")
        axs[row, 0].plot(scan["best_shift_bins"][0],
                         scan["best_shift_bins"][1], "r+", ms=12, mew=2)
        axs[row, 0].plot(0, 0, "wo", ms=6, mfc="none")
        axs[row, 0].set_xlabel("shift along tan y [bins]")
        axs[row, 0].set_ylabel("shift along tan x [bins]")
        axs[row, 0].set_title(f"L = {CUBES[tag]['L']:g} m: matched-filter z vs "
                              f"shift (z0 = {scan['z_at_zero']:.2f})",
                              fontsize=9)
        fig.colorbar(im, ax=axs[row, 0], fraction=0.046, pad=0.03)
        dr = np.where(maps[tag]["support"], maps[tag]["dr"], 0.0)
        mu = np.where(maps[tag]["support"], maps[tag]["mu"], 0.0)
        ax = axs[row, 1]
        ax.step(e[:-1], dr.sum(axis=1) * sc, where="post", color="C3",
                label="measured")
        ax.step(e[:-1], mu.sum(axis=1) * sc, where="post", color="C0",
                label="surrogate")
        ax.axhline(0, color="k", lw=0.6)
        ax.set_xlabel("tan x (detector)")
        ax.set_ylabel("Δr profile [1e-5 Hz]")
        ax.set_title(f"L = {CUBES[tag]['L']:g} m: tan x profile", fontsize=9)
        ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "S01_anchors_localisation.png"), dpi=150)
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
    if not rec["run_id"].startswith("S01_"):
        raise ValueError("bad run_id")
    return True


def record(run_id, params, metrics, notes, artifacts):
    rec = {"run_id": run_id, "exp_id": "S01",
           "timestamp": dt.datetime.now(dt.timezone.utc).isoformat(
               timespec="seconds"),
           "kind": "analysis (no particle transport)",
           "hardware": {"host": socket.gethostname(), "threads": 4},
           "params": params, "metrics": metrics, "status": "ok",
           "artifacts": dict(artifacts, artifacts_dir=os.path.relpath(OUT,
                                                                     ROOT)),
           "notes": notes}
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
    paths = {"json": os.path.join(args.out, "anchors.json"),
             "maps": os.path.join(args.out, "maps.npz")}

    station = build_station()
    S, s_info = load_survival()
    opac = load_opacities(station)
    K, k_info = build_kernel()
    M, m_info = build_msc_kernel()
    r0 = null_rate_map(station, S, opac.X,
                       theta_max_deg=GENERATOR_THETA_MAX_DEG)
    mask_all = np.ones((station.n, station.n), bool)
    log(f"station {station.n}x{station.n}, opacities {opac.X.shape} "
        f"n_ap={opac.n_ap}; K/M built; r0 sum {r0.sum():.3e} Hz")

    res = {"created": dt.datetime.now(dt.timezone.utc).isoformat(
               timespec="seconds"),
           "station": station.as_dict(), "survival": s_info,
           "kernel": {"K": k_info.get("sigma_deg_2d"),
                      "M": m_info.get("sigma_deg_2d")},
           "generator_theta_max_deg": GENERATOR_THETA_MAX_DEG,
           "inputs": {"reference": REF_RUN, "s_fit": S_FIT_V2,
                      "opacities": OPAC_CACHE,
                      "e03_anchor": E03_ANCHOR_JSON,
                      "e02_per_size": S01_RECHECK_V2,
                      "kernels": list(KERNEL_NULLS)},
           "cubes": {}, "pairing": {}}

    meas, tpl, sup = {}, {}, {}
    for tag, cube in CUBES.items():
        box, cfg = void_box(cube)
        n_events, seeds = total_exposure_events(cube["run"])
        if n_events != cube["n_events"]:
            raise SystemExit(f"{cube['run']}/run.json events {n_events} != "
                             f"{cube['n_events']}")
        tx, ty = station.local_slopes(box.centre)
        dist = float(np.linalg.norm(box.centre - station.origin))
        log(f"{tag}: L = {cube['L']:g} m, tan ({tx:.4f}, {ty:.4f}), distance "
            f"{dist:.2f} m, angular radius {box.angular_radius(dist):.2f} deg, "
            f"events {n_events}")

        # ---- 2. measured paired map and the surrogate template ----------
        meas[tag] = measured_pair(os.path.join(REF_RUN, "digi/tracks.npz"),
                                  os.path.join(cube["run"], "digi/tracks.npz"),
                                  station, n_events)
        tpl[tag] = void_template(station, box, S, K, opac, n_ang=4, msc=M,
                                 r0=r0)
        mu = tpl[tag]["mu_hz"]
        dr = meas[tag]["dr"]
        C = meas[tag]["C"]
        sm = support_mask(mu, C, mask_all)
        sup[tag] = sm
        amp = ea.gls_amplitude(dr, mu, C, mask_all, tag="all bins")
        if amp["n_support"] != int(sm.sum()):
            raise SystemExit("support mismatch with e03_anchor.gls_amplitude")
        ex = ea.region_excess(dr, sm, meas[tag]["flip_a"],
                              meas[tag]["flip_b"], meas[tag]["t_ref_used"],
                              meas[tag]["t_void"])
        pred_region = float(np.sum(mu[sm]))
        pred_total = float(np.sum(mu))
        loc = ea.localisation(dr, C, mu, sm, station)
        scan = ea.shift_scan(dr, C, mu, sm, r=5)
        wins = {}
        for rad in (1, 2):
            key = f"{2 * rad + 1}x{2 * rad + 1}"
            wins[key] = ea.window_amplitude(
                dr, mu, meas[tag]["flip_a"], meas[tag]["flip_b"],
                (station.central, station.central), rad, station,
                meas[tag]["t_ref_used"], meas[tag]["t_void"],
                tag=f"radius {rad}")
        n_ref_sup = int(np.sum(meas[tag]["n_ref"][sm]))
        n_void_sup = int(np.sum(meas[tag]["n_void"][sm]))
        res["cubes"][tag] = {
            "L_m": cube["L"], "cfg": cube["cfg"],
            "cfg_void": {"shape": cfg.get("void_shape"),
                         "size_m": float(cfg["void_size_m"]),
                         "center_m": [float(x) for x in
                                      cfg["void_center_m"].split()],
                         "rot_deg": float(cfg["void_rot_deg"])},
            "box": box.as_dict(), "distance_m": dist,
            "angular_radius_deg": box.angular_radius(dist),
            "direction_tan": [float(tx), float(ty)],
            "direction_theta_phi_deg": [
                float(np.degrees(station.theta_phi(np.array([tx]),
                                                   np.array([ty]))[0][0])),
                float(station.theta_phi(np.array([tx]),
                                        np.array([ty]))[1][0])],
            "amplitude": amp, "excess_region": dict(
                ex, predicted_hz=pred_region,
                ratio_meas_over_pred=(ex["excess_hz"] / pred_region
                                      if pred_region else None),
                n_bins=int(sm.sum())),
            "predicted_total_hz": pred_total,
            "localisation": loc, "shift_scan": scan,
            "window_amplitudes": wins,
            "template": {"sum_hz": pred_total,
                         "x_range": tpl[tag]["x_range"],
                         "radius_bins": tpl[tag]["radius_bins"],
                         "msc": tpl[tag]["msc"],
                         "x_rock_mwe_at_centre": float(
                             opac.X[station.central, station.central]),
                         "dx_eff_mwe_at_centre": float(
                             tpl[tag]["dx_eff_mwe"][
                                 station.central - tpl[tag]["window"][0].start,
                                 station.central
                                 - tpl[tag]["window"][1].start])},
            "measured": {"flips": meas[tag]["flips"],
                         "t_ref_full_s": meas[tag]["t_ref_full"],
                         "t_ref_used_s": meas[tag]["t_ref_used"],
                         "t_void_s": meas[tag]["t_void"],
                         "exposure_ratio_used":
                             meas[tag]["exposure_ratio_used"],
                         "n_events_ref": meas[tag]["n_events_ref"],
                         "n_events_void": meas[tag]["n_events_void"],
                         "counts_mip_ref": meas[tag]["counts_mip_ref"],
                         "counts_mip_void": meas[tag]["counts_mip_void"],
                         "counts_mip_ref_support": n_ref_sup,
                         "counts_mip_void_support": n_void_sup,
                         "net_counts_support": n_void_sup - n_ref_sup,
                         "support_bins": int(sm.sum())},
        }
        log(f"{tag}: a = {amp['a']:.3f} +- {amp['sigma']:.3f}, chi2/dof "
            f"{amp['chi2_per_dof']:.2f} (p {amp['p_value']:.3f}), support "
            f"{amp['n_support']}/{station.n ** 2} bins; excess "
            f"{ex['excess_hz']:.3e} +- {ex['err_hz']:.3e} Hz (z {ex['z']:.1f}) "
            f"vs {pred_region:.3e} predicted; x_range {tpl[tag]['x_range']['status']} "
            f"({tpl[tag]['x_range']['outside_fraction']:.4f})")

        # ---- 1. pairing sanity ------------------------------------------
        if not args.skip_pairing:
            axis = box.centre / np.linalg.norm(box.centre)
            p = pairing_check(os.path.join(ROOT, REF_RUN, "sim/rock.root"),
                              os.path.join(ROOT, cube["run"], "sim/rock.root"),
            n_events, axis, cube["cone_deg"])
            p["seeds"] = seeds
            rad = box.angular_radius(dist)
            th0 = [e["theta0_deg"] for e in p["away_not_identical_events"]]
            half = 0.5 * float(box.size[0])
            corner = math.sqrt(3.0) * half
            for e in p["away_not_identical_events"]:
                t0 = math.tan(math.radians(e["theta0_deg"]))
                e["sample_offset_at_cube_centre_m"] = dist * t0
                e["sample_offset_at_cube_near_face_m"] = (VOID_Z - half) * t0
                e["cube_half_size_m"] = half
                e["cube_corner_radius_m"] = corner
            p["cube_corner_radius_m"] = corner
            p["all_differing_straight_paths_within_cube_corner_radius"] = bool(
                all(e["sample_offset_at_cube_near_face_m"] <= corner
                    for e in p["away_not_identical_events"]))
            p["void_angular_radius_deg"] = rad
            p["away_not_identical_sampled_theta0_deg"] = th0
            p["max_sampled_theta0_of_differing_events_deg"] = (
                float(max(th0)) if th0 else None)
            p["n_differing_with_sampled_theta0_inside_radius"] = int(
                sum(1 for t in th0 if t <= rad))
            p["n_differing_events_above_cone"] = len(th0)
            p["support_net_counts"] = {
                "n_ref_support": n_ref_sup, "n_void_support": n_void_sup,
                "net_support": n_void_sup - n_ref_sup,
                "measured_flips": meas[tag]["flips"]}
            res["pairing"][tag] = p
            with open(os.path.join(args.out, f"pairing_{tag}.json"), "w") as f:
                json.dump(p, f, indent=2, default=float)
                f.write("\n")
            log(f"pairing {tag}: {p['n_common']} common, "
                f"{p['n_away_not_identical']}/{p['n_away']} differ above "
                f"{cube['cone_deg']:g} deg -> "
                f"{'PASS' if p['pass'] else 'FAIL'}; one-run-only ref "
                f"{p['rows_in_one_run_only']['only_ref']['n']}, void "
                f"{p['rows_in_one_run_only']['only_void']['n']}")

    # ---- 3. joint amplitude, a vs ΔX / L --------------------------------
    terms = joint_terms(res["cubes"])
    comb = inverse_variance_joint(terms)
    kept = [t for t in terms if t["sigma"] < 1.5]
    no_e03 = [t for t in terms if t["group"] != "E03 anchor"]
    joint = {
        "terms": terms, "combined": comb,
        "n_terms_enumerated": len(terms),
        "task_text_term_count": 8,
        "term_count_note": "the enumerated components are six E02 sizes + "
                           "the E03 off-axis anchor + L4 + L3 = 9 terms; all "
                           "nine are included and the task text's '8 terms' "
                           "is a miscount.  The 8-term combination without "
                           "the E03 anchor is reported as a sensitivity.",
        "without_e03_anchor": inverse_variance_joint(no_e03),
        "estimator": "inverse variance; the six E02 sizes share a reference "
                     "and nested flip sets and are treated as independent "
                     "(their cross-correlation is neglected), as in S01 "
                     "step 2's joint",
        "fit_dx": weighted_fit(terms, "dx_mwe"),
        "fit_dx_sigma_lt_1.5": weighted_fit(kept, "dx_mwe"),
        "terms_sigma_lt_1.5": [t["name"] for t in kept],
        "fit_L": weighted_fit(terms, "L_m"),
        "fit_L_sigma_lt_1.5": weighted_fit(kept, "L_m"),
    }
    res["joint"] = joint
    log(f"joint: a = {comb['a']:.3f} +- {comb['sigma']:.3f} over "
        f"{comb['n_terms']} terms, chi2/dof {comb['chi2_per_dof']:.2f} "
        f"(p {comb['p_value']:.3f}); k(dX) = "
        f"{joint['fit_dx']['k_per_unit_x']:.4f} +- "
        f"{joint['fit_dx']['sigma_k']:.4f}")

    # ---- 4. acceptance-criteria input ----------------------------------
    acc = {}
    for tag in CUBES:
        c = res["cubes"][tag]
        z_a = abs(c["amplitude"]["a"] - 1.0) / c["amplitude"]["sigma"]
        acc[tag] = {
            "abs_a_minus_1_over_sigma": z_a,
            "pass_abs_a_minus_1_over_sigma":
                bool(z_a <= ACCEPT["anchor_abs_a_minus_1_over_sigma_max"]),
            "sigma_a": c["amplitude"]["sigma"],
            "pass_sigma_a": bool(c["amplitude"]["sigma"]
                                 <= ACCEPT["anchor_sigma_a_max"]),
            "shape_p_value": c["amplitude"]["p_value"],
            "pass_shape_p": bool(c["amplitude"]["p_value"]
                                 > ACCEPT["anchor_shape_p_min"]),
        }
        acc[tag]["all_pass"] = bool(acc[tag]["pass_abs_a_minus_1_over_sigma"]
                                    and acc[tag]["pass_sigma_a"]
                                    and acc[tag]["pass_shape_p"])
    acc["joint"] = {
        "abs_a_minus_1_over_sigma": comb["abs_a_minus_1_over_sigma"],
        "pass_abs_a_minus_1_over_sigma": bool(
            comb["abs_a_minus_1_over_sigma"]
            <= ACCEPT["joint_abs_a_minus_1_over_sigma_max"]),
        "sigma_a": comb["sigma"],
        "pass_sigma_a": bool(comb["sigma"] <= ACCEPT["joint_sigma_a_max"]),
    }
    acc["joint"]["all_pass"] = bool(
        acc["joint"]["pass_abs_a_minus_1_over_sigma"]
        and acc["joint"]["pass_sigma_a"])
    acc["thresholds"] = ACCEPT
    acc["note"] = ("literal spec criteria; the accept/scale/reject word is "
                   "deliberately not written here")
    res["acceptance"] = acc

    # ---- report block (every number the review needs) ------------------
    rep = {"pairing": {}, "per_cube": {}, "joint": {}, "acceptance": acc,
           "measured_maps": {
               "reference": REF_RUN + "/digi/tracks.npz",
               "voids": {t: CUBES[t]["run"] + "/digi/tracks.npz" for t in CUBES},
               "construction": "vd.excess_template(..., pair=True, "
                               "paired_err=True): the reference is restricted "
                               "to the void run's event prefix and its "
                               "exposure scaled to that prefix",
               "covariance": "validate.py step-2 flip covariance C = V V^T / "
                             "T_void^2, moves -1/+1 at source/destination",
               "support": "bins with any nonzero C column or |mu| > 1e-4 "
                         "max|mu|; ndof = rank(C_support) - 1",
               "exposure_note": {t: {
                   "t_ref_used_s": res["cubes"][t]["measured"]["t_ref_used_s"],
                   "t_void_s": res["cubes"][t]["measured"]["t_void_s"],
                   "relative_difference": res["cubes"][t]["measured"][
                       "t_ref_used_s"] / res["cubes"][t]["measured"][
                           "t_void_s"] - 1.0} for t in CUBES},
               "exposure_note_text": "L4: exp_ref_used differs from the void "
                                     "run's exposure_s by 3.4e-6 (the exposure "
                                     "in run.json is rounded); L3 is exact.",
               "generator_window": f"r0 sampled-space cut theta < "
                                   f"{GENERATOR_THETA_MAX_DEG:g} deg (S01 "
                                   f"§10.1), then M, then K",
           }}
    for tag in CUBES:
        c, p = res["cubes"][tag], res["pairing"].get(tag)
        amp = c["amplitude"]
        loc = c["localisation"]
        scan = c["shift_scan"]
        ex = c["excess_region"]
        rep["per_cube"][tag] = {
            "L_m": c["L_m"], "distance_m": c["distance_m"],
            "angular_radius_deg": c["angular_radius_deg"],
            "a": amp["a"], "sigma_a": amp["sigma"],
            "abs_a_minus_1_over_sigma": abs(amp["a"] - 1.0) / amp["sigma"],
            "chi2": amp["chi2"], "ndof": amp["ndof"],
            "chi2_per_dof": amp["chi2_per_dof"], "p_value": amp["p_value"],
            "n_support": amp["n_support"], "rank": amp["rank"],
            "diag_a": amp.get("diag_a"), "diag_sigma": amp.get("diag_sigma"),
            "centroid_offset_bins": loc.get("offset_bins_ij"),
            "centroid_sigma_bins": loc.get("sigma_bins_ij"),
            "centroid_offset_tan": loc.get("offset_tan"),
            "centroid_offset_deg": loc.get("offset_deg"),
            "centroid_sigma_deg": loc.get("sigma_deg"),
            "centroid_z_per_axis": loc.get("z_offset_per_axis"),
            "shift_best_bins": scan["best_shift_bins"],
            "shift_best_z": scan["best_z"], "shift_z_at_zero": scan["z_at_zero"],
            "shift_delta_z2": scan["delta_z2"],
            "shift_curvature": scan["curvature"],
            "excess_hz": ex["excess_hz"], "excess_err_hz": ex["err_hz"],
            "excess_z": ex["z"], "predicted_hz": ex["predicted_hz"],
            "meas_over_pred": ex["ratio_meas_over_pred"],
            "region_crossing_flips": ex["crossing_flips"],
            "predicted_total_hz": c["predicted_total_hz"],
            "flips": c["measured"]["flips"],
            "net_counts_support": c["measured"]["net_counts_support"],
            "window_amplitudes": c["window_amplitudes"],
            "x_range": c["template"]["x_range"],
            "x_rock_mwe_at_centre": c["template"]["x_rock_mwe_at_centre"],
            "dx_eff_mwe_at_centre": c["template"]["dx_eff_mwe_at_centre"],
            "template_sum_hz": c["template"]["sum_hz"],
            "counts_mip_ref": c["measured"]["counts_mip_ref"],
            "counts_mip_void": c["measured"]["counts_mip_void"],
            "exposure_s": {"ref_full": c["measured"]["t_ref_full_s"],
                            "ref_used": c["measured"]["t_ref_used_s"],
                            "void": c["measured"]["t_void_s"]},
        }
        if p is not None:
            rep["pairing"][tag] = {
                "cone_deg": p["cone_deg"], "n_common": p["n_common"],
                "n_away_not_identical": p["n_away_not_identical"],
                "n_away": p["n_away"],
                "fraction_identical_away": p["fraction_identical_away"],
                "pass": p["pass"],
                "by_cone": {k: {"n_away": v["n_away"],
                                "n_not_identical": v["n_not_identical"]}
                            for k, v in p["by_cone"].items()},
                "by_cone_sampled": {
                    k: {"n_away": v["n_away"],
                        "n_not_identical": v["n_not_identical"]}
                    for k, v in p["by_cone_sampled"].items()},
                "generator_columns_identical": p[
                    "generator_columns_identical"],
                "void_angular_radius_deg": p["void_angular_radius_deg"],
                "cube_corner_radius_m": p["cube_corner_radius_m"],
                "all_differing_straight_paths_within_cube_corner_radius":
                    p["all_differing_straight_paths_within_cube_corner_radius"],
                "away_not_identical_sampled_theta0_deg":
                    p["away_not_identical_sampled_theta0_deg"],
                "max_sampled_theta0_of_differing_events_deg":
                    p["max_sampled_theta0_of_differing_events_deg"],
                "n_differing_with_sampled_theta0_inside_radius":
                    p["n_differing_with_sampled_theta0_inside_radius"],
                "away_not_identical_events": p[
                    "away_not_identical_events"],
                "rows_in_one_run_only": p["rows_in_one_run_only"],
                "per_column_differences": p["per_column_differences"],
                "n_rows_ref": p["n_rows_ref"], "n_rows_void": p["n_rows_void"],
                "n_rows_ref_outside_prefix": p["n_rows_ref_outside_prefix"],
                "flips": c["measured"]["flips"],
                "support_net_counts": p["support_net_counts"],
                "away_not_identical_angles_deg":
                    p["away_not_identical_angles_deg"],
            }
    rep["joint"] = {
        "terms": [{"name": t["name"], "group": t["group"], "L_m": t["L_m"],
                   "dx_mwe": t["dx_mwe"], "dx_definition": t["dx_definition"],
                   "a": t["a"], "sigma": t["sigma"]} for t in terms],
        "a_joint": comb["a"], "sigma_a_joint": comb["sigma"],
        "n_terms": comb["n_terms"],
        "n_terms_note": joint["term_count_note"],
        "without_e03_anchor": joint["without_e03_anchor"],
        "chi2": comb["chi2"], "dof": comb["dof"],
        "chi2_per_dof": comb["chi2_per_dof"], "p_value": comb["p_value"],
        "abs_a_minus_1_over_sigma": comb["abs_a_minus_1_over_sigma"],
        "fit_dx": joint["fit_dx"],
        "fit_dx_sigma_lt_1.5": joint["fit_dx_sigma_lt_1.5"],
        "terms_sigma_lt_1.5": joint["terms_sigma_lt_1.5"],
        "fit_L": joint["fit_L"],
        "fit_L_sigma_lt_1.5": joint["fit_L_sigma_lt_1.5"],
        "scale_vs_shape_statement": None,
    }
    # the explicit scale / ΔX-shape statement, in numbers
    fd = joint["fit_dx"]
    rep["joint"]["scale_vs_shape_statement"] = {
        "constant_a": {"a": fd["a_constant"], "chi2": fd["chi2_constant"],
                       "dof": fd["dof_constant"], "p": fd["p_constant"]},
        "linear_in_dx": {"k": fd["k_per_unit_x"], "sigma_k": fd["sigma_k"],
                         "k_over_sigma": fd["k_over_sigma"],
                         "chi2": fd["chi2_linear"], "dof": fd["dof_linear"],
                         "p": fd["p_linear"]},
        "delta_chi2_constant_minus_linear":
            fd["delta_chi2_constant_minus_linear"],
        "fractional_change_over_dx_range": (
            fd["k_per_unit_x"] * (max(t["dx_mwe"] for t in terms)
                                  - min(t["dx_mwe"] for t in terms))
            / fd["a_constant"]),
        "statement": ("the amplitude slope in ΔX is k = %.4f +- %.4f per "
                      "m.w.e. (%.1f sigma from zero); the constant-a chi2 "
                      "decreases by %.2f for one extra parameter"
                      % (fd["k_per_unit_x"], fd["sigma_k"],
                         (fd["k_over_sigma"] or 0.0),
                         fd["delta_chi2_constant_minus_linear"])),
    }
    res["report"] = rep

    with open(paths["json"], "w") as f:
        json.dump(res, f, indent=2, default=float)
        f.write("\n")

    npz = {"edges": station.edges}
    for tag in CUBES:
        npz[f"dr_{tag}"] = meas[tag]["dr"]
        npz[f"mu_{tag}"] = tpl[tag]["mu_hz"]
        npz[f"C_diag_{tag}"] = np.diag(meas[tag]["C"])
        npz[f"support_{tag}"] = sup[tag]
        npz[f"counts_ref_{tag}"] = meas[tag]["n_ref"]
        npz[f"counts_void_{tag}"] = meas[tag]["n_void"]
    np.savez_compressed(paths["maps"], **npz)

    _figures(res, station,
             {tag: {"dr": meas[tag]["dr"], "mu": tpl[tag]["mu_hz"],
                    "C": meas[tag]["C"], "support": sup[tag]}
              for tag in CUBES}, FIG)

    # ---- records --------------------------------------------------------
    art = {"anchors_json_sha256": _sha(paths["json"]),
           "maps_npz_sha256": _sha(paths["maps"]),
           "figures": ["reports/figures/S01_anchors_maps.png",
                       "reports/figures/S01_anchors_amplitude.png",
                       "reports/figures/S01_anchors_localisation.png"]}
    if not args.skip_pairing:
        record("S01_anchors_pairing",
               {"command": "uv run python tools/analysis/s01_anchors.py",
                "cones_deg": {t: CUBES[t]["cone_deg"] for t in CUBES},
                "definition": "same seeds and threads: every event with an "
                              "arrival direction > cone_deg from the void "
                              "axis (0, 0, 1) must have every events column "
                              "bit-identical; the reference is restricted to "
                              "the void run's event prefix"},
               {f"{t}_n_away_not_identical": res["pairing"][t][
                   "n_away_not_identical"] for t in res["pairing"]}
               | {f"{t}_n_away": res["pairing"][t]["n_away"]
                  for t in res["pairing"]}
               | {f"{t}_pass": res["pairing"][t]["pass"]
                  for t in res["pairing"]},
               "S01 L4/L3 pairing sanity: on-axis cone (angle to the void "
               "axis), prefix-restricted", art)
    record("S01_anchors_amplitude",
           {"command": "uv run python tools/analysis/s01_anchors.py",
            "template": "void_template K(M(r0(R-1))), r0 with theta_max 17 "
                        "deg in sampled space, S(X) v2, fixed R^T direction",
            "amplitude": "GLS, exact event-level flip covariance (moves "
                         "-1/+1), reference restricted to the void prefix",
            "support": "nonzero C column or |mu| > 1e-4 max|mu|"},
           {f"{t}_a": res["cubes"][t]["amplitude"]["a"] for t in CUBES}
           | {f"{t}_sigma_a": res["cubes"][t]["amplitude"]["sigma"]
              for t in CUBES}
           | {f"{t}_chi2_per_dof": res["cubes"][t]["amplitude"][
               "chi2_per_dof"] for t in CUBES}
           | {f"{t}_p_value": res["cubes"][t]["amplitude"]["p_value"]
              for t in CUBES}
           | {f"{t}_excess_z": res["cubes"][t]["excess_region"]["z"]
              for t in CUBES}
           | {f"{t}_x_outside_fraction": res["cubes"][t]["template"][
               "x_range"]["outside_fraction"] for t in CUBES},
           "S01 large-void anchors L = 4.0 / 3.0 m at the E02 location; "
           "S(X) v2 with a small below-58.1 m.w.e. fraction badged", art)
    record("S01_anchors_joint",
           {"command": "uv run python tools/analysis/s01_anchors.py",
            "terms": "six E02 sizes (s01_recheck_v2) + E03 a30cross anchor + "
                     "S01 L4 + S01 L3",
            "estimator": "inverse variance (E02 cross-correlation neglected)"},
           {"a_joint": comb["a"], "sigma_a_joint": comb["sigma"],
            "chi2": comb["chi2"], "dof": comb["dof"],
            "chi2_per_dof": comb["chi2_per_dof"], "p_value": comb["p_value"],
            "k_per_mwe": fd["k_per_unit_x"], "sigma_k": fd["sigma_k"],
            "chi2_constant": fd["chi2_constant"],
            "chi2_linear": fd["chi2_linear"],
            "delta_chi2": fd["delta_chi2_constant_minus_linear"],
            "joint_pass_abs_a_minus_1": acc["joint"][
                "pass_abs_a_minus_1_over_sigma"],
            "joint_pass_sigma_a": acc["joint"]["pass_sigma_a"]},
           "S01 joint amplitude over the nine enumerated terms (six E02 sizes "
           "+ the E03 anchor + L4 + L3) and the a vs ΔX / L fits", art)

    log("done in %.1f s" % (time.time() - t_start))
    return 0


if __name__ == "__main__":
    sys.exit(main())

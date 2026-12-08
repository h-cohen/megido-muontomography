#!/usr/bin/env python3
"""E04 driver: register method (c), then run the full systematics grid on E02.

Two stages, deliberately separate so that the method-(c) background order is
fixed *before* any signal toy is generated:

    uv run python tools/analysis/e04_run.py --stage register
    uv run python tools/analysis/e04_run.py --stage main

Registration (null toys only, no signal anywhere) writes
``runs/E04_registered.json`` with a UTC timestamp.  The main stage refuses to
run without that file.

Scenarios (E02 reference and smoothed full-acceptance null maps, expected /
surrogate templates ``L*_exp``):

* ``none``   -- Poisson only: the E02 ``sigma_sys = 0`` reference reach;
* ``smooth`` -- nuisances 1, 2, 3, 5, 6, 7 (no inhomogeneity);
* ``d{1,3,5}l{1,3,10}`` -- all nuisances, inhomogeneity delta x ell.

Methods: ``a_flat`` (E02 baseline: flat 2 %), ``b_profile`` (parametric
nuisances profiled), ``bp_gp`` (as b plus the projected inhomogeneity
covariance) and ``c_smooth`` (data-driven Legendre background at the
registered order).
"""

from __future__ import annotations

import argparse
import datetime as _dt
import json
import math
import os
import socket
import sys
import time
import zlib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "tools"))

import robust_detection as rd          # noqa: E402
import systematics_model as sm         # noqa: E402
import void_detection as vd            # noqa: E402

E02_TEMPLATES = "runs/E02_analysis_final/bin3p0_known/templates.npz"
SYS_DIR = "runs/E04_systematics_r1"
REG_FILE = "runs/E04_registered.json"
SIZES = (0.3, 0.5, 0.7, 1.0, 1.5, 2.0)
HOUR = 3600.0
DAY = 86400.0
YEAR = 365.25 * DAY
T_GRID = (6 * HOUR, 1 * DAY, 3 * DAY, 7 * DAY, 14 * DAY, 30 * DAY,
          90 * DAY, 180 * DAY, YEAR, 3 * YEAR, 10 * YEAR)
T_LABEL = {6 * HOUR: "6h", 1 * DAY: "1d", 3 * DAY: "3d", 7 * DAY: "7d",
           14 * DAY: "14d", 30 * DAY: "30d", 90 * DAY: "90d",
           180 * DAY: "180d", YEAR: "1yr", 3 * YEAR: "3yr",
           10 * YEAR: "10yr"}
N_NULL = 20000
N_SIGNAL = 1000
N_PILOT = 200
SEED = 20261206
ORDERS = (2, 4, 6)
MEASURE_T = (7 * DAY, 30 * DAY, 90 * DAY, YEAR)
SCENARIOS = (["none", "smooth"]
             + [f"d{int(round(d * 100))}l{int(round(l))}"
                for d in sm.DELTAS for l in sm.ELLS])


def _seed(*parts):
    """Stable (process-independent) seed from arbitrary parts."""
    h = zlib.crc32(repr(parts).encode())
    return [SEED, h % 1000003] + [int(p) for p in parts if isinstance(p, int)]


# ------------------------------------------------------------------ inputs
def load_inputs(verbose=True):
    d = np.load(os.path.join(ROOT, E02_TEMPLATES))
    meta = json.loads(str(d["meta"][0]))
    out = {"edges": np.asarray(d["edges"], float),
           "r0": np.asarray(d["r0"], float),
           "r0_null": np.asarray(d["r0_null"], float),
           "null_rel_err": np.asarray(d["null_rel_err"], float),
           "meta": meta, "templates": {}}
    r0 = out["r0"]
    for L in SIZES:
        tag = f"L{L:.1f}_exp"
        dr = np.asarray(d[f"dr_{tag}"], float)
        er = np.asarray(d[f"err_{tag}"], float)
        rel = vd.template_rel_error({"dr": dr, "err": er})
        sig = np.sqrt(rel ** 2 + vd.SYS_FLOOR_TPL ** 2)
        frac = np.divide(dr, r0, out=np.zeros_like(dr), where=r0 > 1e-9)
        out["templates"][L] = {"tag": tag, "dr": dr, "err": er,
                               "sigma_tpl": sig, "frac": frac,
                               "sum_frac_null":
                                   float(np.sum(frac * out["r0_null"]))}
    if verbose:
        print("inputs: r0 sum %.4f Hz, null sum %.4f Hz; signal "
              "(sum of frac x null) %s"
              % (r0.sum(), out["r0_null"].sum(),
                 ", ".join(f"L{L:g}:{100 * t['sum_frac_null']:.3f}%"
                           for L, t in out["templates"].items())), flush=True)
    return out


def scenario_params(name):
    if name == "none":
        return dict(delta=0.0, ell=1.0, use_het=False, use_lidar=False,
                    parametric=False)
    if name == "smooth":
        return dict(delta=0.0, ell=1.0, use_het=False, use_lidar=True,
                    parametric=True)
    d = int(name[1:name.index("l")]) / 100.0
    ell = float(name[name.index("l") + 1:])
    return dict(delta=d, ell=ell, use_het=True, use_lidar=True,
                parametric=True)


def build_ensemble(scn, geometry, verbose=False):
    p = scenario_params(scn)
    ens = sm.SystematicsEnsemble(
        grid=geometry.grid, geometry=geometry, ell=p["ell"],
        delta=p["delta"], tower_cache=os.path.join(ROOT, SYS_DIR),
        common_path=os.path.join(ROOT, SYS_DIR, "common.npz"),
        verbose=verbose)
    return ens, p


def draw_expect(ens, p, rng, b):
    return ens.draw(rng, b, use_het=p["use_het"], use_lidar=p["use_lidar"],
                    with_pose=p["parametric"],
                    with_dipole=p["parametric"],
                    with_spectral=p["parametric"],
                    with_density=p["parametric"],
                    with_norm=p["parametric"])[0]


# ------------------------------------------------------------ toy machinery
def make_scans(b, grid, ens, p, order, sigma_res=None, extra=None,
               min_counts=1.0):
    """The four method scans for one expected map (counts).

    All methods share the E04 analysis mask ``b >= 1`` expected count
    (``robust_detection.use_mask``): the profile-likelihood weight 1/b is
    only Gaussian away from the near-empty bins.

    ``extra`` is an *additional* per-bin variance in counts^2 (the template MC
    term of a signal map).  Method (b') also carries the residual covariance
    of the 99.9 %-truncated #4/#5 nuisances (``ens.residual_var``), added to
    the diagonal of ``V``.
    """
    mask = rd.use_mask(b, min_counts)
    b = np.asarray(b, float)
    resid = (b ** 2) * ens.residual_var() if p["parametric"] else None
    scans = {}
    names, cols, sig = ([], [], [])
    if p["parametric"]:
        names, cols, sig = ens.linear_columns(b, with_gp=False)
    names2, cols2, sig2 = ([], [], [])
    if p["parametric"]:
        names2, cols2, sig2 = ens.linear_columns(b, with_gp=True)
    _, U = rd.profile_columns(b, names, cols, sig)
    _, U2 = rd.profile_columns(b, names2, cols2, sig2)
    scans["b_profile"] = rd.LinearScan(b, U, var_extra=extra, mask=mask)
    ex2 = resid
    if extra is not None:
        ex2 = resid + np.asarray(extra, float) if resid is not None else extra
    scans["bp_gp"] = rd.LinearScan(b, U2, var_extra=ex2, mask=mask)
    scans["a_flat"] = rd.FlatScan(b, var_extra=extra, mask=mask)
    scans["c_smooth"] = rd.SmoothFitScan(grid, order, b, sigma_res=sigma_res,
                                         extra=extra, mask=mask)
    return scans


def sigma_res_pilot(ens, p, grid, b, order, n, rng):
    """Median and 90th percentile data-driven sigma_res of method (c)."""
    vals = []
    for _ in range(int(n)):
        e = draw_expect(ens, p, rng, b)
        n_ = rng.poisson(np.clip(e, 0.0, None))
        sc = rd.SmoothFitScan(grid, order, b, mask=rd.use_mask(b))
        sc.fit(n_)
        vals.append(sc.sigma_res_fit)
    return (float(np.median(vals)), float(np.percentile(vals, 90)))


# ------------------------------------------------------------------ runs
def run_scenario(scn, inputs, geometry, order, n_null=N_NULL,
                 n_signal=N_SIGNAL, n_pilot=N_PILOT, verbose=True,
                 methods=None):
    grid = geometry.grid
    methods = tuple(rd.METHODS if methods is None else methods)
    ens, p = build_ensemble(scn, geometry, verbose=verbose)
    r0 = inputs["r0"]
    r_null = inputs["r0_null"]
    res = {"scenario": scn, "params": p, "order": int(order),
           "T_s": [float(t) for t in T_GRID], "T_label": [T_LABEL[t]
                                                          for t in T_GRID],
           "blind": {}, "targeted": {}, "nullz": {},
           "sigma_res": {"blind": {}, "reference": {}}}
    t_start = time.time()

    # ---------------- blind channel (needs toys) ----------------------
    for T in T_GRID:
        b = r_null * T
        sr, sr90 = sigma_res_pilot(ens, p, grid, b, order, n_pilot,
                                   np.random.default_rng(_seed("pilot", T)))
        res["sigma_res"]["blind"][f"{T:.6g}"] = [sr, sr90]
        scans = {k: v for k, v in make_scans(b, grid, ens, p, order,
                                              sigma_res=sr).items()
                 if k in methods}
        scans_sig = {}
        for L in SIZES:
            tpl = inputs["templates"][L]
            s = tpl["frac"] * b
            scans_sig[L] = {k: v for k, v in make_scans(
                b, grid, ens, p, order, sigma_res=sr,
                extra=(tpl["sigma_tpl"] * s) ** 2).items() if k in methods}
        rng = np.random.default_rng(_seed("null", scn, int(T)))
        nz = {m: np.empty(n_null, dtype=np.float32) for m in methods}
        for i in range(n_null):
            e = draw_expect(ens, p, rng, b)
            n_ = rng.poisson(np.clip(e, 0.0, None))
            for m, sc in scans.items():
                nz[m][i] = sc.stat(n_)
        res["nullz"][f"{T:.6g}"] = nz
        rngs = np.random.default_rng(_seed("sig", scn, int(T)))
        nzs = {m: {f"{L:g}": np.empty(n_signal, dtype=np.float32)
                   for L in SIZES} for m in methods}
        for i in range(n_signal):
            e = draw_expect(ens, p, rngs, b)
            for L in SIZES:
                tpl = inputs["templates"][L]
                s = tpl["frac"] * b
                st = s * (1.0 + rngs.normal(size=s.shape) * tpl["sigma_tpl"])
                n_ = rngs.poisson(np.clip(e + st, 0.0, None))
                for m in methods:
                    nzs[m][f"{L:g}"][i] = scans_sig[L][m].stat(n_)
        bl = {"T_s": float(T), "sigma_res": sr, "sigma_res_p90": sr90,
              "by_method": {}}
        for m in methods:
            s = rd.blind_summary(nz[m], T)
            thr, thr_e = s["threshold"], s["threshold_empirical"]
            bl["by_method"][m] = {
                "threshold": thr, "threshold_empirical": thr_e,
                "tail_fit_valid": bool(s["tail_fit"].get("valid")),
                "tail_fit": {k: s["tail_fit"].get(k) for k in
                             ("valid", "u", "scale", "ks_tail",
                              "threshold_tail", "n_tail")},
                "ks_two_sample": s["ks_two_sample"],
                "ks_one_sample": s["ks_one_sample"],
                "calibrated": s["calibrated"],
                "null_median": s["null_median"], "null_p90": s["null_p90"],
                "null_max": s["null_max"], "p_mean": s["p_mean"],
                "power": {f"{L:g}": float(np.mean(nzs[m][f"{L:g}"] >= thr))
                          for L in SIZES},
                "power_empirical_threshold": {
                    f"{L:g}": float(np.mean(nzs[m][f"{L:g}"] >= thr_e))
                    for L in SIZES},
                "median_local_z": {f"{L:g}": float(np.median(
                    nzs[m][f"{L:g}"])) for L in SIZES}}
        res["blind"][f"{T:.6g}"] = bl
        if verbose:
            print(f"  [{scn}] T={T_LABEL[T]:>4s} " + " ".join(
                f"{m}:thr{bl['by_method'][m]['threshold']:5.2f}"
                f"/cal{int(bl['by_method'][m]['calibrated'])}"
                f"/L2:{bl['by_method'][m]['power']['2']:.2f}"
                for m in methods), flush=True)

    # ---------------- targeted channel (analytic Asimov) --------------
    for T in T_GRID:
        b = r0 * T
        sr, _ = sigma_res_pilot(ens, p, grid, b, order, max(n_pilot // 4, 40),
                                np.random.default_rng(_seed("pilotref", T)))
        res["sigma_res"]["reference"][f"{T:.6g}"] = sr
        scans = {k: v for k, v in make_scans(b, grid, ens, p, order,
                                             sigma_res=sr).items()
                 if k in methods}
        row_T = {"T_s": float(T)}
        for m, sc in scans.items():
            row_T[m] = {}
            for L in SIZES:
                tpl = inputs["templates"][L]
                s = (tpl["frac"] * b).ravel()
                if m == "c_smooth":
                    z, _ = sc.zA(s)
                else:
                    z = sc.zA(s)
                row_T[m][f"{L:g}"] = float(z)
        # E02 reference row: matched filter, no systematics at all
        row_T["e02_sigma0"] = {
            f"{L:g}": float(vd.targeted_z(r0, inputs["templates"][L]["frac"]
                                          * r0, T, 0.0, 0.0,
                                          inputs["templates"][L]["sigma_tpl"]))
            for L in SIZES}
        res["targeted"][f"{T:.6g}"] = row_T
    res["seconds"] = round(time.time() - t_start, 1)
    if verbose:
        print(f"  [{scn}] done in {res['seconds']} s", flush=True)
    return res


# ------------------------------------------------------------- registration
def _code_hashes():
    """sha256 of the analysis modules that produced this file (traceability)."""
    import hashlib
    out = {}
    for rel in ("tools/analysis/systematics_model.py",
                "tools/analysis/robust_detection.py",
                "tools/analysis/e04_run.py",
                "tools/analysis/e04_precompute.py",
                "tools/analysis/void_detection.py"):
        p = os.path.join(ROOT, rel)
        with open(p, "rb") as f:
            out[rel] = hashlib.sha256(f.read()).hexdigest()
    return out


def stage_register(args):
    geometry = sm.StationGeometry(
        sm.TanGrid(), cache=os.path.join(ROOT, SYS_DIR, "station_E02.npz"),
        verbose=True)
    inputs = load_inputs()
    grid = geometry.grid
    configs = [("d1l10", 30 * DAY), ("d5l1", 30 * DAY), ("d1l10", YEAR),
               ("d5l1", YEAR), ("smooth", 30 * DAY), ("smooth", YEAR)]
    metrics = {k: {"rho1": [], "v": [], "pearson": []} for k in ORDERS}
    n_toys = args.n_reg
    for scn, T in configs:
        ens, p = build_ensemble(scn, geometry)
        b = inputs["r0_null"] * T
        rng = np.random.default_rng(_seed("reg", scn, int(T)))
        for _ in range(n_toys):
            e = draw_expect(ens, p, rng, b)
            n_ = rng.poisson(np.clip(e, 0.0, None))
            for k in ORDERS:
                sc = rd.SmoothFitScan(grid, k, b, mask=rd.use_mask(b))
                sc.fit(n_)
                rz = (n_ - sc.mu) / np.sqrt(np.maximum(sc.mu, 1e-12))
                a, c = rz[:-1, :].ravel(), rz[1:, :].ravel()
                rho = float(np.corrcoef(a, c)[0, 1])
                num_sq = den = 0.0
                for rr in (1, 2):
                    num = vd._window_sum(n_ - sc.mu, rr)
                    de = vd._window_sum(sc.mu, rr)
                    valid = vd._border_mask(grid.shape, rr) & (de > 0)
                    num_sq += float(np.var(num[valid]))
                    den += float(np.mean(de[valid]))
                metrics[k]["rho1"].append(rho)
                metrics[k]["v"].append(num_sq / (2.0 * den))
                metrics[k]["pearson"].append(
                    float(sc.pearson / (n_.size - sc.A.shape[1])))
    out = {}
    for k in ORDERS:
        m = metrics[k]
        out[str(k)] = {"rho1_mean": float(np.mean(m["rho1"])),
                       "rho1_se": float(np.std(m["rho1"])
                                        / math.sqrt(len(m["rho1"]))),
                       "v_window_over_poisson": float(np.mean(m["v"])),
                       "pearson_over_dof": float(np.mean(m["pearson"])),
                       "n": len(m["rho1"])}
    rule = ("smallest k in {2,4,6} with |rho1| <= 0.05 (lag-1 residual "
            "autocorrelation, averaged over the null ensembles) and "
            "v_window/poisson >= 0.90 (no Poisson-noise absorption in the "
            "3x3/5x5 windows); if none, the k with the smallest |rho1| among "
            "those with v >= 0.90; if none has v >= 0.90, the k with the "
            "largest v")
    ok = [k for k in ORDERS if abs(out[str(k)]["rho1_mean"]) <= 0.05
          and out[str(k)]["v_window_over_poisson"] >= 0.90]
    if ok:
        chosen = min(ok)
    else:
        cand = [k for k in ORDERS if out[str(k)]["v_window_over_poisson"]
                >= 0.90]
        chosen = (min(cand, key=lambda k: abs(out[str(k)]["rho1_mean"]))
                  if cand else max(ORDERS, key=lambda k: out[str(k)][
                      "v_window_over_poisson"]))
    reg = {"created": _dt.datetime.now(_dt.timezone.utc).isoformat(
        timespec="seconds"), "experiment": "E04", "stage": "registration",
        "method": "c_smooth background order k",
        "candidates": list(ORDERS), "registered_order": int(chosen),
        "rule": rule, "metrics": out,
        "configs": [f"{s}@{T_LABEL[t]}" for s, t in configs],
        "n_toys_per_config": int(n_toys), "seed": SEED, "null_only": True,
        "note": "no signal toy is generated before this file exists; the "
                "main stage aborts without it",
        "code_sha256": _code_hashes(),
        "systematics_library": SYS_DIR,
        "registration_history":
            "supersedes runs/E04_registered.json (2026-12-06T13:55Z, order 6) "
            "after round-1 review issues 1 and 4; the projection index order "
            "and the 99.9 % covariance truncations changed, so the null-field "
            "inputs of method (c) changed and the order was re-registered. "
            "Both earlier null-only attempts (13:49/13:50) are recorded as "
            "invalid in that file. No signal toy had been generated before "
            "this file existed.",
        "host": socket.gethostname()}
    path = os.path.join(ROOT, args.reg_file)
    with open(path, "w") as f:
        json.dump(reg, f, indent=2)
        f.write("\n")
    print(json.dumps(reg, indent=1), flush=True)
    print(f"registered order k={chosen} -> {path}", flush=True)
    return 0


def stage_targeted(args):
    """Recompute the analytic targeted channel with the template MC term.

    The Asimov variance of the targeted matched filter must include the
    per-bin template MC error ``(sigma_tpl * s)^2`` (E02 Amendment A), so the
    scans are rebuilt for every (T, L); the blind channel already carries it
    in the toys.
    """
    reg = json.load(open(os.path.join(ROOT, args.reg_file)))
    order = int(reg["registered_order"])
    geometry = sm.StationGeometry(
        sm.TanGrid(), cache=os.path.join(ROOT, SYS_DIR, "station_E02.npz"))
    inputs = load_inputs()
    grid = geometry.grid
    r0 = inputs["r0"]
    outdir = os.path.join(ROOT, args.out)
    scns = args.scenarios.split(",") if args.scenarios else SCENARIOS
    for scn in scns:
        path = os.path.join(outdir, f"E04_{scn}.json")
        if not os.path.exists(path):
            print(f"skip {scn}: no run JSON")
            continue
        res = json.load(open(path))
        ens, p = build_ensemble(scn, geometry)
        for T in T_GRID:
            key = f"{T:.6g}"
            b = r0 * T
            sr = res["sigma_res"]["reference"].get(key)
            row = {"T_s": float(T)}
            for L in SIZES:
                tpl = inputs["templates"][L]
                s_map = tpl["frac"] * b
                extra = (tpl["sigma_tpl"] * s_map) ** 2
                scans = make_scans(b, grid, ens, p, order, sigma_res=sr,
                                   extra=extra)
                for m, sc in scans.items():
                    s = s_map.ravel()
                    if m == "c_smooth":
                        z, _ = sc.zA(s)
                    else:
                        z = sc.zA(s)
                    row.setdefault(m, {})[f"{L:g}"] = float(z)
            row["e02_sigma0"] = {
                f"{L:g}": float(vd.targeted_z(
                    r0, inputs["templates"][L]["frac"] * r0, T, 0.0, 0.0,
                    inputs["templates"][L]["sigma_tpl"])) for L in SIZES}
            res["targeted"][key] = row
        res["meta"]["targeted_variance"] = (
            "Asimov sqrt(s^T V^-1 s) with V = diag(b + (sigma_tpl*s)^2) + "
            "U U^T (parametric nuisances, and the #4 covariance for b'); "
            "the template MC term is included as in E02 Amendment A")
        with open(path, "w") as f:
            json.dump(res, f, indent=1, default=float)
            f.write("\n")
        print(f"targeted channel rewritten for {scn}", flush=True)
    return 0


# ------------------------------------------------------------------- main
def stage_main(args):
    reg_path = os.path.join(ROOT, args.reg_file)
    if not os.path.exists(reg_path):
        raise SystemExit("no registration file; run --stage register first")
    reg = json.load(open(reg_path))
    order = (int(args.order_override) if args.order_override
             else int(reg["registered_order"]))
    print(f"registered order k={order} ({reg['created']})", flush=True)
    geometry = sm.StationGeometry(
        sm.TanGrid(), cache=os.path.join(ROOT, SYS_DIR, "station_E02.npz"),
        verbose=True)
    inputs = load_inputs()
    outdir = os.path.join(ROOT, args.out)
    os.makedirs(outdir, exist_ok=True)
    scns = args.scenarios.split(",") if args.scenarios else SCENARIOS
    for scn in scns:
        t0 = time.time()
        res = run_scenario(scn, inputs, geometry, order,
                           n_null=args.n_null, n_signal=args.n_signal,
                           n_pilot=args.n_pilot,
                           methods=(args.methods.split(",")
                                    if args.methods else None))
        res["registered"] = reg
        nullz = res.pop("nullz")
        res["meta"] = {
            "created": _dt.datetime.now(_dt.timezone.utc).isoformat(
                timespec="seconds"), "host": socket.gethostname(),
            "templates": E02_TEMPLATES, "systematics_library": SYS_DIR,
            "n_null": int(args.n_null), "n_signal": int(args.n_signal),
            "n_pilot": int(args.n_pilot), "seed": SEED,
            "cpu_threads": int(os.environ.get("OMP_NUM_THREADS", "1")),
            "reference_exposure_s": inputs["meta"]["exposure_reference_s"],
            "null_exposure_s": inputs["meta"]["exposure_null_s"],
            "blind_expectation": "smoothed full-acceptance null map (E02 "
                                 "'known null' projection); the null-map MC "
                                 "error is reported separately",
            "duration_sec": round(time.time() - t0, 1)}
        path = os.path.join(outdir, f"E04_{scn}.json")
        with open(path, "w") as f:
            json.dump(res, f, indent=1, default=float)
            f.write("\n")
        np.savez_compressed(
            os.path.join(outdir, f"E04_{scn}_nullz.npz"),
            **{f"{T:.6g}_{m}": nullz[f"{T:.6g}"][m]
               for T in T_GRID for m in nullz[f"{T_GRID[0]:.6g}"]})
        print(f"wrote {path} ({res['meta']['duration_sec']} s)", flush=True)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="main",
                    choices=("register", "main", "targeted"))
    ap.add_argument("--out", default="runs/E04_main")
    ap.add_argument("--scenarios", default=None)
    ap.add_argument("--n-null", type=int, default=N_NULL)
    ap.add_argument("--n-signal", type=int, default=N_SIGNAL)
    ap.add_argument("--n-pilot", type=int, default=N_PILOT)
    ap.add_argument("--n-reg", type=int, default=300)
    ap.add_argument("--reg-file", default=REG_FILE,
                    help="registration JSON (the round-1 re-registration uses "
                         "a new timestamped file; the old one is kept)")
    ap.add_argument("--methods", default=None,
                    help="comma-separated subset of methods (default all)")
    ap.add_argument("--order-override", type=int, default=None,
                    help="override the registered method-(c) order (used only "
                         "for the absorption-driven lowering of the order)")
    args = ap.parse_args()
    if args.stage == "register":
        return stage_register(args)
    if args.stage == "targeted":
        return stage_targeted(args)
    return stage_main(args)


if __name__ == "__main__":
    raise SystemExit(main())

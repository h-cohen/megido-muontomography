#!/usr/bin/env python3
"""E03 dense single-station atlas (surrogate only, no Geant4).

Grid (spec + Amendment A): alpha in {0,10,20,30,40,45} deg, phi in 8 site-frame
azimuths, D/D_rock in {0.25,0.5,0.75}, L in {0.3,0.5,0.7,1.0,1.5,2.0} m plus
3.0 m for context.  alpha = 50/60 deg is *not* computed (no acceptance for a
horizontal station; tilted stations are Part 2).  Configurations with less than
1 m of rock cover (to the surface or to the tunnel) are dropped and listed.

Station: ``sw_stairs``, horizontal (az 61 deg), 3 deg bins, tan_max = 0.9695
(the E02/E04/null60 analysed grid, 37x37).  Reference null ``r0``: the S01
surrogate, ``K(M(Phi A S(X)))`` with ``S`` = S(X) v2 (valid 58.07-119.4 m.w.e.,
``runs/E03_null60/analysis/S_fit_v2.json``), K the arrival->reco kernel and M
the sampled->arrival MSc kernel -- the same chain as ``validate.py`` step 1,
which closes on the null60 reco map at 0.973 +- per 3 deg bin.

Per configuration:

* **Q1 targeted** -- Asimov median Z(T) of the void template against the null,
  with the E04 (b') variance: diag(b + b^2 resid) + U U^T over the parametric
  nuisance columns and the projected inhomogeneity (#4) eigenbasis, b = r0 T.
  The surrogate template is deterministic, so no per-bin template-MC term is
  carried (E04's term was 5-41 % because its templates came from paired MC);
  the amplitude uncertainty enters as the explicit scale band a = 1.107 +- 0.062
  (templates at a = 1).  T_det(3 sigma) and T_det(5 sigma) by log-T
  interpolation.  Reference sweep: flat sigma_sys in {0,1,2,5 %} + 6 % floor.
* **Q2 blind** -- E04 method (b') at the E04 (delta, ell) grid: null toys give
  the global 3 sigma threshold (KS-gated); signal toys give the power at
  T in {30 d, 90 d, 1 yr} (+ the x1.637 flux-optimistic exposure points).  The
  full toy budget is run for the headline scenario (delta = 1 %, ell = 3 m) on
  *every* configuration and for the remaining scenarios on a stated subset; the
  flat-sigma rows are toy-based on every configuration, and an analytic
  Gaussian lower bound (Phi(Z_top - threshold), validated against the toys) is
  stored for comparison.
* **Q3 localisation** -- angular CRLB sigma_alpha (deg) of the template
  position fit under the same variance, and the along-line-of-sight ambiguity
  Delta D: the range of D' with Z_A(D') >= Z_A(D) - 1.

Outputs: ``runs/E03_atlas/`` (configs.json, templates.npz, r0.npz, q1.npz,
q2.json, q3.npz, nulls.json, nulls_hi.json, e03_atlas.csv, schema.json),
records in ``experiments/results.jsonl`` and up to four figures
``reports/figures/E03_atlas_*.png``.

Review r1: the blind thresholds quoted in the results come from
``nulls_hi.json`` (N = 2e4 toys on the representative subset) with percentile
bootstrap intervals (the estimator uses the calibration half, so the tail fit
has ~200 exceedances instead of ~7); the table carries a ``viewer_safe``
column and 68 % bootstrap intervals on the Q2 L_min rows.

Stages (each independent, polled after nohup):

    uv run python tools/analysis/e03_atlas.py --stage build
    uv run python tools/analysis/e03_atlas.py --stage q1
    uv run python tools/analysis/e03_atlas.py --stage nulls
    uv run python tools/analysis/e03_atlas.py --stage q2
    uv run python tools/analysis/e03_atlas.py --stage q3
    uv run python tools/analysis/e03_atlas.py --stage report
"""

from __future__ import annotations

import os

# <= 8 threads for the whole job (E07 Geant4 holds 32); one BLAS thread per
# worker process, the parallelism comes from the process pool.
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import datetime as dt
import fcntl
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
sys.path.insert(0, os.path.join(ROOT, "tools/surrogate"))
sys.path.insert(0, os.path.join(ROOT, "tools/analysis"))

import void_detection as vd                    # noqa: E402
import robust_detection as rd                  # noqa: E402
import systematics_model as sm                 # noqa: E402

OUT = os.path.join(ROOT, "runs/E03_atlas")
FIG = os.path.join(ROOT, "reports/figures")
RESULTS = os.path.join(ROOT, "experiments/results.jsonl")
S_FIT = "runs/E03_null60/analysis/S_fit_v2.json"
OPAC_CACHE = "runs/S01_validation/station_E02.npz"
SYS_DIR = "runs/E04_systematics_r1"
E02_TEMPLATES = "runs/E02_analysis_final/bin3p0_known/templates.npz"

ALPHAS = (0.0, 10.0, 20.0, 30.0, 40.0, 45.0)
PHIS = (0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0, 315.0)
DFRACS = (0.25, 0.5, 0.75)
LS = (0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0)
DAY = 86400.0
YEAR = 365.25 * DAY
T_MAIN = (30.0 * DAY, 90.0 * DAY, YEAR)
FLUX_OPT = 1.637                 # optimistic sky-scaled flux (E02 bracket)
A_SCALE = 1.107                  # S01 joint amplitude (sensitivity row)
Q3_LS = (0.5, 1.0, 2.0)          # void sizes for the angular CRLB
Q3_LS_LOS = (1.0, 2.0)           # void sizes for the line-of-sight scan
SCENARIOS = (["none", "smooth"]
             + [f"d{int(round(d * 100))}l{int(round(l))}"
                for d in (0.01, 0.03, 0.05) for l in (1.0, 3.0, 10.0)])
HEADLINE = "d1l3"
FLAT_SIGMAS = (("0", 0.0), ("1", 0.01), ("2", 0.02), ("5", 0.05),
               ("floor", 0.06))
FLAT_SIG = dict(FLAT_SIGMAS)
T_Q2 = (30.0 * DAY, 30.0 * FLUX_OPT * DAY, 90.0 * DAY,
        90.0 * FLUX_OPT * DAY, YEAR, YEAR * FLUX_OPT)
T_LABEL = {30.0 * DAY: "30d", 90.0 * DAY: "90d", YEAR: "1yr"}
N_NULL = 5000
N_NULL_FLAT = 10000
N_SIG = 150
N_SIG_FLAT = 100
SEED = 20261207
MASK_MIN_COUNTS = 1.0


# ---------------------------------------------------------------- helpers
def _route(*parts):
    """Deterministic per-config seed (reproducible, process independent)."""
    import zlib
    return [SEED, zlib.crc32(repr(parts).encode()) % 1000003]


def _tk(T):
    """Exposure key in days (4 decimals) -- float-association safe."""
    return round(float(T) / DAY, 4)


def udir(alpha_deg, phi_deg):
    a, p = math.radians(alpha_deg), math.radians(phi_deg)
    return np.array([math.sin(a) * math.sin(p),
                     math.sin(a) * math.cos(p), math.cos(a)])


def station():
    from surrogate.geometry import Station
    return Station(name="sw_stairs", bin_deg=3.0, tan_max=1.0)


def survival():
    from surrogate.survival import SurvivalModel
    return SurvivalModel.from_dict(
        json.load(open(os.path.join(ROOT, S_FIT)))["fit_v2"])


def kernels():
    from surrogate.kernel import build_kernel, build_msc_kernel
    K, ki = build_kernel()
    M, mi = build_msc_kernel()
    return K, M, ki, mi


def opacities(st):
    from surrogate.model import StationOpacities
    z = np.load(os.path.join(ROOT, OPAC_CACHE))
    opac = StationOpacities.__new__(StationOpacities)
    opac.station, opac.n_ap, opac.density = st, 4, 2.3
    opac.ox, opac.oy, opac.dirs = z["ox"], z["oy"], z["dirs"]
    opac.X_sub, opac.X = z["X_sub"], z["X"]
    opac.slices = (slice(0, st.n), slice(0, st.n))
    opac.tx, opac.ty = st.cx, st.cy
    assert opac.X.shape == (st.n, st.n)
    assert opac.X_sub.shape[-1] == 16
    return opac


def r0_map(st, S, K, M, opac):
    from surrogate.model import predicted_reco_map
    return predicted_reco_map(st, S, opac.X, K, msc=M)["reco_hz"]


def load_core():
    """Station, S(X) v2, kernels, opacities (cached per process)."""
    global _CORE
    if _CORE is None:
        st = station()
        S = survival()
        K, M, ki, mi = kernels()
        opac = opacities(st)
        _CORE = (st, S, K, M, opac, ki, mi)
    return _CORE


_CORE = None


def load_r0():
    d = np.load(os.path.join(OUT, "r0.npz"))
    return d["r0"]


_MEAS = None


def null_expected(nmap):
    """Blind-channel expectation map: the surrogate r0 or the measured null.

    ``sur``  the surrogate null rate, ``K(M(Phi A S(X)))`` -- the atlas
             reference (task 49, validated by the null60 closure);
    ``meas`` the E02 smoothed full-acceptance null rate (the E04 "known null"
             projection, ``r0_null`` of ``templates.npz``), kept as the
             cross-check that reproduces the E04 blind reach.
    """
    global _MEAS
    if nmap == "sur":
        return load_r0()
    if _MEAS is None:
        d = np.load(os.path.join(ROOT, E02_TEMPLATES))
        _MEAS = np.asarray(d["r0_null"], float)
    return _MEAS


# ------------------------------------------------------------- build stage
def config_table(verbose=True):
    """Every (alpha, phi, D/L) cell with its geometry, cover and badges."""
    from surrogate.geometry import BoxVoid, cover_check, load_meshes
    st = station()
    terr, tun = load_meshes()
    zero = np.zeros((1, 3))
    cells = []
    cid = 0
    # cross-check cell: the E02 void geometry (zenith, 14.6009 m), used to test
    # that alpha = 0 reproduces E02 -- kept out of the atlas grid
    u = udir(0.0, 0.0)
    drock = float(terr.inside_length(zero, u[None, :], 400.0,
                                     starts_inside=True)[0])
    cc = {"config_id": 0, "alpha_deg": 0.0, "phi_deg": 0.0,
          "d_frac": 14.600919690150668 / drock,
          "D_m": 14.600919690150668, "D_rock_m": drock,
          "centre_m": (14.600919690150668 * u).tolist(),
          "azimuth_free": True, "crosscheck": True, "voids": {}}
    for L in LS:
        box = BoxVoid(cc["centre_m"], L, yaw_deg=61.0)
        above, below, _ = cover_check(box, terr, tun)
        cc["voids"][f"{L:g}"] = {
            "L_m": float(L), "cover_above_m": float(above),
            "cover_below_m": (float(below) if np.isfinite(below) else None),
            "dropped": False, "drop_reason": None, "crosscheck": True}
    cells.append(cc)
    for a in ALPHAS:
        phis = (0.0,) if a == 0.0 else PHIS     # alpha = 0 is azimuth-free
        for p in phis:
            u = udir(a, p)
            drock = float(terr.inside_length(zero, u[None, :], 400.0,
                                             starts_inside=True)[0])
            for f in DFRACS:
                cid += 1
                D = f * drock
                centre = D * u
                cell = {"config_id": int(cid), "alpha_deg": float(a),
                        "phi_deg": float(p), "d_frac": float(f),
                        "D_m": float(D), "D_rock_m": drock,
                        "centre_m": centre.tolist(),
                        "azimuth_free": bool(a == 0.0), "voids": {}}
                for L in LS:
                    box = BoxVoid(centre, L, yaw_deg=61.0)
                    above, below, info = cover_check(box, terr, tun)
                    cell["voids"][f"{L:g}"] = {
                        "L_m": float(L), "cover_above_m": float(above),
                        "cover_below_m": (float(below)
                                          if np.isfinite(below) else None),
                        "dropped": bool(above < 1.0 or below < 1.0),
                        "drop_reason": (
                            None if (above >= 1.0 and below >= 1.0) else
                            ("surface cover %.2f m < 1 m" % above
                             if above < 1.0 else
                             "tunnel cover %.2f m < 1 m" % below))}
                cells.append(cell)
    if verbose:
        nd = sum(1 for c in cells for v in c["voids"].values() if v["dropped"])
        print(f"configs: {len(cells)} (alpha,phi,D) cells, "
              f"{len(cells) * len(LS)} void slots, {nd} dropped by the "
              f">= 1 m cover rule", flush=True)
    return cells


def stage_build(args):
    from surrogate.geometry import BoxVoid
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    st, S, K, M, opac, ki, mi = load_core()
    r0 = r0_map(st, S, K, M, opac)
    th, ph = st.theta_phi(st.cx, st.cy)
    np.savez_compressed(os.path.join(OUT, "r0.npz"), r0=r0, X=opac.X,
                        theta_deg=np.degrees(th), edges=st.edges)
    print("r0 sum %.4f Hz, X %.1f-%.1f m.w.e., kernels K %.2f deg M %.2f deg"
          % (r0.sum(), opac.X.min(), opac.X.max(), ki["sigma_deg_2d"],
             mi["sigma_deg_2d"]), flush=True)

    cells = config_table()
    from surrogate.model import void_template
    from surrogate.geometry import load_meshes
    terr, _ = load_meshes()
    mus, keep = {}, []
    n = st.n
    jc = n // 2
    for cell in cells:
        for tag, v in cell["voids"].items():
            if v["dropped"]:
                continue
            box = BoxVoid(np.asarray(cell["centre_m"]), v["L_m"], yaw_deg=61.0)
            tpl = void_template(st, box, S, K, opac, n_ang=4, msc=M)
            mus[f"{cell['config_id']}_{tag}"] = tpl["mu_hz"].astype(np.float32)
            jx, jy = st.window(tpl["direction_tan"][0],
                               tpl["direction_tan"][1], 0)
            jx, jy = jx.start, jy.start
            rng = tpl["x_range"]
            x_c = float(opac.X[jx, jy])
            dx_c = float(tpl["dx_eff_mwe"][jx - tpl["window"][0].start,
                                           jy - tpl["window"][1].start])
            rad = int(tpl["radius_bins"])
            # the template is exact in every bin of the analysis grid; a
            # footprint that spills beyond tan(theta) = 1 is outside the
            # station's acceptance (a physical loss, validated on a 57x57 grid
            # to <= 5 % of the template in the worst cells)
            clipped = bool(jx - rad < 0 or jx + rad > n - 1 or
                           jy - rad < 0 or jy + rad > n - 1)
            v.update({"x_centre_mwe": x_c, "dx_eff_mwe": dx_c,
                      "x_minus_dx_mwe": x_c - dx_c,
                      "x_range": rng, "bin": [int(jx), int(jy)],
                      "tan": [float(x) for x in tpl["direction_tan"]],
                      "angular_radius_deg": float(tpl["angular_radius_deg"]),
                      "radius_bins": rad, "grid_edge_touched": clipped,
                      "footprint_clipped": clipped,
                      "mu_sum_hz": float(tpl["mu_hz"].sum()),
                      "mu_peak_hz": float(tpl["mu_hz"].max())})
            v["badges"] = badges(v, S, cell, rng, clipped)
            keep.append(f"{cell['config_id']}_{tag}")
    np.savez_compressed(os.path.join(OUT, "templates.npz"),
                        **{k: mus[k] for k in keep})
    meta = {"station": st.as_dict(), "r0_sum_hz": float(r0.sum()),
            "S_fit": S_FIT, "S_valid_mwe": list(S.valid_range),
            "kernels": {"K_sigma_deg": ki["sigma_deg_2d"],
                        "M_sigma_deg": mi["sigma_deg_2d"]},
            "grid": {"alphas": list(ALPHAS), "phis": list(PHIS),
                     "dfracs": list(DFRACS), "Ls": list(LS)},
            "configs": cells, "n_templates": len(keep),
            "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "configs.json"), "w") as f:
        json.dump(meta, f, indent=1, default=float)
        f.write("\n")
    print("wrote %d templates in %.1f s" % (len(keep), time.time() - t0),
          flush=True)
    record("E03_atlas_build",
           {"command": "uv run python tools/analysis/e03_atlas.py --stage build",
            "grid": meta["grid"], "S_fit": S_FIT,
            "null_model": "surrogate r0 = K(M(Phi A S(X))), S v2",
            "cover_rule": ">= 1 m rock to the surface and to the tunnel"},
           {"n_cells": len(cells), "n_templates": len(keep),
            "n_dropped": sum(1 for c in cells for v in c["voids"].values()
                             if v["dropped"]),
            "n_badged_x": sum(1 for c in cells for v in c["voids"].values()
                              if v.get("badges") and
                              v["badges"]["s_range"] != "in-range"),
            "r0_sum_hz": float(r0.sum()),
            "r0_measured_fullacc_hz": 0.4198,
            "seconds": meta["seconds"]},
           "E03 atlas geometry, cover filter, surrogate null r0 and void "
           "templates (no Geant4)")
    return 0


def badges(v, S, cell, rng, clipped):
    """Validity badges of one template (E03 Amendment A, S(X) v2 range)."""
    lo, hi = S.valid_range
    x, xd = v["x_centre_mwe"], v["x_centre_mwe"] - v["dx_eff_mwe"]
    if xd < lo and x > hi:
        s_rng = "x-lo-and-hi"
    elif xd < lo:
        s_rng = "x-minus-dx-below"
    elif x > hi:
        s_rng = "x-above"
    else:
        s_rng = "in-range"
    return {"s_range": s_rng,
            "s_outside_fraction": float(rng["outside_fraction"]),
            "msc_kernel": ("edge (null sampled <= 40 deg)"
                           if cell["alpha_deg"] >= 40.0 else "ok"),
            "footprint_clipped": bool(clipped)}


# ------------------------------------------------------------------- Q1
def _scan_bp(b, ens, mask, param=True):
    """The E04 (b') scan: parametric + GP columns, truncated-covariance
    diagonal.  ``param=False`` is the Poisson-only ("none") variant, where
    E04 also carries neither the columns nor the residual variance."""
    if param:
        names, cols, sig = ens.linear_columns(b, with_gp=True)
        _, U = rd.profile_columns(b, names, cols, sig)
        resid = (b ** 2) * ens.residual_var()
    else:
        names, U, resid = [], np.zeros((np.asarray(b).size, 0)), None
    return rd.LinearScan(b, U, var_extra=resid, mask=mask), names


def fisher_z_batch(r0, frac, Tmaps, sigma, sigma_norm=None, a=1.0):
    """Vectorised E02 ``fisher_z`` over (config, L) maps.

    ``frac[c, l, :]`` is the relative void template dr/r0; the signal is
    ``a * frac * b`` with ``b = r0 * T``.  Returns Z for every (config, L).
    """
    if sigma_norm is None:
        sigma_norm = sigma
    r0f = np.asarray(r0, float).ravel()
    f = np.asarray(frac, float).reshape(-1, r0f.size)
    keep = r0f > 0
    r0k = r0f[keep]
    f = f[:, keep]
    out = np.zeros((f.shape[0], len(Tmaps)))
    for j, T in enumerate(Tmaps):
        b = r0k * T
        s = a * f * T * r0k[None, :]
        d = b + (sigma * b) ** 2
        q = np.sum(s * s / d[None, :], axis=1)
        if sigma_norm > 0:
            ib = float(np.sum(b * b / d))
            isb = np.sum(s * b[None, :] / d[None, :], axis=1)
            q = q - sigma_norm ** 2 * isb ** 2 / (1.0 + sigma_norm ** 2 * ib)
        out[:, j] = np.sqrt(np.maximum(q, 0.0))
    return out


def stage_q1(args):
    st, S, K, M, opac, ki, mi = load_core()
    d = np.load(os.path.join(OUT, "r0.npz"))
    r0 = d["r0"]
    meta = json.load(open(os.path.join(OUT, "configs.json")))
    cells = meta["configs"]
    tplz = np.load(os.path.join(OUT, "templates.npz"))
    ids, frac, Lvals = [], [], []
    for cell in cells:
        for tag, v in sorted(cell["voids"].items(), key=lambda kv: float(kv[0])):
            if v["dropped"]:
                continue
            ids.append(cell["config_id"])
            Lvals.append(float(tag))
            frac.append(tplz[f"{cell['config_id']}_{tag}"])
    ids = np.array(ids, int)
    Lvals = np.array(Lvals, float)
    frac = np.asarray(frac, float) / np.where(r0 > 0, r0, np.inf)[None, :]
    frac = np.nan_to_num(frac)
    ncfg = len(cells)
    logT = np.exp(np.linspace(math.log(0.25 * DAY), math.log(3652.0 * DAY), 16))
    print("q1: %d (config,L) templates, %d T points" % (len(ids), len(logT)),
          flush=True)
    out = {"T_s": logT, "config_id": ids, "L_m": Lvals,
           "frac_sum": frac.sum(axis=1)}

    # --- (b') targeted channel, headline + poisson-only ---
    geom = sm.StationGeometry(sm.TanGrid(),
                              cache=os.path.join(ROOT, SYS_DIR, "station_E02.npz"))
    for scn in ("none", HEADLINE):
        p = _scenario_params(scn)
        ens = sm.SystematicsEnsemble(grid=geom.grid, geometry=geom,
                                     ell=p["ell"], delta=p["delta"],
                                     tower_cache=os.path.join(ROOT, SYS_DIR),
                                     common_path=os.path.join(
                                         ROOT, SYS_DIR, "common.npz"))
        Z = np.zeros((len(ids), len(logT)))
        Za = np.zeros((len(ids), len(logT)))
        for j, T in enumerate(logT):
            b = r0 * T
            scan, _ = _scan_bp(b, ens, rd.use_mask(b, MASK_MIN_COUNTS),
                               param=p["param"])
            for i in range(len(ids)):
                s = frac[i] * b
                Z[i, j] = scan.zA(s)
                Za[i, j] = scan.zA(A_SCALE * s)
        out[f"Z_bp_{scn}"] = Z
        out[f"Z_bp_{scn}_a1107"] = Za
        print("  q1 %s done (median Z(30 d) %.2f)" % (scn, np.median(Z[:, 9])),
              flush=True)
        del ens

    # --- flat sigma_sys reference sweep (E02 convention) ---
    fr = frac.reshape(-1, r0.size)
    for lab, sig in FLAT_SIGMAS:
        out[f"Z_flat_{lab}"] = fisher_z_batch(r0, fr, logT, sig)
        out[f"Z_flat_{lab}_a1107"] = fisher_z_batch(r0, fr, logT, sig,
                                                    a=A_SCALE)
        print("  q1 flat %s done" % lab, flush=True)
    np.savez_compressed(os.path.join(OUT, "q1.npz"), **out)

    # T_det summary written by the report stage; keep a JSON quick look here
    t3 = _t_det(out[f"Z_bp_{HEADLINE}"], logT, 3.0)
    print("  q1 (b') 3-sigma T_det: median log10(d) %.2f, nr %d/%d"
          % (np.median(np.log10(t3[np.isfinite(t3)] / DAY))
             if np.any(np.isfinite(t3)) else np.nan,
             int(np.sum(~np.isfinite(t3))), len(t3)), flush=True)
    record("E03_atlas_q1",
           {"command": "uv run python tools/analysis/e03_atlas.py --stage q1",
            "channel": "Q1 targeted, Asimov median Z with the E04 (b') variance",
            "T_grid_s": [float(x) for x in logT]},
           {"n_config_L": int(len(ids)),
            "Z_30d_median_bp_d1l3": float(np.median(
                out[f"Z_bp_{HEADLINE}"][:, 9])),
            "fraction_3sigma_by_90d": float(np.mean(
                out[f"Z_bp_{HEADLINE}"][:, 11] >= 3.0)),
            "seconds": None},
           "E03 atlas Q1 targeted channel on the surrogate null (no Geant4)")
    return 0


def _t_det(Z, T, level):
    out = np.full(Z.shape[0], np.nan)
    for i, z in enumerate(Z):
        t = vd.t_det_from_curve(T, z, level)
        if t is not None:
            out[i] = t
    return out


def _scenario_params(name):
    if name == "none":
        return dict(delta=0.0, ell=1.0, het=False, lidar=False, param=False)
    if name == "smooth":
        return dict(delta=0.0, ell=1.0, het=False, lidar=True, param=True)
    d = int(name[1:name.index("l")]) / 100.0
    ell = float(name[name.index("l") + 1:])
    return dict(delta=d, ell=ell, het=True, lidar=True, param=True)


# ------------------------------------------------------------- null toys
def _draw(ens, p, rng, b):
    return ens.draw(rng, b, use_het=p["het"], use_lidar=p["lidar"],
                    with_pose=p["param"], with_dipole=p["param"],
                    with_spectral=p["param"], with_density=p["param"],
                    with_norm=p["param"])[0]


def _threshold_boot(cal, p, n_boot, seed_parts):
    """Bootstrap interval of the blind threshold estimator (review r1 #2).

    ``blind_summary`` fits the peaks-over-threshold tail on the *calibration*
    half of the null toys (and falls back to the empirical 1 - p quantile when
    the tail fit is invalid).  Resampling that half with replacement and
    re-running the same estimator gives the sampling interval of the quoted
    threshold; the percentile (1 sigma / 90 %) interval is returned.
    """
    rng = np.random.default_rng(_route("thrboot", *seed_parts))
    cal = np.asarray(cal, float)
    n = cal.size
    thr = np.empty(n_boot)
    tf_ok = 0
    for b in range(n_boot):
        xb = cal[rng.integers(0, n, n)]
        tf = vd.tail_threshold(xb, p)
        if tf.get("valid"):
            tf_ok += 1
            thr[b] = tf["threshold_tail"]
        else:
            thr[b] = vd.threshold_for_power(xb, p)
    lo68, hi68 = np.percentile(thr, [15.865, 84.135])
    lo90, hi90 = np.percentile(thr, [5.0, 95.0])
    return {"lo68": float(lo68), "hi68": float(hi68),
            "lo90": float(lo90), "hi90": float(hi90),
            "n_boot": int(n_boot),
            "frac_tail_valid": float(tf_ok / n_boot)}


def _null_chunk(job):
    """Null max-Z sample for one (row family, scenario label, T)."""
    st, S, K, M, opac, ki, mi = load_core()
    d = np.load(os.path.join(OUT, "r0.npz"))
    r0 = d["r0"]
    kind, label, T, n_toys, nmap = job
    b = null_expected(nmap) * T
    mask = rd.use_mask(b, MASK_MIN_COUNTS)
    geom = sm.StationGeometry(sm.TanGrid(),
                              cache=os.path.join(ROOT, SYS_DIR, "station_E02.npz"))
    if kind == "bp":
        p = _scenario_params(label)
        ens = sm.SystematicsEnsemble(grid=geom.grid, geometry=geom,
                                     ell=p["ell"], delta=p["delta"],
                                     tower_cache=os.path.join(ROOT, SYS_DIR),
                                     common_path=os.path.join(ROOT, SYS_DIR,
                                                              "common.npz"))
        scan, names = _scan_bp(b, ens, mask, param=p["param"])
        rng = np.random.default_rng(_route("null", label, int(T)))
        z = np.empty(n_toys, dtype=np.float32)
        for i in range(n_toys):
            e = _draw(ens, p, rng, b)
            z[i] = scan.stat(rng.poisson(np.clip(e, 0.0, None)))
        rank = len(names)
    else:
        sig = FLAT_SIG[str(label)]
        scan = rd.FlatScan(b, mask=mask, sigma_sys=sig, sigma_norm=sig)
        rng = np.random.default_rng(_route("nullflat", label, int(T)))
        z = np.empty(n_toys, dtype=np.float32)
        for i in range(n_toys):
            z[i] = scan.stat(rng.poisson(np.clip(b, 0.0, None)))
        rank = 0
    summ = rd.blind_summary(z, T)
    half = len(z) // 2
    boot = _threshold_boot(z[:half], rd.P_DETECT, 400,
                           ("null", label, int(T), nmap))
    return {"kind": kind, "label": str(label), "nullmap": str(nmap),
            "T_s": float(T),
            "n_toys": int(n_toys), "rank": int(rank),
            "threshold": summ["threshold"],
            "threshold_empirical": summ["threshold_empirical"],
            "threshold_ci68": [boot["lo68"], boot["hi68"]],
            "threshold_ci90": [boot["lo90"], boot["hi90"]],
            "n_boot": boot["n_boot"],
            "frac_boot_tail_valid": boot["frac_tail_valid"],
            "n_cal": int(half),
            "n_tail": int(summ["tail_fit"].get("n_tail", 0) or 0),
            "tail_valid": bool(summ["tail_fit"].get("valid")),
            "tail_ks": summ["tail_fit"].get("ks_tail"),
            "ks_p": summ["ks_two_sample"], "calibrated": summ["calibrated"],
            "null_median": summ["null_median"], "null_p90": summ["null_p90"],
            "null_max": summ["null_max"]}


def stage_nulls(args):
    import multiprocessing as mp
    hi = getattr(args, "null_set", "main") == "hi"
    n_hi = int(getattr(args, "null_n", 20000))
    if hi:
        # representative subset at N >= 2e4 toys (review r1 major): the
        # headline scenario (surrogate and measured null), the scenarios run
        # on the representative subset, and the flat-sigma rows -- i.e. every
        # threshold that is quoted in the results -- at every Q2 exposure.
        jobs = [("bp", HEADLINE, T, n_hi, "sur") for T in T_Q2]
        jobs += [("bp", HEADLINE, T, n_hi, "meas") for T in T_Q2]
        for scn in ("none", "smooth", "d1l1", "d3l3"):
            jobs += [("bp", scn, T, n_hi, "sur") for T in T_Q2]
        for lab, _ in FLAT_SIGMAS:
            jobs += [("flat", lab, T, n_hi, "sur") for T in T_Q2]
    else:
        jobs = []
        for scn in SCENARIOS:
            for T in T_Q2:
                jobs.append(("bp", scn, T, N_NULL, "sur"))
        for T in T_Q2:                       # E04 null-map cross-check
            jobs.append(("bp", HEADLINE, T, N_NULL, "meas"))
        for lab, sig in FLAT_SIGMAS:
            for T in T_Q2:
                jobs.append(("flat", lab, T, N_NULL_FLAT, "sur"))
    print("nulls%s: %d jobs, n_proc %d"
          % ("_hi" if hi else "", len(jobs), args.procs), flush=True)
    t0 = time.time()
    with mp.Pool(args.procs) as pool:
        rows = []
        for k, r in enumerate(pool.imap_unordered(_null_chunk, jobs, 1)):
            rows.append(r)
            print("  [%2d/%2d] %-7s %-4s T=%.3g d thr %.2f [%.2f-%.2f] cal %d"
                  % (k + 1, len(jobs), r["label"], r["nullmap"],
                     r["T_s"] / DAY, r["threshold"],
                     r["threshold_ci68"][0], r["threshold_ci68"][1],
                     r["calibrated"]), flush=True)
    name = "nulls_hi.json" if hi else "nulls.json"
    with open(os.path.join(OUT, name), "w") as f:
        json.dump({"rows": rows,
                   "n_toys": n_hi if hi else N_NULL,
                   "n_toys_flat": n_hi if hi else N_NULL_FLAT,
                   "n_boot": 400,
                   "seconds": round(time.time() - t0, 1)}, f, indent=1)
        f.write("\n")
    bad = [r for r in rows if not r["calibrated"]]
    print("nulls done %.0f s, %d/%d rows fail the KS gate"
          % (time.time() - t0, len(bad), len(rows)), flush=True)
    if hi:
        mainT = [r for r in rows if r["T_s"] in T_MAIN]
        record("E03_atlas_nulls_hi",
               {"command": "uv run python tools/analysis/e03_atlas.py "
                           "--stage nulls --null-set hi --null-n %d" % n_hi,
                "null": "surrogate r0 * T (and the E02 measured null for the "
                        "headline), E04 systematics ensembles",
                "toys": "%d per row (the estimator uses the calibration "
                        "half, %d toys, so the tail fit has ~%d exceedances)"
                        % (n_hi, n_hi // 2, int(0.02 * n_hi // 2)),
                "intervals": "percentile bootstrap (400 resamples of the "
                             "calibration half, same POT estimator): 68 % "
                             "and 90 %",
                "threshold": "global 3 sigma (p = 0.00135), KS-gated"},
               {"n_rows": len(rows), "n_toys": n_hi,
                "n_fail_ks": len(bad),
                "thresholds": {f"{r['label']}/{r['nullmap']}@"
                               f"{r['T_s'] / DAY:.0f}d": {
                    "thr": r["threshold"],
                    "ci68": r["threshold_ci68"],
                    "ci90": r["threshold_ci90"],
                    "n_tail": r["n_tail"]}
                    for r in mainT if r["kind"] == "bp"},
                "n_tail_min": min(int(r["n_tail"]) for r in rows)},
               "E03 atlas high-N blind thresholds with bootstrap intervals "
               "(representative subset, no Geant4)")
    else:
        record("E03_atlas_nulls",
               {"command": "uv run python tools/analysis/e03_atlas.py "
                           "--stage nulls",
                "null": "surrogate r0 * T, E04 systematics ensembles",
                "threshold": "global 3 sigma (p = 0.00135), KS-gated (E04 "
                             "rule)"},
               {"n_rows": len(rows), "n_fail_ks": len(bad),
                "thresholds": {f"{r['label']}@{r['T_s'] / DAY:.0f}d":
                               r["threshold"] for r in rows
                               if r["kind"] == "bp" and r["T_s"] in T_MAIN},
                "notes": "threshold intervals are in nulls_hi.json"},
               "E03 atlas blind-detection null thresholds (toys, no Geant4)")
    return 0


def load_nulls():
    """All null rows, with the high-N representative subset overlaid."""
    rows = list(json.load(open(os.path.join(OUT, "nulls.json")))["rows"])
    p_hi = os.path.join(OUT, "nulls_hi.json")
    if os.path.exists(p_hi):
        idx = {(r["kind"], r["label"], _tk(r["T_s"]),
                r.get("nullmap", "sur")): i for i, r in enumerate(rows)}
        for r in json.load(open(p_hi))["rows"]:
            k = (r["kind"], r["label"], _tk(r["T_s"]),
                 r.get("nullmap", "sur"))
            if k in idx:
                rows[idx[k]] = r
            else:
                rows.append(r)
    return rows


# --------------------------------------------------------------- Q2 toys
def _q2_chunk(job):
    """Signal power for a chunk of (config, L) at one (scenario, T)."""
    st, S, K, M, opac, ki, mi = load_core()
    d = np.load(os.path.join(OUT, "r0.npz"))
    r0 = d["r0"]
    kind, label, T, keys, n_toys, thr, want_z, nmap = job
    b = null_expected(nmap) * T
    mask = rd.use_mask(b, MASK_MIN_COUNTS)
    tplz = np.load(os.path.join(OUT, "templates.npz"))
    # signal counts = (fractional template dr/r0) x the *blind* expectation b,
    # i.e. the signal follows the map the scan is tested against (E04's
    # convention).  For the surrogate map this is exactly mu x T.
    fr = np.stack([tplz[k].astype(float) / np.where(r0 > 0, r0, np.inf)
                   for k in keys])
    s_maps = np.nan_to_num(fr) * b                          # (n, nbin)
    geom = sm.StationGeometry(sm.TanGrid(),
                              cache=os.path.join(ROOT, SYS_DIR, "station_E02.npz"))
    if kind == "bp":
        p = _scenario_params(label)
        ens = sm.SystematicsEnsemble(grid=geom.grid, geometry=geom,
                                     ell=p["ell"], delta=p["delta"],
                                     tower_cache=os.path.join(ROOT, SYS_DIR),
                                     common_path=os.path.join(ROOT, SYS_DIR,
                                                              "common.npz"))
        scan, _ = _scan_bp(b, ens, mask, param=p["param"])
        rng = np.random.default_rng(_route("sig", label, int(T), keys[0]))
        hits = np.zeros(len(keys))
        for i in range(n_toys):
            e = _draw(ens, p, rng, b)
            n0 = rng.poisson(np.clip(e, 0.0, None))
            for j in range(len(keys)):
                ns = rng.poisson(np.clip(s_maps[j], 0.0, None))
                hits[j] += scan.stat(n0 + ns) >= thr
    else:
        sig = FLAT_SIG[str(label)]
        scan = rd.FlatScan(b, mask=mask, sigma_sys=sig, sigma_norm=sig)
        rng = np.random.default_rng(_route("sigflat", label, int(T), keys[0]))
        hits = np.zeros(len(keys))
        for i in range(n_toys):
            n0 = rng.poisson(np.clip(b, 0.0, None))
            for j in range(len(keys)):
                ns = rng.poisson(np.clip(s_maps[j], 0.0, None))
                hits[j] += scan.stat(n0 + ns) >= thr
    out = {"kind": kind, "label": str(label), "nullmap": str(nmap),
           "T_s": float(T),
           "keys": list(keys), "power": (hits / n_toys).tolist(),
           "n_toys": int(n_toys), "threshold": float(thr)}
    if want_z:
        # analytic lower bound: Gaussian Phi(Z_top - thr) at the true position
        ztop = []
        for j in range(len(keys)):
            ztop.append(_z_top(scan, s_maps[j]))
        out["z_top"] = ztop
        out["power_analytic"] = [_phi(z - thr) for z in ztop]
    return out


def _z_top(scan, s):
    """Max over radii of the top-hat Z at the *true* position (analytic)."""
    s = np.asarray(s, float).ravel()
    shape = scan.shape
    if isinstance(scan, rd.LinearScan):
        u = scan._u(s).reshape(shape)
        best = -np.inf
        for rr, (q, gs, den, valid) in zip(scan.radii, scan.terms):
            num = vd._window_sum(u, rr)
            z = np.where(valid & (den > 0),
                         num / np.sqrt(np.maximum(den, 1e-30)), -np.inf)
            if np.any(np.isfinite(z)):
                best = max(best, float(np.max(z)))
        return best
    best = -np.inf
    for rr, (B, B2, V) in zip(scan.radii, scan._terms):
        num = vd._window_sum(s.reshape(shape), rr)
        var = (B + scan.sigma_sys ** 2 * B2 + scan.sigma_norm ** 2 * B * B)
        if V is not None:
            var = var + V
        valid = vd._border_mask(shape, rr) & (var > 0)
        z = np.where(valid, num / np.sqrt(np.maximum(var, 1e-30)), -np.inf)
        if np.any(np.isfinite(z)):
            best = max(best, float(np.max(z)))
    return best


def _phi(x):
    return 0.5 * math.erfc(-x / math.sqrt(2.0))


def _subset_cells(cells):
    """Representative subset for the non-headline scenarios (stated).

    phi = 180 deg (the cross-slope side of the E03 anchor, 194 deg, and the
    nearest atlas azimuth) at D = 0.5 for every alpha, plus alpha = 30 deg at
    every azimuth and every D.  30 of the 123 (alpha, phi, D) cells; every
    azimuth and every D appears, and the alpha range is complete at D = 0.5.
    """
    out = []
    for c in cells:
        a, p, f = c["alpha_deg"], c["phi_deg"], c["d_frac"]
        if c.get("crosscheck"):
            out.append(c["config_id"])          # the E02 geometry anchor
            continue
        if f == 0.5 and (p == 180.0 or a == 0.0):
            out.append(c["config_id"])
        elif a == 30.0:
            out.append(c["config_id"])
    return sorted(set(out))


def stage_q2(args):
    import multiprocessing as mp
    meta = json.load(open(os.path.join(OUT, "configs.json")))
    cells = {c["config_id"]: c for c in meta["configs"]}
    nulls = load_nulls()
    nlook = {(r["kind"], r["label"], _tk(r["T_s"])): r for r in nulls
             if r.get("nullmap", "sur") == "sur"}
    jobs = []
    subset = _subset_cells(meta["configs"])
    print("q2: subset (%d cells): %s" % (len(subset), subset), flush=True)

    def keys_for(cid):
        c = cells[cid]
        return [f"{cid}_{L:g}" for L in LS
                if not c["voids"][f"{L:g}"]["dropped"]]

    # headline scenario: every configuration
    for T in T_Q2:
        r = nlook[("bp", HEADLINE, _tk(T))]
        if not r["calibrated"]:
            continue
        allk = [keys_for(cid) for cid in sorted(cells)]
        flat = [k for ks in allk for k in ks]
        chunk = int(args.chunk)
        for i in range(0, len(flat), chunk):
            jobs.append(("bp", HEADLINE, T, flat[i:i + chunk], N_SIG,
                         r["threshold"], True, "sur"))
    # measured-null variant (the E04 projection): headline scenario, subset
    for T in T_Q2:
        rr = [x for x in nulls if x["kind"] == "bp" and x["label"] == HEADLINE
              and x["nullmap"] == "meas" and abs(x["T_s"] - T) < 1.0]
        if not rr or not rr[0]["calibrated"]:
            continue
        ks = [k for cid in subset for k in keys_for(cid)]
        jobs.append(("bp", HEADLINE, T, ks, N_SIG, rr[0]["threshold"], True,
                     "meas"))
    # remaining scenarios: the stated subset
    for scn in SCENARIOS:
        if scn == HEADLINE:
            continue
        for T in T_Q2:
            r = nlook[("bp", scn, _tk(T))]
            if not r["calibrated"]:
                continue
            ks = [k for cid in subset for k in keys_for(cid)]
            jobs.append(("bp", scn, T, ks, N_SIG, r["threshold"],
                         scn in ("d1l1", "d3l3", "none", "smooth"), "sur"))
    # flat rows on every configuration
    for lab, sig in FLAT_SIGMAS:
        for T in T_Q2:
            r = nlook[("flat", lab, _tk(T))]
            if not r["calibrated"]:
                continue
            allk = [k for cid in sorted(cells) for k in keys_for(cid)]
            chunk = int(args.chunk)
            for i in range(0, len(allk), chunk):
                jobs.append(("flat", lab, T, allk[i:i + chunk], N_SIG_FLAT,
                             r["threshold"], lab in ("1", "0"), "sur"))
    print("q2: %d jobs, n_proc %d" % (len(jobs), args.procs), flush=True)
    t0 = time.time()
    rows = []
    with mp.Pool(args.procs) as pool:
        for k, r in enumerate(pool.imap_unordered(_q2_chunk, jobs, 1)):
            rows.append(r)
            if k % 10 == 0:
                print("  [%3d/%3d] %.0f s" % (k + 1, len(jobs),
                                              time.time() - t0), flush=True)
    with open(os.path.join(OUT, "q2.json"), "w") as f:
        json.dump({"rows": rows, "n_sig": N_SIG, "n_sig_flat": N_SIG_FLAT,
                   "T_s": [float(t) for t in T_Q2], "headline": HEADLINE,
                   "subset_config_ids": subset,
                   "seconds": round(time.time() - t0, 1)}, f, indent=1)
        f.write("\n")
    print("q2 done %.0f s" % (time.time() - t0), flush=True)
    record("E03_atlas_q2",
           {"command": "uv run python tools/analysis/e03_atlas.py --stage q2",
            "method": "E04 (b') blind scan, top-hat radii 1/2/4/8 bins",
            "headline": HEADLINE, "subset_config_ids": subset,
            "T_s": [float(t) for t in T_Q2]},
           {"n_jobs": len(jobs), "n_sig": N_SIG, "n_sig_flat": N_SIG_FLAT,
            "seconds": round(time.time() - t0, 1)},
           "E03 atlas Q2 blind-detection power (toys on the surrogate null)")
    return 0


# ------------------------------------------------------------------- Q3
def stage_q3(args):
    """Angular CRLB and the along-line-of-sight ambiguity."""
    from surrogate.geometry import BoxVoid
    st, S, K, M, opac, ki, mi = load_core()
    d = np.load(os.path.join(OUT, "r0.npz"))
    r0 = d["r0"]
    meta = json.load(open(os.path.join(OUT, "configs.json")))
    from surrogate.model import void_template
    geom = sm.StationGeometry(sm.TanGrid(),
                              cache=os.path.join(ROOT, SYS_DIR, "station_E02.npz"))
    p = _scenario_params(HEADLINE)
    ens = sm.SystematicsEnsemble(grid=geom.grid, geometry=geom, ell=p["ell"],
                                 delta=p["delta"],
                                 tower_cache=os.path.join(ROOT, SYS_DIR),
                                 common_path=os.path.join(ROOT, SYS_DIR,
                                                          "common.npz"))
    T = 90.0 * DAY
    b = r0 * T
    scan, _ = _scan_bp(b, ens, rd.use_mask(b, MASK_MIN_COUNTS))
    dt = st.edges[1] - st.edges[0]
    rows = []
    t0 = time.time()
    for cell in meta["configs"]:
        D = cell["D_m"]
        a, ph = cell["alpha_deg"], cell["phi_deg"]
        u = udir(a, ph)
        for L in Q3_LS:
            v = cell["voids"].get(f"{L:g}")
            if v is None or v["dropped"]:
                continue
            s0 = void_template(st, BoxVoid(np.asarray(cell["centre_m"]), L,
                                           yaw_deg=61.0), S, K, opac,
                               n_ang=4, msc=M)["mu_hz"] * T
            # numerical d s / d(tx, ty) at fixed range: rotate the direction by
            # one bin in the detector frame and re-trace the box
            tx0, ty0 = st.local_slopes(cell["centre_m"])
            der = []
            for k in (0, 1):
                dvec = np.zeros(2)
                dvec[k] = dt
                dirs = st.world_dirs(np.array([tx0 + dvec[0]]),
                                     np.array([ty0 + dvec[1]]))[0]
                sp = void_template(st, BoxVoid(D * dirs, L, yaw_deg=61.0),
                                   S, K, opac, n_ang=4, msc=M)["mu_hz"] * T
                der.append((sp - s0) / dt)
            uu = [scan._u(np.asarray(x, float).ravel()) for x in der]
            F = np.array([[float(np.ravel(der[i]) @ uu[j]) for j in range(2)]
                          for i in range(2)])
            try:
                C = np.linalg.inv(F)
            except np.linalg.LinAlgError:
                C = np.full((2, 2), np.nan)
            s_tan = math.sqrt(max(abs(C[0, 0]) + abs(C[1, 1]), 0.0) / 2.0)
            cos2 = math.cos(math.radians(a)) ** 2
            rows.append({"config_id": cell["config_id"], "alpha_deg": a,
                         "phi_deg": ph, "d_frac": cell["d_frac"], "D_m": D,
                         "L_m": L, "T_s": T,
                         "sigma_tan": s_tan,
                         "sigma_deg": math.degrees(s_tan * cos2),
                         "fisher": F.tolist(),
                         "zA": float(scan.zA(s0))})
    # along-line-of-sight ambiguity at D = 0.5 (L = 1 and 2 m)
    los = []
    for cell in meta["configs"]:
        if cell["d_frac"] != 0.5:
            continue
        a, ph = cell["alpha_deg"], cell["phi_deg"]
        u = udir(a, ph)
        drock = cell["D_rock_m"]
        dgrid = np.linspace(0.15, 0.95, 17) * drock
        for L in Q3_LS_LOS:
            if f"{L:g}" not in cell["voids"]:
                continue
            z = []
            for Dp in dgrid:
                sp = void_template(st, BoxVoid(Dp * u, L, yaw_deg=61.0), S, K,
                                   opac, n_ang=4, msc=M)["mu_hz"] * T
                z.append(float(scan.zA(sp)))
            z = np.array(z)
            i0 = int(np.argmin(np.abs(dgrid - cell["D_m"])))
            ok = z >= z[i0] - 1.0
            los.append({"config_id": cell["config_id"], "alpha_deg": a,
                        "phi_deg": ph, "L_m": L, "T_s": T,
                        "D_m": float(cell["D_m"]),
                        "D_grid_m": dgrid.tolist(), "z": z.tolist(),
                        "z_ref": float(z[i0]),
                        "D_lo_m": float(dgrid[ok].min()) if ok.any() else None,
                        "D_hi_m": float(dgrid[ok].max()) if ok.any() else None})
    np.savez_compressed(os.path.join(OUT, "q3.npz"),
                        ang=np.array(json.dumps(rows)),
                        los=np.array(json.dumps(los)))
    print("q3: %d angular rows, %d LOS rows, %.0f s"
          % (len(rows), len(los), time.time() - t0), flush=True)
    record("E03_atlas_q3",
           {"command": "uv run python tools/analysis/e03_atlas.py --stage q3",
            "angular": "2-parameter CRLB of a template position fit, "
                       "(b') variance, T = 90 d",
            "los": "range of D with Z_A(D) >= Z_A(D_ref) - 1 along the "
                   "same (alpha, phi)"},
           {"n_angular": len(rows), "n_los": len(los),
            "sigma_deg_median": float(np.nanmedian([r["sigma_deg"]
                                                    for r in rows])),
            "n_angular_nan_sigma": int(sum(
                not np.isfinite(r["sigma_deg"]) for r in rows))},
           "E03 atlas Q3 localisation metrics (surrogate, no Geant4)")
    return 0


# ---------------------------------------------------------------- report
def _jsonable(o):
    """Replace NaN/inf (invalid JSON) with null, recursively (review r1 #4)."""
    if isinstance(o, np.generic):
        o = o.item()
    if isinstance(o, float):
        return o if math.isfinite(o) else None
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    return o


def record(run_id, params, metrics, notes):
    """Idempotent, lock-protected append of one run record."""
    rec = {"run_id": run_id, "exp_id": "E03",
           "timestamp": dt.datetime.now(dt.timezone.utc).isoformat(
               timespec="seconds"),
           "kind": "analysis (no particle transport)",
           "hardware": {"host": socket.gethostname(),
                        "threads": int(os.environ.get("E03_THREADS", "8"))},
           "params": params, "metrics": metrics, "status": "ok",
           "artifacts": {"dir": "runs/E03_atlas"},
           "notes": notes}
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
            f.write(json.dumps(_jsonable(rec), allow_nan=False) + "\n")
            f.flush()
        finally:
            fcntl.flock(f, fcntl.LOCK_UN)


def _l_min(vals, Ls, level):
    """Smallest L with ``vals >= level`` (log-L interpolation) + bracket."""
    v = np.asarray(vals, float)
    L = np.asarray(Ls, float)
    ok = np.isfinite(v) & (v >= level)
    if not np.any(ok):
        return np.nan, np.nan
    i = int(np.argmax(ok))
    if i == 0:
        return float(L[0]), np.nan
    y0, y1 = v[i - 1], v[i]
    if not np.isfinite(y0) or y1 == y0:
        return float(L[i]), np.nan
    x0, x1 = math.log(L[i - 1]), math.log(L[i])
    x = x0 + (level - y0) * (x1 - x0) / (y1 - y0)
    return float(math.exp(x)), float(L[i - 1])


def _lmin_boot(ps, Ls, level, n_toys, rng, n_boot=400):
    """Bootstrap interval of L_min from one configuration's toy hit counts.

    ``ps`` are the measured powers (k/n) over the L grid.  A bootstrap
    replicate of a proportion is exactly ``Binomial(n, p_hat) / n`` (drawing
    n toy hits with replacement), so no per-toy bit arrays need to be stored.
    L cells are resampled independently: the null toy is shared across the L
    keys of a job, so this ignores a small positive correlation and gives a
    slightly *wider* interval than a joint resample.
    """
    p = np.asarray(ps, float)
    L = np.asarray(Ls, float)
    o = np.argsort(L)
    p, L = p[o], L[o]
    k = rng.binomial(int(n_toys), np.clip(p, 0.0, 1.0),
                     size=(n_boot, p.size)) / float(n_toys)
    ok = k >= level
    out = np.full(n_boot, np.nan)
    has = ok.any(axis=1)
    i = np.argmax(ok, axis=1)
    out[has & (i == 0)] = L[0]
    m = has & (i > 0)
    ii = i[m]
    y0, y1 = k[m, ii - 1], k[m, ii]
    with np.errstate(divide="ignore", invalid="ignore"):
        x = (np.log(L[ii - 1])
             + (level - y0) * (np.log(L[ii]) - np.log(L[ii - 1]))
             / np.where(y1 > y0, y1 - y0, np.nan))
    out[m] = np.exp(x)
    good = np.isfinite(out)
    if good.sum() < max(0.5 * n_boot, 20):
        return np.nan, np.nan
    lo, hi = np.percentile(out[good], [15.865, 84.135])
    return float(lo), float(hi)


def stage_report(args):
    import csv
    os.makedirs(OUT, exist_ok=True)
    meta = json.load(open(os.path.join(OUT, "configs.json")))
    cells = meta["configs"]
    cell_by_id = {c["config_id"]: c for c in cells}
    q1 = np.load(os.path.join(OUT, "q1.npz"))
    logT = q1["T_s"]
    q1cfg, q1L = q1["config_id"], q1["L_m"]
    ncell = len(q1cfg)
    q2 = json.load(open(os.path.join(OUT, "q2.json")))
    q3 = np.load(os.path.join(OUT, "q3.npz"))
    ang = json.loads(str(q3["ang"]))
    los = json.loads(str(q3["los"]))
    all_nulls = load_nulls()
    nulls = {(r["kind"], r["label"], _tk(r["T_s"])): r for r in all_nulls
             if r.get("nullmap", "sur") == "sur"}
    nulls_mn = {(r["kind"], r["label"], _tk(r["T_s"])): r for r in all_nulls
                if r.get("nullmap") == "meas"}

    key_index = {f"{int(c)}_{L:g}": i for i, (c, L) in
                 enumerate(zip(q1cfg, q1L))}

    # ---- Q2 power table: (variant, T, key) -> power -------------------
    powt, powa = {}, {}
    for r in q2["rows"]:
        var = ("bp_" + r["label"]) if r["kind"] == "bp" else ("flat_" + r["label"])
        if r.get("nullmap", "sur") == "meas":
            var += "_mn"
        for j, k in enumerate(r["keys"]):
            powt[(var, _tk(r["T_s"]), k)] = r["power"][j]
            if "power_analytic" in r:
                powa[(var, _tk(r["T_s"]), k)] = r["power_analytic"][j]

    # ---- L_min tables --------------------------------------------------
    def lmin_q1(variant, level, T):
        j = int(np.argmin(np.abs(logT - T)))
        out = {}
        for ci, cid in enumerate(sorted({int(c) for c in q1cfg})):
            sel = np.flatnonzero(q1cfg == cid)
            out[cid] = _l_min(q1["Z_" + variant][sel, j], q1L[sel], level)
        return out

    def lmin_q2(variant, T, level=0.5):
        out = {}
        for cid in sorted({int(c) for c in q1cfg}):
            Ls, ps = [], []
            for k in sorted((k for k in key_index
                             if k.split("_")[0] == str(cid)),
                            key=lambda k: float(k.split("_")[1])):
                if (variant, _tk(T), k) in powt:
                    Ls.append(float(k.split("_")[1]))
                    ps.append(powt[(variant, _tk(T), k)])
            if Ls:
                out[cid] = _l_min(ps, Ls, level)
        return out

    rows = []

    def viewer_safe(cid, L, channel, status):
        """r1 viewer gate (boolean column, documented in schema.json).

        Safe now: Q1 targeted atlas at alpha <= 30 deg (validated acceptance),
        Q3 localisation (LOS wall + sigma_alpha, CRLB caveat) for detected
        voids, and rate/acceptance vs alpha (H1 is quoted in the results, not
        in this table).  Not safe: every Q2 blind reach/threshold row (the
        linearisation-limited conservative branch -- not a reach claim), any
        alpha >= 40 deg targeted/blind cell (badged lower limits), and the
        E02 cross-check cell at L <= 0.5 m (MC-limited in E02).
        """
        c = cell_by_id[cid]
        a = float(c["alpha_deg"])
        if channel == "q3":
            return bool(status == "ok")
        if channel == "q1":
            if a >= 40.0:
                return False
            if cid == 0 and L is not None and float(L) <= 0.5:
                return False
            return True
        return False                      # q2 blind reach / blind power

    def add(cid, L, T, channel, variant, metric, value, unit, status, badge,
            value_lo=None, value_hi=None):
        c = cell_by_id[cid]
        rows.append({"config_id": cid, "alpha_deg": c["alpha_deg"],
                     "phi_deg": c["phi_deg"], "d_frac": c["d_frac"],
                     "D_m": c["D_m"],
                     "X_centre_mwe": (c["voids"][f"{L:g}"].get("x_centre_mwe")
                                      if f"{L:g}" in c["voids"] else None),
                     "L_m": L, "T_d": (T / DAY if T else None),
                     "channel": channel, "variant": variant,
                     "metric": metric, "value": value, "unit": unit,
                     "value_lo": value_lo, "value_hi": value_hi,
                     "status": status, "badge": badge,
                     "viewer_safe": viewer_safe(cid, L, channel, status)})

    Q1V = ["Z_bp_" + HEADLINE, "Z_bp_none"] + \
          [f"Z_flat_{lab}" for lab, _ in FLAT_SIGMAS]
    for ci in range(ncell):
        cid, L = int(q1cfg[ci]), float(q1L[ci])
        c = cell_by_id[cid]
        v = c["voids"][f"{L:g}"]
        bd = v.get("badges", {})
        badge = (f"{bd.get('s_range', '?')};msc:{bd.get('msc_kernel', '?')}"
                 + (";clipped" if bd.get("footprint_clipped") else ""))
        for var in Q1V:
            lab = var.replace("Z_", "")
            for T, nm in zip(T_MAIN, ("30d", "90d", "1yr")):
                j = int(np.argmin(np.abs(logT - T)))
                add(cid, L, T, "q1", lab, "Z", float(q1[var][ci, j]),
                    "sigma", "ok", badge)
            t3 = vd.t_det_from_curve(logT, q1[var][ci], 3.0)
            t5 = vd.t_det_from_curve(logT, q1[var][ci], 5.0)
            add(cid, L, None, "q1", lab, "T_det_3sigma",
                t3, "s", "ok" if t3 else "not reached", badge)
            add(cid, L, None, "q1", lab, "T_det_5sigma",
                t5, "s", "ok" if t5 else "not reached", badge)
        # template-scale sensitivity a = 1.107
        var = "Z_bp_" + HEADLINE
        t3a = vd.t_det_from_curve(logT, q1[var + "_a1107"][ci], 3.0)
        add(cid, L, None, "q1", "bp_" + HEADLINE + "_a1107", "T_det_3sigma",
            t3a, "s", "ok" if t3a else "not reached", badge)

    # Q2: power rows and L_min rows
    for key, i in key_index.items():
        cid = int(key.split("_")[0])
        L = float(q1L[i])
        c = cell_by_id[cid]
        bd = c["voids"][f"{L:g}"].get("badges", {})
        badge = (f"{bd.get('s_range', '?')};msc:{bd.get('msc_kernel', '?')}"
                 + (";clipped" if bd.get("footprint_clipped") else ""))
        for T, nm in zip(T_MAIN, ("30d", "90d", "1yr")):
            for var, store, mname in (
                    (f"bp_{HEADLINE}", powt, "power"),
                    (f"bp_{HEADLINE}", powa, "power_analytic"),
                    (f"bp_{HEADLINE}_mn", powt, "power"),
                    (f"bp_{HEADLINE}_mn", powa, "power_analytic")):
                cal = (nulls if not var.endswith("_mn") else nulls_mn)[
                    ("bp", HEADLINE, _tk(T))]["calibrated"]
                val = store.get((var, _tk(T), key))
                if val is not None:
                    add(cid, L, T, "q2", var, mname, float(val), "prob",
                        "calibrated" if cal else "not calibrated",
                        badge + (";subset" if var.endswith("_mn") else ""))
                val = store.get((var, _tk(T * FLUX_OPT), key))
                if val is not None:
                    add(cid, L, T, "q2", var, mname + "_opt", float(val),
                        "prob", "calibrated", badge)
            for lab, _ in FLAT_SIGMAS:
                var = "flat_" + lab
                val = powt.get((var, _tk(T), key))
                if val is not None:
                    add(cid, L, T, "q2", var, "power", float(val), "prob",
                        "calibrated" if nulls[
                            ("flat", lab, _tk(T))]["calibrated"]
                        else "not calibrated", badge)
            for scn in SCENARIOS:
                if scn == HEADLINE:
                    continue
                var = "bp_" + scn
                val = powt.get((var, _tk(T), key))
                if val is not None:
                    add(cid, L, T, "q2", var, "power", float(val), "prob",
                        "subset", badge)
    # pre-compute every L_min dictionary once (was rebuilt per config)
    Q1LM = {}
    for T in T_MAIN:
        for var in ("bp_" + HEADLINE, "bp_none") + tuple(
                f"flat_{lab}" for lab, _ in FLAT_SIGMAS):
            Q1LM[(var, T)] = lmin_q1(var, 3.0, T)
            Q1LM[(var + "opt", T)] = lmin_q1(var, 3.0, T * FLUX_OPT)
    Q2LM = {}
    for T in T_MAIN:
        for var in (("bp_" + HEADLINE, "bp_" + HEADLINE + "_mn")
                    + tuple(f"flat_{lab}" for lab, _ in FLAT_SIGMAS)):
            for lev in (0.5, 0.9):
                for tt in (T, T * FLUX_OPT):
                    Q2LM[(var, lev, tt)] = lmin_q2(var, tt, lev)

    # bootstrap intervals of L_min (review r1 major): the power p_hat = k/n
    # bootstrapped as Binomial(n, p_hat)/n from the 100-150 signal toys,
    # interpolated on the same L grid.
    ntoy = {"bp": int(q2.get("n_sig", N_SIG)),
            "flat": int(q2.get("n_sig_flat", N_SIG_FLAT))}

    def lmin_q2_ci(variant, T, level=0.5):
        n = ntoy["flat" if variant.startswith("flat_") else "bp"]
        out = {}
        for cid in sorted({int(c) for c in q1cfg}):
            Ls, ps = [], []
            for k in sorted((k for k in key_index
                             if k.split("_")[0] == str(cid)),
                            key=lambda k: float(k.split("_")[1])):
                if (variant, _tk(T), k) in powt:
                    Ls.append(float(k.split("_")[1]))
                    ps.append(powt[(variant, _tk(T), k)])
            if len(ps) >= 2 and len(set(Ls)) >= 2:
                rng = np.random.default_rng(
                    _route("lminboot", variant, _tk(T), level, cid))
                out[cid] = _lmin_boot(ps, Ls, level, n, rng)
        return out

    Q2CI = {}
    for T in T_MAIN:
        for var in (("bp_" + HEADLINE, "bp_" + HEADLINE + "_mn")
                    + tuple(f"flat_{lab}" for lab, _ in FLAT_SIGMAS)
                    + ("bp_none", "bp_smooth", "bp_d1l1", "bp_d3l3")):
            for lev in (0.5, 0.9):
                for tt in (T, T * FLUX_OPT):
                    Q2CI[(var, lev, tt)] = lmin_q2_ci(var, tt, lev)

    def pick(d, cid):
        return d.get(cid, (np.nan, np.nan))

    def pick_ci(d, cid):
        lo, hi = d.get(cid, (np.nan, np.nan))
        return (float(lo) if np.isfinite(lo) else None,
                float(hi) if np.isfinite(hi) else None)

    for cid in sorted({int(c) for c in q1cfg}):
        c = cell_by_id[cid]
        Lmax = max(float(x) for x in q1L[q1cfg == cid])
        bd = c["voids"][f"{Lmax:g}"].get("badges", {})
        badge = f"{bd.get('s_range', '?')};at L={Lmax:g}"
        for T, nm in zip(T_MAIN, ("30d", "90d", "1yr")):
            for var in ("bp_" + HEADLINE, "bp_none") + tuple(
                    f"flat_{lab}" for lab, _ in FLAT_SIGMAS):
                v, b = pick(Q1LM[(var, T)], cid)
                add(cid, v, T, "q1", var, "L_min_3sigma", v, "m",
                    "ok" if np.isfinite(v) else "nr",
                    badge + (f";bracket<{b:g}" if np.isfinite(b) else ""))
                v, _ = pick(Q1LM[(var + "opt", T)], cid)
                add(cid, v, T, "q1", var, "L_min_3sigma_opt", v, "m",
                    "ok" if np.isfinite(v) else "nr", badge)
            for var in (("bp_" + HEADLINE, "bp_" + HEADLINE + "_mn")
                        + tuple(f"flat_{lab}" for lab, _ in FLAT_SIGMAS)):
                if var.endswith("_mn") and (
                        ("bp", HEADLINE, _tk(T)) not in nulls_mn):
                    continue
                v, b2 = pick(Q2LM[(var, 0.5, T)], cid)
                lo, hi = pick_ci(Q2CI[(var, 0.5, T)], cid)
                add(cid, v, T, "q2", var, "L_min_50", v, "m",
                    "ok" if np.isfinite(v) else "nr",
                    badge + (f";bracket<{b2:g}" if np.isfinite(b2) else ""),
                    value_lo=lo, value_hi=hi)
                if var.endswith("_mn"):
                    continue
                v, _ = pick(Q2LM[(var, 0.5, T * FLUX_OPT)], cid)
                lo, hi = pick_ci(Q2CI[(var, 0.5, T * FLUX_OPT)], cid)
                add(cid, v, T, "q2", var, "L_min_50_opt", v, "m",
                    "ok" if np.isfinite(v) else "nr", badge,
                    value_lo=lo, value_hi=hi)
                v, _ = pick(Q2LM[(var, 0.9, T)], cid)
                lo, hi = pick_ci(Q2CI[(var, 0.9, T)], cid)
                add(cid, v, T, "q2", var, "L_min_90", v, "m",
                    "ok" if np.isfinite(v) else "nr", badge,
                    value_lo=lo, value_hi=hi)

    # Q3 rows
    for r in ang:
        cid = int(r["config_id"])
        add(cid, float(r["L_m"]), float(r["T_s"]), "q3", "bp_" + HEADLINE,
            "sigma_ang", float(r["sigma_deg"]), "deg",
            "ok" if r.get("zA", 0.0) >= 3.0 else "not detected (Z_A<3)", "")
    for r in los:
        cid = int(r["config_id"])
        lo, hi = r["D_lo_m"], r["D_hi_m"]
        dd = (hi - lo) if (lo is not None and hi is not None) else np.nan
        add(cid, float(r["L_m"]), float(r["T_s"]), "q3", "bp_" + HEADLINE,
            "D_ambiguity", float(dd) if np.isfinite(dd) else np.nan, "m",
            "ok" if np.isfinite(dd) else "undefined", "")

    path = os.path.join(OUT, "e03_atlas.csv")
    cols = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    schema = {
        "file": "runs/E03_atlas/e03_atlas.csv",
        "format": "long: one row per config x exposure x metric",
        "columns": {
            "config_id": "0 = E02 cross-check cell; 1.. the atlas grid",
            "alpha_deg": "void zenith angle (detector frame = world, horizontal)",
            "phi_deg": "site-frame azimuth (from north to east); alpha=0 is "
                       "azimuth-free and stored once at phi=0",
            "d_frac": "D / D_rock along the direction",
            "D_m": "detector -> void-centre distance [m]",
            "X_centre_mwe": "aperture-mean rock opacity at the void direction",
            "L_m": "void side length [m] (cube, yaw 61 deg)",
            "T_d": "exposure [d]; empty for T_det / L_min rows",
            "channel": "q1 targeted | q2 blind | q3 localisation",
            "variant": "bp_d1l3 / bp_none / flat_{0,1,2,5,floor} / bp_<scenario>",
            "metric": "Z, T_det_3sigma, T_det_5sigma, power, power_analytic, "
                      "power_opt, power_analytic_opt, L_min_3sigma, L_min_50, "
                      "L_min_50_opt, L_min_90, sigma_ang, D_ambiguity",
            "value": "metric value", "unit": "sigma | s | prob | m | deg",
            "value_lo": "lower edge of the 68 % bootstrap interval of "
                        "value (Q2 L_min_50/L_min_90 rows of the headline, "
                        "E02-null, flat and representative-subset scenarios "
                        "only: 400 binomial resamples of the 100-150 signal "
                        "toys, L cells independent so the interval is mildly "
                        "conservative); empty otherwise",
            "value_hi": "upper edge of the same 68 % bootstrap interval",
            "status": "ok / nr / not reached / not calibrated / subset",
            "badge": "S(X) v2 range, MSc-kernel edge, footprint clipping",
            "viewer_safe": "true only for rows cleared for the user-facing "
                           "viewer by review r1: Q1 at alpha <= 30 deg "
                           "(targeted atlas, validated acceptance), Q3 "
                           "sigma_ang/D_ambiguity for a detected void (LOS "
                           "wall + CRLB caveat), and the config-0 E02 "
                           "cross-check at L > 0.5 m. false for every Q2 row "
                           "(blind reach/threshold = linearisation-limited "
                           "conservative branch, not a reach claim), every "
                           "alpha >= 40 deg Q1/Q2 cell (badged lower limits), "
                           "and the config-0 L <= 0.5 m cross-check "
                           "(MC-limited in E02). The rate/acceptance-vs-alpha "
                           "panel (H1) is viewer-safe but lives in the "
                           "results text, not in this table"},
        "conventions": {
            "Z": "Asimov median significance of the matched filter (E04 b')",
            "power": "P(global max-Z >= threshold at 3 sigma global, "
                     "KS-gated toys); threshold from nulls.json (headline, "
                     "subset and flat rows overridden by the N = 2e4 rows of "
                     "nulls_hi.json, with 68 %/90 % bootstrap intervals)",
            "power_analytic": "Gaussian Phi(Z_top - threshold): a lower bound "
                              "that ignores the look-elsewhere gain",
            "L_min": "smallest L with Z >= 3 (q1) or power >= 0.5/0.9 (q2), "
                     "log-L interpolation inside the grid; bracket in status",
            "opt": "flux x 1.637 (optimistic sky-scaled bracket), evaluated at "
                   "T' = 1.637 T (exact, see results)"},
        "n_rows": len(rows)}
    with open(os.path.join(OUT, "rows.json"), "w") as f:
        json.dump(rows, f)
        f.write("\n")
    with open(os.path.join(OUT, "schema.json"), "w") as f:
        json.dump(schema, f, indent=1)
        f.write("\n")
    print("wrote %s (%d rows)" % (path, len(rows)), flush=True)
    figures(rows, q1, logT, q1cfg, q1L, powt, powa, ang, los, cell_by_id,
            nulls, meta)
    return 0


# --------------------------------------------------------------- figures
def _grid(rows, metric, T, levels=(3.0,), vari=None, d_frac=None):
    """L_min value per (alpha, phi) for one D."""
    out = {}
    for r in rows:
        if (r["metric"] != metric or r["variant"] not in vari):
            continue
        if d_frac is not None and abs(r["d_frac"] - d_frac) > 1e-9:
            continue
        if T is not None and (r["T_d"] is None or
                              abs(r["T_d"] - T / DAY) > 1e-6):
            continue
        out[(round(r["alpha_deg"], 3), round(r["phi_deg"], 3))] = r["value"]
    return out


def figures(rows, q1, logT, q1cfg, q1L, powt, powa, ang, los, cell_by_id,
            nulls, meta):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    import matplotlib.patheffects as pe
    from matplotlib.colors import BoundaryNorm, TwoSlopeNorm
    os.makedirs(FIG, exist_ok=True)
    cmap = mpl.colormaps["viridis_r"].copy()
    cmap.set_bad("0.86")
    bounds = np.array([0.3, 0.5, 0.7, 1.0, 1.3, 1.6, 2.0, 2.5, 3.01])
    norm = BoundaryNorm(bounds, cmap.N)
    R_EDGES = np.array([0.0, 5.0, 15.0, 25.0, 35.0, 42.5, 47.5])
    PH_EDGES = np.radians(np.arange(-22.5, 360.0, 45.0))

    def polar_panel(ax, Zfun, title, cm=cmap, nr=norm):
        Z = np.full((len(R_EDGES) - 1, len(PH_EDGES) - 1), np.nan)
        for i, a in enumerate((0.0, 10.0, 20.0, 30.0, 40.0, 45.0)):
            for j, p in enumerate((0.0, 45.0, 90.0, 135.0, 180.0,
                                   225.0, 270.0, 315.0)):
                Z[i, j] = Zfun(a, p if a > 0 else 0.0)
        T_, R_ = np.meshgrid(PH_EDGES, R_EDGES)
        m = ax.pcolormesh(T_, R_, np.ma.masked_invalid(Z), cmap=cm, norm=nr,
                          shading="flat")
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        ax.set_ylim(0.0, 47.5)
        ax.set_yticks([5.0, 15.0, 25.0, 35.0, 42.5])
        ax.set_yticklabels([""] * 5)
        for a, lab in ((2.5, "0"), (10, "10"), (20, "20"), (30, "30"),
                       (37.5, "40"), (45, "45")):
            ax.text(np.radians(112.5), a, lab, fontsize=6, color="0.15",
                    ha="center", va="center",
                    path_effects=[pe.withStroke(linewidth=2.2,
                                                foreground="w")])
        ax.set_xticks(np.radians(np.arange(0, 360, 45)))
        ax.set_xticklabels(["N", "NE", "E", "SE", "S", "SW", "W", "NW"],
                           fontsize=7)
        ax.set_title(title, fontsize=8, pad=10)
        ax.grid(color="w", lw=0.5, alpha=0.45)
        ax.tick_params(axis="x", pad=-2)
        return m

    def cellval(metric, vari, df, T=90.0 * DAY, fixed_L=None):
        out = {}
        for r in rows:
            if r["metric"] != metric or r["variant"] not in vari:
                continue
            if abs(r["d_frac"] - df) > 1e-9:
                continue
            if fixed_L is not None and abs(r["L_m"] - fixed_L) > 1e-9:
                continue
            if T is not None and (r["T_d"] is None or
                                  abs(r["T_d"] - T / DAY) > 1e-6):
                continue
            out[(round(r["alpha_deg"], 3),
                 round(r["phi_deg"], 3))] = r["value"]
        return lambda a, p: out.get((a, p), np.nan)

    def band(metric, vari, df, T=90.0 * DAY, fixed_L=None):
        if metric == "power3":
            metric, fixed_L = "power", 3.0
        xs, ys, lo, hi = [], [], [], []
        for a in ALPHAS:
            v = [r["value"] for r in rows
                 if r["metric"] == metric and r["variant"] in vari
                 and (fixed_L is None or
                      abs(float(r["L_m"]) - fixed_L) < 1e-9)
                 and abs(r["d_frac"] - df) < 1e-9
                 and abs(r["alpha_deg"] - a) < 1e-9
                 and r["T_d"] is not None and abs(r["T_d"] - T / DAY) < 1e-6
                 and np.isfinite(float(r["value"]))]
            v = np.array(v, float)
            if v.size:
                xs.append(a)
                ys.append(np.median(v))
                lo.append(v.min())
                hi.append(v.max())
        return np.array(xs), np.array(ys), np.array(lo), np.array(hi)

    BH = "bp_" + HEADLINE

    # ---- 1. Q1 polar L_min at 90 d ------------------------------------
    fig, axs = plt.subplots(1, 3, figsize=(11.4, 4.3),
                            subplot_kw={"projection": "polar"})
    for ax, df in zip(axs, DFRACS):
        m = polar_panel(ax, cellval("L_min_3sigma", (BH,), df),
                        "D/D$_{rock}$ = %g     90 d" % df)
    cb = fig.colorbar(m, ax=axs, fraction=0.03, pad=0.02, ticks=bounds)
    cb.set_label("L$_{min}$ [m]   grey = not reached for "
                 "L $\\leq$ 3 m", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    fig.suptitle("Q1 targeted 3$\\sigma$ (b$'$, $\\delta$ = 1 %, "
                 "$\\ell$ = 3 m)", fontsize=9)
    fig.text(0.5, 0.005, "radial labels: zenith angle $\\alpha$ [deg]; "
             "$\\alpha$ = 50/60$^\\circ$ is outside the horizontal "
             "station's acceptance (Part 2)", ha="center", fontsize=7)
    fig.savefig(os.path.join(FIG, "E03_atlas_lmin_polar_q1.png"), dpi=150,
                bbox_inches="tight")
    plt.close(fig)

    # ---- 2. Q2: L_min (top) and power at L = 2 m (bottom) -------------
    fig, axs = plt.subplots(2, 3, figsize=(11.4, 8.4),
                            subplot_kw={"projection": "polar"})
    for ax, df in zip(axs[0], DFRACS):
        polar_panel(ax, cellval("L_min_50", (BH,), df),
                    "D/D$_{rock}$ = %g     90 d" % df)
    pcm = mpl.colormaps["RdYlBu_r"].copy()
    pcm.set_bad("0.86")
    for ax, df in zip(axs[1], DFRACS):
        polar_panel(ax, cellval("power", (BH,), df, fixed_L=3.0),
                    "power at L = 3 m", cm=pcm,
                    nr=BoundaryNorm([0, .05, .15, .3, .45, .6, .75, .9, 1.01],
                                    pcm.N))
    cb = fig.colorbar(m, ax=axs[0], fraction=0.03, pad=0.02, ticks=bounds)
    cb.set_label("L$_{min}$ [m]   grey = not reached", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    cb = fig.colorbar(axs[1, 2].collections[0], ax=axs[1], fraction=0.03,
                      pad=0.02)
    cb.set_label("blind power at global 3$\\sigma$", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    fig.suptitle("Q2 blind, (b$'$) toys, $\\delta$ = 1 %, $\\ell$ = 3 m, "
                 "90 d   (threshold 8.9$\\sigma$ from the surrogate null)",
                 fontsize=9)
    fig.savefig(os.path.join(FIG, "E03_atlas_lmin_polar_q2.png"), dpi=150,
                bbox_inches="tight")
    plt.close(fig)

    # ---- 3. L_min and power vs alpha ----------------------------------
    fig, axs = plt.subplots(1, 2, figsize=(10.6, 3.9))
    for df, col in zip(DFRACS, ("C0", "C1", "C3")):
        xs, ys, lo, hi = band("L_min_3sigma", (BH,), df)
        axs[0].plot(xs, ys, "o-", color=col, label="D/D$_{rock}$ = %g" % df)
        axs[0].fill_between(xs, lo, hi, color=col, alpha=0.18, lw=0)
        xs, ys, lo, hi = band("power3", (BH,), df)
        axs[1].plot(xs, ys, "o-", color=col, label="D/D$_{rock}$ = %g" % df)
        axs[1].fill_between(xs, lo, hi, color=col, alpha=0.18, lw=0)
    axs[0].axhline(3.0, color="0.5", ls="--", lw=0.8)
    axs[0].set_xlabel("zenith angle $\\alpha$ [deg]")
    axs[0].set_ylabel("L$_{min}$ at 90 d [m]")
    axs[0].set_title("Q1 targeted 3$\\sigma$  (median, range over $\\phi$)",
                     fontsize=9)
    axs[0].set_ylim(0.2, 3.2)
    axs[1].axhline(0.5, color="0.5", ls="--", lw=0.8)
    axs[1].set_xlabel("zenith angle $\\alpha$ [deg]")
    axs[1].set_ylabel("blind power, L = 3 m [90 d]")
    axs[1].set_title("Q2 blind at global 3$\\sigma$  (median, range over "
                     "$\\phi$)", fontsize=9)
    axs[1].set_ylim(-0.02, 1.02)
    for ax in axs:
        ax.grid(alpha=0.25)
        ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "E03_atlas_lmin_vs_alpha.png"), dpi=150)
    plt.close(fig)

    # ---- 4. localisation ---------------------------------------------
    fig, axs = plt.subplots(1, 2, figsize=(10.6, 3.8))
    for L, col in zip((0.5, 1.0, 2.0), ("C0", "C1", "C3")):
        for filled, mk in ((True, "o"), (False, "o")):
            xs, ys = [], []
            for a in ALPHAS:
                v = [r["sigma_deg"] for r in ang
                     if abs(r["L_m"] - L) < 1e-9
                     and abs(r["alpha_deg"] - a) < 1e-9
                     and abs(r["d_frac"] - 0.5) < 1e-9
                     and (r.get("zA", 0.0) >= 3.0) == filled]
                if v:
                    xs.append(a)
                    ys.append(float(np.median(v)))
            axs[0].plot(xs, ys, mk + ("-" if filled else ""), color=col,
                        ms=6 if filled else 5, mew=1.0,
                        mfc=col if filled else "none", alpha=1.0 if filled
                        else 0.55,
                        label=("L = %g m" % L) if filled else None)
        xs, ys = [], []
        for a in ALPHAS:
            v = [r["D_hi_m"] - r["D_lo_m"] for r in los
                 if abs(r["L_m"] - L) < 1e-9 and abs(r["alpha_deg"] - a) < 1e-9
                 and r["D_lo_m"] is not None]
            if v:
                xs.append(a)
                ys.append(float(np.median(v)))
        if xs:
            axs[1].plot(xs, ys, "s-", color=col, label="L = %g m" % L)
    axs[0].set_yscale("log")
    axs[0].set_ylim(0.3, 40.0)
    axs[0].set_xlabel("zenith angle $\\alpha$ [deg]")
    axs[0].set_ylabel("$\\sigma_\\alpha$ (68 %) [deg]")
    axs[0].set_title("angular precision at 90 d, (b$'$); D/D$_{rock}$ = 0.5\n"
                     "filled: $Z_A \\geq$ 3 (detected); hollow: not detected",
                     fontsize=8)
    axs[1].set_xlabel("zenith angle $\\alpha$ [deg]")
    axs[1].set_ylabel("$\\Delta D$ ($\\Delta Z_A \\leq 1$) [m]")
    axs[1].set_title("single-station depth ambiguity at 90 d "
                     "(D/D$_{rock}$ = 0.5)", fontsize=8)
    from matplotlib.lines import Line2D
    axs[0].legend(handles=[
        Line2D([], [], color=c, marker="o", ls="-", label="L = %g m" % l)
        for l, c in ((0.5, "C0"), (1.0, "C1"), (2.0, "C3"))] + [
        Line2D([], [], color="0.4", marker="o", ls="", mfc="0.4",
               label="detected ($Z_A \\geq$ 3)"),
        Line2D([], [], color="0.4", marker="o", ls="", mfc="none",
               label="not detected")], fontsize=6.5, loc="lower right")
    for ax in axs:
        ax.grid(alpha=0.25)
    axs[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "E03_atlas_localisation.png"), dpi=150)
    plt.close(fig)
    print("figures written", flush=True)


# ----------------------------------------------------------------- checks
def checks(rows, q1, logT, q1cfg, q1L, powt, powa, ang, los, cell_by_id, meta):
    """Spec acceptance checks: monotone in L, smooth in alpha, E02 closure."""
    if rows is None:
        rows = json.load(open(os.path.join(OUT, "rows.json")))
    out = {}
    # 1. monotonicity in L (Z increases with L; power increases with L)
    viol = []
    for var in ("Z_bp_" + HEADLINE, "Z_flat_0", "Z_flat_2"):
        for cid in sorted({int(c) for c in q1cfg}):
            sel = np.flatnonzero(q1cfg == cid)
            for j, T in enumerate(logT):
                z = q1[var][sel, j]
                order = np.argsort(q1L[sel])
                zz = z[order]
                Ls = q1L[sel][order]
                bad = np.flatnonzero(np.diff(zz) < -1e-9)
                for b in bad:
                    viol.append({"variant": var, "config_id": int(cid),
                                 "T_d": T / DAY, "L_a": float(Ls[b]),
                                 "L_b": float(Ls[b + 1]),
                                 "Z_a": float(zz[b]), "Z_b": float(zz[b + 1]),
                                 "rel": float((zz[b] - zz[b + 1]) /
                                              max(abs(zz[b]), 1e-9))})
    out["monotone_L"] = {"n_violations": len(viol),
                         "worst": sorted(viol, key=lambda d: -d["rel"])[:6],
                         "n_checked": 3 * len({int(c) for c in q1cfg}) *
                         len(logT)}
    pviol = 0
    n_chk = 0
    pdec = []
    for var in ("bp_" + HEADLINE, "flat_0", "flat_1"):
        for cid in sorted({k.split("_")[0] for (v, T, k) in powt
                           if v == var}):
            lv = sorted(float(k.split("_")[1]) for (v, T, k) in powt
                        if v == var and k.split("_")[0] == cid)
            for T in (30.0 * DAY, 90.0 * DAY, YEAR):
                ps = np.array([powt.get((var, _tk(T), f"{cid}_{L:g}"),
                                        np.nan) for L in lv])
                ps = ps[np.isfinite(ps)]
                if ps.size:
                    n_chk += 1
                    d = np.diff(ps)
                    pviol += int(np.sum(d < -1e-9))
                    pdec.append(float(-d.min()) if d.size and d.min() < 0
                                else 0.0)
    out["monotone_L_power"] = {
        "n_decreases": int(pviol), "n_checked": n_chk,
        "max_decrease": (max(pdec) if pdec else 0.0),
        "note": "counted per (cell, T), not per L key; the decreases are the "
                "L = 2 -> 3 m step at D/D_rock = 0.25, where the footprint "
                "exceeds the 24 deg largest top-hat (a scan-radius artefact, "
                "not a physical reversal: Z_A is monotone in L)"}

    # 2. smoothness in alpha: L_min jumps between adjacent alpha at fixed
    #    (phi, D) for the 90 d L_min rows
    jumps = []
    for metric, vari in (("L_min_3sigma", ("bp_" + HEADLINE,)),
                         ("L_min_50", ("bp_" + HEADLINE,))):
        for df in DFRACS:
            for p in PHIS:
                xs = []
                for a in ALPHAS:
                    v = [r["value"] for r in rows if r["metric"] == metric
                         and r["variant"] in vari and abs(r["d_frac"] - df) < 1e-9
                         and abs(r["phi_deg"] - (p if a > 0 else 0.0)) < 1e-9
                         and abs(r["alpha_deg"] - a) < 1e-9
                         and r["T_d"] is not None
                         and abs(r["T_d"] - 90.0) < 1e-6]
                    xs.append(v[0] if v else np.nan)
                xs = np.array(xs, float)
                for i in range(1, len(xs)):
                    if np.isfinite(xs[i]) and np.isfinite(xs[i - 1]):
                        jumps.append({"metric": metric, "d_frac": df,
                                      "phi_deg": p, "alpha": ALPHAS[i],
                                      "dL": float(xs[i] - xs[i - 1])})
    out["smooth_alpha"] = {
        "max_abs_dL_between_10deg": (max(abs(j["dL"]) for j in jumps)
                                     if jumps else None),
        "n_gt_0p5m": int(sum(abs(j["dL"]) > 0.5 for j in jumps)),
        "n_pairs": len(jumps),
        "worst": sorted(jumps, key=lambda d: -abs(d["dL"]))[:6]}

    # 3. alpha = 0 (E02 geometry cross-check cell, config 0)
    e02 = np.load(os.path.join(ROOT, E02_TEMPLATES))
    e02_meta = json.loads(str(e02["meta"][0]))
    tplz = np.load(os.path.join(OUT, "templates.npz"))
    i0 = int(np.flatnonzero(q1cfg == 0)[0])
    r0 = load_r0()
    cc = {}
    for L in (2.0, 1.5, 1.0, 0.7, 0.5, 0.3):
        mine = tplz[f"0_{L:g}"].astype(float)
        ref = np.asarray(e02[f"dr_L{L:.1f}_exp"], float)
        f_e02 = np.divide(ref, e02["r0"], out=np.zeros_like(ref),
                          where=e02["r0"] > 1e-12)
        f_mine = np.divide(mine, r0, out=np.zeros_like(mine), where=r0 > 1e-12)
        big = np.abs(f_e02) > 0.2 * np.abs(f_e02).max()
        cc[f"L{L:g}"] = {
            "sum_ratio_mine_over_e02": float(f_mine.sum() / f_e02.sum()),
            "peak_ratio": float(f_mine.max() / f_e02.max()),
            "corr_shape": float(np.corrcoef(f_mine[big], f_e02[big])[0, 1]),
            "n_shape_bins": int(big.sum())}
    # T_det at the E02 cell vs the E02 table (3 sigma, sigma = 0)
    e02_sc0 = {2.0: 33.5 * 3600, 1.5: 6.7 * DAY, 1.0: 53.5 * DAY,
               0.7: 350 * DAY, 0.5: 5.5 * DAY * 365.25}
    tdet = {}
    for L in e02_sc0:
        j = int(np.argmin(np.abs(q1L[np.flatnonzero(q1cfg == 0)] - L)))
        sel = np.flatnonzero(q1cfg == 0)
        Ls = q1L[sel]
        j = int(np.flatnonzero(np.abs(Ls - L) == np.min(np.abs(Ls - L)))[0])
        t = vd.t_det_from_curve(logT, q1["Z_flat_0"][sel[j]], 3.0)
        tdet[f"L{L:g}"] = {"T_det_3sigma_d": (t / DAY if t else None),
                           "E02_d": e02_sc0[L] / DAY}
    cc["targeted_Tdet_sigma0"] = tdet
    out["e02_crosscheck"] = cc

    # 4. analytic lower bound vs toy power (validation of power_analytic)
    d = []
    for (var, T, k), pa in powa.items():
        pt = powt.get((var, T, k))
        if pt is not None:
            d.append((pa, pt))
    if d:
        pa = np.array([x[0] for x in d])
        pt = np.array([x[1] for x in d])
        out["analytic_power_check"] = {
            "n": len(d), "mean_bias": float(np.mean(pt - pa)),
            "rms": float(np.sqrt(np.mean((pt - pa) ** 2))),
            "max_abs": float(np.max(np.abs(pt - pa))),
            "corr": float(np.corrcoef(pa, pt)[0, 1])}

    # 5. H1-H3 support numbers
    h = {}
    for metric, T in (("L_min_3sigma", 90.0 * DAY), ("L_min_50", 90.0 * DAY)):
        for df in DFRACS:
            row = {}
            for a in ALPHAS:
                v = [r["value"] for r in rows if r["metric"] == metric
                     and r["variant"] == "bp_" + HEADLINE
                     and abs(r["d_frac"] - df) < 1e-9
                     and abs(r["alpha_deg"] - a) < 1e-9
                     and r["T_d"] is not None and abs(r["T_d"] - 90.0) < 1e-6]
                if v:
                    fin = [x for x in v if np.isfinite(x)]
                    row[f"alpha_{int(a)}"] = (float(np.median(fin))
                                              if fin else None)
            h[f"{metric}_d{df}"] = row
    out["headline_90d"] = h

    # 6. H1 support: the null rate along the void directions (surrogate, the
    #    quantity that sets the statistics-limited part of L_min)
    st, S, K, M, opac, ki, mi = load_core()
    from surrogate.model import predicted_reco_map
    pred = predicted_reco_map(st, S, opac.X, K, msc=M)
    th_rec = pred["reco_hz"]
    th_tru = pred["truth_hz"]
    jc = st.n // 2
    rate = {}
    for a in ALPHAS:
        vals_r, vals_t = [], []
        for ph in (PHIS if a > 0 else (0.0,)):
            tx0, ty0 = st.local_slopes(udir(a, ph) * 20.0)
            jx = int(np.argmin(np.abs(st.cx[:, 0] - tx0)))
            jy = int(np.argmin(np.abs(st.cy[0, :] - ty0)))
            vals_r.append(th_rec[jx, jy] / th_rec[jc, jc])
            vals_t.append(th_tru[jx, jy] / th_tru[jc, jc])
        rate[f"alpha_{int(a)}"] = {"reco_ratio_median": float(np.median(vals_r)),
                                   "reco_ratio_min": float(np.min(vals_r)),
                                   "reco_ratio_max": float(np.max(vals_r)),
                                   "truth_ratio_median": float(np.median(vals_t))}
    out["rate_vs_alpha"] = rate
    with open(os.path.join(OUT, "checks.json"), "w") as f:
        json.dump(_jsonable(out), f, indent=1, allow_nan=False)
        f.write("\n")
    print(json.dumps(out["monotone_L"]["n_violations"]), flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="report",
                    choices=("build", "q1", "nulls", "q2", "q3", "report",
                             "checks"))
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--chunk", type=int, default=63,
                    help="(config,L) keys per Q2 job (63 = 9 configs)")
    ap.add_argument("--null-set", default="main", choices=("main", "hi"),
                    help="null rows: main (all 5000-toy rows) or hi (N >= 2e4 "
                         "on the representative subset; writes nulls_hi.json)")
    ap.add_argument("--null-n", type=int, default=20000,
                    help="toys per row for --null-set hi")
    args = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    os.environ["E03_THREADS"] = str(int(args.procs))
    if args.stage == "build":
        return stage_build(args)
    if args.stage == "q1":
        return stage_q1(args)
    if args.stage == "nulls":
        return stage_nulls(args)
    if args.stage == "q2":
        return stage_q2(args)
    if args.stage == "q3":
        return stage_q3(args)
    if args.stage == "report":
        rc = stage_report(args)
        meta = json.load(open(os.path.join(OUT, "configs.json")))
        q1 = np.load(os.path.join(OUT, "q1.npz"))
        q2 = json.load(open(os.path.join(OUT, "q2.json")))
        powt, powa = {}, {}
        for r in q2["rows"]:
            var = ("bp_" + r["label"]) if r["kind"] == "bp" else (
                "flat_" + r["label"])
            if r.get("nullmap", "sur") == "meas":
                var += "_mn"
            for j, k in enumerate(r["keys"]):
                powt[(var, _tk(r["T_s"]), k)] = r["power"][j]
                if "power_analytic" in r:
                    powa[(var, _tk(r["T_s"]), k)] = r["power_analytic"][j]
        q3 = np.load(os.path.join(OUT, "q3.npz"))
        ch = checks(None, q1, q1["T_s"], q1["config_id"], q1["L_m"], powt,
                    powa, json.loads(str(q3["ang"])),
                    json.loads(str(q3["los"])),
                    {c["config_id"]: c for c in meta["configs"]}, meta)
        rows_out = json.load(open(os.path.join(OUT, "rows.json")))
        qn = {(r["kind"], r["label"], _tk(r["T_s"]),
               r.get("nullmap", "sur")): r for r in load_nulls()}
        thr_hi = {}
        for lab, nm, name in ((HEADLINE, "sur", "sur"), (HEADLINE, "meas",
                                                         "meas")):
            for T, tn in zip(T_MAIN, ("30d", "90d", "1yr")):
                r = qn.get(("bp", lab, _tk(T), nm))
                if r is not None:
                    thr_hi[f"{name}@{tn}"] = {
                        "thr": r["threshold"],
                        "ci68": r.get("threshold_ci68"),
                        "ci90": r.get("threshold_ci90"),
                        "n_toys": r["n_toys"]}
        record("E03_atlas_results",
               {"command": "uv run python tools/analysis/e03_atlas.py "
                           "--stage report",
                "table": "runs/E03_atlas/e03_atlas.csv",
                "method": "Q1 Asimov (b'); Q2 E04 (b') toys, KS-gated; "
                          "Q3 CRLB + LOS ambiguity",
                "headline": HEADLINE,
                "intervals": "Q2 L_min: 68 % bootstrap (binomial toy "
                             "resampling, value_lo/value_hi); thresholds: "
                             "68 %/90 % bootstrap of the POT estimator "
                             "(nulls_hi.json)",
                "viewer_safe": "boolean column: Q1 alpha<=30 and Q3 detected "
                               "rows true; all Q2, alpha>=40 Q1/Q2 and the "
                               "config-0 L<=0.5 m cross-check false"},
               {"n_rows": int(json.load(open(os.path.join(
                   OUT, "schema.json")))["n_rows"]),
                "n_viewer_safe": int(sum(bool(r["viewer_safe"])
                                         for r in rows_out)),
                "n_viewer_safe_by_channel": {
                    chn: int(sum(bool(r["viewer_safe"]) for r in rows_out
                                 if r["channel"] == chn))
                    for chn in ("q1", "q2", "q3")},
                "q2_thresholds_hi": thr_hi,
                "monotone_L_violations": ch["monotone_L"]["n_violations"],
                "smooth_alpha_max_dL": ch["smooth_alpha"][
                    "max_abs_dL_between_10deg"],
                "e02_template_sum_ratio": {
                    k: v["sum_ratio_mine_over_e02"]
                    for k, v in ch["e02_crosscheck"].items()
                    if k.startswith("L")},
                "analytic_power_rms": ch.get("analytic_power_check", {}).get(
                    "rms")},
               "E03 dense single-station atlas: table, checks, figures")
        return rc
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

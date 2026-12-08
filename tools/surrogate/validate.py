#!/usr/bin/env python3
"""S01 validation steps 1-2: null closure and the combined E02 amplitude.

No Geant4 is run.  Inputs are the E02 null ntuples, the E02 reference and six
void runs, the ``surrogate_inputs`` delivered with E02, and the LiDAR meshes.

Step 1 (null closure)
    The surrogate r0 = flux * acceptance * S(X) (X from aperture sub-rays) is
    migrated with K(X) and compared with the Geant4 reco map bin by bin, on
    the 3e6 full-acceptance null and on the E02 reference.  Reported: chi2
    and its p-value over occupied bins, the total normalisation, and the
    structured residual by theta and by X.

Step 2 (combined amplitude)
    For each L the paired Delta-r map is compared with the surrogate template
    mu(L).  One common amplitude is fitted jointly over the six sizes with the
    exact event-level flip covariance, in which a *move* contributes -1 to its
    source bin and +1 to its destination (the "move-corrected" variance).
    Cross-checks: per-L amplitudes, a diagonal (move-blind) variance, and the
    3x3 / 5x5 window matched filters.

Outputs: ``runs/S01_validation/`` (JSON, npz) and at most four figures
``reports/figures/S01_*.png``.
"""

from __future__ import annotations

import os
# keep BLAS/OpenMP inside the repository's <= 16 thread rule; set before numpy
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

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
sys.path.insert(0, os.path.join(ROOT, "tools/surrogate"))
sys.path.insert(0, os.path.join(ROOT, "tools/analysis"))

import void_detection as vd  # noqa: E402
from surrogate.geometry import BoxVoid, Station, load_meshes  # noqa: E402
from surrogate.kernel import build_kernel, build_msc_kernel  # noqa: E402
from surrogate.model import (StationOpacities, null_rate_map,  # noqa: E402
                             predicted_reco_map, void_template)
from surrogate.survival import fit_survival  # noqa: E402

OUT = os.path.join(ROOT, "runs/S01_validation")
FIG = os.path.join(ROOT, "reports/figures")
RESULTS = os.path.join(ROOT, "experiments/results.jsonl")
NULL_FILES = ("runs/E02_amendA/fullacc_ref/digi/tracks.npz",
              "runs/E02_fullacc_ext/digi/tracks.npz")
REFERENCE = "runs/E02_full_ref/digi/tracks.npz"
VOIDS = {2.0: "runs/E02_void_L2.0/digi/tracks.npz",
         1.5: "runs/E02_void_L1.5/digi/tracks.npz",
         1.0: "runs/E02_void_L1.0/digi/tracks.npz",
         0.7: "runs/E02_void_L0.7/digi/tracks.npz",
         0.5: "runs/E02_void_L0.5/digi/tracks.npz",
         0.3: "runs/E02_void_L0.3/digi/tracks.npz"}
VOID_Z = vd.Z_VOID_M
BIN_DEG = 3.0


# --------------------------------------------------------------- utilities

def measured_maps(paths, station):
    """(reco, truth) rate maps and the summed exposure of MIP tracks.

    The station's azimuth *and* tilt define the world -> detector map (E07);
    at zero tilt this is the historical azimuth-only arithmetic.
    """
    rec = np.zeros((station.n, station.n))
    tru = np.zeros((station.n, station.n))
    exp = 0.0
    for p in paths:
        tr = vd.load_tracks(os.path.join(ROOT, p))
        m = vd.sample_mask(tr, "mip")
        exp += float(tr["_meta"]["exposure_s"])
        rec += vd.bin_map(tr, m, station.edges, station.azimuth_deg,
                          station.tilt_deg, station.tilt_dir)
        truth = {"theta_deg": tr["theta_true_deg"],
                 "phi_deg": tr["phi_true_deg"]}
        tx_t, ty_t = vd.tan_coords(truth, m, station.azimuth_deg,
                                   station.tilt_deg, station.tilt_dir)
        tru += np.histogram2d(tx_t, ty_t,
                              bins=(station.edges, station.edges))[0]
    return rec / exp, tru / exp, exp


def closure(meas, pred, exposure, min_counts=5.0, theta=None,
            theta_max=90.0):
    """Poisson chi2, normalisation and structured residuals of a rate map."""
    from scipy.stats import chi2
    n_meas = np.asarray(meas, float) * exposure
    n_exp = np.asarray(pred, float) * exposure
    sel = (n_exp >= min_counts) & np.isfinite(n_exp)
    if theta is not None:
        sel &= (theta >= 0) & (theta < theta_max)
    chi2v = float(np.sum((n_meas[sel] - n_exp[sel]) ** 2 / n_exp[sel]))
    dof = int(sel.sum())
    frac = np.divide(n_meas - n_exp, n_exp, out=np.full_like(n_exp, np.nan),
                     where=n_exp > 0)
    # one normalisation nuisance: Poisson ML scale of the prediction
    k_norm = float(np.sum(n_meas[sel]) / np.sum(n_exp[sel])) if dof else 1.0
    ne2 = n_exp * k_norm
    chi2p = float(np.sum((n_meas[sel] - ne2[sel]) ** 2 / ne2[sel]))
    out = {"n_bins": dof, "chi2": chi2v,
           "chi2_per_dof": chi2v / max(dof, 1),
           "p_value": float(chi2.sf(chi2v, max(dof, 1))) if dof else None,
           "norm_profiled": k_norm,
           "chi2_profiled": chi2p,
           "chi2_per_dof_profiled": chi2p / max(dof - 1, 1),
           "p_value_profiled": float(chi2.sf(chi2p, max(dof - 1, 1)))
           if dof > 1 else None,
           "total_meas_hz": float(np.sum(n_meas[sel])) / exposure,
           "total_pred_hz": float(np.sum(n_exp[sel])) / exposure,
           "total_ratio_meas_over_pred": (float(np.sum(n_meas[sel]) /
                                                np.sum(n_exp[sel]))
                                          if dof else None),
           "mean_frac_residual": (float(np.average(frac[sel],
                                                   weights=n_exp[sel]))
                                  if dof else None)}
    if theta is not None:
        strata = []
        for lo, hi in ((0, 5), (5, 10), (10, 12), (12, 15), (15, 17),
                       (17, 20), (20, 25), (25, 40)):
            k = sel & (theta >= lo) & (theta < hi)
            if k.sum():
                strata.append({"theta_deg": [lo, hi],
                               "n_bins": int(k.sum()),
                               "mean_frac_residual": float(
                                   np.average(frac[k], weights=n_exp[k])),
                               "total_ratio": float(np.nansum(n_meas[k]) /
                                                    max(np.nansum(n_exp[k]),
                                                        1e-30))})
        out["by_theta"] = strata
    # 2-D structured residual: 3x3 uniform smoothing, weighted
    from scipy.ndimage import uniform_filter
    num = uniform_filter(np.nan_to_num(frac * n_exp), size=3, mode="nearest")
    den = uniform_filter(np.nan_to_num(n_exp), size=3, mode="nearest")
    sm = np.divide(num, den, out=np.full_like(num, np.nan), where=den > 0)
    mask = uniform_filter(np.nan_to_num(n_exp), size=3) > 25
    if mask.any():
        out["max_smoothed_frac_residual"] = float(np.nanmax(np.abs(sm[mask])))
    return out


def theta_profile(meas, pred, exposure, theta, edges):
    """Aggregated meas/pred ratio in fine zenith-angle bins (cut-edge check)."""
    n_meas = np.asarray(meas, float) * exposure
    n_exp = np.asarray(pred, float) * exposure
    th = np.asarray(theta, float)
    rows = []
    for lo, hi in zip(np.asarray(edges, float)[:-1],
                      np.asarray(edges, float)[1:]):
        k = (th >= lo) & (th < hi)
        m, e = float(n_meas[k].sum()), float(n_exp[k].sum())
        if e > 0:
            rows.append({"theta_deg": [float(lo), float(hi)],
                         "n_meas": m, "n_pred": e,
                         "ratio": m / e if e else None})
    return rows


def flip_covariance(a, b, nbin, exposure):
    """Exact covariance of the paired count difference from event flips.

    A vanish contributes -1 to a, an appear +1 to b, and a move a->b
    contributes -1 to a and +1 to b.  Returns ``(C, V)`` with C = V V^T/T^2.
    """
    n = nbin * nbin
    V = np.zeros((n, len(a)))
    a = np.asarray(a, np.int64)
    b = np.asarray(b, np.int64)
    ka = a >= 0
    kb = b >= 0
    V[b[kb], np.flatnonzero(kb)] += 1.0
    V[a[ka], np.flatnonzero(ka)] -= 1.0
    return V @ V.T / float(exposure) ** 2, V


def gls_amplitude(dr, mu, C, V):
    """GLS amplitude and its error on the bins where the template lives."""
    dr = np.asarray(dr, float).ravel()
    mu = np.asarray(mu, float).ravel()
    support = np.flatnonzero((V != 0).any(axis=1) |
                             (np.abs(mu) > 1e-4 * np.abs(mu).max()))
    Cs = C[np.ix_(support, support)]
    Ci = np.linalg.pinv(Cs, rcond=1e-6, hermitian=True)
    d = dr[support]
    m = mu[support]
    den = float(m @ Ci @ m)
    num = float(m @ Ci @ d)
    a = num / den if den > 0 else np.nan
    sig = 1.0 / math.sqrt(den) if den > 0 else np.nan
    chi2 = float((d - a * m) @ Ci @ (d - a * m))
    return {"a": a, "sigma": sig, "n_support": int(len(support)),
            "rank": int(np.linalg.matrix_rank(Cs)) if len(support) else 0,
            "chi2": chi2, "ndof": int(max(np.linalg.matrix_rank(Cs) - 1,
                                         1))}


def diag_amplitude(dr, mu, C):
    dr = np.asarray(dr, float).ravel()
    mu = np.asarray(mu, float).ravel()
    dg = np.diag(C)
    sel = dg > 0
    w = 1.0 / dg[sel]
    den = float(np.sum(mu[sel] ** 2 * w))
    num = float(np.sum(mu[sel] * dr[sel] * w))
    return {"a": num / den if den else np.nan,
            "sigma": 1.0 / math.sqrt(den) if den else np.nan,
            "n_bins": int(sel.sum())}


# --------------------------------------------------------------- figures

def _figures(res, S_info, k_info, station, opac, amp, maps, fig_closure):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(FIG, exist_ok=True)

    # 1. S(X)
    d = np.load(os.path.join(ROOT, "runs/E02_analysis_final/surrogate_inputs/"
                                   "survival_vs_opacity.npz"))
    op = d["opacity_mwe"]
    srel = d["survival_rel_csda"]
    serr = d["survival_rel_err"]
    n = d["n_tracks"]
    keep = np.isfinite(srel) & (n >= 5) & (op > 0)
    xs = np.linspace(max(op[keep].min(), 55), min(op[keep].max(), 115), 200)
    fig, ax = plt.subplots(figsize=(5.2, 3.8))
    ax.errorbar(op[keep], srel[keep], yerr=serr[keep], fmt=".", ms=3,
                color="0.55", lw=0.6, label="null bins (rel. CSDA)")
    S = amp["survival"]
    from surrogate.survival import csda_survival
    ax.plot(xs, amp["survival_obj"](xs) / csda_survival(xs), color="C0",
            lw=1.8, label="S(X) fit / CSDA")
    ax.axhline(S_info["csda"]["k"], color="C3", ls="--", lw=1.3,
               label="CSDA x k (constant)")
    ax.set_yscale("log")
    ax.set_xlabel("opacity X [m.w.e.]")
    ax.set_ylabel("survival / CSDA prediction")
    ax.set_title("S(X) fitted to the Geant4 null")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "S01_SX.png"), dpi=150)
    plt.close(fig)

    # 2. null closure
    fig, axs = plt.subplots(1, 3, figsize=(11.5, 3.5))
    for ax, key, title in ((axs[0], "null", "3e6 null"),
                           (axs[1], "reference", "E02 reference")):
        c = res["closure"][key]
        fd = fig_closure[key]
        sel = fd["pred"] >= 5.0
        ax.scatter(fd["meas"][sel], fd["pred"][sel], s=6, alpha=0.5)
        lim = [max(min(fd["pred"][sel].min(), fd["meas"][sel].min()), 1e-7),
               max(fd["pred"][sel].max(), fd["meas"][sel].max()) * 1.2]
        ax.plot(lim, lim, "k--", lw=0.8)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        ax.set_xlabel("surrogate rate [Hz]")
        ax.set_ylabel("Geant4 rate [Hz]")
        ax.set_title(f"{title}: chi2/dof {c['chi2_per_dof']:.2f}, "
                     f"p={c['p_value']:.3f}")
        ax.grid(alpha=0.25)
    ax = axs[2]
    for key, col in (("null", "C0"), ("reference", "C3")):
        st = res["closure"][key]["by_theta"]
        if st:
            ax.plot([0.5 * (s["theta_deg"][0] + s["theta_deg"][1])
                     for s in st],
                    [100 * s["mean_frac_residual"] for s in st],
                    "o-", color=col, label=key)
    ax.axhline(0, color="k", lw=0.8)
    ax.axhspan(-2, 2, color="0.8", alpha=0.5, label="+-2 %")
    ax.set_xlabel("theta [deg]")
    ax.set_ylabel("mean fractional residual [%]")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "S01_null_closure.png"), dpi=150)
    plt.close(fig)

    # 3. amplitude
    fig, ax = plt.subplots(figsize=(5.6, 3.9))
    Ls = sorted(amp["per_L"])
    dw = [amp["per_L"][L]["window_3x3"]["d_hz"] for L in Ls]
    mw = [amp["per_L"][L]["window_3x3"]["mu_hz"] for L in Ls]
    ew = [amp["per_L"][L]["window_3x3"]["sigma_hz"] for L in Ls]
    ax.errorbar(np.arange(len(Ls)) - 0.12, dw, yerr=ew, fmt="o", color="C3",
                label="measured (3x3)")
    ax.bar(np.arange(len(Ls)) + 0.12, mw, width=0.24, color="C0", alpha=0.7,
           label="surrogate")
    ax.set_xticks(range(len(Ls)))
    ax.set_xticklabels([f"{L:g}" for L in Ls])
    ax.set_xlabel("void side L [m]")
    ax.set_ylabel("3x3 window excess [Hz]")
    ax.axhline(0, color="k", lw=0.8)
    ax2 = ax.twinx()
    a = [amp["per_L"][L]["map"] for L in Ls]
    ax2.errorbar(np.arange(len(Ls)), [x["a"] for x in a],
                 yerr=[x["sigma"] for x in a], fmt="s", color="C2", ms=3,
                 alpha=0.7)
    ax2.set_ylabel("per-L amplitude a", color="C2")
    ax2.set_ylim(0, 6)
    ax.set_title(f"combined a = {amp['joint']['a']:.2f} "
                 f"+- {amp['joint']['sigma']:.2f} (move-corrected)")
    ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "S01_amplitude.png"), dpi=150)
    plt.close(fig)

    # 4. templates vs data for L = 2 and 1 m
    fig, axs = plt.subplots(2, 2, figsize=(8.4, 7.0))
    for row, L in enumerate((2.0, 1.0)):
        dr, mu = maps[L]
        vmax = max(np.abs(dr).max(), np.abs(mu).max())
        for col, (m, title) in enumerate(((dr, "measured"),
                                          (mu, "surrogate"))):
            ax = axs[row, col]
            im = ax.imshow(m, origin="lower", cmap="RdBu_r", vmin=-vmax,
                           vmax=vmax,
                           extent=[station.edges[0], station.edges[-1],
                                   station.edges[0], station.edges[-1]])
            ax.set_title(f"L = {L:g} m: {title}")
            ax.set_xlabel("tan x")
            ax.set_ylabel("tan y")
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "S01_templates.png"), dpi=150)
    plt.close(fig)


# --------------------------------------------------------------- main

def main():
    os.makedirs(OUT, exist_ok=True)
    t_start = time.time()
    station = Station(name="E02_sw_stairs", bin_deg=BIN_DEG, tan_max=1.0)
    terr, tun = load_meshes()

    print("fit S...", flush=True)
    S, s_info = fit_survival()
    print("build K and M...", flush=True)
    K, k_info = build_kernel()
    M, m_info = build_msc_kernel()
    print("done fits", flush=True)

    t0 = time.time()
    cache = os.path.join(OUT, "station_E02.npz")
    if os.path.exists(cache):
        z = np.load(cache)
        opac = StationOpacities.__new__(StationOpacities)
        opac.station, opac.n_ap, opac.density = station, 4, 2.3
        opac.ox, opac.oy, opac.dirs = z["ox"], z["oy"], z["dirs"]
        opac.X_sub, opac.X = z["X_sub"], z["X"]
        opac.slices = (slice(0, station.n), slice(0, station.n))
        opac.tx, opac.ty = station.cx, station.cy
        t_opac = 0.0
        print("station opacities loaded from cache", flush=True)
    else:
        print("station opacities...", flush=True)
        t0 = time.time()
        opac = StationOpacities(station, terr, tun)
        t_opac = time.time() - t0
        np.savez_compressed(cache, ox=opac.ox, oy=opac.oy, dirs=opac.dirs,
                            X_sub=opac.X_sub, X=opac.X)
        print("opacities done %.1fs" % t_opac, flush=True)
    X = opac.X
    r0 = null_rate_map(station, S, X)
    theta, _ = station.theta_phi(station.cx, station.cy)

    closure_out = {}
    fig_closure = {}
    for key, paths in (("null", NULL_FILES), ("reference", (REFERENCE,))):
        rec, tru, exp = measured_maps(paths, station)
        # the generator cut is a cut on the SAMPLED direction; the analytic r0
        # lives in that space, so the cut is applied there, then the MSc kernel
        # M (sampled -> arrival) brings the model onto the measured
        # theta_true_deg map, and K (arrival -> reco) onto the reco map.
        # (review r1 issue 1: without M the cut edge is mis-modelled)
        thmax_true = 40.0 if key == "null" else 17.0
        pred = predicted_reco_map(station, S, X, K, msc=M,
                                  theta_max_deg=thmax_true)
        thmax = 38.0 if key == "null" else 15.0
        c = closure(rec, pred["reco_hz"], exp, theta=np.degrees(theta),
                    theta_max=thmax)
        c["exposure_s"] = exp
        c["theta_max_deg"] = thmax
        c["generator_theta_max_deg"] = thmax_true
        # truth-space closure: the MSc fix is validated here (the measured
        # truth map is the arrival direction, i.e. r0 after M)
        t = closure(tru, pred["truth_hz"], exp, theta=np.degrees(theta),
                    theta_max=thmax)
        t["no_msc"] = closure(tru, null_rate_map(station, S, X,
                                                theta_max_deg=thmax_true),
                              exp, theta=np.degrees(theta), theta_max=thmax)
        c["truth_space"] = t
        # kernel-only: measured truth -> K -> reco (no analytic rate, no mask)
        c["k_only"] = closure(rec, K.apply(tru, station, X), exp,
                              theta=np.degrees(theta), theta_max=thmax)
        # 1.5 deg profile across the generator cut: truth space with and
        # without the MSc convolution, and the reco space
        e_edges = np.arange(6.0, 25.5, 1.5)
        thd = np.degrees(theta)
        c["edge_profile"] = {
            "theta_bin_deg": e_edges.tolist(),
            "truth": theta_profile(tru, pred["truth_hz"], exp, thd, e_edges),
            "truth_no_msc": theta_profile(
                tru, null_rate_map(station, S, X, theta_max_deg=thmax_true),
                exp, thd, e_edges),
            "reco": theta_profile(rec, pred["reco_hz"], exp, thd, e_edges),
            "reco_no_msc": theta_profile(
                rec, K.apply(null_rate_map(station, S, X,
                                           theta_max_deg=thmax_true),
                             station, X), exp, thd, e_edges)}
        closure_out[key] = c
        fig_closure[key] = {"meas": rec * exp, "pred": pred["reco_hz"] * exp,
                            "theta": np.degrees(theta),
                            "theta_max": thmax}
        print(f"closure {key}: chi2/dof {c['chi2_per_dof']:.3f} "
              f"p={c['p_value']:.4f} ratio {c['total_ratio_meas_over_pred']:.3f}"
              f" | truth chi2/dof {t['chi2_per_dof']:.3f} "
              f"p={t['p_value']:.4f} ratio {t['total_ratio_meas_over_pred']:.3f}",
              flush=True)

    # ---- step 2: combined amplitude -------------------------------------
    ref = vd.load_tracks(os.path.join(ROOT, REFERENCE))
    exp_ref = float(ref["_meta"]["exposure_s"])
    per_L = {}
    joint_num = joint_den = 0.0
    for L, p in VOIDS.items():
        vo = vd.load_tracks(os.path.join(ROOT, p))
        exp_v = float(vo["_meta"]["exposure_s"])
        nvoid = int(vo["_meta"]["events_generated"])
        ex = vd.excess_template(ref, vo, station.edges, "mip", exp_ref, exp_v,
                                nvoid, pair=True, paired_err=True)
        t0 = time.time()
        print("template L", L, flush=True)
        tpl = void_template(station, BoxVoid((0, 0, VOID_Z), L, yaw_deg=61.0),
                            S, K, opac, n_ang=4, msc=M)
        t_tpl = time.time() - t0
        mu = tpl["mu_hz"]
        rng = tpl["x_range"]
        if rng["outside_fraction"] > 0:
            print(f"  L={L}: S(X) extrapolated in "
                  f"{100 * rng['outside_fraction']:.1f} % of evaluations "
                  f"(valid {rng['x_valid_mwe'][0]:.1f}-"
                  f"{rng['x_valid_mwe'][1]:.1f} m.w.e.)", flush=True)
        a, b = ex["flip_a"], ex["flip_b"]
        print("covariance L", L, flush=True)
        C, V = flip_covariance(a, b, station.n, exp_v)
        fit = gls_amplitude(ex["dr"], mu, C, V)
        diag = diag_amplitude(ex["dr"], mu, C)
        win = {}
        for rad, key in ((1, "3x3"), (2, "5x5")):
            ij = (station.central, station.central)
            w = vd.window_flip_error(a, b, (station.n, station.n), ij, rad,
                                     exp_v)
            sl = (slice(station.central - rad, station.central + rad + 1),) * 2
            d_hz = float(ex["dr"][sl].sum())
            m_hz = float(mu[sl].sum())
            s_hz = float(w["err_hz"])
            win[key] = {"d_hz": d_hz, "mu_hz": m_hz, "sigma_hz": s_hz,
                        "z": (d_hz - m_hz) / s_hz if s_hz else None,
                        "crossers": w["crossers"]}
        per_L[L] = {"map": fit, "diag": diag, "window_3x3": win["3x3"],
                    "window_5x5": win["5x5"], "dr": ex["dr"], "mu": mu,
                    "dx_eff_centre": float(tpl["dx_eff_mwe"][
                        station.central - tpl["window"][0].start,
                        station.central - tpl["window"][1].start]),
                    "x_range": rng, "msc": tpl["msc"],
                    "template_seconds_cached": t_tpl,
                    "n_flips": int(len(a)),
                    "n_vanish": int(np.sum((np.asarray(a) >= 0) &
                                           (np.asarray(b) < 0))),
                    "n_appear": int(np.sum((np.asarray(a) < 0) &
                                           (np.asarray(b) >= 0))),
                    "n_move": int(np.sum((np.asarray(a) >= 0) &
                                         (np.asarray(b) >= 0)))}
        dr = ex["dr"].ravel()
        support = np.flatnonzero((V != 0).any(axis=1) |
                                 (np.abs(mu.ravel()) >
                                  1e-4 * np.abs(mu).max()))
        Ci = np.linalg.pinv(C[np.ix_(support, support)], rcond=1e-6,
                            hermitian=True)
        m = mu.ravel()[support]
        joint_num += float(m @ Ci @ dr[support])
        joint_den += float(m @ Ci @ m)
        print(f"L={L}: a={fit['a']:.2f}+-{fit['sigma']:.2f} "
              f"window z={win['3x3']['z']:.2f} flips={len(a)}")

    joint = {"a": joint_num / joint_den,
             "sigma": 1.0 / math.sqrt(joint_den),
             "n_sizes": len(per_L),
             "variance": "exact event-level flip covariance (moves: -1/+1)",
             "note": "one common amplitude over the six E02 sizes"}

    amp = {"per_L": per_L, "joint": joint,
           "survival": s_info, "kernel": k_info, "msc": m_info,
           "survival_obj": S, "csda_obj": None}

    # CSDA comparison object (constant x CSDA)
    from surrogate.survival import SurvivalModel
    amp["csda_obj"] = SurvivalModel("csda", {}, S.x_min, S.x_max, 1, 0.0,
                                    csda_k=s_info["csda"]["k"])

    # speed: warm template on the cached station map (the E03/E06 dense-grid
    # case).  The cold cost is derived from the full-map ray count, so this
    # validation does not re-ray-trace a window on a loaded machine.
    box = BoxVoid((0, 0, VOID_Z), 4.0, yaw_deg=61.0)
    sx, sy = station.window(0.0, 0.0, 7)
    n_window_rays = (sx.stop - sx.start) * (sy.stop - sy.start) * 16
    t0 = time.time()
    _ = void_template(station, box, S, K, opac, n_ang=4, msc=M)
    t_tpl = time.time() - t0
    full_nominal = t_opac if t_opac else 10.0
    t_ray_est = full_nominal * n_window_rays / (station.n * station.n * 16)
    speed = {"window_bins": int((sx.stop - sx.start) * (sy.stop - sy.start)),
             "window_ray_trace_seconds_derived": t_ray_est,
             "cached_station_template_seconds": t_tpl,
             "cold_total_seconds": t_ray_est + t_tpl,
             "full_station_map_seconds": (t_opac if t_opac else None),
             "full_station_map_cached": bool(t_opac == 0.0),
             "target_seconds": 1.0,
             "note": "cold = new station window must be ray traced; warm = "
                     "station map cached (the E03/E06 dense-grid case)"}

    # per-L maps are large; keep them in npz, not JSON
    npz = {}
    for L, d in per_L.items():
        npz[f"dr_{L:g}"] = d["dr"]
        npz[f"mu_{L:g}"] = d["mu"]
    np.savez_compressed(os.path.join(OUT, "templates_and_maps.npz"), **npz)
    maps = {L: (per_L[L]["dr"], per_L[L]["mu"]) for L in per_L}
    for L, d in per_L.items():
        for key in ("dr", "mu"):
            d.pop(key)
    res = {"created": dt.datetime.now(dt.timezone.utc).isoformat(
               timespec="seconds"),
           "station": station.as_dict(),
           "survival": s_info, "kernel": k_info, "msc_kernel": m_info,
           "closure": closure_out,
           "amplitude": {k: v for k, v in amp.items()
                         if not k.endswith("_obj")},
           "speed": speed,
           "inputs": {"null": list(NULL_FILES), "reference": REFERENCE,
                      "voids": {str(k): v for k, v in VOIDS.items()},
                      "surrogate_inputs": "runs/E02_analysis_final/"
                                          "surrogate_inputs"}}
    with open(os.path.join(OUT, "validation.json"), "w") as f:
        json.dump(res, f, indent=2, default=float)
        f.write("\n")

    _figures(res, s_info, k_info, station, opac, amp, maps, fig_closure)

    # ---- records --------------------------------------------------------
    def record(run_id, params, metrics, notes):
        rec = {"run_id": run_id, "exp_id": "S01",
               "timestamp": dt.datetime.now(dt.timezone.utc).isoformat(
                   timespec="seconds"),
               "kind": "analysis (no particle transport)",
               "hardware": {"host": socket.gethostname(), "threads": 1},
               "params": params, "metrics": metrics, "status": "ok",
               "artifacts": {"dir": "runs/S01_validation",
                             "json_sha256": _sha(
                                 os.path.join(OUT, "validation.json"))},
               "notes": notes}
        # idempotent and concurrency-safe: a re-run replaces its own record,
        # and the rewrite holds an exclusive lock so a driver appending a run
        # record at the same moment is not lost.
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

    record("S01_surrogate_fit",
           {"command": "uv run python tools/surrogate/validate.py",
            "survival_fit": "monotone log-S vs log X (quadratic if monotone)",
            "kernel": "arrival->reco K + sampled->arrival MSc M, empirical "
                      "2-D tan histograms at the station bin width",
            "station": station.as_dict(),
            "bin_deg": BIN_DEG, "tan_max": 1.0},
           {"n_null_tracks": s_info["n_bins_fitted"],
            "S_x_range_mwe": s_info["x_range_mwe"],
            "S_x_valid_mwe": s_info["x_valid_mwe"],
            "S_slope_b": s_info["fit"]["params"]["b"],
            "kernel_sigma_deg_2d": k_info["sigma_deg_2d"],
            "msc_sigma_deg_2d": m_info["sigma_deg_2d"],
            "msc_tail_fraction": m_info["tail_fraction"],
            "kernel_tail_fraction": k_info["tail_fraction"],
            "error_scale": s_info["error_scale"]},
           "S01 forward-model fit; S from the 3e6 E02 null, K and M from the "
           "same null (review r1 issue 1: MSc-convolved source map); no Geant4 "
           "run")
    record("S01_validation",
           {"command": "uv run python tools/surrogate/validate.py",
            "step1": "null closure on the 3e6 null and the E02 reference, "
                     "truth space (M) and reco space (K after M)",
            "step2": "one common amplitude over the six E02 sizes, exact "
                     "flip covariance (moves -1/+1)",
            "inputs": {"null": list(NULL_FILES), "reference": REFERENCE}},
           {"null_chi2_per_dof": closure_out["null"]["chi2_per_dof"],
            "null_p_value": closure_out["null"]["p_value"],
            "null_truth_chi2_per_dof": closure_out["null"]["truth_space"][
                "chi2_per_dof"],
            "null_truth_p_value": closure_out["null"]["truth_space"]["p_value"],
            "reference_chi2_per_dof": closure_out["reference"]["chi2_per_dof"],
            "reference_p_value": closure_out["reference"]["p_value"],
            "reference_truth_chi2_per_dof": closure_out["reference"][
                "truth_space"]["chi2_per_dof"],
            "reference_truth_p_value": closure_out["reference"][
                "truth_space"]["p_value"],
            "combined_a": joint["a"], "combined_sigma_a": joint["sigma"],
            "S_x_valid_mwe": s_info["x_valid_mwe"],
            "template_seconds_cached": speed[
                "cached_station_template_seconds"]},
           "S01 validation steps 1-2 with the MSc-convolved source map; "
           "results in runs/S01_validation and reports/figures/S01_*.png")
    print("wrote", os.path.relpath(OUT, ROOT), "in %.1f s"
          % (time.time() - t_start))


def _sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


if __name__ == "__main__":
    main()

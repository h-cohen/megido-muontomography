#!/usr/bin/env python3
"""E01 generator-defocusing quantification (review r2 issue 1 / blocker).

Quantifies, WITHOUT any new Geant4 run, how much the 368 m generation
stand-off suppresses the rate at the detector:

(i)  open-sky run R4: fraction of generated muons that cross >=1 / all four
     layers, observed vs a pure straight-line geometric Monte Carlo of the
     same generator (same disk, same flux-sampled directions);
(ii) rock run R3: absolute simulated 4-of-4 truth rate per (theta, phi) bin
     vs the analytic prediction flux x P(E > E_cut) x geometric acceptance,
     giving a loss-factor map and its dependence on opacity / E_cut;
(iii) the deflection and lateral-displacement evidence (arrival direction at
     the envelope vs the generated direction, Highland expectation).

Definitions and validity labels are written into the JSON.  Nothing here
changes `sim/`, `build/` or the runs; it reads `tracks.npz` + `rays_g4.csv`.

Usage:
    uv run python tools/analysis/e01_defocus.py \
        --sky runs/E01_R4/digi_as_fitted/tracks.npz \
        --rock runs/E01_R3/digi_as_fitted/tracks.npz \
        --rays runs/E01_pilot_s2_g4check/rays_g4.csv \
        -o runs/E01_analysis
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
sys.path.insert(0, HERE)

import e01_maps as em  # noqa: E402

X0_AIR_M = 304.9          # radiation length of dry air [m] (PDG)
HIGHLAND_MEV = 13.6


# ------------------------------------------------------------------ helpers


def read_cfg(path):
    out = {}
    with open(path) as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if not line or "=" not in line:
                continue
            k, v = (x.strip() for x in line.split("=", 1))
            try:
                out[k] = int(v)
            except ValueError:
                try:
                    out[k] = float(v)
                except ValueError:
                    out[k] = v
    return out


def load_tracks(path):
    with np.load(path, allow_pickle=False) as d:
        out = {k: np.asarray(d[k]) for k in d.files}
    out["_meta"] = json.loads(str(out.pop("meta")[0]))
    return out


def theta_marginal_cdf(theta_max_deg, e_min_gev, n_t=360, n_e=400):
    """Generator theta marginal (same quadrature as MuonFlux.cc)."""
    th = np.linspace(0.0, math.radians(theta_max_deg), n_t + 1)
    log_e = np.linspace(math.log(e_min_gev), math.log(em.FLUX_EMAX_GEV),
                        n_e + 1)
    e0, e1 = np.exp(log_e[:-1]), np.exp(log_e[1:])
    emid = np.sqrt(e0 * e1)
    c = np.cos(0.5 * (th[:-1] + th[1:]))
    w = np.array([float(np.sum(em.muon_intensity(emid, cc) * (e1 - e0)))
                  for cc in c])
    d_cos = -np.diff(np.cos(th))
    pdf = w * d_cos * 2.0 * math.pi
    return 0.5 * (th[:-1] + th[1:]), pdf / pdf.sum()


def sample_generator(n, cfg, rng):
    """Replicate PrimaryGeneratorAction: sky vector, disk start, direction."""
    th_centers, pdf = theta_marginal_cdf(cfg["gen_theta_max_deg"],
                                         cfg["gen_emin_gev"])
    # inverse CDF on the bin centres (piecewise-linear theta, within-bin
    # uniform in cos(theta) as in MuonFlux::Sample)
    cdf = np.r_[0.0, np.cumsum(pdf)]
    cdf /= cdf[-1]
    th = np.interp(rng.random(n), cdf, np.r_[0.0, th_centers])
    th = np.clip(th, 0.0, math.radians(cfg["gen_theta_max_deg"]))
    ph = 2.0 * math.pi * rng.random(n)
    sky = np.column_stack([np.sin(th) * np.sin(ph),
                           np.sin(th) * np.cos(ph),
                           np.cos(th)])
    # e1 = sky.orthogonal().unit(), e2 = sky x e1 (Geant4 orthogonal())
    e1 = np.empty_like(sky)
    for i in range(n):
        v = sky[i]
        a = np.abs(v).argmin()
        ax = np.zeros(3)
        ax[a] = 1.0
        e1[i] = np.cross(v, ax)
    e1 /= np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(sky, e1)
    r = cfg["gen_disk_radius"] * np.sqrt(rng.random(n))
    a = 2.0 * math.pi * rng.random(n)
    start = (cfg["gen_radius"] * sky
             + (r * np.cos(a))[:, None] * e1
             + (r * np.sin(a))[:, None] * e2)
    return th, ph, sky, start


def detector_frame(v, az_deg):
    """World -> detector frame (rdet = rotateZ(-az)); same as DetectorConstruction."""
    a = math.radians(az_deg)
    c, s = math.cos(a), math.sin(a)
    out = np.array(v, dtype=float).copy()
    out[..., 0] = c * v[..., 0] - s * v[..., 1]
    out[..., 1] = s * v[..., 0] + c * v[..., 1]
    return out


def layer_rectangles(cfg):
    """(z_centre, x_half, y_half) of the four bar layers (detector frame)."""
    dz = cfg["det_origin_offset_z"]
    half_w = (cfg["det_n_bars"] + 1) * cfg["det_bar_width"] / 4.0  # 0.192 m
    half_l = cfg["det_bar_length"] / 2.0                      # 0.200 m
    out = []
    for k in range(int(cfg["det_n_layers"])):
        zc = cfg[f"det_layer_z_{k}"] + dz + cfg["det_bar_height"] / 2.0
        is_x = cfg["det_layer_dirs"][k] == "X"
        out.append((zc, half_w if is_x else half_l,
                    half_l if is_x else half_w))
    return out


def intersect_layers(start_d, dir_d, layers):
    """Boolean (n, 4) line-crossing of each layer rectangle + impact points."""
    n = start_d.shape[0]
    hit = np.zeros((n, len(layers)), dtype=bool)
    impact = np.full((n, len(layers), 2), np.nan)
    for k, (zc, hx, hy) in enumerate(layers):
        t = (zc - start_d[:, 2]) / dir_d[:, 2]
        x = start_d[:, 0] + t * dir_d[:, 0]
        y = start_d[:, 1] + t * dir_d[:, 1]
        inside = (t > 0) & (np.abs(x) <= hx) & (np.abs(y) <= hy)
        hit[:, k] = inside
        impact[inside, k, 0] = x[inside]
        impact[inside, k, 1] = y[inside]
    return hit, impact


def bin_index(values, edges):
    return np.clip(np.digitize(values, edges) - 1, 0, len(edges) - 2)


def trajectory_per_bin(rays_path, theta_edges, phi_edges):
    r = np.genfromtxt(rays_path, delimiter=",", names=True)
    it = bin_index(r["theta_deg"], theta_edges)
    ip = bin_index(r["phi_deg"], phi_edges)
    n_t, n_p = len(theta_edges) - 1, len(phi_edges) - 1
    rock = np.full((n_t, n_p), np.nan)
    tun = np.full((n_t, n_p), np.nan)
    for i in range(n_t):
        for j in range(n_p):
            m = (it == i) & (ip == j)
            if m.any():
                rock[i, j] = float(np.mean(r["rock_m"][m]))
                tun[i, j] = float(np.mean(r["tunnel_m"][m]))
    return rock, tun


def survival_above(x_g_cm2, cos_theta, e_floor_gev, e_min_gev=0.2, n_e=400):
    """P(E > E_cut(x)) conditional on the generator floor E > e_floor."""
    x = np.atleast_1d(np.asarray(x_g_cm2, dtype=float))
    c = np.atleast_1d(np.asarray(cos_theta, dtype=float))
    e_cut = em.energy_for_range_g_cm2(x)
    log_e = np.linspace(math.log(e_min_gev), math.log(em.FLUX_EMAX_GEV),
                        n_e + 1)
    e0, e1 = np.exp(log_e[:-1]), np.exp(log_e[1:])
    emid = np.sqrt(e0 * e1)
    out = np.zeros(len(x))
    for k in range(len(x)):
        i = em.muon_intensity(emid, c[k])
        above = emid >= max(e_cut[k], e_floor_gev)
        base = emid >= e_floor_gev
        out[k] = (float(np.sum(i[above] * (e1 - e0)[above]))
                  / float(np.sum(i[base] * (e1 - e0)[base])))
    return out


# --------------------------------------------------------------- plotting


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def plot_sky(res, out):
    plt = _plt()
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    lab = ["reaches >=1 layer", "crosses all 4 layers"]
    obs = [res["sky"]["frac_any_observed"], res["sky"]["frac_4_observed"]]
    geo = [res["sky"]["frac_any_geometric"], res["sky"]["frac_4_geometric"]]
    x = np.arange(2)
    axs[0].bar(x - 0.2, geo, 0.4, label="straight-line geometry", color="#888")
    axs[0].bar(x + 0.2, obs, 0.4, label="R4 sky (G4, defocused)",
               color="#c33")
    axs[0].set_xticks(x, lab, fontsize=9)
    axs[0].set_ylabel("fraction of generated muons")
    axs[0].legend(fontsize=8)
    axs[0].set_title("R4 sky: generated -> detector (2M generated)")
    axs[0].grid(alpha=0.3, axis="y")
    d = res["deflection"]["sky"]["bins"]
    e = np.array([b["e_gev"] for b in d])
    med = np.array([b["median_deg"] for b in d])
    lo = np.array([b["p16_deg"] for b in d])
    hi = np.array([b["p84_deg"] for b in d])
    axs[1].errorbar(e, med, yerr=[med - lo, hi - med], fmt="o-", label="R3 data")
    ee = np.logspace(np.log10(max(e.min(), 0.3)), np.log10(e.max()), 50)
    axs[1].plot(ee, res["deflection"]["sky"]["highland_air_deg_at_1gev"] / ee,
                "k--",
                label=r"Highland $\propto 1/p$")
    axs[1].set(xscale="log", yscale="log", xlabel="generated E [GeV]",
               ylabel="deflection from generated direction [deg]",
               title="air-scattering deflection, R4 sky")
    axs[1].grid(alpha=0.3, which="both")
    axs[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig_defocus_sky.png"), dpi=110)
    plt.close(fig)


def plot_loss(res, theta_edges, phi_edges, out):
    plt = _plt()
    m = np.array(res["rock"]["loss_map"])
    tb = np.array(theta_edges)
    pb = np.array(phi_edges)
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.2))
    im = axs[0].imshow(m.T, origin="lower", aspect="auto", cmap="inferno",
                       extent=[tb[0], tb[-1], pb[0], pb[-1]], vmin=0, vmax=1)
    axs[0].set(xlabel="true zenith theta [deg]", ylabel="generated phi [deg]",
               title="R3 4-of-4 truth rate / analytic prediction")
    fig.colorbar(im, ax=axs[0], label="loss factor")
    prof = res["rock"]["loss_vs_theta"]
    axs[1].plot(prof["theta_deg"], prof["loss"], "o-", label="loss factor")
    axs[1].axhline(1.0, color="k", lw=0.5)
    axs[1].set(xlabel="true theta [deg]", ylabel="loss factor",
               title="loss vs theta (all phi)")
    axs[1].grid(alpha=0.3)
    axs[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig_defocus_lossmap.png"), dpi=110)
    plt.close(fig)


def plot_opacity(res, out):
    plt = _plt()
    prof = res["rock"]["loss_vs_opacity"]
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    axs[0].errorbar(prof["opacity_mwe"], prof["loss"],
                    yerr=[np.array(prof["loss"]) - np.array(prof["err_lo"]),
                          np.array(prof["err_hi"]) - np.array(prof["loss"])],
                    fmt="o-")
    axs[0].set(xlabel="mean overburden opacity [m.w.e.]",
               ylabel="loss factor (sim / analytic)",
               title="loss vs opacity (R3, raises with scattering)")
    axs[0].grid(alpha=0.3)
    axs[1].plot(prof["e_cut_gev"], prof["loss"], "s-", color="#7a3")
    axs[1].set(xlabel="mean E_cut [GeV]", ylabel="loss factor",
               title="loss vs required energy")
    axs[1].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig_defocus_opacity.png"), dpi=110)
    plt.close(fig)


# --------------------------------------------------------------------- main


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sky", required=True)
    ap.add_argument("--rock", required=True)
    ap.add_argument("--rays", required=True)
    ap.add_argument("--config", default=os.path.join(
        ROOT, "configs/geometry/sw_stairs_15m_az61_full.cfg"))
    ap.add_argument("--n-mc", type=int, default=2_000_000)
    ap.add_argument("--theta-max", type=float, default=81.0)
    ap.add_argument("--dtheta", type=float, default=5.0)
    ap.add_argument("--dphi", type=float, default=10.0)
    ap.add_argument("-o", "--out", default=os.path.join(ROOT,
                                                        "runs/E01_analysis"))
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    cfg = read_cfg(args.config)
    rng = np.random.default_rng(20261204)
    tb = em._edges(0.0, args.theta_max, args.dtheta)
    pb = em._edges(0.0, 360.0, args.dphi)
    tcen = 0.5 * (tb[:-1] + tb[1:])
    tons = cfg["gen_disk_radius"] * 1e2            # cm
    s_disk = math.pi * tons ** 2

    result = {"meta": {
        "title": "E01 generator-defocusing quantification",
        "validity": {
            "BIASED_pending_generator_fix": [
                "absolute rate (R3, R4)", "acceptance A(theta,phi)",
                "transmission rock/sky (R4-based)", "E_min truncation check "
                "(R5, confounded)", "absolute 4-of-4 truth rate"],
            "VALID_unaffected": [
                "per-track angular resolution", "R3/R2 tunnel rate ratio "
                "(same E_cut both sides)", "detector model / digitisation",
                "sim-vs-measured observable shapes", "geometry and "
                "overburden/opacity maps"],
        },
        "generator": {"gen_radius_m": cfg["gen_radius"],
                      "gen_disk_radius_m": cfg["gen_disk_radius"],
                      "theta_max_deg": args.theta_max,
                      "emin_rock_gev": cfg["gen_emin_gev"],
                      "air_path_approx_m": cfg["gen_radius"],
                      "x0_air_m": X0_AIR_M,
                      "x0_paths": cfg["gen_radius"] / X0_AIR_M},
        "geometric_model": "straight lines from the generator disk through the "
                           "four 0.384 x 0.400 m bar-layer rectangles "
                           "(detector frame, layer z from the config); no "
                           "scattering, no material",
        "prediction_rock": "rate = flux * S_disk * P_gen(bin) * "
                           "<geom. 4-layer crossing> * P(E > max(E_cut, "
                           "gen_emin)); E_cut from the CSDA range at the "
                           "straight-line rock length of rays_g4.csv",
        "arrays_note": "all maps are [theta_index, phi_index]",
    }}

    # ------------------------------------------------ geometric Monte Carlo
    th, ph, sky, start = sample_generator(args.n_mc, cfg, rng)
    az = cfg["det_azimuth_y_deg"]
    dir_world = -sky
    start_d = detector_frame(start, az)
    dir_d = detector_frame(dir_world, az)
    layers = layer_rectangles(cfg)
    hit, impact = intersect_layers(start_d, dir_d, layers)
    n_any = int(hit.any(axis=1).sum())
    n_4 = int(hit.all(axis=1).sum())
    # footprint at the detector centre plane (z = 0), detector frame
    t0 = (0.0 - start_d[:, 2]) / dir_d[:, 2]
    x0 = start_d[:, 0] + t0 * dir_d[:, 0]
    y0 = start_d[:, 1] + t0 * dir_d[:, 1]
    rho = np.hypot(x0, y0)[hit.any(axis=1)]
    result["geometry"] = {
        "n_mc": args.n_mc,
        "p_any_layer": n_any / args.n_mc,
        "p_4layers": n_4 / args.n_mc,
        "p_4layers_given_any": n_4 / max(n_any, 1),
        "radius68_impact_m": float(np.percentile(rho, 68)),
        "radius95_impact_m": float(np.percentile(rho, 95)),
        "disk_area_cm2": s_disk,
    }
    # geometric acceptance per theta bin (cm^2): P(4 | theta) * S_disk
    it = bin_index(np.degrees(th), tb)
    acc_geo = np.zeros(len(tb) - 1)
    acc_geo_any = np.zeros(len(tb) - 1)
    for i in range(len(tb) - 1):
        m = it == i
        if m.any():
            acc_geo[i] = hit.all(axis=1)[m].mean() * s_disk
            acc_geo_any[i] = hit.any(axis=1)[m].mean() * s_disk
    result["geometry"]["theta_deg"] = tcen
    result["geometry"]["acceptance_4layer_cm2"] = acc_geo
    result["geometry"]["acceptance_any_cm2"] = acc_geo_any

    # ------------------------------------------------------------- (i) sky
    sky_tr = load_tracks(args.sky)
    n_gen_sky = float(sky_tr["_meta"]["events_generated"])
    n_any_obs = int((sky_tr["n_layers_primary"] >= 1).sum())
    n_4_obs = int((sky_tr["n_layers_primary"] >= 4).sum())
    n_4_light = int((sky_tr["n_layers_phys"] >= 4).sum())
    result["sky"] = {
        "run": os.path.relpath(args.sky, ROOT),
        "events_generated": n_gen_sky,
        "exposure_s": float(sky_tr["_meta"]["exposure_s"]),
        "n_any_primary": n_any_obs,
        "n_4primary": n_4_obs,
        "n_4any_light": n_4_light,
        "frac_any_observed": n_any_obs / n_gen_sky,
        "frac_4_observed": n_4_obs / n_gen_sky,
        "frac_any_geometric": n_any / args.n_mc,
        "frac_4_geometric": n_4 / args.n_mc,
        "loss_factor_any": (n_any_obs / n_gen_sky) / (n_any / args.n_mc),
        "loss_factor_4": ((n_4_obs / n_gen_sky) / (n_4 / args.n_mc)
                          if n_4 else None),
        "validity": "BIASED absolute (this is the defocusing measurement); "
                    "the GEOMETRIC column is valid",
    }

    rock_tr = load_tracks(args.rock)

    # ---------------------------------------------------- (iii) deflection
    def deflection_stats(tr, label, air_only):
        th0 = np.radians(tr["theta0_deg"].astype(float))
        ph0 = np.radians(tr["phi0_deg"].astype(float))
        th1 = np.radians(tr["theta_true_deg"].astype(float))
        ph1 = np.radians(tr["phi_true_deg"].astype(float))
        s0 = np.column_stack([np.sin(th0) * np.sin(ph0),
                              np.sin(th0) * np.cos(ph0), np.cos(th0)])
        s1 = np.column_stack([np.sin(th1) * np.sin(ph1),
                              np.sin(th1) * np.cos(ph1), np.cos(th1)])
        e1 = np.empty_like(s0)
        for i in range(len(s0)):
            v = s0[i]
            ax = np.zeros(3)
            ax[np.abs(v).argmin()] = 1.0
            e1[i] = np.cross(v, ax)
        e1 /= np.linalg.norm(e1, axis=1)[:, None]
        e2 = np.cross(s0, e1)
        d = s1 - s0
        c1 = np.abs(np.sum(d * e1, axis=1))
        c2 = np.abs(np.sum(d * e2, axis=1))
        space = np.degrees(np.arccos(np.clip(np.sum(s0 * s1, axis=1), -1, 1)))
        e_gen = tr["E0_GeV"].astype(float)
        e_bins = [0.2, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 1e9]
        db = []
        for lo, hi in zip(e_bins[:-1], e_bins[1:]):
            m = (e_gen >= lo) & (e_gen < hi) & np.isfinite(space)
            if m.sum() < 5:
                continue
            db.append({
                "e_lo_gev": lo, "e_hi_gev": min(hi, 1e4),
                "e_gev": float(np.median(e_gen[m])), "n": int(m.sum()),
                "median_deg": float(np.median(space[m])),
                "p16_deg": float(np.percentile(space[m], 16)),
                "p84_deg": float(np.percentile(space[m], 84)),
                "p95_deg": float(np.percentile(space[m], 95)),
                "rms_proj_deg": float(np.degrees(math.sqrt(
                    0.5 * (np.mean(c1[m] ** 2) + np.mean(c2[m] ** 2))))),
                "highland_proj_deg": float(np.degrees(
                    HIGHLAND_MEV / 1e3 / max(np.median(e_gen[m]), 0.1)
                    * math.sqrt(cfg["gen_radius"] / X0_AIR_M))),
            })
        high_1 = float(np.degrees(HIGHLAND_MEV / 1e3 * math.sqrt(
            cfg["gen_radius"] / X0_AIR_M)))
        return {
            "run": os.path.relpath(tr["_meta"]["sim"]
                                   if "sim" in tr["_meta"] else label, ROOT),
            "label": label,
            "note": ("arrival direction at envelope entry minus the generated "
                     "direction (theta0, phi0); components projected on the "
                     "two axes transverse to the generated direction"),
            "dominated_by": ("air scattering only (sky run, no rock)"
                             if air_only else
                             "multiple scattering in rock + air; the rock "
                             "contribution is physical and dominates"),
            "n": int(np.isfinite(space).sum()),
            "median_deg_all": float(np.nanmedian(space)),
            "p68_deg_all": float(np.nanpercentile(space, 68)),
            "p95_deg_all": float(np.nanpercentile(space, 95)),
            "rms_proj_deg_all": float(np.degrees(math.sqrt(
                0.5 * (np.nanmean(c1 ** 2) + np.nanmean(c2 ** 2))))),
            "highland_air_deg_at_1gev": high_1,
            "median_e_gev": float(np.median(e_gen)),
            "bins": db,
        }

    sky_def = deflection_stats(sky_tr, "R4 sky (air only)", True)
    rock_def = deflection_stats(rock_tr, "R3 rock + air", False)
    # lateral spread of the beam from air scattering: sigma_x ~ theta68*L/sqrt(3)
    def lateral(m, e_med):
        return float(np.radians(m) * cfg["gen_radius"] / math.sqrt(3.0))
    sky_def["lateral_rms_m_from_p68"] = lateral(sky_def["p68_deg_all"],
                                                sky_def["median_e_gev"])
    rock_def["lateral_rms_m_from_p68"] = lateral(rock_def["p68_deg_all"],
                                                 rock_def["median_e_gev"])
    # analytic beam spot: sigma_x(E) = highland_1gev/p * L/sqrt(3)
    e_s = np.logspace(-1, 2, 200)
    sig_x = (np.radians(sky_def["highland_air_deg_at_1gev"]) / e_s
             * cfg["gen_radius"] / math.sqrt(3.0))
    result["deflection"] = {
        "sky": sky_def,
        "rock": rock_def,
        "air_beam_spot": {
            "sigma_x_m_at_gev": {str(round(float(e), 3)): float(v)
                                 for e, v in zip(e_s[::20], sig_x[::20])},
            "formula": "sigma_x = 0.856 deg / p(GeV) * 368 m / sqrt(3) "
                       "(Highland, 1.29 X0 of air)",
            "detector_scale_m": [0.20, 0.479],
            "note": "the beam spot exceeds the 0.20 m detector half-size "
                    "below ~9 GeV and the 0.479 m generation disk below "
                    "~3.5 GeV; this is the mechanism of the observed loss",
        },
        "validity": "deflection and beam spot are derived from the simulation "
                    "/ generator geometry; they explain (do not correct) the "
                    "rate bias",
    }

    # ------------------------------------------------------- (ii) R3 rate
    rock_m, tun_m = trajectory_per_bin(args.rays, tb, pb)
    x_carve = em.RHO_ROCK * rock_m * 100.0
    e_floor = float(cfg["gen_emin_gev"])
    costh_b = np.cos(np.radians(tcen))[:, None]
    s_prob = survival_above(x_carve.ravel(),
                            np.repeat(costh_b, rock_m.shape[1], axis=1).ravel(),
                            e_floor).reshape(rock_m.shape)
    p_bin = em.angular_probability(tb, pb, e_floor, args.theta_max)
    p_bin = p_bin / p_bin.sum()
    n_gen_rock = float(rock_tr["_meta"]["events_generated"])
    t_rock = float(rock_tr["_meta"]["exposure_s"])
    # geometric 4-layer crossing fraction per (theta, phi) bin
    ith = bin_index(np.degrees(th), tb)
    iph = bin_index(np.degrees(ph), pb)
    g4 = np.zeros((len(tb) - 1, len(pb) - 1))
    g4_flat = hit.all(axis=1)
    cnt = np.zeros_like(g4)
    np.add.at(g4, (ith, iph), g4_flat.astype(float))
    np.add.at(cnt, (ith, iph), 1.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        g4 = np.where(cnt > 0, g4 / np.maximum(cnt, 1), np.nan)
    pred_rate = (n_gen_rock / t_rock) * p_bin * g4 * s_prob
    # observed truth 4-of-4 rate, binned by GENERATED direction
    m4 = rock_tr["n_layers_primary"] >= 4
    ith_r = bin_index(rock_tr["theta0_deg"].astype(float), tb)
    iph_r = bin_index(rock_tr["phi0_deg"].astype(float) % 360.0, pb)
    c4 = np.zeros_like(g4)
    np.add.at(c4, (ith_r, iph_r), m4.astype(float))
    rate_obs = c4 / t_rock
    with np.errstate(invalid="ignore", divide="ignore"):
        loss = np.where((pred_rate > 0) & (c4 > 0), rate_obs / pred_rate,
                        np.nan)
    total_obs = float(np.nansum(rate_obs))
    total_pred = float(np.nansum(pred_rate))
    # loss vs theta
    prof_t = {"theta_deg": tcen.tolist(), "loss": [], "n": []}
    for i in range(len(tcen)):
        m = np.isfinite(loss[i]) & (c4[i] > 0)
        prof_t["loss"].append(float(np.nansum(rate_obs[i][m])
                                    / np.nansum(pred_rate[i][m]))
                              if m.any() else None)
        prof_t["n"].append(int(c4[i].sum()))
    # loss vs opacity / E_cut (bins over all analysis cells)
    op = em.RHO_ROCK * rock_m                # m.w.e. = rho[g/cm3] * L[m]
    op_edges = np.array([40., 60., 80., 100., 120., 150., 200., 400.])
    prof_o = {"opacity_mwe": [], "e_cut_gev": [], "loss": [],
              "err_lo": [], "err_hi": [], "n_tot": [], "n_cells": []}
    for lo, hi in zip(op_edges[:-1], op_edges[1:]):
        m = (op >= lo) & (op < hi) & (c4 > 0) & (pred_rate > 0)
        if m.sum() < 2:
            continue
        po = float(np.nansum(pred_rate[m]))
        co = float(np.nansum(rate_obs[m]))
        # Poisson error on the observed counts
        n_obs = float(c4[m].sum())
        sig = math.sqrt(n_obs) / max(t_rock, 1)
        prof_o["opacity_mwe"].append(float(np.mean(op[m])))
        prof_o["e_cut_gev"].append(float(np.mean(
            em.energy_for_range_g_cm2(x_carve[m]))))
        prof_o["loss"].append(co / po)
        prof_o["err_lo"].append((co - sig) / po)
        prof_o["err_hi"].append((co + sig) / po)
        prof_o["n_tot"].append(int(n_obs))
        prof_o["n_cells"].append(int(m.sum()))
    result["rock"] = {
        "run": os.path.relpath(args.rock, ROOT),
        "events_generated": n_gen_rock, "exposure_s": t_rock,
        "n_4fold_truth": int(m4.sum()),
        "rate_4fold_truth_hz": total_obs,
        "rate_4fold_predicted_hz": total_pred,
        "loss_integral": (total_obs / total_pred if total_pred else None),
        "loss_median_bins": float(np.nanmedian(loss)) if np.isfinite(loss).any() else None,
        "rate_map_truth_hz": rate_obs,
        "rate_map_predicted_hz": pred_rate,
        "loss_map": loss,
        "geometric_4layer_fraction_map": g4,
        "survival_probability_map": s_prob,
        "loss_vs_theta": prof_t,
        "loss_vs_opacity": prof_o,
        "validity": "BIASED absolute (rate, acceptance, transmission); the "
                    "loss map itself quantifies the bias",
    }
    result["meta"]["theta_edges"] = tb.tolist()
    result["meta"]["phi_edges"] = pb.tolist()

    plot_sky(result, args.out)
    plot_loss(result, tb, pb, args.out)
    plot_opacity(result, args.out)

    def clean(o):
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, np.ndarray):
            return clean(o.tolist())
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
            return None
        return o

    out_json = os.path.join(args.out, "e01_defocus.json")
    with open(out_json, "w") as f:
        json.dump(clean(result), f, indent=2)
        f.write("\n")
    print(f"e01_defocus: wrote {os.path.relpath(out_json, ROOT)}")
    print(f"  geometry: P(any)={result['geometry']['p_any_layer']:.3f} "
          f"P(4)={result['geometry']['p_4layers']:.3f}")
    print(f"  sky R4 observed any {result['sky']['frac_any_observed']:.3f} "
          f"4-fold {result['sky']['frac_4_observed']:.3f} "
          f"(loss {result['sky']['loss_factor_any']:.2f}x)")
    print(f"  R3 truth 4-fold rate {total_obs:.4g}/s vs predicted "
          f"{total_pred:.4g}/s -> loss {result['rock']['loss_integral']:.3f}")
    print(f"  deflection: sky median "
          f"{result['deflection']['sky']['median_deg_all']:.3f} deg "
          f"(Highland {result['deflection']['sky']['highland_air_deg_at_1gev']:.3f}/p "
          f"deg); rock median "
          f"{result['deflection']['rock']['median_deg_all']:.3f} deg (rock "
          "scattering)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

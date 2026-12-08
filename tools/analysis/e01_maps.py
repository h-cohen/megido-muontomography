#!/usr/bin/env python3
"""E01 maps: rate, transmission, acceptance, resolution and comparisons.

Reads the digitised `tracks.npz` of the E01 runs (E01_R2 tunnel off, E01_R3
tunnel on, E01_R4 sky, E01_R5 E_min check) plus the legacy E00 output, the
measured `position3` sample and the straight-line `pathlength.npz` /
`rays_g4.csv`, and writes one JSON plus PNG figures into an output directory.

Definitions (all recorded in the JSON `meta`)
---------------------------------------------
* rate(bin)   = N_reco(bin) / T_run, T_run from the run's own summary.txt
                (review r1 issue 5); units muons/s per bin.
* sample      `signal` (default): a 4-of-4 track whose four layer clusters all
                contain physical light; `all`: every 4-of-4 track.  The
                `all` sample also contains noise-only layers - with the
                measured spurious-flag rate drawn in every layer those fake
                4-fold tracks are a large fraction (the measured files cannot
                tell us the time correlation of the flags, characterisation
                §11 #8), so the physics maps use `signal` and the fake
                fraction is reported separately.
* transmission = rate_rock(bin) / rate_sky(bin); Poisson errors
                sqrt(1/N_rock + 1/N_sky).  The rock run's E_min is a physical
                cut (muons below it cannot reach the detector), the sky run
                includes the full flux, so the ratio is the true transmission.
* acceptance  A(bin) [cm2] = N_reco(bin) * S_disk / N_gen(bin) with
                N_gen(bin) = N_gen * P(bin), P(bin) the generator's angular
                probability from the same Guan/Gaisser flux model
                (sim/src/MuonFlux.cc); A(bin) is the detector's projected
                effective area on the generation disk.  A_cm2_sr = A * dOmega
                (bin contribution to the acceptance integral).
* resolution  68/95 % containment of the reco-true space angle, dtheta/dphi
                bias, versus true theta, for the signal and clean samples.
* tunnel      rate(R3)/rate(R2) versus the straight-line expectation
                T_exp(carved)/T_exp(un-carved), from rays_g4.csv rock and
                tunnel lengths and a CSDA range in standard rock.
* legacy      E00 2-plane ideal detector rate versus the full R3 rate.

Usage:
    uv run python tools/analysis/e01_maps.py \
        --rock runs/E01_R3/digi/tracks.npz \
        --sky  runs/E01_R4/digi/tracks.npz \
        --tunnel-off runs/E01_R2/digi/tracks.npz \
        --legacy runs/E00_sw_stairs_15m_az61/sim/megiddo_rock.root \
        --paths data/geometry/sw_stairs_15m_az61/pathlength.npz \
        --rays runs/E01_pilot_s2_g4check/rays_g4.csv \
        --measured data/measured/position3 \
        -o runs/E01_maps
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

import digitisation as dg  # noqa: E402

# ---------------------------------------------------------------- flux model

P1, P2, P3, P4, P5 = 0.102573, -0.068287, 0.958633, 0.0407253, 0.817285


def muon_intensity(e_gev, cos_theta):
    """Guan et al. (2015) sea-level intensity [cm^-2 s^-1 sr^-1 GeV^-1]."""
    c = np.maximum(np.asarray(cos_theta, dtype=float), 1e-6)
    cs = np.sqrt((c * c + P1 * P1 + P2 * c ** P3 + P4 * c ** P5)
                 / (1.0 + P1 * P1 + P2 + P4))
    a = e_gev * (1.0 + 3.64 / (e_gev * cs ** 1.29))
    return 0.14 * a ** -2.7 * (1.0 / (1.0 + 1.1 * e_gev * cs / 115.0)
                               + 0.054 / (1.0 + 1.1 * e_gev * cs / 850.0))


FLUX_EMAX_GEV = 1.0e4
RHO_ROCK = 2.3          # g/cm3, configs/geometry/*.cfg
CSDA_A = 2.0e-3         # GeV per g/cm2
CSDA_B = 4.5e-6         # per g/cm2


def flux_integral(theta_max_deg, e_min_gev, e_max_gev=FLUX_EMAX_GEV,
                  n_t=360, n_e=400):
    """Same quadrature as sim/src/MuonFlux.cc -> [cm^-2 s^-1]."""
    th = np.linspace(0.0, math.radians(theta_max_deg), n_t + 1)
    log_e = np.linspace(math.log(e_min_gev), math.log(e_max_gev), n_e + 1)
    e0, e1 = np.exp(log_e[:-1]), np.exp(log_e[1:])
    em = np.sqrt(e0 * e1)
    total = 0.0
    for i in range(n_t):
        t = 0.5 * (th[i] + th[i + 1])
        d_omega = 2.0 * math.pi * (math.cos(th[i]) - math.cos(th[i + 1]))
        total += float(np.sum(muon_intensity(em, math.cos(t)) * (e1 - e0))) * d_omega
    return total


def angular_probability(theta_edges_deg, phi_edges_deg, e_min_gev,
                        theta_max_deg, n_t=360, n_e=400):
    """P(bin) of the generator: flux-weighted solid angle fraction."""
    th = np.linspace(0.0, math.radians(theta_max_deg), n_t + 1)
    log_e = np.linspace(math.log(e_min_gev), math.log(FLUX_EMAX_GEV), n_e + 1)
    e0, e1 = np.exp(log_e[:-1]), np.exp(log_e[1:])
    em = np.sqrt(e0 * e1)
    cos_t = np.cos(0.5 * (th[:-1] + th[1:]))
    w = np.array([float(np.sum(muon_intensity(em, c) * (e1 - e0)))
                  for c in cos_t])
    d_cos = -(np.diff(np.cos(th)))          # positive
    total = float(np.sum(w * d_cos)) * 2.0 * math.pi
    i_th = np.clip(np.digitize(np.degrees(0.5 * (th[:-1] + th[1:])),
                               theta_edges_deg) - 1, 0, len(theta_edges_deg) - 2)
    p_th = np.bincount(i_th, weights=w * d_cos,
                       minlength=len(theta_edges_deg) - 1)
    dphi = np.diff(phi_edges_deg)
    frac_phi = (dphi / 360.0)[None, :]
    p = (p_th[:, None] * 2.0 * math.pi / total) * frac_phi
    return p


def muon_range_g_cm2(e_gev):
    """CSDA range in standard rock [g/cm2] (dE/dX = a + b E)."""
    return np.log1p(CSDA_B * np.asarray(e_gev, dtype=float) / CSDA_A) / CSDA_B


def energy_for_range_g_cm2(x):
    x = np.maximum(np.asarray(x, dtype=float), 1.0)
    return CSDA_A / CSDA_B * (np.exp(CSDA_B * x) - 1.0)


def survival_probability(x_g_cm2, cos_theta, e_min_gev=0.2, n_e=400):
    """Fraction of the generated flux above the cut energy E_cut(x)."""
    x = np.atleast_1d(np.asarray(x_g_cm2, dtype=float))
    c = np.atleast_1d(np.asarray(cos_theta, dtype=float))
    e_cut = energy_for_range_g_cm2(x)
    log_e = np.linspace(math.log(e_min_gev), math.log(FLUX_EMAX_GEV), n_e + 1)
    e0, e1 = np.exp(log_e[:-1]), np.exp(log_e[1:])
    em = np.sqrt(e0 * e1)
    out = np.zeros(len(x))
    for k in range(len(x)):
        i = muon_intensity(em, c[k])
        above = em >= e_cut[k]
        out[k] = float(np.sum(i[above] * (e1 - e0)[above])) \
            / float(np.sum(i * (e1 - e0)))
    return out


# ------------------------------------------------------------------- inputs


def load_tracks(path):
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    with np.load(path, allow_pickle=False) as d:
        out = {k: np.asarray(d[k]) for k in d.files}
    meta = json.loads(str(out.pop("meta")[0])) if "meta" in out else {}
    out["_meta"] = meta
    out["_path"] = path
    return out


def _flag(tr, name):
    if name in tr:
        return tr[name].astype(bool)
    layers = [tr[f"has_signal_L{i}"].astype(bool) for i in range(4)]
    return np.logical_and.reduce(layers)


def sample_mask(tr, kind):
    """Track sample definitions (all recorded in the JSON meta).

    signal : 4-of-4 track whose four winning clusters each contain a bar the
             PRIMARY muon crossed (pathlen_cm > 0) - truth-level, baseline.
    mip    : 4-of-4 track with every cluster Q_tot in the MIP band and pair
             sharing r <= 0.5 - the reco-implementable equivalent of signal.
    all    : every 4-of-4 track (noise-promoted layers included) - the
             background-inclusive bound.
    clean  : signal with four pairs, no single/extra bar - resolution only.
    """
    has = tr["has_track"].astype(bool)
    if kind == "all":
        return has
    if kind == "signal":
        return has & _flag(tr, "signal_all")
    if kind == "mip":
        return has & _flag(tr, "mip_all")
    if kind == "clean":
        return has & _flag(tr, "clean_all")
    raise ValueError(kind)


def rate_map(tr, exposure_s, theta_edges, phi_edges, kind="signal"):
    """Per-bin counts, per-bin rate and the total count of the selected sample."""
    m = sample_mask(tr, kind) & np.isfinite(tr["theta_deg"])
    h, _, _ = np.histogram2d(tr["theta_deg"][m], tr["phi_deg"][m],
                             bins=[theta_edges, phi_edges])
    return h / exposure_s, h, int(m.sum())


def tx_ty_map(tr, theta_edges=None, kind="signal", nb=40, lim=2.0):
    m = sample_mask(tr, kind) & np.isfinite(tr["sx"]) & np.isfinite(tr["sy"])
    edges = np.linspace(-lim, lim, nb + 1)
    h, _, _ = np.histogram2d(tr["sx"][m], tr["sy"][m], bins=[edges, edges])
    return h, edges, m.sum()


def legacy_directions(path):
    """E00 `hits` ntuple -> (theta, phi) from the two ideal planes."""
    import uproot

    with uproot.open(path) as f:
        a = f["hits"].arrays(library="np")
    planes = sorted({int(k[1]) for k in a if k.startswith("x") and k.endswith("_m")})
    lo, hi = planes[0], planes[-1]
    v = np.column_stack([np.asarray(a[f"x{hi}_m"]) - np.asarray(a[f"x{lo}_m"]),
                         np.asarray(a[f"y{hi}_m"]) - np.asarray(a[f"y{lo}_m"]),
                         np.asarray(a[f"z{hi}_m"]) - np.asarray(a[f"z{lo}_m"])])
    v /= np.linalg.norm(v, axis=1)[:, None]
    v[v[:, 2] < 0] *= -1
    theta = np.degrees(np.arccos(np.clip(v[:, 2], -1, 1)))
    phi = np.degrees(np.arctan2(v[:, 0], v[:, 1])) % 360.0
    summary = dg.read_run_summary(path)
    return theta, phi, summary["exposure_s"]


def measured_observables(directory):
    """Measured Q_tot, sharing ratio, multiplicity and track theta."""
    import pandas as pd
    import uproot

    out = {}
    pairs = pd.read_csv(os.path.join(directory, "real_pairs.csv"),
                        usecols=["ID_CLUSTER", "primary_charge",
                                 "neighbor_charge", "position_case"])
    tracks = pd.read_excel(os.path.join(directory, "tracks.xlsx"),
                           usecols=["ID_CLUSTER", "theta_deg"])
    out["theta_deg"] = tracks["theta_deg"].to_numpy(dtype=float)
    q = pairs["primary_charge"].to_numpy(dtype=float) + \
        pairs["neighbor_charge"].to_numpy(dtype=float)
    r = pairs["neighbor_charge"].to_numpy(dtype=float) / np.maximum(q, 1.0)
    paired = (pairs["position_case"] == "paired").to_numpy()
    # measured Q_tot is the PAIR sum (characterisation §3): single-bar rows
    # carry no neighbour charge and must not enter the Q_tot distribution
    out["q_tot_all"] = q[paired]
    out["r_paired"] = r[paired]
    out["fraction_paired"] = float(paired.mean())
    # vertical Q_tot: join the track theta on the cluster id
    tmp = pd.DataFrame({"ID_CLUSTER": pairs["ID_CLUSTER"][paired], "q_tot": q[paired]})
    j = tmp.merge(tracks, on="ID_CLUSTER", how="inner")
    ct = np.cos(np.radians(j["theta_deg"].to_numpy(dtype=float)))
    out["q_tot_vertical"] = j["q_tot"].to_numpy()[ct > 0.97]
    # multiplicity per layer, measured histograms (no zero bin)
    with uproot.open(os.path.join(directory, "output.root")) as f:
        mult = {}
        for i in range(4):
            h = f[f"Hit Multiplicity on Layer{i}"]
            mult[f"L{i}"] = (np.asarray(h.values(), dtype=float),
                             np.asarray(h.axis().edges(), dtype=float))
    out["multiplicity"] = mult
    return out


# ------------------------------------------------------------------ helpers


def _edges(a, b, step):
    return np.arange(a, b + 1e-9, step)


def _poisson_rel(n):
    return np.where(n > 0, 1.0 / np.sqrt(np.maximum(n, 1.0)), np.nan)


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return _jsonable(x.tolist())
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    if isinstance(x, float) and (math.isnan(x) or math.isinf(x)):
        return None
    return x


def ks_stat(a, b):
    from scipy.stats import ks_2samp

    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3:
        return {"n_sim": int(len(a)), "n_meas": int(len(b))}
    r = ks_2samp(a, b, method="asymp")
    return {"n_sim": int(len(a)), "n_meas": int(len(b)),
            "D": float(r.statistic), "p": float(r.pvalue)}


def chi2_hist(sim, edges, meas_counts):
    """Shape-only chi2 between a sim sample and a measured histogram."""
    sim_counts, _ = np.histogram(sim[np.isfinite(sim)], bins=edges)
    sim_counts = sim_counts.astype(float)
    meas = np.asarray(meas_counts, dtype=float)
    n = min(len(sim_counts), len(meas))
    sim_counts, meas = sim_counts[:n], meas[:n]
    if sim_counts.sum() <= 0 or meas.sum() <= 0:
        return {}
    scale = sim_counts.sum() / meas.sum()
    exp = meas * scale
    m = exp > 0
    chi2 = float(np.sum((sim_counts[m] - exp[m]) ** 2 / exp[m]))
    ndf = int(m.sum() - 1)
    from scipy.stats import chi2 as chi2dist
    return {"chi2": chi2, "ndf": ndf,
            "chi2_per_ndf": (chi2 / ndf if ndf > 0 else None),
            "p": float(chi2dist.sf(chi2, ndf)) if ndf > 0 else None,
            "sim_total": float(sim_counts.sum()), "meas_total": float(meas.sum())}


def trajectory_table(rays_path, paths_path, theta_edges, phi_edges):
    """Straight-line rock/tunnel length per analysis bin (geometry only)."""
    table = {}
    if rays_path and os.path.exists(rays_path):
        r = np.genfromtxt(rays_path, delimiter=",", names=True)
        th, ph = r["theta_deg"], r["phi_deg"]
        rock, tun = r["rock_m"], r["tunnel_m"]
    elif paths_path and os.path.exists(paths_path):
        p = np.load(paths_path)
        tt, pp = np.meshgrid(p["theta"], p["phi"], indexing="ij")
        th, ph = tt.ravel(), pp.ravel()
        rock = p["L"].ravel()
        tun = np.zeros_like(rock)
    else:
        return None
    it = np.clip(np.digitize(th, theta_edges) - 1, 0, len(theta_edges) - 2)
    ip = np.clip(np.digitize(ph, phi_edges) - 1, 0, len(phi_edges) - 2)
    rock_b = np.full((len(theta_edges) - 1, len(phi_edges) - 1), np.nan)
    tun_b = np.full_like(rock_b, np.nan)
    for i in range(rock_b.shape[0]):
        for j in range(rock_b.shape[1]):
            m = (it == i) & (ip == j)
            if m.any():
                rock_b[i, j] = float(np.mean(rock[m]))
                tun_b[i, j] = float(np.mean(tun[m]))
    table["rock_m"] = rock_b
    table["tunnel_m"] = tun_b
    table["source"] = rays_path if (rays_path and os.path.exists(rays_path)) else paths_path
    return table


def expected_tunnel_ratio(table, theta_edges, kind="with_tunnel"):
    rock = table["rock_m"]
    tun = table["tunnel_m"]
    costh = np.cos(np.radians(0.5 * (theta_edges[:-1] + theta_edges[1:])))[:, None]
    x_carve = RHO_ROCK * rock * 100.0
    x_full = RHO_ROCK * (rock + tun) * 100.0
    p_carve = survival_probability(x_carve.ravel(), np.repeat(costh, rock.shape[1], axis=1).ravel()).reshape(rock.shape)
    p_full = survival_probability(x_full.ravel(), np.repeat(costh, rock.shape[1], axis=1).ravel()).reshape(rock.shape)
    if kind == "with_tunnel":
        return p_carve / np.where(p_full > 0, p_full, np.nan)
    return p_full


def weighted_integral_ratio(rate_on, rate_off, expectation, n_on, n_off):
    """Common-bin, rate-weighted integral tunnel ratio (review r2 issue 2).

    sim  = sum(rate_on)/sum(rate_off) over bins with counts on both sides,
    pred = sum(rate_off*expectation)/sum(rate_off) on exactly the same bins.
    The Poisson error is that of the simulation ratio.
    """
    rate_on = np.asarray(rate_on, dtype=float)
    rate_off = np.asarray(rate_off, dtype=float)
    expectation = np.asarray(expectation, dtype=float)
    n_on = np.asarray(n_on)
    n_off = np.asarray(n_off)
    common = (n_on > 0) & (n_off > 0) & np.isfinite(expectation)
    out = {"n_common_bins": int(common.sum())}
    if not common.any():
        return out
    r_on = float(np.sum(rate_on[common]))
    r_off = float(np.sum(rate_off[common]))
    n_on_c = int(n_on[common].sum())
    n_off_c = int(n_off[common].sum())
    sim = r_on / r_off if r_off > 0 else None
    pred = (float(np.sum((rate_off[common] / r_off) * expectation[common]))
            if r_off > 0 else None)
    out.update({
        "n_on_common": n_on_c, "n_off_common": n_off_c,
        "sim_ratio": sim,
        "sim_ratio_err": (sim * math.sqrt(1.0 / n_on_c + 1.0 / n_off_c)
                          if sim is not None and n_on_c > 0 and n_off_c > 0
                          else None),
        "expected_ratio": pred,
        "sim_over_expected": (sim / pred if (sim and pred) else None),
    })
    return out


# ----------------------------------------------------------------- plotting


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def plot_rate(rate, texp, txty, tr, outdir):
    plt = _plt()
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.2))
    tb = tr["theta_edges"]
    pb = tr["phi_edges"]
    im = axs[0].imshow(rate.T, origin="lower", aspect="auto", cmap="viridis",
                       extent=[tb[0], tb[-1], pb[0], pb[-1]])
    axs[0].set(xlabel="zenith theta [deg]", ylabel="azimuth phi [deg]",
               title="reconstructed rate [s$^{-1}$ per bin]")
    fig.colorbar(im, ax=axs[0])
    h, edges = txty
    im = axs[1].imshow(h.T, origin="lower", aspect="auto", cmap="magma",
                       extent=[edges[0], edges[-1], edges[0], edges[-1]])
    axs[1].set(xlabel="tan theta_x", ylabel="tan theta_y",
               title="track tangents (detector frame)")
    fig.colorbar(im, ax=axs[1])
    prof = np.nansum(rate, axis=1)
    axs[2].plot(0.5 * (tb[:-1] + tb[1:]), prof, "o-")
    axs[2].set(xlabel="zenith theta [deg]", ylabel="rate [s$^{-1}$]",
               title="rate vs theta", yscale="log")
    axs[2].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig_rate.png"), dpi=110)
    plt.close(fig)


def plot_transmission(trans, err, tr, outdir, txty=None):
    plt = _plt()
    tb, pb = tr["theta_edges"], tr["phi_edges"]
    fig, axs = plt.subplots(1, 3, figsize=(15.5, 4.2))
    im = axs[0].imshow(trans.T, origin="lower", aspect="auto", cmap="magma",
                       extent=[tb[0], tb[-1], pb[0], pb[-1]], vmin=0, vmax=1)
    axs[0].set(xlabel="zenith theta [deg]", ylabel="azimuth phi [deg]",
               title="transmission rock/sky")
    fig.colorbar(im, ax=axs[0])
    if txty is not None:
        h, e = txty
        im = axs[1].imshow(h.T, origin="lower", aspect="auto", cmap="magma",
                           extent=[e[0], e[-1], e[0], e[-1]], vmin=0, vmax=1)
        axs[1].set(xlabel="tan theta_x", ylabel="tan theta_y",
                   title="transmission, tangent plane")
        fig.colorbar(im, ax=axs[1])
    im = axs[2].imshow(err.T, origin="lower", aspect="auto", cmap="cividis",
                       extent=[tb[0], tb[-1], pb[0], pb[-1]])
    axs[2].set(xlabel="zenith theta [deg]", ylabel="azimuth phi [deg]",
               title="relative Poisson error")
    fig.colorbar(im, ax=axs[2])
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig_transmission.png"), dpi=110)
    plt.close(fig)


def plot_acceptance(acc, tr, outdir):
    plt = _plt()
    tb, pb = tr["theta_edges"], tr["phi_edges"]
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    im = axs[0].imshow(acc["acceptance_cm2"].T, origin="lower", aspect="auto",
                       cmap="viridis", extent=[tb[0], tb[-1], pb[0], pb[-1]])
    axs[0].set(xlabel="zenith theta [deg]", ylabel="azimuth phi [deg]",
               title="acceptance A [cm$^2$] (sky run)")
    fig.colorbar(im, ax=axs[0])
    axs[1].plot(acc["theta_deg"], acc["acceptance_vs_theta_cm2"], "o-")
    axs[1].set(xlabel="zenith theta [deg]", ylabel="mean A [cm$^2$]",
               title="acceptance vs theta", yscale="log")
    axs[1].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig_acceptance.png"), dpi=110)
    plt.close(fig)


def plot_resolution(res, outdir):
    plt = _plt()
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.2))
    for key, label in (("signal", "signal"), ("clean", "clean")):
        r = res[key]
        m = np.array(r["n"]) > 10
        axs[0].errorbar(np.array(r["theta_deg"])[m], np.array(r["space_angle_68"])[m],
                        yerr=[np.array(r["space_angle_68_err"])[m],
                              np.array(r["space_angle_68_err"])[m]],
                        fmt="o-", label=f"{label} 68%")
        axs[0].errorbar(np.array(r["theta_deg"])[m], np.array(r["space_angle_95"])[m],
                        yerr=[np.array(r["space_angle_95_err"])[m],
                              np.array(r["space_angle_95_err"])[m]],
                        fmt="s--", label=f"{label} 95%")
        axs[1].plot(np.array(r["theta_deg"])[m], np.array(r["theta_bias_median"])[m],
                    "o-", label=label)
        axs[2].plot(np.array(r["theta_deg"])[m], np.array(r["theta_abs68"])[m],
                    "o-", label=f"{label} |dtheta|68")
        axs[2].plot(np.array(r["theta_deg"])[m], np.array(r["phi_abs68"])[m],
                    "s--", label=f"{label} |dphi|68")
    axs[0].set(xlabel="true theta [deg]", ylabel="space angle [deg]",
               title="angular resolution vs theta")
    axs[1].set(xlabel="true theta [deg]", ylabel="median dtheta [deg]",
               title="theta bias vs theta")
    axs[2].set(xlabel="true theta [deg]", ylabel="deg",
               title="68% |dtheta| and |dphi|")
    for a in axs:
        a.grid(alpha=0.3)
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig_resolution.png"), dpi=110)
    plt.close(fig)


def plot_tunnel(ratio, exp, tr, outdir):
    plt = _plt()
    tb, pb = tr["theta_edges"], tr["phi_edges"]
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.2))
    im = axs[0].imshow(ratio.T, origin="lower", aspect="auto", cmap="viridis",
                       extent=[tb[0], tb[-1], pb[0], pb[-1]], vmin=0.9, vmax=1.1)
    axs[0].set(xlabel="zenith theta [deg]", ylabel="azimuth phi [deg]",
               title="rate(R3 tunnel on) / rate(R2 tunnel off)")
    fig.colorbar(im, ax=axs[0])
    im = axs[1].imshow(exp.T, origin="lower", aspect="auto", cmap="viridis",
                       extent=[tb[0], tb[-1], pb[0], pb[-1]], vmin=0.9, vmax=1.1)
    axs[1].set(xlabel="zenith theta [deg]", ylabel="azimuth phi [deg]",
               title="straight-line expectation")
    fig.colorbar(im, ax=axs[1])
    with np.errstate(invalid="ignore"):
        prof_m = np.nanmean(ratio, axis=1)
        prof_e = np.nanmean(exp, axis=1)
    axs[2].plot(0.5 * (tb[:-1] + tb[1:]), prof_m, "o-", label="sim R3/R2")
    axs[2].plot(0.5 * (tb[:-1] + tb[1:]), prof_e, "s--", label="straight line")
    axs[2].axhline(1.0, color="k", lw=0.5)
    axs[2].set(xlabel="zenith theta [deg]", ylabel="rate ratio",
               title="tunnel effect vs theta")
    axs[2].grid(alpha=0.3)
    axs[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig_tunnel.png"), dpi=110)
    plt.close(fig)


def plot_legacy(prof_leg, prof_full, ratio_map, tr, outdir):
    plt = _plt()
    tb, pb = tr["theta_edges"], tr["phi_edges"]
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    im = axs[0].imshow(ratio_map.T, origin="lower", aspect="auto", cmap="viridis",
                       extent=[tb[0], tb[-1], pb[0], pb[-1]])
    axs[0].set(xlabel="zenith theta [deg]", ylabel="azimuth phi [deg]",
               title="rate(full R3) / rate(legacy E00)")
    fig.colorbar(im, ax=axs[0])
    axs[1].plot(0.5 * (tb[:-1] + tb[1:]), prof_leg, "s-", label="legacy (2 planes)")
    axs[1].plot(0.5 * (tb[:-1] + tb[1:]), prof_full, "o-", label="full 4-of-4")
    axs[1].set(xlabel="zenith theta [deg]", ylabel="rate [s$^{-1}$]",
               title="legacy vs full, theta profile", yscale="log")
    axs[1].grid(alpha=0.3)
    axs[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig_legacy.png"), dpi=110)
    plt.close(fig)


def plot_measured(tr, meas, outdir):
    plt = _plt()
    fig, axs = plt.subplots(1, 4, figsize=(19, 4.2))
    m = sample_mask(tr, "signal")
    ct = np.cos(np.radians(tr["theta_true_deg"]))
    q_sim = np.concatenate([tr[f"q_tot_L{i}"][
        m & (ct > 0.97) & tr[f"pair_ok_L{i}"].astype(bool)] for i in range(4)])
    axs[0].hist(meas["q_tot_vertical"], bins=60, range=(0, 20000), density=True,
                histtype="step", lw=1.5, label="measured")
    axs[0].hist(q_sim, bins=60, range=(0, 20000), density=True,
                histtype="step", lw=1.5, label="sim")
    axs[0].set(xlabel="Q_tot [ADC]", title="Q_tot, cos(theta)>0.97")
    axs[0].legend(fontsize=8)
    r_sim = np.concatenate([tr[f"r_L{i}"][m] for i in range(4)])
    axs[1].hist(meas["r_paired"], bins=50, range=(0, 0.8), density=True,
                histtype="step", lw=1.5, label="measured")
    axs[1].hist(r_sim[np.isfinite(r_sim)], bins=50, range=(0, 0.8),
                density=True, histtype="step", lw=1.5, label="sim")
    axs[1].set(xlabel="sharing ratio r", title="partner share (paired hits)")
    axs[1].legend(fontsize=8)
    mult_sim = [tr[f"mult_L{i}"][m] for i in range(4)]
    mean_sim = [float(np.mean(v)) for v in mult_sim]
    mean_meas = [float(np.sum(v[0] * (0.5 * (v[1][1:] + v[1][:-1])))
                       / max(v[0].sum(), 1)) for v in meas["multiplicity"].values()]
    x = np.arange(4)
    axs[2].plot(x, mean_meas, "s-", label="measured")
    axs[2].plot(x, mean_sim, "o-", label="sim")
    axs[2].set(xlabel="layer", ylabel="flag multiplicity",
               title="multiplicity per layer (4-fold)")
    axs[2].legend(fontsize=8)
    axs[2].grid(alpha=0.3)
    axs[3].hist(meas["theta_deg"], bins=np.arange(0, 60, 2), density=True,
                histtype="step", lw=1.5, label="measured")
    axs[3].hist(tr["theta_deg"][m], bins=np.arange(0, 60, 2), density=True,
                histtype="step", lw=1.5, label="sim")
    axs[3].set(xlabel="reco theta [deg]", title="reconstructed theta")
    axs[3].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "fig_measured.png"), dpi=110)
    plt.close(fig)


# --------------------------------------------------------------------- main


def resolution_vs_theta(tr, theta_edges_deg, kind="signal"):
    m = sample_mask(tr, kind)
    tt = tr["theta_true_deg"]
    out = {"theta_deg": [], "n": [], "space_angle_median": [],
           "space_angle_68": [], "space_angle_95": [],
           "space_angle_68_err": [], "space_angle_95_err": [],
           "theta_bias_median": [], "theta_abs68": [],
           "phi_bias_median": [], "phi_abs68": []}
    for lo, hi in zip(theta_edges_deg[:-1], theta_edges_deg[1:]):
        mm = m & (tt >= lo) & (tt < hi)
        st = dg.angular_stats(tr["theta_deg"], tr["phi_deg"], tt,
                              tr["phi_true_deg"], mm)
        out["theta_deg"].append(0.5 * (lo + hi))
        for k in ("n", "space_angle_median", "space_angle_68",
                  "space_angle_95", "space_angle_68_err",
                  "space_angle_95_err", "theta_bias_median", "theta_abs68",
                  "phi_bias_median", "phi_abs68"):
            out[k].append(st.get(k, np.nan))
    return out


def main():
    import warnings
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rock", required=True, help="R3 tracks.npz (tunnel on)")
    ap.add_argument("--sky", required=True, help="R4 tracks.npz (open sky)")
    ap.add_argument("--tunnel-off", default=None, help="R2 tracks.npz")
    ap.add_argument("--emin-check", default=None, help="R5 tracks.npz")
    ap.add_argument("--legacy", default=None, help="E00 hits .root")
    ap.add_argument("--paths", default=os.path.join(
        ROOT, "data/geometry/sw_stairs_15m_az61/pathlength.npz"))
    ap.add_argument("--rays", default=os.path.join(
        ROOT, "runs/E01_pilot_s2_g4check/rays_g4.csv"))
    ap.add_argument("--measured", default=os.path.join(
        ROOT, "data/measured/position3"))
    ap.add_argument("--sample", choices=("signal", "all", "clean"),
                    default="signal", help="track sample for the rate maps")
    ap.add_argument("--dtheta", type=float, default=5.0)
    ap.add_argument("--dphi", type=float, default=10.0)
    ap.add_argument("--theta-max", type=float, default=81.0)
    ap.add_argument("--gen-emin-gev", type=float, default=0.2,
                    help="E_min of the sky run (generation range)")
    ap.add_argument("-o", "--out", default=os.path.join(ROOT, "runs/E01_maps"))
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    tb = _edges(0.0, args.theta_max, args.dtheta)
    pb = _edges(0.0, 360.0, args.dphi)
    tcen = 0.5 * (tb[:-1] + tb[1:])
    d_omega = (np.abs(np.diff(np.cos(np.radians(tb))))[:, None]
               * np.radians(np.diff(pb))[None, :])
    result = {"meta": {
        "theta_edges_deg": tb, "phi_edges_deg": pb,
        "sample": args.sample, "dtheta_deg": args.dtheta,
        "dphi_deg": args.dphi,
        "rate": "N_reco(bin) / exposure of that run (summary.txt)",
        "transmission": "rate_rock/rate_sky with Poisson errors; rock E_min "
                        "is a physical cut, sky run keeps the full flux",
        "acceptance": "A[cm2] = N_reco*S_disk/N_gen(bin); A_sr = A*dOmega",
        "flux_model": "Guan et al. 2015 (sim/src/MuonFlux.cc)",
        "range_model": f"CSDA standard rock, a={CSDA_A} GeV/(g/cm2), "
                       f"b={CSDA_B} /(g/cm2), rho={RHO_ROCK}",
        "truth_position": "u_true = edep-weighted mean readout coordinate over "
                          "ALL bars of the layer with edep>0 (delta rays "
                          "included); the primary-crossing-only position is not "
                          "stored (review r2 issue 6)",
        "samples": {
            "signal": "4-of-4 track, all four winning clusters contain a bar "
                      "the PRIMARY muon crossed (pathlen_cm>0); truth-level "
                      "baseline",
            "mip": "4-of-4 track, every cluster Q_tot in the MIP band and pair "
                   "r<=0.5; reco-implementable equivalent of signal",
            "all": "every 4-of-4 track (noise-promoted layers included); "
                   "background-inclusive bound",
            "clean": "signal with four pairs (no single/extra bar); resolution "
                     "only",
        },
        "validity": "absolute rates, acceptance and transmission of the full "
                    "runs are BIASED by the generator defocusing (368 m "
                    "generation stand-off); resolution, the R3/R2 tunnel "
                    "ratio, the detector model, geometry and sim-vs-measured "
                    "shapes are valid - see e01_defocus.json",
        "inputs": {}, }}

    # ---------------- rock (R3)
    rock = load_tracks(args.rock)
    meta_r = rock["_meta"]
    t_r = float(meta_r.get("exposure_s") or 0.0)
    rate_r, c_r, n_r = rate_map(rock, t_r, tb, pb, args.sample)
    rate_r_all, c_r_all, n_r_all = rate_map(rock, t_r, tb, pb, "all")
    rate_r_mip, c_r_mip, n_r_mip = rate_map(rock, t_r, tb, pb, "mip")
    rate_r_clean, c_r_clean, n_r_clean = rate_map(rock, t_r, tb, pb, "clean")
    txty, te, n_tx = tx_ty_map(rock, kind=args.sample)
    plot_rate(rate_r, t_r, (txty, te), {"theta_edges": tb, "phi_edges": pb},
              args.out)
    res_signal = resolution_vs_theta(rock, _edges(0, 80, 5.0), "signal")
    res_clean = resolution_vs_theta(rock, _edges(0, 80, 5.0), "clean")
    plot_resolution({"signal": res_signal, "clean": res_clean}, args.out)
    all4 = (rock["n_layers_phys"] >= 4)
    m_sig = sample_mask(rock, "signal")
    result["rock"] = {
        "tracks_npz": os.path.relpath(args.rock, ROOT),
        "exposure_s": t_r,
        "n_tracks": int(n_r),
        "n_tracks_all": int(n_r_all),
        "n_tracks_signal": int(m_sig.sum()),
        "n_tracks_mip": int(n_r_mip),
        "n_tracks_clean": int(sample_mask(rock, "clean").sum()),
        "mip_cut_vs_signal": {
            "efficiency_signal_passing_mip": float(
                (m_sig & sample_mask(rock, "mip")).sum() / max(m_sig.sum(), 1)),
            "purity_signal_of_mip": float(
                (m_sig & sample_mask(rock, "mip")).sum() / max(n_r_mip, 1)),
            "n_signal_not_mip": int((m_sig & ~sample_mask(rock, "mip")).sum()),
            "n_mip_not_signal": int((~m_sig & sample_mask(rock, "mip")).sum()),
        },
        "noise_fake_fraction": (float(1 - sample_mask(rock, "signal").sum()
                                      / max(n_r_all, 1)) if n_r_all else None),
        "n_all4_physical": int(all4.sum()),
        "reco_efficiency": float(m_sig.sum() / max(all4.sum(), 1)),
        "rate_hz_integral": float(np.nansum(rate_r)),
        "rate_hz_integral_all": float(np.nansum(rate_r_all)),
        "rate_hz_integral_mip": float(np.nansum(rate_r_mip)),
        "rate_hz_integral_clean": float(np.nansum(rate_r_clean)),
        "rate_vs_theta_hz": np.nansum(rate_r, axis=1),
        "rate_map_hz": rate_r,
        "rate_map_all_hz": rate_r_all,
        "rate_map_mip_hz": rate_r_mip,
        "rate_map_clean_hz": rate_r_clean,
        "reco_efficiency_vs_theta": [
            float((m_sig & all4 & (rock["theta_true_deg"] >= lo)
                   & (rock["theta_true_deg"] < hi)).sum()
                  / max((all4 & (rock["theta_true_deg"] >= lo)
                         & (rock["theta_true_deg"] < hi)).sum(), 1))
            for lo, hi in zip(_edges(0, 80, 5.0)[:-1], _edges(0, 80, 5.0)[1:])],
        "resolution_signal": res_signal,
        "resolution_clean": res_clean,
        "tx_ty_map": txty, "tx_ty_edges": te,
    }

    # ---------------- sky (R4) + acceptance
    sky = load_tracks(args.sky)
    meta_s = sky["_meta"]
    t_s = float(meta_s.get("exposure_s") or 0.0)
    n_gen = float(meta_s.get("events_generated") or 0.0)
    s_disk = float(meta_s.get("disk_area_cm2") or 0.0)
    flat_s = float(meta_s.get("flux_integral_cm2_s") or 0.0)
    rate_s, c_s, n_s = rate_map(sky, t_s, tb, pb, args.sample)
    rate_s_all, c_s_all, n_s_all = rate_map(sky, t_s, tb, pb, "all")
    txty_s, _te_s, n_tx_s = tx_ty_map(sky, kind=args.sample)
    p_bin = angular_probability(tb, pb, args.gen_emin_gev, args.theta_max)
    p_bin = p_bin / p_bin.sum()
    n_gen_bin = n_gen * p_bin
    acc_eff = np.where(n_gen_bin > 0, c_s * s_disk / np.maximum(n_gen_bin, 1e-12), np.nan)
    acc_err = acc_eff / np.sqrt(np.maximum(c_s, 1.0))
    acc_sr = acc_eff * d_omega
    phi_flux = flux_integral(args.theta_max, args.gen_emin_gev)
    result["sky"] = {
        "tracks_npz": os.path.relpath(args.sky, ROOT),
        "exposure_s": t_s, "n_tracks": int(n_s), "n_tracks_all": int(n_s_all),
        "events_generated": n_gen, "disk_area_cm2": s_disk,
        "flux_integral_cm2_s": flat_s,
        "flux_integral_recomputed": float(phi_flux),
        "flux_integral_rel_diff": (float(abs(phi_flux - flat_s) / flat_s)
                                   if flat_s else None),
        "rate_map_hz": rate_s,
        "rate_hz_integral": float(np.nansum(rate_s)),
    }
    acc = {
        "acceptance_cm2": acc_eff,
        "acceptance_err_cm2": acc_err,
        "acceptance_cm2_sr": acc_sr,
        "acceptance_integral_cm2_sr": float(np.nansum(acc_sr)),
        "acceptance_integral_cm2_sr_all": float(np.nansum(
            np.where(n_gen_bin > 0, c_s_all * s_disk / np.maximum(n_gen_bin, 1e-12), np.nan)
            * d_omega)),
        "theta_deg": tcen,
        "acceptance_vs_theta_cm2": np.nanmean(acc_eff, axis=1),
        "n_gen_bin": n_gen_bin,
        "note": "A = N_reco*S_disk/N_gen(bin) with N_gen(bin) from the "
                "re-implemented Guan flux; this is algebraically identical to "
                "rate/(flux*dOmega) so no independent cross-check is quoted "
                "(review r2 issue 5). The flux re-implementation itself is "
                "checked against the run summary flux integral above.",
    }
    result["acceptance"] = acc
    plot_acceptance(acc, {"theta_edges": tb, "phi_edges": pb}, args.out)

    # ---------------- transmission
    with np.errstate(invalid="ignore", divide="ignore"):
        trans = rate_r / rate_s
        rel = np.sqrt(_poisson_rel(c_r) ** 2 + _poisson_rel(c_s) ** 2)
    trans = np.where((c_r > 0) & (c_s >= 3), trans, np.nan)
    rel = np.where(np.isfinite(trans), rel, np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        tran_txty = np.where((txty > 0) & (txty_s > 0),
                             (txty / t_r) / (txty_s / t_s), np.nan)
        tran_txty = np.where((txty >= 3) & (txty_s >= 3), tran_txty, np.nan)
    result["transmission"] = {
        "map": trans, "rel_err_map": rel,
        "n_rock": c_r, "n_sky": c_s,
        "transmission_vs_theta": np.nanmean(trans, axis=1),
        "median": float(np.nanmedian(trans)) if np.isfinite(trans).any() else None,
        "tx_ty_map": tran_txty, "tx_ty_edges": te,
        "tx_ty_counts_rock": txty, "tx_ty_counts_sky": txty_s,
    }
    plot_transmission(trans, rel, {"theta_edges": tb, "phi_edges": pb},
                      args.out, txty=(tran_txty, te))

    # ---------------- tunnel on/off
    if args.tunnel_off and os.path.exists(args.tunnel_off):
        off = load_tracks(args.tunnel_off)
        t_o = float(off["_meta"].get("exposure_s") or 0.0)
        rate_o, c_o, n_o = rate_map(off, t_o, tb, pb, args.sample)
        with np.errstate(invalid="ignore", divide="ignore"):
            ratio = np.where((c_r > 2) & (c_o > 2), rate_r / rate_o, np.nan)
        table = trajectory_table(args.rays, args.paths, tb, pb)
        exp = expected_tunnel_ratio(table, tb) if table else None
        tunnel = {
            "run_off": os.path.relpath(args.tunnel_off, ROOT),
            "exposure_off_s": t_o, "n_tracks_off": int(n_o),
            "rate_ratio_map": ratio,
            "rate_ratio_vs_theta": np.nanmean(ratio, axis=1),
            "ratio_median": float(np.nanmedian(ratio)) if np.isfinite(ratio).any() else None,
            "vertical_ratio": float(np.nanmean(ratio[0])) if np.isfinite(ratio[0]).any() else None,
            "n_tunnel_g4_events_rows_ratio": (float(n_o / max(n_r, 1))),
            "definition": "per-bin map = rate_R3/rate_R2 for bins with >2 "
                          "counts on both sides; the headline is a "
                          "count-weighted integral over the SAME common bins: "
                          "sum(rate_R3)/sum(rate_R2) compared with "
                          "sum(rate_R2*expectation)/sum(rate_R2) on exactly "
                          "those bins (review r2 issue 2). No median of "
                          "mismatched bin sets is quoted.",
        }
        if exp is not None:
            tunnel["expected_ratio_map"] = exp
            tunnel["expected_ratio_vs_theta"] = np.nanmean(exp, axis=1)
            tunnel["expected_vertical_ratio"] = float(np.nanmean(exp[0]))
            tunnel["expected_ratio_median"] = float(np.nanmedian(exp))
            tunnel["mean_tunnel_length_m"] = float(np.nanmean(table["tunnel_m"]))
            tunnel["mean_rock_length_m"] = float(np.nanmean(table["rock_m"]))
            # ---- r2 issue 2: weighted integral ratio on the common bins
            ic = weighted_integral_ratio(rate_r, rate_o, exp, c_r, c_o)
            if ic.get("n_common_bins"):
                ic["prediction"] = (
                    "sum(rate_R2*T_exp(carved)/T_exp(uncarved))/sum(rate_R2) "
                    "on the same bins; T_exp = fraction of the generated "
                    "flux above E_cut(x) from the CSDA range")
                tunnel["integral_ratio_common_bins"] = ic
        result["tunnel"] = tunnel
        plot_tunnel(ratio, exp if exp is not None else np.full_like(ratio, np.nan),
                    {"theta_edges": tb, "phi_edges": pb}, args.out)

    # ---------------- E_min check (R5)
    if args.emin_check and os.path.exists(args.emin_check):
        r5 = load_tracks(args.emin_check)
        t5 = float(r5["_meta"].get("exposure_s") or 0.0)
        rate5, c5, n5 = rate_map(r5, t5, tb, pb, args.sample)
        with np.errstate(invalid="ignore", divide="ignore"):
            ratio5 = np.where((c5 > 2) & (c_r > 2), rate5 / rate_r, np.nan)
        rr_int = (float(np.nansum(rate5)) / float(np.nansum(rate_r))
                  if np.nansum(rate_r) > 0 else None)
        result["emin_check"] = {
            "tracks_npz": os.path.relpath(args.emin_check, ROOT),
            "exposure_s": t5, "n_tracks": int(n5),
            "rate_ratio_vs_r3_map": ratio5,
            "rate_ratio_integral": rr_int,
            "rate_ratio_integral_err": (rr_int * math.sqrt(1.0 / n5 + 1.0 / n_r)
                                        if rr_int else None),
            "rate_ratio_median": float(np.nanmedian(ratio5))
            if np.isfinite(ratio5).any() else None,
            "flux_integral_ratio_to_r3": (
                float(r5["_meta"].get("flux_integral_cm2_s") or 0)
                / float(meta_r.get("flux_integral_cm2_s") or 1)),
            "note": "R5 generates with E_min = 1 GeV; each run uses its own "
                    "exposure, so the integral ratio is the E_min truncation "
                    "bias on the total rate. The per-bin median is noisy "
                    "(few counts/bin) and is not the headline. The check is "
                    "confounded by the generator defocusing, which removes "
                    "the low-E muons that would otherwise not reach the "
                    "detector either.",
        }

    # ---------------- legacy vs full
    if args.legacy and os.path.exists(args.legacy):
        th_l, ph_l, t_l = legacy_directions(args.legacy)
        h_l, _, _ = np.histogram2d(th_l, ph_l, bins=[tb, pb])
        rate_l = h_l / t_l
        with np.errstate(invalid="ignore", divide="ignore"):
            leg_ratio = np.where(h_l > 0, rate_r / rate_l, np.nan)
        result["legacy"] = {
            "root": os.path.relpath(args.legacy, ROOT),
            "exposure_s": t_l, "n_hits": int(len(th_l)),
            "rate_hz_integral": float(np.nansum(rate_l)),
            "rate_vs_theta_hz": np.nansum(rate_l, axis=1),
            "full_over_legacy_integral": float(np.nansum(rate_r) / np.nansum(rate_l)),
            "full_over_legacy_vs_theta": [
                float(np.nansum(rate_r[i]) / np.nansum(rate_l[i]))
                if np.nansum(rate_l[i]) > 0 else None
                for i in range(len(tcen))],
            "ratio_map": leg_ratio,
            "theta_median_legacy": float(np.median(th_l)),
            "definition": "numerator = the full R3 analysis chain rate with "
                          f"the '{args.sample}' selection; denominator = the "
                          "legacy E00 rate of every 2-plane crossing of the "
                          "ideal cavity+planes model, each with its own "
                          "exposure. This is NOT a same-selection detector "
                          "efficiency and must not be quoted as one (review "
                          "r2 issue 4); it compares the two analysis chains.",
        }
        plot_legacy(np.nansum(rate_l, axis=1), np.nansum(rate_r, axis=1),
                    leg_ratio, {"theta_edges": tb, "phi_edges": pb}, args.out)

    # ---------------- sim vs measured
    if args.measured and os.path.isdir(args.measured):
        meas = measured_observables(args.measured)
        m = sample_mask(rock, "signal")
        ct = np.cos(np.radians(rock["theta_true_deg"]))
        q_sim = np.concatenate([rock[f"q_tot_L{i}"][
            m & (ct > 0.97) & rock[f"pair_ok_L{i}"].astype(bool)]
            for i in range(4)])
        r_sim = np.concatenate([rock[f"r_L{i}"][m] for i in range(4)])
        mult_sim = [rock[f"mult_L{i}"][m] for i in range(4)]
        comp = {
            "q_tot_vertical": ks_stat(q_sim, meas["q_tot_vertical"]),
            "sharing_r": ks_stat(r_sim, meas["r_paired"]),
            "theta_reco": ks_stat(rock["theta_deg"][m], meas["theta_deg"]),
            "multiplicity": {},
        }
        for i in range(4):
            counts, edges = meas["multiplicity"][f"L{i}"]
            comp["multiplicity"][f"L{i}"] = chi2_hist(mult_sim[i], edges, counts)
        comp["sim_means"] = {
            "q_tot_vertical_median": float(np.nanmedian(q_sim)),
            "r_mean": float(np.nanmean(r_sim[np.isfinite(r_sim)])),
            "mult_mean": [float(np.mean(v)) for v in mult_sim],
            "theta_median": float(np.nanmedian(rock["theta_deg"][m])),
        }
        comp["measured_means"] = {
            "q_tot_vertical_median": float(np.nanmedian(meas["q_tot_vertical"])),
            "r_mean": float(np.nanmean(meas["r_paired"])),
            "mult_mean": [float(np.sum(v[0] * (0.5 * (v[1][1:] + v[1][:-1])))
                                / max(v[0].sum(), 1))
                          for v in meas["multiplicity"].values()],
            "theta_median": float(np.nanmedian(meas["theta_deg"])),
        }
        result["measured_comparison"] = comp
        plot_measured(rock, meas, args.out)

    result["meta"]["inputs"] = {
        "rock": os.path.relpath(args.rock, ROOT),
        "sky": os.path.relpath(args.sky, ROOT),
        "tunnel_off": os.path.relpath(args.tunnel_off, ROOT) if args.tunnel_off else None,
        "emin_check": os.path.relpath(args.emin_check, ROOT) if args.emin_check else None,
        "legacy": os.path.relpath(args.legacy, ROOT) if args.legacy else None,
        "paths": os.path.relpath(args.paths, ROOT) if args.paths else None,
        "rays": os.path.relpath(args.rays, ROOT) if args.rays else None,
        "measured": os.path.relpath(args.measured, ROOT) if args.measured else None,
    }
    out_json = os.path.join(args.out, "e01_maps.json")
    with open(out_json, "w") as f:
        json.dump(_jsonable(result), f, indent=2)
        f.write("\n")
    print(f"e01_maps: wrote {os.path.relpath(out_json, ROOT)}")
    print(f"  rock rate {np.nansum(rate_r):.4f} Hz ({n_r} signal tracks), "
          f"all-sample {n_r_all}, fake fraction "
          f"{result['rock']['noise_fake_fraction']:.2f}")
    print(f"  sky  rate {np.nansum(rate_s):.4f} Hz ({n_s} tracks); "
          f"flux integral {phi_flux:.6g} vs summary {flat_s:.6g}")
    print(f"  acceptance integral {acc['acceptance_integral_cm2_sr']:.3g} cm2 sr")
    def _fmt(v, f="{:.4f}"):
        return "n/a" if v is None else f.format(v)
    print(f"  transmission median {_fmt(result['transmission']['median'], '{:.3f}')}")
    if "tunnel" in result:
        t = result["tunnel"]
        ic = t.get("integral_ratio_common_bins")
        if ic:
            print(f"  tunnel weighted integral ratio {_fmt(ic['sim_ratio'])} "
                  f"+- {_fmt(ic['sim_ratio_err'])} vs prediction "
                  f"{_fmt(ic['expected_ratio'])} on {ic['n_common_bins']} common bins")
        else:
            print(f"  tunnel ratio median {_fmt(t['ratio_median'])}")
    if "legacy" in result:
        print(f"  full/legacy rate {result['legacy']['full_over_legacy_integral']:.3f}")
    if "measured_comparison" in result:
        c = result["measured_comparison"]
        def _p(d):
            v = d.get("p")
            return "n/a" if v is None else f"{v:.2g}"
        print(f"  KS Q_tot p={_p(c['q_tot_vertical'])}  "
              f"r p={_p(c['sharing_r'])}  theta p={_p(c['theta_reco'])}")
    print(f"  figures: {', '.join(sorted(f for f in os.listdir(args.out) if f.endswith('.png')))}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

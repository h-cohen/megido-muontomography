#!/usr/bin/env python3
"""Result figures for the setup report (read-only over the analysis outputs)."""

from __future__ import annotations

import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "reports/figures")


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def load(p):
    with open(p) as f:
        return json.load(f)


def arr(x):
    return np.array([[np.nan if v is None else v for v in row] for row in x],
                    dtype=float)


def main():
    os.makedirs(OUT, exist_ok=True)
    plt = _plt()
    A = load(os.path.join(ROOT, "runs/E01_analysis/maps_as_fitted/e01_maps.json"))
    C = load(os.path.join(ROOT, "runs/E01_analysis/maps_continuous/e01_maps.json"))
    tb = np.array(A["meta"]["theta_edges_deg"])
    tc = 0.5 * (tb[:-1] + tb[1:])

    # ---- resolution: 68 % and 95 % vs theta, both branch modes
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.3))
    for ax, q in zip(axs, ("space_angle_68", "space_angle_95")):
        for src, lab, col in ((A, "as_fitted", "#c0392b"),
                              (C, "continuous", "#1f4f9d")):
            for smp, ls in (("signal", "-"), ("clean", "--")):
                r = src["rock"][f"resolution_{smp}"]
                v = np.array([np.nan if x is None else x for x in r[q]])
                ax.plot(tc, v, ls, color=col, marker="o", ms=3,
                        label=f"{lab}, {smp}")
        ax.set(xlabel="true zenith θ [deg]", ylabel="space angle [deg]",
               title=("68 % containment" if q.endswith("68")
                      else "95 % containment"))
        ax.grid(alpha=0.3)
    axs[0].legend(fontsize=7)
    fig.suptitle("Angular resolution vs θ, R3 (signal = primary-crossed "
                 "4-of-4; clean = four pairs)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig_results_resolution_modes.png"), dpi=130)
    plt.close(fig)

    # ---- efficiency and rate vs theta
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.3))
    r = A["rock"]
    axs[0].plot(tc, r["reco_efficiency_vs_theta"], "o-", label="signal")
    eff = np.array(r["reco_efficiency_vs_theta"])
    axs[0].set(xlabel="true θ [deg]", ylabel="signal-track efficiency",
               title="reconstruction efficiency vs θ (R3)")
    axs[0].grid(alpha=0.3)
    axs[0].legend(fontsize=8)
    axs[0].set_ylim(0, 1.05)
    for key, lab in (("rate_map_hz", "signal"), ("rate_map_all_hz", "all"),
                     ("rate_map_mip_hz", "mip"), ("rate_map_clean_hz", "clean")):
        prof = np.nansum(arr(r[key]), axis=1)
        axs[1].plot(tc, prof, "o-", ms=3, label=lab)
    axs[1].set(xlabel="true θ [deg]", ylabel="rate [s$^{-1}$]",
               title="rate vs θ (R3, per 5° bin)", yscale="log")
    axs[1].grid(alpha=0.3, which="both")
    axs[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig_results_efficiency.png"), dpi=130)
    plt.close(fig)

    # ---- tunnel ratio per theta: weighted ratio vs expectation
    tun = A["tunnel"]
    r3 = arr(tun["rate_ratio_map"])
    exp = arr(tun["expected_ratio_map"])
    n3 = arr(A["transmission"]["n_rock"])
    n2 = arr(A["transmission"]["n_sky"])  # not used; keep names explicit
    rate3 = arr(A["rock"]["rate_map_hz"])
    # tunnel-off rate map is not stored; reconstruct from ratio*rate3
    with np.errstate(invalid="ignore"):
        rate2 = rate3 / r3
    sim, pre, err = [], [], []
    for i in range(len(tc)):
        m = np.isfinite(r3[i]) & np.isfinite(exp[i]) & (rate3[i] > 0)
        if not m.any():
            sim.append(np.nan)
            pre.append(np.nan)
            err.append(np.nan)
            continue
        s = np.sum(rate3[i][m]) / np.sum(rate2[i][m])
        sim.append(s)
        pre.append(np.sum(rate2[i][m] * exp[i][m]) / np.sum(rate2[i][m]))
        err.append(np.nan)
    fig, ax = plt.subplots(figsize=(7.4, 4.2))
    ax.errorbar(tc, sim, yerr=None, fmt="o-", label="R3/R2 simulation")
    ax.plot(tc, pre, "s--", color="k", label="straight-line prediction")
    ax.axhline(1.0, color="grey", lw=0.7)
    ax.set(xlabel="true zenith θ [deg]",
           ylabel="rate ratio (tunnel on / off)",
           title="Tunnel effect vs θ (common bins, rate-weighted)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig_results_tunnel_ratio.png"), dpi=130)
    plt.close(fig)
    print("wrote result figures")


if __name__ == "__main__":
    main()

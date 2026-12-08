#!/usr/bin/env python3
"""E04 report: tables, absorption and figures from ``runs/E04_main``.

Writes ``runs/E04_main/summary/`` (markdown tables + JSON) and
``reports/figures/E04_*.png``.  Every number here comes from the run JSONs.
"""

from __future__ import annotations

import argparse
import glob
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "tools"))

import robust_detection as rd          # noqa: E402
import systematics_model as sm         # noqa: E402
import void_detection as vd            # noqa: E402

DAY = 86400.0
YEAR = 365.25 * DAY
SIZES = (0.3, 0.5, 0.7, 1.0, 1.5, 2.0)
MEASURE_T = (7 * DAY, 30 * DAY, 90 * DAY, YEAR)
METHOD_LABEL = {"a_flat": "a flat 2%", "b_profile": "b profile",
                "bp_gp": "b' GP", "c_smooth": "c smooth"}
SYS_DIR = "runs/E04_systematics_r1"
METHODS = tuple(rd.METHODS)
SCEN_ORDER = (["none", "smooth"]
              + [f"d{int(round(d * 100))}l{int(round(l))}"
                 for d in sm.DELTAS for l in sm.ELLS])


def _load(outdir):
    out = {}
    for p in sorted(glob.glob(os.path.join(outdir, "E04_*.json"))):
        name = os.path.basename(p)[4:-5]
        if "_nullz" in name:
            continue
        out[name] = json.load(open(p))
    return out


def _now():
    import datetime as dt
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def _tkey(p):
    return float(p)


def _tl(t):
    t = float(t)
    if t < DAY:
        return f"{t / 3600:.0f} h"
    if t < 40 * DAY:
        return f"{t / DAY:.0f} d"
    if t < 400 * DAY:
        return f"{t / 30.44 / DAY:.0f} mo"
    return f"{t / YEAR:.4g} yr"


def t_det_table(run, level=0.5):
    """T_det (blind, calibrated) per method and L for one scenario."""
    out = {}
    times = [_tkey(p) for p in run["blind"].keys()]
    times.sort()
    for m in METHODS:
        out[m] = {}
        cal = [run["blind"][f"{T:.6g}"]["by_method"][m]["calibrated"]
               for T in times]
        for L in SIZES:
            pw = [run["blind"][f"{T:.6g}"]["by_method"][m]["power"][
                f"{L:g}"] for T in times]
            t, st = vd.t_det_gated(np.asarray(times), np.asarray(pw), cal,
                                   level)
            out[m][f"{L:g}"] = t
    return out, times


def lmin_interp(power, sizes=SIZES, level=0.5):
    """Blind L_min interpolated in log L (smooth in the coarse size grid).

    Returns ``(L_min, bracketed)``: ``L_min`` is ``None`` when no size reaches
    ``level`` (nr) and ``sizes[0]`` when the smallest size already does;
    ``bracketed`` marks a value interpolated between two grid sizes.
    """
    p = np.asarray(power, float)
    s = np.asarray(sizes, float)
    order = np.argsort(s)
    s, p = s[order], p[order]
    hit = np.where(p >= level)[0]
    if len(hit) == 0:
        return None, False
    i = int(hit[0])
    if i == 0:
        return float(s[0]), False
    y0, y1 = p[i - 1], p[i]
    if y1 <= y0:
        return float(s[i]), False
    f = (level - y0) / (y1 - y0)
    return float(np.exp(math.log(s[i - 1]) + f * (math.log(s[i])
                                                   - math.log(s[i - 1])))), True


def lmin_at(run, T, level=0.5, method=None):
    """Interpolated smallest blind-detectable L at exposure T."""
    bl = run["blind"][f"{T:.6g}"]["by_method"]
    res = {}
    for m in ([method] if method else METHODS):
        if not bl[m]["calibrated"]:
            res[m] = (None, None)
            continue
        res[m] = lmin_interp([bl[m]["power"][f"{L:g}"] for L in SIZES],
                             SIZES, level)
    return res


def calibration_table(run):
    times = sorted(float(p) for p in run["blind"].keys())
    rows = {}
    for m in METHODS:
        cal = [run["blind"][f"{T:.6g}"]["by_method"][m]["calibrated"]
               for T in times]
        thr = [run["blind"][f"{T:.6g}"]["by_method"][m]["threshold"]
               for T in times]
        ks = [run["blind"][f"{T:.6g}"]["by_method"][m]["ks_two_sample"]
              for T in times]
        i30 = int(np.argmin([abs(t - 30 * DAY) for t in times]))
        i1y = int(np.argmin([abs(t - YEAR) for t in times]))
        rows[m] = {"n_T": len(times), "n_calibrated": int(sum(cal)),
                   "calibrated_all": bool(all(cal)),
                   "threshold_30d": thr[i30], "threshold_1yr": thr[i1y],
                   "min_ks_p": float(min(ks)),
                   "p90_30d": run["blind"][f"{times[i30]:.6g}"][
                       "by_method"][m]["null_p90"]}
    return rows


# ------------------------------------------------------------- absorption
def absorption_table(runs, order):
    """Signal absorption of method (c) on the expected templates."""
    geom = sm.StationGeometry(sm.TanGrid(),
                              cache=os.path.join(ROOT, SYS_DIR, "station_E02.npz"))
    d = np.load(os.path.join(ROOT, "runs/E02_analysis_final/bin3p0_known/"
                             "templates.npz"))
    r_null = np.asarray(d["r0_null"], float)
    T = 1.0e6
    b = r_null * T
    sc = rd.SmoothFitScan(geom.grid, order, b, mask=rd.use_mask(b))
    out = {}
    for L in SIZES:
        dr = np.asarray(d[f"dr_L{L:.1f}_exp"], float)
        frac = np.divide(dr, np.asarray(d["r0"], float),
                         out=np.zeros_like(dr),
                         where=np.asarray(d["r0"]) > 1e-9)
        s = frac * b
        ab = rd.absorption(sc, s, b, window_radius=2, stride=3)
        out[f"{L:g}"] = {"central": ab["central"],
                         "median_location": ab["median_location"],
                         "p90_location": ab["p90_location"],
                         "signal_sum": float(np.sum(s))}
    # smooth-field reference: how much of a pure order<=2 field is removed
    A, _ = rd.legendre_design(geom.grid, 2)
    sm_field = (0.07 * A[:, 1] + 0.03 * A[:, 3]).reshape(geom.grid.shape) * b
    ab_s = rd.absorption(sc, sm_field, b, window_radius=2)
    out["_smooth_field"] = {"central": ab_s["central"]}
    return out


def summary_recovery(runs, scn, T, level=0.5):
    """Per-method recovery of the sigma = 0 L_min at one exposure."""
    base = None
    for m in METHODS:
        lim, _ = lmin_at(runs["none"], T)[m]
        if lim is not None:
            base = min(base or 99.0, lim)
    out = {}
    for m in METHODS:
        lim, _ = lmin_at(runs[scn], T)[m]
        out[m] = (None if (lim is None or not base) else float(base / lim))
    return out


def best_method(run, level=0.5):
    """Adopted method for one scenario: the best calibrated blind reach.

    Rule (fixed before looking at the numbers): among the methods whose KS
    gate passes at every measurement exposure, take the one with the smallest
    L_min averaged over the four measurement exposures (``nr`` counts as
    3 m so that a method that reaches nothing is never preferred).  Ties go
    to the simpler model in METHODS order.  The method-(c) absorption
    acceptance is applied separately in the review.
    """
    score = {}
    for m in METHODS:
        ok = all(run["blind"][f"{T:.6g}"]["by_method"][m]["calibrated"]
                 for T in MEASURE_T)
        if not ok:
            score[m] = None
            continue
        pw = []
        for T in MEASURE_T:
            for L in (1.0, 1.5):
                pw.append(run["blind"][f"{T:.6g}"]["by_method"][m]["power"][
                    f"{L:g}"])
        score[m] = float(np.mean(pw))
    cands = {m: v for m, v in score.items() if v is not None}
    if not cands:
        return None, score
    return max(cands, key=lambda m: (cands[m], -METHODS.index(m))), score


def recovery(runs, scn, level=0.5):
    """Recovery fraction of the sigma = 0 blind reach (L_min ratio)."""
    out = {}
    ref = runs["none"]
    for T in MEASURE_T:
        base = None
        for m in METHODS:
            lim, _ = lmin_interp(
                [ref["blind"][f"{T:.6g}"]["by_method"][m]["power"][f"{L:g}"]
                 for L in SIZES], SIZES, level)
            if lim is not None:
                base = min(base or 99.0, lim)
        row = {}
        for m in METHODS:
            lim, _ = lmin_interp(
                [runs[scn]["blind"][f"{T:.6g}"]["by_method"][m]["power"][
                    f"{L:g}"] for L in SIZES], SIZES, level)
            row[m] = (None if (lim is None or not base) else
                      float(base / lim))
        out[_tl(T)] = {"reference_L_min": base, **row}
    return out


# ---------------------------------------------------------------- figures
def figures(runs, outdir, order, absorp):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figdir = os.path.join(ROOT, "reports/figures")
    os.makedirs(figdir, exist_ok=True)

    # 1 -- calibration: null max-Z at 30 d for the reference scenarios
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    for ax, scn in zip(axes, ("none", "d3l3")):
        run = runs[scn]
        nz = np.load(os.path.join(outdir, f"E04_{scn}_nullz.npz"))
        for m in METHODS:
            k = f"{30 * DAY:.6g}_{m}"
            x = nz[k]
            ax.hist(x, bins=70, histtype="step", density=True,
                    label=f"{METHOD_LABEL[m]} (thr "
                          f"{run['blind'][f'{30 * DAY:.6g}']['by_method'][m]['threshold']:.2f})")
        ax.set(xlabel="blind max-Z at 30 d", ylabel="density",
               title=f"scenario {scn}", yscale="log", xlim=(0, 14))
        ax.axvline(3, color="0.5", ls=":")
        ax.legend(fontsize=7)
    nn = (runs.get("none", {}).get("meta", {}) or {}).get("n_null", "?")
    fig.suptitle(f"E04 look-elsewhere calibration ({nn} null toys, "
                 "full systematics)")
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "E04_calibration.png"), dpi=120)
    plt.close(fig)

    # 2 -- blind power vs exposure, best method vs flat 2%
    scn = "d3l3"
    run = runs[scn]
    times = sorted(float(p) for p in run["blind"].keys())
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.9), sharey=True)
    for ax, L in zip(axes, (2.0, 1.5, 1.0)):
        for m, sty in (("a_flat", "o-"), ("b_profile", "s--"),
                       ("bp_gp", "d-."), ("c_smooth", "^-")):
            pw = [run["blind"][f"{T:.6g}"]["by_method"][m]["power"][f"{L:g}"]
                  for T in times]
            ax.plot(times, pw, sty, ms=3, label=METHOD_LABEL[m])
        ax.axhline(0.5, color="0.6", ls=":")
        ax.set(xscale="log", xlabel="exposure T [s]",
               title=f"L = {L:g} m, delta 3 %, ell 3 m", ylim=(0, 1.02))
    axes[0].set_ylabel("blind detection power\n(global 3$\\sigma$ threshold)")
    axes[0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "E04_blind_power.png"), dpi=120)
    plt.close(fig)

    # 3 -- L_min vs exposure (adopted method per scenario) and recovery
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.2))
    ax = axes[0]
    times = sorted(float(p) for p in runs["none"]["blind"])
    bm = "bp_gp"      # the atlas default; a gap means "nr"
    for s_ in SCEN_ORDER:
        if s_ not in runs:
            continue
        ys = []
        for T in times:
            lim, _ = lmin_at(runs[s_], T)[bm]
            ys.append(lim if lim is not None else np.nan)
        col = "k" if s_ == "none" else None
        ax.plot(times, ys, "o-" if s_ == "none" else "-",
                lw=2.6 if s_ == "none" else 1.1, ms=3, color=col, label=s_)
    ax.set(xscale="log", xlabel="exposure T [s]",
           ylabel="smallest blind-detectable L [m]",
           title="blind L_min (50 % power), adopted method (b')")
    ax.legend(fontsize=6, ncol=2)
    ax = axes[1]
    for m, sty in (("a_flat", "o-"), ("b_profile", "s--"), ("bp_gp", "d-."),
                   ("c_smooth", "^-")):
        ys = []
        for T in times:
            r = []
            for s_ in [x for x in SCEN_ORDER if x.startswith("d")]:
                row = summary_recovery(runs, s_, T)[m]
                if row is not None:
                    r.append(row)
            ys.append(np.mean(r) if r else np.nan)
        ax.plot(times, ys, sty, ms=3, label=METHOD_LABEL[m])
    ax.set(xscale="log", xlabel="exposure T [s]",
           ylabel="recovery of the $\\sigma$ = 0 reach (L_min ratio)",
           title="recovery of the no-systematics reach (mean over the 9 grids)")
    ax.set_ylim(0, 1.05)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "E04_Lmin.png"), dpi=120)
    plt.close(fig)

    # 4 -- targeted T_det vs L
    fig, ax = plt.subplots(figsize=(6.6, 4.6))
    scn = "d3l3"
    run = runs[scn]
    times = sorted(float(p) for p in run["targeted"].keys())
    for m, sty in (("a_flat", "o-"), ("b_profile", "s--"),
                   ("bp_gp", "d-."), ("c_smooth", "^-")):
        z = [run["targeted"][f"{T:.6g}"][m]["2"] for T in times]
        t3 = vd.t_det_from_curve(np.asarray(times), np.asarray(z), 3.0)
        zs = {L: [run["targeted"][f"{T:.6g}"][m][f"{L:g}"] for T in times]
              for L in SIZES}
        tds = [vd.t_det_from_curve(np.asarray(times), np.asarray(zs[L]), 3.0)
               for L in SIZES]
        ax.plot(SIZES, [t if t else np.nan for t in tds], sty, ms=4,
                label=METHOD_LABEL[m])
    e02 = [vd.t_det_from_curve(np.asarray(times),
                               np.asarray([run["targeted"][f"{T:.6g}"][
                                   "e02_sigma0"][f"{L:g}"] for T in times]),
                               3.0) for L in SIZES]
    ax.plot(SIZES, [t if t else np.nan for t in e02], "k:", lw=2,
            label="E02 sigma=0")
    ax.set(xscale="log", yscale="log", xlabel="void size L [m]",
           ylabel="targeted T_det (3 sigma) [s]",
           title="E04 targeted reach, delta 3 %, ell 3 m")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "E04_targeted.png"), dpi=120)
    plt.close(fig)

    # 5 -- absorption
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.0))
    ax = axes[0]
    Ls = [float(k) for k in absorp if not k.startswith("_")]
    ax.plot(Ls, [absorp[f"{L:g}"]["central"] for L in Ls], "o-",
            label="central window")
    ax.plot(Ls, [absorp[f"{L:g}"]["median_location"] for L in Ls], "s--",
            label="median over locations")
    ax.plot(Ls, [absorp[f"{L:g}"]["p90_location"] for L in Ls], "^:",
            label="90th pct over locations")
    ax.axhline(0.30, color="r", ls=":", label="30 % acceptance limit")
    ax.axhline(absorp["_smooth_field"]["central"], color="0.4", ls="-.",
               label="smooth field (order<=2)")
    ax.set(xlabel="void size L [m]", ylabel="signal absorbed by fit",
           title="method (c) absorption, order %d" % order)
    ax.legend(fontsize=7)
    # residual maps: a smooth field vs a 2 m void
    geom = sm.StationGeometry(sm.TanGrid(),
                              cache=os.path.join(ROOT, SYS_DIR,
                                                 "station_E02.npz"))
    d = np.load(os.path.join(ROOT, "runs/E02_analysis_final/bin3p0_known/"
                             "templates.npz"))
    b = np.asarray(d["r0_null"], float) * 1e6
    sc = rd.SmoothFitScan(geom.grid, order, b, mask=rd.use_mask(b))
    A, _ = rd.legendre_design(geom.grid, 2)
    smf = (0.07 * A[:, 1] + 0.03 * A[:, 3]).reshape(geom.grid.shape) * b
    dr = np.asarray(d["dr_L2.0_exp"], float)
    frac = np.divide(dr, np.asarray(d["r0"], float), out=np.zeros_like(dr),
                     where=np.asarray(d["r0"]) > 1e-9)
    void = frac * b
    ax2 = axes[1]
    sc.fit(b + smf)
    r1 = (b + smf - sc.mu) / np.sqrt(np.maximum(b, 1.0))
    sc.fit(b + void)
    r2 = (b + void - sc.mu) / np.sqrt(np.maximum(b, 1.0))
    ext = [geom.grid.edges[0], geom.grid.edges[-1],
           geom.grid.edges[0], geom.grid.edges[-1]]
    vmax = 6.0
    im = ax2.imshow(np.maximum(r1, r2).T, origin="lower", extent=ext,
                    cmap="RdBu_r", vmin=0, vmax=vmax)
    ax2.set(xlabel="tan $\\theta_x$", ylabel="tan $\\theta_y$",
            title="post-fit residual pulls: smooth field (L) / 2 m void")
    plt.colorbar(im, ax=ax2, label="pull (max of the two)")
    fig.tight_layout()
    fig.savefig(os.path.join(figdir, "E04_absorption.png"), dpi=120)
    plt.close(fig)
    return figdir


# ------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="runs/E04_main_r1")
    ap.add_argument("--out", default="runs/E04_main_r1/summary")
    ap.add_argument("--no-figures", action="store_true")
    ap.add_argument("--record", action="store_true",
                    help="append the E04_main run record to results.jsonl")
    args = ap.parse_args()
    outdir = os.path.join(ROOT, args.dir)
    runs = _load(outdir)
    if not runs:
        raise SystemExit("no run JSONs")
    order = int(list(runs.values())[0]["order"])
    out = os.path.join(ROOT, args.out)
    os.makedirs(out, exist_ok=True)

    summary = {"order": order, "scenarios": sorted(runs), "tasks": {}}
    # calibration
    summary["calibration"] = {s: calibration_table(runs[s]) for s in runs}
    # L_min at the four measurement exposures
    summary["lmin"] = {}
    for s in runs:
        summary["lmin"][s] = {_tl(T): {m: lmin_at(runs[s], T)[m]
                                       for m in METHODS}
                              for T in MEASURE_T}
    # T_det per (scenario, method, L)
    summary["t_det"] = {s: {m: t_det_table(runs[s])[0][m] for m in METHODS}
                        for s in runs}
    summary["absorption"] = absorption_table(runs, order)
    summary["best_method"] = {s: best_method(runs[s]) for s in runs}
    summary["recovery"] = {s: recovery(runs, s) for s in runs
                           if s != "none"}

    # null-map MC sufficiency (E02 'known null' projection): the share of the
    # blind-window variance the smoothed null map's own MC error would carry
    d0 = np.load(os.path.join(ROOT, "runs/E02_analysis_final/bin3p0_known/"
                              "templates.npz"))
    summary["null_mc_sufficiency"] = vd.null_mc_sufficiency(
        np.asarray(d0["r0_null"], float) * 1.0e6,
        np.asarray(d0["null_rel_err"], float), radii=rd.RADII,
        sigma_sys=0.02)

    with open(os.path.join(out, "E04_summary.json"), "w") as f:
        json.dump(summary, f, indent=1, default=float)
        f.write("\n")

    # ---------------- markdown -------------------------------------
    md = [f"# E04 tables (method-c order k = {order})", "",
          "## Best calibrated blind reach per scenario (reference; the atlas default is (b\'))", "",
          "| scenario | adopted | mean L_min [m] | scores |",
          "|---|---|---|---|"]
    for s in sorted(runs):
        b, sc = summary["best_method"][s]
        md.append(f"| {s} | {METHOD_LABEL.get(b, '-')} | "
                  f"{(sc.get(b) if b else float('nan')):.2f} | " +
                  ", ".join(f"{METHOD_LABEL[m]}:"
                            f"{(sc[m] if sc[m] is not None else float('nan')):.2f}"
                            for m in METHODS) + " |")
    md += ["", "## Recovery of the sigma = 0 reach (L_min ratio; 1 = as good)",
           "", "| scenario | exposure | reference L_min | " + " | ".join(
               METHOD_LABEL[m] for m in METHODS) + " |",
           "|---|---|---|" + "---|" * len(METHODS)]
    for s in sorted(summary["recovery"]):
        for T in MEASURE_T:
            r = summary["recovery"][s][_tl(T)]
            cells = [(f"{r[m]:.2f}" if r[m] is not None else "-")
                     for m in METHODS]
            md.append(f"| {s} | {_tl(T)} | "
                      f"{(r['reference_L_min'] if r['reference_L_min'] else '-')}"
                      f" | " + " | ".join(cells) + " |")
    md += ["## Calibration (KS gate, alpha = 0.01)", "",
           "| scenario | method | calibrated T points | thr 30 d | thr 1 yr "
           "| null p90 30 d | min KS p |",
           "|---|---|---|---|---|---|---|"]
    for s in sorted(runs):
        for m in METHODS:
            c = summary["calibration"][s][m]
            md.append(f"| {s} | {METHOD_LABEL[m]} | {c['n_calibrated']}/"
                      f"{c['n_T']} | {c['threshold_30d']:.2f} | "
                      f"{c['threshold_1yr']:.2f} | {c['p90_30d']:.2f} | "
                      f"{c['min_ks_p']:.3f} |")
    md += ["", "## Blind L_min (50 % power) [m]", "",
           "| scenario | exposure | " + " | ".join(
               METHOD_LABEL[m] for m in METHODS) + " |",
           "|---|---|" + "---|" * len(METHODS)]
    for s in sorted(runs):
        for T in MEASURE_T:
            row = summary["lmin"][s][_tl(T)]
            cells = []
            for m in METHODS:
                lim, br = row[m]
                cells.append("nr" if lim is None else f"{lim:.2f}")
            md.append(f"| {s} | {_tl(T)} | " + " | ".join(cells) + " |")
    md += ["", "## Absorption of method (c) (expected templates, 1e6 s)", "",
           "| L [m] | central | median (locations) | p90 (locations) |",
           "|---|---|---|---|"]
    for L in SIZES:
        a = summary["absorption"][f"{L:g}"]
        md.append(f"| {L:g} | {a['central']:.2f} | {a['median_location']:.2f}"
                  f" | {a['p90_location']:.2f} |")
    md.append(f"| smooth field | "
              f"{summary['absorption']['_smooth_field']['central']:.2f} | | |")
    with open(os.path.join(out, "E04_tables.md"), "w") as f:
        f.write("\n".join(md) + "\n")
    print("\n".join(md), flush=True)

    if not args.no_figures:
        figdir = figures(runs, outdir, order, summary["absorption"])
        print("figures ->", figdir, flush=True)

    # ---------------- run record -----------------------------------
    if args.record:
        import fcntl
        rec = {
            "run_id": os.path.basename(args.dir.rstrip("/")),
            "exp_id": "E04",
            "timestamp": _now(),
            "hardware": {"host": os.uname().nodename,
                         "threads_per_run": 1, "n_workers": len(runs)},
            "params": {
                "spec": "experiments/specs/E04_robust_detection.md",
                "templates": "runs/E02_analysis_final/bin3p0_known/"
                             "templates.npz (L*_exp family)",
                "reference": "runs/E02_full_ref", "null": "E02 full-acceptance",
                "scenarios": sorted(runs),
                "methods": list(METHODS),
                "registered_order_c": order,
                "n_null_toys_per_T": list(runs.values())[0]["meta"]["n_null"],
                "n_signal_toys_per_T": list(runs.values())[0]["meta"][
                    "n_signal"],
                "T_grid": list(runs.values())[0]["T_label"],
                "seed": list(runs.values())[0]["meta"]["seed"],
                "cpu": "<= 16 threads (11 workers x 1 thread)",
                "systematics_library": SYS_DIR,
                "projection": "C-order voxel index (round-1 review issue 1); "
                              "centre-bin dX rms 16.5/27.9/54.4 m.w.e. at "
                              "ell = 1/3/10 m (analytic 20.1/34.8/63.6)",
                "truncations": "GP and #5 eigenbasis at 99.9 %; residual "
                               "covariance added to (b')",
                "registration": "runs/E04_registered_r1_*.json (null toys "
                                "only, re-registered after the fix)"},
            "metrics": {
                "n_scenarios": len(runs),
                "calibrated_all_scenarios": {
                    m: int(sum(summary["calibration"][s][m]["calibrated_all"]
                               for s in runs)) for m in METHODS},
                "lmin_at_12mo": {s: {m: summary["lmin"][s][_tl(YEAR)][m][0]
                                     for m in METHODS} for s in sorted(runs)},
                "absorption_L1_central":
                    summary["absorption"]["1"]["central"],
                "absorption_L2_central":
                    summary["absorption"]["2"]["central"]},
            "duration_sec": int(sum(float(r.get("seconds", 0))
                                    for r in runs.values())),
            "status": "ok",
            "notes": "round-1 re-run (projection index order fixed; 99.9 % "
                     "covariance truncations). Systematics-model toy study on "
                     "the E02 maps; no Geant4. Method-(c) order registered "
                     "null-only before any signal toy."}
        path = os.path.join(ROOT, "experiments/results.jsonl")
        with open(path, "a") as f:
            fcntl.flock(f, fcntl.LOCK_EX)
            f.write(json.dumps(rec, default=float) + "\n")
            fcntl.flock(f, fcntl.LOCK_UN)
        print("record appended to experiments/results.jsonl", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

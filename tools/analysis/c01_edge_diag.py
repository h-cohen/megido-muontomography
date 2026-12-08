#!/usr/bin/env python3
"""C01 r1 — measured-only edge diagnostic and re-digitalised pilot comparison.

Answers C01 review r1 issue 2 / §7.1: is the large-|tan| data/sim deficit a
*geometric acceptance* difference (detector geometry / tangent lever arm) or a
*measured-production selection* effect (edge-bar single-hit deletion, the DAQ
flag charge cut, gain spread, pedestal neighbour selection)?

Measured-only evidence (nothing from the simulation; the fine 800 x 800
`txty` map is used throughout, 0.005 bins):
  * the |tx| and |ty| marginals in 0.05 bins of |t|, their support and the
    linear-aperture extrapolation of the acceptance edge;
  * the producer quantisation: the hit-position comb period (0.4 cm = pitch/4)
    and the tangent comb / beat period.  Their ratio is the lever arm D used
    for the slope, independently of any flux model;
  * the bar-hit deficits of bars 0/22 per layer and the position support.

Simulation side, per re-digitalised variant:
  * the selection efficiency vs |tan| (mip tracks / events with detector hits);
  * the edge-bar single-bar share vs |tan| (the deletion mechanism);
  * the |tx|,|ty| marginals and the data/sim ratio in 1-D with errors, and its
    flatness inside the clean region |tan| <= 0.6 / 0.7;
  * the 2-D data/sim ratio map (0.1 bins).

Usage:
  uv run python tools/analysis/c01_edge_diag.py \
      --sim base=runs/C01_pilot_r0p48/digi/tracks.npz \
      --sim r1flag=runs/C01_pilot_r0p48/digi_r1flag/tracks.npz \
      --sim r1edge=runs/C01_pilot_r0p48/digi_r1edge/tracks.npz \
      --sim r1full=runs/C01_pilot_r0p48/digi_r1full/tracks.npz \
      -o runs/C01_edge_r1
"""

import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)

import flux_calibration as fc  # noqa: E402
import void_detection as vd  # noqa: E402

PITCH_CM = 1.6
RBINS = np.arange(0.0, 1.2001, 0.05)      # |t| bins for the 1-D ratio
EDGE_FIT_WINDOW = (0.55, 0.85)            # linear-aperture extrapolation
SUPPORT_FRAC = 1.0e-5                     # "populated" bin threshold


# ------------------------------------------------------------------ helpers
def _fft_period(y, step, pmin, pmax):
    """Dominant period of a comb in `y` restricted to [pmin, pmax]."""
    if len(y) < 8 or np.allclose(y, y.mean()):
        return float("nan")
    ft = np.abs(np.fft.rfft(y - y.mean()))
    fr = np.fft.rfftfreq(len(y), d=step)
    ok = (fr > 0) & (1.0 / np.maximum(fr, 1e-30) >= pmin) \
        & (1.0 / np.maximum(fr, 1e-30) <= pmax)
    if not ok.any():
        return float("nan")
    k = int(np.flatnonzero(ok)[np.argmax(ft[ok])])
    return float(1.0 / fr[k])


def _marg_frac(abs_t, weights, bins=RBINS):
    n = np.histogram(np.asarray(abs_t).ravel(), bins=bins,
                     weights=np.asarray(weights, float).ravel())[0]
    return n, n / max(n.sum(), 1.0)


def _edge_extrapolation(rc, frac, window=EDGE_FIT_WINDOW):
    """Linear-aperture zero crossing of the per-axis marginal.

    dN/dt = a + b*t over the roll-off region; the edge is -a/b.  Both data and
    simulations are fitted identically, so the *difference* of the two edges
    (in the same tangent units) is the geometric statement.
    """
    ok = (rc >= window[0]) & (rc <= window[1]) & (frac > 0)
    if ok.sum() < 3:
        return float("nan"), float("nan")
    p, cov = np.polyfit(rc[ok], frac[ok], 1, w=np.sqrt(frac[ok]), cov=True)
    if p[0] >= 0 or p[1] <= 0:
        return float("nan"), float("nan")
    edge = -p[0] / p[1]
    return float(edge), float(abs(edge) * np.sqrt(max(cov[0, 0], 0) / p[0] ** 2
                                                + max(cov[1, 1], 0) / p[1] ** 2))


def _support(rc, frac, thr=SUPPORT_FRAC):
    ok = np.flatnonzero(frac > thr)
    return float(rc[ok].max()) if len(ok) else float("nan")


def _ratio(nd, ns, bins=RBINS):
    """data/sim per bin with Poisson errors (data) and sqrt(N) (sim)."""
    out = []
    for a, b, d, s in zip(bins[:-1], bins[1:], nd, ns):
        ed, es = np.sqrt(d) if d > 0 else 0.0, np.sqrt(s) if s > 0 else 0.0
        r = (d / s) if s > 0 else None
        e = (r * np.sqrt((ed / max(d, 1)) ** 2 + (es / max(s, 1)) ** 2)
             if r else None)
        out.append({"lo": float(a), "hi": float(b), "data": float(d),
                    "sim": float(s), "ratio": r, "err": e})
    return out


def _flatness(bins, rmax):
    b = [x for x in bins if x["ratio"] and 0.5 * (x["lo"] + x["hi"]) <= rmax]
    if len(b) < 3:
        return None
    y = np.array([x["ratio"] for x in b])
    e = np.maximum(np.array([x["err"] for x in b]), 1e-12)
    w = 1.0 / e ** 2
    c = float((y * w).sum() / w.sum())
    chi2 = float((w * (y - c) ** 2).sum())
    return {"const": c, "chi2": chi2, "ndf": len(b) - 1,
            "chi2_ndf": chi2 / max(len(b) - 1, 1), "n_bins": len(b),
            "max_r": float(rmax)}


# ---------------------------------------------------------------- measured
def measured_diag(path):
    import uproot

    f = uproot.open(path)
    h = f["txty"]                       # 800 x 800, 0.005 bins on [-2, 2]
    v = np.asarray(h.values(flow=False), float)
    e = np.asarray(h.axes[0].edges(), float)
    cx = 0.5 * (e[:-1] + e[1:])
    X, Y = np.meshgrid(cx, cx)
    out = {"path": os.path.relpath(os.path.abspath(path), ROOT),
           "n_events": float(v.sum()), "bin_width": float(np.diff(cx)[0])}
    for nm, axis in (("tx", X), ("ty", Y)):
        n, fr = _marg_frac(np.abs(axis), v)
        rc = 0.5 * (RBINS[:-1] + RBINS[1:])
        edge, eerr = _edge_extrapolation(rc, fr)
        out[f"marg_{nm}"] = {"r": rc.tolist(), "counts": n.tolist(),
                             "frac": fr.tolist()}
        out[f"edge_{nm}"] = {"linear_extrapolation": edge, "err": eerr,
                             "support": _support(rc, fr),
                             "window": list(EDGE_FIT_WINDOW)}
    # producer quantisation: position comb (cm) and tangent comb / lever arm
    pos = {}
    for i in (0, 2):
        hp = f[f"Hit Position cm Layer{i}"]
        pv = np.asarray(hp.values(flow=False), float)
        pc = np.asarray(hp.axes[0].centers(), float)
        ok = (pc > 2.0) & (pc < 36.0)
        pos[f"L{i}"] = _fft_period(pv[ok], float(np.diff(pc)[0]), 0.1, 3.0)
    strip = v[np.abs(cx) < 0.05, :].sum(0)
    ok = (np.abs(cx) > 0.10) & (np.abs(cx) < 0.95)
    tan_p = _fft_period(strip[ok], float(np.diff(cx)[0]), 0.005, 0.08)
    pcm = float(np.nanmedian(list(pos.values())))
    out["comb"] = {"position_period_cm": pos, "tangent_period": tan_p,
                   "lever_arm_cm": (pcm / tan_p) if tan_p and np.isfinite(tan_p) else None,
                   "note": "D = position-quantum / tangent-quantum; the "
                           "position quantum is pitch/4 = 0.4 cm"}
    # bar hits: edge-bar deficit per layer
    bars = {}
    for i in range(4):
        b = np.asarray(f[f"bar hits Layer{i}"].values(flow=False), float)
        inner = b[1:-1].mean()
        bars[f"L{i}"] = {"bar0_rel": float(b[0] / inner),
                         "bar1_rel": float(b[1] / inner),
                         "bar21_rel": float(b[-2] / inner),
                         "bar22_rel": float(b[-1] / inner)}
    out["bar_hits"] = bars
    # independent slope estimator: XY01m..XY10m are the positions extrapolated
    # to a plane at d = 1, 2, 5, 7, 10 m divided by d, i.e. u = t + x0/d
    # (mean 0.192 m / d + <t>).  XY10m is therefore the tangent marginal
    # smeared by a +-0.019 uniform term: an independent acceptance-edge check.
    xy = {}
    for nm, d in (("XY02m", 2.0), ("XY10m", 10.0)):
        hh = f[nm]
        vv = np.asarray(hh.values(flow=False), float)
        cc = np.asarray(hh.axes[0].centers(), float)
        Xh, _ = np.meshgrid(cc, cc)
        n_, fr = _marg_frac(np.abs(Xh), vv)
        rc = 0.5 * (RBINS[:-1] + RBINS[1:])
        edge, eerr = _edge_extrapolation(rc, fr)
        xy[nm] = {"d_m": d, "edge_linear_extrapolation": edge, "err": eerr,
                  "support": _support(rc, fr)}
    out["independent_slope_marginals"] = xy
    supp = {}
    for i in range(4):
        hp = f[f"Hit Position cm Layer{i}"]
        pv = np.asarray(hp.values(flow=False), float)
        pc = np.asarray(hp.axes[0].centers(), float)
        cw = np.cumsum(pv) / pv.sum()
        q = lambda p: float(pc[min(np.searchsorted(cw, p), len(pc) - 1)])
        supp[f"L{i}"] = {"q0.001_cm": q(0.001), "q0.999_cm": q(0.999)}
    out["position_support"] = supp
    return out, v, (X, Y)


# ---------------------------------------------------------------- simulated
def _load_pool(paths):
    """Concatenated mip tracks, truth tangents and edge-bar flags of N pilots.

    Pooling independent pilots of the same detector and flux model is
    legitimate (different disk radii only change the normalisation, checked in
    C01_notes §3.4); the shape analysis needs the statistics.
    """
    tx, ty, tall, t0, mips, edges, meta, expo = ([] for _ in range(8))
    for p in paths:
        tr = fc.load_sim(p)
        mip = fc.sim_selection(tr)
        n = len(tr["theta_deg"])
        ones = np.ones(n, bool)
        tx.append(vd.tan_coords(tr, mip)[0])
        ty.append(vd.tan_coords(tr, mip)[1])
        tall.append(np.hypot(*vd.tan_coords(tr, ones)))
        t0.append(np.hypot(*vd.tan_coords(tr, ones)))
        mips.append(mip)
        eb = []
        for i in range(4):
            x = np.asarray(tr[f"x_reco_L{i}"])
            single = np.asarray(tr[f"mult_L{i}"]) == 1
            at_edge = np.isclose(x, 36.8, atol=0.05) | np.isclose(x, 1.6, atol=0.05)
            eb.append(single & at_edge)
        edges.append(np.stack(eb, axis=1).any(axis=1) & mip)
        meta.append(tr["_meta"])
        expo.append(float(tr["_exposure_s"]))
    nmip = int(np.concatenate(mips).sum())
    return {"tx": np.concatenate(tx), "ty": np.concatenate(ty),
            "tall": np.concatenate(tall), "t0": np.concatenate(t0),
            "mip": np.concatenate(mips), "edge": np.concatenate(edges),
            "meta": meta, "exposure": expo, "n_tracks": nmip,
            "rate_hz": float(nmip / sum(expo))}


def sim_diag(pool, meas_marg, edges_fine, label):
    tx, ty = pool["tx"], pool["ty"]
    mip = pool["mip"]
    out = {"path": label, "n_tracks": pool["n_tracks"],
           "exposure_s": pool["exposure"], "rate_hz": pool["rate_hz"],
           "meta": [{k: m.get(k) for k in
                     ("flag_floor_adc", "gain_spread", "pedestal_neighbour",
                      "edge_delete_single", "branch_mode")} for m in pool["meta"]]}
    rc = 0.5 * (RBINS[:-1] + RBINS[1:])
    for nm, t in (("tx", tx), ("ty", ty)):
        n_b, fr = _marg_frac(np.abs(t), np.ones(len(t)))
        edge, eerr = _edge_extrapolation(rc, fr)
        dm = meas_marg[f"marg_{nm}"]
        out[f"marg_{nm}"] = {"r": rc.tolist(), "counts": n_b.tolist(),
                             "frac": fr.tolist()}
        out[f"edge_{nm}"] = {"linear_extrapolation": edge, "err": eerr,
                             "support": _support(rc, fr)}
        r = _ratio(np.asarray(dm["counts"]), n_b)
        out[f"ratio_{nm}"] = r
        out[f"flat_{nm}"] = {f"r{rmax:.1f}": _flatness(r, rmax)
                             for rmax in (0.6, 0.7)}
        out[f"ratio_{nm}_cumulative"] = _cumulative_ratio(np.asarray(dm["counts"]), n_b)
    # selection efficiency vs |t| and edge-bar single share vs |t|
    eff, err, share = [], [], []
    for a, b in zip(RBINS[:-1], RBINS[1:]):
        na = int(((pool["t0"] >= a) & (pool["t0"] < b)).sum())
        sel = mip & (pool["tall"] >= a) & (pool["tall"] < b)
        nm_ = int(sel.sum())
        eff.append(nm_ / na if na else None)
        err.append((nm_ / na) * np.sqrt(1 / max(nm_, 1) + 1 / max(na, 1))
                   if na else None)
        share.append(float(pool["edge"][sel].sum() / max(nm_, 1)))
    out["selection_eff"] = {"r": rc.tolist(), "eff": eff, "err": err}
    out["edge_bar_single"] = {
        "r": rc.tolist(), "share": share,
        "frac_of_mip": float(pool["edge"].sum() / max(pool["n_tracks"], 1))}
    # 2-D sim map on the fine grid (for the 2-D data/sim ratio)
    ns = np.histogram2d(tx, ty, bins=(edges_fine, edges_fine))[0]
    e10 = np.linspace(-1.2, 1.2, 25)
    out["ratio2d"] = {"edges": e10.tolist(),
                      "sim": _rebin(ns, edges_fine, e10).tolist()}
    return out


def _cumulative_ratio(nd, ns):
    """Fraction of the data and sim inside each |t| cut, and their ratio."""
    cd, cs = np.cumsum(nd) / nd.sum(), np.cumsum(ns) / ns.sum()
    rc = 0.5 * (RBINS[:-1] + RBINS[1:])
    return [{"r": float(r), "data_frac": float(a), "sim_frac": float(b),
             "ratio": float(a / b) if b > 0 else None}
            for r, a, b in zip(rc, cd, cs)]


def _rebin(M, edges_in, edges_out):
    c = 0.5 * (edges_in[:-1] + edges_in[1:])
    X, Y = np.meshgrid(c, c)
    H, _, _ = np.histogram2d(X.ravel(), Y.ravel(), bins=(edges_out, edges_out),
                             weights=np.asarray(M, float).ravel())
    return H


# ------------------------------------------------------------------ figure
def make_figure(meas_pack, sims, outdir, tag="pilots"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(outdir, exist_ok=True)
    meas, H, (X, Y) = meas_pack
    fig, ax = plt.subplots(2, 3, figsize=(16, 9))
    rc = 0.5 * (RBINS[:-1] + RBINS[1:])
    a = ax[0, 0]
    a.plot(rc, meas["marg_tx"]["frac"], "ko-", ms=4, label="measured tx")
    a.plot(rc, meas["marg_ty"]["frac"], "ks--", ms=3, lw=1, label="measured ty")
    for nm, s in sims.items():
        a.plot(rc, s["marg_tx"]["frac"], "--", lw=1, label=f"sim {nm}")
    a.set_yscale("log")
    a.set_xlabel("|t|")
    a.set_ylabel("fraction per 0.05 bin")
    a.legend(fontsize=7)
    a.set_title("|t| marginals")
    for i, (nm, s) in enumerate(sims.items()):
        a = ax.flat[1 + min(i, 4)]
        b = [x for x in s["ratio_tx"] if x["ratio"]]
        r = [0.5 * (x["lo"] + x["hi"]) for x in b]
        a.errorbar(r, [x["ratio"] for x in b], yerr=[x["err"] for x in b],
                   fmt="o-", ms=3, lw=1)
        a.axvline(0.6, color="k", ls=":")
        a.axvline(0.7, color="k", ls=":")
        a.set_yscale("log")
        a.set_xlabel("|tx|")
        a.set_ylabel("data / sim")
        fl = s.get("flat_tx", {}).get("r0.6")
        a.set_title(f"{nm}  chi2/ndf(<0.6)=" + (f"{fl['chi2_ndf']:.1f}" if fl else "-"))
        a.set_xlim(0, 1.1)
    nm, s = list(sims.items())[-1]
    a = ax[1, 2]
    e = s["ratio2d"]["edges"]
    sim2 = np.asarray(s["ratio2d"]["sim"])
    data2 = _rebin(H, np.arange(-2.0, 2.0 + 1e-9, 0.005), np.asarray(e))
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio2 = np.where(sim2 > 0, data2 / sim2, np.nan)
    im = a.imshow(ratio2, origin="lower", extent=[e[0], e[-1], e[0], e[-1]],
                  vmin=0.2, vmax=2.0, cmap="viridis")
    a.set_title(f"data/sim 2-D ({nm})")
    a.set_xlabel("tx")
    a.set_ylabel("ty")
    fig.colorbar(im, ax=a, fraction=0.046)
    fig.tight_layout()
    p = os.path.join(outdir, f"C01_edge_r1_{tag}.png")
    fig.savefig(p, dpi=110)
    plt.close(fig)
    return p


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--measured", default=fc.MEASURED_SKY)
    ap.add_argument("--sim", action="append", default=[],
                    help="tag=path (repeatable); pool pilots with tag=p1+p2")
    ap.add_argument("-o", "--out", default="runs/C01_edge_r1")
    ap.add_argument("--tag", default="pilots")
    args = ap.parse_args()

    meas, H, (X, Y) = measured_diag(args.measured)
    edges_fine = np.arange(-2.0, 2.0 + 1e-9, 0.005)
    out = {"measured": meas, "sims": {}}
    sims = {}
    for spec in args.sim:
        tag, path = spec.split("=", 1)
        paths = path.split("+")
        s = sim_diag(_load_pool(paths), meas, edges_fine, tag)
        out["sims"][tag] = s
        sims[tag] = s
        fl6 = (s.get("flat_tx") or {}).get("r0.6") or {}
        print(f"{tag:8s} n={s['n_tracks']:6d}"
              f" edge_tx={s['edge_tx']['linear_extrapolation']:.3f}"
              f"+-{s['edge_tx']['err']:.3f}"
              f" support={s['edge_tx']['support']:.3f}"
              f" edge_single={100*s['edge_bar_single']['frac_of_mip']:4.1f}%"
              f" chi2/ndf(|tx|<0.6)={fl6.get('chi2_ndf', float('nan')):.2f}")
    print("measured: edge_tx %.3f+-%.3f edge_ty %.3f+-%.3f support_tx %.3f"
          % (meas["edge_tx"]["linear_extrapolation"], meas["edge_tx"]["err"],
             meas["edge_ty"]["linear_extrapolation"], meas["edge_ty"]["err"],
             meas["edge_tx"]["support"]))
    print("measured: position comb %s cm, tangent comb %s, lever arm %s cm"
          % ({k: round(v, 3) for k, v in meas["comb"]["position_period_cm"].items()},
             round(meas["comb"]["tangent_period"], 4),
             (round(meas["comb"]["lever_arm_cm"], 1)
              if meas["comb"]["lever_arm_cm"] else None)))
    out["figure"] = make_figure((meas, H, (X, Y)), sims, args.out, args.tag)
    os.makedirs(args.out, exist_ok=True)
    p = os.path.join(args.out, f"edge_diag_{args.tag}.json")
    with open(p, "w") as f:
        json.dump(out, f, indent=2, default=float)
        f.write("\n")
    print(f"wrote {p} and {out['figure']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

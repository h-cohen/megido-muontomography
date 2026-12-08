#!/usr/bin/env python3
"""C01 r1 — calibrated expected rate: measured sky map -> station prediction.

Adopted product (C01 review r1 recommending (c) as amended by the PI;
PROGRAM_void_capability §1b.1):

    predicted rate at station p, bin d  =  [n_sky,meas(d) / t_sky] * T_sim(d)

    T_sim(d) = r_sim,under(d) / r_sim,sky(d)
             = (n_under(d)/t_under) / (n_sky,sim(d)/t_sky,sim)

Both simulated maps go through the *identical* digitiser, reconstruction,
selection and binning (3 deg tan bins, the E02 grid), so every acceptance,
efficiency and angular-resolution effect that is common to the two simulated
maps cancels in T_sim.  No free normalisation and no k is fitted or applied:
k_sky (1-4 GeV) is a *sky-facing* number only and is not applied underground.

Statistical error: Poisson replicas of all three count maps (measured sky,
simulated station, simulated sky); the nominal value uses the nominal rates.
In the large-count limit this reduces to

    sigma(R)/R = sqrt(1/n_meas + 1/n_under + 1/n_sky,sim).

The per-bin ratio calibrated/raw-Guan is *independent of the station map*:

    R_cal(d) / R_raw(d) = [n_sky,meas(d)/t_sky] / [n_sky,sim(d)/t_sky,sim]

so the map-level sensitivity to any digitiser/selection mismatch enters only
through the simulated *sky* map (bin by bin), while T_sim itself is stable
when the same variant is used on both simulated maps.  `--under-variant`
makes that explicit.

CLI (library functions below are the API):

  uv run python tools/analysis/calibrated_rate.py \
      --under runs/E02_full_ref/digi/tracks.npz \
      --sky runs/C01_pilot_r2/digi/tracks.npz \
      --sky-under-variant runs/C01_pilot_r2/digi_r1full/tracks.npz \
      --under-variant runs/C01_cal_sw_stairs/digi_under_r1full/tracks.npz \
      -o runs/C01_cal_sw_stairs
"""

import argparse
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)

import flux_calibration as fc  # noqa: E402
import void_detection as vd  # noqa: E402

BIN_DEG = 3.0            # E02 production binning
TAN_MAX = 1.0
N_REPLICAS = 200
SEED = 20261206
MASK_NOTE = "bins with no simulated sky counts have no transmission"


# ------------------------------------------------------------------ geometry
def e02_edges(bin_deg=BIN_DEG, tan_max=TAN_MAX):
    """The E02 (tx, ty) bin edges: 3 deg steps, odd bin count, 0 at a centre."""
    return vd.bin_edges(bin_deg=bin_deg, tan_max=tan_max)


def counts(tr, edges, sample="mip", selection=None):
    """Per-bin counts of one tracks.npz on the given (tx, ty) grid."""
    mask = fc.sim_selection(tr, sample=sample) if selection is None else selection
    return fc.tan_map(tr, mask, edges), float(tr["_exposure_s"]), int(mask.sum())


# ------------------------------------------------------------ transmission
def transmission(n_under, t_under, n_sky, t_sky):
    """T = (n_under/t_under) / (n_sky/t_sky); nan where n_sky == 0.

    `nan` means "not measurable with this sky map" and never propagates as a
    number downstream (the mask is carried explicitly).
    """
    n_under = np.asarray(n_under, float)
    n_sky = np.asarray(n_sky, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        T = (n_under / float(t_under)) / (n_sky / float(t_sky))
    return np.where(n_sky > 0, T, np.nan)


def calibrated_rate(n_sky_meas, t_sky_meas, n_under, t_under, n_sky_sim, t_sky_sim,
                    replicas=N_REPLICAS, seed=SEED):
    """Calibrated expected rate [Hz] per bin, its replica error and the pieces.

    Returns a dict with
      rate   nominal calibrated rate (Hz)   = (n_meas/t_meas) * T
      err    replica standard deviation (Hz)
      T      nominal transmission
      T_err  replica standard deviation of T
      covered_mask   bins where T is defined (n_sky_sim > 0)
      raw_rate       (n_under / t_under)  [Hz] -- the raw Guan prediction
      ratio  rate / raw_rate  (independent of the station map)
    """
    n_meas = np.asarray(n_sky_meas, float)
    n_u = np.asarray(n_under, float)
    n_s = np.asarray(n_sky_sim, float)
    T = transmission(n_u, t_under, n_s, t_sky_sim)
    covered = np.isfinite(T)
    rate = np.where(covered, (n_meas / float(t_sky_meas)) * np.nan_to_num(T), np.nan)
    raw = n_u / float(t_under)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(covered & (raw > 0), rate / raw, np.nan)
    rng = np.random.default_rng(seed)
    rr = np.zeros((replicas,) + rate.shape)
    tt = np.zeros((replicas,) + rate.shape)
    for k in range(replicas):
        dm = rng.poisson(n_meas)
        du = rng.poisson(n_u)
        ds = rng.poisson(n_s)
        Tk = transmission(du, t_under, ds, t_sky_sim)
        rr[k] = (dm / float(t_sky_meas)) * np.nan_to_num(Tk)
        tt[k] = Tk
    with np.errstate(invalid="ignore", divide="ignore"):
        err = np.where(covered, np.nanstd(np.where(covered, rr, np.nan), axis=0), np.nan)
        T_err = np.where(covered, np.nanstd(np.where(covered, tt, np.nan), axis=0), np.nan)
    return {"rate": rate, "err": err, "T": T, "T_err": T_err,
            "covered_mask": covered, "raw_rate": raw, "ratio": ratio,
            "n_meas": n_meas, "n_under": n_u, "n_sky_sim": n_s,
            "replicas": int(replicas)}


def totals(res, mask=None):
    """Totals over the covered bins, with the replica error of the sum."""
    cov = res["covered_mask"] if mask is None else (res["covered_mask"] & mask)
    tot = float(np.nansum(np.where(cov, res["rate"], np.nan)))
    raw = float(np.nansum(np.where(cov, res["raw_rate"], np.nan)))
    err = float(np.sqrt(np.nansum(res["err"][cov] ** 2)))
    return {"calibrated_rate_hz": tot, "raw_rate_hz": raw,
            "ratio": (tot / raw) if raw > 0 else None,
            "n_bins_covered": int(cov.sum()),
            "calibrated_rate_err_hz_stat": err,
            "measured_sky_rate_hz_covered": float(np.nansum(res["n_meas"][cov])),
            "n_under_in_region": int(np.nansum(res["n_under"][cov])),
            "region_mask": None if mask is None else cov.tolist()}


def analytic_error(n_meas, n_under, n_sky_sim):
    """sigma(R)/R = sqrt(1/n_meas + 1/n_under + 1/n_sky) (large-count limit)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.sqrt(1.0 / np.maximum(n_meas, 1) + 1.0 / np.maximum(n_under, 1)
                       + 1.0 / np.maximum(n_sky_sim, 1))


def svd_free(x):
    return x


# ---------------------------------------------------------------------- CLI
def _apply_sample(path, edges, sample):
    tr = fc.load_sim(path)
    n, t, nsel = counts(tr, edges, sample=sample)
    return {"path": os.path.relpath(os.path.abspath(path), ROOT),
            "counts": n, "exposure_s": t, "n_selected": nsel,
            "meta": {k: tr["_meta"].get(k) for k in
                     ("flag_floor_adc", "gain_spread", "pedestal_neighbour",
                      "edge_delete_single", "branch_mode")}}


def measured_sky_counts(path, edges):
    """Measured `txty` counts rebinned onto the requested edges (no re-binning
    of a coarse histogram: the 0.005-wide source bins carry the counts)."""
    import uproot
    m = fc.load_measured(path)
    f = uproot.open(path)
    h = f["txty"]
    e = np.asarray(h.axes[0].edges(), float)
    c = 0.5 * (e[:-1] + e[1:])
    v = np.asarray(h.values(flow=False), float)
    X, Y = np.meshgrid(c, c)
    H, _, _ = np.histogram2d(X.ravel(), Y.ravel(), bins=(edges, edges),
                             weights=v.ravel())
    return H, float(m["live_h"]) * 3600.0, m


def make_figure(res, tot, under, outdir, tag="sw_stairs"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    edges = e02_edges()
    ext = [edges[0], edges[-1], edges[0], edges[-1]]
    fig, ax = plt.subplots(1, 4, figsize=(20, 4.6))
    for a, m, t, kw in (
            (ax[0], np.where(res["covered_mask"], res["rate"], np.nan),
             "calibrated rate [Hz/bin]", {}),
            (ax[1], np.where(res["covered_mask"], res["raw_rate"], np.nan),
             "raw Guan rate [Hz/bin]", {}),
            (ax[2], np.where(res["covered_mask"], res["ratio"], np.nan),
             "calibrated / raw", {"cmap": "coolwarm", "vmin": 0.5, "vmax": 2.0}),
            (ax[3], np.where(res["covered_mask"], res["T"], np.nan),
             "T_sim", {"cmap": "magma"})):
        im = a.imshow(m, origin="lower", extent=ext, aspect="equal", **kw)
        a.set_title(t)
        a.set_xlabel("tx")
        a.set_ylabel("ty")
        fig.colorbar(im, ax=a, fraction=0.046)
    fig.suptitle(f"{tag}: calibrated {tot['calibrated_rate_hz']:.4f} Hz vs raw "
                 f"{tot['raw_rate_hz']:.4f} Hz, ratio "
                 f"{(tot['ratio'] or float('nan')):.3f}, "
                 f"{tot['n_bins_covered']} bins covered")
    fig.tight_layout()
    p = os.path.join(outdir, f"C01_calibrated_{tag}.png")
    fig.savefig(p, dpi=110)
    plt.close(fig)
    return p


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--under", required=True, help="simulated station tracks.npz")
    ap.add_argument("--sky", required=True, help="simulated open-sky tracks.npz")
    ap.add_argument("--under-variant", default=None,
                    help="same station digitised with the r1 edge fixes")
    ap.add_argument("--sky-variant", default=None,
                    help="same sky digitised with the r1 edge fixes")
    ap.add_argument("--measured", default=fc.MEASURED_SKY)
    ap.add_argument("--sample", choices=("mip", "all4"), default="mip")
    ap.add_argument("--replicas", type=int, default=N_REPLICAS)
    ap.add_argument("--t-max", type=float, default=None,
                    help="restrict the totals to |tan| <= t_max (default: the "
                         "under map's own support, pi/2 covered where it has "
                         "counts); use tan(theta_max) of the station generator")
    ap.add_argument("--tag", default="sw_stairs")
    ap.add_argument("-o", "--out", default="runs/C01_cal_sw_stairs")
    args = ap.parse_args()

    edges = e02_edges()
    c = 0.5 * (edges[:-1] + edges[1:])
    X, Y = np.meshgrid(c, c)
    tmask = (np.ones_like(X, bool) if args.t_max is None
             else np.hypot(X, Y) <= float(args.t_max))
    meas, t_meas, mmeta = measured_sky_counts(args.measured, edges)
    und = _apply_sample(args.under, edges, args.sample)
    sky = _apply_sample(args.sky, edges, args.sample)
    res = calibrated_rate(meas, t_meas, und["counts"], und["exposure_s"],
                          sky["counts"], sky["exposure_s"], args.replicas)
    tot = totals(res, tmask)
    tot.update({"measured_sky_rate_hz": float(meas.sum() / t_meas),
                "n_meas_covered_frac": float(res["n_meas"][tmask
                                                           & res["covered_mask"]].sum()
                                             / meas.sum()),
                "t_max": args.t_max,
                "under": und["path"], "sky": sky["path"]})
    print(f"measured sky {tot['measured_sky_rate_hz']:.3f} Hz over "
          f"{meas.sum():.0f} events; covered fraction by |t|: "
          f"{tot['n_meas_covered_frac']:.4f}")
    print(f"calibrated {tot['calibrated_rate_hz']:.4f} +- "
          f"{tot['calibrated_rate_err_hz_stat']:.4f} Hz vs raw Guan "
          f"{tot['raw_rate_hz']:.4f} Hz -> ratio {tot['ratio']:.3f} "
          f"({tot['n_bins_covered']} bins)")
    out = {"edges": edges.tolist(), "bin_deg": BIN_DEG,
           "totals": tot, "under": und["meta"], "sky": sky["meta"],
           "covered_mask": res["covered_mask"].tolist(),
           "rate": res["rate"].tolist(), "err": res["err"].tolist(),
           "T": res["T"].tolist(), "T_err": res["T_err"].tolist(),
           "raw_rate": res["raw_rate"].tolist(), "ratio": res["ratio"].tolist(),
           "n_meas": res["n_meas"].tolist(), "n_under": res["n_under"].tolist(),
           "n_sky_sim": res["n_sky_sim"].tolist()}

    # --- robustness: the transmission ratio with and without the r1 fixes
    rob = {}
    variants = []
    if args.under_variant or args.sky_variant:
        u2 = (_apply_sample(args.under_variant, edges, args.sample)
              if args.under_variant else und)
        s2 = (_apply_sample(args.sky_variant, edges, args.sample)
              if args.sky_variant else sky)
        res2 = calibrated_rate(meas, t_meas, u2["counts"], u2["exposure_s"],
                               s2["counts"], s2["exposure_s"], args.replicas)
        tot2 = totals(res2, tmask)
        cov = res["covered_mask"] & res2["covered_mask"] & tmask
        ok = cov & (res["T"] > 0) & (res2["T"] > 0)
        den = np.where(ok, res["T"], np.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            dT = np.where(ok, res2["T"] / den - 1.0, np.nan)
        rob = {"totals_matched_variant": tot2,
               "T_ratio_median": float(np.nanmedian(np.where(ok, res2["T"] / den, np.nan))),
               "T_change_median_rel": float(np.nanmedian(dT)),
               "T_change_rms_rel": float(np.nanstd(dT[ok])),
               "rate_ratio_variant_over_base": (tot2["calibrated_rate_hz"]
                                                / tot["calibrated_rate_hz"]),
               "T_ratio_variant_over_base": (tot2["raw_rate_hz"] / tot["raw_rate_hz"]),
               "sky_counts_ratio": float(s2["counts"].sum() / sky["counts"].sum()),
               "under_counts_ratio": float(u2["counts"].sum() / und["counts"].sum())}
        out["robustness"] = rob
        out["rate_variant"] = res2["rate"].tolist()
        out["T_variant"] = res2["T"].tolist()
        print(f"r1-fixed variants: sky counts x{rob['sky_counts_ratio']:.4f}, "
              f"under counts x{rob['under_counts_ratio']:.4f}")
        print(f"T_sim change when BOTH maps get the same fixes: median "
              f"{100*rob['T_change_median_rel']:+.1f}% , rms "
              f"{100*rob['T_change_rms_rel']:.1f}% (over {int(cov.sum())} bins); "
              f"calibrated total x{rob['rate_ratio_variant_over_base']:.3f}")
        # mismatched variant (only one side fixed) -- the failure mode
        if args.under_variant and not args.sky_variant:
            r3 = calibrated_rate(meas, t_meas, u2["counts"], u2["exposure_s"],
                                 sky["counts"], sky["exposure_s"], args.replicas)
            t3 = totals(r3, tmask)
            out["robustness"]["mismatched_under_only"] = t3
            print(f"mismatch check (under fixed, sky not): calibrated "
                  f"{t3['calibrated_rate_hz']:.4f} Hz, x"
                  f"{t3['calibrated_rate_hz']/tot['calibrated_rate_hz']:.3f}")

    os.makedirs(args.out, exist_ok=True)
    out["figure"] = make_figure(res, tot, und, args.out, args.tag)
    p = os.path.join(args.out, f"calibrated_{args.tag}.json")
    with open(p, "w") as f:
        json.dump(out, f, indent=2, default=float)
        f.write("\n")
    np.savez(os.path.join(args.out, f"calibrated_{args.tag}.npz"),
             edges=edges, rate=res["rate"], err=res["err"], T=res["T"],
             raw_rate=res["raw_rate"], ratio=res["ratio"],
             covered=res["covered_mask"])
    print(f"wrote {p}, {os.path.basename(out['figure'])} and the .npz")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

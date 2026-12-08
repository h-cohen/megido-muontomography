#!/usr/bin/env python3
"""E02 Stage 0: generator-fix validation (spec §Stage 0 b,c).

(b) Disk-radius scan: rate of the reco-implementable 4-of-4 MIP sample for
    equal-exposure runs at gen_disk_radius r in {0.5,1,2,3} m, with the
    world set to vacuum and the tunnel on.  Reports the rate, its Poisson
    error, the ratio to the next larger radius and the 2 % stability test.

(c) Sky validation: 4-of-4 rate vs the straight-line geometric expectation
    (Monte Carlo of the same generator distribution and bar geometry,
    optionally including muon decay over the 368 m stand-off).

    Rock rate vs the analytic per-(theta,phi)-bin prediction
        pred = S_disk * flux(bin) * P_geom(bin) * S(opacity)
    before the fix (E01_R3, air outside) and after it (vacuum outside).
    The loss factor pred/meas and its dependence on opacity are reported.

Usage:
    uv run python tools/analysis/e02_stage0.py \
        --scan 0.5=runs/E02_stage0_r0.5/digi/tracks.npz,... \
        --sky runs/E02_stage0_sky/digi/tracks.npz \
        --before runs/E01_R3/digi_as_fitted/tracks.npz \
        --after runs/E02_stage0_r2/digi/tracks.npz \
        --out runs/E02_stage0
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
import void_detection as vd  # noqa: E402

from scipy.stats import spearmanr  # noqa: E402

C_TAU_M = 658.6                # muon c*tau [m] (2.197 us)
MUON_MASS_GEV = 0.10566
GEN_RADIUS_M = 367.999


def sample_flux(n, rng, theta_max_deg=81.0, emin=0.2, emax=1.0e4,
                n_t=200, n_e=200):
    """Sample (theta [rad], E [GeV]) from the E01 flux, as MuonFlux does."""
    th_edges = np.linspace(0.0, math.radians(theta_max_deg), n_t + 1)
    log_e = np.linspace(math.log(emin), math.log(emax), n_e + 1)
    e0, e1 = np.exp(log_e[:-1]), np.exp(log_e[1:])
    emid = np.sqrt(e0 * e1)
    tmid = 0.5 * (th_edges[:-1] + th_edges[1:])
    d_omega = 2.0 * math.pi * (np.cos(th_edges[:-1]) - np.cos(th_edges[1:]))
    inten = np.array([em.muon_intensity(emid, math.cos(t)) for t in tmid])
    w = inten * (e1 - e0)[None, :] * d_omega[:, None]
    cdf = np.cumsum(w.ravel())
    cdf /= cdf[-1]
    k = np.searchsorted(cdf, rng.random(n), side="right")
    i, j = np.divmod(k, n_e)
    c0, c1 = np.cos(th_edges[i]), np.cos(th_edges[i + 1])
    th = np.arccos(c0 + (c1 - c0) * rng.random(n))
    e = np.exp(log_e[j] + (log_e[j + 1] - log_e[j]) * rng.random(n))
    return th, e


# ---------------------------------------------------------------- geometry
def bar_rectangles():
    """Active (u, v) rectangles and z slabs of the four layers.

    Detector frame: layer X has the bars across x, layer Y across y; the
    triangular bars tile the rectangle.  z is taken from the simulation
    config (base z0, height 0.017, origin offset -0.197).
    """
    zs = [0.0, 0.062, 0.315, 0.377]
    return [("X" if k in (0, 2) else "Y", z0 - 0.197, z0 - 0.197 + 0.017)
            for k, z0 in enumerate(zs)]


def geometric_4of4(n, rng, theta_max_deg=81.0, emin=0.2,
                   disk_radius_m=0.479327, with_energy=False):
    """Straight-line 4-of-4 probability for the simulation generator.

    Returns (ok, theta_deg, phi_deg, energy_gev).  A line hits a layer if
    any point of its segment through the 1.7 cm slab is inside the layer
    rectangle (the bars tile it).
    """
    th, energy = sample_flux(n, rng, theta_max_deg, emin)
    phi = rng.uniform(0.0, 2.0 * math.pi, n)
    sky = np.stack([np.sin(th) * np.sin(phi), np.sin(th) * np.cos(phi),
                    np.cos(th)], axis=1)
    a = np.tile(np.array([0.0, 0.0, 1.0]), (n, 1))
    e1 = np.cross(sky, a)
    e1 /= np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(sky, e1)
    rr = disk_radius_m * np.sqrt(rng.random(n))
    aa = rng.uniform(0.0, 2.0 * math.pi, n)
    start = sky * GEN_RADIUS_M + rr[:, None] * (
        np.cos(aa)[:, None] * e1 + np.sin(aa)[:, None] * e2)
    dirn = -sky
    az = math.radians(61.0)
    rz = np.array([[math.cos(az), -math.sin(az), 0.0],
                   [math.sin(az), math.cos(az), 0.0],
                   [0.0, 0.0, 1.0]])
    ok = np.ones(n, dtype=bool)
    for name, zlo, zhi in bar_rectangles():
        tlo = (zlo - start[:, 2]) / dirn[:, 2]
        thi = (zhi - start[:, 2]) / dirn[:, 2]
        tmin, tmax = np.minimum(tlo, thi), np.maximum(tlo, thi)
        anyin = np.zeros(n, dtype=bool)
        for frac in np.linspace(0.0, 1.0, 5):
            q = (start + (tmin + (tmax - tmin) * frac)[:, None] * dirn) @ rz.T
            inside = ((np.abs(q[:, 0]) < 0.192) & (np.abs(q[:, 1]) < 0.2)
                      if name == "X" else
                      (np.abs(q[:, 0]) < 0.2) & (np.abs(q[:, 1]) < 0.192))
            anyin |= inside
        ok &= anyin
    return ok, np.degrees(th), np.degrees(phi), energy


def decay_survival(energy_gev, distance_m=GEN_RADIUS_M):
    """Probability a muon of total energy E survives decay over distance."""
    gamma = np.maximum(energy_gev / MUON_MASS_GEV, 1.0)
    return np.exp(-distance_m / (C_TAU_M * gamma))


# -------------------------------------------------------------------- main
def _load(path):
    tr = vd.load_tracks(path)
    exp = vd.exposure_of(tr)
    return tr, exp


def disk_scan(specs, sample):
    rows = []
    for r, path in specs:
        tr, exp = _load(path)
        mask = vd.sample_mask(tr, sample)
        n = int(mask.sum())
        ngen = tr["_meta"].get("events_generated")
        rate = n / exp
        rows.append({"r_m": r, "path": os.path.relpath(path, ROOT),
                     "events": ngen, "exposure_s": exp, "n_tracks": n,
                     "rate_hz": rate,
                     "rate_err_hz": (math.sqrt(n) / exp) if n else None,
                     "rate_rel_err": (1.0 / math.sqrt(n)) if n else None})
    # equal exposure should hold by construction
    exps = [x["exposure_s"] for x in rows]
    for i, x in enumerate(rows):
        later = [y for y in rows if y["r_m"] > x["r_m"]]
        if later:
            y = min(later, key=lambda z: z["r_m"])
            if x["rate_hz"] and y["rate_hz"]:
                x["ratio_to_next"] = x["rate_hz"] / y["rate_hz"]
                x["ratio_err"] = math.hypot(
                    x["rate_err_hz"] / x["rate_hz"],
                    y["rate_err_hz"] / y["rate_hz"])
                x["stable_2pct"] = bool(abs(x["ratio_to_next"] - 1.0)
                                        < max(0.02, 2 * x["ratio_err"]))
    out = {"rows": rows,
           "equal_exposure": bool(max(exps) / min(exps) < 1.01),
           "definition": "rate = n_4of4_mip / exposure of the run's own "
                         "summary; ratio_to_next = rate(r)/rate(next larger r); "
                         "stable_2pct = |ratio-1| < max(2%, 2 sigma)"}
    # choose the smallest r stable within 2 % against every larger r
    chosen = None
    for x in sorted(rows, key=lambda z: z["r_m"]):
        larger = [y for y in rows if y["r_m"] > x["r_m"]]
        if not larger:
            continue
        if all(abs(x["rate_hz"] / y["rate_hz"] - 1.0) < 0.02
               for y in larger if x["rate_hz"] and y["rate_hz"]):
            chosen = x["r_m"]
            break
    out["chosen_r_2pct"] = chosen
    # fallback when the pilot statistics cannot resolve 2 %: the smallest r
    # whose rate is statistically consistent (< 2 sigma) with every larger r
    chosen2 = None
    for x in sorted(rows, key=lambda z: z["r_m"]):
        larger = [y for y in rows if y["r_m"] > x["r_m"]]
        if not larger:
            continue
        ok = True
        for y in larger:
            if not (x["rate_hz"] and y["rate_hz"]):
                continue
            diff = abs(x["rate_hz"] / y["rate_hz"] - 1.0)
            sig = math.hypot(x["rate_err_hz"] / x["rate_hz"],
                             y["rate_err_hz"] / y["rate_hz"])
            if diff >= max(0.02, 2.0 * sig):
                ok = False
                break
        if ok:
            chosen2 = x["r_m"]
            break
    out["chosen_r_2sigma"] = chosen2
    return out


def sky_check(path, sample, n_mc, seed):
    tr, exp = _load(path)
    ngen = tr["_meta"].get("events_generated")
    mask = vd.sample_mask(tr, sample)
    rng = np.random.default_rng(seed)
    ok, th, ph, energy = geometric_4of4(n_mc, rng, 81.0, 0.2,
                                        with_energy=True)
    p = float(ok.mean())
    p_err = float(math.sqrt(p * (1 - p) / n_mc))
    dec = decay_survival(energy)
    p_dec = float(np.mean(ok * dec))
    n = int(mask.sum())
    out = {
        "path": os.path.relpath(path, ROOT), "events_generated": ngen,
        "n_tracks": n, "rate": n / ngen, "rate_err": math.sqrt(n) / ngen,
        "geometric_p4": p, "geometric_p4_err": p_err,
        "geometric_p4_with_decay": p_dec,
        "ratio": (n / ngen) / p,
        "ratio_err": (math.sqrt(n) / ngen) / p,
        "ratio_with_decay": (n / ngen) / p_dec,
        "ratio_with_decay_err": (math.sqrt(n) / ngen) / p_dec,
        "within_3pct": bool(abs((n / ngen) / p - 1.0) < 0.03),
        "within_3pct_with_decay": bool(abs((n / ngen) / p_dec - 1.0) < 0.03),
    }
    return out


def rock_prediction(tr, exp, sample, disk_radius_m, paths, n_mc, seed,
                    emin=7.4499, dtheta=5.0, dphi=10.0):
    """Measured vs analytic rate per (theta, phi) bin."""
    mask = vd.sample_mask(tr, sample)
    th_true = np.asarray(tr["theta_true_deg"], dtype=float)[mask]
    tb = np.arange(0.0, 81.0 + 1e-9, dtheta)
    pb = np.arange(0.0, 360.0 + 1e-9, dphi)
    n_meas, _, _ = np.histogram2d(th_true, np.asarray(tr["phi_true_deg"])[mask],
                                  bins=(tb, pb))
    rate = n_meas / exp
    tcen = 0.5 * (tb[:-1] + tb[1:])
    pcen = 0.5 * (pb[:-1] + pb[1:])
    p_bin = em.angular_probability(tb, pb, emin, 81.0)
    total = em.flux_integral(81.0, emin)
    flux_bin = p_bin * total                     # cm^-2 s^-1 per bin
    s_disk = math.pi * (disk_radius_m * 100.0) ** 2

    # geometric 4-of-4 per bin
    rng = np.random.default_rng(seed)
    ok, th, ph, _ = geometric_4of4(n_mc, rng, 81.0, emin,
                                   disk_radius_m=disk_radius_m)
    it = np.clip(np.digitize(th, tb) - 1, 0, len(tb) - 2)
    ip = np.clip(np.digitize(ph, pb) - 1, 0, len(pb) - 2)
    n_gen = np.zeros_like(rate)
    n_ok = np.zeros_like(rate)
    np.add.at(n_gen, (it, ip), 1)
    np.add.at(n_ok, (it, ip), ok.astype(float))
    p_geom = np.divide(n_ok, n_gen, out=np.zeros_like(n_ok),
                       where=n_gen > 0)
    # opacity at the bin centre
    pld = np.load(paths)
    op = np.zeros_like(rate)
    for i, t in enumerate(tcen):
        for j, p in enumerate(pcen):
            kt = int(np.clip(np.searchsorted(pld["theta"], t), 0,
                             pld["theta"].size - 1))
            kp = int(np.clip(np.searchsorted(pld["phi"], p), 0,
                             pld["phi"].size - 1))
            op[i, j] = pld["opacity_mwe"][kt, kp]
    surv = np.zeros_like(rate)
    flat_t = np.repeat(tcen, len(pcen)).reshape(rate.shape)
    flat_o = op.ravel()
    s = em.survival_probability(flat_o * 100.0,   # m.w.e. -> g/cm2
                                np.cos(np.radians(flat_t.ravel())),
                                e_min_gev=emin)
    surv = s.reshape(rate.shape)
    pred = s_disk * flux_bin * p_geom * surv
    good = (n_meas >= 5) & (pred > 0) & (op > 10.0)
    loss = np.divide(pred, rate, out=np.full_like(pred, np.nan),
                     where=route_ok(rate))
    good &= np.isfinite(loss)
    lv = loss[good]
    ov = op[good]
    out = {
        "n_bins": int(good.sum()),
        "loss_median": float(np.median(lv)) if lv.size else None,
        "loss_p16": float(np.percentile(lv, 16)) if lv.size else None,
        "loss_p84": float(np.percentile(lv, 84)) if lv.size else None,
        "loss_vs_opacity_spearman": (
            float(spearmanr(ov, lv).statistic) if lv.size > 5 else None),
        "opacity_median_mwe": float(np.median(ov)) if ov.size else None,
        "measured_rate_hz": float(np.nansum(rate)),
        "predicted_rate_hz": float(np.nansum(pred)),
        "rate_ratio_meas_over_pred": (
            float(np.nansum(rate) / np.nansum(pred))
            if np.nansum(pred) else None),
        "definition": "pred = S_disk * flux(bin) * P_geom(bin) * "
                      "S(opacity); loss = pred/measured (>=1 = deficit); "
                      "bins with >=5 measured tracks and opacity > 10 mwe",
        "loss_map": loss, "opacity_map": op, "rate_map": rate,
        "pred_map": pred,
    }
    return out


def route_ok(x):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.isfinite(x) & (x > 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scan", required=True,
                    help="r=path,... for the disk-radius scan")
    ap.add_argument("--sky", required=True)
    ap.add_argument("--before", required=True,
                    help="E01_R3 tracks.npz (air outside)")
    ap.add_argument("--after", required=True,
                    help="Stage-0 rock run at the chosen r (vacuum outside)")
    ap.add_argument("--after-r", type=float, required=True)
    ap.add_argument("--before-r", type=float, default=0.479327)
    ap.add_argument("--paths", default=os.path.join(
        ROOT, "data/geometry/sw_stairs_15m_az61/pathlength.npz"))
    ap.add_argument("--sample", default="mip",
                    choices=("mip", "signal", "all4", "clean"))
    ap.add_argument("--nmc", type=int, default=300000)
    ap.add_argument("--dtheta", type=float, default=5.0)
    ap.add_argument("--dphi", type=float, default=10.0)
    ap.add_argument("--seed", type=int, default=20261205)
    ap.add_argument("-o", "--out", default=os.path.join(ROOT,
                                                        "runs/E02_stage0"))
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    specs = []
    for s in args.scan.split(","):
        r, p = s.split("=", 1)
        specs.append((float(r), p))

    scan = disk_scan(specs, args.sample)
    sky = sky_check(args.sky, args.sample, args.nmc, args.seed)

    before = rock_prediction(*_load(args.before), args.sample, args.before_r,
                             args.paths, args.nmc, args.seed + 1,
                             dtheta=args.dtheta, dphi=args.dphi)
    after = rock_prediction(*_load(args.after), args.sample, args.after_r,
                            args.paths, args.nmc, args.seed + 2,
                            dtheta=args.dtheta, dphi=args.dphi)

    result = {"meta": {
        "created": __import__("datetime").datetime.now(
            __import__("datetime").timezone.utc).isoformat(timespec="seconds"),
        "sample": args.sample,
        "generator": "Guan et al. 2015 flux, 368 m stand-off, 0.479 m disk "
                     "unless overridden",
        "sky_expectation": "straight-line Monte Carlo of the same generator "
                           "and bar geometry; decay over 368 m reported "
                           "separately",
        "rock_expectation": "S_disk * flux(bin) * P_geom(bin) * "
                            "S(opacity), CSDA standard rock",
        "bins": f"{args.dtheta:g} deg theta x {args.dphi:g} deg phi",
        "decay": "exp(-R/(c tau gamma)), c tau = 658.6 m",
    }, "disk_scan": scan, "sky": sky, "rock_before": before,
        "rock_after": after}

    # drop the maps from the JSON (they are saved as npz) and save separately
    maps = {}
    for k in ("rock_before", "rock_after"):
        for f in ("loss_map", "opacity_map", "rate_map", "pred_map"):
            maps[f"{k}_{f}"] = result[k].pop(f)
    np.savez(os.path.join(args.out, "stage0_maps.npz"), **maps)
    with open(os.path.join(args.out, "stage0.json"), "w") as f:
        json.dump(result, f, indent=2, default=float)
        f.write("\n")

    print("disk-radius scan (equal exposure):")
    for x in scan["rows"]:
        print(f"  r={x['r_m']:.1f} m  N={x['events']}  tracks={x['n_tracks']}  "
              f"rate={x['rate_hz']:.4g} +/- {x['rate_err_hz']:.2g} Hz "
              f"({100 * (x['rate_rel_err'] or 0):.1f}%)  "
              f"ratio_next={x.get('ratio_to_next', float('nan')):.4f}")
    print(f"  chosen r (2%): {scan['chosen_r_2pct']}")
    print("sky: 4-of-4 {:.4f} vs geometric {:.4f} -> ratio {:.4f} "
          "(decay-corrected {:.4f})".format(
              sky["rate"], sky["geometric_p4"], sky["ratio"],
              sky["ratio_with_decay"]))
    for k in ("rock_before", "rock_after"):
        r = result[k]
        print(f"{k}: loss median {r['loss_median']} "
              f"[{r['loss_p16']}, {r['loss_p84']}], "
              f"meas/pred {r['rate_ratio_meas_over_pred']}, "
              f"bins {r['n_bins']}")
    print(f"wrote {os.path.relpath(args.out, ROOT)}/stage0.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

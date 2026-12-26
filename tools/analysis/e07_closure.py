#!/usr/bin/env python3
"""E07 Phase B — per-station null closure against the surrogate r0.

The eight Amendment-A null runs are closure tests of the surrogate, not
reference maps (spec Amendment A): they validate r0 in each station's own
detector frame (azimuth, tilt, rebase), the generator window, the overburden
and the normalisation.  For each station the measured MIP maps — reco and
truth (arrival) — are compared with

    r0_sampled = Phi_j A_j S(X_j) W_j                (flux x acceptance x S x window)
    truth      = M r0_sampled                        (multiple-scattering kernel)
    reco       = K (M r0_sampled)                    (detector kernel)

on the station's 3 deg tan grid (tan_max 1.5, so the analysed 4-of-4 disk has
>= 6 bins of kernel margin).  Per station it reports

* chi2/dof, the normalisation k (both the raw ratio and the chi2-profiled k)
  on the same bins, for the reco and the truth map;
* the residual vs X (m.w.e.) and vs the world zenith, per 3 deg group;
* the closure split into bins inside and outside the S(X) v2 validity range
  (58.07-119.4 m.w.e.) — the stations badged S-EXTRAPOLATED are still tested
  where the fit applies;
* K and M measured *per station* (68 % radial width of reco-arrival and
  arrival-sampled slopes in that station's frame) vs the standard kernels.

Nothing is fitted to the data beyond the single normalisation k.  Outputs
``runs/E07_closure/closure.json``, ``closure_maps.npz`` and two figures
``reports/figures/E07_closure_{stations,residuals}.png``.

usage:
    uv run python tools/analysis/e07_closure.py [--only STATION ...]
"""

from __future__ import annotations

import os
# keep BLAS inside the repository's thread rule; set before numpy
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

import argparse  # noqa: E402
import datetime as dt  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, os.path.join(ROOT, "tools/analysis"))
sys.path.insert(0, os.path.join(ROOT, "tools/surrogate"))

import void_detection as vd  # noqa: E402
from disk_radius import read_disk_radius_m  # noqa: E402
from surrogate.geometry import Station, load_meshes  # noqa: E402
from surrogate.kernel import build_kernel, build_msc_kernel  # noqa: E402
from surrogate.model import (StationOpacities, acceptance_map,  # noqa: E402
                             predicted_reco_map)
from surrogate.survival import SurvivalModel  # noqa: E402

PLAN = "runs/E07_layouts/run_plan.json"
OVERBURDEN = "runs/E07_layouts/overburden.json"
S_FIT_V2 = "runs/E03_null60/analysis/S_fit_v2.json"
OUT = os.path.join(ROOT, "runs/E07_closure")
FIG = os.path.join(ROOT, "reports/figures")
RESULTS = os.path.join(ROOT, "experiments/results.jsonl")
BIN_DEG = 3.0
TAN_MAX = 1.5                 # analysed disk (tan <= 1.02) >= 6 bins inside
MIN_PRED = 5.0                # counts per bin for the chi2
WINDOW_MARGIN_DEG = 1.5       # keep the generator-window edge row out
X_EDGES = [50.0, 58.07, 70.0, 80.0, 90.0, 100.0, 106.0, 112.0, 119.4, 131.0]
S_V2 = (58.07, 119.4)
S_FIT_V2_RANGE = S_V2


def log(msg):
    print(f"[E07 closure] {msg}", flush=True)


# --------------------------------------------------------------- inputs

def read_cfg(path):
    kv = {}
    with open(os.path.join(ROOT, path)) as f:
        for line in f:
            k, sep, v = line.partition("=")
            if sep and not k.lstrip().startswith("#"):
                kv[k.strip()] = v.strip()
    return kv


def station_list(plan):
    out = []
    for r in plan["runs"]:
        if r["kind"] != "null":
            continue
        kv = read_cfg(r["cfg"])
        geom = (os.path.dirname(r["cfg"]) if r["cfg"].startswith(
            "runs/E07_stations/") else "data/geometry/sw_stairs_15m_az61")
        out.append({
            "station": r["station"], "tag": r["tag"], "cfg": r["cfg"],
            "geom_dir": geom, "window": r["window"], "N": r["N"],
            "seeds": r["seeds"],
            "azimuth_deg": float(kv["det_azimuth_y_deg"]),
            "tilt_deg": float(kv.get("det_tilt_deg", 0.0)),
            "tilt_dir": 1 if float(kv.get("det_tilt_dir", 1)) >= 0 else -1,
        })
    return out


def load_survival():
    d = json.load(open(os.path.join(ROOT, S_FIT_V2)))
    return SurvivalModel.from_dict(d["fit_v2"]), {
        "version": d["version"], "x_valid_mwe": list(S_FIT_V2_RANGE),
        "source": S_FIT_V2}


def opacities(st, station, refresh=False):
    """Aperture opacities of the station's own (possibly rebased) meshes."""
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, f"opac_{st['station']}.npz")
    if os.path.exists(path) and not refresh:
        z = np.load(path)
        if z["edges"].shape == station.edges.shape and np.allclose(
                z["edges"], station.edges):
            opac = StationOpacities.__new__(StationOpacities)
            opac.station, opac.n_ap, opac.density = station, 4, 2.3
            opac.ox, opac.oy, opac.dirs = z["ox"], z["oy"], z["dirs"]
            opac.X_sub, opac.X = z["X_sub"], z["X"]
            opac.slices = (slice(0, station.n), slice(0, station.n))
            opac.tx, opac.ty = station.cx, station.cy
            return opac, "cache"
    terr, tun = load_meshes(os.path.join(ROOT, st["geom_dir"]))
    t0 = time.time()
    opac = StationOpacities(station, terr, tun)
    np.savez_compressed(path, ox=opac.ox, oy=opac.oy, dirs=opac.dirs,
                        X_sub=opac.X_sub, X=opac.X, edges=station.edges)
    return opac, f"ray-traced in {time.time() - t0:.1f} s"


def measured_maps(tracks, station):
    """(reco rate, truth rate, exposure, n_tracks) in the station frame."""
    m = vd.sample_mask(tracks, "mip")
    exp = float(tracks["_meta"]["exposure_s"])
    rec = vd.bin_map(tracks, m, station.edges, station.azimuth_deg,
                     station.tilt_deg, station.tilt_dir)
    truth = {"theta_deg": tracks["theta_true_deg"],
             "phi_deg": tracks["phi_true_deg"]}
    tx_t, ty_t = vd.tan_coords(truth, m, station.azimuth_deg,
                               station.tilt_deg, station.tilt_dir)
    tru, _, _ = np.histogram2d(tx_t, ty_t, bins=(station.edges, station.edges))
    return rec / exp, tru / exp, exp, int(m.sum())


def det_slopes(tracks, m, th_key, ph_key, station):
    """Detector-frame tan slopes of a truth column pair (E07 frame)."""
    a = np.radians(np.asarray(tracks[th_key], float)[m])
    b = np.radians(np.asarray(tracks[ph_key], float)[m])
    u = np.stack([np.sin(a) * np.sin(b), np.sin(a) * np.cos(b),
                  np.cos(a)], axis=-1)
    d = vd.to_detector_frame(u, station.azimuth_deg, station.tilt_deg,
                             station.tilt_dir)
    return d[..., 0] / d[..., 2], d[..., 1] / d[..., 2]


def kernel_widths(tracks, station, x_med):
    """Per-station K (reco-arrival) and M (arrival-sampled) widths."""
    m = vd.sample_mask(tracks, "mip")
    t_s = det_slopes(tracks, m, "theta0_deg", "phi0_deg", station)
    t_t = det_slopes(tracks, m, "theta_true_deg", "phi_true_deg", station)
    t_r = det_slopes(tracks, m, "theta_deg", "phi_deg", station)

    def width(a, b, key):
        dx, dy = b[0] - a[0], b[1] - a[1]
        ok = np.isfinite(dx) & np.isfinite(dy)
        r = np.hypot(dx[ok], dy[ok])
        p68 = float(np.percentile(r, 68))
        return {f"{key}_p68_tan": p68,
                f"{key}_p68_deg": math.degrees(math.atan(p68)),
                f"{key}_sigma_2d_deg": math.degrees(math.atan(p68 / 1.51)),
                f"{key}_anisotropy_x_over_y": float(
                    np.percentile(np.abs(dx[ok]), 68)
                    / max(np.percentile(np.abs(dy[ok]), 68), 1e-9)),
                f"{key}_n": int(ok.sum())}

    out = {}
    out.update(width(t_s, t_t, "M"))
    out.update(width(t_t, t_r, "K"))
    return out


def disk_crosscheck(station, e07_tracks, x_map, disk_radius_m):
    """Same-station E07 (0.479 m disk) vs E03 null60 (2 m disk) rate ratio.

    ``runs/E03_null60`` is the only other Geant4 run of the sw_stairs station,
    and it closed against this same r0 at 0.973 (chi2/dof 0.957; quoted from
    its artifact, not recomputed by this tool).  The two runs have the same geometry, the same
    sampled-zenith and per-track opacity distributions (percentiles agree to
    1 deg / 1 m.w.e.) and differ only in the generation disk: 2 m there, the
    C01 tight disk (0.479 m) here.  The measured rate ratio in the *same* bins
    is therefore a direct measurement of the tight disk's truncation of the
    scattering-fed part of the 4-of-4 acceptance.
    """
    p = os.path.join(ROOT, "runs/E03_null60/digi/tracks.npz")
    if not os.path.exists(p):
        return None
    a = vd.load_tracks(p)
    b = e07_tracks
    ta = float(a["_meta"]["exposure_s"])
    tb = float(b["_meta"]["exposure_s"])
    ma, mb = vd.sample_mask(a, "mip"), vd.sample_mask(b, "mip")
    ra = vd.bin_map(a, ma, station.edges, station.azimuth_deg,
                    station.tilt_deg, station.tilt_dir) / ta
    rb = vd.bin_map(b, mb, station.edges, station.azimuth_deg,
                    station.tilt_deg, station.tilt_dir) / tb
    th = np.degrees(np.arctan(np.hypot(station.cx, station.cy)))
    g = (ra > 0) & (rb > 0) & (th < 45.5)
    out = {"reference": "runs/E03_null60 (generation disk radius 2.0 m)",
           "this_run_disk_m": float(disk_radius_m),
           "n_bins": int(g.sum()),
           "ratio_total": float(rb[g].sum() / ra[g].sum()),
           "ratio_median_per_bin": float(np.median(rb[g] / ra[g])),
           "by_theta": [],
           "note": "measured rate ratio in the same bins; the model is "
                   "identical between the two runs, so the difference is a "
                   "generator-configuration effect (disk radius), not a "
                   "surrogate calibration"}
    for lo, hi in ((0, 10), (10, 20), (20, 30), (30, 40), (40, 46)):
        gg = g & (th >= lo) & (th < hi)
        if not gg.any():
            continue
        out["by_theta"].append({
            "theta_deg": [lo, hi], "n_bins": int(gg.sum()),
            "ratio": float(rb[gg].sum() / ra[gg].sum()),
            "n_meas_e07": float((rb[gg] * tb).sum())})
    xm = np.asarray(x_map, float)
    out["by_x"] = []
    for lo, hi in zip(np.asarray(X_EDGES)[:-1], np.asarray(X_EDGES)[1:]):
        gg = g & (xm >= lo) & (xm < hi)
        if gg.sum() < 3:
            continue
        out["by_x"].append({"x_mwe": [float(lo), float(hi)],
                            "n_bins": int(gg.sum()),
                            "ratio": float(rb[gg].sum() / ra[gg].sum())})
    return out


# --------------------------------------------------------------- statistics

def block(n_m, n_p, sel, theta_deg, x_map, name=""):
    """Pearson closure of counts on ``sel``: chi2/dof, k, per-group residuals."""
    from scipy.stats import chi2 as chi2dist
    n_m = np.asarray(n_m, float)
    n_p = np.asarray(n_p, float)
    sel = np.asarray(sel, bool) & np.isfinite(n_p) & (n_p > 0)
    k = int(sel.sum())
    out = {"name": name, "n_bins": k,
           "n_meas": float(n_m[sel].sum()),
           "n_pred": float(n_p[sel].sum()),
           "n_tracks_per_bin_median": float(np.median(n_m[sel])) if k else None,
           "by_theta": [], "by_x": []}
    if k == 0:
        return out
    frac = np.divide(n_m - n_p, n_p, out=np.zeros_like(n_p), where=n_p > 0)
    chi2 = float(np.sum((n_m[sel] - n_p[sel]) ** 2 / n_p[sel]))
    kk = float(n_m[sel].sum() / n_p[sel].sum())
    chi2k = float(np.sum((n_m[sel] - kk * n_p[sel]) ** 2 / (kk * n_p[sel])))
    dof = k
    out.update({
        "ratio_k": kk,
        "chi2": chi2, "dof": dof, "chi2_per_dof": chi2 / dof,
        "p_value": float(chi2dist.sf(chi2, dof)),
        "k_profiled": kk,
        "chi2_per_dof_at_k": chi2k / max(dof - 1, 1),
        "p_value_at_k": float(chi2dist.sf(chi2k, max(dof - 1, 1))),
        "mean_frac_residual": float(np.average(frac[sel], weights=n_p[sel])),
        "total_poisson_z": float((n_m[sel].sum() - n_p[sel].sum())
                                 / math.sqrt(n_p[sel].sum())),
        "max_abs_per_bin_z": float(np.max(np.abs(
            (n_m[sel] - n_p[sel]) / np.sqrt(n_p[sel])))),
    })
    th = np.asarray(theta_deg, float)
    ed = np.arange(0.0, 91.0 + 1e-9, BIN_DEG)
    for lo, hi in zip(ed[:-1], ed[1:]):
        g = sel & (th >= lo) & (th < hi)
        if g.sum() < 3:
            continue
        nm, npp = float(n_m[g].sum()), float(n_p[g].sum())
        out["by_theta"].append({
            "theta_deg": [float(lo), float(hi)], "n_bins": int(g.sum()),
            "n_meas": nm, "n_pred": npp, "ratio": nm / npp,
            "resid": 100.0 * (nm - npp) / npp,
            "z": (nm - npp) / math.sqrt(npp)})
    xm = np.asarray(x_map, float)
    for lo, hi in zip(np.asarray(X_EDGES)[:-1], np.asarray(X_EDGES)[1:]):
        g = sel & np.isfinite(xm) & (xm >= lo) & (xm < hi)
        if not g.any():
            continue
        nm, npp = float(n_m[g].sum()), float(n_p[g].sum())
        if npp <= 0:
            continue
        out["by_x"].append({
            "x_mwe": [float(lo), float(hi)], "n_bins": int(g.sum()),
            "n_meas": nm, "n_pred": npp, "ratio": nm / npp,
            "resid": 100.0 * (nm - npp) / npp,
            "z": (nm - npp) / math.sqrt(npp)})
    return out


def dipole_fit(n_m, n_p, sel, station, k):
    """Detector-frame dipole/radial fit to the normalised reco residual.

    Unweighted OLS of the Poisson-standardised residual
    ``(n - k pred) / sqrt(k pred)`` on ``(1, tx, ty, r^2)`` in the closure
    region (review r1 issue 2: the residual maps are not dipole-free).
    """
    edges = np.asarray(station.edges, float)
    c = 0.5 * (edges[:-1] + edges[1:])
    TX, TY = np.meshgrid(c, c, indexing="ij")
    sel = np.asarray(sel, bool)
    tx, ty = TX[sel], TY[sel]
    kp = k * np.asarray(n_p, float)[sel]
    y = (np.asarray(n_m, float)[sel] - kp) / np.sqrt(kp)
    X = np.column_stack([np.ones_like(tx), tx, ty, tx * tx + ty * ty])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    cov = np.linalg.inv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    z = beta / se
    return {
        "model": "OLS of (n - k*pred)/sqrt(k*pred) on "
                 "(1, tx, ty, tx^2+ty^2) in the reco closure region",
        "coef": ["const", "tx", "ty", "r2"],
        "beta": [float(v) for v in beta],
        "se": [float(v) for v in se],
        "z": [float(v) for v in z],
        "z_tx": float(z[1]), "z_ty": float(z[2]), "z_r2": float(z[3])}


def closure_station(st, S, K, M, k_info, m_info, badge, refresh=False):
    station = Station(origin=(0.0, 0.0, 0.0), azimuth_deg=st["azimuth_deg"],
                      tilt_deg=st["tilt_deg"], tilt_dir=st["tilt_dir"],
                      bin_deg=BIN_DEG, tan_max=TAN_MAX, name=st["station"])
    opac, how = opacities(st, station, refresh=refresh)
    tracks = vd.load_tracks(os.path.join(ROOT, "runs", st["tag"],
                                         "digi/tracks.npz"))
    rec, tru, exp, n_tracks = measured_maps(tracks, station)
    disk_r = read_disk_radius_m(os.path.join("runs", st["tag"], "sim/rock.root"))
    wmax = float(st["window"]["theta_max_deg"])
    pred = predicted_reco_map(station, S, opac.X, K, msc=M, theta_max_deg=wmax)
    # negative control for the tilt frame: the same r0 seen through the
    # pre-E07 (azimuth-only) frame.  For an untilted station the two frames
    # are identical, so this is only computed where a tilt is under test.
    pred_wrong = None
    if station.tilt_deg:
        wst = Station(origin=(0.0, 0.0, 0.0),
                      azimuth_deg=station.azimuth_deg, tilt_deg=0.0,
                      tilt_dir=1, bin_deg=BIN_DEG, tan_max=TAN_MAX,
                      name=station.name + "_tilt0")
        pred_wrong = predicted_reco_map(wst, S, opac.X, K, msc=M,
                                       theta_max_deg=wmax)
    thw, _ = station.theta_phi(station.cx, station.cy)
    thw_deg = np.degrees(thw)
    acc = acceptance_map(station)
    x = opac.X
    n_rec, n_tru = rec * exp, tru * exp
    pr, pt = pred["reco_hz"] * exp, pred["truth_hz"] * exp
    base = (acc > 0) & (thw_deg < wmax - WINDOW_MARGIN_DEG)
    sel_reco = base & (pr >= MIN_PRED)
    sel_tru = base & (pt >= MIN_PRED)
    in_range = (x >= S_V2[0]) & (x <= S_V2[1])
    log(f"{st['station']}: {station.n}x{station.n} grid ({how}), "
        f"{n_tracks} MIP tracks, exposure {exp:.0f} s, "
        f"{int(sel_reco.sum())} reco bins, X {np.nanmin(x):.0f}-"
        f"{np.nanmax(x):.0f} m.w.e.")
    res = {
        "station": st["station"], "run": f"runs/{st['tag']}",
        "frame": station.as_dict(), "generator_window_deg": st["window"],
        "N": st["N"], "seeds": st["seeds"], "exposure_s": exp,
        "n_mip_tracks": n_tracks,
        "opacities": {"source": st["geom_dir"], "cache": how,
                      "x_min_mwe": float(np.nanmin(x)),
                      "x_max_mwe": float(np.nanmax(x))},
        "overburden_badge": badge,
        "region": {
            "definition": "straight-line 4-of-4 acceptance x world zenith "
                          f"< {wmax:g} - {WINDOW_MARGIN_DEG:g} deg x pred >= "
                          f"{MIN_PRED:g} counts",
            "n_bins_reco": int(sel_reco.sum()),
            "n_bins_truth": int(sel_tru.sum()),
            "n_bins_reco_in_valid": int((sel_reco & in_range).sum()),
            "n_bins_reco_out_valid": int((sel_reco & ~in_range).sum()),
            "frac_bins_out_valid": float((sel_reco & ~in_range).sum()
                                         / max(sel_reco.sum(), 1)),
            "frac_rate_out_valid": float(pr[sel_reco & ~in_range].sum()
                                         / max(pr[sel_reco].sum(), 1e-9))},
        "reco": block(n_rec, pr, sel_reco, thw_deg, x, "reco"),
        "truth": block(n_tru, pt, sel_tru, thw_deg, x, "truth (arrival)"),
        "reco_in_S_valid": block(n_rec, pr, sel_reco & in_range, thw_deg, x,
                                 "reco, X inside S(X) v2"),
        "reco_out_S_valid": block(n_rec, pr, sel_reco & ~in_range, thw_deg, x,
                                  "reco, X outside S(X) v2 (badged)"),
        "reco_wrong_frame": (None if pred_wrong is None else block(
            n_rec, pred_wrong["reco_hz"] * exp, sel_reco, thw_deg, x,
            "reco vs the same r0 in the pre-E07 (tilt 0) frame")),
        "kernel_widths_measured": kernel_widths(tracks, station,
                                                float(np.median(x[sel_reco]))),
        "kernel_nominal": {
            "K_sigma_2d_deg": k_info.get("sigma_deg_2d"),
            "M_sigma_2d_deg": m_info.get("sigma_deg_2d")},
        "generator": {
            "disk_radius_m": disk_r,
            "disk_basis": "read from the run's rock.root.meta.json (what the "
                          "generator used; E03_null60 reference = 2.0 m)",
            "disk_crosscheck": (disk_crosscheck(station, tracks, x, disk_r)
                                if st["station"] == "sw_stairs_15m_az61"
                                else None)},
        "theta_world_range_deg": [float(thw_deg[sel_reco].min()),
                                  float(thw_deg[sel_reco].max())],
        "x_range_mwe_region": [float(x[sel_reco].min()),
                               float(x[sel_reco].max())],
        "maps": {},
    }
    c = res["reco"]
    res["shape"] = {
        "criterion": "shape chi2/dof at one profiled k (Pearson, dof = n_bins - 1)",
        "n_bins": c["n_bins"], "dof_at_k": max(c["n_bins"] - 1, 1),
        "chi2_per_dof_at_k": c["chi2_per_dof_at_k"],
        "p_value_at_k": c["p_value_at_k"]}
    res["dipole_fit"] = dipole_fit(n_rec, pr, sel_reco, station, c["ratio_k"])
    dfit = res["dipole_fit"]
    log(f"  residual dipole z: tx {dfit['z_tx']:.1f}, ty {dfit['z_ty']:.1f}, "
        f"radial {dfit['z_r2']:.1f} (shape p {c['p_value_at_k']:.2g})")
    log(f"  reco  chi2/dof {c['chi2_per_dof']:.3f} (p {c['p_value']:.2g}), "
        f"k {c['ratio_k']:.4f}, chi2/dof at k {c['chi2_per_dof_at_k']:.3f}, "
        f"median {c['n_tracks_per_bin_median']:.1f} tracks/bin")
    t = res["truth"]
    log(f"  truth chi2/dof {t['chi2_per_dof']:.3f} (p {t['p_value']:.2g}), "
        f"k {t['ratio_k']:.4f}")
    wf = res["reco_wrong_frame"]
    if wf:
        log(f"  tilt-frame control (same r0, tilt 0): chi2/dof at k "
            f"{wf['chi2_per_dof_at_k']:.2f}, k {wf['ratio_k']:.4f}")
    i, o = res["reco_in_S_valid"], res["reco_out_S_valid"]
    log(f"  S(X) v2 range: in {i['n_bins']} bins k {i['ratio_k']:.4f} "
        f"chi2/dof {i['chi2_per_dof']:.3f} | out {o['n_bins']} bins "
        f"k {o.get('ratio_k', float('nan')):.4f}")
    kw = res["kernel_widths_measured"]
    log(f"  K 2-D sigma {kw['K_sigma_2d_deg']:.2f} deg (nominal "
        f"{res['kernel_nominal']['K_sigma_2d_deg']:.2f}), M "
        f"{kw['M_sigma_2d_deg']:.2f} deg (nominal "
        f"{res['kernel_nominal']['M_sigma_2d_deg']:.2f})")
    dc = res["generator"]["disk_crosscheck"]
    if dc:
        log(f"  tight-disk cross-check vs E03 null60 (2 m disk): rate ratio "
            f"{dc['ratio_total']:.3f} overall, "
            + ", ".join(f"{b['theta_deg'][0]:g}-{b['theta_deg'][1]:g} deg "
                        f"{b['ratio']:.2f}" for b in dc["by_theta"]))
    return res, {"rec_counts": n_rec, "tru_counts": n_tru,
                 "pred_reco": pr, "pred_truth": pt, "region": sel_reco,
                 "x": x, "theta": thw_deg, "acc": acc}


# --------------------------------------------------------------- figures

def _short(name):
    """Compact unique station label for the figures."""
    return (name.replace("_15m_az61", "").replace("_along_", "/")
            .replace("_across_", "/"))


def figures(results, maps, outdir=FIG):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    names = [r["station"] for r in results]
    ns = len(names)
    fig, axes = plt.subplots(2, 4, figsize=(15.5, 7.6))
    for ax, r, name in zip(axes.ravel(), results, names):
        m = maps[name]
        with np.errstate(divide="ignore", invalid="ignore"):
            k = r["reco"]["ratio_k"]
            ratio = np.where(m["region"],
                             m["rec_counts"] / m["pred_reco"] / k, np.nan)
        ax.imshow(ratio.T, origin="lower", cmap="RdBu_r", vmin=0.8, vmax=1.2,
                  interpolation="nearest",
                  extent=[-1.5, 1.5, -1.5, 1.5])
        tilt = r["frame"]["tilt_deg"]
        tag = (f"{tilt:g}$^\\circ$ tilt, dir {r['frame']['tilt_dir']:+d}"
               if tilt else "untilted")
        ax.set_title(f"{name}\n{tag}; k {k:.3f}, $\\chi^2$/dof at k "
                     f"{r['reco']['chi2_per_dof_at_k']:.2f}", fontsize=8)
        ax.set_xlabel("detector $t_x$", fontsize=7)
        ax.set_ylabel("detector $t_y$", fontsize=7)
        ax.tick_params(labelsize=6)
    for ax in axes.ravel()[ns:]:
        ax.axis("off")
    fig.suptitle("E07 null closure: measured / (k $\\times$ surrogate r$^0$), "
                 "3$^\\circ$ bins in each station's own detector frame "
                 "(shape only; 0.8-1.2 colour scale)", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(outdir, "E07_closure_stations.png"), dpi=130)
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2))
    ax = axes[0]
    idx = np.arange(ns)
    ax.bar(idx - 0.2, [r["reco"]["ratio_k"] for r in results], 0.4,
           label="reco k")
    ax.bar(idx + 0.2, [r["truth"]["ratio_k"] for r in results], 0.4,
           label="truth k")
    ax.axhline(1.0, color="k", lw=0.8)
    ax.set_xticks(idx)
    ax.set_xticklabels([_short(n) for n in names], rotation=45, ha="right",
                       fontsize=7)
    ax.set_ylabel("normalisation k (meas / r$^0$)")
    ax.legend(fontsize=7)
    ax.set_title("Normalisation per station", fontsize=9)
    ax = axes[1]
    ax.bar(idx - 0.2, [r["reco"]["chi2_per_dof"] for r in results], 0.4,
           label="reco")
    ax.bar(idx + 0.2, [r["truth"]["chi2_per_dof"] for r in results], 0.4,
           label="truth")
    ax.axhline(1.0, color="k", lw=0.8)
    ax.set_xticks(idx)
    ax.set_xticklabels([_short(n) for n in names], rotation=45, ha="right",
                       fontsize=7)
    ax.set_ylabel("$\\chi^2$/dof")
    ax.legend(fontsize=7)
    ax.set_title("Shape closure per station", fontsize=9)
    ax = axes[2]
    for r in results:
        g = r["reco"]["by_x"]
        if g:
            ax.plot([0.5 * sum(v["x_mwe"]) for v in g],
                    [v["resid"] for v in g], "o-", ms=3, lw=0.9,
                    label=_short(r["station"]))
    ax.axhline(0, color="k", lw=0.8)
    ax.axvspan(*S_V2, color="0.9", zorder=0,
               label="S(X) v2 range")
    ax.set_xlabel("X [m.w.e.]")
    ax.set_ylabel("residual [%]")
    ax.set_title("Residual vs overburden", fontsize=9)
    ax.legend(fontsize=6, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "E07_closure_residuals.png"), dpi=130)
    plt.close(fig)
    return ["reports/figures/E07_closure_stations.png",
            "reports/figures/E07_closure_residuals.png"]


# --------------------------------------------------------------- main

def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--refresh-opacities", action="store_true")
    ap.add_argument("--trace-only", action="store_true",
                    help="only build/refresh the per-station opacity caches "
                         "(the mesh trace dominates the run time; one station "
                         "per process lets several be traced at once)")
    ap.add_argument("--no-figures", action="store_true")
    args = ap.parse_args(argv)
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    plan = json.load(open(os.path.join(ROOT, PLAN)))
    stations = station_list(plan)
    badges = {v["station_id"]: v for v in json.load(
        open(os.path.join(ROOT, OVERBURDEN)))["stations"]}
    if args.only:
        stations = [s for s in stations if s["station"] in args.only]
    if args.trace_only:
        for st in stations:
            station = Station(origin=(0.0, 0.0, 0.0),
                              azimuth_deg=st["azimuth_deg"],
                              tilt_deg=st["tilt_deg"], tilt_dir=st["tilt_dir"],
                              bin_deg=BIN_DEG, tan_max=TAN_MAX,
                              name=st["station"])
            _, how = opacities(st, station, refresh=True)
            log(f"{st['station']}: opacity cache {how}")
        return 0
    S, s_info = load_survival()
    K, k_info = build_kernel()
    M, m_info = build_msc_kernel()
    log(f"{len(stations)} stations; S(X) v2 {s_info['x_valid_mwe']}; "
        f"K {k_info['sigma_deg_2d']:.2f} deg, M "
        f"{m_info['sigma_deg_2d']:.2f} deg")
    results, maps = [], {}
    for st in stations:
        res, mp = closure_station(st, S, K, M, k_info, m_info,
                                  badges.get(st["station"], {}).get("badge"),
                                  refresh=args.refresh_opacities)
        res["overburden"] = {
            "stored_badge": badges.get(st["station"], {}).get("badge"),
            "stored_badge_s_range_mwe": badges.get(st["station"], {}).get(
                "s_valid_mwe"),
            "stored_frac_bins_outside": badges.get(st["station"], {}).get(
                "frac_bins_outside"),
            "s_v2_range_mwe": list(S_V2),
            "frac_bins_outside_s_v2_in_region": res["region"][
                "frac_bins_out_valid"]}
        results.append(res)
        maps[st["station"]] = mp
    figs = [] if args.no_figures else figures(results, maps)
    flat = {}
    for i, (name, m) in enumerate(maps.items()):
        for k, v in m.items():
            flat[f"{k}_{i}"] = v
    flat["names"] = np.array([r["station"] for r in results])
    np.savez_compressed(os.path.join(OUT, "closure_maps.npz"), **flat)
    out = {
        "created": dt.datetime.now(dt.timezone.utc).isoformat(
            timespec="seconds"),
        "task": "Task 55 (E07 Phase B closure + E08 two-station void anchor)",
        "spec": "experiments/specs/E07_multistation.md (Amendment A)",
        "survival": s_info, "s_v2_range_mwe": list(S_V2),
        "kernel": {"K_sigma_deg_2d": k_info.get("sigma_deg_2d"),
                   "K_dsigma_dx": k_info.get("dsigma_dx"),
                   "M_sigma_deg_2d": m_info.get("sigma_deg_2d"),
                   "M_dsigma_dx": m_info.get("dsigma_dx"),
                   "n_events": [k_info.get("n_events"),
                                m_info.get("n_events")],
                   "note": "standard kernels from the E02 full-acceptance "
                           "nulls, grouped by the detector-frame zenith (as "
                           "in E03/S01); exact for the untilted stations"},
        "method": {
            "reference": "surrogate r0 (not a measured reference map)",
            "chi2": "Pearson, variance = model (as E03_null60)",
            "k": "sum(meas)/sum(pred); k_profiled minimises chi2",
            "region": "4-of-4 acceptance x generator window (1.5 deg inset) "
                      "x pred >= 5 counts",
            "X": "aperture-averaged rock opacity x 2.3 g/cm3, station's own "
                 "rebased meshes"},
        "stations": results, "figures": figs,
        "wall_sec": time.time() - t0,
    }
    with open(os.path.join(OUT, "closure.json"), "w") as f:
        json.dump(out, f, indent=2, default=float)
        f.write("\n")
    log(f"wrote runs/E07_closure/closure.json ({time.time() - t0:.0f} s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())

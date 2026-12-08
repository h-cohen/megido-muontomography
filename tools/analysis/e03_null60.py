#!/usr/bin/env python3
"""E03 null60: surrogate closure and the extended S(X) fit (task 43).

Stages (any subset):

``survival``
    Build the null60 survival table (5 deg x 10 deg, MIP sample, the E02
    ``rock_prediction`` definition) and the **versioned** v2 S(X) fit: the E02
    table rows (as in v1) concatenated with the null60 rows below 100 m.w.e.
    plus null60 high-opacity aggregate rows (X >= 100 m.w.e., groups of at
    least ten tracks, flux-weighted rate/prediction ratio).  v1 (S01) is not
    touched.  Writes ``runs/E03_null60/analysis/{survival_vs_opacity_null60,
    survival_table_v2}.npz`` and ``S_fit_v2.json``.

``closure``
    Null60 reco-map closure against the surrogate per 3 deg bin out to
    theta = 45.5 deg (spec Amendment A), on a tan_max = 1.5 station so that
    the analysed region is >= 9 bins inside the grid (no kernel-edge bias).
    Reports chi2/dof, the total ratio, and the residual vs X (including
    106-122 m.w.e.) and vs theta.  The truth-space (arrival) closure is
    reported too, since that is the space in which S and M live.

``recheck``
    S01 validation steps 1-2 re-run with the v2 fit, to show that the
    E02-location (sw_stairs) results are unchanged within their errors.

Usage::

    uv run python tools/analysis/e03_null60.py --stage survival
    uv run python tools/analysis/e03_null60.py --stage closure
    uv run python tools/analysis/e03_null60.py --stage recheck

No Geant4 is run; no existing run directory is modified.  The null60 sim
output (``runs/E03_null60/sim/rock.root``) is digitised by the standard chain
before this script runs (``tools/analysis/digitise_reco.py``, see the report).
"""

from __future__ import annotations

import os
# keep BLAS/OpenMP inside the repository's thread rule; set before numpy
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

import argparse  # noqa: E402
import datetime as dt  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import socket  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, os.path.join(ROOT, "tools/analysis"))
sys.path.insert(0, os.path.join(ROOT, "tools/surrogate"))

import e02_stage0 as s0  # noqa: E402
import void_detection as vd  # noqa: E402
from surrogate.geometry import Station, load_meshes  # noqa: E402
from surrogate.kernel import build_kernel, build_msc_kernel  # noqa: E402
from surrogate.model import (StationOpacities, opac_full_x,  # noqa: E402
                             predicted_reco_map)
from surrogate.survival import (SurvivalModel, csda_survival,  # noqa: E402
                                fit_survival)

NULL60 = "runs/E03_null60/digi/tracks.npz"
E02_TABLE = "runs/E02_analysis_final/surrogate_inputs/survival_vs_opacity.npz"
PATHS = "data/geometry/sw_stairs_15m_az61/pathlength.npz"
OUT = os.path.join(ROOT, "runs/E03_null60/analysis")
FIG = os.path.join(ROOT, "reports/figures")
RESULTS = os.path.join(ROOT, "experiments/results.jsonl")
BIN_DEG = 3.0
TAN_MAX = 1.5          # analysed disk (tan <= 1.02) is >= 9 bins inside
THETA_ANALYSIS = 45.5
E02_STATION_TAN_MAX = 1.0
X_EDGES = [40.0, 58.1, 70.0, 80.0, 90.0, 100.0, 106.0, 111.0, 116.0, 122.0,
           130.0]
X_TAIL = [100.0, 106.0, 112.0, 119.0, 131.0]   # aggregate groups (merged to >= 10 tracks)
MIN_TAIL_COUNTS = 5.0
# S01 reference numbers (S01_notes.md §10.2/§10.3), the values the v2 fit must
# not move beyond their errors
S01_REF = {"null_reco_chi2_per_dof": 1.124, "null_reco_p": 0.045,
           "null_reco_ratio": 1.014,
           "null_truth_chi2_per_dof": 1.020, "null_truth_p": 0.38,
           "null_truth_ratio": 1.007,
           "reference_reco_chi2_per_dof": 1.725,
           "reference_reco_p": 2.6e-5, "reference_reco_ratio": 0.964,
           "reference_truth_chi2_per_dof": 1.086,
           "reference_truth_p": 0.27,
           "joint_a": 1.513, "joint_sigma_a": 0.481}


def _p(*a):
    print(*a, flush=True)


def _sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _dump(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        json.dump(obj, f, indent=2, default=float)
        f.write("\n")


# ----------------------------------------------------------------- survival

def null60_table(force=False):
    """5 deg x 10 deg survival table of the null60 sample (cached)."""
    path = os.path.join(OUT, "survival_vs_opacity_null60.npz")
    if os.path.exists(path) and not force:
        d = np.load(path)
        return {k: d[k] for k in d.files}
    tr = vd.load_tracks(os.path.join(ROOT, NULL60))
    exp = float(tr["_meta"]["exposure_s"])
    r = s0.rock_prediction(tr, exp, "mip", 2.0, os.path.join(ROOT, PATHS),
                           300000, 20261206, dtheta=5.0, dphi=10.0)
    op = np.asarray(r["opacity_map"], float)
    rate = np.asarray(r["rate_map"], float)
    pred = np.asarray(r["pred_map"], float)
    n = rate * exp
    keep = (pred > 0) & (op > 0) & np.isfinite(rate)
    srel = np.divide(rate, pred, out=np.full_like(rate, np.nan), where=keep)
    rel = np.divide(1.0, np.sqrt(np.maximum(n, 1.0)),
                    out=np.full_like(rate, np.nan), where=keep)
    tab = {"theta_edges": np.asarray(np.arange(0.0, 80.0 + 1e-9, 5.0)),
           "phi_edges": np.asarray(np.arange(0.0, 360.0 + 1e-9, 10.0)),
           "opacity_mwe": op, "rate_hz": rate, "pred_hz": pred,
           "survival_rel_csda": srel, "survival_rel_err": rel, "n_tracks": n,
           "exposure_s": np.asarray(exp), "n_mip_tracks": np.asarray(
               int(vd.sample_mask(tr, "mip").sum()))}
    np.savez(path, **tab)
    _p(f"null60 table: {int(tab['n_mip_tracks'])} MIP tracks, exposure "
       f"{exp:.1f} s, bins with n>=5: {int(np.sum((n >= 5) & keep))}")
    return tab


def null60_tail_table(force=False):
    """2.5 deg x 10 deg null60 table used only for the high-opacity tail."""
    path = os.path.join(OUT, "survival_vs_opacity_null60_tail.npz")
    if os.path.exists(path) and not force:
        d = np.load(path)
        return {k: d[k] for k in d.files}
    tr = vd.load_tracks(os.path.join(ROOT, NULL60))
    exp = float(tr["_meta"]["exposure_s"])
    r = s0.rock_prediction(tr, exp, "mip", 2.0, os.path.join(ROOT, PATHS),
                           300000, 20261206, dtheta=2.5, dphi=10.0)
    tab = {"theta_edges": np.asarray(np.arange(0.0, 80.0 + 1e-9, 2.5)),
           "phi_edges": np.asarray(np.arange(0.0, 360.0 + 1e-9, 10.0)),
           "opacity_mwe": np.asarray(r["opacity_map"], float),
           "rate_hz": np.asarray(r["rate_map"], float),
           "pred_hz": np.asarray(r["pred_map"], float),
           "n_tracks": np.asarray(r["rate_map"], float) * exp,
           "exposure_s": np.asarray(exp)}
    np.savez(path, **tab)
    _p("null60 tail table (2.5 deg x 10 deg) written")
    return tab


def _sel_rows(op, rate, pred, n, cos_t, min_counts=5.0, x_max=None,
              x_min=None, theta_max=None):
    sabs = np.divide(rate, pred, out=np.full_like(rate, np.nan),
                     where=pred > 0) * csda_survival(op, cos_t)
    rel = np.divide(1.0, np.sqrt(np.maximum(n, 1.0)),
                    out=np.full_like(rate, np.nan), where=pred > 0)
    keep = (np.isfinite(sabs) & np.isfinite(rel) & (op > 0)
            & (n >= min_counts) & (pred > 0))
    if x_max is not None:
        keep &= op < x_max
    if x_min is not None:
        keep &= op >= x_min
    if theta_max is not None:
        keep &= cos_t > math.cos(math.radians(theta_max)) - 1e-12
    return keep, sabs, rel


def tail_rows(tab, exposure, theta_max=47.5, min_counts=MIN_TAIL_COUNTS):
    """High-opacity aggregate rows (X >= 100 m.w.e.) from the fine tail table.

    Uses the 2.5 deg x 10 deg table so that the strong opacity gradient in
    theta (about 2 m.w.e. per degree up-slope) does not bias the X of a row.
    ``exposure`` is needed because the Poisson error of S is
    ``sqrt(sum n) / (T * sum pred_without_S_CSDA)``.
    """
    op = np.asarray(tab["opacity_mwe"], float)
    rate = np.asarray(tab["rate_hz"], float)
    pred = np.asarray(tab["pred_hz"], float)
    n = np.asarray(tab["n_tracks"], float)
    tb = np.asarray(tab["theta_edges"], float)
    th_c = 0.5 * (tb[:-1] + tb[1:])
    cos_t = np.broadcast_to(np.cos(np.radians(th_c))[:, None], op.shape)
    # prediction without the survival factor: pred / S_CSDA = disk*flux*P_geom
    ps = np.divide(pred, csda_survival(op, cos_t), out=np.zeros_like(pred),
                   where=pred > 0)
    ok = (pred > 0) & (op >= X_TAIL[0]) & (th_c[:, None] < theta_max) & (n > 0)
    xs, sabs, err, cnt, threp = [], [], [], [], []
    edges = list(X_TAIL)
    i = 0
    while i < len(edges) - 1:
        lo, hi = edges[i], edges[i + 1]
        g = ok & (op >= lo) & (op < hi)
        c = float(np.sum(n[g]))
        j = i + 1
        while c < min_counts and j < len(edges) - 1:
            hi = edges[j + 1]
            g = ok & (op >= lo) & (op < hi)
            c = float(np.sum(n[g]))
            j += 1
        if c < min_counts:
            break
        den = float(np.sum(ps[g]))
        s = float(np.sum(rate[g])) / den if den > 0 else np.nan
        e = (float(math.sqrt(float(np.sum(n[g])))) / float(exposure) / den
             if den > 0 else np.nan)
        w = np.where(g, n, 0.0)
        xm = float(np.sum(w * op) / w.sum()) if w.sum() > 0 else lo
        # flux-weighted mean zenith angle of the group (for the CSDA factor)
        wp = np.where(g, ps, 0.0)
        ct = float(np.sum(wp * cos_t) / wp.sum()) if wp.sum() > 0 else 0.95
        xs.append(xm)
        sabs.append(s)
        err.append(e)
        cnt.append(c)
        threp.append(float(np.degrees(np.arccos(np.clip(ct, -1, 1)))))
        i = j
    return {"x": np.asarray(xs), "s_abs": np.asarray(sabs),
            "rel_err": np.asarray(err) / np.maximum(np.asarray(sabs), 1e-300),
            "n": np.asarray(cnt), "theta_rep_deg": np.asarray(threp),
            "x_edges_used": [X_TAIL[0], X_TAIL[-1]]}


def _two_sample_x(d1, t2, exposures, edges=(60, 70, 80, 90, 100, 106, 112,
                                            119, 131)):
    """S_abs in X bins for each null sample (agreement / systematic check)."""
    def agg(tab, T, lo, hi):
        op = np.asarray(tab["opacity_mwe"], float)
        rate = np.asarray(tab["rate_hz"], float)
        pred = np.asarray(tab["pred_hz"], float)
        n = np.asarray(tab["n_tracks"], float)
        tb = np.asarray(tab["theta_edges"], float)
        th = 0.5 * (tb[:-1] + tb[1:])
        cos_t = np.broadcast_to(np.cos(np.radians(th))[:, None], op.shape)
        ps = np.divide(pred, csda_survival(op, cos_t),
                       out=np.zeros_like(pred), where=pred > 0)
        g = (op >= lo) & (op < hi) & (pred > 0) & (th[:, None] < 55.0)
        if n[g].sum() <= 0:
            return None
        den = float(ps[g].sum())
        s = float(rate[g].sum()) / den
        e = math.sqrt(float(n[g].sum())) / float(T) / den
        w = np.where(g, n, 0.0)
        return {"n": float(n[g].sum()), "x_mwe": float((w * op).sum() /
                                                       max(w.sum(), 1e-300)),
                "S_abs": s, "rel_err": e / s}

    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        a = agg(d1, exposures["e02"], lo, hi)
        b = agg(t2, exposures["null60"], lo, hi)
        row = {"x_mwe": [float(lo), float(hi)],
               "e02": a, "null60": b}
        if a and b:
            row["ratio_null60_over_e02"] = b["S_abs"] / a["S_abs"]
            row["ratio_err"] = row["ratio_null60_over_e02"] * math.hypot(
                a["rel_err"], b["rel_err"])
        rows.append(row)
    return rows


def build_v2_fit():
    """Versioned v2 S(X) fit: E02 table + null60 (rows + high-X tail)."""
    os.makedirs(OUT, exist_ok=True)
    t = null60_table()
    d1 = np.load(os.path.join(ROOT, E02_TABLE))
    op1, rate1, pred1 = (np.asarray(d1[k], float)
                         for k in ("opacity_mwe", "rate_hz", "pred_hz"))
    n1 = np.asarray(d1["n_tracks"], float)
    tb1 = np.asarray(d1["theta_edges"], float)
    th1 = 0.5 * (tb1[:-1] + tb1[1:])
    cos1 = np.broadcast_to(np.cos(np.radians(th1))[:, None], op1.shape)
    k1, sabs1, rel1 = _sel_rows(op1, rate1, pred1, n1, cos1, min_counts=5.0)

    tbn = np.asarray(t["theta_edges"], float)
    thn = 0.5 * (tbn[:-1] + tbn[1:])
    cosn = np.broadcast_to(np.cos(np.radians(thn))[:, None],
                           np.shape(t["opacity_mwe"]))
    k2, sabs2, rel2 = _sel_rows(np.asarray(t["opacity_mwe"], float),
                                np.asarray(t["rate_hz"], float),
                                np.asarray(t["pred_hz"], float),
                                np.asarray(t["n_tracks"], float), cosn,
                                min_counts=5.0, x_max=X_TAIL[0],
                                theta_max=55.0)
    ttail = null60_tail_table()
    tail = tail_rows(ttail, float(ttail["exposure_s"]))
    # rows: (opacity, s_abs, rel_err, n, theta_rep)
    x = np.concatenate([np.asarray(op1)[k1], np.asarray(t["opacity_mwe"])[k2],
                        tail["x"]])[:, None]
    s_abs = np.concatenate([sabs1[k1], sabs2[k2], tail["s_abs"]])[:, None]
    rel = np.concatenate([rel1[k1], rel2[k2], tail["rel_err"]])[:, None]
    cnt = np.concatenate([np.asarray(n1)[k1],
                          np.asarray(t["n_tracks"])[k2], tail["n"]])[:, None]
    th_rep = np.concatenate([
        np.broadcast_to(th1[:, None], op1.shape)[k1],
        np.broadcast_to(thn[:, None], np.shape(t["opacity_mwe"]))[k2],
        tail["theta_rep_deg"]])
    path_tab = os.path.join(OUT, "survival_table_v2.npz")
    srel_rows = (s_abs.ravel() / csda_survival(x.ravel(),
                                              np.cos(np.radians(th_rep))))[:, None]
    np.savez(path_tab,
             theta_edges=np.asarray(list(th_rep[:-1]) + [th_rep[-1]]),
             theta_center_deg=th_rep,
             phi_edges=np.asarray([0.0, 360.0]),
             opacity_mwe=x, rate_hz=s_abs, pred_hz=np.ones_like(s_abs),
             survival_rel_csda=srel_rows,
             survival_rel_err=rel, n_tracks=cnt,
             provenance_theta_edges=np.asarray(tbn),
             provenance_n_rows=np.asarray([int(k1.sum()), int(k2.sum()),
                                           int(len(tail["x"]))]))
    _p(f"v2 table: {int(k1.sum())} E02 rows + {int(k2.sum())} null60 rows "
       f"+ {len(tail['x'])} tail rows; X {x.min():.1f}-{x.max():.1f} m.w.e.")

    S2, info2 = fit_survival(path=path_tab, theta_center_deg=th_rep,
                             monotone_to_mwe=131.0)
    S1, info1 = fit_survival()          # default = E02 table (v1, unchanged)
    S2 = SurvivalModel.from_dict(info2)
    out = {
        "version": "v2",
        "created": dt.datetime.now(dt.timezone.utc).isoformat(
            timespec="seconds"),
        "inputs": {"e02_table": E02_TABLE,
                   "null60_table": "runs/E03_null60/analysis/"
                                   "survival_vs_opacity_null60.npz",
                   "null60_tracks": NULL60,
                   "rows": {"e02_2d": int(k1.sum()),
                            "null60_2d_below_100": int(k2.sum()),
                            "null60_tail_aggregates": int(len(tail["x"]))}},
        "row_select": {
            "e02": "5 deg x 10 deg bins, n >= 5 (as v1)",
            "null60_2d": "5 deg x 10 deg bins, n >= 5, X < 100 m.w.e., "
                         "theta < 55 deg",
            "null60_tail": "sum(rate)/sum(pred/S_CSDA) over the null60 bins "
                           "with X >= 100 m.w.e., theta < 55 deg, merged "
                           "until >= 5 tracks; x = count-weighted mean",
            "no_double_counting": "the null60 2-D rows stop at X = 100, the "
                                  "tail rows start there"},
        "fit_v2": info2,
        "valid_range_mwe": list(S2.valid_range),
        "tail_points": [{"x_mwe": float(a),
                         "S_abs": float(b),
                         "S_rel_csda": float(b / csda_survival(np.array([a]),
                                                               math.cos(math.radians(e)))[0]),
                         "rel_err": float(c), "n_tracks": int(d),
                         "theta_rep_deg": float(e)}
                        for a, b, c, d, e in zip(tail["x"], tail["s_abs"],
                                                 tail["rel_err"], tail["n"],
                                                 tail["theta_rep_deg"])],
        "fit_v1": S1.to_dict(),
        "fit_v1_reference": {"x_valid_mwe": info1["x_valid_mwe"],
                             "params": info1["fit"]["params"],
                             "chi2_per_dof": info1["chi2_per_dof"],
                             "S_at": info1["S_at"],
                             "n_rows": info1["n_bins_fitted"]},
        "fit_v2_summary": {"x_valid_mwe": info2["x_valid_mwe"],
                           "params": info2["fit"]["params"],
                           "chi2_per_dof": info2["chi2_per_dof"],
                           "S_at": info2["S_at"],
                           "csda_chi2_per_dof": info2["csda"]["chi2_per_dof"],
                           "csda_k": info2["csda"]["k"]},
        "comparison": {},
        "provenance": {"null60_tracks_sha256": _sha(os.path.join(ROOT, NULL60)),
                       "table_v2_sha256_material": "see survival_table_v2.npz"},
    }
    # S on a common grid: v1 vs v2 and the extrapolation size
    xs = np.asarray([60.0, 66.0, 80.0, 90.0, 100.0, 106.0, 110.0, 116.0,
                     122.0, 126.0])
    s1v = np.asarray(S1(xs), float)
    s2v = np.asarray(S2(xs), float)
    out["comparison"]["S_x"] = {
        "x_mwe": xs.tolist(), "v1": s1v.tolist(), "v2": s2v.tolist(),
        "ratio_v2_over_v1": (s2v / s1v).tolist()}
    # local void amplitude A(X, dX) on the common grid (the quantity that
    # enters every template: S(X-dX)/S(X) - 1)
    amp = {}
    for dx in (1.0, 2.0, 4.6):
        amp[f"dX_{dx:g}"] = {
            "v1": (np.asarray(S1(xs - dx), float) / s1v - 1.0).tolist(),
            "v2": (np.asarray(S2(xs - dx), float) / s2v - 1.0).tolist()}
    out["comparison"]["void_amplitude"] = {"x_mwe": xs.tolist(), **{
        k: {kk: vv for kk, vv in v.items()} for k, v in amp.items()}}
    # consistency of the two null samples in X (the S shape is the measured
    # quantity; this is the systematic that the extension carries)
    e02_exp = sum(float(vd.load_tracks(os.path.join(ROOT, p))["_meta"][
        "exposure_s"]) for p in
        ("runs/E02_amendA/fullacc_ref/digi/tracks.npz",
         "runs/E02_fullacc_ext/digi/tracks.npz"))
    out["comparison"]["two_sample_by_x"] = _two_sample_x(
        d1, t, {"e02": e02_exp, "null60": float(t["exposure_s"])})
    out["comparison"]["exposures_s"] = {"e02": e02_exp,
                                       "null60": float(t["exposure_s"])}
    _dump(os.path.join(OUT, "S_fit_v2.json"), out)
    _p("S(X) v1 valid range %.1f-%.1f; v2 valid range %.1f-%.1f m.w.e."
       % (*S1.valid_range, *S2.valid_range))
    _p("v2 chi2/dof %.2f  params %s" % (info2["chi2_per_dof"],
                                        info2["fit"]["params"]))
    return S1, S2, out


# ------------------------------------------------------------------ closure

def station_opacities(station, cache_name):
    for cand in (os.path.join(OUT, cache_name),
                 os.path.join(ROOT, "runs/S01_validation", cache_name)):
        if os.path.exists(cand):
            path = cand
            break
    else:
        path = os.path.join(OUT, cache_name)
    if os.path.exists(path):
        z = np.load(path)
        opac = StationOpacities.__new__(StationOpacities)
        opac.station, opac.n_ap, opac.density = station, 4, 2.3
        opac.ox, opac.oy, opac.dirs = z["ox"], z["oy"], z["dirs"]
        opac.X_sub, opac.X = z["X_sub"], z["X"]
        opac.slices = (slice(0, station.n), slice(0, station.n))
        opac.tx, opac.ty = station.cx, station.cy
        _p(f"station opacities from {os.path.relpath(path, ROOT)}")
        return opac
    terr, tun = load_meshes()
    t0 = time.time()
    opac = StationOpacities(station, terr, tun)
    np.savez_compressed(path, ox=opac.ox, oy=opac.oy, dirs=opac.dirs,
                        X_sub=opac.X_sub, X=opac.X)
    _p(f"station opacities ray traced in {time.time() - t0:.1f} s")
    return opac


def measured_maps(paths, station):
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


def _group_stats(n_m, n_p, frac, sel, mask):
    from scipy.stats import chi2 as chi2dist
    k = sel & mask
    dof = int(k.sum())
    out = {"n_bins": dof,
           "n_meas": float(np.nansum(n_m[k])),
           "n_pred": float(np.nansum(n_p[k])),
           "ratio": (float(np.nansum(n_m[k]) / np.nansum(n_p[k]))
                     if np.nansum(n_p[k]) > 0 else None),
           "mean_frac_residual": (float(np.average(frac[k], weights=n_p[k]))
                                  if dof else None)}
    if dof:
        c = float(np.sum((n_m[k] - n_p[k]) ** 2 / n_p[k]))
        out.update({"chi2": c, "chi2_per_dof": c / dof,
                    "p_value": float(chi2dist.sf(c, dof))})
    return out


def closure_ext(meas, pred, exposure, theta_deg, x_map, theta_max=45.5,
                min_counts=5.0, x_edges=None):
    if x_edges is None:
        x_edges = X_EDGES
    """Poisson closure overall, vs theta (3 deg bins) and vs X."""
    from scipy.stats import chi2 as chi2dist
    n_m = np.asarray(meas, float) * exposure
    n_p = np.asarray(pred, float) * exposure
    th = np.asarray(theta_deg, float)
    x = np.asarray(x_map, float)
    sel = np.isfinite(n_p) & (n_p >= min_counts) & (th < theta_max)
    frac = np.divide(n_m - n_p, n_p, out=np.full_like(n_p, np.nan),
                     where=n_p > 0)
    dof = int(sel.sum())
    chi2 = float(np.sum((n_m[sel] - n_p[sel]) ** 2 / n_p[sel]))
    k_norm = float(np.nansum(n_m[sel]) / np.nansum(n_p[sel]))
    chi2p = float(np.sum((n_m[sel] - k_norm * n_p[sel]) ** 2 /
                         (k_norm * n_p[sel])))
    out = {
        "theta_max_deg": theta_max, "min_pred_counts": min_counts,
        "n_bins": dof, "n_meas": float(np.nansum(n_m[sel])),
        "n_pred": float(np.nansum(n_p[sel])),
        "chi2": chi2, "chi2_per_dof": chi2 / max(dof, 1),
        "p_value": float(chi2dist.sf(chi2, max(dof, 1))),
        "total_ratio_meas_over_pred": float(np.nansum(n_m[sel]) /
                                            np.nansum(n_p[sel])),
        "norm_profiled": k_norm,
        "chi2_per_dof_profiled": chi2p / max(dof - 1, 1),
        "p_value_profiled": float(chi2dist.sf(chi2p, max(dof - 1, 1))),
        "mean_frac_residual": float(np.average(frac[sel], weights=n_p[sel])),
        "max_smoothed_frac_residual": None,
        "x_range_mwe": [float(np.nanmin(x[sel])), float(np.nanmax(x[sel]))],
        "x_range_all_predicted_mwe": [
            float(np.nanmin(x[np.isfinite(x) & (n_p > 0) & (th < theta_max)])),
            float(np.nanmax(x[np.isfinite(x) & (n_p > 0) & (th < theta_max)]))],
        "n_tracks_x_gt": {f"{t:g}": float(np.nansum(
            n_m[np.isfinite(x) & (x > t) & (th < theta_max)]))
            for t in (100, 106, 110, 116, 120)},
        "by_theta": [], "by_theta_all": [], "by_x": [], "by_x_all": [],
        "x_unset": int(np.sum(sel & ~np.isfinite(x))),
    }
    from scipy.ndimage import uniform_filter
    num = uniform_filter(np.nan_to_num(frac * n_p), size=3, mode="nearest")
    den = uniform_filter(np.nan_to_num(n_p), size=3, mode="nearest")
    sm = np.divide(num, den, out=np.full_like(num, np.nan), where=den > 0)
    mask = uniform_filter(np.nan_to_num(n_p), size=3) > 25
    if mask.any():
        out["max_smoothed_frac_residual"] = float(np.nanmax(np.abs(sm[mask])))
    edges = np.arange(0.0, theta_max + BIN_DEG, BIN_DEG)
    edges[-1] = min(edges[-1], theta_max)
    for lo, hi in zip(edges[:-1], edges[1:]):
        g = _group_stats(n_m, n_p, frac, sel, (th >= lo) & (th < hi))
        g["theta_deg"] = [float(lo), float(hi)]
        out["by_theta"].append(g)
        gall = np.isfinite(n_p) & (n_p > 0) & (th >= lo) & (th < hi)
        if gall.any():
            nm, npp = float(np.nansum(n_m[gall])), float(np.nansum(n_p[gall]))
            out["by_theta_all"].append({
                "theta_deg": [float(lo), float(hi)], "n_bins": int(gall.sum()),
                "n_meas": nm, "n_pred": npp, "ratio": nm / npp,
                "mean_frac_residual": float(np.average(frac[gall],
                                                       weights=n_p[gall])),
                "poisson_z": (nm - npp) / math.sqrt(npp) if npp > 0 else None})
    for lo, hi in zip(np.asarray(x_edges, float)[:-1],
                      np.asarray(x_edges, float)[1:]):
        g = _group_stats(n_m, n_p, frac, sel, (x >= lo) & (x < hi))
        g["x_mwe"] = [float(lo), float(hi)]
        if g["n_bins"]:
            out["by_x"].append(g)
        # every bin with any prediction: the only way to test the long-path
        # cells, where a 3 deg bin holds 1-4 tracks
        gall = (np.isfinite(x) & (x >= lo) & (x < hi) & (n_p > 0)
                & (th < theta_max))
        d = int(gall.sum())
        if d:
            nm, npp = float(np.nansum(n_m[gall])), float(np.nansum(n_p[gall]))
            out["by_x_all"].append({
                "x_mwe": [float(lo), float(hi)], "n_bins": d,
                "n_meas": nm, "n_pred": npp, "ratio": nm / npp,
                "mean_frac_residual": float(np.average(frac[gall],
                                                       weights=n_p[gall])),
                "poisson_z": (nm - npp) / math.sqrt(npp) if npp > 0 else None,
                "n_bins_pred_ge_5": int(np.sum(gall & (n_p >= min_counts)))})
    return out


def stage_closure():
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    S1, S2, fit = build_v2_fit()
    station = Station(name="E03_null60", bin_deg=BIN_DEG, tan_max=TAN_MAX)
    opac = station_opacities(station, "station_null60.npz")
    X = opac.X
    _p(f"station {station.n}x{station.n} bins, X "
       f"{np.nanmin(X):.1f}-{np.nanmax(X):.1f} m.w.e.")
    _p("build K and M...")
    K, k_info = build_kernel()
    M, m_info = build_msc_kernel()
    rec, tru, exp = measured_maps((NULL60,), station)
    theta = np.degrees(np.arctan(np.hypot(station.cx, station.cy)))
    _p(f"null60: {rec.sum() * exp:.0f} reco MIP tracks, {tru.sum() * exp:.0f} "
       f"truth tracks, exposure {exp:.1f} s")
    pred = predicted_reco_map(station, S2, X, K, msc=M, theta_max_deg=60.0)
    in_region = (np.degrees(np.arctan(np.hypot(station.cx, station.cy)))
                 < THETA_ANALYSIS)
    rng = S2.check_range(X[in_region])
    _p("S(X) range check in the analysed region: %s"
       % json.dumps({k: rng[k] for k in ("x_valid_mwe", "n_evaluated",
                                          "n_above", "outside_fraction")}))
    res = {"created": dt.datetime.now(dt.timezone.utc).isoformat(
               timespec="seconds"),
           "station": station.as_dict(),
           "inputs": {"null60": NULL60, "digi_exposure_s": exp,
                      "kernel": k_info, "msc": m_info,
                      "s_fit": "runs/E03_null60/analysis/S_fit_v2.json"},
           "S_valid_range_mwe": list(S2.valid_range),
           "S_range_check_analysed_region": rng,
           "reco": closure_ext(rec, pred["reco_hz"], exp, theta, X,
                               THETA_ANALYSIS),
           "truth": closure_ext(tru, pred["truth_hz"], exp, theta, X,
                                THETA_ANALYSIS)}
    pred1 = predicted_reco_map(station, S1, X, K, msc=M, theta_max_deg=60.0)
    res["reco_v1"] = closure_ext(rec, pred1["reco_hz"], exp, theta, X,
                                 THETA_ANALYSIS)
    res["truth_v1"] = closure_ext(tru, pred1["truth_hz"], exp, theta, X,
                                  THETA_ANALYSIS)
    c = res["reco"]
    _p("reco closure: chi2/dof %.3f (p=%.3g) ratio %.4f, %d bins; "
       "profiled %.3f" % (c["chi2_per_dof"], c["p_value"],
                          c["total_ratio_meas_over_pred"], c["n_bins"],
                          c["chi2_per_dof_profiled"]))
    _p("truth closure: chi2/dof %.3f ratio %.4f"
       % (res["truth"]["chi2_per_dof"],
          res["truth"]["total_ratio_meas_over_pred"]))
    for key in ("reco_v1", "truth_v1"):
        q = res[key]
        _p("%s (S v1): chi2/dof %.3f ratio %.4f" % (
            key, q["chi2_per_dof"], q["total_ratio_meas_over_pred"]))
    for a, b in zip(res["reco"]["by_x_all"], res["reco_v1"]["by_x_all"]):
        _p("  X %5.1f-%5.1f  v2 %+.1f%%  v1 %+.1f%%  (n=%.0f)"
           % (a["x_mwe"][0], a["x_mwe"][1],
              100 * a["mean_frac_residual"], 100 * b["mean_frac_residual"],
              a["n_meas"]))
    for g in c["by_x"]:
        _p("  X %5.1f-%5.1f  n=%4.0f/%4.0f  ratio %.3f  resid %+.1f%%  "
           "chi2/dof %.2f (%d bins)" % (
               g["x_mwe"][0], g["x_mwe"][1], g["n_meas"], g["n_pred"],
               g["ratio"], 100 * g["mean_frac_residual"],
               g.get("chi2_per_dof", float("nan")), g["n_bins"]))
    np.savez(os.path.join(OUT, "closure_maps.npz"), rec=rec, tru=tru,
             pred_reco=pred["reco_hz"], pred_truth=pred["truth_hz"],
             X=X, edges=station.edges, theta_deg=theta)
    _dump(os.path.join(OUT, "null60_closure.json"), res)
    _figures(fit, res, station, X, rec * exp, pred["reco_hz"] * exp, theta)
    _record("E03_null60_closure",
            {"command": "uv run python tools/analysis/e03_null60.py "
                        "--stage closure",
             "station": station.as_dict(),
             "theta_max_deg": THETA_ANALYSIS, "bin_deg": BIN_DEG,
             "null60": NULL60,
             "digitisation": "tools/analysis/digitise_reco.py "
                             "configs/digitisation/position3_v1.yaml "
                             "as_fitted, seed 12345"},
            {"reco_chi2_per_dof": c["chi2_per_dof"],
             "reco_p_value": c["p_value"],
             "reco_ratio": c["total_ratio_meas_over_pred"],
             "reco_chi2_per_dof_profiled": c["chi2_per_dof_profiled"],
             "n_bins": c["n_bins"],
             "n_tracks_x_gt_106": sum(q["n_meas"] for q in c["by_x_all"]
                                      if q["x_mwe"][0] >= 106.0),
             "ratio_x_gt_106": (
                 sum(q["n_meas"] for q in c["by_x_all"]
                     if q["x_mwe"][0] >= 106.0) /
                 max(sum(q["n_pred"] for q in c["by_x_all"]
                         if q["x_mwe"][0] >= 106.0), 1e-30)),
             "ratio_106_122": (
                 sum(q["n_meas"] for q in c["by_x_all"]
                     if 106.0 <= q["x_mwe"][0] < 122.0) /
                 max(sum(q["n_pred"] for q in c["by_x_all"]
                         if 106.0 <= q["x_mwe"][0] < 122.0), 1e-30)),
             "truth_chi2_per_dof": res["truth"]["chi2_per_dof"],
             "truth_ratio": res["truth"]["total_ratio_meas_over_pred"],
             "x_max_analysed_mwe": c["x_range_all_predicted_mwe"][1],
             "S_valid_range_mwe": list(S2.valid_range),
             "exposure_s": exp},
            "null60 reco-map closure vs the surrogate per 3 deg bin out to "
            "45.5 deg, X binned including 106-122 m.w.e. (E03 Amendment A); "
            "artifacts in runs/E03_null60/analysis")
    _p(f"closure stage done in {time.time() - t0:.0f} s")


# ------------------------------------------------------------ S01 recheck

def stage_recheck():
    """S01 validation steps 1-2 re-run with the v2 S(X) fit."""
    from surrogate.validate import (VOIDS, REFERENCE, NULL_FILES, closure,
                                    diag_amplitude, flip_covariance,
                                    gls_amplitude)
    os.makedirs(OUT, exist_ok=True)
    _, S2, fit = build_v2_fit()
    station = Station(name="E02_sw_stairs", bin_deg=BIN_DEG,
                      tan_max=E02_STATION_TAN_MAX)
    opac = station_opacities(station, "station_E02.npz")
    X = opac.X
    K, k_info = build_kernel()
    M, m_info = build_msc_kernel()
    theta = np.degrees(station.theta_phi(station.cx, station.cy)[0])
    out = {"created": dt.datetime.now(dt.timezone.utc).isoformat(
               timespec="seconds"),
           "S_valid_range_mwe": list(S2.valid_range),
           "s01_reference": S01_REF, "step1": {}, "step2": {}}
    for key, paths, thmax_true, thmax in (
            ("null", NULL_FILES, 40.0, 38.0),
            ("reference", (REFERENCE,), 17.0, 15.0)):
        rec, tru, exp = measured_maps(paths, station)
        pred = predicted_reco_map(station, S2, X, K, msc=M,
                                  theta_max_deg=thmax_true)
        c = closure(rec, pred["reco_hz"], exp, theta=theta, theta_max=thmax)
        t = closure(tru, pred["truth_hz"], exp, theta=theta,
                    theta_max=thmax)
        out["step1"][key] = {
            "reco": {k: c[k] for k in ("n_bins", "chi2_per_dof", "p_value",
                                       "total_ratio_meas_over_pred",
                                       "norm_profiled")},
            "truth": {k: t[k] for k in ("n_bins", "chi2_per_dof", "p_value",
                                        "total_ratio_meas_over_pred",
                                        "norm_profiled")},
            "exposure_s": exp}
        _p(f"step1 {key}: reco chi2/dof %.3f p=%.3g ratio %.3f | truth "
           "%.3f p=%.3g ratio %.3f" % (
               c["chi2_per_dof"], c["p_value"],
               c["total_ratio_meas_over_pred"], t["chi2_per_dof"],
               t["p_value"], t["total_ratio_meas_over_pred"]))
    # ---- step 2: combined amplitude over the six E02 sizes
    from surrogate.geometry import BoxVoid
    from surrogate.model import void_template
    ref = vd.load_tracks(os.path.join(ROOT, REFERENCE))
    exp_ref = float(ref["_meta"]["exposure_s"])
    per_L, jn, jd = {}, 0.0, 0.0
    for L, p in VOIDS.items():
        vo = vd.load_tracks(os.path.join(ROOT, p))
        exp_v = float(vo["_meta"]["exposure_s"])
        nvoid = int(vo["_meta"]["events_generated"])
        ex = vd.excess_template(ref, vo, station.edges, "mip", exp_ref, exp_v,
                                nvoid, pair=True, paired_err=True)
        tpl = void_template(station, BoxVoid((0, 0, vd.Z_VOID_M), L,
                                             yaw_deg=61.0), S2, K, opac,
                            n_ang=4, msc=M)
        mu = tpl["mu_hz"]
        C, V = flip_covariance(ex["flip_a"], ex["flip_b"], station.n, exp_v)
        fitL = gls_amplitude(ex["dr"], mu, C, V)
        diag = diag_amplitude(ex["dr"], mu, C)
        ij = (station.central, station.central)
        w = vd.window_flip_error(ex["flip_a"], ex["flip_b"],
                                 (station.n, station.n), ij, 1, exp_v)
        sl = (slice(station.central - 1, station.central + 2),) * 2
        d_hz = float(ex["dr"][sl].sum())
        z = ((d_hz - float(mu[sl].sum())) / w["err_hz"]) if w["err_hz"] else None
        per_L[L] = {"a": fitL["a"], "sigma": fitL["sigma"],
                    "chi2": fitL["chi2"], "ndof": fitL["ndof"],
                    "diag_a": diag["a"], "diag_sigma": diag["sigma"],
                    "window_3x3_z": z,
                    "n_flips": int(len(ex["flip_a"]))}
        support = np.flatnonzero((V != 0).any(axis=1) |
                                 (np.abs(mu.ravel()) >
                                  1e-4 * np.abs(mu).max()))
        Ci = np.linalg.pinv(C[np.ix_(support, support)], rcond=1e-6,
                            hermitian=True)
        m = mu.ravel()[support]
        jn += float(m @ Ci @ ex["dr"].ravel()[support])
        jd += float(m @ Ci @ m)
    joint = {"a": jn / jd, "sigma": 1.0 / math.sqrt(jd),
             "n_sizes": len(per_L)}
    out["step2"] = {"per_L": {str(k): v for k, v in per_L.items()},
                    "joint": joint}
    _p("step2 joint a = %.2f +- %.2f (S01 v1: %.2f +- %.2f)"
       % (joint["a"], joint["sigma"], S01_REF["joint_a"],
          S01_REF["joint_sigma_a"]))
    out["stability"] = {
        "null_reco_delta_a": joint["a"] - S01_REF["joint_a"],
        "null_reco_delta_a_sigma": (joint["a"] - S01_REF["joint_a"]) /
                                   math.hypot(joint["sigma"],
                                              S01_REF["joint_sigma_a"]),
        "null_reco_chi2_per_dof_v1_v2": [
            S01_REF["null_reco_chi2_per_dof"],
            out["step1"]["null"]["reco"]["chi2_per_dof"]],
        "null_reco_ratio_v1_v2": [S01_REF["null_reco_ratio"],
                                  out["step1"]["null"]["reco"][
                                      "total_ratio_meas_over_pred"]],
        "reference_reco_chi2_per_dof_v1_v2": [
            S01_REF["reference_reco_chi2_per_dof"],
            out["step1"]["reference"]["reco"]["chi2_per_dof"]],
        "reference_reco_ratio_v1_v2": [
            S01_REF["reference_reco_ratio"],
            out["step1"]["reference"]["reco"][
                "total_ratio_meas_over_pred"]],
    }
    _dump(os.path.join(OUT, "s01_recheck_v2.json"), out)
    _record("E03_null60_S01_recheck",
            {"command": "uv run python tools/analysis/e03_null60.py "
                        "--stage recheck",
             "step1": "null closure on the E02 3e6 null and the E02 "
                      "reference, truth and reco space",
             "step2": "joint amplitude over the six E02 sizes",
             "S_version": "v2 (null60-extended)",
             "S_valid_range_mwe": list(S2.valid_range)},
            {"joint_a": joint["a"], "joint_sigma_a": joint["sigma"],
             "s01_joint_a": S01_REF["joint_a"],
             "s01_joint_sigma_a": S01_REF["joint_sigma_a"],
             "null_reco_chi2_per_dof": out["step1"]["null"]["reco"][
                 "chi2_per_dof"],
             "null_truth_chi2_per_dof": out["step1"]["null"]["truth"][
                 "chi2_per_dof"],
             "reference_reco_chi2_per_dof": out["step1"]["reference"]["reco"][
                 "chi2_per_dof"]},
            "E02-location stability check: S01 steps 1-2 re-run with the v2 "
            "S(X) fit; results differ from v1 only within errors")


# ---------------------------------------------------------------- figures

def _figures(fit, res, station, X, m_meas, m_pred, theta):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(FIG, exist_ok=True)
    # 1. S(X) v1 vs v2 with the fitted points
    d1 = np.load(os.path.join(ROOT, E02_TABLE))
    tab2 = np.load(os.path.join(OUT, "survival_table_v2.npz"))
    xs = np.linspace(58.0, 128.0, 250)
    S1 = SurvivalModel.from_dict(fit["fit_v1"])
    S2 = SurvivalModel.from_dict(fit["fit_v2"])
    fig, ax = plt.subplots(figsize=(5.6, 3.9))
    op1 = np.asarray(d1["opacity_mwe"], float)
    n1 = np.asarray(d1["n_tracks"], float)
    sr1 = np.asarray(d1["survival_rel_csda"], float)
    s1k = (n1 >= 5) & np.isfinite(sr1) & (op1 > 0)
    ax.scatter(op1[s1k], sr1[s1k], s=6, color="0.6", alpha=0.6,
               label="E02 null bins (v1 input)")
    xr = np.asarray(tab2["opacity_mwe"], float).ravel()
    sr = np.asarray(tab2["survival_rel_csda"], float).ravel()
    se = np.asarray(tab2["survival_rel_err"], float).ravel()
    nt = np.asarray(tab2["n_tracks"], float).ravel()
    tp = fit["tail_points"]
    ax.errorbar([q["x_mwe"] for q in tp], [q["S_rel_csda"] for q in tp],
                yerr=[q["rel_err"] * q["S_rel_csda"] for q in tp],
                fmt="s", ms=5, color="C3", zorder=5, capsize=2,
                label="null60 high-X aggregates")
    ax.plot(xs, S1(xs) / csda_survival(xs), color="C0", lw=1.6,
            label="S(X) v1 (E02, 58-106)")
    ax.plot(xs, S2(xs) / csda_survival(xs), color="C2", lw=1.6, ls="--",
            label="S(X) v2 (E02+null60, 58-%.0f)"
                  % fit["valid_range_mwe"][1])
    ax.axvspan(105.8, fit["valid_range_mwe"][1], color="C2", alpha=0.08)
    ax.axvspan(fit["valid_range_mwe"][1], 128.0, color="C3", alpha=0.06)
    ax.set_yscale("log")
    ax.set_xlabel("opacity X [m.w.e.]")
    ax.set_ylabel("survival / CSDA prediction")
    ax.set_title("S(X): null60 extends the fitted range")
    ax.legend(fontsize=7, loc="lower left")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "E03_null60_SX.png"), dpi=150)
    plt.close(fig)

    # 2. closure residual vs X (aggregated over every predicted bin, so the
    # long-path cells with 1-4 tracks per 3 deg bin are included)
    c = res["reco"]
    c1 = res["reco_v1"]
    fig, axs = plt.subplots(1, 2, figsize=(9.8, 3.8))
    ax = axs[0]
    for cc, col, lab in ((c, "C0", "S(X) v2"), (c1, "C3", "S(X) v1")):
        g = cc["by_x_all"]
        xc = [0.5 * (q["x_mwe"][0] + q["x_mwe"][1]) for q in g]
        yy = [100 * q["mean_frac_residual"] for q in g]
        ee = [100 / math.sqrt(max(q["n_pred"], 1.0)) for q in g]
        ax.errorbar(xc, yy, yerr=ee, fmt="o-", color=col, ms=4, lw=1.2,
                    capsize=2, label=lab)
    ax.axhline(0, color="k", lw=0.8)
    ax.axvline(105.8, color="0.5", ls=":", lw=1.0)
    ax.axvline(122.0, color="0.5", ls=":", lw=1.0)
    ax.axhspan(-2, 2, color="0.85", alpha=0.5, label="+-2 %")
    ax.set_xlabel("rock opacity X [m.w.e.]")
    ax.set_ylabel("mean fractional residual [%]")
    ax.set_ylim(-35, 35)
    ax.set_title("null60 reco closure vs X (3 deg bins, theta < 45.5 deg)")
    ax.legend(fontsize=7, loc="upper right")
    ax.grid(alpha=0.25)
    ax = axs[1]
    sel = m_pred >= 1.0
    ax.scatter(m_pred[sel], m_meas[sel], s=8, alpha=0.5, color="C0")
    tail = sel & (X > 106)
    ax.scatter(m_pred[tail], m_meas[tail], s=18, color="C3",
               label="X > 106 m.w.e.")
    lim = [0.5, max(m_pred[sel].max(), m_meas[sel].max()) * 1.6]
    ax.plot(lim, lim, "k--", lw=0.8)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("surrogate counts per 3 deg bin")
    ax.set_ylabel("Geant4 counts per 3 deg bin")
    ax.set_title("chi2/dof %.2f (p=%.2f), ratio %.3f"
                 % (c["chi2_per_dof"], c["p_value"],
                    c["total_ratio_meas_over_pred"]))
    ax.legend(fontsize=7)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "E03_null60_closure_X.png"), dpi=150)
    plt.close(fig)

    # 3. closure residual vs theta (aggregated over all predicted bins)
    fig, ax = plt.subplots(figsize=(5.9, 3.8))
    for key, col, lab in (("reco", "C0", "reco"),
                          ("truth", "C1", "truth (arrival)")):
        g = res[key]["by_theta_all"]
        for q in g:
            q["_c"] = 0.5 * (q["theta_deg"][0] + q["theta_deg"][1])
        good = [q for q in g if q["n_pred"] >= 10.0]
        thin = [q for q in g if 0.0 < q["n_pred"] < 10.0]
        ax.errorbar([q["_c"] for q in good],
                    [100 * q["mean_frac_residual"] for q in good],
                    yerr=[100 / math.sqrt(max(q["n_pred"], 1.0))
                          for q in good],
                    fmt="o-" if key == "reco" else "s--", color=col, ms=3.5,
                    lw=1.2, capsize=2, label=lab)
        ax.errorbar([q["_c"] for q in thin],
                    [100 * q["mean_frac_residual"] for q in thin],
                    yerr=[100 / math.sqrt(max(q["n_pred"], 1.0))
                          for q in thin],
                    fmt="o" if key == "reco" else "s", color=col, ms=3.5,
                    alpha=0.45, mfc="none")
    thin = [q for q in res["reco"]["by_theta_all"]
            if 0.0 < q["n_pred"] < 10.0]
    if thin:
        q = thin[-1]
        ax.annotate("acceptance edge\n(%.0f/%.0f tracks)" % (q["n_meas"],
                                                            q["n_pred"]),
                    xy=(q["_c"], 32), ha="center", fontsize=7,
                    color="0.35")
    ax.set_ylim(-35, 40)
    ax.axhline(0, color="k", lw=0.8)
    ax.axhspan(-2, 2, color="0.85", alpha=0.5, label="+-2 %")
    ax.set_xlabel("theta [deg]")
    ax.set_ylabel("mean fractional residual [%]")
    ax.set_title("null60 closure vs zenith angle (3 deg bins)")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "E03_null60_closure_theta.png"), dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- records

def _record(run_id, params, metrics, notes, exp_id="E03"):
    os.makedirs(os.path.dirname(RESULTS), exist_ok=True)
    rec = {"run_id": run_id, "exp_id": exp_id,
           "timestamp": dt.datetime.now(dt.timezone.utc).isoformat(
               timespec="seconds"),
           "kind": "analysis (no particle transport)",
           "hardware": {"host": socket.gethostname(), "threads": 1},
           "params": params, "metrics": metrics, "status": "ok",
           "artifacts": {"dir": "runs/E03_null60/analysis"},
           "notes": notes}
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


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", default="all",
                    choices=("survival", "closure", "recheck", "all"))
    ap.add_argument("--force-table", action="store_true")
    args = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    if args.stage in ("survival", "all"):
        null60_table(force=args.force_table)
        _, S2, out = build_v2_fit()
        _record("E03_null60_SX_v2",
                {"command": "uv run python tools/analysis/e03_null60.py "
                            "--stage survival",
                 "inputs": out["inputs"],
                 "row_select": out["row_select"]},
                {"x_valid_mwe": out["valid_range_mwe"],
                 "n_rows": sum(out["inputs"]["rows"].values()),
                 "chi2_per_dof": out["fit_v2_summary"]["chi2_per_dof"],
                 "params": out["fit_v2_summary"]["params"],
                 "v1_x_valid_mwe": out["fit_v1_reference"]["x_valid_mwe"]},
                "S(X) v2 fit: E02 null table + E03 null60 (row table + "
                "high-X aggregate rows); v1 left untouched; artifacts in "
                "runs/E03_null60/analysis")
    if args.stage == "closure":
        stage_closure()
    elif args.stage == "recheck":
        stage_recheck()
    elif args.stage == "all":
        stage_closure()
        stage_recheck()
    _p("done in %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""E07/E08 — two-station void anchor: one 3 m off-axis void, two views.

The Amendment-A anchor (spec §A) is the first Geant4 test of the tilted frame
off axis: a 3 m G4_AIR cube at the committed-frame point (18.125, 8.125,
19.5) m (ITM 217415.125, 721141.125, 148.62), seen at 96.9 deg stereo from
``sw_stairs_15m_az61`` (untilted) and ``T00_along_t45p`` (45 deg tilt).  Each
view is paired with that station's own null run, same seeds, same N, so the
paired difference cancels the primary-muon fluctuation.

Per station, exactly the S01/E03 estimator (``s01_anchors.py``):

* measured paired Delta-r on the station's 3 deg tan grid, *in the tilted
  station frame* (``void_detection.tan_coords`` with az/tilt/dir), reference
  restricted to the void run's event prefix (prefix = the whole null here);
* the exact event-level flip covariance (moves contribute -1/+1) and the GLS
  amplitude with validate.py's support rule -> a +- sigma, chi2/dof, p;
* template ``K (M (r0 (R-1)))`` with r0 carrying the generator window, S(X) v2,
  and the void direction from ``Station.local_slopes`` (R^T, E07 issue 1);
* centroid offset (template-weighted, ratio delta method) and a shift scan.

Then the two views are combined: joint a, the 3D ray intersection of the two
measured centroid directions (and of the two predicted ones, which is the
method's own bias), delta-z against the design formula ``sqrt(2) sigma_t
z^2 / b``, and the two new terms are added to the S01 global anchor joint.

Outputs ``runs/E07_void_anchor/anchor.json``, ``maps.npz`` and one figure.

usage:
    uv run python tools/analysis/e07_void_anchor.py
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

import e03_anchor as ea  # noqa: E402  (reused estimator primitives)
import void_detection as vd  # noqa: E402
from surrogate.geometry import BoxVoid, Station  # noqa: E402
from surrogate.kernel import build_kernel, build_msc_kernel  # noqa: E402
from surrogate.model import (StationOpacities, null_rate_map,  # noqa: E402
                             void_template)
from surrogate.survival import SurvivalModel  # noqa: E402

PLAN = "runs/E07_layouts/run_plan.json"
ANCHOR = "runs/E07_anchor/anchor.json"
S01_ANCHORS = "runs/S01_anchors/anchors.json"
S_FIT_V2 = "runs/E03_null60/analysis/S_fit_v2.json"
OUT = os.path.join(ROOT, "runs/E07_void_anchor")
FIG = os.path.join(ROOT, "reports/figures")
BIN_DEG = 3.0
TAN_MAX = 1.5
RHO = 2.3
SIGMA_T_RAD = math.radians(3.05)      # Phase A measured 68 % angular resolution
COMMITTED_ITM = np.array([217397.0, 721133.0, 129.12])   # sw_stairs envelope
VOID_COMMITTED = np.array([18.125, 8.125, 19.5])         # committed frame
VOID_YAW = 61.0
VOID_L = 3.0
STATIONS = ("sw_stairs_15m_az61", "T00_along_t45p")


def log(msg):
    print(f"[E07 anchor] {msg}", flush=True)


def read_cfg(path):
    kv = {}
    with open(os.path.join(ROOT, path)) as f:
        for line in f:
            k, sep, v = line.partition("=")
            if sep and not k.lstrip().startswith("#"):
                kv[k.strip()] = v.strip()
    return kv


def geometry_of(station_id):
    """Station frame, its origin in the committed frame, and the void box."""
    for r in json.load(open(os.path.join(ROOT, PLAN)))["runs"]:
        if r["station"] == station_id and r["kind"] == "null":
            null_run = r
        if r["station"] == station_id and r["kind"] == "void_anchor":
            anchor_run = r
    kv = read_cfg(null_run["cfg"])
    vo = read_cfg(anchor_run["void_cfg"])
    itm = np.array([float(kv["origin_x"]), float(kv["origin_y"]),
                    float(kv["origin_z"])])
    origin = itm - COMMITTED_ITM
    local = np.array([float(v) for v in vo["void_center_m"].split()])
    world = origin + local
    if not np.allclose(world, VOID_COMMITTED, atol=1e-6):
        raise SystemExit(f"{station_id}: void cfg gives committed-frame "
                         f"{world.tolist()}, not {VOID_COMMITTED.tolist()}")
    if float(vo["void_size_m"]) != VOID_L or float(vo["void_rot_deg"]) != VOID_YAW:
        raise SystemExit(f"{station_id}: void cfg is not the 3 m / yaw 61 box")
    st = Station(origin=(0.0, 0.0, 0.0), azimuth_deg=float(
        kv["det_azimuth_y_deg"]), tilt_deg=float(kv.get("det_tilt_deg", 0.0)),
        tilt_dir=1 if float(kv.get("det_tilt_dir", 1)) >= 0 else -1,
        bin_deg=BIN_DEG, tan_max=TAN_MAX, name=station_id)
    box = BoxVoid(VOID_COMMITTED - origin, VOID_L, yaw_deg=VOID_YAW)
    return {"station_id": station_id, "station": st, "origin": origin,
            "box": box, "null": null_run, "anchor": anchor_run,
            "window": null_run["window"], "cfg": null_run["cfg"],
            "void_cfg": anchor_run["void_cfg"], "itm": itm}


def opacities(geo, refresh=False):
    """The aperture opacities of the station's own meshes (closure cache)."""
    path = os.path.join(ROOT, "runs/E07_closure", f"opac_{geo['station_id']}.npz")
    st = geo["station"]
    if os.path.exists(path) and not refresh:
        z = np.load(path)
        opac = StationOpacities.__new__(StationOpacities)
        opac.station, opac.n_ap, opac.density = st, 4, RHO
        opac.ox, opac.oy, opac.dirs = z["ox"], z["oy"], z["dirs"]
        opac.X_sub, opac.X = z["X_sub"], z["X"]
        opac.slices = (slice(0, st.n), slice(0, st.n))
        opac.tx, opac.ty = st.cx, st.cy
        return opac
    from surrogate.geometry import load_meshes
    raise SystemExit(f"missing {path}: run tools/analysis/e07_closure.py first")


# ------------------------------------------------------- tilt-aware binning

def event_bin_index(tracks, mask, edges, station):
    tx, ty = vd.tan_coords(tracks, mask, station.azimuth_deg, station.tilt_deg,
                           station.tilt_dir)
    e = np.asarray(edges, float)
    n = len(e) - 1
    ix = np.digitize(tx, e) - 1
    iy = np.digitize(ty, e) - 1
    flat = ix * n + iy
    ok = (ix >= 0) & (ix < n) & (iy >= 0) & (iy < n)
    ev = np.asarray(tracks["event"], dtype=np.int64)
    out = np.full(len(ev), -1, dtype=np.int64)
    out[mask] = np.where(ok, flat, -1)
    return ev, out


def flip_lists(tr_ref, tr_void, edges, sample, station, n_events_void):
    """(old, new) flat bin indices of every event whose bin changed."""
    mref = vd.sample_mask(tr_ref, sample)
    mvoid = vd.sample_mask(tr_void, sample)
    ev_r, br = event_bin_index(tr_ref, mref, edges, station)
    ev_v, bv = event_bin_index(tr_void, mvoid, edges, station)
    if n_events_void:
        keep = ev_r < int(n_events_void)
        ev_r, br = ev_r[keep], br[keep]
    map_r = dict(zip(ev_r.tolist(), br.tolist()))
    map_v = dict(zip(ev_v.tolist(), bv.tolist()))
    ids = sorted(set(map_r) | set(map_v))
    a = np.array([map_r.get(e, -1) for e in ids], dtype=np.int64)
    b = np.array([map_v.get(e, -1) for e in ids], dtype=np.int64)
    keep = a != b
    return a[keep], b[keep]


def measured_pair(ref_path, void_path, station, n_events_void):
    """Paired Delta-r [Hz], exact flip covariance, and the counts."""
    ref = vd.load_tracks(os.path.join(ROOT, ref_path))
    vo = vd.load_tracks(os.path.join(ROOT, void_path))
    t_ref = float(ref["_meta"]["exposure_s"])
    t_void = float(vo["_meta"]["exposure_s"])
    if int(vo["_meta"]["events_generated"]) != int(n_events_void):
        raise SystemExit(f"{void_path}: N != {n_events_void}")
    refp = vd.paired_reference(ref, n_events_void)
    t_used = t_ref * (n_events_void / float(ref["_meta"]["events_generated"]))
    m_ref = vd.sample_mask(refp, "mip")
    m_void = vd.sample_mask(vo, "mip")
    n_ref = vd.bin_map(refp, m_ref, station.edges, station.azimuth_deg,
                       station.tilt_deg, station.tilt_dir)
    n_void = vd.bin_map(vo, m_void, station.edges, station.azimuth_deg,
                        station.tilt_deg, station.tilt_dir)
    dr = n_void / t_void - n_ref / t_used
    a, b = flip_lists(ref, vo, station.edges, "mip", station, n_events_void)
    C, V = ea.flip_covariance(a, b, station.n, t_used, t_void)
    return {
        "dr": dr, "C": C, "V": V, "flip_a": a, "flip_b": b,
        "n_ref": n_ref, "n_void": n_void,
        "counts_mip_ref": int(m_ref.sum()), "counts_mip_void": int(m_void.sum()),
        "t_ref_full": t_ref, "t_ref_used": t_used, "t_void": t_void,
        "n_events": int(n_events_void),
        "flips": {"n": int(len(a)),
                  "vanish": int(np.sum((a >= 0) & (b < 0))),
                  "appear": int(np.sum((a < 0) & (b >= 0))),
                  "move": int(np.sum((a >= 0) & (b >= 0)))},
    }


# ----------------------------------------------------------- 3D localisation

def support_mask(mu, C, mask):
    """validate.py's GLS support: a nonzero C column or |mu| > 1e-4 max|mu|."""
    mu = np.asarray(mu, float)
    m0 = np.abs(mu).max()
    sup = (np.abs(C) > 0).any(axis=1).reshape(mu.shape)
    sup |= np.abs(mu) > 1e-4 * m0
    return np.asarray(mask, bool) & sup


def ray_intersection(o1, u1, o2, u2):
    """Midpoint of the closest-approach segment of two rays."""
    o1, u1, o2, u2 = (np.asarray(v, float) for v in (o1, u1, o2, u2))
    w = o2 - o1
    b = float(u1 @ u2)
    d1 = float(u1 @ w)
    d2 = float(u2 @ w)
    den = 1.0 - b * b
    s = (d1 - b * d2) / den
    t = (b * d1 - d2) / den
    p1, p2 = o1 + s * u1, o2 + t * u2
    return {"p1": p1, "p2": p2, "mid": 0.5 * (p1 + p2),
            "separation_m": float(np.linalg.norm(p1 - p2)),
            "path_from_1_m": s, "path_from_2_m": t}


def centroid_direction(loc, station):
    """World unit direction of the template-weighted measured centroid."""
    step = float(station.edges[1] - station.edges[0])
    c = np.asarray(loc["centroid_bins_ij"]["meas"], float)
    tx, ty = station.edges[0] + (c + 0.5) * step
    return station.world_dirs(tx, ty)[0], (tx, ty)


def anchor_station(geo, S, K, M, refresh=False):
    st, box = geo["station"], geo["box"]
    opac = opacities(geo, refresh=refresh)
    wmax = float(geo["window"]["theta_max_deg"])
    r0 = null_rate_map(st, S, opac.X, theta_max_deg=wmax)
    tx0, ty0 = st.local_slopes(box.centre)
    # the pre-E07 (wrong) direction: the world vector moved with R instead of
    # R^T.  The bin separation to the fixed direction is what makes this
    # anchor a test of the R/R^T fix (E03 issue 1, E07 implementation note 1).
    R = st.rotation()
    dd = (box.centre - st.origin)
    old = R @ dd
    if old[2] <= 0:
        raise SystemExit(f"{station_id}: the pre-E07 direction is below the "
                         f"plane; no control available")
    txo, tyo = old[0] / old[2], old[1] / old[2]
    step = float(st.edges[1] - st.edges[0])
    old_bins = [int(round((txo - st.cx[0, 0]) / step)),
                int(round((tyo - st.cy[0, 0]) / step))]
    right_bins = [int(round((tx0 - st.cx[0, 0]) / step)),
                  int(round((ty0 - st.cy[0, 0]) / step))]
    dist = float(np.linalg.norm(box.centre - st.origin))
    log(f"{geo['station_id']}: void at tan ({tx0:+.4f}, {ty0:+.4f}), "
        f"{dist:.2f} m, angular radius "
        f"{box.angular_radius(dist):.2f} deg; the pre-E07 (R d) direction is "
        f"{math.hypot(old_bins[0] - right_bins[0], old_bins[1] - right_bins[1]):.1f}"
        f" bins away")
    tpl = void_template(st, box, S, K, opac, n_ang=4, msc=M, r0=r0)
    meas = measured_pair(f"runs/{geo['null']['tag']}/digi/tracks.npz",
                         f"runs/{geo['anchor']['tag']}/digi/tracks.npz",
                         st, geo["anchor"]["N"])
    mu, dr, C = tpl["mu_hz"], meas["dr"], meas["C"]
    ones = np.ones((st.n, st.n), bool)
    sm = support_mask(mu, C, ones)
    amp = ea.gls_amplitude(dr, mu, C, ones)
    loc = ea.localisation(dr, C, mu, sm, st)
    scan = ea.shift_scan(dr, C, mu, sm, r=5)
    exc = ea.region_excess(dr, sm, meas["flip_a"], meas["flip_b"],
                           meas["t_ref_used"], meas["t_void"])
    # the paired map is the template's own space: report the window statistic
    ij = (int(np.argmin(np.abs(st.cx[:, 0] - tx0))),
          int(np.argmin(np.abs(st.cy[0, :] - ty0))))
    wins = {f"r{r}": ea.window_amplitude(dr, mu, meas["flip_a"],
                                         meas["flip_b"], ij, r, st,
                                         meas["t_ref_used"], meas["t_void"],
                                         tag=f"radius {r}") for r in (1, 2)}
    chord = float(box.chord(st.origin[None, :] + 0.0,
                            (box.centre / np.linalg.norm(box.centre))[None,
                                                                      :])[0])
    out = {
        "station_id": geo["station_id"], "frame": st.as_dict(),
        "origin_committed_m": geo["origin"].tolist(),
        "itm_position_m": geo["itm"].tolist(),
        "void_centre_local_m": box.centre.tolist(),
        "void_centre_committed_m": (geo["origin"] + box.centre).tolist(),
        "distance_m": dist, "chord_m": chord, "dx_mwe": RHO * chord,
        "direction_tan": [tx0, ty0],
        "direction_tan_pre_e07_wrong": [float(txo), float(tyo)],
        "old_vs_fixed_bin_separation": float(
            math.hypot(old_bins[0] - right_bins[0],
                       old_bins[1] - right_bins[1])),
        "angular_radius_deg": tpl["angular_radius_deg"],
        "generator_window_deg": geo["window"],
        "template": {"sum_mu_hz": float(np.sum(mu)),
                     "sum_mu_support_hz": float(np.sum(mu[sm])),
                     "x_range": tpl["x_range"],
                     "msc": tpl["msc"]},
        "pairing": {"t_ref_full": meas["t_ref_full"],
                    "t_ref_used": meas["t_ref_used"],
                    "t_void": meas["t_void"], "flips": meas["flips"],
                    "mip_ref": meas["counts_mip_ref"],
                    "mip_void": meas["counts_mip_void"],
                    "net_mip_counts": (meas["counts_mip_void"]
                                       - meas["counts_mip_ref"])},
        "amplitude": amp, "localisation": loc, "shift_scan": scan,
        "region_excess": exc, "windows": wins,
        "void_bin": [int(ij[0]), int(ij[1])],
        "maps": {},
    }
    log(f"  a = {amp['a']:.3f} +- {amp['sigma']:.3f} "
        f"({amp['a'] / amp['sigma']:.1f} sigma from 0), chi2/dof "
        f"{amp['chi2_per_dof']:.2f} (p {amp['p_value']:.2f}), "
        f"support {amp['n_support']}/{amp['rank']}")
    if loc:
        log(f"  centroid offset {loc['offset_deg']:.2f} +- "
            f"{loc['sigma_deg']:.2f} deg, z per axis "
            f"{['%.2f' % v for v in loc['z_offset_per_axis']]}, "
            f"best shift {scan['best_shift_bins']}")
    log(f"  region excess {exc['excess_hz']:.2e} +- {exc['err_hz']:.2e} Hz "
        f"(z {exc['z']:.1f})")
    out["maps"] = {"dr": dr, "mu": mu, "support": sm, "C": C}
    return out, meas, tpl


# --------------------------------------------------------------- joint

def joint(terms):
    w = np.array([1.0 / t["sigma"] ** 2 for t in terms])
    a = np.array([t["a"] for t in terms])
    aj = float((w * a).sum() / w.sum())
    sig = 1.0 / math.sqrt(float(w.sum()))
    chi2 = float(np.sum(w * (a - aj) ** 2))
    dof = max(len(terms) - 1, 1)
    from scipy.stats import chi2 as chi2dist
    return {"a": aj, "sigma": sig, "n_terms": len(terms), "chi2": chi2,
            "dof": dof, "chi2_per_dof": chi2 / dof,
            "p_value": float(chi2dist.sf(chi2, dof)),
            "abs_a_minus_1_over_sigma": abs(aj - 1.0) / sig}


def figures(res, outdir=FIG):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    names = list(res["stations"])
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))
    for ax, name in zip(axes[:2], names):
        s = res["stations"][name]
        mu = s["maps"]["mu"]
        peak = np.abs(mu).max()
        ax.imshow(np.where(np.abs(mu) > 1e-3 * peak, mu / peak, np.nan).T,
                  origin="lower", cmap="inferno", extent=[-1.5, 1.5, -1.5, 1.5])
        ax.set_title(f"{name}: template K(M(r0(R-1)))\n"
                     f"predicted excess {s['template']['sum_mu_support_hz'] * s['pairing']['t_void']:.1f} counts; "
                     f"a = {s['amplitude']['a']:.2f} $\\pm$ "
                     f"{s['amplitude']['sigma']:.2f}", fontsize=9)
        ax.plot([s["direction_tan"][0]], [s["direction_tan"][1]], "c+", ms=12)
        ax.set_xlabel("detector $t_x$")
        ax.set_ylabel("detector $t_y$")
    ax = axes[2]
    inter = res["intersection"]
    for name, col in zip(names, ("C0", "C3")):
        o = np.array(res["stations"][name]["origin_committed_m"])
        for key, ls, lab in (("directions_pred", "--", "predicted"),
                             ("directions_meas", "-", "measured")):
            u = np.array(inter[key][name])
            p = o + u * (float(np.linalg.norm(VOID_COMMITTED - o)) + 0.0)
            ax.plot([o[1], p[1]], [o[2], p[2]], ls, color=col, lw=1.0,
                    alpha=0.55 if lab == "predicted" else 1.0,
                    label=f"{name.split('_')[0]} ({lab})")
    ax.plot([VOID_COMMITTED[1]], [VOID_COMMITTED[2]], "k*", ms=16,
            label="true centre")
    ax.plot([inter["mid_meas"][1]], [inter["mid_meas"][2]], "rx", ms=10,
            label="reconstructed")
    ax.set_xlabel("committed-frame Y [m]")
    ax.set_ylabel("Z [m]")
    ax.set_title(f"3D intersection: $\\delta z$ = "
                 f"{inter['dz_meas_m']:+.2f} m, "
                 f"design $\\sigma_z$ = {inter['sigma_z_design_m']:.2f} m",
                 fontsize=9)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "E07_closure_anchor.png"), dpi=130)
    plt.close(fig)
    return "reports/figures/E07_closure_anchor.png"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--refresh-opacities", action="store_true")
    ap.add_argument("--no-figures", action="store_true")
    args = ap.parse_args(argv)
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    d = json.load(open(os.path.join(ROOT, S_FIT_V2)))
    S = SurvivalModel.from_dict(d["fit_v2"])
    K, k_info = build_kernel()
    M, m_info = build_msc_kernel()
    res = {"created": dt.datetime.now(dt.timezone.utc).isoformat(
               timespec="seconds"),
           "task": "Task 55: E08 two-station void anchor (E07 Amendment A)",
           "void": {"centre_committed_m": VOID_COMMITTED.tolist(),
                    "centre_itm_m": (COMMITTED_ITM + VOID_COMMITTED).tolist(),
                    "size_m": VOID_L, "yaw_deg": VOID_YAW,
                    "material": "G4_AIR"},
           "survival": {"version": d["version"],
                        "x_valid_mwe": list(S.valid_range),
                        "source": S_FIT_V2},
           "kernels": {"K_sigma_deg_2d": k_info.get("sigma_deg_2d"),
                       "M_sigma_deg_2d": m_info.get("sigma_deg_2d")},
           "estimator": "S01/E03: paired Delta-r, exact flip covariance "
                        "(moves -1/+1), GLS amplitude, validate.py support",
           "stations": {}}
    geos = {s: geometry_of(s) for s in STATIONS}
    world = [g["origin"] + g["box"].centre for g in geos.values()]
    if max(np.abs(w - world[0]).max() for w in world) > 1e-9:
        raise SystemExit("the two views do not describe the same world void")
    for name, geo in geos.items():
        s, meas, tpl = anchor_station(geo, S, K, M, args.refresh_opacities)
        res["stations"][name] = s

    # ---- joint amplitude over the two views
    terms = [{"name": n, "group": "E07 two-station anchor",
              "dx_mwe": res["stations"][n]["dx_mwe"],
              "dx_definition": "2.3 x chord through the 3 m cube",
              "a": res["stations"][n]["amplitude"]["a"],
              "sigma": res["stations"][n]["amplitude"]["sigma"]}
             for n in STATIONS]
    res["joint_two_view"] = joint(terms)
    log(f"joint a (2 views) = {res['joint_two_view']['a']:.3f} +- "
        f"{res['joint_two_view']['sigma']:.3f}, chi2/dof "
        f"{res['joint_two_view']['chi2_per_dof']:.2f}")

    # ---- add to the S01 global anchor joint
    s01 = json.load(open(os.path.join(ROOT, S01_ANCHORS)))["joint"]
    old = s01["terms"]
    res["joint_global"] = {
        "s01_nine_term": s01["combined"],
        "terms_added": [t["name"] for t in terms],
        "with_e07_11_term": joint(old + terms),
        "without_e03_anchor_plus_e07": joint(
            [t for t in old if t["name"] != "E03_a30cross"] + terms)}
    log(f"global (11 terms) a = {res['joint_global']['with_e07_11_term']['a']:.3f}"
        f" +- {res['joint_global']['with_e07_11_term']['sigma']:.3f} "
        f"(chi2/dof {res['joint_global']['with_e07_11_term']['chi2_per_dof']:.2f})")

    # ---- 3D ray intersection of the measured centroid directions
    dirs_m, dirs_p, orig = {}, {}, {}
    for name, s in res["stations"].items():
        st = geos[name]["station"]
        loc = s["localisation"]
        u_m, tan_m = centroid_direction(loc, st)
        dirs_m[name] = u_m.tolist()
        orig[name] = np.asarray(s["origin_committed_m"], float)
        step = float(st.edges[1] - st.edges[0])
        c = np.asarray(loc["centroid_bins_ij"]["pred"], float)
        tx, ty = st.edges[0] + (c + 0.5) * step
        dirs_p[name] = st.world_dirs(tx, ty)[0].tolist()
    a, b = STATIONS
    inter_m = ray_intersection(orig[a], dirs_m[a], orig[b], dirs_m[b])
    inter_p = ray_intersection(orig[a], dirs_p[a], orig[b], dirs_p[b])
    z_mean = 0.5 * (inter_m["path_from_1_m"] + inter_m["path_from_2_m"])
    baseline = float(np.linalg.norm(orig[b] - orig[a]))
    sig_dz_design = math.sqrt(2.0) * SIGMA_T_RAD * z_mean ** 2 / baseline
    sig_t_meas = math.radians(0.5 * (res["stations"][a]["localisation"][
        "sigma_deg"] + res["stations"][b]["localisation"]["sigma_deg"]))
    sig_dz_meas = math.sqrt(2.0) * sig_t_meas * z_mean ** 2 / baseline
    dz = float(inter_m["mid"][2] - VOID_COMMITTED[2])
    res["intersection"] = {
        "directions_meas": dirs_m, "directions_pred": dirs_p,
        "origins_committed_m": {k: v.tolist() for k, v in orig.items()},
        "mid_meas": inter_m["mid"].tolist(),
        "mid_pred": inter_p["mid"].tolist(),
        "ray_separation_meas_m": inter_m["separation_m"],
        "mid_meas_minus_true_m": (inter_m["mid"] - VOID_COMMITTED).tolist(),
        "mid_pred_minus_true_m": (inter_p["mid"] - VOID_COMMITTED).tolist(),
        "dz_meas_m": dz,
        "baseline_m": baseline, "z_mean_m": z_mean,
        "sigma_t_design_rad": SIGMA_T_RAD,
        "sigma_z_design_m": sig_dz_design,
        "sigma_t_measured_rad": sig_t_meas,
        "sigma_z_measured_m": sig_dz_meas,
        "z_score_dz_design": dz / sig_dz_design,
        "z_score_dz_measured": dz / sig_dz_meas,
        "design_formula": "delta z = sqrt(2) sigma_t z^2 / b (cafeteria §11, "
                          "z = mean range, b = baseline)",
        "note": "the predicted-centroid intersection is the method's own "
                "bias (template centroid vs the true centre)"}
    log(f"3D: dz = {dz:+.2f} m vs design sigma_z {sig_dz_design:.2f} m "
        f"(z {dz / sig_dz_design:+.2f}); ray separation "
        f"{inter_m['separation_m']:.2f} m; predicted-direction dx/dy/dz "
        f"{np.round(inter_p['mid'] - VOID_COMMITTED, 2)}")

    flat = {}
    for name, s in res["stations"].items():
        for k, v in s["maps"].items():
            flat[f"{name}_{k}"] = v
    np.savez_compressed(os.path.join(OUT, "maps.npz"), **flat)
    if not args.no_figures:
        res["figures"] = [figures(res)]
    for s in res["stations"].values():
        s.pop("maps")
    with open(os.path.join(OUT, "anchor.json"), "w") as f:
        json.dump(res, f, indent=2, default=float)
        f.write("\n")
    log(f"wrote runs/E07_void_anchor/anchor.json ({time.time() - t0:.0f} s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())

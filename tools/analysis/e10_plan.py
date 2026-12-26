#!/usr/bin/env python3
"""E10 Stage 0 — per-station generator windows, run planner, run records.

Spec: experiments/specs/E10_multistation_void_size.md.  No Geant4 is run here.

* Window: the generator's existing theta/phi box (``--window-theta`` /
  ``--window-phi``, site frame, phi from north towards east) is the bounding
  box of a cone around the station -> void direction.  Its extent is derived
  from the *footprint* of the L = ``window_size_m`` cube (surface points seen
  from the station) plus ``margin_deg`` of angular margin, and then
  verified independently by sampling (:func:`verify_window`).
* Phi_window [cm^-2 s^-1] is the windowed flux integral used for the exposure
  (N / (Phi * A_disk)); this module ports the generator's integral exactly
  (360 theta cells x 400 log-E cells, midpoint rule) so that plans can state
  it before a run; the run's own ``rock.root.meta.json`` is authoritative.
* The disk radius is configuration (``configs/e10/e10.json``), never a
  literal; analysis reads it back from the run meta (``disk_radius.py``).
* Driver interface (``scripts/run_e10.sh``): ``--emit-env`` prints shell-quoted
  ``KEY=VALUE`` lines (no tab/space-separated field parsing — the E07 record
  bug), ``--prepare`` writes the run dir, ``--record`` appends the checked
  record to ``experiments/results.jsonl``.

usage:
    uv run python tools/analysis/e10_plan.py --stage stage1            # plan
    uv run python tools/analysis/e10_plan.py --stage stage2 --check-windows
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import math
import os
import shlex
import socket
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)

from disk_radius import area_cm2, read_run_meta  # noqa: E402

CONFIG = os.path.join(ROOT, "configs/e10/e10.json")
RESULTS = os.path.join(ROOT, "experiments/results.jsonl")
REQUIRED = ("run_id", "exp_id", "timestamp", "hardware", "params", "metrics",
            "duration_sec", "status", "notes")
THETA_REF_MAX_DEG = 60.0          # E03_null60 window (flux reference)


# ------------------------------------------------------------------ config
def load_config(path: str = CONFIG) -> dict:
    with open(path) as f:
        return json.load(f)


def read_cfg_kv(path: str) -> dict:
    kv = {}
    with open(path if os.path.isabs(path) else os.path.join(ROOT, path)) as f:
        for line in f:
            k, sep, v = line.partition("=")
            if sep and not k.lstrip().startswith("#"):
                kv[k.strip()] = v.split("#")[0].strip()
    return kv


def station_origin_itm(cfg_path: str) -> np.ndarray:
    kv = read_cfg_kv(cfg_path)
    return np.array([float(kv["origin_x"]), float(kv["origin_y"]),
                     float(kv["origin_z"])])


# -------------------------------------------------------------------- flux
def _intensity(e, c):
    """Port of MuonFlux::Intensity (Guan 2015 modified Gaisser)."""
    p1, p2, p3, p4, p5 = 0.102573, -0.068287, 0.958633, 0.0407253, 0.817285
    c = np.maximum(c, 1e-6)
    cs = np.sqrt((c * c + p1 * p1 + p2 * c ** p3 + p4 * c ** p5)
                 / (1. + p1 * p1 + p2 + p4))
    a = e * (1. + 3.64 / (e * cs ** 1.29))
    return 0.14 * a ** -2.7 * (1. / (1. + 1.1 * e * cs / 115.)
                               + 0.054 / (1. + 1.1 * e * cs / 850.))


def flux_integral(theta_min_deg, theta_max_deg, phi_min_deg=0.0,
                  phi_max_deg=360.0, emin=7.4499, emax=10000.0,
                  n_t=360, n_e=400) -> float:
    """Windowed flux integral Phi [cm^-2 s^-1], as MuonFlux::Build computes it."""
    t = np.radians(np.linspace(theta_min_deg, theta_max_deg, n_t + 1))
    le = np.linspace(math.log(emin), math.log(emax), n_e + 1)
    e = np.exp(le)
    d_omega = np.radians(phi_max_deg - phi_min_deg) * (np.cos(t[:-1]) - np.cos(t[1:]))
    tm = 0.5 * (t[:-1] + t[1:])
    em = np.sqrt(e[:-1] * e[1:])
    inten = _intensity(em[None, :], np.cos(tm)[:, None])
    return float(np.sum(inten * (e[1:] - e[:-1])[None, :] * d_omega[:, None]))


# ---------------------------------------------------------------- geometry
def cube_surface_points(centre, size_m, yaw_deg, n=9) -> np.ndarray:
    """Surface points of a yawed cube (faces on an n x n grid, incl. edges)."""
    g = np.linspace(-0.5, 0.5, n) * size_m
    a, b = np.meshgrid(g, g)
    a, b = a.ravel(), b.ravel()
    h = 0.5 * size_m
    faces = []
    for s in (-h, h):
        faces += [np.c_[np.full_like(a, s), a, b], np.c_[a, np.full_like(a, s), b],
                  np.c_[a, b, np.full_like(a, s)]]
    p = np.vstack(faces)
    t = math.radians(yaw_deg)
    rot = np.array([[math.cos(t), -math.sin(t), 0.],
                    [math.sin(t), math.cos(t), 0.], [0., 0., 1.]])
    return np.asarray(centre, float) + p @ rot.T


def footprint_points(centre_local, size_m, yaw_deg) -> np.ndarray:
    """Union over yaw +/- (the box-orientation sign convention cannot matter)."""
    return np.vstack([cube_surface_points(centre_local, size_m, yaw_deg),
                      cube_surface_points(centre_local, size_m, -yaw_deg)])


def to_theta_phi(vecs) -> tuple[np.ndarray, np.ndarray]:
    """Sky direction (towards the void) -> theta [deg], phi [deg, N->E]."""
    v = np.asarray(vecs, float)
    v = v / np.linalg.norm(v, axis=-1, keepdims=True)
    theta = np.degrees(np.arccos(np.clip(v[..., 2], -1, 1)))
    phi = np.degrees(np.arctan2(v[..., 0], v[..., 1])) % 360.0
    return theta, phi


def _wrap180(x):
    return (np.asarray(x, float) + 180.0) % 360.0 - 180.0


def _down(x: float) -> float:
    return float(math.floor(float(x) * 1e4) / 1e4)


def _up(x: float) -> float:
    return float(math.ceil(float(x) * 1e4) / 1e4)


def box_window(centre_local, size_m, yaw_deg, margin_deg) -> dict:
    """theta/phi box containing every direction within ``margin_deg`` of the
    cube footprint seen from the origin (a bounding box of the margin cone)."""
    pts = footprint_points(centre_local, size_m, yaw_deg)
    th, ph = to_theta_phi(pts)
    cth, cph = to_theta_phi(np.asarray(centre_local, float))
    m = margin_deg
    th_lo, th_hi = max(0.0, float(th.min()) - m), min(90.0, float(th.max()) + m)
    full = float(th.min()) <= m + 1e-9     # a margin cap reaches the zenith
    if full:
        p_lo, p_hi = 0.0, 360.0
    else:
        dphi = np.degrees(np.arcsin(np.sin(math.radians(m))
                                    / np.sin(np.radians(th))))
        rel = _wrap180(ph - cph)
        lo = float((rel - dphi).min())
        hi = float((rel + dphi).max())
        if hi - lo >= 360.0:
            p_lo, p_hi = 0.0, 360.0
        else:
            p_lo = (cph + lo) % 360.0
            p_hi = p_lo + (hi - lo)
    # rounded outwards at 1e-4 deg: the printed window is what is verified/run
    return {"theta_min_deg": _down(th_lo), "theta_max_deg": _up(th_hi),
            "phi_min_deg": _down(p_lo) if p_lo > 0 else 0.0,
            "phi_max_deg": _up(p_hi) if not full else 360.0,
            "centre_theta_deg": float(cth), "centre_phi_deg": float(cph),
            "footprint_theta_range_deg": [float(th.min()), float(th.max())],
            "footprint_max_angle_from_centre_deg": float(np.degrees(np.arccos(
                np.clip((pts / np.linalg.norm(pts, axis=1, keepdims=True))
                        @ (np.asarray(centre_local, float)
                           / np.linalg.norm(centre_local)), -1, 1))).max()),
            "margin_deg": float(m)}


def in_window(theta_deg, phi_deg, w) -> np.ndarray:
    th = np.asarray(theta_deg, float)
    ph = np.asarray(phi_deg, float)
    span = w["phi_max_deg"] - w["phi_min_deg"]
    d = (ph - w["phi_min_deg"]) % 360.0
    ok_phi = np.ones_like(th, bool) if span >= 360.0 else d <= span
    return (th >= w["theta_min_deg"]) & (th <= w["theta_max_deg"]) & ok_phi


def verify_window(w, centre_local, size_m, yaw_deg, margin_deg,
                  n_az=180) -> dict:
    """Independent check by sampling: every direction at angular distance
    ``margin_deg`` (and half of it) from every footprint point lies inside the
    window.  Slack = smallest angular distance, on the sky, to the box edge."""
    pts = footprint_points(centre_local, size_m, yaw_deg)
    u = pts / np.linalg.norm(pts, axis=1, keepdims=True)
    # orthonormal basis for each footprint direction
    ref = np.where(np.abs(u[:, 2:3]) < 0.9, np.array([[0., 0., 1.]]),
                   np.array([[1., 0., 0.]]))
    e1 = np.cross(u, ref)
    e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(u, e1)
    outside = 0
    total = 0
    min_slack_th = 1e9
    for frac in (0.5, 1.0):
        ang = math.radians(margin_deg * frac)
        for k in range(n_az):
            a = 2 * math.pi * k / n_az
            v = (np.cos(ang) * u + np.sin(ang)
                 * (np.cos(a) * e1 + np.sin(a) * e2))
            th, ph = to_theta_phi(v)
            ok = in_window(th, ph, w)
            outside += int((~ok).sum())
            total += ok.size
            min_slack_th = min(min_slack_th,
                               float(np.min(np.minimum(th - w["theta_min_deg"],
                                                       w["theta_max_deg"] - th))))
    th, ph = to_theta_phi(pts)
    inside_fp = in_window(th, ph, w)
    return {"n_checked": total, "n_outside": outside,
            "footprint_inside": bool(inside_fp.all()),
            "contains_footprint_plus_margin": bool(outside == 0 and inside_fp.all()),
            "min_theta_slack_deg": min_slack_th}


# ------------------------------------------------------------------- cost
def reference_cost(cfg: dict) -> dict:
    """Measured E03_null60 rates (2.0 m disk) from experiments/results.jsonl."""
    rid = cfg["cost"]["reference_results_run_id"]
    rec = None
    with open(RESULTS) as f:
        for line in f:
            if not line.strip():
                continue
            r = json.loads(line)
            if r.get("run_id") == rid and r.get("status") == "ok":
                rec = r
    if rec is None:
        raise SystemExit(f"cost reference run {rid} not in {RESULTS}")
    n = rec["metrics"]["events_generated"]
    thr = rec["hardware"]["threads_per_run"]
    dur = rec["duration_sec"]
    digi = os.path.join(ROOT, "runs", cfg["cost"]["reference_run"],
                        "digi/tracks.npz")
    digi_b = os.path.getsize(digi) if os.path.exists(digi) else 0
    return {"run": rid, "events": n, "threads": thr, "duration_s": dur,
            "ms_per_event_at_ref_threads": 1000.0 * dur / n,
            "core_ms_per_event": 1000.0 * dur * thr / n,
            "sim_bytes_per_event": rec["metrics"]["output_bytes"] / n,
            "digi_bytes_per_event": digi_b / n}


def wall_hours(n_events, ref, threads, exponent=1.0):
    ms = ref["core_ms_per_event"] / (threads ** exponent)
    return n_events * ms / 1000.0 / 3600.0


# ------------------------------------------------------------------- plan
def station_geometry(cfg, sid, win_cache=None) -> dict:
    """Station origin, void in the station frame, window (world + detector)."""
    scfg = cfg["stations"][sid]
    origin = station_origin_itm(scfg)
    vc = np.array(cfg["void"]["centre_itm_m"], float)
    local = vc - origin
    g = cfg["generator"]
    win = box_window(local, cfg["void"]["window_size_m"], cfg["void"]["yaw_deg"],
                     g["margin_deg"])
    ver = verify_window(win, local, cfg["void"]["window_size_m"],
                        cfg["void"]["yaw_deg"], g["margin_deg"])
    kv = read_cfg_kv(scfg)
    az = float(kv["det_azimuth_y_deg"])
    tilt = float(kv.get("det_tilt_deg", 0.0))
    tdir = 1 if float(kv.get("det_tilt_dir", 1)) >= 0 else -1
    sys.path.insert(0, os.path.join(ROOT, "tools"))
    sys.path.insert(0, os.path.join(ROOT, "tools/surrogate"))
    from surrogate.geometry import Station
    st = Station(origin=(0, 0, 0), azimuth_deg=az, tilt_deg=tilt, tilt_dir=tdir,
                 bin_deg=3.0, tan_max=1.5, name=sid)
    tx, ty = st.local_slopes(local)
    fp = footprint_points(local, cfg["void"]["window_size_m"],
                          cfg["void"]["yaw_deg"])
    slopes = np.array([st.local_slopes(p) for p in fp])
    phi_w = flux_integral(win["theta_min_deg"], win["theta_max_deg"],
                          win["phi_min_deg"], win["phi_max_deg"])
    return {
        "station": sid, "cfg": scfg, "origin_itm_m": origin.tolist(),
        "void_local_m": local.tolist(), "dist_m": float(np.linalg.norm(local)),
        "window_world": win, "window_verification": ver,
        "detector_frame": {
            "azimuth_y_deg": az, "tilt_deg": tilt, "tilt_dir": tdir,
            "centre_tan": [float(tx), float(ty)],
            "theta_det_deg": float(math.degrees(math.atan(math.hypot(tx, ty)))),
            "footprint_tan_x": [float(slopes[:, 0].min()), float(slopes[:, 0].max())],
            "footprint_tan_y": [float(slopes[:, 1].min()), float(slopes[:, 1].max())]},
        "phi_window_cm2_s_planned": phi_w,
        "phi_ref60_cm2_s": flux_integral(0, THETA_REF_MAX_DEG),
    }


def seeds_for(cfg, station_index, radius_index, stage="stage1"):
    """Master seeds.  Stage 2 uses a different first seed from Stage 1 so that
    the Stage-2 nulls are never a replica of a Stage-1 run (review r1 m4)."""
    base = int(cfg["seeds"]["base"]) + (0 if stage == "stage1" else 1)
    return [base, 1000 + 100 * station_index + 10 * radius_index + 1]


def resolve_threads(cfg, requested=None, load1=None, ncpu=None) -> int:
    """Threads per run: explicit request > $E10_THREADS > 48 if
    load + 48 <= nproc else 32 (config ``generator.threads_preferred`` /
    ``threads``).  The driver launches several runs; export E10_THREADS once
    so every run of a launch uses the same count."""
    if requested:
        return int(requested)
    env = os.environ.get("E10_THREADS")
    if env:
        return int(env)
    g = cfg["generator"]
    pref = int(g.get("threads_preferred", 48))
    ncpu = ncpu if ncpu is not None else (os.cpu_count() or 1)
    load1 = load1 if load1 is not None else os.getloadavg()[0]
    return pref if load1 + pref <= ncpu else int(g["threads"])


def load_sizing(cfg):
    """Stage-1 sizing artifact (measured paired gain) or None with a warning."""
    rel = cfg["stage2"].get("sizing_artifact")
    path = os.path.join(ROOT, rel) if rel else None
    if not path or not os.path.exists(path):
        print(f"WARNING: Stage-1 sizing artifact {rel!r} missing; falling back "
              f"to the placeholder surrogate sizing", file=sys.stderr)
        return None
    with open(path) as f:
        d = json.load(f)
    need = d["n_events_needed_all_sizes"]
    return {"path": rel, "n": need, "ms_per_event": float(d["ms_per_event"]),
            "ms_threads": int(cfg["stage2"].get("sizing_ms_threads", 32)),
            "g": d.get("g_report_design_counts")}


def build_plan(cfg, stage, n_events=None, disk_override=None,
               design=None, threads=None) -> dict:
    g = cfg["generator"]
    ref = reference_cost(cfg)
    thr = resolve_threads(cfg, threads)
    sizing = load_sizing(cfg) if stage == "stage2" else None
    if sizing:
        ref = dict(ref, measured_source=sizing["path"],
                   ms_per_event_at_ref_threads=sizing["ms_per_event"],
                   threads=sizing["ms_threads"],
                   core_ms_per_event=sizing["ms_per_event"] * sizing["ms_threads"])
    exp_ = float(cfg["cost"]["thread_scaling_exponent"])
    runs = []
    geos = {}

    def geo(sid):
        if sid not in geos:
            geos[sid] = station_geometry(cfg, sid)
        return geos[sid]

    order = cfg["stage2_order"]
    if stage == "stage1":
        s1 = cfg["stage1"]
        sid = s1["station"]
        for spec in s1["runs"]:
            r = float(spec["disk_radius_m"])
            seeds = seeds_for(cfg, order.index(sid), int(spec["seed_group"]))
            kind = "null" if spec["kind"] == "null" else f"L{s1['void_size_m']:g}"
            n = int(n_events if n_events is not None else spec["n_events"])
            runs.append({"station": sid, "kind": kind,
                         "void_size_m": None if kind == "null" else s1["void_size_m"],
                         "disk_radius_m": r, "n_events": n, "seeds": seeds,
                         "tag": f"{kind}_r{r:g}"})
    elif stage == "stage2":
        design = design or (None if sizing else load_design(cfg))
        r = float(disk_override if disk_override is not None
                  else g["disk_radius_m"])
        for si, sid in enumerate(order):
            gg = geo(sid)
            n_by_size = stage2_sizes(cfg, design, gg, sid, n_events, r, sizing)
            seeds = seeds_for(cfg, si, 0, stage)
            n_null = max(n_by_size.values())
            runs.append({"station": sid, "kind": "null", "void_size_m": None,
                         "disk_radius_m": r, "n_events": n_null, "seeds": seeds,
                         "tag": "null"})
            for L in sorted(n_by_size):
                runs.append({"station": sid, "kind": f"L{L:g}",
                             "void_size_m": L, "disk_radius_m": r,
                             "n_events": n_by_size[L], "seeds": seeds,
                             "tag": f"L{L:g}"})
    else:
        raise SystemExit(f"unknown stage {stage}")
    tot_h = tot_gb = tot_gb_meas = 0.0
    for i, run in enumerate(runs):
        gg = geo(run["station"])
        w = gg["window_world"]
        a = area_cm2(run["disk_radius_m"])
        phi = gg["phi_window_cm2_s_planned"]
        run["index"] = i
        run["stage"] = stage
        run["run_dir"] = f"runs/E10_{stage}_{run['station']}_{run['tag']}"
        run["run_id"] = f"E10_{stage}_{run['station']}_{run['tag']}"
        run["window_theta"] = [w["theta_min_deg"], w["theta_max_deg"]]
        run["window_phi"] = [w["phi_min_deg"], w["phi_max_deg"]]
        run["phi_window_cm2_s_planned"] = phi
        run["exposure_s_planned"] = run["n_events"] / (phi * a)
        run["wall_h"] = wall_hours(run["n_events"], ref, thr, exp_)
        run["output_gb_conservative"] = (run["n_events"]
                                         * cfg["cost"]["conservative_bytes_per_event"] / 1e9)
        run["output_gb_measured_null60"] = (
            run["n_events"] * (ref["sim_bytes_per_event"]
                               + ref["digi_bytes_per_event"]) / 1e9)
        tot_h += run["wall_h"]
        tot_gb += run["output_gb_conservative"]
        tot_gb_meas += run["output_gb_measured_null60"]
    return {"stage": stage, "runs": runs, "geometry": geos, "reference_cost": ref,
            "threads": thr, "sizing_artifact": sizing["path"] if sizing else None,
            "totals": {"wall_h": tot_h, "output_gb_conservative": tot_gb,
                       "output_gb_measured_null60": tot_gb_meas,
                       "events": sum(r["n_events"] for r in runs)}}


def load_design(cfg):
    with open(os.path.join(ROOT, cfg["design"])) as f:
        return json.load(f)[cfg["design_key"]]


def stage2_sizes(cfg, design, gg, sid, n_events=None, disk_radius_m=None,
                 sizing=None) -> dict:
    """Placeholder N per size (Stage 1 replaces it) — Amendment A.

    Surrogate excess counts per view (``counts[L]``, live time T_sur) are
    scaled to the simulated live time T_sim = N / (Phi_win * A_disk);
    sigma_a ~ 1/sqrt(excess), so N = (1/sigma_target^2) / counts * T_sur *
    Phi_win * A_disk.  Sizes per station and sigma targets: ``cfg.stage2``.
    """
    s2 = cfg["stage2"]
    if sizing is not None:   # measured-gain sizing (Amendment D), read from file
        return {float(L): (int(n_events) if n_events is not None
                           else int(sizing["n"][sid][f"L{L:g}"]))
                for L in s2["sizes_by_station"][sid]}
    v = next(x for x in design["views"] if x["station"] == sid)
    r = disk_radius_m if disk_radius_m is not None else cfg["generator"]["disk_radius_m"]
    pa = gg["phi_window_cm2_s_planned"] * area_cm2(r)
    out = {}
    for L in s2["sizes_by_station"][sid]:
        if n_events is not None:
            out[float(L)] = int(n_events)
            continue
        target = s2["sigma_a_target"][f"{L:g}"]
        excess_needed = 1.0 / target ** 2
        out[float(L)] = int(math.ceil(excess_needed / v["counts"][f"L{L:g}"]
                                      * s2["surrogate_exposure_s"] * pa / 1e5) * 1e5)
    return out


# ------------------------------------------------------------------ output
def print_plan(plan, cfg):
    ref = plan["reference_cost"]
    c = cfg["cost"]
    print(f"E10 {plan['stage']} plan (no Geant4 launched)")
    print(f"  cost reference {ref['run']}: {ref['events']:.3g} ev, "
          f"{ref['threads']} thr, {ref['duration_s']} s -> "
          f"{ref['ms_per_event_at_ref_threads']:.2f} ms/ev at {ref['threads']} thr; "
          f"{plan['threads']} thr assumed {ref['core_ms_per_event'] / plan['threads']:.2f} ms/ev "
          f"(scaling exponent {c["thread_scaling_exponent"]:g}, unmeasured at {plan["threads"]} thr)")
    for sid, g in plan["geometry"].items():
        w = g["window_world"]
        v = g["window_verification"]
        d = g["detector_frame"]
        print(f"  {sid}: void {g['dist_m']:.2f} m away, world theta/phi "
              f"{w['centre_theta_deg']:.2f}/{w['centre_phi_deg']:.2f}; det theta "
              f"{d['theta_det_deg']:.2f}; window theta "
              f"[{w['theta_min_deg']:.2f},{w['theta_max_deg']:.2f}] phi "
              f"[{w['phi_min_deg']:.2f},{w['phi_max_deg']:.2f}]; footprint "
              f"<= {w['footprint_max_angle_from_centre_deg']:.1f} deg + "
              f"{w['margin_deg']:g} deg margin; contains: "
              f"{v['contains_footprint_plus_margin']}; Phi "
              f"{g['phi_window_cm2_s_planned']:.4g} cm^-2 s^-1 "
              f"({g['phi_window_cm2_s_planned'] / g['phi_ref60_cm2_s']:.3f} of 0-60 deg)")
    print(f"  {'run':44s} {'N':>11s} {'disk':>5s} {'seeds':>14s} {'wall_h':>8s} "
          f"{'GB(cons)':>9s} {'exposure_d':>10s}")
    for r in plan["runs"]:
        print(f"  {r['run_id']:44s} {r['n_events']:11d} {r['disk_radius_m']:5.1f} "
              f"{r['seeds'][0]}/{r['seeds'][1]:<5d} {r['wall_h']:8.2f} "
              f"{r['output_gb_conservative']:9.3f} "
              f"{r['exposure_s_planned'] / 86400:10.1f}")
    t = plan["totals"]
    print(f"  TOTAL {t['events']:.3g} events, {t['wall_h']:.1f} h wall at "
          f"{plan['threads']} threads, output <= {t['output_gb_conservative']:.2f} GB "
          f"(conservative {c['conservative_bytes_per_event']:g} B/ev; "
          f"null60-measured {t['output_gb_measured_null60']:.3f} GB)")
    cap = c["stage1_wall_cap_h"] if plan["stage"] == "stage1" else c["budget_wall_h"]
    eq = t["wall_h"] * plan["threads"] / float(c.get("budget_thread_equivalents", plan["threads"]))
    if plan["stage"] == "stage2":
        print(f"  = {eq:.1f} h at {c.get('budget_thread_equivalents', plan['threads'])} thread-equivalents")
        t = dict(t, wall_h=eq)
    verdict = "WITHIN" if t["wall_h"] <= cap else "EXCEEDS"
    print(f"  budget: {verdict} the {cap:g} h wall cap "
          f"({'spec Stage 1' if plan['stage'] == 'stage1' else 'spec Stage 2'}); "
          f"output {'WITHIN' if t['output_gb_conservative'] <= c['budget_output_gb'] else 'EXCEEDS'} "
          f"{c['budget_output_gb']:g} GB")
    if plan["stage"] == "stage2" and plan.get("sizing_artifact"):
        print(f"  N from measured Stage-1 gain: {plan['sizing_artifact']}; null at the station's max N, void runs are prefixes (same seeds, N_void <= N_null)")
    elif plan["stage"] == "stage2":
        print("  NOTE: stage-2 N are design placeholders (surrogate excess counts, sigma_a targets); re-size from the Stage-1 paired gain before launch.")


# ----------------------------------------------------------- run directory
GEOM_PATH_KEYS = ("mesh", "tunnel_mesh", "det_bars_file")


def write_run_cfg(src_cfg, dst_cfg, disk_radius_m, void, material_yaw, void_centre_local):
    """Station cfg copy: repo-relative paths rebased to the run dir, disk
    radius set, optional void block appended."""
    src_abs = src_cfg if os.path.isabs(src_cfg) else os.path.join(ROOT, src_cfg)
    out = []
    with open(src_abs) as f:
        for line in f:
            k, sep, v = line.partition("=")
            key = k.strip()
            if sep and not key.startswith("#") and key in GEOM_PATH_KEYS:
                p = v.split("#")[0].strip()
                if not os.path.isabs(p):
                    p = os.path.normpath(os.path.join(os.path.dirname(src_abs), p))
                rel = os.path.relpath(p, os.path.dirname(dst_cfg))
                out.append(f"{key} = {rel}\n")
            elif sep and key == "gen_disk_radius":
                out.append(f"gen_disk_radius = {disk_radius_m:g}\n")
            elif sep and key.startswith("void_"):
                continue
            else:
                out.append(line)
    if void is not None:
        yaw, mat = material_yaw
        c = void_centre_local
        out += ["\n# ---- E10 single void (tools/analysis/e10_plan.py) ----\n",
                "void_shape = box\n", f"void_size_m = {void:g}\n",
                f"void_center_m = {c[0]:.6f} {c[1]:.6f} {c[2]:.6f}\n",
                f"void_rot_deg = {yaw:g}\n", f"void_material = {mat}\n"]
    with open(dst_cfg, "w") as f:
        f.writelines(out)


DIGI_BASE = "configs/digitisation/position3_v1.yaml"


def write_digi_cfg(station_cfg: str, out_path: str) -> dict:
    """Per-run digitisation config in the *station's* frame (review r1 M4).

    The base YAML hard-codes the sw_stairs azimuth (61 deg); every other
    station has its own azimuth/tilt/tilt sign, read from its geometry cfg
    (as ``e07_digi.py``).  Also returns the bars CSV of the station.
    """
    import yaml
    kv = read_cfg_kv(station_cfg)
    az = float(kv["det_azimuth_y_deg"])
    tilt = float(kv.get("det_tilt_deg", 0.0))
    tdir = 1 if float(kv.get("det_tilt_dir", 1)) >= 0 else -1
    with open(os.path.join(ROOT, DIGI_BASE)) as f:
        dcfg = yaml.safe_load(f)
    g = dcfg["geometry"]
    g["det_azimuth_y_deg"], g["det_tilt_deg"], g["det_tilt_dir"] = az, tilt, tdir
    g["frame_source"] = (f"E10 station frame from {station_cfg} "
                         f"(e10_plan.write_digi_cfg); all else {DIGI_BASE}")
    src = station_cfg if os.path.isabs(station_cfg) else os.path.join(ROOT, station_cfg)
    bars = kv["det_bars_file"]
    if not os.path.isabs(bars):
        bars = os.path.normpath(os.path.join(os.path.dirname(src), bars))
    with open(out_path, "w") as f:
        yaml.safe_dump(dcfg, f, sort_keys=False)
    return {"azimuth_y_deg": az, "tilt_deg": tilt, "tilt_dir": tdir,
            "bars": os.path.relpath(bars, ROOT)}


def sim_command(cfg, plan, run, cfg_path, mac_path, out_path, threads):
    g = cfg["generator"]
    w = run["window_theta"], run["window_phi"]
    return [g["sim_binary"], cfg_path, mac_path, "-t", str(threads),
            "--window-theta", f"{w[0][0]:.4f} {w[0][1]:.4f}",
            "--window-phi", f"{w[1][0]:.4f} {w[1][1]:.4f}",
            "--disk-radius", f"{run['disk_radius_m']:g}",
            "--outside-air", g["outside_air"],
            "--out", out_path]


def prepare_run(cfg, plan, run, threads) -> dict:
    """Create the isolated run dir: geometry cfg, macro, plan.json."""
    rd = os.path.join(ROOT, run["run_dir"])
    os.makedirs(os.path.join(rd, "sim"), exist_ok=True)
    gg = plan["geometry"][run["station"]]
    cfg_rel = os.path.join(run["run_dir"], "geom.cfg")
    write_run_cfg(gg["cfg"], os.path.join(ROOT, cfg_rel), run["disk_radius_m"],
                  run["void_size_m"],
                  (cfg["void"]["yaw_deg"], cfg["void"]["material"]),
                  gg["void_local_m"])
    n = run["n_events"]
    prog = max(n // 20, 1000)
    mac_rel = os.path.join(run["run_dir"], "sim/run.mac")
    with open(os.path.join(ROOT, "sim/macros/production.mac")) as f:
        lines = f.read().splitlines()
    new = []
    for ln in lines:
        if ln.startswith("/random/setSeeds"):
            ln = f"/random/setSeeds {run['seeds'][0]} {run['seeds'][1]}"
        elif ln.startswith("/run/beamOn"):
            ln = f"/run/beamOn {n}"
        elif ln.startswith("/run/printProgress"):
            ln = f"/run/printProgress {prog}"
        new.append(ln)
    with open(os.path.join(ROOT, mac_rel), "w") as f:
        f.write("\n".join(new) + "\n")
    out_rel = os.path.join(run["run_dir"], "sim/rock.root")
    cmd = sim_command(cfg, plan, run, cfg_rel, mac_rel, out_rel, threads)
    digi_rel = os.path.join(run["run_dir"], "digi_cfg.yaml")
    digi = write_digi_cfg(gg["cfg"], os.path.join(ROOT, digi_rel))
    info = dict(run)
    info.update({"digi_cfg": digi_rel, "digi_frame": digi, "bars": digi["bars"],
                 "geom_cfg": cfg_rel, "macro": mac_rel, "sim_out": out_rel,
                 "command": cmd, "threads": threads,
                 "window_world": gg["window_world"],
                 "window_verification": gg["window_verification"],
                 "detector_frame": gg["detector_frame"],
                 "void_local_m": gg["void_local_m"],
                 "void_itm_m": cfg["void"]["centre_itm_m"],
                 "void_yaw_deg": cfg["void"]["yaw_deg"],
                 "outside_air": cfg["generator"]["outside_air"]})
    with open(os.path.join(rd, "plan.json"), "w") as f:
        json.dump(info, f, indent=1)
        f.write("\n")
    return info


def emit_env(info: dict) -> str:
    """Shell-safe ``KEY=VALUE`` lines (eval-able); no field splitting."""
    kv = {"E10_TAG": info["run_id"], "E10_RUN_DIR": info["run_dir"],
          "E10_STAGE": info["stage"], "E10_STATION": info["station"],
          "E10_KIND": info["kind"], "E10_N": str(info["n_events"]),
          "E10_SEED1": str(info["seeds"][0]), "E10_SEED2": str(info["seeds"][1]),
          "E10_DISK_R": f"{info['disk_radius_m']:g}",
          "E10_OUT": info["sim_out"], "E10_GEOM_CFG": info["geom_cfg"],
          "E10_THREADS": str(info["threads"]),
          "E10_WINDOW_THETA": f"{info["window_theta"][0]:.4f} {info["window_theta"][1]:.4f}",
          "E10_WINDOW_PHI": f"{info["window_phi"][0]:.4f} {info["window_phi"][1]:.4f}",
          "E10_CMD": " ".join(shlex.quote(c) for c in info["command"])}
    return "\n".join(f"{k}={shlex.quote(v)}" for k, v in kv.items())


# ----------------------------------------------------------------- records
def check_record(rec: dict) -> None:
    missing = [k for k in REQUIRED if k not in rec]
    if missing:
        raise ValueError(f"record is missing {missing}")
    for k in ("host", "threads_per_run"):
        if k not in rec["hardware"]:
            raise ValueError(f"record hardware is missing {k}")
    for k in ("events_generated", "exposure", "output_bytes"):
        if k not in rec["metrics"]:
            raise ValueError(f"record metrics is missing {k}")
    if "threads" not in rec["params"]:
        raise ValueError("record params is missing threads")


def build_record(run_dir: str, rc: int, duration_s: int, stage_label="launch",
                 now: dt.datetime | None = None) -> dict:
    """Record of a finished run, from its plan.json + the run's own meta."""
    rd = run_dir if os.path.isabs(run_dir) else os.path.join(ROOT, run_dir)
    info = json.load(open(os.path.join(rd, "plan.json")))
    out = os.path.join(ROOT, info["sim_out"])
    ok = rc == 0 and os.path.exists(out) and os.path.exists(out + ".meta.json")
    events = exposure = size = None
    meta = {}
    if ok:
        meta = read_run_meta(out)
        events = int(meta["events"])
        exposure = float(meta["exposure_s"])
        size = os.path.getsize(out)
    params = {
        "generator": "standard-rock", "station": info["station"],
        "kind": info["kind"], "void_size_m": info["void_size_m"],
        "window_theta": info["window_theta"], "window_phi": info["window_phi"],
        "window_world": info["window_world"],
        "detector_frame": info["detector_frame"],
        "phi_window_cm2_s": meta.get("phi_window_cm2_s"),
        "phi_window_cm2_s_planned": info["phi_window_cm2_s_planned"],
        "emin_gev": (meta.get("energy_range_gev") or [None])[0],
        "disk_radius_m": meta.get("disk_radius_m"),
        "disk_radius_m_requested": info["disk_radius_m"],
        "station_cfg": info["geom_cfg"], "threads": info["threads"],
        "seeds": list(info["seeds"]), "n_planned": info["n_events"],
        "outside_air": info["outside_air"],
        "seed_pairing": "void runs reuse the station null's seeds "
                        "(paired prefix)",
        "purpose": f"E10 {info['stage']} {info['kind']}",
        "command": " ".join(info["command"]), "events": events,
        "geant4": "11.4.3", "stage": stage_label,
    }
    now = now or dt.datetime.now(dt.timezone.utc)
    rec = {"run_id": info["run_id"], "exp_id": "E10",
           "timestamp": now.isoformat(timespec="seconds"),
           "hardware": {"host": socket.gethostname(),
                        "threads_per_run": int(info["threads"])},
           "params": params,
           "metrics": {"events_generated": events, "exposure": exposure,
                       "output_bytes": size},
           "duration_sec": int(duration_s),
           "status": "ok" if ok else "error",
           "notes": f"scripts/run_e10.sh {info['stage']} {info['run_id']}, rc {rc}"}
    check_record(rec)
    return rec


def append_record(rec: dict, path: str = RESULTS) -> None:
    check_record(rec)
    with open(path, "a") as f:
        f.write(json.dumps(rec) + "\n")


# --------------------------------------------------------------------- CLI
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--config", default=CONFIG)
    ap.add_argument("--stage", choices=("stage1", "stage2"))
    ap.add_argument("-N", "--n-events", type=int, default=None,
                    help="events per run (stage 1 default from the config; "
                         "stage 2 default: design placeholder)")
    ap.add_argument("--disk-radius", type=float, default=None,
                    help="stage 2 disk radius [m] (default: config)")
    ap.add_argument("--threads", type=int, default=None)
    ap.add_argument("--margin-deg", type=float, default=None,
                    help="angular margin beyond the L footprint [deg] "
                         "(default: config, 8)")
    ap.add_argument("--fit-hours", type=float, default=None,
                    help="stage 1: size N per run so the stage totals this "
                         "many wall hours")
    ap.add_argument("--check-windows", action="store_true",
                    help="print the per-station window verification and exit")
    ap.add_argument("--count", action="store_true", help="print the run count")
    ap.add_argument("--emit-env", type=int, default=None, metavar="INDEX",
                    help="prepare run INDEX and print shell KEY='VALUE' lines")
    ap.add_argument("--record", default=None, metavar="RUN_DIR")
    ap.add_argument("--rc", type=int, default=0)
    ap.add_argument("--duration", type=int, default=0)
    ap.add_argument("--stage-label", default="launch")
    ap.add_argument("--smoke", action="store_true",
                    help="with --emit-env 0: a <= 2000-event sw_stairs L4 run "
                         "in runs/E10_smoke (generator-window/meta check)")
    ap.add_argument("--json", action="store_true", help="print the plan as JSON")
    args = ap.parse_args(argv)
    cfg = load_config(args.config)
    if args.record:
        rec = build_record(args.record, args.rc, args.duration, args.stage_label)
        append_record(rec)
        print(f"recorded {rec['run_id']}: {rec['status']}")
        return 0 if rec["status"] == "ok" else 3
    if not args.stage:
        ap.error("--stage is required")
    if args.margin_deg is not None:
        cfg["generator"]["margin_deg"] = args.margin_deg
    n_ev = args.n_events
    if args.fit_hours is not None:
        n_runs = len(build_plan(cfg, args.stage, n_events=1000)["runs"])
        ref = reference_cost(cfg)
        thr = resolve_threads(cfg, args.threads)
        per_ev_h = wall_hours(1, ref, thr, float(cfg["cost"]["thread_scaling_exponent"]))
        n_ev = int(args.fit_hours / n_runs / per_ev_h // 1000 * 1000)
    if args.smoke:
        n_ev = min(n_ev or 2000, 2000)
    plan = build_plan(cfg, args.stage, n_ev, args.disk_radius, threads=args.threads)
    if args.smoke:
        keep = [r for r in plan["runs"] if r["kind"] != "null"
                and r["disk_radius_m"] == float(cfg["generator"]["disk_radius_m"])]
        plan["runs"] = keep[:1]
        for r in plan["runs"]:
            r["run_dir"], r["run_id"], r["stage"] = "runs/E10_smoke", "E10_smoke", "smoke"
        args.emit_env = 0 if args.emit_env is not None else None
    if args.count:
        print(len(plan["runs"]))
        return 0
    if args.emit_env is not None:
        thr = min(plan["threads"], int(cfg["generator"]["thread_clamp"]))
        info = prepare_run(cfg, plan, plan["runs"][args.emit_env], thr)
        print(emit_env(info))
        return 0
    if args.json:
        print(json.dumps(plan, indent=1))
        return 0
    print_plan(plan, cfg)
    if args.check_windows:
        bad = [s for s, g in plan["geometry"].items()
               if not g["window_verification"]["contains_footprint_plus_margin"]]
        if bad:
            print(f"WINDOW CHECK FAILED: {bad}")
            return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())

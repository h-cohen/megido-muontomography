#!/usr/bin/env python3
"""E03 run plan: anchor geometry, cover checks, N sizing, window margins, budget.

Implements the E03 dry run (``experiments/specs/E03_location_scan.md``):

* anchor directions alpha = 30/50 deg at phi = up-slope / cross-slope, where
  up-slope is the bearing of the terrain summit seen from the station (the
  LiDAR mesh through the E06 ray tracer, ``survey/mesh.py``) and cross-slope
  is that + 90 deg;
* void centre = detector + D * u(alpha, phi) with D = 0.5 * D_rock, D_rock the
  rock path length along u from the detector (terrain minus tunnel);
* the 1 m cover rule with ``surrogate.geometry.cover_check`` (8 corners), the
  same rule the sim enforces;
* the angular window around each anchor (spec: analysed bins >= 8 deg inside
  every window edge, window >= 8 deg beyond the analysed region) and its
  exact flux ``Phi_window``;
* N sizing from the measured E02 flip noise, scaled to the detected counts in
  the analysed 3x3 bin window:  N = N0 (s0/s)^2 (A2/A_L) (C0/C)
  with N0 = 6e5 and s0 = 0.542 (L = 2 m, E02 flip-noise measurement quoted in
  ``scripts/run_s01.sh``), A_L the void survival amplitude (A2 = 0.112,
  A3 = 0.203), and C = p_patch * S(X) * A_rel the detected counts per
  generated event in the 3x3 bin window at the anchor: p_patch the flux
  fraction of the window inside that 3x3 tan window, S the CSDA survival,
  A_rel the straight-line 4-layer acceptance relative to the zenith.  C0 is
  the same quantity for the E02 zenith reference (theta <= 17 deg, 3x3 window
  at the centre): the formula reproduces the S01 L = 3 m sizing (4.3e6 events
  for sigma = 15 %), which is its calibration;
* the theta <= 60 deg null sized for >= 50 tracks per 3 deg bin out to
  tan(theta) = 1.5, and the tan(theta) beyond which that is unreachable (truth
  level and detection level; the untilted station has zero 4-of-4 acceptance
  beyond tan(theta) = W/D = 1.019);
* the nested-window variant (one anchor, window widened by +5 deg) and the
  affordable subset under the caps.

No particle transport, no ntuple reading.  Output: a JSON plan and a table.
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
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, os.path.join(ROOT, "tools", "analysis"))
sys.path.insert(0, os.path.join(ROOT, "tools", "surrogate"))

import e01_maps as em  # noqa: E402
from survey import flux as fx  # noqa: E402  (tools/survey/flux.py)
from surrogate.geometry import BoxVoid, cover_check, load_meshes  # noqa: E402
from surrogate.model import intensity  # noqa: E402
from surrogate.window import (Window, anchor_window,  # noqa: E402
                              window_flux_integral)

# --- sizing constants (E02 flip-noise measurement, scripts/run_s01.sh) -----
N0 = 6.0e5              # events of the E02 L = 2 m anchor
SIGMA0 = 0.542          # relative 3x3-window MC error of that anchor
A_L = {2.0: 0.112, 3.0: 0.203, 4.0: 0.267}
S_X0_MWE = 66.0         # E02 reference opacity at the zenith
BIN_DEG = 3.0
HALF_WINDOW_DEG = 20.0  # anchor window half-width (theta and phi)
WIDEN_DEG = 5.0         # nested-window variant
VOID_L_M = 3.0          # anchor void cube edge
DISK_R_M = 2.0
BYTES_PER_EVENT = 55.0  # sim ROOT + digitisation, E02 measured
E_MIN_GEV = 7.4499
DET_AZ_DEG = 61.0
#: straight-line 4-layer acceptance vanishes at tan(theta) = W / D
TAN_ACCEPT = 0.384 / 0.377
# Seeds.  The null and the anchor pair share the S01/E02 pair; the nested
# _w25 pair is RESEEDED distinct from the anchor pair (E03_r1 issue 1: the
# nested-window chi2 assumes independent samples, so the _w25 runs must not
# be RNG-coupled to the anchor pair).  Within each pair ref/void keep the
# same seeds (flip design).
SEEDS_BASE = [31415, 27182]
SEEDS_NESTED = [73311, 90210]


def energy_integrated_intensity(theta_rad):
    return float(intensity(np.atleast_1d(theta_rad))[0])


def direction(theta_deg, phi_deg):
    t, p = math.radians(theta_deg), math.radians(phi_deg)
    return np.array([math.sin(t) * math.sin(p), math.sin(t) * math.cos(p),
                     math.cos(t)])


def summit_bearing(terrain, half_m=140.0, step_m=5.0):
    g = np.arange(-half_m, half_m + 1e-9, step_m)
    x, y = np.meshgrid(g, g, indexing="ij")
    z = terrain.surface_z(x.ravel(), y.ravel())
    k = int(np.nanargmax(z))
    return (math.degrees(math.atan2(x.ravel()[k], y.ravel()[k])) % 360.0,
            float(x.ravel()[k]), float(y.ravel()[k]), float(z[k]))


def rock_path(terrain, tunnel, theta_deg, phi_deg, tmax=400.0):
    d = direction(theta_deg, phi_deg).reshape(1, 3)
    o = np.zeros((1, 3))
    lt = float(terrain.inside_length(o, d, tmax, starts_inside=True)[0])
    lu = float(tunnel.inside_length(o, d, tmax, starts_inside=True)[0])
    return max(lt - lu, 0.0), max(lt - lu, 0.0) * 2.3


def patch_fraction(win: Window, theta_c, phi_c, half_tan, n_deg=0.25):
    """Flux fraction of ``win`` inside the 3x3 tan-bin window at the anchor."""
    th = np.arange(win.theta_min_deg + 0.5 * n_deg, win.theta_max_deg, n_deg)
    ph = np.arange(win.phi_min_deg + 0.5 * n_deg, win.phi_max_deg, n_deg)
    T, P = np.meshgrid(th, ph, indexing="ij")
    ring = np.array([energy_integrated_intensity(math.radians(t)) for t in th])
    w = np.broadcast_to((ring * np.sin(np.radians(th)))[:, None] * np.deg2rad(n_deg) ** 2,
                        T.shape).copy()
    tx = np.tan(np.radians(T)) * np.sin(np.radians(P - DET_AZ_DEG))
    ty = np.tan(np.radians(T)) * np.cos(np.radians(P - DET_AZ_DEG))
    tx0 = math.tan(math.radians(theta_c)) * math.sin(math.radians(phi_c - DET_AZ_DEG))
    ty0 = math.tan(math.radians(theta_c)) * math.cos(math.radians(phi_c - DET_AZ_DEG))
    m = (np.abs(tx - tx0) <= half_tan) & (np.abs(ty - ty0) <= half_tan)
    return float(w[m].sum() / w.sum())


def survival(x_mwe, cos_theta):
    return float(np.ravel(em.survival_probability(
        x_mwe * 100.0, cos_theta, e_min_gev=E_MIN_GEV))[0])


def acceptance_rel(theta_deg, phi_deg):
    tx = math.tan(math.radians(theta_deg)) * math.sin(math.radians(phi_deg - DET_AZ_DEG))
    ty = math.tan(math.radians(theta_deg)) * math.cos(math.radians(phi_deg - DET_AZ_DEG))
    a = fx.acceptance_area(tx, ty, math.radians(theta_deg))
    return float(a / fx.acceptance_area(0.0, 0.0, 0.0)), float(tx), float(ty)


def n_required(counts_per_event, c0, sigma_target, a_void=VOID_L_M):
    """Events for ``sigma_target`` relative template error at the anchor."""
    return (N0 * (SIGMA0 / sigma_target) ** 2 * (A_L[2.0] / A_L[a_void])
            * (c0 / counts_per_event))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(ROOT, "runs/E03_plan/plan.json"))
    ap.add_argument("--ms-per-event", type=float, default=4.06,
                    help="wall ms/event at --threads for the windowed anchor "
                         "runs (E02 measured 4.06 for the theta <= 17 deg "
                         "config; the E03 pilot measures the real value)")
    ap.add_argument("--ms-null", type=float, default=None,
                    help="wall ms/event for the theta <= 60 deg null "
                         "(default: same as --ms-per-event)")
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--hours-cap", type=float, default=30.0)
    ap.add_argument("--gb-cap", type=float, default=20.0)
    ap.add_argument("--sigma-target", type=float, default=0.15)
    ap.add_argument("--yaw-deg", type=float, default=DET_AZ_DEG)
    args = ap.parse_args(argv)

    ms_null = args.ms_per_event if args.ms_null is None else args.ms_null

    def hours(n, ms=None):
        return n * (args.ms_per_event if ms is None else ms) / 1000.0 / 3600.0

    def gb(n):
        return n * BYTES_PER_EVENT / 1e9

    terrain, tunnel = load_meshes()
    brg, sx, sy, sz = summit_bearing(terrain)
    up = round(brg, 1)
    cross = round((brg + 90.0) % 360.0, 1)
    phi_names = {"up-slope": up, "cross-slope": cross}

    half_tan = 1.5 * math.tan(math.radians(BIN_DEG))
    p0 = patch_fraction(Window(0.0, 17.0, 0.0, 360.0), 0.0, 0.0, half_tan)
    c0 = p0 * survival(S_X0_MWE, 1.0)

    plan = {"station": "sw_stairs", "up_slope_deg": up,
            "cross_slope_deg": cross,
            "summit": {"x_m": sx, "y_m": sy, "z_m": sz},
            "sizing": {"N0": N0, "sigma0": SIGMA0,
                       "sigma_target": args.sigma_target, "A_L": A_L,
                       "C0": c0, "p_patch_zenith": p0,
                       "S_X0_mwe": S_X0_MWE, "ms_per_event": args.ms_per_event,
                       "ms_null": ms_null,
                       "threads": args.threads,
                       "calibration": "N = N0 (s0/s)^2 (A2/A_L) (C0/C)"},
            "anchors": [], "runs": []}

    print(f"E03 plan — station sw_stairs; up-slope bearing {up:.0f} deg "
          f"(terrain summit at x {sx:.0f}, y {sy:.0f}, z {sz:.1f} m), "
          f"cross-slope {cross:.0f} deg")
    print(f"  sizing calibration: p_patch(theta<=17) {p0:.4f}, "
          f"S(66 m.w.e.) {survival(S_X0_MWE, 1.0):.3f} -> C0 {c0:.4f} "
          f"(reproduces the S01 L=3 sizing)")
    print(f"\n{'anchor':10s} {'rock':>6s} {'X':>5s} {'D':>5s} {'A_rel':>6s} "
          f"{'p_patch':>8s} {'S':>5s} {'C':>8s} {'N_req':>9s} {'h/run':>6s} "
          f"{'GB':>5s}  cover")
    for alpha in (30.0, 50.0):
        for name, phi in phi_names.items():
            path, x = rock_path(terrain, tunnel, alpha, phi)
            d = 0.5 * path
            centre = d * direction(alpha, phi)
            a_rel, tx, ty = acceptance_rel(alpha, phi)
            win = anchor_window(alpha, phi, HALF_WINDOW_DEG, HALF_WINDOW_DEG)
            p_patch = patch_fraction(win, alpha, phi, half_tan)
            s = survival(x, math.cos(math.radians(alpha)))
            c = p_patch * s * a_rel
            n_req = n_required(c, c0, args.sigma_target) if c > 0 else float("inf")
            box = BoxVoid(centre, (VOID_L_M,) * 3, yaw_deg=args.yaw_deg)
            above, below, worst = cover_check(box, terrain, tunnel)
            cover_ok = min(above, below) >= 1.0
            tag = f"a{int(alpha)}{'up' if name == 'up-slope' else 'cross'}"
            rec = {"tag": tag, "alpha_deg": alpha, "phi_deg": phi,
                   "phi_name": name, "rock_path_m": path, "X_mwe": x,
                   "D_m": d, "centre_m": centre.tolist(),
                   "void": {"shape": "box", "size_m": [VOID_L_M] * 3,
                            "centre_m": centre.tolist(), "rot_deg": args.yaw_deg,
                            "material": "G4_AIR"},
                   "window": win.as_dict(), "analysed": win.analysed().as_dict(),
                   "phi_window_cm2_s": window_flux_integral(win),
                   "acceptance_rel": a_rel, "tx": tx, "ty": ty,
                   "tan_theta": math.tan(math.radians(alpha)),
                   "tan_acceptance_limit": TAN_ACCEPT,
                   "p_patch": p_patch, "survival_csda": s,
                   "counts_per_event": c, "N_required": n_req,
                   "hours_per_run": hours(n_req), "GB_per_run": gb(n_req),
                   "cover_m": {"above": above, "below": below},
                   "cover_ok": bool(cover_ok), "worst_corner": worst}
            plan["anchors"].append(rec)
            cov = (f"{'OK' if cover_ok else 'FAIL'} "
                   f"(above {above:.1f} m, below "
                   + ("no tunnel" if not math.isfinite(below) else f"{below:.1f} m")
                   + ")")
            print(f"{tag:10s} {path:6.1f} {x:5.0f} {d:5.1f} {a_rel:6.3f} "
                  f"{p_patch:8.4f} {s:5.3f} {c:8.5f} {n_req:9.2e} "
                  f"{hours(n_req):6.1f} {gb(n_req):5.1f}  {cov}")

    # ---- theta <= 60 deg null --------------------------------------------
    # 3 deg tan bins (the analysis grid): the flux fraction of a bin at
    # tan(theta) = t is the binding quantity, not a (theta, phi) cell.
    null_w = Window(0.0, 60.0, 0.0, 360.0)
    phi_full = window_flux_integral(null_w)

    def bin_fraction(tan_theta):
        th = math.degrees(math.atan(tan_theta))
        return patch_fraction(null_w, th, 0.0, half_tan)

    f_one = bin_fraction(TAN_ACCEPT)
    f_15 = bin_fraction(1.5)
    n_one = 50.0 / f_one
    n_15 = 50.0 / f_15
    n_null = float(max(3.0e6, math.ceil(n_one / 1e5) * 1e5))
    plan["null60"] = {
        "window": null_w.as_dict(), "phi_cm2_s": phi_full, "N": n_null,
        "hours": hours(n_null, ms_null), "GB": gb(n_null),
        "N_for_50_per_bin_tan1p02": n_one,
        "bin_tan1p02": {"tan_theta": TAN_ACCEPT,
                        "theta_deg": math.degrees(math.atan(TAN_ACCEPT)),
                        "fraction": f_one},
        "N_for_50_per_bin_tan1p5": n_15,
        "bin_tan1p5": {"tan_theta": 1.5,
                       "theta_deg": math.degrees(math.atan(1.5)),
                       "fraction": f_15},
        "tan_acceptance_limit": TAN_ACCEPT,
        "unreachable": {
            "tan_theta": 1.5, "theta_deg": math.degrees(math.atan(1.5)),
            "truth_level_events": n_15,
            "truth_level_hours": hours(n_15, ms_null),
            "detection_level": ("unreachable: zero 4-of-4 acceptance beyond "
                                f"tan(theta) = {TAN_ACCEPT:.3f} (theta "
                                f"{math.degrees(math.atan(TAN_ACCEPT)):.1f} deg) "
                                "with the untilted station; a theta <= 60 deg "
                                "detection-level null needs the Part-2 tilted "
                                "station")}}
    print(f"\nnull60 (theta <= 60 deg, Phi {phi_full:.4e} cm^-2 s^-1): "
          f"N {n_null/1e6:.2f}e6, {hours(n_null, ms_null):.1f} h, "
          f"{gb(n_null):.2f} GB")
    print(f"  >= 50 tracks/bin at tan(theta) <= {TAN_ACCEPT:.3f} "
          f"(theta {math.degrees(math.atan(TAN_ACCEPT)):.1f} deg): "
          f"N {n_one/1e3:.0f}e3 ({50/f_one:.0f} events for 50 tracks)")
    print(f"  >= 50 tracks/bin at tan(theta) = 1.5 (theta "
          f"{math.degrees(math.atan(1.5)):.1f} deg): N {n_15/1e3:.0f}e3 truth "
          f"level — detection level UNREACHABLE (zero 4-of-4 acceptance "
          f"beyond tan(theta) = {TAN_ACCEPT:.3f})")

    # ---- nested-window variant -------------------------------------------
    # attached to the cheapest anchor (the spec's check needs the same anchor
    # void in a window widened by +5 deg, with its own reference)
    base = min(plan["anchors"], key=lambda a: a["N_required"])
    wide = anchor_window(base["alpha_deg"], base["phi_deg"], HALF_WINDOW_DEG,
                         HALF_WINDOW_DEG, widen_deg=WIDEN_DEG)
    nested = {"tag": base["tag"] + "_w25", "base": base["tag"],
              "void": base["void"], "window": wide.as_dict(),
              "analysed": wide.analysed().as_dict(),
              "phi_window_cm2_s": window_flux_integral(wide),
              "N_required": base["N_required"],
              "hours_per_run": base["hours_per_run"]}
    plan["nested"] = nested
    print(f"\nnested-window variant on {base['tag']}: window widened by "
          f"+{WIDEN_DEG:.0f} deg -> theta [{wide.theta_min_deg:.0f}, "
          f"{wide.theta_max_deg:.0f}], phi [{wide.phi_min_deg:.0f}, "
          f"{wide.phi_max_deg:.0f}]; the same N and cost as the anchor "
          f"({base['N_required']/1e6:.2f}e6/run)")

    # ---- affordability: greedy under the hour cap ------------------------
    items = [{"tag": "null60", "N": n_null, "hours": hours(n_null, ms_null),
              "GB": gb(n_null), "runs": 1, "kind": "null"}]
    for a in sorted(plan["anchors"], key=lambda r: r["N_required"]):
        items.append({"tag": a["tag"], "N": a["N_required"],
                      "hours": a["hours_per_run"], "GB": a["GB_per_run"],
                      "runs": 2, "kind": "anchor"})
    items.append({"tag": nested["tag"], "N": nested["N_required"],
                  "hours": nested["hours_per_run"], "GB": gb(nested["N_required"]),
                  "runs": 2, "kind": "nested"})

    used_h, used_gb, included = 0.0, 0.0, []
    for it in items:
        cost_h = it["hours"] * it["runs"]
        scale = 1.0
        if used_h + cost_h > args.hours_cap:
            scale = (args.hours_cap - used_h) / cost_h
        if scale <= 0.05:
            it["included"] = False
            it["N_plan"] = 0
            continue
        it["included"] = True
        it["scale"] = scale
        it["N_plan"] = math.floor(it["N"] * scale / 1e5) * 1e5
        it["hours_plan"] = hours(it["N_plan"]) * it["runs"]
        it["GB_plan"] = gb(it["N_plan"]) * it["runs"]
        used_h += it["hours_plan"]
        used_gb += it["GB_plan"]
        included.append(it)
        if scale < 1.0:
            break
    for it in items:
        it.setdefault("included", False)
        it.setdefault("N_plan", 0)
        it.setdefault("hours_plan", 0.0)
        it.setdefault("GB_plan", 0.0)
        it.setdefault("scale", 0.0)
    plan["greedy"] = items

    # recommended: null + the cheapest anchor pair + its nested-window pair at
    # N/8 (the check only has to resolve a width-dependence of the signal),
    # fitted to the cap
    base_nested = nested
    h_null = hours(n_null, ms_null)
    ms = args.ms_per_event / 1000.0 / 3600.0        # h per event
    n_fit = (args.hours_cap - h_null) / (2.0 * ms * (1.0 + 1.0 / 8.0))
    scale = min(1.0, n_fit / base["N_required"])
    n_anchor = math.floor(base["N_required"] * scale / 1e5) * 1e5
    n_nest = math.floor(n_anchor / 8.0 / 1e5) * 1e5
    sig = SIGMA0 * math.sqrt(N0 / n_anchor) * math.sqrt(
        A_L[2.0] / A_L[VOID_L_M]) * math.sqrt(c0 / base["counts_per_event"])
    runs = [{"tag": "E03_null60", "kind": "null", "N": n_null,
             "window": null_w.as_dict(), "void": None, "seeds": SEEDS_BASE},
            {"tag": f"E03_ref_{base['tag']}", "kind": "ref", "N": n_anchor,
             "window": base["window"], "void": None, "seeds": SEEDS_BASE},
            {"tag": f"E03_void_{base['tag']}", "kind": "void", "N": n_anchor,
             "window": base["window"], "void": base["void"],
             "seeds": SEEDS_BASE},
            {"tag": f"E03_ref_{nested['tag']}", "kind": "ref", "N": n_nest,
             "window": nested["window"], "void": None, "seeds": SEEDS_NESTED},
            {"tag": f"E03_void_{nested['tag']}", "kind": "void", "N": n_nest,
             "window": nested["window"], "void": base["void"],
             "seeds": SEEDS_NESTED}]
    rec_h = h_null + 2.0 * hours(n_anchor) + 2.0 * hours(n_nest)
    rec_gb = gb(n_null) + 2.0 * gb(n_anchor) + 2.0 * gb(n_nest)
    plan["recommended"] = {
        "runs": runs, "anchor": base["tag"], "nested": nested["tag"],
        "seeds_anchor": SEEDS_BASE, "seeds_nested": SEEDS_NESTED,
        "N_anchor": n_anchor, "N_nested": n_nest,
        "sigma_anchor": sig, "hours": rec_h, "GB": rec_gb,
        "within_cap": bool(rec_h <= args.hours_cap and rec_gb <= args.gb_cap),
        "note": ("null60 + one anchor pair (cheapest, cross-slope) + its "
                 "nested-window pair at N/8; the other three spec anchors are "
                 "over the cap (see anchors[].N_required)")}
    plan["budget"] = {"hours_cap": args.hours_cap, "gb_cap": args.gb_cap,
                      "hours_plan": used_h, "GB_plan": used_gb,
                      "within_cap": bool(used_h <= args.hours_cap
                                         and used_gb <= args.gb_cap),
                      "full_plan_hours": sum(i["hours"] * i["runs"] for i in items),
                      "full_plan_GB": sum(i["GB"] * i["runs"] for i in items)}

    print("\n" + "=" * 78)
    for it in plan["greedy"]:
        state = "PLAN   " if it["included"] else "DROPPED"
        extra = ""
        if it["kind"] == "anchor" and it["included"]:
            a = next(r for r in plan["anchors"] if r["tag"] == it["tag"])
            sg = SIGMA0 * math.sqrt(N0 / it["N_plan"]) * math.sqrt(
                A_L[2.0] / A_L[VOID_L_M]) * math.sqrt(c0 / a["counts_per_event"])
            extra = f", sigma_tpl {sg:.2f}"
        ms_show = ms_null if it["kind"] == "null" else args.ms_per_event
        print(f"{state} {it['tag']:12s} N {it['N_plan']/1e6:7.2f}e6 x{it['runs']} "
              f"= {it['hours_plan']:6.1f} h, {it['GB_plan']:5.2f} GB{extra}"
              + (f"  (scaled x{it['scale']:.2f})"
                 if it["included"] and it["scale"] < 1 else ""))
    b = plan["budget"]
    print(f"spec list (all 4 anchors + refs + nested): "
          f"{b['full_plan_hours']:.0f} h, {b['full_plan_GB']:.0f} GB")
    print(f"affordable plan: {b['hours_plan']:.1f} h at {args.threads} threads, "
          f"{b['GB_plan']:.2f} GB (caps {args.hours_cap} h / {args.gb_cap} GB)"
          f" -> {'WITHIN CAP' if b['within_cap'] else 'OVER CAP'}")
    r = plan["recommended"]
    print(f"\nRECOMMENDED plan (run list, {len(r['runs'])} runs): "
          f"null60 + {r['anchor']} pair (N {r['N_anchor']/1e6:.2f}e6, "
          f"sigma_tpl {r['sigma_anchor']:.2f}) + nested "
          f"{r['nested']} pair (N {r['N_nested']/1e6:.2f}e6)")
    for run in r["runs"]:
        ms_run = ms_null if run["kind"] == "null" else args.ms_per_event
        print(f"  {run['tag']:24s} {run['kind']:5s} N {run['N']/1e6:7.2f}e6  "
              f"{hours(run['N'], ms_run):6.2f} h  {gb(run['N']):5.3f} GB  "
              f"seeds {run['seeds']}  window {run['window']}")
    print(f"  total {r['hours']:.1f} h at {args.threads} threads, "
          f"{r['GB']:.2f} GB -> "
          f"{'WITHIN CAP' if r['within_cap'] else 'OVER CAP'}")
    print("\nsigma sweep for the cheapest anchor pair (no null, no nested):")
    for sig in (0.15, 0.20, 0.25):
        a = base
        n = n_required(a["counts_per_event"], c0, sig)
        print(f"  sigma_tpl {sig:.2f}: N {n/1e6:6.2f}e6/run, "
              f"{2*hours(n):5.1f} h for the pair")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as fh:
        json.dump(plan, fh, indent=2, default=float)
        fh.write("\n")
    print(f"\nwrote {os.path.relpath(args.out, ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

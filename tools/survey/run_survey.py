#!/usr/bin/env python3
"""E06 tunnel station survey: driver.

Produces, under ``runs/E06_survey/``:

* ``candidates.json``   - every candidate in configs/positions/*.json schema;
* ``opacity/``          - one sky opacity map per station position;
* ``coverage/``         - ROI voxels, per-candidate coverage, layout grids;
* ``validation.json``   - the two spec validations;
* ``survey_summary.json`` - the headline numbers.

and under ``reports/figures/`` the three spec figures.

Usage:
    uv run python tools/survey/run_survey.py \
        [--out runs/E06_survey] [--figs reports/figures] \
        [--spacing 5] [--threshold-hz 1e-5]
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "tools"))

from survey import candidates as C          # noqa: E402
from survey import coverage as cov          # noqa: E402
from survey import flux as fx               # noqa: E402
from survey import opacity as opx           # noqa: E402
from survey import validation as val        # noqa: E402
from survey.mesh import Mesh, read_cfg, read_tmesh, resolve_path  # noqa: E402

CFG = "configs/geometry/sw_stairs_15m_az61_full.cfg"
POS_SW = "configs/positions/sw_stairs_15m_az61.json"
G4_SURVIVAL_RUN = "runs/E02_fullacc_ext"     # 1.8e6, theta <= 40 deg
G4_CHECK_RUN = "runs/E02_full_ref"           # 3.2e6, theta <= 17 deg
DEEPEST_STORED = (217420.19, 721146.66)      # data/reference/deepest_floor_az281/report.txt
DEEPEST_AZ = 281.0


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ------------------------------------------------------------------ helpers

def station_centre(entry, raster):
    """Envelope centre (local frame) of a candidate entry."""
    if "centre_local_m" in entry:
        return np.array(entry["centre_local_m"], float)
    pos = entry["detector"]["position"]
    x = pos[0] - 217397.0
    y = pos[1] - 721133.0
    ix = int(np.argmin(np.abs(raster["x"] - x)))
    iy = int(np.argmin(np.abs(raster["y"] - y)))
    z = raster["floor"][ix, iy] + C.FLOOR_CLEARANCE + 0.217
    return np.array([x, y, z])


def entry_from_config(path, station_id, kind):
    with open(os.path.join(ROOT, path)) as f:
        cfg = json.load(f)
    det = cfg["detector"]
    return C.config_entry(det["position"], det["azimuth_y_deg"], 0, 1,
                          station_id=station_id, kind=kind,
                          where=det.get("_where", ""))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(ROOT, "runs/E06_survey"))
    ap.add_argument("--figs", default=os.path.join(ROOT, "reports/figures"))
    ap.add_argument("--spacing", type=float, default=5.0)
    ap.add_argument("--threshold-hz", type=float, default=1.0e-5,
                    help="rate threshold per 3x3 deg bin [Hz] (default: 26 "
                         "counts in 30 d)")
    ap.add_argument("--voxel", type=float, default=1.0)
    ap.add_argument("--radius", type=float, default=40.0)
    ap.add_argument("--g4-run", default=os.path.join(ROOT, G4_SURVIVAL_RUN))
    ap.add_argument("--g4-check", default=os.path.join(ROOT, G4_CHECK_RUN))
    ap.add_argument("--no-g4", action="store_true")
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS", str(args.threads))
    os.makedirs(os.path.join(args.out, "opacity"), exist_ok=True)
    os.makedirs(os.path.join(args.out, "coverage"), exist_ok=True)
    os.makedirs(args.figs, exist_ok=True)

    t0 = time.time()
    cfg = read_cfg(os.path.join(ROOT, CFG))
    terrain = Mesh(*read_tmesh(resolve_path(cfg, "mesh", os.path.join(ROOT, CFG))))
    tunnel = Mesh(*read_tmesh(resolve_path(cfg, "tunnel_mesh",
                                           os.path.join(ROOT, CFG))))
    log(f"meshes: terrain {len(terrain.f):,} tris, tunnel {len(tunnel.f):,} tris")

    # ---- 1. candidates -------------------------------------------------
    req = [entry_from_config(POS_SW, "sw_stairs_15m_az61", "required"),
           C.config_entry(DEEPEST_STORED, DEEPEST_AZ, 0, 1,
                          station_id="deepest_floor_az281",
                          kind="required-auto",
                          where=("auto rule: tunnel floor point with the most "
                                 "rock above (stored centre 217420.19, "
                                 "721146.66, 128.12)"))]
    entries, info, raster, fit0 = C.build_candidates(
        cfg, terrain, tunnel,
        required=[(e["station_id"], e, (e["detector"]["position"][0] - 217397.0,
                                        e["detector"]["position"][1] - 721133.0))
                  for e in req],
        spacing=args.spacing)
    auto = C.auto_deepest_floor(cfg, terrain, tunnel, r=raster, fit=fit0)
    # the stored positions' coordinates, exactly as recorded:
    # sw_stairs centre = cfg origin (origin_x/y/z); deepest-floor centre from
    # data/reference/deepest_floor_az281/report.txt (floor 127.85, centre 128.12)
    stored = {"sw_stairs_15m_az61": {"floor_local_m": [0.3, 0.0, -0.267],
                                     "centre_local_m": [0.3, 0.0, 0.0]},
              "deepest_floor_az281": {"floor_local_m": [23.19, 13.66, -1.27],
                                      "centre_local_m": [23.19, 13.66, -1.0]}}
    for e in entries:
        if e["station_id"] in stored:
            e.update(stored[e["station_id"]])
    log(f"candidates: {len(entries)} (2 required + "
        f"{len(entries) - 2} centreline orientations)")
    log(f"centreline {info['centreline_length_m']:.1f} m, "
        f"auto deepest floor {auto[0]} overburden {auto[3]:.2f} m "
        f"(stored {DEEPEST_STORED} / 38.61 m)")

    for e in entries:
        e["centre_local_m"] = [float(v) for v in station_centre(e, raster)]

    # ---- 2. sky maps per position --------------------------------------
    # The map depends only on the station position.  It is traced at the
    # untilted envelope centre (floor + clearance + 0.217 m); the tilted
    # centres are at most 9 cm higher, which changes the rock path by <0.3%.
    positions = {}
    for e in entries:
        x0, y0, _ = e["centre_local_m"]
        ix = int(np.argmin(np.abs(raster["x"] - x0)))
        iy = int(np.argmin(np.abs(raster["y"] - y0)))
        z0 = float(raster["floor"][ix, iy]) + C.FLOOR_CLEARANCE + 0.217
        c = (round(float(x0), 3), round(float(y0), 3), round(z0, 3))
        e["sky_origin_local_m"] = list(c)
        positions.setdefault(c, None)
    for c in positions:
        positions[c] = opx.sky_map(terrain, tunnel, np.array(c))
        d = {"origin_local_m": list(c), **{k: v for k, v in positions[c].items()
                                           if k not in ("u",)}}
        np.savez_compressed(os.path.join(args.out, "opacity",
                                         f"sky_{c[0]:+.2f}_{c[1]:+.2f}_{c[2]:+.2f}.npz"),
                            u=positions[c]["u"], **{k: v for k, v in d.items()
                                                    if isinstance(v, np.ndarray)})
    log(f"sky maps: {len(positions)} positions, "
        f"{opx.THETA_MAX_DEG:.0f} deg cap, {opx.BIN_DEG:.0f} deg bins, "
        f"{time.time() - t0:.0f} s elapsed")

    # ---- 3. survival ------------------------------------------------
    th_e, ph_e, _, _, _ = opx.sky_grid()
    if args.no_g4:
        class Analytic:
            def __call__(self, x, c=None):
                return fx.survival_csda(x, 0.9 if c is None else c)

            def to_dict(self):
                return {"model": "analytic CSDA only (--no-g4)"}
        survival = Analytic()
    else:
        # the survival measurement needs counts per bin: 3 deg in theta but
        # 10 deg in phi (the E02 reference has ~1e4 tracks over the cap)
        th_s = np.arange(0.0, 60.1, 3.0)
        ph_s = np.arange(0.0, 360.1, 10.0)
        survival = fx.measured_survival(args.g4_run, th_s, ph_s, 40.0, 2.0,
                                        1800000)
    log(f"survival: {survival.to_dict().get('model')}")

    # ---- 4. per-candidate rates ---------------------------------------
    rates = {}
    for e in entries:
        c = tuple(e["sky_origin_local_m"])
        key = (e["station_id"], c)
        rates[key] = opx.bin_rates(positions[c],
                                   e["detector"]["azimuth_y_deg"],
                                   e["detector"]["tilt_deg"],
                                   e["detector"]["tilt_dir"], survival)
    log(f"bin rates: {len(rates)} candidate orientations")

    # ---- 5. validations ------------------------------------------------
    validation = {"vertical_rock_path": val.vertical_path(terrain, tunnel)}
    log(f"validation 1: vertical rock {validation['vertical_rock_path']['rock_m']:.4f} m "
        f"(E02 {val.E02_VERTICAL_ROCK_M} m, "
        f"{'PASS' if validation['vertical_rock_path']['pass'] else 'FAIL'})")
    if not args.no_g4:
        # validate at the E02 detector position exactly (sim origin)
        sky_sw = opx.sky_map(terrain, tunnel, (0.0, 0.0, 0.0))
        validation["opacity_vs_g4_origin_local_m"] = [0.0, 0.0, 0.0]
        validation["opacity_vs_g4"] = val.opacity_vs_g4(args.g4_check, terrain,
                                                        tunnel, sky_sw)
        validation["opacity_vs_g4_survival_run"] = val.opacity_vs_g4(
            args.g4_run, terrain, tunnel, sky_sw)
        b = validation["opacity_vs_g4"]["binned_mean"]
        log(f"validation 2: binned mean |rel| median {b['median_abs_rel'] * 100:.2f}%, "
            f"{b['fraction_within_1pct'] * 100:.0f}% of {validation['opacity_vs_g4']['n_bins_used']} "
            f"bins within 1% ({'PASS' if b['pass'] else 'FAIL'})")
    with open(os.path.join(args.out, "validation.json"), "w") as f:
        json.dump(validation, f, indent=1)

    # ---- 6. ROI --------------------------------------------------------
    pts, floor_ref, ceil_ref = cov.roi_voxels(terrain, tunnel, raster,
                                              radius=args.radius,
                                              voxel=args.voxel)
    above = pts[:, 2] > ceil_ref + 1.0
    log(f"ROI: {len(pts):,} voxels within {args.radius:.0f} m of the tunnel, "
        f"{int(above.sum()):,} of them above the tunnel roof")
    np.savez_compressed(os.path.join(args.out, "coverage", "roi.npz"),
                        points=pts, floor_z=floor_ref, ceil_z=ceil_ref,
                        above_roof=above, voxel=args.voxel,
                        radius=args.radius)

    stations = {}
    per_cand = []
    for e in entries:
        c = tuple(e["sky_origin_local_m"])
        sid = e["station_id"]
        st = cov.Station(sid, c, positions[c], rates[(sid, c)],
                         e["detector"]["azimuth_y_deg"],
                         e["detector"]["tilt_deg"], e["detector"]["tilt_dir"])
        stations[sid] = st
        res = cov.evaluate_layout([st], pts, args.threshold_hz)
        s = res["summary"]
        sky = positions[c]
        acc = rates[(sid, c)]["in_acceptance"]
        per_cand.append({
            "station_id": sid, "kind": e["kind"],
            "position_itm": e["detector"]["position"],
            "azimuth_y_deg": e["detector"]["azimuth_y_deg"],
            "tilt_deg": e["detector"]["tilt_deg"],
            "tilt_dir": e["detector"]["tilt_dir"],
            "centre_local_m": e["centre_local_m"],
            "axis_bearing_deg": e.get("axis_bearing_deg"),
            "orient": e.get("orient"),
            "rate4_hz": float(rates[(sid, c)]["rate4_hz"].sum()),
            "rate_any_hz": float(rates[(sid, c)]["rate_any_hz"].sum()),
            "acceptance_sr": float(rates[(sid, c)]["d_omega_sr"][acc].sum()),
            "opacity_mwe_min": float(sky["opacity_mwe"][acc].min()),
            "opacity_mwe_median": float(np.median(sky["opacity_mwe"][acc])),
            "opacity_mwe_max": float(sky["opacity_mwe"][acc].max()),
            "n_voxels_seen": s["n_seen_any"],
            "frac_voxels_seen": s["n_seen_any"] / max(s["n_voxels"], 1),
            "n_voxels_seen_above_roof": int((res["n_stations"][above] > 0).sum()),
            "frac_voxels_seen_above_roof": float(
                (res["n_stations"][above] > 0).mean()),
            "proxy_sum": s["proxy_sum"],
        })
    log(f"per-candidate coverage done ({time.time() - t0:.0f} s)")

    # ---- 7. layouts ----------------------------------------------------
    layouts = {}
    ids = [e["station_id"] for e in entries if e["kind"] == "centreline"]
    t0_ids = [i for i in ids if "_along_t0" in i]
    # group candidates by position and pick, per position, the orientation
    # with the largest single-station coverage (a data-driven layout choice;
    # E09 will optimise properly)
    pos_of = {x["station_id"]: (round(x["centre_local_m"][0], 2),
                                round(x["centre_local_m"][1], 2))
              for x in per_cand}
    cover = {x["station_id"]: x["frac_voxels_seen_above_roof"] for x in per_cand}
    groups = {}
    for sid, p in pos_of.items():
        groups.setdefault(p, []).append(sid)
    best_any = {p: max(v, key=lambda s: cover[s]) for p, v in groups.items()}
    best_along_t0 = {p: next((s for s in v if s.endswith("along_t0")), None)
                     for p, v in groups.items()}
    best_tilted = {p: max(v, key=lambda s: cover[s])
                   for p, v in groups.items()
                   if not all(s.endswith("_t0") for s in v)}
    best_tilted = {p: s for p, s in best_tilted.items()
                   if not s.endswith("_t0") and p in
                   {pp for pp, vv in groups.items()
                    if all(x.startswith("T") for x in vv)}}
    # 2 stations: the required deepest-floor station + the untilted station
    # with the best single-station coverage in the NE half
    t0_by_pos = sorted(((p, s) for p, s in best_along_t0.items() if s),
                       key=lambda ps: -ps[0][0])
    two = ["deepest_floor_az281", t0_by_pos[len(t0_by_pos) // 2][1]]
    four = ["sw_stairs_15m_az61", "deepest_floor_az281"]
    for p in (t0_by_pos[2][0], t0_by_pos[len(t0_by_pos) // 2][0]):
        if p in best_tilted:
            four.append(best_tilted[p])
    for name, sel, desc in (
            ("2_stations", two,
             "deepest-floor station + one untilted station mid-tunnel"),
            ("4_stations_with_tilt", four,
             "sw_stairs + deepest floor + two 45-deg tilted stations")):
        sel = [i for i in sel if i in stations]
        res = cov.evaluate_layout([stations[i] for i in sel], pts,
                                  args.threshold_hz)
        s = dict(res["summary"])
        s["n_voxels_above_roof"] = int(above.sum())
        s["n_seen_any_above_roof"] = int((res["n_stations"][above] > 0).sum())
        s["n_seen_ge2_above_roof"] = int((res["n_stations"][above] >= 2).sum())
        s["n_seen_ge3_above_roof"] = int((res["n_stations"][above] >= 3).sum())
        s["frac_seen_any_above_roof"] = (
            s["n_seen_any_above_roof"] / max(s["n_voxels_above_roof"], 1))
        s["frac_seen_ge2_above_roof"] = (
            s["n_seen_ge2_above_roof"] / max(s["n_voxels_above_roof"], 1))
        s["median_stereo_deg_above_roof"] = float(
            np.median(res["max_stereo_deg"][above & (res["n_stations"] >= 2)])) \
            if (above & (res["n_stations"] >= 2)).any() else 0.0
        # coverage versus height above the tunnel roof
        hgt = pts[:, 2] - ceil_ref
        by_h = {}
        for lo, hi in ((0, 5), (5, 10), (10, 20), (20, 30), (30, 40)):
            m = above & (hgt >= lo) & (hgt < hi)
            if m.sum() == 0:
                continue
            by_h[f"{lo}-{hi}m"] = {
                "n": int(m.sum()),
                "any": int((res["n_stations"][m] > 0).sum()),
                "ge2": int((res["n_stations"][m] >= 2).sum()),
                "median_stereo_deg": float(
                    np.median(res["max_stereo_deg"][m & (res["n_stations"] >= 2)]))
                if (m & (res["n_stations"] >= 2)).any() else 0.0}
        s["by_height_above_roof"] = by_h
        layouts[name] = {"stations": sel, "description": desc, "summary": s}
        layouts[name]["stations_detail"] = [
            {x: v for x, v in zip(
                ("station_id", "azimuth_y_deg", "tilt_deg", "tilt_dir"),
                (i, stations[i].azimuth_y_deg, stations[i].tilt_deg,
                 stations[i].tilt_dir))} for i in sel]
        np.savez_compressed(
            os.path.join(args.out, "coverage", f"layout_{name}.npz"),
            points=pts, n_stations=res["n_stations"],
            max_stereo_deg=res["max_stereo_deg"], proxy=res["proxy"],
            best_rate_hz=res["best_rate_hz"], above_roof=above)
        log(f"layout {name} [{', '.join(sel)}]: "
            f"seen by >=1 {s['n_seen_any']}/{s['n_voxels']} (above roof "
            f"{s['n_seen_any_above_roof']}/{s['n_voxels_above_roof']}), "
            f">=2 {s['n_seen_ge2']}, >=3 {s['n_seen_ge3']}, "
            f"median stereo {s['median_stereo_deg']:.1f} deg")

    # threshold sensitivity of the two layouts
    for name, lay in layouts.items():
        sweep = {}
        for thr in (1e-6, 1e-5, 1e-4):
            r = cov.evaluate_layout([stations[i] for i in lay["stations"]], pts,
                                    thr)
            sweep[f"{thr:g}"] = {
                "n_seen_any_above_roof": int((r["n_stations"][above] > 0).sum()),
                "n_seen_ge2_above_roof": int((r["n_stations"][above] >= 2).sum())}
        lay["threshold_sweep_hz"] = sweep

    # tilt evidence: union of one station per centreline position, untilted
    # versus the best tilt (either side) at the same positions
    untilted = [best_along_t0[p] for p, s in best_along_t0.items() if s]
    tilted_ids = [best_tilted[p] for p in best_along_t0 if p in best_tilted]
    tilt_ev = {}
    for label, sel in (
            ("all_positions_untilted_along", untilted),
            ("all_positions_best_tilt", tilted_ids)):
        r = cov.evaluate_layout([stations[i] for i in sel], pts,
                                args.threshold_hz)
        tilt_ev[label] = {
            "n_stations": len(sel),
            "n_seen_any_above_roof": int((r["n_stations"][above] > 0).sum()),
            "n_seen_ge2_above_roof": int((r["n_stations"][above] >= 2).sum()),
            "n_voxels_above_roof": int(above.sum())}
        log(f"tilt evidence {label} ({len(sel)} stations): "
            f">=1 {tilt_ev[label]['n_seen_any_above_roof']}/{above.sum()}, "
            f">=2 {tilt_ev[label]['n_seen_ge2_above_roof']}")

    # ---- 8. candidate file and summaries -------------------------------
    C.write_candidates(os.path.join(args.out, "candidates.json"), entries,
                       info, extra_meta={
                           "spacing_m": args.spacing,
                           "auto_deepest_floor": {
                               "local_xy_m": list(auto[0]),
                               "floor_z_m": auto[1], "surface_z_m": auto[2],
                               "overburden_m": auto[3],
                               "stored_local_xy_m": [DEEPEST_STORED[0] - 217397.0,
                                                     DEEPEST_STORED[1] - 721133.0],
                               "note": ("0.25 m raster with the vertical "
                                        "envelope + margin; the stored legacy "
                                        "point sits on its 0.2 m voxel grid"),
                           },
                           "required_positions": {
                               "sw_stairs_15m_az61": {
                                   "stored": [217397.3, 721133.0]},
                               "deepest_floor_az281": {
                                   "stored_centre_itm": list(DEEPEST_STORED),
                                   "stored_azimuth_y_deg": DEEPEST_AZ}}})
    summary = {
        "experiment": "E06",
        "spec": "experiments/specs/E06_station_survey.md",
        "generated": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "config": CFG,
        "n_candidates": len(entries),
        "n_positions": len(positions),
        "centreline_length_m": info["centreline_length_m"],
        "spacing_m": args.spacing,
        "sky_bins": {"theta_max_deg": opx.THETA_MAX_DEG,
                     "step_deg": opx.BIN_DEG, "n_theta": len(th_e) - 1,
                     "n_phi": len(ph_e) - 1},
        "survival": survival.to_dict(),
        "threshold_hz": args.threshold_hz,
        "threshold_note": ("26 counts in 30 d per 3x3 deg bin; the layout "
                           "numbers scale with T"),
        "roi": {"n_voxels": int(len(pts)), "voxel_m": args.voxel,
                "radius_m": args.radius,
                "n_voxels_above_roof": int(above.sum()),
                "note": ("the ROI includes the rock below the tunnel (within "
                         "40 m); no upward-looking station can see it, so the "
                         "above-roof denominator is the meaningful one")},
        "validation": validation,
        "candidates": per_cand,
        "layouts": layouts,
        "tilt_evidence": tilt_ev,
        "figures": [],
    }

    # ---- 9. figures ---------------------------------------------------
    import survey.figures as fig
    figs = fig.make_all(args.figs, args.out, raster, entries, positions, rates,
                        stations, layouts, pts, summary)
    summary["figures"] = [os.path.relpath(p, ROOT) for p in figs]
    with open(os.path.join(args.out, "survey_summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    log(f"done in {time.time() - t0:.0f} s; figures: "
        + ", ".join(summary["figures"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())

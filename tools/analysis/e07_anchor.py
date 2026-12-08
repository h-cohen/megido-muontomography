#!/usr/bin/env python3
"""E07 Phase B / E08 — choose the multi-station void anchor (dry run).

The review (E07_r1, PI decision) moved one void anchor from E08 into E07: an
off-axis void of edge L = 3 m seen from **both** ``sw_stairs_15m_az61`` and
``T00_along_t45p``, with >= 1 m of rock cover, ideally where the two views
differ strongly.  It is the first Geant4 test of the E07 ``void_template``
R/R^T fix (Phase A issue 1) and the depth-localisation input E08 needs.

Search (all in the committed source frame, origin = the sw_stairs envelope
centre; the T00 origin is its E07 rebase shift):

1. candidate centres: the E06 ROI 1 m voxels above the tunnel roof, within
   40 m of both stations, 5-40 m from each, strictly above both stations;
2. acceptance: the straight-line 4-of-4 area (``survey.flux.acceptance_area``)
   must be > 0 in each station's *own* detector frame (the tilted one included);
3. rock: the exact-triangle rock path station -> void is X = 2.3 * metres and
   must be positive (the void is in rock, not in the tunnel);
4. cover: ``surrogate.geometry.cover_check`` on the 3 m box, >= 1 m of rock
   above and below every corner (the sim's 26-direction check is stronger;
   E03 uses the same vertical definition);
5. signal: the fractional transmission deficit of each view,
   ``1 - S(X - rho*chord)/S(X)``, and the stereo angle psi between the views.
   Score = min(deficit) * sin(psi): both views must see it, and the views
   must be different.

Only the best candidate is written as a config.  The two per-station cfgs are
the station cfg of the corresponding null plus the void lines, with the void
centre expressed in that station's own frame (the frames are pure
translations of the world, so the yaw is the same 61 deg as E02/E03).

Outputs:
    runs/E07_anchor/anchor.json                        selection + top list
    experiments/configs/E07_geom_void_anchor_<station>.cfg   per-station void

Usage:
    uv run python tools/analysis/e07_anchor.py            # select + write
    uv run python tools/analysis/e07_anchor.py --dry-run  # print only
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, os.path.join(ROOT, "tools", "geometry"))

VOID_L_M = 3.0
VOID_YAW_DEG = 61.0
RHO = 2.3                       # limestone [g/cm3] -> m.w.e. / m
COVER_MIN_M = 1.0
STATIONS = ("sw_stairs_15m_az61", "T00_along_t45p")
SURVEY = os.path.join(ROOT, "runs/E06_survey")
CONFIGS = os.path.join(ROOT, "experiments/configs")
OUT = os.path.join(ROOT, "runs/E07_anchor")
COMMITTED_DIR = os.path.join(ROOT, "data/geometry/sw_stairs_15m_az61")
R_VALID_MWE = (58.1, 105.8)     # S01 §10.4; E03 null60 may extend it


def log(msg):
    print(f"[E07 anchor] {msg}", flush=True)


def station_from_config(sid):
    """(origin in the source frame, az, tilt, tilt_dir, cfg path)."""
    p = os.path.join(CONFIGS, f"E07_{sid}.json")
    cfg = json.load(open(p))
    det = cfg["detector"]
    reb = (cfg.get("e07") or {}).get("rebase_from_committed")
    origin = np.zeros(3) if reb is None else np.asarray(reb["shift_local_m"],
                                                       float)
    return origin, float(det["azimuth_y_deg"]), float(det.get("tilt_deg", 0.0)), \
        int(det.get("tilt_dir", 1)), p


def detector_slopes(origin, az, tilt, tilt_dir, points):
    from void_detection import detector_rotation
    R = detector_rotation(az, tilt, tilt_dir)
    d = points - origin
    local = d @ R                       # = R^T d
    ok = local[:, 2] > 1e-9
    tx = np.full(len(points), np.nan)
    ty = np.full(len(points), np.nan)
    tx[ok] = local[ok, 0] / local[ok, 2]
    ty[ok] = local[ok, 1] / local[ok, 2]
    return tx, ty, local[:, 2]


def candidates_and_rays(points, stations):
    """Per station: accepted mask, distance, slit direction, X (rock path)."""
    from survey import flux as fx
    from survey.mesh import Mesh, read_tmesh

    terr = Mesh(*read_tmesh(os.path.join(COMMITTED_DIR, "terrain.tmesh")))
    tun = Mesh(*read_tmesh(os.path.join(COMMITTED_DIR, "tunnel.tmesh")))
    out = []
    for sid, (origin, az, tilt, tilt_dir, _) in stations.items():
        d = points - origin
        dist = np.linalg.norm(d, axis=1)
        u = d / np.maximum(dist, 1e-9)[:, None]
        tx, ty, upstream = detector_slopes(origin, az, tilt, tilt_dir, points)
        th_det = np.arctan(np.hypot(tx, ty))
        a4 = np.where(np.isfinite(tx),
                      fx.acceptance_area(np.nan_to_num(tx), np.nan_to_num(ty),
                                         np.nan_to_num(th_det)), 0.0)
        acc = (a4 > 0) & (dist > 4.0) & (dist < 40.0) & np.isfinite(tx)
        idx = np.nonzero(acc)[0]
        o = np.broadcast_to(origin, (len(idx), 3))
        lt = terr.inside_length(o, u[idx], dist[idx], starts_inside=True)
        tt = tun.inside_length(o, u[idx], dist[idx], starts_inside=True)
        X = np.maximum(lt - tt, 0.0) * RHO
        out.append({"station": sid, "idx": idx, "dist": dist[idx],
                    "u": u[idx], "tx": tx[idx], "ty": ty[idx],
                    "X_mwe": X, "a4_m2": a4[idx],
                    "world_theta_deg": np.degrees(np.arccos(u[idx, 2]))})
    return out, terr, tun


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--survey", default=SURVEY)
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--stations", nargs="+", default=list(STATIONS))
    ap.add_argument("--min-stereo-deg", type=float, default=25.0)
    ap.add_argument("--min-deficit", type=float, default=0.02,
                    help="minimum fractional transmission deficit per view")
    ap.add_argument("--min-x-mwe", type=float, default=20.0,
                    help="minimum rock opacity station -> void (m.w.e.)")
    ap.add_argument("--min-void-column-mwe", type=float, default=15.0,
                    help="minimum X - L*rho (the void must sit well inside rock)")
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    from survey import flux as fx
    from surrogate.geometry import BoxVoid, cover_check
    from survey.mesh import read_cfg

    summary = json.load(open(os.path.join(args.survey, "survey_summary.json")))
    surv = fx.MeasuredSurvival.from_dict(summary["survival"])

    roi = np.load(os.path.join(args.survey, "coverage", "roi.npz"))
    pts = roi["points"]
    above = roi["above_roof"]
    pts = pts[above]
    log(f"{len(pts)} above-roof ROI voxels (1 m grid, 40 m radius)")

    stations = {sid: station_from_config(sid) for sid in args.stations}
    for sid, (o, az, t, td, p) in stations.items():
        log(f"{sid}: origin {np.round(o, 3).tolist()} m, az {az:.3f}, "
            f"tilt {t:g} dir {td:+d}")
    res, terr, tun = candidates_and_rays(pts, stations)

    # joint filter: seen by every station
    common = None
    for r in res:
        m = np.zeros(len(pts), bool)
        m[r["idx"]] = True
        common = m if common is None else (common & m)
    log(f"{int(common.sum())} voxels are in the 4-of-4 acceptance of all "
        f"{len(res)} stations (4-40 m, above the station plane)")
    if not common.any():
        raise SystemExit("no common candidate: no anchor is possible")

    # per-candidate arrays for the common set
    perc = {}
    for r in res:
        pos = np.full(len(pts), -1)
        pos[r["idx"]] = np.arange(len(r["idx"]))
        perc[r["station"]] = (pos, r)

    cand = []
    for i in np.nonzero(common)[0]:
        c = pts[i]
        rec = {"centre_m": [float(v) for v in c], "views": {}}
        ok = True
        Us = []
        for sid, (o, az, t, td, p) in stations.items():
            pos, r = perc[sid]
            k = pos[i]
            if k < 0:
                ok = False
                break
            Us.append(r["u"][k])
            rec["views"][sid] = {
                "distance_m": float(r["dist"][k]),
                "X_mwe": float(r["X_mwe"][k]),
                "tx": float(r["tx"][k]), "ty": float(r["ty"][k]),
                "world_theta_deg": float(r["world_theta_deg"][k]),
            }
        if not ok:
            continue
        psi = math.degrees(math.acos(float(np.clip(np.dot(Us[0], Us[1]), -1, 1))))
        rec["stereo_deg"] = psi
        rec["centre_local_m"] = [float(v) for v in c]
        cand.append(rec)

    log(f"{len(cand)} candidates pass the acceptance/distance/stereo screen")
    if not cand:
        raise SystemExit("no candidate left after the acceptance screen")

    # cheap physical screens before the (vectorised but heavier) cover check:
    # the void must be deep in rock (X >= min X, and X - L*rho >= the void
    # column floor) and the stereo angle large
    keep = []
    for rec in cand:
        if rec["stereo_deg"] < args.min_stereo_deg:
            continue
        X = [rec["views"][s]["X_mwe"] for s in stations]
        if min(X) < args.min_x_mwe:
            continue
        if min(x - VOID_L_M * RHO for x in X) < args.min_void_column_mwe:
            continue
        keep.append(rec)
    log(f"{len(keep)} candidates pass stereo >= {args.min_stereo_deg:g} deg, "
        f"X >= {args.min_x_mwe:g} and X - L*rho >= "
        f"{args.min_void_column_mwe:g} m.w.e.")
    if not keep:
        raise SystemExit("no candidate left after the depth/stereo screens")

    # cover + signal only on the surviving set
    scored = []
    for rec in keep:
        c = np.asarray(rec["centre_m"], float)
        box = BoxVoid(c, (VOID_L_M, VOID_L_M, VOID_L_M), yaw_deg=VOID_YAW_DEG)
        above_m, below_m, worst = cover_check(box, terr, tun)
        rec["cover_m"] = {"above": float(above_m), "below": float(below_m)}
        if min(above_m, below_m) < COVER_MIN_M:
            continue
        deficits = {}
        chords = {}
        for sid, (o, az, t, td, p) in stations.items():
            u = (c - o) / np.linalg.norm(c - o)
            ch = float(box.chord(o[None, :], u[None, :])[0])
            x = rec["views"][sid]["X_mwe"]
            # a void *removes* rock, so the transmitted flux rises by
            # S(X - rho*chord)/S(X) - 1 (positive; S decreases with X)
            d = float(surv(np.array([x - RHO * ch]))[0]
                      / surv(np.array([x]))[0] - 1.0)
            chords[sid] = ch
            deficits[sid] = d
        rec["void_chord_m"] = chords
        rec["transmission_deficit"] = deficits
        if min(deficits.values()) < args.min_deficit:
            continue
        rec["score"] = float(min(deficits.values())
                             * math.sin(math.radians(rec["stereo_deg"])))
        rec["x_in_valid_range"] = all(R_VALID_MWE[0] <= rec["views"][s]["X_mwe"]
                                      <= R_VALID_MWE[1] for s in stations)
        scored.append(rec)

    log(f"{len(scored)} candidates pass the >= {COVER_MIN_M:g} m cover and "
        f"deficit >= {args.min_deficit:g} screens")
    keep = scored
    keep.sort(key=lambda r: -r["score"])
    # Prefer an anchor whose two view opacities are both inside the fitted
    # S(X) range: r0 is then evaluated where S is constrained (the void
    # column X - L*rho is still badged - it is ~7 m.w.e. lower).  The score
    # cost of the preference is a few percent (see the top list).
    in_range = [r for r in keep if r["x_in_valid_range"]]
    best = in_range[0] if in_range else keep[0]
    choice_rule = ("highest score with both view opacities inside "
                   f"{list(R_VALID_MWE)} m.w.e." if in_range else
                   "highest score (no candidate has both views in the S(X) "
                   "fitted range)")
    log(f"chosen: centre {np.round(best['centre_m'], 2).tolist()} m, stereo "
        f"{best['stereo_deg']:.1f} deg, score {best['score']:.4f}, cover "
        f"{best['cover_m']}, X "
        + ", ".join(f"{s}={best['views'][s]['X_mwe']:.1f}" for s in stations))

    payload = {
        "experiment": "E07", "stage": "E08 multi-station void anchor",
        "spec": "experiments/specs/E07_multistation.md (Amendment A)",
        "frame": "committed source frame: origin = sw_stairs envelope centre "
                 "(ITM 217397, 721133, 129.12); X east, Y north, Z up [m]",
        "void": {"shape": "box", "size_m": [VOID_L_M] * 3,
                 "yaw_deg": VOID_YAW_DEG, "material": "G4_AIR"},
        "stations": {sid: {"origin_local_m": stations[sid][0].tolist(),
                           "azimuth_y_deg": stations[sid][1],
                           "tilt_deg": stations[sid][2],
                           "tilt_dir": stations[sid][3],
                           "station_cfg": os.path.relpath(stations[sid][4], ROOT)}
                     for sid in stations},
        "search": {"n_roi_voxels_above_roof": int(len(pts)),
                   "n_in_all_acceptances": int(common.sum()),
                   "n_screened": len(cand), "n_with_cover": len(keep),
                   "min_stereo_deg": args.min_stereo_deg,
                   "min_deficit": args.min_deficit,
                   "min_x_mwe": args.min_x_mwe,
                   "min_void_column_mwe": args.min_void_column_mwe,
                   "cover_min_m": COVER_MIN_M,
                   "score": "min(transmission deficit over views) * sin(stereo)",
                   "deficit": "S(X - rho*chord)/S(X) - 1 (flux rises: rock removed)",
                   "x_valid_mwe": list(R_VALID_MWE),
                   "choice_rule": choice_rule,
                   "n_in_valid_range": len(in_range)},
        "chosen": best,
        "top": keep[:args.top],
        "criterion": ("one 3 m off-axis void seen by both stations with "
                      ">= 1 m cover; views differ most (deficit x stereo)"),
    }
    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, "anchor.json"), "w") as f:
        json.dump(payload, f, indent=1)
    log(f"wrote {os.path.relpath(os.path.join(args.out, 'anchor.json'), ROOT)}")

    # ---- per-station void cfgs (station cfg + void lines) --------------
    if not args.dry_run:
        c = np.asarray(best["centre_m"], float)
        for sid in stations:
            o, az, t, td, cfgp = stations[sid]
            local = c - o
            out = os.path.join(CONFIGS, f"E07_geom_void_anchor_{sid}.cfg")
            base = read_cfg(os.path.join(ROOT, "runs/E07_stations", sid,
                                         "terrain.cfg")) \
                if os.path.exists(os.path.join(ROOT, "runs/E07_stations",
                                               sid, "terrain.cfg")) else None
            src = os.path.join(ROOT, "runs/E07_stations", sid, "terrain.cfg")
            if base is None:
                src = os.path.join(ROOT, "configs/geometry/"
                                   "sw_stairs_15m_az61_full.cfg")
            lines = []
            with open(src) as f:
                for line in f:
                    k, sep, v = line.partition("=")
                    key = k.strip()
                    if sep and key in ("mesh", "tunnel_mesh", "det_bars_file"):
                        p = v.strip()
                        if not os.path.isabs(p):
                            p = os.path.normpath(os.path.join(
                                os.path.dirname(os.path.abspath(src)), p))
                        lines.append(f"{key} = {os.path.abspath(p)}")
                    elif sep and key.startswith("void_"):
                        continue
                    else:
                        lines.append(line.rstrip("\n"))
            lines += ["", "# ---- E08 multi-station void anchor "
                      "(tools/analysis/e07_anchor.py) ----",
                      "void_shape = box",
                      f"void_size_m = {VOID_L_M:g}",
                      "void_center_m = " + " ".join(f"{v:.6f}" for v in local),
                      f"void_rot_deg = {VOID_YAW_DEG:g}",
                      "void_material = G4_AIR",
                      "# world centre (source frame) "
                      + " ".join(f"{v:.6f}" for v in c)
                      + f"; station origin {np.round(o, 6).tolist()}"]
            with open(out, "w") as f:
                f.write("\n".join(lines) + "\n")
            log(f"wrote {os.path.relpath(out, ROOT)} (void centre "
                f"{np.round(local, 3).tolist()} m in the {sid} frame)")
    return 0


if __name__ == "__main__":
    sys.exit(main())

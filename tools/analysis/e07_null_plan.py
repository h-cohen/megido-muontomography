#!/usr/bin/env python3
"""E07 Phase B - per-station Geant4 null run plan (dry run).

Reads the layout choice (``runs/E07_layouts/layouts.json``) and the union of
its stations, then for every station:

* builds the standard generator window: the site-frame ``(theta, phi)``
  rectangle that contains every sky bin the station's own (tilted) frame
  accepts (4-of-4 acceptance ``tan(theta_det) <= ~1.02``), from the E06
  per-bin acceptance, plus one 3 deg bin of margin;
* integrates ``Phi_window`` with the same quadrature as the C++ generator
  (``survey.window.window_flux_integral``);
* aggregates the E06 expected 4-of-4 rate into 3 deg x 3 deg *detector-frame*
  bins (the analysis grid; for a tilted station a world-frame bin is not a
  detector bin) and computes the detected tracks per generated event
  ``p = rate_bin / (Phi_window * A_disk)``;
* sizes N so that every *reachable* bin (expected rate >= ``--rate-floor``,
  default 1e-6 Hz - the lowest threshold E06 ever used, 2.6 truth counts in
  30 d) gets >= 50 tracks, i.e. ``N = 50 / min p``, floored at 3e6 (the
  spec's order of magnitude);
* converts N to hours at the plan thread count with the pilot-measured
  ms/event (linear thread scaling, as in E03) and to GB with 55 B/event;
* checks the caps (40 h at 32 threads, 20 GB) and, if over, proposes a
  prioritised subset (stations ranked by their marginal layout score).

Writes ``runs/E07_layouts/null_plan.json`` and one position-config-schema file
per station under ``experiments/configs/E07_<station_id>.json`` (position in
ITM, azimuth, tilt, the E06 candidate provenance and whether the station can
be built today from the committed geometry products).

No Geant4, no launch.  ~30 s (it loads only the union's E06 sky maps).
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

SURVEY = os.path.join(ROOT, "runs/E06_survey")
OUT = os.path.join(ROOT, "runs/E07_layouts")
LAYOUTS = os.path.join(OUT, "layouts.json")
CONFIGS = os.path.join(ROOT, "experiments/configs")
COMMITTED_CFG = "configs/geometry/sw_stairs_15m_az61_full.cfg"
DEFAULT_MS8 = None
from analysis.disk_radius import read_cfg_disk_radius_m   # noqa: E402
# generation disk radius: from the committed station cfg (no literal; E10)
DISK_R_M = read_cfg_disk_radius_m("configs/geometry/sw_stairs_15m_az61_full.cfg")
A_DISK_CM2 = math.pi * (DISK_R_M * 100.0) ** 2
BYTES_PER_EVENT = 55.0                  # E03 measured (null60)
# committed station products (data/geometry/<dir>/), in the sw_stairs frame
COMMITTED = ("sw_stairs_15m_az61", "deepest_floor_az281")
COMMITTED_POS = ((0.3, 0.0), (23.19, 13.66))
BIN_DEG = 3.0
TRACKS_PER_BIN = 50.0
N_FLOOR = 3.0e6
RATE_FLOORS = (1.0e-6, 1.0e-5, 1.0e-4)


def _buildable(station):
    """True when the station can be built from *committed* geometry products.

    The committed products are the two stored positions only.  A station that
    has already been rebased (``runs/E07_stations/<id>`` exists) is *not*
    "buildable from committed products": its config must keep the rebase
    block so the rebaser and the anchor tool can recompute the shift.
    """
    x, y = float(station.origin[0]), float(station.origin[1])
    return min(math.hypot(x - a, y - b) for a, b in COMMITTED_POS) < 0.5


def _already_rebased(station):
    return os.path.exists(os.path.join(ROOT, "runs/E07_stations", station.id))


def _read_cfg(path):
    """Flat ``key = value`` reader (the sim cfg format)."""
    out = {}
    with open(os.path.join(ROOT, path) if not os.path.isabs(path) else path) as f:
        for line in f:
            line = line.split("#", 1)[0]
            if "=" not in line:
                continue
            k, v = line.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def log(msg):
    print(f"[E07 null] {msg}", flush=True)


# ------------------------------------------------------------------ windows

def acceptance_window(sky, rates, margin_deg=BIN_DEG):
    """Site-frame (theta, phi) rectangle containing every accepted sky bin.

    The E06 sky map is capped at theta <= 81 deg (``opacity.THETA_MAX_DEG``),
    so the generator window is capped there too: the simulation and the
    analytic model then cover exactly the same directions.  The part of a
    tilted station's acceptance above 81 deg of world zenith is outside the
    E06 map and is *not* generated (documented limitation, E06 §2).
    """
    acc = rates["in_acceptance"]
    i, j = np.nonzero(acc)
    th_e = sky["theta_edges_deg"]
    ph_e = sky["phi_edges_deg"]
    th_cap = float(th_e[-1])
    th0, th1 = float(th_e[i.min()]), float(th_e[i.max() + 1])
    js = sorted(set(j.tolist()))
    if len(js) * BIN_DEG >= 360.0 - 1e-9:
        return (max(0.0, th0 - margin_deg), min(th_cap, th1 + margin_deg),
                0.0, 360.0)
    # minimal circular interval covering the accepted phi bins
    js_sorted = np.array(js)
    gaps = np.diff(np.concatenate([js_sorted, [js_sorted[0] + len(ph_e) - 1]]))
    k = int(np.argmax(gaps))                     # starts after the largest gap
    order = np.roll(js_sorted, -(k + 1))
    j_lo, j_hi = int(order[0]), int(order[-1])
    if j_lo <= j_hi:
        ph0, ph1 = ph_e[j_lo], ph_e[j_hi + 1]
    else:                                        # wraps through 0 deg
        ph0, ph1 = ph_e[j_lo], ph_e[j_hi + 1] + 360.0
    th0 = max(0.0, th0 - margin_deg)
    th1 = min(th_cap, th1 + margin_deg)
    ph0 -= margin_deg
    ph1 += margin_deg
    if ph1 - ph0 >= 360.0:
        return th0, th1, 0.0, 360.0
    if ph1 > 360.0:
        # keep a non-wrapping rectangle: shift the whole range down
        shift = ph1 - 360.0
        ph0 -= shift
        ph1 -= shift
    return float(th0), float(th1), float(max(ph0, 0.0)), float(min(ph1, 360.0))


def detector_bin_flux(sky, rates, az, tilt, tilt_dir):
    """Sum the generated flux into 3 deg x 3 deg detector-frame bins.

    The fraction of *generated* events in a bin is ``flux_bin / Phi_window``
    (the disk area cancels), which is the E03 convention for "tracks per
    3 deg bin".  Only bins that contain at least one accepted sky bin are
    counted as reachable.
    """
    from survey import flux as fx
    from survey import opacity as opx

    u = sky["u"].reshape(-1, 3)
    th_det, ph_det = opx.detector_angles(
        opx.to_detector_frame(u, az, tilt, tilt_dir))
    th = np.degrees(th_det)
    ph = np.degrees(ph_det) % 360.0
    i = np.clip((th / BIN_DEG).astype(int), 0, int(90 / BIN_DEG) - 1)
    j = np.clip((ph / BIN_DEG).astype(int), 0, int(360 / BIN_DEG) - 1)
    n_i, n_j = int(90 / BIN_DEG), int(360 / BIN_DEG)
    d_omega = fx.bin_solid_angle(np.radians(sky["theta_edges_deg"]),
                                 np.radians(sky["phi_edges_deg"]))
    flux_bin = (fx.bin_intensity(sky["theta_edges_deg"])[:, None]
                * d_omega).reshape(-1)
    acc = rates["in_acceptance"].reshape(-1)
    out = np.zeros(n_i * n_j)
    np.add.at(out, (i * n_j + j)[acc], flux_bin[acc])
    return out.reshape(n_i, n_j)


def detector_bin_tracks(sky, rates, az, tilt, tilt_dir):
    """Sum the expected rate into 3 deg x 3 deg detector-frame bins."""
    from survey import opacity as opx

    u = sky["u"].reshape(-1, 3)
    th_det, ph_det = opx.detector_angles(
        opx.to_detector_frame(u, az, tilt, tilt_dir))
    th = np.degrees(th_det)
    ph = np.degrees(ph_det) % 360.0
    i = np.clip((th / BIN_DEG).astype(int), 0, int(90 / BIN_DEG) - 1)
    j = np.clip((ph / BIN_DEG).astype(int), 0, int(360 / BIN_DEG) - 1)
    n_i, n_j = int(90 / BIN_DEG), int(360 / BIN_DEG)
    flat = i * n_j + j
    rate = rates["rate4_hz"].reshape(-1)
    acc = rates["in_acceptance"].reshape(-1)
    out = np.zeros(n_i * n_j)
    np.add.at(out, flat[acc], rate[acc])
    return out.reshape(n_i, n_j), (i.reshape(sky["u"].shape[:-1]),
                                   j.reshape(sky["u"].shape[:-1]))


# --------------------------------------------------------------------- plan

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--layouts", default=LAYOUTS)
    ap.add_argument("--survey", default=SURVEY)
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--configs", default=CONFIGS)
    ap.add_argument("--rate-floor-hz", type=float, default=1.0e-6)
    ap.add_argument("--ms-event-8", type=float, default=None,
                    help="pilot-measured ms/event at 8 threads (required "
                         "unless --pilot-json exists)")
    ap.add_argument("--pilot-json", default=os.path.join(
        ROOT, "runs/E07_pilot_null_t45/timing.json"))
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--hour-cap", type=float, default=40.0)
    ap.add_argument("--gb-cap", type=float, default=20.0)
    args = ap.parse_args()

    from survey import coverage as cov
    from surrogate.window import Window, window_flux_integral

    lay = json.load(open(args.layouts))
    union = []
    for name, L in lay["layouts"].items():
        for sid in L["stations"]:
            if sid not in union:
                union.append(sid)
    log(f"{len(union)} unique stations in the union of "
        f"{len(lay['layouts'])} layouts")

    ms8 = args.ms_event_8
    pilot = None
    if ms8 is None and os.path.exists(args.pilot_json):
        pilot = json.load(open(args.pilot_json))
        ms8 = pilot.get("ms_per_event_8_threads")
    if ms8 is None:
        raise SystemExit("no pilot cost: pass --ms-event-8 or run the pilot")
    ms32 = ms8 / (args.threads / 8.0)

    stations = cov.load_stations(args.survey, station_ids=union)
    cand = {e["station_id"]: e for e in
            json.load(open(os.path.join(args.survey, "candidates.json")))[
                "candidates"]}

    per = []
    for sid in union:
        st = stations[sid]
        sky, rates = st.sky, st.rates
        th0, th1, ph0, ph1 = acceptance_window(sky, rates)
        win = Window(th0, th1, ph0, ph1)
        phi = window_flux_integral(win)
        det, _ = detector_bin_tracks(sky, rates, st.azimuth_y_deg,
                                     st.tilt_deg, st.tilt_dir)
        p = det / (phi * A_DISK_CM2)
        gen = detector_bin_flux(sky, rates, st.azimuth_y_deg, st.tilt_deg,
                                st.tilt_dir) / phi
        gen_pos = gen > 0
        rate_bin = p * phi * A_DISK_CM2      # = expected 4-of-4 rate [Hz]
        n50 = {}
        for floor in RATE_FLOORS:
            reach = rate_bin >= floor
            n50[f"rate_ge_{floor:g}_hz"] = {
                "n_bins": int(reach.sum()),
                "N_for_50_per_bin": float(TRACKS_PER_BIN / p[reach].min())
                if reach.any() else None}
        # primary reachability: the E06 visibility cut (26 truth counts in
        # 30 d); the strict N is the largest of the three floors
        reach = rate_bin >= args.rate_floor_hz
        if not reach.any():
            log(f"WARNING: {sid} has no reachable bin")
            continue
        pmin = float(p[reach].min())
        n_req = TRACKS_PER_BIN / pmin
        i, j = np.unravel_index(np.argmin(np.where(reach, p, np.inf)), p.shape)
        n_accepted = int((rates["in_acceptance"] > 0).sum())
        per.append({
            "station_id": sid,
            "centre_local_m": [round(float(v), 3) for v in st.origin],
            "itm": cand[sid]["detector"]["position"],
            "azimuth_y_deg": float(st.azimuth_y_deg),
            "tilt_deg": float(st.tilt_deg),
            "tilt_dir": int(st.tilt_dir),
            "window": {"theta_min_deg": win.theta_min_deg,
                       "theta_max_deg": win.theta_max_deg,
                       "phi_min_deg": win.phi_min_deg,
                       "phi_max_deg": win.phi_max_deg},
            "phi_window_cm2_s": float(phi),
            "n_det_bins_accepted": n_accepted,
            "n_det_bins_reachable": int(reach.sum()),
            "rate_floor_hz": float(args.rate_floor_hz),
            "p_min_per_event": pmin,
            "min_bin": {"theta_det_deg": (i + 0.5) * BIN_DEG,
                        "phi_det_deg": (j + 0.5) * BIN_DEG,
                        "rate_hz": float(rate_bin[i, j])},
            "N_50_by_rate_floor": n50,
            "N_for_50_per_bin": float(n_req),
            "N_for_50_generated_per_bin": float(
                TRACKS_PER_BIN / gen[gen_pos].min()),
            "p_generated_min": float(gen[gen_pos].min()),
            "N_strict": float(max(N_FLOOR, math.ceil(n_req / 1e5) * 1e5)),
            "hours_strict": float(max(N_FLOOR, math.ceil(n_req / 1e5) * 1e5))
            * ms32 / 3.6e6,
            "GB_strict": float(max(N_FLOOR, math.ceil(n_req / 1e5) * 1e5))
            * BYTES_PER_EVENT / 1e9,
            "buildable_today": _buildable(st),
            "needs_rebase": not _buildable(st),
            "_p": p, "_rate_bin": rate_bin,
        })
        log(f"{sid}: window th [{win.theta_min_deg:.0f},"
            f"{win.theta_max_deg:.0f}] ph [{win.phi_min_deg:.0f},"
            f"{win.phi_max_deg:.0f}] Phi {phi:.3e}; "
            f"{int(reach.sum())}/{n_accepted} reachable bins; "
            f"N50 {n_req / 1e6:.2f}e6 -> strict "
            f"{per[-1]['hours_strict']:.0f} h at {args.threads} threads")

    # ---- rebase geometry: the exact shift of the envelope centre ------
    # E06 centre_local_m is the untilted-equivalent envelope centre in the
    # source station frame (origin = the committed sw_stairs envelope centre,
    # ITM 217397, 721133, 129.12).  A tilted station's centre is z_half(tilt)
    # - z_half(0) higher so the tunnel floor keeps its world height; that
    # raise is part of the shift, and the mesh translation is -shift.
    sys.path.insert(0, os.path.join(ROOT, "tools", "geometry"))
    from build_geometry import envelope_extent
    src_kv = _read_cfg(COMMITTED_CFG)
    src_origin = [float(src_kv["origin_x"]), float(src_kv["origin_y"]),
                  float(src_kv["origin_z"])]
    half = [float(src_kv["det_envelope_half_x"]),
            float(src_kv["det_envelope_half_y"]),
            float(src_kv["det_envelope_half_z"])]

    # ---- priority: marginal layout score (leave-one-out) -------------
    sys.path.insert(0, os.path.join(ROOT, "tools", "analysis"))
    import e07_layouts as laymod

    S = laymod.Scorer(os.path.join(args.out, "prep.npz"))
    marg = {}
    for name, L in lay["layouts"].items():
        Lk = [S.index[s] for s in L["stations"]]
        f0 = S.metrics(Lk)["F"]
        for k, a in enumerate(Lk):
            f1 = S.metrics(Lk[:k] + Lk[k + 1:])["F"] if len(Lk) > 1 else 0.0
            marg[S.ids[a]] = max(marg.get(S.ids[a], 0.0), f0 - f1)
    for r in per:
        r["marginal_layout_F"] = float(marg.get(r["station_id"], 0.0))
        r["in_layouts"] = [name for name, L in lay["layouts"].items()
                           if r["station_id"] in L["stations"]]
    order = sorted(per, key=lambda r: -r["marginal_layout_F"])

    # ---- plan A: strict 50 tracks per reachable bin ------------------
    strict_h = sum(r["hours_strict"] for r in per)
    strict_gb = sum(r["GB_strict"] for r in per)
    log(f"strict (>=50 tracks per reachable bin, rate>={args.rate_floor_hz:g}"
        f" Hz): {strict_h:.0f} h, {strict_gb:.1f} GB at {args.threads} "
        f"threads -> {'FITS' if strict_h <= args.hour_cap else 'OVER CAP'}")

    # ---- plan B: the spec's N = 3e6 per station, as many as fit ------
    cap_events = args.hour_cap * 3.6e6 / ms32
    hpb = N_FLOOR * ms32 / 3.6e6            # hours per 3e6-event station
    keep, hh, gg = [], 0.0, 0.0
    for r in order:
        if hh + hpb <= args.hour_cap and gg + N_FLOOR * BYTES_PER_EVENT / 1e9 \
                <= args.gb_cap:
            keep.append(r)
            hh += hpb
            gg += N_FLOOR * BYTES_PER_EVENT / 1e9
    spec = {"N": N_FLOOR, "stations": [r["station_id"] for r in keep],
            "hours": hh, "GB": gg, "hours_per_station": hpb,
            "fits_cap": True,
            "dropped": [r["station_id"] for r in per if r not in keep],
            "rule": "spec N = 3e6 per station; stations added in descending "
                    "marginal layout score until the 40 h / 20 GB cap binds"}
    for r in per:
        Np = N_FLOOR if r in keep else 0.0
        tracks = Np * r["_p"]
        px = r["_p"] > 0
        r["spec_N"] = Np
        r["spec_hours"] = Np * ms32 / 3.6e6
        r["spec_GB"] = Np * BYTES_PER_EVENT / 1e9
        r["spec_frac_bins_ge50"] = float((tracks[px] >= TRACKS_PER_BIN).mean())
        r["spec_frac_bins_ge10"] = float((tracks[px] >= 10).mean())
        r["spec_tracks_per_bin_pct"] = {
            f"p{q}": float(np.percentile(tracks[px], q))
            for q in (5, 25, 50, 75, 95)} if px.any() else {}
        r["spec_rate_threshold_for_50_hz"] = (
            TRACKS_PER_BIN * r["phi_window_cm2_s"] * A_DISK_CM2 / Np
            if Np else None)
    log(f"spec plan (N=3e6): {len(keep)}/{len(per)} stations, {hh:.1f} h, "
        f"{gg:.2f} GB; 50 tracks/bin at rate >= "
        f"{keep[0]['spec_rate_threshold_for_50_hz']:.1e} Hz")
    log("  per station, fraction of accepted bins with >=50 tracks at 3e6: "
        + ", ".join(f"{r['station_id']}={r['spec_frac_bins_ge50']:.2f}"
                    for r in per))

    tot_h = strict_h
    tot_gb = strict_gb
    subset = spec
    del cap_events

    for r in per:
        r.pop("_p", None)
        r.pop("_rate_bin", None)
    payload = {
        "experiment": "E07",
        "stage": "Phase B null plan (dry run)",
        "spec": "experiments/specs/E07_multistation.md",
        "layouts": os.path.relpath(args.layouts, ROOT),
        "generator": {
            "disk_radius_m": DISK_R_M, "disk_area_cm2": A_DISK_CM2,
            "window": "site-frame (theta, phi) rectangle containing every "
                      "accepted bin + 1 bin (3 deg) margin",
            "normalisation": "p_bin = rate_bin / (Phi_window * A_disk); "
                             "tracks_bin = N p_bin",
            "tracks_per_bin_target": TRACKS_PER_BIN,
            "N_floor": N_FLOOR,
            "rate_floor_hz": args.rate_floor_hz,
        },
        "cost": {"ms_per_event_8_threads": ms8,
                 "ms_per_event_at_plan_threads": ms32,
                 "threads": args.threads,
                 "bytes_per_event": BYTES_PER_EVENT,
                 "source": ("pilot " + os.path.relpath(args.pilot_json, ROOT))
                 if pilot else "command line",
                 "pilot": pilot},
        "stations": per,
        "totals_strict": {"hours": tot_h, "GB": tot_gb,
                          "hour_cap": args.hour_cap, "gb_cap": args.gb_cap,
                          "fits_cap": bool(tot_h <= args.hour_cap
                                           and tot_gb <= args.gb_cap)},
        "plan_spec_N_3e6": subset,
        "recommended": ("strict" if tot_h <= args.hour_cap else
                        "spec_N_3e6"),
    }
    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, "null_plan.json"), "w") as f:
        json.dump(payload, f, indent=1)
    log(f"wrote {os.path.relpath(os.path.join(args.out, 'null_plan.json'), ROOT)}")

    # ---- station configs (position-config schema + tilt) -------------
    os.makedirs(args.configs, exist_ok=True)
    for r in per:
        dz = (envelope_extent(half, r["tilt_deg"])[1]
              - envelope_extent(half, 0.0)[1])
        # 1e-6 m: the rebaser checks that this shift reproduces the ITM
        # position exactly (the E06 raster itself is 0.25 m, so this is far
        # below the siting precision)
        shift = [round(float(r["centre_local_m"][0]), 6),
                 round(float(r["centre_local_m"][1]), 6),
                 round(float(r["centre_local_m"][2]) + dz, 6)]
        cfg = {
            "_comment": "E07 Phase B null station: position-config schema of "
                        "build_geometry.py / build_tilt_station.py, plus the "
                        "tilt keys the E07 sim reads (det_tilt_deg, "
                        "det_tilt_dir).  Generated by "
                        "tools/analysis/e07_null_plan.py from the E06 "
                        "candidate survey.",
            "dem_cell": 1.0,
            "crop_half": 250.0,
            "tunnel_voxel": 0.2,
            "rock_material": "limestone",
            "rock_density": 2.3,
            "detector": {
                # the ITM position is the source origin + the (1 mm-rounded)
                # shift, so the cfg is internally exact: no sub-mm mismatch
                # between the recorded position and the rebase transform
                "position": ([round(src_origin[0] + shift[0], 3),
                              round(src_origin[1] + shift[1], 3)]
                             if not r["buildable_today"] else r["itm"]),
                "azimuth_y_deg": r["azimuth_y_deg"],
                "tilt_deg": r["tilt_deg"],
                "tilt_dir": r["tilt_dir"],
                "_where": (f"E06 candidate {r['station_id']}; local "
                           f"{r['centre_local_m']} m from the sw_stairs "
                           "origin; E07 Phase B layout station"),
            },
            "e07": {
                "campaign": "E07 Phase B null",
                "station_id": r["station_id"],
                "generator_window": r["window"],
                "N": r["spec_N"],
                "hours_at_32_threads": r["spec_hours"],
                "GB": r["spec_GB"],
                "buildable_from_committed_products": r["buildable_today"],
                "station_built": _already_rebased(st),
                "rebase_from_committed": None if r["buildable_today"] else {
                    "source": "data/geometry/sw_stairs_15m_az61",
                    "source_cfg": COMMITTED_CFG,
                    # relative to the committed source envelope centre (ITM
                    # 217397, 721133, 129.12 = the cfg origin_*): the E06
                    # candidate coordinates are in that frame (x/y are the
                    # raster offsets from the origin), and z is the untilted-
                    # equivalent centre, so the tilt raise is added here.
                    "shift_local_m": shift,
                    "centre_local_m": r["centre_local_m"],
                    "tilt_centre_raise_m": dz,
                    "new_frame_origin_itm_m": [round(src_origin[0] + shift[0], 6),
                                               round(src_origin[1] + shift[1], 6),
                                               round(src_origin[2] + shift[2], 6)],
                    "note": "no LiDAR rebuild needed: the committed terrain/"
                            "tunnel meshes are translated by -shift and the "
                            "bars are rebuilt at the cfg azimuth/tilt "
                            "(build_geometry.bar_corners + det_rotation).  "
                            "Exact rigid transform, gated by the ray-trace "
                            "identity in tools/geometry/rebase_station.py.  "
                            "The E06 stored sw_stairs entry sits 0.3 m east "
                            "of the committed products (stored config vs "
                            "legacy build); the station ITM position is the "
                            "absolute one, so only raster offsets are used "
                            "here.",
                },
            },
        }
        p = os.path.join(args.configs, f"E07_{r['station_id']}.json")
        # keep the r1 gate artefacts that other stages add to the same file
        # (overburden badge, fixed seeds) when regenerating the position data
        if os.path.exists(p):
            old_cfg = json.load(open(p))
            old_e07 = old_cfg.get("e07") or {}
            for k in ("overburden_badge", "seeds", "seeds_rule", "run_tags"):
                if k in old_e07:
                    cfg["e07"][k] = old_e07[k]
        with open(p, "w") as f:
            json.dump(cfg, f, indent=2)
    log(f"wrote {len(per)} station configs under "
        f"{os.path.relpath(args.configs, ROOT)}/E07_*.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())

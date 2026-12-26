#!/usr/bin/env python3
"""Digitise one E01 full-geometry simulation and reconstruct tracks.

Usage:
    uv run python tools/analysis/digitise_reco.py runs/E01_pilot_full_tunnel_on/sim/megiddo_rock.root \
        --config configs/digitisation/position3_v1.yaml \
        --bars data/geometry/sw_stairs_15m_az61/detector_bars.csv \
        -o runs/E01_pilot_full_tunnel_on/digi

Writes `<out>/digitisation_summary.json` and `<out>/tracks.npz`.

`tracks.npz` is one row per event of the simulation `events` ntuple (event id
join) and carries the truth columns, the per-layer digitised hits and the
reconstructed direction (NaN where no track).  The exposure is read from the
run's own `summary.txt` (review r1 issue 5: R5 has its own).
"""

import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)

import digitisation as dg  # noqa: E402

TRUTH_COLUMNS = ("theta_true_deg", "phi_true_deg", "theta0_deg", "phi0_deg",
                 "E0_GeV", "Ekin_entry_GeV", "rock_before_m", "tunnel_before_m",
                 "opacity_before_mwe", "lx_entry_m", "ly_entry_m", "pdg")
# Columns that only later simulations write (E02 Amendment A: generation
# disk-frame radius, for the nested disk check).  Copied when present so that
# older runs stay loadable.
OPTIONAL_COLUMNS = ("gen_disk_r_m",)


def write_tracks(path, data, cl, tracks, summary, cfg):
    """One row per ntuple event: truth, per-layer hits and the track."""
    ev = data["events"]
    out = {"event": np.asarray(ev["event"], dtype=np.int64)}
    for c in TRUTH_COLUMNS:
        out[c] = np.asarray(ev[c], dtype=np.float32)
    for c in OPTIONAL_COLUMNS:
        if c in ev:
            out[c] = np.asarray(ev[c], dtype=np.float32)
    n_layers = cl.n_layers
    out["n_layers_phys"] = (cl.n_phys > 0).sum(axis=1).astype(np.int8)
    # layers actually crossed by the PRIMARY muon (pathlen_cm > 0); the
    # any-light count above also counts delta-ray-only layers
    lay = np.asarray(data["bars"]["layer"], dtype=int)
    plen = (np.asarray(data["bars"]["pathlen_cm"], dtype=float)
            if "pathlen_cm" in data["bars"] else np.zeros(len(lay)))
    ev_ids = np.asarray(ev["event"], dtype=np.int64)
    o = np.argsort(ev_ids, kind="stable")
    pos = np.clip(np.searchsorted(ev_ids[o], np.asarray(data["bars"]["event"],
                                                       dtype=np.int64)),
                  0, max(len(ev_ids) - 1, 0))
    own = o[pos]
    prim = np.zeros((len(ev_ids), n_layers), dtype=np.int32)
    ok = plen > 0
    np.add.at(prim, (own[ok], lay[ok]), 1)
    out["n_layers_primary"] = (prim > 0).sum(axis=1).astype(np.int8)
    out["n_layers"] = tracks.n_layers.astype(np.int8)
    out["has_track"] = tracks.has_track.astype(np.uint8)
    out["signal_all"] = (tracks.has_track & cl.has_signal.all(axis=1)).astype(np.uint8)
    out["light_all"] = (tracks.has_track & cl.has_light.all(axis=1)).astype(np.uint8)
    out["mip_all"] = dg.mip_cut_mask(cl, tracks, cfg).astype(np.uint8)
    out["clean_all"] = (tracks.has_track & cl.pair_ok.all(axis=1)
                        & cl.has_signal.all(axis=1)).astype(np.uint8)
    out["no_single_all"] = (tracks.has_track & (cl.n_hits >= 2).all(axis=1)
                            & cl.has_signal.all(axis=1)).astype(np.uint8)
    for c in ("theta_deg", "phi_deg", "sx", "sy", "x_at_z0", "y_at_z0"):
        out[c] = np.asarray(getattr(tracks, c), dtype=np.float32)
    for i in range(n_layers):
        out[f"x_reco_L{i}"] = cl.x[:, i].astype(np.float32)
        out[f"u_true_L{i}"] = cl.u_true[:, i].astype(np.float32)
        out[f"q_tot_L{i}"] = cl.q_tot[:, i].astype(np.float32)
        out[f"r_L{i}"] = cl.sharing_r[:, i].astype(np.float32)
        out[f"mult_L{i}"] = cl.mult[:, i].astype(np.int8)
        out[f"pair_ok_L{i}"] = cl.pair_ok[:, i].astype(np.uint8)
        out[f"has_signal_L{i}"] = cl.has_signal[:, i].astype(np.uint8)
        out[f"has_light_L{i}"] = cl.has_light[:, i].astype(np.uint8)
        out[f"n_phys_L{i}"] = cl.n_phys[:, i].astype(np.int8)
        out[f"extra_L{i}"] = cl.extra[:, i].astype(np.int8)
    meta = {
        "exposure_s": summary.get("exposure_s"),
        "events_generated": summary.get("events_generated"),
        "flux_integral_cm2_s": summary.get("flux_integral_cm2_s"),
        "disk_area_cm2": summary.get("disk_area_cm2"),
        "branch_mode": summary["inputs"]["branch_mode"],
        "phase_offset_cm": summary["inputs"]["phase_offset_cm"],
        "seed": summary["inputs"]["seed"],
        "sim": summary["inputs"]["sim"],
        "config": summary["inputs"]["config"],
    }
    np.savez(path, **out, meta=np.array([json.dumps(meta)]))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sim", help="simulation output with events/bars ntuples")
    ap.add_argument("--config", default=os.path.join(
        ROOT, "configs/digitisation/position3_v1.yaml"))
    ap.add_argument("--bars", default=None,
                    help="detector_bars.csv (validates the apex_up parity)")
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--branch-mode", choices=("as_fitted", "continuous"),
                    default=None,
                    help="override position.branch_mode (as_fitted = measured "
                         "formula exactly; continuous = branches aligned at "
                         "equal sharing)")
    ap.add_argument("--phase-offset-cm", type=float, default=None,
                    help="uniform absolute-phase offset on every layer "
                         "(calibration systematic; review r1: -0.81)")
    ap.add_argument("--efficiency-0p95", action="store_true",
                    help="use the 0.95 per-layer efficiency variant")
    ap.add_argument("--flag-floor-adc", type=float, default=0.0,
                    help="extra per-channel charge threshold [ADC] over the "
                         "3-sigma cut (measured DAQ flag ~3.0-3.4 kADC total, "
                         "i.e. ~1050 ADC above the 2144 ADC pedestal)")
    ap.add_argument("--gain-spread", type=float, default=0.0,
                    help="relative per-channel gain s.d. (cafeteria: 0.068)")
    ap.add_argument("--pedestal-neighbour", action="store_true",
                    help="accept a neighbour of a single flag at 3 sigma of "
                         "its own channel (cafeteria METHOD §3.3)")
    ap.add_argument("--edge-delete-single", action="store_true",
                    help="delete single-bar hits in bar 0 / bar n_bars-1 "
                         "(measured offline selection, T03 §7)")
    ap.add_argument("--det-tilt-deg", type=float, default=None,
                    help="station tilt about the detector X axis [deg] "
                         "(E07; default: geometry.det_tilt_deg, else 0)")
    ap.add_argument("--det-tilt-dir", type=int, default=None, choices=(1, -1),
                    help="tilt towards +Y (+1) or -Y (-1) (default: "
                         "geometry.det_tilt_dir, else +1)")
    ap.add_argument("--sigma-hit-mm", type=float, default=0.0,
                    help="Gaussian smearing of the layer hit positions [mm] "
                         "(E10; default 0 = bit-identical to the unsmeared "
                         "chain)")
    ap.add_argument("--sigma-hit-total-mm", type=float, default=None,
                    help="E10: target TOTAL hit resolution [mm]; the added "
                         "smearing is sqrt(total^2 - intrinsic^2) "
                         "(requires --sigma-intr-mm; overrides --sigma-hit-mm)")
    ap.add_argument("--sigma-intr-mm", type=float, default=None,
                    help="intrinsic sim hit resolution [mm], measured from the "
                         "null (position_vs_truth rms)")
    ap.add_argument("--keyed-rng", action="store_true",
                    help="E10: event-keyed RNG for the digitiser and the "
                         "smearing (paired null/void runs digitise identically "
                         "where the simulation is identical); default off = "
                         "the historical stream, bit-identical")
    ap.add_argument("--det-azimuth-deg", type=float, default=None,
                    help="detector azimuth_y [deg] (default: the config's)")
    ap.add_argument("--summary", default=None,
                    help="run summary.txt (default <sim>.summary.txt)")
    ap.add_argument("-o", "--out", default=None, help="output directory")
    args = ap.parse_args()

    cfg = dg.load_config(args.config)
    if args.bars:
        meta = dg.load_bars_meta(args.bars)
        bad = [k for k, v in meta.items() if v != dg.apex_up_of(cfg, k[1])]
        if bad:
            raise SystemExit(f"{args.bars}: apex_up rule {cfg['geometry']['apex_up_rule']} "
                             f"fails for {bad[:5]}")
        cfg["geometry"]["apex_up_source"] = (
            f"{args.bars} ({len(meta)} bars, rule verified)")
    if args.branch_mode:
        cfg["position"]["branch_mode"] = args.branch_mode
    if args.phase_offset_cm is not None:
        cfg["position"]["phase_offset_cm"] = args.phase_offset_cm
    if args.efficiency_0p95:
        cfg["efficiency"]["per_layer"] = list(cfg["efficiency"]["variant_0p95"])
    if args.det_azimuth_deg is not None:
        cfg["geometry"]["det_azimuth_y_deg"] = float(args.det_azimuth_deg)
    if args.sigma_hit_total_mm is not None:
        if args.sigma_intr_mm is None:
            raise SystemExit("--sigma-hit-total-mm needs --sigma-intr-mm")
        args.sigma_hit_mm = dg.sigma_add_mm(args.sigma_hit_total_mm,
                                            args.sigma_intr_mm)
    if args.det_tilt_deg is not None:
        cfg["geometry"]["det_tilt_deg"] = float(args.det_tilt_deg)
    if args.det_tilt_dir is not None:
        cfg["geometry"]["det_tilt_dir"] = int(args.det_tilt_dir)

    run = dg.read_run_summary(args.summary or args.sim)
    data = dg.read_sim(args.sim)
    cl = dg.digitise(data["events"], data["bars"], cfg, seed=args.seed,
                     flag_floor_adc=args.flag_floor_adc,
                     gain_spread=args.gain_spread,
                     pedestal_neighbour=args.pedestal_neighbour,
                     edge_delete_single=args.edge_delete_single,
                     keyed=args.keyed_rng)
    dg.smear_hits(cl, args.sigma_hit_mm, seed=args.seed,
                  event_ids=data["events"]["event"] if args.keyed_rng else None)
    tracks = dg.reconstruct(cl, cfg)
    summary = dg.summarise(data["events"], data["bars"], cl, tracks, cfg)
    summary["inputs"] = {
        "sim": os.path.relpath(os.path.abspath(args.sim), ROOT),
        "config": os.path.relpath(os.path.abspath(args.config), ROOT),
        "branch_mode": cfg["position"].get("branch_mode"),
        "phase_offset_cm": cfg["position"].get("phase_offset_cm"),
        "efficiency": cfg["efficiency"]["per_layer"],
        "flag_floor_adc": args.flag_floor_adc,
        "gain_spread": args.gain_spread,
        "pedestal_neighbour": bool(args.pedestal_neighbour),
        "edge_delete_single": bool(args.edge_delete_single),
        "seed": args.seed,
        "det_tilt_deg": float(cfg["geometry"].get("det_tilt_deg", 0.0)),
        "det_tilt_dir": int(cfg["geometry"].get("det_tilt_dir", 1)),
        "summary": os.path.relpath(os.path.abspath(run["summary_path"]), ROOT),
    }

    if args.sigma_hit_mm:       # key absent at sigma = 0: output unchanged
        summary["inputs"]["sigma_hit_mm"] = float(args.sigma_hit_mm)
    if args.sigma_hit_total_mm is not None:
        summary["inputs"]["sigma_hit_total_mm"] = float(args.sigma_hit_total_mm)
        summary["inputs"]["sigma_intr_mm"] = float(args.sigma_intr_mm)
    if args.keyed_rng:          # E10 mode keys; absent in the default mode
        summary["inputs"]["keyed_rng"] = True
        summary["inputs"]["det_azimuth_y_deg"] = float(
            cfg["geometry"]["det_azimuth_y_deg"])

    summary["exposure_s"] = run["exposure_s"]
    summary["events_generated"] = run["events"]
    summary["flux_integral_cm2_s"] = run["flux_integral_cm2_s"]
    summary["disk_area_cm2"] = run["disk_area_cm2"]
    summary["generated_mean_rate_hz"] = (
        None if run["flux_integral_cm2_s"] is None else
        run["flux_integral_cm2_s"] * run["disk_area_cm2"])
    if run["exposure_s"]:
        summary["reco_rate_hz"] = summary["reco_tracks"] / run["exposure_s"]
        summary["ntuple_event_rate_hz"] = summary["n_events_ntuple"] / run["exposure_s"]

    print(f"digitise_reco: {args.sim}")
    print(f"  exposure {run['exposure_s']:.3f} s (from {os.path.basename(run['summary_path'])})")
    print(f"  events {summary['n_events_ntuple']}, all-4 physical "
          f"{summary['n_events_all4_physical']}, all-4 digitised "
          f"{summary['n_events_all4_digitised']}, 3-of-4 "
          f"{summary['n_events_3of4_digitised']}")
    print(f"  reco efficiency {summary['reco_efficiency']:.3f}  "
          f"4-of-4 fraction {summary['four_of_four_fraction']:.3f}")
    print(f"  multiplicity per layer {np.round(summary['multiplicity_mean_per_layer_all4'], 2)}"
          " (4-fold events; measured 3.08/3.61/3.12/3.35)")
    print(f"  clusters: single {summary['fraction_single_bar_clusters_signal']:.3f}  "
          f"pair {summary['fraction_pair_clusters_signal']:.3f}  "
          f"extra-bar {summary['fraction_extra_bar_clusters_signal']:.3f}"
          " (signal clusters; measured 0.128/0.872)")
    print(f"  noise-only layer clusters {summary['n_noise_only_layer_clusters']}, "
          f"noise-fake track fraction {summary['noise_fake_track_fraction']:.3f}")
    if "position_vs_truth_cm" in summary:
        p = summary["position_vs_truth_cm"]
        print("  position bias/rms [cm] " + "  ".join(
            f"L{i} {p[f'L{i}']['bias_mean_cm']:+.2f}/{p[f'L{i}']['rms_cm']:.2f}"
            for i in range(4) if f"L{i}" in p))
    for key, label in (("angular_resolution_all_deg", "all"),
                       ("angular_resolution_signal_deg", "signal"),
                       ("angular_resolution_no_single_deg", "no-single"),
                       ("angular_resolution_clean_deg", "clean")):
        a = summary.get(key, {})
        if a.get("n", 0) > 2:
            print(f"  angular resolution ({label}): 68% {a['space_angle_68']:.2f} "
                  f"deg, 95% {a['space_angle_95']:.2f} deg (n={a['n']}), "
                  f"dtheta {a['theta_bias_median']:+.2f} deg")
    if args.out:
        os.makedirs(args.out, exist_ok=True)
        with open(os.path.join(args.out, "digitisation_summary.json"), "w") as f:
            json.dump(summary, f, indent=2)
            f.write("\n")
        write_tracks(os.path.join(args.out, "tracks.npz"), data, cl, tracks, summary, cfg)
        print(f"  wrote {os.path.relpath(args.out, ROOT)}/"
              "digitisation_summary.json + tracks.npz")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

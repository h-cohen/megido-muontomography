#!/usr/bin/env python3
"""
compare_baseline.py - E00 acceptance checks against the legacy reference.

Compares one reproduced baseline run with the legacy output staged in
data/reference/<pos>/ (spec experiments/specs/E00_migration_baseline.md,
acceptance items 2-4) and writes runs/E00_<pos>/comparison.json.

Checks
  2. summary: generated events == 200000; equivalent exposure equal to the
     legacy value within 0.01 % (deterministic flux integral).
  3. hits rows within 3 sigma (Poisson, combined) of the legacy row count;
     two-sample KS test on the generated theta, phi and E0 distributions,
     p > 0.01.
  4. g4check: no overlaps (all "OK!"), 2880 rays traced; max |delta rock_m|
     and |delta tunnel_m| against the legacy rays_g4.csv.

Usage:
    uv run python tools/analysis/compare_baseline.py --pos sw_stairs_15m_az61
    uv run python tools/analysis/compare_baseline.py --pos deepest_floor_az281 \
        --run-dir runs/E00_deepest_floor_az281
"""

import argparse
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))

KS_COLUMNS = ("theta0_deg", "phi0_deg", "E0_GeV")
EXTRA_KS_COLUMNS = ("rock_m", "opacity_mwe", "Ekin_plane0_GeV", "pdg")


def read_summary(path):
    if not os.path.exists(path):
        return None
    txt = open(path).read()
    out = {}
    for key, pat in (
        ("events", r"events generated\s+(\d+)"),
        ("flux_integral_cm2_s", r"flux integral \(gen range\)\s+([0-9.eE+-]+)"),
        ("disk_area_cm2", r"generation disk area\s+([0-9.eE+-]+)"),
        ("exposure_s", r"equivalent exposure\s+([0-9.eE+-]+) s"),
    ):
        m = re.search(pat, txt)
        out[key] = float(m.group(1)) if m else None
    return out


def read_hits(path):
    import uproot

    if not os.path.exists(path):
        return None
    tree = uproot.open(path)["hits"]
    return {k: np.asarray(v) for k, v in tree.arrays(library="np").items()}


def read_g4check_log(path):
    if not os.path.exists(path):
        return None
    txt = open(path).read()
    m = re.search(r"traced (\d+) rays", txt)
    return {
        "ok_count": txt.count("OK!"),
        "overlap_detected": txt.count("Overlap is detected"),
        "rays_traced": int(m.group(1)) if m else None,
    }


def read_rays(path):
    if not os.path.exists(path):
        return None
    data = np.genfromtxt(path, delimiter=",", names=True)
    if data.size == 0:
        return None
    return {k: np.atleast_1d(data[k]) for k in data.dtype.names}


def rel_diff(a, b):
    return abs(a - b) / abs(b) if b else float("inf")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pos", required=True, help="detector position name")
    ap.add_argument("--run-dir", default=None,
                    help="run directory (default runs/E00_<pos>)")
    ap.add_argument("--ref-dir", default=None,
                    help="legacy reference directory (default data/reference/<pos>)")
    ap.add_argument("--events", type=int, default=200000, help="expected event count")
    ap.add_argument("--exposure-tol", type=float, default=1e-4,
                    help="relative tolerance on the exposure (1e-4 = 0.01 %%)")
    ap.add_argument("--ks-alpha", type=float, default=0.01, help="KS p-value floor")
    ap.add_argument("--sigma", type=float, default=3.0, help="Poisson band in sigma")
    ap.add_argument("--rays-tol", type=float, default=0.01,
                    help="expected max |delta| of rock/tunnel length [m]")
    ap.add_argument("-o", "--out", default=None,
                    help="comparison json (default <run-dir>/comparison.json)")
    args = ap.parse_args()

    run = args.run_dir or os.path.join(ROOT, "runs", f"E00_{args.pos}")
    ref = args.ref_dir or os.path.join(ROOT, "data", "reference", args.pos)
    out = args.out or os.path.join(run, "comparison.json")
    checks = {}
    info = {"pos": args.pos, "run_dir": os.path.relpath(run, ROOT),
            "ref_dir": os.path.relpath(ref, ROOT)}

    # ---- acceptance 2: summary -------------------------------------------
    s_run = read_summary(os.path.join(run, "sim", "megiddo_rock.root.summary.txt"))
    s_ref = read_summary(os.path.join(ref, "megiddo_rock.root.summary.txt"))
    info["summary_run"] = s_run
    info["summary_legacy"] = s_ref
    if s_run is None or s_ref is None:
        checks["summary_present"] = {"pass": False, "detail": "missing summary.txt"}
    else:
        checks["summary_present"] = {"pass": True}
        checks["events"] = {
            "run": s_run["events"], "legacy": s_ref["events"],
            "pass": s_run["events"] == args.events,
        }
        d = rel_diff(s_run["exposure_s"], s_ref["exposure_s"])
        checks["exposure"] = {
            "run_s": s_run["exposure_s"], "legacy_s": s_ref["exposure_s"],
            "rel_diff": d, "tol": args.exposure_tol,
            "pass": bool(d <= args.exposure_tol),
        }
        d = rel_diff(s_run["flux_integral_cm2_s"], s_ref["flux_integral_cm2_s"])
        checks["flux_integral"] = {
            "run": s_run["flux_integral_cm2_s"],
            "legacy": s_ref["flux_integral_cm2_s"],
            "rel_diff": d, "pass": bool(d <= args.exposure_tol),
        }

    # ---- acceptance 3: hits rows + KS tests ------------------------------
    h_run = read_hits(os.path.join(run, "sim", "megiddo_rock.root"))
    h_ref = read_hits(os.path.join(ref, "megiddo_rock.root"))
    if h_run is None or h_ref is None:
        checks["hits_present"] = {"pass": False, "detail": "missing ntuple"}
    else:
        n1, n2 = len(h_run["event"]), len(h_ref["event"])
        sigma = np.sqrt(n1 + n2)
        z = (n1 - n2) / sigma
        checks["hits_rows"] = {
            "run": n1, "legacy": n2, "diff": n1 - n2,
            "combined_poisson_sigma": sigma, "z": z, "band": args.sigma,
            "pass": bool(abs(z) <= args.sigma),
        }
        from scipy.stats import ks_2samp

        ks = {}
        for c in KS_COLUMNS + EXTRA_KS_COLUMNS:
            if c not in h_run or c not in h_ref:
                continue
            r = ks_2samp(h_run[c], h_ref[c], method="asymp")
            ks[c] = {"D": float(r.statistic), "p": float(r.pvalue)}
        info["ks"] = ks
        checks["ks_generated"] = {
            c: {**ks[c], "alpha": args.ks_alpha, "pass": ks[c]["p"] > args.ks_alpha}
            for c in KS_COLUMNS if c in ks
        }

    # ---- acceptance 4: g4check ------------------------------------------
    g_run = read_g4check_log(os.path.join(run, "g4check.log"))
    g_ref = read_g4check_log(os.path.join(ref, "g4check.log"))
    info["g4check_run"] = g_run
    info["g4check_legacy"] = g_ref
    if g_run is None:
        checks["g4check"] = {"pass": False, "detail": "missing g4check.log"}
    else:
        checks["g4check"] = {
            "ok_count": g_run["ok_count"],
            "overlap_detected": g_run["overlap_detected"],
            "rays_traced": g_run["rays_traced"],
            "pass": g_run["overlap_detected"] == 0 and g_run["rays_traced"] == 2880,
        }
        if g_ref:
            checks["g4check_vs_legacy"] = {
                "ok_count_legacy": g_ref["ok_count"],
                "rays_traced_legacy": g_ref["rays_traced"],
                "pass": (g_run["ok_count"] == g_ref["ok_count"]
                         and g_run["rays_traced"] == g_ref["rays_traced"]),
            }
    r_run = read_rays(os.path.join(run, "rays_g4.csv"))
    r_ref = read_rays(os.path.join(ref, "rays_g4.csv"))
    if r_run is not None and r_ref is not None:
        if len(r_run["theta_deg"]) != len(r_ref["theta_deg"]):
            checks["rays"] = {"pass": False,
                              "detail": f"row count {len(r_run['theta_deg'])} vs "
                                        f"{len(r_ref['theta_deg'])}"}
        else:
            same_grid = (np.allclose(r_run["theta_deg"], r_ref["theta_deg"])
                         and np.allclose(r_run["phi_deg"], r_ref["phi_deg"]))
            d_rock = np.abs(r_run["rock_m"] - r_ref["rock_m"])
            d_tun = np.abs(r_run["tunnel_m"] - r_ref["tunnel_m"])
            checks["rays"] = {
                "n": int(len(d_rock)), "same_grid": bool(same_grid),
                "max_abs_d_rock_m": float(d_rock.max()),
                "max_abs_d_tunnel_m": float(d_tun.max()),
                "median_abs_d_rock_m": float(np.median(d_rock)),
                "tol_m": args.rays_tol,
                "pass": bool(same_grid and d_rock.max() < args.rays_tol
                             and d_tun.max() < args.rays_tol),
            }
    elif r_ref is None:
        checks["rays"] = {"pass": None,
                          "detail": "no legacy rays_g4.csv for this position "
                                    "(legacy only produced one for sw_stairs_15m_az61)"}

    # ---- analysis outputs (acceptance 5, reported not gated here) --------
    maps = os.path.join(run, "muography_maps.png")
    maps_npz = os.path.join(run, "muography_maps.npz")
    checks["analysis_maps"] = {
        "png": os.path.exists(maps), "npz": os.path.exists(maps_npz),
        "pass": os.path.exists(maps) and os.path.exists(maps_npz),
    }

    gated = [k for k, v in checks.items() if v.get("pass") is not None]
    failed = [k for k in gated if not checks[k]["pass"]]
    result = {
        "pos": args.pos,
        "info": info,
        "checks": checks,
        "failed": failed,
        "all_passed": not failed,
    }
    os.makedirs(os.path.dirname(out), exist_ok=True)
    def _default(o):  # numpy scalars
        return o.item() if hasattr(o, "item") else str(o)

    with open(out, "w") as f:
        json.dump(result, f, indent=2, default=_default)
        f.write("\n")

    # compact report
    print(f"E00 comparison: {args.pos}  -> {os.path.relpath(out, ROOT)}")
    for k, v in checks.items():
        if v.get("pass") is None:
            print(f"  {k:<18} n/a   {v.get('detail', '')}")
        else:
            print(f"  {k:<18} {'PASS' if v['pass'] else 'FAIL'}")
    if "hits_rows" in checks:
        c = checks["hits_rows"]
        print(f"  rows: run {c['run']} legacy {c['legacy']} z={c['z']:+.2f}")
    if "exposure" in checks:
        c = checks["exposure"]
        print(f"  exposure: {c['run_s']:.2f} s vs {c['legacy_s']:.2f} s "
              f"({c['rel_diff'] * 100:.4f} %)")
    for c, v in checks.get("ks_generated", {}).items():
        print(f"  KS {c}: D={v['D']:.4f} p={v['p']:.4f}")
    if "rays" in checks and "max_abs_d_rock_m" in checks["rays"]:
        c = checks["rays"]
        print(f"  rays: max|d rock|={c['max_abs_d_rock_m']:.4f} m "
              f"max|d tunnel|={c['max_abs_d_tunnel_m']:.4f} m")
    print("ALL PASSED" if result["all_passed"] else f"FAILED: {', '.join(failed)}")
    return 0 if result["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())

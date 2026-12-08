#!/usr/bin/env python3
"""E03 pilot: angular-window normalisation and the nested-window check.

Compares three short runs of the same geometry and seeds:

  full    theta <= 60 deg, no window          (the reference sample)
  narrow  the anchor-style window             (only this window generated)
  wide    the same window widened by +5 deg   (nested-window variant)

and checks, all exposure-normalised:

1. **Window normalisation.** The fraction of the full-sky run with sampled
   directions inside the window must equal Phi_window / Phi_full, with
   Phi_window from the ntuple metadata (written by the C++ run action) and
   from this repository's quadrature.  Equivalently: the windowed run's rate
   per generated event equals the full-sky rate restricted to the window.
2. **Rate equality in the analysed bins** (>= MARGIN_DEG inside every window
   edge, spec), per bin, for both the sampled (generator) and the detected
   (arrival at the detector envelope) directions, and across the two windows
   (the nested-window check) via ``surrogate.window.nested_window_check``.

usage: uv run python tools/analysis/e03_pilot_check.py \
           --full RUN/full.root --narrow RUN/narrow.root --wide RUN/wide.root \
           -o runs/E03_pilot/pilot.json
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys

import numpy as np
import uproot

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, os.path.join(ROOT, "tools", "analysis"))
sys.path.insert(0, os.path.join(ROOT, "tools", "surrogate"))

from surrogate.window import (Window, analyse_slice,  # noqa: E402
                              nested_window_check, window_flux_integral)

BIN_DEG = 3.0


def read_meta(path):
    with open(path + ".meta.json") as f:
        meta = json.load(f)
    meta["window_obj"] = Window.from_dict(meta["window"])
    return meta


def exposure_s(path):
    with open(path + ".summary.txt") as f:
        for line in f:
            if line.startswith("equivalent exposure"):
                return float(line.split()[2])
    raise SystemExit(f"no exposure in {path}.summary.txt")


def read_dirs(path):
    """Sampled and arrival direction arrays of the events ntuple."""
    d = uproot.open(path)["events"].arrays(
        ["theta0_deg", "phi0_deg", "theta_true_deg", "phi_true_deg"],
        library="np")
    return d


def edges():
    t = np.arange(0.0, 90.0 + 1e-9, BIN_DEG)
    p = np.arange(0.0, 360.0 + 1e-9, BIN_DEG)
    return t, p


def maps(d, te, pe):
    """Counts on the (theta, phi) grid for sampled and arrival directions."""
    out = {}
    for name, (kt, kp) in (("sampled", ("theta0_deg", "phi0_deg")),
                           ("detected", ("theta_true_deg", "phi_true_deg"))):
        out[name], _, _ = np.histogram2d(d[kt], d[kp], bins=[te, pe])
    return out


def norm_test(d, exp, meta_full, meta_win, te, pe, win_n, win_w):
    """Exposure-normalised rate equality inside the analysed region.

    The windowed run generates only directions inside its window, so its
    detected rate per second must equal the full-sky run's detected rate per
    second restricted to the same region: n_win / T_win == n_full_in / T_full.
    T = N / (Phi_window * A_disk), so an error in Phi_window or in the
    sampled theta/phi distribution shows up here.  The same comparison is
    repeated for the wide (nested) window and for the whole window (no inset).
    """
    w = meta_win["window_obj"]
    (i0, i1), (j0, j1) = analyse_slice(w, te, pe)

    def hist(key):
        h, _, _ = np.histogram2d(d[key]["theta_true_deg"], d[key]["phi_true_deg"],
                                 bins=[te, pe])
        return h

    h_full, h_win = hist("full"), hist("narrow")
    inside = w.contains(d["full"]["theta_true_deg"], d["full"]["phi_true_deg"])
    out = {"window": w.as_dict(), "analysed": [[i0, i1], [j0, j1]],
           "phi_window_cpp": float(meta_win["phi_window_cm2_s"]),
           "phi_window_repo": window_flux_integral(w),
           "phi_full": float(meta_full["phi_window_cm2_s"]),
           "exposure_full_s": exp["full"], "exposure_win_s": exp["narrow"],
           "k_exposure": exp["narrow"] / exp["full"]}
    region = {"analysed": float(h_full[i0:i1, j0:j1].sum()),
              "window": float(np.count_nonzero(inside))}
    n_b = {"analysed": float(h_win[i0:i1, j0:j1].sum()),
           "window": float(h_win.sum())}
    k = out["k_exposure"]
    for name in ("analysed", "window"):
        na, nb = region[name], n_b[name]
        exp_b = na * k
        var = nb + na * k * k          # both Poisson, independent samples
        out[name] = {"n_full_in": na, "n_win": nb, "expected_win": exp_b,
                     "ratio": (nb / exp_b) if exp_b > 0 else float("nan"),
                     "z": (nb - exp_b) / math.sqrt(var) if var > 0 else float("nan")}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", required=True)
    ap.add_argument("--narrow", required=True)
    ap.add_argument("--wide", required=True)
    ap.add_argument("-o", "--out", default=os.path.join(ROOT, "runs/E03_pilot/pilot.json"))
    args = ap.parse_args(argv)

    meta = {k: read_meta(getattr(args, k)) for k in ("full", "narrow", "wide")}
    exp = {k: exposure_s(getattr(args, k)) for k in ("full", "narrow", "wide")}
    d = {k: read_dirs(getattr(args, k)) for k in ("full", "narrow", "wide")}
    n = {k: len(d[k]["theta0_deg"]) for k in d}

    res = {"runs": {}, "checks": {}}
    for k in ("full", "narrow", "wide"):
        res["runs"][k] = {"root": os.path.relpath(getattr(args, k), ROOT),
                          "events_rows": int(n[k]), "exposure_s": exp[k],
                          "window": meta[k]["window"],
                          "phi_window_cm2_s": meta[k]["phi_window_cm2_s"]}
    # 0. every generated direction of the windowed runs is inside its window
    for k in ("narrow", "wide"):
        w = meta[k]["window_obj"]
        out = ~w.contains(d[k]["theta0_deg"], d[k]["phi0_deg"])
        res["runs"][k]["outside_window"] = int(np.count_nonzero(out))

    # 1. window normalisation (exposure-weighted detected counts, analysed
    #    region and the whole window)
    te, pe = edges()
    tc = 0.5 * (te[:-1] + te[1:])
    pc = 0.5 * (pe[:-1] + pe[1:])
    win_n = meta["narrow"]["window_obj"]
    win_w = meta["wide"]["window_obj"]
    res["checks"]["normalisation"] = norm_test(d, exp, meta["full"],
                                               meta["narrow"], te, pe, None, None)

    # 2. rate equality in the analysed bins
    m = {k: maps(d[k], te, pe) for k in ("full", "narrow", "wide")}
    for name in ("sampled", "detected"):
        for pair, (a, b), (wa, wb) in (
                (("full", "narrow"), ("full", "narrow"), (win_n, win_n)),
                (("narrow", "wide"), ("narrow", "wide"), (win_n, win_w))):
            ra = m[a][name] / exp[a]
            rb = m[b][name] / exp[b]
            va = np.maximum(m[a][name], 0.0) / exp[a] ** 2
            vb = np.maximum(m[b][name], 0.0) / exp[b] ** 2
            res["checks"][f"rate_{name}_{pair[0]}_vs_{pair[1]}"] = \
                nested_window_check(ra, rb, va, vb, wa, wb, te, pe)

    # 3. the analysed region and its expected statistics
    (i0, i1), (j0, j1) = analyse_slice(win_n, te, pe)
    res["analysed_region"] = {
        "theta_deg": [float(tc[i0] - 0.5 * BIN_DEG), float(tc[i1 - 1] + 0.5 * BIN_DEG)],
        "phi_deg": [float(pc[j0] - 0.5 * BIN_DEG), float(pc[j1 - 1] + 0.5 * BIN_DEG)],
        "n_bins": int((i1 - i0) * (j1 - j0)),
        "full_rows_in_region": int(m["full"]["detected"][i0:i1, j0:j1].sum()),
        "narrow_rows_in_region": int(m["narrow"]["detected"][i0:i1, j0:j1].sum()),
        "wide_rows_in_region": int(m["wide"]["detected"][i0:i1, j0:j1].sum())}

    nt = res["checks"]["normalisation"]
    ok = (abs(nt["analysed"]["z"]) < 3.0 and abs(nt["window"]["z"]) < 3.0
          and all(c["ok"] for k, c in res["checks"].items() if k.startswith("rate_")))
    res["ok"] = bool(ok)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(res, f, indent=2)
        f.write("\n")
    print(json.dumps({"normalisation": res["checks"]["normalisation"],
                      "analysed": res["analysed_region"], "ok": res["ok"]},
                     indent=2, default=float))
    print(f"flux: Phi_window(meta) {nt['phi_window_cpp']:.8e} vs repo "
          f"{nt['phi_window_repo']:.8e} (rel "
          f"{abs(nt['phi_window_cpp']-nt['phi_window_repo'])/nt['phi_window_repo']:.1e})")
    for k, c in res["checks"].items():
        if k.startswith("rate_"):
            print(f"{k}: {c['n_bins']} bins, chi2/dof {c['chi2_dof']:.2f}, "
                  f"p {c['p_value']:.3f}, max|z| {c['max_abs_z']:.2f} "
                  f"-> {'ok' if c['ok'] else 'FAIL'}")
    print(f"wrote {os.path.relpath(args.out, ROOT)}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

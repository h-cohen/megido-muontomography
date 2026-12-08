#!/usr/bin/env python3
"""
Megiddo muography: transmission-ratio void search.

Usage:
    uv run python tools/analysis/transmission_ratio.py SKY.root TUNNEL.root

Inputs are measured-data histograms (a `rate` TProfile and a `txtyN` TH2 per
file); their producer is not part of this repository (see
docs/legacy_code_review.md §5.1). The legacy histogram files are kept in
data/measured/. Writes muography_result.png in the current directory.

Method:
  1. Livetime of each run from the 'rate' TProfile (active bins x 0.4 h).
  2. Rate-normalized ratio of the 'txtyN' angular maps (100x100 -> 50x50).
     Detector acceptance, efficiency and bar-pitch aliasing cancel bin-by-bin.
  3. Weighted deg-4 polynomial fit to ln T = smooth hill-opacity model.
  4. Residual significance map; coherent excess clusters (z>3, >=2 bins)
     are void candidates.
  5. Sanity check every candidate against the sky map's OWN smooth-fit
     residual: a deficit there means a shadow in the calibration run
     (roof structures!), not a cavity in the hill.
"""
import sys
import numpy as np
import uproot
import matplotlib.pyplot as plt
from scipy.ndimage import label, generic_filter


def livetime_s(f):
    r = f["rate"]
    v = r.values()
    bw = r.axes[0].edges()[1] - r.axes[0].edges()[0]   # hours
    return (v > 0).sum() * bw * 3600.0


def rebin2(a, k=2):
    n = a.shape[0] // k
    return a.reshape(n, k, n, k).sum(axis=(1, 3))


def polyfit_lnmap(vals, err, X, Y, m, deg=4):
    terms = [(i, j) for i in range(deg + 1) for j in range(deg + 1) if i + j <= deg]
    A = np.stack([(X ** i) * (Y ** j) for i, j in terms], axis=-1)
    w = np.sqrt((vals / err) ** 2)[m]
    coef, *_ = np.linalg.lstsq(A[m] * w[:, None], np.log(vals[m]) * w, rcond=None)
    return np.exp(A @ coef)


def main(sky_path, tun_path):
    fs, ft = uproot.open(sky_path), uproot.open(tun_path)
    lt_s, lt_t = livetime_s(fs), livetime_s(ft)
    Hs = rebin2(fs["txtyN"].values())
    Ht = rebin2(ft["txtyN"].values())
    edges = fs["txtyN"].axes[0].edges()[::2]
    c = 0.5 * (edges[:-1] + edges[1:])
    X, Y = np.meshgrid(c, c, indexing="ij")
    print(f"sky: {Hs.sum():.3g} tracks / {lt_s/3600:.0f} h | "
          f"tunnel: {Ht.sum():.3g} tracks / {lt_t/3600:.0f} h | "
          f"global T = {(Ht.sum()/lt_t)/(Hs.sum()/lt_s):.3f}")

    mask = (Ht >= 25) & (Hs >= 100)
    T = np.where(mask, (Ht / lt_t) / (Hs / lt_s), np.nan)
    Terr = np.where(mask, T * np.sqrt(1 / np.maximum(Ht, 1) + 1 / np.maximum(Hs, 1)), np.nan)

    # smooth hill model with 3-sigma clipping iterations
    m = mask.copy()
    for _ in range(3):
        Tfit = polyfit_lnmap(T, Terr, X, Y, m)
        z = np.where(mask, (T - Tfit) / Terr, np.nan)
        m = mask & (np.abs(np.nan_to_num(z)) < 3)

    # sky self-residual (shadow detector for the calibration run).
    # NOTE: use an UNWEIGHTED fit here (weighting by counts makes the fit
    # follow only the peak bins), and apply a 3x3 median filter: the
    # bar-pitch aliasing grid is a single-bin pattern that would otherwise
    # dominate this diagnostic, while a real shadow is a coherent blob
    # that survives the filter.
    ms = Hs > 100
    terms6 = [(i, j) for i in range(7) for j in range(7) if i + j <= 6]
    A6 = np.stack([(X ** i) * (Y ** j) for i, j in terms6], axis=-1)
    coefS, *_ = np.linalg.lstsq(A6[ms], np.log(Hs[ms]), rcond=None)
    fr_raw = np.where(ms, Hs / np.exp(A6 @ coefS) - 1, np.nan)
    fr_sky = generic_filter(np.where(ms, fr_raw, np.nan),
                            np.nanmedian, size=3, mode="nearest")

    print("\nExcess clusters (z > 3, >= 2 bins):")
    lab, n = label(np.where(np.isfinite(z) & (z > 3), 1, 0))
    for i in range(1, n + 1):
        s = lab == i
        if s.sum() < 2:
            continue
        amp = (np.nanmean(T[s] / Tfit[s]) - 1) * 100
        shadow = np.nanmean(fr_sky[s]) * 100
        verdict = "SKY-RUN SHADOW ARTIFACT" if shadow < -1.0 else "VOID CANDIDATE"
        print(f"  {s.sum():2d} bins @ tan(x,y)=({X[s].mean():+.2f},{Y[s].mean():+.2f}) "
              f"| excess {amp:+.1f}% | sky residual {shadow:+.1f}% | {verdict}")

    fig, axs = plt.subplots(1, 3, figsize=(18, 5.2))
    ext = [c[0], c[-1], c[0], c[-1]]
    for ax, img, ttl, kw in [
        (axs[0], T, "Transmission T", dict(cmap="magma")),
        (axs[1], z, "Residual significance (sigma)", dict(cmap="RdBu_r", vmin=-5, vmax=5)),
        (axs[2], fr_sky * 100, "Sky self-residual, median-filtered (%)", dict(cmap="RdBu_r", vmin=-5, vmax=5)),
    ]:
        im = ax.imshow(img.T, origin="lower", extent=ext, **kw)
        ax.set_title(ttl); ax.set_xlabel("tan thx"); ax.set_ylabel("tan thy")
        ax.set_xlim(-0.9, 0.9); ax.set_ylim(-0.9, 0.9)
        plt.colorbar(im, ax=ax)
    plt.tight_layout()
    plt.savefig("muography_result.png", dpi=120)
    print("\nwrote muography_result.png")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
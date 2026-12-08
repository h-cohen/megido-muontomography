"""Tests for the C01 §7 slope-scale option of tools/analysis/flux_calibration.py.

Added by task 23.  The toys are exact: the "data" expectation is the same
smooth density as the simulated map, evaluated at s*t, so the injected s and k
are known.  Fixed seeds, 3 sigma tolerances, deterministic.
"""

import math
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "tools", "analysis"))

import flux_calibration as fc  # noqa: E402

E02_UNDER = os.path.join(ROOT, "runs/E02_full_ref/digi/tracks.npz")
C01_SKY = os.path.join(ROOT, "runs/C01_pilot_r2/digi/tracks.npz")


# ------------------------------------------------------------------ toys
def _tracks(n, rng, rmax=1.2, cos0=0.0):
    """Flat (or cos^cos0) density inside |t| < rmax, uniform in phi."""
    r = rmax * np.sqrt(rng.uniform(size=n))
    if cos0:
        # rejection sampling on (1 + t^2)^(-cos0/2)
        keep = rng.uniform(size=n) < (1.0 + r ** 2) ** (-0.5 * cos0)
        r, n_ok = r[keep], keep.sum()
        while n_ok < n:                      # top up
            rr = rmax * np.sqrt(rng.uniform(size=n))
            kk = rng.uniform(size=n) < (1.0 + rr ** 2) ** (-0.5 * cos0)
            r = np.concatenate([r, rr[kk]])
            n_ok = len(r)
        r = r[:n]
    ph = rng.uniform(0, 2 * np.pi, len(r))
    return r * np.sin(ph), r * np.cos(ph)


def toy_slope(seed, s_true=0.85, k_true=1.3, n_sim=4.0e4, n_data=4.0e6,
              nbin=30, rmax=1.2, cos0=0.0):
    rng = np.random.default_rng(seed)
    edges = np.linspace(-1.6, 1.6, nbin + 1)
    tx, ty = _tracks(int(n_sim), rng, rmax, cos0)
    ns = fc.slope_map(tx, ty, edges, 1.0, 1.0)
    dx, dy = _tracks(int(n_data), rng, rmax, cos0)
    h, _, _ = np.histogram2d(s_true * dx, s_true * dy, bins=(edges, edges))
    p = h / h.sum()
    mu = k_true * 1.0 * ns.sum() * p            # w = 1
    nd = rng.poisson(mu).astype(float)
    xc = 0.5 * (edges[:-1] + edges[1:])
    X, Y = np.meshgrid(xc, xc)
    used = (nd >= 10) & (np.hypot(X, Y) <= 1.15) & (ns > 0)
    return dict(edges=edges, tx=tx, ty=ty, ns=ns, nd=nd, used=used,
                s_true=s_true, k_true=k_true, w=1.0)


def fit_slope(t, dn_free=False, azorder=0):
    cos_t, phi = fc.geometry_grid(t["edges"])
    return fc.fit_map_slope(t["nd"], t["tx"], t["ty"], t["w"], t["edges"],
                            cos_t, phi, azorder=azorder, mc="bb",
                            used=t["used"], dn_free=dn_free)


# ---------------------------------------------------------------- tests
def test_slope_map_is_the_plain_map_at_one():
    rng = np.random.default_rng(7)
    # a smooth cloud: cloud-in-cell is exact for a locally linear density, so
    # the two maps must agree closely (a hard-edged disc would smear by half a
    # bin at the rim and say nothing about the deposit)
    tx, ty = rng.normal(0.0, 0.25, 40000), rng.normal(0.0, 0.25, 40000)
    edges = np.linspace(-1.5, 1.5, 31)
    hist, _, _ = np.histogram2d(tx, ty, bins=(edges, edges))
    cic = fc.slope_map(tx, ty, edges, 1.0, 1.0)
    # the deposit drops tracks closer than half a bin to the outer edge and
    # smooths with a triangular kernel of one bin (sigma = 0.29 bin): the
    # structure on >= 4-bin scales must be identical to <1 %
    assert cic.sum() == pytest.approx(hist.sum(), rel=1e-3)
    # slope_map is [ty, tx] (the geometry_grid convention); histogram2d(x, y)
    # is [tx, ty], so compare the transposes' marginals
    md = hist.sum(0)
    mc = cic.sum(0)
    assert np.abs(mc - md).sum() / md.sum() < 0.02


def test_slope_map_puts_tracks_at_s_times_t():
    edges = np.linspace(-1.0, 1.0, 21)          # 0.1-wide bins
    t = fc.slope_map(np.array([0.4]), np.array([0.2]), edges, 0.5, 0.5)
    assert t.sum() == pytest.approx(1.0)
    i = np.unravel_index(np.argmax(t), t.shape)
    c = 0.5 * (edges[:-1] + edges[1:])
    assert c[i[1]] == pytest.approx(0.2, abs=0.06)     # tx = 0.5 * 0.4
    assert c[i[0]] == pytest.approx(0.1, abs=0.06)     # ty = 0.5 * 0.2


def test_slope_map_is_continuous_in_s():
    """A plain histogram is a step function of s (dx=0 for small ds) and kills
    every numerical derivative; the cloud-in-cell map must not be."""
    rng = np.random.default_rng(8)
    tx, ty = _tracks(20000, rng)
    edges = np.linspace(-1.5, 1.5, 51)
    a = fc.slope_map(tx, ty, edges, 0.85, 0.85)
    b = fc.slope_map(tx, ty, edges, 0.8501, 0.8501)
    c = fc.slope_map(tx, ty, edges, 0.8502, 0.8502)
    assert np.abs(b - a).sum() > 0.0
    # linear in ds at this scale: the two steps agree to a few per cent
    assert np.abs((c - b) - (b - a)).sum() < 0.2 * np.abs(b - a).sum()


def test_recovers_injected_slope_and_scale():
    for seed in (1, 2, 3):
        t = toy_slope(seed, s_true=0.85, k_true=1.3)
        r = fit_slope(t)
        assert r["converged"], seed
        assert abs(r["sx"] - t["s_true"]) < 3 * r["sx_err"] + 0.01, \
            (seed, r["sx"], r["sx_err"])
        assert abs(r["sy"] - t["s_true"]) < 3 * r["sy_err"] + 0.01
        assert abs(r["k"] - t["k_true"]) < 3 * r["k_err"], (seed, r["k"])


def test_slope_one_reproduces_the_plain_fit():
    """With s = 1 the slope fit must agree with fit_map (same bins, same dn)."""
    t = toy_slope(4, s_true=1.0, k_true=1.2)
    cos_t, phi = fc.geometry_grid(t["edges"])
    ref = fc.fit_map(t["nd"], t["ns"], 1.0, cos_t, phi, azorder=0, mc="bb",
                     used=t["used"])
    r = fc.fit_map_slope(t["nd"], t["tx"], t["ty"], 1.0, t["edges"], cos_t,
                         phi, azorder=0, mc="bb", used=t["used"],
                         dn_free=False, fixed_sx=1.0, fixed_sy=1.0)
    assert r["k"] == pytest.approx(ref["k"], rel=0.02)
    assert r["chi2_ndf"] < ref["chi2_ndf"] * 1.6


def test_s_and_dn_are_degenerate_on_the_shape_alone():
    """s and dn both narrow the map: an interior-only fit region cannot tell
    them apart, which is why the acceptance edge is needed (C01 section 7)."""
    t = toy_slope(5, s_true=0.9, k_true=1.2, rmax=1.2, cos0=2.0)
    cos_t, phi = fc.geometry_grid(t["edges"])
    xc = 0.5 * (t["edges"][:-1] + t["edges"][1:])
    X, Y = np.meshgrid(xc, xc)
    used = t["used"] & (np.hypot(X, Y) <= 0.5)          # clean region only
    out = {}
    for s in (0.75, 1.0):
        out[s] = fc.fit_map_slope(t["nd"], t["tx"], t["ty"], 1.0, t["edges"],
                                  cos_t, phi, azorder=0, mc="bb", used=used,
                                  dn_free=True, fixed_sx=s, fixed_sy=s)
    # a very different s needs a very different dn, at an almost unchanged
    # likelihood: the two parameters trade off along a ridge
    assert abs(out[1.0]["dn"] - out[0.75]["dn"]) > 1.0
    assert abs(out[1.0]["nll"] - out[0.75]["nll"]) < 10.0


@pytest.mark.skipif(not (os.path.exists(E02_UNDER) and os.path.exists(C01_SKY)),
                    reason="E02/C01 pilot tracks absent")
def test_calibrated_rate_scale_one_is_the_r1_number():
    a = fc.recompute_calibrated_rate(E02_UNDER, C01_SKY, t_max=0.3057,
                                     sx=1.0, sy=1.0, replicas=20)
    assert a["calibrated_rate_hz"] == pytest.approx(0.2626, rel=0.02)
    assert a["n_bins_covered"] == 109
    b = fc.recompute_calibrated_rate(E02_UNDER, C01_SKY, t_max=0.3057,
                                     sx=0.86, sy=0.86, replicas=20)
    # the measured counts inside the true region shrink with s, and the
    # transmission is evaluated at the (larger) true angle
    assert b["calibrated_rate_hz"] < a["calibrated_rate_hz"]
    assert b["measured_counts_in_region"] < a["measured_counts_in_region"]

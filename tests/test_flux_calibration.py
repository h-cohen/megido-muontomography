"""Tests for the C01 flux-calibration fitter (tools/analysis/flux_calibration.py).

The toys are generated from a smooth analytic acceptance map with the same
model the fitter uses, so the injected k and dn are known exactly.  These are
statistical tests: they use fixed seeds and generous tolerances (3 sigma), so
they are deterministic.
"""

import json
import math
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "tools", "analysis"))

import flux_calibration as fc  # noqa: E402

MEASURED = os.path.join(ROOT, fc.MEASURED_SKY)
SKY_DIGI = os.path.join(ROOT, "runs/E02_stage0_sky/digi/tracks.npz")


def toy(seed, k_true=1.1, dn_true=2.0, n_sim=2.0e5, w=10.0,
        rmax=1.05, nbin=20, az=(0.0, 0.0), cos0=2.0):
    """Poisson toys.

    The simulated map is a Poisson draw from a smooth cos^cos0 acceptance;
    the data are drawn from the *smooth* truth (so the sim's own MC noise is
    really present, as in the analysis).  w = T_meas/T_sim sets the data
    sample size: E[N_data] = k_true * w * n_sim.
    """
    rng = np.random.default_rng(seed)
    edges = np.linspace(-2.0, 2.0, nbin + 1)
    cos_t, phi = fc.geometry_grid(edges)
    xc = 0.5 * (edges[:-1] + edges[1:])
    X, Y = np.meshgrid(xc, xc)
    acc = np.hypot(X, Y) <= rmax
    p = np.where(acc, cos_t ** cos0, 0.0)
    p = p / p.sum()
    ns = rng.poisson(n_sim * p).astype(float)
    shape = cos_t ** dn_true
    norm = (p * shape).sum()                    # smooth normalisation
    mu_true = k_true * w * n_sim * p * shape / norm
    if az != (0.0, 0.0):
        mu_true = mu_true * (1.0 + az[0] * np.cos(phi) + az[1] * np.sin(phi))
    nd = rng.poisson(mu_true).astype(float)
    used = acc & (nd >= 10) & (ns > 0) & (np.hypot(X, Y) <= 0.95)
    return dict(edges=edges, cos_t=cos_t, phi=phi, ns=ns, nd=nd, used=used,
                k_true=k_true, dn_true=dn_true, az=az, w=w)


def fit(t, azorder=0, mc="bb", w=None, norm="all", starts=None):
    return fc.fit_map(t["nd"], t["ns"], t["w"] if w is None else w,
                      t["cos_t"], t["phi"], azorder=azorder, mc=mc,
                      norm=norm, used=t["used"], starts=starts)


def test_recovers_injected_k_and_dn():
    for seed in (1, 2, 3):
        t = toy(seed)
        r = fit(t)
        assert r["converged"], seed
        assert abs(r["k"] - t["k_true"]) < 3 * r["k_err"], (seed, r["k"], r["k_err"])
        assert abs(r["dn"] - t["dn_true"]) < 3 * r["dn_err"], (seed, r["dn"], r["dn_err"])
        # the fit's own uncertainty is the right order of magnitude
        assert r["k_err"] / r["k"] < 0.02
        # a converged minimum: |dNLL/dp| is small
        assert r["grad_norm"] < 1e-2, r["grad_norm"]


def test_recovers_azimuth_nuisance():
    t = toy(11, az=(0.06, -0.04))
    r = fit(t, azorder=1)
    assert abs(r["azimuth_coef"][0] - 0.06) < 0.02
    assert abs(r["azimuth_coef"][1] + 0.04) < 0.02
    assert abs(r["k"] - t["k_true"]) < 3 * r["k_err"]
    r0 = fit(t, azorder=0)
    # a dipole is (by symmetry of the acceptance) almost orthogonal to the
    # normalisation, so k is stable but the fit without it is worse
    assert abs(r0["k"] - r["k"]) < 3 * r0["k_err"]
    assert r["nll"] < r0["nll"]


def test_mc_error_matters_when_sim_is_small():
    """With few sim events the sim MC error must inflate sigma_k."""
    t = toy(4, n_sim=2.0e4, w=20.0)
    r_bb = fit(t, mc="bb")
    r_po = fit(t, mc="poisson")
    assert r_bb["k_err"] > 3.0 * r_po["k_err"]
    assert abs(r_bb["k"] - t["k_true"]) < 3 * r_bb["k_err"]
    # the naive (no MC error) fit is over-confident
    assert abs(r_po["k"] - t["k_true"]) > 2 * r_po["k_err"]


@pytest.mark.parametrize("mc,lo,hi", [("bb", 0.55, 0.82), ("poisson", 0.0, 0.55)])
def test_coverage_sanity(mc, lo, hi):
    """68 % interval coverage: honest for BB, under-covered without the MC term."""
    n = 60
    hits = 0
    for s in range(n):
        t = toy(1000 + s, n_sim=3.0e4, w=10.0, k_true=1.0, dn_true=1.0)
        r = fit(t, mc=mc)
        if abs(r["k"] - t["k_true"]) < r["k_err"]:
            hits += 1
    cov = hits / n
    assert lo <= cov <= hi, (mc, cov)


def test_k_scales_with_the_exposure_ratio():
    """w = T_meas/T_sim rescales the simulated counts exactly."""
    t = toy(5, k_true=1.0)
    r1 = fit(t, w=1.0)
    r2 = fit(t, w=2.0)
    assert abs(r2["k"] / r1["k"] - 0.5) < 1e-6


def test_bin_edges_and_convention():
    cos_t, phi = fc.geometry_grid(np.linspace(-2, 2, 101))
    # the measured txtyN grid is even (100 bins), so tan(theta)=0 sits on a
    # bin *corner*: the four central bins are at (+-0.02, +-0.02)
    assert cos_t[50, 50] == pytest.approx(1.0 / math.hypot(1.0, 0.02 * math.sqrt(2)), rel=1e-9)
    assert phi[50, 50] == pytest.approx(math.pi / 4)          # (tx, ty) = (0.02, 0.02)
    assert phi[50, 0] == pytest.approx(math.atan2(-1.98, 0.02))  # (-1.98, 0.02)
    assert cos_t[50, 0] == pytest.approx(1.0 / math.hypot(1.0, 1.98), rel=1e-3)
    # tx = tan sin(phi_det), ty = tan cos(phi_det)
    tx, ty = np.tan(0.7) * np.sin(0.9), np.tan(0.7) * np.cos(0.9)
    assert math.atan2(tx, ty) == pytest.approx(0.9)


@pytest.mark.skipif(not os.path.exists(MEASURED), reason="measured file absent")
def test_measured_audit_identities():
    m = fc.load_measured()
    a = fc.audit_measured()
    assert a["txtyN_equals_8x8_rebin_of_txty"]
    assert m["n_events"] == 14_606_449
    assert m["n_map"] == 14_606_014
    assert m["live_h"] == pytest.approx(502.8, abs=1.0e-6)
    assert m["rate_hz"] == pytest.approx(8.0695, abs=1e-3)
    # every stored event carries one selected hit in each of the 4 layers
    assert a["hit_position_entries"] == [14_606_031.0] * 4
    assert a["n_no_track"] == 418
    # the angle convention: tx <-> "Polar angle", ty <-> "azimuthal angle"
    mm = a["marginal_L1_mismatch"]
    assert mm["tx_vs_Polar angle"] < mm["tx_vs_azimuthal angle"]
    assert mm["ty_vs_azimuthal angle"] < mm["ty_vs_Polar angle"]


@pytest.mark.skipif(not os.path.exists(SKY_DIGI), reason="sky digi run absent")
def test_selection_reproduces_mip_all():
    tr = fc.load_sim(SKY_DIGI)
    assert np.array_equal(fc.sim_selection(tr) > 0, np.asarray(tr["mip_all"]) > 0)

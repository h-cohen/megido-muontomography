"""Tests for the E04 detection methods (``tools/analysis/robust_detection``).

Covers: the (a) scan reproduces the frozen E02 statistic; the profile scan
profiles the nuisances as advertised; the smooth-background fit absorbs a
smooth injected field and not a localised one; the toy p-values are uniform
under the null for every method.
"""

import math

import numpy as np
import pytest

import robust_detection as rd
import systematics_model as sm
import void_detection as vd


def _smooth_rate(grid, order=2, seed=0, mean=40.0):
    """A positive smooth rate map (Legendre surface) in counts."""
    A, terms = rd.legendre_design(grid, order)
    rng = np.random.default_rng(seed)
    c = rng.normal(0.0, 0.3, size=A.shape[1])
    c[0] = 0.0
    return mean * np.exp(A @ c).reshape(grid.shape)


def _blob(grid, radius_bins=2, amp=0.5, centre=None):
    i = grid.central if centre is None else centre[0]
    j = grid.central if centre is None else centre[1]
    X, Y = np.meshgrid(np.arange(grid.n) - i, np.arange(grid.n) - j,
                       indexing="ij")
    return amp * np.exp(-0.5 * (X ** 2 + Y ** 2) / (radius_bins ** 2))


# ------------------------------------------------------- (a) flat scan
def test_flat_scan_reproduces_e02_statistic():
    g = sm.TanGrid(21, 3.0, 61.0, 0.55)
    b = _smooth_rate(g)
    rng = np.random.default_rng(2)
    n = rng.poisson(b)
    fs = rd.FlatScan(b)
    z1, r1, ij1, _ = fs.stat_full(n)
    z2, r2, ij2, _ = vd.max_local_z(n, b, rd.SYS_FLAT, rd.SYS_NORM_FLAT,
                                    rd.RADII)
    assert z1 == pytest.approx(z2)
    assert (r1, ij1) == (r2, ij2)
    # Asimov Z of a pure excess equals the Poisson expectation
    s = 0.1 * b
    z = fs.zA(s)
    ref = vd.fisher_z(b, s, rd.SYS_FLAT, rd.SYS_NORM_FLAT)
    assert z == pytest.approx(ref)


# ---------------------------------------------------- (b) profile scan
def test_profile_scan_no_nuisance_equals_poisson():
    g = sm.TanGrid(21, 3.0, 61.0, 0.55)
    b = _smooth_rate(g)
    s = 0.05 * b
    ls = rd.LinearScan(b, np.zeros((b.size, 0)))
    z = ls.zA(s.ravel())
    assert z == pytest.approx(math.sqrt(float(np.sum(s ** 2 / b))), rel=1e-9)


def test_profile_nuisance_inflates_variance_and_is_profiled():
    g = sm.TanGrid(21, 3.0, 61.0, 0.55)
    b = _smooth_rate(g)
    s = 0.05 * b
    z0 = rd.LinearScan(b, np.zeros((b.size, 0))).zA(s.ravel())
    U = (0.15 * b).reshape(-1, 1)                 # a global normalisation
    z1 = rd.LinearScan(b, U).zA(s.ravel())
    # a global nuisance cannot touch a zero-mean signal... but a top-hat
    # signal is perfectly degenerate with it
    s2 = 0.05 * b * np.sign(_blob(g, 2))
    z2 = rd.LinearScan(b, U).zA(s2.ravel())
    z2b = rd.LinearScan(b, np.zeros((b.size, 0))).zA(s2.ravel())
    assert z2 <= z2b * 1.0000001
    assert z1 <= z0 * 1.0000001


def test_profile_scan_stationary_under_null():
    """No-nuisance profile scan == flat scan with sigma_sys = 0."""
    g = sm.TanGrid(21, 3.0, 61.0, 0.55)
    b = _smooth_rate(g)
    ls = rd.LinearScan(b, np.zeros((b.size, 0)))
    n = np.random.default_rng(3).poisson(b)
    z1 = ls.stat(n)
    z2 = vd.max_local_z(n, b, 0.0, 0.0, rd.RADII)[0]
    assert z1 == pytest.approx(z2, rel=2e-3)


# ------------------------------------------------ (c) smooth background
def test_legendre_design_rank():
    g = sm.TanGrid(21, 3.0, 61.0, 0.55)
    A, terms = rd.legendre_design(g, 2)
    assert A.shape == (g.n * g.n, 6)
    assert terms[0] == (0, 0)
    assert np.linalg.matrix_rank(A) == 6


def test_poisson_fit_recovers_smooth_map():
    g = sm.TanGrid(21, 3.0, 61.0, 0.55)
    truth = _smooth_rate(g)
    n = np.random.default_rng(4).poisson(truth)
    mu, c, it, pear = rd.poisson_logfit(n, rd.legendre_design(g, 2)[0])
    assert np.max(np.abs(mu / truth.ravel() - 1)) < 0.10


def test_smooth_fit_absorbs_smooth_not_localised():
    """The E04 acceptance test: > 80 % of a smooth field, < 30 % of a blob."""
    g = sm.TanGrid(21, 3.0, 61.0, 0.55)
    b = _smooth_rate(g, order=1, mean=400.0)
    sc = rd.SmoothFitScan(g, 2, b)
    # a smooth injected field: a gradient + curvature
    A, _ = rd.legendre_design(g, 2)
    smooth = (0.10 * A[:, 1] + 0.05 * A[:, 3]).reshape(g.shape) * b
    ab = rd.absorption(sc, smooth, b)
    assert ab["central"] > 0.80, ab
    # a localised blob is not absorbable
    blob = _blob(g, 2, 0.5) * b
    ab2 = rd.absorption(sc, blob, b)
    assert ab2["central"] < 0.30, ab2


def test_signal_absorption_decreases_with_size():
    g = sm.TanGrid(21, 3.0, 61.0, 0.55)
    b = _smooth_rate(g, order=1, mean=400.0)
    sc = rd.SmoothFitScan(g, 2, b)
    ab_small = rd.absorption(sc, _blob(g, 1, 0.2) * b, b)["central"]
    ab_big = rd.absorption(sc, _blob(g, 4, 0.2) * b, b)["central"]
    assert ab_big > ab_small


# ------------------------------------------------------- null uniformity
@pytest.mark.parametrize("method", ["flat", "profile", "profile_gp",
                                    "smooth"])
def test_toy_pvalues_uniform_under_null(method):
    g = sm.TanGrid(21, 3.0, 61.0, 0.55)
    b = _smooth_rate(g, mean=60.0)
    rng = np.random.default_rng(9)
    if method == "flat":
        scan = rd.FlatScan(b)
    elif method == "profile":
        names, cols, sig = [("norm",)], [np.ones(g.shape)], [0.15]
        _, U = rd.profile_columns(b, names, cols, sig)
        scan = rd.LinearScan(b, U)
    elif method == "profile_gp":
        rngm = np.random.default_rng(3)
        modes = rngm.normal(size=(40, b.size)) * 0.01
        U = np.vstack([(0.15 * b).ravel()[None, :], modes]).T
        scan = rd.LinearScan(b, U)
    else:
        scan = rd.SmoothFitScan(g, 2, b)
    ntoys = 400
    maxz = np.array([scan.stat(rng.poisson(b)) for _ in range(ntoys)])
    s = rd.blind_summary(maxz, 1.0)
    assert s["calibrated"], s
    assert 0.3 < s["p_mean"] < 0.7


def test_blind_summary_detects_injected_signal():
    g = sm.TanGrid(21, 3.0, 61.0, 0.55)
    b = _smooth_rate(g, mean=60.0)
    scan = rd.FlatScan(b)
    rng = np.random.default_rng(11)
    null = np.array([scan.stat(rng.poisson(b)) for _ in range(600)])
    s = rd.blind_summary(null, 1.0, p_detect=0.05)
    thr = s["threshold"]
    sig = 1.0 * _blob(g, 2) * b
    pow_ = np.mean([scan.stat(rng.poisson(b + sig)) >= thr
                    for _ in range(200)])
    assert pow_ > 0.9


def test_l_min_from_power():
    L = np.array([0.3, 0.5, 0.7, 1.0, 1.5, 2.0])
    p = np.array([0.0, 0.0, 0.2, 0.6, 0.9, 1.0])
    assert rd.l_min_from_power(p, L) == (1.0, 0.7)
    assert rd.l_min_from_power(np.zeros(6), L) == (None, None)
    assert rd.l_min_from_power(p[::-1], L[::-1]) == (1.0, 0.7)

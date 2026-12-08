"""Tests for tools/analysis/calibrated_rate.py (C01 r1 product).

Covered:
* identity: identical station and sky maps (same exposure) -> T = 1, the
  calibrated rate equals the measured sky rate, ratio to raw = 1;
* linearity in the simulated maps: T ~ 1/n_sky_sim and ~ n_under;
* exposure handling: T = (n_u/t_u)/(n_s/t_s);
* masks: a bin with no simulated sky counts is "not measurable" (nan), and the
  totals only use covered bins;
* the calibrated/raw ratio is independent of the station map (it is the
  sky data/sim ratio per bin);
* error propagation: the replica error agrees with the large-count formula
  sqrt(1/n_meas + 1/n_under + 1/n_sky) within 15 %.
"""

import math

import numpy as np
import pytest

import calibrated_rate as cr


def test_e02_edges_are_3deg_and_odd():
    e = cr.e02_edges()
    assert len(e) % 2 == 0                     # edges -> odd number of bins
    assert np.allclose(np.diff(e), math.tan(math.radians(3.0)))
    # tan(theta) = 0 sits at a bin *centre*
    c = 0.5 * (e[:-1] + e[1:])
    assert np.any(np.isclose(c, 0.0, atol=1e-12))


def test_identity_station_equals_sky():
    n = np.array([[100.0, 50.0], [20.0, 5.0]])
    t = 100.0
    res = cr.calibrated_rate(n, t, n, t, n, t, replicas=20)
    assert np.allclose(res["T"][n > 0], 1.0)
    assert np.allclose(res["rate"][n > 0], n[n > 0] / t)
    assert np.allclose(res["ratio"][n > 0], 1.0)
    tot = cr.totals(res)
    assert tot["calibrated_rate_hz"] == pytest.approx(n.sum() / t)
    assert tot["ratio"] == pytest.approx(1.0)


def test_transmission_scales_inversely_with_the_sky_map():
    nu = np.array([[40.0]])
    ns = np.array([[80.0]])
    n_meas = np.array([[160.0]])
    t = 10.0
    a = cr.calibrated_rate(n_meas, t, nu, t, ns, t, replicas=10)
    b = cr.calibrated_rate(n_meas, t, nu, t, 4 * ns, t, replicas=10)
    assert a["T"][0, 0] == pytest.approx(0.5)
    assert b["T"][0, 0] == pytest.approx(0.125)
    assert a["rate"][0, 0] == pytest.approx(4 * b["rate"][0, 0])


def test_transmission_scales_with_the_station_map_and_exposures():
    nu = np.array([[30.0]])
    ns = np.array([[60.0]])
    assert cr.transmission(nu, 10.0, ns, 10.0)[0, 0] == pytest.approx(0.5)
    # twice the station exposure at the same counts: half the rate, so T/2
    assert cr.transmission(nu, 20.0, ns, 10.0)[0, 0] == pytest.approx(0.25)
    # twice the sky exposure at the same counts halves the sky rate, so T
    # doubles (the sky *rate* is n_s/t_s, not n_s)
    assert cr.transmission(nu, 10.0, ns, 20.0)[0, 0] == pytest.approx(1.0)
    # twice the station counts: T doubles
    assert cr.transmission(2 * nu, 10.0, ns, 10.0)[0, 0] == pytest.approx(1.0)


def test_empty_sky_bin_is_masked_not_zero():
    nu = np.array([[10.0, 3.0]])
    ns = np.array([[0.0, 5.0]])
    n_meas = np.array([[100.0, 100.0]])
    res = cr.calibrated_rate(n_meas, 1.0, nu, 1.0, ns, 1.0, replicas=20)
    assert not res["covered_mask"][0, 0]
    assert not np.isfinite(res["rate"][0, 0])
    assert res["covered_mask"][0, 1]
    tot = cr.totals(res)
    assert tot["n_bins_covered"] == 1
    assert tot["calibrated_rate_hz"] == pytest.approx(100.0 * 3.0 / 5.0)


def test_ratio_is_independent_of_the_station_map():
    n_meas = np.array([[100.0, 40.0]])
    ns = np.array([[50.0, 20.0]])
    r1 = cr.calibrated_rate(n_meas, 2.0, np.array([[7.0, 3.0]]), 3.0, ns, 1.0,
                            replicas=5)
    r2 = cr.calibrated_rate(n_meas, 2.0, np.array([[70.0, 30.0]]), 3.0, ns, 1.0,
                            replicas=5)
    # rate/raw = (n_meas/t) / (n_sky_sim/t_sky): no station map anywhere
    expect = (n_meas / 2.0) / (ns / 1.0)
    assert np.allclose(r1["ratio"], expect)
    assert np.allclose(r1["ratio"], r2["ratio"])


def test_replica_error_matches_the_analytic_formula():
    rng = np.random.default_rng(7)
    n_meas = rng.integers(200, 600, size=(4, 4)).astype(float)
    n_under = rng.integers(100, 400, size=(4, 4)).astype(float)
    n_sky = rng.integers(100, 500, size=(4, 4)).astype(float)
    res = cr.calibrated_rate(n_meas, 10.0, n_under, 10.0, n_sky, 10.0,
                             replicas=800)
    ok = res["covered_mask"]
    rel = res["err"][ok] / res["rate"][ok]
    ana = cr.analytic_error(n_meas, n_under, n_sky)[ok]
    assert np.allclose(rel, ana, rtol=0.15)


def test_totals_error_is_the_quadrature_of_bin_errors():
    n_meas = np.array([[100.0, 400.0]])
    n_under = np.array([[50.0, 200.0]])
    n_sky = np.array([[80.0, 150.0]])
    res = cr.calibrated_rate(n_meas, 1.0, n_under, 1.0, n_sky, 1.0, replicas=400)
    tot = cr.totals(res)
    assert tot["calibrated_rate_err_hz_stat"] == pytest.approx(
        float(np.sqrt(np.sum(res["err"] ** 2))), rel=1e-12)
    assert tot["raw_rate_hz"] == pytest.approx(float(n_under.sum()))


def test_totals_region_mask():
    n = np.array([[10.0, 10.0]])
    res = cr.calibrated_rate(n, 1.0, n, 1.0, n, 1.0, replicas=5)
    mask = np.array([[True, False]])
    tot = cr.totals(res, mask)
    assert tot["calibrated_rate_hz"] == pytest.approx(10.0)
    assert tot["n_bins_covered"] == 1

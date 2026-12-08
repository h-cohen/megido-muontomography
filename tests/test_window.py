"""E03 angular-window tests: normalisation bookkeeping and the nested-window
check machinery.

The Geant4 side of the window normalisation is verified by the pilot runs
(``scripts/run_e03.sh`` E03_PILOT=1): a windowed run's exposure-normalised
rate equals the full-sky run restricted to the same window.  Here we test the
numbers that comparison relies on (the exact window flux integral and its
solid angle) and the analysis machinery (bin selection with the inset rule,
and the nested-window consistency statistic).
"""

import math
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, os.path.join(ROOT, "tools/analysis"))
sys.path.insert(0, os.path.join(ROOT, "tools/surrogate"))

import e01_maps as em  # noqa: E402
from surrogate.window import (INSET_DEG, MARGIN_DEG, Window,  # noqa: E402
                              analyse_slice, anchor_window,
                              nested_window_check, rate_and_variance,
                              window_flux_integral)


def grid(theta_lo=0.0, theta_hi=90.0, phi_lo=0.0, phi_hi=360.0, step=3.0):
    t = np.arange(theta_lo, theta_hi + 1e-9, step)
    p = np.arange(phi_lo, phi_hi + 1e-9, step)
    if t[-1] < theta_hi:
        t = np.append(t, theta_hi)
    if p[-1] < phi_hi:
        p = np.append(p, phi_hi)
    return t, p


# ------------------------------------------------------------ normalisation

def test_window_flux_equals_unrestricted_flux():
    """A full-sky window is the generator's own flux integral."""
    full = Window(0.0, 60.0, 0.0, 360.0)
    assert full.is_default
    assert window_flux_integral(full) == pytest.approx(
        em.flux_integral(60.0, 7.4499), rel=1e-12)


def test_window_flux_scales_with_phi_span():
    """The flux is azimuth independent: a phi slice scales by dphi / 360."""
    full = window_flux_integral(Window(0.0, 60.0, 0.0, 360.0))
    for phi0, phi1 in ((100.0, 190.0), (0.0, 1.0), (250.0, 360.0)):
        part = window_flux_integral(Window(0.0, 60.0, phi0, phi1))
        assert part == pytest.approx(full * (phi1 - phi0) / 360.0, rel=1e-12)


def test_window_flux_theta_restriction_is_exact():
    """A theta window equals the difference of two unrestricted integrals
    (up to the quadrature grid, which is re-drawn per window)."""
    lo, hi = 20.0, 40.0
    assert (window_flux_integral(Window(0.0, hi, 0.0, 360.0))
            - window_flux_integral(Window(0.0, lo, 0.0, 360.0))) == pytest.approx(
        window_flux_integral(Window(lo, hi, 0.0, 360.0)), rel=1e-6)


def test_window_solid_angle():
    w = Window(20.0, 40.0, 100.0, 190.0)
    expected = (math.radians(90.0)
                * (math.cos(math.radians(20.0)) - math.cos(math.radians(40.0))))
    assert w.solid_angle_sr == pytest.approx(expected, rel=1e-14)
    full = Window(0.0, 60.0, 0.0, 360.0)
    assert full.solid_angle_sr == pytest.approx(
        2.0 * math.pi * (1.0 - math.cos(math.radians(60.0))), rel=1e-14)


# ------------------------------------------------------------- window rules

def test_anchor_window_margins():
    """The analysed region is MARGIN_DEG inside every window edge."""
    w = anchor_window(30.0, 120.0, half_theta_deg=20.0, half_phi_deg=20.0)
    a = w.analysed()
    assert a.theta_min_deg == pytest.approx(w.theta_min_deg + MARGIN_DEG)
    assert a.phi_max_deg == pytest.approx(w.phi_max_deg - MARGIN_DEG)
    assert MARGIN_DEG >= INSET_DEG
    wide = anchor_window(30.0, 120.0, 20.0, 20.0, widen_deg=5.0)
    assert wide.theta_min_deg == pytest.approx(w.theta_min_deg - 5.0)
    assert wide.dphi_deg == pytest.approx(w.dphi_deg + 10.0)


def test_window_validation():
    with pytest.raises(ValueError):
        Window(40.0, 20.0, 0.0, 360.0)
    with pytest.raises(ValueError):
        Window(0.0, 20.0, 190.0, 100.0)
    with pytest.raises(ValueError):
        Window(0.0, 90.5, 0.0, 360.0)
    with pytest.raises(ValueError):
        Window(0.0, 10.0, 0.0, 360.0).analysed(inset_deg=8.0)   # empty


# --------------------------------------------------------- analysis slice

def test_analyse_slice_is_inset_from_every_edge():
    be, bp = grid(step=3.0)
    w = Window(12.0, 48.0, 102.0, 198.0)
    (i0, i1), (j0, j1) = analyse_slice(w, be, bp, inset_deg=8.0)
    t_all = 0.5 * (be[:-1] + be[1:])
    p_all = 0.5 * (bp[:-1] + bp[1:])
    tc = t_all[i0:i1]
    pc = p_all[j0:j1]
    assert tc.min() >= w.theta_min_deg + 8.0 - 1e-9
    assert tc.max() <= w.theta_max_deg - 8.0 + 1e-9
    assert pc.min() >= w.phi_min_deg + 8.0 - 1e-9
    assert pc.max() <= w.phi_max_deg - 8.0 + 1e-9
    # the neighbouring bins are outside the inset rule (slice is maximal)
    if i0 > 0:
        assert t_all[i0 - 1] < w.theta_min_deg + 8.0
    if i1 < len(t_all):
        assert t_all[i1] > w.theta_max_deg - 8.0
    if j0 > 0:
        assert p_all[j0 - 1] < w.phi_min_deg + 8.0
    if j1 < len(p_all):
        assert p_all[j1] > w.phi_max_deg - 8.0


def test_analyse_slice_too_small_window_raises():
    be, bp = grid(step=3.0)
    with pytest.raises(ValueError):
        analyse_slice(Window(0.0, 12.0, 0.0, 360.0), be, bp, inset_deg=8.0)


def test_nested_windows_share_the_analysed_bins():
    be, bp = grid(step=3.0)
    narrow = anchor_window(30.0, 120.0, 20.0, 20.0)
    wide = anchor_window(30.0, 120.0, 20.0, 20.0, widen_deg=5.0)
    ns = analyse_slice(narrow, be, bp)
    ws = analyse_slice(wide, be, bp)
    assert ws[0][0] <= ns[0][0] and ws[0][1] >= ns[0][1]
    assert ws[1][0] <= ns[1][0] and ws[1][1] >= ns[1][1]


# ------------------------------------------------------ nested-window check

def _maps(value, sigma, be, bp):
    shape = (len(be) - 1, len(bp) - 1)
    return np.full(shape, value), np.full(shape, sigma ** 2)


def test_nested_check_passes_for_equal_rates():
    be, bp = grid(step=3.0)
    narrow = anchor_window(30.0, 120.0, 20.0, 20.0)
    wide = anchor_window(30.0, 120.0, 20.0, 20.0, widen_deg=5.0)
    d, v = _maps(1.0e-3, 2.0e-4, be, bp)
    res = nested_window_check(d, d, v, v, narrow, wide, be, bp)
    assert res["n_bins"] > 0
    assert res["chi2"] == pytest.approx(0.0, abs=1e-12)
    assert res["ok"]


def test_nested_check_rejects_a_width_dependent_amplitude():
    be, bp = grid(step=3.0)
    narrow = anchor_window(30.0, 120.0, 20.0, 20.0)
    wide = anchor_window(30.0, 120.0, 20.0, 20.0, widen_deg=5.0)
    d, v = _maps(1.0e-3, 2.0e-4, be, bp)
    # the wide window's Δr is 10 % larger at the anchor centre only: the
    # excess is (0.1 * 1e-3) / 2e-4 = 0.5 sigma per bin -> must pass; make it
    # 10 sigma to check the rejection
    dw = d.copy()
    (i0, i1), (j0, j1) = analyse_slice(narrow, be, bp)
    ic = (i0 + i1) // 2
    jc = (j0 + j1) // 2
    dw[ic, jc] += 10.0 * 2.0e-4
    res = nested_window_check(d, dw, v, v, narrow, wide, be, bp)
    assert not res["ok"]
    assert res["max_abs_z"] == pytest.approx(10.0 / math.sqrt(2.0), rel=1e-6)


def test_nested_check_requires_the_wide_window_to_cover():
    be, bp = grid(step=3.0)
    narrow = anchor_window(30.0, 120.0, 20.0, 20.0)
    smaller = anchor_window(30.0, 120.0, 12.0, 12.0)
    d, v = _maps(1.0e-3, 2.0e-4, be, bp)
    with pytest.raises(ValueError):
        nested_window_check(d, d, v, v, narrow, smaller, be, bp)


def test_rate_and_variance_are_poisson():
    r, var = rate_and_variance(np.array([100.0, 400.0]), 50.0)
    assert np.allclose(r, [2.0, 8.0])
    assert np.allclose(var, [100.0 / 2500.0, 400.0 / 2500.0])
    assert np.allclose(np.sqrt(var) / r, [0.1, 0.05])

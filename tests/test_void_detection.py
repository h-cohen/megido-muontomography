"""Synthetic-input tests for the E02 void-detection procedure.

Covers the likelihood/Asimov formula, the null p-value uniformity, the
sliding-window scan on an injected excess, the monotonicity of Z in the
exposure, and the paired template (L = 0 -> identically zero).
"""

import math

import numpy as np

import void_detection as vd


def _tracks(n=2000, seed=0, theta_max_deg=20.0):
    """Minimal digitise_reco-like tracks dict."""
    rng = np.random.default_rng(seed)
    th = rng.uniform(0.0, theta_max_deg, n)
    ph = rng.uniform(0.0, 360.0, n)
    return {
        "event": np.arange(n, dtype=np.int64),
        "theta_deg": th.astype(np.float32),
        "phi_deg": ph.astype(np.float32),
        "mip_all": np.ones(n, dtype=np.uint8),
        "signal_all": np.ones(n, dtype=np.uint8),
        "has_track": np.ones(n, dtype=np.uint8),
        "clean_all": np.ones(n, dtype=np.uint8),
        "_meta": {"exposure_s": 1.0e5},
    }


def test_bin_edges_and_detector_frame():
    e = vd.bin_edges(3.0, 0.3)
    step = math.tan(math.radians(3.0))
    n = len(e) - 1
    assert n % 2 == 1                     # recentred grid (review r1 #5)
    assert np.allclose(np.diff(e), step)
    # tan(theta) = 0 is a bin *centre*, and the central window is symmetric
    centres = 0.5 * (e[1:] + e[:-1])
    assert abs(centres[n // 2]) < 1e-12
    assert abs(e[n // 2] + 0.5 * step) < 1e-12
    assert abs(e[n // 2 + 1] - 0.5 * step) < 1e-12
    assert vd.central_bin(e) == n // 2
    assert abs(e[0] + e[-1]) < 1e-12
    tr = {"theta_deg": np.array([0.0, 10.0]),
          "phi_deg": np.array([61.0, 61.0])}
    tx, ty = vd.tan_coords(tr, np.array([True, True]))
    assert abs(tx[0]) < 1e-12
    assert abs(ty[0]) < 1e-12
    assert abs(tx[1]) < 1e-12
    assert abs(ty[1] - math.tan(math.radians(10.0))) < 1e-12
    # an even grid is not allowed
    try:
        vd.central_bin(np.linspace(-1, 1, 11))
    except ValueError:
        pass
    else:
        raise AssertionError("central_bin accepted an even grid")


def test_asimov_matches_toys():
    rng = np.random.default_rng(1)
    b = np.full((12, 12), 500.0)
    s = np.zeros_like(b)
    s[4:8, 4:8] = 25.0
    for sig in (0.0, 0.01):
        z_a = vd.fisher_z(b.ravel(), s.ravel(), sig)
        toys = np.array([vd.targeted_score(rng.poisson(b + s), b, s, sig)
                         for _ in range(2000)])
        med = float(np.median(toys))
        assert z_a > 0
        assert abs(med - z_a) / z_a < 0.10, (sig, med, z_a)


def test_null_pvalues_uniform():
    rng = np.random.default_rng(2)
    b = rng.uniform(30.0, 80.0, size=(18, 18))
    z, _ = vd.poisson_toys(b, 0.01, 0.01, (1, 2, 4), 3000, rng)
    half = len(z) // 2
    cal, val = z[:half], z[half:]
    p = np.array([vd.global_p(x, cal) for x in val])
    ks = vd.ks_uniform(p)
    assert ks["n"] > 1000
    assert ks["p"] > 0.01, ks


def test_scan_finds_injected_excess():
    # Asimov excess in a 3x3 patch at (10, 10)
    b = np.full((21, 21), 30.0)
    counts = b.copy()
    counts[9:12, 9:12] += 12.0
    z, r, ij, _ = vd.max_local_z(counts, b, 0.0, 0.0, (1, 2, 4))
    assert z > 5.0
    assert abs(ij[0] - 10) <= 2 and abs(ij[1] - 10) <= 2
    # and a toy-based global p is small
    rng = np.random.default_rng(3)
    null, _ = vd.poisson_toys(b, 0.0, 0.0, (1, 2, 4), 500, rng)
    assert vd.global_p(z, null) < 0.02


def test_z_monotonic_in_T():
    b = np.full((10, 10), 200.0)
    s = np.zeros_like(b)
    s[4:6, 4:6] = 4.0
    T = np.logspace(3, 9, 25)
    for sig in (0.0, 0.02):
        Z = np.array([vd.fisher_z(b.ravel() * t, s.ravel() * t, sig)
                      for t in T])
        assert np.all(np.diff(Z) > -1e-9), sig


def test_paired_zero_difference():
    tr = _tracks(3000)
    edges = vd.bin_edges(3.0, 0.4)
    tpl = vd.excess_template(tr, tr, edges, "mip", 1e5, 1e5,
                             n_events_void=3000)
    assert np.allclose(tpl["dr"], 0.0)
    assert np.all(tpl["n0"] == tpl["nv"])


def test_paired_prefix_exposure():
    # 2000 reference tracks over 2000 s; the void run is the first 1000
    # events over 1000 s, so the paired difference must be zero.
    n = 2000
    tr = {
        "event": np.arange(n, dtype=np.int64),
        "theta_deg": np.zeros(n, dtype=np.float32),
        "phi_deg": np.full(n, 61.0, dtype=np.float32),
        "mip_all": np.ones(n, dtype=np.uint8),
        "signal_all": np.ones(n, dtype=np.uint8),
        "has_track": np.ones(n, dtype=np.uint8),
        "clean_all": np.ones(n, dtype=np.uint8),
        "_meta": {"exposure_s": 2000.0, "events_generated": 2000.0},
    }
    void = {k: (v[:1000] if isinstance(v, np.ndarray) else v)
            for k, v in tr.items()}
    void["_meta"] = {"exposure_s": 1000.0, "events_generated": 1000.0}
    edges = vd.bin_edges(3.0, 0.3)
    tpl = vd.excess_template(tr, void, edges, "mip", 2000.0, 1000.0,
                             n_events_void=1000)
    assert np.allclose(tpl["dr"], 0.0), tpl["dr"].max()


def test_t_det_interpolation():
    T = np.array([1.0, 10.0, 100.0])
    v = np.array([1.0, 3.0, 5.0])
    td = vd.t_det_from_curve(T, v, 2.0)
    assert td is not None
    assert abs(math.log10(td) - 0.5) < 0.1
    assert vd.t_det_from_curve(T, np.array([0.1, 0.2, 0.3]), 3.0) is None


def test_centroid_and_lateral_error():
    edges = vd.bin_edges(3.0, 0.3)
    n = len(edges) - 1
    b = np.zeros((n, n))
    counts = np.zeros((n, n))
    i = j = n // 2
    counts[i, j] = 10.0
    cen = vd.centroid_in_window(counts, b, (i, j), 1, edges)
    assert cen is not None
    c0 = 0.5 * (edges[i] + edges[i + 1])
    assert abs(cen[0] - c0) < 1e-12 and abs(cen[1] - c0) < 1e-12
    assert abs(c0) < 1e-12               # recentred: the central bin is 0
    # one bin off -> one bin width in tan angle
    counts2 = np.zeros((n, n))
    counts2[i + 1, j] = 10.0
    c2 = vd.centroid_in_window(counts2, b, (i, j), 1, edges)
    step = math.tan(math.radians(3.0))
    assert abs(c2[0] - step) < 1e-9
    assert abs(vd.lateral_error_m(step, 0.0, 14.6009)
               - 14.6009 * step) < 1e-9


# ------------------------------------------------ Amendment A (2026-12-05)
def test_template_error_in_z_a():
    """The template MC error lowers Z_A and bounds it for a noisy template."""
    b = np.full((8, 8), 100.0)
    s = np.zeros_like(b)
    s[3:5, 3:5] = 4.0
    z0 = vd.fisher_z(b.ravel(), s.ravel(), 0.0, 0.0)
    z1 = vd.fisher_z(b.ravel(), s.ravel(), 0.0, 0.0,
                     vd.template_rel_error({"dr": s, "err": 0.2 * s}))
    z2 = vd.fisher_z(b.ravel(), s.ravel(), 0.0, 0.0, np.full(s.size, 1.0))
    assert z0 > z1 > z2 > 0.0
    # a 100 % per-bin template error cannot be compensated by statistics:
    # Z saturates at sqrt(sum(s^2/(b+s^2))) = sqrt(4*16/116) = 0.74
    assert abs(z2 - math.sqrt(4 * 16.0 / (100.0 + 16.0))) < 1e-9
    # an error-free template gives the pre-Amendment value
    assert abs(vd.fisher_z(b.ravel(), s.ravel(), 0.0, 0.0,
                           np.zeros(s.size)) - z0) < 1e-12


def test_t_grid_1h_to_10yr():
    T = np.asarray(vd.DEFAULT_T_GRID, float)
    yr = 365.25 * 86400.0
    assert abs(T[0] - 3600.0) < 1e-6
    assert abs(T[-1] - 10.0 * yr) / (10.0 * yr) < 1e-9
    assert np.all(np.diff(T) > 0)
    assert np.allclose(np.diff(np.log10(T)), np.diff(np.log10(T))[0])
    assert T[0] < 86400.0 and T[-1] > 86400.0 * 365.25


def test_mc_limited_flag():
    b = np.full((6, 6), 10.0)
    dr = np.zeros_like(b)
    dr[2:4, 2:4] = 1.0
    err = np.zeros_like(b)
    err[2:4, 2:4] = 0.1            # 10 % in the peak window
    tpl = {"dr": dr, "err": 0.1 * dr, "err_paired": err,
           "peak": vd.peak_window_stats(dr, err, err, radius_bins=0)}
    q = vd.template_quality(tpl)
    assert q["mc_limited"] is False
    assert abs(q["rel_mc_error_used"] - 0.1) < 1e-9
    tpl2 = dict(tpl, err_paired=0.3 * dr)
    tpl2["peak"] = vd.peak_window_stats(dr, 0.3 * dr, 0.3 * dr,
                                        radius_bins=0)
    assert vd.template_quality(tpl2)["mc_limited"] is True


def test_monotonicity_check():
    sizes = [0.3, 0.5, 2.0]
    assert vd.monotonic_violations(sizes, [1e6, 1e5, 1e4]) == []
    assert vd.monotonic_violations(sizes, [None, 1e5, 1e4]) == []
    v = vd.monotonic_violations(sizes, [1e4, 1e5, 1e6])
    assert [0.3, 0.5] in v and [0.5, 2.0] in v
    # smaller void detected, larger never detected -> violation
    assert vd.monotonic_violations(sizes, [1e6, None, None]) == [[0.3, 0.5],
                                                                [0.3, 2.0]]


def test_targeted_per_void_reference():
    """A targeted template uses its own reference run and exposure."""
    tr = _tracks(4000)
    void = {k: (v.copy() if isinstance(v, np.ndarray) else v)
            for k, v in tr.items()}
    void["_meta"] = {"exposure_s": 5.0e4, "events_generated": 4000}
    edges = vd.bin_edges(3.0, 0.3)
    tpl = vd.excess_template(tr, void, edges, "mip", 5.0e4, 5.0e4,
                            n_events_void=None, pair=False, paired_err=True)
    assert np.allclose(tpl["dr"], 0.0)
    assert tpl["err_paired"] is not None
    q = vd.template_quality({"dr": tpl["dr"], "err": tpl["err"],
                            "err_paired": tpl["err_paired"],
                            "peak": vd.peak_window_stats(
                                tpl["dr"], tpl["err"], tpl["err_paired"])})
    assert q["mc_limited"] is False          # zero excess, zero error


def test_size_from_tag():
    assert vd.size_from_tag("L2.0") == 2.0
    assert vd.size_from_tag("m0.5_L0.3") == 0.3
    assert vd.size_from_tag("ref") is None


def test_flip_lists_include_vanish_and_appear():
    """An event detected in only one run is a window-crossing flip."""
    n = 10
    tr = {
        "event": np.arange(n, dtype=np.int64),
        "theta_deg": np.full(n, 1.0, dtype=np.float32),
        "phi_deg": np.full(n, 61.0, dtype=np.float32),
        "mip_all": np.ones(n, dtype=np.uint8),
        "_meta": {"exposure_s": 10.0, "events_generated": float(n)},
    }
    # the void run loses event 9 and gains event 10
    void = {
        "event": np.concatenate([np.arange(9), np.array([10])]).astype(np.int64),
        "theta_deg": np.full(10, 1.0, dtype=np.float32),
        "phi_deg": np.full(10, 61.0, dtype=np.float32),
        "mip_all": np.ones(10, dtype=np.uint8),
        "_meta": {"exposure_s": 10.0, "events_generated": float(n)},
    }
    edges = vd.bin_edges(3.0, 0.3)
    a, b = vd.flip_lists(tr, void, edges, "mip")
    assert len(a) == 2
    # union of both event sets; event 9's reference bin is the central bin
    assert set(a.tolist()) == {-1, int(vd._event_bin_index(
        tr, tr["mip_all"] > 0, edges)[1][9])}
    assert set(b.tolist()) == {-1, vd._event_bin_index(
        void, void["mip_all"] > 0, edges)[1][9]}
    tpl = vd.excess_template(tr, void, edges, "mip", 10.0, 10.0, None,
                             pair=False, paired_err=True)
    c = vd.central_window_stats(tpl)
    assert c["n_window_crossing_flips"] == 2
    assert abs(c["excess_err_window_hz"] - math.sqrt(2.0) / 10.0) < 1e-12


# ------------------------------------------------- review r1 (2026-12-05)
def test_central_window_is_symmetric_and_3x3():
    """The recentred grid puts the void at the centre of a symmetric 3x3."""
    e = vd.bin_edges(3.0, 0.4)
    n = len(e) - 1
    i = (n - 1) // 2
    dr = np.zeros((n, n))
    dr[i, i] = 1.0
    err = np.zeros((n, n))
    tpl = {"dr": dr, "err": err, "err_paired": err, "flip_a": np.array([]),
           "flip_b": np.array([]), "t_void": 1.0}
    c = vd.central_window_stats(tpl)
    assert c["window_bins"] == 9
    assert c["window_center_bin"] == [i, i]
    assert abs(c["excess_hz"] - 1.0) < 1e-12
    c5 = vd.central_window_stats(tpl, radius_bins=2)
    assert c5["window_bins"] == 25
    # a box centred on 0 is fully inside the central 3x3, not split 2x2
    assert abs(e[i] + 0.5 * (e[i + 1] - e[i])) < 1e-12


def test_null_map_smoothing_variance_and_pulls():
    """Kernel smoothing: rate unbiased in the interior, MC error propagated."""
    rng = np.random.default_rng(4)
    n = 25
    x = np.arange(n) - n // 2
    X, Y = np.meshgrid(x, x, indexing="ij")
    rate0 = 40.0 * np.exp(-(X ** 2 + Y ** 2) / (2.0 * 7.0 ** 2)) + 1.0
    counts = rng.poisson(rate0)
    rate, rel = vd.smooth_rate_map(counts, 1.0, 2.0)
    inner = (np.abs(X) < 5) & (np.abs(Y) < 5)
    assert np.median(np.abs(rate[inner] - rate0[inner]) / rate0[inner]) < 0.3
    # reported per-bin MC error vs the toy scatter of the smoothed map
    reps = np.array([vd.smooth_rate_map(rng.poisson(rate0), 1.0, 2.0)[0]
                     for _ in range(150)])
    sd = reps.std(axis=0)
    use = inner & (rate0 > 8)
    ratio = sd[use] / (rate[use] * rel[use])
    assert 0.6 < float(np.median(ratio)) < 1.6, np.median(ratio)
    # the smoothed map's pulls are closer to unit than the raw sparse map's
    # (independent Poisson realisation as "data")
    data = rng.poisson(rate0)
    diag = vd.null_map_pulls(data, rate, rel)
    raw = vd.null_map_pulls(data, counts, 1.0 / np.sqrt(np.maximum(counts, 1)))
    assert abs(diag["mean"]) < 0.15
    assert abs(diag["rms"] - 1.0) < 0.2
    assert abs(raw["rms"] - 1.0) > abs(diag["rms"] - 1.0)
    # sigma <= 0 is the raw map with Poisson errors
    r0, e0 = vd.smooth_rate_map(counts, 1.0, 0.0)
    assert np.allclose(r0, counts)
    assert abs(e0[counts > 0][0] - 1.0 / math.sqrt(counts[counts > 0][0])) < 1e-12


def test_ks_gate_and_gated_t_det():
    """The null-p KS is gating: uncalibrated points cannot produce T_det."""
    rng = np.random.default_rng(5)
    good = vd.calibration_gate(rng.uniform(size=3000), 0.01)
    assert good["calibrated"] is True
    assert abs(good["p_mean"] - 0.5) < 0.05
    bad = vd.calibration_gate(rng.uniform(0.0, 0.5, size=3000), 0.01)
    assert bad["calibrated"] is False
    assert bad["p_mean_pull"] < -5.0
    # empirical-CDF p-values: the one-sample KS is anti-conservative, the
    # two-sample KS of the two max-Z samples is the valid gating test
    cal = rng.poisson(5.0, size=5000).astype(float)
    val = rng.poisson(5.0, size=5000).astype(float)
    pr = vd.randomized_pvalues(val, cal, np.random.default_rng(7))
    g = vd.calibration_gate(pr, 0.01, cal_maxz=cal, val_maxz=val)
    assert g["p_one_sample"] < g["p"]          # one-sample is anti-conservative
    assert g["calibrated"] is True
    # a genuine shift is caught by the two-sample gate
    g2 = vd.calibration_gate(
        vd.randomized_pvalues(val, cal, np.random.default_rng(8)), 0.01,
        cal_maxz=cal, val_maxz=val + 3.0)
    assert g2["calibrated"] is False
    # a discrete max-Z statistic: randomised p-values are uniform, the naive
    # empirical p-values are not (ties at low exposure)
    disc = rng.poisson(3.0, size=4000)
    cal, val = disc[:2000], disc[2000:]
    pr = vd.randomized_pvalues(val, cal, np.random.default_rng(7))
    naive = np.array([vd.global_p(z, cal) for z in val])
    assert vd.ks_uniform(pr)["p"] > 0.01, vd.ks_uniform(pr)
    assert vd.ks_uniform(pr)["D"] < vd.ks_uniform(naive)["D"]
    T = np.array([1.0, 10.0, 100.0])
    v = np.array([0.2, 0.6, 0.95])
    t, st = vd.t_det_gated(T, v, np.array([True, False, True]), 0.5)
    assert t is None and st == "not calibrated"
    t, st = vd.t_det_gated(T, v, np.ones(3, bool), 0.5)
    assert st == "calibrated" and 1.0 < t < 10.0
    # a failure above the crossing does not invalidate the crossing
    t, st = vd.t_det_gated(T, v, np.array([True, True, False]), 0.5)
    assert st == "calibrated" and 1.0 < t < 10.0
    # no crossing and an uncalibrated point -> not calibrated
    t, st = vd.t_det_gated(T, np.array([0.1, 0.2, 0.3]),
                           np.array([True, True, False]), 0.5)
    assert t is None and st == "not calibrated"
    # no crossing and all calibrated -> not reached
    t, st = vd.t_det_gated(T, np.array([0.1, 0.2, 0.3]),
                           np.ones(3, bool), 0.5)
    assert t is None and st == "not reached"


def test_targeted_score_includes_template_error():
    """r1 #3: targeted_score uses the same template-error variance as Z_A."""
    rng = np.random.default_rng(6)
    b = np.full((10, 10), 200.0)
    s = np.zeros_like(b)
    s[4:6, 4:6] = 20.0
    st = np.zeros_like(b)
    st[4:6, 4:6] = 0.5
    za = vd.fisher_z(b.ravel(), s.ravel(), 0.02, 0.02, st)
    za0 = vd.fisher_z(b.ravel(), s.ravel(), 0.02, 0.02)
    assert za < za0
    toys = np.array([vd.targeted_score(rng.poisson(b + s), b, s, 0.02, 0.02,
                                       st) for _ in range(2000)])
    med = float(np.median(toys))
    assert abs(med - za) / za < 0.10, (med, za)
    # on the same counts the template error lowers the score
    counts = rng.poisson(b + s)
    assert vd.targeted_score(counts, b, s, 0.02, 0.02, st) < \
        vd.targeted_score(counts, b, s, 0.02, 0.02)

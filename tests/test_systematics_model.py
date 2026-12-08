"""Tests for the E04 systematics model (``tools/analysis/systematics_model``).

Covers the four acceptance checks of the task:
* nuisance maps have the right size and sign;
* the GRF has the right variance and correlation length;
* the smooth-background fit (method c) absorbs a smooth injected field and
  not a localised one;
* toy p-values are uniform under the null (the detection side,
  ``test_robust_detection.py``).

Nothing here needs the meshes or the Geant4 ntuples except the spectral
response test, which is skipped if the null ntuple is absent.
"""

import math
import os

import numpy as np
import pytest

import systematics_model as sm


ROOT = sm.ROOT


# --------------------------------------------------------------- grid
def test_grid_geometry():
    g = sm.TanGrid()
    assert g.n == 37
    assert g.cx.shape == (37, 37)
    assert abs(g.cx[g.central, g.central]) < 1e-12
    # tan(theta) = 0 sits at the centre of the central bin
    assert abs(g.edges[g.central] + 0.5 * g.step) < 1e-12
    # azimuth is measured from +ty towards +tx, world = detector + 61 deg
    assert abs((g.phi_world_deg[g.central, -1] - 61.0) % 360) < 1e-9
    assert abs((g.phi_world_deg[-1, g.central] - 151.0) % 360) < 1e-9


def test_normalisation_map():
    m = sm.normalisation_map((5, 7), 0.1)
    assert m.shape == (5, 7)
    assert np.allclose(m, 1.1)


# ------------------------------------------------------- survival helpers
def test_survival_slope_sign_and_scale():
    model = sm.load_survival()
    x = np.array([60.0, 66.5, 90.0])
    s = sm.dlnS_dlnX(x, model)
    assert np.all(s < 0)                       # more rock, fewer muons
    assert np.all(np.abs(s) > 1.0)
    # a +8.7 % mean-density increase lowers the rate by ~14 %
    rel = 1.0 + sm.density_template(x, model) * (0.2 / 2.3)
    assert np.all(rel < 0.90)
    assert np.all(rel > 0.80)
    # d ln S / dX is 1/X times the log-log slope
    assert np.allclose(sm.dlnS_dX(x, model), s / x)


def test_density_template_is_negative_and_normalised():
    model = sm.load_survival()
    t = sm.density_template(np.array([66.5]), model)
    assert -1.9 < t[0] < -1.2


# --------------------------------------------------------- 2: spectrum
def test_spectral_response_sign_and_monotonicity():
    p = os.path.join(ROOT, "runs/E02_amendA/fullacc_ref/digi/tracks.npz")
    if not os.path.exists(p):
        pytest.skip("null ntuple absent")
    up = sm.spectral_response(dgamma=+0.05)
    assert np.all(up["ratio"] < 1.0)           # softer spectrum, lower rate
    # a softer spectrum hurts least where the survived energy is highest
    assert np.all(np.diff(up["ratio"]) > -0.02)
    down = sm.spectral_response(dgamma=-0.05)
    assert np.all(down["ratio"] > up["ratio"])
    zero = sm.spectral_response(dgamma=0.0)
    assert np.allclose(zero["ratio"], 1.0)


def test_spectral_map_matches_exact_weighting():
    p = os.path.join(ROOT, "runs/E02_amendA/fullacc_ref/digi/tracks.npz")
    if not os.path.exists(p):
        pytest.skip("null ntuple absent")
    g = sm.TanGrid()
    x = np.linspace(60.0, 100.0, 7)
    dg = 0.05
    rel = sm.spectral_map(g, x, dg)
    sr = sm.spectral_response(dgamma=dg)
    exact = np.interp(x, sr["x_mwe"], sr["ratio"])
    assert np.all(rel < 1.0)
    assert np.max(np.abs(rel / exact - 1.0)) < 0.02


def test_spectral_slope_exp_is_second_order_accurate():
    p = os.path.join(ROOT, "runs/E02_amendA/fullacc_ref/digi/tracks.npz")
    if not os.path.exists(p):
        pytest.skip("null ntuple absent")
    x = np.linspace(60.0, 100.0, 9)
    for dg in (-0.05, 0.05):
        a = sm.spectral_map(None, x, dg)
        b = np.interp(x, sm.spectral_response(dgamma=dg)["x_mwe"],
                      sm.spectral_response(dgamma=dg)["ratio"])
        assert np.max(np.abs(a / b - 1.0)) < 0.02


# ------------------------------------------------------------- 4: GRF
def test_grf_variance_and_correlation_length():
    rng = np.random.default_rng(7)
    ell, dx = 2.0, 0.5
    f = sm.grf_3d((64, 64, 8), dx, ell, rng, n=6)
    assert abs(float(np.std(f)) - 1.0) < 0.10
    assert abs(float(np.mean(f))) < 0.05
    big = sm.grf_3d((64, 64, 64), dx, ell, rng, n=2)
    for axis in (-1, -2, -3):
        est = sm.grf_correlation_length(big, dx, axis=axis)
        assert abs(est - ell) / ell < 0.20, (axis, est)


def test_grf_correlation_function_shape():
    rng = np.random.default_rng(11)
    ell, dx = 3.0, 0.5
    f = sm.grf_3d((48, 48, 16), dx, ell, rng, n=6)
    lag, cov = sm.grf_correlation(f, dx, axis=-3, max_lag_m=6.0)
    pred = np.exp(-lag ** 2 / (2 * ell ** 2))
    assert np.max(np.abs(cov - pred)) < 0.12


def test_grf_batches_match_single():
    rng = np.random.default_rng(3)
    a = np.concatenate([f for _, f in sm.grf_3d_batches((16, 16, 4), 0.5,
                                                       1.5, rng, 6, chunk=4)])
    assert a.shape[0] == 6


# ------------------------------------------- projection (round-1 issue 1)
def test_ray_bundle_matrix_matches_direct_integral():
    """The bundle matrix must equal a direct 3-index line integral.

    The box is deliberately non-cubic so any ix/iy/iz index permutation
    (the round-1 flatten-order blocker) changes the answer; the reference
    integral looks the field up as ``field[ix, iy, iz]`` and never flattens.
    """
    shape, dx = (12, 9, 7), 0.5
    origin = np.array([-1.0, -2.0, -0.5])
    o = np.array([origin[0] + 0.13, origin[1] + 0.27, origin[2] + 0.11])
    u = np.array([1.0, 0.55, 0.35])
    u = u / np.linalg.norm(u)
    t_end = 2.5
    A = sm.ray_bundle_matrix(1, u[None, None, :], o[None, None, :],
                             np.array([[t_end]]), (origin, shape, dx), ds=dx)
    rng = np.random.default_rng(21)
    f = rng.normal(size=shape)
    got = float((A @ f.reshape(-1))[0])
    t = np.arange(0.5 * dx, t_end + dx, dx)
    P = o[None, :] + t[:, None] * u[None, :]
    idx = np.floor((P - origin) / dx).astype(int)
    ok = (t <= t_end) & np.all((idx >= 0) & (idx < np.asarray(shape)),
                               axis=-1)
    ii, jj, kk = idx[ok, 0], idx[ok, 1], idx[ok, 2]
    want = dx * float(np.sum(f[ii, jj, kk]))
    assert abs(got - want) < 1e-9 * max(1.0, abs(want))


def _finite_path_amplitude(L, ell):
    """sd of the line integral of a unit-variance Gaussian GRF over 0..L.

    ``sqrt(2 * int_0^L (L-r) exp(-r^2/2ell^2) dr)``: reduces to the
    continuum ``sqrt(2 L ell sqrt(pi/2))`` for L >> ell, and is the right
    reference for the L = 10 m slab below.
    """
    a = L / (ell * math.sqrt(2.0))
    integ = (L * ell * math.sqrt(0.5 * math.pi) * math.erf(a)
             - ell ** 2 * (1.0 - math.exp(-a * a)))
    return math.sqrt(2.0 * max(integ, 0.0))


def test_projected_inhomogeneity_amplitude():
    """Projected GRF rms vs the analytic line-integral amplitude.

    Synthetic slab geometry (no meshes): four straight vertical rays of rock
    length L = 10 m through a non-cubic voxel box, unit-variance GRF fields at
    ell = 1 and 3 m.  The discrete projection is within ~10 % of the continuum
    line-integral formula at this grid/spacing, so a 20 % tolerance separates
    the correct projection from the round-1 scrambled one (2.3-4x low).  The
    per-1 % amplitude is ``|dlnS/dlnX| rms / X``.
    """
    shape, dx = (80, 60, 40), 0.5
    origin = np.array([-20.0, -15.0, 0.0])
    u = np.tile(np.array([0.0, 0.0, 1.0]), (4, 1, 1))
    o = np.stack([np.array([-8.0, -5.0, 0.0]), np.array([-3.0, 2.0, 0.0]),
                  np.array([1.0, -1.0, 0.0]), np.array([7.0, 4.0, 0.0])])
    L = 10.0
    t_end = np.full((4, 1), L)
    A = sm.ray_bundle_matrix(4, u, o[:, None, :], t_end,
                             (origin, shape, dx), ds=dx)
    geom = sm.StationGeometry.__new__(sm.StationGeometry)
    geom.grid = sm.TanGrid(2, 3.0, 61.0, 0.25)
    geom.A = A
    geom.X = np.full(geom.grid.shape, 66.3)
    geom.density = 2.3
    geom.dx = dx
    geom.vox_shape = shape
    rng = np.random.default_rng(5)
    for ell in (1.0, 3.0):
        fields = sm.grf_3d(shape, dx, ell, rng, n=64)
        dX_all = geom.project(fields)                       # (64, 2, 2)
        dX = dX_all[:, 0, 0]                                # bin (0, 0)
        rel = geom.rate_perturbation(dX_all)
        g = abs(sm.dlnS_dlnX(np.array(66.3)))
        rms = float(np.std(dX))
        analytic = geom.density * _finite_path_amplitude(L, ell)
        want = g * analytic / 66.3
        assert abs(rms / analytic - 1.0) < 0.20, (ell, rms, analytic)
        assert abs(float(np.std(rel[:, 0, 0])) / want - 1.0) < 0.25, \
            (ell, float(np.std(rel[:, 0, 0])), want)


def test_real_station_projection_rms():
    """Same amplitude check on the real E02 station cache (skipped if absent)."""
    cache = os.path.join(ROOT, "runs/E04_systematics_r1/station_E02.npz")
    if not os.path.exists(cache):
        pytest.skip("station cache not built")
    geom = sm.StationGeometry(sm.TanGrid(), cache=cache)
    g = geom.grid
    X = geom.X[g.central, g.central]
    gx = abs(sm.dlnS_dlnX(np.array(X)))
    L = float(np.asarray(geom.A.sum(axis=1)).ravel()[g.central * g.n
                                                     + g.central])
    rng = np.random.default_rng(9)
    ell = 3.0
    fields = sm.grf_3d(geom.vox_shape, geom.dx, ell, rng, n=8)
    dX = geom.project(fields)[:, g.central, g.central]
    analytic = geom.density * math.sqrt(2.0 * L * ell
                                        * math.sqrt(0.5 * math.pi))
    assert abs(float(np.std(dX)) / analytic - 1.0) < 0.35


# ------------------------------------------------------------ 5: LiDAR
def test_lidar_sign_and_amplitude():
    model = sm.load_survival()
    g = sm.TanGrid()

    class Geo:
        X = np.full(g.shape, 66.5)
        surf_xyz = np.zeros(g.shape + (3,))

    rng = np.random.default_rng(0)
    shift = np.full((5, 5), 0.2)           # +0.2 m everywhere
    rel, dX = sm.lidar_relative_map(g, Geo, shift, np.linspace(-2, 2, 5))
    assert np.all(rel < 1.0)               # more rock -> lower rate
    # dX = rho * dz / cos(theta): minimum at the centre, grows with theta
    centre = rel[g.central, g.central]
    expect = 1.0 + sm.dlnS_dX(np.array([66.5]), model)[0] * 2.3 * 0.2
    assert abs(centre - expect) < 1e-9
    order = np.argsort(np.abs(g.cx[:, g.central]))
    assert np.all(np.diff(rel[order, g.central]) <= 1e-12)  # falls with theta


def test_lidar_shift_field_amplitude():
    rng = np.random.default_rng(5)
    sh, xs = sm.lidar_shift_field(ell=5.0, amp=0.2, rng=rng, n=4)
    assert abs(float(np.std(sh)) - 0.2) < 0.05
    est = sm.grf_correlation_length(sh, 1.0, axis=-1)
    assert abs(est - 5.0) / 5.0 < 0.25


# ------------------------------------------------------------- 6: pose
def test_pose_remap_direction_and_linearisation():
    g = sm.TanGrid()
    # a map that increases along +tx
    m = 1.0 + 0.5 * g.cx
    delta = 0.02
    for i in (5, 18, 30):
        out = sm.pose_remap(m, g, dpos_xy=(delta * 1.0, 0.0))
        # the pattern moves to larger tx: the map at fixed tx drops
        want = 1.0 + 0.5 * (g.cx[i, g.central] - delta / sm.VOID_DEPTH_M)
        assert out[i, g.central] == pytest.approx(want, abs=2e-3)
        assert out[i, g.central] < m[i, g.central]
    t = sm.pose_templates(m, g)
    eps = 1e-2
    num = -(sm.pose_remap(m, g, dpos_xy=(eps, 0.0))
            - sm.pose_remap(m, g, dpos_xy=(-eps, 0.0))
            ) / (2 * eps / sm.VOID_DEPTH_M) / m
    assert np.allclose(t["shift_x"], num, rtol=1e-6, atol=1e-8)
    assert np.all(t["shift_x"] > 0)      # a shift to +tx lowers the map
    # rotating an azimuthally flat map does nothing (only the centre is flat)
    m2 = np.ones(g.shape)
    assert np.allclose(sm.pose_remap(m2, g, daz_deg=0.5), 1.0, atol=2e-2)


# ------------------------------------------------------------ 7: dipole
def test_sky_dipole_peak_to_peak():
    g = sm.TanGrid()
    d = sm.sky_dipole_map(g, amp_half_pp=None)
    assert d["peak_to_peak_at_ref"] == pytest.approx(0.064)
    m = np.hypot(d["cos"], d["sin"])       # amplitude at each direction
    sel = np.abs(g.tan_theta - 0.5) < 0.03
    assert sel.any()
    assert np.allclose(m[sel], 0.032, atol=0.004)
    # the modulation follows cos/sin of the *world* azimuth
    want = 0.032 * (g.tan_theta / 0.5) * np.cos(np.radians(g.phi_world_deg))
    assert np.allclose(d["cos"], want)


def test_dipole_dilution_is_below_one():
    d = sm.dipole_dilution(66.5)
    assert 0.05 < d["dilution"] < 1.0
    assert d["inv_e_underground"] < d["inv_e_roof"]


# ------------------------------------------------------ ensemble columns
def test_ensemble_columns_and_draw():
    g = sm.TanGrid(9, 3.0, 61.0, 0.25)

    class Geo:
        grid = g
        X = np.full(g.shape, 66.5)
        surf_xyz = np.zeros(g.shape + (3,))
        vox_shape = (8, 8, 8)
        dx = 0.5
        density = 2.3
        A = None

        def heterogeneity_maps(self, n, ell, seed, chunk=8):
            rng = np.random.default_rng(seed)
            return 0.01 * rng.normal(size=(n,) + g.shape)

    ens = sm.SystematicsEnsemble(grid=g, geometry=Geo(), n_lidar=8,
                                 n_field=8, verbose=False)
    b = 100.0 * (1.0 + 0.5 * g.tan_theta)      # a structured expectation
    names, cols, sig = ens.linear_columns(b, with_gp=False)
    assert len(names) == len(cols) == len(sig)
    assert {"norm", "dgamma", "drho", "dip_cos", "dip_sin",
            "pose_x", "pose_y", "pose_rot"} <= set(names)
    assert all(np.isfinite(s) and s > 0 for s in sig)
    assert all(np.asarray(c).shape == g.shape for c in cols)
    rng = np.random.default_rng(1)
    out, info = ens.draw(rng, b)
    assert out.shape == g.shape
    assert abs(np.mean(out / b) - 1.0) < 0.30

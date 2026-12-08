"""S01 surrogate tests: geometry identities, the zero-size void, the vertical
chord, a monotone S(X) and the per-map speed target.

Synthetic meshes are exact boxes, so the expected rock lengths are analytic.
Real-mesh tests are skipped when the gitignored LiDAR data are absent.
"""

import math
import os
import sys
import time

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, os.path.join(ROOT, "tools", "survey"))
sys.path.insert(0, os.path.join(ROOT, "tools", "surrogate"))

from surrogate.geometry import (BoxVoid, Station, aperture_offsets,  # noqa: E402
                                box_chord, cover_check, load_meshes,
                                rock_opacity_map)
from surrogate.kernel import (Kernel, build_kernel,  # noqa: E402
                              build_msc_kernel)
from surrogate.model import (StationOpacities, null_rate_map,  # noqa: E402
                             predicted_reco_map, void_ratio_map,
                             void_template)
from surrogate.survival import csda_survival, fit_survival  # noqa: E402
from survey.mesh import Mesh  # noqa: E402

DATA = os.path.join(ROOT, "data/geometry/sw_stairs_15m_az61")
DATA_OK = os.path.exists(os.path.join(DATA, "terrain.tmesh"))
SURV = os.path.join(ROOT, "runs/E02_analysis_final/surrogate_inputs/"
                          "survival_vs_opacity.npz")
SURV_OK = os.path.exists(SURV)
NULLS = ("runs/E02_amendA/fullacc_ref/digi/tracks.npz",
         "runs/E02_fullacc_ext/digi/tracks.npz")
NULLS_OK = all(os.path.exists(os.path.join(ROOT, p)) for p in NULLS)
Z_VOID = 14.600919690150668


def box_mesh(lo, hi):
    """Closed axis-aligned box as 12 triangles."""
    x0, y0, z0 = lo
    x1, y1, z1 = hi
    v = np.array([[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0],
                  [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]],
                 dtype=float)
    f = np.array([[0, 1, 2], [0, 2, 3], [4, 6, 5], [4, 7, 6],
                  [0, 4, 5], [0, 5, 1], [1, 5, 6], [1, 6, 2],
                  [2, 6, 7], [2, 7, 3], [3, 7, 4], [3, 4, 0]])
    return Mesh(v, f, leaf_size=2)


# --------------------------------------------------------------- geometry

def test_rock_opacity_identity():
    """Vertical rock = (terrain height - tunnel height) * density."""
    terr = box_mesh((-10, -10, -10), (10, 10, 30))
    tun = box_mesh((-5, -5, 0), (5, 5, 2))
    o = np.array([[0.0, 0.0, 1.0]])
    u = np.array([[0.0, 0.0, 1.0]])
    x = rock_opacity_map(None, o, u, terr, tun, density=2.3)
    assert x[0] == pytest.approx((29.0 - 1.0) * 2.3, abs=1e-9)


def test_tilted_rock_length():
    """A 45 deg ray through a slab has length 1/cos(45) times the vertical."""
    terr = box_mesh((-50, -50, -10), (50, 50, 10))
    # the origin must start inside both solids (the detector sits in the tunnel)
    tun = box_mesh((-50, -50, -10), (50, 50, -9.999))
    th = math.radians(45.0)
    o = np.array([[0.0, 0.0, -10.0]])
    u = np.array([[math.sin(th), 0.0, math.cos(th)]])
    x = rock_opacity_map(None, o, u, terr, tun, density=1.0)
    # from z=-10 the ray hits the top at z=10 after 20/cos(45), minus the
    # thin tunnel sheet it crosses at the start
    assert x[0] == pytest.approx(20.0 / math.cos(th), abs=0.01)


def test_station_roundtrip():
    st = Station(origin=(1, 2, 3), azimuth_deg=61.0)
    tx, ty = 0.2, -0.1
    u = st.world_dirs(tx, ty)[0]
    th, ph = st.theta_phi(np.array([tx]), np.array([ty]))
    tx2 = math.tan(th[0]) * math.sin(math.radians(ph[0] - st.azimuth_deg))
    ty2 = math.tan(th[0]) * math.cos(math.radians(ph[0] - st.azimuth_deg))
    assert tx2 == pytest.approx(tx, abs=1e-12)
    assert ty2 == pytest.approx(ty, abs=1e-12)
    assert u[2] > 0


def test_aperture_width_shear():
    tx, ty = 0.5, 0.3
    ox, oy = aperture_offsets(np.array([tx]), np.array([ty]), n_ap=4)
    wx = 0.384 - 0.377 * abs(tx)
    wy = 0.400 - 0.377 * abs(ty)
    assert np.max(np.abs(ox)) < 0.5 * wx
    assert np.max(np.abs(oy)) < 0.5 * wy
    assert ox.shape[-1] == 16


# --------------------------------------------------------------- void box

def test_vertical_chord_equals_size():
    box = BoxVoid((0, 0, Z_VOID), (2.0, 2.0, 2.0), yaw_deg=61.0)
    o = np.array([[0.0, 0.0, 0.0]])
    u = np.array([[0.0, 0.0, 1.0]])
    assert box.chord(o, u)[0] == pytest.approx(2.0, abs=1e-12)
    # a chimney: the vertical chord is its height
    chim = BoxVoid((0, 0, Z_VOID), (1.0, 1.0, 6.0), yaw_deg=0.0)
    assert chim.chord(o, u)[0] == pytest.approx(6.0, abs=1e-12)


def test_zero_size_void_is_no_signal():
    box = BoxVoid((0, 0, Z_VOID), (0.0, 0.0, 0.0), yaw_deg=61.0)
    rng = np.random.default_rng(3)
    o = rng.normal(size=(50, 3)) + np.array([0, 0, 0])
    u = rng.normal(size=(50, 3))
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    assert np.allclose(box_chord(o, u, (0, 0, Z_VOID), (0, 0, 0)), 0.0)


def test_missed_void_has_zero_chord():
    box = BoxVoid((10, 10, 10), (1, 1, 1))
    o = np.array([[0.0, 0.0, 0.0]])
    u = np.array([[0.0, 0.0, 1.0]])
    assert box.chord(o, u)[0] == 0.0


# --------------------------------------------------------------- survival

@pytest.mark.skipif(not SURV_OK, reason="E02 surrogate inputs absent")
def test_survival_is_monotone_decreasing():
    S, info = fit_survival()
    x = np.linspace(S.x_min, S.x_max, 200)
    s = S(x)
    assert np.all(np.diff(s) < 0)
    # the CSDA shape is also decreasing and lies in a plausible band
    cs = csda_survival(x)
    assert np.all(np.diff(cs) <= 0)
    assert 0.2 < info["csda"]["k"] < 2.0


@pytest.mark.skipif(not SURV_OK, reason="E02 surrogate inputs absent")
def test_survival_ratio_zero_dx():
    S, _ = fit_survival()
    x = np.array([60.0, 80.0])
    assert np.allclose(S.ratio(x, 0.0), 1.0)
    assert np.all(S.ratio(x, 4.6) > 1.0)
    assert S.source(np.array([10.0]))[0] == "extrapolated"


@pytest.mark.skipif(not SURV_OK, reason="E02 surrogate inputs absent")
def test_survival_valid_range_api():
    """The valid X range is stated, flagged, and raiseable (review r1 #2)."""
    S, info = fit_survival()
    lo, hi = S.valid_range
    assert lo > 50.0 and hi < 110.0
    assert info["x_valid_mwe"] == [lo, hi]
    assert S.to_dict()["x_valid_mwe"] == [lo, hi]
    inside = S.check_range(np.array([lo + 1.0, hi - 1.0]))
    assert inside["status"] == "in-range" and inside["outside_fraction"] == 0.0
    outside = S.check_range(np.array([lo - 5.0, hi + 50.0]))
    assert outside["status"] == "extrapolated"
    assert outside["outside_fraction"] == pytest.approx(1.0)
    # dx that pushes X below the range is flagged too (the L = 4 anchor case)
    edge = S.check_range(np.array([lo + 1.0]), np.array([3.0]))
    assert edge["outside_fraction"] == pytest.approx(0.5)
    with pytest.raises(ValueError):
        S(np.array([hi + 20.0]), strict=True)
    with pytest.raises(ValueError):
        S.check_range(np.array([hi + 20.0]), warn_fraction=0.1)
    # extrapolation without strict stays available (flagged, not silent)
    assert np.isfinite(S(np.array([hi + 20.0]))[0])


# --------------------------------------------------------------- kernel

def test_kernel_conserves_total():
    rng = np.random.default_rng(1)
    d = rng.normal(scale=0.04, size=(2000, 2))
    k = Kernel(d[:, 0], d[:, 1], 0.04, 0.0, 70.0, 0.05, 0.15)
    st = Station(bin_deg=3.0, tan_max=0.2)
    rate = np.zeros((st.n, st.n))
    rate[st.central, st.central] = 1.0
    out = k.apply(rate, st)
    assert out.sum() == pytest.approx(1.0, rel=0.02)
    assert np.unravel_index(np.argmax(out), out.shape) == (st.central,
                                                           st.central)


@pytest.mark.skipif(not NULLS_OK, reason="E02 null ntuples absent")
def test_msc_kernel_is_measured_and_wider_than_k():
    """M (sampled -> arrival) is the MSc kernel; K is the finer resolution."""
    K, ki = build_kernel()
    M, mi = build_msc_kernel()
    assert mi["kind"] == "sampled-arrival"
    assert ki["kind"] == "arrival-reco"
    assert M.theta_group_deg is not None
    # a few degrees of MSc through ~66 m.w.e. of rock
    assert 0.5 < mi["sigma_deg_2d"] < 6.0
    # the generator cut is hard in the sampled space M is applied in
    assert mi["theta_selection"] == "theta_sampled_deg"
    assert 55.0 < mi["x_range_mwe"][0] < 75.0


@pytest.mark.skipif(not NULLS_OK, reason="E02 null ntuples absent")
def test_hard_window_edge_rolls_off_through_msc():
    """A hard sampled-direction window is smeared, not truncated (E03 case)."""
    from surrogate.kernel import build_msc_kernel
    M, _ = build_msc_kernel()
    st = Station(bin_deg=3.0, tan_max=0.8)
    th = np.degrees(np.arctan(np.hypot(st.cx, st.cy)))
    window = (th >= 2.0) & (th < 10.0)
    rate = window.astype(float)
    out = M.apply(rate, st)
    # the source is confined to theta < 10; after MSc some flux arrives above
    assert out[th > 12.0].sum() > 0.01 * rate.sum()
    assert out.sum() == pytest.approx(rate.sum(), rel=0.05)
    # and the edge is a roll-off, not a step: no bin jumps by the full rate
    assert out.max() < rate.sum()


# --------------------------------------------------------------- speed

@pytest.fixture(scope="module")
def e02_window():
    if not DATA_OK:
        pytest.skip("LiDAR meshes absent")
    terr, tun = load_meshes()
    st = Station(name="test", bin_deg=3.0, tan_max=1.0)
    sx = slice(st.central - 2, st.central + 3)
    op = StationOpacities(st, terr, tun, window=(sx, sx))
    return st, op, terr, tun


@pytest.mark.skipif(not (DATA_OK and SURV_OK), reason="inputs absent")
def test_template_zero_void_and_speed(e02_window):
    st, op, terr, tun = e02_window
    S, _ = fit_survival()
    k = Kernel(np.zeros(1), np.zeros(1), 0.04, 0.0, 70.0, 0.0, 0.1)
    # a zero-size void must give an exactly zero template
    tpl0 = void_template(st, BoxVoid((0, 0, Z_VOID), 0.0), S, k, op)
    assert np.max(np.abs(tpl0["mu_hz"])) == 0.0
    assert tpl0["x_range"]["status"] in ("in-range", "extrapolated")
    # a 1 m void: nonzero and the per-map (cached-station) time is < 1 s
    box = BoxVoid((0, 0, Z_VOID), 1.0, yaw_deg=61.0)
    t0 = time.time()
    tpl = void_template(st, box, S, k, op)
    dt = time.time() - t0
    assert np.max(tpl["mu_hz"]) > 0
    assert dt < 1.0, f"template took {dt:.2f} s (target < 1 s)"
    # the legacy (no-MSc) path is explicitly labelled, not silently used
    assert tpl["msc"].startswith("none")


@pytest.mark.skipif(not (DATA_OK and SURV_OK and NULLS_OK),
                    reason="inputs absent")
def test_template_uses_msc_kernel(e02_window):
    """The production chain is K (M r0 (R-1)); M is recorded on the template."""
    from surrogate.kernel import build_msc_kernel
    st, op, terr, tun = e02_window
    S, _ = fit_survival()
    k = Kernel(np.zeros(1), np.zeros(1), 0.04, 0.0, 70.0, 0.0, 0.1)
    M, _ = build_msc_kernel()
    tpl = void_template(st, BoxVoid((0, 0, Z_VOID), 2.0, yaw_deg=61.0),
                        S, k, op, msc=M)
    assert tpl["msc"].startswith("sampled-arrival")
    assert tpl["x_range"]["x_valid_mwe"][1] < 120.0


@pytest.mark.skipif(not DATA_OK, reason="LiDAR meshes absent")
def test_cover_check_e02_centre():
    terr, tun = load_meshes()
    above, below, _ = cover_check(BoxVoid((0, 0, Z_VOID), (4, 4, 4),
                                          yaw_deg=61), terr, tun)
    assert above > 10.0
    assert below > 10.0

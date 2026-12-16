"""E07 Phase A: the tilted detector frame (sim, analysis and geometry).

The tilt is one rigid transform, so the tests pin it in one place: the
world <- detector matrix must be identical in
``build_geometry``, ``void_detection``, ``survey.opacity`` and
``surrogate.geometry.Station``; the world -> detector maps (tan_coords,
site_angles, local_slopes) must be its inverse; and zero tilt must reproduce
the pre-E07 arithmetic bit for bit.
"""

import json
import math
import os
import subprocess
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, os.path.join(ROOT, "tools", "analysis"))
sys.path.insert(0, os.path.join(ROOT, "tools", "geometry"))

import digitisation as dg  # noqa: E402
import void_detection as vd  # noqa: E402
from survey import opacity as sop  # noqa: E402
from surrogate.geometry import Station  # noqa: E402

AZ = 61.0
TILTS = [(61.0, 0.0, 1), (61.0, 30.0, 1), (61.0, 45.0, 1), (61.0, 45.0, -1),
         (281.0, 30.0, -1), (0.0, 45.0, 1), (135.0, 15.0, 1)]


# ------------------------------------------------------------------ rotation
@pytest.mark.parametrize("az,tilt,tdir", TILTS)
def test_rotation_is_identical_everywhere(az, tilt, tdir):
    R = vd.detector_rotation(az, tilt, tdir)
    assert np.array_equal(R, sop.rotation(az, tilt, tdir))
    assert np.array_equal(R, Station(azimuth_deg=az, tilt_deg=tilt,
                                     tilt_dir=tdir).rotation())
    # orthonormal, right handed
    assert np.allclose(R @ R.T, np.eye(3), atol=1e-15)
    assert np.isclose(np.linalg.det(R), 1.0)


@pytest.mark.parametrize("az,tilt,tdir", TILTS)
def test_rotation_columns_are_the_detector_axes(az, tilt, tdir):
    R = vd.detector_rotation(az, tilt, tdir)
    a = math.radians(az)
    t = math.radians(tilt) * tdir
    # +Y is the bearing az at zero tilt, +Z leans towards +Y for tdir=+1
    Y0 = np.array([math.sin(a), math.cos(a), 0.0])
    Z = np.array([math.sin(a) * math.sin(t), math.cos(a) * math.sin(t),
                  math.cos(t)])
    X = np.array([math.cos(a), -math.sin(a), 0.0])
    assert np.allclose(R[:, 0], X)
    assert np.allclose(R[:, 2], Z)
    assert np.allclose(R[:, 1], np.cross(Z, X))
    assert np.allclose(R @ np.array([0.0, 1.0, 0.0]),
                       Y0 * math.cos(t) + np.array([0, 0, -math.sin(t)]))


def test_zero_tilt_is_the_historical_rotation_bit_for_bit():
    a = math.radians(AZ)
    old = np.array([[math.cos(a), math.sin(a), 0.0],
                    [-math.sin(a), math.cos(a), 0.0],
                    [0.0, 0.0, 1.0]])
    assert np.array_equal(vd.detector_rotation(AZ), old)
    assert np.array_equal(vd.detector_rotation(AZ, 0.0, -1), old)


def test_tilt_dir_sign_mirrors_the_normal():
    zp = vd.detector_rotation(AZ, 45.0, 1)[:, 2]
    zm = vd.detector_rotation(AZ, 45.0, -1)[:, 2]
    assert np.isclose(zp[2], zm[2])
    assert np.isclose(zp[0], -zm[0]) and np.isclose(zp[1], -zm[1])


def test_build_geometry_rotation_and_envelope_extent():
    from build_geometry import det_rotation, envelope_extent
    for az, tilt, tdir in TILTS:
        assert np.array_equal(det_rotation(az, tilt, tdir),
                              vd.detector_rotation(az, tilt, tdir))
    half = (0.22, 0.22, 0.217)
    r0, z0 = envelope_extent(half, 0.0)
    r45, z45 = envelope_extent(half, 45.0)
    assert z0 == pytest.approx(0.217, abs=1e-12)
    assert z45 == pytest.approx(0.309, abs=2e-3)      # E06 notes: 0.309
    assert r45 > r0


# ------------------------------------------------- world -> detector mapping
def _fake_tracks(th_deg, ph_deg):
    return {"theta_deg": np.asarray(th_deg, float),
            "phi_deg": np.asarray(ph_deg, float)}


def test_tan_coords_zero_tilt_is_the_historical_arithmetic():
    rng = np.random.default_rng(7)
    th = rng.uniform(0, 60, 200)
    ph = rng.uniform(0, 360, 200)
    tr = _fake_tracks(th, ph)
    m = np.ones(200, bool)
    tx, ty = vd.tan_coords(tr, m)
    r = np.radians(th)
    p = np.radians(ph) - math.radians(AZ)
    assert np.array_equal(tx, np.tan(r) * np.sin(p))
    assert np.array_equal(ty, np.tan(r) * np.cos(p))


@pytest.mark.parametrize("az,tilt,tdir", TILTS)
def test_tan_coords_inverts_the_detector_frame(az, tilt, tdir):
    st = Station(azimuth_deg=az, tilt_deg=tilt, tilt_dir=tdir)
    rng = np.random.default_rng(3)
    tx = rng.uniform(-0.6, 0.6, 100)
    ty = rng.uniform(-0.6, 0.6, 100)
    u = st.world_dirs(tx, ty)                     # detector slopes -> world
    th = np.degrees(np.arccos(np.clip(u[:, 2], -1, 1)))
    ph = np.degrees(np.arctan2(u[:, 0], u[:, 1])) % 360.0
    bx, by = vd.tan_coords(_fake_tracks(th, ph), np.ones(100, bool), az, tilt,
                           tdir)
    assert np.allclose(bx, tx, atol=1e-12)
    assert np.allclose(by, ty, atol=1e-12)


def test_bin_map_is_tilt_aware():
    """The world zenith must land where the tilt puts it in the tan grid."""
    st = Station(azimuth_deg=AZ, tilt_deg=45.0)
    zenith = np.array([0.0, 0.0, 1.0])
    loc = zenith @ st.rotation()                  # R^T (0,0,1)
    tx0, ty0 = loc[0] / loc[2], loc[1] / loc[2]
    # the normal leans towards the detector +Y axis, so the world zenith is
    # seen at -tan(tilt) along the detector y axis (independent of azimuth)
    assert (tx0, ty0) == pytest.approx((0.0, -math.tan(math.radians(45))))
    th = np.array([0.0])
    tr = _fake_tracks(th, np.array([0.0]))        # a vertical track
    edges = vd.bin_edges(3.0, 1.2)               # contains |tan| = tan(45)
    flat = vd.bin_map(tr, np.ones(1, bool), edges, AZ, 45.0, 1)
    untl = vd.bin_map(tr, np.ones(1, bool), edges, AZ, 0.0, 1)
    i, j = np.unravel_index(np.argmax(flat), flat.shape)
    c = 0.5 * (edges[:-1] + edges[1:])
    # the bin nearest the expected slopes (the grid's bin width is 3 deg)
    assert abs(c[i] - tx0) <= 0.5 * (edges[1] - edges[0])
    assert abs(c[j] - ty0) <= 0.5 * (edges[1] - edges[0])
    ci = len(c) // 2                             # untilted: the central bin
    assert untl[ci, ci] == 1 and untl.sum() == 1


def test_station_theta_phi_world_zenith():
    st = Station(azimuth_deg=AZ, tilt_deg=45.0)
    th, ph = st.theta_phi(np.array([0.0]), np.array([0.0]))
    assert np.degrees(th)[0] == pytest.approx(45.0, abs=1e-9)
    # the zenith is at detector-frame slopes (0, -tan(tilt))
    th2, _ = st.theta_phi(np.array([0.0]),
                          np.array([-math.tan(math.radians(45))]))
    assert np.degrees(th2)[0] == pytest.approx(0.0, abs=1e-7)


def test_station_theta_phi_zero_tilt_is_unchanged():
    st = Station(azimuth_deg=AZ)
    tx = np.array([0.0, 0.3, -0.2])
    ty = np.array([0.0, -0.1, 0.25])
    th, ph = st.theta_phi(tx, ty)
    assert np.array_equal(np.degrees(th), np.degrees(np.arctan(
        np.hypot(tx, ty))))
    assert np.array_equal(ph, (AZ + np.degrees(np.arctan2(tx, ty))) % 360.0)


def test_local_slopes_is_the_inverse_mapping():
    """Regression for the R vs R^T bug in void_template (off-axis void)."""
    st = Station(azimuth_deg=AZ)
    th, ph = math.radians(30), math.radians(194)
    u = np.array([math.sin(th) * math.sin(ph), math.sin(th) * math.cos(ph),
                  math.cos(th)]) * 20.0
    tx, ty = st.local_slopes(u)
    assert tx == pytest.approx(math.tan(th) * math.sin(ph - math.radians(AZ)))
    assert ty == pytest.approx(math.tan(th) * math.cos(ph - math.radians(AZ)))
    # on the vertical: the central bin when untilted, (0, -tan tilt) tilted
    assert st.local_slopes(np.array([0.0, 0.0, 10.0])) == (0.0, 0.0)
    st45 = Station(azimuth_deg=AZ, tilt_deg=45.0)
    tx, ty = st45.local_slopes(np.array([0.0, 0.0, 10.0]))
    assert tx == pytest.approx(0.0, abs=1e-15)
    assert ty == pytest.approx(-math.tan(math.radians(45)))


def test_site_angles_zero_tilt_is_unchanged():
    a = math.radians(AZ)
    sx, sy = 0.3, -0.2
    th, ph = dg.site_angles(sx, sy, AZ)
    v = np.array([sx, sy, 1.0])
    v /= np.linalg.norm(v)
    vx = math.cos(a) * v[0] + math.sin(a) * v[1]
    vy = -math.sin(a) * v[0] + math.cos(a) * v[1]
    assert th == pytest.approx(math.degrees(math.acos(v[2])))
    assert ph == pytest.approx(math.degrees(math.atan2(vx, vy)) % 360.0)


@pytest.mark.parametrize("tilt,tdir", [(30.0, 1), (45.0, 1), (45.0, -1)])
def test_site_angles_then_tan_coords_round_trips(tilt, tdir):
    sx = np.array([0.0, 0.25, -0.4])
    sy = np.array([0.0, -0.15, 0.2])
    th, ph = dg.site_angles(sx, sy, AZ, tilt, tdir)
    tx, ty = vd.tan_coords(_fake_tracks(th, ph), np.ones(len(sx), bool), AZ,
                           tilt, tdir)
    assert np.allclose(tx, sx, atol=1e-12)
    assert np.allclose(ty, sy, atol=1e-12)


def test_digitisation_cfg_tilt_keys():
    cfg = {"geometry": {"det_azimuth_y_deg": AZ}}
    assert dg.det_orientation(cfg) == (AZ, 0.0, 1)
    cfg["geometry"].update({"det_tilt_deg": 45.0, "det_tilt_dir": -1})
    assert dg.det_orientation(cfg) == (AZ, 45.0, -1)


# ------------------------------------------------------- tilted station tool
@pytest.mark.parametrize("tilt", [0.0, 45.0])
def test_build_tilt_station(tmp_path, tilt):
    from build_geometry import bar_corners, build_detector, det_rotation
    from build_tilt_station import params_from_cfg, read_bar_csv, read_cfg, \
        read_tmesh
    cfg = os.path.join(ROOT, "configs/geometry/sw_stairs_15m_az61_full.cfg")
    bars_csv = os.path.join(ROOT, "data/geometry/sw_stairs_15m_az61/"
                                   "detector_bars.csv")
    if not os.path.exists(bars_csv):
        pytest.skip("station products absent")
    out = tmp_path / f"t{int(tilt)}"
    rc = subprocess.call([sys.executable,
                          os.path.join(ROOT, "tools/geometry/"
                                              "build_tilt_station.py"),
                          "--cfg", cfg, "--tilt", str(tilt),
                          "--out", str(out)], stdout=subprocess.DEVNULL)
    assert rc == 0
    _, kv = read_cfg(cfg)
    par = params_from_cfg(kv)
    bars, centre, half0 = build_detector(par, 0.0)
    bars, centre, half = build_detector(
        par, float(kv["det_envelope_half_x"]) - half0[0])
    off = -centre
    R = det_rotation(float(kv["det_azimuth_y_deg"]), tilt)
    got = read_bar_csv(str(out / "detector_bars.csv"))
    _ref = read_bar_csv(bars_csv)
    worst = 0.0
    for bar in bars:
        cw = (bar_corners(bar) / 100.0 + off) @ R.T
        key = (bar["layer"], bar["bar"])
        worst = max(worst, float(np.abs(cw - got[key]).max()))
    assert worst <= 2e-6
    if tilt == 0.0:
        assert open(str(out / "detector_bars.csv")).read() == \
            open(bars_csv).read()
        # the meshes are the same
        V0, T0 = read_tmesh(os.path.join(os.path.dirname(bars_csv),
                                         "tunnel.tmesh"))
        V1, T1 = read_tmesh(str(out / "tunnel.tmesh"))
        assert np.array_equal(V0, V1)
    else:
        # the frame origin is raised by z_half(tilt) - z_half(0)
        info = json.load(open(str(out / "station.json")))
        dz = info["centre_raise_dz_m"]
        assert dz == pytest.approx(0.09200566, abs=1e-6)
        V0, T0 = read_tmesh(os.path.join(os.path.dirname(bars_csv),
                                         "tunnel.tmesh"))
        V1, T1 = read_tmesh(str(out / "tunnel.tmesh"))
        assert np.array_equal(V1, V0 - np.array([0.0, 0.0, dz]))
        _, kv1 = read_cfg(str(out / "terrain.cfg"))
        assert float(kv1["det_tilt_deg"]) == pytest.approx(tilt)
        assert kv1["det_bars_file"] == "detector_bars.csv"
        assert os.path.isabs(kv1["mesh"]) is False


# ---------------------------------------------------------------- the pilot
def test_pilot_checker_closes_on_its_own_model(tmp_path):
    """A Poisson realisation of the model must give chi2/dof ~ 1, ratio ~ 1."""
    from e07_pilot_check import analytic_map
    edges = vd.bin_edges(6.0, 1.0)
    pre = analytic_map(AZ, 45.0, 1, edges, 1.0e6)     # ~1e3 counts per bin
    model = pre["counts"]
    rng = np.random.default_rng(11)
    data = rng.poisson(model).astype(float)
    m = model >= 5.0
    r = (data[m] - model[m]) / np.sqrt(model[m])
    chi2 = float(np.sum(r ** 2))
    assert 0.7 < chi2 / m.sum() < 1.3
    assert data[m].sum() / model[m].sum() == pytest.approx(1.0, abs=0.1)
    # the model really is tilt dependent: a wrong tilt sign is a bad fit
    pre_w = analytic_map(AZ, -45.0, 1, edges, 1.0e6)["counts"]
    rw = (data[m] - pre_w[m]) / np.sqrt(pre_w[m])
    assert float(np.sum(rw ** 2)) / m.sum() > 3.0


def test_pilot_artifacts_if_present():
    path = os.path.join(ROOT, "runs/E07_pilot_t45/pilot.json")
    if not os.path.exists(path):
        pytest.skip("pilot not run")
    d = json.load(open(path))
    assert d["tilt_deg"] == 45.0
    assert d["chi2_dof"] < 1.6
    assert 0.7 < d["ratio"] < 1.3


def test_g4check_artifact_if_present():
    path = os.path.join(ROOT, "runs/E07_g4check/det_tilt.json")
    if not os.path.exists(path):
        pytest.skip("g4check tilt run not done")
    d = json.load(open(path))
    assert d["pass"], d
    for s in d["stations"].values():
        assert s["overlaps"]["n_bad"] == 0
        assert s["corner_max_um"] <= 10.0

"""E06 implementation tests, part 2: sky-bin lookup, coverage metrics and
the two spec validations.

The coverage tests use a hand-made sky map so the expected numbers are
analytic; the validation tests use the real meshes and the E02 reference
ntuple (skipped when the data are absent).
"""

import math
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools"))

from survey import coverage as cov        # noqa: E402
from survey import opacity as opx         # noqa: E402
from survey import validation as val      # noqa: E402
from survey.mesh import Mesh, read_cfg, read_tmesh, resolve_path  # noqa: E402

CFG = os.path.join(ROOT, "configs/geometry/sw_stairs_15m_az61_full.cfg")
MESH_OK = os.path.exists(os.path.join(
    ROOT, "data/geometry/sw_stairs_15m_az61/terrain.tmesh"))
G4 = os.path.join(ROOT, "runs/E02_full_ref/sim/rock.root")

RATE = 1.0e-3      # Hz per bin in the toy sky
THR = 3.0e-4


def toy_sky():
    """Uniform sky where every bin in the cone theta < 30 deg is accepted."""
    th_e = np.arange(0.0, 81.1, 3.0)
    ph_e = np.arange(0.0, 360.1, 3.0)
    thc = np.radians(0.5 * (th_e[:-1] + th_e[1:]))
    phc = np.radians(0.5 * (ph_e[:-1] + ph_e[1:]))
    T, P = np.meshgrid(thc, phc, indexing="ij")
    u = np.stack([np.sin(T) * np.sin(P), np.sin(T) * np.cos(P), np.cos(T)], -1)
    acc = T < np.radians(30.0)
    shape = acc.shape
    sky = {"theta_edges_deg": th_e, "phi_edges_deg": ph_e, "u": u,
           "opacity_mwe": np.full(shape, 50.0),
           "rock_m": np.full(shape, 50.0 / 2.3),
           "tunnel_m": np.zeros(shape), "truncated": np.zeros(shape, bool)}
    dom = np.zeros(shape)
    for i in range(len(th_e) - 1):
        for j in range(len(ph_e) - 1):
            dom[i, j] = (2 * math.pi * (math.cos(np.radians(th_e[i]))
                                        - math.cos(np.radians(th_e[i + 1])))
                         * (3.0 / 360.0))
    rates = {"rate4_hz": np.where(acc, RATE, 0.0),
             "in_acceptance": acc, "d_omega_sr": dom,
             "A4of4_m2": np.where(acc, 0.1, 0.0),
             "rate_any_hz": np.where(acc, 2 * RATE, 0.0)}
    return sky, rates


def test_bin_index_and_view_direction():
    sky, rates = toy_sky()
    st = cov.Station("A", (0.0, 0.0, 0.0), sky, rates, azimuth_y_deg=0.0)
    # a voxel straight up is in the zenith bin and gets the full rate
    v = st.view(np.array([[0.0, 0.0, 10.0]]))
    assert v["rate_hz"][0] == pytest.approx(RATE)
    assert v["th"][0] == pytest.approx(0.0)          # the voxel is straight up
    # a voxel 45 deg off is outside the 30 deg cone
    v = st.view(np.array([[10.0, 0.0, 10.0]]))
    assert v["rate_hz"][0] == 0.0
    assert v["d_omega_sr"][0] == 0.0
    # a voxel below the horizon is never seen
    v = st.view(np.array([[0.0, 0.0, -10.0]]))
    assert v["rate_hz"][0] == 0.0


def test_void_chord_is_isotropic_at_one_metre():
    u = np.array([[0.0, 0.0, 1.0], [1, 0, 0], [0, 1, 0]]) * 1.0
    assert np.allclose(cov.void_chord(u), 1.0)
    d = np.array([[1.0, 1.0, 1.0]]) / math.sqrt(3.0)
    assert cov.void_chord(d)[0] == pytest.approx(math.sqrt(3.0))


def test_stereo_angle_between_two_stations():
    sky, rates = toy_sky()
    pts = np.array([[5.0, 0.0, 20.0], [-10.0, 0.0, 20.0]])
    a = cov.Station("A", (0.0, 0.0, 0.0), sky, rates, 0.0)
    b = cov.Station("B", (10.0, 0.0, 0.0), sky, rates, 0.0)
    res = cov.evaluate_layout([a, b], pts, threshold_hz=THR)
    # voxel 0 is seen from both, 14 deg either side of vertical, so the two
    # rays are 28 deg apart
    assert res["n_stations"][0] == 2
    assert res["max_stereo_deg"][0] == pytest.approx(
        2 * math.degrees(math.atan(5.0 / 20.0)), abs=1.0)
    # voxel 1 is 26.6 deg off A's vertical but 45 deg off B's => A only
    assert res["n_stations"][1] == 1
    assert res["max_stereo_deg"][1] == 0.0
    assert res["summary"]["n_seen_ge2"] == 1


def test_threshold_and_proxy():
    sky, rates = toy_sky()
    a = cov.Station("A", (0.0, 0.0, 0.0), sky, rates, 0.0)
    pts = np.array([[0.0, 0.0, 10.0], [0.0, 0.0, 20.0]])
    res = cov.evaluate_layout([a], pts, threshold_hz=RATE * 1.01)
    assert res["n_stations"].sum() == 0             # above the rate threshold
    res = cov.evaluate_layout([a], pts, threshold_hz=THR)
    assert res["n_stations"].sum() == 2
    # proxy = 2.3 g/cm3 x 1 m chord x rate (vertical rays, 1 m cube)
    assert res["proxy"][0] == pytest.approx(2.3 * 1.0 * RATE, rel=1e-6)


def test_bin_rates_are_positive_and_bounded():
    """With a monotone survival and a real map, rates are positive, finite and
    the total is of the order of the open-sky detector rate (~0.5 Hz)."""
    if not MESH_OK:
        pytest.skip("geometry meshes not present")
    cfg = read_cfg(CFG)
    terrain = Mesh(*read_tmesh(resolve_path(cfg, "mesh", CFG)))
    tunnel = Mesh(*read_tmesh(resolve_path(cfg, "tunnel_mesh", CFG)))
    sky = opx.sky_map(terrain, tunnel, (0.0, 0.0, 0.0))
    assert sky["opacity_mwe"].min() > 20.0          # never a clear line of sight
    assert not sky["truncated"].any()
    from survey import flux as fx

    class Ana:
        def __call__(self, x, c=None):
            return fx.survival_csda(x, 0.95 if c is None else c)

    r = opx.bin_rates(sky, 61.0, 0.0, 1, Ana())
    assert np.all(np.isfinite(r["rate4_hz"]))
    assert r["rate4_hz"].min() == 0.0
    assert 0.2 < r["rate4_hz"].sum() < 1.5
    # the brightest bin is at 10-35 deg (the solid angle grows faster than
    # the acceptance falls), and the acceptance dies by 48 deg
    j = np.unravel_index(np.argmax(r["rate4_hz"]), r["rate4_hz"].shape)
    assert 5.0 < sky["theta_deg"][j[0]] < 40.0
    # acceptance shrinks with theta (diagonal azimuths survive longest) and
    # is empty beyond 60 deg
    acc = r["in_acceptance"].sum(axis=1)
    th = sky["theta_deg"]
    assert acc[th < 40].min() > 0
    assert acc[th > 60].sum() == 0
    assert acc[th > 45].max() < acc[th < 20].max()


@pytest.mark.skipif(not MESH_OK, reason="geometry meshes not present")
def test_vertical_path_validation():
    cfg = read_cfg(CFG)
    terrain = Mesh(*read_tmesh(resolve_path(cfg, "mesh", CFG)))
    tunnel = Mesh(*read_tmesh(resolve_path(cfg, "tunnel_mesh", CFG)))
    out = val.vertical_path(terrain, tunnel)
    assert out["pass"]
    assert out["rock_m"] == pytest.approx(28.7678, abs=0.01)
    assert out["opacity_mwe"] == pytest.approx(28.7678 * 2.3, abs=0.03)


@pytest.mark.skipif(not (MESH_OK and os.path.exists(G4)),
                    reason="E02 reference ntuple not present")
def test_opacity_map_against_geant4():
    """Spec validation 2: binned mean opacity agrees within 1%."""
    cfg = read_cfg(CFG)
    terrain = Mesh(*read_tmesh(resolve_path(cfg, "mesh", CFG)))
    tunnel = Mesh(*read_tmesh(resolve_path(cfg, "tunnel_mesh", CFG)))
    sky = opx.sky_map(terrain, tunnel, (0.0, 0.0, 0.0))
    out = val.opacity_vs_g4(os.path.dirname(os.path.dirname(G4)), terrain,
                            tunnel, sky)
    assert out["binned_mean"]["pass"]
    assert out["binned_mean"]["median_abs_rel"] < 0.01
    assert out["binned_mean"]["fraction_within_1pct"] > 0.5
    # the per-track straight line is unbiased (multiple scattering widens it)
    assert abs(out["per_track"]["median_d_rock_m"]) < 0.05


RUN = os.path.join(ROOT, "runs/E06_survey")


@pytest.mark.skipif(not os.path.exists(os.path.join(RUN, "candidates.json")),
                    reason="E06 survey artifacts not present")
def test_load_stations_roundtrip():
    """E09's entry point: rebuild stations and reproduce the survey rates."""
    st = cov.load_stations(RUN, ["sw_stairs_15m_az61", "deepest_floor_az281"])
    assert set(st) == {"sw_stairs_15m_az61", "deepest_floor_az281"}
    assert st["sw_stairs_15m_az61"].rates["rate4_hz"].sum() == pytest.approx(
        0.480, rel=0.02)
    assert st["deepest_floor_az281"].rates["rate4_hz"].sum() == pytest.approx(
        0.358, rel=0.02)
    # the station origin is the config origin for the stored position
    assert np.allclose(st["sw_stairs_15m_az61"].origin, [0.3, 0.0, 0.0],
                       atol=0.05)

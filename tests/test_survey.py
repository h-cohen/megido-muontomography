"""E06 implementation tests, part 1: mesh ray tracing, flux/acceptance,
detector-frame rotation and the station candidates.

Synthetic cases are exact (box meshes, known geometry); the real-mesh cases
are the two spec validations and the stored-position reproduction.
"""

import math
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools"))

from survey import candidates as C      # noqa: E402
from survey import flux as fx           # noqa: E402
from survey import opacity as opx       # noqa: E402
from survey.mesh import Mesh, read_cfg, read_tmesh, resolve_path  # noqa: E402

CFG = os.path.join(ROOT, "configs/geometry/sw_stairs_15m_az61_full.cfg")
DATA_OK = os.path.exists(os.path.join(
    ROOT, "data/geometry/sw_stairs_15m_az61/terrain.tmesh"))


# ------------------------------------------------------------------ meshes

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


def test_inside_length_box_exact():
    m = box_mesh((-1, -1, -1), (1, 1, 1))
    o = np.array([[0.0, 0.0, 0.0]])
    u = np.array([[0.0, 0.0, 1.0]])
    assert m.inside_length(o, u, 10.0)[0] == pytest.approx(1.0, abs=1e-12)
    # a diagonal ray: 2 m from centre to the corner => sqrt(3) inside
    d = np.array([[1.0, 1.0, 1.0]]) / math.sqrt(3.0)
    assert m.inside_length(o, d, 10.0)[0] == pytest.approx(
        math.sqrt(3.0), abs=1e-12)
    # starting outside, pointing at the box: same chord
    o2 = np.array([[0.0, 0.0, -5.0]])
    assert m.inside_length(o2, u, 10.0, starts_inside=False)[0] == \
        pytest.approx(2.0, abs=1e-12)
    # missing the box entirely
    o3 = np.array([[5.0, 0.0, 0.0]])
    assert m.inside_length(o3, u, 10.0, starts_inside=False)[0] == 0.0


def test_shared_edge_not_double_counted():
    """A ray straight through a box edge must count one crossing, not two."""
    m = box_mesh((-1, -1, -1), (1, 1, 1))
    o = np.array([[-1.0, -1.0, 0.0]])          # exactly on the vertical edge
    u = np.array([[0.0, 0.0, 1.0]])
    assert m.inside_length(o, u, 10.0)[0] == pytest.approx(1.0, abs=1e-9)


def test_surface_z_box():
    m = box_mesh((-1, -1, -1), (1, 1, 1))
    assert m.surface_z([0.0, 0.5], [0.0, 0.5])[0] == pytest.approx(1.0)
    assert not np.isfinite(m.surface_z([3.0], [0.0])[0])


@pytest.mark.skipif(not DATA_OK, reason="geometry meshes not present")
def test_real_mesh_vertical_rock_path():
    """Spec validation 1, as a unit test: 28.768 m to 1 cm."""
    cfg = read_cfg(CFG)
    terrain = Mesh(*read_tmesh(resolve_path(cfg, "mesh", CFG)))
    tunnel = Mesh(*read_tmesh(resolve_path(cfg, "tunnel_mesh", CFG)))
    o = np.zeros((1, 3))
    u = np.array([[0.0, 0.0, 1.0]])
    rock = (terrain.inside_length(o, u, 400.0)[0]
            - tunnel.inside_length(o, u, 400.0)[0])
    assert rock == pytest.approx(28.7678, abs=0.01)
    # the tunnel air above the detector centre is the ceiling height
    assert tunnel.inside_length(o, u, 400.0)[0] == pytest.approx(1.733, abs=1e-3)


# ------------------------------------------------------------------- flux

def test_flux_integrals_match_the_generator():
    """The quadrature must reproduce sim/src/MuonFlux.cc (run summaries)."""
    assert fx.flux_integral(40.0) == pytest.approx(0.0016796, rel=1e-3)
    assert fx.flux_integral(17.0) == pytest.approx(0.000336966, rel=1e-3)
    assert fx.flux_integral(81.0) == pytest.approx(0.00400364, rel=1e-3)


def test_bin_solid_angle_sums_to_cap():
    th_e = np.radians(np.arange(0, 81.1, 3.0))
    ph_e = np.radians(np.arange(0, 360.1, 3.0))
    dom = fx.bin_solid_angle(th_e, ph_e)
    cap = 2 * np.pi * (1 - math.cos(np.radians(81.0)))
    assert dom.sum() == pytest.approx(cap, rel=1e-9)


def test_bin_flux_sums_to_flux_integral():
    th_e = np.arange(0, 81.1, 3.0)
    ph_e = np.arange(0, 360.1, 3.0)
    inten = fx.bin_intensity(th_e)
    dom = fx.bin_solid_angle(np.radians(th_e), np.radians(ph_e))
    total = (inten[:, None] * dom).sum()
    assert total == pytest.approx(fx.flux_integral(81.0), rel=2e-3)


def test_union_layer_area_geometry():
    w, h = fx.ACTIVE
    assert fx.union_layer_area(0.0, 0.0) == pytest.approx(w * h)
    # displacement along one axis only: area grows by d*h (exactly)
    d = 0.1
    assert fx.union_layer_area(d / fx.LAYER_Z[-1], 0.0) == \
        pytest.approx((w + d) * h, rel=1e-9)
    # monotone in theta, and the union is never below the footprint
    a = fx.union_layer_area(np.tan(np.radians([0, 10, 20, 30])), 0.0)
    assert np.all(np.diff(a) > 0)
    assert a[0] == pytest.approx(w * h)


def test_four_of_four_acceptance():
    th = np.radians([0.0, 10.0, 20.0, 30.0, 45.0, 50.0])
    a = fx.acceptance_area(np.tan(th), np.zeros_like(th), th)
    assert a[0] == pytest.approx(fx.ACTIVE[0] * fx.ACTIVE[1], rel=1e-12)
    assert np.all(np.diff(a[:4]) < 0)
    assert a[-1] == 0.0            # no straight 4-of-4 track above ~47 deg


def test_csda_survival_is_monotone():
    x = np.array([40.0, 60.0, 80.0, 120.0, 300.0])
    s = fx.survival_csda(x, 0.95)
    assert np.all(np.diff(s) < 0)
    assert 0.0 < s[-1] < 0.05
    assert fx.survival_csda(np.array([480.0]), 0.95)[0] < 1.5e-2


# --------------------------------------------------------- detector frame

def test_rotation_matches_the_simulation_frame():
    m = opx.rotation(61.0)
    # +Y at bearing 61 deg (clockwise from north), +X 90 deg clockwise
    assert np.allclose(m[:, 1], [math.sin(math.radians(61)),
                                 math.cos(math.radians(61)), 0.0])
    assert np.allclose(m[:, 0], [math.cos(math.radians(61)),
                                 -math.sin(math.radians(61)), 0.0])
    assert np.allclose(m[:, 2], [0, 0, 1])


def test_tilt_leans_the_normal_towards_local_y():
    m = opx.rotation(0.0, 45.0, 1)
    n = m[:, 2]
    assert n[1] == pytest.approx(math.sin(math.radians(45.0)))
    assert n[2] == pytest.approx(math.cos(math.radians(45.0)))
    m2 = opx.rotation(0.0, 45.0, -1)
    assert m2[1, 2] == pytest.approx(-math.sin(math.radians(45.0)))
    # a world-vertical direction is seen at theta' = tilt in the detector frame
    u_det = opx.to_detector_frame(np.array([[0.0, 0.0, 1.0]]), 0.0, 45.0, 1)
    th, _ = opx.detector_angles(u_det)
    assert np.degrees(th)[0] == pytest.approx(45.0)


def test_sky_grid_covers_the_cap():
    th_e, ph_e, th_c, ph_c, u = opx.sky_grid()
    assert len(th_e) - 1 == 27 and len(ph_e) - 1 == 120
    assert np.allclose(np.linalg.norm(u, axis=1), 1.0)
    assert u[:, 2].min() > 0            # upper hemisphere only
    assert np.degrees(u[:, 2].max()) >= 0


# ------------------------------------------------------------ candidates

@pytest.mark.skipif(not DATA_OK, reason="geometry meshes not present")
def test_stored_positions_are_reproduced(tmp_path):
    """Both configs/positions entries appear with their stored coordinates."""
    cfg = read_cfg(CFG)
    terrain = Mesh(*read_tmesh(resolve_path(cfg, "mesh", CFG)))
    tunnel = Mesh(*read_tmesh(resolve_path(cfg, "tunnel_mesh", CFG)))
    raster = C.floor_raster(tunnel, h=0.5)
    wd = C.wall_distance(raster)
    fit = C.fits(raster, wd, 0)
    xy, tan, s, total = C.corridor_centreline(raster, fit, spacing=5.0)
    assert total > 40.0
    # spacing is ~5 m along the path
    assert np.allclose(np.diff(s)[:-1], 5.0, atol=0.6)
    # the tunnel axis bearing agrees with the detector azimuth (~61/241 deg)
    b = [C.bearing_deg(t[0], t[1]) for t in tan]
    mid = np.array([min(abs(x - 241.0), abs(x - 61.0)) for x in b])
    assert np.median(mid) < 20.0

    # floor model reproduces the stored sw_stairs floor (-0.267 m) and the
    # stored deepest-floor point (floor -1.27 m, centre z -1.0 m)
    ix = int(np.argmin(np.abs(raster["x"] - 0.3)))
    iy = int(np.argmin(np.abs(raster["y"] - 0.0)))
    assert raster["floor"][ix, iy] == pytest.approx(-0.267, abs=0.05)
    ix = int(np.argmin(np.abs(raster["x"] - 23.19)))
    iy = int(np.argmin(np.abs(raster["y"] - 13.66)))
    assert raster["floor"][ix, iy] == pytest.approx(-1.27, abs=0.05)
    assert terrain.surface_z([23.19], [13.66])[0] == pytest.approx(37.34, abs=0.05)

    # the auto rule (most rock above, vertical envelope fits) lands within a
    # few metres of the legacy 0.2 m-voxel search, and its overburden within
    # 0.5 m (the maximum is flat)
    pos, floor_z, surf, over = C.auto_deepest_floor(cfg, terrain, tunnel,
                                                    r=raster, fit=fit)
    assert math.hypot(pos[0] - 23.19, pos[1] - 13.66) < 5.0
    assert over == pytest.approx(38.61, abs=0.5)


@pytest.mark.skipif(not DATA_OK, reason="geometry meshes not present")
def test_candidate_entries_schema(tmp_path):
    cfg = read_cfg(CFG)
    terrain = Mesh(*read_tmesh(resolve_path(cfg, "mesh", CFG)))
    tunnel = Mesh(*read_tmesh(resolve_path(cfg, "tunnel_mesh", CFG)))
    req = C.config_entry((217397.3, 721133.0), 61.0, 0, 1,
                         station_id="sw_stairs_15m_az61", kind="required")
    entries, info, raster, fit = C.build_candidates(
        cfg, terrain, tunnel,
        required=[("sw_stairs_15m_az61", req, (0.3, 0.0))], spacing=5.0)
    ids = [e["station_id"] for e in entries]
    assert "sw_stairs_15m_az61" in ids
    sw = entries[0]
    assert sw["detector"]["position"] == [217397.3, 721133.0]
    assert sw["detector"]["azimuth_y_deg"] == 61.0
    # every position has 10 orientations: 2 azimuths x (1 + 2 tilts x 2 sides)
    n_pos = len({(round(e["centre_local_m"][0], 2),
                  round(e["centre_local_m"][1], 2)) for e in entries
                 if e["kind"] == "centreline"})
    assert len(entries) - 1 == 10 * n_pos
    tilts = {(e["detector"]["tilt_deg"], e["detector"]["tilt_dir"])
             for e in entries if e["kind"] == "centreline"}
    assert tilts == {(0, 0), (30, 1), (30, -1), (45, 1), (45, -1)}
    # the centre is higher when tilted (the rotated box needs the room)
    t0 = [e for e in entries if e["kind"] == "centreline"
          and e["detector"]["tilt_deg"] == 0][0]
    t45 = [e for e in entries if e["kind"] == "centreline"
           and e["detector"]["tilt_deg"] == 45][0]
    assert t45["centre_local_m"][2] > t0["centre_local_m"][2]
    path = C.write_candidates(os.path.join(tmp_path, "c.json"), entries, info)
    import json
    with open(path) as f:
        doc = json.load(f)
    assert doc["_meta"]["n_candidates"] == len(entries)
    assert doc["candidates"][0]["_comment"].startswith("E06 candidate")

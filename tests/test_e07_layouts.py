"""E07 Phase B layout metric: geometry, scoring and the null window helper.

The layout search itself is data-heavy (the E06 survey); these tests pin the
pieces that can be wrong silently: the delta-z generalisation, the per-voxel
state, the score's monotonicity, and the generator-window construction.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

import sys
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools", "analysis"))

import e07_layouts as L       # noqa: E402
import e07_null_plan as N     # noqa: E402


def synthetic_cache(tmp_path, points, stations):
    """Write a prep.npz for ``stations`` = [(origin, seen_mask, rate), ...]."""
    pts = np.asarray(points, float)
    npos = len({tuple(np.round(o, 3)) for o, _, _ in stations})
    origins = []
    for o, _, _ in stations:
        key = tuple(np.round(o, 3))
        if key not in [tuple(np.round(x, 3)) for x in origins]:
            origins.append(np.asarray(o, float))
    pos = np.array([min(range(len(origins)),
                        key=lambda k: np.linalg.norm(origins[k] - o))
                    for o, _, _ in stations])
    m = len(pts)
    U = np.zeros((npos, m, 3), np.float32)
    R = np.zeros((npos, m), np.float32)
    for k, o in enumerate(origins):
        d = pts - o
        R[k] = np.linalg.norm(d, axis=1)
        U[k] = d / R[k][:, None]
    seen = np.array([np.asarray(s, bool) for _, _, s in stations])
    rate = np.array([np.asarray(r, float) for _, _, r in stations])
    origins = np.asarray(origins, float)
    sep = np.linalg.norm(origins[:, None, :] - origins[None, :, :], axis=-1)
    p = tmp_path / "prep.npz"
    np.savez_compressed(
        p, ids=np.array([f"s{k}" for k in range(len(stations))]),
        pos=pos, U=U, R=R, seen=seen, rate=rate, sep=sep,
        pos_origin=np.array(origins), points=pts.astype(np.float32),
        ceil_z=np.zeros(m, np.float32),
        tilt=np.zeros(len(stations)), tilt_dir=np.ones(len(stations)),
        az=np.zeros(len(stations)), clearance=np.ones(len(stations), bool))
    return str(p)


def test_dz_matches_the_symmetric_two_view_formula(tmp_path):
    pts = [[0.0, 0.0, 10.0]]
    path = synthetic_cache(tmp_path, pts, [((-5, 0, 0), [True], [1e-3]),
                                           ((5, 0, 0), [True], [1e-3])])
    S = L.Scorer(path)
    n, cmin, dz = S.state([0, 1])
    assert n[0] == 2
    # angle between the two rays: 2 atan(5/10) = 53.13 deg
    ang = math.degrees(math.acos(float(cmin[0])))
    assert ang == pytest.approx(2 * math.degrees(math.atan(0.5)), abs=1e-4)
    zbar = 0.5 * (math.hypot(5, 10) + math.hypot(5, 10))
    want = math.sqrt(2) * L.SIGMA_T * zbar ** 2 / 10.0
    assert float(dz[0]) == pytest.approx(want, rel=1e-5)


def test_dz_falls_with_baseline_and_rises_with_height(tmp_path):
    def dz_at(b, z):
        pts = [[0.0, 0.0, z]]
        path = synthetic_cache(tmp_path, pts, [((-b / 2, 0, 0), [True], [1e-3]),
                                               ((b / 2, 0, 0), [True], [1e-3])])
        S = L.Scorer(path)
        return float(S.state([0, 1])[2][0])
    assert dz_at(20.0, 10.0) < dz_at(10.0, 10.0)
    assert dz_at(10.0, 20.0) > dz_at(10.0, 10.0)
    # finite-baseline ratio: (zbar_2^2 / b2) / (zbar_1^2 / b1) = 0.8 here
    assert dz_at(20.0, 10.0) / dz_at(10.0, 10.0) == pytest.approx(0.8, rel=0.01)
    # asymptotic (z >> b): doubling the baseline halves delta-z
    assert dz_at(20.0, 100.0) / dz_at(10.0, 100.0) == pytest.approx(0.5, rel=0.02)


def test_score_is_monotone_and_bounded(tmp_path):
    pts = [[0.0, 0.0, 10.0], [10.0, 0.0, 10.0], [0.0, 0.0, 2.0]]
    m = [True, True, False]
    path = synthetic_cache(tmp_path, pts, [
        ((-5, 0, 0), m, [1e-3, 1e-3, 0.0]),
        ((5, 0, 0), [True, False, True], [1e-3, 0.0, 1e-3]),
        ((0, 10, 0), [True, True, True], [1e-3, 1e-3, 1e-3])])
    S = L.Scorer(path)
    f1 = S.metrics([0])["F"]
    f2 = S.metrics([0, 1])["F"]
    f3 = S.metrics([0, 1, 2])["F"]
    assert 0.0 <= f1 <= f2 <= f3 <= 1.0
    assert f1 == pytest.approx(0.0)          # one station: never >= 2


def test_acceptance_window_covers_the_accepted_bins():
    # 3 deg grid to 81 deg; accept a patch theta in [15, 45], phi in [90, 180]
    th_e = np.arange(0.0, 82.0, 3.0)
    ph_e = np.arange(0.0, 361.0, 3.0)
    shape = (len(th_e) - 1, len(ph_e) - 1)
    acc = np.zeros(shape, bool)
    th_c = 0.5 * (th_e[:-1] + th_e[1:])
    ph_c = 0.5 * (ph_e[:-1] + ph_e[1:])
    acc[np.ix_((th_c >= 15) & (th_c <= 45), (ph_c >= 90) & (ph_c <= 180))] = True
    sky = {"theta_edges_deg": th_e, "phi_edges_deg": ph_e}
    th0, th1, ph0, ph1 = N.acceptance_window(sky, {"in_acceptance": acc})
    assert th0 <= 15 and th1 >= 45 and th1 <= 81
    assert ph0 <= 90 and ph1 >= 180 and ph1 - ph0 < 180
    # a full-azimuth acceptance keeps the theta range (not 0..90)
    acc2 = np.zeros(shape, bool)
    acc2[(th_c >= 3) & (th_c <= 30), :] = True
    th0, th1, ph0, ph1 = N.acceptance_window(sky, {"in_acceptance": acc2})
    assert (ph0, ph1) == (0.0, 360.0)
    assert th1 < 81


def test_detector_bin_tracks_conserves_the_rate():
    th_e = np.arange(0.0, 82.0, 3.0)
    ph_e = np.arange(0.0, 361.0, 3.0)
    th_c = np.radians(0.5 * (th_e[:-1] + th_e[1:]))
    ph_c = np.radians(0.5 * (ph_e[:-1] + ph_e[1:]))
    T, P = np.meshgrid(th_c, ph_c, indexing="ij")
    u = np.stack([np.sin(T) * np.sin(P), np.sin(T) * np.cos(P),
                  np.cos(T)], axis=-1)
    rate = np.zeros(u.shape[:-1])
    acc = np.zeros(u.shape[:-1], bool)
    rate[2:8, 10:20] = 1e-3
    acc[2:8, 10:20] = True
    sky = {"theta_edges_deg": th_e, "phi_edges_deg": ph_e, "u": u}
    rates = {"rate4_hz": rate, "in_acceptance": acc}
    det, _ = N.detector_bin_tracks(sky, rates, 0.0, 0.0, 1)
    assert det.sum() == pytest.approx(rate.sum(), rel=1e-9)
    # at zero tilt the detector-frame bins are the world bins
    assert det.sum() == pytest.approx(6 * 10 * 1e-3, rel=1e-9)

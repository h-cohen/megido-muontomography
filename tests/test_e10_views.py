"""Shared functions of the E10 multi-view Geant4 analysis (e10_views, e10_joint)."""
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for sub in ("tools", "tools/analysis", "tools/surrogate"):
    sys.path.insert(0, os.path.join(ROOT, sub))

import e07_closure as ec  # noqa: E402
import e10_joint as ej  # noqa: E402
import e10_views as ev  # noqa: E402
from surrogate.geometry import Station  # noqa: E402


def _st(az, tilt=0.0, tdir=1):
    return Station(origin=(0.0, 0.0, 0.0), azimuth_deg=az, tilt_deg=tilt, tilt_dir=tdir,
                   bin_deg=ec.BIN_DEG, tan_max=ec.TAN_MAX, name="t")


def test_shape_rms_zero_for_pure_normalisation():
    npp = np.full(50, 100.0)
    raw, sh = ev.shape_rms(2.0 * npp, npp, 2.0)
    assert raw == 0.0 and sh == 0.0


def test_shape_rms_recovers_injected_shape():
    rng = np.random.default_rng(1)
    npp = np.full(20000, 4000.0)
    amp = 0.10 * rng.standard_normal(npp.size)
    nm = rng.poisson(npp * (1 + amp)).astype(float)
    k = nm.sum() / npp.sum()
    raw, sh = ev.shape_rms(nm, npp, k)
    assert abs(sh - 0.10) < 0.005
    assert raw > sh


def test_gls_and_block_diag():
    A = np.stack([np.ones(4), np.arange(4.0)], 1)
    y = 2.0 + 0.5 * np.arange(4.0)
    b, Cb, chi, dof = ej.gls(y, np.diag([1.0, 2.0, 3.0, 4.0]), A)
    assert np.allclose(b, [2.0, 0.5]) and chi < 1e-20 and dof == 2
    bd = ej.block_diag([np.eye(2), 2 * np.eye(1)])
    assert bd.shape == (3, 3) and bd[2, 2] == 2 and bd[0, 2] == 0


def test_triangulation_recovers_displacement():
    sts = [_st(61.0), _st(242.764), _st(245.128, 45.0, -1)]
    pos = [np.array([4.125, 3.125, 14.5]), np.array([-8.388, -3.338, 14.7]),
           np.array([8.241, 4.75, 14.2])]
    D = np.array([0.20, -0.15, 0.30])
    offs, sgs, dists = [], [], []
    for st, p in zip(sts, pos):
        t0 = np.array(st.local_slopes(p))
        t1 = np.array(st.local_slopes(p + D))
        offs.append(t1 - t0)
        sgs.append([0.006, 0.006])
        dists.append(float(np.linalg.norm(p)))
    est, C = ej.triangulate(list(zip(sts, pos)), offs, sgs, dists)
    assert np.allclose(est, D, atol=0.03)
    assert np.all(np.diag(C) > 0)


def test_design_dz():
    assert math.isclose(ej.design_dz(0.01, 16.0, 14.0), math.sqrt(2) * 0.01 * 256 / 14.0)

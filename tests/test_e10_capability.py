import math, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tools", "analysis"))
import e10_capability as ec


def test_lmin_interp_and_flags():
    L = [1.0, 2.0, 4.0]
    v, f = ec.lmin([1.0, 4.0, 16.0], L, 2.0)   # z ~ L^2 -> L = sqrt(2)
    assert f == "" and abs(v - math.sqrt(2)) < 1e-9
    assert ec.lmin([5, 6, 7], L, 3)[1] == "<" and ec.lmin([1, 1.5, 2], L, 3)[1] == ">"


def test_floors_reduce_z_and_stat_is_poisson():
    rng = np.random.default_rng(0)
    n = (rng.random((9, 9)) + 1) * 50; mu = n * 0.01
    rr = n / 100.0; X = np.full(n.shape, 80.0); th = np.full(n.shape, 10.0)
    t = 100.0
    z0 = ec.z_station(mu, rr, X, th, t, "stat")
    assert abs(z0 - math.sqrt(np.sum((mu * t) ** 2 / (rr * t)))) < 1e-9
    assert ec.z_station(mu, rr, X, th, t, "diag4") < z0
    modes = {"norm": np.full(n.shape, 0.15)}
    z1 = ec.z_station(mu, rr, X, th, t, "e04", modes)
    assert 0 < z1 < z0


def test_capability_json_consistency():
    import json
    p = os.path.join(os.path.dirname(__file__), "..", "runs", "E10_capability", "capability.json")
    if not os.path.exists(p):
        import pytest
        pytest.skip("capability.json not generated")
    R = json.load(open(p))["results"]
    g = lambda **k: next(r for r in R if all(r[a] == b for a, b in k.items()))
    for dk in ("D0", "D05"):
        for lay in ("sw", "sw+T06", "sw+T06+T10"):
            ls = [g(layout=lay, T=t, D=dk, case="stat")["L3_nom"] for t in ("30d", "90d", "1yr")]
            assert ls[0] >= ls[1] >= ls[2]
            for t in ("30d", "90d", "1yr"):
                assert g(layout=lay, T=t, D=dk, case="diag4")["L3_nom"] >= g(layout=lay, T=t, D=dk, case="stat")["L3_nom"]
    for i in range(len(R[0]["z_unit"])):
        z2 = g(layout="sw+T06", T="90d", D="D0", case="stat")["z_unit"][i]
        assert z2 >= max(g(layout=l, T="90d", D="D0", case="stat")["z_unit"][i] for l in ("sw", "T06"))


def test_poly_floor_matches_diag_with_given_frac():
    rng = np.random.default_rng(1)
    n = (rng.random((7, 7)) + 1) * 80; mu = n * 0.01
    rr = n / 50.0; X = np.full(n.shape, 80.0); th = np.full(n.shape, 10.0)
    zp = ec.z_station(mu, rr, X, th, 50.0, "poly", frac=0.04)
    assert abs(zp - ec.z_station(mu, rr, X, th, 50.0, "diag4")) < 1e-9
    assert ec.z_station(mu, rr, X, th, 50.0, "poly", frac=0.013) > zp


def test_joint_z_correlated_floor():
    zs, zf = [10.0, 8.0], [5.0, 4.0]
    z0 = ec.joint_z(zs, zf, 0.0)
    assert abs(z0 - math.sqrt(25 + 16)) < 1e-9
    z05, z1 = ec.joint_z(zs, zf, 0.5), ec.joint_z(zs, zf, 1.0)
    assert z0 > z05 > z1
    assert z1 >= max(zf) - 1e-9          # never worse than the best single station
    assert z1 <= z0
    # identical stations, fully correlated floor: floor does not average down
    zj = ec.joint_z([10.0, 10.0], [5.0, 5.0], 1.0)
    # variance: s/2 + f with s=0.01, f=0.04-0.01=0.03 -> 1/(0.005+0.03)
    assert abs(zj ** 2 - 1.0 / (0.005 + 0.03)) < 1e-6

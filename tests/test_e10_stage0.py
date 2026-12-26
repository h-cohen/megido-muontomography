#!/usr/bin/env python3
"""E10 Stage 0 gates (spec experiments/specs/E10_multistation_void_size.md).

* sigma_hit = 0 reproduces the stored digitisation of runs/E03_null60 bit for bit;
  sigma > 0 smears with the right width, deterministically;
* the per-station generator window contains the L = 4 m void footprint plus the
  margin (checked by sampling, independently of the construction), and a
  shrunk window fails the same check;
* the generator's windowed flux integral is ported exactly (planner Phi vs the
  run meta);
* the disk radius comes from the run meta / cfg, not from literals, and the
  E07 values are still reproduced;
* the driver's parsing round-trips awkward values, records pass the schema
  check, pairing seeds are shared, the plan prints without launching.
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for sub in ("tools", "tools/analysis", "tools/surrogate"):
    sys.path.insert(0, os.path.join(ROOT, sub))

import digitisation as dg  # noqa: E402
import disk_radius as dr  # noqa: E402
import e10_plan as ep  # noqa: E402

E03 = os.path.join(ROOT, "runs/E03_null60")
SMOKE = os.path.join(ROOT, "runs/E10_smoke")
CFG = ep.load_config()
STATIONS = list(CFG["stations"])


def _need(path):
    if not os.path.exists(path):
        pytest.skip(f"missing {os.path.relpath(path, ROOT)}")


# ------------------------------------------------------------ digitisation
def test_sigma0_is_bit_identical_to_stored_e03_null60(tmp_path):
    _need(os.path.join(E03, "digi/tracks.npz"))
    out = tmp_path / "digi"
    r = subprocess.run(
        [sys.executable, os.path.join(ROOT, "tools/analysis/digitise_reco.py"),
         "runs/E03_null60/sim/rock.root", "--config",
         "configs/digitisation/position3_v1.yaml", "--bars",
         "data/geometry/sw_stairs_15m_az61/detector_bars.csv",
         "--sigma-hit-mm", "0", "-o", str(out)],
        cwd=ROOT, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-800:]
    a = np.load(os.path.join(E03, "digi/tracks.npz"))
    b = np.load(out / "tracks.npz")
    assert set(a.files) == set(b.files)
    for k in a.files:
        if k == "_meta":
            continue
        assert a[k].dtype == b[k].dtype and a[k].tobytes() == b[k].tobytes(), k
    sa = json.load(open(os.path.join(E03, "digi/digitisation_summary.json")))
    sb = json.load(open(out / "digitisation_summary.json"))
    sb["inputs"]["summary"] = sa["inputs"]["summary"]
    sb["inputs"]["sim"] = sa["inputs"]["sim"]
    assert sa == sb


class _Cl:
    def __init__(self, x):
        self.x = x


def test_smear_width_nan_and_determinism():
    rng = np.random.default_rng(1)
    x0 = rng.uniform(-10, 10, size=(40000, 4))
    x0[::7, 2] = np.nan
    a, b, c = _Cl(x0.copy()), _Cl(x0.copy()), _Cl(x0.copy())
    dg.smear_hits(a, 4.0, seed=5)
    dg.smear_hits(b, 4.0, seed=5)
    dg.smear_hits(c, 4.0, seed=6)
    assert np.array_equal(a.x, b.x, equal_nan=True)
    assert not np.array_equal(a.x, c.x, equal_nan=True)
    assert np.array_equal(np.isnan(a.x), np.isnan(x0))
    d = (a.x - x0)[np.isfinite(x0)]
    assert abs(d.std() - 0.4) < 0.005 and abs(d.mean()) < 0.005     # 4 mm = 0.4 cm
    z = _Cl(x0.copy())
    assert dg.smear_hits(z, 0.0) is z and np.array_equal(z.x, x0, equal_nan=True)
    with pytest.raises(ValueError):
        dg.smear_hits(_Cl(x0.copy()), -1.0)


# ------------------------------------------------------------------ window
@pytest.mark.parametrize("sid", STATIONS)
def test_window_contains_L4_footprint_plus_margin(sid):
    g = ep.station_geometry(CFG, sid)
    w, local = g["window_world"], np.array(g["void_local_m"])
    assert g["window_verification"]["contains_footprint_plus_margin"]
    assert w["margin_deg"] >= CFG["generator"]["margin_deg"] == 5.0
    # independent Monte Carlo: points inside the cube (volume), directions
    # perturbed by up to the margin, for both yaw signs
    rng = np.random.default_rng(7)
    L, yaw = CFG["void"]["window_size_m"], CFG["void"]["yaw_deg"]
    for sgn in (1.0, -1.0):
        t = math.radians(sgn * yaw)
        rot = np.array([[math.cos(t), -math.sin(t), 0], [math.sin(t), math.cos(t), 0],
                        [0, 0, 1]])
        p = local + rng.uniform(-L / 2, L / 2, size=(20000, 3)) @ rot.T
        u = p / np.linalg.norm(p, axis=1, keepdims=True)
        pert = rng.normal(size=u.shape)
        pert -= (pert * u).sum(1, keepdims=True) * u
        pert /= np.linalg.norm(pert, axis=1, keepdims=True)
        ang = np.radians(rng.uniform(0, w["margin_deg"], size=(len(u), 1)))
        v = np.cos(ang) * u + np.sin(ang) * pert
        th, ph = ep.to_theta_phi(v)
        assert ep.in_window(th, ph, w).all()
    # the window really is a window (not the full sky) and has the right centre
    assert w["theta_max_deg"] - w["theta_min_deg"] < 60
    assert w["phi_min_deg"] >= 0 and w["phi_max_deg"] - w["phi_min_deg"] <= 360
    th0, ph0 = ep.to_theta_phi(local)
    assert ep.in_window(th0, ph0, w)


def test_shrunk_window_fails_the_check():
    g = ep.station_geometry(CFG, "T06_along_t0")
    w = dict(g["window_world"])
    w["theta_min_deg"] += 1.0
    v = ep.verify_window(w, np.array(g["void_local_m"]), CFG["void"]["window_size_m"],
                         CFG["void"]["yaw_deg"], CFG["generator"]["margin_deg"])
    assert not v["contains_footprint_plus_margin"]


def test_station_directions_match_design():
    d = ep.load_design(CFG)
    for v in d["views"]:
        g = ep.station_geometry(CFG, v["station"])
        w = g["window_world"]
        assert abs(w["centre_theta_deg"] - v["theta_world"]) < 1e-6
        assert abs(g["detector_frame"]["theta_det_deg"] - v["theta_det"]) < 1e-6


def test_flux_integral_port_matches_generator():
    m = json.load(open(os.path.join(E03, "sim/rock.root.meta.json"))) \
        if os.path.exists(E03) else _need(E03)
    phi = ep.flux_integral(0, 60)
    assert abs(phi / m["phi_window_cm2_s"] - 1) < 1e-6
    if os.path.exists(SMOKE + "/sim/rock.root.meta.json"):     # a windowed run
        s = json.load(open(SMOKE + "/sim/rock.root.meta.json"))
        w = s["window"]
        phi_w = ep.flux_integral(w["theta_min_deg"], w["theta_max_deg"],
                                 w["phi_min_deg"], w["phi_max_deg"])
        assert abs(phi_w / s["phi_window_cm2_s"] - 1) < 1e-6


# --------------------------------------------------------------- disk radius
def test_disk_radius_read_from_meta_and_cfg():
    _need(E03)
    assert dr.read_disk_radius_m("runs/E03_null60/sim/rock.root") == 2.0
    e07 = "runs/E07_null_sw_stairs_15m_az61/sim/rock.root"
    if os.path.exists(os.path.join(ROOT, e07 + ".meta.json")):
        assert dr.read_disk_radius_m(e07) == 0.479327
    assert dr.read_cfg_disk_radius_m(
        "configs/geometry/sw_stairs_15m_az61_full.cfg") == 0.479327
    with pytest.raises(FileNotFoundError):
        dr.read_disk_radius_m("runs/does_not_exist/sim/rock.root")


def test_smoke_meta_has_disk_and_window():
    _need(SMOKE + "/sim/rock.root.meta.json")
    meta = dr.read_run_meta(SMOKE + "/sim/rock.root")
    info = json.load(open(SMOKE + "/plan.json"))
    assert meta["disk_radius_m"] == CFG["generator"]["disk_radius_m"] == 2.0
    for k, mk in (("theta_min_deg", 0), ("theta_max_deg", 1)):
        assert abs(meta["window"][k] - info["window_theta"][mk]) < 1e-4
    assert abs(meta["window"]["phi_min_deg"] - info["window_phi"][0]) < 1e-4
    assert abs(meta["window"]["phi_max_deg"] - info["window_phi"][1]) < 1e-4
    assert meta["phi_window_cm2_s"] > 0
    assert "seeds" in info and len(info["seeds"]) == 2


def test_no_disk_radius_literals_in_e07_e10_code_paths():
    files = ["scripts/run_e07.sh", "scripts/run_e10.sh",
             "tools/analysis/e07_null_plan.py", "tools/analysis/e07_records.py",
             "tools/analysis/e07_closure.py", "tools/analysis/e10_plan.py"]
    for f in files:
        assert "0.479327" not in open(os.path.join(ROOT, f)).read(), f


def test_e07_null_plan_still_uses_the_e07_radius():
    import e07_null_plan as npn
    assert npn.DISK_R_M == 0.479327
    assert abs(npn.A_DISK_CM2 - math.pi * 47.9327 ** 2) < 1e-6


# -------------------------------------------------------------------- driver
def test_emit_env_round_trips_through_bash():
    info = {"run_id": "E10_x", "run_dir": "runs/E10_x", "stage": "stage1",
            "station": "s", "kind": "L4", "n_events": 7, "seeds": [1, 2],
            "disk_radius_m": 2.0, "sim_out": "runs/E10_x/sim/rock.root",
            "geom_cfg": "runs/E10_x/geom.cfg", "threads": 8,
            "window_theta": [1.4102, 40.2253], "window_phi": [332.6022, 487.1443],
            "command": ["sim", "--window-theta", "1.4102 40.2253", "--note",
                        "it's \"odd\" $HOME", "--empty", ""]}
    txt = ep.emit_env(info)
    script = (txt + '\neval "cmd=(${E10_CMD})"\n'
              'printf "%s|" "${E10_WINDOW_THETA}" "${E10_WINDOW_PHI}" "${#cmd[@]}" '
              '"${cmd[2]}" "${cmd[4]}" "${cmd[6]}" "${E10_N}" "${E10_SEED2}"')
    r = subprocess.run(["bash", "-c", script], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    f = r.stdout.split("|")
    assert f[:2] == ["1.4102 40.2253", "332.6022 487.1443"]
    assert f[2] == "7" and f[3] == "1.4102 40.2253"
    assert f[4] == "it's \"odd\" $HOME" and f[5] == "" and f[6:8] == ["7", "2"]


def test_record_schema_and_pairing_seeds():
    for stage in ("stage1", "stage2"):
        plan = ep.build_plan(CFG, stage)
        by = {}
        for r in plan["runs"]:
            by.setdefault((r["station"], r["disk_radius_m"]), []).append(r)
        for runs in by.values():
            nulls = [r for r in runs if r["kind"] == "null"]
            assert len(nulls) == 1
            for r in runs:
                assert r["seeds"] == nulls[0]["seeds"]
                assert r["n_events"] <= nulls[0]["n_events"]
        assert len({r["run_dir"] for r in plan["runs"]}) == len(plan["runs"])
    p1 = ep.build_plan(CFG, "stage1")
    assert [r["kind"] for r in p1["runs"]] == ["null", "L4", "null"]
    assert [r["disk_radius_m"] for r in p1["runs"]] == [2.0, 2.0, 3.0]
    assert [r["n_events"] for r in p1["runs"]] == [1000000, 1000000, 2000000]
    assert p1["runs"][0]["seeds"] == p1["runs"][1]["seeds"] != p1["runs"][2]["seeds"]
    p2 = ep.build_plan(CFG, "stage2")
    assert [r["kind"] for r in p2["runs"][:4]] == ["null", "L2", "L3", "L4"]
    assert len(p2["runs"]) == 11
    assert [r["kind"] for r in p2["runs"] if r["station"] == "T10_along_t45m"] == [
        "null", "L3", "L4"]
    assert CFG["generator"]["margin_deg"] == 5.0 and CFG["generator"]["threads"] == 32


def test_build_record_ok_and_failed(tmp_path):
    _need(SMOKE + "/plan.json")
    _need(SMOKE + "/sim/rock.root.meta.json")
    rec = ep.build_record("runs/E10_smoke", 0, 45, stage_label="smoke")
    ep.check_record(rec)
    assert rec["status"] == "ok" and rec["exp_id"] == "E10"
    assert rec["params"]["disk_radius_m"] == 2.0
    assert rec["metrics"]["events_generated"] == 2000
    assert rec["params"]["seeds"] == [20261221, 1001]
    bad = ep.build_record("runs/E10_smoke", 1, 5)
    ep.check_record(bad)
    assert bad["status"] == "error"
    broken = dict(rec)
    del broken["metrics"]
    with pytest.raises(ValueError):
        ep.check_record(broken)


def test_plan_command_prints_estimates_without_launching():
    before = set(os.listdir(os.path.join(ROOT, "runs")))
    r = subprocess.run(["bash", "scripts/run_e10.sh", "--plan", "stage1"], cwd=ROOT,
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-500:]
    assert "no Geant4 launched" in r.stdout and "wall" in r.stdout
    assert "GB" in r.stdout and "contains: True" in r.stdout
    assert set(os.listdir(os.path.join(ROOT, "runs"))) == before


def test_launch_refused_without_permission():
    r = subprocess.run(["bash", "scripts/run_e10.sh", "--launch", "stage1"], cwd=ROOT,
                       capture_output=True, text=True, env={**os.environ,
                                                            "E10_ALLOW_LAUNCH": "0"})
    assert "DRY RUN" in r.stderr

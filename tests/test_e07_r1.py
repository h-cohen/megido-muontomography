#!/usr/bin/env python3
"""E07 r1 gates: mesh rebase identity, seeds, badges, anchor, run plan.

Task 41 / review E07_r1.  The tests are the gate of the gate:

* the rebaser's ray-trace identity must pass on a real station and must FAIL
  when the shift is off by 1 mm (a gate that cannot fail is not a gate);
* a zero-shift rebase reproduces the committed meshes and bar CSV bit for bit
  (the translation analogue of the tilt-0 bit identity);
* the written station cfg/bars/meshes are consistent with the config;
* the Amendment-A run list: 17e6 events / 25.6 h, fixed unique seeds, each
  anchor paired with its null's seeds, ungated runs refused;
* the E08 anchor: 3 m off-axis void, >= 1 m cover, seen by both stations with
  a large stereo angle, the same void in both station frames;
* the overburden badges exist for all 8 stations and carry the S(X) range;
* the driver's thread clamp is hard (8 pilot / 32 launch).
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from copy import deepcopy

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for sub in ("tools", "tools/geometry", "tools/analysis"):
    sys.path.insert(0, os.path.join(ROOT, sub))

DATA = os.path.join(ROOT, "data/geometry/sw_stairs_15m_az61")
STATIONS = os.path.join(ROOT, "runs/E07_stations")
SW_CFG = os.path.join(ROOT, "configs/geometry/sw_stairs_15m_az61_full.cfg")
CONFIGS = os.path.join(ROOT, "experiments/configs")


def read_json(path, default=None):
    try:
        with open(path) as f:
            return json.load(f)
    except FileNotFoundError:
        return default


# --------------------------------------------------------------- rebase

def test_rebase_identity_gate_passes_and_catches_a_shift_error(tmp_path):
    from rebase_station import (fan_dirs, identity_gate, rebase, read_cfg,
                                read_tmesh, resolve)
    from survey.mesh import Mesh

    info = rebase(os.path.join(CONFIGS, "E07_T03_along_t0.json"),
                  str(tmp_path / "T03"), quiet=True)
    assert info["pass"], info["identity_gate"]
    g = info["identity_gate"]
    assert g["n_rays"] >= 3000
    assert g["max_abs_dL_m"] <= 1e-6
    assert g["n_rays_with_rock"] == g["n_rays"]

    # the same gate with a 1 mm shift error must fail: it is a real test
    _, kv = read_cfg(SW_CFG)
    terr = Mesh(*read_tmesh(resolve(SW_CFG, kv["mesh"])))
    tun = Mesh(*read_tmesh(resolve(SW_CFG, kv["tunnel_mesh"])))
    dirs, _ = fan_dirs(step_deg=6.0, n_random=120)     # smaller fan: fast
    bad = np.asarray(info["shift_m"], float) + np.array([1e-3, 0.0, 0.0])
    gate_bad = identity_gate(terr, tun, bad, str(tmp_path / "T03"), dirs)
    assert not gate_bad["pass"]
    assert gate_bad["max_abs_dL_m"] > 1e-6


def test_rebase_zero_shift_reproduces_committed_bits(tmp_path):
    """A zero-shift, zero-tilt rebase is the identity, byte for byte."""
    from rebase_station import rebase

    src = json.load(open(os.path.join(CONFIGS, "E07_sw_stairs_15m_az61.json")))
    _, kv = __import__("build_tilt_station").read_cfg(SW_CFG)
    src = deepcopy(src)
    src["detector"] = {"position": [float(kv["origin_x"]), float(kv["origin_y"])],
                       "azimuth_y_deg": float(kv["det_azimuth_y_deg"]),
                       "tilt_deg": 0.0, "tilt_dir": 1}
    src["e07"] = {"station_id": "identity", "rebase_from_committed": {
        "source": "data/geometry/sw_stairs_15m_az61",
        "source_cfg": "configs/geometry/sw_stairs_15m_az61_full.cfg",
        "shift_local_m": [0.0, 0.0, 0.0],
        "centre_local_m": [0.0, 0.0, 0.0],
        "new_frame_origin_itm_m": [float(kv["origin_x"]),
                                   float(kv["origin_y"]),
                                   float(kv["origin_z"])]}}
    cfgp = tmp_path / "identity.json"
    cfgp.write_text(json.dumps(src))
    out = tmp_path / "identity"
    info = rebase(str(cfgp), str(out), quiet=True)
    assert info["pass"]
    assert np.abs(info["shift_m"]).max() == 0.0
    for name in ("terrain.tmesh", "tunnel.tmesh", "detector_bars.csv"):
        assert (out / name).read_bytes() == open(os.path.join(DATA, name),
                                                "rb").read(), name


def test_rebased_station_is_consistent_with_its_config():
    sid = "T03_along_t0"
    cfg = read_json(os.path.join(CONFIGS, f"E07_{sid}.json"))
    rec = read_json(os.path.join(ROOT, "runs/E07_rebase", f"{sid}.json"))
    if rec is None:
        pytest.skip("rebase record absent")
    assert rec["pass"]
    reb = cfg["e07"]["rebase_from_committed"]
    assert np.abs(np.asarray(rec["new_frame_origin_itm_m"])
                  - np.asarray(reb["new_frame_origin_itm_m"])).max() <= 1e-6
    assert np.abs(np.asarray(rec["shift_m"])
                  - np.asarray(reb["shift_local_m"])).max() <= 1e-6

    station_cfg = os.path.join(STATIONS, sid, "terrain.cfg")
    if not os.path.exists(station_cfg):
        pytest.skip("station not built")
    from survey.mesh import read_cfg as read_sim_cfg
    kv = read_sim_cfg(station_cfg)
    assert abs(float(kv["origin_x"]) - reb["new_frame_origin_itm_m"][0]) < 1e-5
    assert abs(float(kv["origin_z"]) - reb["new_frame_origin_itm_m"][2]) < 1e-5
    assert abs(float(kv["det_tilt_deg"]) - float(cfg["detector"]["tilt_deg"])) < 1e-9

    # the written bars reproduce the config's orientation to the CSV rounding
    from build_geometry import bar_corners, det_rotation
    from build_tilt_station import (params_from_cfg, read_bar_csv, read_cfg,
                                    build_detector)
    lines, base = read_cfg(SW_CFG)
    par = params_from_cfg(base)
    margin = float(base["det_envelope_half_x"]) - build_detector(par, 0.0)[2][0]
    bars, centre, half = build_detector(par, margin)
    off = -centre
    R = det_rotation(float(cfg["detector"]["azimuth_y_deg"]),
                     float(cfg["detector"]["tilt_deg"]),
                     int(cfg["detector"]["tilt_dir"]))
    csv = read_bar_csv(os.path.join(STATIONS, sid, "detector_bars.csv"))
    worst = 0.0
    for bar in bars:
        cw = (bar_corners(bar) / 100.0 + off) @ R.T
        worst = max(worst, float(np.abs(cw - csv[(bar["layer"],
                                                  bar["bar"])]).max()))
    assert worst <= 2e-6, worst


def test_rebase_refuses_a_wrong_shift(tmp_path):
    from rebase_station import rebase
    cfg = read_json(os.path.join(CONFIGS, "E07_T10_along_t45m.json"))
    cfg["e07"]["rebase_from_committed"]["shift_local_m"][0] += 0.01
    p = tmp_path / "bad.json"
    p.write_text(json.dumps(cfg))
    with pytest.raises(SystemExit):
        rebase(str(p), str(tmp_path / "out"), quiet=True)


# ------------------------------------------------------------- run plan

def test_run_plan_amendment_a_list_seeds_and_totals():
    import e07_run_plan as rp

    plan = rp.build_plan()
    assert set(plan["stages"]) == {"1", "2"}
    assert len(plan["runs"]) == 10
    kinds = [r["kind"] for r in plan["runs"]]
    assert kinds.count("null") == 8
    assert kinds.count("void_anchor") == 2
    # stage 1 = sw_stairs null + anchor, no rebase needed
    tags = plan["stages"]["1"]["tags"]
    assert tags == ["E07_null_sw_stairs_15m_az61",
                    "E07_void_anchor_sw_stairs_15m_az61"]
    assert plan["runs"][0]["gate"]["rebase"]["status"] == "committed"
    # N per Amendment A: 5 tilted x 2e6 + 3 untilted x 1e6 + 2 anchors x 2e6
    assert plan["totals"]["N"] == 17_000_000
    assert 25.0 <= plan["totals"]["hours"] <= 26.2
    assert plan["totals"]["GB"] < 1.1
    assert plan["totals"]["fits_cap"]
    # seeds: fixed, unique per station; anchor == its null's seeds
    per_station = plan["seeds"]["per_station"]
    assert len({tuple(v) for v in per_station.values()}) == 8
    for r in plan["runs"]:
        if r["kind"] == "void_anchor":
            null = next(x for x in plan["runs"]
                        if x["tag"] == r["pairs_with"])
            assert null["seeds"] == r["seeds"]
        assert r["seeds"] == per_station[r["station"]]
    for sid, (s1, s2) in per_station.items():
        assert (s1, s2) not in ((12345, 67890), (31415, 27182))


def test_run_plan_refuses_an_ungated_station():
    import e07_run_plan as rp

    plan = rp.build_plan()
    for r in plan["runs"]:
        r["gate"]["rebase"] = {"status": "pass", "pass": True}
        r["gate"]["g4check"] = {"status": "pass", "pass": True}
        r["launchable"] = True
    assert rp.check(plan) == []
    broken = deepcopy(plan)
    broken["runs"][0]["gate"]["g4check"] = {"status": "fail", "pass": False}
    broken["runs"][0]["launchable"] = False
    problems = rp.check(broken, stage=1)
    assert problems and "gate not passed" in problems[0]


def test_run_plan_refuses_an_unpaired_seed_reuse():
    import e07_run_plan as rp

    plan = rp.build_plan()
    for r in plan["runs"]:
        r["gate"]["rebase"] = {"status": "pass", "pass": True}
        r["gate"]["g4check"] = {"status": "pass", "pass": True}
        r["launchable"] = True
    bad = deepcopy(plan)
    bad["runs"][2]["seeds"] = bad["runs"][0]["seeds"]
    bad["runs"][2]["pairs_with"] = None
    problems = rp.check(bad)
    assert any("not a null/anchor pair" in p or "seed reuse" in p
               for p in problems)


# --------------------------------------------------------------- anchor

def test_anchor_void_is_off_axis_buried_and_seen_by_both():
    d = read_json(os.path.join(ROOT, "runs/E07_anchor/anchor.json"))
    if d is None:
        pytest.skip("anchor not selected")
    ch = d["chosen"]
    assert d["void"]["size_m"] == [3.0, 3.0, 3.0]
    assert min(ch["cover_m"]["above"], ch["cover_m"]["below"]) >= 1.0
    assert ch["stereo_deg"] >= 25.0
    assert len(ch["views"]) == 2
    for sid, v in ch["views"].items():
        assert v["X_mwe"] >= 20.0
        assert ch["transmission_deficit"][sid] >= 0.02
        assert 3.0 <= ch["void_chord_m"][sid] <= 6.0
        # off-axis in the detector: not along the normal
        assert abs(v["tx"]) + abs(v["ty"]) > 0.2
    assert ch["x_in_valid_range"]
    assert d["search"]["choice_rule"].startswith("highest score")


def test_anchor_cfgs_hold_the_same_void_in_both_station_frames():
    d = read_json(os.path.join(ROOT, "runs/E07_anchor/anchor.json"))
    if d is None:
        pytest.skip("anchor not selected")
    local_world = np.asarray(d["chosen"]["centre_m"], float)
    itm = {}
    for sid, v in d["chosen"]["views"].items():
        p = os.path.join(CONFIGS, f"E07_geom_void_anchor_{sid}.cfg")
        if not os.path.exists(p):
            pytest.skip(f"{p} missing")
        kv = {}
        for line in open(p):
            line = line.split("#", 1)[0]
            if "=" in line:
                k, val = line.split("=", 1)
                kv[k.strip()] = val.strip()
        assert kv["void_shape"] == "box"
        assert float(kv["void_size_m"]) == 3.0
        assert float(kv["void_rot_deg"]) == 61.0
        # the void lines are in the station frame; the anchor record and the
        # station config's rebase shift give the expected local centre
        scfg = read_json(os.path.join(CONFIGS, f"E07_{sid}.json"))
        reb = scfg["e07"].get("rebase_from_committed")
        shift = np.zeros(3) if reb is None else np.asarray(reb["shift_local_m"],
                                                           float)
        centre = np.array([float(s) for s in kv["void_center_m"].split()])
        assert np.abs(centre - (local_world - shift)).max() <= 1e-5, sid
        # the same physical point in ITM: origin + local centre
        origin = np.array([float(kv["origin_x"]), float(kv["origin_y"]),
                           float(kv["origin_z"])])
        itm[sid] = origin + centre
        # the tilt is the station's own: the anchor runs reproduce the frame
        assert abs(float(kv["det_azimuth_y_deg"])
                   - float(scfg["detector"]["azimuth_y_deg"])) < 1e-2
        assert abs(float(kv.get("det_tilt_deg", 0.0))
                   - float(scfg["detector"]["tilt_deg"])) < 1e-9
    pts = np.array(list(itm.values()))
    assert np.abs(pts - pts[0]).max() <= 1e-5


# ------------------------------------------------------------- overburden

def test_overburden_badges_cover_all_stations_and_the_s_validity_range():
    d = read_json(os.path.join(ROOT, "runs/E07_layouts/overburden.json"))
    if d is None:
        pytest.skip("badges not computed")
    lo, hi = d["s_valid_mwe"]
    assert (lo, hi) == pytest.approx((58.1, 105.8), abs=0.05)
    sids = {s["station_id"] for s in d["stations"]}
    assert sids == {"sw_stairs_15m_az61", "T00_along_t45p", "T00_along_t0",
                    "T03_along_t0", "T06_along_t0", "T10_along_t45m",
                    "T01_across_t45m", "T13_along_t45m"}
    for s in d["stations"]:
        x = s["x_mwe"]
        assert x["min"] <= x["median"] <= x["max"]
        out = s["n_below_valid"] + s["n_above_valid"]
        assert out == int(round(s["frac_bins_outside"]
                                * s["n_accepted_bins_in_window"]))
        assert s["badge"] == ("S-IN-RANGE" if out == 0 else "S-EXTRAPOLATED")
        cfg = read_json(os.path.join(CONFIGS, f"E07_{s['station_id']}.json"))
        assert cfg["e07"]["overburden_badge"]["badge"] == s["badge"]
    assert "anchor_void_column" in d
    assert set(d["anchor_void_column"]["stations"]) == {"sw_stairs_15m_az61",
                                                        "T00_along_t45p"}


# --------------------------------------------------------- driver / threads

def test_driver_thread_clamp_is_hard():
    if not shutil.which("bash"):
        pytest.skip("bash")
    cmd = ("cd '%s' && export G4ENSDFSTATEDATA=1 PILOT_THREADS=99 "
           "NULL_THREADS=99; source scripts/run_e07.sh >/dev/null 2>&1; "
           "echo \"$THREADS $NULL_THREADS\"" % ROOT)
    out = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True,
                         timeout=120)
    assert out.stdout.strip().endswith("8 32"), out.stdout + out.stderr


def test_driver_has_the_amendment_a_stages_and_gate():
    text = open(os.path.join(ROOT, "scripts/run_e07.sh")).read()
    for needle in ("E07_STAGE", "E07_REBASE", "E07_STATION_G4CHECK",
                   "E07_BADGES", "E07_ANCHOR", "E07_RUN_PLAN",
                   "e07_run_plan.py --check", "e07_run_plan.py --no-write"):
        assert needle in text, needle
    # the Phase A abort placeholder must be gone
    assert "the per-station station builder is not part of Phase B" not in text

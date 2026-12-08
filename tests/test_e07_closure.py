#!/usr/bin/env python3
"""Task 55 gates: the E07 record step, the per-station closure, the anchor.

* the record-step regression: ``e07_run_plan.py --list`` must give the driver
  nine tab-separated fields, so that the params JSON it pastes together parses
  (the bug that lost all ten Amendment-A run records);
* the ten run records exist, are schema-complete and are not duplicated;
* the closure statistic: chi2/dof ~ 1 on its own model, k recovered, and a
  normalisation change flagged through k;
* the anchor estimator: the tilt-aware bin lookup agrees with the reported
  station direction, the 3D ray intersection is exact for a known crossing,
  and both anchor station frames describe the same world void.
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

RESULTS = os.path.join(ROOT, "experiments/results.jsonl")


# ------------------------------------------------------- the record step bug

def _driver_params(list_line, tag, n, s1, s2, sid, kind, cfg, th0, th1):
    """The params string scripts/run_e07.sh builds from one --list line.

    This is the exact construction that produced the invalid JSON before the
    fix: the driver reads the list with IFS=$'\t' into nine fields and writes
    ``\"window_theta\": [${th0}, ${th1}]``.
    """
    assert (tag, str(n), str(s1), str(s2), sid, kind, cfg) == (
        list_line[0], list_line[1], list_line[2], list_line[3], list_line[4],
        list_line[5], list_line[6])
    return ("{\"generator\": \"standard-rock\", \"station\": \"%s\", "
            "\"kind\": \"%s\", \"window_theta\": [%s, %s], "
            "\"window_phi\": [0, 360], \"threads\": 16, \"seeds\": [%s, %s]}"
            % (sid, kind, th0, th1, s1, s2))


@pytest.mark.parametrize("stage", [1, 2])
def test_run_plan_list_has_two_theta_fields(stage):
    out = subprocess.run(
        [sys.executable, "tools/analysis/e07_run_plan.py", "--no-write",
         "--list", "--stage", str(stage)],
        cwd=ROOT, capture_output=True, text=True, check=True).stdout
    lines = [ln for ln in out.splitlines() if ln.strip()]
    assert lines
    for ln in lines:
        f = ln.split("\t")
        assert len(f) == 9, f"{f[0]}: {len(f)} fields, expected 9"
        th0, th1 = float(f[7]), float(f[8])
        assert 0.0 <= th0 < th1 <= 90.0
        # the record must parse as JSON with the driver's construction
        rec_params = _driver_params(f, f[0], f[1], f[2], f[3], f[4], f[5],
                                    f[6], f[7], f[8])
        p = json.loads(rec_params)
        assert p["window_theta"] == [th0, th1]


def test_run_plan_list_would_have_failed_before_the_fix():
    """The pre-fix field ('0 57') is the failure mode: keep it pinned."""
    out = subprocess.run(
        [sys.executable, "tools/analysis/e07_run_plan.py", "--no-write",
         "--list", "--stage", "1"],
        cwd=ROOT, capture_output=True, text=True, check=True).stdout
    f = out.splitlines()[0].split("\t")
    broken = f[:7] + [f"{f[7]} {f[8]}"] + [""]
    bad = _driver_params(broken, f[0], f[1], f[2], f[3], f[4], f[5], f[6],
                         broken[7], broken[8])
    with pytest.raises(json.JSONDecodeError):
        json.loads(bad)


def test_the_ten_run_records_are_present_and_complete():
    tags = {"E07_null_sw_stairs_15m_az61", "E07_void_anchor_sw_stairs_15m_az61",
            "E07_null_T00_along_t45p", "E07_void_anchor_T00_along_t45p",
            "E07_null_T13_along_t45m", "E07_null_T10_along_t45m",
            "E07_null_T01_across_t45m", "E07_null_T03_along_t0",
            "E07_null_T06_along_t0", "E07_null_T00_along_t0"}
    recs = {}
    with open(RESULTS) as fh:
        for line in fh:
            r = json.loads(line)
            if r.get("run_id") in tags:
                assert r["run_id"] not in recs, "duplicate record"
                recs[r["run_id"]] = r
    assert set(recs) == tags
    for tag, r in recs.items():
        for k in ("run_id", "exp_id", "timestamp", "hardware", "params",
                  "metrics", "duration_sec", "status", "notes"):
            assert k in r, (tag, k)
        assert r["status"] == "ok"
        assert r["hardware"]["threads_per_run"] == 16
        assert r["metrics"]["events_generated"] in (1_000_000, 2_000_000)
        assert r["metrics"]["exposure"] > 0
        assert r["metrics"]["wall_sec"] == r["duration_sec"] > 0
        assert len(r["params"]["seeds"]) == 2
        assert r["params"]["window_theta"][0] == 0
        # checksums for the simulation output
        assert any(k.endswith("rock.root") for k in r["artifacts"])
        assert all(len(v["sha256"]) == 64 for v in r["artifacts"].values())


# ------------------------------------------------------------- closure stats

def test_closure_block_recovers_its_own_model_and_k():
    import e07_closure as ec

    rng = np.random.default_rng(7)
    n = 57
    x = np.linspace(55.0, 125.0, n * n).reshape(n, n)
    th = np.linspace(0.0, 40.0, n * n).reshape(n, n)
    model = rng.uniform(5.0, 200.0, size=(n, n))
    sel = np.ones((n, n), bool)
    meas = rng.poisson(model).astype(float)
    b = ec.block(meas, model, sel, th, x)
    assert 0.7 < b["chi2_per_dof"] < 1.3
    assert abs(b["ratio_k"] - 1.0) < 0.05
    assert b["by_theta"] and b["by_x"]
    # a 30 % normalisation shift is caught by k, not by the shape
    b2 = ec.block(0.7 * meas, model, sel, th, x)
    assert abs(b2["ratio_k"] - 0.7) < 0.05
    assert 0.7 < b2["chi2_per_dof_at_k"] < 1.3


def test_closure_station_frames_are_distinct_and_tilted():
    import e07_closure as ec

    plan = json.load(open(os.path.join(ROOT, ec.PLAN)))
    stations = {s["station"]: s for s in ec.station_list(plan)}
    assert len(stations) == 8
    assert stations["sw_stairs_15m_az61"]["tilt_deg"] == 0.0
    tilted = [s for s in stations.values() if s["tilt_deg"] == 45.0]
    assert len(tilted) == 4
    assert {s["tilt_dir"] for s in tilted} == {1, -1}
    # T00 is used twice (untilted and 45 deg) -> 7 positions, 8 frames
    assert len({s["azimuth_deg"] for s in stations.values()}) == 7
    assert len({(s["azimuth_deg"], s["tilt_deg"], s["tilt_dir"])
                for s in stations.values()}) == 8


# ------------------------------------------------------------------- anchor

def test_ray_intersection_is_exact_for_a_known_crossing():
    import e07_void_anchor as va

    target = np.array([18.125, 8.125, 19.5])
    o1 = np.zeros(3)
    o2 = np.array([36.775, 19.525, 2.092006])
    r = va.ray_intersection(o1, (target - o1) / np.linalg.norm(target - o1),
                            o2, (target - o2) / np.linalg.norm(target - o2))
    assert np.allclose(r["mid"], target, atol=1e-9)
    assert r["separation_m"] < 1e-9
    # an angular error in one ray shows up as a separation
    u2 = (target - o2) / np.linalg.norm(target - o2)
    u2w = u2 + np.array([0.0, 0.02, 0.0])
    r2 = va.ray_intersection(o1, (target - o1) / np.linalg.norm(target - o1),
                             o2, u2w / np.linalg.norm(u2w))
    assert r2["separation_m"] > 0.1
    assert abs(r2["mid"][2] - target[2]) > 0.05


def test_anchor_frames_describe_the_same_world_void():
    import e07_void_anchor as va

    geos = {s: va.geometry_of(s) for s in va.STATIONS}
    worlds = [g["origin"] + g["box"].centre for g in geos.values()]
    assert np.allclose(worlds[0], va.VOID_COMMITTED, atol=1e-9)
    for w in worlds:
        assert np.allclose(w, worlds[0], atol=1e-9)
    # the committed-frame void is the archived ITM point
    assert np.allclose(va.COMMITTED_ITM + va.VOID_COMMITTED,
                       [217415.125, 721141.125, 148.62], atol=1e-3)
    # the two stations are the anchor pair, with the tilted frame of T00
    t00 = geos["T00_along_t45p"]["station"]
    assert t00.tilt_deg == 45.0 and t00.tilt_dir == 1
    assert geos["sw_stairs_15m_az61"]["station"].tilt_deg == 0.0


def test_anchor_design_depth_formula():
    import e07_void_anchor as va

    # sqrt(2) sigma_t z^2 / b for the anchor's own geometry
    geos = {s: va.geometry_of(s) for s in va.STATIONS}
    a, b = va.STATIONS
    o1 = geos[a]["origin"]
    o2 = geos[b]["origin"]
    baseline = float(np.linalg.norm(o2 - o1))
    z = float(np.linalg.norm(va.VOID_COMMITTED - o1))
    sig = math.sqrt(2.0) * va.SIGMA_T_RAD * z ** 2 / baseline
    # 1-3 m for a 96 deg stereo pair at ~28 m with a ~42 m baseline
    assert 0.5 < sig < 3.0
    assert 40.0 < baseline < 45.0

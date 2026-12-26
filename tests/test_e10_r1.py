#!/usr/bin/env python3
"""E10 review-r1 fixes (spec Amendment B): M1 keyed RNG, M2 report, M3 gate,
M4 per-station digitisation config, M5 window closure, minors."""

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
import e10_closure as cl  # noqa: E402
import e10_pairing as pairing  # noqa: E402
import e10_plan as ep  # noqa: E402
from disk_radius import area_cm2  # noqa: E402
import e10_stage1_report as rep  # noqa: E402

CFG = ep.load_config()
E03 = os.path.join(ROOT, "runs/E03_null60")
S01A = os.path.join(ROOT, "runs/S01_ref/sim/rock.root")
S01B = os.path.join(ROOT, "runs/S01_void_L4.0/sim/rock.root")
DCFG = dg.load_config(os.path.join(ROOT, "configs/digitisation/position3_v1.yaml"))


def _need(p):
    if not os.path.exists(p):
        pytest.skip(f"missing {p}")


# ------------------------------------------------------------------ M1
def _subset(data, keep_ev_mask):
    ev, bars = data["events"], data["bars"]
    ids = np.asarray(ev["event"])
    kept_ids = ids[keep_ev_mask]
    bm = np.isin(np.asarray(bars["event"]), kept_ids)
    return ({k: np.asarray(v)[keep_ev_mask] for k, v in ev.items()},
            {k: np.asarray(v)[bm] for k, v in bars.items()})


def _digi_rows(ev, bars, keyed, sigma=0.0):
    cl_ = dg.digitise(ev, bars, DCFG, seed=12345, keyed=keyed)
    dg.smear_hits(cl_, sigma, seed=12345, event_ids=ev["event"] if keyed else None)
    return np.asarray(ev["event"]), cl_.x


def test_keyed_rng_pairs_events_across_different_row_sets():
    _need(E03 + "/sim/rock.root")
    data = dg.read_sim(E03 + "/sim/rock.root")
    n = len(data["events"]["event"])
    first = np.zeros(n, bool)
    first[:12000] = True
    a_ev, a_bars = _subset(data, first)
    drop = first & (np.arange(n) % 3 != 0)          # a different stored-row set
    b_ev, b_bars = _subset(data, drop)
    for keyed, expect_all in ((True, True), (False, False)):
        ia, xa = _digi_rows(a_ev, a_bars, keyed, 3.5)
        ib, xb = _digi_rows(b_ev, b_bars, keyed, 3.5)
        common, ja, jb = np.intersect1d(ia, ib, return_indices=True)
        same = np.all((xa[ja] == xb[jb]) | (np.isnan(xa[ja]) & np.isnan(xb[jb])), axis=1)
        if expect_all:
            assert same.all()
        else:
            assert same.mean() < 0.9
    assert len(common) > 1000


def test_keyed_default_off_leaves_default_stream_untouched():
    _need(E03 + "/sim/rock.root")
    data = dg.read_sim(E03 + "/sim/rock.root")
    m = np.zeros(len(data["events"]["event"]), bool)
    m[:5000] = True
    ev, bars = _subset(data, m)
    a = dg.digitise(ev, bars, DCFG, seed=1)
    b = dg.digitise(ev, bars, DCFG, seed=1, keyed=False)
    assert np.array_equal(a.x, b.x, equal_nan=True)
    k = dg.digitise(ev, bars, DCFG, seed=1, keyed=True)
    # same physics, different stream: track-finding efficiency agrees
    fa, fk = np.isfinite(a.x).all(axis=1).mean(), np.isfinite(k.x).all(axis=1).mean()
    assert abs(fa - fk) < 0.03 * max(fa, 1e-9) + 0.01


def test_keyed_uniform_is_uniform_and_key_pure():
    u = dg.keyed_uniform(5, 2, np.arange(200000), 3)
    assert 0 < u.min() and u.max() < 1
    assert abs(u.mean() - 0.5) < 0.003 and abs(u.std() - math.sqrt(1 / 12)) < 0.003
    assert np.array_equal(u[:10], dg.keyed_uniform(5, 2, np.arange(10), 3))
    assert not np.array_equal(u[:10], dg.keyed_uniform(5, 3, np.arange(10), 3))


def test_s01_pair_digitised_identity_before_after():
    _need(S01A)
    _need(S01B)
    before = pairing.pairing_identity(S01A, S01B, DCFG, keyed=False, sigma_add_mm=3.5)
    after = pairing.pairing_identity(S01A, S01B, DCFG, keyed=True, sigma_add_mm=3.5)
    print("pairing identity (sim-identical events, digitised identical): "
          f"before {before['frac_digitised_identical']:.4f}, "
          f"after {after['frac_digitised_identical']:.4f}")
    assert before["n_sim_identical"] > 5000
    assert before["frac_digitised_identical"] < 0.01
    assert after["frac_digitised_identical"] == 1.0


# ------------------------------------------------------------------ M3
def _gate(tmp_path, files):
    for name, text in files.items():
        (tmp_path / name).write_text(text)
    return subprocess.run(["bash", "scripts/run_e10.sh", "--check-gate"], cwd=ROOT,
                          capture_output=True, text=True,
                          env={**os.environ, "E10_REVIEW_DIR": str(tmp_path)})


def test_gate_requires_approve_in_latest_review(tmp_path):
    assert _gate(tmp_path, {}).returncode != 0                              # none
    r = _gate(tmp_path, {"E10_r1.md": "VERDICT: CHANGES_REQUIRED\n"})
    assert r.returncode != 0 and "no '^VERDICT: APPROVE'" in r.stderr
    assert _gate(tmp_path, {"E10_r1.md": "x\nVERDICT: APPROVE\n"}).returncode == 0
    # the latest review (r2, numeric sort r10 > r2) decides
    r = _gate(tmp_path, {"E10_r2.md": "VERDICT: CHANGES_REQUIRED\n"})
    assert r.returncode != 0 and "E10_r2.md" in r.stderr
    assert _gate(tmp_path, {"E10_r10.md": "VERDICT: APPROVE\n"}).returncode == 0
    # an approval that is only mentioned mid-line does not count
    assert _gate(tmp_path, {"E10_r11.md": "was VERDICT: APPROVE earlier\n"}).returncode != 0


def test_launch_refused_when_review_does_not_approve(tmp_path):
    (tmp_path / "E10_r1.md").write_text("VERDICT: CHANGES_REQUIRED\n")
    r = subprocess.run(["bash", "scripts/run_e10.sh", "--launch", "stage1"], cwd=ROOT,
                       capture_output=True, text=True,
                       env={**os.environ, "E10_ALLOW_LAUNCH": "1",
                            "E10_REVIEW_DIR": str(tmp_path)})
    assert r.returncode == 2 and "VERDICT: APPROVE" in r.stderr


# ------------------------------------------------------------------ M4
@pytest.mark.parametrize("sid", list(CFG["stations"]))
def test_per_station_digitisation_config(sid, tmp_path):
    out = tmp_path / "digi_cfg.yaml"
    info = ep.write_digi_cfg(CFG["stations"][sid], str(out))
    kv = ep.read_cfg_kv(CFG["stations"][sid])
    import yaml
    g = yaml.safe_load(open(out))["geometry"]
    assert g["det_azimuth_y_deg"] == float(kv["det_azimuth_y_deg"])
    assert g["det_tilt_deg"] == float(kv.get("det_tilt_deg", 0))
    assert g["det_tilt_dir"] == (1 if float(kv.get("det_tilt_dir", 1)) >= 0 else -1)
    assert os.path.exists(os.path.join(ROOT, info["bars"]))
    # digitise_reco really uses it: the summary records the azimuth in force
    _need(E03 + "/sim/rock.root")
    r = subprocess.run(
        [sys.executable, "tools/analysis/digitise_reco.py", "runs/E03_null60/sim/rock.root",
         "--config", str(out), "--keyed-rng", "-o", str(tmp_path / "d")],
        cwd=ROOT, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-500:]
    s = json.load(open(tmp_path / "d/digitisation_summary.json"))
    assert s["inputs"]["det_azimuth_y_deg"] == float(kv["det_azimuth_y_deg"])
    assert s["inputs"]["keyed_rng"] is True


def test_stations_have_distinct_azimuths():
    az = {sid: ep.read_cfg_kv(c)["det_azimuth_y_deg"] for sid, c in CFG["stations"].items()}
    assert len(set(az.values())) == 3


# ------------------------------------------------------------------ M5
def test_window_masks_and_phi_mod_360():
    win = {"theta_min_deg": 4.4, "theta_max_deg": 37.2, "phi_min_deg": 358.7,
           "phi_max_deg": 468.9}
    th = np.array([20.0, 20.0, 20.0, 20.0, 3.0, 38.0])
    ph = np.array([100.0, 359.0, 10.0, 200.0, 50.0, 50.0])      # 100 = 460 mod 360
    inside = cl.in_box(th, ph, win)
    assert list(inside) == [True, True, True, False, False, False]
    ins = cl.in_box(th, ph, win, 1.5)
    # phi 359 is 0.3 deg from the edge at theta 20: out when inset; 10 stays in
    assert list(ins[:3]) == [True, False, True]
    assert ins.sum() <= inside.sum()
    # inset region is a subset of the hard mask; theta inset exactly 1.5 deg
    assert cl.in_box(5.0, 50.0, {**win, "phi_min_deg": 0, "phi_max_deg": 360}, 1.5) == False  # noqa: E712
    assert cl.in_box(6.0, 50.0, {**win, "phi_min_deg": 0, "phi_max_deg": 360}, 1.5)


def test_closure_on_e03_null60_restricted_to_the_sw_stairs_box():
    _need(E03 + "/digi/tracks.npz")
    g = ep.station_geometry(CFG, "sw_stairs_15m_az61")
    win = g["window_world"]
    res = cl.closure(E03 + "/digi/tracks.npz", "sw_stairs_15m_az61", win, CFG)
    print({k: res[k] for k in ("k", "chi2_per_dof_at_k", "p_value_at_k", "n_bins")})
    assert res["n_bins"] >= 30 and res["n_meas"] > 200
    assert 0.90 <= res["k"] <= 1.05
    assert res["p_value_at_k"] >= 0.01
    assert res["gate_b"] == {"k_in_0.90_1.05": True, "p_ge_0.01": True}
    assert len(res["dipole"]["z"]) == 4
    # restricting really removed tracks outside the box
    assert 0 < res["n_tracks_in_box"] < 3_000_000 * 0.01
    # templates and closure share the hard mask; inset is a strict subset
    from surrogate.geometry import Station
    st = Station(origin=(0, 0, 0), azimuth_deg=61.0, tilt_deg=0.0, tilt_dir=1,
                 bin_deg=3.0, tan_max=1.5, name="x")
    hard, inset = cl.window_masks(st, win)
    assert inset.sum() < hard.sum() and not (inset & ~hard).any()


def test_closure_detects_a_wrong_normalisation():
    _need(E03 + "/digi/tracks.npz")
    g = ep.station_geometry(CFG, "sw_stairs_15m_az61")
    res = cl.closure(E03 + "/digi/tracks.npz", "sw_stairs_15m_az61",
                     g["window_world"], CFG, exposure_s=7643.3 / 0.63)
    assert res["k"] < 0.70 and not res["gate_b"]["k_in_0.90_1.05"]


# ------------------------------------------------------------------ M2
def test_stage1_report_gate_and_needed_n():
    assert rep.gate_c(1.1, 0.30)["verdict"] == "INCONCLUSIVE"
    assert rep.gate_c(1.1, 0.15)["verdict"] == "PASS"
    assert rep.gate_c(0.4, 0.15)["verdict"] == "FAIL"
    # tolerance combines 2 sigma_stat, the S01 sigma and the 10 % scale
    assert abs(rep.gate_c(1.1, 0.15)["tolerance"]
               - 2 * math.sqrt(0.15 ** 2 + 0.062 ** 2 + 0.1107 ** 2)) < 1e-9
    d = ep.load_design(CFG)
    cnt = {v["station"]: v["counts"] for v in d["views"]}
    s2 = CFG["stage2"]
    import copy
    cfg_fb = copy.deepcopy(CFG)
    cfg_fb["stage2"]["sizing_artifact"] = "does/not/exist.json"   # surrogate fallback
    plan = ep.build_plan(cfg_fb, "stage2")
    phi = {s: g["phi_window_cm2_s_planned"] for s, g in plan["geometry"].items()}
    a = area_cm2(2.0)
    # if the measured gain were exactly 1 the report reproduces the planner N
    sw = cnt["sw_stairs_15m_az61"]["L4"]
    t_sim = 1e6 / (phi["sw_stairs_15m_az61"] * a)
    sigma = 1 / math.sqrt(sw * t_sim / s2["surrogate_exposure_s"])
    r = rep.stage1_report(1.1, sigma, 400, 40, sw, 1_000_000,
                          phi["sw_stairs_15m_az61"], a, s2["surrogate_exposure_s"],
                          cnt, phi, s2["sigma_a_target"], s2["sizes_by_station"], 1.0)
    assert abs(r["paired_gain_g"] - 1.0) < 1e-9
    for run in plan["runs"]:
        if run["kind"] != "null":
            assert r["n_events_needed"][run["station"]][run["kind"]] == run["n_events"]
    assert r["flips_per_excess_track"] == 10.0
    assert set(r["n_events_needed"]["T10_along_t45m"]) == {"L3", "L4"}


# ---------------------------------------------------------------- minors
def test_sigma_add_in_quadrature_and_cli(tmp_path):
    assert abs(dg.sigma_add_mm(4.0, 2.0) - math.sqrt(12.0)) < 1e-12
    with pytest.raises(ValueError):
        dg.sigma_add_mm(1.0, 2.0)
    _need(E03 + "/sim/rock.root")
    r = subprocess.run(
        [sys.executable, "tools/analysis/digitise_reco.py", "runs/E03_null60/sim/rock.root",
         "--keyed-rng", "--sigma-hit-total-mm", "4", "--sigma-intr-mm", "2",
         "-o", str(tmp_path)], cwd=ROOT, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-400:]
    i = json.load(open(tmp_path / "digitisation_summary.json"))["inputs"]
    assert abs(i["sigma_hit_mm"] - math.sqrt(12.0)) < 1e-9
    assert i["sigma_hit_total_mm"] == 4.0


def test_defaults_threads_and_stage2_seeds_distinct():
    assert CFG["generator"]["threads"] == 32
    p1 = ep.build_plan(CFG, "stage1", threads=32)
    p2 = ep.build_plan(CFG, "stage2", threads=32)
    s1 = {tuple(r["seeds"]) for r in p1["runs"]}
    s2 = {tuple(r["seeds"]) for r in p2["runs"]}
    assert not (s1 & s2)
    assert p1["threads"] == 32


def test_stage2_sized_from_measured_artifact_and_threads():
    art = json.load(open(os.path.join(ROOT, CFG["stage2"]["sizing_artifact"])))
    need = art["n_events_needed_all_sizes"]
    plan = ep.build_plan(CFG, "stage2", threads=32)
    assert plan["sizing_artifact"] == CFG["stage2"]["sizing_artifact"]
    for sid in CFG["stage2_order"]:
        rs = [r for r in plan["runs"] if r["station"] == sid]
        null = [r for r in rs if r["kind"] == "null"]
        assert len(null) == 1
        voids = [r for r in rs if r["kind"] != "null"]
        assert null[0]["n_events"] == max(r["n_events"] for r in voids)
        assert all(r["n_events"] <= null[0]["n_events"] for r in voids)
        assert len({tuple(r["seeds"]) for r in rs}) == 1      # paired prefixes
        for r in voids:
            assert r["n_events"] == need[sid][r["kind"]]
    assert abs(plan["reference_cost"]["ms_per_event_at_ref_threads"] - art["ms_per_event"]) < 1e-9
    # 188.5 h at 32 thread-equivalents (spec Amendment D)
    assert abs(plan["totals"]["wall_h"] - 188.5) < 0.5
    assert {r["n_events"] for r in plan["runs"] if r["station"] == "T10_along_t45m"
            and r["kind"] == "null"} == {need["T10_along_t45m"]["L3"]}


def test_missing_artifact_falls_back_with_warning(capsys):
    import copy
    cfg = copy.deepcopy(CFG)
    cfg["stage2"]["sizing_artifact"] = "nope.json"
    plan = ep.build_plan(cfg, "stage2", threads=32)
    assert plan["sizing_artifact"] is None
    assert "WARNING" in capsys.readouterr().err


def test_resolve_threads(monkeypatch):
    monkeypatch.delenv("E10_THREADS", raising=False)
    assert ep.resolve_threads(CFG, load1=12, ncpu=64) == 48
    assert ep.resolve_threads(CFG, load1=20, ncpu=64) == 32
    assert ep.resolve_threads(CFG, requested=16, load1=0, ncpu=64) == 16
    monkeypatch.setenv("E10_THREADS", "40")
    assert ep.resolve_threads(CFG, load1=60, ncpu=64) == 40

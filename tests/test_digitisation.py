"""Focused tests for the E01 digitiser / reconstruction.

Covered (review r1 issues 1, 2, 4):
* the measured position formula and its inverse, in both branch modes;
* charge sharing from the PHYSICAL bars crossed (primary = larger path,
  r = path fraction, delta-ray light stays in its own bar, primary-cluster
  choice rule) and agreement of the vectorised `digitise` with the scalar
  `cluster_from_bars` reference;
* the single-bar fallback at the bar apex;
* `track.require_layers` as a real selection gate (4-of-4, 3-of-4 counting,
  and the flagged bias-carrying slope0 fallback);
* `tracks.npz` truth columns and the event join.
"""

import copy
import math
import os

import numpy as np
import pytest

import digitisation as dg
import digitise_reco

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CFG_PATH = os.path.join(ROOT, "configs", "digitisation", "position3_v1.yaml")
ASIC_OF_LAYER = [3, 0, 2, 1]          # terrain.cfg det_asic_to_layer = 1 3 2 0


@pytest.fixture(scope="module")
def cfg():
    return dg.load_config(CFG_PATH)


@pytest.fixture()
def quiet(cfg):
    """Config with no noise, no spurious flags, full efficiency."""
    c = copy.deepcopy(cfg)
    c["noise"]["sigma_adc_by_asic"] = {0: 0.0, 1: 0.0, 2: 0.0, 3: 0.0}
    c["noise"]["spurious_per_layer_per_event"] = [0.0, 0.0, 0.0, 0.0]
    c["efficiency"]["per_layer"] = [1.0, 1.0, 1.0, 1.0]
    return c


# ------------------------------------------------------- position formula


def test_position_formula_matches_fit(cfg):
    p = cfg["position"]
    assert cfg["position"]["pitch_phase"] == "same_cell"
    assert cfg["position"]["branch_mode"] == "as_fitted"
    for bar in (0, 5, 22):
        for r in np.linspace(0.15, 0.85, 15):
            xl = dg.position_from_sharing(bar, 1.0 - r, r, "left", cfg)
            assert xl == pytest.approx(
                p["pitch_cm"] * bar + p["left_intercept_cm"] + p["left_slope_cm"] * r,
                abs=1e-12)
            xr = dg.position_from_sharing(bar, 1.0 - r, r, "right", cfg)
            assert xr == pytest.approx(
                p["pitch_cm"] * bar + p["right_offset_cm"] + p["right_slope_cm"] * r,
                abs=1e-12)
            # single-bar fallback sits at the apex of that bar
            xs = dg.position_from_sharing(bar, 1.0, 0.0, "none", cfg)
            assert xs == pytest.approx(p["pitch_cm"] * (bar + 1.0), abs=1e-12)


def test_position_formula_roundtrip(cfg):
    for bar in (0, 5, 22):
        for r in np.linspace(0.15, 0.85, 15):
            for side in ("left", "right"):
                x = dg.position_from_sharing(bar, 1.0 - r, r, side, cfg)
                assert dg.sharing_from_position(bar, x, side, cfg) == pytest.approx(
                    r, abs=1e-12)
    xl = dg.position_from_sharing(3, 0.5, 0.5, "left", cfg)
    xr = dg.position_from_sharing(3, 0.5, 0.5, "right", cfg)
    assert xr - xl == pytest.approx(cfg["position"]["pitch_cm"], abs=2e-6)


def test_physical_pair_position_phase(cfg):
    """as_fitted steps by +-0.8 cm; continuous closes onto the crossing."""
    pitch = cfg["position"]["pitch_cm"]
    c_as = copy.deepcopy(cfg)
    c_as["position"]["branch_mode"] = "as_fitted"
    c_cont = copy.deepcopy(cfg)
    c_cont["position"]["branch_mode"] = "continuous"
    for m in (3, 10):
        for u in np.linspace(1.6 * m + 0.1, 1.6 * m + 1.5, 8):
            bar_lo, bar_hi = m - 1, m
            p_hi = (u - 1.6 * m) / 1.6
            p_lo = 1.0 - p_hi
            x_cont = dg.position_from_pair(bar_hi, p_hi, bar_lo, p_lo, c_cont)[3]
            assert x_cont == pytest.approx(u, abs=0.01)      # 0.3 % slope mismatch
            x_as = dg.position_from_pair(bar_hi, p_hi, bar_lo, p_lo, c_as)[3]
            # measured formula: the branch step puts the reco +-0.8 cm off
            assert abs(abs(x_as - u) - 0.8) < 0.01


# ------------------------------------------------- sharing from physical bars


def make_bars(per_layer, event=0.0):
    """{layer: [(bar, path_cm), ...]} -> (events, bars) for one event.

    edep = path * edep_per_cm_MIP, so the charge is exactly adc_per_cm*path.
    """
    rows = {"event": [], "layer": [], "asic": [], "bar": [], "edep_MeV": [],
            "pathlen_cm": [], "lx_m": [], "ly_m": [], "lz_m": []}
    for layer, items in per_layer.items():
        for bar, path in items:
            rows["event"].append(event)
            rows["layer"].append(layer)
            rows["asic"].append(ASIC_OF_LAYER[layer])
            rows["bar"].append(bar)
            rows["edep_MeV"].append(path * 2.043)
            rows["pathlen_cm"].append(path)
            rows["lx_m"].append(0.0)
            rows["ly_m"].append(0.0)
            rows["lz_m"].append(0.0)
    events = {
        "event": np.array([event]),
        "theta_true_deg": np.zeros(1),
        "phi_true_deg": np.zeros(1),
    }
    return events, {k: np.array(v, dtype=float) for k, v in rows.items()}


def test_sharing_from_physical_bars(quiet, cfg):
    """Primary is the larger-path bar and r is the physical path fraction."""
    m = 6
    u = 1.6 * m + 1.0                      # upper half -> higher bar dominates
    p_hi = (u - 1.6 * m) / 1.6             # path fraction in bar m
    p_lo = 1.0 - p_hi
    events, bars = make_bars({0: [(m - 1, 1.7 * p_lo), (m, 1.7 * p_hi)]})
    cl = dg.digitise(events, bars, quiet, seed=1)
    rec = cl.cluster_table
    assert len(rec["bar"]) == 1
    assert rec["bar"][0] == m                      # larger path
    assert rec["partner"][0] == m - 1
    assert rec["side"][0] == "left"
    assert rec["q_prim"][0] == pytest.approx(
        quiet["charge"]["adc_per_cm"] * 1.7 * p_hi, rel=1e-12)
    assert rec["sharing_r"][0] == pytest.approx(1.0 - p_hi, rel=1e-12)
    # total light = adc_per_cm * (physical path in the layer), no loss
    assert rec["q_tot"][0] == pytest.approx(
        quiet["charge"]["adc_per_cm"] * 1.7, rel=1e-12)
    cell, side, r, x = dg.position_from_pair(
        m, 1.7 * p_hi, m - 1, 1.7 * p_lo, quiet)
    assert rec["cell"][0] == cell and rec["side"][0] == side
    assert rec["x_cm"][0] == pytest.approx(x, abs=1e-12)
    # and the lower half flips the primary to the lower bar
    u2 = 1.6 * m + 0.2
    q_hi = u2 / 1.6 - m
    events, bars = make_bars({0: [(m - 1, 1.7 * (1 - q_hi)), (m, 1.7 * q_hi)]})
    cl = dg.digitise(events, bars, quiet, seed=1)
    rec = cl.cluster_table
    assert rec["bar"][0] == m - 1
    assert rec["partner"][0] == m
    assert rec["side"][0] == "right"


def test_single_bar_fallback_at_apex(quiet, cfg):
    """A single-bar layer hit sits at the measured 1.6*(bar+1) = bar apex."""
    events, bars = make_bars({0: [(7, 1.7)]})
    cl = dg.digitise(events, bars, quiet, seed=1)
    rec = cl.cluster_table
    assert rec["partner"][0] == -1
    assert rec["side"][0] == "none"
    assert rec["x_cm"][0] == pytest.approx(1.6 * (7 + 1), abs=1e-12)
    # the apex of bar b is its centre, 1.6*(b+1) = 1.6*b + 0.8 from the cell edge
    assert rec["x_cm"][0] == pytest.approx(1.6 * 7 + 1.6, abs=1e-12)


def test_delta_ray_keeps_own_bar(quiet):
    """Delta-ray light stays on its own channel and does not move the position."""
    m = 6
    u = 1.6 * m + 1.2
    p_hi = (u - 1.6 * m) / 1.6
    # muon pair + a delta ray 3 bars away and one adjacent with less light
    events, bars = make_bars({0: [(m - 1, 1.7 * (1 - p_hi)), (m, 1.7 * p_hi),
                                  (m + 1, 0.05), (m + 4, 0.10)]})
    cl = dg.digitise(events, bars, quiet, seed=1)
    rec = cl.cluster_table
    assert len(rec["bar"]) == 1
    # the adjacent delta ray does not replace the physical partner
    assert rec["bar"][0] == m and rec["partner"][0] == m - 1
    # the delta-ray bar has its own channel and its charge is NOT in q_tot
    assert cl.mult[0, 0] == 4
    assert cl.n_clusters[0, 0] == 2
    assert rec["q_tot"][0] == pytest.approx(6545.0 * 1.7, rel=1e-12)
    assert rec["q_cluster"][0] == pytest.approx(6545.0 * (1.7 + 0.05), rel=1e-12)
    # position from the pair only, not from the delta ray
    _, _, _, x = dg.position_from_pair(m, 1.7 * p_hi, m - 1, 1.7 * (1 - p_hi),
                                       quiet)
    assert rec["x_cm"][0] == pytest.approx(x, abs=1e-9)


def test_primary_cluster_is_largest_charge(quiet):
    """Two non-adjacent clusters: the larger total charge wins (documented rule)."""
    events, bars = make_bars({0: [(3, 1.6), (12, 0.2), (13, 0.2)]})
    cl = dg.digitise(events, bars, quiet, seed=1)
    rec = cl.cluster_table
    assert rec["bar"][0] == 3
    assert rec["n_clusters"][0] == 2
    assert rec["n_hits"][0] == 1
    # a cluster with two bars but less total light loses to a single strong bar
    events, bars = make_bars({0: [(3, 1.6), (12, 0.2), (11, 0.2)]})
    cl = dg.digitise(events, bars, quiet, seed=1)
    assert cl.cluster_table["bar"][0] == 3


def test_vectorised_digitise_matches_scalar_reference(quiet, cfg):
    """`digitise` and `cluster_from_bars` apply the same clustering rules."""
    rng = np.random.default_rng(3)
    per_layer = {}
    for layer in range(4):
        used = {}
        for _ in range(int(rng.integers(1, 5))):
            used[int(rng.integers(0, 23))] = float(rng.uniform(0.02, 1.2))
        per_layer[layer] = sorted(used.items())
    events, bars = make_bars(per_layer)
    cl = dg.digitise(events, bars, quiet, seed=1)
    # scalar reference on the same channels above threshold (all of them)
    d = dg.digi_config(quiet)
    for layer in range(4):
        charges = np.array([1.7 + 0.0 for _ in per_layer[layer]])
        charges = np.array([p for _, p in per_layer[layer]]) * d.adc_per_cm
        bars_idx = np.array([b for b, _ in per_layer[layer]])
        ref = dg.cluster_from_bars(bars_idx, charges, quiet,
                                   d.layer_z_cm[layer])
        i = np.flatnonzero(cl.cluster_table["layer"] == layer)[0]
        assert cl.cluster_table["side"][i] == ref["side"]
        assert int(cl.cluster_table["bar"][i]) == int(ref["bar"])
        assert int(cl.cluster_table["n_clusters"][i]) == int(ref["n_clusters"])
        for key in ("q_tot", "q_cluster", "n_hits"):
            assert cl.cluster_table[key][i] == pytest.approx(
                ref[key], rel=1e-12, abs=1e-12)
        assert cl.cluster_table["x_cm"][i] == pytest.approx(ref["x_cm"], abs=1e-12)
        assert cl.cluster_table["z_cm"][i] == pytest.approx(ref["z_cm"], abs=1e-12)


def test_q_tot_vertical_is_partition_of_path(quiet):
    """Q_tot over all layers equals adc_per_cm * total path (no loss)."""
    per_layer = {i: [(5, 0.9), (6, 0.8)] for i in range(4)}
    events, bars = make_bars(per_layer)
    cl = dg.digitise(events, bars, quiet, seed=1)
    assert np.allclose(cl.q_tot, 6545.0 * 1.7, rtol=1e-12)


# -------------------------------------------------------------- track fit


def _clusters_from_slopes(sx, sy, cfg):
    z = cfg["geometry"]["layer_z_cm"]
    return {
        0: {"x_cm": 5.0},
        2: {"x_cm": 5.0 + sx * (z[2] - z[0])},
        1: {"x_cm": 2.0},
        3: {"x_cm": 2.0 + sy * (z[3] - z[1])},
    }


def test_track_fit_exact_angles(cfg):
    sx, sy = 0.3, -0.2
    t = dg.fit_track(_clusters_from_slopes(sx, sy, cfg), cfg)
    assert t is not None
    assert t["sx"] == pytest.approx(sx, abs=1e-12)
    assert t["sy"] == pytest.approx(sy, abs=1e-12)
    assert t["theta_deg"] == pytest.approx(
        math.degrees(math.atan(math.hypot(sx, sy))), abs=1e-10)
    assert t["fallback_axis"] == ""


def test_track_fit_roundtrip_through_site_frame(cfg):
    a = math.radians(cfg["geometry"]["det_azimuth_y_deg"])
    theta, az = math.radians(30.0), math.radians(20.0)
    v_world = np.array([math.sin(theta) * math.sin(az),
                        math.sin(theta) * math.cos(az),
                        math.cos(theta)])
    v_det = np.array([math.cos(a) * v_world[0] - math.sin(a) * v_world[1],
                      math.sin(a) * v_world[0] + math.cos(a) * v_world[1],
                      v_world[2]])
    sx, sy = v_det[0] / v_det[2], v_det[1] / v_det[2]
    t = dg.fit_track(_clusters_from_slopes(sx, sy, cfg), cfg)
    assert t["theta_deg"] == pytest.approx(30.0, abs=1e-9)
    assert t["phi_deg"] == pytest.approx(20.0, abs=1e-9)


def test_track_fit_needs_both_projections(cfg):
    assert dg.fit_track({0: {"x_cm": 0.0}, 2: {"x_cm": 1.0}}, cfg) is None
    assert dg.fit_track({0: {"x_cm": 0.0}, 1: {"x_cm": 0.0},
                         2: {"x_cm": 1.0}}, cfg) is None


def test_site_frame_rotation_azimuth_61(cfg):
    az = cfg["geometry"]["det_azimuth_y_deg"]
    assert az == pytest.approx(61.0)
    theta, phi = dg.site_angles(0.0, 1.0, az)
    assert theta == pytest.approx(45.0, abs=1e-12)
    assert phi == pytest.approx(61.0, abs=1e-12)
    theta, phi = dg.site_angles(1.0, 0.0, az)
    assert phi == pytest.approx(151.0, abs=1e-12)


# ------------------------------------------------ require_layers (issue 4)


def _four_layer_run(cfg, drop_layer=None):
    """A perfectly straight track through (up to) the four layer planes."""
    z = cfg["geometry"]["layer_z_cm"]
    sx, sy = 0.25, -0.15
    per_layer = {}
    for layer in range(4):
        x_layer = sx * z[layer]
        y_layer = sy * z[layer]
        u = (x_layer if layer % 2 == 0 else y_layer) + cfg["geometry"]["bar_origin_cm"]
        m = int(np.floor(u / 1.6))
        m = min(max(m, 1), 21)
        phi = u / 1.6 - m
        if drop_layer == layer:
            continue
        per_layer[layer] = [(m - 1, 1.7 * phi), (m, 1.7 * (1 - phi))]
    return make_bars(per_layer)


def test_require_layers_4of4(quiet, cfg):
    events, bars = _four_layer_run(cfg)
    cl = dg.digitise(events, bars, quiet, seed=1)
    assert int(np.isfinite(cl.x).sum(axis=1)[0]) == 4
    tr = dg.reconstruct(cl, cfg)
    assert bool(tr.has_track[0])
    assert tr.fallback_axis[0] == ""
    # dropping one layer: no 4-of-4 track
    events, bars = _four_layer_run(cfg, drop_layer=1)
    cl = dg.digitise(events, bars, quiet, seed=1)
    assert int(np.isfinite(cl.x).sum(axis=1)[0]) == 3
    tr = dg.reconstruct(cl, cfg)
    assert not bool(tr.has_track[0])


def test_require_layers_3of4_is_counted_not_fitted(quiet, cfg):
    """A 3-of-4 track is impossible in the X,Y,X,Y layout: it is counted."""
    c = copy.deepcopy(cfg)
    c["track"]["require_layers"] = 3
    q = copy.deepcopy(quiet)
    q["efficiency"]["per_layer"] = [1.0, 0.0, 1.0, 1.0]   # layer 1 lost
    events, bars = _four_layer_run(cfg)
    cl = dg.digitise(events, bars, q, seed=1)
    tr = dg.reconstruct(cl, c)
    # 3-of-4 is selected but cannot be fitted in the X,Y,X,Y layout
    assert not bool(tr.has_track[0])
    s = dg.summarise(events, bars, cl, tr, c)
    assert s["n_events_3of4_digitised"] == 1
    assert s["n_3of4_not_fittable"] == 1


def test_single_point_fallback_is_flagged(quiet, cfg):
    c = copy.deepcopy(cfg)
    c["track"]["require_layers"] = 3
    c["track"]["single_point_fallback"] = "slope0"
    q = copy.deepcopy(quiet)
    q["efficiency"]["per_layer"] = [1.0, 1.0, 1.0, 0.0]   # layer 3 (Y) lost
    events, bars = _four_layer_run(cfg)
    cl = dg.digitise(events, bars, q, seed=1)
    tr = dg.reconstruct(cl, c)
    assert bool(tr.has_track[0])
    assert tr.fallback_axis[0] in ("X", "Y")
    # the fallback axis has zero slope by construction
    if tr.fallback_axis[0] == "Y":
        assert tr.sy[0] == 0.0
    else:
        assert tr.sx[0] == 0.0


def test_tracks_npz_truth_columns(tmp_path, quiet, cfg):
    """End-to-end: tracks.npz keeps the truth columns and the event join."""
    per_layer = {0: [(10, 0.9), (11, 0.8)], 1: [(5, 0.9), (6, 0.8)],
                 2: [(14, 0.9), (15, 0.8)], 3: [(7, 0.9), (8, 0.8)]}
    data = _with_truth(make_bars(per_layer), cfg)
    cl = dg.digitise(data["events"], data["bars"], quiet, seed=1)
    tr = dg.reconstruct(cl, quiet)
    summary = dg.summarise(data["events"], data["bars"], cl, tr, quiet)
    summary["inputs"] = {"sim": "synthetic", "config": "synthetic",
                         "branch_mode": "as_fitted", "phase_offset_cm": 0.0,
                         "seed": 1}
    summary["exposure_s"] = 10.0
    summary["events_generated"] = 1
    summary["flux_integral_cm2_s"] = 0.01
    summary["disk_area_cm2"] = 1000.0
    path = tmp_path / "tracks.npz"
    digitise_reco.write_tracks(str(path), data, cl, tr, summary, quiet)
    with np.load(path) as d:
        assert "event" in d.files and "theta_true_deg" in d.files
        assert "rock_before_m" in d.files and "has_track" in d.files
        assert "x_reco_L0" in d.files and "signal_all" in d.files
        assert "light_all" in d.files and "mip_all" in d.files
        import json
        meta = json.loads(str(d["meta"][0]))
        assert meta["exposure_s"] == 10.0


def _with_truth(event_bars, cfg):
    """Add the truth columns the events ntuple has (mutates the events dict)."""
    events, bars = event_bars
    n = len(events["event"])
    z = cfg["geometry"]["layer_z_cm"]
    sx, sy = 0.25, -0.15
    theta = math.degrees(math.atan(math.hypot(sx, sy)))
    a = math.radians(cfg["geometry"]["det_azimuth_y_deg"])
    phi = math.degrees(math.atan2(math.cos(a) * sx + math.sin(a) * sy,
                                 -math.sin(a) * sx + math.cos(a) * sy)) % 360.0
    events.update({
        "theta_true_deg": np.full(n, theta),
        "phi_true_deg": np.full(n, phi),
        "theta0_deg": np.full(n, theta),
        "phi0_deg": np.full(n, phi),
        "E0_GeV": np.full(n, 10.0),
        "Ekin_entry_GeV": np.full(n, 9.9),
        "lx_entry_m": np.zeros(n), "ly_entry_m": np.zeros(n),
        "lz_entry_m": np.zeros(n),
        "rock_before_m": np.full(n, 28.0),
        "tunnel_before_m": np.full(n, 1.5),
        "opacity_before_mwe": np.full(n, 64.4),
        "pdg": np.full(n, 13.0),
    })
    return {"events": events, "bars": bars}


# --------------------------------------------------- threshold and clipping


def test_threshold_drops_empty_bar(quiet):
    events, bars = make_bars({})
    cl = dg.digitise(events, bars, quiet, seed=1)
    assert not np.isfinite(cl.x).any()
    assert cl.mult[0, 0] == 0


def test_full_scale_clip(quiet):
    events, bars = make_bars({0: [(5, 1e4)]})
    cl = dg.digitise(events, bars, quiet, seed=1)
    assert cl.cluster_table["q_prim"][0] == pytest.approx(
        quiet["charge"]["full_scale_adc"], abs=1e-9)


def test_spurious_flags_in_uncrossed_layers(cfg):
    """Noise flags are drawn in every layer, including layers not crossed."""
    c = copy.deepcopy(cfg)
    c["noise"]["sigma_adc_by_asic"] = {0: 0.0, 1: 0.0, 2: 0.0, 3: 0.0}
    c["noise"]["spurious_per_layer_per_event"] = [0.0, 25.0, 0.0, 0.0]
    events, bars = make_bars({0: [(5, 1.7)]})
    cl = dg.digitise(events, bars, c, seed=1)
    assert cl.mult[0, 1] > 0.0
    assert np.isfinite(cl.x[0, 1])
    assert cl.n_phys[0, 1] == 0 and not bool(cl.has_signal[0, 1])


# ------------------------------------- r2 issue 3: primary-crossed signal, MIP


def test_signal_requires_primary_crossed_bar(quiet):
    """A delta-ray-only bar gives physical light but not `signal`."""
    events, bars = make_bars({0: [(5, 1.7)]})
    # add a delta-ray-only bar in layer 1: edep > 0, but no primary path
    for k, v in (("event", 0.0), ("layer", 1.0), ("asic", float(ASIC_OF_LAYER[1])),
                 ("bar", 7.0), ("edep_MeV", 0.4), ("pathlen_cm", 0.0),
                 ("lx_m", 0.0), ("ly_m", 0.0), ("lz_m", 0.0)):
        bars[k] = np.append(bars[k], v)
    cl = dg.digitise(events, bars, quiet, seed=1)
    assert cl.n_phys[0, 1] > 0
    assert bool(cl.has_light[0, 1]) is True          # physical light present
    assert bool(cl.has_signal[0, 1]) is False        # but not primary-crossed
    assert bool(cl.has_signal[0, 0]) is True


def test_mip_cut_is_reco_implementable(quiet, cfg):
    """MIP band + r <= 0.5: passes a normal crossing, rejects a weak cluster."""
    per_layer = {0: [(10, 1.6), (11, 0.7)], 1: [(5, 1.6), (6, 0.7)],
                 2: [(14, 1.6), (15, 0.7)], 3: [(7, 1.6), (8, 0.7)]}
    data = _with_truth(make_bars(per_layer), cfg)
    cl = dg.digitise(data["events"], data["bars"], quiet, seed=1)
    tr = dg.reconstruct(cl, quiet)
    assert tr.has_track[0]
    assert bool(dg.mip_cut_mask(cl, tr, cfg)[0]) is True
    assert cl.q_tot[0].min() > cfg["cuts"]["mip_min_adc"]
    # a 0.2 cm path gives ~1.3 kADC, below the 2 kADC MIP floor
    weak = {0: [(10, 1.6), (11, 0.7)], 1: [(5, 1.6), (6, 0.7)],
            2: [(14, 1.6), (15, 0.7)], 3: [(7, 0.2)]}
    data = _with_truth(make_bars(weak), cfg)
    cl2 = dg.digitise(data["events"], data["bars"], quiet, seed=1)
    tr2 = dg.reconstruct(cl2, quiet)
    assert tr2.has_track[0]
    assert bool(dg.mip_cut_mask(cl2, tr2, cfg)[0]) is False
    s = dg.summarise(data["events"], data["bars"], cl2, tr2, quiet)
    assert s["mip_cut"]["n_tracks"] == 0


# ---------------------------- r2 issue 2: common-bin weighted tunnel ratio


def test_weighted_integral_ratio_uses_common_bins():
    import e01_maps as em
    # 2x2 bins; expectation is 1.05 everywhere except one off-bin
    rate_on = np.array([[2.0, 0.0], [1.0, 1.0]])
    rate_off = np.array([[1.0, 0.5], [1.0, 0.0]])
    exp = np.array([[1.1, 1.1], [0.9, 1.1]])
    n_on = np.array([[20, 0], [10, 10]])
    n_off = np.array([[15, 10], [12, 0]])
    r = em.weighted_integral_ratio(rate_on, rate_off, exp, n_on, n_off)
    # common bins: (0,0) and (1,0) only; bin (0,1) has n_on=0, (1,1) n_off=0
    assert r["n_common_bins"] == 2
    assert r["sim_ratio"] == pytest.approx((2.0 + 1.0) / (1.0 + 1.0))
    assert r["expected_ratio"] == pytest.approx((1.0 * 1.1 + 1.0 * 0.9) / 2.0)
    assert r["sim_over_expected"] == pytest.approx(1.5 / 1.0)
    assert r["sim_ratio_err"] == pytest.approx(1.5 * math.sqrt(1 / 30 + 1 / 27))


# --------------------------------------------------- C01 r1: digitiser variants


def test_variant_defaults_are_unchanged(quiet):
    """The r1 options must not change the baseline when they are off."""
    events, bars = make_bars({0: [(5, 1.7), (6, 0.5)], 1: [(5, 1.7)],
                              2: [(5, 1.0)], 3: [(4, 1.7)]})
    a = dg.digitise(events, bars, quiet, seed=11)
    b = dg.digitise(events, bars, quiet, seed=11, flag_floor_adc=0.0,
                    gain_spread=0.0, pedestal_neighbour=False,
                    edge_delete_single=False)
    assert np.array_equal(a.x, b.x, equal_nan=True)
    assert np.array_equal(a.q_tot, b.q_tot)
    assert np.array_equal(a.mult, b.mult)


def test_flag_floor_drops_low_charge_channel(quiet, cfg):
    """The measured DAQ flag is a charge cut, not 3 sigma (T03 §3).

    bar 5: 1.7 cm path = 11.1 kADC; bar 6: 0.2 cm = 1.3 kADC.  With a 2 kADC
    floor only the high-charge bar is flagged, so the pair becomes a single
    hit at the apex of bar 5 - exactly the measured behaviour.
    """
    events, bars = make_bars({0: [(5, 1.7), (6, 0.2)]})
    base = dg.digitise(events, bars, quiet, seed=1)
    assert base.mult[0, 0] == 2 and base.n_hits[0, 0] == 2
    floored = dg.digitise(events, bars, quiet, seed=1, flag_floor_adc=2000.0)
    assert floored.mult[0, 0] == 1 and floored.n_hits[0, 0] == 1
    assert floored.x[0, 0] == pytest.approx(
        cfg["position"]["single_bar_offset_cm"] * (5 + 1), abs=1e-12)
    # the cluster charge keeps the *physical* pair sum (charge is not cut)
    assert floored.q_tot[0, 0] == pytest.approx(6545.0 * 1.7, rel=1e-9)


def test_edge_delete_single_removes_the_layer(quiet, cfg):
    """Single-bar hits in bar 0 / 22 are deleted (measured offline selection)."""
    events, bars = make_bars({0: [(0, 1.7)], 1: [(5, 1.7)],
                              2: [(5, 1.7)], 3: [(5, 1.7)]})
    kept = dg.digitise(events, bars, quiet, seed=1)
    assert np.isfinite(kept.x[0, 0])
    assert dg.reconstruct(kept, quiet).has_track[0]
    cut = dg.digitise(events, bars, quiet, seed=1, edge_delete_single=True)
    assert not np.isfinite(cut.x[0, 0])
    assert cut.q_tot[0, 0] == 0.0
    assert bool(cut.layer_lost[0, 0])
    assert np.isfinite(cut.x[0, 1])            # the other layers are untouched
    assert not dg.reconstruct(cut, quiet).has_track[0]   # 3-of-4 cannot be fitted


def test_edge_delete_keeps_interior_singles(quiet):
    """A single-bar hit away from the edge bars survives."""
    events, bars = make_bars({0: [(22, 1.7)], 1: [(5, 1.7)],
                              2: [(7, 1.7)], 3: [(5, 1.7)]})
    cl = dg.digitise(events, bars, quiet, seed=1, edge_delete_single=True)
    assert not np.isfinite(cl.x[0, 0])         # bar 22 is an edge bar
    events, bars = make_bars({0: [(21, 1.7)], 1: [(5, 1.7)],
                              2: [(7, 1.7)], 3: [(5, 1.7)]})
    cl = dg.digitise(events, bars, quiet, seed=1, edge_delete_single=True)
    assert np.isfinite(cl.x[0, 0])             # bar 21 is interior


def test_gain_spread_moves_the_sharing_ratio_and_is_seeded(quiet):
    events, bars = make_bars({0: [(5, 1.02), (6, 0.68)]})
    a = dg.digitise(events, bars, quiet, seed=3)
    b = dg.digitise(events, bars, quiet, seed=3, gain_spread=0.068)
    c = dg.digitise(events, bars, quiet, seed=3, gain_spread=0.068)
    assert a.x[0, 0] != b.x[0, 0]              # gains change r, hence x
    assert b.x[0, 0] == pytest.approx(c.x[0, 0], abs=1e-12)   # reproducible


def test_pedestal_neighbour_recovers_the_partner(quiet):
    """A neighbour above 3 sigma of its channel joins a single-flag layer."""
    events, bars = make_bars({0: [(5, 1.7), (6, 0.25)]})
    base = dg.digitise(events, bars, quiet, seed=1, flag_floor_adc=2000.0)
    assert base.mult[0, 0] == 1
    pn = dg.digitise(events, bars, quiet, seed=1, flag_floor_adc=2000.0,
                     pedestal_neighbour=True)
    assert pn.mult[0, 0] == 2
    assert pn.n_hits[0, 0] == 2
    # a non-adjacent channel is never added
    events, bars = make_bars({0: [(5, 1.7), (8, 0.25)]})
    pn = dg.digitise(events, bars, quiet, seed=1, flag_floor_adc=2000.0,
                     pedestal_neighbour=True)
    assert pn.mult[0, 0] == 1

#!/usr/bin/env python3
"""Digitiser and track reconstruction for the Megiddo bar tracker (E01).

Pipeline
--------
Geant4 `bars` ntuple (per-bar edep, path length and edep-weighted position for
every physical bar the muon, or a delta ray, crossed)
    -> signal charge per physical bar  Q = edep / edep_per_cm_MIP * adc_per_cm
    -> per-ASIC Gaussian noise, 3 sigma threshold, full-scale clip
    -> spurious (noise/pickup) flags in every layer (Poisson, measured rate)
    -> per-layer clustering of adjacent bars; one primary cluster per layer
       (largest total charge: the measured downstream selection keeps exactly
       one cluster-layer per event, but the winner is not recorded in the
       measured files - see the YAML `clustering` block)
    -> charge-sharing position from the physical crossed pair (measured
       formulas of characterization section 4, `same_cell` only)
    -> 2-point tracks (X layers -> x(z), Y layers -> y(z)), require_layers
    -> theta, phi in the site frame (detector +Y axis at det_azimuth_y_deg)

Design notes (review round 1, `experiments/reviews/E01_r1.md`)
--------------------------------------------------------------
* Issues 1-2: the old code split the layer light over *virtual* 1.6 cm cells
  (`split_layer`) and merged delta-ray energy back into the layer total.  The
  sharing now comes from the physical bars in the `bars` ntuple: the primary
  is the bar with the most light, the partner the adjacent crossed bar with
  the most light, r = Q_partner/(Q_primary+Q_partner); a single-bar cluster
  falls back to the measured single-bar estimator, the apex of that bar.
* Issue 3: only the `same_cell` convention (the exact fitted formulas of
  characterization section 4) is implemented; the `next_cell` reading of the
  garbled pseudocode is gone.
* Issue 4: `track.require_layers` is a real selection gate; truth columns are
  written by `digitise_reco.py`; the map/acceptance stage is `e01_maps.py`.
* Issue 5: exposure always comes from the run's own `summary.txt`.
* Issue 6: the readout origin and the apex-up parity come from the YAML and
  spurious flags are drawn in all layers, including layers not crossed.

All parameters live in one YAML (`configs/digitisation/position3_v1.yaml`);
each value cites `docs/measured_data_characterization.md`.  The digitisation
is deliberately not tuned to the measured data: mismatches are reported.
"""

from __future__ import annotations

import math
import os
import re
from dataclasses import dataclass, field

import numpy as np

# --------------------------------------------------------------------------- io

REQUIRED_SECTIONS = ("charge", "noise", "sharing", "position", "efficiency",
                     "geometry", "track")


def load_config(path):
    """Read the digitisation YAML (all parameters, with their citations)."""
    import yaml

    with open(path) as f:
        cfg = yaml.safe_load(f)
    for key in REQUIRED_SECTIONS:
        if key not in cfg:
            raise KeyError(f"{path}: missing section '{key}'")
    return cfg


def read_sim(path):
    """Read the `events` and `bars` ntuples of one simulation output."""
    import uproot

    out = {}
    with uproot.open(path) as f:
        for name in ("events", "bars"):
            if name not in f:
                raise KeyError(f"{path}: no ntuple '{name}' (legacy output?)")
            a = f[name].arrays(library="np")
            out[name] = {k: np.asarray(v) for k, v in a.items()}
    out["events"]["event"] = out["events"]["event"].astype(np.int64)
    out["bars"]["event"] = out["bars"]["event"].astype(np.int64)
    return out


def read_run_summary(sim_path):
    """Run summary written by the simulation: events, flux, disk area, exposure.

    Per-run exposure is always taken from the run's own summary (review r1
    issue 5: R5 uses a different E_min and therefore has its own exposure).
    """
    path = sim_path
    if not path.endswith(".summary.txt"):
        path = sim_path + ".summary.txt"
    if not os.path.exists(path):
        alt = os.path.splitext(sim_path)[0] + ".summary.txt"
        if os.path.exists(alt):
            path = alt
    if not os.path.exists(path):
        raise FileNotFoundError(f"no run summary for {sim_path} (looked for {path})")
    txt = open(path).read()
    pats = {
        "events": r"events generated\s+(\d+)",
        "flux_integral_cm2_s": r"flux integral \(gen range\)\s+([0-9.eE+-]+)",
        "disk_area_cm2": r"generation disk area\s+([0-9.eE+-]+)",
        "exposure_s": r"equivalent exposure\s+([0-9.eE+-]+) s",
    }
    out = {"summary_path": path, "text": txt}
    for key, pat in pats.items():
        m = re.search(pat, txt)
        out[key] = float(m.group(1)) if m else None
    return out


def load_bars_meta(path):
    """(layer, bar) -> apex_up from detector_bars.csv (column 4)."""
    meta = {}
    with open(path) as f:
        for line in f:
            if line.startswith("#") or line.startswith("layer"):
                continue
            p = line.strip().split(",")
            if len(p) < 5:
                continue
            meta[(int(p[0]), int(p[3]))] = int(p[4])
    return meta


# ------------------------------------------------------------- geometry (YAML)


def apex_up_array(cfg, bars):
    """apex_up flags of physical bars, from the YAML rule."""
    rule = cfg["geometry"].get("apex_up_rule", "even_bar_apex_up")
    bars = np.asarray(bars, dtype=int)
    if rule == "even_bar_apex_up":
        return 1 - (bars % 2)
    raise ValueError(f"unknown geometry.apex_up_rule {rule!r}")


def apex_up_of(cfg, bar):
    return int(apex_up_array(cfg, [int(bar)])[0])


def readout_u(bars, cfg):
    """True local readout coordinate [cm] of every `bars` row.

    u = (lx for X layers, ly for Y layers) * 100 + geometry.bar_origin_cm.
    The origin constant is not hard-coded anywhere else (review r1 issue 6).
    """
    g = cfg["geometry"]
    lay = np.asarray(bars["layer"], dtype=int)
    u = np.where(lay % 2 == 0, np.asarray(bars["lx_m"], dtype=float),
                 np.asarray(bars["ly_m"], dtype=float)) * 100.0 \
        + float(g["bar_origin_cm"])
    return u


# ------------------------------------------------------------------- charge


def signal_charge(edep_mev, edep_per_cm_mip, adc_per_cm):
    """Q_ADC = edep / edep_per_cm_MIP * adc_per_cm (characterization §3).

    For a MIP this is equivalent to adc_per_cm * path length, so the total
    light of a layer is a pure partition of adc_per_cm * (path in the layer);
    using edep keeps the Landau fluctuations of the simulation.
    """
    return np.asarray(edep_mev, dtype=float) / edep_per_cm_mip * adc_per_cm


# ------------------------------------------------------- position / sharing


def _branch_mode(cfg):
    mode = cfg["position"].get("branch_mode", "as_fitted")
    if mode not in ("as_fitted", "continuous"):
        raise ValueError(f"unknown position.branch_mode {mode!r}")
    return mode


def position_from_sharing(bar, q_primary, q_partner, side, cfg):
    """Measured position formula (cm) for one layer hit (characterization §4).

    `bar` is the cell bar = the HIGHER-index bar of the pair (the measured
    convention); for `side == "none"` it is the single bar.
    `q_primary`/`q_partner` are the two charges and `side` is the side of the
    *partner* relative to the primary (characterization §4), so
    r = q_partner / (q_primary + q_partner).

    position.branch_mode selects how the two fitted branches are combined
    (see the YAML): `as_fitted` is the measured formula exactly,
    `continuous` aligns the branches at equal sharing
    (x = 1.6*cell + 1.594508 * share_of_higher_bar).
    """
    p = cfg["position"]
    pitch = float(p["pitch_cm"])
    offset = float(p.get("phase_offset_cm", 0.0))
    q_primary = float(q_primary)
    q_partner = float(q_partner)
    q_tot = q_primary + q_partner
    if side == "none":
        # single-bar fallback: the bar apex (= measured 1.6*(bar+1))
        return pitch * (bar + 1.0) + offset
    r = q_partner / q_tot if q_tot > 0 else 0.0
    if _branch_mode(cfg) == "continuous":
        slope = abs(float(p["left_slope_cm"]))
        higher_share = ((q_primary if side == "left" else q_partner) / q_tot
                        if q_tot > 0 else 0.0)
        return pitch * bar + slope * higher_share + offset
    if side == "left":
        return pitch * bar + float(p["left_intercept_cm"]) \
            + float(p["left_slope_cm"]) * r + offset
    if side == "right":
        return pitch * bar + float(p["right_offset_cm"]) \
            + float(p["right_slope_cm"]) * r + offset
    raise ValueError(f"unknown sharing side {side!r}")


def sharing_from_position(bar, x_cm, side, cfg):
    """Inverse of `position_from_sharing` in `as_fitted` mode (recover r)."""
    p = cfg["position"]
    x_cm = x_cm - float(p.get("phase_offset_cm", 0.0))
    if side == "left":
        return (x_cm - p["pitch_cm"] * bar - p["left_intercept_cm"]) / p["left_slope_cm"]
    if side == "right":
        return (x_cm - p["pitch_cm"] * bar - p["right_offset_cm"]) / p["right_slope_cm"]
    raise ValueError(f"no sharing ratio for side {side!r}")


def position_from_pair(bar_a, q_a, bar_b, q_b, cfg):
    """Position of the physical pair (bar_a, bar_b) with charges q_a, q_b.

    Primary = higher charge (measured: primary_charge > neighbor_charge in
    99.86 % of the pairs), partner = the other bar, cell = the higher-index
    bar of the pair.  Returns (cell, side, r, x_cm).
    """
    bar_a, bar_b = int(bar_a), int(bar_b)
    q_a, q_b = float(q_a), float(q_b)
    if bar_a == bar_b:
        return (bar_a, "none", 0.0,
                position_from_sharing(bar_a, q_a, 0.0, "none", cfg))
    cell = max(bar_a, bar_b)
    if q_a >= q_b:
        prim, part = bar_a, bar_b
    else:
        prim, part = bar_b, bar_a
    side = "left" if part < prim else "right"
    q_prim = max(q_a, q_b)
    q_part = min(q_a, q_b)
    r = q_part / (q_prim + q_part) if (q_prim + q_part) > 0 else 0.0
    x = position_from_sharing(cell, q_prim, q_part, side, cfg)
    return cell, side, r, x


def z_from_sharing(zlayer_cm, thickness_cm, q_apexup, q_total):
    """z_cm = zlayer + 1.7 * f_apexup (characterization §5)."""
    if q_total <= 0:
        return zlayer_cm
    return zlayer_cm + thickness_cm * q_apexup / q_total


def cluster_from_bars(bars, charges, cfg, zlayer_cm=0.0):
    """One layer -> primary cluster dict (scalar reference implementation).

    `bars`/`charges` are the above-threshold channels of one layer.  Adjacent
    bars (consecutive index) form clusters; the primary cluster is the one
    with the largest total charge (ties: lowest first bar).  Within it the
    primary is the highest-charge bar and the partner the adjacent bar with
    the highest charge.  The rule is the documented choice of the YAML
    `clustering` block.  `digitise()` must agree with this function.
    """
    bars = np.asarray(bars, dtype=int)
    q = np.asarray(charges, dtype=float)
    if len(bars) == 0:
        return None
    order = np.argsort(bars, kind="stable")
    bars, q = bars[order], q[order]
    bnd = np.r_[0, np.flatnonzero(np.diff(bars) > 1) + 1]
    ends = np.r_[bnd[1:], len(bars)]
    totals = np.array([q[s:e].sum() for s, e in zip(bnd, ends)])
    firsts = bars[bnd]
    choice = int(np.lexsort((firsts, -totals))[0])
    s, e = int(bnd[choice]), int(ends[choice])
    rb, rq = bars[s:e], q[s:e]
    i_prim = int(np.argmax(rq))
    bar = int(rb[i_prim])
    q_prim = float(rq[i_prim])
    i_part = -1
    for j in range(len(rb)):
        if j == i_prim or abs(int(rb[j]) - bar) != 1:
            continue
        if i_part < 0 or rq[j] > rq[i_part]:
            i_part = j
    if i_part >= 0:
        p_bar = int(rb[i_part])
        q_part = float(rq[i_part])
        cell, side, r, x = position_from_pair(bar, q_prim, p_bar, q_part, cfg)
    else:
        cell, side, r = bar, "none", 0.0
        x = position_from_sharing(bar, q_prim, 0.0, "none", cfg)
        p_bar, q_part = -1, 0.0
    q_up = q_prim * apex_up_of(cfg, bar)
    q_pair = q_prim + q_part
    if p_bar >= 0:
        q_up += q_part * apex_up_of(cfg, p_bar)
    z = z_from_sharing(zlayer_cm, cfg["geometry"]["layer_thickness_cm"],
                       q_up, q_pair)
    return {
        "bar": bar, "cell": int(cell),
        "partner": p_bar, "side": side,
        "q_prim": q_prim, "q_partner": q_part,
        "q_tot": float(q_prim + q_part),
        "q_cluster": float(totals[choice]),
        "sharing_r": float(r), "x_cm": float(x), "z_cm": float(z),
        "n_hits": int(e - s), "n_clusters": int(len(totals)),
        "cluster_choice": choice,
        "n_clusters_tied": int(np.sum(totals == totals[choice])),
    }


# --------------------------------------------------------------------- track


def det_orientation(cfg):
    """(azimuth, tilt_deg, tilt_dir) of the station described by ``cfg``."""
    g = cfg["geometry"]
    return (float(g["det_azimuth_y_deg"]),
            float(g.get("det_tilt_deg", 0.0)),
            1 if g.get("det_tilt_dir", 1) >= 0 else -1)


def site_angles(sx, sy, azimuth_y_deg, tilt_deg=0.0, tilt_dir=1):
    """Direction slopes in the detector frame -> zenith/azimuth in the site
    frame (azimuth clockwise from north; the detector +Y axis points at
    `azimuth_y_deg`).  Works on scalars and arrays.

    Detector frame: x across, y along, z up; the world frame is the detector
    frame rotated by -azimuth about z:
        v_world = Rz(-a) v_det  =>  vx_w = cos a sx + sin a sy
                                     vy_w = -sin a sx + cos a sy
    E07: a tilted station is rotated about its own X axis on top of that
    (`tilt_deg`, sign `tilt_dir`, normal +Z leaning towards +Y for +1), i.e.
    ``v_world = R_det v_det`` with ``R_det = Rz(-a) Rx(-tilt_dir*tilt)``.
    At zero tilt the arithmetic is the historical one, bit for bit.
    """
    scalar = np.isscalar(sx)
    sx = np.asarray(sx, dtype=float)
    sy = np.asarray(sy, dtype=float)
    v = np.stack([sx, sy, np.ones_like(sx)], axis=-1)
    v = v / np.linalg.norm(v, axis=-1, keepdims=True)
    a = math.radians(azimuth_y_deg)
    if tilt_deg == 0.0:
        vx = math.cos(a) * v[..., 0] + math.sin(a) * v[..., 1]
        vy = -math.sin(a) * v[..., 0] + math.cos(a) * v[..., 1]
        vz = v[..., 2]
    else:
        from void_detection import detector_rotation
        w = v @ detector_rotation(azimuth_y_deg, tilt_deg, tilt_dir).T
        vx, vy, vz = w[..., 0], w[..., 1], w[..., 2]
    theta = np.degrees(np.arccos(np.clip(vz, -1.0, 1.0)))
    phi = np.degrees(np.arctan2(vx, vy)) % 360.0
    if scalar:
        return float(theta), float(phi)
    return theta, phi


def _track_settings(cfg):
    t = cfg["track"]
    return (int(t.get("require_layers", 4)),
            int(t.get("require_projection_points", 2)),
            str(t.get("single_point_fallback", "none")))


def fit_track(clusters, cfg):
    """Track from the layer clusters of one event (scalar API).

    `clusters` maps layer -> {"x_cm": ...}.  A track needs
    `track.require_layers` layers in total and a fitted line in every
    projection, i.e. `require_projection_points` points per projection (at
    least 2 for a line).  With the X,Y,X,Y layout a 3-of-4 selection therefore
    cannot produce a fitted track; `track.single_point_fallback: slope0`
    gives a bias-carrying estimator that is flagged instead.
    """
    need, npp, fallback = _track_settings(cfg)
    z = cfg["geometry"]["layer_z_cm"]
    dirs = cfg["geometry"]["layer_dirs"]
    if len(clusters) < need:
        return None
    pts = {d: [] for d in ("X", "Y")}
    for layer, c in clusters.items():
        pts[dirs[int(layer)]].append((z[int(layer)], c["x_cm"]))
    fit, used = {}, []
    for d in ("X", "Y"):
        p = pts[d]
        if len(p) >= max(npp, 2):
            zz = np.array([a for a, _ in p])
            xx = np.array([b for _, b in p])
            slope, intercept = np.polyfit(zz, xx, 1)
            fit[d] = (float(slope), float(intercept), False)
        elif fallback == "slope0" and len(p) == 1:
            fit[d] = (0.0, float(p[0][1]), True)
            used.append(d)
        else:
            return None
    theta, phi = site_angles(fit["X"][0], fit["Y"][0], *det_orientation(cfg))
    return {
        "sx": fit["X"][0], "sy": fit["Y"][0],
        "x_at_z0": fit["X"][1], "y_at_z0": fit["Y"][1],
        "theta_deg": theta, "phi_deg": phi,
        "n_layers": int(len(clusters)),
        "fallback_axis": "".join(used),
    }


# ----------------------------------------------------------------- digitise


@dataclass
class Clusters:
    """Digitised layer hits, matrices n_events x n_layers (+ cluster table).

    `has_signal` = the winning cluster contains at least one bar the *primary*
    muon crossed (primary-muon-crossed definition, review r2 issue 3);
    `has_light` = the winning cluster contains any physical light, including
    delta-ray-only bars (the weaker definition used before r2).
    """
    n_events: int
    n_layers: int
    mult: np.ndarray
    x: np.ndarray
    z: np.ndarray
    u_true: np.ndarray
    q_tot: np.ndarray
    q_cluster: np.ndarray
    sharing_r: np.ndarray
    n_hits: np.ndarray
    n_clusters: np.ndarray
    has_signal: np.ndarray
    has_light: np.ndarray
    layer_lost: np.ndarray
    n_phys: np.ndarray
    extra: np.ndarray
    pair_ok: np.ndarray
    cluster_table: dict = field(default_factory=dict)

    def as_dict(self):
        """{event_index: {layer: cluster dict}} (tests / small samples)."""
        out = {}
        cols = ("bar", "cell", "partner", "side", "q_prim", "q_partner",
                "q_tot", "q_cluster", "sharing_r", "x_cm", "z_cm",
                "n_hits", "n_clusters")
        n = len(self.cluster_table.get("event_index", []))
        for i in range(n):
            ie = int(self.cluster_table["event_index"][i])
            lay = int(self.cluster_table["layer"][i])
            out.setdefault(ie, {})[lay] = {
                c: self.cluster_table[c][i] for c in cols}
        return out


@dataclass
class Tracks:
    """Reconstructed tracks, one row per event; nan where no track."""
    theta_deg: np.ndarray
    phi_deg: np.ndarray
    sx: np.ndarray
    sy: np.ndarray
    x_at_z0: np.ndarray
    y_at_z0: np.ndarray
    n_layers: np.ndarray
    fallback_axis: list
    has_track: np.ndarray


@dataclass
class DigiConfig:
    adc_per_cm: float
    edep_per_cm_mip: float
    full_scale_adc: float
    sigma_by_asic: dict
    threshold_sigma: float
    spurious_per_layer: list
    efficiency: list
    n_bars: int
    bar_origin_cm: float
    layer_z_cm: list
    layer_thickness_cm: float
    layer_dirs: str


def digi_config(cfg):
    """Flatten the YAML into the values the digitisation loop needs."""
    return DigiConfig(
        adc_per_cm=float(cfg["charge"]["adc_per_cm"]),
        edep_per_cm_mip=float(cfg["charge"]["edep_per_cm_mip_MeV"]),
        full_scale_adc=float(cfg["charge"]["full_scale_adc"]),
        sigma_by_asic={int(k): float(v)
                       for k, v in cfg["noise"]["sigma_adc_by_asic"].items()},
        threshold_sigma=float(cfg["noise"]["threshold_sigma"]),
        spurious_per_layer=[float(x) for x in
                            cfg["noise"]["spurious_per_layer_per_event"]],
        efficiency=[float(x) for x in cfg["efficiency"]["per_layer"]],
        n_bars=int(cfg["geometry"]["n_bars"]),
        bar_origin_cm=float(cfg["geometry"]["bar_origin_cm"]),
        layer_z_cm=[float(x) for x in cfg["geometry"]["layer_z_cm"]],
        layer_thickness_cm=float(cfg["geometry"]["layer_thickness_cm"]),
        layer_dirs=str(cfg["geometry"]["layer_dirs"]),
    )


def _layer_sigma(cfg):
    """sigma[ADC] per layer from the per-ASIC table and the layer->ASIC map."""
    n = len(cfg["geometry"]["layer_z_cm"])
    asic = list(cfg["geometry"]["layer_asic"])
    sig = {int(k): float(v) for k, v in cfg["noise"]["sigma_adc_by_asic"].items()}
    return np.array([sig[asic[i]] for i in range(n)], dtype=float)


# ------------------------------------------------- event-keyed RNG (E10, opt-in)
_M64 = np.uint64(0xFFFFFFFFFFFFFFFF)


def _mix64(x):
    """splitmix64 finaliser on a uint64 array (wraps silently)."""
    with np.errstate(over="ignore"):
        x = np.asarray(x, dtype=np.uint64)
        x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        return x ^ (x >> np.uint64(31))


def keyed_uniform(seed, tag, *keys):
    """Uniform(0,1) per element, a pure function of (seed, tag, keys...).

    Each key is an integer array (broadcast together).  The value of an
    element does not depend on which other rows are present, so two runs that
    store different row sets draw identical numbers for identical
    (event, layer, bar, ...) keys.  Strictly inside (0, 1).
    """
    with np.errstate(over="ignore"):
        h = _mix64(np.uint64(int(seed) & 0xFFFFFFFFFFFFFFFF)
                   + np.uint64(0x9E3779B97F4A7C15) * np.uint64(int(tag) + 1))
        for k in keys:
            k = np.asarray(k).astype(np.int64).astype(np.uint64)
            h = _mix64(h ^ (k * np.uint64(0xD6E8FEB86659FD93)
                            + np.uint64(0xA5A5A5A5A5A5A5A5)))
    return ((h >> np.uint64(11)).astype(np.float64) + 0.5) / 9007199254740992.0


def _spurious_charge(rng, sigma, thr_sigma, size, u=None):
    """|N(0, sigma)| conditional on exceeding thr_sigma sigma (exact sampling).

    z = -Phi^-1(Phi(-k) * (1-U)) with U uniform, q = sigma * z.  The old code
    obtained the same threshold-crossing amplitude by rejection sampling; the
    amplitudes of the measured spurious flags themselves are not derivable
    from the measured files (characterization §11 #8).
    """
    from scipy.special import ndtri

    if u is None:
        u = rng.random(size)
    c = 0.5 * math.erfc(thr_sigma / math.sqrt(2.0))   # Phi(-k)
    z = -ndtri(c * (1.0 - u))
    return np.abs(z) * np.asarray(sigma, dtype=float)


def digitise(events, bars, cfg, seed=12345, flag_floor_adc=0.0,
             gain_spread=0.0, pedestal_neighbour=False,
             edge_delete_single=False, keyed=False):
    """Apply physical-bar light sharing, noise, thresholds and clustering.

    One `events` row = one generated event that deposited energy in >= 1 bar.
    Every layer of every such event is processed: physical light (if the muon
    crossed it and the layer efficiency kept it) plus Poisson spurious flags
    (review r1 issue 6), so a fake layer can be promoted by noise alone.

    Optional variants (all off by default, so the baseline is unchanged; C01
    review r1 issue 2 / cafeteria METHOD §3.3-3.4):

    flag_floor_adc       extra per-channel signal threshold [ADC] on top of
                         `threshold_sigma * sigma`: models the measured DAQ
                         flag, which is a charge cut near pedestal + 3.0-3.4
                         kADC, not a 3 sigma cut (T03 §3).
    gain_spread          relative per-channel gain s.d. (e.g. 0.068, the
                         cafeteria inter-channel spread).  Applied to the
                         signal channels of every layer as 1 + N(0, s).
    pedestal_neighbour   in a layer with exactly one flagged bar, also accept
                         an adjacent crossed bar whose charge exceeds
                         3 sigma of its own channel (cafeteria §3.3: the flag
                         is not a charge threshold, so the partner light is
                         recoverable from the recorded charges).
    edge_delete_single   delete a hit that consists of a single bar in bar 0 or
                         bar n_bars-1 (the measured offline selection; T03 §7).
                         The layer then has no hit, so a 4-of-4 track is lost -
                         exactly what the measured `HistsOut` sample shows.

    keyed              opt-in (E10): every random number is a pure function of
                         (seed, event id, layer, bar, ...) instead of one
                         global stream over the stored rows, so a null and a
                         void run digitise identically every event whose
                         simulation is identical.  Default False = the
                         historical stream, bit-identical.

    Returns a `Clusters` object (matrices n_events x n_layers plus a flat
    cluster table for diagnostics).
    """
    rng = np.random.default_rng(seed)
    d = digi_config(cfg)
    n_layers = len(d.layer_z_cm)
    n_bars = d.n_bars
    ev_ids = np.asarray(events["event"], dtype=np.int64)
    n_ev = len(ev_ids)
    shape = (n_ev, n_layers)
    n_groups = n_ev * n_layers
    if n_ev == 0:
        z = np.zeros(shape)
        return Clusters(0, n_layers, np.zeros(shape, dtype=np.int16), z, z, z,
                        z, z, z, z, z, z.astype(bool), z.astype(bool),
                        z.astype(bool), z, z.astype(bool))

    # ---- event index of every bars row
    order_ev = np.argsort(ev_ids, kind="stable")
    sorted_ids = ev_ids[order_ev]
    pos = np.clip(np.searchsorted(sorted_ids,
                                  np.asarray(bars["event"], dtype=np.int64)),
                  0, n_ev - 1)
    own = order_ev[pos]
    if not np.array_equal(ev_ids[own],
                          np.asarray(bars["event"], dtype=np.int64)):
        raise ValueError("bars ntuple has events not present in the events ntuple")

    lay = np.asarray(bars["layer"], dtype=int)
    bar = np.asarray(bars["bar"], dtype=int)
    asic = np.asarray(bars["asic"], dtype=int)
    edep = np.asarray(bars["edep_MeV"], dtype=float)
    path = (np.asarray(bars["pathlen_cm"], dtype=float)
            if "pathlen_cm" in bars else np.zeros_like(edep))
    keep = edep > 0.0
    own, lay, bar, asic, edep = (own[keep], lay[keep], bar[keep], asic[keep],
                                 edep[keep])
    # a bar is *primary-crossed* iff the primary muon deposited step length in
    # it (`pathlen_cm`); delta-ray-only bars have pathlen_cm == 0
    prim_row = path[keep] > 0.0
    u_row = readout_u({k: np.asarray(bars[k])[keep]
                       for k in ("layer", "lx_m", "ly_m")}, cfg)
    g_row = own * n_layers + lay

    # ---- true crossing per (event, layer): edep-weighted physical position
    wsum = np.bincount(g_row, weights=edep, minlength=n_groups)
    usum = np.bincount(g_row, weights=edep * u_row, minlength=n_groups)
    n_phys = np.bincount(g_row, minlength=n_groups).astype(np.int16)
    u_true_flat = np.divide(usum, wsum, out=np.full(n_groups, np.nan),
                            where=wsum > 0)

    # ---- per-layer efficiency (not measurable, characterisation §7)
    eps_of_group = np.asarray(d.efficiency, dtype=float)[np.arange(n_groups)
                                                         % n_layers]
    if keyed:
        g_ev = np.repeat(ev_ids, n_layers)
        g_lay = np.tile(np.arange(n_layers), n_ev)
        kept = keyed_uniform(seed, 1, g_ev, g_lay) < eps_of_group
    else:
        kept = rng.random(n_groups) < eps_of_group

    # ---- signal charge per physical bar (physical bars, not virtual cells)
    q_sig = signal_charge(edep, d.edep_per_cm_mip, d.adc_per_cm) * kept[g_row]
    sig_row = np.array([d.sigma_by_asic.get(int(a), 0.0) for a in asic])
    if keyed:
        from scipy.special import ndtri
        q_obs = q_sig + sig_row * ndtri(keyed_uniform(seed, 2, ev_ids[own], lay, bar))
    else:
        q_obs = q_sig + rng.normal(0.0, sig_row)
    if gain_spread:
        gains = 1.0 + gain_spread * rng.normal(size=(n_layers, n_bars))
        q_obs = q_obs * gains[lay, bar]
    thr_row = np.full(len(q_obs), d.threshold_sigma) * sig_row
    if flag_floor_adc:
        thr_row = np.maximum(thr_row, float(flag_floor_adc))
    is_signal = q_obs > thr_row
    q_obs = np.minimum(q_obs, d.full_scale_adc)

    # ---- pedestal-based neighbour hit selection (cafeteria §3.3)
    if pedestal_neighbour and len(is_signal):
        nflag = np.bincount(g_row[is_signal], minlength=n_groups)
        first_flag_bar = np.full(n_groups, -1, dtype=np.int64)
        first_flag_bar[g_row[is_signal]] = bar[is_signal]
        cand = (~is_signal) & (nflag[g_row] == 1) \
            & (np.abs(bar - first_flag_bar[g_row]) == 1) \
            & (q_obs > d.threshold_sigma * sig_row)
        is_signal = is_signal | cand

    # ---- spurious flags in every layer (including layers not crossed)
    spur = np.asarray(d.spurious_per_layer, dtype=float)[np.arange(n_groups)
                                                         % n_layers]
    if keyed:
        from scipy.stats import poisson as _poisson
        u_n = keyed_uniform(seed, 3, g_ev, g_lay)
        n_sp = np.where(spur > 0, _poisson.ppf(u_n, np.maximum(spur, 1e-300)),
                        0).astype(np.int64)
    else:
        n_sp = rng.poisson(spur, size=n_groups)
    n_sp_tot = int(n_sp.sum())
    sp_group = np.repeat(np.arange(n_groups), n_sp)
    if keyed:
        j_in = np.arange(n_sp_tot) - np.repeat(np.cumsum(n_sp) - n_sp, n_sp)
        sp_bar = np.minimum((keyed_uniform(seed, 4, g_ev[sp_group], g_lay[sp_group],
                                           j_in) * n_bars).astype(np.int64),
                            n_bars - 1)
    else:
        sp_bar = rng.integers(0, n_bars, size=n_sp_tot)
    sp_sig = _layer_sigma(cfg)[sp_group % n_layers] if n_sp_tot else np.zeros(0)
    u_sp = (keyed_uniform(seed, 5, g_ev[sp_group], g_lay[sp_group], j_in)
            if keyed and n_sp_tot else None)
    sp_q = np.minimum(_spurious_charge(rng, sp_sig, d.threshold_sigma, n_sp_tot,
                                       u=u_sp),
                      d.full_scale_adc)
    if flag_floor_adc and n_sp_tot:
        # the measured flag is a charge cut, so electronic noise alone cannot
        # reach it: drop the spurious flags below the same floor
        keep_sp = sp_q > float(flag_floor_adc)
        sp_group, sp_bar, sp_q = sp_group[keep_sp], sp_bar[keep_sp], sp_q[keep_sp]
        n_sp_tot = int(keep_sp.sum())

    # ---- merge channels: one value per (group, bar); signal rows sort last
    grp = np.concatenate([g_row[is_signal], sp_group])
    br = np.concatenate([bar[is_signal], sp_bar])
    qq = np.concatenate([q_obs[is_signal], sp_q])
    sig = np.concatenate([np.ones(int(is_signal.sum()), dtype=np.int8),
                          np.zeros(n_sp_tot, dtype=np.int8)])
    prim_merged = np.concatenate([prim_row[is_signal],
                                  np.zeros(n_sp_tot, dtype=bool)])
    key = grp.astype(np.int64) * (n_bars + 1) + br
    o = np.lexsort((sig, key))
    key, grp, br, qq, sig = key[o], grp[o], br[o], qq[o], sig[o]
    prim_merged = prim_merged[o]
    ukey, start = np.unique(key, return_index=True)
    mq = np.maximum.reduceat(qq, start)
    msig = np.maximum.reduceat(sig, start).astype(bool)
    mprim = np.maximum.reduceat(prim_merged.astype(np.int8), start).astype(bool)
    mgrp = grp[start]
    mbar = (ukey % (n_bars + 1)).astype(np.int32)
    if len(mgrp) == 0:
        nan = np.full(shape, np.nan)
        zero = np.zeros(shape)
        return Clusters(n_ev, n_layers, np.zeros(shape, dtype=np.int16), nan,
                        nan, nan, zero, zero, nan,
                        np.zeros(shape, dtype=np.int16),
                        np.zeros(shape, dtype=np.int16),
                        zero.astype(bool), zero.astype(bool),
                        zero.astype(bool),
                        np.zeros(shape, dtype=np.int16),
                        np.zeros(shape, dtype=np.int16),
                        np.zeros(shape, dtype=np.int16), zero.astype(bool))

    # ---- clusters: connect consecutive bar indices within a group
    newc = np.ones(len(mgrp), dtype=bool)
    if len(mgrp) > 1:
        newc[1:] = (mgrp[1:] != mgrp[:-1]) | (np.diff(mbar) > 1)
    cid = np.cumsum(newc) - 1
    cstart = np.flatnonzero(newc)
    cend = np.r_[cstart[1:], len(mgrp)]
    c_charge = np.add.reduceat(mq, cstart)
    c_signal = np.maximum.reduceat(msig.astype(np.int8), cstart).astype(bool)
    c_prim = np.maximum.reduceat(mprim.astype(np.int8),
                                 cstart).astype(bool)
    c_group = mgrp[cstart]
    c_first = mbar[cstart]
    n_clusters_flat = np.bincount(c_group, minlength=n_groups).astype(np.int16)
    mult_flat = np.bincount(mgrp, minlength=n_groups).astype(np.int16)

    # ---- primary cluster of each group: max total charge, ties -> lowest bar
    oc = np.lexsort((c_first, -c_charge, c_group))
    fg = np.ones(len(oc), dtype=bool)
    if len(oc) > 1:
        fg[1:] = c_group[oc][1:] != c_group[oc][:-1]
    chosen_cluster = oc[fg]
    chosen_group = c_group[chosen_cluster]
    chosen_size = (cend - cstart)[chosen_cluster]
    chosen_q = c_charge[chosen_cluster]

    # ---- primary bar inside the chosen cluster: max charge
    chosen_mask = np.zeros(len(cstart), dtype=bool)
    chosen_mask[chosen_cluster] = True
    rows = np.flatnonzero(chosen_mask[cid])
    orows = rows[np.lexsort((mbar[rows], -mq[rows], mgrp[rows]))]
    fp = np.ones(len(orows), dtype=bool)
    if len(orows) > 1:
        fp[1:] = mgrp[orows][1:] != mgrp[orows][:-1]
    prow = orows[fp]
    p_group = mgrp[prow]
    p_bar = mbar[prow]
    p_q = mq[prow]

    # ---- partner: adjacent bar of the same cluster with the largest charge
    c2 = rows
    j = np.clip(np.searchsorted(p_group, mgrp[c2]), 0, len(p_group) - 1)
    ok_grp = p_group[j] == mgrp[c2]
    is_adj = ok_grp & (np.abs(mbar[c2] - p_bar[j]) == 1) & (c2 != prow[j])
    c2 = c2[is_adj]
    part_bar = np.full(len(p_group), -1, dtype=np.int32)
    part_q = np.zeros(len(p_group))
    has_part = np.zeros(len(p_group), dtype=bool)
    if len(c2):
        o2 = c2[np.lexsort((mbar[c2], -mq[c2], mgrp[c2]))]
        f2 = np.ones(len(o2), dtype=bool)
        if len(o2) > 1:
            f2[1:] = mgrp[o2][1:] != mgrp[o2][:-1]
        pr = o2[f2]
        j2 = np.clip(np.searchsorted(p_group, mgrp[pr]), 0, len(p_group) - 1)
        good = p_group[j2] == mgrp[pr]
        idx = j2[good]
        part_bar[idx] = mbar[pr][good]
        part_q[idx] = mq[pr][good]
        has_part[idx] = True

    # ---- positions, z, diagnostics (vectorised over groups with a cluster)
    P = cfg["position"]
    pitch = float(P["pitch_cm"])
    offset = float(P.get("phase_offset_cm", 0.0))
    thick = float(cfg["geometry"]["layer_thickness_cm"])
    layer_z = np.asarray(d.layer_z_cm, dtype=float)
    cell = np.where(has_part, np.maximum(p_bar, part_bar), p_bar)
    left = has_part & (part_bar < p_bar)
    qsum = p_q + np.where(has_part, part_q, 0.0)
    safe = np.where(qsum > 0, qsum, 1.0)
    r_pair = np.where(has_part, part_q / safe, np.nan)
    if _branch_mode(cfg) == "as_fitted":
        x_pair = np.where(
            left,
            pitch * cell + float(P["left_intercept_cm"])
            + float(P["left_slope_cm"]) * r_pair,
            pitch * cell + float(P["right_offset_cm"])
            + float(P["right_slope_cm"]) * r_pair)
    else:
        slope = abs(float(P["left_slope_cm"]))
        higher = np.where(left, p_q, part_q) / safe
        x_pair = pitch * cell + slope * higher
    x_vals = np.where(has_part, x_pair, pitch * (p_bar + 1.0)) + offset
    apex_p = apex_up_array(cfg, p_bar)
    apex_part = apex_up_array(cfg, np.where(part_bar >= 0, part_bar, 0))
    q_up = p_q * apex_p + np.where(has_part, part_q * apex_part, 0.0)
    z_vals = layer_z[p_group % n_layers] + thick * q_up / safe
    extra = np.where(has_part, np.maximum(chosen_size - 2, 0),
                     np.maximum(chosen_size - 1, 0))

    x_flat = np.full(n_groups, np.nan)
    z_flat = np.full(n_groups, np.nan)
    r_flat = np.full(n_groups, np.nan)
    qtot_flat = np.zeros(n_groups)
    qcl_flat = np.zeros(n_groups)
    nhit_flat = np.zeros(n_groups, dtype=np.int16)
    ncl_flat = n_clusters_flat.copy()
    extra_flat = np.zeros(n_groups, dtype=np.int16)
    pair_ok_flat = np.zeros(n_groups, dtype=bool)
    has_sig_flat = np.zeros(n_groups, dtype=bool)
    has_light_flat = np.zeros(n_groups, dtype=bool)
    lost_flat = (~kept) & (n_phys > 0)
    gs = chosen_group
    # ---- edge-bar single-hit deletion (measured offline selection, T03 §7)
    keep_cl = np.ones(len(gs), dtype=bool)
    if edge_delete_single:
        keep_cl = ~((chosen_size == 1)
                    & ((p_bar == 0) | (p_bar == n_bars - 1)))
    x_flat[gs[keep_cl]] = x_vals[keep_cl]
    z_flat[gs[keep_cl]] = z_vals[keep_cl]
    r_flat[gs[keep_cl]] = r_pair[keep_cl]
    qtot_flat[gs[keep_cl]] = qsum[keep_cl]
    qcl_flat[gs[keep_cl]] = chosen_q[keep_cl]
    nhit_flat[gs[keep_cl]] = chosen_size[keep_cl]
    extra_flat[gs[keep_cl]] = extra[keep_cl]
    pair_ok_flat[gs[keep_cl]] = has_part[keep_cl] & (chosen_size[keep_cl] == 2)
    has_sig_flat[gs[keep_cl]] = c_prim[chosen_cluster][keep_cl]
    has_light_flat[gs[keep_cl]] = c_signal[chosen_cluster][keep_cl]
    if edge_delete_single:
        lost_flat[gs[~keep_cl]] = True


    cl = Clusters(
        n_events=n_ev, n_layers=n_layers,
        mult=mult_flat.reshape(shape),
        x=x_flat.reshape(shape), z=z_flat.reshape(shape),
        u_true=u_true_flat.reshape(shape),
        q_tot=qtot_flat.reshape(shape),
        q_cluster=qcl_flat.reshape(shape),
        sharing_r=r_flat.reshape(shape),
        n_hits=nhit_flat.reshape(shape),
        n_clusters=ncl_flat.reshape(shape),
        has_signal=has_sig_flat.reshape(shape),
        has_light=has_light_flat.reshape(shape),
        layer_lost=lost_flat.reshape(shape),
        n_phys=n_phys.reshape(shape),
        extra=extra_flat.reshape(shape),
        pair_ok=pair_ok_flat.reshape(shape),
    )
    side_tab = np.where(has_part & (part_bar < p_bar), "left",
                        np.where(has_part, "right", "none"))
    cl.cluster_table = {
        "event_index": (p_group // n_layers).astype(np.int32),
        "layer": (p_group % n_layers).astype(np.int8),
        "bar": p_bar.astype(np.int16),
        "cell": cell.astype(np.int16),
        "partner": part_bar.astype(np.int16),
        "side": side_tab,
        "q_prim": p_q,
        "q_partner": part_q,
        "q_tot": qsum,
        "q_cluster": chosen_q,
        "sharing_r": r_pair,
        "x_cm": x_vals,
        "z_cm": z_vals,
        "n_hits": chosen_size.astype(np.int16),
        "n_clusters": n_clusters_flat[gs].astype(np.int16),
    }
    return cl


# ---------------------------------------------------------------- hit smearing


def sigma_add_mm(total_mm, intrinsic_mm):
    """Smearing to add so that intrinsic (+) added = total, in quadrature."""
    total_mm, intrinsic_mm = float(total_mm), float(intrinsic_mm)
    if total_mm < intrinsic_mm:
        raise ValueError(f"total resolution {total_mm} mm is below the "
                         f"intrinsic {intrinsic_mm} mm")
    return math.sqrt(total_mm ** 2 - intrinsic_mm ** 2)


def smear_hits(cl, sigma_mm, seed=12345, event_ids=None):
    """Gaussian smearing of the reconstructed layer positions (E10).

    Adds N(0, sigma_mm) [mm] to every finite ``cl.x`` [cm] entry, in place.
    ``sigma_mm`` is the *added* smearing (see :func:`sigma_add_mm`).  Default
    stream: array-position draws from a separate RNG ``[seed, 0xE10]`` (the
    digitiser's stream is untouched).  With ``event_ids`` (keyed mode) the
    noise is a pure function of (seed, event id, layer), so identical events
    in two runs get identical smearing.  ``sigma_mm == 0`` returns without
    touching ``cl`` (bit-identical output).
    """
    sigma_mm = float(sigma_mm)
    if not (sigma_mm >= 0.0 and np.isfinite(sigma_mm)):
        raise ValueError(f"sigma_hit_mm must be finite and >= 0, got {sigma_mm}")
    if sigma_mm == 0.0:
        return cl
    if event_ids is None:
        rng = np.random.default_rng([int(seed), 0xE10])
        noise = rng.normal(0.0, sigma_mm / 10.0, size=cl.x.shape)
    else:
        from scipy.special import ndtri
        ev = np.asarray(event_ids, dtype=np.int64)[:, None]
        lay = np.arange(cl.x.shape[1])[None, :]
        noise = (sigma_mm / 10.0) * ndtri(keyed_uniform(seed, 6, ev, lay))
    cl.x = np.where(np.isfinite(cl.x), cl.x + noise, cl.x)
    return cl


# ---------------------------------------------------------------- reconstruct


def reconstruct(cl, cfg):
    """Vectorised track fit on the digitised layer matrices."""
    need, npp, fallback = _track_settings(cfg)
    z = np.asarray(cfg["geometry"]["layer_z_cm"], dtype=float)
    dirs = cfg["geometry"]["layer_dirs"]
    x = cl.x
    n_ev = cl.n_events
    theta = np.full(n_ev, np.nan)
    phi = np.full(n_ev, np.nan)
    sx_a = np.full(n_ev, np.nan)
    sy_a = np.full(n_ev, np.nan)
    x0_a = np.full(n_ev, np.nan)
    y0_a = np.full(n_ev, np.nan)
    fallback_axis = [""] * n_ev
    if n_ev == 0:
        return Tracks(theta, phi, sx_a, sy_a, x0_a, y0_a,
                      np.zeros(0, dtype=np.int16), fallback_axis,
                      np.zeros(0, dtype=bool))
    n_layers_hit = np.isfinite(x).sum(axis=1).astype(np.int16)
    ok = n_layers_hit >= need
    slopes, inter, fb = {}, {}, {}
    for d in ("X", "Y"):
        idx = [i for i, c in enumerate(dirs) if c == d]
        s = np.full(n_ev, np.nan)
        b = np.full(n_ev, np.nan)
        f = np.zeros(n_ev, dtype=bool)
        if len(idx) >= 2:
            lo, hi = idx[0], idx[-1]
            xl, xh = x[:, lo], x[:, hi]
            both = np.isfinite(xl) & np.isfinite(xh)
            s = np.where(both, (xh - xl) / (z[hi] - z[lo]), np.nan)
            b = np.where(both, xl - s * z[lo], np.nan)
            if fallback == "slope0":
                one_lo = np.isfinite(xl) & ~np.isfinite(xh)
                one_hi = ~np.isfinite(xl) & np.isfinite(xh)
                one = one_lo | one_hi
                s = np.where(one, 0.0, s)
                b = np.where(one_lo, xl, np.where(one_hi, xh, b))
                ok = ok & (both | one)
                f = one
            else:
                ok = ok & both
        elif len(idx) == 1:
            k = idx[0]
            m = np.isfinite(x[:, k])
            s[m] = 0.0
            b[m] = x[m, k]
            ok = ok & m
            f = m.copy()
        slopes[d], inter[d], fb[d] = s, b, f
    good = ok & np.isfinite(slopes["X"]) & np.isfinite(slopes["Y"])
    if good.any():
        th, ph = site_angles(slopes["X"][good], slopes["Y"][good],
                             *det_orientation(cfg))
        theta[good], phi[good] = th, ph
        sx_a[good], sy_a[good] = slopes["X"][good], slopes["Y"][good]
        x0_a[good], y0_a[good] = inter["X"][good], inter["Y"][good]
    anyfb = fb["X"] | fb["Y"]
    for i in np.flatnonzero(good & anyfb):
        fallback_axis[i] = "".join(d for d in ("X", "Y") if fb[d][i])
    return Tracks(theta, phi, sx_a, sy_a, x0_a, y0_a, n_layers_hit,
                  fallback_axis, good)


# ---------------------------------------------------------------- summaries


def space_angle(t1, p1, t2, p2):
    """Space angle between two (theta, phi) directions in degrees."""
    t1, p1, t2, p2 = map(np.radians, (t1, p1, t2, p2))
    c = (np.cos(t1) * np.cos(t2)
         + np.sin(t1) * np.sin(t2) * np.cos(p1 - p2))
    return np.degrees(np.arccos(np.clip(c, -1.0, 1.0)))


def _bootstrap_pct(v, q, n=1000, seed=7, max_n=20000):
    """Bootstrap standard deviation of a percentile (memory-capped)."""
    if len(v) < 3:
        return None
    rng = np.random.default_rng(seed)
    v = np.asarray(v, dtype=float)
    if len(v) > max_n:
        v = v[rng.choice(len(v), size=max_n, replace=False)]
    m = rng.integers(0, len(v), size=(n, len(v)))
    return float(np.std(np.percentile(v[m], q, axis=1)))


def mip_cut_mask(cl, tracks, cfg):
    """Reco-implementable MIP-cut sample (review r2 issue 3).

    Every one of the four winning clusters must have its total charge in the
    MIP band [mip_min_adc, mip_max_adc] and (for a pair) a sharing ratio
    r <= sharing_r_max; single-bar clusters have no partner and pass the
    sharing test.  This is the equivalent of the truth-level `signal`
    (primary-muon-crossed) selection that can actually be applied to data.
    """
    cuts = cfg.get("cuts", {})
    qmin = float(cuts.get("mip_min_adc", 2000.0))
    qmax = float(cuts.get("mip_max_adc", 25000.0))
    rmax = float(cuts.get("sharing_r_max", 0.5))
    q = cl.q_tot
    r = cl.sharing_r
    ok_q = (q >= qmin) & (q <= qmax)
    ok_r = (np.isfinite(r) & (r <= rmax)) | (cl.n_hits == 1)
    return tracks.has_track & np.all(ok_q & ok_r, axis=1)


def angular_stats(theta_reco, phi_reco, theta_true, phi_true, mask=None):
    """68/95 % containment and theta/phi bias of the reco-truth space angle."""
    mask = np.ones(len(theta_reco), dtype=bool) if mask is None else np.array(mask)
    mask = mask & np.isfinite(theta_reco) & np.isfinite(theta_true)
    n = int(mask.sum())
    if n < 2:
        return {"n": n}
    ang = space_angle(theta_reco[mask], phi_reco[mask],
                      theta_true[mask], phi_true[mask])
    dth = theta_reco[mask] - theta_true[mask]
    dph = (phi_reco[mask] - phi_true[mask] + 180.0) % 360.0 - 180.0
    return {
        "n": n,
        "space_angle_median": float(np.median(ang)),
        "space_angle_68": float(np.percentile(ang, 68)),
        "space_angle_95": float(np.percentile(ang, 95)),
        "space_angle_68_err": _bootstrap_pct(ang, 68),
        "space_angle_95_err": _bootstrap_pct(ang, 95),
        "theta_bias_median": float(np.median(dth)),
        "theta_bias_mean": float(np.mean(dth)),
        "theta_abs68": float(np.percentile(np.abs(dth), 68)),
        "phi_bias_median": float(np.median(dph)),
        "phi_abs68": float(np.percentile(np.abs(dph), 68)),
    }


def summarise(events, bars, cl, tracks, cfg):
    """Compact metrics for the pilot report / run record."""
    d = digi_config(cfg)
    n_layers = len(d.layer_z_cm)
    n_ev = cl.n_events
    lay = np.asarray(bars["layer"], dtype=int)
    edep = np.asarray(bars["edep_MeV"], dtype=float)
    path = (np.asarray(bars["pathlen_cm"], dtype=float)
            if "pathlen_cm" in bars else np.zeros_like(edep))
    keep = edep > 0
    lay = lay[keep]
    path = path[keep]
    ev_ids = np.asarray(events["event"], dtype=np.int64)
    order_ev = np.argsort(ev_ids, kind="stable")
    pos = np.clip(np.searchsorted(ev_ids[order_ev],
                                  np.asarray(bars["event"], dtype=np.int64)[keep]),
                  0, max(n_ev - 1, 0))
    own = order_ev[pos]
    phys = np.zeros((n_ev, n_layers), dtype=np.int32)
    np.add.at(phys, (own, lay), 1)
    all4 = (phys > 0).all(axis=1)
    prim = path > 0
    phys_p = np.zeros((n_ev, n_layers), dtype=np.int32)
    np.add.at(phys_p, (own[prim], lay[prim]), 1)
    all4p = (phys_p > 0).all(axis=1)
    has_tr = tracks.has_track
    n_clusters_tot = int(np.isfinite(cl.x).sum())
    n_hit = cl.n_hits
    sig_all = (cl.has_signal.all(axis=1) & has_tr)
    clean_all = (cl.pair_ok.all(axis=1) & sig_all)
    no_single = ((n_hit >= 2).all(axis=1) & sig_all)
    light_all = (cl.has_light.all(axis=1) & has_tr)
    mip_all = mip_cut_mask(cl, tracks, cfg)
    s = {
        "n_events_ntuple": int(n_ev),
        "n_events_all4_physical": int(all4.sum()),
        "n_events_all4_primary": int(all4p.sum()),
        "n_events_any_primary": int((phys_p > 0).any(axis=1).sum()),
        "n_events_all4_digitised": int((np.isfinite(cl.x).all(axis=1) & all4).sum()),
        "n_events_3of4_digitised": int(
            ((np.isfinite(cl.x).sum(axis=1) >= n_layers - 1) & all4).sum()),
        "n_events_ge3_layers_digi": int((np.isfinite(cl.x).sum(axis=1) >= 3).sum()),
        "n_events_ge2_layers_digi": int((np.isfinite(cl.x).sum(axis=1) >= 2).sum()),
        "four_of_four_fraction": (float(np.isfinite(cl.x).all(axis=1)[all4].mean())
                                  if all4.any() else None),
        "reco_tracks": int(has_tr.sum()),
        "reco_tracks_signal": int(sig_all.sum()),
        "reco_tracks_light_any": int(light_all.sum()),
        "reco_tracks_mip": int(mip_all.sum()),
        "reco_tracks_clean": int(clean_all.sum()),
        "noise_fake_track_fraction": (float(1 - sig_all[has_tr].mean())
                                      if has_tr.any() else None),
        "reco_efficiency": (float(has_tr[all4p].sum() / all4p.sum())
                            if all4p.any() else None),
        "reco_efficiency_signal": (float(sig_all[all4p].sum() / all4p.sum())
                                   if all4p.any() else None),
        "reco_efficiency_mip": (float(mip_all[all4p].sum() / all4p.sum())
                                if all4p.any() else None),
        "reco_efficiency_clean": (float(clean_all[all4p].sum() / all4p.sum())
                                  if all4p.any() else None),
        "n_3of4_not_fittable": int((~has_tr & all4).sum()),
        "n_noise_only_layer_clusters": int(((cl.n_phys == 0)
                                            & np.isfinite(cl.x)).sum()),
        "n_layers_with_signal": int(cl.has_signal.sum()),
        "n_clusters_multi": int((cl.n_clusters > 1).sum()),
        "n_clusters_multi_max": int(cl.n_clusters.max()) if n_ev else 0,
        "n_single_bar_clusters": int((n_hit == 1).sum()),
        "n_pair_clusters": int((n_hit == 2).sum()),
        "n_extra_bar_clusters": int((n_hit >= 3).sum()),
        "fraction_single_bar_clusters": (float((n_hit == 1).sum() / n_clusters_tot)
                                         if n_clusters_tot else None),
        "fraction_pair_clusters": (float((n_hit == 2).sum() / n_clusters_tot)
                                   if n_clusters_tot else None),
        "fraction_extra_bar_clusters": (float((n_hit >= 3).sum() / n_clusters_tot)
                                        if n_clusters_tot else None),
        # measured-comparable cluster composition: physical (signal) clusters only
        "n_single_bar_clusters_signal": int(((n_hit == 1) & cl.has_signal).sum()),
        "n_pair_clusters_signal": int(((n_hit == 2) & cl.has_signal).sum()),
        "n_extra_bar_clusters_signal": int(((n_hit >= 3) & cl.has_signal).sum()),
        "fraction_single_bar_clusters_signal": (
            float(((n_hit == 1) & cl.has_signal).sum() / max(cl.has_signal.sum(), 1))),
        "fraction_pair_clusters_signal": (
            float(((n_hit == 2) & cl.has_signal).sum() / max(cl.has_signal.sum(), 1))),
        "fraction_extra_bar_clusters_signal": (
            float(((n_hit >= 3) & cl.has_signal).sum() / max(cl.has_signal.sum(), 1))),
        "multiplicity_mean_per_layer": [
            float(cl.mult[cl.mult[:, i] > 0, i].mean())
            if (cl.mult[:, i] > 0).any() else 0.0
            for i in range(n_layers)],
        "multiplicity_mode_per_layer": [
            int(np.bincount(cl.mult[cl.mult[:, i] > 0, i]).argmax())
            if (cl.mult[:, i] > 0).any() else 0 for i in range(n_layers)],
        "multiplicity_mean_per_layer_all4": [
            float(cl.mult[all4, i].mean()) if all4.any() else 0.0
            for i in range(n_layers)],
        "multiplicity_mean_per_layer_not_crossed": [
            float(cl.mult[phys[:, i] == 0, i].mean())
            if (phys[:, i] == 0).any() else 0.0 for i in range(n_layers)],
    }

    # ---- per-layer position bias / rms vs the edep-weighted true crossing
    pos_stats = {}
    for i in range(n_layers):
        m = np.isfinite(cl.x[:, i]) & np.isfinite(cl.u_true[:, i]) & \
            cl.has_signal[:, i]
        if m.sum() < 2:
            continue
        dd = cl.x[m, i] - cl.u_true[m, i]
        pos_stats[f"L{i}"] = {
            "n": int(m.sum()),
            "bias_mean_cm": float(np.mean(dd)),
            "bias_median_cm": float(np.median(dd)),
            "rms_cm": float(np.std(dd)),
            "abs68_cm": float(np.percentile(np.abs(dd), 68)),
        }
    if pos_stats:
        s["position_vs_truth_cm"] = pos_stats
        s["position_vs_truth_cm"]["note"] = (
            "reco - edep-weighted true crossing position, primary clusters "
            "carrying physical light; includes the branch-mode step and the "
            "documented +-0.8 cm absolute phase")

    # ---- charge / sharing
    qtot = cl.q_tot[np.isfinite(cl.x) & cl.has_signal & (cl.q_tot > 0)]
    ct = np.cos(np.radians(events["theta_true_deg"]))
    sel_v = np.isfinite(cl.x) & cl.has_signal & (cl.q_tot > 0) & \
        (ct[:, None] > 0.97)
    qtot_v = cl.q_tot[sel_v]
    if len(qtot):
        s["q_tot_adc"] = {
            "n": int(len(qtot)), "median": float(np.median(qtot)),
            "mean": float(np.mean(qtot)),
            "q16": float(np.percentile(qtot, 16)),
            "q84": float(np.percentile(qtot, 84)),
        }
    if len(qtot_v):
        s["q_tot_adc_vertical"] = {
            "n": int(len(qtot_v)), "median": float(np.median(qtot_v)),
            "mean": float(np.mean(qtot_v)),
            "q16": float(np.percentile(qtot_v, 16)),
            "q84": float(np.percentile(qtot_v, 84)),
            "note": "cos(theta_true) > 0.97; measured Q_tot median 11127 ADC",
        }
    rr = cl.sharing_r[np.isfinite(cl.sharing_r)]
    if len(rr):
        s["sharing_r"] = {"n": int(len(rr)), "mean": float(np.mean(rr)),
                          "min": float(np.min(rr)), "max": float(np.max(rr))}

    # ---- resolution: all tracks vs the signal / clean subsets
    tt = events["theta_true_deg"]
    pt = events["phi_true_deg"]
    s["angular_resolution_all_deg"] = angular_stats(
        tracks.theta_deg, tracks.phi_deg, tt, pt)
    s["angular_resolution_signal_deg"] = angular_stats(
        tracks.theta_deg, tracks.phi_deg, tt, pt, sig_all)
    s["angular_resolution_no_single_deg"] = angular_stats(
        tracks.theta_deg, tracks.phi_deg, tt, pt, no_single)
    s["angular_resolution_clean_deg"] = angular_stats(
        tracks.theta_deg, tracks.phi_deg, tt, pt, clean_all)
    s["resolution_composition"] = {
        "n_all": int(has_tr.sum()),
        "n_signal": int(sig_all.sum()),
        "n_no_single": int(no_single.sum()),
        "n_clean": int(clean_all.sum()),
        "n_with_single": int((tracks.has_track & (n_hit == 1).any(axis=1)).sum()),
        "n_with_extra_bars": int((tracks.has_track & (cl.extra > 0).any(axis=1)).sum()),
        "n_noise_only_layers": int((tracks.has_track & (cl.n_phys == 0).any(axis=1)).sum()),
    }
    s["sample_definitions"] = {
        "signal": "4-of-4 track whose four winning clusters each contain >=1 "
                  "bar the PRIMARY muon crossed (pathlen_cm > 0); the delta-ray "
                  "-only loophole of the r1 definition is closed",
        "light_any": "4-of-4 track whose four winning clusters each contain any "
                     "physical light (delta-ray-only bars count) = old r1 signal",
        "mip": "4-of-4 track with every cluster Q_tot in "
               f"[{float(cfg.get('cuts', {}).get('mip_min_adc', 2000.0)):.0f}, "
               f"{float(cfg.get('cuts', {}).get('mip_max_adc', 25000.0)):.0f}] ADC "
               "and pair sharing r <= "
               f"{float(cfg.get('cuts', {}).get('sharing_r_max', 0.5)):.2f} "
               "(single-bar clusters pass the sharing test); implementable "
               "on measured data, the reco equivalent of `signal`",
        "clean": "signal and all four clusters are pairs (no single bar, no "
                 "extra bar); used for resolution only",
        "all": "every 4-of-4 track (noise-promoted layers included) = "
               "background-inclusive bound",
    }
    s["mip_cut"] = {
        "n_tracks": int(mip_all.sum()),
        "n_signal": int(sig_all.sum()),
        "n_mip_and_signal": int((mip_all & sig_all).sum()),
        "efficiency_vs_signal": (float((mip_all & sig_all).sum()
                                      / max(sig_all.sum(), 1))),
        "purity_vs_signal": (float((mip_all & sig_all).sum()
                                  / max(mip_all.sum(), 1))),
        "n_signal_not_mip": int((sig_all & ~mip_all).sum()),
        "n_mip_not_signal": int((mip_all & ~sig_all).sum()),
    }
    s["truth_position_definition"] = (
        "u_true = edep-weighted mean readout coordinate over ALL bars of that "
        "layer with edep>0, including delta-ray bars (review r2 issue 6); the "
        "position bias table therefore includes any delta-ray pull on u_true. "
        "The position of the primary crossing alone is not separately stored "
        "in the G4 ntuple.")
    if np.isfinite(tracks.theta_deg).any():
        s["theta_reco_median"] = float(np.nanmedian(tracks.theta_deg))
    return s


def run(sim_path, cfg_path, bars_meta_path=None, seed=12345):
    """Full pipeline on one simulation output (used by scripts/tests)."""
    cfg = load_config(cfg_path)
    data = read_sim(sim_path)
    cl = digitise(data["events"], data["bars"], cfg, seed=seed)
    tracks = reconstruct(cl, cfg)
    summary = summarise(data["events"], data["bars"], cl, tracks, cfg)
    summary["inputs"] = {"sim": sim_path, "config": cfg_path,
                         "bars_meta": bars_meta_path, "seed": seed,
                         "branch_mode": cfg["position"].get("branch_mode"),
                         "phase_offset_cm": cfg["position"].get("phase_offset_cm")}
    return summary, cl, tracks, data

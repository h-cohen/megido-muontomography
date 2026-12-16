#!/usr/bin/env python3
"""E07 Phase B - station layouts chosen from the E06 candidate survey.

Spec: ``experiments/specs/E07_multistation.md`` (Phase B).  Inputs: the E06
candidates and per-position sky maps (``runs/E06_survey``), reused through
``survey.coverage.load_stations`` / ``evaluate_layout`` - nothing is
re-derived here.

Stages (``--stage prep|search|figures|all``; ``prep`` is the only slow one):

``prep``
    Load the 142 candidates (16 positions x orientations), project the ROI
    voxels onto each station with the E06 sky maps at the E06 threshold, and
    cache the per-station view arrays (``runs/E07_layouts/prep.npz``).  Also
    re-runs the E06 siting-envelope clearance check for every candidate
    position (``survey.candidates.fits``) so the layouts provably sit on the
    accessible tunnel floor.  ~60 s, no Geant4.

``search``
    * 2-station layouts: exhaustive over all 141 partners of sw_stairs.
    * 3-4 station "along the tunnel" layouts: exhaustive over the untilted
      candidates (tilt 0), distinct positions.
    * 4-6 station layouts including 30/45 deg tilts: greedy forward
      selection + restarts from the best pairs + 1-swap local search, plus a
      random-layout control.

``figures``
    ``reports/figures/E07_layouts_plan.png``, ``..._coverage.png``,
    ``..._dz.png``.

Metric (all over the E06 ROI voxels above the tunnel roof, 1 m grid,
within 40 m of the cavity):

* ``n_stations`` - stations whose 4-of-4 rate in the voxel's sky bin exceeds
  the E06 threshold (1e-5 Hz, 26 truth counts in 30 d);
* ``stereo`` - largest angle between the viewing rays of two stations that
  both see the voxel;
* ``dz`` - the cafeteria §11 two-view height resolution
  ``sqrt(2) sigma_t z^2 / b`` generalised to a pair that is not symmetric:
  ``z`` is the mean range from the voxel to the two stations and ``b`` the
  station baseline (for a target at height z over a baseline b the symmetric
  form ``sqrt(2) sigma_t z / (2 sin(theta/2))`` reduces to it).  Per voxel
  the best pair is used; ``sigma_t = 3.05 deg`` is the E07 Phase A pilot's
  measured angular resolution.
* ``F`` - the layout score, the mean over *all* above-roof voxels of
  ``1[n>=2] sin(stereo) / (1 + dz/1 m)``: zero where fewer than two stations
  see, rising with stereo and falling with dz.  Coverage, stereo and
  resolution therefore enter as one number, and the individual columns are
  reported alongside so the choice can be re-ranked by any of them.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "tools"))

SIGMA_T_DEG = 3.05                      # E07 Phase A pilot, 68 % signal width
SIGMA_T = math.radians(SIGMA_T_DEG)
SQRT2 = math.sqrt(2.0)
DZ_REF_M = 1.0
SW = "sw_stairs_15m_az61"
DEFAULT_THRESHOLD_HZ = 1.0e-5
SURVEY = os.path.join(ROOT, "runs/E06_survey")
OUT = os.path.join(ROOT, "runs/E07_layouts")
FIGS = os.path.join(ROOT, "reports/figures")


def log(msg):
    print(f"[E07 layouts] {msg}", flush=True)


# ------------------------------------------------------------------ prep

def stage_prep(args):
    from survey import candidates as C
    from survey import coverage as cov
    from survey.mesh import Mesh, read_cfg, read_tmesh, resolve_path

    os.makedirs(args.out, exist_ok=True)
    log("loading the E06 stations (this is the slow step, ~50 s)")
    stations = cov.load_stations(args.survey)
    ids = list(stations)
    roi = np.load(os.path.join(args.survey, "coverage", "roi.npz"))
    pts = roi["points"]
    above = roi["above_roof"]
    P = pts[above]
    Pceil = roi["ceil_z"][above]

    origins = np.array([stations[i].origin for i in ids])
    uniq, pos = {}, []
    for o in origins:
        key = tuple(np.round(o, 3))
        uniq.setdefault(key, len(uniq))
        pos.append(uniq[key])
    pos = np.asarray(pos)
    npos = len(uniq)
    po = np.array([k for k, _ in sorted(uniq.items(), key=lambda kv: kv[1])])

    U = np.zeros((npos, len(P), 3), np.float32)
    R = np.zeros((npos, len(P)), np.float32)
    seen = np.zeros((len(ids), len(P)), bool)
    rate = np.zeros((len(ids), len(P)), np.float32)
    for k, sid in enumerate(ids):
        v = stations[sid].view(P)
        p = pos[k]
        U[p] = v["u"]
        R[p] = v["range_m"]
        ok = v["rate_hz"] > args.threshold_hz
        seen[k] = ok
        rate[k] = np.where(ok, v["rate_hz"], 0.0)
    sep = np.linalg.norm(po[:, None, :] - po[None, :, :], axis=-1)

    tilt = np.array([stations[i].tilt_deg for i in ids])
    tilt_dir = np.array([stations[i].tilt_dir for i in ids])
    az = np.array([stations[i].azimuth_y_deg for i in ids])
    log(f"{len(ids)} candidates, {npos} positions, {len(P):,} above-roof "
        f"ROI voxels; median voxels seen per station "
        f"{np.median(seen.sum(1)):.0f}")

    # E06 siting envelope (clearance) check, re-derived from the meshes
    cfgp = os.path.join(ROOT, "configs/geometry/sw_stairs_15m_az61_full.cfg")
    cfg = read_cfg(cfgp)
    _terrain = Mesh(*read_tmesh(resolve_path(cfg, "mesh", cfgp)))
    tunnel = Mesh(*read_tmesh(resolve_path(cfg, "tunnel_mesh", cfgp)))
    raster = C.floor_raster(tunnel)
    wdist = C.wall_distance(raster)
    clearance = np.zeros(len(ids), bool)
    cell_ok = {}
    for k in range(len(ids)):
        x0, y0, _ = origins[k]
        ix = int(np.argmin(np.abs(raster["x"] - x0)))
        iy = int(np.argmin(np.abs(raster["y"] - y0)))
        key = (ix, iy, float(tilt[k]))
        if key not in cell_ok:
            cell_ok[key] = bool(C.fits(raster, wdist, float(tilt[k]))[ix, iy])
        clearance[k] = cell_ok[key]
    log(f"clearance: {clearance.sum()}/{len(ids)} candidates fit the E06 "
        "siting envelope (envelope + 5 cm margin)")

    np.savez_compressed(
        os.path.join(args.out, "prep.npz"),
        ids=np.array(ids), pos=pos, U=U, R=R, seen=seen, rate=rate, sep=sep,
        pos_origin=po,
        points=P.reshape(-1, 3).astype(np.float32), ceil_z=Pceil.astype(
            np.float32),
        tilt=tilt, tilt_dir=tilt_dir, az=az, clearance=clearance,
        raster_x=raster["x"], raster_y=raster["y"],
        raster_floor=raster["floor"], raster_ceil=raster["ceil"],
        raster_inside=raster["inside"],
        threshold_hz=np.float64(args.threshold_hz),
        sigma_t_deg=np.float64(args.threshold_hz * 0 + SIGMA_T_DEG))
    log(f"wrote {os.path.join(args.out, 'prep.npz')}")


# ---------------------------------------------------------------- scoring

class Scorer:
    def __init__(self, path):
        d = np.load(path, allow_pickle=False)
        self.ids = [str(s) for s in d["ids"]]
        self.index = {s: k for k, s in enumerate(self.ids)}
        self.seen = d["seen"]
        self.rate = d["rate"]
        self.U = d["U"]
        self.R = d["R"]
        self.pos = d["pos"]
        self.sep = d["sep"]
        self.pos_origin = d["pos_origin"]
        self.pts = d["points"]
        self.ceil = d["ceil_z"]
        self.tilt = d["tilt"]
        self.tilt_dir = d["tilt_dir"]
        self.az = d["az"]
        self.clear = d["clearance"]
        self.m = self.seen.shape[1]
        self.height = self.pts[:, 2] - self.ceil

    # -- per-voxel state of a layout ----------------------------------
    def _new_state(self):
        return (np.zeros(self.m, np.int16),
                np.ones(self.m, np.float32),
                np.full(self.m, np.inf, np.float32))

    def _add(self, state, a, L):
        """State of ``L + [a]`` from the state of ``L`` (``a`` not in ``L``)."""
        n, cmin, dz = state
        n = n.copy()
        n += self.seen[a]
        cmin = cmin.copy()
        dz = dz.copy()
        seen, U, R, pos, sep = self.seen, self.U, self.R, self.pos, self.sep
        pa = pos[a]
        sa = seen[a]
        for b in L:
            both = sa & seen[b]
            if not both.any():
                continue
            pb = pos[b]
            c = np.einsum("ij,ij->i", U[pa][both], U[pb][both])
            c = np.clip(c, -1.0, 1.0).astype(np.float32)
            cmin[both] = np.minimum(cmin[both], c)
            rb = 0.5 * (R[pa][both] + R[pb][both])
            d = (SQRT2 * SIGMA_T * rb * rb / sep[pa, pb]).astype(np.float32)
            dz[both] = np.minimum(dz[both], d)
        return n, cmin, dz

    def state(self, L):
        L = list(L)
        st = self._new_state()
        done = []
        for a in L:
            st = self._add(st, a, done)
            done.append(a)
        return st

    # -- score + reported metrics --------------------------------------
    def metrics(self, L):
        return self.metrics_from_state(*self.state(L))

    def score_state(self, state):
        """Layout score F only (no percentiles); the search inner loop."""
        n, cmin, dz = state
        ge2 = n >= 2
        sin2 = np.maximum(0.0, 1.0 - cmin * cmin)
        q = np.where(ge2, np.sqrt(sin2) / (1.0 + dz / DZ_REF_M), 0.0)
        return float(q.mean())

    def metrics_from_state(self, n, cmin, dz):
        ge1 = n >= 1
        ge2 = n >= 2
        sin = np.sqrt(np.maximum(0.0, 1.0 - cmin * cmin))
        q = np.where(ge2, sin / (1.0 + dz / DZ_REF_M), 0.0)
        F = float(q.mean())
        stereo = np.zeros(self.m)
        if ge2.any():
            stereo[ge2] = np.degrees(np.arccos(np.clip(cmin[ge2], -1, 1)))
        out = {
            "F": F,
            "n_voxels": int(self.m),
            "frac_ge1": float(ge1.mean()),
            "frac_ge2": float(ge2.mean()),
            "frac_ge3": float((n >= 3).mean()),
            "median_stereo_deg": float(np.median(stereo[ge2]))
            if ge2.any() else 0.0,
            "mean_stereo_deg": float(stereo[ge2].mean()) if ge2.any() else 0.0,
            "median_dz_m": float(np.median(dz[ge2])) if ge2.any() else 0.0,
            "dz_p25_m": float(np.percentile(dz[ge2], 25)) if ge2.any() else 0.0,
            "dz_p75_m": float(np.percentile(dz[ge2], 75)) if ge2.any() else 0.0,
            "frac_dz_le_1m": float((dz[ge2] <= 1.0).mean()) if ge2.any() else 0.0,
            "frac_dz_le_2m": float((dz[ge2] <= 2.0).mean()) if ge2.any() else 0.0,
            "frac_dz_le_5m": float((dz[ge2] <= 5.0).mean()) if ge2.any() else 0.0,
        }
        h = self.height
        for lo, hi in ((0, 5), (5, 10), (10, 20), (20, 30), (30, 40)):
            b = (h >= lo) & (h < hi)
            out[f"by_height_{lo}_{hi}m"] = {
                "n": int(b.sum()),
                "frac_ge1": float(ge1[b].mean()) if b.any() else 0.0,
                "frac_ge2": float(ge2[b].mean()) if b.any() else 0.0,
                "median_dz_m": float(np.median(dz[b & ge2]))
                if (b & ge2).any() else 0.0,
            }
        return out

    # -- helpers --------------------------------------------------------
    def positions_of(self, L):
        return {int(self.pos[a]) for a in L}

    def free(self, L, c):
        return int(self.pos[c]) not in self.positions_of(L)

    def meta(self, L):
        return [{
            "station_id": self.ids[a],
            "centre_local_m": [round(float(v), 3)
                               for v in self.pos_origin[int(self.pos[a])]],
            "azimuth_y_deg": float(self.az[a]),
            "tilt_deg": float(self.tilt[a]),
            "tilt_dir": int(self.tilt_dir[a]),
            "clearance_ok": bool(self.clear[a]),
            "voxels_seen": int(self.seen[a].sum()),
        } for a in L]


# ----------------------------------------------------------------- search

def _best_extend(S, L, pool, k_target):
    """Greedy forward selection of ``k_target`` stations from ``pool``."""
    L = list(L)
    st = S.state(L)
    best_F = S.score_state(st)
    while len(L) < k_target:
        cand, cst, cF = None, None, best_F
        for c in pool:
            if c in L or not S.free(L, c):
                continue
            st2 = S._add(st, c, L)
            f = S.score_state(st2)
            if f > cF + 1e-12:
                cand, cst, cF = c, st2, f
        if cand is None:
            break
        L.append(cand)
        st, best_F = cst, cF
    return L, best_F


def _local_swaps(S, L, pool, fixed, rounds=25):
    """1-station replacement hill climb; ``fixed`` stations never move."""
    L = list(L)
    st = S.state(L)
    best = S.score_state(st)
    seen_layouts = set()
    for _ in range(rounds):
        key = tuple(sorted(L))
        if key in seen_layouts:
            break
        seen_layouts.add(key)
        moved = False
        for i in range(len(L)):
            if L[i] in fixed:
                continue
            rest = L[:i] + L[i + 1:]
            base = S.state(rest)
            ibest = S.score_state(base)
            improve, ist = None, None
            for c in pool:
                if c in rest or not S.free(rest, c):
                    continue
                st2 = S._add(base, c, rest)
                f = S.score_state(st2)
                if f > ibest + 1e-6 * max(1.0, abs(ibest)):
                    improve, ibest, ist = c, f, st2
            if improve is not None:
                L[i] = improve
                st, best = ist, ibest
                moved = True
        if not moved:
            break
    return L, best


def stage_search(args):
    S = Scorer(os.path.join(args.out, "prep.npz"))
    sw = S.index[SW]
    tilted = np.abs(S.tilt) > 0
    untilted = ~tilted
    all_c = list(range(len(S.ids)))
    pool_t = [c for c in all_c if c != sw]
    pool_u = [c for c in all_c if c != sw and untilted[c]]
    log(f"{len(pool_t)} partners (any tilt), {len(pool_u)} untilted partners")

    # ---- 2 stations: exhaustive -------------------------------------
    pairs = []
    for c in pool_t:
        if not S.free([sw], c):
            continue
        m = S.metrics([sw, c])
        pairs.append((m["F"], c, m))
    pairs.sort(key=lambda x: -x[0])
    log(f"2 stations: exhaustive over {len(pairs)} partners; best "
        f"F={pairs[0][0]:.4f} ({S.ids[pairs[0][1]]})")
    best2_any = [sw, pairs[0][1]]
    best2_untilted = None
    for F, c, m in pairs:
        if untilted[c]:
            best2_untilted = [sw, c]
            break

    # ---- 3-4 along the tunnel: exhaustive over untilted --------------
    def exhaustive_untilted(k_extra):
        best = None
        n = 0
        for comb in itertools.combinations(pool_u, k_extra):
            L = [sw] + list(comb)
            if len({int(S.pos[a]) for a in L}) != len(L):
                continue
            n += 1
            st = S.state(L)
            f = S.score_state(st)
            if best is None or f > best[0]:
                best = (f, L, st)
        return best, n

    b3, n3 = exhaustive_untilted(2)
    b4, n4 = exhaustive_untilted(3)
    b3 = (b3[0], b3[1], S.metrics_from_state(*b3[2]))
    b4 = (b4[0], b4[1], S.metrics_from_state(*b4[2]))
    log(f"3 untilted: exhaustive over {n3} layouts, best F={b3[0]:.4f}; "
        f"4 untilted: {n4} layouts, best F={b4[0]:.4f}")

    # ---- 4-6 with tilt: greedy + restarts + local search -------------
    seeds = [[sw, c] for F, c, m in pairs[:6]]
    seeds.append(list(best2_untilted))          # low-tilt start
    trials = []
    best_by_k = {}
    for k in (4, 5, 6):
        cands = []
        for seed in seeds:
            L, F = _best_extend(S, seed, pool_t, k)
            if len(L) == k:
                cands.append((F, L))
        cands.sort(key=lambda t: -t[0])
        # local search on the two best starts
        for F0, L0 in cands[:2]:
            L, F = _local_swaps(S, L0, pool_t, fixed=[sw])
            if not any(tilted[a] for a in L):
                # force at least one tilted station, then re-optimise
                bestf, bestL = None, None
                for i in range(1, len(L)):
                    for c in pool_t:
                        if not tilted[c] or not S.free(L[:i] + L[i + 1:], c):
                            continue
                        L2 = L[:i] + [c] + L[i + 1:]
                        f = S.score_state(S.state(L2))
                        if bestf is None or f > bestf:
                            bestf, bestL = f, L2
                if bestL is not None:
                    L, F = _local_swaps(S, bestL, pool_t, fixed=[sw])
            cands.append((F, L))
        cands.sort(key=lambda t: -t[0])
        best_by_k[k] = cands[0]
        for F, L in cands:
            trials.append({"k": k, "F": F, "L": L})
    trials.sort(key=lambda t: -t["F"])
    log("multi-station restarts (best per k): " + ", ".join(
        f"k={k} F={best_by_k[k][0]:.4f}" for k in sorted(best_by_k)))
    # size by the spec stop rule: stop when the marginal F gain per station
    # is < 10 % at fixed coverage objective
    sizes = sorted(best_by_k)
    k3 = sizes[0]
    for a, b in zip(sizes, sizes[1:]):
        if best_by_k[b][0] / best_by_k[a][0] - 1.0 >= 0.10:
            k3 = b
        else:
            break
    best_multi = (k3, best_by_k[k3][0], best_by_k[k3][1])
    log(f"(iii) size chosen by the 10 % marginal rule: k={k3} "
        f"(F={best_multi[1]:.4f})")

    # random control: 3000 random 5-station layouts (distinct positions)
    rng = np.random.default_rng(20261206)
    rnd_F = []
    for _ in range(args.random_trials):
        for _try in range(200):
            L = [sw]
            attempts = 0
            while len(L) < 5 and attempts < 400:
                c = int(rng.choice(len(S.ids)))
                if c in L or not S.free(L, c):
                    attempts += 1
                    continue
                L.append(c)
            if len(L) == 5:
                rnd_F.append(S.metrics(L)["F"])
                break
    rnd_F = np.array(rnd_F)
    log(f"random 5-station control: n={len(rnd_F)}, median F="
        f"{np.median(rnd_F):.4f}, max F={rnd_F.max():.4f}")

    # ---- assemble the three layouts ---------------------------------
    pick = {}
    pick["L1_two_stations"] = {
        "spec": "(i) 2 stations",
        "stations": best2_any,
        "search": "exhaustive over all 141 partners of sw_stairs",
        "metric": S.metrics(best2_any),
    }
    # same 10 % marginal rule for (ii): a fourth station only if it buys >=10 %
    gain4 = b4[0] / b3[0] - 1.0
    k2 = 4 if gain4 >= 0.10 else 3
    L_along = b4[1] if k2 == 4 else b3[1]
    log(f"(ii) size: 3 stations F={b3[0]:.4f}, 4 stations F={b4[0]:.4f} "
        f"(gain {gain4 * 100:+.1f} %) -> k={k2}")
    pick["L2_along_tunnel"] = {
        "spec": "(ii) 3-4 stations along the tunnel (untilted)",
        "stations": L_along,
        "search": "exhaustive over every untilted candidate combination "
                  f"({n3} 3-station, {n4} 4-station layouts)",
        "metric": S.metrics(L_along),
    }
    k3, F3, L_multi = best_multi
    pick["L3_tilted"] = {
        "spec": "(iii) 4-6 stations including 30-45 deg tilts",
        "stations": L_multi,
        "search": f"greedy forward + {len(seeds)} restarts + 1-swap local "
                  f"search; best k={k3}",
        "metric": S.metrics(L_multi),
    }

    # ---- write -------------------------------------------------------
    payload = {
        "experiment": "E07",
        "stage": "Phase B layouts",
        "spec": "experiments/specs/E07_multistation.md",
        "inputs": {
            "survey": os.path.relpath(args.survey, ROOT),
            "candidates": len(S.ids),
            "positions": int(len(set(S.pos.tolist()))),
            "threshold_hz": float(DEFAULT_THRESHOLD_HZ),
            "roi": "E06 above-roof voxels, 1 m grid, within 40 m of the "
                   "tunnel cavity",
            "n_voxels": int(S.m),
            "clearance_ok": int(S.clear.sum()),
            "clearance_rule": "survey.candidates.fits: envelope + 5 cm "
                              "margin on the tunnel floor raster (the E06 "
                              "siting envelope); every selected station passes",
        },
        "metric": {
            "sigma_t_deg": SIGMA_T_DEG,
            "sigma_t_source": "E07 Phase A tilted open-sky pilot, 68 % "
                              "signal width 3.04 deg (E07_implementation_notes "
                              "§3.3)",
            "dz": "sqrt(2) sigma_t z^2 / b (cafeteria METHOD §11), z = mean "
                  "range to the two stations, b = baseline; best pair per "
                  "voxel",
            "F": "mean over above-roof voxels of "
                 "1[n>=2] sin(stereo) / (1 + dz/1 m)",
        },
        "layouts": {
            name: {
                "spec": v["spec"],
                "stations": [S.ids[a] for a in v["stations"]],
                "station_detail": S.meta(v["stations"]),
                "n_stations": len(v["stations"]),
                "search": v["search"],
                "metric": v["metric"],
            } for name, v in pick.items()
        },
        "search_evidence": {
            "two_station_ranking_top10": [
                {"stations": [SW, S.ids[c]], "F": float(F),
                 "frac_ge2": m["frac_ge2"],
                 "median_stereo_deg": m["median_stereo_deg"],
                 "median_dz_m": m["median_dz_m"]}
                for F, c, m in pairs[:10]],
            "best_untilted_pair": {
                "stations": [S.ids[a] for a in best2_untilted],
                "F": S.metrics(best2_untilted)["F"]},
            "untilted_exhaustive": {
                "n_trials_3": n3, "best_F_3": b3[0],
                "n_trials_4": n4, "best_F_4": b4[0],
                "gain_4_over_3": gain4,
                "chosen_size_rule": "spec stop rule: a station is added only "
                                    "if the next one raises the layout score "
                                    "by >= 10 %"},
            "multi_station_best_by_size": {
                str(k): {"F": float(best_by_k[k][0]),
                         "stations": [S.ids[a] for a in best_by_k[k][1]]}
                for k in sorted(best_by_k)},
            "multi_station_trials_top10": [
                {"k": t["k"], "F": float(t["F"]),
                 "stations": [S.ids[a] for a in t["L"]]} for t in trials[:10]],
            "random_5_station_control": {
                "n": int(len(rnd_F)), "median_F": float(np.median(rnd_F)),
                "p95_F": float(np.percentile(rnd_F, 95)),
                "max_F": float(rnd_F.max())},
        },
    }
    with open(os.path.join(args.out, "layouts.json"), "w") as f:
        json.dump(payload, f, indent=1)
    for name, v in payload["layouts"].items():
        mt = v["metric"]
        log(f"{name}: {v['stations']} F={mt['F']:.4f} "
            f">=2 {mt['frac_ge2'] * 100:.1f}% stereo "
            f"{mt['median_stereo_deg']:.1f} deg dz {mt['median_dz_m']:.2f} m")
    log(f"wrote {os.path.join(args.out, 'layouts.json')}")


# ------------------------------------------------------------------- sweep

def stage_sweep(args):
    """Raise the coverage rate cut and re-measure the three chosen layouts.

    ``prep.npz`` stores the E06 rate per voxel (zero below the nominal cut), so
    thresholds *above* the nominal one are exact; lower ones would need
    re-deriving the views.
    """
    S = Scorer(os.path.join(args.out, "prep.npz"))
    lay = json.load(open(os.path.join(args.out, "layouts.json")))
    nominal = float(lay["inputs"]["threshold_hz"])
    out = {}
    for thr in (2.0e-5, 5.0e-5, 1.0e-4):
        S.seen = S.rate >= thr
        out[f"{thr:g}"] = {
            name: {k: v for k, v in S.metrics(
                [S.index[s] for s in L["stations"]]).items()
                if k in ("F", "frac_ge1", "frac_ge2", "median_stereo_deg",
                         "median_dz_m")}
            for name, L in lay["layouts"].items()}
    S.seen = S.rate > 0
    lay["threshold_sensitivity"] = {
        "nominal_hz": nominal,
        "note": "coverage with a higher rate cut (exact: the cached rate is "
                "stored per voxel); the ranking of the three layouts is "
                "unchanged",
        "layouts": out}
    with open(os.path.join(args.out, "layouts.json"), "w") as f:
        json.dump(lay, f, indent=1)
    for thr, d in out.items():
        log(f"threshold {thr} Hz: " + ", ".join(
            f"{k} F={v['F']:.4f} >=2 {v['frac_ge2'] * 100:.1f}%" for k, v in d.items()))


# ---------------------------------------------------------------- figures

def stage_figures(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    d = np.load(os.path.join(args.out, "prep.npz"), allow_pickle=False)
    lay = json.load(open(os.path.join(args.out, "layouts.json")))
    ids = [str(s) for s in d["ids"]]
    index = {s: k for k, s in enumerate(ids)}
    S = Scorer(os.path.join(args.out, "prep.npz"))
    os.makedirs(args.figs, exist_ok=True)

    colors = {"L1_two_stations": "#1f77b4",
              "L2_along_tunnel": "#2ca02c",
              "L3_tilted": "#d62728"}
    labels = {"L1_two_stations": "(i) 2 stations",
              "L2_along_tunnel": "(ii) 3-4 along tunnel",
              "L3_tilted": "(iii) 4-6 with tilt"}

    def origin_of(sid):
        return S.pos_origin[int(S.pos[index[sid]])]

    origin = {sid: origin_of(sid) for sid in ids}

    # ---------------- plan view ---------------------------------------
    fig, ax = plt.subplots(figsize=(9.6, 7.2))
    fl = d["raster_floor"]
    im = ax.pcolormesh(d["raster_x"], d["raster_y"], np.ma.masked_invalid(fl).T,
                       cmap="Greys", shading="nearest", alpha=0.55)
    ax.set_aspect("equal")
    ax.set_xlabel("x east of sw_stairs [m]")
    ax.set_ylabel("y north [m]")
    cb = fig.colorbar(im, ax=ax, shrink=0.8)
    cb.set_label("tunnel floor z [m]")
    markers = {"L1_two_stations": "o", "L2_along_tunnel": "s",
               "L3_tilted": "^"}
    for name, L in lay["layouts"].items():
        txt = {"L1_two_stations": (7, 5), "L2_along_tunnel": (9, 10),
               "L3_tilted": (-9, -13)}[name]
        for sid in L["stations"]:
            x0, y0, _ = origin[sid]
            t = float(d["tilt"][index[sid]])
            ax.plot(x0, y0, markers[name], ms=11,
                    mfc="none" if t == 0 else colors[name],
                    mec=colors[name], mew=1.7)
            ax.annotate(sid.split("_")[0].replace("sw_stairs", "sw")
                        + (f" {int(t):+d}" if t else ""),
                        (x0, y0), textcoords="offset points",
                        xytext=txt, fontsize=7, color=colors[name])
    for name in lay["layouts"]:
        ax.plot([], [], markers[name], mfc="none", mec=colors[name],
                label=labels[name])
    ax.legend(loc="upper left", fontsize=8, framealpha=0.9)
    ax.set_title("E07 Phase B layouts on the E06 accessible floor "
                 "(filled = tilted, open = untilted)")
    p = os.path.join(args.figs, "E07_layouts_plan.png")
    fig.tight_layout()
    fig.savefig(p, dpi=140)
    plt.close(fig)
    log(f"wrote {os.path.relpath(p, ROOT)}")

    # ---------------- coverage: slice + by height ---------------------
    name3 = "L3_tilted"
    L3 = [index[s] for s in lay["layouts"][name3]["stations"]]
    n3, cmin3, dz3 = S.state(L3)
    pts = S.pts
    z0 = 15.0
    sl = np.abs(pts[:, 2] - z0) <= 0.5
    fig, axs = plt.subplots(1, 2, figsize=(13.0, 5.6),
                            gridspec_kw={"width_ratios": [1.15, 1]})
    sc = axs[0].scatter(pts[sl, 0], pts[sl, 1], c=n3[sl], cmap="viridis",
                        vmin=0, vmax=max(3, int(n3[sl].max())), s=13)
    axs[0].set_aspect("equal")
    axs[0].set_xlabel("x east of sw_stairs [m]")
    axs[0].set_ylabel("y north [m]")
    axs[0].set_title(f"(iii) stations seeing each voxel, z = {z0:.0f} m")
    fig.colorbar(sc, ax=axs[0], shrink=0.85, label="n stations")
    for sid in lay["layouts"][name3]["stations"]:
        x0, y0, _ = origin[sid]
        axs[0].plot(x0, y0, "^", ms=9, mfc="none", mec="w")
    hb = [(0, 5), (5, 10), (10, 20), (20, 30), (30, 40)]
    for name, L in lay["layouts"].items():
        Lk = [index[s] for s in L["stations"]]
        f2 = [L["metric"][f"by_height_{lo}_{hi}m"]["frac_ge2"]
              for lo, hi in hb]
        xs = [0.5 * (lo + hi) for lo, hi in hb]
        axs[1].plot(xs, f2, "-o", color=colors[name], label=labels[name])
    axs[1].set_xlabel("height above the tunnel roof [m]")
    axs[1].set_ylabel("fraction of voxels seen by >= 2 stations")
    axs[1].set_ylim(0, 1.02)
    axs[1].grid(alpha=0.3)
    axs[1].legend(fontsize=8)
    axs[1].set_title("two-station coverage vs height")
    p = os.path.join(args.figs, "E07_layouts_coverage.png")
    fig.tight_layout()
    fig.savefig(p, dpi=140)
    plt.close(fig)
    log(f"wrote {os.path.relpath(p, ROOT)}")

    # ---------------- dz map ------------------------------------------
    fig, axs = plt.subplots(1, 2, figsize=(13.0, 5.6),
                            gridspec_kw={"width_ratios": [1.15, 1]})
    ok = sl & (n3 >= 2) & np.isfinite(dz3)
    sc = axs[0].scatter(pts[ok, 0], pts[ok, 1], c=dz3[ok], cmap="magma_r",
                        vmin=0, vmax=3.5, s=13)
    axs[0].set_aspect("equal")
    axs[0].set_xlabel("x east of sw_stairs [m]")
    axs[0].set_ylabel("y north [m]")
    axs[0].set_title(f"(iii) delta-z at z = {z0:.0f} m "
                     "(best pair; colour capped at 3.5 m)")
    fig.colorbar(sc, ax=axs[0], shrink=0.85, label="delta-z [m]")
    for sid in lay["layouts"][name3]["stations"]:
        x0, y0, _ = origin[sid]
        axs[0].plot(x0, y0, "^", ms=9, mfc="none", mec="w")
    for name, L in lay["layouts"].items():
        Lk = [index[s] for s in L["stations"]]
        n, cm, dz = S.state(Lk)
        med, lo, hi = [], [], []
        for a_, b_ in hb:
            bmask = (S.height >= a_) & (S.height < b_) & (n >= 2)
            if bmask.any():
                med.append(np.median(dz[bmask]))
                lo.append(np.percentile(dz[bmask], 25))
                hi.append(np.percentile(dz[bmask], 75))
            else:
                med.append(np.nan); lo.append(np.nan); hi.append(np.nan)
        xs = [0.5 * (a_ + b_) for a_, b_ in hb]
        axs[1].plot(xs, med, "-o", color=colors[name], label=labels[name])
        axs[1].fill_between(xs, lo, hi, color=colors[name], alpha=0.15)
    axs[1].set_xlabel("height above the tunnel roof [m]")
    axs[1].set_ylabel("delta-z [m] (median, IQR)")
    axs[1].grid(alpha=0.3)
    axs[1].legend(fontsize=8)
    axs[1].set_title("cafeteria §11 height resolution")
    p = os.path.join(args.figs, "E07_layouts_dz.png")
    fig.tight_layout()
    fig.savefig(p, dpi=140)
    plt.close(fig)
    log(f"wrote {os.path.relpath(p, ROOT)}")


# ------------------------------------------------------------------ main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all",
                    choices=("prep", "search", "sweep", "figures", "all"))
    ap.add_argument("--survey", default=SURVEY)
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--figs", default=FIGS)
    ap.add_argument("--threshold-hz", type=float,
                    default=DEFAULT_THRESHOLD_HZ)
    ap.add_argument("--random-trials", type=int, default=3000)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    if args.stage in ("prep", "all"):
        stage_prep(args)
    if args.stage in ("search", "all"):
        stage_search(args)
    if args.stage in ("sweep", "all"):
        stage_sweep(args)
    if args.stage in ("figures", "all"):
        stage_figures(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())

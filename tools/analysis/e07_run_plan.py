#!/usr/bin/env python3
"""E07 Phase B — the Amendment-A run list, seeds, gates and the dry run.

Review E07_r1 (PI decision, spec Amendment A) replaced the "8 nulls x 3e6"
plan by a closure-only list of 17e6 events / 25.5 h at 32 threads:

    stage 1  sw_stairs null (2e6) + sw_stairs void anchor (2e6)   [no rebase]
    stage 2  T00_along_t45p null (2e6) + its void anchor (2e6)
             T13, T10, T01 nulls (2e6 each)
             T03, T06, T00_along_t0 nulls (1e6 each)
             each gated on its own rebase-identity and g4check pass

This tool is the single source of the list.  It fixes and records the seeds
(paired-prefix design: every anchor run reuses the exact master seeds of its
station's null, so event k of the anchor is the same primary muon as event k
of the null, E02 §A.5), computes N/hours/GB from the pilot-measured cost,
reads the gate artifacts and writes ``runs/E07_layouts/run_plan.json``.

The driver uses two modes:
    --check            exit 1 unless the plan is internally consistent and
                       every run of the requested stage is gated
    --list --stage N   one tab-separated line per run of the stage (nine
                       fields, no spaces inside a field: the driver reads them
                       with ``IFS=$'\\t'`` and pastes theta0/theta1 into the run
                       record as two JSON numbers):
                       tag, N, seed1, seed2, station, kind, cfg, theta0, theta1
    (default)          human-readable dry run: N, seeds, hours, GB, gates

Nothing is launched here.

Usage:
    uv run python tools/analysis/e07_run_plan.py             # print the plan
    uv run python tools/analysis/e07_run_plan.py --list --stage 1
"""

from __future__ import annotations

import argparse
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
PLAN = os.path.join(ROOT, "runs/E07_layouts/null_plan.json")
OUT = os.path.join(ROOT, "runs/E07_layouts/run_plan.json")
REBASE_DIR = os.path.join(ROOT, "runs/E07_rebase")
G4CHECK = os.path.join(ROOT, "runs/E07_g4check/stations.json")
OVERBURDEN = os.path.join(ROOT, "runs/E07_layouts/overburden.json")
ANCHOR = os.path.join(ROOT, "runs/E07_anchor/anchor.json")
STATIONS = os.path.join(ROOT, "runs/E07_stations")
CONFIGS = os.path.join(ROOT, "experiments/configs")

# Amendment A.  N per kind, the two stations of each class.
N_TILTED = 2_000_000       # the five stations of layout (iii), incl. sw_stairs
N_UNTILTED = 1_000_000     # the three untilted stations of layout (ii)
N_ANCHOR = 2_000_000       # E08 multi-station void anchor, one per anchor station
ANCHOR_STATIONS = ("sw_stairs_15m_az61", "T00_along_t45p")

# Canonical station order -> fixed seeds.  Independent of the launch order, so
# re-ordering a stage never changes a stream: seed1 = 20261206 + i,
# seed2 = 31011 + 1009*i (unique, distinct from the E02/E03 masters 12345/
# 67890 and 31415/27182).
STATION_ORDER = (
    "sw_stairs_15m_az61",
    "T00_along_t45p",
    "T10_along_t45m",
    "T01_across_t45m",
    "T13_along_t45m",
    "T00_along_t0",
    "T03_along_t0",
    "T06_along_t0",
)
SEED1_BASE = 20261206
SEED2_BASE = 31011
SEED2_STEP = 1009

# launch order (Amendment A): sw_stairs first with no rebase, then the rest
STAGES = {
    1: ("sw_stairs_15m_az61",),
    2: ("T00_along_t45p", "T13_along_t45m", "T10_along_t45m",
        "T01_across_t45m", "T03_along_t0", "T06_along_t0", "T00_along_t0"),
}
HOUR_CAP = 40.0
GB_CAP = 20.0


def seeds_for(sid):
    i = STATION_ORDER.index(sid)
    return [SEED1_BASE + i, SEED2_BASE + SEED2_STEP * i]


def log(msg):
    print(f"[E07 plan] {msg}", flush=True)


def load_json(path, default=None):
    try:
        with open(path) as f:
            return json.load(f)
    except FileNotFoundError:
        return default


def gate_status(sid):
    """Per-station gate evidence: rebase identity, g4check, badge."""
    reb = load_json(os.path.join(REBASE_DIR, f"{sid}.json"))
    rebase = {"status": "committed" if reb is None and sid ==
              "sw_stairs_15m_az61" else "missing",
              "pass": reb is None and sid == "sw_stairs_15m_az61"}
    if reb is not None:
        g = reb.get("identity_gate") or {}
        rebase = {"status": "pass" if reb.get("pass") else "fail",
                  "pass": bool(reb.get("pass")),
                  "max_abs_dL_m": g.get("max_abs_dL_m"),
                  "n_rays": g.get("n_rays"),
                  "record": os.path.relpath(
                      os.path.join(REBASE_DIR, f"{sid}.json"), ROOT)}
    g4 = load_json(G4CHECK)
    g4s = None
    if g4:
        g4s = g4.get("stations", {}).get(sid)
    g4check = {"status": "missing", "pass": False}
    if g4s is not None:
        g4check = {"status": "pass" if g4s.get("pass") else "fail",
                   "pass": bool(g4s.get("pass")),
                   "overlaps": (g4s.get("overlaps") or {}).get("n_checks"),
                   "overlaps_bad": (g4s.get("overlaps") or {}).get("n_bad"),
                   "bar_corner_um": g4s.get("corner_max_um"),
                   "corner_fan": g4s.get("corner_fan"),
                   "chord_fan": (g4s.get("chord_fan") or {}).get("pass"),
                   "record": os.path.relpath(G4CHECK, ROOT)}
    over = load_json(OVERBURDEN, {"stations": []})
    ob = next((s for s in over.get("stations", [])
               if s["station_id"] == sid), None)
    badge = {"status": "missing"}
    if ob:
        badge = {"status": "present", "badge": ob["badge"],
                 "x_mwe": [ob["x_mwe"]["min"], ob["x_mwe"]["max"]],
                 "median_mwe": ob["x_mwe"]["median"],
                 "n_below_valid": ob["n_below_valid"],
                 "n_above_valid": ob["n_above_valid"]}
    return {"rebase": rebase, "g4check": g4check, "overburden": badge}


def build_plan():
    null_plan = json.load(open(PLAN))
    cost = null_plan["cost"]
    ms32 = float(cost["ms_per_event_at_plan_threads"])
    bpe = float(cost["bytes_per_event"])
    threads = int(cost["threads"])
    stations = {s["station_id"]: s for s in null_plan["stations"]}
    missing = [s for s in STATION_ORDER if s not in stations]
    if missing:
        raise SystemExit(f"station(s) {missing} not in {PLAN}")

    anchor = load_json(ANCHOR)
    if anchor is None:
        raise SystemExit(f"ABORT: {os.path.relpath(ANCHOR, ROOT)} missing; "
                         "run E07_ANCHOR=1 first")

    runs = []
    order = 0
    for stage in sorted(STAGES):
        for sid in STAGES[stage]:
            st = stations[sid]
            kind_n = N_TILTED if st["tilt_deg"] > 0 or \
                sid == "sw_stairs_15m_az61" else N_UNTILTED
            seeds = seeds_for(sid)
            gate = gate_status(sid)
            # sw_stairs is the committed station: its cfg is the committed
            # overlay, not a rebased station directory
            run_cfg = os.path.join("runs/E07_stations", sid, "terrain.cfg")
            if not os.path.exists(os.path.join(ROOT, run_cfg)):
                run_cfg = "configs/geometry/sw_stairs_15m_az61_full.cfg"
            cfg = run_cfg
            order += 1
            runs.append({
                "order": order, "stage": stage,
                "tag": f"E07_null_{sid}", "kind": "null",
                "station": sid, "N": int(kind_n), "seeds": seeds,
                "hours": kind_n * ms32 / 3.6e6,
                "GB": kind_n * bpe / 1e9,
                "window": st["window"], "cfg": cfg, "void_cfg": None,
                "gate": gate,
                "launchable": bool(gate["rebase"]["pass"]
                                   and gate["g4check"]["pass"]),
            })
            if sid in ANCHOR_STATIONS:
                order += 1
                vcfg = os.path.join("experiments/configs",
                                    f"E07_geom_void_anchor_{sid}.cfg")
                runs.append({
                    "order": order, "stage": stage,
                    "tag": f"E07_void_anchor_{sid}", "kind": "void_anchor",
                    "station": sid, "N": N_ANCHOR, "seeds": seeds,
                    "hours": N_ANCHOR * ms32 / 3.6e6,
                    "GB": N_ANCHOR * bpe / 1e9,
                    "window": st["window"], "cfg": cfg, "void_cfg": vcfg,
                    "void": anchor["chosen"]["centre_m"],
                    "gate": gate,
                    "launchable": bool(gate["rebase"]["pass"]
                                       and gate["g4check"]["pass"]),
                    "pairs_with": f"E07_null_{sid}",
                })

    tot_N = sum(r["N"] for r in runs)
    tot_h = sum(r["hours"] for r in runs)
    tot_GB = sum(r["GB"] for r in runs)
    per_stage = {}
    for stage in sorted(STAGES):
        rs = [r for r in runs if r["stage"] == stage]
        per_stage[str(stage)] = {
            "tags": [r["tag"] for r in rs],
            "N": sum(r["N"] for r in rs),
            "hours": sum(r["hours"] for r in rs),
            "GB": sum(r["GB"] for r in rs),
            "all_launchable": all(r["launchable"] for r in rs),
            "ungated": [r["tag"] for r in rs if not r["launchable"]],
        }
    plan = {
        "experiment": "E07", "stage": "Phase B run list (Amendment A)",
        "spec": "experiments/specs/E07_multistation.md (Amendment A)",
        "review": "experiments/reviews/E07_r1.md",
        "role": "closure only: per-station validation of r0 (frame, rebase, "
                "window, overburden) + per-station K/M and the normalisation "
                "k; the reference map is the surrogate r0 (E07_r1 PI decision)",
        "runs": runs,
        "stages": per_stage,
        "totals": {"N": int(tot_N), "hours": tot_h, "GB": tot_GB,
                   "threads": threads, "ms_per_event": ms32,
                   "hour_cap": HOUR_CAP, "gb_cap": GB_CAP,
                   "fits_cap": bool(tot_h <= HOUR_CAP and tot_GB <= GB_CAP)},
        "cost_source": cost["source"],
        "seeds": {
            "rule": "seed1 = 20261206 + i, seed2 = 31011 + 1009*i, i = index "
                    "in STATION_ORDER; anchor runs reuse their null's master "
                    "seeds exactly (paired prefix, E02 §A.5)",
            "station_order": list(STATION_ORDER),
            "per_station": {sid: seeds_for(sid) for sid in STATION_ORDER},
        },
        "anchor": {
            "record": os.path.relpath(ANCHOR, ROOT),
            "void_size_m": anchor["void"]["size_m"],
            "void_yaw_deg": anchor["void"]["yaw_deg"],
            "centre_local_m": anchor["chosen"]["centre_m"],
            "stereo_deg": anchor["chosen"]["stereo_deg"],
            "cover_m": anchor["chosen"]["cover_m"],
            "views": {s: {"X_mwe": v["X_mwe"], "distance_m": v["distance_m"]}
                      for s, v in anchor["chosen"]["views"].items()},
        },
    }
    return plan


def record_seeds(plan):
    """Copy the fixed seeds into the committed station configs (durability).

    ``runs/`` is not committed, so the run plan alone would not carry the
    seeds across a fresh clone; the per-station configs are.  A run's seeds
    are the station's seeds (the anchor reuses its null's master seeds).
    """
    for sid in STATION_ORDER:
        p = os.path.join(CONFIGS, f"E07_{sid}.json")
        if not os.path.exists(p):
            continue
        cfg = json.load(open(p))
        cfg.setdefault("e07", {})["seeds"] = seeds_for(sid)
        cfg["e07"]["seeds_rule"] = ("paired prefix: an anchor run reuses its "
                                    "station null's master seeds (E02 A.5)")
        cfg["e07"]["run_tags"] = [r["tag"] for r in plan["runs"]
                                  if r["station"] == sid]
        with open(p, "w") as f:
            json.dump(cfg, f, indent=2)
            f.write("\n")


def check(plan, stage=None):
    problems = []
    seeds = {}
    for r in plan["runs"]:
        if stage is not None and r["stage"] != stage:
            continue
        if not r["launchable"]:
            problems.append(f"{r['tag']}: gate not passed "
                            f"(rebase {r['gate']['rebase']['status']}, "
                            f"g4check {r['gate']['g4check']['status']})")
        if not os.path.exists(os.path.join(ROOT, r["cfg"])):
            problems.append(f"{r['tag']}: station cfg {r['cfg']} missing")
        if r["void_cfg"] and not os.path.exists(
                os.path.join(ROOT, r["void_cfg"])):
            problems.append(f"{r['tag']}: void cfg {r['void_cfg']} missing")
        key = tuple(r["seeds"])
        if key in seeds:
            prev = seeds[key]
            paired = (r.get("pairs_with") == prev["tag"] or
                      prev.get("pairs_with") == r["tag"])
            if not paired:
                problems.append(f"seed reuse {key}: {prev['tag']} and "
                                f"{r['tag']} are not a null/anchor pair")
        seeds[key] = r
        if not (isinstance(r["seeds"], list) and len(r["seeds"]) == 2):
            problems.append(f"{r['tag']}: seeds {r['seeds']}")
    for stage_no, s in plan["stages"].items():
        if stage is not None and int(stage_no) != stage:
            continue
        for tag in s["tags"]:
            r = next(x for x in plan["runs"] if x["tag"] == tag)
            if r["kind"] == "void_anchor":
                null = next(x for x in plan["runs"]
                            if x["tag"] == r["pairs_with"])
                if null["seeds"] != r["seeds"]:
                    problems.append(f"{tag}: anchor seeds != null seeds")
    if not plan["totals"]["fits_cap"]:
        problems.append(f"plan needs {plan['totals']['hours']:.1f} h > cap")
    return problems


def print_plan(plan, stage=None):
    print(f"E07 Phase B (Amendment A) — {len(plan['runs'])} Geant4 runs, "
          f"{plan['totals']['N'] / 1e6:.0f}e6 events")
    print(f"  cost {plan['totals']['ms_per_event']:.2f} ms/event at "
          f"{plan['totals']['threads']} threads ({plan['cost_source']})")
    hdr = (f"  {'#':>2} {'stage':>5} {'tag':<34} {'kind':<12} {'N':>8} "
           f"{'seeds':>16} {'h':>5} {'GB':>5}  gates")
    print(hdr)
    for r in plan["runs"]:
        if stage is not None and r["stage"] != stage:
            continue
        g = r["gate"]
        gates = (f"rebase {g['rebase']['status']}, "
                 f"g4check {g['g4check']['status']}, "
                 f"badge {g['overburden'].get('badge', 'missing')}")
        print(f"  {r['order']:>2} {r['stage']:>5} {r['tag']:<34} "
              f"{r['kind']:<12} {r['N'] / 1e6:>7.1f}e6 "
              f"{r['seeds'][0]}/{r['seeds'][1]:<6} {r['hours']:5.2f} "
              f"{r['GB']:5.2f}  {gates}")
    for s, d in plan["stages"].items():
        if stage is not None and int(s) != stage:
            continue
        print(f"  stage {s}: {len(d['tags'])} runs, {d['N'] / 1e6:.0f}e6 "
              f"events, {d['hours']:.1f} h, {d['GB']:.2f} GB"
              + ("" if d["all_launchable"]
                 else f"  UNGATED: {', '.join(d['ungated'])}"))
    print(f"  total: {plan['totals']['N'] / 1e6:.0f}e6 events, "
          f"{plan['totals']['hours']:.1f} h, {plan['totals']['GB']:.2f} GB "
          f"(cap {HOUR_CAP:.0f} h / {GB_CAP:.0f} GB) -> "
          f"{'fits' if plan['totals']['fits_cap'] else 'OVER CAP'}")
    if plan.get("anchor"):
        a = plan["anchor"]
        print(f"  anchor: L = {a['void_size_m'][0]:g} m at "
              f"{[round(v, 2) for v in a['centre_local_m']]} m (local), "
              f"stereo {a['stereo_deg']:.1f} deg, cover "
              f"{a['cover_m']['above']:.1f}/{a['cover_m']['below']:.1f} m")
    print(f"  seeds: {plan['seeds']['rule']}")


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", default=PLAN)
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--stage", type=int, default=None, choices=(1, 2))
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--no-write", action="store_true")
    args = ap.parse_args()

    plan = build_plan()
    if not args.no_write:
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        with open(args.out, "w") as f:
            json.dump(plan, f, indent=1)
        record_seeds(plan)
        log(f"wrote {os.path.relpath(args.out, ROOT)} (seeds also recorded in "
            "experiments/configs/E07_*.json)")

    if args.check:
        problems = check(plan, args.stage)
        for p in problems:
            print(f"  ABORT: {p}")
        if problems:
            return 1
        print(f"  gates OK for stage {args.stage or 'all'}")
        return 0
    if args.list:
        for r in plan["runs"]:
            if args.stage is not None and r["stage"] != args.stage:
                continue
            cfg = r["void_cfg"] or r["cfg"]
            # Two fields, each one bare number: the driver reads them with
            # IFS=$'\t' into th0/th1 and writes "[th0, th1]" into the record.
            # A single "0 57" field silently emptied th1 and made the record
            # JSON invalid (the stage-1/stage-2 record-step bug, Task 55).
            th0 = f"{r['window']['theta_min_deg']:g}"
            th1 = f"{r['window']['theta_max_deg']:g}"
            print("\t".join([r["tag"], str(r["N"]), str(r["seeds"][0]),
                             str(r["seeds"][1]), r["station"], r["kind"], cfg,
                             th0, th1]))
        return 0
    print_plan(plan, args.stage)
    return 0


if __name__ == "__main__":
    sys.exit(main())

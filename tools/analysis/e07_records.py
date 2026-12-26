#!/usr/bin/env python3
"""E07 Phase B — append the schema-checked run records the driver lost.

The 10 Amendment-A Geant4 runs finished (stage 1 + stage 2, 2026-12-07/08) but
``scripts/run_e07.sh`` did not record any of them.  Root cause: the run list
printed by ``e07_run_plan.py --list`` carried the theta window as ONE
space-separated field (``"0 81"``), the driver read it with ``IFS=$'\\t'`` into
``th0 th1`` so ``th1`` was empty, and the record's params JSON became
``"window_theta": [0 81, ]`` — invalid (``JSONDecodeError: Expecting ','
delimiter``), so ``record_schema_check`` rejected every record.  Fixed at the
source in ``e07_run_plan.py`` (two tab-separated fields) and regression-tested
in ``tests/test_e07_closure.py``.

This tool reconstructs each lost record from the run's own artifacts — the
per-run log (exact command, threads, seeds, wall time, rc), the Geant4
``summary.txt`` (events, exposure), the output file, and the station/void cfg —
and appends it with the driver's schema.  It is idempotent (a run_id already in
``experiments/results.jsonl`` is never appended twice) and takes ``flock`` on
the results file.

usage:
    uv run python tools/analysis/e07_records.py            # append (dry-run: --dry)
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import math
import os
import re
import socket
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "tools/analysis"))
from disk_radius import read_disk_radius_m  # noqa: E402

RESULTS = os.path.join(ROOT, "experiments/results.jsonl")
LOGS = os.path.join(ROOT, "experiments/logs")
PLAN = os.path.join(ROOT, "runs/E07_layouts/run_plan.json")

TAGS = ("E07_null_sw_stairs_15m_az61", "E07_void_anchor_sw_stairs_15m_az61",
        "E07_null_T00_along_t45p", "E07_void_anchor_T00_along_t45p",
        "E07_null_T13_along_t45m", "E07_null_T10_along_t45m",
        "E07_null_T01_across_t45m", "E07_null_T03_along_t0",
        "E07_null_T06_along_t0", "E07_null_T00_along_t0")

REQUIRED = ("run_id", "exp_id", "timestamp", "hardware", "params", "metrics",
            "duration_sec", "status", "notes")
HARDWARE = ("host", "threads_per_run")
METRICS = ("events_generated", "exposure", "output_bytes")

START = re.compile(r"^(\S+) START (\S+) N=(\d+) threads=(\d+) "
                   r"seeds=(\d+)/(\d+) (.+)$")
END = re.compile(r"^(\S+) END (\S+) duration=(\d+)s rc=(-?\d+)$")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_log(tag):
    """(start, end) dicts of the driver's START/END lines for one run."""
    start = end = None
    with open(os.path.join(LOGS, f"{tag}.log"), errors="replace") as f:
        for line in f:
            m = START.match(line.strip())
            if m and m.group(2) == tag:
                start = {"time": m.group(1), "n": int(m.group(3)),
                         "threads": int(m.group(4)),
                         "seeds": [int(m.group(5)), int(m.group(6))],
                         "command": m.group(7).strip()}
            m = END.match(line.strip())
            if m and m.group(2) == tag:
                end = {"time": m.group(1), "duration_s": int(m.group(3)),
                       "rc": int(m.group(4))}
    if start is None or end is None:
        raise SystemExit(f"{tag}: no START/END pair in experiments/logs/"
                         f"{tag}.log")
    return start, end


def read_summary(tag):
    """events generated and equivalent exposure from the Geant4 summary."""
    path = os.path.join(ROOT, "runs", tag, "sim/rock.root.summary.txt")
    ev = exp = None
    with open(path) as f:
        for line in f:
            if line.startswith("events generated"):
                ev = int(line.split()[2])
            elif line.startswith("equivalent exposure"):
                exp = float(line.split()[2])
    if ev is None or exp is None:
        raise SystemExit(f"{tag}: summary.txt lacks events/exposure")
    return ev, exp


def build(tag, plan, now):
    """One record in the driver's schema, with paths and checksums."""
    run = next(r for r in plan["runs"] if r["tag"] == tag)
    start, end = read_log(tag)
    events, exposure = read_summary(tag)
    if events != start["n"] or events != run["N"]:
        raise SystemExit(f"{tag}: events {events} != log {start['n']} != "
                         f"plan {run['N']}")
    if start["seeds"] != list(run["seeds"]):
        raise SystemExit(f"{tag}: seeds {start['seeds']} != plan {run['seeds']}")
    sim_rel = f"runs/{tag}/sim/rock.root"
    sim = os.path.join(ROOT, sim_rel)
    if end["rc"] != 0 or not os.path.exists(sim):
        raise SystemExit(f"{tag}: rc {end['rc']} or missing {sim_rel}")
    artifacts = {}
    for rel in (sim_rel, sim_rel + ".summary.txt", sim_rel + ".meta.json",
                f"runs/{tag}/sim/run.mac",
                f"experiments/configs/{tag}.mac"):
        p = os.path.join(ROOT, rel)
        artifacts[rel] = {"sha256": sha256(p), "bytes": os.path.getsize(p)}
    # the geometry the run used (both the null and its anchor share it)
    geo = run["cfg"]
    if geo.startswith("runs/E07_stations/"):
        sdir = os.path.dirname(os.path.join(ROOT, geo))
    else:
        sdir = os.path.join(ROOT, "data/geometry/sw_stairs_15m_az61")
    station_sha = None
    st = os.path.join(sdir, "station.json")
    if os.path.exists(st):
        station_sha = json.load(open(st)).get("sha256")
        for name, h in station_sha.items():
            rel = os.path.relpath(os.path.join(sdir, name), ROOT)
            artifacts[rel] = {"sha256": h, "bytes": os.path.getsize(
                os.path.join(ROOT, rel))}
    else:                       # the committed sw_stairs products (no rebase)
        for rel in (geo, "data/geometry/sw_stairs_15m_az61/"
                         "detector_bars.csv"):
            p = os.path.join(ROOT, rel)
            artifacts[rel] = {"sha256": sha256(p),
                              "bytes": os.path.getsize(p)}
    if run["void_cfg"]:
        p = os.path.join(ROOT, run["void_cfg"])
        artifacts[run["void_cfg"]] = {"sha256": sha256(p),
                                      "bytes": os.path.getsize(p)}
    params = {
        "generator": "standard-rock", "station": run["station"],
        "kind": run["kind"],
        "window_theta": [run["window"]["theta_min_deg"],
                         run["window"]["theta_max_deg"]],
        "window_phi": [run["window"]["phi_min_deg"],
                       run["window"]["phi_max_deg"]],
        "emin_gev": 7.4499,
        "disk_radius_m": read_disk_radius_m(sim_rel),
        "station_cfg": run["void_cfg"] or run["cfg"],
        "geometry_cfg": run["cfg"],
        "void_cfg": run["void_cfg"],
        "threads": start["threads"],
        "seeds": list(run["seeds"]),
        "seed_pairing": "anchor run reuses its station null's master seeds "
                        "(paired prefix, E02 A.5)",
        "purpose": f"E07 B {run['kind']} (Amendment A)",
        "command": start["command"],
        "events": events, "geant4": "11.4.3", "stage": "launch",
    }
    notes = (f"scripts/run_e07.sh launch {tag}, rc 0. Record backfilled from "
             f"the run's own artifacts by tools/analysis/e07_records.py: the "
             f"driver's record step failed its schema check for every "
             f"Amendment-A run because e07_run_plan.py --list emitted the theta "
             f"window as one space-separated field (invalid JSON "
             f"\"[0 81, ]\"); fixed at the source, the Geant4 runs themselves "
             f"are unaffected (the sim received \"--window-theta 0 81\").")
    return {
        "run_id": tag, "exp_id": "E07", "timestamp": end["time"],
        "hardware": {"host": socket.gethostname(),
                     "threads_per_run": start["threads"],
                     "threads": start["threads"]},
        "params": params,
        "metrics": {"events_generated": events, "exposure": exposure,
                    "output_bytes": os.path.getsize(sim),
                    "wall_sec": end["duration_s"],
                    "us_per_event_at_threads": 1e6 * end["duration_s"] / events,
                    "reco_tracks": None,
                    "final_theta_max_deg": run["window"]["theta_max_deg"]},
        "duration_sec": end["duration_s"], "status": "ok", "notes": notes,
        "started_utc": start["time"],
        "artifacts": artifacts,
        "station_sha256": station_sha,
        "record_source": "backfilled (Task 55) from log/summary/cfg; the "
                         "driver record step was broken, see notes",
    }


def check_schema(rec):
    """The driver's record_schema_check, literally."""
    missing = [k for k in REQUIRED if k not in rec]
    if missing:
        raise SystemExit(f"record is missing {missing}")
    for k in HARDWARE:
        if k not in rec["hardware"]:
            raise SystemExit(f"record hardware is missing {k}")
    for k in METRICS:
        if k not in rec["metrics"]:
            raise SystemExit(f"record metrics is missing {k}")
    json.dumps(rec)                     # must be serialisable and finite
    lo = math.isfinite(float(rec["metrics"]["exposure"]))
    if not lo:
        raise SystemExit("record exposure is not finite")
    return True


def existing_ids():
    ids = set()
    if os.path.exists(RESULTS):
        with open(RESULTS) as f:
            for line in f:
                line = line.strip()
                if line:
                    ids.add(json.loads(line).get("run_id"))
    return ids


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry", action="store_true", help="print, do not append")
    args = ap.parse_args(argv)
    plan = json.load(open(PLAN))
    done = existing_ids()
    now = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
    recs = []
    for tag in TAGS:
        if tag in done:
            print(f"  {tag}: already recorded, skipped")
            continue
        rec = build(tag, plan, now)
        check_schema(rec)
        recs.append(rec)
        print(f"  {tag}: ok, {rec['duration_sec']} s, N="
              f"{rec['metrics']['events_generated']}, exposure "
              f"{rec['metrics']['exposure']:.1f} s, "
              f"{rec['params']['threads']} threads")
    if not recs:
        print("nothing to append")
        return 0
    if args.dry:
        print(json.dumps(recs[0], indent=1))
        print(f"DRY: would append {len(recs)} records")
        return 0
    import fcntl
    with open(RESULTS, "a") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        for rec in recs:
            f.write(json.dumps(rec) + "\n")
        f.flush()
        fcntl.flock(f, fcntl.LOCK_UN)
    print(f"appended {len(recs)} records to experiments/results.jsonl")
    return 0


if __name__ == "__main__":
    sys.exit(main())

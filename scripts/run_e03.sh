#!/usr/bin/env bash
# E03 — void location scan (single station): dry run, pilot, launch driver.
#
# Spec: experiments/specs/E03_location_scan.md.  The plan (void centres from
# the E06 ray tracer, cover checks, window margins, N sizing, budget) is
# computed by tools/analysis/e03_plan.py and written to runs/E03_plan/plan.json.
#
# Modes
#   scripts/run_e03.sh                     dry run: plan, cover checks, budget
#   E03_G4CHECK=1 scripts/run_e03.sh       g4check chord tests (1x1x6, rotated)
#   E03_PILOT=1   scripts/run_e03.sh       pilot (<= 15 min at 8 threads)
#   E03_ALLOW_LAUNCH=1 scripts/run_e03.sh  the full runs (only after review)
#
# The sim is built in sim/build_e03/ (a separate build directory): the S01/E02
# drivers use build/sim/megiddo_sim and must not be disturbed.
#
# Usage of the committed binary is by absolute path from the repo root; every
# run gets its own runs/E03_<tag>/ directory, macro, log and record.
set -o pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT}"

# Geant4 environment (11.4.3 + data libraries); required by the sim and g4check
if [ -z "${G4ENSDFSTATEDATA:-}" ]; then
  # shellcheck disable=SC1091
  source scripts/g4env.sh || { echo "ABORT: cannot set up the Geant4 env" >&2; exit 2; }
fi

SIM=${SIM:-sim/build_e03/megiddo_sim}
OLD_SIM=${OLD_SIM:-build/sim/megiddo_sim}   # pre-E03 binary, S01/E02 drivers
G4CHECK=${G4CHECK:-tools/geometry/g4check/build_e03/g4check}
BASE_CFG=configs/geometry/sw_stairs_15m_az61_full.cfg
PLAN=runs/E03_plan/plan.json
RESULTS=experiments/results.jsonl
THREADS=${THREADS:-32}
PILOT_THREADS=${PILOT_THREADS:-8}
PILOT_N=${PILOT_N:-6000}
BIT_N=${BIT_N:-2000}
DISK_R=2.0
OUTSIDE=vacuum
SEEDS="31415 27182"       # default (pilot + anchor pair); per-run override via RUN_SEEDS
SEEDS_W25="73311 90210"   # _w25 nested pair, distinct from the anchor pair (E03_r1 issue 1)
CAP_H=30
CAP_GB=20
PLAN_THREADS=${PLAN_THREADS:-32}   # budget/plan thread count (caps are quoted at 32)
MS_REF=4.06            # E02 measured ms/event at 32 threads (theta <= 17 deg)

PLAN_ARGS=()
if [ -f "runs/E03_pilot/timings.json" ]; then
  MS_WIN=$(uv run --quiet python -c 'import json;d=json.load(open("runs/E03_pilot/timings.json"));print(d.get("ms_per_event_window") or "")')
  MS_NULL=$(uv run --quiet python -c 'import json;d=json.load(open("runs/E03_pilot/timings.json"));print(d.get("ms_per_event_null") or "")')
  if [ -n "${MS_WIN}" ]; then
    PLAN_ARGS+=(--ms-per-event "${MS_WIN}")
    echo "using pilot-measured ${MS_WIN} ms/event at 32 threads (window runs)"
  fi
  if [ -n "${MS_NULL}" ]; then
    PLAN_ARGS+=(--ms-null "${MS_NULL}")
    echo "using pilot-measured ${MS_NULL} ms/event at 32 threads (null60)"
  fi
fi

mkdir -p experiments/configs experiments/logs experiments/pids

# ------------------------------------------------------------------ helpers
record_schema_check() {   # validate a JSON record before appending it
  uv run --quiet python - "$1" <<'PY'
import json, sys
rec = json.loads(sys.argv[1])
req = ["run_id", "exp_id", "timestamp", "hardware", "params", "metrics",
       "duration_sec", "status", "notes"]
missing = [k for k in req if k not in rec]
if missing:
    raise SystemExit(f"record is missing {missing}")
for k in ("host", "threads_per_run"):
    if k not in rec["hardware"]:
        raise SystemExit(f"record hardware is missing {k}")
for k in ("events_generated", "exposure", "output_bytes"):
    if k not in rec["metrics"]:
        raise SystemExit(f"record metrics is missing {k}")
if "threads" not in rec["params"]:
    raise SystemExit("record params is missing threads")
print(json.dumps(rec))
PY
}

append_record() {         # append_record <run_id> <params_json> <events> <exposure> <bytes> <dur> <status> <rc> <stage> <seeds_json>
  local rec
  rec=$(uv run --quiet python - "$@" <<'PY'
import datetime as dt, json, socket, sys
(tag, params, events, exposure, size, dur, status, rc, stage, seeds) = sys.argv[1:11]
p = json.loads(params)
p.update({"events": int(events) if events not in ("-", "") else p.get("events"),
          "seeds": json.loads(seeds), "geant4": "11.4.3", "stage": stage})
rec = {"run_id": tag, "exp_id": "E03",
       "timestamp": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
       "hardware": {"host": socket.gethostname(),
                    "threads_per_run": int(p.get("threads", 0))},
       "params": p,
       "metrics": {"events_generated": int(events) if events not in ("-", "") else None,
                   "exposure": float(exposure) if exposure not in ("-", "") else None,
                   "output_bytes": int(size) if size not in ("-", "") else None},
       "duration_sec": int(dur), "status": status,
       "notes": f"scripts/run_e03.sh {stage} {tag}, sim rc {rc}"}
print(json.dumps(rec))
PY
)
  local checked
  if ! checked=$(record_schema_check "${rec}"); then
    echo "ERROR: E03 record for ${1} failed the schema check; not appended" >&2
    return 1
  fi
  echo "${checked}" >> "${RESULTS}"
}

run_sim() {               # run_sim <tag> <N> <params_json> [mac extra args...]
                          # seeds: RUN_SEEDS ("s1 s2"), default SEEDS
  local tag="$1" n="$2" params="$3"; shift 3
  local seeds="${RUN_SEEDS:-${SEEDS}}"
  local seeds_json="[${seeds// /, }]"
  local outdir="runs/${tag}"
  local mac="experiments/configs/${tag}.mac"
  local log="experiments/logs/${tag}.log"
  local out="${outdir}/sim/rock.root"
  local sim="${RUN_SIM:-${SIM}}"
  local th="${THREADS}"
  case "${tag}" in E03_pilot_*|E03_bit_*|E03_smoke_*) th="${PILOT_THREADS}" ;; esac
  local ni=${n%.*}
  local progress=$(( ni / 10 > 5000 ? ni / 10 : 5000 ))
  mkdir -p "${outdir}/sim"
  sed -e "s|^/random/setSeeds .*|/random/setSeeds ${seeds}|" \
      -e "s|^/run/beamOn .*|/run/beamOn ${ni}|" \
      -e "s|^/run/printProgress .*|/run/printProgress ${progress}|" \
      sim/macros/production.mac > "${mac}"
  cp "${mac}" "${outdir}/sim/run.mac"
  local -a cmd=("${sim}" "${BASE_CFG}" "${mac}" -t "${th}" --out "${out}")
  cmd+=("$@")
  local cmdstr="${cmd[*]}"
  echo "$(date -u +%FT%TZ) START ${tag} N=${n} threads=${th} seeds=${seeds}: ${cmdstr}" >> "${log}"
  local t0=$(date +%s) rc=0
  if [ "${STAGE:-}" = "launch" ]; then
    # launch stage: nohup in the background, isolated PID file per run
    nohup "${cmd[@]}" >> "${log}" 2>&1 &
    local pid=$!
    echo "${pid}" > "experiments/pids/${tag}.pid"
    echo "$(date -u +%FT%TZ) PID ${tag} ${pid}" >> "${log}"
    wait "${pid}" || rc=$?
  else
    "${cmd[@]}" >> "${log}" 2>&1
    rc=$?
  fi
  local dur=$(( $(date +%s) - t0 ))
  local events="-" exposure="-" size="-" status="error"
  if [ ${rc} -eq 0 ] && [ -f "${out}" ]; then
    status="ok"
    events=$(awk '/^events generated/{print $3}' "${out}.summary.txt")
    exposure=$(awk '/^equivalent exposure/{print $3}' "${out}.summary.txt")
    size=$(stat -c %s "${out}")
  fi
  echo "$(date -u +%FT%TZ) END ${tag} status=${status} duration=${dur}s rc=${rc}" >> "${log}"
  local params_full
  params_full=$(uv run --quiet python - "${params}" "${th}" "${BASE_CFG}" "${cmdstr}" <<'PY'
import json, sys
p = json.loads(sys.argv[1])
p.update({"threads": int(sys.argv[2]), "config": sys.argv[3],
          "command": sys.argv[4]})
print(json.dumps(p))
PY
)
  append_record "${tag}" "${params_full}" "${events}" "${exposure}" "${size}" \
      "${dur}" "${status}" "${rc}" "${STAGE:-pilot}" "${seeds_json}"
  echo "  ${tag}: status=${status} ${dur}s  N=${events} T=${exposure} s"
}

write_cfg() {              # write_cfg <name> <extra cfg lines>
  local name="$1"; shift
  { cat "${BASE_CFG}"; printf '%s\n' "$@"; } > "experiments/configs/${name}.cfg"
}

# ------------------------------------------------------------------- plan
echo "=== E03 plan (tools/analysis/e03_plan.py) ==="
uv run --quiet python tools/analysis/e03_plan.py --out "${PLAN}" \
    --threads "${PLAN_THREADS}" --hours-cap "${CAP_H}" --gb-cap "${CAP_GB}" \
    "${PLAN_ARGS[@]}" || exit 2

# cfg files for every planned void (the sim and g4check both read them) plus
# the two geometry tests
uv run --quiet python - "${PLAN}" "${BASE_CFG}" <<'PY'
import json, os, sys
plan = json.load(open(sys.argv[1]))
base = open(sys.argv[2]).read()
made = set()
for run in plan["recommended"]["runs"]:
    v = run.get("void")
    if not v:
        continue
    tag = run["tag"].replace("E03_void_", "")
    name = f"E03_geom_{tag}"
    if name in made:
        continue
    made.add(name)
    lines = ["", "# E03 anchor void (scripts/run_e03.sh)",
             "void_shape = box",
             "void_size_xyz_m = " + " ".join(f"{s:g}" for s in v["size_m"]),
             "void_center_m = " + " ".join(f"{c:.6f}" for c in v["centre_m"]),
             "void_rot_deg = %g" % v.get("rot_deg", 61),
             "void_material = %s" % v.get("material", "G4_AIR")]
    path = os.path.join("experiments/configs", name + ".cfg")
    with open(path, "w") as f:
        f.write(base + "\n".join(lines) + "\n")
    print("wrote", path)
PY

if [ "${E03_ALLOW_LAUNCH:-0}" != "1" ] && [ "${E03_PILOT:-0}" != "1" ] \
   && [ "${E03_G4CHECK:-0}" != "1" ]; then
  cat <<'EOF'

NOT LAUNCHED (dry run).  The plan above is the deliverable of this task.
  E03_G4CHECK=1   run the g4check chord tests for the 1x1x6 and rotated boxes
  E03_PILOT=1     run the pilot (bit identity, window normalisation, nested)
  E03_ALLOW_LAUNCH=1  launch the recommended run list (needs PI approval)
EOF
  exit 0
fi

if [ "${E03_G4CHECK:-0}" = "1" ]; then
  echo "=== g4check chord tests ==="
  STAGE=pilot
  mkdir -p runs/E03_g4check
  write_cfg E03_geom_chimney_1x1x6 \
      "void_shape = box" "void_size_xyz_m = 1 1 6" \
      "void_center_m = 0 0 14.600919690150668" "void_rot_deg = 61" \
      "void_material = G4_AIR"
  write_cfg E03_geom_rot \
      "void_shape = box" "void_size_xyz_m = 1 1 6" \
      "void_center_m = 0 0 14.600919690150668" "void_rot_xyz_deg = 20 0 61" \
      "void_material = G4_AIR"
  write_cfg E03_geom_cube_L3 \
      "void_shape = box" "void_size_m = 3" \
      "void_center_m = 0 0 14.600919690150668" "void_rot_deg = 61" \
      "void_material = G4_AIR"
  for c in E03_geom_chimney_1x1x6 E03_geom_rot E03_geom_cube_L3; do
    uv run --quiet python tools/geometry/g4check/check_void_chord.py \
        --cfg "experiments/configs/${c}.cfg" --g4check "$(realpath "${G4CHECK}")" \
        -o "runs/E03_g4check/${c}.json" \
        || echo "  WARNING: ${c} chord check failed"
  done
fi

if [ "${E03_PILOT:-0}" = "1" ]; then
  echo "=== pilot (${PILOT_THREADS} threads) ==="
  STAGE=pilot
  mkdir -p runs/E03_pilot
  # 1. bit identity: the untouched default path of the old and the new binary
  RUN_SIM="${OLD_SIM}" run_sim E03_bit_old "${BIT_N}" \
      '{"generator": "standard", "purpose": "bit-identity A (pre-E03 binary)"}'
  run_sim E03_bit_new "${BIT_N}" \
      '{"generator": "standard", "purpose": "bit-identity B (E03 binary, default window)"}'
  uv run --quiet python tools/analysis/ntuple_bitcompare.py \
      runs/E03_bit_old/sim/rock.root runs/E03_bit_new/sim/rock.root \
      | tee runs/E03_pilot/bitcompare.txt
  grep -q "BIT-IDENTICAL" runs/E03_pilot/bitcompare.txt || {
    echo "ABORT: the default generator is no longer bit-identical" >&2; exit 3; }

  # 2. window normalisation + nested window (same geometry, same seeds)
  run_sim E03_pilot_full "${PILOT_N}" \
      '{"generator": "standard", "window": null, "theta_max_deg": 60,
        "purpose": "full-sky sample for the window normalisation test"}' \
      --theta-max 60 --disk-radius "${DISK_R}" --outside-air "${OUTSIDE}"
  run_sim E03_pilot_narrow "${PILOT_N}" \
      '{"generator": "windowed", "window_theta_deg": [20, 50],
        "window_phi_deg": [90, 200],
        "purpose": "anchor-style window"}' \
      --window-theta "20 50" --window-phi "90 200" \
      --disk-radius "${DISK_R}" --outside-air "${OUTSIDE}"
  run_sim E03_pilot_wide "${PILOT_N}" \
      '{"generator": "windowed", "window_theta_deg": [15, 55],
        "window_phi_deg": [85, 205],
        "purpose": "nested-window variant (+5 deg)"}' \
      --window-theta "15 55" --window-phi "85 205" \
      --disk-radius "${DISK_R}" --outside-air "${OUTSIDE}"

  uv run --quiet python tools/analysis/e03_pilot_check.py \
      --full runs/E03_pilot_full/sim/rock.root \
      --narrow runs/E03_pilot_narrow/sim/rock.root \
      --wide runs/E03_pilot_wide/sim/rock.root \
      -o runs/E03_pilot/pilot.json

  # 3. cover-check smoke runs (1 event per anchor: the sim must accept them)
  uv run --quiet python - "${PLAN}" > runs/E03_pilot/smoke.list <<'PY'
import json, sys
plan = json.load(open(sys.argv[1]))
for a in plan["anchors"]:
    print(a["tag"], " ".join(f"{c:.6f}" for c in a["centre_m"]))
PY
  while read -r tag cxyz; do
    write_cfg "E03_geom_${tag}" "void_shape = box" "void_size_xyz_m = 3 3 3" \
        "void_center_m = ${cxyz}" "void_rot_deg = 61" "void_material = G4_AIR"
    run_sim "E03_smoke_${tag}" 100 \
        "{\"generator\": \"standard\", \"void\": {\"tag\": \"${tag}\",
          \"size_m\": [3,3,3], \"centre_m\": [${cxyz// /, }], \"rot_deg\": 61},
          \"purpose\": \"cover-check smoke (100 events)\"}" \
        --void-shape box --void-size-xyz "3 3 3" --void-center "${cxyz}" \
        --void-rot 61 --disk-radius "${DISK_R}" --outside-air "${OUTSIDE}"
  done < runs/E03_pilot/smoke.list

  # 4. timing summary (feeds the plan's budget numbers)
  uv run --quiet python - <<'PY'
import json, glob, os, re
rows = {}
for log in glob.glob("experiments/logs/E03_pilot_*.log"):
    tag = os.path.basename(log)[:-4]
    txt = open(log).read()
    m = re.search(r"START .* N=(\d+)", txt)
    e = re.search(r"END .* duration=(\d+)s", txt)
    if not (m and e):
        continue
    n, dur = int(m.group(1)), int(e.group(1))
    rows[tag] = {"N": n, "seconds": dur,
                 "ms_per_event": dur * 1000.0 / n,
                 "ms_per_event_32t": dur * 1000.0 / n * 8.0 / 32.0}
ok = [r for k, r in rows.items() if "full" in k or "narrow" in k]
worst = max((r["ms_per_event_32t"] for r in ok), default=None)
win = [r["ms_per_event_32t"] for k, r in rows.items()
       if "narrow" in k or "wide" in k]
win_mean = (sum(win) / len(win)) if win else None
null = [r["ms_per_event_32t"] for k, r in rows.items() if k.endswith("_full")]
out = {"runs": rows, "ms_per_event_worst": worst,
       "ms_per_event_window": max(win) if win else None,
       "ms_per_event_window_mean": win_mean,
       "ms_per_event_null": (sum(null) / len(null)) if null else None,
       "note": "wall ms/event at 8 threads scaled to 32 threads; feeds "
               "e03_plan.py --ms-per-event (window runs) and --ms-null (the "
               "theta <= 60 deg null)"}
json.dump(out, open("runs/E03_pilot/timings.json", "w"), indent=2)
print(json.dumps(out, indent=2))
PY
fi

if [ "${E03_ALLOW_LAUNCH:-0}" = "1" ]; then
  echo "=== LAUNCH (${THREADS} threads) ==="
  STAGE=launch
  BUDGET=runs/E03_plan/budget.txt
  uv run --quiet python - "${PLAN}" > "${BUDGET}" <<'PY'
import json, sys
b = json.load(open(sys.argv[1]))["recommended"]
print(round(b["hours"], 2), round(b["GB"], 3))
PY
  read -r H GB < "${BUDGET}"
  echo "  budget: ${H} h at 32 threads, ${GB} GB (caps ${CAP_H} h / ${CAP_GB} GB)"
  awk -v h="${H}" -v c="${CAP_H}" 'BEGIN{exit !(h>c)}' && {
    echo "ABORT: the plan exceeds the ${CAP_H} h cap" >&2; exit 2; }
  awk -v g="${GB}" -v c="${CAP_GB}" 'BEGIN{exit !(g>c)}' && {
    echo "ABORT: the plan exceeds the ${CAP_GB} GB cap" >&2; exit 2; }
  echo "$$" > experiments/pids/E03_driver.pid
  uv run --quiet python - "${PLAN}" > runs/E03_plan/launch.list <<'PY'
import json, sys
plan = json.load(open(sys.argv[1]))
for r in plan["recommended"]["runs"]:
    v = r.get("void")
    w = r["window"]
    params = {"generator": "standard" if r["kind"] == "null" else "windowed",
              "window": w if r["kind"] != "null" else None,
              "window_theta_deg": [w["theta_min_deg"], w["theta_max_deg"]],
              "window_phi_deg": [w["phi_min_deg"], w["phi_max_deg"]],
              "void": v, "disk_radius_m": 2.0, "outside_air_material": "vacuum",
              "purpose": f"E03 {r['kind']} run"}
    if r["kind"] == "void":
        params["paired_reference"] = r["tag"].replace("E03_void_", "E03_ref_")
    fields = [r["tag"], str(int(r["N"])), r["kind"],
              " ".join(str(s) for s in r["seeds"]),
              f"{w['theta_min_deg']:g}", f"{w['theta_max_deg']:g}",
              f"{w['phi_min_deg']:g}", f"{w['phi_max_deg']:g}",
              ("none" if not v else " ".join(f"{c:.6f}" for c in v["centre_m"])),
              json.dumps(params)]
    print("\t".join(fields))
PY
  while IFS=$'\t' read -r tag n kind seeds tmin tmax pmin pmax centre params; do
    args=(--window-theta "${tmin} ${tmax}" --window-phi "${pmin} ${pmax}"
          --disk-radius "${DISK_R}" --outside-air "${OUTSIDE}")
    if [ "${kind}" = "null" ]; then
      args=(--theta-max 60 --disk-radius "${DISK_R}" --outside-air "${OUTSIDE}")
    fi
    if [ "${centre}" != "none" ]; then
      args+=(--void-shape box --void-size-xyz "3 3 3" --void-center "${centre}"
             --void-rot 61)
    fi
    RUN_SEEDS="${seeds}" run_sim "${tag}" "${n}" "${params}" "${args[@]}"
    if [ "${kind}" != "null" ]; then
      uv run python tools/analysis/digitise_reco.py \
          "runs/${tag}/sim/rock.root" -o "runs/${tag}/digi" \
          > "runs/${tag}/digi.log" 2>&1 \
        || echo "WARNING: digitisation failed for ${tag}" >&2
    fi
  done < runs/E03_plan/launch.list
  rm -f experiments/pids/E03_driver.pid
  echo "E03 launch finished; next: tools/analysis (anchor Δr, nested-window check)"
fi

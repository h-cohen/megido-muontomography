#!/usr/bin/env bash
# E07 — tilted-detector support (Phase A) and the per-station closure nulls
# plus the E08 multi-station void anchor (Phase B, spec Amendment A).
#
# Spec: experiments/specs/E07_multistation.md (incl. Amendment A).
# Review: experiments/reviews/E07_r1.md — issues 1 (rebase gate), 2 (scope,
# seeds), 3 (overburden badges), 7 (thread clamp) are implemented here.
#
# Stages (each opt-in; no stage runs by default):
#   Phase A:
#   E07_BUILD=1     build sim/ and tools/geometry/g4check/ in sim/build_e07/
#                   and tools/geometry/g4check/build_e07/ (separate dirs: the
#                   S01 and E03 runs own build/sim and sim/build_e03)
#   E07_BITTEST=1   bit identity at tilt 0 of the default and E02-void configs
#                   against the reference (pre-E07) binary
#   E07_G4CHECK=1   tilted stations 30/45 deg: overlaps, bar corner fan vs
#                   detector_bars.csv + navigator, void chord fan
#   E07_PILOT=1     tilted (45 deg) open-sky pilot: reconstructed rate map vs
#                   Guan flux x acceptance in the tilted frame
#
#   Phase B (Amendment A — closure-only nulls + the E08 void anchor):
#   E07_NULL_PLAN=1     layouts (if missing) + per-station null sizing and the
#                       budget check; writes runs/E07_layouts/null_plan.json
#                       and experiments/configs/E07_<station>.json (no Geant4)
#   E07_NULL_PILOT=1    one tilted station in rock, <= 15 min at <= 8 threads
#   E07_REBASE=1        rigid rebase of the 7 non-committed stations + the
#                       ray-trace identity gate (runs/E07_rebase/<s>.json)
#   E07_STATION_G4CHECK=1  per-station g4check: overlaps, corner fan, chord
#                       fan (runs/E07_g4check/stations.json)
#   E07_BADGES=1        per-station overburden vs the S(X) validity range
#   E07_ANCHOR=1        choose the E08 off-axis 3 m void (both anchor
#                       stations) and write its configs
#   E07_RUN_PLAN=1      fix the seeds + write runs/E07_layouts/run_plan.json
#   E07_NULL_LAUNCH=1 E07_STAGE=1|2   the Amendment-A runs; dry run (N, seeds,
#                       hours, GB, gates) unless E07_ALLOW_LAUNCH=1.  Stage 1
#                       is sw_stairs null + anchor; stage 2 is the other
#                       seven stations, each gated on its rebase + g4check.
#                       Every run is recorded with the schema check below.
#
# Threads: PILOT_THREADS (default 8, hard-clamped at 8 — the S01/E03 runs hold
# the rest of the machine); NULL_THREADS (default 32, clamped at 32) for the
# launch stages.
set -o pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT}"

clamp_threads() {   # clamp_threads <value> <max> <name>
  local v="$1" mx="$2" name="$3"
  case "${v}" in ''|*[!0-9]*) echo "ABORT: ${name}='${v}' is not an integer" >&2; exit 2 ;; esac
  if [ "${v}" -lt 1 ]; then echo "WARNING: ${name}=${v} -> 1" >&2; v=1; fi
  if [ "${v}" -gt "${mx}" ]; then
    echo "WARNING: ${name}=${v} exceeds the ${mx}-thread clamp (E07_r1 issue 7) -> ${mx}" >&2
    v=${mx}
  fi
  printf '%s' "${v}"
}

# Geant4 environment (11.4.3 + data libraries)
if [ -z "${G4ENSDFSTATEDATA:-}" ]; then
  # shellcheck disable=SC1091
  source scripts/g4env.sh || { echo "ABORT: cannot set up the Geant4 env" >&2; exit 2; }
fi

SIM=sim/build_e07/megiddo_sim
SIM_REF=${SIM_REF:-sim/build_e07/megiddo_sim_pre_e07}   # saved before the E07 edits
G4CHECK=tools/geometry/g4check/build_e07/g4check
BASE_CFG=configs/geometry/sw_stairs_15m_az61_full.cfg
VOID_CFG=experiments/configs/E02_geom_void.cfg
STATION_DIR=runs/E07_stations
RESULTS=experiments/results.jsonl
THREADS=$(clamp_threads "${PILOT_THREADS:-8}" 8 PILOT_THREADS)
NULL_THREADS=$(clamp_threads "${NULL_THREADS:-32}" 32 NULL_THREADS)
BIT_N=${BIT_N:-2000}
PILOT_N=${PILOT_N:-200000}
PILOT_TILT=${PILOT_TILT:-45}
PILOT_WALL_CAP=${PILOT_WALL_CAP:-900}          # 15 min, spec
# generation disk radius [m]: from the base geometry cfg (gen_disk_radius), no
# literal (E10 Stage 0); override with DISK_R=...  Records read the radius back
# from each run's rock.root.meta.json.
DISK_R=${DISK_R:-$(awk -F'=' '/^gen_disk_radius[ \t]*=/{gsub(/[ \t]/,"",$2); print $2; exit}' "${BASE_CFG}")}
[ -n "${DISK_R}" ] || { echo "ABORT: no gen_disk_radius in ${BASE_CFG}" >&2; exit 2; }
EMIN=0.2                                        # open-sky generator cut
THETA=81
SEEDS="20261206 1017"

mkdir -p experiments/configs experiments/logs experiments/pids runs/E07_g4check

meta_disk_r() {   # <rock.root> -> disk radius [m] the generator used, else null
  uv run --quiet python tools/analysis/disk_radius.py "$1" 2>/dev/null || echo null
}

# ------------------------------------------------------------------ helpers
record_schema_check() {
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

append_record() {   # <tag> <params_json> <events> <exposure> <bytes> <dur> <status> <rc> <stage>
  local rec
  rec=$(uv run --quiet python - "$@" <<'PY'
import datetime as dt, json, socket, sys
(tag, params, events, exposure, size, dur, status, rc, stage) = sys.argv[1:10]
p = json.loads(params)
p.update({"events": int(events) if events not in ("-", "") else None,
          "geant4": "11.4.3", "stage": stage})
rec = {"run_id": tag, "exp_id": "E07",
       "timestamp": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
       "hardware": {"host": socket.gethostname(),
                    "threads_per_run": int(p.get("threads", 0))},
       "params": p,
       "metrics": {"events_generated": int(events) if events not in ("-", "") else None,
                   "exposure": float(exposure) if exposure not in ("-", "") else None,
                   "output_bytes": int(size) if size not in ("-", "") else None},
       "duration_sec": int(dur), "status": status,
       "notes": f"scripts/run_e07.sh {stage} {tag}, rc {rc}"}
print(json.dumps(rec))
PY
)
  local checked
  if ! checked=$(record_schema_check "${rec}"); then
    echo "ERROR: E07 record for ${1} failed the schema check; not appended" >&2
    return 1
  fi
  echo "${checked}" >> "${RESULTS}"
}

# -------------------------------------------------------------------- build
if [ "${E07_BUILD:-0}" = "1" ]; then
  echo "=== build (separate dirs) ==="
  mkdir -p sim/build_e07 tools/geometry/g4check/build_e07
  ( cd sim/build_e07 && cmake ../ -DCMAKE_BUILD_TYPE=Release > cmake.log \
      && make -j8 > make.log ) || exit 2
  ( cd tools/geometry/g4check/build_e07 \
      && cmake ../ -DCMAKE_BUILD_TYPE=Release > cmake.log \
      && make -j8 > make.log ) || exit 2
  echo "  built ${SIM} and ${G4CHECK}"
fi

# ------------------------------------------------------------- bit identity
if [ "${E07_BITTEST:-0}" = "1" ]; then
  echo "=== bit identity at tilt 0 (${THREADS} threads, N=${BIT_N}) ==="
  if [ ! -x "${SIM_REF}" ]; then
    if [ -x sim/build_e03/megiddo_sim ]; then
      SIM_REF=sim/build_e03/megiddo_sim
      echo "  reference: ${SIM_REF} (the pre-E07 build of this tree)"
    else
      echo "ABORT: no pre-E07 reference binary (save sim/build_e07/" >&2
      echo "       megiddo_sim_pre_e07 before rebuilding)" >&2
      exit 2
    fi
  fi
  for pair in default void; do
    if [ "${pair}" = "void" ]; then
      cfg="${VOID_CFG}"; extra=(--theta-max 17 --disk-radius 2.0)
    else
      cfg="${BASE_CFG}"; extra=()
    fi
    for tag in bit_old bit_new; do
      mkdir -p "runs/E07_bittest/${tag}_${pair}/sim"
      sed -e "s|^/random/setSeeds .*|/random/setSeeds 12345 67890|" \
          -e "s|^/run/beamOn .*|/run/beamOn ${BIT_N}|" \
          sim/macros/production.mac > "runs/E07_bittest/${tag}_${pair}/sim/run.mac"
    done
    bin_old="${SIM_REF}"; bin_new="${SIM}"
    o=runs/E07_bittest/bit_old_${pair}/sim
    "${bin_old}" "${cfg}" "$o/run.mac" -t "${THREADS}" "${extra[@]}" \
        --out "$o/rock.root" > "$o/run.log" 2>&1 || exit 3
    o=runs/E07_bittest/bit_new_${pair}/sim
    "${bin_new}" "${cfg}" "$o/run.mac" -t "${THREADS}" "${extra[@]}" \
        --out "$o/rock.root" > "$o/run.log" 2>&1 || exit 3
    uv run --quiet python tools/analysis/ntuple_bitcompare.py \
        runs/E07_bittest/bit_old_${pair}/sim/rock.root \
        runs/E07_bittest/bit_new_${pair}/sim/rock.root \
        | tee "runs/E07_bittest/bitcompare_${pair}.txt"
    grep -q "BIT-IDENTICAL" "runs/E07_bittest/bitcompare_${pair}.txt" || {
      echo "ABORT: the ${pair} path is no longer bit-identical" >&2; exit 4; }
    diff -q <(grep -E "^(events generated|flux integral|generation disk|equivalent exposure)" \
              runs/E07_bittest/bit_old_${pair}/sim/rock.root.summary.txt) \
            <(grep -E "^(events generated|flux integral|generation disk|equivalent exposure)" \
              runs/E07_bittest/bit_new_${pair}/sim/rock.root.summary.txt) \
        && echo "  ${pair}: exposure/flux summary lines identical"
  done
fi

# ------------------------------------------------------------------ g4check
if [ "${E07_G4CHECK:-0}" = "1" ]; then
  echo "=== tilted stations + g4check (30/45 deg) ==="
  for t in 30 45; do
    uv run --quiet python tools/geometry/build_tilt_station.py --cfg "${BASE_CFG}" \
        --tilt "${t}" --out "${STATION_DIR}/sw_stairs_t${t}" >/dev/null || exit 2
  done
  uv run --quiet python tools/geometry/g4check/check_det_tilt.py \
      --g4check "${G4CHECK}" \
      --station "t30=${STATION_DIR}/sw_stairs_t30/terrain.cfg" \
      --station "t45=${STATION_DIR}/sw_stairs_t45/terrain.cfg" \
      -o runs/E07_g4check/det_tilt.json || exit 3
fi

# -------------------------------------------------------------------- pilot
if [ "${E07_PILOT:-0}" = "1" ]; then
  echo "=== tilted (${PILOT_TILT} deg) open-sky pilot (${THREADS} threads) ==="
  station="${STATION_DIR}/sw_stairs_t${PILOT_TILT}"
  [ -f "${station}/terrain.cfg" ] || \
    uv run --quiet python tools/geometry/build_tilt_station.py --cfg "${BASE_CFG}" \
        --tilt "${PILOT_TILT}" --out "${station}" >/dev/null || exit 2
  PILOT_SECONDS=0
  # the station cfg is not BASE_CFG, so run the simulator directly
  tag="E07_pilot_t${PILOT_TILT}"
  outdir="runs/${tag}"
  mac="experiments/configs/${tag}.mac"
  log="experiments/logs/${tag}.log"
  mkdir -p "${outdir}/sim"
  sed -e "s|^/random/setSeeds .*|/random/setSeeds ${SEEDS}|" \
      -e "s|^/run/beamOn .*|/run/beamOn ${PILOT_N}|" \
      -e "s|^/run/printProgress .*|/run/printProgress $(( PILOT_N / 10 ))|" \
      sim/macros/production.mac > "${mac}"
  cp "${mac}" "${outdir}/sim/run.mac"
  cmd=("${SIM}" "${station}/terrain.cfg" "${mac}" -t "${THREADS}" --sky
       --emin "${EMIN}" --theta-max "${THETA}" --disk-radius "${DISK_R}"
       --outside-air vacuum --out "${outdir}/sim/sky.root")
  cmdstr="${cmd[*]}"
  echo "$(date -u +%FT%TZ) START ${tag} N=${PILOT_N}: ${cmdstr}" >> "${log}"
  t0=$(date +%s); rc=0
  nohup "${cmd[@]}" >> "${log}" 2>&1 &
  pid=$!
  echo "${pid}" > "experiments/pids/${tag}.pid"
  wait "${pid}" || rc=$?
  dur=$(( $(date +%s) - t0 ))
  PILOT_SECONDS=${dur}
  echo "$(date -u +%FT%TZ) END ${tag} duration=${dur}s rc=${rc}" >> "${log}"
  events="-" exposure="-" size="-" status="error"
  if [ ${rc} -eq 0 ] && [ -f "${outdir}/sim/sky.root" ]; then
    status="ok"
    events=$(awk '/^events generated/{print $3}' "${outdir}/sim/sky.root.summary.txt")
    exposure=$(awk '/^equivalent exposure/{print $3}' "${outdir}/sim/sky.root.summary.txt")
    size=$(stat -c %s "${outdir}/sim/sky.root")
  fi
  append_record "${tag}" \
      "{\"generator\": \"standard-open-sky\", \"tilt_deg\": ${PILOT_TILT}, \
\"outside_air_material\": \"vacuum\", \"emin_gev\": ${EMIN}, \
\"theta_max_deg\": ${THETA}, \"disk_radius_m\": ${DISK_R}, \
\"station_cfg\": \"${station}/terrain.cfg\", \"threads\": ${THREADS}, \
\"seeds\": [${SEEDS// /, }], \"purpose\": \"tilted open-sky pilot (E07 A)\", \
\"command\": \"${cmdstr}\"}" \
      "${events}" "${exposure}" "${size}" "${dur}" "${status}" "${rc}" "pilot"
  [ "${status}" = "ok" ] || { echo "ABORT: the pilot failed" >&2; exit 3; }

  echo "--- digitise (tilt ${PILOT_TILT})"
  uv run --quiet python tools/analysis/digitise_reco.py \
      "${outdir}/sim/sky.root" --bars "${station}/detector_bars.csv" \
      --det-tilt-deg "${PILOT_TILT}" -o "${outdir}/digi" \
      >> "${log}" 2>&1 || { echo "ABORT: digitisation failed" >&2; exit 3; }

  echo "--- closure (6 deg bins, then 3 deg)"
  for b in 6 3; do
    uv run --quiet python tools/analysis/e07_pilot_check.py \
        --tracks "${outdir}/digi/tracks.npz" --cfg "${station}/terrain.cfg" \
        --bin-deg "${b}" -o "${outdir}/pilot_${b}deg.json" >/dev/null
    uv run --quiet python - "${outdir}/pilot_${b}deg.json" <<'PY'
import json, sys
d = json.load(open(sys.argv[1]))
print(f"  {d['bin_deg']:.0f} deg: {d['n_bins_grid']} bins, {d['n_tracks']} tracks, "
      f"ratio {d['ratio']:.3f}, chi2/dof {d['chi2_dof']:.2f} "
      f"({d['chi2']:.1f}/{d['dof']}), max|pull| {d['max_abs_pull']:.2f}, "
      f"k_fit {d['k_fit_mle']:.3f}")
PY
  done
  cp "${outdir}/pilot_6deg.json" "${outdir}/pilot.json"
  echo "  pilot wall time ${PILOT_SECONDS}s (cap ${PILOT_WALL_CAP}s; the digi +"
  echo "  closure are outside the simulation cap)"
  [ "${PILOT_SECONDS}" -le "${PILOT_WALL_CAP}" ] || {
    echo "WARNING: the pilot exceeded the ${PILOT_WALL_CAP}s cap" >&2; }
fi

# ------------------------------------------------------- Phase B: null plan
if [ "${E07_NULL_PLAN:-0}" = "1" ]; then
  echo "=== Phase B: layouts + null plan (no Geant4) ==="
  if [ ! -f runs/E07_layouts/layouts.json ]; then
    if [ ! -f runs/E07_layouts/prep.npz ]; then
      uv run --quiet python tools/analysis/e07_layouts.py --stage prep || exit 2
    fi
    uv run --quiet python tools/analysis/e07_layouts.py --stage search || exit 2
    uv run --quiet python tools/analysis/e07_layouts.py --stage sweep || exit 2
  fi
  if [ ! -f runs/E07_layouts/prep.npz ]; then
    uv run --quiet python tools/analysis/e07_layouts.py --stage prep || exit 2
  fi
  if [ -f runs/E07_pilot_null_t45/timing.json ]; then
    uv run --quiet python tools/analysis/e07_null_plan.py || exit 3
  else
    echo "  no pilot cost yet; pass MS_EVENT_8 to size the runs"
    uv run --quiet python tools/analysis/e07_null_plan.py \
        --ms-event-8 "${MS_EVENT_8:?set MS_EVENT_8 (ms/event at 8 threads) or run E07_NULL_PILOT=1}" \
        || exit 3
  fi
fi

# ------------------------------------------- Phase B: null cost pilot (one
# tilted station, rock geometry, wide window, <= 15 min at <= 8 threads)
if [ "${E07_NULL_PILOT:-0}" = "1" ]; then
  echo "=== null cost pilot: tilted ${PILOT_TILT} deg station in rock (${THREADS} threads) ==="
  station="${STATION_DIR}/sw_stairs_t${PILOT_TILT}"
  [ -f "${station}/terrain.cfg" ] || \
    uv run --quiet python tools/geometry/build_tilt_station.py --cfg "${BASE_CFG}" \
        --tilt "${PILOT_TILT}" --out "${station}" >/dev/null || exit 2
  tag="E07_pilot_null_t${PILOT_TILT}"
  outdir="runs/${tag}"
  mac="experiments/configs/${tag}.mac"
  log="experiments/logs/${tag}.log"
  mkdir -p "${outdir}/sim"
  sed -e "s|^/random/setSeeds .*|/random/setSeeds 20261206 4242|" \
      -e "s|^/run/beamOn .*|/run/beamOn ${NULL_PILOT_N:-3000}|" \
      -e "s|^/run/printProgress .*|/run/printProgress 500|" \
      sim/macros/production.mac > "${mac}"
  cp "${mac}" "${outdir}/sim/run.mac"
  cmd=("${SIM}" "${station}/terrain.cfg" "${mac}" -t "${THREADS}"
       --window-theta "0 ${THETA}" --window-phi "0 360"
       --out "${outdir}/sim/rock.root")
  cmdstr="${cmd[*]}"
  echo "$(date -u +%FT%TZ) START ${tag}: ${cmdstr}" >> "${log}"
  t0=$(date +%s); rc=0
  nohup "${cmd[@]}" >> "${log}" 2>&1 &
  pid=$!
  echo "${pid}" > "experiments/pids/${tag}.pid"
  wait "${pid}" || rc=$?
  dur=$(( $(date +%s) - t0 ))
  echo "$(date -u +%FT%TZ) END ${tag} duration=${dur}s rc=${rc}" >> "${log}"
  events="-" exposure="-" size="-" status="error"
  if [ ${rc} -eq 0 ] && [ -f "${outdir}/sim/rock.root" ]; then
    status="ok"
    events=$(awk '/^events generated/{print $3}' "${outdir}/sim/rock.root.summary.txt")
    exposure=$(awk '/^equivalent exposure/{print $3}' "${outdir}/sim/rock.root.summary.txt")
    size=$(stat -c %s "${outdir}/sim/rock.root")
  fi
  append_record "${tag}" \
      "{\"generator\": \"standard-rock\", \"tilt_deg\": ${PILOT_TILT}, \
\"window_theta\": [0, ${THETA}], \"window_phi\": [0, 360], \
\"emin_gev\": 7.4499, \"disk_radius_m\": $(meta_disk_r "${outdir}/sim/rock.root"), \
\"station_cfg\": \"${station}/terrain.cfg\", \"threads\": ${THREADS}, \
\"seeds\": [20261206, 4242], \"purpose\": \"E07 B null cost pilot\", \
\"command\": \"${cmdstr}\"}" \
      "${events}" "${exposure}" "${size}" "${dur}" "${status}" "${rc}" \
      "null_pilot"
  [ "${status}" = "ok" ] || { echo "ABORT: the null pilot failed" >&2; exit 3; }
  uv run --quiet python - "${outdir}" "${dur}" "${events}" "${size}" <<'PY'
import json, os, sys
outdir, dur, events, size = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
d = {"tag": os.path.basename(outdir), "wall_sec": dur, "events": events,
     "bytes": size, "ms_per_event_8_threads": 1000.0 * dur / events,
     "threads": int(os.environ.get("THREADS", "8")),
     "note": "rock geometry, window theta 0-81 deg, phi full"}
json.dump(d, open(os.path.join(outdir, "timing.json"), "w"), indent=1)
print(f"  {d['ms_per_event_8_threads']:.2f} ms/event at {d['threads']} "
      f"threads ({dur} s, {events} events, {size/1e6:.1f} MB)")
PY
  [ "${dur}" -le "${PILOT_WALL_CAP}" ] || \
    echo "WARNING: the null pilot exceeded the ${PILOT_WALL_CAP}s cap" >&2
fi

# ------------------------------------- Phase B: rebase + per-station g4check
# One station per committed-mesh rebase (E07_r1 issue 1).  The rebase is
# accepted only when the ray-trace identity gate passes; the record lands in
# runs/E07_rebase/<station>.json and is what the launch stage checks.
if [ "${E07_REBASE:-0}" = "1" ]; then
  echo "=== Phase B: rigid rebase of the station positions ==="
  # sw_stairs is the committed station itself (no rebase)
  for s in T00_along_t45p T00_along_t0 T03_along_t0 T06_along_t0 \
           T10_along_t45m T01_across_t45m T13_along_t45m; do
    echo "--- ${s}"
    uv run --quiet python tools/geometry/rebase_station.py \
        --station-cfg "experiments/configs/E07_${s}.json" \
        --out "${STATION_DIR}/${s}" || {
      echo "ABORT: the rebase/gate of ${s} failed (see runs/E07_rebase/${s}.json)" >&2
      exit 3; }
  done
  uv run --quiet python - <<'PY'
import json, os
d = "runs/E07_rebase"
files = [f for f in sorted(os.listdir(d)) if f.endswith(".json")]
bad = [f for f in files if not json.load(open(os.path.join(d, f)))["pass"]]
print(f"  {len(files) - len(bad)} rebase records pass"
      + (f"; FAIL: {bad}" if bad else ""))
raise SystemExit(1 if bad else 0)
PY
  [ $? -eq 0 ] || exit 3
fi

if [ "${E07_STATION_G4CHECK:-0}" = "1" ]; then
  echo "=== Phase B: per-station g4check (overlaps, corner fan, chord fan) ==="
  args=()
  for s in sw_stairs_15m_az61 T00_along_t45p T00_along_t0 T03_along_t0 \
           T06_along_t0 T10_along_t45m T01_across_t45m T13_along_t45m; do
    cfg="${STATION_DIR}/${s}/terrain.cfg"
    [ -f "${cfg}" ] || cfg="${BASE_CFG}"
    args+=(--station "${s}=${cfg}")
  done
  uv run --quiet python tools/geometry/g4check/check_det_tilt.py \
      --g4check "${G4CHECK}" "${args[@]}" \
      --outdir runs/E07_g4check/stations \
      -o runs/E07_g4check/stations.json || {
    echo "WARNING: at least one station failed g4check; the launch stage will" >&2
    echo "         refuse it (runs/E07_g4check/stations.json)" >&2; }
fi

# ---------------------------------------------------- Phase B: overburden badges
if [ "${E07_BADGES:-0}" = "1" ]; then
  echo "=== Phase B: per-station overburden badges (S(X) validity) ==="
  uv run --quiet python tools/analysis/e07_badges.py || exit 3
fi

# ------------------------------------------------ Phase B/E08: void anchor
if [ "${E07_ANCHOR:-0}" = "1" ]; then
  echo "=== E08 multi-station void anchor: select + write the configs ==="
  uv run --quiet python tools/analysis/e07_anchor.py || exit 3
fi

# ------------------------------------------------ Phase B: run plan + seeds
if [ "${E07_RUN_PLAN:-0}" = "1" ]; then
  echo "=== Phase B: Amendment-A run list, seeds, gates ==="
  uv run --quiet python tools/analysis/e07_run_plan.py || exit 3
fi

# ------------------------------------------------- Phase B: null launches
# Amendment A (E07_r1 PI decision): closure-only per-station nulls + the E08
# multi-station void anchor, 17e6 events / 25.5 h at 32 threads:
#   stage 1  sw_stairs null + sw_stairs void anchor (committed geometry)
#   stage 2  the other seven stations, each gated on its rebase + g4check
if [ "${E07_NULL_LAUNCH:-0}" = "1" ]; then
  plan=runs/E07_layouts/run_plan.json
  [ -f "${plan}" ] || { echo "ABORT: run E07_RUN_PLAN=1 first" >&2; exit 2; }
  stage="${E07_STAGE:-}"
  case "${stage}" in
    1|2) ;;
    *) echo "ABORT: set E07_STAGE=1 or E07_STAGE=2 (Amendment A launch order)" >&2
       exit 2 ;;
  esac

  # print the stage first (N, seeds, hours, GB, gate status), then enforce
  echo "=== Phase B stage ${stage} (Amendment A) ==="
  uv run --quiet python tools/analysis/e07_run_plan.py --no-write --stage "${stage}"
  # gates + cap: never launch a run whose station did not pass its rebase
  # identity and g4check, and never a plan the recorded cost says overruns
  uv run --quiet python tools/analysis/e07_run_plan.py --check \
      --stage "${stage}" || { echo "ABORT: stage ${stage} is not launchable" >&2; exit 2; }

  if [ "${E07_ALLOW_LAUNCH:-0}" != "1" ]; then
    echo "=== Phase B stage ${stage}: DRY RUN (nothing launched; set E07_ALLOW_LAUNCH=1) ==="
    exit 0
  fi

  echo "=== Phase B stage ${stage}: LAUNCH (${NULL_THREADS} threads) ==="
  launch_null() {   # tag N seed1 seed2 station kind cfg theta0 theta1
    local tag="$1" n="$2" s1="$3" s2="$4" sid="$5" kind="$6" cfg="$7"
    local th0="$8" th1="$9"
    local outdir="runs/${tag}" mac="experiments/configs/${tag}.mac"
    local log="experiments/logs/${tag}.log"
    local out="${outdir}/sim/rock.root"
    local progress=$(( n / 20 > 5000 ? n / 20 : 5000 ))
    mkdir -p "${outdir}/sim"
    sed -e "s|^/random/setSeeds .*|/random/setSeeds ${s1} ${s2}|" \
        -e "s|^/run/beamOn .*|/run/beamOn ${n}|" \
        -e "s|^/run/printProgress .*|/run/printProgress ${progress}|" \
        sim/macros/production.mac > "${mac}"
    cp "${mac}" "${outdir}/sim/run.mac"
    local -a cmd=("${SIM}" "${cfg}" "${mac}" -t "${NULL_THREADS}"
                  --window-theta "${th0} ${th1}" --window-phi "0 360"
                  --out "${out}")
    local cmdstr="${cmd[*]}"
    echo "$(date -u +%FT%TZ) START ${tag} N=${n} threads=${NULL_THREADS} seeds=${s1}/${s2} ${cmdstr}" >> "${log}"
    local t0=$(date +%s) rc=0
    nohup "${cmd[@]}" >> "${log}" 2>&1 &
    local pid=$!
    echo "${pid}" > "experiments/pids/${tag}.pid"
    # verify startup: a missing station/bars/void or a fatal exception must
    # fail here, not silently after hours
    local waited=0
    while [ ${waited} -lt 180 ]; do
      if grep -qE "events generated|G4Exception.*Fatal|is not a TMESH" "${log}"; then break; fi
      kill -0 "${pid}" 2>/dev/null || break
      sleep 5; waited=$((waited + 5))
    done
    if ! kill -0 "${pid}" 2>/dev/null && [ ! -f "${out}" ]; then
      echo "ABORT: ${tag} died during startup (see ${log})" >&2
      tail -20 "${log}" >&2
      return 1
    fi
    wait "${pid}" || rc=$?
    local dur=$(( $(date +%s) - t0 ))
    echo "$(date -u +%FT%TZ) END ${tag} duration=${dur}s rc=${rc}" >> "${log}"
    local events="-" exposure="-" size="-" status="error"
    if [ ${rc} -eq 0 ] && [ -f "${out}" ]; then
      status="ok"
      events=$(awk '/^events generated/{print $3}' "${out}.summary.txt")
      exposure=$(awk '/^equivalent exposure/{print $3}' "${out}.summary.txt")
      size=$(stat -c %s "${out}")
    fi
    append_record "${tag}" \
        "{\"generator\": \"standard-rock\", \"station\": \"${sid}\", \
\"kind\": \"${kind}\", \"window_theta\": [${th0}, ${th1}], \
\"window_phi\": [0, 360], \"emin_gev\": 7.4499, \"disk_radius_m\": $(meta_disk_r "${out}"), \
\"station_cfg\": \"${cfg}\", \"threads\": ${NULL_THREADS}, \
\"seeds\": [${s1}, ${s2}], \"purpose\": \"E07 B ${kind} (Amendment A)\", \
\"command\": \"${cmdstr}\"}" \
        "${events}" "${exposure}" "${size}" "${dur}" "${status}" "${rc}" "launch"
    [ "${status}" = "ok" ] || { echo "ABORT: ${tag} failed" >&2; return 1; }
    echo "  ${tag}: ${status}, ${dur}s, N=${events}, ${exposure} s exposure"
  }

  while IFS=$'\t' read -r tag n s1 s2 sid kind cfg th0 th1; do
    [ -n "${tag}" ] || continue
    echo "--- ${tag} (${kind}, station ${sid}, N=${n}, seeds ${s1}/${s2})"
    launch_null "${tag}" "${n}" "${s1}" "${s2}" "${sid}" "${kind}" \
        "${cfg}" "${th0}" "${th1}" || exit 3
  done < <(uv run --quiet python tools/analysis/e07_run_plan.py --no-write \
               --list --stage "${stage}")
fi

if [ "${E07_BUILD:-0}${E07_BITTEST:-0}${E07_G4CHECK:-0}${E07_PILOT:-0}${E07_NULL_PLAN:-0}${E07_NULL_PILOT:-0}${E07_REBASE:-0}${E07_STATION_G4CHECK:-0}${E07_BADGES:-0}${E07_ANCHOR:-0}${E07_RUN_PLAN:-0}${E07_NULL_LAUNCH:-0}" = "000000000000" ]; then
  cat <<'EOF'
E07 — dry run, nothing launched.  Stages:
  Phase A:
  E07_BUILD=1     build sim/build_e07 + g4check/build_e07
  E07_BITTEST=1   bit identity at tilt 0 (default and E02-void configs)
  E07_G4CHECK=1   30/45 deg: overlaps, bar corner fan, void chord fan
  E07_PILOT=1     tilted open-sky pilot (<= 15 min, <= 8 threads)
  Phase B (Amendment A: closure nulls + E08 void anchor):
  E07_NULL_PLAN=1      per-station sizing + budget + station configs
  E07_NULL_PILOT=1     one tilted station in rock (<= 15 min, <= 8 threads)
  E07_REBASE=1         rebase the 7 stations + ray-trace identity gate
  E07_STATION_G4CHECK=1  per-station g4check (overlaps, fans, chord)
  E07_BADGES=1         per-station overburden vs the S(X) validity range
  E07_ANCHOR=1         choose the E08 3 m off-axis void + write its configs
  E07_RUN_PLAN=1       fix the seeds + write the Amendment-A run list
  E07_NULL_LAUNCH=1 E07_STAGE=1|2   planned runs (dry run: N, seeds, h, GB,
                       gates; set E07_ALLOW_LAUNCH=1 to launch stage 1 or 2)
EOF
fi

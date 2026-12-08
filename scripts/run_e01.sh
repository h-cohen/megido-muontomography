#!/usr/bin/env bash
# E01 full-run driver (R2/R3/R4/R5): two lanes of 32 threads.
#
#   lane A: R3 (full, tunnel on, 2M)  -> R5 (full, tunnel on, emin 1 GeV, 300k)
#   lane B: R2 (full, tunnel off, 2M) -> R4 (sky, rock->air, emin 0.2, 2M)
#
# Usage: scripts/run_e01.sh laneA|laneB
# Launch both lanes detached:
#   nohup scripts/run_e01.sh laneA > experiments/logs/E01_driver_laneA.out 2>&1 &
#
# Each run gets its own config copies (experiments/configs/E01_R<n>.json/.mac),
# log (experiments/logs/E01_R<n>.log), pid file (lane pid), and output under
# runs/E01_R<n>/. On each run's completion a record is appended to
# experiments/results.jsonl under flock.
set -o pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT}"
source scripts/g4env.sh

CFG=configs/geometry/sw_stairs_15m_az61_full.cfg
THREADS=32
SEEDS="12345 67890"        # same pair for the A/B pair R2/R3; recorded in every E01_R<n>.json
SEEDS_JSON="[12345, 67890]"
RESULTS=experiments/results.jsonl

lane="$1"
case "${lane}" in
  laneA) RUNS=(R3 R5) ;;
  laneB) RUNS=(R2 R4) ;;
  *) echo "usage: $0 laneA|laneB" >&2; exit 1 ;;
esac

mkdir -p experiments/logs experiments/pids experiments/configs
echo "$$" > "experiments/pids/E01_${lane}.pid"

run_one() {
  local rn="$1"; shift
  local n_events="$1"; shift
  local outname="$1"; shift

  local outdir="runs/E01_${rn}"
  local mac="experiments/configs/E01_${rn}.mac"
  local log="experiments/logs/E01_${rn}.log"
  local json="experiments/configs/E01_${rn}.json"
  local outfile="${outdir}/sim/${outname}"
  local progress=$(( n_events / 20 > 100000 ? n_events / 20 : 10000 ))

  mkdir -p "${outdir}/sim"

  # Macro: production.mac with beamOn set and the run's seeds (same pair R2/R3).
  sed -e "s/^\/random\/setSeeds .*/\/random\/setSeeds ${SEEDS}/" \
      -e "s/^\/run\/beamOn .*/\/run\/beamOn ${n_events}/" \
      -e "s/^\/run\/printProgress .*/\/run\/printProgress ${progress}/" \
      sim/macros/production.mac > "${mac}"
  cp "${mac}" "${outdir}/sim/run.mac"

  # Exactly the pilot command/flags for the corresponding proxy, only event count differs.
  local -a cmd=(build/sim/megiddo_sim "${CFG}" "${outdir}/sim/run.mac" -t "${THREADS}" "$@" --out "${outfile}")
  local cmdstr="${cmd[*]}"

  cat > "${json}" <<EOF
{
  "run_id": "E01_${rn}",
  "exp_id": "E01",
  "cwd": "<repo root>",
  "kind": "E01 full run ${rn}",
  "command": "${cmdstr}",
  "params": {
    "events": ${n_events},
    "threads": ${THREADS},
    "seeds": ${SEEDS_JSON},
    "geometry_mode": "full",
    "config": "${CFG}",
    "extra_flags": "$*",
    "geant4": "11.4.3"
  },
  "outputs": ["${outfile}"],
  "log": "${log}",
  "pid": "experiments/pids/E01_${lane}.pid",
  "lane": "${lane}"
}
EOF

  echo "$(date -u +%FT%TZ) START E01_${rn}: ${cmd}" >> "${log}"
  local t0=$(date +%s)
  "${cmd[@]}" >> "${log}" 2>&1
  local rc=$?
  local t1=$(date +%s)
  local dur=$(( t1 - t0 ))

  local events="-" exposure="-" size="-" status="error"
  tstamp=$(date -u +%FT%TZ)
  if [ ${rc} -eq 0 ] && [ -f "${outfile}" ]; then
    status="ok"
    events=$(awk -F: '/^events generated/{gsub(/ /,"",$2); print $2}' "${outdir}/sim/${outname}.summary.txt")
    exposure=$(awk -F= '/equivalent exposure/{print $1; exit}' "${outdir}/sim/${outname}.summary.txt" | sed -e 's/equivalent exposure *//' -e 's/ *$//')
    size=$(stat -c %s "${outfile}")
  fi

  # One JSON object per line (json.dumps, no indent); flock keeps the
  # append atomic across the two lanes.
  json_line=$(uv run --quiet python - \
      "${rn}" "${tstamp}" "$(date -u +%FT%TZ)" "$(hostname -s)" "${THREADS}" \
      "${n_events}" "${SEEDS_JSON}" "${lane}" "$*" "${CFG}" \
      "${events:-null}" "${exposure}" "${size:-null}" "${dur}" "${status}" "${rc}" <<'PY'
import json
import sys
(rn, tstamp, finished, host, threads, n_events, seeds, lane, flags, cfg,
    events, exposure, size, dur, status, rc) = sys.argv[1:]
rec = {
    "run_id": f"E01_{rn}",
    "exp_id": "E01",
    "timestamp": tstamp,
    "finished": finished,
    "hardware": {"host": host, "threads_per_run": int(threads)},
    "params": {"events": int(events) if events not in ("-", "null") else None,
               "threads": int(threads), "seeds": json.loads(seeds),
               "lane": lane, "flags": flags, "config": cfg,
               "geant4": "11.4.3"},
    "metrics": {"events_generated":
                int(events) if events not in ("-", "null") else None,
                "exposure": exposure,
                "output_bytes":
                int(size) if size not in ("-", "null") else None},
    "duration_sec": int(dur),
    "status": status,
    "notes": f"driver {lane} of scripts/run_e01.sh, sim exit code {rc}",
}
print(json.dumps(rec, ensure_ascii=False))
PY
)
  {
    flock 9
    printf '%s\n' "${json_line}" >> "${RESULTS}"
  } 9>>"${RESULTS}"

  echo "$(date -u +%FT%TZ) END E01_${rn} status=${status} duration=${dur}s rc=${rc}" >> "${log}"
}

for run in "${RUNS[@]}"; do
  case "${run}" in
    R2) run_one R2 2000000 megiddo_rock.root --tunnel off ;;
    R3) run_one R3 2000000 megiddo_rock.root ;;
    R4) run_one R4 2000000 sky.root --sky --emin 0.2 ;;
    R5) run_one R5 300000 megiddo_rock.root --emin 1.0 ;;
  esac
done

rm -f "experiments/pids/E01_${lane}.pid"

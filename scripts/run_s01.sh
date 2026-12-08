#!/usr/bin/env bash
# S01 validation step 3 — large-delta-X Geant4 anchors (review r1 plan).
#
# THIS PLAN IS NOT LAUNCHED BY THE DRIVER UNLESS S01_ALLOW_LAUNCH=1.
#
# Anchors (all at the E02 void centre, x = y = 0, z = 14.600919690150668 m,
# yaw 61 deg, vacuum outside, theta <= 17 deg, disk r = 2 m, seeds
# "12345 67890" so every void run is an event-identical prefix of the
# reference):
#
#   S01_ref                4.5e6   no void (new reference)
#   S01_void_L4.0          3.5e6   4 m cube
#   S01_void_L3.0          4.5e6   3 m cube
#
# Review r1 §4: the 1x1x6 chimney is dropped (not decision-relevant, blocked on
# a non-cubic-void sim change that is reviewed once together with E03's own
# non-cubic needs).  The optional theta <= 60 deg long-path null is deferred to
# the E03 spec (it needs the tilted station).
#
# Reference-reuse check: E02_full_ref has only 3.2e6 events, less than the
# 4.5e6 needed by L = 3 m at the 15 % window-error target, so it is NOT long
# enough and a new reference is required.  (S01_ref uses the same config and
# seeds as E02_full_ref, so E02_full_ref is a prefix of S01_ref.)
#
# N sizing (S01 spec §3, review r1 #3): from the measured E02 flip-noise
# scaling.  The L = 2 m anchor has a 3x3 window relative MC error 0.542 at
# N = 6e5, so a 15 % target needs N = 6e5 (0.542/0.15)^2 = 7.8e6 at the
# L = 2 m amplitude.  The signal amplitude scales with the survival ratio
# A(L) = S(X-L rho)/S(X) (0.112 for L = 2, 0.203 for L = 3, 0.267 for L = 4),
# so N(L) = 7.8e6 * A(2)/A(L): 4.3e6 (L = 3), 3.3e6 (L = 4); the plan uses
# 4.5e6 / 3.5e6.  The 15 % is defined on the expected template amplitude and
# the decision statistic is the JOINT amplitude a (E02 + both anchors) — the
# planned per-anchor sigma is 15-20 % of the template.
#
# Budget: 12.5e6 events x 4.06 ms/event (E02 measured, 32 threads) = 14.2 h
# at 32 threads (~28 h at 16; the driver prints the estimate for the chosen
# thread count); 12.5e6 x 55 B = 0.69 GB.  Spec: <= 20 h at 32 threads,
# <= 10 GB.
#
# Threads: the machine is shared; use 32 threads (THREADS=16 when the 1-min
# load average is > 40).
#
# Usage:
#   scripts/run_s01.sh                    # dry run: plan, budget, cover checks
#   S01_ALLOW_LAUNCH=1 scripts/run_s01.sh # launch (only after review)
set -o pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT}"

THREADS=${THREADS:-16}
DISK_R=2.0
THETA=17
VOID_Z=14.600919690150668
SEEDS="12345 67890"
SEEDS_JSON="[12345, 67890]"
RESULTS=experiments/results.jsonl

N_REF=4500000
N_L4=3500000
N_L3=4500000
MAXN=${N_REF}
for n in ${N_L4} ${N_L3}; do
  [ "${n}" -gt "${MAXN}" ] && MAXN=${n}
done
if [ "${MAXN}" -gt "${N_REF}" ]; then
  echo "ERROR: a void run (${MAXN}) is longer than the reference (${N_REF});" \
       "it could not be an event prefix." >&2
  exit 2
fi

MS_SCAN_32=0.00406
DISK_BYTES=55
EVENTS=$(( N_REF + N_L4 + N_L3 ))
WALL32=$(awk -v n="${EVENTS}" -v s="${MS_SCAN_32}" 'BEGIN{printf "%.2f", n*s/3600}')
WALL16=$(awk -v n="${EVENTS}" -v s="${MS_SCAN_32}" 'BEGIN{printf "%.2f", n*s*2/3600}')
WALLACT=$(awk -v n="${EVENTS}" -v s="${MS_SCAN_32}" -v t="${THREADS}" \
    'BEGIN{printf "%.2f", n*s*32.0/t/3600}')
GB=$(awk -v n="${EVENTS}" -v b="${DISK_BYTES}" 'BEGIN{printf "%.2f", n*b/1e9}')

echo "S01 step 3 plan — DRY RUN by default"
printf '  %-26s %10s  %s\n' "run" "N" "void"
printf '  %-26s %10d  %s\n' "S01_ref"                 "${N_REF}"  "none (new reference)"
printf '  %-26s %10d  %s\n' "S01_void_L4.0"            "${N_L4}"   "4.0 m cube"
printf '  %-26s %10d  %s\n' "S01_void_L3.0"            "${N_L3}"   "3.0 m cube"
echo "  threads: ${THREADS}; wall ~${WALLACT} h at ${THREADS} threads" \
     "(${WALL32} h at 32; ${WALL16} h at 16); output ~${GB} GB"
echo "  load: $(cut -d' ' -f1-3 /proc/loadavg) cores $(nproc);" \
     "use THREADS=16 when the 1-min load is > 40"
echo "  reference reuse: E02_full_ref = 3.2e6 events < max N = ${MAXN} ->" \
     "NOT reused; a new S01_ref is required."
echo "  provenance: config experiments/configs/S01_geom_*.cfg; sim command is the" \
     "E02 one with --theta-max ${THETA} --disk-radius ${DISK_R} --outside-air vacuum"

# ---- cover checks (LiDAR meshes) ------------------------------------------
echo "  cover checks (tools/surrogate/geometry.cover_check):"
uv run --quiet python - <<'PY'
import sys
sys.path.insert(0, "tools"); sys.path.insert(0, "tools/surrogate")
from surrogate.geometry import BoxVoid, cover_check
Z = 14.600919690150668
for name, size in (("L4", (4, 4, 4)), ("L3", (3, 3, 3))):
    above, below, w = cover_check(BoxVoid((0, 0, Z), size, yaw_deg=61))
    flag = "OK" if min(above, below) >= 1.0 else "FAIL"
    print(f"    {name:8s} above {above:6.2f} m  below {below:6.2f} m  {flag}")
PY

if [ "${S01_ALLOW_LAUNCH:-0}" != "1" ]; then
  echo "NOT LAUNCHED (dry run).  Set S01_ALLOW_LAUNCH=1 only after the" >&2
  echo "independent review / user approves the plan and the cost." >&2
  exit 0
fi
if awk -v h="${WALL32}" 'BEGIN{exit !(h>20)}'; then
  echo "ABORT: the plan exceeds the 20 h spec budget at 32 threads." >&2
  exit 2
fi
if [ "${MAXN}" -gt "${N_REF}" ]; then
  echo "ABORT: reference shorter than a void run" >&2
  exit 2
fi

source scripts/g4env.sh
mkdir -p experiments/logs experiments/pids experiments/configs
echo "$$" > "experiments/pids/S01_driver.pid"

run_one() {
  local tag="$1" n_events="$2" cfg="$3" params="$4"
  local outdir="runs/S01_${tag}"
  local mac="experiments/configs/S01_${tag}.mac"
  local log="experiments/logs/S01_${tag}.log"
  local outfile="${outdir}/sim/rock.root"
  local progress=$(( n_events / 20 > 10000 ? n_events / 20 : 10000 ))

  mkdir -p "${outdir}/sim"
  sed -e "s/^\/random\/setSeeds .*/\/random\/setSeeds ${SEEDS}/" \
      -e "s/^\/run\/beamOn .*/\/run\/beamOn ${n_events}/" \
      -e "s/^\/run\/printProgress .*/\/run\/printProgress ${progress}/" \
      sim/macros/production.mac > "${mac}"
  cp "${mac}" "${outdir}/sim/run.mac"

  local -a cmd=(build/sim/megiddo_sim "${cfg}" "${outdir}/sim/run.mac" \
      -t "${THREADS}" --outside-air vacuum --theta-max "${THETA}" \
      --disk-radius "${DISK_R}" --out "${outfile}")
  local cmdstr="${cmd[*]}"

  uv run --quiet python - "${outdir}/run.json" "${tag}" "${params}" \
      "${SEEDS_JSON}" "${n_events}" "${THREADS}" "${cfg}" "${cmdstr}" \
      <<'PY'
import json, sys
(path, tag, params, seeds, n, threads, cfg, cmd) = sys.argv[1:]
p = json.loads(params)
p.update({"events": int(n), "threads": int(threads), "seeds": json.loads(seeds),
          "config": cfg, "geant4": "11.4.3", "stage": "S01-step3",
          "command": cmd})
with open(path, "w") as f:
    json.dump({"run_id": f"S01_{tag}", "params": p}, f, indent=2, default=str)
    f.write("\n")
PY

  echo "$(date -u +%FT%TZ) START S01_${tag}: ${cmdstr}" >> "${log}"
  local t0=$(date +%s)
  "${cmd[@]}" >> "${log}" 2>&1
  local rc=$?
  local dur=$(( $(date +%s) - t0 ))

  local events="-" exposure="-" size="-" status="error"
  if [ ${rc} -eq 0 ] && [ -f "${outfile}" ]; then
    status="ok"
    events=$(awk '/^events generated/{print $3}' "${outfile}.summary.txt")
    exposure=$(awk '/equivalent exposure/{print $3}' "${outfile}.summary.txt")
    size=$(stat -c %s "${outfile}")
  fi
  # NOTE: the run parameters are read back from ${outdir}/run.json, written
  # above.  The E02 driver re-parsed the raw params JSON argument here, which
  # never contains "threads" -> KeyError: 'threads' after the run finished.
  local recfile="${outdir}/record.json"
  uv run --quiet python - "${outdir}/run.json" "${tag}" "${events}" \
      "${exposure}" "${size}" "${dur}" "${status}" "${rc}" \
      <<'PY' > "${recfile}"
import json, sys, datetime as dt, socket
(run_json, tag, events, exposure, size, dur, status, rc) = sys.argv[1:]
with open(run_json) as f:
    p = json.load(f)["params"]
rec = {"run_id": f"S01_{tag}", "exp_id": "S01",
       "timestamp": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
       "hardware": {"host": socket.gethostname(),
                    "threads_per_run": int(p.get("threads", 1))},
       "params": p,
       "metrics": {"events_generated": int(events) if events not in ("-", "") else None,
                   "exposure": float(exposure) if exposure not in ("-", "") else None,
                   "output_bytes": int(size) if size not in ("-", "") else None},
       "duration_sec": int(dur), "status": status,
       "notes": f"scripts/run_s01.sh step-3 anchor {tag}, sim rc {rc}"}
print(json.dumps(rec))
PY
  { flock 9; cat "${recfile}" >> "${RESULTS}"; } 9>>"${RESULTS}"
  echo "$(date -u +%FT%TZ) END S01_${tag} status=${status} duration=${dur}s rc=${rc}" >> "${log}"

  if [ ${rc} -eq 0 ]; then
    uv run python tools/analysis/digitise_reco.py "${outfile}" \
        -o "${outdir}/digi" > "${outdir}/digi.log" 2>&1 \
      || echo "WARNING: digitisation failed for S01_${tag}" >&2
  fi
}

P_REF='{"generator": "standard", "disk_radius_m": 2.0, "disk_centre": "detector",
 "theta_max_deg": 17, "outside_air_material": "vacuum", "void": null,
 "purpose": "S01 step-3 shared reference; every void run is a prefix"}'
P_L4='{"generator": "standard", "disk_radius_m": 2.0, "disk_centre": "detector",
 "theta_max_deg": 17, "outside_air_material": "vacuum",
 "void": {"shape": "box", "size_m": 4.0, "centre_m": [0, 0, 14.600919690150668],
          "rot_deg": 61, "material": "G4_AIR"},
 "paired_reference": "S01_ref", "paired_prefix": true}'
P_L3='{"generator": "standard", "disk_radius_m": 2.0, "disk_centre": "detector",
 "theta_max_deg": 17, "outside_air_material": "vacuum",
 "void": {"shape": "box", "size_m": 3.0, "centre_m": [0, 0, 14.600919690150668],
          "rot_deg": 61, "material": "G4_AIR"},
 "paired_reference": "S01_ref", "paired_prefix": true}'
# review r1 §4: S01_void_chimney_1x1x6 is dropped (not decision-relevant; the
# non-cubic-void sim change is reviewed once with E03's own non-cubic needs).

run_one ref                 "${N_REF}"  configs/geometry/sw_stairs_15m_az61_full.cfg "${P_REF}"
run_one void_L4.0           "${N_L4}"   experiments/configs/S01_geom_L4.0.cfg  "${P_L4}"
run_one void_L3.0           "${N_L3}"   experiments/configs/S01_geom_L3.0.cfg  "${P_L3}"

rm -f "experiments/pids/S01_driver.pid"
cat <<'EOF'
S01 step-3 plan finished.  Next: the surrogate amplitude/shape check on each
anchor (S01 validation criterion 3) before any atlas extrapolation.
EOF

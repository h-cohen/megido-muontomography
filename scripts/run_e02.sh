#!/usr/bin/env bash
# E02 Stage 1 full-run driver — review r1 plan (standard generator).
#
# THIS PLAN IS NOT LAUNCHED BY THE DRIVER UNLESS E02_ALLOW_LAUNCH=1.
#
# Plan (experiments/reviews/E02_r1.md, PI decisions 2026-12-05):
#
#   1. Full-acceptance null reference r_i^0 (blind scan + toys):
#        standard generator, disk centred on the detector, r_disk = 2 m,
#        theta <= 40 deg, vacuum outside the rock.
#        Extend the existing runs/E02_amendA/fullacc_ref (1.2e6 events,
#        seeds 12345 67890) by 1.8e6 events in a NEW directory
#        runs/E02_fullacc_ext with DIFFERENT, recorded seeds (31415 27182),
#        for 3.0e6 total.  The two samples are independent, so the analysis
#        sums their counts and exposures (--null twice).
#
#   2. Void scan: ONE shared paired reference + six void runs,
#        standard generator: disk r = 2 m on the detector, vacuum outside,
#        theta <= 17 deg, identical seeds 12345 67890 in every run.
#        N(L=0.3) is the reference length, so every void run is an
#        event-identical prefix of the reference (the pilot runs are
#        prefixes too, which gives a free consistency check).
#
# N sizing: from the standard-generator pilots (runs/E02_pilot, 500k, same
# generator and seed pair).  With the recentred 3x3 central window the
# L = 0.3 m pair has E/S = 0.506 at N = 5e5, so the 20 % MC target needs
# N = 5e5 * (0.506/0.20)^2 = 3.2e6.  That fixes the reference length and
# the L = 0.3 run.  The larger L are scaled down from the pilot 5x5 spill
# check (the 3x3 window truncates the image for L >= 0.7); the table sums
# to 1.17e7 generated events, i.e. the reviewer's ~1.2e7 / ~12 h.
#
# Budget: <= 30 h wall at <= 48 threads, <= 50 GB output.  The dry run
# prints the measured-cost estimate; the launch path refuses to exceed 30 h.
#
# Historical note (kept deliberately): the Amendment A void-targeted
# generator and its pilots (runs/E02_amendA/tgt*, tgtref*) are a documented
# NEGATIVE result — at equal N the standard generator is more MC-efficient
# (E/S 0.25 vs 0.65 at L = 0.3 m; see the implementation notes A.10(1)).
# The targeted code stays in the repository for reference; it is NOT used here.
#
# Usage:
#   scripts/run_e02.sh                 # dry run: print the plan, launch nothing
#   E02_ALLOW_LAUNCH=1 scripts/run_e02.sh
set -o pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT}"
source scripts/g4env.sh

CFG=configs/geometry/sw_stairs_15m_az61_full.cfg
THREADS=${THREADS:-48}
DISK_R=2.0
THETA_SCAN=17
THETA_FULLACC=40
VOID_Z=14.600919690150668
VOID_ROT=61
# one seed pair for the whole paired scan (the pilots used the same pair, so
# the pilot events are prefixes of these runs)
SEEDS="12345 67890"
SEEDS_JSON="[12345, 67890]"
# the full-acceptance extension is an independent sample: different seeds
EXT_SEEDS="31415 27182"
EXT_SEEDS_JSON="[31415, 27182]"
N_REF=3200000
N_EXT=1800000
N_FULLACC_EXISTING=1200000
RESULTS=experiments/results.jsonl

# Measured throughput (scripts/run_e02.sh notes, runs/E02_pilot, 32 threads):
#   4.06 ms/event at theta <= 17 deg; 6.6 ms/event at theta <= 40 deg.
# Scale linearly with 32/THREADS (shared machine; conservative).
MS_SCAN_32=0.00406
MS_FULLACC_32=0.0066
DISK_BYTES=55          # sim ROOT + digi tracks per event (Amendment A pilots)

# Per-run N (void runs); L = 0.3 equals the reference length by construction.
SIZES=(2.0 1.5 1.0 0.7 0.5 0.3)
declare -A N=(
  [2.0]=600000
  [1.5]=800000
  [1.0]=1000000
  [0.7]=1300000
  [0.5]=1600000
  [0.3]=3200000
)
for L in "${SIZES[@]}"; do
  if [ "${N[$L]}" -gt "${N_REF}" ]; then
    echo "ERROR: N(L=${L})=${N[$L]} exceeds the reference ${N_REF}:" \
         "a void run must be a prefix of the reference." >&2
    exit 2
  fi
done

# ---- plan + budget --------------------------------------------------------
scan_events=${N_REF}
for L in "${SIZES[@]}"; do scan_events=$(( scan_events + N[$L] )); done
total_new=$(( scan_events + N_EXT ))
s_scan=$(awk -v n="${scan_events}" -v s="${MS_SCAN_32}" -v t="${THREADS}" \
         'BEGIN{printf "%.0f", n*s*32/t}')
s_ext=$(awk -v n="${N_EXT}" -v s="${MS_FULLACC_32}" -v t="${THREADS}" \
        'BEGIN{printf "%.0f", n*s*32/t}')
wall_h=$(awk -v a="${s_scan}" -v b="${s_ext}" \
         'BEGIN{printf "%.2f", (a+b)/3600}')
wall_h32=$(awk -v n="${scan_events}" -v m="${N_EXT}" \
           -v s="${MS_SCAN_32}" -v f="${MS_FULLACC_32}" \
           'BEGIN{printf "%.2f", (n*s+m*f)/3600}')
disk_gb=$(awk -v n="${total_new}" -v b="${DISK_BYTES}" \
          'BEGIN{printf "%.2f", n*b/1e9}')
tot_null=$(( N_FULLACC_EXISTING + N_EXT ))

echo "E02 Stage 1 plan (standard generator; review r1) — DRY RUN by default"
printf '  %-26s %10s  %s\n' "run" "N" "generator"
printf '  %-26s %10d  %s\n' "E02_full_ref" "${N_REF}" \
       "standard disk r=2 m on detector, theta<=${THETA_SCAN}, vacuum"
for L in "${SIZES[@]}"; do
  printf '  %-26s %10d  %s\n' "E02_void_L${L}" "${N[$L]}" \
         "same generator/seeds; void ${L} m; prefix of the reference"
done
printf '  %-26s %10d  %s\n' "E02_fullacc_ext" "${N_EXT}" \
       "standard disk r=2 m, theta<=${THETA_FULLACC}, vacuum, seeds ${EXT_SEEDS}"
echo "  full-acceptance null: ${N_FULLACC_EXISTING} (existing, seeds 12345 67890)" \
     "+ ${N_EXT} (new, seeds ${EXT_SEEDS}) = ${tot_null} events"
echo "  total generated events (new): ${total_new}" \
     "(scan ${scan_events} + fullacc extension ${N_EXT})"
echo "  threads: ${THREADS}; wall estimate: ~${wall_h} h" \
     "(scan ${s_scan} s + extension ${s_ext} s); ~${wall_h32} h at 32 threads"
echo "  output estimate: ~${disk_gb} GB sim+digi (spec: <= 30 h at <= 48" \
     "threads, <= 50 GB)"
echo "  seeds: scan 12345 67890 (all paired runs); extension ${EXT_SEEDS}"

if [ "${E02_ALLOW_LAUNCH:-0}" != "1" ]; then
  echo "NOT LAUNCHED (dry run).  Set E02_ALLOW_LAUNCH=1 only after the" >&2
  echo "independent review / user approves the plan and the cost." >&2
  exit 0
fi
if awk -v h="${wall_h}" 'BEGIN{exit !(h>30)}'; then
  echo "ABORT: the plan exceeds the 30 h spec budget." >&2
  exit 2
fi

mkdir -p experiments/logs experiments/pids experiments/configs
echo "$$" > "experiments/pids/E02_driver.pid"

run_one() {
  local tag="$1" n_events="$2" seeds="$3" seeds_json="$4" params="$5"
  shift 5
  local outdir="runs/E02_${tag}"
  local mac="experiments/configs/E02_${tag}.mac"
  local log="experiments/logs/E02_${tag}.log"
  local outfile="${outdir}/sim/rock.root"
  local progress=$(( n_events / 20 > 10000 ? n_events / 20 : 10000 ))

  mkdir -p "${outdir}/sim"
  sed -e "s/^\/random\/setSeeds .*/\/random\/setSeeds ${seeds}/" \
      -e "s/^\/run\/beamOn .*/\/run\/beamOn ${n_events}/" \
      -e "s/^\/run\/printProgress .*/\/run\/printProgress ${progress}/" \
      sim/macros/production.mac > "${mac}"
  cp "${mac}" "${outdir}/sim/run.mac"

  local -a cmd=(build/sim/megiddo_sim "${CFG}" "${outdir}/sim/run.mac" \
      -t "${THREADS}" --outside-air vacuum "$@" --out "${outfile}")
  local cmdstr="${cmd[*]}"

  # every record carries the actual parameters (review r1 #4): the params
  # JSON is built here from the values passed to this run, not hard-coded.
  uv run --quiet python - "${outdir}/run.json" "${tag}" "${params}" \
      "${seeds_json}" "${n_events}" "${THREADS}" "${CFG}" "${cmdstr}" \
      <<'PY'
import json, sys
(path, tag, params, seeds, n, threads, cfg, cmd) = sys.argv[1:]
p = json.loads(params)
p.update({"events": int(n), "threads": int(threads), "seeds": json.loads(seeds),
          "config": cfg, "geant4": "11.4.3", "stage": "1-review-r1",
          "command": cmd})
with open(path, "w") as f:
    json.dump({"run_id": f"E02_{tag}", "params": p}, f, indent=2, default=str)
    f.write("\n")
PY

  echo "$(date -u +%FT%TZ) START E02_${tag}: ${cmdstr}" >> "${log}"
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
  uv run --quiet python - "${tag}" "${params}" "${seeds_json}" "${events}" \
      "${exposure}" "${size}" "${dur}" "${status}" "${rc}" \
      <<'PY' >> "${RESULTS}"
import json, sys, datetime as dt
(tag, params, seeds, events, exposure, size, dur, status, rc) = sys.argv[1:]
p = json.loads(params)
rec = {"run_id": f"E02_{tag}", "exp_id": "E02",
       "timestamp": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
       "hardware": {"host": "hpc-node9", "threads_per_run": int(p["threads"])},
       "params": p,
       "metrics": {"events_generated": int(events) if events not in ("-", "") else None,
                   "exposure": float(exposure) if exposure not in ("-", "") else None,
                   "output_bytes": int(size) if size not in ("-", "") else None},
       "duration_sec": int(dur), "status": status,
       "notes": f"scripts/run_e02.sh review-r1 run {tag}, sim rc {rc}"}
print(json.dumps(rec))
PY
  echo "$(date -u +%FT%TZ) END E02_${tag} status=${status} duration=${dur}s rc=${rc}" >> "${log}"

  if [ ${rc} -eq 0 ]; then
    uv run python tools/analysis/digitise_reco.py "${outfile}" \
        -o "${outdir}/digi" > "${outdir}/digi.log" 2>&1 \
      || echo "WARNING: digitisation failed for E02_${tag}" >&2
  fi
}

# ---- 1. full-acceptance null extension (new dir, different seeds) ---------
P_EXT=$(cat <<JSON
{"generator": "standard", "disk_radius_m": ${DISK_R},
 "disk_centre": "detector", "theta_max_deg": ${THETA_FULLACC},
 "outside_air_material": "vacuum",
 "extends": "runs/E02_amendA/fullacc_ref (1.2e6, seeds 12345 67890)",
 "n_total_after_extension": $((${N_FULLACC_EXISTING} + ${N_EXT})),
 "purpose": "blind-scan null map; independent of the 1.2e6 sample"}
JSON
)
run_one fullacc_ext "${N_EXT}" "${EXT_SEEDS}" "${EXT_SEEDS_JSON}" "${P_EXT}" \
    --theta-max "${THETA_FULLACC}" --disk-radius "${DISK_R}"

# ---- 2. shared paired reference (no void) ---------------------------------
P_REF=$(cat <<JSON
{"generator": "standard", "disk_radius_m": ${DISK_R},
 "disk_centre": "detector", "theta_max_deg": ${THETA_SCAN},
 "outside_air_material": "vacuum", "void": null,
 "purpose": "shared paired reference; every void run is a prefix of it"}
JSON
)
run_one full_ref "${N_REF}" "${SEEDS}" "${SEEDS_JSON}" "${P_REF}" \
    --theta-max "${THETA_SCAN}" --disk-radius "${DISK_R}"

# ---- 3. six void runs, each a prefix of the reference ---------------------
for L in "${SIZES[@]}"; do
  P_VOID=$(cat <<JSON
{"generator": "standard", "disk_radius_m": ${DISK_R},
 "disk_centre": "detector", "theta_max_deg": ${THETA_SCAN},
 "outside_air_material": "vacuum",
 "void": {"shape": "box", "size_m": ${L},
          "centre_m": [0.0, 0.0, ${VOID_Z}], "rot_deg": ${VOID_ROT},
          "material": "G4_AIR"},
 "paired_reference": "E02_full_ref", "paired_prefix": true,
 "purpose": "delta r(L) = n_void - n_reference over the same event prefix"}
JSON
  )
  run_one "void_L${L}" "${N[$L]}" "${SEEDS}" "${SEEDS_JSON}" "${P_VOID}" \
      --theta-max "${THETA_SCAN}" --disk-radius "${DISK_R}" \
      --void-shape box --void-size "${L}" \
      --void-center "0 0 ${VOID_Z}" --void-rot "${VOID_ROT}" \
      --void-material G4_AIR
done

rm -f "experiments/pids/E02_driver.pid"
cat <<'EOF'
E02 full plan finished.  Next: run the frozen analysis, e.g.

uv run python tools/analysis/void_detection.py \
  --reference runs/E02_full_ref/digi/tracks.npz \
  --null runs/E02_amendA/fullacc_ref/digi/tracks.npz \
  --null runs/E02_fullacc_ext/digi/tracks.npz \
  --void L2.0=runs/E02_void_L2.0/digi/tracks.npz \
  --void L1.5=runs/E02_void_L1.5/digi/tracks.npz \
  --void L1.0=runs/E02_void_L1.0/digi/tracks.npz \
  --void L0.7=runs/E02_void_L0.7/digi/tracks.npz \
  --void L0.5=runs/E02_void_L0.5/digi/tracks.npz \
  --void L0.3=runs/E02_void_L0.3/digi/tracks.npz \
  --bin-deg 3.0 --sys 0,0.01,0.02,0.05 --ntoys 10000 --ntoys-signal 1000 \
  -o runs/E02_analysis

# secondary binning: repeat with --bin-deg 1.5 -o runs/E02_analysis/bin1p5
EOF

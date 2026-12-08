#!/usr/bin/env bash
# C01 — open-sky flux calibration (spec experiments/specs/C01_flux_calibration.md).
#
# THIS PLAN IS NOT LAUNCHED BY THE DRIVER UNLESS C01_ALLOW_LAUNCH=1.
#
# Usage:
#   scripts/run_c01.sh              # dry run of the full plan, launch nothing
#   scripts/run_c01.sh pilot        # dry run of the 45 min pilot
#   C01_ALLOW_LAUNCH=1 scripts/run_c01.sh pilot
#   C01_ALLOW_LAUNCH=1 scripts/run_c01.sh full
#
# What it runs (one Geant4 job per row, each its own dir / macro / log / pid):
#   C01_sky_r2       open sky, G4_Galactic outside, E_min 0.2 GeV, theta<=81,
#                    generation disk r = 2 m  -> the calibration map
#   C01_sky_r3       the same at r = 3 m, 10 % of N  -> nested disk check
#   C01_sky_r0p48    the same at the E02 default r = 0.479 m -> truncation
#                    cross-check (if a *smaller* disk gives the same rate, the
#                    acceptance is fully captured)
# then digitise_reco.py (position3_v1, as_fitted) and the Poisson-likelihood
# fit (tools/analysis/flux_calibration.py).
#
# Measured cost (scripts/run_c01.sh pilot, 2026-12-06, 8 threads on a shared
# machine while E02 held 32 threads; experiments/reviews/C01_notes.md §3):
#   sim wall per generated event: 0.93 ms (r = 2 m), 1.16 ms (r = 3 m),
#                                 1.23 ms (r = 0.479 m)
#   digi 0.002 s per 1000 ntuple events
#   selection fraction 0.297 % (r = 2 m), 0.156 % (r = 3 m), 5.23 % (r=.479 m)
#   -> 0.31 s per selected track at r = 2 m, 0.024 s at r = 0.479 m
#
# Full-run sizing (notes §4): the spec's "MC error <= 1/2 the data error per
# used bin" needs N_sel >= 4 x N_data(used) = 4 x 1.46e7 = 5.8e7 selected
# tracks -> 380 h at r = 0.479 m or ~5000 h at r = 2 m.  Infeasible; the plan
# below is sized by the 8 h / 8 thread budget and quotes the resulting MC
# error (sigma_k ~ 0.6 %) as the MC systematic.
set -o pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT}"
source scripts/g4env.sh

MODE="${1:-full}"
THREADS="${THREADS:-8}"          # E02 holds 32 on this shared machine
CFG=configs/geometry/sw_stairs_15m_az61_full.cfg
THETA=81
EMIN=0.2
RESULTS=experiments/results.jsonl

MS_PER_EVENT_8T=0.0015           # measured 0.93-1.23 ms; x1.6 margin
DISK_BYTES=110                   # bound: 6 B/event (r=2) .. 102 B/event (r=.479)
PILOT_WALL_CAP=2700              # 45 min
FULL_WALL_CAP=28800              # 8 h
FULL_DISK_CAP=5000000000         # 5 GB

# tag:n_events:disk_radius_m:seed1:seed2
if [ "${MODE}" = "pilot" ]; then
  RUNS=(
    "C01_pilot_r2:700000:2.0:20261206:1017"
    "C01_pilot_r3:70000:3.0:20261207:1018"
    "C01_pilot_r0p48:150000:0.479327:20261208:1019"
  )
  FIT_OUT=runs/C01_fit_pilot
  FIT_BIN=20
  WALL_CAP=${PILOT_WALL_CAP}
else
  # Sized to the pilot cost: 12.96e6 events ~ 3.6 h at the measured rates,
  # 5.4 h at the x1.6 margin; ~1.3 GB.  N_sel(r=2) ~ 2.9e4, N_sel(r=.479) ~ 1.3e5.
  RUNS=(
    "C01_sky_r2:9600000:2.0:20261206:1017"
    "C01_sky_r3:960000:3.0:20261207:1018"
    "C01_sky_r0p48:2400000:0.479327:20261208:1019"
  )
  FIT_OUT=runs/C01_fit
  FIT_BIN=100
  WALL_CAP=${FULL_WALL_CAP}
fi

total_events=0
total_bytes=0
for row in "${RUNS[@]}"; do
  IFS=: read -r tag n r s1 s2 <<< "${row}"
  total_events=$(( total_events + n ))
  total_bytes=$(( total_bytes + n * DISK_BYTES ))
done
wall_s=$(awk -v n="${total_events}" -v s="${MS_PER_EVENT_8T}" 'BEGIN{printf "%.0f", n*s}')
disk_b=$(awk -v n="${total_events}" -v b="${DISK_BYTES}" 'BEGIN{printf "%.0f", n*b}')

echo "C01 ${MODE} plan — DRY RUN by default"
printf '  %-24s %10s %8s  %s\n' "run" "N" "disk[m]" "generator"
for row in "${RUNS[@]}"; do
  IFS=: read -r tag n r s1 s2 <<< "${row}"
  printf '  %-24s %10d %8s  open sky, G4_Galactic, E_min %s GeV, theta<=%s, seeds %s %s\n' \
         "${tag}" "${n}" "${r}" "${EMIN}" "${THETA}" "${s1}" "${s2}"
done
echo "  threads: ${THREADS}; total generated events ${total_events}"
echo "  wall estimate: ~$(awk -v s="${wall_s}" 'BEGIN{printf "%.1f", s/3600}') h" \
     "(cap $(awk -v s="${WALL_CAP}" 'BEGIN{printf "%.1f", s/3600}') h);" \
     "disk estimate: ~$(awk -v b="${disk_b}" 'BEGIN{printf "%.2f", b/1e9}') GB" \
     "(= sim ROOT; digi npz ~0.6 kB per ntuple event)"
echo "  selection fraction 0.297 % at r=2 m / 5.23 % at r=0.479 m (measured)" \
     "-> ~$(awk -v n="${total_events}" 'BEGIN{printf "%.0f", n*0.00297}') selected tracks total"
echo "  fit: bin-n ${FIT_BIN} -> ${FIT_OUT}/fit.json"

if [ "${C01_ALLOW_LAUNCH:-0}" != "1" ]; then
  echo "NOT LAUNCHED (dry run).  Set C01_ALLOW_LAUNCH=1 only after the" >&2
  echo "independent review / user approves the plan and the cost." >&2
  exit 0
fi
if [ "${wall_s}" -gt "${WALL_CAP}" ]; then
  echo "ABORT: the plan exceeds the ${WALL_CAP} s wall budget." >&2
  exit 2
fi
if [ "${MODE}" = "full" ] && [ "${disk_b}" -gt "${FULL_DISK_CAP}" ]; then
  echo "ABORT: the plan exceeds the 5 GB spec budget." >&2
  exit 2
fi

mkdir -p experiments/logs experiments/pids experiments/configs
echo "$$" > "experiments/pids/C01_driver.pid"

run_one() {
  local tag="$1" n_events="$2" radius="$3" seeds="$4"
  local outdir="runs/${tag}"
  local mac="experiments/configs/${tag}.mac"
  local log="experiments/logs/${tag}.log"
  local outfile="${outdir}/sim/sky.root"
  local progress=$(( n_events / 20 > 20000 ? n_events / 20 : 20000 ))
  local seeds_json="[${seeds%%:*}, ${seeds##*:}]"

  mkdir -p "${outdir}/sim"
  sed -e "s|^/random/setSeeds .*|/random/setSeeds ${seeds/:/ }|" \
      -e "s|^/run/beamOn .*|/run/beamOn ${n_events}|" \
      -e "s|^/run/printProgress .*|/run/printProgress ${progress}|" \
      sim/macros/production.mac > "${mac}"
  cp "${mac}" "${outdir}/sim/run.mac"

  local -a cmd=(build/sim/megiddo_sim "${CFG}" "${outdir}/sim/run.mac" \
      -t "${THREADS}" --sky --emin "${EMIN}" --theta-max "${THETA}" \
      --disk-radius "${radius}" --outside-air vacuum --out "${outfile}")
  local cmdstr="${cmd[*]}"

  uv run --quiet python - "${outdir}/run.json" "${tag}" "${n_events}" \
      "${radius}" "${seeds_json}" "${THREADS}" "${cmdstr}" "${MODE}" <<'PY'
import json, sys
(path, tag, n, radius, seeds, threads, cmd, mode) = sys.argv[1:]
p = {"generator": "standard-open-sky", "outside_air_material": "vacuum",
     "rock_material": "air", "emin_gev": 0.2, "theta_max_deg": 81,
     "disk_radius_m": float(radius), "disk_centre": "detector",
     "events": int(n), "threads": int(threads), "seeds": json.loads(seeds),
     "config": "configs/geometry/sw_stairs_15m_az61_full.cfg",
     "geant4": "11.4.3", "stage": f"C01-{mode}", "command": cmd,
     "purpose": "open-sky flux calibration map (C01)"}
with open(path, "w") as f:
    json.dump({"run_id": tag, "params": p}, f, indent=2)
    f.write("\n")
PY

  echo "$(date -u +%FT%TZ) START ${tag}: ${cmdstr}" >> "${log}"
  local t0=$(date +%s)
  "${cmd[@]}" >> "${log}" 2>&1
  local rc=$?
  local dur=$(( $(date +%s) - t0 ))

  local events="-" exposure="-" size="-" status="error"
  if [ ${rc} -eq 0 ] && [ -f "${outfile}" ]; then
    status="ok"
    events=$(awk '/^events generated/{print $3}' "${outfile}.summary.txt")
    exposure=$(awk '/^equivalent exposure/{print $3}' "${outfile}.summary.txt")
    size=$(stat -c %s "${outfile}")
  fi
  local rec
  rec=$(uv run --quiet python - "${tag}" "${n_events}" "${radius}" "${seeds_json}" \
      "${events}" "${exposure}" "${size}" "${dur}" "${status}" "${rc}" \
      "${THREADS}" "${MODE}" <<'PY'
import json, sys, datetime as dt
(tag, n, radius, seeds, events, exposure, size, dur, status, rc,
 threads, mode) = sys.argv[1:]
rec = {"run_id": tag, "exp_id": "C01",
       "timestamp": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
       "hardware": {"host": "hpc-node9", "threads_per_run": int(threads)},
       "params": {"generator": "standard-open-sky", "outside_air_material": "vacuum",
                  "emin_gev": 0.2, "theta_max_deg": 81,
                  "disk_radius_m": float(radius), "events": int(n),
                  "seeds": json.loads(seeds), "stage": f"C01-{mode}",
                  "config": "configs/geometry/sw_stairs_15m_az61_full.cfg",
                  "geant4": "11.4.3"},
       "metrics": {"events_generated": int(events) if events not in ("-", "") else None,
                   "exposure": float(exposure) if exposure not in ("-", "") else None,
                   "output_bytes": int(size) if size not in ("-", "") else None},
       "duration_sec": int(dur), "status": status,
       "notes": f"scripts/run_c01.sh {mode} run {tag}, sim rc {rc}"}
print(json.dumps(rec))
PY
)
  printf '%s\n' "${rec}" | flock "${RESULTS}" tee -a "${RESULTS}" > /dev/null
  printf '%s\n' "${rec}" | uv run --quiet python -c \
      'import json,sys; r=json.load(sys.stdin); print(json.dumps({k: r[k] for k in ("run_id","status","duration_sec")}))'
  echo "$(date -u +%FT%TZ) END ${tag} status=${status} duration=${dur}s rc=${rc}" >> "${log}"

  if [ ${rc} -eq 0 ]; then
    echo "$(date -u +%FT%TZ) START digi ${tag}" >> "${log}"
    uv run python tools/analysis/digitise_reco.py "${outfile}" \
        -o "${outdir}/digi" >> "${log}" 2>&1 \
      || echo "WARNING: digitisation failed for ${tag}" >&2
    echo "$(date -u +%FT%TZ) END digi ${tag}" >> "${log}"
  fi
}

for row in "${RUNS[@]}"; do
  IFS=: read -r tag n r s1 s2 <<< "${row}"
  run_one "${tag}" "${n}" "${r}" "${s1}:${s2}"
done

# ---- fit ----------------------------------------------------------------
sims=(runs/C01_*_r2/digi/tracks.npz runs/C01_pilot_r2/digi/tracks.npz)
main_sim=""
for s in "${sims[@]}"; do
  if [ -f "${s}" ]; then main_sim="${s}"; break; fi
done
alt=""
for s in runs/C01_sky_r3/digi/tracks.npz runs/C01_pilot_r3/digi/tracks.npz; do
  [ -f "${s}" ] && alt="${s}" && break
done
if [ -n "${main_sim}" ]; then
  args=(--sim "${main_sim}" --bin-n "${FIT_BIN}" --variations -o "${FIT_OUT}")
  [ -n "${alt}" ] && args+=(--sim-alt "${alt}")
  echo "$(date -u +%FT%TZ) fit -> ${FIT_OUT}" | tee -a experiments/logs/C01_fit.log
  uv run python tools/analysis/flux_calibration.py "${args[@]}" \
      >> experiments/logs/C01_fit.log 2>&1 || echo "WARNING: fit failed" >&2
else
  echo "WARNING: no simulated tracks found; fit skipped" >&2
fi

# ---- tight-disk cross-check (same selection, 16x the statistics) ----------
tight=""
for s in runs/C01_sky_r0p48/digi/tracks.npz runs/C01_pilot_r0p48/digi/tracks.npz; do
  if [ -f "${s}" ]; then tight="${s}"; break; fi
done
if [ -n "${tight}" ]; then
  echo "$(date -u +%FT%TZ) fit tight disk -> ${FIT_OUT}_tight" \
      | tee -a experiments/logs/C01_fit.log
  uv run python tools/analysis/flux_calibration.py --sim "${tight}" \
      --bin-n "${FIT_BIN}" -o "${FIT_OUT}_tight" \
      >> experiments/logs/C01_fit.log 2>&1 \
    || echo "WARNING: tight-disk fit failed" >&2
fi

rm -f "experiments/pids/C01_driver.pid"
cat <<'EOF'
C01 driver finished.  Next: read runs/C01_fit*/fit.json, record the numbers in
experiments/reviews/C01_notes.md and apply k to the E02 maps.
EOF

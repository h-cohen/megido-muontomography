#!/usr/bin/env bash
# E10 driver — single void, several sizes, 2-3 tunnel stations.
# Spec: experiments/specs/E10_multistation_void_size.md (+ Amendments A, B)
#
#   scripts/run_e10.sh --plan stage1|stage2 [e10_plan.py options]
#         print the plan, windows, wall-time and output-size estimates; launches nothing
#   scripts/run_e10.sh --smoke
#         <= 2000 events, sw_stairs L4 void, runs/E10_smoke (<= 2 min, 8 threads)
#   scripts/run_e10.sh --check-gate
#         check the review gate only (exit 0 = approved)
#   E10_ALLOW_LAUNCH=1 scripts/run_e10.sh --launch stage1|stage2 [options]
#         the real runs; refused unless E10_ALLOW_LAUNCH=1 and the LATEST
#         experiments/reviews/E10_r<N>.md has a line '^VERDICT: APPROVE'
#
# Run parameters come from `e10_plan.py --emit-env`, which prints shell-quoted
# KEY='VALUE' lines that are eval'd — no tab/space-separated field parsing (the
# E07 record bug).  Each run: isolated dir runs/E10_<stage>_<station>_<tag>/,
# PID file experiments/pids/<tag>.pid, log experiments/logs/<tag>.log, and a
# schema-checked record in experiments/results.jsonl (also for failed runs).
set -o pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT}"

PLAN="uv run --quiet python tools/analysis/e10_plan.py"
REVIEW_DIR=${E10_REVIEW_DIR:-experiments/reviews}

usage() { sed -n 2,16p "${BASH_SOURCE[0]}"; exit "${1:-2}"; }

review_gate() {   # the LATEST E10_r<N>.md must contain "VERDICT: APPROVE" (review r1 M3)
  REVIEW=$(ls "${REVIEW_DIR}"/E10_r[0-9]*.md 2>/dev/null | sort -V | tail -1)
  if [ -z "${REVIEW}" ] || ! grep -q '^VERDICT: APPROVE' "${REVIEW}"; then
    echo "ABORT: latest E10 review (${REVIEW:-none}) has no '^VERDICT: APPROVE' line" >&2
    return 1
  fi
  echo "review gate OK: ${REVIEW}"
}

mode="" stage=""
case "${1:-}" in
  --plan)   mode=plan;   stage="${2:-}"; shift 2 || usage ;;
  --launch) mode=launch; stage="${2:-}"; shift 2 || usage ;;
  --smoke)  mode=smoke;  stage=stage1;   shift ;;
  --check-gate) review_gate; exit $? ;;
  *) usage ;;
esac
case "${stage}" in stage1|stage2) ;; *) echo "ABORT: stage must be stage1|stage2" >&2; exit 2 ;; esac
EXTRA=("$@")

if [ "${mode}" = "plan" ]; then
  exec ${PLAN} --stage "${stage}" --check-windows "${EXTRA[@]}"
fi

# Geant4 environment
if [ -z "${G4ENSDFSTATEDATA:-}" ]; then
  # shellcheck disable=SC1091
  source scripts/g4env.sh || { echo "ABORT: cannot set up the Geant4 env" >&2; exit 2; }
fi
mkdir -p experiments/logs experiments/pids

run_one() {   # run_one <index> [--smoke]
  local idx="$1"; shift
  local envtxt
  envtxt=$(${PLAN} --stage "${stage}" "${EXTRA[@]}" "$@" --emit-env "${idx}") || {
    echo "ABORT: cannot prepare run ${idx}" >&2; return 1; }
  # shellcheck disable=SC2086
  eval "${envtxt}"
  local log="experiments/logs/${E10_TAG}.log"
  if [ -e "${E10_OUT}" ]; then
    echo "ABORT: ${E10_OUT} exists (isolated run dirs are never overwritten)" >&2
    return 1
  fi
  local -a cmd
  eval "cmd=(${E10_CMD})"
  echo "$(date -u +%FT%TZ) START ${E10_TAG} N=${E10_N} threads=${E10_THREADS} seeds=${E10_SEED1}/${E10_SEED2} disk=${E10_DISK_R} window_theta=[${E10_WINDOW_THETA}] window_phi=[${E10_WINDOW_PHI}] ${E10_CMD}" >> "${log}"
  local t0 rc=0 pid
  t0=$(date +%s)
  nohup "${cmd[@]}" >> "${log}" 2>&1 &
  pid=$!
  echo "${pid}" > "experiments/pids/${E10_TAG}.pid"
  # verify startup: a missing mesh/bars or a fatal exception must fail here
  local waited=0
  while [ ${waited} -lt 180 ]; do
    grep -qE "events generated|G4Exception.*Fatal|is not a TMESH" "${log}" && break
    kill -0 "${pid}" 2>/dev/null || break
    sleep 5; waited=$((waited + 5))
  done
  if ! kill -0 "${pid}" 2>/dev/null && [ ! -f "${E10_OUT}" ]; then
    echo "ABORT: ${E10_TAG} died during startup (see ${log})" >&2
    tail -20 "${log}" >&2
    ${PLAN} --stage "${stage}" "${EXTRA[@]}" "$@" --record "${E10_RUN_DIR}" --rc 1 \
        --duration $(( $(date +%s) - t0 )) --stage-label "${mode}" >/dev/null 2>&1 || true
    return 1
  fi
  wait "${pid}" || rc=$?
  local dur=$(( $(date +%s) - t0 ))
  echo "$(date -u +%FT%TZ) END ${E10_TAG} duration=${dur}s rc=${rc}" >> "${log}"
  ${PLAN} --stage "${stage}" "${EXTRA[@]}" "$@" --record "${E10_RUN_DIR}" --rc "${rc}" \
      --duration "${dur}" --stage-label "${mode}" || {
    echo "ERROR: record for ${E10_TAG} failed or the run failed (rc ${rc})" >&2
    return 1; }
  echo "  ${E10_TAG}: ok, ${dur} s, N=${E10_N}, disk ${E10_DISK_R} m"
}

if [ "${mode}" = "smoke" ]; then
  EXTRA=(--threads 8 -N 2000)
  echo "=== E10 smoke: <= 2000 events, 8 threads, runs/E10_smoke ==="
  run_one 0 --smoke || exit 3
  exit 0
fi

# ------------------------------------------------------------------ launch
if [ "${E10_ALLOW_LAUNCH:-0}" != "1" ]; then
  echo "=== DRY RUN (nothing launched; set E10_ALLOW_LAUNCH=1) ===" >&2
  exec ${PLAN} --stage "${stage}" --check-windows "${EXTRA[@]}"
fi
review_gate || exit 2
${PLAN} --stage "${stage}" --check-windows "${EXTRA[@]}" || { echo "ABORT: window check or plan failed" >&2; exit 2; }
n=$(${PLAN} --stage "${stage}" "${EXTRA[@]}" --count) || exit 2
for ((i = 0; i < n; i++)); do
  run_one "${i}" || exit 3
done

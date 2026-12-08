#!/usr/bin/env bash
# Launch one E00 run detached from the caller's shell session.
#
#   scripts/launch_run.sh <run_id> '<command>'
#
# Runs <command> from the repository root with the .g4env environment
# (source scripts/g4env.sh) in a new session, so it survives the caller.
# Writes experiments/logs/<run_id>.log and experiments/pids/<run_id>.pid.
set -euo pipefail

run_id=$1
command=$2
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
log="${ROOT}/experiments/logs/${run_id}.log"
pidfile="${ROOT}/experiments/pids/${run_id}.pid"
mkdir -p "$(dirname "${log}")" "$(dirname "${pidfile}")"

setsid nohup bash -c "cd '${ROOT}' && source scripts/g4env.sh && exec ${command}" \
  > "${log}" 2>&1 < /dev/null &
pid=$!
echo "${pid}" > "${pidfile}"
echo "launched ${run_id} pid=${pid} log=${log}"

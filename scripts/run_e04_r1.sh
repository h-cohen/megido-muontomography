#!/bin/bash
# E04 round-1 grid (corrected projection, 99.9 % truncations): one process
# per systematics scenario, <= 11 threads total.  Usage: scripts/run_e04_r1.sh
# [registration json] [outdir] [n-null]
set -u
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
REG="${1:-runs/E04_registered_r1.json}"
OUT="${2:-runs/E04_main_r1}"
NNULL="${3:-10000}"
mkdir -p "$OUT" experiments/logs experiments/pids
SCN="none smooth d1l1 d1l3 d1l10 d3l1 d3l3 d3l10 d5l1 d5l3 d5l10"
rm -f experiments/pids/E04_main_r1.pids
for s in $SCN; do
  nohup uv run python tools/analysis/e04_run.py --stage main \
    --scenarios "$s" --n-null "$NNULL" --n-signal 1000 --n-pilot 200 \
    --reg-file "$REG" --out "$OUT" \
    > "experiments/logs/E04_main_r1_${s}.log" 2>&1 &
  echo $! >> experiments/pids/E04_main_r1.pids
  sleep 1
done
echo "launched $(wc -l < experiments/pids/E04_main_r1.pids) workers (reg $REG)"
wait
echo "all scenarios done"

#!/bin/bash
# E04 main grid: one process per systematics scenario (<= 11 threads total).
set -u
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
OUT=runs/E04_main
mkdir -p "$OUT" experiments/logs experiments/pids
SCN="none smooth d1l1 d1l3 d1l10 d3l1 d3l3 d3l10 d5l1 d5l3 d5l10"
for s in $SCN; do
  nohup uv run python tools/analysis/e04_run.py --stage main \
    --scenarios "$s" --n-null 20000 --n-signal 1000 --n-pilot 200 \
    --out "$OUT" > "experiments/logs/E04_main_${s}.log" 2>&1 &
  echo $! >> experiments/pids/E04_main.pids
  sleep 1
done
echo "launched $(wc -l < experiments/pids/E04_main.pids) workers"
wait
echo "all scenarios done"

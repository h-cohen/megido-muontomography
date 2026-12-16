#!/usr/bin/env bash
# Regenerate the short status report (HTML + PDF + figures) from the current
# repository artifacts.  One command, uv only:
#
#   scripts/make_status_report.sh              # full build
#   scripts/make_status_report.sh --no-pdf     # HTML + figures only
#
# Outputs (overwritten): docs/status/status_report.html,
# docs/status/status_report.pdf, docs/status/figures/*.png and the dated
# archive copies in docs/status/archive/.  One summary line per build is
# appended to docs/status/GENERATION_LOG.md and printed to stdout.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

# Stay polite while Geant4/analysis jobs run elsewhere on the node.
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-4}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-4}"
export NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS:-4}"

PW_LIBS="$PWD/.cache/pwlibs/usr/lib/x86_64-linux-gnu"
if [[ -d "$PW_LIBS" ]]; then
  export LD_LIBRARY_PATH="$PW_LIBS${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
fi

exec nice -n 10 uv run --with playwright==1.65.2 python \
  tools/report/build_status_report.py "$@"

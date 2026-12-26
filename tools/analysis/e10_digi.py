#!/usr/bin/env python3
"""E10 digitisation of one run in its own station frame (review r1 M4, M1, m1).

Per run (``runs/E10_*/plan.json`` from ``e10_plan.py --emit-env``):
1. unsmeared keyed pass -> ``digi_nosmear/`` (kept as the no-smear variant);
   sigma_intr: see :func:`sigma_intr_mm`;
2. smeared keyed pass -> ``digi/`` with sigma_add = sqrt(total^2 - intr^2),
   total = 4 mm nominal (variants 3.5 / 4.5 via ``--sigma-total-mm`` and
   ``--out-name``).
The station azimuth/tilt/sign come from the run's ``digi_cfg.yaml``; the bars
CSV is the station's.  Event-keyed RNG is always on (paired null/void).

usage: uv run python tools/analysis/e10_digi.py runs/E10_stage1_..._L4_r2
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
DIGI = os.path.join(HERE, "digitise_reco.py")


def sigma_intr_mm(summary: dict, cfg: dict) -> tuple[float, str]:
    """Intrinsic sim hit resolution [mm] and its provenance.

    ``position_vs_truth_cm.rms`` (~9 mm) is NOT the intrinsic resolution: it
    includes the branch-mode step and the documented +-0.8 cm absolute phase.
    No clean estimator exists in the summary, so the spec value (2 mm, config
    ``sigma_intr_mm_default_if_unmeasured``) is used and labelled; a measured
    value can be passed with ``--sigma-intr-mm``.
    """
    return float(cfg["digitisation"]["sigma_intr_mm_default_if_unmeasured"]), \
        "config default (spec ~2 mm); position_vs_truth rms is not intrinsic"


def command(info: dict, out_dir: str, cfg: dict, extra: list[str]) -> list[str]:
    d = cfg["digitisation"]
    return [sys.executable, DIGI, info["sim_out"], "--config", info["digi_cfg"],
            "--bars", info["bars"], "--seed", str(d["seed"]), "--keyed-rng",
            "-o", out_dir] + extra


def run(run_dir: str, total_mm: float | None = None, out_name: str = "digi",
        intr_mm: float | None = None) -> dict:
    with open(os.path.join(ROOT, "configs/e10/e10.json")) as f:
        cfg = json.load(f)
    rd = os.path.join(ROOT, run_dir) if not os.path.isabs(run_dir) else run_dir
    info = json.load(open(os.path.join(rd, "plan.json")))
    total = float(total_mm if total_mm is not None
                  else cfg["digitisation"]["sigma_hit_total_mm_nominal"])
    raw = os.path.join(rd, "digi_nosmear")
    r = subprocess.run(command(info, raw, cfg, []), cwd=ROOT, capture_output=True,
                       text=True)
    if r.returncode:
        raise SystemExit(r.stderr[-1500:])
    s = json.load(open(os.path.join(raw, "digitisation_summary.json")))
    if intr_mm is not None:
        intr, how = float(intr_mm), "command line"
    else:
        intr, how = sigma_intr_mm(s, cfg)
    out = os.path.join(rd, out_name)
    r = subprocess.run(command(info, out, cfg, ["--sigma-hit-total-mm", f"{total:g}",
                                                "--sigma-intr-mm", f"{intr:.4f}"]),
                       cwd=ROOT, capture_output=True, text=True)
    if r.returncode:
        raise SystemExit(r.stderr[-1500:])
    res = {"run": info["run_id"], "sigma_intr_mm": intr, "sigma_intr_source": how,
           "sigma_total_mm": total, "out": os.path.relpath(out, ROOT),
           "station_frame": info["digi_frame"]}
    with open(os.path.join(out, "e10_digi.json"), "w") as f:
        json.dump(res, f, indent=1)
    return res


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    ap.add_argument("--sigma-total-mm", type=float, default=None)
    ap.add_argument("--out-name", default="digi")
    ap.add_argument("--sigma-intr-mm", type=float, default=None)
    a = ap.parse_args(argv)
    print(json.dumps(run(a.run_dir, a.sigma_total_mm, a.out_name, a.sigma_intr_mm), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())

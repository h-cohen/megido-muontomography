"""Generation-disk radius: read it, never hard-code it (E10 Stage 0).

The E07 closure failure (k ~ 0.63) was traced to the 0.479327 m generator
disk, which was written as a literal in six places.  Every consumer now gets
the radius from the run's own ``rock.root.meta.json`` (what the generator
actually used) or, for planning before a run exists, from the geometry cfg
key ``gen_disk_radius``.
"""

from __future__ import annotations

import json
import math
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))


def _abs(p: str) -> str:
    return p if os.path.isabs(p) else os.path.join(ROOT, p)


def meta_path(sim_or_meta: str) -> str:
    p = _abs(sim_or_meta)
    return p if p.endswith(".meta.json") else p + ".meta.json"


def read_run_meta(sim_or_meta: str) -> dict:
    p = meta_path(sim_or_meta)
    if not os.path.exists(p):
        raise FileNotFoundError(f"generator meta not found: {p}")
    with open(p) as f:
        return json.load(f)


def read_disk_radius_m(sim_or_meta: str) -> float:
    """Disk radius [m] that the run used (from ``<sim>.meta.json``)."""
    m = read_run_meta(sim_or_meta)
    if "disk_radius_m" not in m:
        raise KeyError(f"{meta_path(sim_or_meta)} has no disk_radius_m")
    r = float(m["disk_radius_m"])
    if not (r > 0 and math.isfinite(r)):
        raise ValueError(f"invalid disk_radius_m {r} in {meta_path(sim_or_meta)}")
    return r


def read_cfg_disk_radius_m(cfg_path: str) -> float:
    """``gen_disk_radius`` [m] of a geometry cfg (planning-time source)."""
    with open(_abs(cfg_path)) as f:
        for line in f:
            k, sep, v = line.partition("=")
            if sep and k.strip() == "gen_disk_radius":
                r = float(v.split("#")[0].strip())
                if not (r > 0):
                    raise ValueError(f"{cfg_path}: invalid gen_disk_radius {r}")
                return r
    raise KeyError(f"{cfg_path} has no gen_disk_radius")


def area_cm2(radius_m: float) -> float:
    return math.pi * (radius_m * 100.0) ** 2


if __name__ == "__main__":      # CLI: print the radius a run used
    import sys
    print(f"{read_disk_radius_m(sys.argv[1]):.12g}")

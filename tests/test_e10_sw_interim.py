"""Prefix pairing by event id for the E10 Stage-2 interim analysis."""
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for sub in ("tools", "tools/analysis", "tools/surrogate"):
    sys.path.insert(0, os.path.join(ROOT, sub))

import e07_closure as ec  # noqa: E402
import e07_void_anchor as eva  # noqa: E402
import e10_sw_interim as si  # noqa: E402
import void_detection as vd  # noqa: E402
from surrogate.geometry import Station  # noqa: E402


def _tracks(ids, theta, phi, mip=None):
    return {"event": np.asarray(ids, np.int64), "theta_deg": np.asarray(theta, float),
            "phi_deg": np.asarray(phi, float),
            "mip_all": np.ones(len(ids)) if mip is None else np.asarray(mip, float),
            "_meta": {}}


def test_prefix_pairing_by_event_id():
    st = Station(origin=(0.0, 0.0, 0.0), azimuth_deg=61.0, tilt_deg=0.0, tilt_dir=1,
                 bin_deg=ec.BIN_DEG, tan_max=ec.TAN_MAX, name="t")
    rng = np.random.default_rng(3)
    n_ref, n_void, blk = 1_000_000, 300_000, 100_000
    ids = np.sort(rng.choice(n_ref, 4000, replace=False))
    th = rng.uniform(8, 30, len(ids))
    ph = 61.0 + rng.uniform(-30, 30, len(ids))
    ref = _tracks(ids, th, ph)
    pre = ids < n_void
    # void run: the prefix events, 20 of them moved (touched), 10 removed
    v_ids, v_th, v_ph = ids[pre].copy(), th[pre].copy(), ph[pre].copy()
    v_th[:20] += 4.0
    keep = np.ones(len(v_ids), bool)
    keep[20:30] = False
    vo = _tracks(v_ids[keep], v_th[keep], v_ph[keep])
    R, V = si.prefix_pair_maps(ref, vo, st, n_void, blk)
    assert R.shape[0] == 3
    # block sums equal the map of the prefix reference and of the void run
    refp = vd.paired_reference(ref, n_void)
    nR = vd.bin_map(refp, vd.sample_mask(refp, "mip"), st.edges, st.azimuth_deg, 0.0, 1)
    nV = vd.bin_map(vo, vd.sample_mask(vo, "mip"), st.edges, st.azimuth_deg, 0.0, 1)
    assert np.array_equal(R.sum(0), nR.ravel())
    assert np.array_equal(V.sum(0), nV.ravel())
    assert R.sum() == pre.sum()                       # events beyond the prefix are dropped
    # flips: only the touched/removed prefix events change bin
    a, b = eva.flip_lists(ref, vo, st.edges, "mip", st, n_void)
    assert 10 <= len(a) <= 30

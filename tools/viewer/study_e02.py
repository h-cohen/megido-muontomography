"""E02 void-scan study builder for the scene viewer.

The declared layers live in ``tools/viewer/studies/E02.json``; this module turns
the E02 run outputs into the small JSON payloads the viewer embeds (float32
buffers are base64 strings).  It is imported by ``build_viewer.py`` and reads
the repository read-only.

Everything here traces to a file named in the manifest:

* ``runs/E02_void_centre.json`` - void centre z and cover table;
* ``runs/E02_amendA/targeted_geometry.json`` - theta_t and R_t(L, m_s);
* ``runs/E02_stage0/stage0.json`` - the disk-radius scan rates;
* ``runs/E02_amendA/checks.json`` - the nested-disk check;
* ``runs/E02_amendA/nested_r3/digi/tracks.npz`` - generation impact radii;
* ``runs/E02_pilot/{ref,L2.0,L0.3}/digi/tracks.npz`` - paired pilot muons
  (event-level illustration only, MC-LIMITED);
* ``runs/E02_pilot/pairing_L*.json`` - pairing summary;
* ``runs/E02_analysis_final/bin3p0_known/templates.npz`` - final 3-degree maps
  for all six sizes, measured and expected;
* ``.../void_detection.json`` - the final Z_A(T) and blind-power curves; the
  capability shell reads them through ``study_capability.py``.
"""

from __future__ import annotations

import base64
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent

SIZES = (2.0, 1.5, 1.0, 0.7, 0.5, 0.3)
COLOURS = {2.0: "#ff5d6c", 1.5: "#ff8a5c", 1.0: "#e8c25a",
           0.7: "#8fd46a", 0.5: "#5cc9e6", 0.3: "#9a8cff"}
PILOT = {"L2.0": 2.0, "L0.3": 0.3}
ENTRY_Z_DEFAULT = 0.217


def b64f(a) -> str:
    return base64.b64encode(
        np.ascontiguousarray(a, dtype="<f4").tobytes()).decode("ascii")


def _load_json(path: Path) -> dict:
    return json.loads(path.read_text())


def _load_json_str(a) -> dict:
    """A JSON string stored as a 0-d/1-element numpy array."""
    return json.loads(str(np.asarray(a).reshape(-1)[0]))


def _load_tracks(path: Path) -> dict:
    with np.load(path, allow_pickle=False) as d:
        out = {k: np.asarray(d[k]) for k in d.files}
    out["_meta"] = json.loads(str(out.pop("meta")[0])) if "meta" in out else {}
    return out


def _load_lz(path: Path) -> float:
    """Entry z [m] of the run; tracks.npz does not carry it."""
    try:
        import uproot
        arr = uproot.open(str(path))["events;1"].arrays(["lz_entry_m"], library="np")
        z = np.asarray(arr["lz_entry_m"], float)
        if len(z):
            return float(z[0]) if float(np.ptp(z)) < 1e-5 else float(np.median(z))
    except Exception:
        pass
    return float("nan")


class E02Study:
    """Lazy reader for the E02 study payloads."""

    def __init__(self, azimuth_deg: float = 61.0):
        self.az = float(azimuth_deg)
        self.ca = math.cos(math.radians(self.az))
        self.sa = math.sin(math.radians(self.az))
        self._cache: dict[str, dict] = {}
        self._tracks: dict[str, dict] = {}
        self._dj = {
            "void": ROOT / "runs" / "E02_void_centre.json",
            "tgt": ROOT / "runs" / "E02_amendA" / "targeted_geometry.json",
            "stage0": ROOT / "runs" / "E02_stage0" / "stage0.json",
            "checks": ROOT / "runs" / "E02_amendA" / "checks.json",
        }

    # ------------------------------------------------------------- inputs
    def j(self, key: str) -> dict:
        if key not in self._cache:
            self._cache[key] = _load_json(self._dj[key])
        return self._cache[key]

    def tracks(self, name: str) -> dict:
        if name not in self._tracks:
            self._tracks[name] = _load_tracks(
                ROOT / "runs" / "E02_pilot" / name / "digi" / "tracks.npz")
        return self._tracks[name]

    @property
    def z_void(self) -> float:
        return float(self.j("void")["void_center_z_m"])

    @property
    def z_entry(self) -> float:
        if "z_entry" not in self._cache:
            z = _load_lz(ROOT / "runs" / "E02_pilot" / "ref" / "sim" / "rock.root")
            self._cache["z_entry"] = {"z": z}
        z = self._cache["z_entry"]["z"]
        return ENTRY_Z_DEFAULT if not math.isfinite(z) else float(z)

    # ------------------------------------------------------- frame helpers
    def sim_xy(self, lx, ly):
        """Detector frame -> sim frame (Rz(-az)), as in build_viewer.py."""
        return (self.ca * lx + self.sa * ly, -self.sa * lx + self.ca * ly)

    def det_xy(self, x, y):
        return (self.ca * x - self.sa * y, self.sa * x + self.ca * y)

    def _entry(self, tr: dict) -> np.ndarray:
        X, Y = self.sim_xy(np.asarray(tr["lx_entry_m"], float),
                           np.asarray(tr["ly_entry_m"], float))
        Z = np.full_like(X, self.z_entry)
        return np.stack([X, Y, Z], axis=1)

    @staticmethod
    def _dirs(tr: dict, which: str) -> np.ndarray:
        if which == "true":
            th = np.radians(np.asarray(tr["theta_true_deg"], float))
            ph = np.radians(np.asarray(tr["phi_true_deg"], float))
        else:
            th = np.radians(np.asarray(tr["theta_deg"], float))
            ph = np.radians(np.asarray(tr["phi_deg"], float))
        return np.stack([np.sin(th) * np.sin(ph), np.sin(th) * np.cos(ph),
                         np.cos(th)], axis=1)

    def _lines(self, tr: dict, mask, which: str, target_z: float) -> np.ndarray:
        P = self._entry(tr)[mask]
        d = self._dirs(tr, which)[mask]
        dz = np.maximum(d[:, 2], 0.25)
        s = np.clip((target_z - P[:, 2]) / dz, 3.0, 40.0)
        P1 = P + d * s[:, None]
        return np.stack([P, P1], axis=1).astype(np.float32)

    # --------------------------------------------------------- layer data
    def layer(self, lid: str, layer: dict) -> dict:
        if lid.startswith("e02_void_"):
            L = float(lid[len("e02_void_L"):])
            return {"center": [0.0, 0.0, self.z_void], "size": [L, L, L],
                    "color": COLOURS.get(L, "#ff5d6c"),
                    "rot_z_deg": self.az, "dashed": False,
                    "label": f"L = {L:.1f} m"}
        if lid == "e02_gen_old":
            e01 = _load_json(ROOT / "runs" / "E01_analysis" / "e01_defocus.json")
            rate = float(e01["rock"]["rate_4fold_truth_hz"])
            return {"rings": [
                {"r": 0.479, "z": 0.03, "color": "#8ba1b2", "angle_deg": 200,
                 "label_r": 1.6,
                 "label": f"old r 0.479 m · {rate:.3f} Hz (E01, biased)"}]}
        if lid == "e02_gen_chosen":
            rows = self.j("stage0")["disk_scan"]["rows"]
            row = [r for r in rows if abs(r["r_m"] - 2.0) < 1e-9][0]
            return {"rings": [
                {"r": 2.0, "z": 0.06, "color": "#3ddc84", "angle_deg": 300,
                 "label_r": 3.2,
                 "label": f"chosen r 2.0 m · {row['rate_hz']:.3f} ± "
                          f"{row['rate_err_hz']:.3f} Hz"}]}
        if lid == "e02_gen_scan":
            rings = []
            for k, row in enumerate(self.j("stage0")["disk_scan"]["rows"]):
                rings.append({
                    "r": float(row["r_m"]), "z": 0.09 + 0.012 * k,
                    "color": ["#5cd6e6", "#7ccbe0", "#9cc0d8", "#b8b8d0"][k % 4],
                    "angle_deg": 30 + 90 * k, "label_r": 4.2,
                    "label": f"r {row['r_m']:.1f} m · {row['rate_hz']:.3f} ± "
                             f"{row['rate_err_hz']:.3f} Hz"})
            return {"rings": rings}
        if lid == "e02_gen_targeted":
            tgt = self.j("tgt")
            rings = []
            for k, L in enumerate(SIZES):
                rt = float(tgt["R_t_m"][f"{L:g}"]["0.5"])
                rings.append({
                    "r": rt, "z": self.z_void, "label_r": 3.3,
                    "color": COLOURS[L], "angle_deg": 50 + 60 * k,
                    "label": f"R_t {rt:.2f} m · L {L:.1f}"})
            return {"rings": rings}
        if lid == "e02_gen_theta":
            tgt = self.j("tgt")
            return {"theta_deg": float(tgt["theta_t_deg"]),
                    "apex": [0.0, 0.0, 0.0], "height": self.z_void,
                    "color": "#ffb340",
                    "label": f"θ_t = {tgt['theta_t_deg']:.2f}°"}
        if lid in ("e02_nested_points", "e02_nested_disk"):
            return self._nested(lid)
        if lid.startswith("e02_mu_"):
            return {"_shared": "paired"}
        if lid.startswith("e02_map_") or lid == "e02_toy":
            return {"_shared": "maps"}
        if lid == "e02_fullacc":
            return {}
        if lid == "e02_detection":
            return {"_shared": "detection"}
        raise KeyError(lid)

    # ----------------------------------------------------------- nested
    def _nested(self, lid: str) -> dict:
        if "nested" not in self._cache:
            tr = _load_tracks(ROOT / "runs" / "E02_amendA" / "nested_r3" /
                              "digi" / "tracks.npz")
            z = _load_lz(ROOT / "runs" / "E02_amendA" / "nested_r3" / "rock.root")
            z = ENTRY_Z_DEFAULT if not math.isfinite(z) else float(z)
            m = np.asarray(tr["mip_all"]) > 0
            P = self._entry(tr)
            gen = np.asarray(tr["gen_disk_r_m"], float)
            # The generation azimuth is not stored in the ntuple (only the
            # impact radius), so the points are placed at the entry azimuth:
            # the radial distribution is exact, the angle is the entry one.
            ang = np.arctan2(P[:, 1], P[:, 0])
            sel = m & np.isfinite(gen)
            pos = np.stack([gen[sel] * np.cos(ang[sel]),
                            gen[sel] * np.sin(ang[sel]),
                            np.full(int(sel.sum()), z + 0.25)], axis=1)
            self._cache["nested"] = {
                "pos": b64f(pos.astype(np.float32)), "n": int(sel.sum()),
                "rmax": float(gen[sel].max()) if sel.any() else 0.0,
                "r95": float(np.percentile(gen[sel], 95)) if sel.any() else 0.0,
                "n_annulus": int((gen[sel] >= 2.0).sum()),
                "azimuth_note": "angle = entry azimuth; the generation azimuth is not stored",
                "z": z,
            }
        if lid == "e02_nested_points":
            return dict(self._cache["nested"])
        chk = self.j("checks")["nested"]
        return {"rings": [
            {"r": 2.0, "z": self._cache["nested"]["z"] + 0.2, "color": "#6fe3ff",
             "angle_deg": 250, "label_r": 3.0,
             "label": f"2 m disk · {chk['n_in_annulus']}/{chk['n_mip_tracks']} "
                      f"in 2–3 m annulus"},
            {"r": float(chk["disk_radius_max_m"]),
             "z": self._cache["nested"]["z"] + 0.22,
             "color": "#ffd166", "angle_deg": 90, "label_r": 3.8, "dashed": True,
             "label": f"max {chk['disk_radius_max_m']:.2f} m"}]}

    # ------------------------------------------------------------ muons
    def paired(self) -> dict:
        if "paired" in self._cache:
            return self._cache["paired"]
        edge = np.load(ROOT / "runs" / "E02_analysis" / "templates.npz")["edges"]
        out = {}
        ref = self.tracks("ref")
        for tag, L in PILOT.items():
            out[tag] = self._pair_set(ref, self.tracks(tag), float(edge[0]),
                                      float(edge[-1]), len(edge) - 1, L)
        self._cache["paired"] = out
        return out

    def _pair_set(self, ref: dict, void: dict, lo: float, hi: float, n: int,
                  L: float) -> dict:
        mref = np.asarray(ref["mip_all"]) > 0
        mvoid = np.asarray(void["mip_all"]) > 0
        ztop = self.z_void + max(L / 2.0, 0.3) + 0.6
        data = {
            "L": L,
            "ref": {"n": int(mref.sum()),
                    "true": b64f(self._lines(ref, mref, "true", ztop)),
                    "reco": b64f(self._lines(ref, mref, "reco", ztop))},
            "void": {"n": int(mvoid.sum()),
                     "true": b64f(self._lines(void, mvoid, "true", ztop)),
                     "reco": b64f(self._lines(void, mvoid, "reco", ztop))},
        }
        ev_r = np.asarray(ref["event"], np.int64)
        ev_v = np.asarray(void["event"], np.int64)
        n_gen = int(void["_meta"].get("events_generated", 0) or 0)

        def bins(tr, mask):
            th = np.radians(np.asarray(tr["theta_deg"], float)[mask])
            ph = np.radians(np.asarray(tr["phi_deg"], float)[mask]) - math.radians(self.az)
            tx = np.tan(th) * np.sin(ph)
            ty = np.tan(th) * np.cos(ph)
            step = (hi - lo) / n
            ix = np.floor((tx - lo) / step).astype(int)
            iy = np.floor((ty - lo) / step).astype(int)
            flat = ix * n + iy
            ok = (ix >= 0) & (ix < n) & (iy >= 0) & (iy < n)
            b = np.full(len(ev_r if tr is ref else ev_v), -1, dtype=np.int64)
            b[mask] = np.where(ok, flat, -1)
            return b

        br = bins(ref, mref)
        bv = bins(void, mvoid)
        keep = ev_r < n_gen if n_gen else np.ones(len(ev_r), bool)
        mr = dict(zip(ev_r[keep].tolist(), br[keep].tolist()))
        mv = dict(zip(ev_v.tolist(), bv.tolist()))
        ids = sorted(set(mr) | set(mv))
        flips = [e for e in ids if mr.get(e, -1) != mv.get(e, -1)]
        idx_r = {int(e): i for i, e in enumerate(ev_r)}
        idx_v = {int(e): i for i, e in enumerate(ev_v)}
        out = {"true": [], "reco": []}
        for which in out:
            for e in flips:
                if e in idx_r and mr.get(e, -1) >= 0:
                    i = idx_r[e]
                    out[which].append(self._lines(ref, np.arange(len(ev_r)) == i,
                                                  which, ztop)[0])
                if e in idx_v and mv.get(e, -1) >= 0:
                    i = idx_v[e]
                    out[which].append(self._lines(void, np.arange(len(ev_v)) == i,
                                                  which, ztop)[0])
        data["flip"] = {
            "n": int(len(flips)),
            "n_ref_only": int(sum(1 for e in flips
                                  if e in idx_r and mr.get(e, -1) >= 0
                                  and not (e in idx_v and mv.get(e, -1) >= 0))),
            "n_void_only": int(sum(1 for e in flips
                                   if e in idx_v and mv.get(e, -1) >= 0
                                   and not (e in idx_r and mr.get(e, -1) >= 0))),
            "true": b64f(np.asarray(out["true"], np.float32)
                         if out["true"] else np.zeros((0, 2, 3), np.float32)),
            "reco": b64f(np.asarray(out["reco"], np.float32)
                         if out["reco"] else np.zeros((0, 2, 3), np.float32)),
        }
        # void-crossing tracks: the back-projected entry direction at the void
        # depth lies inside the box footprint (detector-frame half size L/2)
        P = self._entry(void)[mvoid]
        d = self._dirs(void, "true")[mvoid]
        t = (self.z_void - P[:, 2]) / np.maximum(d[:, 2], 0.2)
        hit = P + d * t[:, None]
        hx, hy = self.det_xy(hit[:, 0], hit[:, 1])
        inside = (np.abs(hx) <= L / 2.0) & (np.abs(hy) <= L / 2.0) & (t > 0)
        cross = {"n": int(inside.sum())}
        for which in ("true", "reco"):
            allL = self._lines(void, mvoid, which, ztop)
            cross[which] = b64f(allL[inside] if inside.any()
                                else np.zeros((0, 2, 3), np.float32))
        data["cross"] = cross
        return data

    # ------------------------------------------------------------- maps
    def maps(self) -> dict:
        """Final 3-deg templates for all six sizes, measured and expected.

        Source: ``runs/E02_analysis_final/bin3p0_known/templates.npz`` (the
        frozen analysis).  The pilot maps are not used any more.
        """
        if "maps" in self._cache:
            return self._cache["maps"]
        tpl = np.load(ROOT / "runs" / "E02_analysis_final" / "bin3p0_known" /
                      "templates.npz")
        meta = _load_json_str(tpl["meta"])
        edges = tpl["edges"].astype(np.float32)
        out = {"edges": [float(v) for v in edges],
               "n": int(len(edges) - 1),
               "bin_deg": float(meta["bin_width_deg"]),
               "depth_m": float(meta["depth_m"]),
               "source": "runs/E02_analysis_final/bin3p0_known/templates.npz",
               "templates": {}}
        for L in SIZES:
            tag = f"L{L:.1f}"
            out["templates"][tag] = {
                "L": L,
                "r0": b64f(tpl["r0"]),
                "dr": b64f(tpl[f"dr_{tag}"]),
                "dr_exp": b64f(tpl[f"dr_{tag}_exp"]),
                "err": b64f(tpl[f"err_{tag}"]),
                "err_exp": b64f(tpl[f"err_{tag}_exp"]),
                "nv": b64f(tpl[f"nv_{tag}"]),
            }
        out["null"] = {"r0": b64f(tpl["r0_null"]), "n": b64f(tpl["n_null"]),
                       "source": "fullacc_ref + fullacc_ext (smoothed, known)"}
        self._cache["maps"] = out
        return out

    # -------------------------------------------------------- detection
    def detection(self) -> dict:
        """Pointer payload; the detection panel reads ``D.capability``.

        Kept so the manifest layer and the v4 panel wiring stay valid.
        """
        an = _load_json(ROOT / "runs" / "E02_analysis_final" /
                        "bin3p0_known" / "void_detection.json")
        return {
            "source": "runs/E02_analysis_final/bin3p0_known/void_detection.json",
            "sizes": list(SIZES),
            "bin_deg": float(an["meta"]["bin_width_deg"]),
            "t3": 3.0, "t5": 5.0,
            "notes": {
                "measured": "frozen procedure on the measured paired template; "
                            "template MC error in Z_A; every measured template is "
                            "MC-limited (rel. MC 0.54-7.4)",
                "expected": "CSDA amplitude x void-crossing reco template "
                            "(Amendment A): the validated-model family, no "
                            "measured-template noise",
                "blind": "global scan statistic, known smoothed null; blind "
                         "claims exist only at sigma_sys <= 1 %",
                "disclaimer": "E02 location only (zenith); off-zenith is E03",
            },
        }


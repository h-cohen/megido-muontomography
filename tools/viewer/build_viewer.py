#!/usr/bin/env python3
"""Build reports/scene_viewer.html: a single, self-contained three.js viewer.

Everything the viewer draws is read from the same files Geant4 reads (terrain /
tunnel .tmesh, detector_bars.csv, the geometry cfg, the generator settings) plus
the E01 run outputs (muon truth ntuples, reconstructed tracks) and the
pathlength.npz table.  The scene uses exactly the simulation frame: detector
envelope centre at (0,0,0), X east, Y north, Z up, metres, detector +Y axis at
det_azimuth_y_deg (61 deg clockwise from north).

Study layers are declared in tools/viewer/studies/*.json.  Each entry lists its
source files; a layer is embedded when every source exists and kept as a
disabled PENDING row when one is missing, so refreshing after new runs means
editing the manifest paths and rebuilding (see the README).

three.js (pinned THREE_VERSION, official minified ES build) and the single
OrbitControls addon are vendored in tools/viewer/vendor/ and inlined into the
HTML at build time as one module, so the page opens offline by double-click.
The Baseline (E01) scenario content is declared in LAYERS below; E02 comes from
the manifest and tools/viewer/study_e02.py.

The terrain keeps the exact mesh within +-60 m of the detector and is vertex-
cluster decimated 2.5 m outside that box (viewer-only; the source mesh is not
modified).  Tunnel and detector bars are exact.

Run from the repository root:

    uv run python tools/viewer/build_viewer.py

Requires the repository's uv environment (numpy, uproot, scipy).
"""

from __future__ import annotations

import argparse
import base64
import csv
import datetime
import hashlib
import json
import math
import re
import struct
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
VENDOR = HERE / "vendor"
STUDY_DIR = HERE / "studies"
POS = "sw_stairs_15m_az61"
GEOM = ROOT / "data" / "geometry" / POS
CFG_PATH = ROOT / "configs" / "geometry" / f"{POS}_full.cfg"
OUT_PATH = ROOT / "reports" / "scene_viewer.html"
DATA_MD = ROOT / "DATA.md"
THREE_VERSION = "0.169.0"          # pinned three.js release (npm package)
THREE_FILES = ["three.module.min.js", "OrbitControls.js"]   # vendored, see README
ROCK_FORMULA = {"limestone": "CaCO3", "silica": "SiO2", "standard": "standard rock",
                "air": "air"}    # DetectorConstruction::BuildRock
HEAT_OP_MIN, HEAT_OP_MAX = 50.0, 800.0   # legend/quantisation range [m.w.e.]
HF_STEP, HF_HALF = 2.5, 250.0            # contour-floor height grid [m]
FLUX_SEED = 20261205
E01_ANALYSIS = ROOT / "runs" / "E01_analysis" / "e01_defocus.json"

# files the viewer embeds (path, source label, extra note)
EMBEDDED = [
    (GEOM / "terrain.tmesh", "DATA.md", "terrain surface, G4TessellatedSolid input"),
    (GEOM / "tunnel.tmesh", "DATA.md", "tunnel cavity, G4TessellatedSolid input"),
    (GEOM / "detector_bars.csv", "DATA.md", "92 triangular bars, sim-frame corners"),
    (GEOM / "pathlength.npz", "DATA.md", "straight-line rock path table 90x360"),
    (CFG_PATH, "computed", "full-geometry cfg (E01 overlay of terrain_full.cfg)"),
    (ROOT / "runs" / "E01_R3" / "sim" / "megiddo_rock.root", "computed",
     "rock run truth ntuple (tunnel on)"),
    (ROOT / "runs" / "E01_R4" / "sim" / "sky.root", "computed",
     "open-sky run truth ntuple"),
    (ROOT / "runs" / "E01_R3" / "digi_as_fitted" / "tracks.npz", "computed",
     "R3 digitised tracks (as_fitted)"),
    (ROOT / "runs" / "E01_R4" / "digi_as_fitted" / "tracks.npz", "computed",
     "R4 digitised tracks (as_fitted)"),
    (E01_ANALYSIS, "computed", "E01 R3/R4 4/4 truth rate map and exposure"),
]

# ---------------------------------------------------------------- scene layers
# The viewer builds one object per entry and shows a checkbox for it.  kind
# selects the builder in viewer.js: mesh | map | group | lines | box | floor.
# data is the payload key.  The fine appearance controls (bloom, fog, terrain
# colour by elevation/overburden, tunnel mode, bar layers, muon styling, HUD)
# live in the viewer's collapsible "Visual" panel and change materials and
# visibility only, never geometry.  Adding the E02 void layers is a data
# addition here only: void boxes are kind="box" with data={"center","size"},
# void-only muons are kind="lines" pointing at an extra muon payload, and the
# excess-significance map is kind="map" over its own scalar field.
LAYERS = [
    {"id": "floor", "group": "Scene", "label": "Contour floor", "kind": "floor",
     "data": "floor", "default_on": True, "swatch": "#3ad0d6"},
    {"id": "terrain", "group": "Scene", "label": "Terrain", "kind": "mesh",
     "data": "terrain", "default_on": True, "swatch": "#b9a67e"},
    {"id": "tunnel", "group": "Scene", "label": "Tunnel", "kind": "mesh",
     "data": "tunnel", "default_on": True, "swatch": "#5fd8ff"},
    {"id": "detector", "group": "Scene", "label": "Detector (92 bars)",
     "kind": "group", "data": "detector", "default_on": True, "swatch": "#58f0a0"},
    {"id": "cone", "group": "Scene", "label": "4/4 acceptance cone",
     "kind": "lines", "data": "cone", "default_on": True, "swatch": "#ffb340",
     "legend": {"items": [{"color": "#ffb340", "label": "4/4 limit"}]}},
    {"id": "north", "group": "Scene", "label": "North arrow", "kind": "lines",
     "data": "north", "default_on": True, "swatch": "#e6eff8"},
    {"id": "muons", "group": "Data", "label": "Muons R3 rock", "kind": "lines",
     "data": "muons.rock", "default_on": True, "swatch": "#3ddc84",
     "legend": {"items": [{"color": "#3ddc84", "label": "4/4"},
                          {"color": "#ffb24a", "label": "1–3"},
                          {"color": "#ff5d6c", "label": "0"}]}},
    {"id": "reco", "group": "Data", "label": "Reconstructed", "kind": "lines",
     "data": "muons.reco", "default_on": True, "swatch": "#ff4fd8",
     "legend": {"items": [{"color": "#ff4fd8", "label": "reco"},
                          {"color": "#b9c6d6", "label": "true"}]}},
    {"id": "sky", "group": "Data", "label": "Muons R4 sky", "kind": "lines",
     "data": "muons.sky", "default_on": False, "swatch": "#55c8ff"},
]


# --------------------------------------------------------------- studies
# Every manifest in tools/viewer/studies/ declares a study: its controls, and
# one entry per layer with the source files it needs.  A layer whose sources
# are all present is built and embedded; a layer with a missing source is kept
# in the panel as a disabled "pending" row.  Refreshing the viewer after new
# runs land means editing the paths in the manifest and rebuilding.
#
# A manifest with "panel": "experiments" is not a study: it declares one card
# of the Simulation Experiments section (see study_experiments.py).  Same
# rule: any missing source turns the card into PENDING (no numbers, no scene).
BUILDERS = {"e02_void_scan": "study_e02:E02Study"}


def experiment_manifests() -> list[dict]:
    out = []
    for path in sorted(STUDY_DIR.glob("*.json")):
        man = json.loads(path.read_text())
        if man.get("panel") == "experiments":
            out.append(man)
    return out



def build_studies(az_deg: float) -> tuple[list[dict], dict]:
    e01 = [dict(layer, study="E01", store="main") for layer in LAYERS]
    studies = [{
        "id": "E01", "label": "Baseline (E01)", "badge": "VALID",
        "note": "The E01 baseline scene: terrain, tunnel, detector, 4/4 cone, "
                "R3/R4 muon sets, reconstructed tracks. Unchanged.",
        "layers": e01, "controls": [],
    }]
    payload: dict = {}
    for path in sorted(STUDY_DIR.glob("*.json")):
        man = json.loads(path.read_text())
        if man.get("panel") == "experiments":
            continue                 # the Simulation Experiments section
        module, cls = BUILDERS[man["builder"]].split(":")
        try:
            import importlib
            builder = getattr(importlib.import_module(module), cls)(az_deg)
        except Exception as exc:                       # pragma: no cover
            print(f"  study {path.name}: builder failed ({exc}); all pending")
            builder = None
        layers = []
        for src_layer in man.get("layers", []):
            layer = dict(src_layer)
            layer["study"] = man["id"]
            layer["store"] = "e02"
            missing = [s for s in layer.pop("sources", [])
                       if not (ROOT / s).exists()]
            if builder is None or missing:
                layer["pending"] = True
                layer["missing"] = missing or ["builder unavailable"]
                layer["data"] = None
                layers.append(layer)
                continue
            try:
                data = builder.layer(layer["id"], layer)
            except Exception as exc:                   # pragma: no cover
                layer["pending"] = True
                layer["missing"] = [f"build error: {exc}"]
                layer["data"] = None
                layers.append(layer)
                continue
            key = data.pop("_shared", None) if isinstance(data, dict) else None
            if key:
                layer["shared"] = key
                if key not in payload:
                    payload[key] = getattr(builder, key)()
            else:
                layer["shared"] = layer["id"]
                payload[layer["id"]] = data
            layers.append(layer)
        studies.append({
            "id": man["id"], "label": man["label"], "note": man.get("note", ""),
            "badge": man.get("badge", "PROVISIONAL"),
            "controls": man.get("controls", []), "layers": layers,
        })
    return studies, payload


# --------------------------------------------------------------------- io
def read_tmesh(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """TMESH01 (magic + nv,nt + float64 xyz + int32 triangles)."""
    b = path.read_bytes()
    if b[:7] != b"TMESH01":
        raise SystemExit(f"{path}: not a TMESH01 file")
    nv, nt = struct.unpack("<QQ", b[8:24])
    v = np.frombuffer(b[24:24 + 24 * nv], dtype="<f8").reshape(nv, 3).astype(np.float64)
    t = np.frombuffer(b[24 + 24 * nv:24 + 24 * nv + 12 * nt],
                      dtype="<i4").reshape(nt, 3).astype(np.int64)
    return v, t


def read_cfg(path: Path) -> dict[str, str]:
    cfg: dict[str, str] = {}
    for line in path.read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if not line or "=" not in line:
            continue
        k, v = line.split("=", 1)
        cfg[k.strip()] = v.strip()
    return cfg


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def b64(arr: np.ndarray) -> str:
    return base64.b64encode(np.ascontiguousarray(arr).tobytes()).decode("ascii")


def three_bundle() -> tuple[str, dict]:
    """Inline three.js + OrbitControls as one module body.

    `three.module.min.js` is the pinned official build.  Its single
    `export{...}` statement is rewritten into a `const THREE = {...}` namespace
    object, and the addon's bare `import ... from 'three'` is dropped, so both
    can be concatenated into one ES module with no imports at all.
    """
    src = (VENDOR / "three.module.min.js").read_text()
    i = src.rfind("export{")
    if i < 0:
        raise SystemExit("three.module.min.js has no export statement")
    j = src.find("}", i)
    pairs = []
    for item in src[i + len("export{"):j].split(","):
        item = item.strip()
        if not item:
            continue
        local, _, exported = item.partition(" as ")
        pairs.append(f"{exported.strip() or local}:{local.strip()}")
    orbit = (VENDOR / "OrbitControls.js").read_text()
    m = re.search(r"^import\s*\{([^}]*)\}\s*from\s*['\"]three['\"];\s*", orbit, flags=re.M)
    if not m:
        raise SystemExit("OrbitControls.js: bare 'three' import not found")
    imported = ",".join(n.strip() for n in m.group(1).split(",") if n.strip())
    orbit = orbit[:m.start()] + orbit[m.end():]
    orbit = re.sub(r"^export\s*\{[^}]*\};?\s*$", "", orbit, count=1, flags=re.M)
    if "from 'three'" in orbit or 'from "three"' in orbit:
        raise SystemExit("OrbitControls.js still imports three")
    bundle = (src[:i] + "\nconst THREE={" + ",".join(pairs) + "};\n"
              + "const {" + imported + "}=THREE;\n" + orbit + "\n")
    info = {"version": THREE_VERSION,
            "files": [{"name": n, "sha256": sha256(VENDOR / n)} for n in THREE_FILES]}
    return bundle, info


def read_dbf(path: Path) -> list[dict[str, str]]:
    """Minimal dBase III reader (character and float fields)."""
    b = path.read_bytes()
    n = struct.unpack("<I", b[4:8])[0]
    hdr = struct.unpack("<H", b[8:10])[0]
    reclen = struct.unpack("<H", b[10:12])[0]
    fields, off = [], 32
    while b[off] != 0x0D:
        name = b[off:off + 11].split(b"\x00")[0].decode("latin1")
        fields.append((name, chr(b[off + 11]), b[off + 16]))
        off += 32
    rows = []
    for i in range(n):
        rec = b[hdr + i * reclen:hdr + (i + 1) * reclen]
        vals, pos = {}, 1
        for name, _typ, ln in fields:
            vals[name] = rec[pos:pos + ln].decode("latin1").strip()
            pos += ln
        rows.append(vals)
    return rows


# ---------------------------------------------------------------- geometry
def mesh_health(v: np.ndarray, t: np.ndarray) -> dict:
    e = np.vstack([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
    und = np.sort(e, axis=1)
    key = und[:, 0].astype(np.int64) * len(v) + und[:, 1]
    _, cnt = np.unique(key, return_counts=True)
    dkey = e[:, 0].astype(np.int64) * len(v) + e[:, 1]
    _, dcnt = np.unique(dkey, return_counts=True)
    vol = float(np.einsum("ij,ij->i", v[t[:, 0]],
                          np.cross(v[t[:, 1]], v[t[:, 2]])).sum() / 6.0)
    return {
        "vertices": int(len(v)),
        "triangles": int(len(t)),
        "boundary_edges": int((cnt != 2).sum()),
        "duplicate_directed_edges": int((dcnt > 1).sum()),
        "volume_m3": vol,
        "closed": bool((cnt == 2).all()),
    }


def decimate_terrain(v: np.ndarray, t: np.ndarray, near_half: float,
                     step: float) -> tuple[np.ndarray, np.ndarray, dict]:
    near = (np.abs(v[:, 0]) <= near_half) & (np.abs(v[:, 1]) <= near_half)
    near_tri = near[t].all(axis=1)
    key = np.floor((v + 250.0) / step).astype(np.int64)
    kid = key[:, 0] * 10_000_000 + key[:, 1] * 10_000 + key[:, 2]
    kid = np.where(near, 10 ** 15 + np.arange(len(v), dtype=np.int64), kid)
    uk, inv = np.unique(kid, return_inverse=True)
    cnt = np.bincount(inv).astype(np.float64)
    rep = np.stack([np.bincount(inv, weights=v[:, c]) / cnt for c in range(3)], axis=1)
    inv = inv.astype(np.int64)
    nt = inv[t]
    ok = (nt[:, 0] != nt[:, 1]) & (nt[:, 1] != nt[:, 2]) & (nt[:, 0] != nt[:, 2])
    nt = nt[ok]
    # drop exact duplicate triangles created by merging
    st = np.sort(nt, axis=1)
    _, first = np.unique(st, axis=0, return_index=True)
    nt = nt[np.sort(first)]
    used, nt = np.unique(nt, return_inverse=True)
    rep = rep[used]
    near_err = float(np.abs(v[near].astype(np.float32).astype(np.float64) - v[near]).max())
    stats = {
        "near_half_m": near_half,
        "near_vertices": int(near.sum()),
        "near_triangles": int(near_tri.sum()),
        "far_step_m": step,
        "rendered_vertices": int(len(rep)),
        "rendered_triangles": int(len(nt)),
        "max_quant_error_near_m": near_err,
        "max_quant_error_all_m": float(
            np.abs(rep.astype(np.float32).astype(np.float64) - rep).max()),
        "removed_triangles": int(len(t) - len(nt)),
    }
    return rep, nt, stats


def terrain_height_grid(v: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    ux = np.unique(np.round(v[:, 0], 5))
    uy = np.unique(np.round(v[:, 1], 5))
    ix = np.searchsorted(ux, np.round(v[:, 0], 5))
    iy = np.searchsorted(uy, np.round(v[:, 1], 5))
    Z = np.full((len(ux), len(uy)), -1e9)
    np.maximum.at(Z, (ix, iy), v[:, 2])
    return ux, uy, Z


def hgt(ux, uy, Z, x, y):
    x = np.atleast_1d(np.asarray(x, float))
    y = np.atleast_1d(np.asarray(y, float))
    fx = (x - ux[0]) / (ux[1] - ux[0])
    fy = (y - uy[0]) / (uy[1] - uy[0])
    i = np.clip(np.floor(fx).astype(int), 0, len(ux) - 2)
    j = np.clip(np.floor(fy).astype(int), 0, len(uy) - 2)
    tx, ty = fx - i, fy - j
    return (Z[i, j] * (1 - tx) * (1 - ty) + Z[i + 1, j] * tx * (1 - ty)
            + Z[i, j + 1] * (1 - tx) * ty + Z[i + 1, j + 1] * tx * ty)


def los_table_attrs(v: np.ndarray, pl: dict) -> tuple[np.ndarray, np.ndarray]:
    """Per-vertex line-of-sight opacity for the heatmap / point cloud.

    Same bilinear read of pathlength.npz as viewer.js: heat is the log-scaled
    opacity ramp parameter in [0,1] (float32, so the isolines stay smooth),
    flag is 0 = table, 1 = below the horizon (no table), 2 = ray leaves the crop.
    """
    th_tab, ph_tab = pl["theta"], pl["phi"]
    L, op, tr = pl["L"], pl["opacity_mwe"], pl["truncated"]
    x, y, z = v[:, 0], v[:, 1], v[:, 2]
    r = np.sqrt(x * x + y * y + z * z)
    ok = r > 1e-9
    th = np.degrees(np.arccos(np.clip(z / np.where(ok, r, 1.0), -1.0, 1.0)))
    ph = np.degrees(np.arctan2(x, y)) % 360.0
    below = th > 90.0
    ft = np.clip(th - 0.5, 0.0, len(th_tab) - 1.0)
    i0 = np.clip(np.floor(ft).astype(int), 0, len(th_tab) - 2)
    wt = ft - i0
    fp = (ph - 0.5) % 360.0
    j0 = np.floor(fp).astype(int) % len(ph_tab)
    j1 = (j0 + 1) % len(ph_tab)
    wp = fp - np.floor(fp)

    def bil(a):
        return ((1 - wt) * ((1 - wp) * a[i0, j0] + wp * a[i0, j1]) +
                wt * ((1 - wp) * a[i0 + 1, j0] + wp * a[i0 + 1, j1]))

    opac = bil(op)
    it = np.round(ft).astype(int)
    jt = np.round(fp).astype(int) % len(ph_tab)
    trunc = tr[it, jt].astype(bool)
    flag = np.where(~ok | below, 1, np.where(trunc, 2, 0)).astype(np.uint8)
    t = np.clip((np.log(np.maximum(opac, 1e-3)) - np.log(HEAT_OP_MIN)) /
                (np.log(HEAT_OP_MAX) - np.log(HEAT_OP_MIN)), 0.0, 1.0)
    return t.astype(np.float32), flag


def point_tri_dist(P, A, B, C):
    """Distance from one point P to each triangle (A,B,C) (vectorised)."""
    def seg(P, A, B):
        AB = B - A
        den = np.einsum("ij,ij->i", AB, AB)
        t = np.clip(np.einsum("ij,ij->i", P - A, AB) / np.where(den == 0, 1, den), 0, 1)
        return np.linalg.norm(P - (A + t[:, None] * AB), axis=1)

    de = np.minimum(np.minimum(seg(P, A, B), seg(P, B, C)), seg(P, C, A))
    AB, AC = B - A, C - A
    N = np.cross(AB, AC)
    nn = np.einsum("ij,ij->i", N, N)
    Nn = N / np.sqrt(np.where(nn == 0, 1, nn))[:, None]
    h = np.einsum("ij,ij->i", P - A, Nn)
    Q = P - h[:, None] * Nn
    # inside test on the projection
    c1 = np.einsum("ij,ij->i", np.cross(B - A, Q - A), N)
    c2 = np.einsum("ij,ij->i", np.cross(C - B, Q - B), N)
    c3 = np.einsum("ij,ij->i", np.cross(A - C, Q - C), N)
    inside = (c1 >= 0) & (c2 >= 0) & (c3 >= 0)
    dpl = np.where(inside, np.abs(h), np.inf)
    return np.minimum(de, dpl)


def inside_mesh_mt(P, A, B, C, direction=(1.0, 0.0, 0.0)) -> bool:
    """Point-in-closed-mesh by ray parity (Moller-Trumbore)."""
    d = np.asarray(direction, float)
    e1, e2 = B - A, C - A
    h = np.cross(d, e2)
    a = np.einsum("ij,ij->i", e1, h)
    ok = np.abs(a) > 1e-12
    f = np.where(ok, 1.0 / np.where(ok, a, 1.0), 0.0)
    s = P - A
    u = f * np.einsum("ij,ij->i", s, h)
    q = np.cross(s, e1)
    v = f * np.einsum("j,ij->i", d, q)
    t = f * np.einsum("ij,ij->i", e2, q)
    hit = ok & (u >= 0) & (u <= 1) & (v >= 0) & (u + v <= 1) & (t > 1e-9)
    return bool(hit.sum() % 2)


def bar_corners(rows):
    out = []
    for r in rows:
        out.append([[float(r[8 + 3 * i]), float(r[9 + 3 * i]), float(r[10 + 3 * i])]
                    for i in range(6)])
    return np.asarray(out)


def envelope_samples(hx, hy, hz):
    pts = []
    for sx in (-1, 1):
        for sy in (-1, 1):
            for sz in (-1, 1):
                pts.append([sx * hx, sy * hy, sz * hz])
    for face in range(3):
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                for s in (-1, 1):
                    p = [0.0, 0.0, 0.0]
                    p[face] = s * [hx, hy, hz][face]
                    p[(face + 1) % 3] = a * [hx, hy, hz][(face + 1) % 3]
                    p[(face + 2) % 3] = b * [hx, hy, hz][(face + 2) % 3]
                    pts.append(p)
    return np.asarray(pts)


# -------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--near-half", type=float, default=60.0,
                    help="terrain exact box half size around the detector [m]")
    ap.add_argument("--far-step", type=float, default=2.5,
                    help="vertex-cluster cell size outside the exact box [m]")
    ap.add_argument("--n-muons", type=int, default=400,
                    help="muon lines per run (rock and sky)")
    ap.add_argument("--n-reco", type=int, default=150,
                    help="reconstructed signal tracks")
    ap.add_argument("--out", type=Path, default=OUT_PATH)
    args = ap.parse_args()

    cfg = read_cfg(CFG_PATH)
    az_deg = float(cfg["det_azimuth_y_deg"])
    az = math.radians(az_deg)
    origin = np.array([float(cfg["origin_x"]), float(cfg["origin_y"]),
                       float(cfg["origin_z"])], float)
    world_half = float(cfg["world_half"])
    gen_r = float(cfg["gen_radius"])
    gen_disk = float(cfg["gen_disk_radius"])
    hx, hy, hz = (float(cfg[f"det_envelope_half_{c}"]) for c in "xyz")
    off = np.array([float(cfg["det_origin_offset_x"]),
                    float(cfg["det_origin_offset_y"]),
                    float(cfg["det_origin_offset_z"])])
    layer_z = np.array([float(cfg[f"det_layer_z_{k}"]) for k in range(4)])
    bar_w, bar_h = float(cfg["det_bar_width"]), float(cfg["det_bar_height"])

    print("reading meshes ...")
    tv, tt = read_tmesh(GEOM / "terrain.tmesh")
    uv, ut = read_tmesh(GEOM / "tunnel.tmesh")

    print("decimating terrain ...")
    rv, rt, dec = decimate_terrain(tv, tt, args.near_half, args.far_step)
    print(f"  rendered terrain: {dec['rendered_vertices']} vertices, "
          f"{dec['rendered_triangles']} triangles; "
          f"near quant err {dec['max_quant_error_near_m']:.2e} m")

    ux, uy, Z = terrain_height_grid(tv)
    z_det_surface = float(hgt(ux, uy, Z, 0.0, 0.0)[0])

    # ---------------------------------------------------------- detector
    rows = []
    with (GEOM / "detector_bars.csv").open() as f:
        for line in f:
            if not line.strip() or line.startswith("#") or line.startswith("layer"):
                continue
            rows.append(next(csv.reader([line])))
    corners = bar_corners(rows)
    assert len(rows) == int(cfg["det_n_layers"]) * int(cfg["det_n_bars"])
    bars = []
    for r, c in zip(rows, corners):
        bars.append({
            "l": int(r[0]), "asic": int(r[1]), "dir": r[2], "bar": int(r[3]),
            "apex": int(r[4]),
            "c": [round(float(r[5]), 5), round(float(r[6]), 5), round(float(r[7]), 5)],
            "p": [[round(float(x), 5) for x in p] for p in c],
        })

    # sim -> detector frame is Rz(+az) (DetectorConstruction::ReadBarCsv)
    Rdet = np.array([[math.cos(az), -math.sin(az), 0.0],
                     [math.sin(az), math.cos(az), 0.0],
                     [0.0, 0.0, 1.0]])
    dcorners = corners @ Rdet.T
    margin = np.max(np.abs(dcorners) - np.array([hx, hy, hz]), axis=2)
    bars_ok = int((margin <= 1e-6).all(axis=1).sum())
    bar_worst_margin = float(margin.max())
    # bar bottom z (min corner z, detector frame) vs cfg layer_z + off_z
    layer_idx = np.array([int(r[0]) for r in rows])
    bottom = dcorners[:, :, 2].min(axis=1)
    bar_z_dev = float(np.abs(bottom - (layer_z[layer_idx] + off[2])).max())

    # detector azimuth (+Y axis) from the bar layout, two independent ways:
    # X-layer bars run along detector +Y (long axis = CSV corner 0 -> 3), and
    # Y-layer bars are stacked along detector +Y (bar 0 -> bar 22 centres).
    def _az(dx, dy):
        return math.degrees(math.atan2(dx, dy)) % 360.0
    az_long = float(np.mean([_az(c[3][0] - c[0][0], c[3][1] - c[0][1])
                             for r, c in zip(rows, corners) if r[2] == "X"]))
    az_stack = []
    for k in range(4):
        if cfg["det_layer_dirs"][k] != "Y":
            continue
        cs = {int(r[3]): (float(r[5]), float(r[6])) for r in rows if int(r[0]) == k}
        b0, b1 = cs[min(cs)], cs[max(cs)]
        az_stack.append(_az(b1[0] - b0[0], b1[1] - b0[1]))
    az_stack = float(np.mean(az_stack))
    az_from_bars = az_long
    az_dev = max(abs((a - az_deg + 180) % 360 - 180) for a in (az_long, az_stack))

    # ---------------------------------------------------------- envelope
    env = envelope_samples(hx, hy, hz)
    Rsim = np.array([[math.cos(az), math.sin(az), 0.0],
                     [-math.sin(az), math.cos(az), 0.0],
                     [0.0, 0.0, 1.0]])  # detector frame -> sim frame (Rz(-az))
    env_world = env @ Rsim.T
    A, B, C = uv[ut[:, 0]], uv[ut[:, 1]], uv[ut[:, 2]]
    cen = (A + B + C) / 3.0
    from scipy.spatial import cKDTree
    tri_tree = cKDTree(cen)
    env_d = []
    env_inside = []
    for p in env_world:
        idx = tri_tree.query_ball_point(p, 5.0)
        if idx:
            idx = np.asarray(idx)
            env_d.append(float(point_tri_dist(p, A[idx], B[idx], C[idx]).min()))
        else:
            env_d.append(float("inf"))
        env_inside.append(inside_mesh_mt(p, A, B, C))
    env_clear = float(min(env_d))
    env_inside_all = bool(all(env_inside))

    # ---------------------------------------------------------- cover
    cover = hgt(ux, uy, Z, uv[:, 0], uv[:, 1]) - uv[:, 2]
    min_cover = float(np.min(cover))
    cover_i = int(np.argmin(cover))

    # ---------------------------------------------------------- bars -> disk
    # largest lateral offset of the envelope corners from any sampled G4 ray
    dirs = np.genfromtxt(ROOT / "runs" / "E01_pilot_s2_g4check" / "rays_g4.csv",
                         delimiter=",", names=True)
    corners_env = np.asarray([[sx * hx, sy * hy, sz * hz]
                              for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)])
    corners_env = corners_env @ Rsim.T  # sim frame, like the generator directions
    max_lat = 0.0
    gen_th_max = float(cfg["gen_theta_max_deg"])
    n_gen_dirs = 0
    for th in np.radians(np.append(np.arange(0.0, gen_th_max, 2.0), gen_th_max)):
        for ph in np.radians(np.arange(0.0, 360.0, 5.0)):
            n_gen_dirs += 1
            sky = np.array([np.sin(th) * np.sin(ph), np.sin(th) * np.cos(ph),
                            np.cos(th)])
            lat = corners_env - sky[None, :] * (corners_env @ sky)[:, None]
            max_lat = max(max_lat, float(np.linalg.norm(lat, axis=1).max()))

    # ---------------------------------------------------------- ray table
    pl = np.load(GEOM / "pathlength.npz")
    it = np.abs(pl["theta"][:, None] - dirs["theta_deg"][None, :]).argmin(axis=0)
    ip = np.abs(pl["phi"][:, None] - dirs["phi_deg"][None, :]).argmin(axis=0)
    d_rock = dirs["rock_m"] - pl["L"][it, ip]
    ray_med = float(np.median(np.abs(d_rock)))
    ray_p90 = float(np.percentile(np.abs(d_rock), 90))
    ray_max = float(np.abs(d_rock).max())

    # ---------------------------------------------------------- overburden
    # pathlength.npz: theta/phi bin centres (deg; phi clockwise from north,
    # sim frame), rock path L [m] and opacity [m.w.e.] from the detector centre
    pl_theta, pl_phi = pl["theta"], pl["phi"]
    pl_L, pl_op = pl["L"], pl["opacity_mwe"]
    pl_rho = float(pl["density"])
    rho_cfg = float(cfg["rock_density"])
    op_dev = float(np.abs(pl_op - pl_L * pl_rho).max())
    if not (np.allclose(np.diff(pl_theta), 1.0) and np.allclose(np.diff(pl_phi), 1.0)
            and abs(pl_theta[0] - 0.5) < 1e-9 and abs(pl_phi[0] - 0.5) < 1e-9):
        raise SystemExit("pathlength.npz grid is not the 1 deg (0.5..) grid the viewer assumes")
    vert = {"theta_deg": float(pl_theta[0]),
            "L_m": float(pl_L[0].mean()), "L_min": float(pl_L[0].min()),
            "L_max": float(pl_L[0].max()), "opacity_mwe": float(pl_op[0].mean())}

    # per-vertex overburden for the heatmap shader and the point cloud
    print("computing per-vertex overburden ...")
    plv = {"theta": pl_theta, "phi": pl_phi, "L": pl_L, "opacity_mwe": pl_op,
           "truncated": pl["truncated"]}
    heat_t, heat_f = los_table_attrs(rv, plv)
    heat_ut, heat_uf = los_table_attrs(uv, plv)

    # contour-floor height grid (regular, from the exact terrain surface)
    hf_n = int(round(2 * HF_HALF / HF_STEP)) + 1
    hf_x = np.linspace(-HF_HALF, HF_HALF, hf_n)
    hf_xx, hf_yy = np.meshgrid(hf_x, hf_x, indexing="ij")
    hf_z = hgt(ux, uy, Z, hf_xx.ravel(), hf_yy.ravel()).reshape(hf_n, hf_n)
    hf_z = np.where(hf_z < float(tv[:, 2].min()) - 100.0, float(tv[:, 2].min()), hf_z)

    # ---------------------------------------------------------- acceptance
    # 4-of-4 geometric acceptance limit from the bar layout: the largest zenith
    # angle at which one straight line still crosses the active area (x/y extent
    # of the 23 bars) of all four layers at their mid-planes, per detector-frame
    # azimuth psi (measured from detector +X towards +Y).
    rect = []
    for k in range(4):
        q = dcorners[layer_idx == k].reshape(-1, 3)
        rect.append((q[:, 0].min(), q[:, 0].max(), q[:, 1].min(), q[:, 1].max(),
                     0.5 * (q[:, 2].min() + q[:, 2].max())))

    def _feasible(t, psi):
        sx_, sy_ = t * math.cos(psi), t * math.sin(psi)
        lo, hi = [-1e9, -1e9], [1e9, 1e9]
        for x0_, x1_, y0_, y1_, zc in rect:
            dz = zc - rect[0][4]
            lo[0] = max(lo[0], x0_ - sx_ * dz)
            hi[0] = min(hi[0], x1_ - sx_ * dz)
            lo[1] = max(lo[1], y0_ - sy_ * dz)
            hi[1] = min(hi[1], y1_ - sy_ * dz)
        return lo[0] < hi[0] and lo[1] < hi[1]

    acc_psi = np.arange(0.0, 360.0, 1.0)
    acc_th = []
    for psd in acc_psi:
        a_, b_ = 0.0, 20.0
        for _ in range(60):
            m_ = 0.5 * (a_ + b_)
            if _feasible(m_, math.radians(psd)):
                a_ = m_
            else:
                b_ = m_
        acc_th.append(math.degrees(math.atan(a_)))
    acc_th = np.asarray(acc_th)
    print(f"4/4 acceptance limit {acc_th.min():.1f}-{acc_th.max():.1f} deg")

    # ---------------------------------------------------------- muons
    import uproot

    def load_run(run: str, root_name: str, n: int, rng):
        f = uproot.open(ROOT / "runs" / run / "sim" / root_name)["events;1"]
        ev = f.arrays(["event", "E0_GeV", "theta_true_deg", "phi_true_deg",
                       "lx_entry_m", "ly_entry_m", "lz_entry_m",
                       "rock_before_m", "tunnel_before_m"], library="np")
        tr = np.load(ROOT / "runs" / run / "digi_as_fitted" / "tracks.npz")
        if not np.array_equal(ev["event"], tr["event"]):
            raise SystemExit(f"{run}: ntuple and tracks.npz event order differs")
        nlp = tr["n_layers_primary"]
        cat = np.where(nlp == 4, 0, np.where(nlp >= 1, 1, 2))  # 0 sig, 1 graze, 2 fake
        th = np.radians(ev["theta_true_deg"])
        good = np.cos(th) > 0.02
        # stratified sample: 60 % signal, 35 % grazing, 5 % fake
        quota = {0: int(round(0.60 * n)), 1: int(round(0.35 * n))}
        quota[2] = n - quota[0] - quota[1]
        pick = []
        for c, q in quota.items():
            idx = np.flatnonzero(good & (cat == c))
            if len(idx) > q:
                idx = rng.choice(idx, q, replace=False)
            pick.append(idx)
        pick = np.sort(np.concatenate(pick))
        x, y, z = ev["lx_entry_m"][pick], ev["ly_entry_m"][pick], ev["lz_entry_m"][pick]
        # entry point is stored in the detector frame -> sim frame is Rz(-az)
        X = math.cos(az) * x + math.sin(az) * y
        Y = -math.sin(az) * x + math.cos(az) * y
        Zz = z
        th = np.radians(ev["theta_true_deg"][pick])
        ph = np.radians(ev["phi_true_deg"][pick])
        sky = np.stack([np.sin(th) * np.sin(ph), np.sin(th) * np.cos(ph),
                        np.cos(th)], axis=1)
        P0 = np.stack([X, Y, Zz], axis=1)
        # endpoint on the terrain surface: the recorded rock + tunnel step
        # length is the geometric path from the envelope entry to the outer
        # surface (also nonzero in the sky run, where that material is air).
        L = (ev["rock_before_m"] + ev["tunnel_before_m"])[pick]
        P1 = P0 + sky * L[:, None]
        pos = np.stack([P0, P1], axis=1).astype(np.float32)  # n,2,3
        e = ev["E0_GeV"][pick].astype(np.float32)
        return {
            "pos": b64(pos),
            "cat": b64(np.repeat(cat[pick].astype(np.uint8), 2)),
            "energy": b64(np.repeat(e, 2)),
            "n": int(len(pick)),
            "counts": {k: int(v) for k, v in zip(
                ["signal", "grazing", "fake"],
                [int((cat[pick] == i).sum()) for i in range(3)])},
        }

    rng = np.random.default_rng(20261204)
    print("sampling muons ...")
    rock = load_run("E01_R3", "megiddo_rock.root", args.n_muons, rng)
    sky = load_run("E01_R4", "sky.root", args.n_muons, rng)

    # ------------------------------------------------------- 4/4 flux sample
    # Every R3/R4 event with four primary-layer hits (the "truth 4/4" set the
    # E01 analysis counts).  One replay clock per run: event times are drawn
    # uniformly from that run's exposure, so a replay at speed x is x times the
    # simulated rate.
    print("building 4/4 flux sets ...")
    e01 = json.loads(E01_ANALYSIS.read_text())

    def flux_set(run: str, root_name: str, exposure: float, n4_expected: int,
                 seed: int) -> dict:
        f = uproot.open(ROOT / "runs" / run / "sim" / root_name)["events;1"]
        ev = f.arrays(["event", "theta_true_deg", "phi_true_deg",
                       "lx_entry_m", "ly_entry_m", "lz_entry_m",
                       "rock_before_m", "tunnel_before_m"], library="np")
        tr = np.load(ROOT / "runs" / run / "digi_as_fitted" / "tracks.npz")
        if not np.array_equal(ev["event"], tr["event"]):
            raise SystemExit(f"{run}: ntuple and tracks.npz event order differs")
        sel = np.flatnonzero(tr["n_layers_primary"] == 4)
        if len(sel) != n4_expected:
            raise SystemExit(f"{run}: {len(sel)} 4/4 events, analysis says {n4_expected}")
        th = np.radians(ev["theta_true_deg"][sel])
        ph = np.radians(ev["phi_true_deg"][sel])
        sdir = np.stack([np.sin(th) * np.sin(ph), np.sin(th) * np.cos(ph),
                         np.cos(th)], axis=1)
        x, y, z = (ev[k][sel] for k in ("lx_entry_m", "ly_entry_m", "lz_entry_m"))
        P0 = np.stack([math.cos(az) * x + math.sin(az) * y,
                       -math.sin(az) * x + math.cos(az) * y, z], axis=1)
        P1 = P0 + sdir * (ev["rock_before_m"] + ev["tunnel_before_m"])[sel, None]
        # uniform arrival times over the exposure -> Poisson replay at the rate
        r = np.random.default_rng(seed)
        t = r.uniform(0.0, exposure, len(sel))
        order = np.argsort(t)
        pos = np.stack([P0, P1], axis=1)[order].astype(np.float32)
        times = t[order].astype(np.float32)
        return {"pos": b64(pos), "t": b64(times), "n": int(len(sel)),
                "exposure_s": float(exposure), "rate_hz": float(len(sel) / exposure),
                "t_end_s": float(times.max())}

    flux_rock = flux_set("E01_R3", "megiddo_rock.root", float(e01["rock"]["exposure_s"]),
                         int(e01["rock"]["n_4fold_truth"]), FLUX_SEED)
    flux_sky = flux_set("E01_R4", "sky.root", float(e01["sky"]["exposure_s"]),
                        int(e01["sky"]["n_4primary"]), FLUX_SEED + 1)

    # R3 truth 4/4 rate map for the cursor probe (16 x 36 bins, 5 deg x 10 deg)
    rate_hz = np.asarray(e01["rock"]["rate_map_truth_hz"], dtype=np.float64)
    rate = {"hz": b64(rate_hz.astype(np.float32)),
            "n_theta": int(rate_hz.shape[0]), "n_phi": int(rate_hz.shape[1]),
            "theta_edges": [float(v) for v in e01["meta"]["theta_edges"]],
            "phi_edges": [float(v) for v in e01["meta"]["phi_edges"]],
            "label": "BIASED - pre generator fix",
            "validity": e01["rock"]["validity"],
            "n_4fold": int(e01["rock"]["n_4fold_truth"]),
            "exposure_s": float(e01["rock"]["exposure_s"]),
            "rate_hz": float(e01["rock"]["rate_4fold_truth_hz"])}

    tr = np.load(ROOT / "runs" / "E01_R3" / "digi_as_fitted" / "tracks.npz")
    sig = np.flatnonzero((tr["signal_all"] == 1) & (tr["has_track"] == 1)
                         & np.isfinite(tr["sx"]) & np.isfinite(tr["sy"]))
    if len(sig) > args.n_reco:
        sig = rng.choice(sig, args.n_reco, replace=False)
        sig.sort()
    sx, sy = tr["sx"][sig], tr["sy"][sig]
    x0, y0 = tr["x_at_z0"][sig] / 100.0, tr["y_at_z0"][sig] / 100.0  # cm -> m
    # detector frame -> sim frame
    Rz = np.array([[math.cos(az), math.sin(az), 0.0],
                   [-math.sin(az), math.cos(az), 0.0],
                   [0.0, 0.0, 1.0]])
    # x_at_z0 / y_at_z0 are in the digitisation (bar-layout) frame: origin at
    # the bar-0 edge, z = 0 at the layer-0 bar bottom (layer_z_cm[0] = 0).  The
    # detector frame is that frame shifted by det_origin_offset.
    p0d = np.stack([x0 + off[0], y0 + off[1], np.full_like(x0, layer_z[0] + off[2])],
                   axis=1)
    P0r = p0d @ Rz.T
    dird = np.stack([sx, sy, np.ones_like(sx)], axis=1)
    dird = dird / np.linalg.norm(dird, axis=1, keepdims=True)
    Dr = dird @ Rz.T
    Lreco = 1.2
    # sanity: the reco vertex must lie on the true track (entry point + true
    # direction, sim frame); guards the layout-frame -> detector-frame shift
    ev3 = uproot.open(ROOT / "runs" / "E01_R3" / "sim" / "megiddo_rock.root")[
        "events;1"].arrays(["event", "lx_entry_m", "ly_entry_m", "lz_entry_m"],
                           library="np")
    if not np.array_equal(ev3["event"], tr["event"]):
        raise SystemExit("E01_R3: ntuple and tracks.npz event order differs")
    ent = np.stack([ev3["lx_entry_m"][sig], ev3["ly_entry_m"][sig],
                    ev3["lz_entry_m"][sig]], axis=1) @ Rz.T
    P1r = P0r + Dr * Lreco
    # true continuation from the same vertex
    th = np.radians(tr["theta_true_deg"][sig])
    ph = np.radians(tr["phi_true_deg"][sig])
    tsky = np.stack([np.sin(th) * np.sin(ph), np.sin(th) * np.cos(ph),
                     np.cos(th)], axis=1)
    P1t = P0r + tsky * Lreco
    rel = P0r - ent
    perp = rel - tsky * np.einsum("ij,ij->i", rel, tsky)[:, None]
    # bias = |component-wise median| of the perpendicular offset (a frame error
    # shows up here; the spread is the per-layer position resolution)
    reco_vtx_bias = float(np.linalg.norm(np.median(perp, axis=0)))
    reco_vtx_med = float(np.median(np.linalg.norm(perp, axis=1)))
    reco = {
        "pos": b64(np.stack([P0r, P1r], axis=1).astype(np.float32)),
        "true": b64(np.stack([P0r, P1t], axis=1).astype(np.float32)),
        "n": int(len(sig)),
        "length_m": Lreco,
    }

    # ---------------------------------------------------------- survey
    db = read_dbf(ROOT / "data" / "survey" /
                  "Tel Megiddo RTK Points - 20170814_183407_ITM.dbf")
    survey = []
    for r in db:
        E, Nn, alt = float(r["x"]), float(r["y"]), float(r["altitude"])
        x, y, z = E - origin[0], Nn - origin[1], alt - origin[2]
        dh = float(hgt(ux, uy, Z, x, y)[0]) - z
        inside_crop = abs(x) <= 250.0 and abs(y) <= 250.0
        survey.append({
            "id": r["name"], "desc": r["descripti"], "x": x, "y": y, "z": z,
            "alt": alt, "dh": dh, "in_crop": bool(inside_crop),
            "ok": bool(inside_crop and abs(dh) < 1.5),
        })
    survey_ok = sum(s["ok"] for s in survey)

    # ---------------------------------------------------------- files
    data_md = DATA_MD.read_text()

    def data_md_hash(name: str):
        m = re.search(rf"\|\s*{POS}\s*\|\s*{re.escape(name)}\s*\|\s*`([0-9a-f]{{64}})`",
                      data_md)
        return m.group(1) if m else None

    files = []
    hash_match = True
    for p, source, note in EMBEDDED:
        h = sha256(p)
        expect = data_md_hash(p.name) if source == "DATA.md" else None
        match = (expect == h) if expect else None
        if source == "DATA.md" and not match:
            hash_match = False
        files.append({
            "path": str(p.relative_to(ROOT)), "sha256": h, "source": source,
            "expect": expect, "match": match, "note": note,
        })

    # ---------------------------------------------------------- checks
    th_health = mesh_health(tv, tt)
    tu_health = mesh_health(uv, ut)
    tmin, tmax = tv.min(axis=0), tv.max(axis=0)
    checks = [
        {"name": "Terrain mesh closed",
         "pass": th_health["closed"] and th_health["boundary_edges"] == 0,
         "value": f"{th_health['triangles']:,} tris, 0 boundary edges",
         "detail": f"volume {th_health['volume_m3']:,.0f} m3; "
                   f"{th_health['duplicate_directed_edges']} duplicated directed edges"},
        {"name": "Tunnel mesh closed",
         "pass": tu_health["closed"] and tu_health["boundary_edges"] == 0,
         "value": f"{tu_health['triangles']:,} tris, 0 boundary edges",
         "detail": f"volume {tu_health['volume_m3']:,.2f} m3"},
        {"name": "Tunnel inside terrain (min rock cover)",
         "pass": min_cover > 0,
         "value": f"{min_cover:.2f} m",
         "detail": f"vertical cover at tunnel vertex "
                   f"({uv[cover_i,0]:.1f}, {uv[cover_i,1]:.1f}, {uv[cover_i,2]:.2f}) m; "
                   f"1 m terrain grid (setup report 0.62 m by its own method)"},
        {"name": "Envelope inside tunnel (min clearance)",
         "pass": env_inside_all and env_clear > 0,
         "value": f"{env_clear:.3f} m",
         "detail": f"{len(env)} sampled envelope surface points, all inside: "
                   f"{env_inside_all}; 5 cm = envelope bottom above tunnel floor"},
        {"name": "All 92 bars inside envelope",
         "pass": bars_ok == 92,
         "value": f"{bars_ok}/92, min margin {abs(bar_worst_margin)*100:.1f} cm",
         "detail": f"detector-frame half sizes {hx:.2f} x {hy:.2f} x {hz:.2f} m; "
                   f"max |coord|-half = {bar_worst_margin:+.4f} m"},
        {"name": "Detector azimuth from bar layout vs cfg",
         "pass": abs(az_dev) < 0.01,
         "value": f"{az_long:.4f} / {az_stack:.4f} deg vs {az_deg:.0f} deg",
         "detail": f"X-layer bar long axis (CSV corner 0->3) / Y-layer stacking "
                   f"direction (bar 0->22 centres); max |deviation| {az_dev:.5f} deg"},
        {"name": "Generator disk covers envelope",
         "pass": max_lat < gen_disk,
         "value": f"{max_lat:.3f} m < {gen_disk:.3f} m",
         "detail": f"max lateral offset of the 8 envelope corners from the disk "
                   f"axis over {n_gen_dirs} directions (theta 0-{gen_th_max:.0f} deg "
                   f"step 2, phi step 5); margin {gen_disk - max_lat:.3f} m"},
        {"name": "Bar layer z from CSV vs cfg",
         "pass": bar_z_dev < 1e-3,
         "value": f"max {bar_z_dev*1e6:.1f} um",
         "detail": "bar bottom z (min CSV corner) = cfg layer_z + origin_offset_z"},
        {"name": "G4 navigator rays vs pathlength.npz",
         "pass": ray_med < 0.2,
         "value": f"median |dL| {ray_med*100:.1f} cm",
         "detail": f"2880 rays, p90 {ray_p90*100:.1f} cm, max {ray_max*100:.1f} cm "
                   f"(tolerance 20 cm)"},
        {"name": "Embedded file sha256 match DATA.md",
         "pass": hash_match,
         "value": f"{sum(1 for f in files if f['match'])}/4",
         "detail": "terrain.tmesh, tunnel.tmesh, detector_bars.csv, pathlength.npz"},
        {"name": "Terrain inside world box",
         "pass": bool(np.all(np.abs(tmin[:2]) <= world_half)
                      and np.all(np.abs(tmax[:2]) <= world_half)),
         "value": f"x [{tmin[0]:.1f},{tmax[0]:.1f}] y [{tmin[1]:.1f},{tmax[1]:.1f}]",
         "detail": f"world half {world_half:.2f} m"},
        {"name": "Survey RTK points on terrain",
         "pass": survey_ok >= 7,
         "value": f"{survey_ok}/{len(survey)} within 1.5 m",
         "detail": "points 5 (known +6.7 m) and 9 (outside the 500 m crop) are "
                   "flagged, not used as a check"},
        {"name": "pathlength.npz density = cfg rock density",
         "pass": abs(pl_rho - rho_cfg) < 1e-9 and op_dev < 1e-6,
         "value": f"{pl_rho:g} vs {rho_cfg:g} g/cm3",
         "detail": f"max |opacity - L*rho| = {op_dev:.1e} m.w.e.; the viewer's "
                   f"overburden colouring reads this opacity table"},
        {"name": "Reco vertex on true track (R3 signal)",
         "pass": reco_vtx_bias < 0.003,
         "value": f"bias {reco_vtx_bias*1000:.1f} mm (spread {reco_vtx_med*1000:.1f} mm)",
         "detail": f"{len(sig)} tracks; perpendicular offset of the reco point "
                   f"(digitisation frame + det_origin_offset) from entry point + true "
                   f"direction: |median vector| < 3 mm; median |offset| = resolution"},
    ]
    n_pass = sum(1 for c in checks if c["pass"])
    print(f"checks: {n_pass}/{len(checks)} PASS")

    # ---------------------------------------------------------- payload
    print("building studies ...")
    studies, e02 = build_studies(az_deg)
    from study_capability import build_capability
    capability = build_capability(az_deg)
    from study_atlas import build_atlas
    atlas = build_atlas()
    from study_experiments import Experiments
    experiments = Experiments(capability).build(experiment_manifests())
    n_exp_pending = sum(1 for e in experiments if e.get("pending"))
    n_pending = sum(1 for s in studies for l in s["layers"] if l.get("pending"))
    n_emb = sum(1 for s in studies for l in s["layers"]
                if not l.get("pending") and s["id"] != "E01")
    n_blocks = sum(1 for e in experiments for b in e.get("blocks", []))
    print(f"  atlas: {atlas.get('meta', {}).get('n_cells', 0)} cells"
          + (" (PENDING)" if atlas.get("pending") else ""))
    print(f"  {len(studies)} studies, {n_emb} E02 layers embedded, {n_pending} pending")
    print(f"  {len(experiments)} experiments ({n_exp_pending} pending), "
          f"{n_blocks} result blocks")
    bundle, three_info = three_bundle()
    meta = {
        "position": POS,
        "title": "Tel Megiddo muon tomography - simulation scene",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
        "frame": "detector envelope centre = (0,0,0); X east, Y north, Z up; "
                 "metres; azimuth clockwise from north",
        "origin": origin.tolist(),
        "azimuth_y_deg": az_deg,
        "world_half": world_half,
        "gen_radius": gen_r,
        "gen_disk_radius": gen_disk,
        "gen_theta_max_deg": float(cfg["gen_theta_max_deg"]),
        "gen_emin_gev": float(cfg["gen_emin_gev"]),
        "terrain_z_min": float(tv[:, 2].min()),
        "terrain_z_max": float(tv[:, 2].max()),
        "surface_at_detector": z_det_surface,
        "layers": [
            {"name": ["X1", "Y1", "X2", "Y2"][k], "dir": cfg["det_layer_dirs"][k],
             "z_m": float(layer_z[k] + off[2]),
             "asic": [int(a) for a in cfg["det_asic_to_layer"].split()].index(k)}
            for k in range(4)
        ],
        "decimation": dec,
        "n_bars": len(bars),
        "muon_samples": {"rock": rock["n"], "rock_counts": rock["counts"],
                         "sky": sky["n"], "sky_counts": sky["counts"],
                         "reco": reco["n"]},
        "health": {"terrain": th_health, "tunnel": tu_health},
        "survey_ok": survey_ok,
        "n_rays": int(len(dirs)),
        "three_version": THREE_VERSION,
        "three": three_info,
        "envelope_half": [hx, hy, hz],
        "rock_material": cfg["rock_material"],
        "rock_formula": ROCK_FORMULA.get(cfg["rock_material"], cfg["rock_material"]),
        "rock_density": rho_cfg,
        "vertical_overburden": vert,
        "source_counts": {"terrain_vertices": int(len(tv)), "terrain_triangles": int(len(tt)),
                          "tunnel_vertices": int(len(uv)), "tunnel_triangles": int(len(ut))},
        "bounds": {"terrain": [tmin.tolist(), tmax.tolist()],
                   "tunnel": [uv.min(axis=0).tolist(), uv.max(axis=0).tolist()]},
        "acceptance": {"min_deg": float(acc_th.min()), "max_deg": float(acc_th.max())},
        "heat": {"op_min": HEAT_OP_MIN, "op_max": HEAT_OP_MAX,
                 "ramp": "vertex opacity as a float32 ramp parameter in [0,1]"},
        "flux": {"rock": {k: flux_rock[k] for k in ("n", "exposure_s", "rate_hz")},
                 "sky": {k: flux_sky[k] for k in ("n", "exposure_s", "rate_hz")},
                 "note": "event times drawn uniformly from each run's exposure "
                         "(E01_analysis); replay at the simulated rate x speed"},
        "voids": {"n": 6, "volume_m3": sum(L ** 3 for L in (2.0, 1.5, 1.0, 0.7, 0.5, 0.3)),
                  "sizes_m": [2.0, 1.5, 1.0, 0.7, 0.5, 0.3],
                  "centre_z_m": float(json.loads(
                      (ROOT / "runs" / "E02_void_centre.json").read_text()
                  )["void_center_z_m"]) if (ROOT / "runs" / "E02_void_centre.json").exists() else None,
                  "note": "E02: 6 declared sizes; 2.0 and 0.3 m have runs (PROVISIONAL)"},
    }
    data = {
        "meta": meta,
        "studies": studies,
        "e02": e02,
        "capability": capability,
        "atlas": atlas,
        "experiments": experiments,
        "terrain": {"pos": b64(rv.astype(np.float32)),
                    "idx": b64(rt.astype(np.uint32)),
                    "heat": b64(heat_t), "flag": b64(heat_f)},
        "tunnel": {"pos": b64(uv.astype(np.float32)),
                   "idx": b64(ut.astype(np.uint32)),
                   "heat": b64(heat_ut), "flag": b64(heat_uf)},
        "floor": {"z": b64(hf_z.astype(np.float32)), "n": hf_n,
                  "step": HF_STEP, "x0": -HF_HALF},
        "bars": bars,
        "muons": {"rock": rock, "sky": sky, "reco": reco},
        "flux": {"rock": flux_rock, "sky": flux_sky},
        "rate": rate,
        "layers": LAYERS,
        "pathlength": {"L": b64(pl_L.astype(np.float32)),
                       "op": b64(pl_op.astype(np.float32)),
                       "trunc": b64(pl["truncated"].astype(np.uint8)),
                       "n_theta": int(len(pl_theta)), "n_phi": int(len(pl_phi))},
        "acceptance": {"psi_deg": acc_psi.tolist(),
                       "theta_max_deg": [round(float(t), 4) for t in acc_th]},
        "files": files,
        "checks": checks,
    }

    # ---------------------------------------------------------- html
    template = (HERE / "template.html").read_text()
    viewer_js = (HERE / "viewer.js").read_text()
    capability_js = (HERE / "capability.js").read_text()
    experiments_js = (HERE / "experiments.js").read_text()
    for part in (viewer_js, capability_js, experiments_js, bundle):
        if "</script" in part.lower():
            raise SystemExit("inlined JavaScript contains a closing script tag")
    data_json = json.dumps(data, separators=(",", ":"))
    for key in ("/*__THREE_BUNDLE__*/", "/*__DATA__*/", "/*__VIEWER__*/",
                "/*__CAPABILITY__*/", "/*__EXPERIMENTS__*/"):
        if key not in template:
            raise SystemExit(f"template.html lacks {key}")
    html = (template
            .replace("/*__THREE_BUNDLE__*/", bundle)
            .replace("/*__DATA__*/", "window.DATA = " + data_json + ";")
            .replace("/*__VIEWER__*/", viewer_js)
            .replace("/*__CAPABILITY__*/", capability_js)
            .replace("/*__EXPERIMENTS__*/", experiments_js))
    if re.search(r'(src|href)\s*=\s*["\']https?:', html, re.I) or "unpkg.com" in html:
        raise SystemExit("built HTML still references an external URL")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(html)
    size = args.out.stat().st_size
    print(f"wrote {args.out}  ({size/1e6:.2f} MB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())

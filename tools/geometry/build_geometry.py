#!/usr/bin/env python3
"""
build_geometry.py - rebuild Tel Megiddo (hill + water-system tunnel) from
the LiDAR survey, place the muon telescope in the tunnel, and write the
Geant4 input for the simulation in sim/ (megiddo_sim).

Stages (heavy intermediate results are cached in <work>/)
------
1. LOAD / SPLIT : parse Megido_Combined.obj (hill photogrammetry + tunnel
                  LiDAR, already aligned with each other). Faces with the
                  material "Solid" are the tunnel, everything else the hill.
                  The scan is y-up; it is converted to z-up as
                  (x, y, z) -> (x, -z, y), which keeps it right-handed.

2. GEOREFERENCE : register the hill onto the 2017 Metashape model, which is
                  in Israel TM Grid (ITM, EPSG:2039) with orthometric
                  heights: coarse search over the rotation about the
                  vertical (FFT correlation of DEM gradients), then trimmed
                  rigid ICP (full 3D rotation + translation). Afterwards
                  X = East, Y = North, Z = height a.s.l. [m], so the
                  detector azimuth is a real compass bearing.
                  Without "ref_obj" the scan frame is kept (north unknown).

3. DEM          : ground height on a regular grid = low percentile of the
                  surface in each cell, then a progressive morphological
                  filter removes trees, roofs and canopies (anything
                  narrower than the largest window and higher than the
                  threshold above its surroundings). Holes are filled
                  smoothly, the area outside the scan by edge extension.

4. TUNNEL       : the tunnel scan is an open surface seen from the inside.
                  It is voxelised; voxels near the wall are classified
                  inside/outside from the nearest wall triangles' normals,
                  enclosed regions are filled, the cavity is cleaned,
                  clipped to stay "roof_min_rock" below the ground, made
                  manifold, and its voxel boundary is written as a closed,
                  watertight triangle mesh.

5. DETECTOR     : the 4-layer triangular-bar hodoscope from parameters.data
                  (the same file used by the analysis pipeline), placed on
                  the tunnel floor at a chosen (or automatic) position and
                  azimuth, and checked to fit inside the cavity.

6. EXPORT       : in the simulation convention (telescope centre at 0,0,0,
                  X east, Y north, Z up, metres):
                    terrain.tmesh       closed rock hill (no tunnel)
                    tunnel.tmesh        closed tunnel air volume, to be
                                        placed inside the terrain
                    terrain.cfg         megiddo_sim settings (+ tunnel and
                                        detector keys)
                    detector_bars.csv   every bar: layer, ASIC, index,
                                        orientation, corners in the frame
                    pathlength.npz/png  rock length / opacity seen from the
                                        detector, tunnel included
                    overview.png, tunnel.png, georef.png, report.txt
                    terrain.ply, tunnel.ply (for MeshLab / CloudCompare)

Usage
-----
    python tools/geometry/build_geometry.py \
        --config configs/positions/<pos>.json [--redo STAGE]

Outputs go to data/geometry/<pos>/ (see DATA.md). Requires numpy, scipy,
matplotlib, and build_terrain.py (same directory).
"""

import argparse
import json
import math
import os
import re
import sys
import time

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))   # repository root

# ---------------------------------------------------------------------------
# Configuration (all keys can be overridden by the JSON config)
#
# Paths below are relative to this script. The raw survey/scan inputs are NOT
# in this repository (see DATA.md and docs/legacy_code_review.md §5.1): the
# baseline runs from the pre-built products in data/geometry/<pos>/, so this
# builder is only usable once those raw inputs are restored under data/raw/.
# ---------------------------------------------------------------------------

DEFAULTS = {
    "obj": "../../data/raw/0626/Megido_Combined.obj",
    "tunnel_material": "Solid",
    "ref_obj": "../../data/raw/Model Export/Tel Megiddo 2017.obj",  # "" = no georeferencing
    # RTK control points (ITM + altitude); the 2017 model's heights are ~41 m
    # off, so absolute heights are tied to these points ("" = keep model heights)
    "rtk_dbf": "../../data/survey/Tel Megiddo RTK Points - 20170814_183407_ITM.dbf",
    "parameters": "../../data/raw/parameters.data",
    "sim": "../../sim",
    "work": "../../runs/geometry/work",
    "out": "out",

    # DEM
    "dem_cell": 1.0,              # m
    "dem_percentile": 10.0,       # per-cell percentile of the surface heights
    "ground_windows": [3, 9, 21, 41],   # m, morphological filter windows
    "ground_dh": [0.5, 1.0, 2.0, 3.0],  # m, height above the opened surface to reject
    "crop_half": 250.0,           # m, half-width of the square terrain around the detector
    "base_below_detector": 20.0,  # m, flat base of the rock solid below the detector

    # tunnel cavity
    "tunnel_voxel": 0.20,         # m
    "tunnel_band": 1.5,           # m, wall distance within which voxels are classified
    "tunnel_min_component": 2.0,  # m3, smaller cavity pieces are dropped
    "roof_min_rock": 0.30,        # m of rock kept between cavity and ground

    # material (same names as build_terrain.py: limestone | standard | silica)
    "rock_material": "limestone",
    "rock_density": 2.3,          # g/cm3

    # detector
    "detector": {
        "position": None,          # [x, y] in the georeferenced frame (ITM E, N); None = auto
        "floor_clearance": 0.05,   # m between tunnel floor and the bottom of the envelope
        "azimuth_y_deg": 281.0,    # bearing of the detector +Y axis, clockwise from north
        "envelope_margin": 0.02,   # m around the bars
        # E07 Phase A: tilt about the detector X axis so the normal (+Z) leans
        # towards +Y (tilt_dir = +1) or -Y (-1).  0 = the untilted station, and
        # every existing config keeps 0.
        "tilt_deg": 0.0,
        "tilt_dir": 1,
    },

    # generator / output (as build_terrain.py)
    "theta_max": None,            # deg; None = largest with no ray leaving the crop underground
    "emin": None,                 # GeV; None = 0.8 x range threshold of the thinnest rock
    "emax": 1.0e4,
    "output": "megiddo_hits.root",
    "path_step": 0.25,            # m, ray-march step for the path-length map
}


def load_config(path):
    """Default paths are relative to this script, paths set in the config
    file relative to that file. Without an "out" key the outputs go to
    data/geometry/<position>/ (the canonical, gitignored data store; see
    DATA.md), matching the layout of the legacy baseline products."""
    cfg = json.loads(json.dumps(DEFAULTS))
    paths = ("obj", "ref_obj", "rtk_dbf", "parameters", "sim", "work", "out")
    for k in paths:
        if cfg[k]:
            cfg[k] = os.path.normpath(os.path.join(HERE, cfg[k]))
    if path:
        base = os.path.dirname(os.path.abspath(path))
        cfg["out"] = os.path.join(ROOT, "data", "geometry", os.path.basename(base))
        with open(path) as f:
            user = json.load(f)
        for k, v in user.items():
            if k.startswith("_"):
                continue
            if isinstance(v, dict) and isinstance(cfg.get(k), dict):
                cfg[k].update(v)
            elif k in paths and v:
                cfg[k] = os.path.normpath(os.path.join(base, v))
            else:
                cfg[k] = v
    return cfg


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


class Report:
    def __init__(self):
        self.lines = []

    def __call__(self, s=""):
        print(s, flush=True)
        self.lines.append(s)

    def write(self, path):
        with open(path, "w") as f:
            f.write("\n".join(self.lines) + "\n")


# ---------------------------------------------------------------------------
# 1. OBJ loading (positions, triangles and material groups only)
# ---------------------------------------------------------------------------

def read_obj(path, chunk=2_000_000):
    """Return V (n,3), F (m,3) 0-based triangles, FM (m,) material index, names."""
    vs, fs, fms = [], [], []
    vbuf, fbuf = [], []
    nv = 0
    names, mid = [], -1

    def flush_v():
        nonlocal vbuf, nv
        if vbuf:
            a = np.array(" ".join(vbuf).split(), dtype=np.float64)
            per = a.size // len(vbuf)
            if per * len(vbuf) != a.size:
                a = np.array([l.split()[:3] for l in vbuf], dtype=np.float64)
            else:
                a = a.reshape(len(vbuf), per)[:, :3]
            vs.append(a)
            nv += len(vbuf)
            vbuf = []

    def flush_f():
        nonlocal fbuf
        if not fbuf:
            return
        flush_v()
        lines, fbuf = fbuf, []
        nc = len(lines[0].split())
        toks = " ".join(lines).split()
        if len(toks) == nc * len(lines):
            # keep only the vertex index of each "v/vt/vn" corner
            idx = np.array([t.split("/", 1)[0] for t in toks], dtype=np.int64)
            idx = idx.reshape(len(lines), nc)
            tri = np.vstack([idx[:, [0, k, k + 1]] for k in range(1, nc - 1)])
        else:
            rows = []
            for l in lines:
                c = [int(t.split("/", 1)[0]) for t in l.split()]
                rows += [[c[0], c[k], c[k + 1]] for k in range(1, len(c) - 1)]
            tri = np.array(rows, dtype=np.int64)
        tri = np.where(tri < 0, tri + nv + 1, tri) - 1
        fs.append(tri)
        fms.append(np.full(len(tri), mid, dtype=np.int16))

    t0 = time.time()
    with open(path, "r", errors="replace") as f:
        for n, line in enumerate(f):
            c = line[:2]
            if c == "v ":
                vbuf.append(line[2:])
                if len(vbuf) >= chunk:
                    flush_v()
            elif c == "f ":
                fbuf.append(line[2:])
                if len(fbuf) >= chunk:
                    flush_f()
            elif line.startswith("usemtl"):
                flush_f()
                name = line.split(None, 1)[1].strip()
                if name not in names:
                    names.append(name)
                mid = names.index(name)
            if n and n % 10_000_000 == 0:
                log(f"  {n/1e6:.0f}M lines read ({time.time()-t0:.0f}s)")
    flush_f()
    flush_v()
    return np.vstack(vs), np.vstack(fs), np.concatenate(fms), names


def compact(V, F):
    used, inv = np.unique(F.ravel(), return_inverse=True)
    return V[used], inv.reshape(F.shape)


def stage_load(cfg):
    cache = os.path.join(cfg["work"], "split.npz")
    if os.path.exists(cache):
        d = np.load(cache)
        log(f"stage 1: cached {cache}")
        return d["Vh"], d["Fh"], d["Vt"], d["Ft"]
    log(f"stage 1: reading {cfg['obj']} ({os.path.getsize(cfg['obj'])/1e9:.2f} GB)")
    V, F, FM, names = read_obj(cfg["obj"])
    log(f"  {len(V):,} vertices, {len(F):,} triangles, materials {names}")
    V = V[:, [0, 2, 1]] * np.array([1.0, -1.0, 1.0])   # y-up -> z-up, right-handed
    is_t = FM == names.index(cfg["tunnel_material"])
    Vh, Fh = compact(V, F[~is_t])
    Vt, Ft = compact(V, F[is_t])
    np.savez(cache, Vh=Vh, Fh=Fh, Vt=Vt, Ft=Ft)
    log(f"  hill  : {len(Vh):,} vertices, {len(Fh):,} triangles")
    log(f"  tunnel: {len(Vt):,} vertices, {len(Ft):,} triangles")
    return Vh, Fh, Vt, Ft


def load_ref(cfg):
    """2017 georeferenced model -> (N,3) ITM points (E, N, H), cached."""
    cache = os.path.join(cfg["work"], "ref_points.npy")
    if os.path.exists(cache):
        return np.load(cache)
    log(f"  reading reference model {cfg['ref_obj']}")
    V, F, _, _ = read_obj(cfg["ref_obj"])
    V, F = compact(V, F)
    np.save(cache, V)
    return V


# ---------------------------------------------------------------------------
# Gridding helpers
# ---------------------------------------------------------------------------

def grid_percentile(P, x0, y0, cell, nx, ny, pct):
    """Per-cell percentile of z over cells with centres x0 + i*cell."""
    ix = np.floor((P[:, 0] - x0) / cell + 0.5).astype(np.int64)
    iy = np.floor((P[:, 1] - y0) / cell + 0.5).astype(np.int64)
    m = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
    cid, z = iy[m] * nx + ix[m], P[m, 2]
    o = np.lexsort((z, cid))
    cs, zs = cid[o], z[o]
    starts = np.r_[0, np.flatnonzero(np.diff(cs)) + 1]
    cnt = np.diff(np.r_[starts, len(cs)])
    k = starts + np.floor(pct / 100.0 * (cnt - 1)).astype(np.int64)
    g = np.full(nx * ny, np.nan)
    g[cs[starts]] = zs[k]
    return g.reshape(ny, nx)


def surf_tri(Z, x0, y0, c, x, y):
    """Height of the triangulated surface exactly as build_mesh() makes it
    (cell split along the a-d diagonal), clamped to the grid."""
    ny, nx = Z.shape
    fx = np.clip((x - x0) / c, 0, nx - 1.000001)
    fy = np.clip((y - y0) / c, 0, ny - 1.000001)
    i, j = fx.astype(np.int64), fy.astype(np.int64)
    tx, ty = fx - i, fy - j
    za, zb = Z[j, i], Z[j, i + 1]
    zc, zd = Z[j + 1, i], Z[j + 1, i + 1]
    return np.where(tx >= ty,
                    za + tx * (zb - za) + ty * (zd - zb),
                    za + ty * (zc - za) + tx * (zd - zc))


def harmonic_fill(Z, holes, iters=400):
    """Nearest-value fill of the holes, then relax them to a smooth surface."""
    idx = ndimage.distance_transform_edt(holes, return_distances=False,
                                         return_indices=True)
    Z = Z[tuple(idx)]
    if holes.any():
        jj, ii = np.nonzero(holes)
        P = np.pad(Z, 1, mode="edge")
        for _ in range(iters):
            P[jj + 1, ii + 1] = 0.25 * (P[jj, ii + 1] + P[jj + 2, ii + 1] +
                                        P[jj + 1, ii] + P[jj + 1, ii + 2])
        Z = P[1:-1, 1:-1]
    return Z


def rotz(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])


# ---------------------------------------------------------------------------
# 2. Georeferencing
# ---------------------------------------------------------------------------

def kabsch(A, B):
    """Rigid R, t minimising |R A + t - B|."""
    ca, cb = A.mean(0), B.mean(0)
    H = (A - ca).T @ (B - cb)
    U, _, Wt = np.linalg.svd(H)
    D = np.diag([1, 1, np.sign(np.linalg.det(Wt.T @ U.T))])
    R = Wt.T @ D @ U.T
    return R, cb - R @ ca


def dem_gradients(P, cell):
    lo = P.min(0)
    nx = int((P[:, 0].max() - lo[0]) / cell) + 2
    ny = int((P[:, 1].max() - lo[1]) / cell) + 2
    Z = grid_percentile(P, lo[0], lo[1], cell, nx, ny, 10.0)
    gy, gx = np.gradient(Z)
    gx, gy = np.nan_to_num(gx), np.nan_to_num(gy)
    return gx, gy, lo[0], lo[1], Z


def stage_georef(cfg, Vh, rep):
    cache = os.path.join(cfg["work"], "georef.json")
    if not cfg["ref_obj"]:
        rep("Georeferencing: skipped (no ref_obj) - frame is the scan frame, "
            "north is NOT known")
        return {"R": np.eye(3), "t": np.zeros(3), "georef": False}
    if os.path.exists(cache):
        with open(cache) as f:
            g = json.load(f)
        log(f"stage 2: cached {cache}")
        _georef_report(rep, g)
        return {"R": np.array(g["R"]), "t": np.array(g["t"]), "georef": True}

    from scipy.signal import fftconvolve
    log("stage 2: georeferencing against the 2017 ITM model")
    ref = load_ref(cfg)
    rng = np.random.default_rng(0)
    src = Vh[rng.choice(len(Vh), 1_500_000, replace=False)]
    cen = src.mean(0)

    cell = 2.0
    rgx, rgy, rx0, ry0, _ = dem_gradients(ref, cell)

    def score(theta):
        P = (src - cen) @ rotz(theta).T
        gx, gy, lx0, ly0, _ = dem_gradients(P, cell)
        c = fftconvolve(rgx, gx[::-1, ::-1]) + fftconvolve(rgy, gy[::-1, ::-1])
        c /= math.sqrt((gx ** 2 + gy ** 2).sum())
        k = np.unravel_index(np.argmax(c), c.shape)
        sy, sx = k[0] - (gx.shape[0] - 1), k[1] - (gx.shape[1] - 1)
        t = np.array([rx0 - lx0 + sx * cell, ry0 - ly0 + sy * cell])
        return c[k], t

    best = (-np.inf, 0.0, None)
    for deg in np.arange(0, 360, 3.0):
        s, t = score(math.radians(deg))
        if s > best[0]:
            best = (s, deg, t)
    for deg in np.arange(best[1] - 3, best[1] + 3.01, 0.25):
        s, t = score(math.radians(deg))
        if s > best[0]:
            best = (s, deg, t)
    theta, txy = math.radians(best[1]), best[2]
    log(f"  coarse: rotation {best[1]:.2f} deg, shift {txy.round(1)}")

    # initial transform p -> R0 (p - cen) + [txy, tz]
    R0 = rotz(theta)
    P = (src - cen) @ R0.T
    P[:, :2] += txy
    tree = cKDTree(ref[:, :2])
    d, i = tree.query(P[:, :2], distance_upper_bound=1.5)
    ok = np.isfinite(d)
    tz = np.median(ref[i[ok], 2] - P[ok, 2])
    R, t = R0, R0 @ (-cen) + np.r_[txy, tz]

    # trimmed rigid ICP in 3D
    tree = cKDTree(ref)
    s = src[rng.choice(len(src), 200_000, replace=False)]
    for it in range(40):
        Q = s @ R.T + t
        d, i = tree.query(Q)
        thr = max(0.3, 2.5 * np.median(d)) if it > 5 else 10.0
        m = d < thr
        dR, dt = kabsch(Q[m], ref[i[m]])
        R, t = dR @ R, dR @ t + dt
        if np.degrees(np.arccos(np.clip((np.trace(dR) - 1) / 2, -1, 1))) < 1e-4 \
                and np.linalg.norm(dt) < 1e-4:
            break
    Q = s @ R.T + t
    d, i = tree.query(Q)
    m = d < max(0.3, 2.5 * np.median(d))
    # scale check (not applied): Umeyama on the inlier pairs
    A, B = Q[m] - Q[m].mean(0), ref[i[m]] - ref[i[m]].mean(0)
    scale = np.sqrt((B ** 2).sum() / (A ** 2).sum())
    g = {"R": R.tolist(), "t": t.tolist(),
         "yaw_deg": float(np.degrees(math.atan2(R[1, 0], R[0, 0]))),
         "tilt_deg": float(np.degrees(np.arccos(np.clip(R[2, 2], -1, 1)))),
         "icp_iterations": it + 1,
         "inlier_fraction": float(m.mean()),
         "rms_inlier_m": float(np.sqrt((d[m] ** 2).mean())),
         "median_dist_m": float(np.median(d)),
         "scale_estimate": float(scale)}
    with open(cache, "w") as f:
        json.dump(g, f, indent=1)
    _georef_report(rep, g)
    return {"R": R, "t": t, "georef": True}


def read_rtk_dbf(path):
    """(name, E, N, altitude) rows from the RTK points' ITM dBase table."""
    import struct
    raw = open(path, "rb").read()
    n, hl, rl = struct.unpack("<IHH", raw[4:12])
    fields, p = [], 32
    while raw[p] != 0x0D:
        fields.append((raw[p:p + 11].split(b"\0")[0].decode(), raw[p + 16]))
        p += 32
    rows = []
    for i in range(n):
        r, o, rec = raw[hl + i * rl + 1:hl + (i + 1) * rl], 0, {}
        for name, ln in fields:
            rec[name] = r[o:o + ln].decode(errors="replace").strip()
            o += ln
        rows.append((rec["name"], float(rec["x"]), float(rec["y"]), float(rec["altitude"])))
    return rows


def height_offset_from_rtk(cfg, Vh, rep):
    """Shift that ties the (georeferenced) surface to the RTK altitudes."""
    rows = read_rtk_dbf(cfg["rtk_dbf"])
    tree = cKDTree(Vh[:, :2])
    res = []
    for name, e, nn, alt in rows:
        i = tree.query_ball_point([e, nn], 0.75)
        if len(i) >= 5:
            res.append((name, alt - np.percentile(Vh[i, 2], 10)))
    d = np.array([r[1] for r in res])
    med = float(np.median(d))
    good = np.abs(d - med) < 1.0
    dz = float(d[good].mean())
    rep(f"Heights tied to {good.sum()} of {len(rows)} RTK points: shift {dz:+.2f} m "
        f"(spread {d[good].std():.2f} m)")
    for (name, v), g in zip(res, good):
        if not g:
            rep(f"  {name}: {v - dz:+.2f} m from the others, not used "
                f"(surface changed or point not on the ground)")
    return dz


def _georef_report(rep, g):
    rep("Georeferencing onto the 2017 model (ITM E, N; heights tied to RTK below)")
    rep(f"  rotation about vertical {g['yaw_deg']:.3f} deg, tilt correction "
        f"{g['tilt_deg']:.3f} deg")
    rep(f"  ICP: {g['inlier_fraction']*100:.1f}% inliers, rms {g['rms_inlier_m']:.3f} m, "
        f"median distance {g['median_dist_m']:.3f} m")
    rep(f"  scale between the models (not applied): {g['scale_estimate']:.5f}")


# ---------------------------------------------------------------------------
# 3. DEM
# ---------------------------------------------------------------------------

def stage_dem(cfg, Vh, rep):
    cache = os.path.join(cfg["work"], "dem.npz")
    if os.path.exists(cache):
        d = np.load(cache)
        log(f"stage 3: cached {cache}")
        rep(f"DEM: {d['Z'].shape[1]} x {d['Z'].shape[0]} nodes at {float(d['cell'])} m "
            f"(cached)")
        return d["Z"], float(d["x0"]), float(d["y0"]), float(d["cell"]), d["removed"], d["data"]
    log("stage 3: DEM")
    c = cfg["dem_cell"]
    lo, hi = Vh.min(0), Vh.max(0)
    x0, y0 = np.floor(lo[0] / c) * c, np.floor(lo[1] / c) * c
    nx = int(np.ceil((hi[0] - x0) / c)) + 1
    ny = int(np.ceil((hi[1] - y0) / c)) + 1
    Z = grid_percentile(Vh, x0, y0, c, nx, ny, cfg["dem_percentile"])
    data = np.isfinite(Z)
    # footprint = measured cells with small gaps closed
    foot = ndimage.binary_fill_holes(ndimage.binary_closing(data, iterations=5))

    # progressive morphological ground filter
    Zf = harmonic_fill(np.where(data, Z, np.nan), ~data, iters=50)
    removed = np.zeros_like(data)
    for w, dh in zip(cfg["ground_windows"], cfg["ground_dh"]):
        k = max(3, int(round(w / c)) | 1)
        O = ndimage.grey_opening(Zf, footprint=_disk(k))
        nong = (Zf - O) > dh
        removed |= nong & data
        Zf = np.where(nong, O, Zf)
    ground = data & ~removed
    Z = harmonic_fill(np.where(ground, Z, np.nan), ~ground)
    np.savez_compressed(cache, Z=Z, x0=x0, y0=y0, cell=c, removed=removed, data=data,
                        foot=foot)
    rep(f"DEM: {nx} x {ny} nodes at {c} m, {data.mean()*100:.1f}% measured, "
        f"{removed.sum()*c*c:,.0f} m2 removed as vegetation/structures, "
        f"{(foot & ~ground).sum()*c*c:,.0f} m2 interpolated inside the footprint")
    return Z, x0, y0, c, removed, data


def _disk(k):
    r = k // 2
    y, x = np.ogrid[-r:r + 1, -r:r + 1]
    return x * x + y * y <= r * r + r


# ---------------------------------------------------------------------------
# 4. Tunnel cavity
# ---------------------------------------------------------------------------

# 2x2x2 neighbourhoods whose occupied or empty voxels are not face-connected
# give a non-manifold vertex in the voxel-boundary surface.
def _bad_vertex_lut():
    off = [(i, j, k) for k in (0, 1) for j in (0, 1) for i in (0, 1)]
    nb = [[b for b in range(8) if sum(abs(off[a][q] - off[b][q]) for q in range(3)) == 1]
          for a in range(8)]

    def connected(bits):
        cells = [a for a in range(8) if bits >> a & 1]
        if len(cells) <= 1:
            return True
        seen, stack = {cells[0]}, [cells[0]]
        while stack:
            a = stack.pop()
            for b in nb[a]:
                if bits >> b & 1 and b not in seen:
                    seen.add(b)
                    stack.append(b)
        return len(seen) == len(cells)

    return np.array([not (connected(c) and connected(~c & 255)) for c in range(256)])


def make_manifold(occ):
    """Remove cavity voxels until the voxel boundary is a 2-manifold."""
    lut = _bad_vertex_lut()
    removed = 0
    for _ in range(100):
        bad = np.zeros_like(occ)
        # edge-only contacts (2x2 diagonal patterns), in the three orientations
        for a, b in ((0, 1), (0, 2), (1, 2)):
            def sl(da, db):
                s = [slice(None)] * 3
                s[a] = slice(da, occ.shape[a] - 1 + da)
                s[b] = slice(db, occ.shape[b] - 1 + db)
                return tuple(s)
            A, B, C, D = occ[sl(0, 0)], occ[sl(1, 1)], occ[sl(1, 0)], occ[sl(0, 1)]
            p1 = A & B & ~C & ~D
            p2 = C & D & ~A & ~B
            bad[sl(0, 0)] |= p1
            bad[sl(1, 0)] |= p2
        # vertex contacts (2x2x2 neighbourhoods)
        n0, n1, n2 = (s - 1 for s in occ.shape)
        code = np.zeros((n0, n1, n2), np.uint8)
        bit = 0
        for k in (0, 1):
            for j in (0, 1):
                for i in (0, 1):
                    code |= occ[i:i + n0, j:j + n1, k:k + n2].astype(np.uint8) << bit
                    bit += 1
        bv = lut[code]
        for k in (0, 1):
            for j in (0, 1):
                for i in (0, 1):
                    bad[i:i + n0, j:j + n1, k:k + n2] |= bv
        bad &= occ
        if not bad.any():
            return occ, removed
        removed += int(bad.sum())
        occ = occ & ~bad
    raise RuntimeError("cavity could not be made manifold")


def voxel_surface(occ, origin, h):
    """Closed, outward-oriented triangle mesh of the voxel set's boundary."""
    o = np.pad(occ, 1)
    org = np.asarray(origin) - h
    shp = np.array(o.shape) + 1
    vid = lambda i, j, k: (i * shp[1] + j) * shp[2] + k
    quads = []
    for ax in range(3):
        a = np.take(o, np.arange(o.shape[ax] - 1), axis=ax)
        b = np.take(o, np.arange(1, o.shape[ax]), axis=ax)
        for sign, m in ((1, a & ~b), (-1, b & ~a)):
            i, j, k = np.nonzero(m)
            if ax == 0:
                i = i + 1
                q = [vid(i, j, k), vid(i, j + 1, k), vid(i, j + 1, k + 1), vid(i, j, k + 1)]
            elif ax == 1:
                j = j + 1
                q = [vid(i, j, k), vid(i, j, k + 1), vid(i + 1, j, k + 1), vid(i + 1, j, k)]
            else:
                k = k + 1
                q = [vid(i, j, k), vid(i + 1, j, k), vid(i + 1, j + 1, k), vid(i, j + 1, k)]
            q = np.stack(q, 1)
            if sign < 0:
                q = q[:, ::-1]
            quads.append(q)
    Q = np.vstack(quads)
    F = np.vstack([Q[:, [0, 1, 2]], Q[:, [0, 2, 3]]])
    used, inv = np.unique(F.ravel(), return_inverse=True)
    k = used % shp[2]
    j = (used // shp[2]) % shp[1]
    i = used // (shp[1] * shp[2])
    V = org + h * np.stack([i, j, k], 1).astype(np.float64)
    return V, inv.reshape(F.shape).astype(np.int32)


def stage_tunnel(cfg, Vt, Ft, dem, rep):
    cache = os.path.join(cfg["work"], "tunnel.npz")
    if os.path.exists(cache):
        d = np.load(cache)
        log(f"stage 4: cached {cache}")
        rep(f"Tunnel cavity: {int(d['occ'].sum()) * float(d['h'])**3:,.0f} m3 "
            f"at {float(d['h'])} m voxels (cached)")
        return d["occ"], d["origin"], float(d["h"])
    log("stage 4: tunnel cavity")
    h, band = cfg["tunnel_voxel"], cfg["tunnel_band"]
    a, b, c = Vt[Ft[:, 0]], Vt[Ft[:, 1]], Vt[Ft[:, 2]]
    C = (a + b + c) / 3
    N = np.cross(b - a, c - a)
    area = 0.5 * np.linalg.norm(N, axis=1)
    ok = area > 1e-10
    C, N, area, a, b, c = C[ok], N[ok] / (2 * area[ok, None]), area[ok], a[ok], b[ok], c[ok]

    pad = band + 3 * h
    origin = Vt.min(0) - pad
    shape = tuple(np.ceil((Vt.max(0) + pad - origin) / h).astype(int) + 1)
    vox = lambda P: np.floor((P - origin) / h).astype(np.int64)

    # wall voxels: vertices, centroids and area-proportional samples
    rng = np.random.default_rng(0)
    ns = np.minimum(np.ceil(area / (h * h / 8)).astype(int), 200)
    rep_i = np.repeat(np.arange(len(C)), ns)
    u, v = rng.random(len(rep_i)), rng.random(len(rep_i))
    fl = u + v > 1
    u[fl], v[fl] = 1 - u[fl], 1 - v[fl]
    S = a[rep_i] + u[:, None] * (b[rep_i] - a[rep_i]) + v[:, None] * (c[rep_i] - a[rep_i])
    wall = np.zeros(shape, bool)
    for P in (Vt, C, S):
        ijk = vox(P)
        wall[ijk[:, 0], ijk[:, 1], ijk[:, 2]] = True

    # which side of the wall is the tunnel? rays along +n / -n meet the
    # opposite wall within a few metres only on the inside
    sel = rng.choice(len(C), min(20000, len(C)), replace=False)
    hits = {}
    for s in (1, -1):
        hit = np.zeros(len(sel), bool)
        for dist in np.arange(3 * h, 8.0, h / 2):
            ijk = vox(C[sel] + s * dist * N[sel])
            inb = np.all((ijk >= 0) & (ijk < shape), 1)
            hh = np.zeros(len(sel), bool)
            hh[inb] = wall[ijk[inb, 0], ijk[inb, 1], ijk[inb, 2]]
            hit |= hh
        hits[s] = hit.mean()
    inward = 1 if hits[1] >= hits[-1] else -1
    rep(f"Tunnel scan: {len(C):,} triangles, wall area {area.sum():,.0f} m2; "
        f"normals point {'into' if inward > 0 else 'out of'} the tunnel "
        f"(opposite wall found along +n {hits[1]*100:.0f}%, -n {hits[-1]*100:.0f}%)")

    # classify voxels within the band around the wall
    dist = ndimage.distance_transform_edt(~wall) * h
    cand = np.argwhere(dist <= band)
    P = origin + (cand + 0.5) * h
    tree = cKDTree(C)
    vote = np.zeros(len(P))
    for s in range(0, len(P), 2_000_000):
        d, i = tree.query(P[s:s + 2_000_000], k=6)
        dot = np.einsum("nkj,nkj->nk", P[s:s + 2_000_000, None, :] - C[i], N[i]) * inward
        w = area[i] / (d + 0.5 * h) ** 2
        vote[s:s + 2_000_000] = (np.sign(dot) * w).sum(1)
    occ = np.zeros(shape, bool)
    inside = cand[vote > 0]
    occ[inside[:, 0], inside[:, 1], inside[:, 2]] = True

    # fill rooms wider than the band, smooth, keep the real cavity
    occ = ndimage.binary_fill_holes(occ)
    ball = ndimage.generate_binary_structure(3, 1)
    occ = ndimage.binary_opening(occ, ball)
    occ = ndimage.binary_closing(occ, ball, iterations=2)
    occ = ndimage.binary_fill_holes(occ)
    occ = _keep_large(occ, cfg["tunnel_min_component"] / h ** 3)

    # keep roof_min_rock of rock under the (conservative) ground surface
    Z, x0, y0, cell = dem
    Zmin = ndimage.minimum_filter(Z, size=3)
    gx = origin[0] + (np.arange(shape[0]) + 0.5) * h
    gy = origin[1] + (np.arange(shape[1]) + 0.5) * h
    GX, GY = np.meshgrid(gx, gy, indexing="ij")
    zcap = surf_tri(Zmin, x0, y0, cell, GX, GY) - cfg["roof_min_rock"]
    ztop = origin[2] + (np.arange(shape[2]) + 1.0) * h
    clip = ztop[None, None, :] > zcap[:, :, None]
    n_clip = int((occ & clip).sum())
    occ &= ~clip

    occ, n_fix = make_manifold(occ)
    occ = _keep_large(occ, cfg["tunnel_min_component"] / h ** 3)
    occ, n_fix2 = make_manifold(occ)
    np.savez_compressed(cache, occ=occ, origin=origin, h=h)
    rep(f"Tunnel cavity: {occ.sum()*h**3:,.0f} m3 at {h} m voxels; "
        f"{n_clip*h**3:.1f} m3 clipped under the ground surface, "
        f"{(n_fix+n_fix2)} voxels removed to make the surface manifold")
    return occ, origin, h


def _keep_large(occ, min_vox):
    lab, n = ndimage.label(occ)
    if n == 0:
        return occ
    size = np.bincount(lab.ravel())
    size[0] = 0
    return np.isin(lab, np.flatnonzero(size >= min_vox))


# ---------------------------------------------------------------------------
# 5. Detector
# ---------------------------------------------------------------------------

def read_parameters(path):
    """Scalars, zlayer<k>, asic<k>ch tables and asic_to_layer from parameters.data."""
    txt = open(path).read()
    txt = re.sub(r'"""[\s\S]*?"""', "", txt)
    p, env = {}, {"__builtins__": {}}
    for line in txt.splitlines():
        line = line.split("#", 1)[0].strip()
        if "=" not in line:
            continue
        k, v = (s.strip() for s in line.split("=", 1))
        try:
            p[k] = eval(v, env, dict(p))
        except Exception:
            pass
    return p


def build_detector(par, margin):
    """Bars in the detector frame (origin bottom-left of layer 0, cm -> m).

    Layer k (bottom up) is read out by ASIC asic_to_layer.index(k); X layers
    measure x (bars run along y), Y layers measure y. Bar b of a layer has its
    apex at (b+1)*pitch across the layer, pointing up for even b and down for
    odd b, exactly as in compute_impact_positions() of the pipeline.
    """
    w, hgt, L = par["width_of_bar"], par["height_of_bar"], par["length_of_bar"]
    nb, nl = int(par["number_of_bars"]), int(par["number_of_layers"])
    pitch = w / 2
    a2l = list(par["asic_to_layer"])
    # layer order bottom up is X, Y, X, Y (see parameters.data)
    dirs = ["X", "Y", "X", "Y"][:nl]
    span = (nb + 1) * pitch                      # active width
    along0 = span / 2 - L / 2                    # bars centred on the active area
    bars = []
    for k in range(nl):
        z0 = par[f"zlayer{k}"]
        du = par.get(f"offset{k}", 0.0)          # transverse shift of the layer (all 0 so far)
        asic = a2l.index(k)
        for bi in range(nb):
            up = bi % 2 == 0
            u0, u1, ua = du + bi * pitch, du + bi * pitch + w, du + (bi + 1) * pitch
            tri = [(u0, z0), (u1, z0), (ua, z0 + hgt)] if up else \
                  [(u0, z0 + hgt), (ua, z0), (u1, z0 + hgt)]
            bars.append({"layer": k, "asic": asic, "dir": dirs[k], "bar": bi,
                         "apex_up": up, "tri_uz": tri,
                         "along": (along0, along0 + L)})
    lo = np.array([min(0.0, along0), min(0.0, along0), min(par[f"zlayer{k}"] for k in range(nl))])
    hi = np.array([max(span, along0 + L), max(span, along0 + L),
                   max(par[f"zlayer{k}"] for k in range(nl)) + hgt])
    centre = (lo + hi) / 2 / 100.0
    half = (hi - lo) / 2 / 100.0 + margin
    return bars, centre, half


def bar_corners(bar):
    """6 corners (detector frame, cm) of a triangular prism bar."""
    out = []
    for s in bar["along"]:
        for u, z in bar["tri_uz"]:
            out.append((u, s, z) if bar["dir"] == "X" else (s, u, z))
    return np.array(out)


def det_rotation(az_y_deg, tilt_deg=0.0, tilt_dir=1):
    """Columns = detector X, Y, Z axes in the frame (E, N, Up).

    E07 Phase A: after the azimuth, rotate about the detector X axis so the
    normal (+Z) leans towards +Y (``tilt_dir = +1``) or -Y (-1) by
    ``tilt_deg``.  The same matrix is used by the Geant4 placement
    (`sim/include/DetectorFrame.hh`) and by the analysis
    (`void_detection.detector_rotation`); at zero tilt it is exactly the
    pre-E07 azimuth-only rotation.
    """
    a = math.radians(az_y_deg)
    Y = np.array([math.sin(a), math.cos(a), 0.0])
    X = np.array([math.cos(a), -math.sin(a), 0.0])
    R = np.column_stack([X, Y, [0, 0, 1.0]])
    if tilt_deg == 0.0:
        return R
    t = math.radians(tilt_deg) * (1 if tilt_dir >= 0 else -1)
    c, s = math.cos(t), math.sin(t)
    Rx = np.array([[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]])   # R_x(-t)
    return R @ Rx


def envelope_extent(half, tilt_deg=0.0):
    """Tilted envelope half extents: (r_xy plan half diagonal, z_half) [m]."""
    hx, hy, hz = half
    a = math.radians(tilt_deg)
    y = hy * math.cos(a) + hz * math.sin(a)
    z = hy * math.sin(a) + hz * math.cos(a)
    return math.hypot(hx, y), z


def stage_detector(cfg, occ, origin, h, dem, half, rep):
    dc = cfg["detector"]
    Z, x0, y0, cell = dem
    tilt = float(dc.get("tilt_deg", 0.0))
    # E07: the tilted envelope is taller (and wider in y); the centre is
    # raised to floor + clearance + z_half(tilt) so the rotated box clears
    # the floor (E06 notes §1)
    r_xy, z_half = envelope_extent(half, tilt)
    # cavity voxels that can hold a vertical cylinder of radius r_xy and
    # height 2*z_half starting at their bottom face (+ clearance)
    kr = int(math.ceil(r_xy / h))
    kz = int(math.ceil((2 * z_half + dc["floor_clearance"]) / h))
    yy, xx = np.mgrid[-kr:kr + 1, -kr:kr + 1]
    disk = (xx * xx + yy * yy) * h * h <= (r_xy + 0.5 * h) ** 2
    # horizontal disk fits around the voxel column ...
    fxy = ndimage.binary_erosion(occ, disk[:, :, None], border_value=0)
    # ... in all kz voxels from this one upwards
    cs = np.concatenate([np.zeros(occ.shape[:2] + (1,), int), np.cumsum(fxy, axis=2)], axis=2)
    fits = np.zeros_like(occ)
    nzv = occ.shape[2] - kz + 1
    if nzv > 0:
        fits[:, :, :nzv] = (cs[:, :, kz:] - cs[:, :, :nzv]) == kz
    floor = occ & ~np.roll(occ, 1, axis=2)
    floor[:, :, 0] = occ[:, :, 0]
    good = fits & floor
    if not good.any():
        sys.exit("the detector envelope fits nowhere in the tunnel cavity")
    gi = np.argwhere(good)
    P = origin + (gi + [0.5, 0.5, 0.0]) * h      # floor point (bottom face of voxel)
    over = surf_tri(Z, x0, y0, cell, P[:, 0], P[:, 1]) - P[:, 2]

    if dc["position"] is None:
        k = int(np.argmax(over))
        how = "auto: tunnel floor point with the most rock above"
    else:
        x, y = dc["position"][:2]
        dxy = np.hypot(P[:, 0] - x, P[:, 1] - y)
        k = int(np.argmin(dxy + 1e3 * (dxy > 2 * h)))
        if dxy[k] > 2 * h:
            k = int(np.argmin(dxy))
            rep(f"  WARNING: no floor spot that fits the detector within {2*h:.1f} m of "
                f"({x:.2f}, {y:.2f}); using the nearest one, {dxy[k]:.2f} m away")
        how = f"requested ({x:.2f}, {y:.2f}), snapped to the tunnel floor"
    floor_pt = P[k]
    centre = floor_pt + [0, 0, dc["floor_clearance"] + z_half]
    rep(f"Detector position ({how})")
    rep(f"  centre {centre[0]:.2f}, {centre[1]:.2f}, {centre[2]:.2f} "
        f"(floor at {floor_pt[2]:.2f}, ground surface "
        f"{over[k] + floor_pt[2]:.2f}, {over[k]:.1f} m of rock vertically)")
    return centre


# ---------------------------------------------------------------------------
# 6. Path length map
# ---------------------------------------------------------------------------

def path_map(Z, xs, ys, occ, corg, h, zbase, step, dtheta=1.0, dphi=1.0):
    """Rock length from (0,0,0) along straight lines: under the triangulated
    surface, above the base, outside the tunnel cavity (all in the detector
    frame). truncated = ray leaves the crop sideways while still in rock."""
    c = xs[1] - xs[0]
    half = min(-xs[0], xs[-1], -ys[0], ys[-1])
    zmax = Z.max()
    th = np.arange(dtheta / 2, 90, dtheta)
    ph = np.arange(dphi / 2, 360, dphi)
    L = np.zeros((len(th), len(ph)))
    trunc = np.zeros_like(L, bool)
    pr = np.radians(ph)
    shp = np.array(occ.shape)
    for i, t in enumerate(np.radians(th)):
        st, ct = math.sin(t), math.cos(t)
        u = np.column_stack([st * np.sin(pr), st * np.cos(pr), np.full_like(pr, ct)])
        with np.errstate(divide="ignore"):
            sx = np.where(np.abs(u[:, 0]) > 1e-12, half / np.abs(u[:, 0]), np.inf)
            sy = np.where(np.abs(u[:, 1]) > 1e-12, half / np.abs(u[:, 1]), np.inf)
        s_side = np.minimum(sx, sy)
        smax = np.minimum(s_side, zmax / ct)
        n = int(np.ceil(smax.max() / step)) + 1
        s = (np.arange(n) + 0.5) * step
        P = s[None, :, None] * u[:, None, :]
        valid = s[None, :] < smax[:, None]
        under = (P[..., 2] < surf_tri(Z, xs[0], ys[0], c, P[..., 0], P[..., 1])) \
            & (P[..., 2] > zbase) & valid
        ijk = np.floor((P - corg) / h).astype(np.int64)
        inb = np.all((ijk >= 0) & (ijk < shp), axis=-1)
        cav = np.zeros_like(under)
        cav[inb] = occ[ijk[inb][:, 0], ijk[inb][:, 1], ijk[inb][:, 2]]
        rock = under & ~cav
        L[i] = rock.sum(1) * step
        last = np.clip((smax / step).astype(int) - 1, 0, n - 1)
        trunc[i] = (s_side < zmax / ct) & rock[np.arange(len(pr)), last]
    return th, ph, L, trunc


# ---------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------

def write_ply(path, V, F):
    with open(path, "wb") as f:
        f.write((f"ply\nformat binary_little_endian 1.0\nelement vertex {len(V)}\n"
                 "property float x\nproperty float y\nproperty float z\n"
                 f"element face {len(F)}\nproperty list uchar int vertex_indices\n"
                 "end_header\n").encode())
        f.write(np.ascontiguousarray(V, "<f4").tobytes())
        fa = np.empty(len(F), np.dtype([("n", "u1"), ("i", "<i4", (3,))]))
        fa["n"], fa["i"] = 3, F
        f.write(fa.tobytes())


def hillshade(Z, c):
    gy, gx = np.gradient(Z, c)
    return np.cos(np.arctan(np.hypot(gx, gy))) * 0.6 + 0.4 * \
        (np.clip(-gx * 0.7 - gy * 0.7, -1, 1) * 0.5 + 0.5)


# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default=None, help="JSON file overriding the defaults")
    ap.add_argument("--redo", nargs="*", default=[],
                    choices=["load", "georef", "dem", "tunnel"],
                    help="discard these cached stages (and everything after them)")
    args = ap.parse_args()
    cfg = load_config(args.config)
    os.makedirs(cfg["work"], exist_ok=True)
    os.makedirs(cfg["out"], exist_ok=True)
    order = ["load", "georef", "dem", "tunnel"]
    files = {"load": "split.npz", "georef": "georef.json", "dem": "dem.npz",
             "tunnel": "tunnel.npz"}
    if args.redo:
        first = min(order.index(s) for s in args.redo)
        for s in order[first:]:
            p = os.path.join(cfg["work"], files[s])
            if os.path.exists(p):
                os.remove(p)

    sys.path.insert(0, HERE)
    from build_terrain import build_mesh, check_mesh, write_tmesh, e_threshold

    rep = Report()
    rep("Tel Megiddo geometry for Geant4")
    rep("=" * 64)
    rep(f"input  {cfg['obj']}")

    Vh, Fh, Vt, Ft = stage_load(cfg)
    geo = stage_georef(cfg, Vh, rep)
    R, t = geo["R"], geo["t"]
    Vh = Vh @ R.T + t
    Vt = Vt @ R.T + t
    frame = "ITM (EPSG:2039) E, N, height of the 2017 model" if geo["georef"] else \
        "scan frame (z up, north unknown)"
    if geo["georef"] and cfg["rtk_dbf"]:
        dz = height_offset_from_rtk(cfg, Vh, rep)
        Vh[:, 2] += dz
        Vt[:, 2] += dz
        geo["dz"] = dz
        frame = "ITM (EPSG:2039) E, N, RTK altitude"
    rep(f"frame  {frame}")

    Z, x0, y0, cell, removed, data = stage_dem(cfg, Vh, rep)
    dem = (Z, x0, y0, cell)
    occ, corg, h = stage_tunnel(cfg, Vt, Ft, dem, rep)

    par = read_parameters(cfg["parameters"])
    bars, dcen_local, half = build_detector(par, cfg["detector"]["envelope_margin"])
    rep(f"Detector from {cfg['parameters']}: {par['number_of_layers']} layers x "
        f"{par['number_of_bars']} bars, envelope {2*half[0]*100:.1f} x "
        f"{2*half[1]*100:.1f} x {2*half[2]*100:.1f} cm")
    centre = stage_detector(cfg, occ, corg, h, dem, half, rep)
    Rdet = det_rotation(cfg["detector"]["azimuth_y_deg"],
                        cfg["detector"].get("tilt_deg", 0.0),
                        cfg["detector"].get("tilt_dir", 1))

    # ---- terrain crop around the detector, in the detector frame ----------
    ny, nx = Z.shape
    n = int(np.floor(cfg["crop_half"] / cell))
    ic = int(round((centre[0] - x0) / cell))
    jc = int(round((centre[1] - y0) / cell))
    I = np.clip(np.arange(ic - n, ic + n + 1), 0, nx - 1)
    J = np.clip(np.arange(jc - n, jc + n + 1), 0, ny - 1)
    outside = (ic - n < 0) or (jc - n < 0) or (ic + n >= nx) or (jc + n >= ny)
    xs = x0 + np.arange(ic - n, ic + n + 1) * cell - centre[0]
    ys = y0 + np.arange(jc - n, jc + n + 1) * cell - centre[1]
    Zc = Z[np.ix_(J, I)] - centre[2]
    if outside:
        rep(f"  note: the {2*n*cell:.0f} m crop extends beyond the scanned area; "
            f"edge heights are extended there")
    zbase = -cfg["base_below_detector"]
    if (corg[2] - centre[2]) < zbase + 1:
        zbase = corg[2] - centre[2] - 2.0
    Vm, Fm = build_mesh(Zc, xs, ys, zbase)
    ok, info = check_mesh(Vm, Fm)
    if not ok:
        sys.exit(f"terrain mesh check failed: {info}")
    rep(f"Terrain mesh: {2*n*cell:.0f} x {2*n*cell:.0f} m at {cell} m, {len(Vm):,} vertices, "
        f"{len(Fm):,} facets, closed, volume {info:,.0f} m3")

    # ---- tunnel mesh -------------------------------------------------------
    Vtun, Ftun = voxel_surface(occ, corg, h)
    Vtun -= centre
    ok, info = check_mesh(Vtun, Ftun)
    if not ok:
        sys.exit(f"tunnel mesh check failed: {info}")
    clear = surf_tri(Zc, xs[0], ys[0], cell, Vtun[:, 0], Vtun[:, 1]) - Vtun[:, 2]
    inside_xy = (np.abs(Vtun[:, 0]) < xs[-1]) & (np.abs(Vtun[:, 1]) < ys[-1])
    if clear.min() <= 0 or not inside_xy.all() or Vtun[:, 2].min() <= zbase:
        sys.exit(f"tunnel is not contained in the terrain (min roof {clear.min():.2f} m)")
    rep(f"Tunnel mesh: {len(Vtun):,} vertices, {len(Ftun):,} facets, closed and "
        f"manifold, volume {info:,.1f} m3, min rock above it {clear.min():.2f} m")

    # ---- detector envelope inside the cavity -------------------------------
    g = np.stack(np.meshgrid(*[np.linspace(-1, 1, 7)] * 3, indexing="ij"), -1).reshape(-1, 3)
    pts = (g * half) @ Rdet.T + centre
    ijk = np.floor((pts - corg) / h).astype(int)
    if not occ[ijk[:, 0], ijk[:, 1], ijk[:, 2]].all():
        sys.exit("detector envelope is not fully inside the tunnel cavity")

    # ---- bar table ----------------------------------------------------------
    off = -dcen_local                            # detector-frame origin rel. to envelope centre [m]
    rows = []
    for bar in bars:
        cw = (bar_corners(bar) / 100.0 + off) @ Rdet.T
        cen = cw.mean(0)
        rows.append([bar["layer"], bar["asic"], bar["dir"], bar["bar"], int(bar["apex_up"]),
                     *cen, *cw.ravel()])
    hdr = ["layer", "asic", "dir", "bar", "apex_up", "cx", "cy", "cz"] + \
        [f"{a}{i}" for i in range(6) for a in "xyz"]
    with open(os.path.join(cfg["out"], "detector_bars.csv"), "w") as f:
        f.write("# bar corners in the simulation frame [m] (detector centre = 0,0,0; "
                "X east, Y north, Z up)\n# corners 0-2: triangle at one end, 3-5: other end\n")
        f.write(",".join(hdr) + "\n")
        for r in rows:
            f.write(",".join(str(v) if isinstance(v, (str, int)) else f"{v:.6f}" for v in r)
                    + "\n")

    # ---- path lengths & generator settings --------------------------------
    log("path-length map")
    th, ph, L, trunc = path_map(Zc, xs, ys, occ, corg - centre, h, zbase, cfg["path_step"])
    bad_rows = trunc.any(axis=1)
    theta_safe = th[np.argmax(bad_rows)] - 0.5 if bad_rows.any() else 90.0
    tmax = cfg["theta_max"] if cfg["theta_max"] is not None else theta_safe
    sel = th < tmax
    rho = cfg["rock_density"]
    X = L * rho
    xmin_mwe = X[sel].min()
    emin = cfg["emin"] if cfg["emin"] is not None else max(0.2, 0.8 * e_threshold(xmin_mwe))
    r_env = float(np.linalg.norm(half))
    rdisk = r_env + 0.1
    half_crop = n * cell
    rgen = 1.02 * math.sqrt(2 * half_crop ** 2 + Zc.max() ** 2) + 5.0
    world = rgen + rdisk + 10.0
    np.savez_compressed(os.path.join(cfg["out"], "pathlength.npz"), theta=th, phi=ph, L=L,
                        opacity_mwe=X, truncated=trunc, density=rho)
    rep(f"Rock from the detector within theta < {tmax:.1f} deg: {L[sel].min():.1f} - "
        f"{L[sel].max():.1f} m = {xmin_mwe:.1f} - {X[sel].max():.1f} m.w.e. "
        f"(vertical {L[0].mean():.1f} m)")
    rep(f"  E_min {emin:.2f} GeV (range threshold of the thinnest rock "
        f"~{e_threshold(xmin_mwe):.2f} GeV)")

    # ---- write meshes and config ------------------------------------------
    write_tmesh(os.path.join(cfg["out"], "terrain.tmesh"), Vm, Fm)
    write_tmesh(os.path.join(cfg["out"], "tunnel.tmesh"), Vtun, Ftun)
    write_ply(os.path.join(cfg["out"], "terrain.ply"), Vm, Fm)
    write_ply(os.path.join(cfg["out"], "tunnel.ply"), Vtun, Ftun)

    # equivalent 2-plane telescope for the current megiddo_sim (planes = the
    # X/Y layer pairs), so the existing binary runs on this terrain as is
    zl = [par[f"zlayer{k}"] for k in range(int(par["number_of_layers"]))]
    hb = par["height_of_bar"]
    pair_c = [(zl[0] + zl[1] + hb) / 2, (zl[2] + zl[3] + hb) / 2]
    dc = cfg["detector"]
    kv = {
        "mesh": "terrain.tmesh",
        "origin_x": centre[0], "origin_y": centre[1], "origin_z": centre[2],
        "rock_material": cfg["rock_material"], "rock_density": rho,
        "world_half": world,
        "cavity_half": r_env + 0.05,     # air cube of the current megiddo_sim

        "n_planes": 2,
        "plane_size": (int(par["number_of_bars"]) + 1) * par["width_of_bar"] / 2 / 100.0,
        "plane_thickness": (zl[1] - zl[0] + hb) / 100.0,
        "plane_spacing": (pair_c[1] - pair_c[0]) / 100.0,
        "tel_zenith_deg": 0.0,
        "tel_azimuth_deg": dc["azimuth_y_deg"],
        "gen_radius": rgen, "gen_disk_radius": rdisk,
        "gen_theta_max_deg": tmax, "gen_emin_gev": emin, "gen_emax_gev": cfg["emax"],
        "gen_mu_plus_fraction": 0.555, "kill_secondaries": 1, "output": cfg["output"],
    }
    det = {
        "tunnel_mesh": "tunnel.tmesh",
        "det_bars_file": "detector_bars.csv",
        "det_azimuth_y_deg": dc["azimuth_y_deg"],
        "det_tilt_deg": float(dc.get("tilt_deg", 0.0)),
        "det_tilt_dir": int(dc.get("tilt_dir", 1)),
        "det_n_layers": int(par["number_of_layers"]),
        "det_n_bars": int(par["number_of_bars"]),
        "det_bar_width": par["width_of_bar"] / 100.0,
        "det_bar_height": par["height_of_bar"] / 100.0,
        "det_bar_length": par["length_of_bar"] / 100.0,
        "det_layer_dirs": "".join(["X", "Y", "X", "Y"][:int(par["number_of_layers"])]),
        "det_asic_to_layer": " ".join(str(v) for v in par["asic_to_layer"]),
        "det_envelope_half_x": half[0], "det_envelope_half_y": half[1],
        "det_envelope_half_z": half[2],
        "det_origin_offset_x": off[0], "det_origin_offset_y": off[1],
        "det_origin_offset_z": off[2],
    }
    for k in range(int(par["number_of_layers"])):
        det[f"det_layer_z_{k}"] = zl[k] / 100.0
    with open(os.path.join(cfg["out"], "terrain.cfg"), "w") as f:
        f.write("# generated by tools/geometry/build_geometry.py\n"
                f"# input {cfg['obj']}\n"
                "# frame: detector envelope centre at 0,0,0; X east, Y north, Z up [m]\n"
                f"# origin_* = that point in the {frame}\n")
        for k, v in kv.items():
            f.write(f"{k} = {v:.6g}\n" if isinstance(v, float) else f"{k} = {v}\n")
        f.write("\n# ---- real geometry (build_geometry.py) ----\n"
                "# tunnel.tmesh: closed air volume, place it inside the Terrain volume.\n"
                "# Detector: envelope box (half sizes below) at 0,0,0, rotated so its +Y\n"
                "# axis points to det_azimuth_y_deg (clockwise from north), then tilted\n"
                "# by det_tilt_deg about its X axis (normal +Z towards +Y for\n"
                "# det_tilt_dir = +1; 0 = untilted). Bars are\n"
                "# triangular prisms; det_origin_offset = detector-frame origin (bottom-left\n"
                "# of layer 0, as in parameters.data) relative to the envelope centre, in\n"
                "# the detector frame. Exact bar corners in the simulation frame are in\n"
                "# detector_bars.csv.\n")
        for k, v in det.items():
            f.write(f"{k} = {v:.6g}\n" if isinstance(v, float) else f"{k} = {v}\n")

    # ---- figures ------------------------------------------------------------
    log("figures")
    plots(cfg, rep, Z, x0, y0, cell, removed, Vt, occ, corg, h, centre, Rdet, half,
          th, ph, X, trunc, tmax, geo)
    rep()
    rep(f"Outputs in {cfg['out']}")
    rep.write(os.path.join(cfg["out"], "report.txt"))


def plots(cfg, rep, Z, x0, y0, cell, removed, Vt, occ, corg, h, centre, Rdet, half,
          th, ph, X, trunc, tmax, geo):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ny, nx = Z.shape
    ext = [x0 - cell / 2, x0 + (nx - .5) * cell, y0 - cell / 2, y0 + (ny - .5) * cell]
    proj = occ.any(axis=2)
    tex = [corg[0], corg[0] + occ.shape[0] * h, corg[1], corg[1] + occ.shape[1] * h]
    lab = ("E [m]", "N [m]") if geo["georef"] else ("x [m]", "y [m]")
    a = math.radians(cfg["detector"]["azimuth_y_deg"])

    # overview: whole hill, zoom on the tunnel, profile along the tunnel
    fig, ax = plt.subplots(1, 3, figsize=(24, 8.5))
    for k, A in enumerate(ax[:2]):
        A.imshow(Z, origin="lower", extent=ext, cmap="terrain")
        A.imshow(hillshade(Z, cell), origin="lower", extent=ext, cmap="gray", alpha=0.35)
        cs = A.contour(x0 + np.arange(nx) * cell, y0 + np.arange(ny) * cell, Z,
                       levels=np.arange(np.floor(Z.min()), Z.max(), 2 if k else 5),
                       colors="k", linewidths=0.3)
        A.clabel(cs, fontsize=6)
        A.contour(np.where(proj.T, 1, 0), levels=[0.5], extent=tex, colors="r",
                  linewidths=1.2)
        A.plot(*centre[:2], "m^", ms=10)
        A.set_xlabel(lab[0])
        A.set_ylabel(lab[1])
        A.set_aspect("equal")
    r = cfg["crop_half"]
    ax[0].add_patch(plt.Rectangle((centre[0] - r, centre[1] - r), 2 * r, 2 * r, fill=False,
                                  ec="m", ls="--"))
    ax[0].set_title("ground DEM, tunnel (red), detector (magenta), Geant4 crop (dashed)")
    m = 15
    ax[1].set_xlim(tex[0] - m, tex[1] + m)
    ax[1].set_ylim(tex[2] - m, tex[3] + m)
    L = 3.0
    ax[1].arrow(*centre[:2], L * math.sin(a), L * math.cos(a), color="m", width=0.2)
    ax[1].set_title(f"tunnel area, 2 m contours; arrow = detector +Y "
                    f"({cfg['detector']['azimuth_y_deg']:.0f} deg)")
    # profile along the tunnel's principal axis
    P = np.argwhere(occ) * h + corg
    c2 = P[:, :2].mean(0)
    w, v = np.linalg.eigh(np.cov((P[:, :2] - c2).T))
    d = v[:, -1]
    s = (P[:, :2] - c2) @ d
    ax[2].scatter(s, P[:, 2], s=0.2, c="r", label="tunnel cavity")
    ss = np.linspace(s.min() - 20, s.max() + 20, 400)
    gx, gy = c2[0] + ss * d[0], c2[1] + ss * d[1]
    ax[2].plot(ss, surf_tri(Z, x0, y0, cell, gx, gy), "k", label="ground (above axis)")
    ax[2].plot((centre[:2] - c2) @ d, centre[2], "m^", ms=10, label="detector")
    ax[2].set_aspect("equal")
    ax[2].set_xlabel(f"distance along the tunnel axis [m] (bearing "
                     f"{math.degrees(math.atan2(d[0], d[1])) % 360:.0f} deg)")
    ax[2].set_ylabel("height [m]")
    ax[2].legend()
    ax[2].set_title("profile")
    fig.tight_layout()
    fig.savefig(os.path.join(cfg["out"], "overview.png"), dpi=110)
    plt.close(fig)

    # tunnel: scan points vs cavity in slices
    fig, ax = plt.subplots(2, 3, figsize=(24, 13))
    ax = ax.ravel()
    ax[0].imshow(np.where(proj.T, 1.0, np.nan), origin="lower", extent=tex, cmap="Reds",
                 vmin=0, vmax=1.5)
    sub = Vt[::5]
    ax[0].scatter(sub[:, 0], sub[:, 1], s=0.05, c="k")
    ax[0].plot(*centre[:2], "m^", ms=8)
    ax[0].set_aspect("equal")
    ax[0].set_title("top view: cavity (red), scan points (black)")
    ax[0].set_xlabel(lab[0])
    ax[0].set_ylabel(lab[1])
    # 5 vertical cross-sections perpendicular to the tunnel axis
    for k, q in enumerate(np.linspace(0.08, 0.92, 5)):
        s0 = np.quantile(s, q)
        A = ax[k + 1]
        sel = np.abs((P[:, :2] - c2) @ d - s0) < h / 2
        perp = np.array([-d[1], d[0]])
        A.scatter((P[sel, :2] - c2) @ perp, P[sel, 2], s=6, c="r", marker="s")
        sv = np.abs((Vt[:, :2] - c2) @ d - s0) < 0.05
        A.scatter((Vt[sv, :2] - c2) @ perp, Vt[sv, 2], s=1, c="k")
        A.set_aspect("equal")
        A.set_title(f"cross-section at {s0:.1f} m along the axis")
    fig.tight_layout()
    fig.savefig(os.path.join(cfg["out"], "tunnel.png"), dpi=100)
    plt.close(fig)

    # path length / opacity map
    fig, A = plt.subplots(figsize=(13, 6))
    mm = np.where(trunc, np.nan, X)
    im = A.imshow(mm, origin="lower", aspect="auto", extent=[0, 360, 0, 90], cmap="viridis")
    A.axhline(tmax, color="r", lw=0.8)
    A.set_xlabel("azimuth from north [deg]" if geo["georef"] else "azimuth from +y [deg]")
    A.set_ylabel("zenith [deg]")
    A.set_title("opacity from the detector [m.w.e.], tunnel carved out; "
                "blank = ray leaves crop underground")
    fig.colorbar(im, ax=A)
    fig.tight_layout()
    fig.savefig(os.path.join(cfg["out"], "pathlength.png"), dpi=110)
    plt.close(fig)

    # DEM cleaning
    fig, A = plt.subplots(1, 2, figsize=(18, 8))
    A[0].imshow(hillshade(Z, cell), origin="lower", extent=ext, cmap="gray")
    A[0].imshow(np.where(removed, 1.0, np.nan), origin="lower", extent=ext, cmap="autumn",
                alpha=0.8)
    A[0].set_title("cells rejected by the ground filter (orange)")
    if geo["georef"] and os.path.exists(os.path.join(cfg["work"], "ref_points.npy")):
        ref = np.load(os.path.join(cfg["work"], "ref_points.npy"))
        Zr = grid_percentile(ref, x0, y0, cell, nx, ny, cfg["dem_percentile"])
        dz = Zr + geo.get("dz", 0.0) - Z
        im = A[1].imshow(dz, origin="lower", extent=ext, cmap="RdBu_r", vmin=-3, vmax=3)
        fig.colorbar(im, ax=A[1], label="m")
        A[1].set_title(f"2017 model - this DEM (median {np.nanmedian(dz):+.2f} m, "
                       f"MAD {np.nanmedian(np.abs(dz - np.nanmedian(dz))):.2f} m)")
    for B in A:
        B.set_aspect("equal")
    fig.tight_layout()
    fig.savefig(os.path.join(cfg["out"], "georef.png"), dpi=100)
    plt.close(fig)


if __name__ == "__main__":
    main()

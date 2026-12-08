#!/usr/bin/env python3
"""
lidar_obj_tool.py - process large textured OBJ/MTL lidar scans locally.

What it does:
  1. Parses the OBJ in chunks (numpy, no trimesh), handling multiple
     materials, v/vt/vn face formats, polygons (fan-triangulated) and
     negative indices.
  2. Writes a plain-text report: counts, extents, whether the bounding box
     was recentred by the exporter (georeference lost), surface area,
     edge-length resolution, normal statistics and an up-axis guess.
  3. Optional stair-tread analysis: area-weighted histogram of the heights
     of upward-facing triangles; regular peak spacing checks metric scale.
  4. Renders texture-coloured orthographic views (top/front/side) to PNG.
  5. Grids the scan into top- and bottom-surface height maps (ESRI ASCII
     .asc plus .npy), with hit counts.
  6. Writes a decimated, vertex-coloured binary PLY (vertex clustering)
     small enough to upload or open in CloudCompare/MeshLab.

Dependencies: numpy, pillow, matplotlib
    pip install numpy pillow matplotlib

Example:
    python lidar_obj_tool.py scan.obj -o out --up y --cell 0.05 \
        --voxel 0.03 --treads
"""

import argparse
import os
import sys
import time

import numpy as np

AXES = {"x": 0, "y": 1, "z": 2}


# --------------------------------------------------------------------------
# OBJ / MTL parsing
# --------------------------------------------------------------------------

def parse_mtl(path):
    """Return {material_name: texture_path or None}."""
    mats, cur = {}, None
    base = os.path.dirname(os.path.abspath(path))
    with open(path, "r", errors="replace") as f:
        for line in f:
            t = line.strip().split(None, 1)
            if not t:
                continue
            if t[0] == "newmtl":
                cur = t[1].strip()
                mats[cur] = None
            elif t[0] == "map_Kd" and cur is not None and len(t) > 1:
                # the last token is the file name (options may precede it)
                rel = t[1].strip().split()[-1]
                cands = [os.path.join(base, rel),
                         os.path.join(base, os.path.basename(rel)),
                         os.path.join(base, "textures", os.path.basename(rel))]
                mats[cur] = next((c for c in cands if os.path.exists(c)), None)
                if mats[cur] is None:
                    print(f"  warning: texture for {cur} not found ({rel})")
    return mats


class ObjReader:
    def __init__(self, chunk=2_000_000):
        self.chunk = chunk
        self.v, self.vt = [], []
        self.fv, self.ft, self.fm = [], [], []
        self.nv = self.nvt = 0
        self.mat_names = []
        self.mat_id = -1
        self.mtllib = None
        self._vbuf, self._vtbuf, self._fbuf = [], [], []

    # -- flush helpers -----------------------------------------------------
    def _flush_v(self):
        if not self._vbuf:
            return
        n = len(self._vbuf)
        a = np.array(" ".join(self._vbuf).split(), dtype=np.float64)
        per = a.size // n
        if per * n != a.size:          # mixed xyz / xyzrgb lines
            a = np.array([l.split()[:3] for l in self._vbuf], dtype=np.float64)
        else:
            a = a.reshape(n, per)[:, :3]
        self.v.append(a.astype(np.float64))
        self.nv += n
        self._vbuf = []

    def _flush_vt(self):
        if not self._vtbuf:
            return
        n = len(self._vtbuf)
        a = np.array(" ".join(self._vtbuf).split(), dtype=np.float32)
        per = a.size // n
        if per * n != a.size:
            a = np.array([l.split()[:2] for l in self._vtbuf], dtype=np.float32)
        else:
            a = a.reshape(n, per)[:, :2]
        self.vt.append(a)
        self.nvt += n
        self._vtbuf = []

    def _fix(self, idx, count):
        idx = idx.astype(np.int64)
        neg = idx < 0
        idx[neg] += count + 1          # negative = relative
        return idx - 1                 # 1-based -> 0-based

    def _flush_f(self):
        if not self._fbuf:
            return
        # vertices referenced by faces must be converted first
        self._flush_v()
        self._flush_vt()
        lines = self._fbuf
        self._fbuf = []
        first = lines[0].split()[0]
        has_vt = "/" in first and first.split("/")[1] != ""
        ncorner = len(lines[0].split())
        fast = all(len(l.split()) == ncorner for l in lines) if len(lines) < 50 \
            else None
        vv, tt = [], []
        if fast is None:
            # check uniformity cheaply via token count
            txt = " ".join(lines)
            fast = len(txt.split()) == ncorner * len(lines)
        if fast:
            txt = " ".join(lines).replace("//", "/0/").replace("/", " ")
            a = np.array(txt.split(), dtype=np.int64)
            per = a.size // (len(lines) * ncorner)
            a = a.reshape(len(lines), ncorner, per)
            pv = a[:, :, 0]
            pt = a[:, :, 1] if (has_vt and per >= 2) else None
            for k in range(1, ncorner - 1):     # fan triangulation
                vv.append(pv[:, [0, k, k + 1]])
                if pt is not None:
                    tt.append(pt[:, [0, k, k + 1]])
        else:
            for l in lines:
                c = [x.split("/") for x in l.split()]
                for k in range(1, len(c) - 1):
                    tri = [c[0], c[k], c[k + 1]]
                    vv.append(np.array([[int(x[0]) for x in tri]]))
                    if has_vt:
                        tt.append(np.array([[int(x[1]) for x in tri]]))
        V = self._fix(np.vstack(vv), self.nv)
        self.fv.append(V)
        if tt:
            self.ft.append(self._fix(np.vstack(tt), self.nvt))
        self.fm.append(np.full(len(V), self.mat_id, dtype=np.int16))

    # -- main loop ---------------------------------------------------------
    def read(self, path):
        t0 = time.time()
        with open(path, "r", errors="replace") as f:
            for n, line in enumerate(f):
                if line.startswith("v "):
                    self._vbuf.append(line[2:])
                    if len(self._vbuf) >= self.chunk:
                        self._flush_v()
                elif line.startswith("vt "):
                    self._vtbuf.append(line[3:])
                    if len(self._vtbuf) >= self.chunk:
                        self._flush_vt()
                elif line.startswith("f "):
                    self._fbuf.append(line[2:])
                    if len(self._fbuf) >= self.chunk:
                        self._flush_f()
                elif line.startswith("usemtl"):
                    self._flush_f()
                    name = line.split(None, 1)[1].strip()
                    if name not in self.mat_names:
                        self.mat_names.append(name)
                    self.mat_id = self.mat_names.index(name)
                elif line.startswith("mtllib"):
                    self.mtllib = line.split(None, 1)[1].strip()
                if n and n % 10_000_000 == 0:
                    print(f"  {n/1e6:.0f}M lines, {time.time()-t0:.0f}s")
        self._flush_f()
        self._flush_v()
        self._flush_vt()
        V = np.vstack(self.v)
        UV = np.vstack(self.vt) if self.vt else None
        F = np.vstack(self.fv)
        FT = np.vstack(self.ft) if (self.ft and
                                    sum(len(x) for x in self.ft) == len(F)) else None
        FM = np.concatenate(self.fm)
        print(f"  parsed in {time.time()-t0:.1f}s")
        return V, UV, F, FT, FM


# --------------------------------------------------------------------------
# Colours
# --------------------------------------------------------------------------

def face_colours(UV, FT, FM, mat_names, mats):
    """Colour per face, sampled from the texture at the mean corner UV."""
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    col = np.full((len(FM), 3), 0.6, dtype=np.float32)
    if UV is None or FT is None:
        return col
    for mid, name in enumerate(mat_names):
        tex = mats.get(name)
        sel = np.where(FM == mid)[0]
        if tex is None or sel.size == 0:
            continue
        im = np.asarray(Image.open(tex).convert("RGB"))
        h, w, _ = im.shape
        uv = UV[FT[sel]].mean(axis=1)
        px = np.clip((uv[:, 0] % 1.0) * (w - 1), 0, w - 1).astype(np.int64)
        py = np.clip((1.0 - uv[:, 1] % 1.0) * (h - 1), 0, h - 1).astype(np.int64)
        col[sel] = im[py, px] / 255.0
        del im
    return col


# --------------------------------------------------------------------------
# Analysis
# --------------------------------------------------------------------------

def geometry(V, F):
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    cr = np.cross(b - a, c - a)
    area2 = np.linalg.norm(cr, axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        n = cr / area2[:, None]
    n[~np.isfinite(n)] = 0
    centres = (a + b + c) / 3.0
    return centres, n, 0.5 * area2


def edge_stats(V, F, nmax=2_000_000, seed=0):
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(F), min(nmax, len(F)), replace=False)
    f = F[idx]
    e = np.concatenate([np.linalg.norm(V[f[:, i]] - V[f[:, (i + 1) % 3]], axis=1)
                        for i in range(3)])
    return np.percentile(e, [5, 50, 95])


def tread_peaks(centres, n, area, up, binw=0.01, min_frac=0.002):
    sel = n[:, up] > 0.95
    h = centres[sel, up]
    w = area[sel]
    if h.size == 0:
        return [], None
    edges = np.arange(h.min() - binw, h.max() + 2 * binw, binw)
    hist, e = np.histogram(h, bins=edges, weights=w)
    # light smoothing
    hist = np.convolve(hist, [0.25, 0.5, 0.25], mode="same")
    thr = min_frac * w.sum()
    peaks = [(e[i] + binw / 2, hist[i]) for i in range(1, len(hist) - 1)
             if hist[i] > hist[i - 1] and hist[i] >= hist[i + 1] and hist[i] > thr]
    lev = np.array([p[0] for p in peaks])
    spacing = np.median(np.diff(lev)) if len(lev) > 2 else None
    return peaks, spacing


def height_grid(P, up, cell):
    """Top (max) and bottom (min) height per cell over the two horizontal axes."""
    h0, h1 = [i for i in range(3) if i != up]
    x, y, z = P[:, h0], P[:, h1], P[:, up]
    x0, y0 = x.min(), y.min()
    nx = int(np.floor((x.max() - x0) / cell)) + 1
    ny = int(np.floor((y.max() - y0) / cell)) + 1
    ix = ((x - x0) / cell).astype(np.int64)
    iy = ((y - y0) / cell).astype(np.int64)
    cid = iy * nx + ix
    order = np.argsort(cid, kind="stable")
    cs, zs = cid[order], z[order]
    starts = np.r_[0, np.flatnonzero(np.diff(cs)) + 1]
    top = np.full(nx * ny, np.nan)
    bot = np.full(nx * ny, np.nan)
    cnt = np.zeros(nx * ny, dtype=np.int64)
    top[cs[starts]] = np.maximum.reduceat(zs, starts)
    bot[cs[starts]] = np.minimum.reduceat(zs, starts)
    cnt[cs[starts]] = np.diff(np.r_[starts, len(cs)])
    shape = (ny, nx)
    return top.reshape(shape), bot.reshape(shape), cnt.reshape(shape), (x0, y0)


def write_asc(path, grid, x0, y0, cell, nodata=-9999.0):
    g = np.where(np.isfinite(grid), grid, nodata)
    ny, nx = g.shape
    with open(path, "w") as f:
        f.write(f"ncols {nx}\nnrows {ny}\nxllcorner {x0:.6f}\n"
                f"yllcorner {y0:.6f}\ncellsize {cell:.6f}\n"
                f"NODATA_value {nodata}\n")
        np.savetxt(f, g[::-1], fmt="%.4f")   # ASCII grid rows run north->south


# --------------------------------------------------------------------------
# Decimation (vertex clustering) and PLY export
# --------------------------------------------------------------------------

def decimate(V, F, fcol, voxel):
    key = np.floor((V - V.min(axis=0)) / voxel).astype(np.int64)
    _, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.ravel()
    nc = inv.max() + 1
    cnt = np.bincount(inv, minlength=nc).astype(np.float64)
    NV = np.stack([np.bincount(inv, V[:, i], nc) for i in range(3)], 1) / cnt[:, None]
    NF = inv[F]
    ok = (NF[:, 0] != NF[:, 1]) & (NF[:, 1] != NF[:, 2]) & (NF[:, 0] != NF[:, 2])
    NF = NF[ok]
    # drop duplicate triangles
    s = np.sort(NF, axis=1)
    _, u = np.unique(s, axis=0, return_index=True)
    NF = NF[np.sort(u)]
    # vertex colours = mean of adjacent (original) face colours
    fc = np.repeat(fcol, 3, axis=0)
    vi = inv[F].ravel()
    vcnt = np.bincount(vi, minlength=nc).astype(np.float64)
    vcnt[vcnt == 0] = 1
    VC = np.stack([np.bincount(vi, fc[:, i], nc) for i in range(3)], 1) / vcnt[:, None]
    return NV, NF, VC


def write_ply(path, V, F, VC):
    vc = np.clip(VC * 255, 0, 255).astype(np.uint8)
    vdt = np.dtype([("x", "<f4"), ("y", "<f4"), ("z", "<f4"),
                    ("r", "u1"), ("g", "u1"), ("b", "u1")])
    va = np.empty(len(V), vdt)
    va["x"], va["y"], va["z"] = V[:, 0], V[:, 1], V[:, 2]
    va["r"], va["g"], va["b"] = vc[:, 0], vc[:, 1], vc[:, 2]
    fdt = np.dtype([("n", "u1"), ("i", "<i4", (3,))])
    fa = np.empty(len(F), fdt)
    fa["n"] = 3
    fa["i"] = F
    with open(path, "wb") as f:
        f.write((f"ply\nformat binary_little_endian 1.0\n"
                 f"element vertex {len(V)}\n"
                 "property float x\nproperty float y\nproperty float z\n"
                 "property uchar red\nproperty uchar green\nproperty uchar blue\n"
                 f"element face {len(F)}\n"
                 "property list uchar int vertex_indices\nend_header\n").encode())
        f.write(va.tobytes())
        f.write(fa.tobytes())


# --------------------------------------------------------------------------
# Plots
# --------------------------------------------------------------------------

def plot_views(centres, fcol, up, path, nmax=800_000, title=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    h0, h1 = [i for i in range(3) if i != up]
    names = "xyz"
    rng = np.random.default_rng(1)
    idx = rng.choice(len(centres), min(nmax, len(centres)), replace=False)
    P, C = centres[idx], fcol[idx]
    s = max(0.05, min(2.0, 3e5 / len(idx)))
    fig, ax = plt.subplots(1, 3, figsize=(20, 7))
    views = [(h0, h1, f"top ({names[h0]}-{names[h1]}), {names[up]} up", up),
             (h0, up, f"front ({names[h0]}-{names[up]})", h1),
             (h1, up, f"side ({names[h1]}-{names[up]})", h0)]
    for a, (i, j, t, depth) in zip(ax, views):
        o = np.argsort(P[:, depth])     # draw far -> near
        if depth != up:
            o = o[::-1]
        a.scatter(P[o, i], P[o, j], c=C[o], s=s, linewidths=0)
        a.set_aspect("equal")
        a.set_title(t)
        a.set_xlabel(f"{names[i]} [m]")
        a.set_ylabel(f"{names[j]} [m]")
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def plot_grid(top, bot, x0, y0, cell, path, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ny, nx = top.shape
    ext = [x0, x0 + nx * cell, y0, y0 + ny * cell]
    fig, ax = plt.subplots(1, 3, figsize=(20, 7))
    for a, g, t in zip(ax, [top, bot, top - bot],
                       ["top surface", "bottom surface", "top - bottom"]):
        im = a.imshow(g, origin="lower", extent=ext, cmap="viridis")
        a.set_title(t)
        fig.colorbar(im, ax=a, label="m")
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def plot_treads(centres, n, area, up, peaks, path, binw=0.01):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sel = n[:, up] > 0.95
    fig, a = plt.subplots(figsize=(10, 4))
    a.hist(centres[sel, up], bins=np.arange(centres[sel, up].min(),
                                             centres[sel, up].max() + binw, binw),
           weights=area[sel], color="0.4")
    for p, _ in peaks:
        a.axvline(p, color="r", lw=0.6)
    a.set_xlabel("height [m]")
    a.set_ylabel("upward-facing area per bin [m²]")
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


# --------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("obj", help="input .obj (the .mtl and textures next to it)")
    ap.add_argument("-o", "--out", default="lidar_out", help="output directory")
    ap.add_argument("--up", choices="xyz", default="y",
                    help="vertical axis of the scan (phone/ARKit exports: y)")
    ap.add_argument("--cell", type=float, default=0.05,
                    help="height-grid cell size [m], 0 to skip")
    ap.add_argument("--voxel", type=float, default=0.03,
                    help="decimation voxel size [m], 0 to skip")
    ap.add_argument("--treads", action="store_true",
                    help="stair-tread height analysis (scale check)")
    ap.add_argument("--no-texture", action="store_true",
                    help="skip texture sampling (faster, grey colours)")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    stem = os.path.splitext(os.path.basename(args.obj))[0]
    up = AXES[args.up]
    rep = []

    def say(s=""):
        print(s)
        rep.append(s)

    print(f"Reading {args.obj} ({os.path.getsize(args.obj)/1e6:.1f} MB)")
    rd = ObjReader()
    V, UV, F, FT, FM = rd.read(args.obj)

    mats = {}
    if rd.mtllib:
        mp = os.path.join(os.path.dirname(os.path.abspath(args.obj)), rd.mtllib)
        if os.path.exists(mp):
            mats = parse_mtl(mp)
        else:
            print(f"  warning: {rd.mtllib} not found")

    say(f"Lidar data: {os.path.basename(args.obj)}")
    say("=" * 60)
    say(f"vertices            {len(V):,}")
    say(f"texture coords      {0 if UV is None else len(UV):,}")
    say(f"triangles           {len(F):,}")
    for mid, name in enumerate(rd.mat_names):
        tex = mats.get(name)
        say(f"  material {name}: {np.sum(FM == mid):,} triangles, texture "
            f"{os.path.basename(tex) if tex else 'none/missing'}")
    used = np.zeros(len(V), bool)
    used[F.ravel()] = True
    if (~used).any():
        say(f"unreferenced verts  {(~used).sum():,}")

    lo, hi = V.min(0), V.max(0)
    ext = hi - lo
    say()
    say("Extent [m, assuming metre units]")
    for i, a in enumerate("xyz"):
        say(f"  {a}: {lo[i]:10.3f} .. {hi[i]:10.3f}   span {ext[i]:8.3f}")
    mid = 0.5 * (lo + hi)
    if np.all(np.abs(mid) < 1e-3 * max(ext.max(), 1)):
        say("  bounding box is centred on the origin: the exporter recentred "
            "the model, so absolute/georeferenced coordinates are lost.")
    elif np.abs(lo).max() > 1e4:
        say("  large coordinate values: model is probably in a projected "
            "(georeferenced) frame.")

    centres, n, area = geometry(V, F)
    say()
    say(f"surface area        {area.sum():.2f} m²")
    p5, p50, p95 = edge_stats(V, F)
    say(f"edge length         p5 {p5*100:.1f} cm, median {p50*100:.1f} cm, "
        f"p95 {p95*100:.1f} cm  (effective resolution ~ median)")
    degenerate = np.sum(area < 1e-12)
    if degenerate:
        say(f"degenerate faces    {degenerate:,}")

    say()
    say("Area fraction with normal within ~18 deg of each axis")
    tot = area.sum()
    fr = {}
    for i, a in enumerate("xyz"):
        fp = area[n[:, i] > 0.95].sum() / tot
        fm = area[n[:, i] < -0.95].sum() / tot
        fr[i] = (fp, fm)
        say(f"  +{a}: {fp:5.3f}   -{a}: {fm:5.3f}")
    # floors (up-facing) usually dominate over ceilings -> largest asymmetry
    guess = max(range(3), key=lambda i: fr[i][0] - fr[i][1])
    say(f"  up-axis guess (floor/ceiling asymmetry): +{'xyz'[guess]}"
        f"   (using --up {args.up})")

    if args.treads:
        peaks, spacing = tread_peaks(centres, n, area, up)
        say()
        say("Stair-tread analysis (upward-facing surfaces)")
        say(f"  {len(peaks)} height levels found")
        if spacing is not None:
            say(f"  median level spacing {spacing*100:.1f} cm  (typical riser "
                f"15-22 cm; a very different value suggests wrong units/scale)")
        say("  levels [m]: " + ", ".join(f"{p:.2f}" for p, _ in peaks))
        plot_treads(centres, n, area, up, peaks,
                    os.path.join(args.out, f"{stem}_treads.png"))

    print("Sampling texture colours...")
    if args.no_texture:
        fcol = np.full((len(F), 3), 0.6, np.float32)
    else:
        fcol = face_colours(UV, FT, FM, rd.mat_names, mats)

    print("Rendering views...")
    plot_views(centres, fcol, up, os.path.join(args.out, f"{stem}_views.png"),
               title=f"Lidar data - {stem}")

    if args.cell > 0:
        print("Gridding...")
        pts = np.vstack([V[used], centres])
        top, bot, cnt, (x0, y0) = height_grid(pts, up, args.cell)
        write_asc(os.path.join(args.out, f"{stem}_top.asc"), top, x0, y0, args.cell)
        write_asc(os.path.join(args.out, f"{stem}_bottom.asc"), bot, x0, y0, args.cell)
        np.savez_compressed(os.path.join(args.out, f"{stem}_grid.npz"),
                            top=top, bottom=bot, count=cnt, x0=x0, y0=y0,
                            cell=args.cell, up=up)
        plot_grid(top, bot, x0, y0, args.cell,
                  os.path.join(args.out, f"{stem}_grid.png"),
                  f"Lidar data - {stem} - {args.cell*100:.0f} cm cells")
        say()
        say(f"Height grid         {top.shape[1]} x {top.shape[0]} cells of "
            f"{args.cell*100:.1f} cm, {np.isfinite(top).mean()*100:.1f}% filled")
        if args.cell < p50:
            say("  note: cell smaller than the mesh edge length, expect gaps")

    if args.voxel > 0:
        print("Decimating...")
        NV, NF, VC = decimate(V, F, fcol, args.voxel)
        ply = os.path.join(args.out, f"{stem}_decimated_{args.voxel*100:.0f}cm.ply")
        write_ply(ply, NV, NF, VC)
        say()
        say(f"Decimated mesh      {len(NV):,} vertices, {len(NF):,} triangles "
            f"({args.voxel*100:.1f} cm voxels) -> {os.path.basename(ply)} "
            f"({os.path.getsize(ply)/1e6:.1f} MB)")

    with open(os.path.join(args.out, f"{stem}_report.txt"), "w") as f:
        f.write("\n".join(rep) + "\n")
    print(f"\nDone. Outputs in {os.path.abspath(args.out)}")


if __name__ == "__main__":
    sys.exit(main())
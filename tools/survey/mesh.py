#!/usr/bin/env python3
"""TMESH mesh reader and exact triangle ray tracer.

The Geant4 geometry is two closed ``G4TessellatedSolid`` meshes
(``terrain.tmesh`` = rock hill, ``tunnel.tmesh`` = air volume inside it),
so the rock along a ray is ``inside(terrain) and not inside(tunnel)``.
Every length here is an exact triangle intersection, not a voxel march:
crossings are found with a median-split BVH (Moller-Trumbore, vectorised
over rays), sorted, and the intervals inside the mesh follow from the
entry parity.

The parity formulas used by :func:`Mesh.inside_length` are

* ``n`` even: ``L = sum(t_even) - sum(t_odd)``
* ``n`` odd : ``L = sum(t_even) - sum(t_odd) + tmax``  (last interval open)

for a ray that starts inside the solid, and the mirror image when it
starts outside.

Frame: simulation frame [m], X east, Y north, Z up, detector envelope
centre at the origin (configs/geometry/*.cfg).
"""

from __future__ import annotations

import struct

import numpy as np

__all__ = ["read_tmesh", "Mesh", "read_cfg", "resolve_path"]


# ------------------------------------------------------------------ files

def read_tmesh(path):
    """(V, F) of a TMESH01 file: vertices (n, 3) float64, faces (m, 3) int32."""
    with open(path, "rb") as f:
        magic = f.read(8)
        if not magic.startswith(b"TMESH01"):
            raise ValueError(f"{path}: not a TMESH01 file")
        nv, nt = struct.unpack("<QQ", f.read(16))
        v = np.frombuffer(f.read(8 * 3 * nv), dtype="<f8").reshape(nv, 3)
        t = np.frombuffer(f.read(4 * 3 * nt), dtype="<i4").reshape(nt, 3)
    return np.ascontiguousarray(v), np.ascontiguousarray(t)


def read_cfg(path):
    """Flat ``key = value`` reader for configs/geometry/*.cfg."""
    out = {}
    with open(path) as f:
        for line in f:
            line = line.split("#", 1)[0]
            if "=" not in line:
                continue
            k, v = line.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def resolve_path(cfg, key, cfg_path):
    """Config value -> path: relative to the cfg file, or absolute."""
    import os
    p = cfg[key]
    if os.path.isabs(p):
        return p
    return os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(cfg_path)), p))


# ------------------------------------------------------------------ mesh

class Mesh:
    """Closed triangle mesh with a median-split BVH for exact ray casting."""

    def __init__(self, vertices, faces, leaf_size=8, max_depth=32):
        self.v = np.ascontiguousarray(vertices, dtype=np.float64)
        self.f = np.ascontiguousarray(faces, dtype=np.int64)
        self.tri = self.v[self.f]                     # (nt, 3, 3)
        self.a = self.tri[:, 0]
        self.e1 = self.tri[:, 1] - self.tri[:, 0]
        self.e2 = self.tri[:, 2] - self.tri[:, 0]
        self._build(leaf_size, max_depth)

    # -- BVH ------------------------------------------------------------
    def _build(self, leaf_size, max_depth):
        cen = self.tri.mean(axis=1)
        nmin = self.tri.min(axis=1)                   # (nt, 3)
        nmax = self.tri.max(axis=1)
        idx = np.arange(len(cen))
        self._leaves = []

        bounds_lo, bounds_hi, left, right, start, count = [], [], [], [], [], []
        # iterative construction: a work list of (node id, index array, depth)
        left.append(-1)
        right.append(-1)
        start.append(0)
        count.append(0)
        bounds_lo.append(nmin.min(axis=0))
        bounds_hi.append(nmax.max(axis=0))
        work = [(0, idx, 0)]
        while work:
            nid, sub, depth = work.pop()
            lo = nmin[sub].min(axis=0)
            hi = nmax[sub].max(axis=0)
            bounds_lo[nid] = lo
            bounds_hi[nid] = hi
            if len(sub) <= leaf_size or depth >= max_depth:
                # contiguous leaf: reorder triangles later via `order`
                start[nid] = len(self._leaves)
                count[nid] = len(sub)
                self._leaves.append(sub)
                continue
            axis = int(np.argmax(hi - lo))
            order = np.argsort(cen[sub, axis], kind="stable")
            half = len(sub) // 2
            li = sub[order[:half]]
            ri = sub[order[half:]]
            l_id = len(bounds_lo)
            for _ in range(2):
                bounds_lo.append(np.zeros(3))
                bounds_hi.append(np.zeros(3))
                left.append(-1)
                right.append(-1)
                start.append(0)
                count.append(0)
            left[nid] = l_id
            right[nid] = l_id + 1
            work.append((l_id + 1, ri, depth + 1))
            work.append((l_id, li, depth + 1))

        self.nmin = np.asarray(bounds_lo, dtype=np.float64)
        self.nmax = np.asarray(bounds_hi, dtype=np.float64)
        self.left = np.asarray(left, dtype=np.int64)
        self.right = np.asarray(right, dtype=np.int64)
        self.start = np.asarray(start, dtype=np.int64)
        self.count = np.asarray(count, dtype=np.int64)
        # flattened leaf triangle list (order within a leaf is irrelevant)
        self.leaf_tris = np.concatenate(self._leaves) if self._leaves else \
            np.zeros(0, dtype=np.int64)
        # leaf `start` must be the offset in the flattened list, not the leaf id
        leaf = self.count > 0
        sizes = self.count[leaf]
        offs = np.concatenate(([0], np.cumsum(sizes)[:-1]))
        self.start[leaf] = offs
        self._leaves = None

    # -- casting --------------------------------------------------------
    def ray_crossings(self, origins, dirs, tmax, chunk=2048):
        """Sorted crossing distances t in (0, tmax] for every ray.

        Returns ``(ray, t)``: a flat pair of arrays, sorted by ray then t.
        """
        origins = np.atleast_2d(np.asarray(origins, dtype=np.float64))
        dirs = np.atleast_2d(np.asarray(dirs, dtype=np.float64))
        if origins.shape != dirs.shape:
            raise ValueError("origins and dirs must have the same shape")
        n = len(origins)
        tmax = np.broadcast_to(np.asarray(tmax, dtype=np.float64), (n,)).copy()
        out_r, out_t = [], []
        for s in range(0, n, chunk):
            sl = slice(s, min(n, s + chunk))
            r, t = self._cast_chunk(origins[sl], dirs[sl], tmax[sl])
            out_r.append(r + s)
            out_t.append(t)
        if not out_r:
            return np.zeros(0, np.int64), np.zeros(0)
        r = np.concatenate(out_r)
        t = np.concatenate(out_t)
        order = np.lexsort((t, r))
        return r[order], t[order]

    def _cast_chunk(self, o, u, tmax):
        rid = np.arange(len(o), dtype=np.int64)
        nid = np.zeros(len(o), dtype=np.int64)
        hit_ray, hit_lo, hit_cnt = [], [], []
        with np.errstate(divide="ignore", invalid="ignore"):
            uinv = np.where(u == 0.0, 1e300, 1.0 / np.where(u == 0.0, 1e-300, u))
        while len(rid):
            mn = self.nmin[nid]
            mx = self.nmax[nid]
            t1 = (mn - o[rid]) * uinv[rid]
            t2 = (mx - o[rid]) * uinv[rid]
            tlo = np.minimum(t1, t2).max(axis=1)
            thi = np.maximum(t1, t2).min(axis=1)
            ok = (tlo <= thi) & (thi > 0.0) & (tlo < tmax[rid])
            rid, nid = rid[ok], nid[ok]
            if not len(rid):
                break
            leaf = self.count[nid] > 0
            if leaf.any():
                hit_ray.append(rid[leaf])
                hit_lo.append(self.start[nid[leaf]])
                hit_cnt.append(self.count[nid[leaf]])
            inner = ~leaf
            if inner.any():
                rid = rid[inner]
                nid = nid[inner]
                rid2 = np.repeat(rid, 2)
                nid2 = np.empty(2 * len(nid), dtype=np.int64)
                nid2[0::2] = self.left[nid]
                nid2[1::2] = self.right[nid]
                keep = nid2 >= 0
                rid, nid = rid2[keep], nid2[keep]
            else:
                rid = nid = np.zeros(0, dtype=np.int64)
        if not hit_ray:
            return np.zeros(0, np.int64), np.zeros(0)
        ray = np.concatenate(hit_ray)
        lo = np.concatenate(hit_lo)
        cnt = np.concatenate(hit_cnt)
        rep = np.repeat(np.arange(len(ray)), cnt)
        local = np.repeat(lo, cnt) + (np.arange(len(rep)) -
                                      np.repeat(np.cumsum(cnt) - cnt, cnt))
        tri = self.leaf_tris[local]
        ray = ray[rep]
        t, ok = self._moller(ray, o, u, tri)
        return ray[ok], t[ok]

    def _moller(self, ray, o, u, tri):
        a = self.a[tri]
        e1 = self.e1[tri]
        e2 = self.e2[tri]
        p = np.cross(u[ray], e2)
        det = np.einsum("ij,ij->i", e1, p)
        good = np.abs(det) > 1e-14
        inv = np.where(good, 1.0 / np.where(good, det, 1.0), 0.0)
        s = o[ray] - a
        uu = np.einsum("ij,ij->i", s, p) * inv
        q = np.cross(s, e1)
        vv = np.einsum("ij,ij->i", u[ray], q) * inv
        t = np.einsum("ij,ij->i", e2, q) * inv
        ok = good & (uu >= -1e-9) & (vv >= -1e-9) & (uu + vv <= 1.0 + 1e-9) & (t > 1e-9)
        return t, ok

    def inside_length(self, origins, dirs, tmax, starts_inside=True, chunk=2048,
                      return_counts=False):
        """Length of the ray inside the mesh, exact triangle intersections.
        With ``return_counts=True`` also returns the number of crossings."""
        origins = np.atleast_2d(np.asarray(origins, dtype=np.float64))
        n = len(origins)
        tmaxa = np.broadcast_to(np.asarray(tmax, dtype=np.float64), (n,))
        r, t = self.ray_crossings(origins, dirs, tmaxa, chunk=chunk)
        # Degenerate hits: a ray through a shared edge/vertex hits both
        # triangles at the same distance.  Merge duplicates (< 1 um apart)
        # so the entry parity stays correct.
        if len(r) > 1:
            dup = (r[1:] == r[:-1]) & (t[1:] - t[:-1] < 1e-6)
            r, t = r[np.concatenate(([True], ~dup))], t[np.concatenate(([True], ~dup))]
        # index of each hit within its ray
        cnt = np.bincount(r, minlength=n)
        first = np.concatenate(([0], np.cumsum(cnt)[:-1]))
        pos = np.arange(len(r)) - first[r]                 # 0-based within ray
        even = pos % 2 == 0
        # crossings: even index = leave the solid, odd index = enter it
        D = np.zeros(n)
        np.add.at(D, r[even], t[even])
        np.add.at(D, r[~even], -t[~even])
        total = D if starts_inside else -D
        # an unmatched crossing leaves the far end in the "open" interval:
        # rays starting inside end inside when there are an even number of
        # crossings; rays starting outside when there are an odd number.
        ends_inside = (cnt % 2) == (0 if starts_inside else 1)
        total = total + np.where(ends_inside, tmaxa, 0.0)
        # rays with no crossing: entirely inside or entirely outside
        total = np.where(cnt == 0, tmaxa if starts_inside else 0.0, total)
        total = np.maximum(total, 0.0)
        return (total, cnt) if return_counts else total

    def first_hit(self, origins, dirs, tmax, chunk=2048):
        """Smallest crossing distance per ray (inf where there is none)."""
        origins = np.atleast_2d(np.asarray(origins, dtype=np.float64))
        n = len(origins)
        tmaxa = np.broadcast_to(np.asarray(tmax, dtype=np.float64), (n,))
        r, t = self.ray_crossings(origins, dirs, tmaxa, chunk=chunk)
        out = np.full(n, np.inf)
        if len(r):
            # first occurrence of each ray in the (ray, t)-sorted list
            _, idx = np.unique(r, return_index=True)
            out[r[idx]] = t[idx]
        return out

    # -- convenience ----------------------------------------------------
    def surface_z(self, x, y, z_top=400.0):
        """Topmost crossing of the vertical line (x, y), cast downward."""
        x = np.atleast_1d(np.asarray(x, dtype=np.float64))
        n = len(x)
        o = np.column_stack([x, np.atleast_1d(np.asarray(y, dtype=np.float64)),
                             np.full(n, z_top)])
        u = np.tile([0.0, 0.0, -1.0], (n, 1))
        t = self.first_hit(o, u, 2.0 * z_top)
        return z_top - t

    def vertical_intervals(self, x, y, z_top=400.0):
        """Sorted crossings of the downward vertical line; ``inside`` from the
        parity of ``sum(t_even) - sum(t_odd)`` gives the intervals."""
        x = np.atleast_1d(np.asarray(x, dtype=np.float64))
        y = np.atleast_1d(np.asarray(y, dtype=np.float64))
        n = len(x)
        o = np.column_stack([x, y, np.full(n, z_top)])
        u = np.tile([0.0, 0.0, -1.0], (n, 1))
        r, t = self.ray_crossings(o, u, 2.0 * z_top)
        z = z_top - t
        cnt = np.bincount(r, minlength=n)
        first = np.concatenate(([0], np.cumsum(cnt)[:-1]))
        pos = np.arange(len(r)) - first[r]
        return r, pos, z, cnt

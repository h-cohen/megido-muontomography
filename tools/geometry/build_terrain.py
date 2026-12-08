#!/usr/bin/env python3
"""
build_terrain.py - turn a lidar elevation model into Geant4 input.

Reads a height grid (or point cloud), crops a square around the detector,
resamples it, and writes:

  <out>/terrain.tmesh      closed, outward-oriented triangle mesh (binary)
                           = top surface + vertical side walls + flat base,
                           in a frame with the telescope centre at (0,0,0),
                           X east, Y north, Z up, metres.
  <out>/terrain.cfg        geometry / material / generator settings read by
                           the Geant4 application (plain key = value text).
  <out>/pathlength.npz     straight-line rock length and opacity from the
                           telescope centre on a 1 deg x 1 deg (theta, phi) grid
  <out>/pathlength.png     the same as a map
  <out>/overview.png       hillshade of the cropped terrain with the detector

Supported inputs:
  .asc               ESRI ASCII grid (e.g. *_top.asc from lidar_obj_tool.py)
  .npz               *_grid.npz from lidar_obj_tool.py (uses the 'top' grid)
  .tif / .tiff       GeoTIFF (needs rasterio)
  .las / .laz        lidar point cloud (needs laspy; ground class 2 if present)
  .xyz .txt .csv     x y z columns (gridded here)

Conventions: azimuth is measured clockwise from north (+Y) towards east
(+X); zenith from vertical. The telescope axis points to the sky.

Requires numpy, scipy, matplotlib.

Example:
  python tools/geometry/build_terrain.py megiddo_dem.asc -o g4in --det 192350 221630 \
      --depth 25 --half 400 --cell 1.0 --zenith 30 --azimuth 135
"""

import argparse
import os
import struct
import sys

import numpy as np

# ---------------------------------------------------------------------------
# Input
# ---------------------------------------------------------------------------


def read_asc(path):
    hdr = {}
    with open(path) as f:
        for _ in range(6):
            pos = f.tell()
            line = f.readline()
            k, v = line.split()[:2]
            if k.lower() not in ("ncols", "nrows", "xllcorner", "yllcorner",
                                 "xllcenter", "yllcenter", "cellsize",
                                 "nodata_value"):
                f.seek(pos)
                break
            hdr[k.lower()] = float(v)
        z = np.loadtxt(f)
    nd = hdr.get("nodata_value", -9999.0)
    z = np.where(z == nd, np.nan, z)[::-1]          # rows south -> north
    c = hdr["cellsize"]
    if "xllcorner" in hdr:
        x0, y0 = hdr["xllcorner"] + c / 2, hdr["yllcorner"] + c / 2
    else:
        x0, y0 = hdr["xllcenter"], hdr["yllcenter"]
    return z, x0, y0, c                              # x0,y0 = first cell centre


def read_npz(path):
    d = np.load(path)
    z, c = d["top"].astype(float), float(d["cell"])
    x0, y0 = float(d["x0"]) + c / 2, float(d["y0"]) + c / 2
    if int(d["up"]) == 1:
        # lidar_obj_tool with --up y grids (x, z); (x, z, y) is left-handed,
        # so north = -z: flip the rows to keep a right-handed X, Y, Z frame.
        ny = z.shape[0]
        z = z[::-1]
        y0 = -(y0 + (ny - 1) * c)
        print("  npz from a y-up scan: using X = x, Y = -z, Z = y "
              "(local scan frame, not geographic)")
    return z, x0, y0, c


def read_tif(path):
    try:
        import rasterio
    except ImportError:
        sys.exit("GeoTIFF input needs rasterio (pip install rasterio), or "
                 "convert first: gdal_translate -of AAIGrid in.tif out.asc")
    with rasterio.open(path) as r:
        z = r.read(1).astype(float)
        if r.nodata is not None:
            z[z == r.nodata] = np.nan
        t = r.transform
        if abs(t.a + t.e) > 1e-9 * abs(t.a) or t.b or t.d:
            sys.exit("only north-up GeoTIFFs with square pixels are supported")
        c = t.a
        x0 = t.c + c / 2
        ytop = t.f - c / 2
        z = z[::-1]
        y0 = ytop - (z.shape[0] - 1) * c
    return z, x0, y0, c


def grid_points(x, y, z, cell):
    x0, y0 = x.min(), y.min()
    ix = np.floor((x - x0) / cell).astype(np.int64)
    iy = np.floor((y - y0) / cell).astype(np.int64)
    nx, ny = ix.max() + 1, iy.max() + 1
    cid = iy * nx + ix
    s = np.bincount(cid, z, nx * ny)
    n = np.bincount(cid, minlength=nx * ny)
    g = np.full(nx * ny, np.nan)
    g[n > 0] = s[n > 0] / n[n > 0]
    return g.reshape(ny, nx), x0 + cell / 2, y0 + cell / 2, cell


def read_points(path, cell):
    if cell is None:
        sys.exit("point-cloud input needs --cell")
    ext = os.path.splitext(path)[1].lower()
    if ext in (".las", ".laz"):
        try:
            import laspy
        except ImportError:
            sys.exit("LAS/LAZ input needs laspy (pip install 'laspy[lazrs]')")
        las = laspy.read(path)
        x, y, z = np.asarray(las.x), np.asarray(las.y), np.asarray(las.z)
        cls = np.asarray(las.classification)
        if (cls == 2).sum() > 0.05 * len(cls):
            m = cls == 2
            print(f"  using {m.sum():,} ground-classified points of {len(cls):,}")
            x, y, z = x[m], y[m], z[m]
    else:
        a = np.loadtxt(path, delimiter="," if ext == ".csv" else None,
                       usecols=(0, 1, 2), comments="#")
        x, y, z = a.T
    return grid_points(x, y, z, cell)


def load(path, cell):
    ext = os.path.splitext(path)[1].lower()
    if ext == ".asc":
        return read_asc(path)
    if ext == ".npz":
        return read_npz(path)
    if ext in (".tif", ".tiff"):
        return read_tif(path)
    return read_points(path, cell)


# ---------------------------------------------------------------------------
# Grid handling
# ---------------------------------------------------------------------------


def fill_nan(z):
    m = ~np.isfinite(z)
    if not m.any():
        return z, 0
    from scipy.ndimage import distance_transform_edt
    idx = distance_transform_edt(m, return_distances=False, return_indices=True)
    return z[tuple(idx)], int(m.sum())


def bilinear(z, x0, y0, c, x, y):
    """Bilinear interpolation of grid z (first centre x0,y0, spacing c)."""
    ny, nx = z.shape
    fx = np.clip((x - x0) / c, 0, nx - 1.000001)
    fy = np.clip((y - y0) / c, 0, ny - 1.000001)
    i, j = fx.astype(np.int64), fy.astype(np.int64)
    tx, ty = fx - i, fy - j
    return ((1 - tx) * (1 - ty) * z[j, i] + tx * (1 - ty) * z[j, i + 1]
            + (1 - tx) * ty * z[j + 1, i] + tx * ty * z[j + 1, i + 1])


# ---------------------------------------------------------------------------
# Closed mesh
# ---------------------------------------------------------------------------


def build_mesh(Z, xs, ys, zbase):
    """Top surface + side walls + base, outward normals (CCW from outside)."""
    ny, nx = Z.shape
    X, Y = np.meshgrid(xs, ys)
    top = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])
    vid = np.arange(nx * ny).reshape(ny, nx)

    a, b = vid[:-1, :-1].ravel(), vid[:-1, 1:].ravel()
    c, d = vid[1:, :-1].ravel(), vid[1:, 1:].ravel()
    tris = [np.column_stack([a, b, d]), np.column_stack([a, d, c])]  # +z

    # boundary loop, counter-clockwise seen from above
    ring = np.concatenate([vid[0, :], vid[1:, -1], vid[-1, -2::-1],
                           vid[-2:0:-1, 0]])
    nb = len(ring)
    bot = top[ring].copy()
    bot[:, 2] = zbase
    b0 = len(top)
    bid = b0 + np.arange(nb)
    centre = np.array([[xs.mean(), ys.mean(), zbase]])
    cid = b0 + nb
    nxt = np.roll(np.arange(nb), -1)
    # walls: outward = to the right of the CCW loop direction
    tris.append(np.column_stack([ring, bid, bid[nxt]]))
    tris.append(np.column_stack([ring, bid[nxt], ring[nxt]]))
    # base, normal -z: clockwise seen from above
    tris.append(np.column_stack([np.full(nb, cid), bid[nxt], bid]))
    V = np.vstack([top, bot, centre])
    F = np.vstack(tris).astype(np.int32)
    return V, F


def check_mesh(V, F):
    e = np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]).astype(np.int64)
    n = int(F.max()) + 1
    key = e[:, 0] * n + e[:, 1]
    rkey = e[:, 1] * n + e[:, 0]
    if len(np.unique(key)) != len(key):
        return False, "duplicate directed edge (inconsistent orientation)"
    if not np.isin(rkey, key).all():
        return False, "open edge (mesh not closed)"
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    vol = np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0
    if vol <= 0:
        return False, f"negative volume {vol:.3g} (normals inward)"
    area = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)
    if (area < 1e-9).any():
        return False, f"{(area < 1e-9).sum()} degenerate facets"
    return True, vol


def write_tmesh(path, V, F):
    with open(path, "wb") as f:
        f.write(b"TMESH01\0")
        f.write(struct.pack("<QQ", len(V), len(F)))
        f.write(np.ascontiguousarray(V, "<f8").tobytes())
        f.write(np.ascontiguousarray(F, "<i4").tobytes())


# ---------------------------------------------------------------------------
# Rock path length from the telescope
# ---------------------------------------------------------------------------


def path_map(Z, xs, ys, dtheta=1.0, dphi=1.0, step=None):
    """Straight-line length below the surface from (0,0,0) towards the sky.

    Returns theta, phi (deg, bin centres), L [m], truncated (bool: the ray
    leaves the crop while still under the surface, so L is a lower bound).
    """
    c = xs[1] - xs[0]
    step = step or c / 2
    x0, y0 = xs[0], ys[0]
    half = min(-xs[0], xs[-1], -ys[0], ys[-1])
    zmax = Z.max()
    th = np.arange(dtheta / 2, 90, dtheta)
    ph = np.arange(dphi / 2, 360, dphi)
    L = np.zeros((len(th), len(ph)))
    trunc = np.zeros_like(L, bool)
    pr = np.radians(ph)
    for i, t in enumerate(np.radians(th)):
        st, ct = np.sin(t), np.cos(t)
        u = np.column_stack([st * np.sin(pr), st * np.cos(pr),
                             np.full_like(pr, ct)])
        # distance to leave the square horizontally, or rise above zmax
        with np.errstate(divide="ignore"):
            sx = np.where(np.abs(u[:, 0]) > 1e-12, half / np.abs(u[:, 0]), np.inf)
            sy = np.where(np.abs(u[:, 1]) > 1e-12, half / np.abs(u[:, 1]), np.inf)
        s_side = np.minimum(sx, sy)
        s_top = zmax / ct
        smax = np.minimum(s_side, s_top)
        n = int(np.ceil(smax.max() / step)) + 1
        s = (np.arange(n) + 0.5) * step
        P = s[None, :, None] * u[:, None, :]
        valid = s[None, :] < smax[:, None]
        surf = bilinear(Z, x0, y0, c, P[..., 0], P[..., 1])
        under = (P[..., 2] < surf) & valid
        L[i] = under.sum(1) * step
        # last valid sample still underground and exit was through a side
        last = np.clip((smax / step).astype(int) - 1, 0, n - 1)
        trunc[i] = (s_side < s_top) & under[np.arange(len(pr)), last]
    return th, ph, L, trunc


def e_threshold(X_mwe):
    """Approximate muon energy [GeV] whose mean range is X (standard rock)."""
    a, b = 0.217, 4.0e-4            # GeV/mwe, 1/mwe
    return a / b * np.expm1(b * X_mwe)


# ---------------------------------------------------------------------------


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dem", help="elevation input (see list above)")
    ap.add_argument("-o", "--out", default="g4in")
    ap.add_argument("--det", nargs=2, type=float, required=True, metavar=("X", "Y"),
                    help="telescope centre, horizontal, in the DEM frame [m]")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--depth", type=float, help="telescope centre depth below "
                   "the local surface [m]")
    g.add_argument("--zdet", type=float, help="telescope centre elevation in "
                   "the DEM frame [m]")
    ap.add_argument("--half", type=float, help="half-width of the square crop "
                    "around the detector [m] (default: largest that fits)")
    ap.add_argument("--cell", type=float, help="output cell size [m] "
                    "(default: input cell)")
    ap.add_argument("--base-depth", type=float, default=20.0,
                    help="flat base this far below the telescope [m]")
    # telescope
    ap.add_argument("--planes", type=int, default=2)
    ap.add_argument("--plane-size", type=float, default=1.0, help="[m], square")
    ap.add_argument("--plane-thick", type=float, default=0.02, help="[m]")
    ap.add_argument("--spacing", type=float, default=1.0,
                    help="plane centre-to-centre distance along the axis [m]")
    ap.add_argument("--zenith", type=float, default=0.0,
                    help="telescope axis zenith angle [deg]")
    ap.add_argument("--azimuth", type=float, default=0.0,
                    help="telescope axis azimuth, clockwise from north [deg]")
    # material
    ap.add_argument("--rock", default="limestone",
                    choices=["limestone", "standard", "silica"],
                    help="composition: limestone CaCO3, standard rock "
                         "(Z=11, A=22), silica SiO2")
    ap.add_argument("--density", type=float, default=2.3, help="[g/cm3]")
    # generator
    ap.add_argument("--theta-max", type=float,
                    help="max generated zenith angle [deg] (default: largest "
                         "with no ray leaving through the crop walls)")
    ap.add_argument("--emin", type=float, help="min generated energy [GeV] "
                    "(default: 0.8 x range threshold of the thinnest rock "
                    "within theta-max)")
    ap.add_argument("--emax", type=float, default=1.0e4, help="[GeV]")
    ap.add_argument("--output", default="megiddo_hits.root",
                    help="Geant4 output file (.root or .csv)")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    print(f"Reading {args.dem}")
    z, gx0, gy0, c = load(args.dem, args.cell)
    z, nfill = fill_nan(z)
    print(f"  grid {z.shape[1]} x {z.shape[0]}, cell {c:.3f} m, "
          f"{nfill:,} empty cells filled from nearest neighbour")
    ny, nx = z.shape
    xmin, xmax = gx0, gx0 + (nx - 1) * c
    ymin, ymax = gy0, gy0 + (ny - 1) * c
    dx, dy = args.det
    if not (xmin < dx < xmax and ymin < dy < ymax):
        sys.exit(f"detector ({dx}, {dy}) outside the grid "
                 f"x [{xmin:.1f}, {xmax:.1f}] y [{ymin:.1f}, {ymax:.1f}]")

    cell = args.cell or c
    hmax = min(dx - xmin, xmax - dx, dy - ymin, ymax - dy)
    half = args.half or hmax
    if half > hmax + 1e-6:
        print(f"  warning: --half {half} exceeds the data around the detector "
              f"({hmax:.1f} m); edge values will be extended")
    n = int(np.floor(half / cell))
    half = n * cell
    xs = np.arange(-n, n + 1) * cell
    ys = np.arange(-n, n + 1) * cell
    XX, YY = np.meshgrid(xs + dx, ys + dy)
    Zabs = bilinear(z, gx0, gy0, c, XX, YY)
    zsurf = float(bilinear(z, gx0, gy0, c, np.array([dx]), np.array([dy]))[0])
    zdet = args.zdet if args.zdet is not None else zsurf - args.depth
    Z = Zabs - zdet
    print(f"  crop {2*half:.0f} m x {2*half:.0f} m at {cell:.2f} m: "
          f"{len(xs)} x {len(ys)} nodes")
    print(f"  surface above detector {zsurf:.2f} m, telescope centre at "
          f"{zdet:.2f} m (depth {zsurf - zdet:.2f} m)")

    # telescope envelope and cavity
    zen, az = np.radians(args.zenith), np.radians(args.azimuth)
    axis = np.array([np.sin(zen) * np.sin(az), np.sin(zen) * np.cos(az),
                     np.cos(zen)])
    stack = (args.planes - 1) * args.spacing / 2 + args.plane_thick / 2
    r_env = np.sqrt(2 * (args.plane_size / 2) ** 2 + stack ** 2)
    cav = r_env + 0.25
    depth = zsurf - zdet
    # the cavity cube must sit inside the rock everywhere
    k = int(np.ceil(cav / cell)) + 1
    jc = n
    local_min = Z[jc - k:jc + k + 1, jc - k:jc + k + 1].min()
    if local_min < cav + 0.5:
        sys.exit(f"detector too shallow: cavity half-size {cav:.2f} m but the "
                 f"surface is only {local_min:.2f} m above the telescope centre "
                 f"nearby; increase --depth or shrink the telescope")
    if args.base_depth < cav + 1:
        sys.exit("--base-depth must exceed the cavity half-size + 1 m")
    zbase = -args.base_depth

    V, F = build_mesh(Z, xs, ys, zbase)
    ok, info = check_mesh(V, F)
    if not ok:
        sys.exit(f"mesh check failed: {info}")
    # exact volume of the bilinear-triangulated prism for comparison
    a, b, cc, d = Z[:-1, :-1], Z[:-1, 1:], Z[1:, :-1], Z[1:, 1:]
    vexp = (cell ** 2 / 2 * ((a + b + d) / 3 + (a + d + cc) / 3)).sum() \
        - zbase * (2 * half) ** 2
    print(f"  mesh: {len(V):,} vertices, {len(F):,} facets, closed and "
          f"outward-oriented; volume {info:.6g} m3 (expected {vexp:.6g})")
    write_tmesh(os.path.join(args.out, "terrain.tmesh"), V, F)

    # path lengths and generator limits
    print("Computing straight-line rock path lengths...")
    th, ph, L, trunc = path_map(Z, xs, ys)
    bad_rows = trunc.any(axis=1)
    theta_safe = th[np.argmax(bad_rows)] - 0.5 if bad_rows.any() else 90.0
    tmax = args.theta_max if args.theta_max is not None else theta_safe
    if args.theta_max is not None and args.theta_max > theta_safe:
        print(f"  warning: theta-max {args.theta_max} > {theta_safe:.1f} deg; "
              f"some rays leave the crop underground (rock underestimated)")
    sel = th < tmax
    X = L * args.density                              # m.w.e.
    xmin_mwe = X[sel].min()
    emin = args.emin if args.emin is not None else max(0.2, 0.8 * e_threshold(xmin_mwe))
    rdisk = r_env + 0.1
    zmax_rel = Z.max()
    rgen = 1.02 * np.sqrt(2 * half ** 2 + zmax_rel ** 2) + 5.0
    world = rgen + rdisk + 10.0
    np.savez_compressed(os.path.join(args.out, "pathlength.npz"),
                        theta=th, phi=ph, L=L, opacity_mwe=X, truncated=trunc,
                        density=args.density)
    print(f"  theta-max without wall exits: {theta_safe:.1f} deg (using {tmax:.1f})")
    print(f"  rock within theta-max: {L[sel].min():.1f} - {L[sel].max():.1f} m "
          f"= {xmin_mwe:.1f} - {X[sel].max():.1f} m.w.e.")
    print(f"  E_min {emin:.2f} GeV (range threshold of the thinnest rock "
          f"is ~{e_threshold(xmin_mwe):.2f} GeV)")

    cfg = {
        "mesh": "terrain.tmesh",
        "origin_x": dx, "origin_y": dy, "origin_z": zdet,
        "rock_material": args.rock, "rock_density": args.density,
        "world_half": world,
        "cavity_half": cav,
        "n_planes": args.planes, "plane_size": args.plane_size,
        "plane_thickness": args.plane_thick, "plane_spacing": args.spacing,
        "tel_zenith_deg": args.zenith, "tel_azimuth_deg": args.azimuth,
        "gen_radius": rgen, "gen_disk_radius": rdisk,
        "gen_theta_max_deg": tmax, "gen_emin_gev": emin,
        "gen_emax_gev": args.emax, "gen_mu_plus_fraction": 0.555,
        "kill_secondaries": 1, "output": args.output,
    }
    with open(os.path.join(args.out, "terrain.cfg"), "w") as f:
        f.write("# generated by build_terrain.py\n"
                f"# input {os.path.abspath(args.dem)}\n"
                "# frame: telescope centre at 0,0,0; X east, Y north, Z up [m]\n"
                "# origin_* = that point in the DEM frame\n")
        for k_, v in cfg.items():
            f.write(f"{k_} = {v}\n")

    # plots
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(16, 7))
    gy_, gx_ = np.gradient(Z, cell)
    shade = np.cos(np.arctan(np.hypot(gx_, gy_))) * 0.6 + 0.4 * \
        (np.clip(-gx_ * 0.7 - gy_ * 0.7, -1, 1) * 0.5 + 0.5)
    ext = [xs[0], xs[-1], ys[0], ys[-1]]
    axs[0].imshow(Zabs, origin="lower", extent=ext, cmap="terrain")
    axs[0].imshow(shade, origin="lower", extent=ext, cmap="gray", alpha=0.35)
    axs[0].plot(0, 0, "r^", ms=10)
    axs[0].arrow(0, 0, axis[0] * half * 0.3, axis[1] * half * 0.3, color="r",
                 width=half * 0.005)
    axs[0].set_title("terrain (abs. elevation), detector at origin")
    axs[0].set_xlabel("east [m]")
    axs[0].set_ylabel("north [m]")
    cs = axs[0].contour(xs, ys, Zabs, 15, colors="k", linewidths=0.4)
    axs[0].clabel(cs, fontsize=7)
    m = np.where(trunc, np.nan, X)
    im = axs[1].imshow(m, origin="lower", aspect="auto",
                       extent=[0, 360, 0, 90], cmap="viridis")
    axs[1].axhline(tmax, color="r", lw=0.8)
    axs[1].set_xlabel("azimuth from north [deg]")
    axs[1].set_ylabel("zenith [deg]")
    axs[1].set_title("opacity along straight lines [m.w.e.]; blank = ray "
                     "leaves crop underground")
    fig.colorbar(im, ax=axs[1])
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "overview.png"), dpi=110)
    plt.close(fig)
    print(f"Done: {os.path.abspath(args.out)}")


if __name__ == "__main__":
    main()

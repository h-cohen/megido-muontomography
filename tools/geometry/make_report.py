#!/usr/bin/env python3
"""
make_report.py - PDF report of the Megiddo LiDAR model and the Geant4
simulation (geometry, pictures and the muon run).

Needs, for one detector position, the outputs of build_geometry.py
(data/geometry/<pos>/, runs/geometry/work/), the pictures from
g4check/pictures.mac (<pos>/g4_pictures/) and a megiddo_sim run in
<pos>/sim/ (run_position.py does all).

    python tools/geometry/make_report.py <pos>   -> data/geometry/<pos>/Megiddo_LiDAR_Geant4_report.pdf
"""

import json
import math
import os
import re
import textwrap
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LogNorm

import build_geometry as mg  # noqa: F401  (kept from the legacy module; unused)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "data", "geometry", "sw_stairs_15m_az61")  # set in __main__
WORK = os.path.join(ROOT, "runs", "geometry", "work")
FIG = os.path.join(OUT, "report_figures")
PLY = os.path.join(ROOT, "data", "raw", "0626", "out", "Megido_Combined_decimated_3cm.ply")

A4 = (8.27, 11.69)
INK, MUTED, ACCENT = "#1f2933", "#52606d", "#b35c00"


# ---------------------------------------------------------------------------
# data
# ---------------------------------------------------------------------------

def read_cfg(path):
    kv = {}
    for line in open(path):
        line = line.split("#", 1)[0]
        if "=" in line:
            k, v = (s.strip() for s in line.split("=", 1))
            kv[k] = v
    return kv


def georef():
    g = json.load(open(os.path.join(WORK, "georef.json")))
    rep = open(os.path.join(OUT, "report.txt")).read()
    dz = float(re.search(r"shift ([+-][\d.]+) m", rep).group(1))
    return np.array(g["R"]), np.array(g["t"]) + [0, 0, dz], g, dz


def read_colour_ply(path):
    with open(path, "rb") as f:
        n = 0
        while True:
            line = f.readline().decode()
            if line.startswith("element vertex"):
                n = int(line.split()[-1])
            if line.startswith("end_header"):
                break
        dt = np.dtype([("x", "<f4"), ("y", "<f4"), ("z", "<f4"),
                       ("r", "u1"), ("g", "u1"), ("b", "u1")])
        a = np.frombuffer(f.read(n * dt.itemsize), dt)
    P = np.stack([a["x"], -a["z"], a["y"]], 1).astype(np.float64)   # y-up -> z-up
    C = np.stack([a["r"], a["g"], a["b"]], 1) / 255.0
    return P, C


def ortho(P, C, x0, y0, cell, nx, ny):
    """True-colour top view: colour of the highest point in each pixel."""
    ix = ((P[:, 0] - x0) / cell).astype(np.int64)
    iy = ((P[:, 1] - y0) / cell).astype(np.int64)
    m = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
    ix, iy, z, c = ix[m], iy[m], P[m, 2], C[m]
    o = np.argsort(z)                       # later (higher) points overwrite
    img = np.ones((ny, nx, 3))
    img[iy[o], ix[o]] = c[o]
    return img


# ---------------------------------------------------------------------------
# figures
# ---------------------------------------------------------------------------

def lidar_figures(R, t):
    os.makedirs(FIG, exist_ok=True)
    P, C = read_colour_ply(PLY)
    P = P @ R.T + t
    s = np.load(os.path.join(WORK, "split.npz"))
    Vt = s["Vt"] @ R.T + t
    cfg = read_cfg(os.path.join(OUT, "terrain.cfg"))
    det = np.array([float(cfg["origin_x"]), float(cfg["origin_y"]), float(cfg["origin_z"])])
    tun = Vt[np.random.default_rng(0).choice(len(Vt), 120000, replace=False)]
    hill = ~np.all(np.abs(C - 0.6) < 0.02, axis=1)      # drop the untextured tunnel
    P, C = P[hill], C[hill]

    # A. true-colour map of the tell + zoom on the water system
    lo, hi = P.min(0), P.max(0)
    cell = 0.5
    nx, ny = int((hi[0] - lo[0]) / cell) + 1, int((hi[1] - lo[1]) / cell) + 1
    img = ortho(P, C, lo[0], lo[1], cell, nx, ny)
    ext = [lo[0], lo[0] + nx * cell, lo[1], lo[1] + ny * cell]
    fig, ax = plt.subplots(1, 2, figsize=(16, 8.2), gridspec_kw={"width_ratios": [1.25, 1]})
    ax[0].imshow(img, origin="lower", extent=ext, interpolation="nearest")
    ax[0].scatter(tun[::10, 0], tun[::10, 1], s=0.3, c="#1f5fff")
    ax[0].plot(*det[:2], marker="^", ms=9, mfc="#ff00aa", mec="k")
    ax[0].set_title("LiDAR / photogrammetry, true colour, georeferenced (ITM)")
    zx, zy, zr = det[0] - 15, det[1] + 8, 55
    ax[0].add_patch(plt.Rectangle((zx - zr, zy - zr * 0.8), 2 * zr, 1.6 * zr, fill=False,
                                  ec="#ff00aa", lw=1.2))
    cz = 0.1
    nz, nzy = int(2 * zr / cz), int(1.6 * zr / cz)
    sel = (np.abs(P[:, 0] - zx) < zr + 1) & (np.abs(P[:, 1] - zy) < 0.8 * zr + 1)
    imz = ortho(P[sel], C[sel], zx - zr, zy - 0.8 * zr, cz, nz, nzy)
    ax[1].imshow(imz, origin="lower", extent=[zx - zr, zx + zr, zy - 0.8 * zr, zy + 0.8 * zr],
                 interpolation="nearest")
    sc = ax[1].scatter(tun[:, 0], tun[:, 1], s=0.15, c=tun[:, 2], cmap="cool", alpha=0.6)
    ax[1].plot(*det[:2], marker="^", ms=11, mfc="#ff00aa", mec="k")
    ax[1].set_xlim(zx - zr, zx + zr)
    ax[1].set_ylim(zy - 0.8 * zr, zy + 0.8 * zr)
    ax[1].set_title("water system: tunnel LiDAR coloured by height (m a.s.l.)")
    fig.colorbar(sc, ax=ax[1], shrink=0.7)
    for a in ax:
        a.set_xlabel("Easting [m]")
        a.set_ylabel("Northing [m]")
        a.ticklabel_format(useOffset=False, style="plain")
        a.tick_params(labelsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "lidar_map.png"), dpi=130)
    plt.close(fig)

    # B. vertical section along the tunnel axis + C. oblique x-ray view
    # section line = axis of the straight gallery through the detector
    gal = tun[(np.linalg.norm(tun[:, :2] - det[:2], axis=1) < 30) & (tun[:, 2] < det[2] + 4)]
    w, v = np.linalg.eigh(np.cov((gal[:, :2] - gal[:, :2].mean(0)).T))
    d = v[:, -1]
    if d @ (tun[np.argmax(tun[:, 2]), :2] - det[:2]) < 0:
        d = -d                                  # + towards the higher (south-west) end
    c2 = det[:2].copy()
    perp = np.array([-d[1], d[0]])
    sh = (P[:, :2] - c2) @ d
    sp = (P[:, :2] - c2) @ perp
    st_ = (tun[:, :2] - c2) @ d
    pp_ = (tun[:, :2] - c2) @ perp
    fig = plt.figure(figsize=(16, 12))
    a1 = fig.add_axes([0.06, 0.58, 0.9, 0.38])
    m = (np.abs(sp) < 1.5) & (np.abs(sh) < 110)
    a1.scatter(sh[m], P[m, 2], s=0.6, c=C[m])
    mt = np.abs(pp_) < 3.0
    a1.scatter(st_[mt], tun[mt, 2], s=0.4, c="#1f5fff", label="tunnel LiDAR")
    dd = (det[:2] - c2) @ d
    a1.plot(dd, det[2], marker="^", ms=12, mfc="#ff00aa", mec="k", ls="", label="detector")
    a1.set_aspect("equal")
    a1.set_xlabel(f"distance along the tunnel axis [m]  (towards bearing "
                  f"{math.degrees(math.atan2(d[0], d[1])) % 360:.0f} deg)")
    a1.set_ylabel("height a.s.l. [m]")
    a1.set_title("vertical section through the hill along the water-system tunnel "
                 "(hill +-1.5 m, tunnel +-3 m): hill surface in true colour, tunnel in blue")
    from matplotlib.lines import Line2D
    a1.legend(handles=[Line2D([], [], ls="", marker="s", mfc="#1f5fff", mec="none", ms=7,
                              label="tunnel LiDAR"),
                       Line2D([], [], ls="", marker="^", mfc="#ff00aa", mec="k", ms=10,
                              label="detector")], loc="lower right")
    # oblique orthographic view from the south-east, hill semi-transparent
    view = np.array([0.55, -1.0, 0.75])
    view /= np.linalg.norm(view)
    right = np.cross([0, 0, 1], view)
    right /= np.linalg.norm(right)
    up = np.cross(view, right)
    rr = 140
    cen = np.r_[c2, det[2] + 15]
    mh = np.linalg.norm(P[:, :2] - c2, axis=1) < rr
    Q = P[mh] - cen
    o = np.argsort(Q @ view)
    a2 = fig.add_axes([0.06, 0.03, 0.9, 0.5])
    a2.scatter((Q @ right)[o], (Q @ up)[o], s=0.25, c=C[mh][o], alpha=0.25, linewidths=0)
    T = tun - cen
    a2.scatter(T @ right, T @ up, s=0.3, c="#1f5fff")
    D = det - cen
    a2.plot(D @ right, D @ up, marker="^", ms=12, mfc="#ff00aa", mec="k")
    a2.set_aspect("equal")
    a2.axis("off")
    a2.set_title("oblique 'x-ray' view of the point cloud from the south-east "
                 "(hill made transparent): the tunnel and detector inside the tell")
    fig.savefig(os.path.join(FIG, "lidar_section.png"), dpi=130)
    plt.close(fig)


def sim_figure(cfg, path=None):
    import uproot
    path = path or os.path.join(OUT, "sim", "megiddo_rock.root")
    a = uproot.open(path)["hits"].arrays(library="np")
    summ = open(path + ".summary.txt").read()
    t_exp = float(re.search(r"equivalent exposure\s+([\d.eE+-]+) s", summ).group(1))
    n_gen = int(re.search(r"events generated\s+(\d+)", summ).group(1))
    pl = np.load(os.path.join(OUT, "pathlength.npz"))
    n = len(a["event"])

    fig, ax = plt.subplots(2, 2, figsize=(15, 11))
    h = ax[0, 0].hist2d(a["phi0_deg"], a["theta0_deg"], bins=[36, 18],
                        range=[[0, 360], [0, 90]], cmap="viridis", cmin=1)
    fig.colorbar(h[3], ax=ax[0, 0], label="muons")
    ax[0, 0].set_xlabel("azimuth from north [deg]")
    ax[0, 0].set_ylabel("zenith [deg]")
    ax[0, 0].set_title("arrival directions of muons crossing the telescope")

    # overburden along each muon's arrival direction, from the LiDAR model map
    # (megiddo_sim's rock_m also counts the rock below the telescope)
    ti = np.clip(a["theta0_deg"].astype(int), 0, pl["L"].shape[0] - 1)
    pj = np.clip(a["phi0_deg"].astype(int), 0, pl["L"].shape[1] - 1)
    op = pl["opacity_mwe"][ti, pj]
    ax[0, 1].hist(op, bins=60, color="#2b6cb0")
    ax[0, 1].set_xlabel("opacity above the telescope along the arrival direction [m.w.e.]")
    ax[0, 1].set_ylabel("muons")
    ax[0, 1].set_title("overburden seen by the detected muons (LiDAR model)")

    bins = np.logspace(np.log10(max(0.05, a["Ekin_plane0_GeV"][a["Ekin_plane0_GeV"] > 0].min())),
                       np.log10(a["E0_GeV"].max()), 50)
    ax[1, 0].hist(a["E0_GeV"], bins=bins, histtype="step", lw=2, color="#b35c00",
                  label="at the surface (generated)")
    ax[1, 0].hist(a["Ekin_plane0_GeV"], bins=bins, histtype="step", lw=2, color="#2b6cb0",
                  label="kinetic energy at the telescope")
    ax[1, 0].set_xscale("log")
    ax[1, 0].set_yscale("log")
    ax[1, 0].set_xlabel("energy [GeV]")
    ax[1, 0].set_ylabel("muons")
    ax[1, 0].legend()
    ax[1, 0].set_title("energy of the detected muons")

    hz, ez = np.histogram(a["theta0_deg"], bins=np.arange(0, 91, 5))
    ax[1, 1].bar(ez[:-1], hz / t_exp * 3600, width=5, align="edge", color="#2b6cb0",
                 edgecolor="white")
    ax[1, 1].errorbar(ez[:-1] + 2.5, hz / t_exp * 3600, yerr=np.sqrt(hz) / t_exp * 3600,
                      fmt="none", ecolor="k", lw=0.8)
    ax[1, 1].set_xlabel("zenith angle of arrival [deg]")
    ax[1, 1].set_ylabel("muons per hour (per 5 deg)")
    ax[1, 1].set_title("expected rate in the telescope vs zenith angle")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "sim_results.png"), dpi=120)
    plt.close(fig)
    return {"n_gen": n_gen, "n_hit": n, "t_exp": t_exp, "rate": n / t_exp,
            "mean_rock": float(pl["L"][ti, pj].mean()), "mean_op": float(op.mean()),
            "med_E0": float(np.median(a["E0_GeV"])),
            "med_Ek": float(np.median(a["Ekin_plane0_GeV"]))}


# ---------------------------------------------------------------------------
# PDF pages
# ---------------------------------------------------------------------------

class Doc:
    def __init__(self, path):
        self.pdf = PdfPages(path)
        self.page = 0

    def new(self, title=None, section=None):
        self.page += 1
        fig = plt.figure(figsize=A4)
        fig.text(0.07, 0.975, "Tel Megiddo muography  |  LiDAR model and Geant4 simulation",
                 fontsize=7.5, color=MUTED, va="top")
        fig.text(0.93, 0.975, str(self.page), fontsize=7.5, color=MUTED, va="top", ha="right")
        fig.add_artist(plt.Line2D([0.07, 0.93], [0.965, 0.965], lw=0.5, color="#cbd2d9"))
        self.y = 0.94
        if section:
            fig.text(0.07, self.y, section, fontsize=9, color=ACCENT, va="top",
                     fontweight="bold")
            self.y -= 0.022
        if title:
            fig.text(0.07, self.y, title, fontsize=15, color=INK, va="top", fontweight="bold")
            self.y -= 0.04
        return fig

    def para(self, fig, text, size=9.2, width=104, gap=0.012, color=INK):
        for block in text.strip().split("\n\n"):
            lines = []
            for raw in block.split("\n"):
                bullet = raw.startswith("- ")
                wrapped = textwrap.wrap(raw[2:] if bullet else raw,
                                        width - (3 if bullet else 0))
                for k, w in enumerate(wrapped):
                    lines.append(("•  " if k == 0 else "    ") + w if bullet else w)
            fig.text(0.07, self.y, "\n".join(lines), fontsize=size, color=color, va="top",
                     linespacing=1.45)
            self.y -= len(lines) * size * 1.45 / 72 / A4[1] + gap

    def image(self, fig, path, height, caption=None, x0=0.07, x1=0.93):
        img = plt.imread(path)
        h, w = img.shape[:2]
        aw = x1 - x0
        ah = aw * A4[0] / A4[1] * h / w
        if ah > height:
            ah = height
            aw = ah * A4[1] / A4[0] * w / h
            x0 = 0.5 - aw / 2
        ax = fig.add_axes([x0, self.y - ah, aw, ah])
        ax.imshow(img)
        ax.axis("off")
        self.y -= ah + 0.008
        if caption:
            self.para(fig, caption, size=7.8, color=MUTED, width=125, gap=0.016)

    def grid(self, fig, paths, captions, height, ncol=2):
        nrow = math.ceil(len(paths) / ncol)
        cw = 0.86 / ncol
        rh = height / nrow
        for k, (p, c) in enumerate(zip(paths, captions)):
            r, col = divmod(k, ncol)
            ax = fig.add_axes([0.07 + col * cw + 0.005, self.y - (r + 1) * rh + 0.022,
                               cw - 0.01, rh - 0.026])
            ax.imshow(plt.imread(p))
            ax.axis("off")
            for s in ax.spines.values():
                s.set_visible(True)
            fig.text(0.07 + col * cw + cw / 2, self.y - (r + 1) * rh + 0.016, c,
                     fontsize=7.6, color=MUTED, ha="center", va="top")
        self.y -= height + 0.01

    def table(self, fig, rows, col_w=(0.34, 0.52), size=8.6):
        for k, (a, b) in enumerate(rows):
            if k % 2 == 0:
                fig.add_artist(plt.Rectangle((0.07, self.y - 0.0185), 0.86, 0.0195,
                                             color="#f0f4f8", zorder=-1))
            fig.text(0.08, self.y - 0.004, a, fontsize=size, color=MUTED, va="top")
            fig.text(0.08 + col_w[0], self.y - 0.004, b, fontsize=size, color=INK, va="top")
            self.y -= 0.0195
        self.y -= 0.012

    def save(self, fig):
        self.pdf.savefig(fig, dpi=200)
        if os.environ.get("REPORT_PNG"):        # page previews for checking the layout
            os.makedirs(os.path.join(FIG, "pages"), exist_ok=True)
            fig.savefig(os.path.join(FIG, "pages", f"page{self.page:02d}.png"), dpi=60)
        plt.close(fig)

    def close(self):
        d = self.pdf.infodict()
        d["Title"] = "Tel Megiddo muography: LiDAR model and Geant4 simulation"
        d["Subject"] = "Hill and water-system tunnel from LiDAR, Geant4 geometry, muon simulation"
        self.pdf.close()


def build_pdf(R, g, dz, sim):
    cfg = read_cfg(os.path.join(OUT, "terrain.cfg"))
    rep = open(os.path.join(OUT, "report.txt")).read()
    pic = lambda n: os.path.join(OUT, "g4_pictures", n)
    f = lambda n: os.path.join(FIG, n)
    det = [float(cfg[k]) for k in ("origin_x", "origin_y", "origin_z")]
    pos_cfg = os.path.join(OUT, "..", "config.json")
    where = json.load(open(pos_cfg))["detector"].get("_where", "") if os.path.exists(pos_cfg) else ""
    mL = re.search(r"theta < ([\d.]+) deg: ([\d.]+) - ([\d.]+) m = ([\d.]+) - ([\d.]+) m.w.e. "
                   r"\(vertical ([\d.]+) m\)", rep)
    path_out = os.path.join(OUT, "Megiddo_LiDAR_Geant4_report.pdf")
    doc = Doc(path_out)

    # ---- 1. title & summary
    fig = doc.new()
    fig.text(0.07, 0.90, "Tel Megiddo muography", fontsize=26, color=INK, fontweight="bold",
             va="top")
    fig.text(0.07, 0.855, "From the LiDAR survey of the hill and the water-system tunnel\n"
             "to a Geant4 simulation of cosmic muons reaching the detector",
             fontsize=12.5, color=MUTED, va="top", linespacing=1.4)
    fig.text(0.07, 0.80, time.strftime("%d %B %Y"), fontsize=9, color=MUTED, va="top")
    doc.y = 0.77
    doc.image(fig, pic("g4_2_hill_tunnel_muons.png"), 0.33,
              "Geant4: the tell (transparent rock), the water-system tunnel reconstructed from "
              "the LiDAR scan (blue) and simulated muons (orange) reaching the detector.")
    doc.para(fig, "Summary", size=11.5, gap=0.004)
    doc.para(fig, f"""
- The 2026 LiDAR/photogrammetry model of the tell and the LiDAR scan of the water-system tunnel (already aligned with each other) were converted into a closed rock volume with the tunnel carved out as an air cavity, and exported to Geant4.
- The model was georeferenced on the 2017 survey (Israel TM Grid) with an rms of {g['rms_inlier_m']:.2f} m, and its heights tied to the RTK control points (the 2017 model is {abs(dz):.1f} m too high). East, north and altitude are therefore real.
- The 4-layer, 23-bar triangular scintillator hodoscope is built bar by bar from parameters.data and placed on the tunnel floor ({mL.group(6)} m of rock vertically above it).
- Geant4 loads the full geometry with no overlaps; straight lines traced by the Geant4 navigator agree with the model's rock-length map to +-0.2 m.
- {sim['n_gen']:,} cosmic muons (sea-level spectrum, E > {float(cfg['gen_emin_gev']):.1f} GeV) were simulated: {sim['n_hit']:,} crossed the telescope, i.e. {sim['rate']*3600:.0f} muons per hour expected underground.
""", size=9.4)
    doc.save(fig)

    # ---- 2. LiDAR data
    fig = doc.new("The LiDAR survey", "1  LiDAR data")
    doc.para(fig, """
The tell surface comes from the combined 2026 model (photogrammetry + LiDAR, 14.7 million triangles, textured). The water system was scanned separately with LiDAR (515,000 triangles) and is already aligned with the hill in the combined model. Two older data sets give the absolute position: the 2017 georeferenced Metashape model and nine RTK GNSS control points (cm accuracy).
""")
    doc.table(fig, [
        ("Hill model", "0626/Megido_Combined.obj - 7.1 M vertices, 14.2 M triangles, 2 textures"),
        ("Tunnel scan", "material \"Solid\" in the same file - 515 k triangles, 1,825 m2 of wall"),
        ("Georeference", "Model Export/Tel Megiddo 2017.obj (ITM, EPSG:2039)"),
        ("Absolute height", "Archive/Tel Megiddo RTK Points 2017 (ITM + altitude)"),
        ("Registration", f"rotation {g['yaw_deg']:.2f} deg, tilt {g['tilt_deg']:.2f} deg, "
                         f"rms {g['rms_inlier_m']:.2f} m, scale {g['scale_estimate']:.4f}"),
        ("Height tie", f"{dz:+.2f} m from 8 of 9 RTK points (spread 0.59 m)"),
    ])
    doc.image(fig, f("lidar_map.png"), 0.42,
              "Left: the whole tell in true colour, reprojected to ITM coordinates; the water-"
              "system tunnel (blue) lies under its south-western edge. Right: zoom on the water "
              "system; the tunnel LiDAR points are coloured by height, the triangle marks the "
              "detector position used in this study.")
    doc.save(fig)

    # ---- 3. section and x-ray
    fig = doc.new("The tunnel inside the hill", "1  LiDAR data")
    doc.para(fig, """
The tunnel runs about 70 m from the bottom of the vertical shaft (inside the city, north-east) to the spring side at the foot of the slope (south-west). In the LiDAR the gallery floor is about 38 m below the summit surface, which is the rock the muons have to cross. In the section (+ = south-west) the shaft pit at the north-east end reaches down to about 150 m, while the tunnel scan stops at about 140 m: the 10 m of shaft in between was captured by neither scan.
""")
    doc.image(fig, f("lidar_section.png"), 0.70)
    doc.save(fig)

    # ---- 4. model
    fig = doc.new("From the point cloud to a ground model", "2  Reconstructed geometry")
    doc.para(fig, """
The surface is gridded at 1 m (10th percentile of the points in each cell). A progressive morphological filter removes trees, roofs and canopies, which would otherwise count as rock, and the gaps are filled smoothly. Comparing with the independent 2017 model gives a median difference of 0.1 m.
""")
    doc.image(fig, os.path.join(OUT, "overview.png"), 0.22,
              "Ground model with the tunnel outline (red) and the detector (magenta). Right: "
              "profile along the tunnel axis.")
    doc.image(fig, os.path.join(OUT, "georef.png"), 0.30,
              "Left: cells removed as vegetation/structures (orange). Right: 2017 model minus "
              "this ground model; red patches are trees and buildings that the filter removed.")
    doc.save(fig)

    # ---- 5. tunnel cavity
    fig = doc.new("The tunnel as an air cavity", "2  Reconstructed geometry")
    doc.para(fig, """
The tunnel scan is an open surface seen from inside. It is voxelised at 20 cm, every voxel is classified as inside or outside from the orientation of the nearest wall triangles, and the result is cleaned, kept at least 30 cm below the ground surface and turned into a closed, watertight surface (604 m3). The cross-sections show the cavity (red) against the original scan points (black).
""")
    doc.image(fig, os.path.join(OUT, "tunnel.png"), 0.36)
    doc.image(fig, pic("g4_3_tunnel.png"), 0.25,
              "The same cavity as loaded in Geant4 (77,848 facets): vertical shaft on the left, "
              "gallery, and the rising section towards the spring exit on the right.")
    doc.save(fig)

    # ---- 6. geant4 geometry
    fig = doc.new("Geant4 geometry", "3  Geant4 model")
    doc.para(fig, f"""
Volumes: World (air) > Terrain (limestone, 500 x 500 m around the detector, 506,000 facets) > Tunnel (air, closed mesh) > Detector envelope > 92 triangular scintillator bars. Frame: detector centre at (0,0,0), X east, Y north, Z up; the detector Y axis points to {float(cfg['det_azimuth_y_deg']):.0f} deg.
""")
    doc.grid(fig, [pic("g4_1_tell.png"), pic("g4_5_detector.png")],
             ["the tell (opaque rock) seen from the south-west",
              "detector: X layers red, Y layers blue"], 0.20)
    end = plt.imread(pic("g4_7_detector_bars_end_view.png"))
    plt.imsave(f("end_view_crop.png"), end[100:345, 380:1420])
    doc.image(fig, f("end_view_crop.png"), 0.07,
              "End view along the X-layer bars (wireframe): the two top layers, Y above "
              "(blue, seen side-on) and X below (red, 23 interlocking triangles).")
    doc.table(fig, [
        ("Overlap check", "all 95 placements OK (Geant4 surface sampling)"),
        ("Ray test", "2,880 directions, Geant4 vs model: median 8 cm, 90% within 0.18 m"),
        ("Detector centre", f"E {det[0]:.1f}, N {det[1]:.1f}, {det[2]:.1f} m a.s.l. "
                            + (f"({where.split(';')[0]})" if where else "")),
        ("Rock above", f"{mL.group(6)} m vertically, {mL.group(2)} - {mL.group(3)} m up to "
                       f"zenith {mL.group(1)} deg"),
        ("Opacity", f"{mL.group(4)} - {mL.group(5)} m.w.e. "
                    f"(rho = {float(cfg['rock_density']):.1f} g/cm3)"),
        ("Bars", "23/layer, 3.2 x 1.7 x 40 cm, pitch 1.6 cm, z = 0, 6.2, 31.5, 37.7 cm"),
    ])
    doc.image(fig, os.path.join(OUT, "pathlength.png"), 0.21,
              "Opacity seen from the detector (tunnel carved out). The low-opacity lobe at "
              "azimuth ~50 deg, zenith ~40 deg is the excavated pit above the shaft.")
    doc.save(fig)

    # ---- 7. muons pictures
    fig = doc.new("Muons in the Geant4 model", "4  Muon simulation")
    doc.para(fig, """
Geant4 event displays (FTFP_BERT physics). For the pictures the muons are aimed at the detector from a 60 m disc 80 m above it, with a power-law energy spectrum (E > 40 GeV); only the muon tracks are drawn.
""")
    doc.image(fig, pic("g4_4_tunnel_muons.png"), 0.33,
              "Muons crossing the rock and converging on the detector in the tunnel "
              "(rock hidden).")
    doc.grid(fig, [pic("g4_6_detector_muons.png"), pic("g4_2_hill_tunnel_muons.png")],
             ["muons crossing the four layers of bars",
              "the same muons over the whole hill"], 0.27)
    doc.save(fig)

    # ---- 8. muon run
    fig = doc.new("Cosmic-muon run on the Megiddo terrain", "4  Muon simulation")
    doc.para(fig, f"""
The fullchain simulation (megiddo_sim, unchanged) was run on this terrain: {sim['n_gen']:,} muons drawn from the Guan et al. sea-level spectrum (mu+/mu- = 1.25), E = {float(cfg['gen_emin_gev']):.1f} GeV - 10 TeV, zenith up to {float(cfg['gen_theta_max_deg']):.0f} deg, aimed at the telescope through a {float(cfg['gen_disk_radius'])*100:.0f} cm disc. In this program the telescope is two 38.4 x 38.4 cm planes (the X/Y layer pairs, 31.5 cm apart) in an air cube, and the tunnel is not carved out yet; the real bars and the tunnel are in the g4check geometry (section 3).
""")
    doc.table(fig, [
        ("Muons generated", f"{sim['n_gen']:,}  (equivalent to {sim['t_exp']/3600:.1f} h of "
                            f"cosmic-ray exposure)"),
        ("Crossing both planes", f"{sim['n_hit']:,}  ->  {sim['rate']*3600:.0f} per hour, "
                                 f"{sim['rate']*86400:,.0f} per day"),
        ("Mean overburden", f"{sim['mean_rock']:.1f} m of rock = {sim['mean_op']:.0f} m.w.e. "
                            f"along the arrival directions"),
        ("Median energy", f"{sim['med_E0']:.0f} GeV at the surface, {sim['med_Ek']:.0f} GeV "
                          f"at the telescope"),
    ])
    doc.image(fig, f("sim_results.png"), 0.52)
    doc.save(fig)

    # ---- 9. limits / next
    fig = doc.new("Limitations and next steps", "5  Status")
    doc.para(fig, f"""
Limitations

- The rock is one homogeneous material (limestone, 2.3 g/cm3). The tell is archaeological fill over bedrock, so the simulation is the homogeneous reference against which density differences are measured.
- The ground is a height field (no overhangs) at 1 m; outside the scanned area the edges are extended.
- About 10 m of the vertical shaft (between ~140 and ~150 m a.s.l.) is missing from both scans and is rock in the model. It only matters for directions looking up the shaft (north-east, steep); it can be added as an extruded shaft cross-section once its size is known.
- The tunnel is voxelised at 20 cm. Where it opens to the surface (shaft mouth, south-western exit cut) a 30 cm rock lid is kept so the cavity stays inside the rock volume.
- Detector position ({os.path.basename(os.path.dirname(os.path.abspath(OUT)))}/config.json): {where or 'as set in the config'}; Y axis at {float(cfg['det_azimuth_y_deg']):.0f} deg.
- In the megiddo_sim run the tunnel is not carved and the telescope is two planes; the effect is small for the rock length (the tunnel is 2-3 m wide) but the acceptance is approximate.

Next steps

- Enter the real detector positions (position 1-3) in configs/positions/*.json and regenerate the geometry for each.
- Move the g4check geometry (tunnel + 92 bars) into megiddo_sim with per-bar hits, so the simulation produces the same quantities as the analysis pipeline (charge sharing between adjacent bars, track angles).
- Run an open-sky reference and compare simulated and measured angular rates (transmission map).
""", size=9.6)
    doc.y -= 0.01
    doc.para(fig, """
Files: tools/geometry/build_geometry.py (geometry), tools/geometry/g4check/ (Geant4 validation and pictures), tools/geometry/make_report.py (this report), tools/geometry/run_position.py (whole chain), data/geometry/<pos>/ (meshes, terrain.cfg, figures, simulation output).
""", size=8.5, color=MUTED)
    doc.save(fig)
    doc.close()
    return path_out


if __name__ == "__main__":
    import sys
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args:
        sys.exit("usage: python tools/geometry/make_report.py <position> [--no-lidar]\n"
                 "       reads data/geometry/<position>/ and runs/geometry/work/")
    OUT = os.path.join(ROOT, "data", "geometry", os.path.basename(os.path.abspath(args[0])))
    WORK = os.path.join(ROOT, "runs", "geometry", "work")
    FIG = os.path.join(OUT, "report_figures")
    R, t, g, dz = georef()
    if "--no-lidar" not in sys.argv or not os.path.exists(os.path.join(FIG, "lidar_map.png")):
        print("LiDAR figures...")
        lidar_figures(R, t)
    print("simulation figure...")
    sim = sim_figure(read_cfg(os.path.join(OUT, "terrain.cfg")))
    print(sim)
    print("PDF:", build_pdf(R, g, dz, sim))

#!/usr/bin/env python3
"""Regenerate the setup-report figures from the staged geometry/data.

Writes into `reports/figures/`:
  fig_geometry_topview.png        terrain top view + tunnel + detector + az 61
  fig_section_along_az61.png      vertical section along the detector +Y (az 61)
  fig_section_across_az61.png     vertical section across (az 151)
  fig_overburden_maps.png         rock length / opacity (theta, phi), tunnel on/off
  fig_detector_layout.png         92-bar layout: XY plan, XZ and YZ projections
  fig_flux_model.png              Guan spectrum + zenith distribution + gen range

Everything is read from `data/geometry/sw_stairs_15m_az61/` and the run ray
table; no simulation code is touched.
"""

from __future__ import annotations

import argparse
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


def read_ply(path):
    with open(path, "rb") as f:
        hdr = []
        while True:
            line = f.readline().decode("ascii", "replace").strip()
            hdr.append(line)
            if line == "end_header":
                break
        nv = int([l for l in hdr if l.startswith("element vertex")][0].split()[-1])
        nf = int([l for l in hdr if l.startswith("element face")][0].split()[-1])
        props = [l.split()[-1] for l in hdr
                 if l.startswith("property") and "list" not in l]
        dt = np.dtype([(p, "<f4") for p in props])
        verts = np.frombuffer(f.read(nv * dt.itemsize), dtype=dt, count=nv)
        faces = None
        if nf:
            rest = f.read(nf * 13)
            faces = (np.frombuffer(rest, dtype=np.uint8).reshape(nf, 13)[:, 1:]
                     .copy().view("<i4").reshape(nf, 3))
        v = np.column_stack([verts[p] for p in props]).astype(float)
    return v, faces


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def read_cfg(path):
    out = {}
    with open(path) as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if not line or "=" not in line:
                continue
            k, v = (x.strip() for x in line.split("=", 1))
            try:
                out[k] = int(v)
            except ValueError:
                try:
                    out[k] = float(v)
                except ValueError:
                    out[k] = v
    return out


def topview(terrain, tunnel, out, az_deg):
    plt = _plt()
    fig, ax = plt.subplots(figsize=(7.2, 6.4))
    m = (np.abs(terrain[:, 0]) < 250) & (np.abs(terrain[:, 1]) < 250)
    h, xe, ye = np.histogram2d(terrain[m, 0], terrain[m, 1], bins=200,
                               range=[[-250, 250], [-250, 250]],
                               weights=terrain[m, 2])
    c, _, _ = np.histogram2d(terrain[m, 0], terrain[m, 1], bins=[xe, ye])
    z = np.where(c > 0, h / np.maximum(c, 1), np.nan)
    im = ax.imshow(z.T, origin="lower", extent=[-250, 250, -250, 250],
                   cmap="terrain", vmin=-15, vmax=40)
    fig.colorbar(im, ax=ax, label="terrain altitude z [m] (detector frame)")
    ax.plot(tunnel[:, 0], tunnel[:, 1], ".", ms=0.6, color="#1f4fd8",
            alpha=0.25, label="tunnel mesh (projected)")
    ax.plot(0, 0, "r*", ms=14, label="detector (0,0)")
    a = math.radians(az_deg)
    ax.annotate("", xy=(22 * math.sin(a), 22 * math.cos(a)), xytext=(0, 0),
                arrowprops=dict(arrowstyle="-|>", color="red", lw=2))
    ax.text(23 * math.sin(a), 23 * math.cos(a), f"det +Y, az {az_deg:.0f}°",
            color="red", fontsize=8, rotation=-az_deg, ha="center")
    ax.annotate("", xy=(0, 60), xytext=(0, 45),
                arrowprops=dict(arrowstyle="-|>", color="k", lw=1))
    ax.text(2, 61, "N", fontsize=9)
    ax.set(xlabel="X east [m]", ylabel="Y north [m]", aspect="equal",
           title="Tel Megiddo hill, detector position sw_stairs_15m_az61")
    ax.legend(loc="lower left", fontsize=7, framealpha=0.8)
    ax.set_xlim(-120, 120)
    ax.set_ylim(-120, 120)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig_geometry_topview.png"), dpi=130)
    plt.close(fig)


def section(terrain, tunnel, out, az_deg, name, label):
    plt = _plt()
    a = math.radians(az_deg)
    ux, uy = math.sin(a), math.cos(a)          # along
    vx, vy = math.cos(a), -math.sin(a)         # across
    s_all = terrain[:, 0] * ux + terrain[:, 1] * uy
    t_all = terrain[:, 0] * vx + terrain[:, 1] * vy
    m = np.abs(t_all) < 3.0
    s, z = s_all[m], terrain[m, 2]
    ts = tunnel[:, 0] * ux + tunnel[:, 1] * uy
    tt = tunnel[:, 0] * vx + tunnel[:, 1] * vy
    mt = np.abs(tt) < 3.0
    fig, ax = plt.subplots(figsize=(8.2, 4.4))
    ax.scatter(s, z, s=2, color="#7a6a4f", alpha=0.35, label="terrain mesh")
    edges = np.arange(-110, 110.5, 0.5)
    idx = np.digitize(s, edges) - 1
    prof = np.full(len(edges) - 1, np.nan)
    for i in range(len(edges) - 1):
        mm = idx == i
        if mm.sum():
            prof[i] = np.percentile(z[mm], 90)
    ax.plot(0.5 * (edges[:-1] + edges[1:]), prof, color="#3a2f1f", lw=1.2,
            label="surface (90th pct per 0.5 m)")
    if mt.any():
        ax.scatter(ts[mt], tunnel[mt, 2], s=3, color="#1f4fd8", alpha=0.5,
                   label="tunnel mesh")
    ax.plot(0, 0, "r*", ms=13, label="detector")
    ax.set(xlim=(-110, 110), ylim=(-25, 45), xlabel=f"distance along {label} [m]",
           ylabel="z [m] (detector frame)",
           title=f"Vertical section through the detector, {label}")
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(out, name), dpi=130)
    plt.close(fig)


def overburden(rays_path, out):
    plt = _plt()
    r = np.genfromtxt(rays_path, delimiter=",", names=True)
    tho = np.unique(r["theta_deg"])
    pho = np.unique(r["phi_deg"])
    rock = np.full((len(tho), len(pho)), np.nan)
    tun = np.full_like(rock, np.nan)
    ith = np.searchsorted(tho, r["theta_deg"])
    iph = np.searchsorted(pho, r["phi_deg"])
    rock[ith, iph] = r["rock_m"]
    tun[ith, iph] = r["tunnel_m"]
    fig, axs = plt.subplots(2, 2, figsize=(12.5, 7.6))
    ext = [pho[0], pho[-1], tho[0], tho[-1]]
    panels = [
        (rock, "rock path with tunnel [m]", "viridis", None, None),
        (rock + tun, "rock path without tunnel [m]", "viridis", None, None),
        (2.3 * rock, "opacity with tunnel [m.w.e.]", "magma",
         np.nanpercentile(2.3 * rock, 2),
         np.nanpercentile(2.3 * rock, 98)),
        (2.3 * tun, "opacity removed by the tunnel [m.w.e.]", "cividis",
         0.0, np.nanpercentile(2.3 * tun, 99)),
    ]
    for ax, (z, title, cmap, vmin, vmax) in zip(axs.ravel(), panels):
        im = ax.imshow(z, origin="lower", aspect="auto", cmap=cmap,
                       extent=ext, vmin=vmin, vmax=vmax,
                       interpolation="nearest")
        fig.colorbar(im, ax=ax, label=title)
        ax.set_title(title, fontsize=9)
        ax.set_xlabel("azimuth φ [deg]")
        ax.set_ylabel("zenith θ [deg]")
    fig.suptitle("Overburden along straight lines from the detector "
                 "(rays_g4.csv, G4 ray trace, tunnel on)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig_overburden_maps.png"), dpi=125)
    plt.close(fig)


def detector_layout(bars_csv, out):
    import csv as _csv
    rows = []
    with open(bars_csv) as f:
        for line in f:
            if line.startswith("#"):
                continue
            rows.append(line.strip().split(","))
    header = rows[0]
    data = rows[1:]
    col = {k: i for i, k in enumerate(header)}
    fig, axs = _plt().subplots(1, 3, figsize=(13, 4.2))
    colors = ["#d33", "#e80", "#33d", "#0a8"]
    for row in data:
        layer = int(row[col["layer"]])
        dirn = row[col["dir"]]
        p = np.array([float(row[col[f"x{i}"]]) for i in range(6)])
        q = np.array([float(row[col[f"y{i}"]]) for i in range(6)])
        rr = np.array([float(row[col[f"z{i}"]]) for i in range(6)])
        c = colors[layer]
        axs[0].fill(p * 100, q * 100, color=c, alpha=0.25, lw=0)
        axs[1].fill(p * 100, rr * 100, color=c, alpha=0.25, lw=0)
        axs[2].fill(q * 100, rr * 100, color=c, alpha=0.25, lw=0)
    for i, (xl, yl, t) in enumerate([
            ("x [cm]", "y [cm]", "plan view (XY): X-red, Y-blue layers"),
            ("x [cm]", "z [cm]", "side view (XZ)"),
            ("y [cm]", "z [cm]", "side view (YZ)")]):
        axs[i].set(xlabel=xl, ylabel=yl, title=t, aspect="equal")
        axs[i].grid(alpha=0.2)
    axs[2].invert_yaxis()
    axs[1].invert_yaxis()
    fig.suptitle("92-bar detector model (detector_bars.csv, 4 layers 0/6.2/"
                 "31.5/37.7 cm, 23 bars per layer, 1.6 cm pitch)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig_detector_layout.png"), dpi=130)
    _plt().close(fig)


def flux_model(out, cfg):
    plt = _plt()
    sys_path = os.path.dirname(HERE)
    import sys as _sys
    _sys.path.insert(0, sys_path)
    import e01_maps as em
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.2))
    e = np.logspace(-1, 3, 400)
    for th in (0, 30, 60, 81):
        i = em.muon_intensity(e, math.cos(math.radians(th)))
        axs[0].plot(e, i * e ** 2.7, label=f"θ = {th}°")
    axs[0].set(xscale="log", yscale="log", xlabel="E [GeV]",
               ylabel=r"$E^{2.7}\,dI/dE$ [cm$^{-2}$s$^{-1}$sr$^{-1}$GeV$^{2.7}$]",
               title="Guan et al. (2015) sea-level spectrum")
    axs[0].legend(fontsize=8)
    axs[0].grid(alpha=0.3, which="both")
    th = np.linspace(0, 89, 200)
    intens = np.array([float(np.sum(
        em.muon_intensity(np.exp(np.linspace(math.log(0.2), math.log(1e4), 300)),
                          math.cos(math.radians(t)))
        * np.gradient(np.exp(np.linspace(math.log(0.2), math.log(1e4), 300)))))
        for t in th])
    axs[1].plot(th, intens * np.cos(np.radians(th)), "k-",
                label=r"$\int I\,dE\ \cos\theta$")
    axs[1].axvspan(0, cfg["gen_theta_max_deg"], color="#cfc", alpha=0.5,
                   label=f"generator range 0–{cfg['gen_theta_max_deg']:.0f}°")
    axs[1].axvline(math.degrees(math.acos(1 / 1.0)) if False else 0, alpha=0)
    axs[1].set(xlabel="zenith θ [deg]", ylabel="intensity [cm$^{-2}$s$^{-1}$sr$^{-1}$]",
               title="zenith distribution (arbitrary normalisation)")
    axs[1].legend(fontsize=8)
    axs[1].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig_flux_model.png"), dpi=130)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--geom", default=os.path.join(
        ROOT, "data/geometry/sw_stairs_15m_az61"))
    ap.add_argument("--config", default=os.path.join(
        ROOT, "configs/geometry/sw_stairs_15m_az61_full.cfg"))
    ap.add_argument("--rays", default=os.path.join(
        ROOT, "runs/E01_pilot_s2_g4check/rays_g4.csv"))
    ap.add_argument("-o", "--out", default=os.path.join(ROOT, "reports/figures"))
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    cfg = read_cfg(args.config)
    terr, _ = read_ply(os.path.join(args.geom, "terrain.ply"))
    tun, _ = read_ply(os.path.join(args.geom, "tunnel.ply"))
    az = cfg["det_azimuth_y_deg"]
    topview(terr, tun, args.out, az)
    section(terr, tun, args.out, az, "fig_section_along_az61.png",
            f"az {az:.0f}° (detector +Y)")
    section(terr, tun, args.out, az + 90.0, "fig_section_across_az61.png",
            f"az {az + 90:.0f}° (detector +X)")
    overburden(args.rays, args.out)
    detector_layout(os.path.join(args.geom, "detector_bars.csv"), args.out)
    flux_model(args.out, cfg)
    print("wrote figures to", os.path.relpath(args.out, ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""E04 correlated-systematics model for the muon transmission maps.

Implements the eight nuisances of ``experiments/specs/E04_robust_detection.md``
§Systematics model on the E02 station grid (3 deg, 37 x 37, tan_max 0.97,
detector azimuth 61 deg).  Every nuisance is a *relative* rate perturbation
map ``rel_i`` such that the expected rate becomes ``r_i * rel_i``
(``rel_i = 1`` = no error), with nuisance parameters at their physical scale.

===================  ======================================================
#  nuisance          implementation here
===================  ======================================================
1  normalisation      ``1 + eps``, eps ~ N(0, 0.15)
2  spectral index     per-event weight E^-dgamma on the Geant4 null ntuple
                      (true ``E0_GeV``), binned in opacity X and mapped
                      through the station's X_i; the exact map is recomputed
                      for each dgamma (``spectral_response``), with a cached
                      log-linear form for the toys
3  mean density       ``dlnS/dlnX * drho/rho`` from the S01 S(X) fit
4  inhomogeneity      3-D Gaussian random field (unit variance, Gaussian
                      correlation length ell) projected along each bin's ray
                      *bundle* (aperture x angular sub-rays) with the
                      surrogate ray tracer: dX_i = rho * sum_k A_ik eps_k,
                      drel_i = (dlnS/dX) dX_i
5  LiDAR surface      correlated vertical surface shift (0.2 m, ell = 5 m)
                      -> extra rock path dz/cos(theta) -> dX -> rate
6  station pose       azimuth / tilt / position errors remap the (tx, ty)
                      grid (bilinear resampling); linearised templates for
                      the profile likelihood
7  sky dipole         6.4 % peak-to-peak azimuthal modulation at
                      tan(theta) = 0.5 (cafeteria), diluted underground by
                      the survival weighting (``dipole_dilution``)
8  template MC/model   per-bin template MC error + null-map MC error, as E02
                      (carried by the detection code, not a map here)
===================  ======================================================

Conventions
-----------
* ``X`` = rock opacity in m.w.e.; the S01 fit is
  ``S(X) = exp(a + b u + c u^2)``, ``u = ln(X/x0)``, hence
  ``dlnS/dlnX = b + 2 c u`` and ``dlnS/dX = (b + 2 c u)/X``.
* ``rho`` in g/cm^3: a length in m times rho is m.w.e. numerically.
* GRF correlation length is the Gaussian one,
  ``Cov(r) = exp(-r^2 / (2 ell^2))``.
* Frame: world X east, Y north, Z up, detector at the origin (E02).
* Ray integrals for #4 stop at the terrain surface (the rock path only) and
  ignore the near-field tunnel (small volume, included in X).
"""

from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "tools"))

RHO_ROCK = 2.3                    # g/cm^3
E_MIN_GEV = 7.4499

# spec priors (1 sigma)
SIGMA_NORM = 0.15                 # #1 overall normalisation (>10 GeV flux x eff)
SIGMA_DGAMMA = 0.05               # #2 high-energy spectral index
SIGMA_DRHO_G_CM3 = 0.20           # #3 mean rock density (on 2.3)
LIDAR_AMP_M = 0.20                # #5 surface shift amplitude
LIDAR_LEN_M = 5.0                 # #5 surface shift correlation length
POSE_AZ_DEG = 0.5                 # #6
POSE_TILT_DEG = 0.5               # #6
POSE_POS_M = 0.05                 # #6
SKY_DIPOLE_PP = 0.064             # #7 peak-to-peak at tan(theta) = 0.5
SKY_DIPOLE_TAN_REF = 0.5          # #7
VOID_DEPTH_M = 14.6009            # E02 void centre above the detector plane
GRF_DX_M = 0.5                    # #4 field grid step

DELTAS = (0.01, 0.03, 0.05)       # #4 amplitude sweep
ELLS = (1.0, 3.0, 10.0)           # #4 correlation-length sweep

PRIORS = {
    "normalisation": SIGMA_NORM,
    "dgamma": SIGMA_DGAMMA,
    "drho_over_rho": SIGMA_DRHO_G_CM3 / RHO_ROCK,
    "lidar_shift_m": LIDAR_AMP_M,
    "pose_az_deg": POSE_AZ_DEG,
    "pose_tilt_deg": POSE_TILT_DEG,
    "pose_pos_m": POSE_POS_M,
    "sky_dipole_half_pp": SKY_DIPOLE_PP / 2.0,
}

__all__ = ["TanGrid", "load_survival", "dlnS_dlnX", "dlnS_dX",
           "spectral_response", "spectral_slope", "spectral_map",
           "energy_for_opacity", "density_template", "normalisation_map",
           "grf_3d", "grf_3d_batches", "grf_correlation",
           "ray_bundle_matrix", "StationGeometry", "sky_dipole_map",
           "dipole_dilution", "pose_remap", "pose_templates",
           "lidar_shift_field", "lidar_relative_map",
           "SystematicsEnsemble", "PRIORS", "DELTAS", "ELLS"]


# --------------------------------------------------------------------- grid
class TanGrid:
    """The E02 reco-direction grid: odd bin count, tan(theta)=0 at a centre."""

    def __init__(self, n_bins=37, bin_deg=3.0, azimuth_deg=61.0, tan_max=1.0):
        step = math.tan(math.radians(bin_deg))
        nmax = int(math.floor(2.0 * tan_max / step + 1e-9))
        n = nmax if nmax % 2 == 1 else nmax - 1
        if n_bins is not None:
            n = int(n_bins)
        self.n = n
        self.bin_deg = float(bin_deg)
        self.step = step
        self.azimuth_deg = float(azimuth_deg)
        self.edges = (np.arange(n + 1, dtype=float) - 0.5 * n) * step
        c = 0.5 * (self.edges[:-1] + self.edges[1:])
        self.cx, self.cy = np.meshgrid(c, c, indexing="ij")
        self.central = n // 2
        self.tan_theta = np.hypot(self.cx, self.cy)
        self.theta_deg = np.degrees(np.arctan(self.tan_theta))
        self.phi_local_deg = np.degrees(np.arctan2(self.cx, self.cy))
        self.phi_world_deg = (self.azimuth_deg + self.phi_local_deg) % 360.0
        self.cos_theta = np.cos(np.arctan(self.tan_theta))
        self.shape = (n, n)

    def as_dict(self):
        return {"n_bins": int(self.n), "bin_deg": self.bin_deg,
                "tan_max": float(self.edges[-1]),
                "azimuth_deg": self.azimuth_deg,
                "central_bin": int(self.central)}


# ----------------------------------------------------------------- survival
def load_survival(path=None):
    """The S01 S(X) fit (``runs/S01_validation/validation.json``)."""
    from surrogate.survival import SurvivalModel
    p = path or os.path.join(ROOT, "runs/S01_validation/validation.json")
    with open(p) as f:
        info = json.load(f)
    fit = info["survival"]["fit"]
    return SurvivalModel(fit["kind"], fit["params"],
                         fit["x_range_mwe"][0], fit["x_range_mwe"][1],
                         fit["n_points"], fit["log_error_scale"],
                         csda_k=fit.get("csda_k"))


def dlnS_dlnX(x_mwe, model=None):
    """d ln S / d ln X of the S01 fit (negative: more rock, fewer muons)."""
    m = load_survival() if model is None else model
    if m.kind != "power":
        raise ValueError("only the power-law S fit has an analytic slope")
    u = np.log(np.maximum(np.asarray(x_mwe, float), 1e-9) / m.params["x0"])
    return m.params["b"] + 2.0 * m.params.get("c", 0.0) * u


def dlnS_dX(x_mwe, model=None):
    """d ln S / dX [1/m.w.e.]."""
    x = np.asarray(x_mwe, float)
    return dlnS_dlnX(x, model) / np.maximum(x, 1e-9)


# ------------------------------------------------------- 1: normalisation
def normalisation_map(shape, eps):
    """#1: a global multiplicative scale ``1 + eps``."""
    return np.full(shape, 1.0 + float(eps))


# ------------------------------------------------------------ 2: spectrum
_SPECTRAL_CACHE = {}


def spectral_response(paths=None, dgamma=0.05, n_x_bins=10, sample="mip",
                      cache=True):
    """<E^-dgamma> per Geant4-null event, binned in opacity X.

    The generated energy ``E0_GeV`` is in the ntuple (sampled energy, before
    the rock).  For ``gamma -> gamma + dgamma`` every event is reweighted by
    ``E0^-dgamma``, so the per-bin rate ratio is ``<E^-dgamma>``.  Because E
    and X are strongly correlated the ratio is a smooth function of X only,
    which is what lets the map be evaluated at any dgamma from the null
    without re-running the transport.

    Returns ``{"x_mwe", "ratio", "n", "n_events"}``; ``ratio = 1`` at
    ``dgamma = 0`` by construction.
    """
    key = (tuple(paths or ()), round(float(dgamma), 6), int(n_x_bins), sample)
    if cache and key in _SPECTRAL_CACHE:
        return _SPECTRAL_CACHE[key]
    import void_detection as vd
    paths = paths or ["runs/E02_amendA/fullacc_ref/digi/tracks.npz",
                      "runs/E02_fullacc_ext/digi/tracks.npz"]
    e_all, x_all = [], []
    for p in paths:
        f = p if os.path.isabs(p) else os.path.join(ROOT, p)
        if not os.path.exists(f):
            continue
        tr = vd.load_tracks(f)
        m = vd.sample_mask(tr, sample)
        e_all.append(np.asarray(tr["E0_GeV"], float)[m])
        x_all.append(np.asarray(tr["opacity_before_mwe"], float)[m])
    if not e_all:
        raise FileNotFoundError("no null ntuple for the spectral response")
    e = np.concatenate(e_all)
    x = np.concatenate(x_all)
    ok = np.isfinite(e) & np.isfinite(x) & (e > 0)
    e, x = e[ok], x[ok]
    q = np.quantile(x, np.linspace(0.0, 1.0, n_x_bins + 1))
    q[-1] += 1e-6
    w = np.power(e, -float(dgamma))
    xm, ratio, nn = [], [], []
    for lo, hi in zip(q[:-1], q[1:]):
        m = (x >= lo) & (x < hi)
        if m.sum() < 20:
            continue
        xm.append(float(np.mean(x[m])))
        ratio.append(float(np.mean(w[m])))
        nn.append(int(m.sum()))
    out = {"x_mwe": np.asarray(xm), "ratio": np.asarray(ratio),
           "n": np.asarray(nn), "dgamma": float(dgamma),
           "n_events": int(len(e))}
    if cache:
        _SPECTRAL_CACHE[key] = out
    return out


def _interp_in_logx(x, xs, ys):
    """Interpolate ``ys(xs)`` at ``x`` linearly in ``ln X`` (log-X extrapolation)."""
    x = np.asarray(x, float)
    lx = np.log(np.maximum(x, 1e-9))
    lxs = np.log(np.asarray(xs, float))
    out = np.interp(lx, lxs, ys)
    lo, hi = lx < lxs[0], lx > lxs[-1]
    if np.any(lo):
        s = (ys[1] - ys[0]) / (lxs[1] - lxs[0])
        out = np.where(lo, ys[0] + s * (lx - lxs[0]), out)
    if np.any(hi):
        s = (ys[-1] - ys[-2]) / (lxs[-1] - lxs[-2])
        out = np.where(hi, ys[-1] + s * (lx - lxs[-1]), out)
    return out


def spectral_slope(x_mwe, paths=None, dgamma=0.05):
    """d ln(relative rate)/d dgamma at dgamma = 0, as a function of X.

    From the exact per-event weighting at a finite ``dgamma`` (default 0.05):
    ``s(X) = ln <E^-dgamma> / dgamma``.  The map is ``exp(dgamma * s(X))``,
    exact to second order in dgamma (verified against the exact map in the
    tests, < 1 % at the prior).
    """
    sr = spectral_response(paths=paths, dgamma=dgamma)
    s = np.log(sr["ratio"]) / float(dgamma)
    return _interp_in_logx(x_mwe, sr["x_mwe"], s), sr


def spectral_map(grid, x_mwe, dgamma, paths=None):
    """#2: relative rate map for a spectral-index shift ``dgamma``."""
    x = np.asarray(x_mwe, float)
    if abs(float(dgamma)) < 1e-15:
        return np.ones(x.shape)
    s, _ = spectral_slope(x, paths=paths)
    return np.exp(float(dgamma) * s)


def energy_for_opacity(x_mwe, e_min_gev=E_MIN_GEV):
    """Range-energy inversion: the muon energy whose range equals X."""
    import e01_maps as em
    x = np.asarray(x_mwe, float)
    out = np.empty_like(x)
    flat = out.reshape(-1)
    for i, v in enumerate(np.asarray(x, float).ravel()):
        flat[i] = float(em.energy_for_range_g_cm2(max(float(v) * 100.0, 1.0)))
    return np.maximum(out, e_min_gev)


# ------------------------------------------------------------- 3: density
def density_template(x_mwe, model=None):
    """#3: relative rate per unit fractional density change ``drho/rho``."""
    return dlnS_dlnX(x_mwe, model)


# ------------------------------------------------------------------- 4: GRF
def _gauss_kernel_1d(sigma, truncate=4.0):
    k = int(math.ceil(truncate * sigma))
    x = np.arange(-k, k + 1, dtype=float)
    g = np.exp(-0.5 * (x / sigma) ** 2)
    return g / g.sum()


def _wrapped_kernel_norm(sigma, size, truncate=4.0):
    """sqrt(sum K^2) of the *periodically wrapped* 1-D Gaussian kernel."""
    g = _gauss_kernel_1d(sigma, truncate=truncate)
    if size <= 1:
        return 1.0
    gw = np.zeros(int(size))
    n = len(g)
    idx = (np.arange(n) - n // 2) % int(size)
    np.add.at(gw, idx, g)
    return math.sqrt(float(np.sum(gw ** 2)))


def grf_3d(shape, dx, ell, rng, n=1):
    """Gaussian random field, unit variance, Cov(r) = exp(-r^2/(2 ell^2)).

    White noise smoothed by a Gaussian kernel of ``sigma = ell/sqrt(2)`` per
    axis (because G_s * G_s = G_{s sqrt 2}) with periodic boundaries,
    normalised by the exact ``sqrt(sum K^2)`` of the *wrapped* discrete
    kernel, so the variance is one in expectation (not forced per
    realisation).  Axes of length 1 are not smoothed.  Returns
    ``(n, *shape)``.
    """
    from scipy.ndimage import gaussian_filter
    shape = tuple(int(s) for s in shape)
    sigma = float(ell) / (math.sqrt(2.0) * float(dx))
    norm = 1.0
    for s in shape:
        norm *= _wrapped_kernel_norm(sigma, s)
    out = np.empty((int(n),) + shape)
    for i in range(int(n)):
        w = rng.normal(size=shape)
        out[i] = gaussian_filter(w, sigma=sigma, mode="wrap",
                                 truncate=4.0) / norm
    return out


def grf_3d_batches(shape, dx, ell, rng, n, chunk=8):
    """Yield ``(start, field)`` batches of :func:`grf_3d` (memory bounded)."""
    done = 0
    while done < int(n):
        k = min(int(chunk), int(n) - done)
        yield done, grf_3d(shape, dx, ell, rng, n=k)
        done += k


def grf_correlation(field, dx, axis=-1, max_lag_m=None):
    """Correlation function of a field (or stack) along ``axis``.

    Returns ``(lag_m, cov)`` averaged over the other axes, all realisations
    and both signs of the lag, normalised to ``cov(0) = 1``.
    """
    f = np.asarray(field, float)
    if f.ndim == 3:
        f = f[None]
    axis = axis % f.ndim
    n = f.shape[axis]
    max_lag = int(min(n // 2, (max_lag_m if max_lag_m else dx * n / 2.0)
                      / dx))
    cov = np.empty(max_lag + 1)
    for lag in range(max_lag + 1):
        a = np.take(f, np.arange(0, n - lag), axis=axis)
        b = np.take(f, np.arange(lag, n), axis=axis)
        cov[lag] = float(np.mean(a * b))
    return np.arange(max_lag + 1) * dx, cov / cov[0]


def grf_correlation_length(field, dx, axis=-1, floor=0.02):
    """Correlation length of a field from its measured covariance.

    Uses the integral estimator for a Gaussian covariance,
    ``integral_0^inf Cov(r) dr = ell sqrt(pi/2)``, truncated at the first
    lag where the normalised covariance drops below ``floor``; robust with a
    few realisations.
    """
    lag, cov = grf_correlation(field, dx, axis=axis)
    below = np.where(cov < floor)[0]
    n = int(below[0]) if len(below) else len(cov) - 1
    r, c = lag[:n + 1], cov[:n + 1]
    if len(r) < 2:
        return float("nan")
    area = float(np.trapezoid(c, r))
    return area / math.sqrt(0.5 * math.pi)


def ray_bundle_matrix(n_bins, u_dirs, origins, t_end, vox, ds=0.5,
                      chunk=128):
    """Bundle-averaged rock path length of each bin in each voxel.

    ``u_dirs``/``origins`` have shape ``(n_bins, n_sub, 3)`` and ``t_end``
    ``(n_bins, n_sub)`` is the rock exit distance of each sub-ray (so the
    integral covers the rock path only).  Each sub-ray is sampled at ``ds``
    and contributes ``ds/n_sub`` to the voxel it hits, so ``A[i, k]`` is the
    bundle-averaged path length of bin i in voxel k (m).

    The voxel index is **C order**, ``k = (ix*ny + iy)*nz + iz``, matching
    ``numpy``'s ``field.reshape(-1)`` of a ``(nx, ny, nz)`` field (round-1
    review issue 1: the earlier ``ix + nx*(iy + ny*iz)`` index was a
    permutation of the box and scrambled every projected GRF).
    """
    from scipy.sparse import csr_matrix
    origin, shape, dx = vox
    origin = np.asarray(origin, float)
    shape = tuple(int(s) for s in shape)
    nx, ny, nz = shape
    nvox = nx * ny * nz
    u = np.asarray(u_dirs, float)
    o = np.asarray(origins, float)
    t_end = np.asarray(t_end, float)
    nb, ns, _ = u.shape
    out = csr_matrix((nb, nvox))
    tmax = float(np.nanmax(t_end))
    t = np.arange(ds * 0.5, tmax + ds, ds)
    rows_all, cols_all = [], []
    for a0 in range(0, nb, chunk):
        a1 = min(a0 + chunk, nb)
        P = (o[a0:a1, :, None, :] + u[a0:a1, :, None, :]
             * t[None, None, :, None])
        tmask = t[None, None, :] <= t_end[a0:a1, :, None]
        P = P.reshape(a1 - a0, ns * len(t), 3)
        m = tmask.reshape(a1 - a0, ns * len(t))
        idx = np.floor((P - origin) / dx).astype(np.int64)
        ok = m & np.all((idx >= 0) & (idx < np.asarray(shape)), axis=-1)
        ii, jj, kk = idx[..., 0][ok], idx[..., 1][ok], idx[..., 2][ok]
        rows = np.broadcast_to(np.arange(a0, a1)[:, None],
                               idx.shape[:2])[ok]
        flat = (ii * ny + jj) * nz + kk
        rows_all.append(rows.astype(np.int64) * nvox + flat)
        cols_all.append(np.full(len(flat), ds / float(ns)))
    rows = np.concatenate(rows_all)
    w = np.concatenate(cols_all)
    data = np.bincount(rows, weights=w, minlength=nb * nvox)
    return csr_matrix(data.reshape(nb, nvox))


class StationGeometry:
    """Cached E02 station geometry for the systematics model.

    Holds the rock opacity X (aperture-averaged), the LiDAR surface crossing
    points and the ray-bundle matrix used to project the 3-D GRF.
    """

    def __init__(self, grid=None, n_ap=2, n_ang=2, dx=GRF_DX_M,
                 density=RHO_ROCK, cache=None, verbose=False):
        self.grid = grid or TanGrid()
        self.n_ap = int(n_ap)
        self.n_ang = int(n_ang)
        self.dx = float(dx)
        self.density = float(density)
        self.cache = cache
        if cache and os.path.exists(cache):
            self._load(cache)
        else:
            self._build(verbose=verbose)
            if cache:
                os.makedirs(os.path.dirname(cache), exist_ok=True)
                self._save(cache)

    # -- construction --------------------------------------------------
    def _subrays(self):
        from surrogate.geometry import Station, aperture_offsets
        g = self.grid
        st = Station(origin=(0.0, 0.0, 0.0), azimuth_deg=g.azimuth_deg,
                     bin_deg=g.bin_deg, tan_max=float(g.edges[-1]))
        ox, oy = aperture_offsets(g.cx, g.cy, self.n_ap)
        ox, oy = ox.reshape(g.n, g.n, -1), oy.reshape(g.n, g.n, -1)
        half = 0.5 * g.step
        gg = (np.arange(self.n_ang) + 0.5) / self.n_ang - 0.5
        subs, origs = [], []
        for gx, gy in np.ndindex(self.n_ang, self.n_ang):
            shp = (g.n, g.n, ox.shape[-1])
            TX = np.broadcast_to(g.cx[..., None] + half * (gg[gx]), shp)
            TY = np.broadcast_to(g.cy[..., None] + half * (gg[gy]), shp)
            subs.append(st.world_dirs(TX.reshape(-1),
                                      TY.reshape(-1)).reshape(shp + (3,)))
            origs.append(st.world_points(ox.reshape(-1),
                                         oy.reshape(-1)).reshape(shp + (3,)))
        return np.concatenate(subs, axis=2), np.concatenate(origs, axis=2)

    def _build(self, verbose=False):
        from surrogate.geometry import load_meshes, rock_opacity_map
        g = self.grid
        terr, tun = load_meshes()
        U, O = self._subrays()
        self.n_sub = U.shape[2]
        self.U, self.O = U, O
        Uf, Of = U.reshape(-1, 3), O.reshape(-1, 3)
        X = rock_opacity_map(None, Of, Uf, terr, tun,
                             density=self.density).reshape(g.n, g.n, self.n_sub)
        self.X_sub = X
        self.X = X.mean(axis=-1)
        t = terr.first_hit(Of, Uf, 400.0)
        t = np.where(np.isfinite(t), t, np.nan)
        P = Of + np.nan_to_num(t)[:, None] * Uf
        self.surf_xyz = P.reshape(g.n, g.n, self.n_sub, 3).mean(axis=2)
        self.t_end = t.reshape(g.n, g.n, self.n_sub)
        zmin, zmax = -1.0, 50.0
        xy = float(np.nanmax(np.abs(self.surf_xyz[..., :2]))) + 2.0 * self.dx
        xy = max(xy, 30.0)
        nx = int(2 * math.ceil(xy / self.dx) + 1)
        nz = int(math.ceil((zmax - zmin) / self.dx) + 1)
        self.vox_origin = np.array([-0.5 * (nx - 1) * self.dx,
                                    -0.5 * (nx - 1) * self.dx, zmin])
        self.vox_shape = (nx, nx, nz)
        if verbose:
            print(f"  station geometry: X {np.nanmin(self.X):.1f}-"
                  f"{np.nanmax(self.X):.1f} (median {np.nanmedian(self.X):.1f})"
                  f" m.w.e.; {self.n_sub} sub-rays; voxels {self.vox_shape}",
                  flush=True)
        nb = g.n * g.n
        self.A = ray_bundle_matrix(
            nb, U.reshape(nb, self.n_sub, 3), O.reshape(nb, self.n_sub, 3),
            self.t_end.reshape(nb, self.n_sub),
            (self.vox_origin, self.vox_shape, self.dx), ds=self.dx)

    def _save(self, path):
        from scipy.sparse import save_npz
        save_npz(path.replace(".npz", "_A.npz"), self.A)
        np.savez_compressed(path, X=self.X, X_sub=self.X_sub,
                            surf=self.surf_xyz, t_end=self.t_end,
                            vox_origin=self.vox_origin,
                            vox_shape=np.array(self.vox_shape),
                            voxel_order=np.array(["C"]))

    def _load(self, path):
        from scipy.sparse import load_npz
        d = np.load(path)
        order = str(d["voxel_order"][0]) if "voxel_order" in d else "?"
        if order != "C":
            raise ValueError(f"{path}: ray-bundle matrix uses the {order!r} "
                             f"voxel order; regenerate the geometry cache "
                             f"(round-1 review issue 1)")
        self.A = load_npz(path.replace(".npz", "_A.npz"))
        self.X = np.asarray(d["X"], float)
        self.X_sub = np.asarray(d["X_sub"], float)
        self.surf_xyz = np.asarray(d["surf"], float)
        self.t_end = np.asarray(d["t_end"], float)
        self.vox_origin = np.asarray(d["vox_origin"], float)
        self.vox_shape = tuple(int(v) for v in d["vox_shape"])
        self.n_sub = self.X_sub.shape[-1]

    # -- projections ---------------------------------------------------
    def project(self, fields):
        """Bundle-averaged opacity perturbation [m.w.e.] of GRF fields.

        ``fields`` must have shape ``(n,)+vox_shape`` (C order, i.e. the voxel
        index of :func:`ray_bundle_matrix`); the flatten order is checked so a
        future index convention cannot silently scramble the projection.
        """
        f = np.asarray(fields, float)
        if f.ndim == 3:
            f = f[None]
        if f.shape[1:] != tuple(self.vox_shape):
            raise ValueError(f"field shape {f.shape[1:]} != voxel shape "
                             f"{tuple(self.vox_shape)}")
        if self.A.shape[1] != f[0].size:
            raise ValueError(f"ray-bundle matrix has {self.A.shape[1]} voxel "
                             f"columns, field has {f[0].size}")
        flat = f.reshape(f.shape[0], -1)
        dX = (self.A @ flat.T).T * self.density
        return dX.reshape((f.shape[0],) + self.grid.shape)

    def rate_perturbation(self, dX):
        """Relative rate perturbation from an opacity perturbation [m.w.e.]."""
        g = dlnS_dlnX(self.X)
        return g[None] * np.asarray(dX, float) / np.maximum(self.X,
                                                           1e-9)[None]

    def heterogeneity_maps(self, n, ell, seed, chunk=4):
        """Projected *unit-amplitude* relative-rate maps of ``n`` GRF fields.

        Multiply by ``delta`` for a density contrast of amplitude delta.
        """
        rng = np.random.default_rng(seed)
        out = np.empty((int(n),) + self.grid.shape)
        for start, f in grf_3d_batches(self.vox_shape, self.dx, ell, rng,
                                       n, chunk=chunk):
            out[start:start + f.shape[0]] = self.rate_perturbation(
                self.project(f))
        return out


# --------------------------------------------------------------- 5: LiDAR
def lidar_shift_field(ell=LIDAR_LEN_M, amp=LIDAR_AMP_M, rng=None, n=1,
                      dx=1.0, half_span_m=45.0):
    """Correlated vertical surface-shift field on a horizontal grid.

    Returns ``(shift, xs)`` with ``shift`` of shape ``(n, ng, ng)`` in
    metres, ``Cov(r) = amp^2 exp(-r^2/(2 ell^2))``.
    """
    ng = int(2 * math.ceil(half_span_m / dx) + 1)
    xs = (np.arange(ng) - 0.5 * (ng - 1)) * dx
    f = grf_3d((ng, ng, 1), dx, ell, rng, n=n)[..., 0]
    return float(amp) * f, xs


def lidar_relative_map(grid, geometry, shift, xs):
    """#5: relative rate map and dX from a surface-shift realisation."""
    step = xs[1] - xs[0]
    sx = geometry.surf_xyz[..., 0]
    sy = geometry.surf_xyz[..., 1]
    i = np.clip(np.rint((sx - xs[0]) / step).astype(int), 0, len(xs) - 1)
    j = np.clip(np.rint((sy - xs[0]) / step).astype(int), 0, len(xs) - 1)
    dz = np.asarray(shift, float)[..., i, j]
    dX = RHO_ROCK * dz / np.maximum(grid.cos_theta, 1e-3)
    return 1.0 + dlnS_dX(geometry.X) * dX, dX


# ------------------------------------------------------------------ 6: pose
def pose_remap(m, grid, daz_deg=0.0, dtilt_deg=0.0, dpos_xy=(0.0, 0.0),
               depth_m=VOID_DEPTH_M):
    """#6: remap a rate map for a station pose error.

    A station azimuth error rotates the sky pattern in the map by
    ``daz_deg``; a tilt (about the detector y axis) shifts it by
    ``tan(dtilt)``; a lateral position error shifts the apparent direction
    of a feature at ``depth_m`` by ``dpos/depth``.  Bilinear resampling on
    the station grid, edges held nearest.
    """
    from scipy.ndimage import map_coordinates
    g = grid
    rot = math.radians(float(daz_deg))
    shift_x = math.tan(math.radians(float(dtilt_deg))) + \
        float(dpos_xy[0]) / float(depth_m)
    shift_y = float(dpos_xy[1]) / float(depth_m)
    tx = (g.cx - shift_x) * math.cos(rot) + (g.cy - shift_y) * math.sin(rot)
    ty = -(g.cx - shift_x) * math.sin(rot) + (g.cy - shift_y) * math.cos(rot)
    # map_coordinates takes (axis0, axis1) indices: axis 0 is tx, axis 1 is ty
    ij = np.stack([(tx - g.edges[0]) / g.step - 0.5,
                   (ty - g.edges[0]) / g.step - 0.5], axis=0)
    out = map_coordinates(np.asarray(m, float), ij.reshape(2, -1), order=1,
                          mode="nearest")
    return out.reshape(np.asarray(m).shape)


def pose_templates(rate_map, grid, depth_m=VOID_DEPTH_M):
    """Linearised #6 templates ``-d(rate)/d(parameter)``.

    Three columns: a shift along tx [per tan unit], a shift along ty [per
    tan unit] and a rotation [per radian].  A tilt and a lateral translation
    are degenerate with the two shift columns at first order.
    """
    base = np.asarray(rate_map, float)
    ref = np.maximum(base, 1e-9)
    eps = 1e-2
    t_x = -(pose_remap(base, grid, dpos_xy=(eps, 0.0), depth_m=depth_m)
            - pose_remap(base, grid, dpos_xy=(-eps, 0.0),
                         depth_m=depth_m)) / (2 * eps / depth_m) / ref
    t_y = -(pose_remap(base, grid, dpos_xy=(0.0, eps), depth_m=depth_m)
            - pose_remap(base, grid, dpos_xy=(0.0, -eps),
                         depth_m=depth_m)) / (2 * eps / depth_m) / ref
    t_r = -(pose_remap(base, grid, daz_deg=math.degrees(eps))
            - pose_remap(base, grid, daz_deg=-math.degrees(eps))
            ) / (2 * math.radians(math.degrees(eps))) / ref
    return {"shift_x": t_x, "shift_y": t_y, "rotation": t_r,
            "units": "relative rate per unit tan shift (shift_x/y), "
                     "per radian (rotation)"}


# ---------------------------------------------------------------- 7: dipole
def sky_dipole_map(grid, amp_half_pp=None, tan_ref=None):
    """#7: azimuthal sky-dipole relative modulation maps.

    ``a(t) = A (tan theta / tan_ref) cos(phi_world)`` and the sine term,
    with ``A`` the single-sided amplitude (half the peak-to-peak).  Returns
    ``{"cos", "sin", "amp", "tan_ref"}`` where the maps already carry the
    full amplitude.
    """
    tan_ref = SKY_DIPOLE_TAN_REF if tan_ref is None else float(tan_ref)
    amp = (SKY_DIPOLE_PP / 2.0) if amp_half_pp is None else float(amp_half_pp)
    a = amp * (grid.tan_theta / tan_ref)
    ph = np.radians(grid.phi_world_deg)
    return {"cos": a * np.cos(ph), "sin": a * np.sin(ph), "amp": amp,
            "tan_ref": tan_ref,
            "peak_to_peak_at_ref": float(2.0 * amp)}


def dipole_dilution(x_mwe=None, model=None, n_e=400, e_min_gev=E_MIN_GEV):
    """Survival-weighted underground dilution of the measured sky dipole.

    The cafeteria roof measurement gives the *ground-level* azimuthal rate
    modulation.  The geomagnetic east-west effect deflects muons with an
    amplitude ~ 1/p (a rigidity-cutoff shift), so write
    ``dPhi/Phi = (k/E) cos(phi - phi0)``.  The underground relative
    amplitude is then ``k <1/E>_und`` and the roof one ``k <1/E>_floor``, so

        D = <1/E>_und / <1/E>_floor .

    The underground spectrum is harder, hence D < 1: the underground sky
    dipole is diluted.  This is an *estimate* from the standard east-west
    energy dependence, not a measurement of the modulation's spectrum.
    """
    import e01_maps as em
    log_e = np.linspace(math.log(e_min_gev), math.log(4.0e3), n_e + 1)
    e0, e1 = np.exp(log_e[:-1]), np.exp(log_e[1:])
    emid = np.sqrt(e0 * e1)
    w = em.muon_intensity(emid, 1.0) * (e1 - e0)
    inv_e_floor = float(np.sum(w / emid) / np.sum(w))
    x = 66.5 if x_mwe is None else float(x_mwe)
    # the survived population is the flux above the range energy of X
    e_x = float(energy_for_opacity(np.array([x]))[0])
    m = emid >= e_x
    inv_e_und = float(np.sum(w[m] / emid[m]) / np.sum(w[m]))
    return {"dilution": inv_e_und / inv_e_floor,
            "inv_e_roof": inv_e_floor, "inv_e_underground": inv_e_und,
            "x_mwe": x, "energy_threshold_gev": e_x,
            "note": "estimate from an assumed 1/E (east-west) energy "
                    "dependence of the modulation: the survived population "
                    "is the flux above the range energy of the column"}


# ------------------------------------------------------------ ensemble API
class SystematicsEnsemble:
    """The full E04 nuisance set on one station grid.

    Builds the parametric templates (#1, #2, #3, #5 low-order, #6, #7) used
    by the profile likelihood and pre-computes the stochastic towers for #4
    (GRF projections, ``n_field`` realisations) and #5 (full GRF, ``n_lidar``
    realisations), plus a truncated eigenbasis of the #4 covariance for
    method (b-prime) estimated from an *independent* set of realisations.
    """

    def __init__(self, grid=None, geometry=None, spec=None, seed=20261206,
                 verbose=False, lidar_modes=6, lidar_rank=None,
                 gp_rank=None, gp_target=0.999, gp_n_ind=None,
                 n_lidar=256,
                 n_field=256, ell=None, delta=None, cache=None,
                 tower_cache=None, common_path=None):
        self.grid = grid or (geometry.grid if geometry
                             else TanGrid())
        self.geometry = geometry or StationGeometry(self.grid, cache=cache,
                                                    verbose=verbose)
        s = dict(sigma_norm=SIGMA_NORM, sigma_dgamma=SIGMA_DGAMMA,
                 sigma_drho=SIGMA_DRHO_G_CM3 / RHO_ROCK,
                 lidar_amp=LIDAR_AMP_M, lidar_len=LIDAR_LEN_M,
                 pose_az=POSE_AZ_DEG, pose_tilt=POSE_TILT_DEG,
                 pose_pos=POSE_POS_M, dipole_pp=SKY_DIPOLE_PP,
                 dipole_tan_ref=SKY_DIPOLE_TAN_REF)
        if spec:
            s.update(spec)
        self.spec = s
        self.verbose = verbose
        self.seed = int(seed)
        self.x = self.geometry.X
        self.survival = load_survival()
        self.spec_slope, self.spectral_table = spectral_slope(self.x)
        self.dilution = dipole_dilution(float(np.median(self.x)),
                                        self.survival)
        self.n_field = int(n_field)
        self.n_lidar = int(n_lidar)
        self.tower_cache = tower_cache
        self.ell, self.delta = ell, float(delta) if delta is not None else None
        self.gp_target = float(gp_target)
        self.gp_n_ind = None if gp_n_ind is None else int(gp_n_ind)
        self.gp = None
        self.het = None
        if common_path and os.path.exists(common_path):
            self._load_common(common_path)
        else:
            self._lidar_tower()
        self.lidar_modes = self._lidar_eigen(lidar_rank)
        if ell is not None:
            self._grf_towers(gp_rank, target=self.gp_target,
                             n_ind=self.gp_n_ind)
        if verbose:
            d = self.dilution["dilution"]
            het_txt = ("n/a" if self.het is None else
                       f"{100 * np.std(self.het):.3f} % per unit delta")
            print(f"  S(X) dlnS/dlnX at X_med {np.median(self.x):.1f} m.w.e.: "
                  f"{dlnS_dlnX(np.median(self.x)):.3f}; dipole dilution "
                  f"D = {d:.3f} (amplitude "
                  f"{100 * s['dipole_pp'] / 2 * d:.2f} % at tan 0.5); "
                  f"#4 projected rms {het_txt}; lidar rms "
                  f"{100 * np.std(self.lidar_rel - 1):.3f} %", flush=True)

    # -- cached stochastic towers --------------------------------------
    def _load_common(self, path):
        """Load the pre-computed common tower (LiDAR, dipole, spectral)."""
        c = np.load(path)
        self.lidar_rel = np.asarray(c["lidar_rel"], float)
        self.n_lidar = self.lidar_rel.shape[0]
        self.lidar_basis = [np.asarray(b, float) for b in c["lidar_basis"]]
        self.lidar_prior = {"sigma": [float(v) for v in c["lidar_sigma"]],
                            "note": "loaded from " + os.path.basename(path)}
        self.dipole = {"cos": np.asarray(c["dip_cos"], float),
                       "sin": np.asarray(c["dip_sin"], float),
                       "amp": float(c["dip_amp"]),
                       "peak_to_peak_at_ref": float(c["dip_pp"]),
                       "tan_ref": SKY_DIPOLE_TAN_REF}
        self.spec_slope = np.asarray(c["spec_slope"], float)
        self.dilution = {"dilution": float(c["dilution"])}

    def _lidar_eigen(self, rank=None, target=0.999):
        """Eigenbasis of the LiDAR (#5) rate-perturbation prior covariance.

        The surface shift is a GRF with a 5 m correlation length, so its
        projection is *not* describable by a few polynomials: the parametric
        template is the truncated eigenbasis of the prior covariance (a
        Gaussian prior on the mode amplitudes, which is the parametric form
        of a Gaussian field).  The truncation target is 99.9 % of the prior
        variance; the truncated remainder is kept as its diagonal (``resid``)
        so method (b') can carry the *unmodelled* #5 covariance explicitly
        (round-1 review issue 4).
        """
        m = self.lidar_rel.reshape(self.lidar_rel.shape[0], -1) - 1.0
        cov = (m.T @ m) / max(m.shape[0] - 1, 1)
        w, v = np.linalg.eigh(cov)
        order = np.argsort(w)[::-1]
        w, v = np.maximum(w[order], 0.0), v[:, order]
        k = int(rank) if rank else int(
            np.searchsorted(np.cumsum(w) / np.sum(w), target) + 1)
        k = int(min(max(k, 1), len(w)))
        resid = np.sum(w[k:][None, :] * v[:, k:] ** 2, axis=1)
        return {"eigvals": w[:k], "eigvecs": v[:, :k], "rank": k,
                "captured": float(np.sum(w[:k]) / np.sum(w)),
                "total_var": float(np.sum(w)), "n_ind": int(m.shape[0]),
                "resid_var": resid,
                "resid_captured": float(np.sum(w[k:]) / np.sum(w)),
                "target": float(target),
                "rms": float(math.sqrt(np.mean(np.sum(m ** 2, axis=1))))}

    def _lidar_tower(self):
        s = self.spec
        rng5 = np.random.default_rng([self.seed, 5])
        sh, xs = lidar_shift_field(ell=s["lidar_len"], amp=s["lidar_amp"],
                                   rng=rng5, n=self.n_lidar)
        self.lidar_xs = xs
        self.lidar_shift = sh
        self.lidar_rel = np.empty((self.n_lidar,) + self.grid.shape)
        for i in range(self.n_lidar):
            self.lidar_rel[i] = lidar_relative_map(self.grid, self.geometry,
                                                   sh[i], xs)[0]
        self.lidar_basis, self.lidar_prior = self._lidar_basis(6)
        d = self.dilution["dilution"]
        self.dipole = sky_dipole_map(self.grid,
                                     amp_half_pp=s["dipole_pp"] / 2.0 * d,
                                     tan_ref=s["dipole_tan_ref"])

    def _grf_towers(self, gp_rank=None, target=0.999, n_ind=None):
        cache_dir = getattr(self, "tower_cache", None)
        path = (os.path.join(cache_dir, f"grf_ell{self.ell:g}.npz")
                if cache_dir else None)
        if path and os.path.exists(path):
            d = np.load(path)
            self.het = np.asarray(d["het"], float)
            self.gp = {"eigvals": np.asarray(d["gp_eigvals"], float),
                       "eigvecs": np.asarray(d["gp_eigvecs"], float),
                       "rank": int(d["gp_rank"]),
                       "captured": float(d["gp_captured"]),
                       "total_var": float(d["gp_total_var"]),
                       "n_ind": int(d["gp_n_ind"]), "ell": self.ell,
                       "resid_var": np.asarray(d["gp_resid_var"], float),
                       "target": float(d["gp_target"])
                       if "gp_target" in d else 0.99}
            if self.gp["target"] < 0.999 - 1e-9:
                raise ValueError(f"{path}: GP truncation target "
                                 f"{self.gp['target']} < 0.999; regenerate the "
                                 f"tower (round-1 review issue 4)")
            return
        self.het = self.geometry.heterogeneity_maps(self.n_field, self.ell,
                                                    [self.seed, 4])
        n_ind = int(n_ind) if n_ind else max(64, self.n_field // 2)
        rngc = np.random.default_rng([self.seed, 44])
        nb = int(np.prod(self.grid.shape))
        cov = np.zeros((nb, nb))
        done = 0
        for start, f in grf_3d_batches(self.geometry.vox_shape,
                                       self.geometry.dx, self.ell, rngc,
                                       n_ind, chunk=4):
            mm = self.geometry.rate_perturbation(
                self.geometry.project(f)).reshape(f.shape[0], -1)
            cov += mm.T @ mm
            done += f.shape[0]
        cov /= max(done - 1, 1)
        w, v = np.linalg.eigh(cov)
        order = np.argsort(w)[::-1]
        w, v = np.maximum(w[order], 0.0), v[:, order]
        k = int(gp_rank) if gp_rank else int(
            np.searchsorted(np.cumsum(w) / np.sum(w), target) + 1)
        k = int(min(max(k, 1), len(w)))
        resid = np.sum(w[k:][None, :] * v[:, k:] ** 2, axis=1)
        self.gp = {"eigvals": w[:k], "eigvecs": v[:, :k], "rank": k,
                   "captured": float(np.sum(w[:k]) / np.sum(w)),
                   "total_var": float(np.sum(w)), "n_ind": int(done),
                   "ell": self.ell, "resid_var": resid,
                   "target": float(target)}
        if path:
            os.makedirs(cache_dir, exist_ok=True)
            np.savez_compressed(path, het=self.het, gp_eigvals=w[:k],
                                gp_eigvecs=v[:, :k], gp_rank=k,
                                gp_captured=self.gp["captured"],
                                gp_total_var=self.gp["total_var"],
                                gp_n_ind=done, gp_resid_var=resid,
                                gp_target=float(target))
        if self.verbose:
            print(f"  GP(#4, ell={self.ell:g} m): rank {self.gp['rank']} "
                  f"captures {100 * self.gp['captured']:.2f} % of the "
                  f"projected variance", flush=True)

    # -- parametric templates ------------------------------------------
    def _lidar_basis(self, modes=6):
        """Low-order polynomial basis on the surface for the #5 template."""
        sx = self.geometry.surf_xyz[..., 0]
        sy = self.geometry.surf_xyz[..., 1]
        x0, y0 = float(np.nanmean(sx)), float(np.nanmean(sy))
        sc = float(np.nanstd(np.hypot(sx - x0, sy - y0))) or 1.0
        u = (sx - x0) / sc
        v = (sy - y0) / sc
        cols = [np.ones_like(u), u, v, u * u, u * v, v * v,
                u ** 3, u * u * v, u * v * v, v ** 3][:max(int(modes), 1)]
        P = np.stack([c.ravel() for c in cols], axis=1)
        coefs = [np.linalg.lstsq(P, (self.lidar_rel[i] - 1.0).ravel(),
                                 rcond=None)[0]
                 for i in range(min(64, len(self.lidar_rel)))]
        coefs = np.asarray(coefs)
        C = np.atleast_2d(np.cov(coefs.T))
        w, V = np.linalg.eigh(C)
        w = np.maximum(w, 0.0)
        # unit-parameter columns: P V_ij and priors sqrt(w_j) (decorrelated)
        cols_out = [(P @ V[:, j]).reshape(self.grid.shape) for j in range(len(w))]
        sig = [float(math.sqrt(w[j])) for j in range(len(w))]
        keep = [j for j in range(len(w)) if sig[j] > 1e-6]
        return ([cols_out[j] for j in keep],
                {"sigma": [sig[j] for j in keep], "cov": C,
                 "n_fit": int(coefs.shape[0]),
                 "note": "surface polynomial basis (degree <= 3), "
                         "eigen-decorrelated; prior from the GRF(0.2 m, "
                         "5 m) projection"})

    def linear_columns(self, b_rate, with_gp=False, with_norm=True):
        """Columns and Gaussian priors for the profile likelihood.

        Returns ``(names, cols, sigmas)``: ``cols`` are *relative*
        unit-parameter maps (multiply by ``sigma`` for the 1-sigma
        perturbation) and the model is ``rate*(1 + sum_k theta_k sigma_k
        col_k)`` with ``theta_k ~ N(0,1)``.
        """
        names, cols, sig = [], [], []
        if with_norm:
            names.append("norm")
            cols.append(np.ones_like(self.x))
            sig.append(self.spec["sigma_norm"])
        dg = float(self.spec["sigma_dgamma"])
        s_amp = float(np.abs(self.spec_slope).max())
        names.append("dgamma")
        cols.append(self.spec_slope / s_amp)
        sig.append(dg * s_amp)
        dt = density_template(self.x, self.survival)
        t_amp = float(np.abs(dt).max())
        names.append("drho")
        cols.append(dt / t_amp)
        sig.append(float(self.spec["sigma_drho"]) * t_amp)
        # #5: truncated eigenbasis of the LiDAR prior covariance; the 1-sigma
        # map of mode i is sqrt(lambda_i) * v_i, so the prior sigma is 1
        lm = self.lidar_modes
        for i in range(lm["rank"]):
            names.append(f"lidar{i}")
            cols.append(math.sqrt(max(lm["eigvals"][i], 0.0))
                        * lm["eigvecs"][:, i].reshape(self.grid.shape))
            sig.append(1.0)
        po = pose_templates(b_rate, self.grid)
        s_shift = math.hypot(math.tan(math.radians(self.spec["pose_tilt"]))
                             / math.sqrt(2.0),
                             self.spec["pose_pos"] / VOID_DEPTH_M)
        names += ["pose_x", "pose_y", "pose_rot"]
        cols += [po["shift_x"], po["shift_y"], po["rotation"]]
        sig += [s_shift, s_shift, math.radians(self.spec["pose_az"])]
        names += ["dip_cos", "dip_sin"]
        cols += [self.dipole["cos"], self.dipole["sin"]]
        sig += [1.0, 1.0]
        keep = [(n, c, s) for n, c, s in zip(names, cols, sig)
                if np.isfinite(s) and s > 0 and np.any(np.abs(c) > 0)]
        names = [k[0] for k in keep]
        cols = [np.asarray(k[1], float) for k in keep]
        sig = [float(k[2]) for k in keep]
        if with_gp and self.gp is not None:
            # the eigenvectors are orthonormal over bins and the 1-sigma
            # realisation of mode i is sqrt(lambda_i) * v_i, so the prior
            # sigma is 1 and the column carries the amplitude (scaled by the
            # scenario amplitude delta)
            delta = 1.0 if self.delta is None else float(self.delta)
            for i in range(self.gp["rank"]):
                names.append(f"gp{i}")
                cols.append(delta * math.sqrt(max(self.gp["eigvals"][i], 0.0))
                            * self.gp["eigvecs"][:, i].reshape(self.grid.shape))
                sig.append(1.0)
        return names, cols, sig

    # -- truncated-covariance bookkeeping -------------------------------
    def residual_var(self):
        """Per-bin relative variance of the parts of #4/#5 not modelled.

        Diagonal of the covariance left out by the 99.9 % truncations, in
        fractional-rate units (multiply by ``b`` for a counts variance).  It is
        the #5 residual covariance (and the #4 remainder) that method (b')
        must carry so the profile likelihood does not claim a covariance it
        does not have (round-1 review issue 4).
        """
        v = np.zeros(self.grid.shape)
        if self.gp is not None:
            delta = 1.0 if self.delta is None else float(self.delta)
            v = v + delta ** 2 * np.asarray(
                self.gp["resid_var"], float).reshape(self.grid.shape)
        lm = self.lidar_modes
        if lm is not None and "resid_var" in lm:
            v = v + np.asarray(lm["resid_var"], float).reshape(
                self.grid.shape)
        return np.clip(v, 0.0, None)

    # -- toy generation ------------------------------------------------
    def draw(self, rng, b_rate, use_het=True, use_lidar=True,
             with_pose=True, with_dipole=True, with_spectral=True,
             with_density=True, with_norm=True):
        """One realisation of the multiplicative systematic map.

        Returns ``(expected_rate, info)``.  The stochastic nuisances (#4,
        #5) are drawn from their pre-computed ensembles, the parametric ones
        (#1, #2, #3, #7) as Gaussian draws with the spec priors, and the pose
        (#6) by remapping the map.
        """
        g = self.grid
        rel = np.ones(g.shape)
        info = {}
        if with_norm:
            eps = rng.normal(0.0, self.spec["sigma_norm"])
            rel *= 1.0 + eps
            info["norm"] = float(eps)
        if with_spectral:
            dg = rng.normal(0.0, self.spec["sigma_dgamma"])
            rel *= np.exp(dg * self.spec_slope)
            info["dgamma"] = float(dg)
        if with_density:
            dr = rng.normal(0.0, self.spec["sigma_drho"])
            rel *= 1.0 + density_template(self.x, self.survival) * dr
            info["drho_over_rho"] = float(dr)
        if use_het and self.het is not None:
            i = int(rng.integers(self.het.shape[0]))
            d = 0.0 if self.delta is None else float(self.delta)
            rel *= 1.0 + d * self.het[i]
            info["het"] = i
        if use_lidar and self.lidar_rel is not None:
            i = int(rng.integers(self.lidar_rel.shape[0]))
            rel *= self.lidar_rel[i]
            info["lidar"] = i
        if with_dipole:
            ac = rng.normal(0.0, 1.0)
            as_ = rng.normal(0.0, 1.0)
            rel *= 1.0 + ac * self.dipole["cos"] + as_ * self.dipole["sin"]
            info["dipole"] = [float(ac), float(as_)]
        out = np.asarray(b_rate, float) * rel
        if with_pose:
            daz = rng.normal(0.0, self.spec["pose_az"])
            dt = rng.normal(0.0, self.spec["pose_tilt"])
            ang = rng.uniform(0.0, 2.0 * math.pi)
            dp = rng.normal(0.0, self.spec["pose_pos"], size=2)
            out = pose_remap(
                out, g, daz_deg=daz,
                dpos_xy=(math.tan(math.radians(dt)) * math.cos(ang)
                         + dp[0] / VOID_DEPTH_M,
                         math.tan(math.radians(dt)) * math.sin(ang)
                         + dp[1] / VOID_DEPTH_M))
            info["pose"] = [float(daz), float(dt), float(dp[0]),
                            float(dp[1])]
        return out, info

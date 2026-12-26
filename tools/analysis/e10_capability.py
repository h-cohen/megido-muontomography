#!/usr/bin/env python3
"""E10 Phase C capability (fast model only, no Geant4).

Targeted matched-filter significance of a cube void from 1-3 stations:
  z^2 = s^T C^-1 s,  s = a * mu(L) * t  (expected void excess counts),
  C   = diag(r_reco t) [Poisson]  + floor.
Floors:
  stat   : none
  e04    : PROVISIONAL E04 'smooth' nuisance set profiled with Gaussian priors
           (#1 norm 15 %, #2 spectral dgamma 0.05, #3 density 0.2/2.3, #6 pose
           0.5 deg as tx/ty shifts + rotation, #7 sky dipole cos/sin, diluted)
           + #5 LiDAR as a 0.6 % diagonal.  #4 (inhomogeneity) NOT included.
  diag4  : 4 % rms per-bin null-shape floor (sw_stairs closure rms; treated as
           diagonal = uncorrelated bin to bin, which is pessimistic for the
           mostly smooth residual, but it depends on the 3 deg bin size).
  poly   : same diagonal floor but with the rms of the polynomial-detrended
           residual per view (sw 2.5 %, T06 1.3 %, T10 3.4 %; reviewer fits).
Station combination: floors uncorrelated (rho=0, z^2 = sum z_i^2) by default;
case names with suffix _rho05 / _rho1 use a floor correlation rho between
stations (shared S(X)/spectrum error): in a-hat units Sigma = diag(s_i) +
[rho sqrt(f_i f_j) + (1-rho) delta_ij f_i], z^2 = 1^T Sigma^-1 1.
Usage: uv run python tools/analysis/e10_capability.py {templates|run}
"""
import os, sys, json, math
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
for p in (HERE, os.path.join(ROOT, "tools")):
    sys.path.insert(0, p)

SIZES = [0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0]
TS = {"30d": 30 * 86400.0, "90d": 90 * 86400.0, "1yr": 365.25 * 86400.0}
STATIONS = ["sw_stairs_15m_az61", "T06_along_t0", "T10_along_t45m"]
SHORT = {"sw_stairs_15m_az61": "sw", "T06_along_t0": "T06", "T10_along_t45m": "T10"}
LAYOUTS = {"sw": ["sw"], "T06": ["T06"], "T10": ["T10"], "sw+T06": ["sw", "T06"],
           "sw+T06+T10": ["sw", "T06", "T10"]}
SEQ = {"sw+T06 seq": ["sw", "T06"], "sw+T06+T10 seq": ["sw", "T06", "T10"]}
VOID = np.array([4.125, 3.125, 14.5])
A_NOM, SCALE_NUIS = 1.107, 0.10
A_JOINT = 1.243                       # Geant4 joint a (thdet<36), +-0.080 (stat)
A_PV = {"sw": 1.167, "T06": 1.148, "T10": 1.499}   # Geant4 per-view a (T06: thdet<36)
POLY_FLOOR = {"sw": 0.025, "T06": 0.013, "T10": 0.034}   # detrended residual rms
BASES = ("stat", "e04", "diag4", "poly")
RHOS = (("_rho05", 0.5), ("_rho1", 1.0))
MIN_COUNTS, THDET_MAX, XLO, XHI = 5.0, 40.5, 58.1, 119.4
DIAG4, DIAG_LIDAR = 0.04, 0.006
PRIOR = dict(norm=0.15, dgamma=0.05, drho=0.2 / 2.3, pose=math.radians(0.5), dip=0.032)


# ------------------------------------------------------------------ templates
def keyed_kernels():
    """Measured keyed, sigma_add 3.53 mm smeared K and M (Stage-2 sw null)."""
    from surrogate import kernel as kk
    p = os.path.join(ROOT, "runs/E10_stage2_sw_stairs_15m_az61_null/digi/tracks.npz")
    d = kk.null_tracks([p], azimuth_deg=61.0)
    K, ki = kk._measure_kernel(d, "true", "reco", "theta_true_deg", "arrival-reco")
    M, mi = kk._measure_kernel(d, "sampled", "true", "theta_sampled_deg", "sampled-arrival")
    return K, M, ki["sigma_deg_2d"], mi["sigma_deg_2d"]


def build_ctx():
    sys.path.insert(0, os.path.join(ROOT, "runs/E10_design"))
    import e10_core as ec
    C = ec.Ctx()
    K, M, ks, ms = keyed_kernels()
    C.K, C.M = K, M
    for sid in STATIONS:
        s = C.st[sid]
        s["rreco"] = K.apply(M.apply(s["r0"], s["st"]), s["st"], s["Xf"])
    return C, ec, (ks, ms)


def _job(args):
    sid, L, dens = args
    v = _CTX.view(sid, VOID, L, dens_frac=dens, t=1.0)
    return sid, L, dens, v["sum_mu_hz"], v["z"]


def templates(nproc=8):
    """Delta-rate templates mu [Hz] on the reco grid, per station/L/D."""
    global _CTX
    from surrogate.model import void_template
    from surrogate.geometry import BoxVoid
    _CTX, ec, widths = build_ctx()
    out = {"sizes": np.array(SIZES), "K_sigma_deg": widths[0], "M_sigma_deg": widths[1]}
    for sid in STATIONS:
        s = _CTX.st[sid]; st = s["st"]
        out[f"{sid}/rreco"] = s["rreco"]; out[f"{sid}/X"] = s["Xf"]
        out[f"{sid}/tx"] = st.cx; out[f"{sid}/ty"] = st.cy
        local = VOID - s["origin"]
        for dkey, dens in (("D0", 0.0), ("D05", 0.5)):
            for L in SIZES:
                box = BoxVoid(local, L, yaw_deg=61.0)
                tpl = void_template(st, box, _CTX.S, _CTX.K, s["opac"], n_ang=4,
                                    rho=ec.RHO * (1 - dens), r0=s["r0"], msc=_CTX.M)
                out[f"{sid}/{dkey}/{L:g}"] = tpl["mu_hz"]
        print(sid, "done", flush=True)
    np.savez(os.path.join(ROOT, "runs/E10_capability/templates.npz"), **out)


# --------------------------------------------------------------- nuisance modes
def nuisance_modes(st, rr, X):
    """Relative rate modes (per 1 prior sigma) of the provisional E04 floor."""
    import systematics_model as sm
    modes = {}
    modes["norm"] = np.full(rr.shape, PRIOR["norm"])
    slope, _ = sm.spectral_slope(np.clip(X, 1.0, None))
    modes["spectral"] = PRIOR["dgamma"] * slope
    modes["density"] = PRIOR["drho"] * sm.density_template(np.clip(X, 1.0, None))
    step = st.edges[1] - st.edges[0]
    g0, g1 = np.gradient(rr, step, step)
    den = np.where(rr > 1e-12, rr, 1.0)
    rel = lambda f: np.where(rr > 1e-12, f / den, 0.0)
    modes["pose_tx"] = rel(PRIOR["pose"] * g0)
    modes["pose_ty"] = rel(PRIOR["pose"] * g1)
    modes["pose_az"] = rel(PRIOR["pose"] * (st.cx * g1 - st.cy * g0))
    dil = 0.513
    u = st.world_dirs(st.cx.ravel(), st.cy.ravel())
    tanw = (np.hypot(u[:, 0], u[:, 1]) / np.clip(u[:, 2], 1e-6, None)).reshape(rr.shape)
    ph = np.arctan2(u[:, 0], u[:, 1]).reshape(rr.shape)
    amp = PRIOR["dip"] * dil * tanw / 0.5
    modes["dip_c"], modes["dip_s"] = amp * np.cos(ph), amp * np.sin(ph)
    return modes


def z_station(mu, rr, X, thdet, t, case, modes=None, thmax=None, frac=None):
    """Matched-filter z of one station at live time t [s], a = 1."""
    m = (rr * t >= MIN_COUNTS) & (thdet <= (THDET_MAX if thmax is None else thmax)) & (X >= XLO) & (X <= XHI)
    s = (mu * t)[m]; n = (rr * t)[m]
    if case == "stat":
        return float(math.sqrt(np.sum(s * s / n)))
    if case == "diag4":
        d = n + (DIAG4 * n) ** 2
        return float(math.sqrt(np.sum(s * s / d)))
    if case == "poly":
        d = n + (frac * n) ** 2
        return float(math.sqrt(np.sum(s * s / d)))
    d = n + (DIAG_LIDAR * n) ** 2
    U = np.stack([n * modes[k][m] for k in modes], axis=1)        # counts-space modes
    Dinv = 1.0 / d
    # Woodbury: C^-1 = D^-1 - D^-1 U (I + U^T D^-1 U)^-1 U^T D^-1
    A = np.eye(U.shape[1]) + U.T @ (Dinv[:, None] * U)
    v = Dinv * s; w = U.T @ v
    return float(math.sqrt(max(s @ v - w @ np.linalg.solve(A, w), 0.0)))


def joint_z(zs, zf, rho=0.0):
    """Joint z for stations with stat-only z (zs) and floored z (zf) [a=1 units];
    floor variance f_i = 1/zf^2 - 1/zs^2 correlated by rho between stations;
    rho = 0 reduces to sqrt(sum zf^2)."""
    zs = np.asarray(zs, float); zf = np.asarray(zf, float)
    sv = 1.0 / zs ** 2; fv = np.clip(1.0 / zf ** 2 - sv, 0.0, None)
    if rho == 0.0 or len(zs) == 1:
        return float(math.sqrt(np.sum(zf ** 2)))
    sq = np.sqrt(fv)
    Sig = np.diag(sv) + (1 - rho) * np.diag(fv) + rho * np.outer(sq, sq)
    # best linear unbiased combination with NON-NEGATIVE weights (a shared floor
    # of fixed relative size must not be cancelled by negative weights, which
    # would assume the error patterns are exactly proportional between stations)
    n, best = len(zs), 0.0
    for mask in range(1, 2 ** n):
        idx = [i for i in range(n) if mask >> i & 1]
        S = Sig[np.ix_(idx, idx)]; w = np.linalg.solve(S, np.ones(len(idx)))
        if np.all(w > 0):
            best = max(best, float(np.ones(len(idx)) @ w))
    return float(math.sqrt(best))


def lmin(zs, sizes, thr):
    """Smallest L with z >= thr by log-log interpolation; '<min' / '>max' flags."""
    zs = np.asarray(zs, float); L = np.asarray(sizes, float)
    if zs[0] >= thr:
        return float(L[0]), "<"
    if zs[-1] < thr:
        return float(L[-1]), ">"
    i = int(np.argmax(zs >= thr))
    f = (math.log(thr) - math.log(zs[i - 1])) / (math.log(zs[i]) - math.log(zs[i - 1]))
    return float(math.exp(math.log(L[i - 1]) + f * (math.log(L[i]) - math.log(L[i - 1])))), ""


def _load():
    d = np.load(os.path.join(ROOT, "runs/E10_capability/templates.npz"))
    from surrogate.geometry import Station as SG
    sys.path.insert(0, os.path.join(ROOT, "runs/E10_design"))
    import e10_core as ec
    import e07_void_anchor as eva
    geo, org, data, modes = {}, {}, {}, {}
    for sid in STATIONS:
        kv = eva.read_cfg(ec.STATIONS[sid])
        tdir = float(kv.get("det_tilt_dir", 1))
        geo[sid] = SG(origin=(0, 0, 0), azimuth_deg=float(kv["det_azimuth_y_deg"]),
                      tilt_deg=float(kv.get("det_tilt_deg", 0.0)), tilt_dir=1 if tdir >= 0 else -1,
                      bin_deg=3.0, tan_max=1.5, name=sid)
        org[sid] = np.array([float(kv["origin_x"]), float(kv["origin_y"]), float(kv["origin_z"])]) - ec.COMMITTED_ITM
        rr, X = d[f"{sid}/rreco"], d[f"{sid}/X"]
        th = np.degrees(np.arctan(np.hypot(d[f"{sid}/tx"], d[f"{sid}/ty"])))
        data[sid] = dict(rr=rr, X=X, th=th)
        modes[sid] = nuisance_modes(geo[sid], rr, X)
    return d, geo, org, data, modes


def compute(thmax):
    d, geo, org, data, modes = _load()
    sizes = list(d["sizes"]); inv = {v: k for k, v in SHORT.items()}
    res = []
    for dk in ("D0", "D05"):
        for lay, members in {**LAYOUTS, **SEQ}.items():
            seq = lay.endswith("seq")
            for tk, T in TS.items():
                t = T / len(members) if seq else T
                # per-station z at a=1, per size, per floor base
                Z = {c: [[z_station(d[f"{inv[m]}/{dk}/{L:g}"], data[inv[m]]["rr"], data[inv[m]]["X"],
                                    data[inv[m]]["th"], t, c, modes[inv[m]], thmax, POLY_FLOOR[m])
                          for m in members] for L in sizes] for c in BASES}
                variants = [(c, c, 0.0) for c in BASES]
                if len(members) > 1:
                    variants += [(c + suf, c, r) for c in BASES[1:] for suf, r in RHOS]
                for name, base, rho in variants:
                    comb = lambda av: [joint_z([a * z for a, z in zip(av, Z["stat"][i])],
                                               [a * z for a, z in zip(av, Z[base][i])], rho)
                                       for i in range(len(sizes))]
                    zL = comb([1.0] * len(members))
                    rec = dict(layout=lay, T=tk, D=dk, case=name, z_unit=zL)
                    scen = [("nom", [A_NOM] * len(members)), ("lo", [A_NOM * (1 - SCALE_NUIS)] * len(members)),
                            ("hi", [A_NOM * (1 + SCALE_NUIS)] * len(members)),
                            ("aj", [A_JOINT] * len(members)), ("pv", [A_PV[m] for m in members])]
                    for nm, av in scen:
                        zs = comb(av)
                        rec[f"z_{nm}"] = zs
                        for thr in (3, 5):
                            v, fl = lmin(zs, sizes, thr)
                            rec[f"L{thr}_{nm}"] = v; rec[f"flag{thr}_{nm}"] = fl
                    res.append(rec)
    return res


def view_fisher(mu, rr, X, th, t, case, thmax):
    """Fisher info for (a, tx0, ty0) of one view (unpaired data, template on r0
    background), amplitude profiled; returns 2x2 Fisher for the centroid in tan."""
    from scipy.ndimage import shift as ndshift
    m = (rr * t >= MIN_COUNTS) & (th <= thmax) & (X >= XLO) & (X <= XHI)
    s = A_NOM * mu * t; n = rr * t
    var = n + s
    if case == "diag4":
        var = var + (DIAG4 * n) ** 2
    h = 0.25
    dsx = (ndshift(s, (h, 0), order=3) - ndshift(s, (-h, 0), order=3)) / (2 * h)
    dsy = (ndshift(s, (0, h), order=3) - ndshift(s, (0, -h), order=3)) / (2 * h)
    # shift(s, +h) moves the image to +index; derivative of s wrt position is -d/dindex
    cols = [s / A_NOM, -dsx, -dsy]
    F = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            F[i, j] = np.sum(cols[i][m] * cols[j][m] / var[m])
    Fp = F[1:, 1:] - np.outer(F[1:, 0], F[0, 1:]) / F[0, 0]
    return Fp   # per (bin index)^2; converted to tan by caller


def localisation(thmax, Ls=(1.5, 2.0, 3.0, 4.0)):
    d, geo, org, data, modes = _load()
    inv = {v: k for k, v in SHORT.items()}
    tbin = geo[STATIONS[0]].edges[1] - geo[STATIONS[0]].edges[0]
    out = []
    for lay in ("sw+T06", "sw+T06+T10"):
        for L in Ls:
            for tk, T in TS.items():
                for case in ("stat", "diag4"):
                    F3 = np.zeros((3, 3)); views = []
                    for m in LAYOUTS[lay]:
                        sid = inv[m]
                        mu = d[f"{sid}/D0/{L:g}"]
                        Fi = view_fisher(mu, data[sid]["rr"], data[sid]["X"], data[sid]["th"], T, case, thmax) / tbin ** 2
                        # Jacobian d(tx,ty)/d(x,y,z) at the void position
                        x0 = VOID - org[sid]; G = np.zeros((2, 3)); e = 1e-3
                        for k in range(3):
                            dx = np.zeros(3); dx[k] = e
                            a_ = np.array(geo[sid].local_slopes(x0 + dx)); b_ = np.array(geo[sid].local_slopes(x0 - dx))
                            G[:, k] = (a_ - b_) / (2 * e)
                        F3 += G.T @ Fi @ G
                        ev = np.linalg.eigvalsh(np.linalg.inv(Fi))
                        views.append(float(np.degrees(np.arctan(np.sqrt(ev.max())))))
                    try:
                        cov = np.linalg.inv(F3)
                        sz, s3 = float(math.sqrt(cov[2, 2])), float(math.sqrt(np.trace(cov)))
                    except np.linalg.LinAlgError:
                        sz = s3 = float("nan")
                    out.append(dict(layout=lay, L=L, T=tk, case=case, sigma_z=sz, sigma_3d=s3,
                                    view_sigma_deg_major=views))
    return out


def fisher_crosscheck(thmax):
    """Fisher (unpaired, stat-only) sigma_z at the REAL Geant4 live times of each view,
    versus the paired Geant4 sigma_maj / sigma_up (joint.json triangulation_template_ref)."""
    d, geo, org, data, modes = _load()
    inv = {v: k for k, v in SHORT.items()}
    J = json.load(open(os.path.join(ROOT, "runs/E10_stage2_analysis/joint.json")))
    live, tri = J["live_time_days"], J["triangulation_template_ref"]
    tbin = geo[STATIONS[0]].edges[1] - geo[STATIONS[0]].edges[0]
    out = []
    for key, rec in tri.items():
        Ls, lay = key.split("_", 1); L = float(Ls[1:]); views = rec["views"]
        F3 = np.zeros((3, 3)); days = []
        for m in views:
            sid = inv[m]; td = live[m][f"L{int(L)}"]; days.append(td)
            Fi = view_fisher(d[f"{sid}/D0/{L:g}"], data[sid]["rr"], data[sid]["X"], data[sid]["th"],
                             td * 86400.0, "stat", thmax) / tbin ** 2
            x0 = VOID - org[sid]; G = np.zeros((2, 3)); e = 1e-3
            for k in range(3):
                dx = np.zeros(3); dx[k] = e
                G[:, k] = (np.array(geo[sid].local_slopes(x0 + dx)) - np.array(geo[sid].local_slopes(x0 - dx))) / (2 * e)
            F3 += G.T @ Fi @ G
        cov = np.linalg.inv(F3)
        out.append(dict(L=L, layout=lay, live_days=days, fisher_sigma_z=float(math.sqrt(cov[2, 2])),
                        paired_sigma_up=rec["sigma_dz_up_m"], paired_sigma_major=rec["sigma_major_m"],
                        ratio=float(math.sqrt(cov[2, 2])) / rec["sigma_dz_up_m"]))
    return out


def run():
    sizes = list(np.load(os.path.join(ROOT, "runs/E10_capability/templates.npz"))["sizes"])
    r40, r36 = compute(THDET_MAX), compute(36.0)
    g = lambda R, l, c: next(r for r in R if (r["layout"], r["T"], r["D"], r["case"]) == (l, "90d", "D0", c))["L3_nom"]
    cmp = {}
    for l in ("sw+T06", "sw+T06+T10"):
        for c in ("stat", "e04", "diag4"):
            cmp[f"{l}/{c}"] = dict(th40_5=g(r40, l, c), th36=g(r36, l, c), rel=g(r36, l, c) / g(r40, l, c) - 1)
    primary = 36.0 if max(abs(v["rel"]) for v in cmp.values()) > 0.03 else THDET_MAX
    R = r36 if primary == 36.0 else r40
    loc = localisation(primary)
    json.dump(dict(sizes=sizes, a_nom=A_NOM, K_sigma_deg=float(np.load(os.path.join(ROOT, "runs/E10_capability/templates.npz"))["K_sigma_deg"]),
                   thdet_max_primary=primary, results=R, results_th40_5=r40, results_th36=r36, th_compare_90d_D0=cmp,
                   localisation=loc, fisher_crosscheck=fisher_crosscheck(primary)),
              open(os.path.join(ROOT, "runs/E10_capability/capability.json"), "w"), indent=1)
    print("primary thdet max", primary, {k: round(v["rel"], 3) for k, v in cmp.items()})


def _cell(r, key="L3_nom", fl="flag3_nom"):
    v = r[key]
    return (f"<{SIZES[0]:g}" if r[fl] == "<" else ">4.0" if r[fl] == ">" else f"{v:.2f}")


def _get(res, **kw):
    return next(r for r in res if all(r[k] == v for k, v in kw.items()))


def figure(res):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import NullLocator, FixedLocator, NullFormatter
    from matplotlib.lines import Line2D
    xs = [30, 90, 365.25]; cols = ["tab:blue", "tab:orange", "tab:green"]
    STY = (("stat", "-"), ("e04", "-."), ("diag4", "--"))
    fig, axs = plt.subplots(1, 2, figsize=(10, 5.2), sharey=True, gridspec_kw=dict(width_ratios=[3, 1.8]))
    def draw(ax, lays, colors):
        for lay, c in zip(lays, colors):
            for case, ls in STY:
                y = [_get(res, layout=lay, T=t, D="D0", case=case)["L3_nom"] for t in TS]
                ax.plot(xs, y, ls, color=c, marker="o", ms=3.5, lw=1.4)
        ax.set_xscale("log"); ax.xaxis.set_major_locator(FixedLocator(xs))
        ax.xaxis.set_minor_locator(NullLocator()); ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_xticklabels(["30 d", "90 d", "1 yr"]); ax.grid(alpha=0.3)
    draw(axs[0], ["sw", "sw+T06", "sw+T06+T10"], cols)
    draw(axs[1], ["sw+T06 seq", "sw+T06+T10 seq"], ["tab:red", "tab:purple"])
    axs[0].set_xlabel("Live time per detector (all detectors simultaneous)")
    axs[1].set_xlabel("Total live time T (split equally between detectors)")
    axs[0].set_ylabel("L_min at 3\u03c3 [m] (air void)")
    axs[0].set_title("Smallest detectable void vs exposure", fontsize=10)
    axs[1].set_title("Sequential (one detector, T split)", fontsize=10)
    h1 = [Line2D([], [], color=c, label=l) for c, l in zip(cols, ["sw", "sw+T06", "sw+T06+T10 (3 stations)"])]
    h1 += [Line2D([], [], color=c, label=l) for c, l in zip(["tab:red", "tab:purple"], ["sw+T06 seq", "3 stations seq"])]
    h2 = [Line2D([], [], color="k", ls=ls, label=l) for (_, ls), l in
          zip(STY, ["floor: stat-only", "floor: E04 (provisional)", "floor: diag4 (4 % per 3 deg bin)"])]
    fig.legend(handles=h1 + h2, loc="lower center", ncol=4, fontsize=8, frameon=False)
    fig.text(0.5, 0.115, "fast model, D = 0, a = 1.107 (Geant4 joint 1.243 gives L_min about 4 % lower); diag4 is floor-limited and depends on the 3 deg bin size",
             fontsize=7, ha="center")
    fig.tight_layout(rect=(0, 0.16, 1, 1))
    out = os.path.join(ROOT, "reports/figures/E10_Lmin_vs_T.png")
    fig.savefig(out, dpi=150); return out


FLOORS = ("stat", "e04", "poly", "diag4")


def _br(res, lay, T, dk="D0", key="L3_nom", fl="flag3_nom", case_sfx=""):
    return " / ".join(_cell(_get(res, layout=lay, T=T, D=dk, case=c + (case_sfx if c != "stat" else "")), key, fl) for c in FLOORS)


def report():
    J = json.load(open(os.path.join(ROOT, "runs/E10_capability/capability.json")))
    res = J["results"]; lays = list(LAYOUTS) + list(SEQ)
    figure(res)
    L = []
    def table(dk, title):
        L.append(title)
        L.append("| layout | 30 d | 90 d | 1 yr |")
        L.append("|---|---|---|---|")
        for lay in lays:
            L.append(f"| {lay} | " + " | ".join(_br(res, lay, t, dk) for t in TS) + " |")
        L.append("")
    g1 = lambda lay, T, c, k="L3_nom": _get(res, layout=lay, T=T, D="D0", case=c)[k]
    L += ["# E10 capability (fast model, no Geant4): L_min of a cube void, 1-3 stations", "",
          f"Code `tools/analysis/e10_capability.py` (test `tests/test_e10_capability.py`); numbers `runs/E10_capability/capability.json` "
          f"(full joint z(L) per layout x T x D x floor), figure `reports/figures/E10_Lmin_vs_T.png`. Record `E10_capability` (corrected, latest) in `experiments/results.jsonl`.", "",
          "## Headline: L_min is a bracket set by the floor model, not a single number",
          f"Two-station sw+T06, 3 sigma, D = 0, a = 1.107: 90 d stat-only {g1('sw+T06','90d','stat'):.2f} / E04 {g1('sw+T06','90d','e04'):.2f} / "
          f"detrended-poly {g1('sw+T06','90d','poly'):.2f} / diag4 {g1('sw+T06','90d','diag4'):.2f} m; "
          f"1 yr {g1('sw+T06','1yr','stat'):.2f} / {g1('sw+T06','1yr','e04'):.2f} / {g1('sw+T06','1yr','poly'):.2f} / {g1('sw+T06','1yr','diag4'):.2f} m. "
          f"Under diag4 90 d -> 1 yr gains only {100*(1-g1('sw+T06','1yr','diag4')/g1('sw+T06','90d','diag4')):.1f} % (floor-limited: exposure beyond ~30 d does not help). "
          "Quote the bracket, not one floor.", "",
          "## Method",
          f"- Void at committed (4.125, 3.125, 14.5) m, yaw 61 deg; stations sw_stairs_15m_az61, T06_along_t0, T10_along_t45m. Templates K(M(r0(R-1))) with S(X) v2.",
          f"- K, M measured on the keyed sigma_add 3.53 mm Stage-2 sw null (K = {J['K_sigma_deg']:.2f} deg smeared; standard 2.35); applied to all stations (same detector).",
          f"- Targeted matched filter, z^2 = s^T C^-1 s, s = a mu t; bins with null >= 5 counts, theta_det <= 40.5, X in 58.1-119.4 m.w.e. Tables use a = {J['a_nom']} (the earlier sw-only reference) unless stated; see the a = 1.243 section.",
          "- Acceptance: the capability analysis keeps the 40.5 deg cut; restricting to 36 deg changes L_min by < 0.4 % (section below), so the Geant4-side 36 deg restriction does not affect these numbers.",
          "- Floors (each a model choice, none is the truth):",
          "  - stat: Poisson only.",
          "  - E04 (PROVISIONAL): smooth-scenario nuisances #1 norm, #2 spectrum, #3 density, #6 pose (tx, ty, rotation 0.5 deg), #7 sky dipole profiled with Gaussian priors + #5 LiDAR as 0.6 % diagonal; #4 inhomogeneity not included.",
          "  - diag4: 4 % rms per-bin floor added on the diagonal (sw_stairs closure rms). NOT a physical 'uncorrelated per-bin' error: the measured residual is mostly smooth (low-order polynomial in tan_x, tan_y fits reduce the rms sw 4.2 -> 2.3-2.6 %, T06(<36) 5.4 -> 1.1-1.5 %, T10 4.6 -> 3.4 %). A smooth residual is partly absorbed by the nuisances, so diag4 is pessimistic in that respect; its value also depends on the 3 deg bin size (finer bins at fixed % floor weigh the floor more per count).",
          "  - poly: same diagonal form, but with the rms of the polynomial-detrended residual per view (sw 2.5 %, T06 1.3 %, T10 3.4 %; from the reviewer fits `runs/E10_review/chk3.py`), i.e. a floor for the part of the residual that a smooth nuisance cannot absorb.",
          "  - Caveat common to all floors: T06's smooth residual PROJECTS onto the void template (raw a_bias = +0.45 +- 0.14 at L3, +0.21 +- 0.07 at L4; sw and T10 consistent with 0; `runs/E10_review/chk3.py`). A template-correlated floor is therefore not conservative there: a per-bin diagonal floor does not model a bias that mimics the signal.",
          "- Station combination: default floors uncorrelated between stations (z_joint^2 = sum z_i^2). Correlation sensitivity below.",
          "- Scale nuisance +-10 % multiplies a (z is linear in a); band in the table below and in the json (`*_lo/_hi`).",
          f"- Size grid {SIZES} m; L_min by log-log interpolation of z(L); '<0.5' / '>4.0' = outside grid. Simultaneous = each detector live T; 'seq' = one detector, T split equally.", ""]
    table("D0", "## L_min(3 sigma) [m], D = 0 (air), a = 1.107; cells = stat / E04 / poly / diag4")
    table("D05", "## L_min(3 sigma) [m], D = 0.5 D_rock, a = 1.107; cells = stat / E04 / poly / diag4")
    L += ["## Effect of a (Geant4 amplitude), D = 0, 3 sigma, 90 d and 1 yr; cells = stat / E04 / poly / diag4",
          "Geant4 joint a = 1.243 +- 0.080 (stat; thdet < 36, common a over 8 terms; per view sw 1.167, T06 1.148, T10 1.499 +- 0.161, view consistency p = 0.16, so T10's high a is not significant). The 1.107 tables are conservative by about 4 % in L_min. The common-a error is statistical; the template-model systematic is shared across views.",
          "| layout | T | a = 1.107 (tables) | a = 1.243 joint | per-view a |", "|---|---|---|---|---|"]
    for lay in ("sw", "sw+T06", "sw+T06+T10"):
        for t in ("90d", "1yr"):
            L.append(f"| {lay} | {t} | {_br(res, lay, t)} | {_br(res, lay, t, key='L3_aj', fl='flag3_aj')} | {_br(res, lay, t, key='L3_pv', fl='flag3_pv')} |")
    L += ["", "## Inter-station floor correlation rho (M4), D = 0, 3 sigma, a = 1.107; cells = rho 0 / 0.5 / 1",
          "Shared S(X)/spectrum model error would correlate the floors. Floor variance per station in amplitude units f_i = 1/z_floor^2 - 1/z_stat^2, correlated by rho; combination with non-negative weights (no cancellation of a shared floor). The Geant4 residuals differ per view (sw X-trend, T06 acceptance edge, T10 none), which supports rho < 1 only weakly. 'gain' = 1 - L_min(sw+T06)/min(L_min(sw), L_min(T06)).",
          "| floor | T | sw | T06 | sw+T06 (rho 0 / 0.5 / 1) | gain rho 0 / 0.5 / 1 | 3 stations (rho 0 / 0.5 / 1) |", "|---|---|---|---|---|---|---|"]
    corr = {}
    for c in ("e04", "poly", "diag4"):
        for t in ("90d", "1yr"):
            sg = g1("sw", t, c); tg = g1("T06", t, c)
            two = [g1("sw+T06", t, c + sf) for sf in ("", "_rho05", "_rho1")]
            thr = [g1("sw+T06+T10", t, c + sf) for sf in ("", "_rho05", "_rho1")]
            gn = [1 - v / min(sg, tg) for v in two]; corr[f"{c}/{t}"] = dict(two=two, gain=gn, three=thr)
            L.append(f"| {c} | {t} | {sg:.2f} | {tg:.2f} | " + " / ".join(f"{v:.2f}" for v in two) + " | " +
                     " / ".join(f"{100*v:.0f} %" for v in gn) + " | " + " / ".join(f"{v:.2f}" for v in thr) + " |")
    L += ["", "## 5 sigma and E04 columns, D = 0, simultaneous layouts [m]",
          "| layout | E04 3s 30 d | 90 d | 1 yr | 5s stat 90 d | 5s E04 90 d | 5s poly 90 d | 5s diag4 90 d |", "|---|---|---|---|---|---|---|---|"]
    for lay in list(LAYOUTS):
        g = lambda t, c, k="L3_nom", f="flag3_nom": _cell(_get(res, layout=lay, T=t, D="D0", case=c), k, f)
        L.append(f"| {lay} | {g('30d','e04')} | {g('90d','e04')} | {g('1yr','e04')} | " +
                 " | ".join(g('90d', c, 'L5_nom', 'flag5_nom') for c in ("stat", "e04", "poly", "diag4")) + " |")
    L += ["", "## Scale nuisance (+-10 % on a): L_min(3s) [m] as hi-a / nominal / lo-a, D = 0, 90 d"]
    for lay in ("sw", "sw+T06", "sw+T06+T10"):
        L.append(f"- {lay}: " + "; ".join(
            f"{c} {_cell(_get(res, layout=lay, T='90d', D='D0', case=c), 'L3_hi', 'flag3_hi')}/"
            f"{_cell(_get(res, layout=lay, T='90d', D='D0', case=c))}/"
            f"{_cell(_get(res, layout=lay, T='90d', D='D0', case=c), 'L3_lo', 'flag3_lo')}" for c in FLOORS))
    L += ["", "## Marginal gain of the 3rd station (T10 added to sw+T06), 90 d, L_min(3s), stop criterion gain < 10 %",
          "'pv' = per-view Geant4 a (sw 1.167, T06 1.148, T10 1.499); nominal a = 1.107 otherwise. rho1 = fully correlated floor between stations.",
          "| D | floor | sw+T06 | sw+T06+T10 | gain (a 1.107) | gain (per-view a) |", "|---|---|---|---|---|---|"]
    gains = {}
    for dk in ("D0", "D05"):
        for c in ("stat", "e04", "poly", "diag4", "poly_rho1", "diag4_rho1"):
            a = _get(res, layout="sw+T06", T="90d", D=dk, case=c); b = _get(res, layout="sw+T06+T10", T="90d", D=dk, case=c)
            gn = (a["L3_nom"] - b["L3_nom"]) / a["L3_nom"]; gp = (a["L3_pv"] - b["L3_pv"]) / a["L3_pv"]
            gains[f"{dk}/{c}"] = max(gn, gp)
            L.append(f"| {dk} | {c} | {_cell(a)} | {_cell(b)} | {100*gn:.1f} % | {100*gp:.1f} % |")
    cmpd = J["th_compare_90d_D0"]
    L += ["", f"## Acceptance cut theta_det < 36 deg (Geant4: A4 under-predicts T06 null up to +47 % at 44-46 deg); primary cut = {J['thdet_max_primary']} deg"]
    for lay in ("sw+T06", "sw+T06+T10"):
        L.append(f"- {lay}, L_min(3s) 90 d D=0, cut 40.5 -> 36: " + "; ".join(
            f"{c} {cmpd[f'{lay}/{c}']['th40_5']:.3f} -> {cmpd[f'{lay}/{c}']['th36']:.3f} ({100*cmpd[f'{lay}/{c}']['rel']:+.1f} %)" for c in ("stat", "e04", "diag4")))
    L.append("Change < 0.4 % everywhere (the void views are at theta_det 20-35 deg), so the capability analysis keeps the 40.5 deg acceptance; the 36 deg set is in the json (`results_th36`).")
    L += ["", "## 3D localisation, deployment-scale (fast model, unpaired data, D = 0): sigma_z / sigma_3D [m], stat-only ; diag4",
          "STATISTICAL-ONLY and ASYMPTOTIC (Fisher, valid for z >> 1) numbers. They omit the 0.3-0.4 m template-vs-R^T centroid shift, the +0.19 +- 0.11 m residual vertical offset and the T10 ty +2.6 sigma offset of the Geant4 centroids, so a model-centroid systematic of >= 0.2-0.4 m is NOT included; do not read the 0.05-0.2 m entries as deployment accuracy. Fisher info of the template position (a profiled) on the r0 background, per view; triangulated with the station-to-void Jacobians (committed frame, z vertical); rigid image shift on 3 deg bins. Unpaired data: the paired Geant4 analysis is ~2x tighter (below).",
          "| layout, L [m] | 30 d | 90 d | 1 yr |", "|---|---|---|---|"]
    for lay in ("sw+T06", "sw+T06+T10"):
        for Lc in (1.5, 2.0, 3.0, 4.0):
            row = []
            for t in TS:
                q = {c: next(r for r in J["localisation"] if (r["layout"], r["L"], r["T"], r["case"]) == (lay, Lc, t, c)) for c in ("stat", "diag4")}
                row.append(f"{q['stat']['sigma_z']:.2f}/{q['stat']['sigma_3d']:.2f} ; {q['diag4']['sigma_z']:.2f}/{q['diag4']['sigma_3d']:.2f}")
            L.append(f"| {lay}, {Lc:g} | " + " | ".join(row) + " |")
    L += ["", "## Fisher vs paired Geant4 sigma_dz at the real Geant4 live times (M5)",
          "Fisher (unpaired, stat-only, a = 1.107, fast templates) evaluated at each view's real live time (`joint.json: live_time_days`) vs the paired Geant4 sigma_dz (up) from `triangulation_template_ref`. The ratio ~2 is the amplitude gain of pairing (the paired analysis cancels the null fluctuation; the unpaired Fisher carries it). Ratios 2.4-3.2 (L2; pairs containing T10 at the short 4.4 m sw+T10 baseline) are larger than 2; the reason (weak asymptotics at small z, or view-specific null noise) was not investigated.",
          "| L | views | live days | Fisher sigma_z [m] | paired sigma_up [m] | Fisher / paired |", "|---|---|---|---|---|---|"]
    for r in J["fisher_crosscheck"]:
        L.append(f"| {r['L']:g} | {r['layout']} | {' / '.join(f'{x:.2f}' for x in r['live_days'])} | {r['fisher_sigma_z']:.2f} | {r['paired_sigma_up']:.2f} | {r['ratio']:.2f} |")
    mx = max(gains.values())
    per = {c: max(v for k, v in gains.items() if k.endswith("/" + c)) for c in ("stat", "e04", "poly", "diag4", "poly_rho1", "diag4_rho1")}
    L += ["", "Verdict (3rd station): max gain per floor (D0/D05, nominal or per-view a): " + ", ".join(f"{c} {100*v:.1f} %" for c, v in per.items()) +
          (" -> < 10 % under every floor: stop at 2 stations on the capability criterion." if mx < 0.10 else f" -> >= 10 % in some case ({100*mx:.1f} %), see table."),
          "Caveats: surrogate only; floors are model choices (bracket); the per-view a of T10 (1.499) is not significantly different from the others (p = 0.16); T06 residual projects on the template (above)."]
    L.append("")
    open(os.path.join(ROOT, "experiments/reviews/E10_capability.md"), "w").write("\n".join(L) + "\n")
    json.dump(dict(gains=gains, corr=corr), open(os.path.join(ROOT, "runs/E10_capability/report_summary.json"), "w"), indent=1)
    print("\n".join(L)); return gains


if __name__ == "__main__":
    {"templates": templates, "run": run, "report": report}[sys.argv[1]]()

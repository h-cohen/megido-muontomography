#!/usr/bin/env python3
"""Survival S(X, cos theta) fitted to the Geant4 null, with CSDA comparison.

The measured null gives, per (theta, phi) bin, the ratio of the detected rate
to the analytic prediction ``disk * flux * P_geom * S_CSDA(X)`` (the
``survival_vs_opacity.npz`` delivered with E02).  Their product is the
absolute survival ``S(X)`` (counting the MIP/digitisation efficiency).

Two models are fitted and reported:

* ``csda``: ``k * S_CSDA(X, cos 15 deg)``, one free normalisation;
* ``power``/``quad``: a smooth monotone fit ``log S = a + b u [+ c u^2]
  + g (cos theta - cos theta_0)`` in ``u = log(X / X0)``, with the intrinsic
  scatter added when the reduced chi2 exceeds one.

The ``cos theta`` term is a detector-efficiency nuisance: it is measured in
the E02 detector and cancels exactly in every void survival ratio, so it does
not enter the template.

**Valid X range.**  S is fitted to the null survival table, and the range is
whatever that table supports: the E02 table (v1, the default path) spans
``58.1-105.8 m.w.e.``  The E03 null60 extension (v2, task 43, built by
``tools/analysis/e03_null60.py``) adds the null60 high-opacity tail and its
realised range is written to ``runs/E03_null60/analysis/S_fit_v2.json``.  There
is **no Geant4 data outside the fitted range**: long-path cells (theta -> 60
deg needs 130-250 m.w.e.) are pure extrapolation of the CSDA-shaped fit and
must not be quoted.  The API states this explicitly:

* :attr:`SurvivalModel.valid_range` (m.w.e.);
* :meth:`SurvivalModel.check_range` -> counts/fraction outside, used by
  :func:`surrogate.model.void_template` and reported in every template;
* ``SurvivalModel(..., strict=True)`` raises ``ValueError`` when evaluated
  outside the range (use for gated/E03 production), and the default
  (``strict=False``) flags instead of raising;
* :meth:`SurvivalModel.source` labels each X ``geant4-fit``/``extrapolated``.
"""

from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "tools/analysis"))

import e01_maps as em  # noqa: E402

E_MIN_GEV = 7.4499
COS_REF = 0.95
__all__ = ["SurvivalModel", "fit_survival", "csda_survival"]


def csda_survival(x_mwe, cos_theta=COS_REF, e_min_gev=E_MIN_GEV):
    """CSDA survival (flux above the range threshold) at slant opacity X."""
    x = np.atleast_1d(np.asarray(x_mwe, float)) * 100.0     # m.w.e. -> g/cm2
    c = np.broadcast_to(np.asarray(cos_theta, float), x.shape)
    out = np.zeros(x.shape)
    for k in np.unique(c):
        m = c == k
        out[m] = np.ravel(em.survival_probability(
            x[m], np.full(int(m.sum()), float(k)), e_min_gev=e_min_gev))
    return out


class SurvivalModel:
    """Monotone survival curve S(X) [Hz per (flux * acceptance)]."""

    def __init__(self, kind, params, x_min, x_max, n_points, scatter,
                 csda_k=None, strict=False):
        self.kind = kind
        self.params = dict(params)
        self.x_min = float(x_min)
        self.x_max = float(x_max)
        self.n_points = int(n_points)
        self.scatter = float(scatter)
        self.csda_k = csda_k
        self.strict = bool(strict)

    @classmethod
    def from_dict(cls, d, strict=False):
        """Rebuild a model from a saved fit (``to_dict()``) or fit info dict.

        Accepts either the ``SurvivalModel.to_dict()`` payload or the
        surrounding ``fit`` block of a fit JSON, so a versioned fit
        (``runs/E03_null60/analysis/S_fit_v2.json``) can be loaded without
        refitting.
        """
        f = d.get("fit", d)
        return cls(f["kind"], f["params"], f["x_range_mwe"][0],
                   f["x_range_mwe"][1], f["n_points"], f["log_error_scale"],
                   csda_k=f.get("csda_k"), strict=strict)

    @property
    def valid_range(self):
        """X range [m.w.e.] over which S is constrained by Geant4 data."""
        return (self.x_min, self.x_max)

    def __call__(self, x_mwe, cos_theta=COS_REF, strict=None):
        x = np.atleast_1d(np.asarray(x_mwe, float))
        if (self.strict if strict is None else strict):
            bad = (x < self.x_min) | (x > self.x_max)
            if bad.any():
                raise ValueError(
                    "S(X) evaluated outside its valid range "
                    f"[{self.x_min:.1f}, {self.x_max:.1f}] m.w.e. at "
                    f"X={np.unique(x[bad])[:5]} (x{int(bad.sum())} values); "
                    "pass strict=False to extrapolate with a flag")
        xc = np.maximum(x, 1e-9)
        if self.kind == "csda":
            return self.csda_k * csda_survival(xc, cos_theta)
        u = np.log(xc / self.params["x0"])
        a, b = self.params["a"], self.params["b"]
        c = self.params.get("c", 0.0)
        g = self.params.get("g", 0.0)
        ct = np.broadcast_to(np.asarray(cos_theta, float), x.shape)
        return np.exp(a + b * u + c * u * u + g * (ct - self.params["ct0"]))

    def source(self, x_mwe):
        x = np.atleast_1d(np.asarray(x_mwe, float))
        return np.where((x >= self.x_min) & (x <= self.x_max),
                        "geant4-fit", "extrapolated")

    def check_range(self, x_mwe, dx_removed=None, warn_fraction=0.0):
        """Counts and fraction of X (and X - dX) outside the valid range.

        ``warn_fraction`` > 0 makes the check raise when a larger fraction is
        outside; the caller can then still choose ``strict=False``.
        """
        x = np.asarray(x_mwe, float).ravel()
        d = (None if dx_removed is None
             else np.clip(np.asarray(dx_removed, float).ravel(), 0.0, None))
        below = int(np.sum(x < self.x_min))
        above = int(np.sum(x > self.x_max))
        n = int(x.size)
        if d is not None:
            xd = x - d
            below += int(np.sum(xd < self.x_min))
            above += int(np.sum(xd > self.x_max))
            n += int(xd.size)
        frac = (below + above) / max(n, 1)
        out = {"x_valid_mwe": [self.x_min, self.x_max],
               "n_evaluated": n, "n_below": below, "n_above": above,
               "outside_fraction": float(frac),
               "status": "extrapolated" if frac > 0 else "in-range"}
        if warn_fraction and frac > warn_fraction:
            raise ValueError(f"S(X) extrapolated in {100 * frac:.1f} % of the "
                             f"evaluations (limit {100 * warn_fraction:.1f} %); "
                             f"valid range {out['x_valid_mwe']}")
        return out

    def ratio(self, x_rock, dx_removed, cos_theta=COS_REF):
        """S(X - dX)/S(X), with dX clipped to X (no negative opacity)."""
        x = np.asarray(x_rock, float)
        d = np.clip(np.asarray(dx_removed, float), 0.0, np.maximum(x, 0.0))
        return (self(x - d, cos_theta) /
                np.maximum(self(x, cos_theta), 1e-300))

    def to_dict(self):
        return {"kind": self.kind, "params": self.params,
                "x_range_mwe": [self.x_min, self.x_max],
                "x_valid_mwe": [self.x_min, self.x_max],
                "n_points": self.n_points, "log_error_scale": self.scatter,
                "csda_k": self.csda_k, "strict": self.strict,
                "extrapolation_policy": "outside x_valid_mwe S extrapolates the "
                                        "CSDA-shaped fit; strict=True raises, "
                                        "the default flags, check_range() "
                                        "reports the outside fraction",
                "cos_theta_ref": COS_REF, "e_min_gev": E_MIN_GEV,
                "note": "S includes the constant MIP/digitisation efficiency "
                        "and a cos-theta efficiency nuisance; both cancel in "
                        "the void survival ratios"}


def _design(u, dc, degree, theta_term=True):
    cols = [np.ones_like(u), u]
    if degree >= 2:
        cols.append(u * u)
    if theta_term:
        cols.append(dc)
    return np.stack(cols, axis=-1)


def _wls(X, y, w, degree, theta_term=True):
    A = _design(X[0], X[1], degree, theta_term)
    Aw = A * w[:, None]
    cov = np.linalg.inv(A.T @ Aw)
    beta = cov @ (Aw.T @ y)
    resid = y - A @ beta
    chi2 = float(np.sum((w * resid) ** 2))
    return beta, cov, resid, chi2


def fit_survival(path=None, degree=2, min_counts=5.0, theta_term=False,
                 theta_center_deg=None, monotone_to_mwe=None):
    """Fit S(X) (and optionally a cos-theta efficiency term).

    ``theta_center_deg`` optionally supplies the zenith angle of every row of
    a row-oriented table (task 43: the E02 and null60 tables are concatenated
    row by row, and the aggregated high-opacity rows carry a flux-weighted mean
    angle), overriding the midpoint of ``theta_edges``.  ``monotone_to_mwe``
    extends the monotonicity requirement of the quadratic fit beyond the
    fitted range (so that an extended fit cannot turn up inside the badge
    zone); ``None`` keeps the original rule (monotone over the fitted range).
    """
    path = path or os.path.join(
        ROOT, "runs/E02_analysis_final/surrogate_inputs/survival_vs_opacity.npz")
    d = np.load(path)
    op = np.asarray(d["opacity_mwe"], float)
    rate = np.asarray(d["rate_hz"], float)
    srel = np.asarray(d["survival_rel_csda"], float)
    serr = np.asarray(d["survival_rel_err"], float)
    counts = np.asarray(d["n_tracks"], float)
    th = (np.radians(np.asarray(theta_center_deg, float))
          if theta_center_deg is not None
          else np.radians(0.5 * (d["theta_edges"][:-1] + d["theta_edges"][1:])))
    cos_t = np.broadcast_to(np.cos(th)[:, None], op.shape)
    keep = (np.isfinite(srel) & (counts >= min_counts) & (op > 0) &
            (rate > 0) & np.isfinite(serr) & (serr > 0))
    x = op[keep]
    s_abs = (srel * csda_survival(op, cos_t))[keep]
    rel_err = serr[keep]
    y = np.log(np.maximum(s_abs, 1e-300))
    sig = np.maximum(rel_err, 1e-3)
    x0 = float(np.exp(np.mean(np.log(x))))
    u = np.log(x / x0)
    ct0 = float(np.median(cos_t[keep]))
    dc = cos_t[keep] - ct0

    # CSDA shape with one normalisation
    cs = csda_survival(x, COS_REF)
    k_csda = float(np.mean(s_abs / cs))
    chi2_csda = float(np.sum(((np.log(s_abs) - np.log(k_csda * cs)) / sig) ** 2))

    fits = {}
    for deg in (1, 2):
        w = 1.0 / sig
        beta, cov, resid, chi2 = _wls((u, dc), y, w, deg, theta_term)
        dof = max(len(y) - len(beta), 1)
        scale = math.sqrt(max(chi2 / dof, 1.0))
        w = 1.0 / (sig * scale)
        beta, cov, resid, chi2 = _wls((u, dc), y, w, deg, theta_term)
        fits[deg] = {"beta": beta, "cov": cov, "chi2": chi2,
                     "dof": dof, "scale": scale,
                     "resid": resid, "eff_err": float(np.median(sig * scale))}
    chosen = 1
    umin, umax = float(u.min()), float(u.max())
    if monotone_to_mwe is not None:
        umax = max(umax, math.log(float(monotone_to_mwe) / x0))
    deriv = (fits[2]["beta"][1] +
             2.0 * fits[2]["beta"][2] * np.array([umin, umax]))
    if degree >= 2 and np.all(deriv < 0):
        chosen = 2
    beta = fits[chosen]["beta"]
    if beta[1] >= 0:                          # a rising curve is not physical
        beta[1] = 0.0
        if chosen == 2:
            beta[2] = 0.0
        chosen = 0
    params = {"x0": x0, "a": float(beta[0]), "b": float(beta[1]),
              "g": float(beta[-1]) if theta_term else 0.0, "ct0": ct0}
    if chosen == 2:
        params["c"] = float(beta[2])
    f = fits[max(chosen, 1)]
    model = SurvivalModel("power" if chosen else "constant", params,
                          x.min(), x.max(), len(x), f["eff_err"],
                          csda_k=k_csda)
    # leave-one-out style residual summary by theta
    resid = f["resid"]
    strata = []
    for lo, hi in ((0, 10), (10, 20), (20, 30), (30, 40)):
        m = (np.degrees(np.arccos(np.clip(cos_t[keep], -1, 1))) >= lo) & \
            (np.degrees(np.arccos(np.clip(cos_t[keep], -1, 1))) < hi)
        if m.sum():
            strata.append({"theta_deg": [lo, hi], "n": int(m.sum()),
                           "mean_log_resid": float(resid[m].mean())})
    info = {
        "path": os.path.relpath(path, ROOT),
        "n_bins_fitted": int(len(x)),
        "x_range_mwe": [float(x.min()), float(x.max())],
        "x_valid_mwe": [float(x.min()), float(x.max())],
        "x_extrapolation_note": "no Geant4 data outside x_valid_mwe "
                                f"({x.max():.1f} m.w.e.); S is a "
                                "CSDA-shaped extrapolation beyond it (badge "
                                "it; SurvivalModel(strict=True) raises)",
        "x_median_mwe": float(np.median(x)),
        "fit": model.to_dict(),
        "fit_degree": int(chosen),
        "chi2_per_dof": float(f["chi2"] / f["dof"]),
        "error_scale": float(f["scale"]),
        "effective_log_error": float(f["eff_err"]),
        "csda": {"k": k_csda, "chi2_per_dof":
                 float(chi2_csda / max(len(x) - 1, 1))},
        "S_at": {("%.1f" % v): float(model(v)[0])
                 for v in (60.0, 66.0, 80.0, 100.0)},
        "residual_by_theta": strata,
    }
    return model, info


def main():
    import argparse
    ap = argparse.ArgumentParser(description="Fit S(X) and print the model")
    ap.add_argument("--out", default=None)
    ap.add_argument("--path", default=None,
                    help="survival table npz (default: the E02 table; pass a "
                         "combined/versioned table for an extended fit)")
    args = ap.parse_args()
    model, info = fit_survival(path=args.path)
    print(json.dumps(info, indent=2))
    if args.out:
        with open(args.out, "w") as f:
            json.dump(info, f, indent=2)
            f.write("\n")


if __name__ == "__main__":
    main()

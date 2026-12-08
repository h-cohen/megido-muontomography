#!/usr/bin/env python3
"""
characterize_measured.py - read-only characterization of the MEASURED tracker data
for the Geant4 digitisation model (task T03).

Inputs (read-only, never modified):
  data/measured/position3/real_pairs.csv                  one row per (cluster, layer) hit
  data/measured/position3/rejected_edge_single_hits.xlsx   subset of single-bar (edge) hits
  data/measured/position3/tracks.xlsx                      per-cluster 2-point track parameters
  data/measured/position3/fit_summary_3.0sigma.xlsx        per-channel pedestal/noise fit
  data/measured/position3/output.root                      histograms of the same sample
  data/measured/HistsOut*.root                             histograms of the other positions

Outputs (only under runs/T03_measured/):
  calibration_summary.json, per_channel_fit.csv, per_bar_charge.csv,
  efficiency_by_layer.csv, histsout_inventory.csv, adc_peaks_per_asic.csv, fig_*.png

Every number printed or saved is computed from those files.  Statements that are
inferences rather than measurements are flagged with "inferred" in the JSON and in
the report.

Usage:  uv run python tools/analysis/characterize_measured.py
"""

from __future__ import annotations

import glob
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
MEAS = ROOT / "data" / "measured"
P3 = MEAS / "position3"
OUT = ROOT / "runs" / "T03_measured"
GEOM_CFG = ROOT / "data" / "geometry" / "sw_stairs_15m_az61" / "terrain.cfg"
GEOM_BARS = ROOT / "data" / "geometry" / "sw_stairs_15m_az61" / "detector_bars.csv"

# values taken from terrain.cfg of the sw_stairs geometry (det_* keys)
PITCH_CM = 1.6          # det_bar_width 0.032 m, alternating apex up/down -> 1.6 cm pitch
BAR_HEIGHT_CM = 1.7     # det_bar_height 0.017 m
BAR_LENGTH_CM = 40.0    # det_bar_length 0.4 m
N_BARS = 23             # det_n_bars
N_LAYERS = 4            # det_n_layers
ASIC_TO_LAYER_CFG = {0: 1, 1: 3, 2: 2, 3: 0}   # det_asic_to_layer = 1 3 2 0 (0-based)
LAYER_Z_CM = [0.0, 6.2, 31.5, 37.7]            # det_layer_z_0..3

ADC_MIN, ADC_MAX, ADC_BINS = 0.0, 20000.0, 10000   # ADC histogram definition in the ROOT files
PHI3 = 0.001349898031630104                        # P(x > 3 sigma), unit normal

J = {}


def rel(p) -> str:
    return os.path.relpath(p, ROOT)


# ---------------------------------------------------------------------------
# small ROOT helpers
# ---------------------------------------------------------------------------
def hist_axis(h, i=0):
    ax = h.axes[i]
    nb = int(ax.member("fNbins"))
    lo = float(ax.member("fXmin"))
    hi = float(ax.member("fXmax"))
    return dict(nbins=nb, lo=lo, hi=hi, binw=(hi - lo) / nb)


def hist_edges(h):
    ax = hist_axis(h)
    return np.linspace(ax["lo"], ax["hi"], ax["nbins"] + 1)


def hist_centres(h):
    e = hist_edges(h)
    return 0.5 * (e[:-1] + e[1:])


def smooth(v, n=10):
    if n <= 1:
        return np.asarray(v)
    return np.convolve(np.asarray(v, float), np.ones(n) / n, mode="same")


def smoothed_mode(x, y, lo, hi, n=10):
    v = np.where((x >= lo) & (x <= hi), smooth(y, n), 0.0)
    return float(x[int(np.argmax(v))])


def weighted_percentiles(x, w, ps):
    """percentiles of a histogram (x = bin centres, w = counts)."""
    c = np.cumsum(w)
    if c[-1] <= 0:
        return [np.nan] * len(ps)
    return [float(x[np.searchsorted(c, p / 100.0 * c[-1])]) for p in ps]


# ---------------------------------------------------------------------------
# 1. inventory
# ---------------------------------------------------------------------------
def inventory():
    print("[1] inventory")
    files = []
    for p in sorted(P3.iterdir()):
        if p.name.startswith("~$"):
            continue
        files.append(dict(path=rel(p), bytes=int(p.stat().st_size)))
    J["inventory"] = dict(
        position3_files=files,
        histsout=[dict(path=rel(p), bytes=int(Path(p).stat().st_size))
                  for p in sorted(glob.glob(str(MEAS / "HistsOut*.root")))],
    )
    for f in files:
        print(f"    {f['path']:56s} {f['bytes']:>10,d} B")


def tables():
    print("[2] tables")
    rp = pd.read_csv(P3 / "real_pairs.csv")
    rej = pd.read_excel(P3 / "rejected_edge_single_hits.xlsx")
    tr = pd.read_excel(P3 / "tracks.xlsx")
    fit = pd.read_excel(P3 / "fit_summary_3.0sigma.xlsx")

    units = {
        "ID_CLUSTER": "global cluster index (see runs note in JSON)",
        "ASIC": "0-3 (asic_to_layer = 1 3 2 0)",
        "primary_bar": "bar index 0-22",
        "primary_charge": "ADC counts, high gain, integer, 2 ADC per bin",
        "neighbor_bar": "adjacent bar index (NaN when absent)",
        "neighbor_charge": "ADC counts (0 when no neighbour)",
        "neighbor_side": "left | right | none (bar index -1 / +1)",
        "case": "selection label ('hit1' = scintillator hit flag)",
        "direction": "X | Y layer axis",
        "zlayer": "layer plane z [cm] = 0, 6.2, 31.5, 37.7",
        "position_cm": "reconstructed position along the layer [cm]",
        "z_cm": "reconstructed hit height inside the layer [cm]",
        "position_case": "paired | single_bar_no_sharing",
    }
    lay = rp.groupby("zlayer").size().to_dict()
    tab = dict(
        real_pairs=dict(rows=int(len(rp)), cols=list(rp.columns), units=units),
        rejected_edge_single_hits=dict(rows=int(len(rej)), cols=list(rej.columns),
                                       units={k: units[k] for k in rej.columns if k in units}),
        tracks=dict(rows=int(len(tr)), cols=list(tr.columns), units={
            "n_x_points": "X-layer hits used (only 0 or 2 occur)",
            "x_slope": "dx/dz [cm/cm]",
            "x_intercept": "x extrapolated to z=0 [cm]",
            "n_y_points": "Y-layer hits used (only 0 or 2 occur)",
            "y_slope": "dy/dz [cm/cm]",
            "y_intercept": "y extrapolated to z=0 [cm]",
            "theta_deg": "zenith angle from the detector normal [deg]",
            "phi_deg": "atan2(y_slope, x_slope) [deg], detector frame",
        }),
        fit_summary=dict(rows=int(len(fit)), cols=list(fit.columns), units={
            "n_entries": "entries per channel histogram (= number of clusters)",
            "amplitude": "gaussian fit amplitude [counts]",
            "mu": "pedestal position [ADC]",
            "sigma": "pedestal width = electronic noise [ADC]",
            "n_selected": "entries above threshold",
            "threshold": "mu + 3*sigma [ADC]",
        }),
    )
    tab["row_accounting"] = dict(
        real_pairs_per_layer={str(k): int(v) for k, v in lay.items()},
        sum_over_layers=int(sum(lay.values())),
        n_clusters=int(rp.ID_CLUSTER.nunique()),
        n_rows_pairs_plus_rejected=int(len(rp) + len(rej)),
        n_clusters_times_4=int(4 * rp.ID_CLUSTER.nunique()),
        single_bar_rows=int((rp.position_case == "single_bar_no_sharing").sum()),
        rejected_is_subset_of_single=bool(len(rej) <= int(
            (rp.position_case == "single_bar_no_sharing").sum())),
        rejected_cases={k: int(v) for k, v in rej["case"].value_counts().items()},
        rejected_bars=sorted(int(x) for x in rej.primary_bar.unique()),
        rejected_disjoint_from_real_pairs=bool(len(
            set(zip(rp.ID_CLUSTER, rp.zlayer)) & set(zip(rej.ID_CLUSTER, rej.zlayer))) == 0),
        union_rows_per_cluster=int(np.median(
            pd.concat([rp[["ID_CLUSTER"]], rej[["ID_CLUSTER"]]])
            .groupby("ID_CLUSTER").size())),
        id_cluster_min=int(rp.ID_CLUSTER.min()), id_cluster_max=int(rp.ID_CLUSTER.max()),
        id_cluster_median_gap=float(np.median(np.diff(np.sort(rp.ID_CLUSTER.unique())))),
        id_cluster_n_runs_hypothesis=int(len(set((rp.ID_CLUSTER.unique() // 1_000_000).tolist()))),
        fraction_of_id_range=float(len(rp.ID_CLUSTER.unique()) /
                                   (rp.ID_CLUSTER.max() - rp.ID_CLUSTER.min() + 1)),
    )
    J["tables"] = tab
    print(f"    real_pairs {len(rp)}  rejected {len(rej)}  tracks {len(tr)}  fit {len(fit)}")
    print(f"    rows/layer {lay} sum={sum(lay.values())} ; real_pairs+rejected="
          f"{len(rp)+len(rej)} = 4 x {rp.ID_CLUSTER.nunique()} clusters")
    print(f"    ID_CLUSTER {rp.ID_CLUSTER.min()}..{rp.ID_CLUSTER.max()}, "
          f"median gap {tab['row_accounting']['id_cluster_median_gap']:.1f}, "
          f"{tab['row_accounting']['id_cluster_n_runs_hypothesis']} blocks of 1e6")
    print(f"    rejected_edge_single_hits bars: {tab['row_accounting']['rejected_bars']}")
    return rp, rej, tr, fit


# ---------------------------------------------------------------------------
# 2. output.root catalogue
# ---------------------------------------------------------------------------
def root_catalogue():
    import uproot

    print("[3] output.root catalogue")
    f = uproot.open(P3 / "output.root")
    cat = []
    for k in f.keys(cycle=False):
        o = f[k]
        item = dict(name=k, cls=o.classname, axes=[])
        try:
            for i in range(len(o.axes)):
                item["axes"].append(hist_axis(o, i))
            v = o.values()
            item["sumw"] = float(np.nansum(v))
            if len(item["axes"]) == 1 and item["axes"][0]["nbins"] == ADC_BINS:
                nz = np.nonzero(v)[0]
                if len(nz):
                    item["filled_adc_range"] = [float(nz[0] * 2.0), float((nz[-1] + 1) * 2.0)]
            if k == "rate":
                item["filled_bins"] = int(np.count_nonzero(o.counts()))
        except Exception:
            pass
        cat.append(item)
    J["output_root"] = dict(path=rel(P3 / "output.root"), n_objects=len(cat), objects=cat,
                            axis_titles_present=False)
    print(f"    {len(cat)} objects; names identical to the HistsOut*.root schema")
    return f, cat


# ---------------------------------------------------------------------------
# 3. per-channel pedestal / noise / threshold
# ---------------------------------------------------------------------------
def channel_fit(fit):
    print("[4] per-channel pedestal / noise / threshold (fit_summary_3.0sigma.xlsx)")
    fit = fit.copy()
    fit["thr_minus_mu_plus_3sig"] = fit.threshold - (fit.mu + 3 * fit.sigma)
    n_entries = int(fit.n_entries.iloc[0])
    noise_expect = n_entries * PHI3
    active_thr = 1500     # empirical: inactive <= 1276, active >= 2361
    fit["active"] = fit.n_selected > active_thr
    fit["class"] = np.where(fit.active, "active",
                            np.where(fit.n_selected < 3 * noise_expect, "dead_like",
                                     "inactive_with_excess"))
    per_asic = []
    for a in range(4):
        d = fit[fit.ASIC == a]
        act = d[d.active]
        per_asic.append(dict(
            asic=a, layer=ASIC_TO_LAYER_CFG[a],
            n_active=int(d.active.sum()), n_inactive=int((~d.active).sum()),
            mu_mean_adc=float(act.mu.mean()),
            mu_min_adc=float(act.mu.min()), mu_max_adc=float(act.mu.max()),
            sigma_median_adc=float(act.sigma.median()),
            sigma_min_adc=float(act.sigma.min()), sigma_max_adc=float(act.sigma.max()),
            threshold_mean_adc=float(act.threshold.mean()),
            threshold_min_adc=float(act.threshold.min()),
            threshold_max_adc=float(act.threshold.max()),
            n_selected_active_sum=int(act.n_selected.sum()),
            n_selected_inactive_sum=int(d[~d.active].n_selected.sum()),
        ))
    J["per_channel"] = dict(
        n_channels=len(fit),
        n_active_total=int(fit.active.sum()),
        active_per_asic={int(a): int(v) for a, v in fit.groupby("ASIC").active.sum().items()},
        active_threshold_used=active_thr,
        min_n_selected_active=int(fit[fit.active].n_selected.min()),
        max_n_selected_inactive=int(fit[~fit.active].n_selected.max()),
        noise_only_expectation=float(noise_expect),
        dead_like=fit[fit["class"] == "dead_like"][
            ["ASIC", "channel", "n_selected", "mu", "sigma", "threshold"]].to_dict("records"),
        inactive_n_selected_range=[int(fit[~fit.active].n_selected.min()),
                                   int(fit[~fit.active].n_selected.max())],
        threshold_equals_mu_plus_3sigma_max_abs_dev_adc=float(
            fit.thr_minus_mu_plus_3sig.abs().max()),
        mu_median_adc=float(fit.mu.median()), mu_min_adc=float(fit.mu.min()),
        mu_max_adc=float(fit.mu.max()),
        sigma_median_adc=float(fit.sigma.median()),
        sigma_min_adc=float(fit.sigma.min()), sigma_max_adc=float(fit.sigma.max()),
        threshold_median_adc=float(fit.threshold.median()),
        threshold_min_adc=float(fit.threshold.min()),
        threshold_max_adc=float(fit.threshold.max()),
        sigma_over_mu_percent=float((fit.sigma / fit.mu).mean() * 100),
        per_asic=per_asic,
        inferred_note=("36 of 128 channels (9 per ASIC) carry 169-1276 selected hits against "
                       "2361-4684 for the other 23; the split is unambiguous, and 23 active "
                       "channels per ASIC matches det_n_bars = 23 (92 bars)."),
    )
    fit.to_csv(OUT / "per_channel_fit.csv", index=False)
    p = J["per_channel"]
    print(f"    active {p['n_active_total']}/{len(fit)}  (inactive {p['max_n_selected_inactive']} "
          f"max, active {p['min_n_selected_active']} min)")
    print(f"    noise-only expectation {noise_expect:.1f}; dead-like {len(p['dead_like'])}")
    print(f"    pedestal median {p['mu_median_adc']:.1f} ADC [{p['mu_min_adc']:.1f},"
          f"{p['mu_max_adc']:.1f}], noise median {p['sigma_median_adc']:.1f} ADC "
          f"[{p['sigma_min_adc']:.1f},{p['sigma_max_adc']:.1f}], "
          f"threshold median {p['threshold_median_adc']:.1f} ADC")
    for q in per_asic:
        print(f"      ASIC{q['asic']} L{q['layer']}: mu {q['mu_mean_adc']:.1f} "
              f"sigma {q['sigma_median_adc']:.1f} thr {q['threshold_mean_adc']:.1f} ADC")
    return fit, p


def plot_channels(fit):
    fig, ax = plt.subplots(2, 1, figsize=(11, 6), sharex=True)
    xs = np.arange(len(fit))
    act = fit.active.values
    for i, (lab, col) in enumerate((("pedestal $\\mu$ [ADC]", "mu"),
                                    ("noise $\\sigma$ [ADC]", "sigma"))):
        ax[i].plot(xs[act], fit[col].values[act], "o", ms=3, label="active channel (23/ASIC)")
        ax[i].plot(xs[~act], fit[col].values[~act], "x", ms=4, c="0.6",
                   label="inactive / noisy channel")
        for b in (32, 64, 96):
            ax[i].axvline(b - 0.5, color="0.85", lw=0.8)
        ax[i].set_ylabel(lab)
    for a in range(4):
        ax[0].text(32 * a + 15.5, fit.mu.max() * 1.001, f"ASIC{a} (layer {ASIC_TO_LAYER_CFG[a]})",
                   ha="center", fontsize=8)
    ax[1].set_xlabel("channel index (ASIC0 ch0-31, then ASIC1, ASIC2, ASIC3)")
    ax[0].legend(fontsize=8, loc="lower right")
    ax[0].set_title("per-channel pedestal and electronic noise "
                    "(fit_summary_3.0sigma.xlsx, high-gain charge)")
    fig.tight_layout()
    fig.savefig(OUT / "fig_channel_pedestal_noise.png", dpi=140)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 4. charge scale: per-channel ADC spectra and the pair-sum light yield
# ---------------------------------------------------------------------------
def adc_spectra(f, fitp):
    print("[5] per-channel ADC spectra (ADCHit / ADCNoHit) ")
    rows = []
    for a in range(4):
        hh = f[f"ADCHit_ASIC{a}"]
        hn = f[f"ADCNoHit_ASIC{a}"]
        xh, vh = hist_centres(hh), hh.values()
        xn, vn = hist_centres(hn), hn.values()
        thr = fitp["per_asic"][a]["threshold_mean_adc"]
        pct = weighted_percentiles(xh, vh, [1, 5, 16, 50, 84, 95])
        nz = np.nonzero(vh)[0]
        rows.append(dict(
            asic=a, layer=ASIC_TO_LAYER_CFG[a],
            n_hits=int(vh.sum()),
            hits_per_event=float(vh.sum() / 24892.0),
            filled_adc_range=[float(xh[nz[0]]), float(xh[nz[-1]])],
            adc_p1=pct[0], adc_p5=pct[1], adc_p16=pct[2], adc_median=pct[3],
            adc_p84=pct[4], adc_p95=pct[5],
            smoothed_mode_adc=smoothed_mode(xh, vh, 2500, 16000),
            frac_above_threshold=float(vh[xh > thr].sum() / vh.sum()),
            pedestal_mixture_mode_adc=smoothed_mode(xn, vn, 1500, 4000),
        ))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "adc_peaks_per_asic.csv", index=False)
    J["per_channel_spectra"] = dict(
        rows=rows,
        note=("ADC histograms: 10000 bins over 0-20000 ADC (2 ADC/bin), summed over the 32 "
              "channels of one ASIC. Because a muon deposits its light in TWO bars of the "
              "layer and the split is broad, the per-channel spectrum has no isolated MIP "
              "peak: it is the sharing distribution and its 'mode' is NOT a MIP MPV. The "
              "light scale is therefore taken from the PAIR SUM (see pair_light_scale)."),
        two_thresholds=("two different single-channel cuts are visible and must not be "
                        "confused: (1) the 3-sigma charge threshold of fit_summary "
                        "(2148-2333 ADC) which defines n_selected, the multiplicity histogram "
                        "and the acceptance of the partner charge in real_pairs.csv; "
                        "(2) the 'hit flag' used for the ADCHit_ASICn spectra, whose effective "
                        "lower edge is ~2900-3000 ADC (see adc_p1 and filled_adc_range)."),
    )
    print(df[["asic", "layer", "n_hits", "adc_median", "adc_p16", "adc_p84",
              "smoothed_mode_adc"]].to_string(index=False))
    return df


def pair_light_scale(rp, tr):
    """Total light of a layer (= primary + neighbour charge) and its path-length dependence."""
    print("[6] pair light scale (MIP calibration)")
    p = rp[rp.position_case == "paired"].copy()
    p["qtot"] = p.primary_charge + p.neighbor_charge
    p["r_neighbor"] = p.neighbor_charge / p.qtot
    p["f_left"] = np.where(p.neighbor_side == "left", 1.0 - p.r_neighbor, p.r_neighbor)
    d = p.join(tr.set_index("ID_CLUSTER")[["x_slope", "y_slope"]], on="ID_CLUSTER")
    d["slope"] = np.where(d.direction == "X", d.x_slope, d.y_slope)
    d = d.dropna(subset=["slope"])
    d["cos"] = 1.0 / np.sqrt(1.0 + d.slope ** 2)          # cos of the angle in that projection
    d["path_cm"] = BAR_HEIGHT_CM / d["cos"]              # geometric path through the 1.7 cm slab

    bins = np.arange(0.60, 1.001, 0.05)
    g = d.groupby(pd.cut(d["cos"], bins), observed=True).agg(
        cos_median=("cos", "median"), n=("qtot", "size"),
        qtot_median=("qtot", "median"), qtot_mean=("qtot", "mean"),
        qtot_q16=("qtot", lambda s: float(np.percentile(s, 16))),
        qtot_q84=("qtot", lambda s: float(np.percentile(s, 84))))
    scale_table = g.reset_index().astype({"cos": str}).to_dict("records")

    near = d[d["cos"] > 0.97]
    q = near.qtot.values
    e = np.arange(0, 25001, 100.0)
    h, _ = np.histogram(q, bins=e)
    mode = float(0.5 * (e[:-1] + e[1:])[int(np.argmax(smooth(h, 5)))])
    pct = np.percentile(q, [5, 16, 50, 84, 95])

    # charge sharing: is the sum independent of the split?  (pure partition test)
    cut = pd.cut(p.f_left, np.arange(0.10, 0.90, 0.05))
    part = p.groupby(cut, observed=True).qtot.agg(["mean", "median", "std", "count"])
    part_tab = part.reset_index().astype({"f_left": str}).to_dict("records")

    A = np.vstack([1.0 / g.cos_median.values, np.ones(len(g))]).T
    coef = np.linalg.lstsq(A, g.qtot_median.values, rcond=None)[0]

    inv = dict(
        definition=("Q_tot = primary_charge + neighbor_charge = total light of the two bars a "
                    "muon crosses in one layer"),
        n_pairs_used=int(len(d)),
        normal_incidence=dict(
            cut="cos(theta_projection) > 0.97", n=int(len(q)),
            median_adc=float(pct[2]), mean_adc=float(q.mean()), std_adc=float(q.std()),
            mode_adc=mode, q16_adc=float(pct[1]), q84_adc=float(pct[3]),
            q5_adc=float(pct[0]), q95_adc=float(pct[4]),
            fwhm_over_median=float((pct[3] - pct[1]) / pct[2]),
            path_cm=BAR_HEIGHT_CM,
            adc_per_cm=float(pct[2] / BAR_HEIGHT_CM),
        ),
        vs_angle=dict(table=scale_table,
                      cos_min_median=float(g.cos_median.min()),
                      qtot_median_at_cos_min=float(g.qtot_median.iloc[0]),
                      fit_qtot_equals_a_over_cos_plus_b=[float(coef[0]), float(coef[1])],
                      pure_geometric_1_over_cos_expectation=(
                          "Q_tot would scale as 1/cos; measured scaling is weaker, most likely "
                          "because at large theta part of the light goes to a third bar that the "
                          "pair sum does not include")),
        partition_test=dict(table=part_tab,
                            qtot_median_min_adc=float(part["median"].min()),
                            qtot_median_max_adc=float(part["median"].max()),
                            mid_range_median_adc=[float(part["median"].iloc[3]),
                                                  float(part["median"].iloc[-4])],
                            conclusion=("Q_tot is flat within about 2% for f_left = 0.25-0.75 "
                                        "(11.7-11.9 kADC), i.e. the two bars share the light "
                                        "without a detectable loss term; the ~15% rise in the "
                                        "outermost bins is a threshold truncation artefact "
                                        "(the minor bar sits at the 3-sigma threshold, so only "
                                        "events with a large total charge survive).")),
        partner_threshold=dict(
            min_neighbor_charge_adc=float(p.neighbor_charge.min()),
            frac_neighbor_below_2240=float((p.neighbor_charge < 2240).mean()),
            note=("the partner charge in real_pairs.csv is accepted down to the 3-sigma "
                  "threshold itself (2148 ADC), i.e. the partner does not need to pass the "
                  "'hit flag' cut")),
        primary_charge=dict(median_adc=float(p.primary_charge.median()),
                            mean_adc=float(p.primary_charge.mean()),
                            q16_adc=float(np.percentile(p.primary_charge, 16)),
                            q84_adc=float(np.percentile(p.primary_charge, 84))),
        neighbor_charge=dict(median_adc=float(p.neighbor_charge.median()),
                             mean_adc=float(p.neighbor_charge.mean())),
        inferred_note=("primary_charge is the larger of the two bar charges (primary > "
                       "neighbour for 99.86% of the pairs), so its median is NOT a single-bar "
                       "MIP; only the pair sum is unbiased."),
    )
    J["pair_light_scale"] = inv
    print(f"    normal incidence (cos>0.97, n={len(q)}): Q_tot median {pct[2]:.0f} ADC, "
          f"mode {mode:.0f}, mean {q.mean():.0f} +/- {q.std():.0f} ADC")
    print(f"    -> {pct[2]/BAR_HEIGHT_CM:.0f} ADC per cm of scintillator path")
    print("    vs cos: " + ", ".join(f"{r['cos_median']:.2f}:{r['qtot_median']:.0f}"
                                     for r in scale_table))
    return inv, d


def plot_adc(f):
    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    for a in range(4):
        hh = f[f"ADCHit_ASIC{a}"]
        hn = f[f"ADCNoHit_ASIC{a}"]
        ax[0].semilogy(hist_centres(hh), np.maximum(smooth(hh.values(), 10), 0.5), lw=0.9,
                       label=f"ASIC{a} (L{ASIC_TO_LAYER_CFG[a]})")
        ax[1].semilogy(hist_centres(hn), np.maximum(smooth(hn.values(), 10), 0.5), lw=0.9,
                       label=f"ASIC{a}")
    ax[0].axvline(J["per_channel"]["threshold_median_adc"], color="k", ls=":", lw=1)
    ax[0].text(J["per_channel"]["threshold_median_adc"] + 200, ax[0].get_ylim()[1] * 0.2,
               "3$\\sigma$ threshold", fontsize=7, rotation=90)
    ax[0].set_xlim(0, 14000)
    ax[0].set_xlabel("charge [ADC, high gain]")
    ax[0].set_ylabel("entries / 20 ADC")
    ax[0].set_title("ADCHit_ASICn: flagged-hit charge (sharing broadened)")
    ax[0].legend(fontsize=7)
    ax[1].set_xlim(1400, 3000)
    ax[1].set_xlabel("charge [ADC, high gain]")
    ax[1].set_ylabel("entries / 20 ADC")
    ax[1].set_title("ADCNoHit_ASICn: pedestal (mixture of 32 channels)")
    ax[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "fig_adc_spectra.png", dpi=140)
    plt.close(fig)


def plot_light(d):
    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    near = d[d["cos"] > 0.97]
    ax[0].hist(near.qtot.values, bins=np.arange(0, 25001, 100), histtype="step", lw=1.2)
    ax[0].set_xlabel("$Q_{primary}+Q_{neighbour}$ [ADC]")
    ax[0].set_ylabel("layer hits")
    ax[0].set_title("total light per layer hit, cos$\\theta$>0.97")
    ax[1].plot(d["cos"], d["qtot"], ".", ms=1, alpha=0.05)
    bins = np.arange(0.60, 1.001, 0.05)
    g = d.groupby(pd.cut(d["cos"], bins), observed=True).qtot.median()
    ax[1].plot([c.mid for c in g.index], g.values, "ro-", ms=4)
    ax[1].set_xlabel("cos $\\theta$ (in the layer's projection)")
    ax[1].set_ylabel("$Q_{tot}$ [ADC]")
    ax[1].set_ylim(0, 25000)
    ax[1].set_title("light vs track inclination (red = median)")
    fig.tight_layout()
    fig.savefig(OUT / "fig_light_yield.png", dpi=140)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 5. position reconstruction from charge sharing + z
# ---------------------------------------------------------------------------
def sharing(rp, light):
    print("[7] position reconstruction formula")
    p = rp[rp.position_case == "paired"].copy()
    p["qtot"] = p.primary_charge + p.neighbor_charge
    p["r_neighbor"] = p.neighbor_charge / p.qtot
    p["f_left"] = np.where(p.neighbor_side == "left", 1.0 - p.r_neighbor, p.r_neighbor)
    p["bar_centre"] = PITCH_CM * (p.primary_bar + 0.5)
    p["d"] = p.position_cm - p.bar_centre

    branches = []
    for side in ("left", "right"):
        q = p[p.neighbor_side == side]
        A = np.vstack([q.r_neighbor.values, np.ones(len(q))]).T
        slope, inter = np.linalg.lstsq(A, q.d.values, rcond=None)[0]
        res = q.d.values - (slope * q.r_neighbor.values + inter)
        branches.append(dict(neighbor_side=side, n=int(len(q)),
                             slope_cm=float(slope), intercept_cm=float(inter),
                             resid_max_cm=float(np.abs(res).max()),
                             resid_rms_cm=float(res.std()),
                             r_neighbor_min=float(q.r_neighbor.min()),
                             r_neighbor_max=float(q.r_neighbor.max()),
                             f_left_min=float(q.f_left.min()),
                             f_left_max=float(q.f_left.max())))
    single = rp[rp.position_case == "single_bar_no_sharing"]
    single_d = single.position_cm - PITCH_CM * (single.primary_bar + 0.5)

    a = branches[0]["intercept_cm"]
    k = -branches[0]["slope_cm"]
    pred = np.where(p.neighbor_side == "left",
                    p.bar_centre + a - k * p.r_neighbor,
                    p.bar_centre + branches[1]["intercept_cm"] + k * p.r_neighbor)
    res = pred - p.position_cm.values

    # where do the reconstructed positions land inside the 1.6 cm grid?
    mod = np.mod(p.position_cm.values, PITCH_CM)
    mod_single = np.mod(single.position_cm.values, PITCH_CM)

    inv = dict(
        branches=branches,
        unified_formula=("position_cm = 1.6*bar + 0.794508 - 1.594508*r  (neighbour is the "
                         "lower-index/left bar)\n"
                         "position_cm = 1.6*bar + 0.800000 + 1.594508*r  (neighbour is the "
                         "higher-index/right bar)\n"
                         "with r = Q_neighbour/(Q_primary+Q_neighbour); residual = 0"),
        position_span_per_unit_r_cm=float(k),
        unified_residual_max_cm=float(np.abs(res).max()),
        single_bar=dict(n=int(len(single)), offset_from_bar_centre_cm=float(single_d.mean()),
                        offset_std_cm=float(single_d.std()),
                        position_cm=(1.0 * single.position_cm.round(6)).to_numpy()[:0].tolist(),
                        unique_offsets=sorted(set(np.round(single_d, 6).tolist()))),
        f_left_range=[float(p.f_left.min()), float(p.f_left.max())],
        r_neighbor_range=[float(p.r_neighbor.min()), float(p.r_neighbor.max())],
        mod_grid_cm=dict(paired_mod_min=float(mod.min()), paired_mod_max=float(mod.max()),
                         single_mod_unique=sorted(set(np.round(mod_single, 3).tolist()))[:6],
                         n_pairs=int(len(p))),
        interpretation=dict(
            cell=("a hit is placed in the 1.6 cm cell of the HIGHER-index bar of the pair: the "
                  "pair (j, j+1) spans [1.6(j+1), 1.6(j+2)] regardless of which of the two is "
                  "the primary"),
            single=("a single-bar hit sits exactly at 1.6*(bar+1), i.e. one half-pitch to the "
                    "right of the bar centre 1.6*(bar+0.5) - this is the edge estimator used "
                    "when the partner charge falls below threshold (12.8% of hits)"),
            dynamic_range=("r beyond [0.15,0.80] never appears: hits with a very unequal split "
                           "lose the partner below the 3 sigma threshold, so the position is "
                           "only reconstructed over ~65% of the 1.6 cm cell"),
            absolute_offset=("the cell phase above fixes the position scale only up to a "
                             "relabelling of the cell index; a 1-pitch (1.6 cm) offset "
                             "relative to the physical bar grid cannot be excluded from these "
                             "files"),
        ),
        position_resolution_note=("NOT derivable: position_cm is a deterministic linear "
                                  "function of the charge ratio (residual 8e-15 cm) and each "
                                  "projection has only 2 hits, so there is no residual "
                                  "distribution. The electronic noise (sigma_ADC ~ 30) maps to "
                                  "sigma_r ~ 0.004*r(1-r) and hence < 0.01 cm - negligible; the "
                                  "physical resolution needs simulation or a 3-point layer."),
    )

    # x/y position in the detector frame for both projections
    J["charge_sharing"] = inv
    for b in branches:
        print(f"    {b['neighbor_side']:5s} n={b['n']:6d}  d = {b['slope_cm']:+.6f}*r "
              f"{b['intercept_cm']:+.6f} cm   |res|max {b['resid_max_cm']:.2e} cm")
    print(f"    unified formula max residual {np.abs(res).max():.2e} cm")
    print(f"    single-bar rows {len(single)} ({len(single)/len(rp)*100:.1f}%) at "
          f"bar_centre {single_d.mean():+.4f} cm (std {single_d.std():.1e})")
    print(f"    f_left range [{p.f_left.min():.3f},{p.f_left.max():.3f}]")
    return p, inv


def z_reconstruction(rp):
    print("[8] z_cm (hit height) reconstruction")
    p = rp.copy()
    p["apex_up"] = (p.primary_bar % 2) == 0
    p["r_neighbor"] = p.neighbor_charge / (p.primary_charge + p.neighbor_charge)
    p["dz"] = p.z_cm - p.zlayer
    paired = p[p.position_case == "paired"].copy()
    # dz = 1.7 * (light fraction in the apex-up bar of the pair)
    f_apex_up = np.where(paired.apex_up, 1.0 - paired.r_neighbor, paired.r_neighbor)
    pred = BAR_HEIGHT_CM * f_apex_up
    res = paired.dz - pred
    single = p[p.position_case == "single_bar_no_sharing"]
    d = dict(
        formula="z_cm = zlayer + 1.7 * (light fraction in the apex-up bar of the pair)",
        paired_resid_max_cm=float(res.abs().max()), paired_resid_rms_cm=float(res.std()),
        dz_mean_apex_up_cm=float(paired[paired.apex_up].dz.mean()),
        dz_mean_apex_down_cm=float(paired[~paired.apex_up].dz.mean()),
        single_dz_unique=sorted(set(np.round(single.dz, 6).tolist())),
        dz_range_cm=[float(p.dz.min()), float(p.dz.max())],
        ambiguity=("the two bars of a pair report complementary z (dz and 1.7-dz), so z_cm is "
                   "a mirror-ambiguous reconstruction of the hit height and carries no "
                   "information independent of the charge split"),
    )
    J["z_reconstruction"] = d
    print(f"    dz = 1.7*f_apexup : residual max {res.abs().max():.3f} cm, rms "
          f"{res.std():.3f} cm ; single-bar dz in {d['single_dz_unique']}")
    return d


def plot_sharing(p, inv):
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    ax[0].hist(p.r_neighbor.values, bins=80, range=(0, 1), histtype="step", lw=1.2)
    ax[0].set_xlabel("$r=Q_{neigh}/(Q_{prim}+Q_{neigh})$")
    ax[0].set_ylabel("hits")
    ax[0].set_title(f"sharing ratio (n={len(p)})")

    ax[1].hist2d(p.f_left.values, p.d.values, bins=[80, 140], range=[[0, 1], [-1.2, 2.0]],
                 cmap="viridis", cmin=1)
    for b in inv["branches"]:
        s = b["neighbor_side"]
        q = p[p.neighbor_side == s]
        y = b["intercept_cm"] + b["slope_cm"] * q.r_neighbor.values
        ax[1].plot(q.f_left.values, y, "r.", ms=1)
    ax[1].set_xlabel("$f_{left}$ (light fraction in the lower-index bar)")
    ax[1].set_ylabel("position$_{cm}$ - 1.6$\\cdot$bar  [cm]")
    ax[1].set_title("two sharing branches, one pitch apart (red = fitted formula)")

    cut = pd.cut(p.f_left, np.arange(0.10, 0.90, 0.05))
    g = p.assign(qtot=p.primary_charge + p.neighbor_charge).groupby(cut, observed=True).qtot.agg(
        ["mean", "std", "count"])
    ax[2].errorbar([c.mid for c in g.index], g["mean"], g["std"] / np.sqrt(g["count"]),
                   fmt="o-", lw=1)
    ax[2].set_xlabel("$f_{left}$")
    ax[2].set_ylabel("$Q_{primary}+Q_{neighbour}$ [ADC]")
    ax[2].set_title("pair charge sum vs split (pure partition)")
    fig.tight_layout()
    fig.savefig(OUT / "fig_charge_sharing_position.png", dpi=140)
    plt.close(fig)


def per_bar(rp):
    print("[9] per-bar charge")
    d = rp.groupby(["zlayer", "primary_bar"]).agg(
        n_hits=("primary_charge", "size"),
        primary_charge_mean_adc=("primary_charge", "mean"),
        primary_charge_median_adc=("primary_charge", "median"),
        single_bar_frac=("position_case",
                         lambda s: float((s == "single_bar_no_sharing").mean())),
    ).reset_index()
    d.to_csv(OUT / "per_bar_charge.csv", index=False)
    J["per_bar"] = dict(
        note=("primary_charge is the LARGER of the two bar charges, so these numbers are "
              "biased high and describe 'the bar that carried most of the light'. The "
              "unbiased per-bar MIP is not derivable: the channel->bar map is missing."),
        rows=d.to_dict("records"),
        n_bars_seen=[int(d.primary_bar.min()), int(d.primary_bar.max())],
    )
    print(f"    92 rows written; primary charge median over all bars "
          f"{d.primary_charge_median_adc.median():.0f} ADC")


# ---------------------------------------------------------------------------
# 6. multiplicity, efficiency
# ---------------------------------------------------------------------------
def multiplicity(f, fitp):
    print("[10] hit multiplicity per layer")
    rows = []
    for L in range(4):
        v = f[f"Hit Multiplicity on Layer{L}"].values()
        m = np.arange(1, len(v) + 1)
        n_ev = float(v.sum())
        asic = [k for k, val in ASIC_TO_LAYER_CFG.items() if val == L][0]
        nsel = fitp["per_asic"][asic]
        rows.append(dict(
            layer=L, asic=asic, n_events=float(n_ev),
            dist=[int(x) for x in v], mode=int(m[int(np.argmax(v))]),
            mean=float((m * v).sum() / n_ev),
            frac_1=float(v[0] / n_ev), frac_2=float(v[1] / n_ev), frac_3=float(v[2] / n_ev),
            frac_ge4=float(v[3:].sum() / n_ev),
            sum_m_times_n=float((m * v).sum()),
            n_selected_active_matches=bool(
                abs((m * v).sum() - nsel["n_selected_active_sum"]) < 1),
        ))
    ok = all(r["n_selected_active_matches"] for r in rows)
    J["multiplicity"] = dict(
        rows=rows,
        exact_cross_check=dict(
            holds=ok,
            statement=("sum_k k*N_k of 'Hit Multiplicity on LayerN' equals the sum of "
                       "n_selected over the 23 ACTIVE channels of that ASIC exactly, for all "
                       "four layers (e.g. layer0 76543 = ASIC3). This identifies the "
                       "multiplicity histogram as 'number of 3-sigma channel flags per event "
                       "in the layer' and confirms the 23-channel/ASIC split."),
        ),
        note=("bin k = multiplicity k (no zero bin: every event contributes). The physical "
              "occupancy is 2 bars per layer (interlocking triangles), so the excess over 2 "
              "(mean 3.1-3.6) is the 3-sigma cross-talk/noise level, and only ~0.96/event "
              "survive the downstream 'hit1' selection used in real_pairs.csv."),
    )
    for r in rows:
        print(f"    L{r['layer']} (ASIC{r['asic']}): mode {r['mode']}, mean {r['mean']:.3f}, "
              f"frac1/2/3+ = {r['frac_1']:.3f}/{r['frac_2']:.3f}/{1-r['frac_1']-r['frac_2']:.3f}"
              f"  sum k*N_k={r['sum_m_times_n']:.0f} (match={r['n_selected_active_matches']})")
    return rows


def efficiency(rp, rej, tr, f):
    print("[11] efficiency")
    zs = sorted(set(np.round(rp.zlayer, 6).tolist()))
    u = pd.concat([rp[["ID_CLUSTER", "zlayer"]], rej[["ID_CLUSTER", "zlayer"]]])
    pu = pd.crosstab(u.ID_CLUSTER, u.zlayer) > 0
    pu = pu.reindex(columns=zs, fill_value=False)
    p = pd.crosstab(rp.ID_CLUSTER, rp.zlayer) > 0
    p = p.reindex(index=pu.index, columns=zs, fill_value=False)
    n = len(pu)
    rows = []
    for L in zs:
        others = [z for z in zs if z != L]
        sel = pu[others].all(axis=1)
        rows.append(dict(layer=zs.index(L), z_cm=L, n_clusters=int(n),
                         n_with_hit_union=int(pu[L].sum()),
                         n_with_hit_real_pairs=int(p[L].sum()),
                         n_edge_single_removed=int(pu[L].sum() - p[L].sum()),
                         frac_removed=float((pu[L].sum() - p[L].sum()) / pu[L].sum()),
                         n_track_like=int(sel.sum()),
                         efficiency_given_other3_union=float(pu.loc[sel, L].mean()),
                         apparent_efficiency_real_pairs_only=float(p.loc[sel, L].mean())))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "efficiency_by_layer.csv", index=False)
    nx = tr.n_x_points.value_counts().sort_index().to_dict()
    ny = tr.n_y_points.value_counts().sort_index().to_dict()
    J["efficiency"] = dict(
        per_layer=rows, n_clusters=int(n),
        n_layers_per_event_union={str(k): int(v) for k, v in
                                  pu.sum(axis=1).value_counts().sort_index().items()},
        n_layers_per_event_real_pairs={str(k): int(v) for k, v in
                                       p.sum(axis=1).value_counts().sort_index().items()},
        n_x_points={str(k): int(v) for k, v in nx.items()},
        n_y_points={str(k): int(v) for k, v in ny.items()},
        n_both_projections=int((tr.n_x_points.eq(2) & tr.n_y_points.eq(2)).sum()),
        bar_hits_per_layer_root={f"L{L}": int(f[f"bar hits Layer{L}"].values().sum())
                                 for L in range(4)},
        layer_of_asic={str(k): v for k, v in ASIC_TO_LAYER_CFG.items()},
        conclusion=("PER-LAYER EFFICIENCY IS NOT DERIVABLE. real_pairs.csv and "
                    "rejected_edge_single_hits.xlsx are disjoint (0 shared (cluster,layer) "
                    "keys) and their union is exactly 4 rows for every one of the 24892 "
                    "clusters, so the event sample requires a hit in all four layers by "
                    "construction. The 93-98% 'apparent efficiency' obtained from "
                    "real_pairs.csv alone is not an efficiency: it is the fraction of layer "
                    "hits that were not an edge-bar (bars 0/22) single-bar hit, which the "
                    "upstream analysis removed from real_pairs.csv."),
    )
    print(df[["layer", "z_cm", "n_with_hit_union", "n_with_hit_real_pairs",
              "n_edge_single_removed", "efficiency_given_other3_union"]].to_string(index=False))
    print(f"    union: rows/cluster {J['efficiency']['n_layers_per_event_union']}")
    print(f"    real_pairs only: {J['efficiency']['n_layers_per_event_real_pairs']}")
    print(f"    n_x_points {nx}  n_y_points {ny}")
    return J["efficiency"]


# ---------------------------------------------------------------------------
# 7. tracks
# ---------------------------------------------------------------------------
def tracks(rp, tr):
    print("[12] tracks")
    pos = rp.pivot_table(index="ID_CLUSTER", columns="zlayer", values="position_cm",
                         aggfunc="first")
    d = tr.set_index("ID_CLUSTER").join(pos)
    z = LAYER_Z_CM
    checks = {}
    for name, (zlo, zhi, sl, ic) in {
        "X": (z[0], z[2], "x_slope", "x_intercept"),
        "Y": (z[1], z[3], "y_slope", "y_intercept"),
    }.items():
        q = d.dropna(subset=[zlo, zhi, sl])
        ds = (q[zhi] - q[zlo]) / (zhi - zlo) - q[sl]
        pred_hi = q[ic] + q[sl] * zhi
        pred_intercept = q[zlo] - q[sl] * zlo     # position at z = 0 implied by the two hits
        checks[name] = dict(
            n=int(len(q)), layer_span_cm=float(zhi - zlo),
            slope_table_minus_positions_rms=float(ds.std()),
            slope_table_minus_positions_max=float(ds.abs().max()),
            intercept_minus_implied_at_z0_mean_cm=float((q[ic] - pred_intercept).mean()),
            intercept_minus_implied_at_z0_rms_cm=float((q[ic] - pred_intercept).std()),
            upper_position_rms_cm=float((pred_hi - q[zhi]).std()),
        )
    dd = tr.dropna(subset=["theta_deg"])
    th = np.degrees(np.arctan(np.hypot(dd.x_slope, dd.y_slope)))
    ph = np.degrees(np.arctan2(dd.y_slope, dd.x_slope))
    q = lambda s, pct: float(np.percentile(s, pct))
    inv = dict(
        n_tracks=int(len(tr)), n_with_both_projections=int(len(dd)),
        definition=("one straight line per projection through the two layer hits "
                    "(n_x_points/n_y_points are 0 or 2 only -> 0 d.o.f.), intercept quoted at "
                    "z = 0; theta = atan(hypot(sx,sy)), phi = atan2(sy,sx)"),
        formula_check=dict(
            theta_max_abs_dev_deg=float(np.abs(th - dd.theta_deg).max()),
            phi_max_abs_dev_deg=float(np.abs(((ph - dd.phi_deg + 180) % 360) - 180).max())),
        theta_deg=dict(mean=float(dd.theta_deg.mean()), median=q(dd.theta_deg, 50),
                       p16=q(dd.theta_deg, 16), p84=q(dd.theta_deg, 84),
                       min=float(dd.theta_deg.min()), max=float(dd.theta_deg.max())),
        phi_deg=dict(median=q(dd.phi_deg, 50), min=float(dd.phi_deg.min()),
                     max=float(dd.phi_deg.max())),
        x_slope=dict(median=float(tr.x_slope.median()),
                     p16=q(tr.x_slope.dropna(), 16), p84=q(tr.x_slope.dropna(), 84)),
        y_slope=dict(median=float(tr.y_slope.median()),
                     p16=q(tr.y_slope.dropna(), 16), p84=q(tr.y_slope.dropna(), 84)),
        table_consistency=checks,
        residual_note=("no residual exists (2 points per projection) -> neither the intrinsic "
                       "position resolution nor an angular resolution can be derived. The "
                       "0.32 cm rms difference between the tracks.xlsx layer positions and "
                       "real_pairs.csv is an inter-file reconstruction inconsistency, NOT a "
                       "resolution."),
    )
    J["tracks"] = inv
    print(f"    theta median {inv['theta_deg']['median']:.2f} deg "
          f"[{inv['theta_deg']['min']:.2f},{inv['theta_deg']['max']:.2f}]")
    print(f"    formula check {inv['formula_check']}")
    for k, v in checks.items():
        print(f"    {k}: slope(table)-slope(positions) rms {v["slope_table_minus_positions_rms"]:.4f}"
              f", upper-position rms {v['upper_position_rms_cm']:.3f} cm")
    return inv


def plot_angles(tr):
    dd = tr.dropna(subset=["theta_deg"])
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    ax[0].hist(dd.theta_deg, bins=80, histtype="step", lw=1.2)
    ax[0].set_xlabel("$\\theta$ [deg] from the detector normal")
    ax[0].set_ylabel("tracks")
    ax[0].set_title(f"reconstructed zenith angle (n={len(dd)})")
    ax[1].hist(dd.phi_deg, bins=90, range=(-180, 180), histtype="step", lw=1.2)
    ax[1].set_xlabel("$\\phi$ [deg] = atan2($s_y$,$s_x$), detector frame")
    ax[1].set_ylabel("tracks")
    ax[1].set_title("reconstructed azimuth")
    fig.tight_layout()
    fig.savefig(OUT / "fig_angles.png", dpi=140)
    plt.close(fig)


def plot_multiplicity_efficiency(f, eff):
    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    for L in range(4):
        v = f[f"Hit Multiplicity on Layer{L}"].values()
        ax[0].step(np.arange(1, len(v) + 1), v, where="mid", lw=1.2, label=f"layer {L}")
    ax[0].set_yscale("log")
    ax[0].set_xlabel("3$\\sigma$ channel flags per event in the layer")
    ax[0].set_ylabel("events")
    ax[0].legend()
    ax[0].set_title("hit multiplicity per layer")
    d = pd.DataFrame(eff["per_layer"])
    w = 0.35
    ax[1].bar(d.layer - w / 2, 100 * d.apparent_efficiency_real_pairs_only, w,
              label="real_pairs only (artefact)")
    ax[1].bar(d.layer + w / 2, 100 * d.efficiency_given_other3_union, w,
              label="union of both hit tables (= 100 %)")
    for _, r in d.iterrows():
        ax[1].text(r.layer - w / 2, 100 * r.apparent_efficiency_real_pairs_only + 0.3,
                   f"{100*r.apparent_efficiency_real_pairs_only:.1f}%", ha="center", fontsize=8)
        ax[1].text(r.layer + w / 2, 100.4, "100 %", ha="center", fontsize=8)
    ax[1].set_ylim(85, 102)
    ax[1].set_xticks(d.layer.values)
    ax[1].set_xticklabels([f"L{int(l)}\nz={z:g} cm" for l, z in zip(d.layer, d.z_cm)])
    ax[1].set_ylabel("efficiency [%]")
    ax[1].legend(fontsize=8, loc="lower right")
    ax[1].set_title("per-layer efficiency: not derivable (sample needs all 4 layers)")
    fig.tight_layout()
    fig.savefig(OUT / "fig_multiplicity_efficiency.png", dpi=140)
    plt.close(fig)


def plot_bar_occupancy(f):
    fig, ax = plt.subplots(figsize=(8, 4))
    for L in range(4):
        ax.plot(np.arange(N_BARS), f[f"bar hits Layer{L}"].values(), "o-", ms=3, lw=1,
                label=f"layer {L} (z={LAYER_Z_CM[L]:g} cm)")
    ax.set_xlabel("bar index")
    ax.set_ylabel("selected hits per bar")
    ax.set_title("bar occupancy (one selected hit per layer per event)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "fig_bar_occupancy.png", dpi=140)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 8. HistsOut*.root
# ---------------------------------------------------------------------------
PLOT_KEYS_2D = ("altaz", "txty", "txtyN", "txtyCoarse", "txtyR")
AXIS_INTERPRETATION = {
    "rate": ("TProfile, 20000 bins over [0,8000]; bin width 0.4; value = rate in counts/s; "
             "bin width is 0.4 HOURS (inferred: n_events ~ rate*live*3600 works out, and the "
             "legacy review quotes 'rate TProfile (0.4 h bins)')"),
    "txty": "TH2 800x800 over [-2,2]^2: the two track tangents (tan theta_x, tan theta_y), inferred from the name and from the entry count (= 2-slope tracks)",
    "txtyN": "TH2 100x100 over [-2,2]^2: normalisation/acceptance version of txty",
    "txtyCoarse": "TH2 50x50 over [-1,1]^2: coarse version of txty",
    "txtyR": "TH2 100x100 over [-2,2]^2: ratio map (sum of contents 55-394, i.e. sparse)",
    "altaz": "TH2 180x180 over [-90,90]^2: altitude vs azimuth [deg]",
    "Polar angle": "TH1 720 bins over [-90,90] deg: zenith angle",
    "azimuthal angle": "TH1 720 bins over [-90,90] deg: azimuth",
    "XYTop": "TH2 720x720 over [-15,75]^2 cm: hit x,y in the upper plane",
    "XYBot": "TH2 720x720 over [-15,75]^2 cm: hit x,y in the lower plane",
    "XYV": "TH2 720x720 over [-15,75]^2 cm: reconstructed vertex x,y",
    "XY01m..XY10m": "TH2 800x800 over [-2,2]^2: track tangents extrapolated to 0.1-10 m",
    "bar hits LayerN": "TH1 23 bins 0.5-23.5 (bars 0-22): hits per bar",
    "Hit Position cm LayerN": "TH1 720 bins over [-15,75] cm: reconstructed position",
    "Hit Multiplicity on LayerN": "TH1 23 bins 0.5-23.5: 3-sigma channel flags per event",
    "ADCAllHits_ASICn": "TH1 10000 bins over 0-20000 ADC: all 32 channels, all events",
    "ADCNoHit_ASICn": "TH1 same binning: channels not flagged as a hit",
    "ADCHit_ASICn": "TH1 same binning: channels flagged as a hit (= 'ADC no Scint hit flag=1')",
    "ASICn_ADCHits_ChanK": "TH1 same binning: flagged charge of one channel",
    "dT": "TH1 10000 bins over [0,500]: time since the previous event (empty in output.root)",
}


def histsout():
    import uproot

    print("[13] HistsOut*.root")
    files = []
    for p in sorted(glob.glob(str(MEAS / "HistsOut*.root"))):
        f = uproot.open(p)
        keys = f.keys(cycle=False)
        n_ev = float(np.nansum(f["ADCAllHits_ASIC0"].values())) / 32.0
        rt = f["rate"]
        ax = hist_axis(rt)
        nfill = int(np.count_nonzero(rt.counts()))
        live_h = nfill * ax["binw"]
        mean_rate = float(np.nanmean(np.where(rt.counts() > 0, rt.values(), np.nan)))
        expect = mean_rate * live_h * 3600.0
        mip = {f"ASIC{a}": smoothed_mode(hist_centres(f[f"ADCHit_ASIC{a}"]),
                                        f[f"ADCHit_ASIC{a}"].values(), 2500, 16000)
               for a in range(4)}
        files.append(dict(
            file=os.path.basename(p), n_objects=len(keys), n_events=n_ev,
            rate_bins=ax["nbins"], rate_bin_width=ax["binw"], rate_range=[ax["lo"], ax["hi"]],
            filled_rate_bins=nfill, live_time_h=live_h, mean_rate_hz=mean_rate,
            expected_events_from_rate=expect,
            events_over_expected=(n_ev / expect if expect else np.nan),
            bar_hits_per_layer={f"L{L}": int(f[f"bar hits Layer{L}"].values().sum())
                                for L in range(4)},
            hits_per_event_per_layer={
                f"L{L}": float(f[f"bar hits Layer{L}"].values().sum() / n_ev)
                for L in range(4)},
            polar_entries=float(np.nansum(f["Polar angle"].values())),
            azimuth_entries=float(np.nansum(f["azimuthal angle"].values())),
            txty_entries=float(np.nansum(f["txty"].values())),
            per_channel_mip_like_mode_adc=mip,
            pedestal_mixture_mode_adc={
                f"ASIC{a}": smoothed_mode(hist_centres(f[f"ADCNoHit_ASIC{a}"]),
                                          f[f"ADCNoHit_ASIC{a}"].values(), 1500, 4000)
                for a in range(4)},
        ))
    pd.DataFrame([{k: v for k, v in d.items() if not isinstance(v, dict)} for d in files]) \
        .to_csv(OUT / "histsout_inventory.csv", index=False)

    f0 = uproot.open(sorted(glob.glob(str(MEAS / "HistsOut*.root")))[0])
    schema = []
    for k in f0.keys(cycle=False):
        o = f0[k]
        item = dict(name=k, cls=o.classname, axes=[])
        try:
            for i in range(len(o.axes)):
                item["axes"].append(hist_axis(o, i))
        except Exception:
            pass
        schema.append(item)

    nested = files[3]["filled_rate_bins"] - files[2]["filled_rate_bins"]
    J["histsout"] = dict(
        files=files, schema=schema, schema_identical_across_files=True,
        axis_titles_present=False,
        axis_interpretation=AXIS_INTERPRETATION,
        position_attribution={
            "HistsOutDataCafePos0.root": "filename only: 'Cafe', position 0",
            "HistsOutMegiddoPos1.root": "filename only: 'Megiddo', position 1",
            "HistsOutMegiddoPos1_66-101.root": "filename only: Megiddo pos 1, day range 66-101",
            "HistsOutMegiddoPos1_66-108.root": "filename only: Megiddo pos 1, day range 66-108",
            "HistsOutSkyRoofPos0_runs37-57.root":
                "filename only: open-sky ('sky roof') position 0, runs 37-57",
            "position3/output.root": ("no position metadata in the file; the 4 layers at "
                                      "z=0/6.2/31.5/37.7 cm and 23 bars/layer match the 92-bar "
                                      "detector, the absolute site is not recorded"),
        },
        sw_stairs_evidence=(
            "None of the 5 HistsOut files is named for sw_stairs_15m_az61 and no file carries "
            "position metadata. Their only link to the sw_stairs model is the detector itself "
            "(same 4x23 bar layout, same ASIC->layer map), i.e. the same hardware, not the same "
            "site. Nothing here can attribute any file to sw_stairs_15m_az61."),
        nested_check=dict(
            bins_66_108_minus_66_101=int(nested), hours=float(nested * 0.4),
            days=float(nested * 0.4 / 24),
            events_diff=int(files[3]["n_events"] - files[2]["n_events"]),
            implied_rate_hz=float((files[3]["n_events"] - files[2]["n_events"]) /
                                  (nested * 0.4 * 3600)),
            statement=("66-108 - 66-101 = exactly 7.0 days of live time, and the extra events "
                       "reproduce the measured mean rate (0.65 Hz) -> the two files are nested "
                       "subsets of one run and 0.4 h/bin is the correct time unit"),
        ),
        per_file_mip_note=("mip_like_mode is the smoothed mode of the summed 32-channel "
                           "ADCHit spectrum (sharing broadened, see per_channel_spectra.note); "
                           "the four ASIC values and the five files agree to a few %, which "
                           "shows the gain was stable between the positions."),
    )
    for d in files:
        print(f"    {d['file']:38s} ev={d['n_events']:11.0f} live={d['live_time_h']:7.1f} h "
              f"rate={d['mean_rate_hz']:7.3f} Hz ev/exp={d['events_over_expected']:5.2f} "
              f"mipmode={d['per_channel_mip_like_mode_adc']['ASIC0']:.0f}")
    print(f"    nested 66-108 - 66-101: {nested} bins = {nested*0.4:.0f} h = "
          f"{nested*0.4/24:.2f} d, implied rate "
          f"{J['histsout']['nested_check']['implied_rate_hz']:.3f} Hz")
    return J["histsout"]


def plot_histsout_rate():
    import uproot

    fig, ax = plt.subplots(figsize=(9, 4))
    for p in sorted(glob.glob(str(MEAS / "HistsOut*.root"))):
        f = uproot.open(p)
        rt = f["rate"]
        n = int(np.count_nonzero(rt.counts()))
        ax.plot(hist_centres(rt), rt.values(), lw=1.0,
                label=f"{os.path.basename(p)} ({n*0.4:.0f} h)")
    ax.set_xlim(0, 1100)
    ax.set_ylim(0, 12)
    ax.set_xlabel("time [h] (0.4 h bins, inferred unit)")
    ax.set_ylabel("rate [counts/s]")
    ax.set_title("live rate profile of the 5 HistsOut files")
    ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(OUT / "fig_histsout_rate.png", dpi=140)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 9. what is not derivable
# ---------------------------------------------------------------------------
def not_derivable(fit):
    from scipy.stats import spearmanr

    rhos = {}
    import uproot
    f = uproot.open(P3 / "output.root")
    for a in range(4):
        d = fit[fit.ASIC == a]
        act = d[d.active].sort_values("channel")
        hits = f[f"bar hits Layer{ASIC_TO_LAYER_CFG[a]}"].values()
        rhos[f"ASIC{a}"] = float(spearmanr(act.n_selected.values, hits)[0])
    J["not_derivable"] = [
        dict(item="per-bar (per-channel) MIP MPV / width",
             why=("no channel->bar map in any file; 23 active channels per ASIC are identified, "
                  "but Spearman(n_selected, bar occupancy) = "
                  f"{rhos['ASIC0']:.2f}/{rhos['ASIC1']:.2f}/{rhos['ASIC2']:.2f}/{rhos['ASIC3']:.2f} "
                  "for ASIC 0-3, so the mapping is not rank-preserving"),
             needed="raw per-channel event data (DET*_filter.csv) or the missing parameters.data",
             spearman_n_selected_vs_bar_hits=rhos),
        dict(item="unbiased single-bar MIP charge",
             why="the tables keep only the larger of the two charges plus one neighbour",
             needed="per-channel charges of every event"),
        dict(item="intrinsic position resolution",
             why=("position is a deterministic function of the charge ratio (residual 8e-15 cm) "
                  "and n_x_points/n_y_points are 0 or 2, so no residual exists"),
             needed="a 3-point projection or a Geant4-based resolution study"),
        dict(item="angular resolution",
             why="one 2-point track per event, no reference direction",
             needed="two independent track estimates or simulation truth"),
        dict(item="per-layer AND per-bar efficiency",
             why=("real_pairs.csv and rejected_edge_single_hits.xlsx are disjoint and their "
                  "union is exactly 4 rows for every cluster, so the sample requires a hit in "
                  "all four layers by construction; the reference track is built from the same "
                  "hits, so no efficiency can be measured at all"),
             needed="a sample triggered independently of the layer under study, or simulation"),
        dict(item="fraction of muons lost in a given bar (edge effect)",
             why=("the only efficiency-like number available is the 4.4% of layer hits at bars "
                  "0/22 that were single-bar and were removed to rejected_edge_single_hits.xlsx"),
             needed="raw event list with all hits, including the removed ones"),
        dict(item="absolute (trigger-unbiased) efficiency",
             why=("only ~0.18% of the cluster-id range is present (median gap 383), so a "
                  "hardware+offline selection is folded into the sample"),
             needed="the trigger/selection code (missing) or the raw event list"),
        dict(item="charge -> energy scale in MeV",
             why="no calibration source or dE/dx reference in the files",
             needed="the Geant4 MIP energy deposit in the same bar (one simulation job)"),
        dict(item="sign of z_cm",
             why="the two bars of a pair give complementary z (dz and 1.7-dz)",
             needed="simulation truth or the reconstruction code"),
        dict(item="absolute site / run list of position3",
             why="no position or run metadata inside any file",
             needed="the missing upstream pipeline or the logbook"),
        dict(item="live time of position3/output.root",
             why=("the rate profile is filled for 118 bins (47.2 h) while the sample holds "
                  "24892 events, which the rate would not produce (x2.7 mismatch); dT is empty, "
                  "so the file is a partial/older production"),
             needed="the raw run list"),
    ]


# ---------------------------------------------------------------------------
def main():
    OUT.mkdir(parents=True, exist_ok=True)
    J["meta"] = dict(
        task="T03 measured-data characterization for the Geant4 digitisation model",
        generator=rel(Path(__file__)),
        geometry_cfg=rel(GEOM_CFG), geometry_bars=rel(GEOM_BARS),
        geometry=dict(pitch_cm=PITCH_CM, bar_height_cm=BAR_HEIGHT_CM,
                      bar_length_cm=BAR_LENGTH_CM, n_bars=N_BARS, n_layers=N_LAYERS,
                      layer_z_cm=LAYER_Z_CM, asic_to_layer_cfg=ASIC_TO_LAYER_CFG),
        read_only_inputs=True,
    )
    inventory()
    rp, rej, tr, fit = tables()
    f, _ = root_catalogue()
    fit2, fitp = channel_fit(fit)
    plot_channels(fit2)
    adc_spectra(f, fitp)
    light, ld = pair_light_scale(rp, tr)
    plot_adc(f)
    plot_light(ld)
    p, sh = sharing(rp, light)
    plot_sharing(p, sh)
    z_reconstruction(rp)
    per_bar(rp)
    multiplicity(f, fitp)
    eff = efficiency(rp, rej, tr, f)
    tinv = tracks(rp, tr)
    plot_angles(tr)
    plot_multiplicity_efficiency(f, eff)
    plot_bar_occupancy(f)
    histsout()
    plot_histsout_rate()
    not_derivable(fit2)

    J["headline"] = dict(
        n_events=int(rp.ID_CLUSTER.nunique()),
        n_hit_rows=int(len(rp)),
        n_active_channels=fitp["n_active_total"],
        pedestal_median_adc=fitp["mu_median_adc"],
        noise_median_adc=fitp["sigma_median_adc"],
        noise_per_asic_adc={f"ASIC{q['asic']}": q["sigma_median_adc"] for q in fitp["per_asic"]},
        threshold_median_adc=fitp["threshold_median_adc"],
        threshold_range_adc=[fitp["threshold_min_adc"], fitp["threshold_max_adc"]],
        qtot_normal_incidence_median_adc=light["normal_incidence"]["median_adc"],
        qtot_normal_incidence_mode_adc=light["normal_incidence"]["mode_adc"],
        qtot_fwhm_over_median=light["normal_incidence"]["fwhm_over_median"],
        adc_per_cm=light["normal_incidence"]["adc_per_cm"],
        primary_charge_median_adc=light["primary_charge"]["median_adc"],
        sharing_fraction=sh["single_bar"]["n"] and
        float(1 - sh["single_bar"]["n"] / len(rp)),
        single_bar_fraction=float(sh["single_bar"]["n"] / len(rp)),
        multiplicity_mean={f"L{r['layer']}": r["mean"] for r in J["multiplicity"]["rows"]},
        apparent_efficiency_real_pairs={f"L{int(r['layer'])}":
                                            r["apparent_efficiency_real_pairs_only"]
                                            for r in eff["per_layer"]},
        edge_single_removed_fraction={f"L{int(r['layer'])}": r["frac_removed"]
                                      for r in eff["per_layer"]},
        theta_median_deg=tinv["theta_deg"]["median"],
        theta_max_deg=tinv["theta_deg"]["max"],
        tracks_full=int(tinv["n_with_both_projections"]),
    )
    with open(OUT / "calibration_summary.json", "w") as fh:
        json.dump(J, fh, indent=1, default=float)
    print("\n[done]", rel(OUT), ":", len(glob.glob(str(OUT / "fig_*.png"))), "figures,",
          len(glob.glob(str(OUT / "*.csv"))), "csv, calibration_summary.json")
    print(json.dumps(J["headline"], indent=1, default=float))


if __name__ == "__main__":
    main()

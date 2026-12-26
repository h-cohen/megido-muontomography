#!/usr/bin/env python3
"""E10 Stage 1 report fields (review r1 M2, spec Amendment B).

Pure functions: from the measured L = 4 m paired amplitude on sw_stairs they
give the verdict of gate (c), the paired gain g, the flips per excess track
and the N needed per size and station for the Stage-2 sigma_a targets.

Pre-registration: sigma_a(L = 4) > 0.25 -> gate (c) is INCONCLUSIVE (the
test "a within 2 sigma of 1.107" is vacuous at that precision) and Stage-2
sizing is not taken from (c) alone.
"""

from __future__ import annotations

import json
import math

A_REF = 1.107            # S01 joint amplitude
SIGMA_REF = 0.062        # its uncertainty
SCALE_FRAC = 0.10        # scale systematic (H1)
SIGMA_INCONCLUSIVE = 0.25


def gate_c(a: float, sigma_a: float) -> dict:
    tol = 2.0 * math.sqrt(sigma_a ** 2 + SIGMA_REF ** 2 + (SCALE_FRAC * A_REF) ** 2)
    if sigma_a > SIGMA_INCONCLUSIVE:
        verdict = "INCONCLUSIVE"
    else:
        verdict = "PASS" if abs(a - A_REF) <= tol else "FAIL"
    return {"a": a, "sigma_a": sigma_a, "tolerance": tol, "verdict": verdict,
            "inconclusive_if_sigma_above": SIGMA_INCONCLUSIVE}


def paired_gain(sigma_a_meas: float, counts_l4_surrogate: float,
                t_sim_s: float, t_surrogate_s: float) -> float:
    """g = (sigma_a expected unpaired-Poisson / measured)^2 = 1 / (sigma^2 * excess)."""
    excess = counts_l4_surrogate * t_sim_s / t_surrogate_s
    return 1.0 / (sigma_a_meas ** 2 * excess)


def n_needed(sigma_target: float, g: float, counts: float, t_surrogate_s: float,
             phi_win_cm2_s: float, area_cm2: float) -> int:
    """Events for sigma_a = target: excess_needed = 1/(g sigma^2), N = T*Phi*A."""
    t_sim = (1.0 / (g * sigma_target ** 2)) / counts * t_surrogate_s
    return int(math.ceil(t_sim * phi_win_cm2_s * area_cm2 / 1e5) * 1e5)


def stage1_report(a, sigma_a, n_flips, n_excess_measured, counts_l4_sw,
                  n_events, phi_win_sw, area_cm2, t_surrogate_s, design_counts,
                  phi_win_by_station, sigma_targets, sizes_by_station,
                  pairing_identity_fraction, ms_per_event=None) -> dict:
    t_sim = n_events / (phi_win_sw * area_cm2)
    g = paired_gain(sigma_a, counts_l4_sw, t_sim, t_surrogate_s)
    need = {}
    for sid, sizes in sizes_by_station.items():
        need[sid] = {f"L{L:g}": n_needed(sigma_targets[f"{L:g}"], g,
                                         design_counts[sid][f"L{L:g}"],
                                         t_surrogate_s, phi_win_by_station[sid],
                                         area_cm2) for L in sizes}
    return {"gate_c": gate_c(a, sigma_a), "paired_gain_g": g,
            "flips_per_excess_track": (n_flips / n_excess_measured
                                       if n_excess_measured else None),
            "digitised_pairing_identity_fraction": pairing_identity_fraction,
            "n_events_needed": need, "ms_per_event_measured": ms_per_event,
            "note": "no capability number from Stage 1 alone; Stage-2 N from g"}


if __name__ == "__main__":
    print(json.dumps(gate_c(1.1, 0.3), indent=1))

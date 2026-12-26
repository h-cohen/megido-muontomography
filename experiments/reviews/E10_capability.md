# E10 capability (fast model, no Geant4): L_min of a cube void, 1-3 stations

Code `tools/analysis/e10_capability.py` (test `tests/test_e10_capability.py`); numbers `runs/E10_capability/capability.json` (full joint z(L) per layout x T x D x floor), figure `reports/figures/E10_Lmin_vs_T.png`. Record `E10_capability` (corrected, latest) in `experiments/results.jsonl`.

## Headline: L_min is a bracket set by the floor model, not a single number
Two-station sw+T06, 3 sigma, D = 0, a = 1.107: 90 d stat-only 1.18 / E04 1.24 / detrended-poly 1.37 / diag4 1.66 m; 1 yr 0.91 / 1.02 / 1.23 / 1.62 m. Under diag4 90 d -> 1 yr gains only 2.4 % (floor-limited: exposure beyond ~30 d does not help). Quote the bracket, not one floor.

## Method
- Void at committed (4.125, 3.125, 14.5) m, yaw 61 deg; stations sw_stairs_15m_az61, T06_along_t0, T10_along_t45m. Templates K(M(r0(R-1))) with S(X) v2.
- K, M measured on the keyed sigma_add 3.53 mm Stage-2 sw null (K = 2.48 deg smeared; standard 2.35); applied to all stations (same detector).
- Targeted matched filter, z^2 = s^T C^-1 s, s = a mu t; bins with null >= 5 counts, theta_det <= 40.5, X in 58.1-119.4 m.w.e. Tables use a = 1.107 (the earlier sw-only reference) unless stated; see the a = 1.243 section.
- Acceptance: the capability analysis keeps the 40.5 deg cut; restricting to 36 deg changes L_min by < 0.4 % (section below), so the Geant4-side 36 deg restriction does not affect these numbers.
- Floors (each a model choice, none is the truth):
  - stat: Poisson only.
  - E04 (PROVISIONAL): smooth-scenario nuisances #1 norm, #2 spectrum, #3 density, #6 pose (tx, ty, rotation 0.5 deg), #7 sky dipole profiled with Gaussian priors + #5 LiDAR as 0.6 % diagonal; #4 inhomogeneity not included.
  - diag4: 4 % rms per-bin floor added on the diagonal (sw_stairs closure rms). NOT a physical 'uncorrelated per-bin' error: the measured residual is mostly smooth (low-order polynomial in tan_x, tan_y fits reduce the rms sw 4.2 -> 2.3-2.6 %, T06(<36) 5.4 -> 1.1-1.5 %, T10 4.6 -> 3.4 %). A smooth residual is partly absorbed by the nuisances, so diag4 is pessimistic in that respect; its value also depends on the 3 deg bin size (finer bins at fixed % floor weigh the floor more per count).
  - poly: same diagonal form, but with the rms of the polynomial-detrended residual per view (sw 2.5 %, T06 1.3 %, T10 3.4 %; from the reviewer fits `runs/E10_review/chk3.py`), i.e. a floor for the part of the residual that a smooth nuisance cannot absorb.
  - Caveat common to all floors: T06's smooth residual PROJECTS onto the void template (raw a_bias = +0.45 +- 0.14 at L3, +0.21 +- 0.07 at L4; sw and T10 consistent with 0; `runs/E10_review/chk3.py`). A template-correlated floor is therefore not conservative there: a per-bin diagonal floor does not model a bias that mimics the signal.
- Station combination: default floors uncorrelated between stations (z_joint^2 = sum z_i^2). Correlation sensitivity below.
- Scale nuisance +-10 % multiplies a (z is linear in a); band in the table below and in the json (`*_lo/_hi`).
- Size grid [0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0] m; L_min by log-log interpolation of z(L); '<0.5' / '>4.0' = outside grid. Simultaneous = each detector live T; 'seq' = one detector, T split equally.

## L_min(3 sigma) [m], D = 0 (air), a = 1.107; cells = stat / E04 / poly / diag4
| layout | 30 d | 90 d | 1 yr |
|---|---|---|---|
| sw | 1.58 / 1.64 / 1.83 / 2.04 | 1.31 / 1.38 / 1.71 / 1.97 | 1.02 / 1.16 / 1.65 / 1.94 |
| T06 | 1.65 / 1.70 / 1.69 / 1.94 | 1.36 / 1.41 / 1.45 / 1.82 | 1.06 / 1.15 / 1.28 / 1.77 |
| T10 | 1.87 / 1.95 / 2.33 / 2.44 | 1.55 / 1.65 / 2.24 / 2.36 | 1.21 / 1.39 / 2.19 / 2.33 |
| sw+T06 | 1.43 / 1.47 / 1.54 / 1.75 | 1.18 / 1.24 / 1.37 / 1.66 | 0.91 / 1.02 / 1.23 / 1.62 |
| sw+T06+T10 | 1.38 / 1.42 / 1.52 / 1.70 | 1.14 / 1.20 / 1.35 / 1.62 | 0.87 / 0.99 / 1.22 / 1.59 |
| sw+T06 seq | 1.61 / 1.66 / 1.70 / 1.84 | 1.33 / 1.38 / 1.47 / 1.71 | 1.04 / 1.11 / 1.29 / 1.64 |
| sw+T06+T10 seq | 1.68 / 1.72 / 1.76 / 1.86 | 1.38 / 1.42 / 1.52 / 1.70 | 1.08 / 1.14 / 1.32 / 1.61 |

## L_min(3 sigma) [m], D = 0.5 D_rock, a = 1.107; cells = stat / E04 / poly / diag4
| layout | 30 d | 90 d | 1 yr |
|---|---|---|---|
| sw | 2.07 / 2.16 / 2.41 / 2.71 | 1.69 / 1.79 / 2.24 / 2.61 | 1.31 / 1.49 / 2.16 / 2.57 |
| T06 | 2.17 / 2.24 / 2.23 / 2.57 | 1.76 / 1.84 / 1.89 / 2.41 | 1.37 / 1.49 / 1.65 / 2.33 |
| T10 | 2.45 / 2.59 / 3.09 / 3.24 | 1.98 / 2.14 / 2.96 / 3.13 | 1.55 / 1.79 / 2.90 / 3.09 |
| sw+T06 | 1.86 / 1.92 / 2.02 / 2.30 | 1.52 / 1.60 / 1.77 / 2.18 | 1.19 / 1.32 / 1.58 / 2.13 |
| sw+T06+T10 | 1.79 / 1.85 / 1.98 / 2.23 | 1.46 / 1.54 / 1.75 / 2.12 | 1.14 / 1.28 / 1.57 / 2.07 |
| sw+T06 seq | 2.11 / 2.18 / 2.23 / 2.44 | 1.72 / 1.79 / 1.92 / 2.25 | 1.34 / 1.44 / 1.66 / 2.15 |
| sw+T06+T10 seq | 2.20 / 2.27 / 2.31 / 2.46 | 1.79 / 1.85 / 1.98 / 2.23 | 1.39 / 1.47 / 1.70 / 2.11 |

## Effect of a (Geant4 amplitude), D = 0, 3 sigma, 90 d and 1 yr; cells = stat / E04 / poly / diag4
Geant4 joint a = 1.243 +- 0.080 (stat; thdet < 36, common a over 8 terms; per view sw 1.167, T06 1.148, T10 1.499 +- 0.161, view consistency p = 0.16, so T10's high a is not significant). The 1.107 tables are conservative by about 4 % in L_min. The common-a error is statistical; the template-model systematic is shared across views.
| layout | T | a = 1.107 (tables) | a = 1.243 joint | per-view a |
|---|---|---|---|---|
| sw | 90d | 1.31 / 1.38 / 1.71 / 1.97 | 1.25 / 1.32 / 1.64 / 1.89 | 1.28 / 1.35 / 1.67 / 1.93 |
| sw | 1yr | 1.02 / 1.16 / 1.65 / 1.94 | 0.98 / 1.11 / 1.58 / 1.86 | 1.00 / 1.14 / 1.62 / 1.91 |
| sw+T06 | 90d | 1.18 / 1.24 / 1.37 / 1.66 | 1.13 / 1.18 / 1.31 / 1.59 | 1.16 / 1.22 / 1.35 / 1.64 |
| sw+T06 | 1yr | 0.91 / 1.02 / 1.23 / 1.62 | 0.87 / 0.98 / 1.18 / 1.56 | 0.90 / 1.00 / 1.21 / 1.60 |
| sw+T06+T10 | 90d | 1.14 / 1.20 / 1.35 / 1.62 | 1.09 / 1.15 / 1.30 / 1.56 | 1.10 / 1.15 / 1.33 / 1.58 |
| sw+T06+T10 | 1yr | 0.87 / 0.99 / 1.22 / 1.59 | 0.83 / 0.94 / 1.17 / 1.52 | 0.83 / 0.95 / 1.20 / 1.54 |

## Inter-station floor correlation rho (M4), D = 0, 3 sigma, a = 1.107; cells = rho 0 / 0.5 / 1
Shared S(X)/spectrum model error would correlate the floors. Floor variance per station in amplitude units f_i = 1/z_floor^2 - 1/z_stat^2, correlated by rho; combination with non-negative weights (no cancellation of a shared floor). The Geant4 residuals differ per view (sw X-trend, T06 acceptance edge, T10 none), which supports rho < 1 only weakly. 'gain' = 1 - L_min(sw+T06)/min(L_min(sw), L_min(T06)).
| floor | T | sw | T06 | sw+T06 (rho 0 / 0.5 / 1) | gain rho 0 / 0.5 / 1 | 3 stations (rho 0 / 0.5 / 1) |
|---|---|---|---|---|---|---|
| e04 | 90d | 1.38 | 1.41 | 1.24 / 1.26 / 1.28 | 10 % / 9 % / 7 % | 1.20 / 1.24 / 1.27 |
| e04 | 1yr | 1.16 | 1.15 | 1.02 / 1.06 / 1.09 | 11 % / 8 % / 5 % | 0.99 / 1.05 / 1.09 |
| poly | 90d | 1.71 | 1.45 | 1.37 / 1.41 / 1.44 | 6 % / 3 % / 0 % | 1.35 / 1.41 / 1.44 |
| poly | 1yr | 1.65 | 1.28 | 1.23 / 1.27 / 1.28 | 4 % / 0 % / 0 % | 1.22 / 1.27 / 1.28 |
| diag4 | 90d | 1.97 | 1.82 | 1.66 / 1.77 / 1.82 | 9 % / 3 % / 0 % | 1.62 / 1.77 / 1.82 |
| diag4 | 1yr | 1.94 | 1.77 | 1.62 / 1.73 / 1.77 | 8 % / 2 % / 0 % | 1.59 / 1.73 / 1.77 |

## 5 sigma and E04 columns, D = 0, simultaneous layouts [m]
| layout | E04 3s 30 d | 90 d | 1 yr | 5s stat 90 d | 5s E04 90 d | 5s poly 90 d | 5s diag4 90 d |
|---|---|---|---|---|---|---|---|
| sw | 1.64 | 1.38 | 1.16 | 1.56 | 1.65 | 2.06 | 2.39 |
| T06 | 1.70 | 1.41 | 1.15 | 1.63 | 1.70 | 1.74 | 2.20 |
| T10 | 1.95 | 1.65 | 1.39 | 1.84 | 1.97 | 2.71 | 2.86 |
| sw+T06 | 1.47 | 1.24 | 1.02 | 1.41 | 1.48 | 1.64 | 2.00 |
| sw+T06+T10 | 1.42 | 1.20 | 0.99 | 1.36 | 1.43 | 1.62 | 1.95 |

## Scale nuisance (+-10 % on a): L_min(3s) [m] as hi-a / nominal / lo-a, D = 0, 90 d
- sw: stat 1.26/1.31/1.35; e04 1.33/1.38/1.43; poly 1.65/1.71/1.77; diag4 1.90/1.97/2.05
- sw+T06: stat 1.14/1.18/1.22; e04 1.19/1.24/1.28; poly 1.32/1.37/1.42; diag4 1.61/1.66/1.73
- sw+T06+T10: stat 1.10/1.14/1.18; e04 1.16/1.20/1.24; poly 1.31/1.35/1.40; diag4 1.57/1.62/1.69

## Marginal gain of the 3rd station (T10 added to sw+T06), 90 d, L_min(3s), stop criterion gain < 10 %
'pv' = per-view Geant4 a (sw 1.167, T06 1.148, T10 1.499); nominal a = 1.107 otherwise. rho1 = fully correlated floor between stations.
| D | floor | sw+T06 | sw+T06+T10 | gain (a 1.107) | gain (per-view a) |
|---|---|---|---|---|---|
| D0 | stat | 1.18 | 1.14 | 3.4 % | 5.5 % |
| D0 | e04 | 1.24 | 1.20 | 3.1 % | 5.0 % |
| D0 | poly | 1.37 | 1.35 | 1.0 % | 1.6 % |
| D0 | diag4 | 1.66 | 1.62 | 2.4 % | 3.8 % |
| D0 | poly_rho1 | 1.44 | 1.44 | 0.0 % | 0.0 % |
| D0 | diag4_rho1 | 1.82 | 1.82 | 0.0 % | 0.0 % |
| D05 | stat | 1.52 | 1.46 | 3.3 % | 5.1 % |
| D05 | e04 | 1.60 | 1.54 | 3.3 % | 5.1 % |
| D05 | poly | 1.77 | 1.75 | 1.2 % | 1.9 % |
| D05 | diag4 | 2.18 | 2.12 | 2.7 % | 4.3 % |
| D05 | poly_rho1 | 1.88 | 1.88 | 0.0 % | 0.0 % |
| D05 | diag4_rho1 | 2.41 | 2.41 | 0.0 % | 0.0 % |

## Acceptance cut theta_det < 36 deg (Geant4: A4 under-predicts T06 null up to +47 % at 44-46 deg); primary cut = 40.5 deg
- sw+T06, L_min(3s) 90 d D=0, cut 40.5 -> 36: stat 1.178 -> 1.179 (+0.1 %); e04 1.235 -> 1.241 (+0.4 %); diag4 1.663 -> 1.670 (+0.4 %)
- sw+T06+T10, L_min(3s) 90 d D=0, cut 40.5 -> 36: stat 1.138 -> 1.139 (+0.1 %); e04 1.196 -> 1.201 (+0.4 %); diag4 1.624 -> 1.629 (+0.3 %)
Change < 0.4 % everywhere (the void views are at theta_det 20-35 deg), so the capability analysis keeps the 40.5 deg acceptance; the 36 deg set is in the json (`results_th36`).

## 3D localisation, deployment-scale (fast model, unpaired data, D = 0): sigma_z / sigma_3D [m], stat-only ; diag4
STATISTICAL-ONLY and ASYMPTOTIC (Fisher, valid for z >> 1) numbers. They omit the 0.3-0.4 m template-vs-R^T centroid shift, the +0.19 +- 0.11 m residual vertical offset and the T10 ty +2.6 sigma offset of the Geant4 centroids, so a model-centroid systematic of >= 0.2-0.4 m is NOT included; do not read the 0.05-0.2 m entries as deployment accuracy. Fisher info of the template position (a profiled) on the r0 background, per view; triangulated with the station-to-void Jacobians (committed frame, z vertical); rigid image shift on 3 deg bins. Unpaired data: the paired Geant4 analysis is 2-3x tighter (below; ~2x is the expected pairing gain, the excess up to 3.2x is unexplained).
| layout, L [m] | 30 d | 90 d | 1 yr |
|---|---|---|---|
| sw+T06, 1.5 | 0.84/1.00 ; 1.46/1.77 | 0.48/0.58 ; 1.29/1.56 | 0.24/0.29 ; 1.21/1.47 |
| sw+T06, 2 | 0.42/0.50 ; 0.73/0.88 | 0.24/0.29 ; 0.64/0.78 | 0.12/0.14 ; 0.60/0.73 |
| sw+T06, 3 | 0.18/0.21 ; 0.31/0.37 | 0.10/0.12 ; 0.27/0.33 | 0.05/0.06 ; 0.26/0.31 |
| sw+T06, 4 | 0.10/0.12 ; 0.18/0.22 | 0.06/0.07 ; 0.16/0.19 | 0.03/0.03 ; 0.15/0.18 |
| sw+T06+T10, 1.5 | 0.74/0.90 ; 1.29/1.58 | 0.43/0.52 ; 1.13/1.39 | 0.21/0.26 ; 1.07/1.31 |
| sw+T06+T10, 2 | 0.36/0.44 ; 0.63/0.78 | 0.21/0.26 ; 0.56/0.68 | 0.10/0.13 ; 0.52/0.64 |
| sw+T06+T10, 3 | 0.15/0.19 ; 0.27/0.33 | 0.09/0.11 ; 0.23/0.29 | 0.04/0.05 ; 0.22/0.27 |
| sw+T06+T10, 4 | 0.09/0.11 ; 0.15/0.19 | 0.05/0.06 ; 0.13/0.16 | 0.03/0.03 ; 0.12/0.15 |

## Fisher vs paired Geant4 sigma_dz at the real Geant4 live times (M5)
Fisher (unpaired, stat-only, a = 1.107, fast templates) evaluated at each view's real live time (`joint.json: live_time_days`) vs the paired Geant4 sigma_dz (up) from `triangulation_template_ref`. The ratio ~2 is the amplitude gain of pairing (the paired analysis cancels the null fluctuation; the unpaired Fisher carries it). Ratios 2.4-3.2 (L2; pairs containing T10 at the short 4.4 m sw+T10 baseline) are larger than 2; the reason (weak asymptotics at small z, or view-specific null noise) was not investigated.
| L | views | live days | Fisher sigma_z [m] | paired sigma_up [m] | Fisher / paired |
|---|---|---|---|---|---|
| 2 | sw+T06 | 5.94 / 9.13 | 0.84 | 0.26 | 3.23 |
| 3 | sw+T06 | 2.95 / 4.65 | 0.50 | 0.24 | 2.10 |
| 3 | sw+T10 | 2.95 / 5.02 | 1.89 | 0.70 | 2.71 |
| 3 | T06+T10 | 4.65 / 5.02 | 0.46 | 0.19 | 2.44 |
| 3 | sw+T06+T10 | 2.95 / 4.65 / 5.02 | 0.40 | 0.18 | 2.19 |
| 4 | sw+T06 | 1.18 / 1.91 | 0.45 | 0.23 | 2.00 |
| 4 | sw+T10 | 1.18 / 2.08 | 1.70 | 0.71 | 2.40 |
| 4 | T06+T10 | 1.91 / 2.08 | 0.42 | 0.19 | 2.15 |
| 4 | sw+T06+T10 | 1.18 / 1.91 / 2.08 | 0.36 | 0.18 | 1.99 |

Verdict (3rd station): max gain per floor (D0/D05, nominal or per-view a): stat 5.5 %, e04 5.1 %, poly 1.9 %, diag4 4.3 %, poly_rho1 0.0 %, diag4_rho1 0.0 % -> < 10 % under every floor: stop at 2 stations on the capability criterion.
Caveats: surrogate only; floors are model choices (bracket); the per-view a of T10 (1.499) is not significantly different from the others (p = 0.16); T06 residual projects on the template (above).


"""S01 Geant4-derived surrogate forward model.

Modules
-------
geometry  stations, aperture sub-rays, exact mesh opacity, box voids, cover.
survival  S(X) fit to the E02 null and the CSDA comparison; its valid X range.
kernel    empirical kernels from the null: K (arrival -> reco) and
          M (sampled -> arrival, multiple scattering through the rock).
model     absolute null rate, aperture/angle-averaged void ratio, templates.
validate  validation steps 1-2 driver (null closure, combined amplitude).

The forward model is (S01 review r1 issue 1 applied)
    r0_j(sampled)    = Phi_j A_j S(X_j) W_j
    r0_i(arrival)    = sum_j M_ij r0_j
    mu_i(reco, void) = sum_j K_ij [ M (r0 (R - 1)) ]_j,
with the aperture and angular-bin averages taken over sub-rays and W the
generator's hard angular window in *sampled* space.

S(X) is constrained only over ``SurvivalModel.valid_range`` (58.1-105.8
m.w.e. at present); outside it the model flags (``check_range``) or raises
(``strict=True``) instead of silently extrapolating.
"""

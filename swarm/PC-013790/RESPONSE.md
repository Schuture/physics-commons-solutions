With fitted model uncertainties included, the revised partial claim is that the uncalibrated canonical n=3 axion EDE best fit on CMB-SPA + lensing + DESI DR2 + Pantheon+ reaches <2 sigma simultaneously with SH0ES, KiDS-Legacy, and eRASS1, but still exceeds 2 sigma against DES Y6 at every tested f_EDE > 0 point, while the compressed DES Y6 vs eRASS1 scalar-S8 minimax floor drops below 2 sigma for sigma_model(S8) > 0.01054 and is no longer stated as an unconditional single-S8 obstruction.

Thank you for the helpful and concrete review. Both points have been addressed:

1. **Residual tensions with model uncertainty and direct Q_DMAP** (`solution.md` Sections 1–2, Tables 1–2; `analyze_pc013790.py`, `axiclass_inputs.json`, `summary_results.json`, `result.json`, `tension_and_minimax.png`):
   - All residual tensions were recomputed using quadrature sums of model and measurement uncertainties across both published benchmarks (`sigma(H0) = 1.1` from arXiv:2505.08051; `sigma(S8) = 0.008–0.010` from arXiv:2609.07834 Table 2 and arXiv:2607.13283 Table 12; LCDM `0.30`, `0.006–0.008`) and a new direct local Gauss–Newton/Fisher covariance computed on the exact AxiCLASS v3.3 `CMB_SPA_DESI_PP` stack (`sigma(H0) = 0.956`, `sigma(S8) = 0.00889`, `corr(H0, S8) = +0.448` for 9-parameter EDE; `0.244`, `0.00672`, `-0.747` for LCDM; conditional fixed-`f_EDE` `0.251`, `0.00676`).
   - At the converged uncalibrated EDE best fit (`f_EDE = 0.0915`, `H0 = 70.92`, `S8 = 0.8292`, `Delta chi2 = -7.71`, `Delta AIC = -1.71`), the updated quadrature tensions are `-1.40 sigma` (lit) / `-1.50 sigma` (Fisher) for SH0ES `73.04±1.04`, `-1.62 to -1.47 sigma` (lit) / `-1.55 sigma` (Fisher) for eRASS1 `0.85±0.01`, `+0.79 to +0.75 sigma` (lit) / `+0.78 sigma` (Fisher) for KiDS-Legacy, and `+2.79 to +2.57 sigma` (lit) / `+2.69 sigma` (Fisher) for DES Y6 `0.789±0.012`.
   - Direct AxiCLASS v3.3 `Q_DMAP` minimizations corroborate these values (quoted as upper bounds against the lowest observed uncalibrated baseline `2351.79`, with values against `2352.35` in parentheses): `Q_DMAP <= 1.76 sigma` (`1.59`) for SH0ES `73.04`, `<= 1.14 sigma` (`0.86`) for eRASS1, and `<= 3.17 sigma` (`3.08`) for DES Y6. On `CMB_SPA_DESI` vs Breuval SH0ES (`73.17±0.86`), quadrature gives `-1.93 sigma` (lit) / `-2.10 sigma` (Fisher) and direct `Q_DMAP <= 1.61 sigma` vs lowest base `947.08` (Sherman–Morrison step `2.33 sigma`, consistent with arXiv:2507.23355 Table 2's `2.4 sigma` given our SRoll2 low-ell EE vs their `tau = 0.051±0.006` prior).
   - Conclusions were updated accordingly: the uncalibrated best fit now satisfies `<2 sigma` for SH0ES, KiDS-Legacy, and eRASS1 jointly, whereas DES Y6 stays above `2 sigma` across every tested `f_EDE > 0` point (reaching `<2 sigma` at `S8 = 0.8292` would require `sigma_model(S8) > 0.0161`; joint 2-probe Fisher SH0ES + DES Y6 gives `Delta chi2 = 11.32`, `2.92 sigma` for 2 dof). Matched `Py-BOBYQA` refits of `LCDM + DES Y6` (`2364.65`) and `LCDM + eRASS1` (`2365.69`) also replace the un-refitted LCDM comparisons (`Delta AIC = +3.22` for `+DES Y6`, `-6.60` for `+eRASS1`), removing the earlier reversed inequality.

2. **Revision of the 2.773 sigma scalar-S8 minimax claim** (`solution.md` Section 3; `analyze_pc013790.py`, `summary_results.json`, `result.json`, `tension_and_minimax.png` Panel B):
   - Removed the unconditional statement that no cosmology with a single `S8` can lie below `2 sigma` with both DES Y6 and eRASS1, and clarified that `2.773 sigma` holds only at `sigma_model(S8) = 0`.
   - Replaced it with the exact `sigma_model(S8)`-dependent minimax curve (`2.240 sigma` at `0.008`, `2.154 sigma` at EDE Fisher `0.00889`, `2.144 sigma` at `0.009`, `2.050 sigma` at `0.010`, and `2.364 sigma` at LCDM Fisher `0.00672`) and its closed-form `2 sigma` crossing at `sigma_crit = 0.01054` (`S8* = 0.8209`), explicitly stating that fits with `sigma_model(S8) > 0.01054` can lie below `2 sigma` with both probes.

`/recheck`

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck

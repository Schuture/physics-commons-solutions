Revised claim: under ARISE-SAI-1.5 minus SSP2-4.5 (2050–2069), both CESM2-WACCM6 and UKESM1-0-LL agree in sign on dry-season VPD relief, MCWD_PET, MCWD_ET, and vegetation carbon gains, while rainfall-supply and dry-season-duration metrics (annual P, DRY3 ET, MCWD_100, DSL_100) diverge in sign; in the idealized 2D recycling–fire model, CESM2 yields no robust basin-wide sign for intact tree cover whereas UKESM1 gives a robust gain.

Thank you for the careful review. Both points have been addressed:

1. **Corrected the cross-model summary (`solution.md` Section 1 Core finding 1 and Section 4.2, `result.json`, and `ISSUE.md`).**
   - Removed the overstatement that every hydroclimate/soil-moisture (and fire/ecosystem) indicator flips sign between models.
   - Section 4.2 (expanded per-Kelvin table adding `Δ(P−ET)_DRY3/K`, `ΔcVeg_ANN/K`, and `p > 0.05` flags), Core finding 1, `result.json`, and `ISSUE.md` now separate four groups:
     - *Same sign in both models:* `DRY3` cooling (`−1.14` vs `−1.36 K K⁻¹`), `DRY3` VPD (`−0.101` vs `−0.218 kPa K⁻¹` Shapley; `−0.101` vs `−0.220` monthly), `MCWD_PET` (`+17.2` [`p = 0.045`] vs `+67.6 mm K⁻¹` [`p = 1.3×10⁻⁴`]), `MCWD_ET` (`+1.8` [`p = 0.53`, neutral] vs `+3.2 mm K⁻¹` [`p = 0.034`]), `DRY3 (P − ET)` (`+2.96` vs `+1.00 mm mo⁻¹ K⁻¹`), and annual `cVeg` (`+0.088 kgC m⁻²` [`+0.100/K`, `p = 0.052`, `7/10+`] vs `+0.868 kgC m⁻²` [`+0.530/K`, `p = 7.4×10⁻⁴`, `5/5+`]).
     - *Opposite sign across models:* annual precipitation (`−68.5` [`p = 0.0065`] vs `+39.7 mm yr⁻¹ K⁻¹` [`p = 0.051`]), `DRY3` ET (`−3.19` vs `+2.45 mm mo⁻¹ K⁻¹`), `MCWD_100` (`−14.2` vs `+19.0 mm K⁻¹`), and `DSL_100` (`+0.12` vs `−0.20 mo K⁻¹`).
     - *No established basin-mean sign in CESM2:* Basin `DRY3` rainfall (`−0.21 mm mo⁻¹`, `−0.23/K`, `p = 0.69`, split `4/6`) has no established sign because boreal-winter northern wetting (`DJF` NW/NE) offsets austral-winter southern drying (whereas fixed `JJA–SON` seasons dry significantly basin-wide in CESM2, explaining `MCWD_100` and `DSL_100`); Basin `SM_surf` (`p = 0.33`, `4/6`) and `TWS` (`p = 0.074`, `3/7`) are likewise non-significant/marginal at basin scale (significant `DRY3` drying is confined to SW/SE, while UKESM1 wets strongly basin-wide).
     - *Not cross-model comparable:* interactive fire exists only in CESM2 (UKESM1 lacks interactive fire), and dynamic PFT `treeFrac` exists only in UKESM1.

2. **Restated the CESM2 2D model result as having no robust sign (`solution.md` Section 1 Core finding 3 and Sections 5.1, 5.2, 6, 7, `ISSUE.md` open-part and Result sections, and `result.json`), backed by expanded archived diagnostics (`coupled_stability_model.py`, `data/coupled_stability_results.json`, `data/coupled_ablations.csv`, `figures/fig6_cesm2_robustness_audit.png`).**
   - Replaced the claim that CESM2's favorable VPD-only signal fails to survive with an explicit statement that CESM2 shows no robust basin-wide sign in the 2D model.
   - Archived switching-cell decompositions, `def0` sensitivity sweeps, `t_end = 250/500/1000 yr` checks, grid-resolution convergence (`2.5°`, `1.25°`, `0.625°`), native-grid (zero-interpolation) checks, four half-cell grid-phase shifts, dense `0–35%` deforestation sweep, recycling-kernel (`L`, anisotropy) sweeps, and ensemble-SE forcing MC (`n = 40`) for both models.
   - At `def0`, CESM2 `M4` gives a gain across all three grids (`+0.0061`, `+0.0029` [`2/368` gained], `+0.0030`) and on CESM2's native grid (`+0.0024`), shrinking via critical slowing down to `+0.0001` at `t = 1000 yr` (`1.25°`) and flipping negative under `γ_V = 0` (`−0.0038`) or direct `ΔET` (`−0.0057`).
   - At `def20`, the `−0.0018` at `1.25°` comes from a single switching cell out of `294` (`−10.62°N, −69.88°E`; remaining `293` cells sum to `−4×10⁻⁷`), collapsing to zero switching cells on CESM2's native grid (`−0.00007`, `0/388`) and in two of four grid phases, flipping across grids (`+0.0004`, `−0.0018`, `−0.0043`), oscillating across `0–35%` deforestation (`+0.0002` at `30%`), and spanning `+0.0004` to `+0.0084` vs `−0.0073` to `−0.0366` across parameters. UKESM1 stays positive across all deforestation levels (`+0.0272` to `+0.0367`), grids (including native `+0.0301–+0.0416`), phases, kernels, sensitivities, and `40/40` stochastic and SE-MC runs.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck

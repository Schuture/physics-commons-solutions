Thank you for catching the stale summary in `README.md`. The main claim in `solution.md` and the posted issue is unchanged.

1. **Updated `README.md` to match `solution.md` and the posted issue:**
   - Replaced the superseded second-order triaxial threshold (`0.3677`) with `μ_th = 0.3751` at `e = 0.20, p = 0` (`0.830×` of the first-order `0.4517`, with matched principal-axis pairing), together with `2LPT/1LPT = 0.731–0.878×` over `e = 0.02–0.30` at `p = 0`, `0.749–0.859×` across `e ∈ [0.05, 0.25], p ∈ [-0.10, 0.10]`, and `0.2630` from the Bond–Myers ellipsoidal-collapse cross-check.
   - Replaced the superseded abundance factors (`5.40–7.21`) with both converged full-domain (`λ3 > 0`, no cutoff) and compact-peak (`λ3 ≥ 0.10`, `A3 ≲ 7 q0*`) results at `σ_h* = 10⁻⁶` across `γ = 0.6378–0.9891`: `3.85–7.66×` uncut (`3.12–7.45×` at `σ_h* = 10⁻²`, collapse spin scaling as `σ_h*^(1/2) ln(1/σ_h*)` for `γ < 1`, shifted by `−3%` to `−16%`) and `5.27–7.66×` for `λ3 ≥ 0.10` (`β ∝ σ_h*⁵`, collapse spin `∝ σ_h*^(1/2)`, shifted by `−3%` to `+18%`).
   - Removed the withdrawn logarithmic-divergence claim for Eq. (40) of arXiv:2508.10070 and stated explicitly that the integral converges absolutely as `λ3 → 0+` at fixed `σ_h* > 0` (turning over at `λ3 ≲ σ_h*²` and decaying as `λ3^(3/2)`), while its intermediate plateau over `σ_h*² ≪ λ3 ≪ λ2` yields finite `ln(1/σ_h*)` growth in the uncut broad-spectrum (`γ < 1`) integral.
   - Aligned the scope (`partial`, strictly Newtonian, early matter domination only), reproduction commands, and limits with `solution.md`, including keeping the truncated-2LPT central-tensor (`q = 0`) turnaround `σ_h*^(-1/2)` spin diagnostic marked strictly tentative.

During our end-to-end consistency audit, we also fixed minor internal discrepancies without changing any headline numbers, figures, or claims:
- Corrected the `dN_BH/dln(λ3) / σ_h*⁵` column in the six `λ3^(3/2)`-decay rows of Table 3 in `solution.md` (`9.54×10⁻⁵`, `9.85×10⁻⁷`, `8.49×10⁻⁵`, `8.67×10⁻⁷`, `8.45×10⁻⁷`, `8.63×10⁻⁹`) and a 1-unit rounding in Table 1b (`273,748` at `γ = 0.8002`) so every table entry matches `results_main.json`, and updated the figure/CSV links in `solution.md` from `file://` to relative paths.
- Fixed a missing factor of `s` (`s^(1/2) → s^(3/2)`) in the secondary 3D volume-integral spin diagnostic `full_hr_spin_diagnostics` in `lpt_peak_core.py` so it matches `spin_mag_from_T` and Eq. (46) of arXiv:2508.10070, updating the parenthetical volume-integral medians in Section 3 of `solution.md` and `result.json` (central quadratic turnaround `4.3×10⁻⁵–3.8×10⁻⁴` vs. beyond-quadratic `O(q⁴)` terms `2.2×10⁻³–9.2×10⁻³`, further confirming the turnaround diagnostic is tentative).
- Re-ran `solve_pc003792.py` end-to-end (confirming bit-for-bit reproducibility of all other entries in `results_main.json` and `triaxial_thresholds_p0.csv`) and extended `verify_revision.py` to also verify the analytic Green-function slope `κ = 4/35`, zero-Jacobian forward-`θ` `6×6` companion-matrix 2LPT+res MC and round-trip bijection into `_solve_theta_newton`, the `HR2LPTBasis` bilinear identity, `full_hr_spin_diagnostics` prefactor parity, `n_pool = 96` vs. `256` stability (`−1.2%` uncut, `+1.0%` compact), full 170-cell Table 1a–3 parity against `results_main.json`, and cross-file headline consistency across `README.md`, `solution.md`, and `result.json`.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck

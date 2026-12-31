Thank you for the careful review. Both points have been resolved and all four validation suites and folder documents have been regenerated from the single final codebase.

1. **First-order IFI check, missing hard/finite IFI terms, and rerun of affected fits (`ew_core.py`, `qed_engine.py`, `run_validation.py`, `solution.md` Sec. 2.1–2.2, 3.3–3.4, 5–6):**
   Investigating the `0.010–0.013` (`v_max = 0.002`) and `+0.012` vs `-0.004` (`91.19 GeV, v < 0.99`) discrepancies uncovered five distinct defects, all now fixed:
   - `exact_o1_analytical()` subtracted `10 * D0 / ((2-v)*v)` instead of the true `v -> 0` residue `5 * (2-v) * D0 / ((2-v)*v)` in `Ud_x` (causing the spurious `+0.0119` on-peak offset at `v < 0.99`), used `A_gam = -1/2` instead of `+1/2`, and omitted the imaginary part of `-ln(1 - zeta)` in `A_Z`.
   - `f_box_gg_ir_sub()` had an incorrect normalization (`2*alpha/pi`, `1/(2 c_+)` instead of `alpha/pi`, `c_-/c_+^2`) and imaginary part (`ln^2 c_- + 2i*pi` instead of `0.5*ln^2 c_- + i*pi*ln c_-`), now fixed to the exact `M_Z -> 0` limit of `BVR_CBoxGZ` (Bardin et al., Nucl. Phys. B 351 (1991) 1, Eq. 4.5).
   - Both `ACCE-Quad` and `ACCE-MC` omitted the finite YFS interference exponent `Y_X^fin(c) = Q_e Q_f (alpha/pi)[2 Li_2(c_+) - 2 Li_2(c_-)]`, leaving the on-peak `O(1)` dilogarithm term of `BVR_CBoxGZ` uncancelled (`-0.0045` in `A_FB`). Including `Y_X^fin(c)` cancels it identically at every angle.
   - `ACCE-Quad` (`order >= 1`) now includes the exact pole-cancelled `O(alpha^1)` hard non-soft IFI remainder `_bardin_dH_T_FB_hard(v, c)` (Bardin et al. NPB 351 Eqs. 4.8–4.10; convoluted with ISR x FSR in `coherent`/`o1_convoluted` and unconvoluted alongside Born-level QED boxes in `o1_additive`), plus exact symmetric phase-space flux `s*(1 - v_I - r - r')`, pole-stripped `D_res` interpolation, and radiative-return-split quadrature.
   - Suite 1h previously compared hemisphere `A_FB` against `exact_o1_analytical()`'s first angular moment `(3/4)<2 cos theta*>` (a `14.6%` observable difference even as `v_max -> 0`). We added the exact closed-form Bardin NPB 351 hemisphere reference `exact_o1_bardin_ifi()` and returned `A_FB_mom` from `ACCE-Quad`.

   In the updated Suite 1h (`solution.md` Sec. 3.3, `data/suite1_benchmarks.json`), coherent `ACCE-Quad` (`order=1`, `use_qed_boxes=True`, `alpha_QED = 1e-4 * alpha_0`) agrees with exact Bardin NPB 351 hemisphere `Delta A_FB` across all 12 points (`87.9/91.19/94.69 GeV x 0.002/0.05/0.20/0.99`) to `max|err| = 5.28e-6` (`<= 7.40e-7` for `v <= 0.05`, `<= 6.27e-7` on-peak across all `v_max`; `o1_additive <= 5.15e-6`), below the `1e-5` assumed `A_FB` uncertainty. On-peak at `v < 0.99`, `Delta A_FB` is `+0.000255` (hemisphere) and `+0.000340` / `+0.000328` (first moment, JY / ACCE), and physical `O(alpha^2)` IFI at `c < 0.95` is `+0.00079`, consistent with `arXiv:1801.08611` (`O(Gamma_Z/M_Z) < 1e-3`).

   All four suites were rerun (`solution.md` Sec. 3–6, `data/suite1–4*.json`). Key updated Suite 3A/3C/4a numbers: `ACCE_RunningWidth` and `L3` remain `chi2/dof = 0.000` (`0.0 sigma`); `L0 = 1.02e5`; `L1 = 1.11e4` (`+671.8 sigma` in `A_FB^mu(87.9)`); `L2 = 7.73e3` (`-46.4 sigma` in `M_Z`, `-390.9 sigma` in `Gamma_Z`, `-255.8 sigma` in `A_FB^mu(87.9)`); `L2c = 3.70` (`-10.7 sigma` in `A_FB^mu(87.9)`, `-6.0 sigma` in `Gamma_Z`, `+5.2 sigma` in `sin^2 theta_eff`); `ACCE_O1 = 242`; `ACCE_Full_grid16_vs_24 = 0.253` (`1.61 sigma`); `O3` vs `O2` = `0.1092` (`+2.325 sigma` in `Gamma_Z`); `C_ll` (5 TeV) `chi2_SM = 1691.84 -> chi2_PO = 1014.15` (`31.85 sigma`); `C_b^Z` (5 TeV) `56.53 -> 0.54`.

2. **Consistent single-codebase regeneration (`README.md`, `result.json`, `solution.md`, `data/*.json`, issue body):**
   We removed the obsolete `draft_result.json`, updated `README.md` to quote only the current regenerated values (removing all stale numbers `347`, `2.62`, `1009.29` and the outdated note), verified zero `NaN`s across `data/*.json` (switching Suite 4d to the same SVD pseudoinverse as Suite 4c), and updated the matching note and numbers in the issue body.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck

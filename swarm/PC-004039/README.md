# PC-004039: Collisional Very Massive Star Growth, Wind-Boost Scaling, Matched-Metallicity Wind-Cap Re-evaluation, and Post-Main-Sequence Collapse Fates in Dense Clusters

## Exact Reproduction

Run inside this directory (~500 s on 1 CPU core; `numpy`, `scipy`, `pandas`, `matplotlib`; optional PDF vector re-extraction uses `pymupdf`):

```bash
OMP_NUM_THREADS=1 python3 -W ignore::DeprecationWarning -u run_all.py && python3 -W ignore::DeprecationWarning make_figures.py
```

*(Optional vector re-extraction from the Rantala et al. 2026 PDF: `python3 extract_bifrost_vectors.py <path/to/2601.07917v2.pdf>`, regenerating the bundled `bifrost_data.json`.)*

## Summary of Model and Results

This submission builds a **2-parameter globally calibrated** two-layer (`m_He, m_env`) collisional-growth, ejecta (`C = 0.3`, BIFROST Eq. 2), multi-law main-sequence (MS) wind, and post-MS core-He-burning Wolf–Rayet (WR) stripping ODE and vectorized Poisson collision-chain Monte Carlo anchored to machine-precision vector extractions (`<= 1 M_sun`) from Rantala et al. (2026, `arXiv:2601.07917v2`, Figs. 3, 4, 5, 9, 10, 11, B1, C1):

- **Physics & calibration (`vms_physics.py`, `collision_model.py`):** Spitzer mass-segregation dynamical gate `f_seg(Sigma_h) = exp[-(t_seg/2.5 Myr)^2]` with `t_seg = 0.09 (Sigma_h / 3.15e6)^(-3/4) Myr`, PARSEC v2.0 He-core fraction `f_He0 = 0.56` (Costa et al. 2025, Tables F.1–F.2), post-MS WR stripping over `tau_He = 0.35 Myr` via Costa et al. (2021, Eqs. 1–3), SEVN/Farmer et al. (2019) remnant thresholds (`32 / 64 / 135 M_sun`), and metal-enriched GR radial instability onset (Nagele et al. 2023, Table 1, clamped at `49,230 M_sun` below `Z = 0.01 Z_sun`). Fitting 2 free supply parameters (`A_seg = 2.888e-3 M_sun/yr`, `alpha_Sigma = 0.877`, fixed `t_dec = 0.50 Myr` from Fig. 10) to 23 detected Fig. 5 points and 6 Fig. 9 `HD9Z1/HD9Z2` constraints gives Fig. 5 in-sample RMSE **`0.121 dex`** (max `0.241 dex`) and leave-one-metallicity-out (LOZO) CV RMSE **`0.126 dex`** (**max `0.246 dex`**).

1. **Collapse-fate phase maps validated against BIFROST non-detections (`solution.md` Secs. 2.2 & 3.3):**
   - On all **45 `IM3` cells** (23 detections + 22 non-detections, Figs. 3–5), the baseline `vink18` + WR model achieves **`42/45` (`93.3%`; `TP = 23/23`, `TN = 19/22`, `FP = 3`, `FN = 0`)**, matching Rantala et al.'s Eq. (9) (`42/45`), reproducing all `18/18` low-density non-detections (`IM3D1`–`IM3D2`) and solar-metallicity `IM3D3Z9` (`Sigma_h = 6.34e4 M_sun/pc^2, Z = Z_sun`: `m_final = M_He,f = 106.8 M_sun -> PISN_disrupt`, `M_rem = 0`).
   - Isolated zero-collision single stars match **`22/22` (`100%`)** of IMBH vs non-IMBH fates in Costa et al. (2025, Tables F.1–F.2; `M_Pre-SN` RMSE `0.201 dex`). Agreement with Rantala et al. Eq. (9) is **`125/135` (`92.6%`)** on `IM1–IM3` and **`214/225` (`95.1%`; `TN = 44/50`)** across `Sigma_h in [1e4, 1e7] M_sun/pc^2, Z in [0.01, 1.0] Z_sun`.
   - Replacing Vink (2018) below `600 M_sun` with published PARSEC Eddington-enhanced MS winds (`Grafener+2011` Eqs. 8–9 + `Vink+2001` Eq. 24 + `Vink+2011` `Gamma_e^4.77` kink; zero extra parameters) cuts single-star `M_Pre-SN` RMSE to **`0.105 dex`** (`22/22` IMBH match), eliminates 2 of the 3 baseline high-`Z` FPs, and reaches **`44/45` (`97.8%`; `TN = 21/22`)** on `IM3`, **`130/135` (`96.3%`)** on `IM1–IM3`, and **`215/225` (`95.6%`; `TN = 47/50`)** vs Eq. (9).
   - Across the **325-cell grid** (`Sigma_h in [1e4, 1e7] M_sun/pc^2`, `Z in [1e-3, 1.0] Z_sun`): uncapped `vink18` and both `gieles18` variants yield **`256 DC_IMBH`, `61 PISN_disrupt`, `8 PPISN_BH`**; `parsec_hybrid` yields **`251 DC_IMBH`, `63 PISN_disrupt`, `7 PPISN_BH`, `4 CC_BH`**; the `1.5e-4 M_sun/yr` LBV cap (uncapped WR) yields **`254 DC_IMBH`, `2 GR_instab_SMS`, `61 PISN_disrupt`, `8 PPISN_BH`** (`3 GR_instab_SMS` if WR winds are also capped); and the illustrative `sabhahit_kink_Z08` proxy yields **`249 DC_IMBH`, `54 PISN_disrupt`, `17 PPISN_BH`, `5 CC_BH`** (`217/225` vs Eq. 9).
   - **Domain limit:** Validated inside the BIFROST domain (`Z >= 0.01 Z_sun`, `Sigma_h <= 3.9e6 M_sun/pc^2`) outside the narrow `0.125–0.25 dex` high-`Z` boundary strip containing the 3 residual baseline FPs (`(6.34e4, 0.316)`, `(6.34e4, 0.562)`, `(1.366e5, 1.0 Z_sun)`); `Z < 0.01 Z_sun`, `Sigma_h > 3.9e6 M_sun/pc^2`, and non-Vink wind laws are extrapolations.

2. **Matched-metallicity re-evaluation of the Vergara et al. (2025) vs Rantala et al. (2026) wind-cap comparison (`solution.md` Sec. 3.2):**
   - Rantala et al. (2026, Sec. 4.2, Fig. 11, Appendix C) **already showed** that imposing a `1.5e-4 M_sun/yr` wind cap at `Z = 0.01 Z_sun` (`HD9Z1`) shifts growth from a plateau and decline to monotonic growth beyond `20,000 M_sun` (`>25,000 M_sun` in direct `N`-body tests).
   - **New contribution:** Vergara et al. (2025, `arXiv:2505.07491v2`, Table 1) simulate **absolute `Z = 0.01`** (`~0.50 Z_sun` for `Z_sun = 0.02`, or `0.714 Z_sun` for `Z_sun = 0.014`), not `0.01 Z_sun`. At matched `Z = 0.50 Z_sun` (`C = 0.3`, `Sigma_h = 3.15e6 M_sun/pc^2`, `M_cl = 2.5e5 M_sun`, `t_life = 4.0 Myr`), removing the `1.5e-4 M_sun/yr` cap lowers `m_final` **`13.3x`** from **`12,862` to `968 M_sun`** (`14.4x` from `13,951 M_sun` if WR winds are also capped; `15.8x` to `813 M_sun` at `0.714 Z_sun`), versus `2.5x` (`13,917 -> 5,468 M_sun`) at mismatched `Z = 0.01 Z_sun`.

3. **Partial decomposition of BIFROST's `M_bullet ~ f_wind^(-0.12 +- 0.01)` scaling (`solution.md` Sec. 3.1):**
   - At `I3D5Z5` (`Sigma_h = 2.943e5 M_sun/pc^2`, `Z = 0.10 Z_sun`), the primary calibrated 2-phase (stellar-collapse) model flattens steady-state `-0.4762` (`A0`) to `-0.3969` (`A3`, uniform boost + ejecta + WR) and to **`-0.2860` (`A4`, ODE)** and **`-0.3075` (`A5`, MC mean)** once the exact `>600 M_sun` Appendix B wind-boost cliff is included (`-0.29 to -0.31` against BIFROST's `-0.116`, leaving a `0.17–0.19` residual).
   - A globally calibrated Spitzer-delayed-onset 2-phase check (`A8`: `t_on(Sigma_h) = t_seg(Sigma_h)`, `t_dec(Sigma_h) ~ t_seg(Sigma_h)`, no ad-hoc Gaussian gate; Fig. 5 LOZO RMSE `0.124 dex`, `42/45` `IM3`) gives **`-0.2846` (ODE)** and **`-0.2919` (MC mean)**, confirming the `-0.29 to -0.31` range for stellar-collapse-only models.
   - Extending the same 2-parameter model with zero extra free parameters to BIFROST's actual isolated simulation duration (`t = 7.5 Myr`) and published wind-free post-collapse TDE accretion (`f_TDE = 0.50`, Rantala et al. 2026 Secs. 2.4 & 3.1; `A9_cal_phase3_BH_7p5Myr`, active only on `DC_IMBH` remnants) passes Fig. 5 (`RMSE 0.106 dex`, LOZO `0.115 dex`), `43/45` `IM3` (`TN = 20/22` across `m0 = 80–150 M_sun`), `117/135` `IM1–IM3`, `211/225` Eq. 9, and `HD9Z1/HD9Z2` (`5,466 / 2,040 M_sun`), and yields **`-0.1586` (ODE)** and **`-0.1752` (MC mean)** (`M_7.5(f=0.125/1/8) = 1,584 / 1,153 / 839 M_sun` MC mean vs BIFROST `1,424 / 1,143 / 881 M_sun`), leaving a `0.04–0.06` residual (steepening back to `-0.200` for `f_TDE = 0.10`).
   - Where `M_bullet >> 600 M_sun` avoids the cliff (`A7`), the calibrated model predicts steep equilibrium slopes of **`-0.480` (`HD9Z1`)** and **`-0.595` (`HD9Z2`)** (`-0.48 to -0.59`).

## File Inventory

- **Documentation & summaries:** `README.md`, `solution.md`, `result.json`
- **Scripts:** `extract_bifrost_vectors.py`, `vms_physics.py`, `collision_model.py`, `run_all.py`, `make_figures.py`
- **Data tables & outputs:** `bifrost_data.json`, `results.json`, `fig5_fit_table.csv`, `lozo_table.csv`, `im3_45cell_validation.csv`, `im13_135cell_validation.csv`, `single_star_parsec_check.csv`, `ode_tol_convergence.csv`, `mc_convergence.csv`, `fwind_ablation.csv`, `mc_fwind_cliff.csv`, `delayed_supply_validation.csv`, `windcap_grid.csv`, `vergara_rantala_reconciliation.csv`, `collapse_fate_grid.csv`, `radius_ejecta_sensitivity.csv`, `threshold_sensitivity.csv`
- **Figures:** `fig1_fwind_anomaly.png`, `fig2_windcap_bifurcation.png`, `fig3_collapse_fates.png`, `fig4_verification_convergence.png`

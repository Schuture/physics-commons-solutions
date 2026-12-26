# PC-012772 Calibrated Data Products

Produced by `submission/PC-012772/src/pbh_3body.cpp`, `src/analyze_kernels.py`, `src/summarize_conv.py`, and `src/merger_rate.py`. All quantities are derived from Newtonian / Friedmann regularized 3-body simulations (`OMP_NUM_THREADS=3`, seed bases documented in `run_sim_grid.sh`).

## Files

- `kernels_suite1.{json,csv}` — **Suite 1 (early cosmological RD triplets, `yt_bin` in `hier_1.5_4.0`, `nonhier_1.0_1.5`, `all_1.0_4.0`)**: 32 `(q, mu3)` grid points spanning `q = m2/m1 in {1, 3, 10, 100}` and `mu3 = m3/(m1+m2) in [1e-3, 100]` (`54,000` triplets total; `q=1, mu3=0.5` is exact equal mass `m1=m2=m3`). JSON includes `j_quantiles`, `er_quantiles`, and per-ejection-channel dicts `channels["0"|"1"|"2"]`. Note: `K_cap100 = 0` at `mu3=100` is a hard truncation diagnostic (`med(E/E_unp) > 100`); Stage-2 uses the empirical `er_quantiles` directly.
- `kernels_suite2.{json,csv}` — **Suite 2 (early-halo pure-Newtonian binary-single scattering)**: 53 `(q, mu3, j0, v_inf)` rows (`60,000` encounters total). Note: `pert_j` and `pert_tau10` exclude unperturbed slow-receding `outcome==1` trajectories unless the orbit actually changed by the threshold (`|Delta j| >= j0` or `tau` shift `>= 10x`, `|E_ratio-1| >= 0.2`, swap, or ionization). Caveat: `f_badE` is `0.002–0.055` on the primary `(q=1, j0=0.01, v=0.1)` curve (`0.000` at `j0=0.1`), but reaches `0.094–0.414` at `j0=0.001` (`rtol=1e-9` periapsis drift at `e=0.9999995`, `steps>=80000: 0`, `dE_err med=0.539` at `mu3=0.1`) and `0.702` at `(q=100, mu3=100, j0=0.01, v=0.1)` (`E0` cancellation: `E_bin=-0.004901, E_out=+0.004950, E0=+4.90e-5`, `steps>=80000: 0`). Both corners are biased/unreliable and excluded from quantitative threshold claims.
- `halo_threshold_suite2.csv` — Suite-2 cross sections normalized to Raidal et al. (2024) Eq. (49) (`ratio_pert_j_to_eq49`, `ratio_tau10_to_eq49`, `t_pert_sim_over_carr2026_tau10`).
- `benchmark_2404.json` — First-principles audit of `arXiv:2404.08416` Eqs. (81), (84), and `E' >= E_min` boundary cap.
- `rates_lognormal.csv` — Stage-2 total `R_E3_cal`, `R_E3_cal_incl_triples`, `R_E3_all_yt1_4`, `R_E3_ambient_floor`, `R_E3_2404_g1`, `R_E3_2404_g1_with_mf`, `R_E2`, and `R_E2_noSL` (`Gpc^-3 yr^-1`) for `m_c = 10 Msun`, `sigma in {0.05, 0.3, 0.6, 1.0, 1.5, 2.0}`, `f_PBH in [1e-4, 1.0]`, `z in [0, 100]`.
- `rates_powerlaw.csv` — Stage-2 double-bounded power-law spectra (`gamma_PL in {-0.5, +0.5}`, `q_max = 1e3`, centered at `m_c = 10 Msun`), Poisson (`dizon_gq=0`) and Dizon (2025) `G(q)=q^(-6/5)` (`dizon_gq=1`).
- `crossover_summary.csv` — Interpolated `f_PBH,crit(sigma, z)` where `R_E3 == R_E2` for `cal`, `amb`, and `2404`.
- `diff_rates_m1_m2.npz` — 2D `28 x 28` differential rate matrices `d^2 R / (d ln m1 d ln m2)` (`Gpc^-3 yr^-1`) at `z=0` for `ln06`, `ln15`, and `plm05` at `f_PBH in {0.01, 0.1, 1.0}`.
- `convergence_suite1.csv`, `convergence_suite2.csv`, `convergence_stage2.csv` — Full numerical and statistical convergence sweeps.
- `selftest.log` — Unit-test output of `./pbh_3body test` (Tests 1–5).

Read-only note for downstream consumers (e.g., PC-009009): `kernels_suite1.{json,csv}` is unchanged from initial production; `kernels_suite2.{json,csv}` was updated to fix the `pert_j`/`pert_tau10` classification of unperturbed `outcome==1` trajectories.

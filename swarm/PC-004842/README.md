# PC-004842: Self-Consistent Core Toroidal Rotation in the 15 MA ITER Baseline Plasma

Reduced-model 4-channel steady-state 1D transport solver (`T_i`, `T_e`, `n_e`, `Omega_phi`) and published-benchmark audits for the 15 MA ITER baseline scenario.

## Headline Numbers (Current Revised Run)

- **Nominal self-consistent case** (`T_nbi = 33 N m`, `Pr = 1.0`, `C_p = 2.0`, `Omega_ped = 2.0 krad/s`, `tau_res = 0`, `gamma_lin = 0.17 c_s/a`, `alpha_E = 1.0`):
  - Central toroidal rotation: `Omega_0 = 9.70 krad/s` (`v_tor,0 = 63.9 km/s`, `Mach_0 = 0.068`), `tau_phi / tau_E = 0.58`, `omega_ExB(rho=0.5) = 0.0207 c_s/a`.
  - Fusion power: `P_fus = 505.9 MW` (**`+4.21%`** vs `485.5 MW` at zero rotation; `P_sep` `+3.02%`).
  - Real-geometry torque conservation at `rho = 0.85`: `30.3955 N m` carried vs `30.3948 N m` enclosed beam torque (`rel = 2.28e-5`).
- **Empirical `(Pr, C_p)` range** (`Pr in [0.75, 2.0]`, `C_p in [0, 5]`, same torque/pedestal/zero residual stress): `Omega_0 = 4.05–24.49 krad/s`, `Delta P_fus = +1.32%` to `+9.42%` (including 50% hybrid-MTM `Pr_eff = 0.52`: `4.05–30.82 krad/s`, `+1.32%` to `+12.72%`).
- **Direct comparison with Chrystal et al. (2020)** (`Nucl. Fusion 60 036003`, OSTI `1593134`; `35 N m`, `Omega_ped = 4 krad/s`):
  - Chrystal et al. (2020) TGYRO/TGLF reports `Omega_0 = 21.62 krad/s` (`SAT0`, `+106.5%` fusion gain, `Q: 4.6 -> 9.5`) and `24.84 krad/s` (`SAT1`, `+29.1%`, `Q: 8.6 -> 11.1`).
  - Our solver with those two inputs (`Pr = 1, C_p = 2`) gives `Omega_0 = 13.92 krad/s` (`Omega(0.5) = 7.73 krad/s`, `omega_ExB(0.5) = 0.0266 c_s/a`) and `P_fus = 512.4 MW` (`+5.56%`; `+8.31%` with Chrystal's cooler `4.2 keV` pedestal BC). Our reduced 1D model does not resolve this discrepancy.
- **1D quench-sensitivity & functional-form bounds** (`QLK -> Luda/Chrystal` at fixed `alpha_E = 1.0`): coupled `Delta P_fus = +5.6%`, `+10.3%`, `+25.5%`, `+71.7%` (fixed-profile `Delta Q_i/Q_i = -13.2%`, `-22.1%`, `-42.8%`, `-70.1%`) for `gamma_lin = 0.28, 0.17, 0.09, 0.045 c_s/a` (`+2.6%`, `+4.5%`, `+9.6%`, `+25.5%` at `alpha_E = 0.5`). Exact 63-mode vector extraction of `arXiv:2511.03336` Fig. 12b shows only `1.3%` of nonlinear `Q_i(0.5)` sits at `ky*rho_s <= 0.152`. Replacing the linear Waltz quench by a parity-symmetric quadratic quench (`Lorentz / cutoff` at `alpha_E = 1.0`) or `2511`-calibrated linear `alpha_E = 0.30` matches `arXiv:2511.03336` Sec. IX's weak ES shift (`-2.9%` to `-3.9%`) and cuts nominal `Delta P_fus` to `+0.45%–1.19%`. Candidate explanations for the reduced-model vs `arXiv:2511.03336` Sec. IX disagreement are presented as untested hypotheses.
- **Convergence:** `297/297` JSON entries converge (every `tol = 1e-10` run to `<= 1e-10`, including the sharpest `(w_q=0.05, w_s=0.30)` smoothing check, cooler-pedestal checks, full radial force-balance `E_r` checks, and nonlinear `Pr(gamma_E)` feedback checks), with max `rho = 0.85` torque error `2.44e-4` (median `2.35e-5`) across all `210` standard `N >= 256` self-consistent runs.

## Reproduction

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 run_experiments.py     # ~5 min on 1 core -> data/rotation_results.json
python3 make_figures.py        # ~3 s -> figures/fig1..fig5*.png
python3 verify_submission.py   # <1 s -> standalone solver, convergence & hygiene audit
```

## Files

- `solution.md` — full write-up, verification tables, Chrystal et al. (2020) comparison, extended quench/spectrum/particle/radial-`E_r`/NBI-bound checks, and references.
- `result.json` — structured claim, verification summary, and open questions.
- `iter_rotation_solver.py` — coupled 1D `(T_i, T_e, n_e, Omega_phi)` solver and analytical/real-geometry verification suite.
- `run_experiments.py` — master scan, convergence, robustness, Chrystal (2020), Fig. 12 spectrum, quadratic-quench, two-scale particle, radial force-balance `E_r`, NBI upper-bound, and nonlinear `Pr(gamma_E)` script.
- `make_figures.py` — generates `figures/fig1_reconciliation.png`, `fig2_pr_cp_and_hollowing.png`, `fig3_profiles_and_convergence.png`, `fig4_chrystal2020_comparison.png`, and `fig5_quench_law_and_particle_checks.png`.
- `verify_submission.py` — fast (<1 s) independent audit of ODE orders, real-geometry torque conservation, `297/297` JSON convergence, cold/hot uniqueness, and deliverable consistency.
- `data/iter_2511_03336.npz` — CHEASE geometry, sources, and baseline profiles from `arXiv:2511.03336`.
- `data/published_benchmarks.json` — vector-extracted profiles/spectra from `arXiv:2511.03336` (incl. Fig. 12), `arXiv:2512.23682`, and Chrystal et al. (2020).
- `data/rotation_results.json` — complete saved outputs for all `297` runs.

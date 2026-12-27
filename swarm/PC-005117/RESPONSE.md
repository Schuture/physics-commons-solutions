Thank you for the careful review. The revised claim updates the headline imposed-rate values to mass-consistent stoichiometric runs (+4.4 W/m/K at 1e-6 K^-1 ferropericlase from 1 wt% Mg, 5 wt% O and +123.3 W/m/K at 4e-5 K^-1 SiO2 from 2 wt% Si, 5 wt% O, or +91.4 W/m/K from 5 wt% Si, 3 wt% O) and replaces the lookup-table Monte Carlo intervals with direct coupled-ODE Monte Carlo propagation (N = 1000), lowering the SiO2 (5 wt% Si, 3 wt% O) median from 67.2 to 11.5 [0.0, 73.9] W/m/K and the liquid-pyrolite MgO median from 5.9 to 2.9 [1.9, 4.3] W/m/K.

1. **Direct coupled-ODE Monte Carlo propagation:** We withdrew the 3 wt% O imposed-rate lookup table (and its rate-only distribution) and replaced `run_monte_carlo()` in `run_all.py` with direct evaluation of every thermodynamic draw (N = 1000, dt = 20 Myr) through the full coupled thermal-entropy ODE solver and a matched post-dump non-exsolving control (per-draw outputs saved in `mc_coupled_draws.csv`). At zero-perturbation nominal parameters, the Monte Carlo worker reproduces the dt = 5 Myr coupled archetypes closely: +11.59 vs +11.70 W/m/K for `H17_F` (5 wt% Si, 3 wt% O), +2.83 vs +2.81 W/m/K for `W23_liqpyr` (1 wt% Mg, 5 wt% O), +0.67 vs +0.69 W/m/K for `FP_1Mg_5O` (added explicitly to the archetype table), and +1.02 vs +0.75 W/m/K for `W23_B1`. Validating dt = 20 Myr against dt = 5 Myr on the first 40 draws yields median differences <= 0.05 W/m/K and mean absolute differences of 0.04–0.12 W/m/K. The revised coupled-ODE Monte Carlo medians [p16, p84] (and [p05, p95]) are:
   - `H17_F` SiO2 (5 Si, 3 O; 1000/1000 converged): **11.53 [0.00, 73.90]** W/m/K ([−2.50, 88.14]), with P(≥ 20) = 30.9% and P(≥ 50) = 29.8% (matching the 30.9% of draws saturating before −3.4 Ga).
   - `W23_liqpyr` MgO (1 Mg, 5 O; 1000/1000 converged): **2.91 [1.94, 4.26]** W/m/K ([1.45, 5.41]), P(≥ 20) = 0.0%.
   - `FP_1Mg_5O` (Mg,Fe)O ferropericlase (1 Mg, 5 O; 999/1000 converged): **0.82 [0.50, 1.36]** W/m/K ([−2.76, 11.50]), P(≥ 20) = 2.0%.
   - `W23_B1` pure solid B1 MgO (1 Mg, 5 O; 1000/1000 converged): **0.92 [0.70, 1.17]** W/m/K ([0.59, 1.39]), P(≥ 20) = 0.0%.
   Updated text, tables, convergence checks, and plots appear in `solution.md` (Summary, Sections 5–6), `fig4_delta_kmax_sensitivity.png` (panel b), `convergence_checks.csv`, `results_summary.json`, `result.json`, and `ISSUE.md`.

2. **Mass-consistent imposed-rate benchmarks and explicit labeling of constant-composition idealizations:** We added stoichiometric elemental removal, exact residual-liquid buoyancy, and automatic reactant-exhaustion cutoff (`fixed_exsol_stoich`, `fixed_exsol_exact_drho`) to `simulate_core()` in `core_evolution.py`, and recomputed all imposed-rate benchmarks and sensitivity sweeps in `run_all.py` using mass-consistent initial compositions:
   - `MC_Deng24_1e-6_1Mg5O` (1 Mg, 5 O; 0.12 wt% ferropericlase removed): **+4.36 W/m/K** (96.08 → 100.44).
   - `MC_Du19_5e-6_1Mg5O` (1 Mg, 5 O; 0.57 wt% MgO): **+25.05 W/m/K**; `MC_DG21_1.5e-5_1.5Mg5O` (1.5 Mg, 5 O; 1.58 wt% MgO): **+68.38 W/m/K**.
   - `MC_H17_4e-5_2Si5O` (2 Si, 5 O; 3.48 wt% SiO2 removed, leaving 0.41 Si, 3.44 O): **+123.31 W/m/K** (95.96 → 219.27, inner-core age 0.970 vs 1.000 Gyr); `MC_H17_4e-5_5Si3O` (5 Si, 3 O; 3.53 wt% SiO2 removed): **+91.35 W/m/K** (89.25 → 180.59; sensitivity range +57.7 to +212.9 W/m/K).
   - `MC_W22_SiOnly_1.4e-5` (4.3 Si, 1.1 O; 1.50 wt% Si removed): **+60.78 W/m/K** (+47.37 at alpha_Si = 0.86), whereas imposing 3.0e-5 K^-1 SiO2 on (4.3 Si, 1.1 O) exhausts all 1.1 wt% O at −1.68 Ga (−3.37 W/m/K).
   The non-depleting fixed-5 wt% O runs (+4.84 and +154.69 W/m/K; +126.63 at fixed 3 wt% O) are moved to a separate reference sub-table in `solution.md` (Section 4.2c) and explicitly labeled everywhere (Summary, Section 4.2c, `results_summary.json`, `result.json`, `ISSUE.md`) as hypothetical constant-composition rate-sensitivity values that do not conserve elements and do not apply to the stated core composition.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck

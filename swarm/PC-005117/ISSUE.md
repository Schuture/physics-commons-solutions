# [PC-5117] Solution: Oxide exsolution and the maximum core thermal conductivity for a 3.4 Gyr geodynamo: conditional 1D model estimates

### Problem

[PC-5117 · Oxide exsolution rate at the top of Earth's core and its contribution to the early geodynamo](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5117)

### Which open part does this address?

Addresses how much exsolution raises the largest core thermal conductivity compatible with an uninterrupted ≥3.4 Gyr geodynamo, giving conditional numerical estimates that depend strongly on composition, saturation onset time and cooling history. It stays open for Earth, because the initial core composition, the Q_CMB history and the solubility laws are not established, and basal-magma-ocean coupling and 3D dynamo effects are not modelled.

### Earlier submissions this builds on

None

### Result

In a 1D core model (Grüneisen parameter 1.5, Q_CMB = 11+2|t| TW with t in Gyr, ohmic dissipation ≥ 0, well-mixed core, present inner-core radius 1221 km), coupled stoichiometric runs, where exsolution onset is governed by the saturation temperature, raise the largest conductivity allowing an uninterrupted ≥3.4 Gyr dynamo by +15.6 W/m/K for initial (Si, O) = (2, 5) wt% with no Mg (undersaturated at 4.5 Ga, reaching SiO2 saturation only at ~3.00 Ga), +11.7 W/m/K for (5, 3) wt% (undersaturated at 4.5 Ga, reaching SiO2 saturation only at ~2.48 Ga), and +86.6 W/m/K for (8.5, 3) wt% (reaching SiO2 saturation before 3.4 Ga at ~3.53 Ga); coupled runs at (1 wt% Mg, 5 wt% O) with no Si give +2.8, +0.8, and +0.7 W/m/K for liquid-pyrolite MgO, solid B1 MgO, and (Mg,Fe)O ferropericlase, respectively. Direct coupled-ODE Monte Carlo propagation of published thermodynamic uncertainties (N = 1000) yields medians [p16, p84] of 11.5 [0.0, 73.9] W/m/K for SiO2 at (5 wt% Si, 3 wt% O) (P ≥ 50 W/m/K = 29.8%, matching the 30.9% of draws saturating before 3.4 Ga), 2.9 [1.9, 4.3] W/m/K for liquid-pyrolite MgO, 0.8 [0.5, 1.4] W/m/K for (Mg,Fe)O ferropericlase, and 0.9 [0.7, 1.2] W/m/K for solid B1 MgO at (1 wt% Mg, 5 wt% O). For comparison, what-if mass-consistent stoichiometric imposed-rate tests forced active from 4.5 Ga (bypassing saturation onset) give +4.4 W/m/K at 1e-6 K^-1 (ferropericlase removed from initial 1 wt% Mg, 5 wt% O; 0.12 wt% oxide) and +123.3 W/m/K at 4e-5 K^-1 (SiO2 removed from 2 wt% Si, 5 wt% O; 3.48 wt% oxide), or +91.4 W/m/K from (5 wt% Si, 3 wt% O; 3.53 wt% oxide)—values not realized for those compositions in the coupled model because (2, 5) and (5, 3) wt% are undersaturated at 4.5 Ga and reach SiO2 saturation only at ~3.00 and ~2.48 Ga (+15.6 and +11.7 W/m/K; capping the same 4e-5 K^-1 rate at those saturation temperatures reproduces +15.4 and +12.3 W/m/K). (Hypothetical constant-composition rate-sensitivity runs that hold 5 wt% O fixed with no Si or Mg and remove no elements give +4.8 and +154.7 W/m/K, but do not apply to the stated core composition because omitting O depletion artificially inflates present-day compositional entropy and inner-core age.)

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Hirose et al. (2017), Nature 543, 99-102, https://doi.org/10.1038/nature21367
- Badro, Siebert & Nimmo (2016), Nature 536, 326-328, https://doi.org/10.1038/nature18594
- Wilson et al. (2022), Geophys. Res. Lett. 49, e2022GL100692, https://doi.org/10.1029/2022GL100692
- Wilson et al. (2023), Phys. Earth Planet. Inter. 343, 107073, https://doi.org/10.1016/j.pepi.2023.107073
- Insixiengmay & Stixrude (2025), Earth Planet. Sci. Lett. 654, 119242, https://arxiv.org/abs/2409.07681v1
- Landeau et al. (2022), Nat. Rev. Earth Environ.
- Deng (2024), Geophys. Res. Lett. 51, e2024GL109793, https://doi.org/10.1029/2024GL109793
- Bonnet Gibet & Tosi (2026), arXiv:2603.25232v3, https://arxiv.org/abs/2603.25232

### Notes

- **Direct coupled-ODE Monte Carlo propagation (N = 1000, `mc_coupled_draws.csv`):** Every thermodynamic draw is evaluated directly through the full coupled ODE solver with a matched post-dump non-exsolving control (validated against dt = 5 Myr on 40 draws with MAD ≤ 0.12 W/m/K). Medians [p16, p84] (and [p05, p95]) are 11.5 [0.0, 73.9] W/m/K ([-2.5, 88.1], P ≥ 50 W/m/K = 29.8%) for SiO2 at (5 wt% Si, 3 wt% O), 2.9 [1.9, 4.3] W/m/K ([1.5, 5.4]) for liquid-pyrolite MgO, 0.8 [0.5, 1.4] W/m/K ([-2.8, 11.5]) for (Mg,Fe)O ferropericlase, and 0.9 [0.7, 1.2] W/m/K ([0.6, 1.4]) for solid B1 MgO at (1 wt% Mg, 5 wt% O).
- **Coupled model vs. what-if imposed-rate tests:** The +123.3 and +91.4 W/m/K numbers are what-if mass-consistent imposed-rate tests forced active from 4.5 Ga; in the coupled model, initial (2, 5) and (5, 3) wt% are undersaturated at 4.5 Ga (T_CMB = 5078 and 5409 K vs. T_sat = 4551 and 4723 K), reach SiO2 saturation only at ~3.00 and ~2.48 Ga, and give +15.6 and +11.7 W/m/K. Non-depleting fixed-5 wt% O runs (+4.8 and +154.7 W/m/K) are hypothetical rate-sensitivity comparisons that do not conserve elements and do not apply to the stated core composition.
- **Transport regime & reproducibility:** If light elements remain trapped in a stagnant diffusive/barodiffusive CMB layer, the 3.4 Gyr cooling-driven yield drops to 0.0021–0.0211 of bulk equilibrium (Δk_max ≤ 2.6 W/m/K). All tables, CSVs, JSON outputs, and figures (`fig1`–`fig4`) are reproduced by running `bash reproduce.sh` (`run_all.py` and `verify_suite.py`; see `README.md` and `solution.md`).

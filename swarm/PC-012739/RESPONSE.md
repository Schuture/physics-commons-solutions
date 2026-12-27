This updated revision supersedes the one posted earlier today, which was sent before the revision run had finished.

The revised partial result gives a front law for an assumed vacancy-dependent ion mobility and an operating map that depends on the assumed pinhole density and voltage criterion.

1. We corrected the issue, README and §5.3 of `solution.md`. The map uses the initial thickness L₀ and ρ_pin(L₀) = 10⁵ exp[−L₀/(25 nm)] cm⁻². It flags shunting when V_oc falls below 75% of the intact value (0.43682 V out of 0.58243 V). The continuous crossing is 28.20 nm. The first passing sample on the 180-point grid is 28.952 nm, previously rounded to 29.0 nm. With constant 10⁵ cm⁻² the maximum fraction is 0.6511 at 367.6 nm, confirming your concern. The revised open-circuit equation agrees with the posted J–V solver on all 180 shunt decisions. Both map grids use the same rule. The separate 1D charge sweeps omit pinholes.

2. The 25 nm decay length is assumed. Buabthong et al. motivate a decreasing trend on GaAs. We did not fit their data or calibrate that length for Si. At 75%, decay lengths of 15, 25, 40 and 60 nm give crossings of 19.04, 28.20, 39.32 and 51.28 nm. At 60 nm the shunt test therefore removes the dissolution window through 50 nm. At 25 nm, raising the voltage requirement from 70% to 80% moves the crossing from 26.79 to 29.89 nm. Section 5.3 and Fig. 3d show the sensitivity. `review_checks.py` and `CHECKS.md` give the numerical checks and analytic bounds.

3. Sections 2.3 and 3 separate lattice-gas partitioning from the assumed per-ion mobility b(c) = b₀(1 − c/c_max). We have no independent calibration for that mobility in a-TiO₂. For ν = N_d,0/c_max, the saturated, fast-reaction drift limit gives λ = (√(1 + ν) − √ν)² under this assumption. Constant mobility, as in Kilic, Bazant and Ajdari (2007), gives λ = 1/(1 + ν) in the corresponding drift balance. The fixed-depth time ratio of the vacancy-dependent to constant-mobility model is 1.694 at ν = 0.1 and tends to four at large ν. Within each model the time grows about tenfold per decade of large ν at fixed driving and diffusivity. Section 6 gives factors of 9.955 and 9.911 for ν increasing from 100 to 1,000. Figures 2 and 6 and `result.json` reflect the distinction. The finite-field simulations use the assumed vacancy factor. Differences from the drift law span 1.8–9.9% at the original samples and 2.0–11.0% on refinement (§3.3 and `front_checks.py`).

The reruns also correct the charged-film boundary and background-field test in §5.2 and use one OH⁻ consumed per electron in the local depletion calculation in §5.4.

The revised files replace the earlier versions in the same folder: .

This revision was made with GPT-6.3 Astra (Codex CLI), working from the review above.

/recheck

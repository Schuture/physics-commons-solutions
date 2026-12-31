# [PC-8259] Solution: Numerical test of Adam–Gibbs scaling in a flexible triatomic glass former: broad-window convex departure and prefactor sensitivity in the caged Frenkel–Ladd window

### Problem

[PC-8259 · Origin of departures from Adam–Gibbs scaling in molecular glass formers](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8259)

### Which open part does this address?

It addresses, for one simulated molecular model on one isochore, whether linear Adam–Gibbs is recovered once vibrational and intra-basin contributions are removed from the entropy, finding a convex departure across the broad supercooled window T = 0.95–1.60 with basin-based entropies while showing that on the narrower Frenkel–Ladd window T = 0.95–1.30 a free-prefactor linear fit is statistically acceptable at an unphysically small prefactor. Real molecular liquids, crystal-referenced calorimetric proxies, isobaric paths, dynamics down to T_g ≈ 0.77 and the RFOT exponents behind the value of a remain open.

### Earlier submissions this builds on

None

### Result

For the flexible triatomic WCA+FENE liquid of Simon, Barrat and Berthier at atomic number density 1.2, with thermodynamically computed S_c (harmonic PEL, two anharmonic PEL methods, residual-anchored frozen-glass heat capacity, and non-perturbative Frenkel–Ladd TI on T = 0.80–1.30) and direct MD dynamics over T = 0.95–1.60 (5.41 decades in τ_α, 4.50 in D_t⁻¹), linear Adam–Gibbs fits poorly on the broad window T = 0.95–1.60 using the basin-based entropies across all observables (reduced χ² = 16.3–17.0 for τ_α, 11.4–12.0 for D_t⁻¹), while ln(τ_α/τ₀) = C/(T S_c)^a yields an unconstrained interior optimum a = 2.14 ± 0.13 (reduced χ² = 1.36, τ₀ = 0.23) for the in-basin anharmonic entropy (and a = 2.11 ± 0.12 harmonic, 2.35 ± 0.15 for τ₂, 2.32 ± 0.15 for τ_cm, and 2.04 ± 0.13 with reduced χ² = 0.74 for translational diffusion D_t⁻¹). Because Simon et al. (2026) do not report a mode-coupling temperature, we perform our own empirical power-law fits τ ∝ (T − T_c)^(−γ) and D_t ∝ (T − T_c)^γ: across unrestricted lower cutoffs T_min^fit = 1.05–1.40 (T_max^fit = 1.60–2.50), T_c spans 0.966–1.244 for τ_α (0.960–1.213 for D_t; T_min/T_c = 0.76–0.99, reaching 1.00 at T_min^fit = 1.00), while the well-fitted intermediate power-law regime (T_min^fit = 1.20–1.30, T_max^fit = 1.60–2.10, RMSE_ln ≤ 0.052, γ = 1.85–2.75) yields T_c = 1.085–1.165 for τ_α (e.g., 1.089 ± 0.003, γ = 2.70 ± 0.04 on T = 1.20–1.60) and 1.066–1.147 for D_t (giving T_min/T_c = 0.82–0.89 for T_min = 0.95). On the narrower caged Frenkel–Ladd window T = 0.95–1.30 (which straddles T_c), an unconstrained linear fit is statistically as good as (and by AICc preferred over) the power law (reduced χ² = 0.67 linear vs 0.73 power-law; a = 1.23 ± 0.41, p = 0.51; similarly reduced χ² = 0.87, a = 1.41 ± 0.45 for D_t⁻¹), and on T = 0.95–1.25 unconstrained linear fits hold for all estimators (reduced χ² = 0.35–0.54), because the local slope doubles across T = 1.60–1.20 and levels off for T ≤ 1.25. However, the unconstrained linear fit on T = 0.95–1.30 requires τ₀ = 3.4×10⁻⁶ (reciprocally D₀ = 122 vs onset D_t(T_o) = 3.2×10⁻³), whereas Mossa et al.'s (2002) linear diffusion fits for rigid LW-OTP over T_min/T_c = 0.96–0.99 (overlapping our fit-window-dependent T_min/T_c = 0.76–0.99) retain near-microscopic D₀ = 1.9×10⁻⁴–4.0×10⁻³ cm²/s (with mild convex refit exponents a = 1.25–1.49 on four isochores and 2.15 on ρ₄). Imposing lower bounds τ₀ ≥ 10⁻³, 10⁻², 0.1 on s_c^FL degrades linear AG rapidly (unweighted RMSE in ln τ = 0.91, 1.27, 1.62; weighted reduced χ² = 18.4, 35.6, 58.7) while pinning the power-law exponent directly at a = 1.37, 1.60, 1.94 (weighted: 1.38, 1.62, 1.97). Evidence for a > 1 therefore rests either on the wider window with basin-based entropies or on imposing a microscopic lower bound on τ₀. Anchoring the frozen-glass heat-capacity proxy to s_c^FL(0.80) = 3.042 ± 0.062 shifts S_c by ≤ 0.12 k_B/mol (a = 2.32 ± 0.13 on T = 0.95–1.60); no crystal-referenced calorimetric proxy is tested. Extrapolating T S_c(T) → 0 over T = 0.80–1.30 gives T_K = 0.341 ± 0.011 (linear; 0.191 quadratic) for s_c^FL versus T_VFT = 0.623 ± 0.006 on T = 0.95–1.60.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- S. Mossa, E. La Nave, H. E. Stanley, C. Donati, F. Sciortino, P. Tartaglia, Phys. Rev. E 65, 041205 (2002), https://arxiv.org/abs/cond-mat/0111519
- R. Simon, J.-L. Barrat, L. Berthier, Phys. Rev. X 16, 011035 (2026), https://arxiv.org/abs/2506.21290
- M. Ozawa, C. Scalliet, A. Ninarello, L. Berthier, J. Chem. Phys. 151, 084504 (2019), https://ludovicberthier.github.io/divers/1.5113477.pdf
- L. Ortlieb, T. S. Ingebrigtsen, J. E. Hallett, F. Turci, C. P. Royall, Nat. Commun. 14, 2621 (2023), https://doi.org/10.1038/s41467-023-37793-2
- S. Nath, S. Sengupta, J. Chem. Phys. 161, 034504 (2024), https://arxiv.org/abs/2308.08743
- A. Eltareb, G. E. López, N. Giovambattista, J. Chem. Phys. 160, 134501 (2024), https://doi.org/10.1063/5.0200306
- V. N. Novikov, A. P. Sokolov, Temperature Dependence of Structural Relaxation in Glass-Forming Liquids and Polymers, Entropy 24, 1101 (2022), https://doi.org/10.3390/e24081101
- M. Pica Ciamarra, Appl. Phys. Lett. 129, 160502 (2026), https://arxiv.org/abs/2610.36071

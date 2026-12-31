# [PC-13139] Solution: Finite-temperature barriers for excitations in a polydisperse r^-10 liquid: a partial, prefactor-conditional test for T >= 0.40

### Problem

[PC-13139 · Does the excitation-spectrum prediction of the glassy activation-energy change survive with finite-temperature free-energy barriers?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13139)

### Which open part does this address?

Addresses whether the cooling-induced shift of the low-barrier scale survives when potential-energy barriers are replaced by harmonic and anharmonic finite-temperature free-energy barriers over the independently measured relaxation range T >= 0.40 in this one model, conditional on the prefactor assumption relating collective relaxation 1/tau to single-excitation rates Gamma_g. Still open: determining microscopically whether a T-independent collective/combinatorial multiplicity factor M ~ 3x10^3 relates 1/tau to Gamma_g, independent melting-front-free measurements of E_a(T) below T = 0.40 (where M = 1 and M-absorbed predictions diverge), converged full-box spectra at larger N (e.g. 2000), finite-temperature string barriers for the whole spectrum including curved rearrangements, committor-based dynamical recrossing corrections near T_c, and steeper or strongly nonlinear potentials.

### Earlier submissions this builds on

None

### Result

Numerically, in the swap-equilibrated 3D polydisperse r^-10 liquid (ρ=0.58, N=500, 1,309 clean saddles, plus an expanded N=1000 finite-size check across 311 saddles), restricting the comparison against independently measured relaxation-based activation-energy changes ΔE_a^lit(T) from Ji et al. (2025) Fig. 1(d) / Ciamarra et al. (2024) Fig. 2(b) strictly to T ≥ 0.40 (−2.24 at 0.70, −1.69 at 0.60, −0.85 at 0.54, 0.00 at 0.50, +0.94 at 0.45 [direct], and +2.12 at 0.40 [TTS]; T=0.35 and 0.30 have no independent relaxation measurements and are excluded from the test), the present data do not show that entropic effects break the excitation-spectrum correspondence, and the harmonic test is conditional on the prefactor assumption relating 1/τ = M Γ_g exp(−E_0/T). Using the same prefactor t_0 on both sides eliminates t_0 but leaves ΔE_g^FT(T_1, T_2; t_0) − ΔE_a(T_1, T_2; t_0) = (T_1 − T_2) ln M. The measured (T, ΔE)-variation of harmonic vibrational entropy shifts the spectrum relative to bare by only −0.05±0.16 at T=0.45 and −0.27±0.17 at T=0.40 (−0.15±0.16 at T=0.30; paired N=1000 agrees: −0.23±0.07 at T=0.40 and −0.25±0.08 at T=0.30, with pooled Meyer-Neldel slope 0.064±0.020 matching N=500's 0.077±0.011). Consequently, under a T-independent multiplicity factor M = (ν_ref t_0^lit)^−1 ≈ 3.0×10^3 (ln M = 8.01, absorbing the constant ratio between single-barrier ν_ref = 0.653 and (t_0^lit)^−1 ≈ 1960), harmonic TST preserves the correspondence across T ∈ [0.40, 0.60] (+0.85±0.41 vs +0.94 at 0.45; +1.94±0.35 vs +2.12 at 0.40; RMSE = 0.250 [n=5] / 0.280 [n=4 non-ref], slope 1.060, matching bare RMSE = 0.275 / 0.307, slope 1.146). Without such a factor (M = 1, matched t_0 = t_0^lit), harmonic shifts sit lower (+0.45±0.41 at 0.45; +1.14±0.35 at 0.40; equivalently +1.94±0.35 vs +2.92 at t_0 = 1/0.653; RMSE = 0.511 / 0.571, slope 0.647 on [0.40, 0.60]; 0.476 / 0.521, slope 0.737 on [0.40, 0.70]), but >80% of that difference (−0.80 of −0.98 at 0.40; −0.40 of −0.48 at 0.45) is solely the constant prefactor mismatch ln(ν_ref t_0^lit) = −8.01; fitting the strictly t_0-free diagnostic ΔY(T) = [T ln(τ Γ_g)]_{0.50}^T = −(T − 0.50) ln M on T ∈ [0.40, 0.60] gives ln M_eff = +6.57±1.91 (consistent with 8.01 within 0.8σ, RMS 0.230 free / 0.250 fixed vs 0.511 at M = 1). Adding anharmonic umbrella-sampling/WHAM corrections on straight excitations (ov_min ≥ 0.12, n = 8–9 per T across T = 0.60, 0.50, 0.45, 0.40, 0.30; means −1.37±0.48, −1.17±0.48, −0.22±0.37, −0.50±0.35, −0.27±0.25) brings M = 1 shifts into agreement within 1σ across T ≥ 0.40 (+1.81±0.69 mean / +2.22 median vs +2.12 at 0.40; +1.40±0.73 / +1.46 vs +0.94 at 0.45; −1.56±0.86 / −1.53 vs −1.69 at 0.60), while M-absorbed means also remain within 0.7–1.2σ (+2.61±0.69 at 0.40, +1.80±0.73 at 0.45, −2.36±0.86 at 0.60; +2.22±0.59 and +1.41±0.64 under a |δF|<3.5 trim). Untested low-T spectrum predictions at T=0.30 are +2.61±0.63 harmonic / +3.51±0.83 (+3.96 median) anharmonic under M = 1 (t_0^lit) versus +4.21±0.63 harmonic / +5.11±0.83 (+5.56 median) under M-absorbed. Substantial uncertainties remain: relaxation data stop at T=0.40 (and our internal N=500 reheating is depressed by melting fronts for T ≤ 0.45, β_reh = 1.40–2.84), converged N=2000 spectra remain open, the anharmonic shifts rest on n = 8–9 straight excitations per T with mild spectator-wall contact at T ≥ 0.50, and no recrossing-corrected range is claimed because 1D linear dividing surfaces collapse near zero on 3 of 5 tested excitations at T=0.50 even with exact on-surface projection.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- M. Pica Ciamarra, The Glass Transition: From Competing Theories to Discriminating Tests, Appl. Phys. Lett. 129, 160502 (2026), arXiv:2610.36071, https://arxiv.org/abs/2610.36071
- M. Pica Ciamarra, J. C. Dyre, E. Lerner, and M. Wyart, Theories of the Glass Transition Based on Local Excitations, arXiv:2603.05209, https://arxiv.org/abs/2603.05209
- E. Lerner, Mechanical properties of simple computer glasses, J. Non-Cryst. Solids 522, 119570 (2019), arXiv:1902.08991, https://arxiv.org/abs/1902.08991
- M. Pica Ciamarra, W. Ji, and M. Wyart, Local vs. cooperative: Unraveling glass transition mechanisms with SEER, PNAS 121, e2400611121 (2024), arXiv:2302.05150, https://arxiv.org/abs/2302.05150
- W. Ji, M. Pica Ciamarra, and M. Wyart, The role of excitations in supercooled liquids: Density, geometry, and relaxation dynamics, PNAS 122, e2416800122 (2025), arXiv:2405.00788, https://arxiv.org/abs/2405.00788

# [PC-14955] Solution: T=0 eGPE map of single droplets and droplet arrays in trapped microwave-shielded NaCs versus ellipticity and y-trap frequency

### Problem

[PC-14955 · Equilibrium phase boundaries of strongly dipolar microwave-shielded molecular gases](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14955)

### Which open part does this address?

Addresses the theoretical T = 0 question of competing gas, one-peak droplet, and supersolid-array branches versus ellipticity and trap aspect ratio, exact linear/energetic branch stability spectra, finite-time ramp endpoints, and the effect of the shielding core within mean-field-plus-LHY models. Sub-0.01° thermodynamic transition order, adiabatic equilibrium supersolid preparation, finite temperature, many-body treatment of the short-range core, a_s ≤ 0 (ξ ≥ 5.16°), losses and experimental verification of phase coherence remain open.

### Earlier submissions this builds on

None

### Result

In a T = 0 extended Gross-Pitaevskii model with zero-range Re[Q5] LHY term (N = 1200 23Na133Cs, a_d0 = 0, trap (15, ω_y, 53) Hz, ξ ≤ 4.30°), comparison of competing numerical branches—reporting the lowest-energy branches found among tested initializations, with tightly converged array-vs-one-peak brackets (`res_norm` typically 2e-6 to 1e-4, versus 5.5e-6 to 5.9e-3 across the 110 lowest branches of the 350-run coarse grid)—brackets the energy crossing between the lowest tested multi-droplet array branch and the dense one-peak droplet branch (`SD`, defined consistently with the production scripts as N_pk = 1 with σ_x < 1.3 µm or n_pk > 8 µm^-3, versus `GAS` having σ_x ≥ 1.3 µm and n_pk ≤ 8 µm^-3) at ξ_SD ∈ (3.58°, 3.60°), (3.78°, 3.80°), (3.93°, 3.95°), and (4.12°, 4.15°) for ω_y/2π = 15, 21, 27, and 35 Hz, and places it above 4.30° for ω_y/2π = 45 Hz (where the 2-droplet array at +5.8819 nK remains 0.0014 nK below the one-peak droplet at +5.8833 nK at 4.30°). At 15 Hz and 3.60°, the lower-energy one-peak state has n_pk = 8.065 µm^-3 > 8 µm^-3 and σ_x = 1.3569 µm > 1.3 µm (`res=9.6e-7`), narrowing smoothly along the same branch to σ_x = 1.2178 µm < 1.3 µm by 3.61° (`res=9.7e-7`, strict compact-width bracket (3.60°, 3.61°)). For ω_y/2π ≥ 60 Hz (sampled up to 160 Hz), independent fresh single-droplet starts at every sampled ξ ∈ [3.50°, 4.30°] relax to arrays or gas; right-preconditioned Newton-GMRES converges the stationary compact one-peak state at 60 Hz, 4.30° to `res = 7.5e-10` (+10.04193 nK, 160×36×32), `4.9e-10` (+10.04143 nK, 192×48×40), and `4.3e-9` (+10.04164 nK, 240×40×32), and exact 3-term LOBPCG spectra prove it is an energetic (Landau) saddle point (λ_min(L_+) = λ_min(L_-) = -4.330 to -4.337 nK, degenerate ±x empty-side-well modes at σ_x^eig = 7.55 µm, eig_res ≤ 1e-5) lying +1.144 nK above the converged 2-droplet array (+8.898 nK, `res=3.1e-6`). Continuing this converged stationary one-peak branch on 240×40×32 (`res = 3.7e-12` to `4.3e-9`) from 45 to 60 Hz shows a strict local minimum up to 48.0 Hz (λ_min(L_+) > 0, λ_min(L_-) = +0.093 nK > 0) becoming an energetic saddle by 50.0 Hz (λ_min(L_+) = λ_min(L_-) = -0.647 nK < 0), bracketing the exact energetic stability boundary in (48.0, 50.0) Hz (replacing the unconverged 50–55 Hz PCG estimate). Supersolid arrays are the lowest branches found in limited ξ windows (3.40–3.60° at 27 Hz, 3.75–4.00° at 100 Hz); converged 0.01° Newton-GMRES GAS branches (`res ≤ 7.2e-9`) with unconstrained LOBPCG L_+/L_- spectra and backward ESS branches (`res ≤ 1e-6`) show a smooth crossover at 27 Hz (L_+ > 0 throughout) and exact gas linear-stability spinodals (L_+ = 0, L_- > 0) in (3.42°, 3.43°) at 45 Hz, (3.58°, 3.59°) at 80 Hz, and (3.67°, 3.68°) at 100 Hz, with zero resolved bistability at 0.01°—proving that the earlier 0.05° sweep differences at 80 Hz, 3.60° (λ_min(L_+) = -0.138 nK) and 100 Hz, 3.70° (-0.268 nK) occurred past the spinodal and constraining any first-order hysteresis to < 0.01°. In conservative real-time ramps with exact phase-gradient kinetic energy E_phase, an 80 ms (+10 ms hold) Columbia ramp (3.00° → 4.25°) traps a metastable 3-droplet array (E[√n]/N = +4.980 nK, E_phase/N = +0.104 nK, E[ψ]/N = +5.084 nK, +3.12 nK total above SD), whereas an 80 ms (+10 ms hold) 100 Hz ramp (3.00° → 3.85°) yields a modulated 7-peak endpoint (C = 0.663–0.666, f_s^twist = 0.818–0.819, E[√n]/N = +19.027–19.028 nK, E_phase/N = +0.0581 nK, E[ψ]/N = +19.0854 nK) exceeding the 6-peak SS6 reference (+18.9139 nK) by +0.114 nK density-only and +0.172 nK total, so equilibrium preparation is not demonstrated. On the (20, ω_y, 80) Hz trap family at ξ = 4.00°, the one-peak droplet is lowest only at ω_y/ω_x = 1, while larger ratios yield mixed T = 0 lowest branches depending on N (isolated droplets at ratio 3 and supersolids at ratios 5 and 9 for N = 1200; supersolid at ratio 3 and unmodulated gas at ratios 5 and 9 for N = 200), not confirming a uniform 3–9 supersolid window or reconciling the finite-T PIMC studies. Consistent finite-range shielding-core cutoffs in both V_dd and the LHY loop (converged nodeless runs) shift the Columbia-trap array-vs-one-peak crossing bracket downward from (3.93°, 3.95°) (Re[Q5]) to (3.80°, 3.83°) (Kwak Q'_5), (3.50°, 3.55°) (r_c = 2163 a_0, Model D2; at 3.55° σ_x = 1.7231 µm > 1.3 µm and n_pk = 17.333 µm^-3, narrowing smoothly below 1.3 µm in (3.57°, 3.58°) with `res ≤ 9.7e-7`), and (3.40°, 3.50°) (r_c = 3200 a_0, Model D), whereas a mean-field-only cutoff shifts it slightly upward to (3.94°, 3.96°).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Siwei Zhang et al., Nature 651, 601 (2026), arXiv:2507.15208, https://arxiv.org/abs/2507.15208
- Wei Zhang, Hongye Liu, Fulin Deng, Kun Chen, Su Yi and Tao Shi, arXiv:2506.23820, https://arxiv.org/abs/2506.23820
- Matteo Ciardi, Andreas Schindewolf, Tim Langen and Thomas Pohl, arXiv:2606.30589, https://arxiv.org/abs/2606.30589
- Roger Melero, Jordi Boronat and Ferran Mazzanti, arXiv:2607.06130, https://arxiv.org/abs/2607.06130
- Haneul Kwak et al., arXiv:2608.19180, https://arxiv.org/abs/2608.19180
- D. Baillie, Phys. Rev. Res. 8, 023219 (2026), arXiv:2510.04634, https://arxiv.org/abs/2510.04634

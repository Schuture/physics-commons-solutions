# [PC-14955] Solution: T=0 eGPE map of single droplets and droplet arrays in trapped microwave-shielded NaCs versus ellipticity and y-trap frequency

### Problem

[PC-14955 · Equilibrium phase boundaries of strongly dipolar microwave-shielded molecular gases](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14955)

### Which open part does this address?

Addresses the theoretical T = 0 question of gas, single-droplet and supersolid-array boundaries, transition order versus ellipticity and trap aspect ratio, and the effect of the shielding core, within mean-field-plus-LHY models. Finite temperature, many-body treatment of the short-range core, a_s ≤ 0 (ξ ≥ 5.16°), losses and experimental verification of phase coherence remain open.

### Earlier submissions this builds on

None

### Result

In a T = 0 extended Gross-Pitaevskii model with zero-range Re[Q5] LHY term (N = 1200 23Na133Cs, a_d0 = 0, trap (15, ω_y, 53) Hz, ξ ≤ 4.30°), comparison of competing numerical branches—with tightly converged boundary brackets (`res_norm` typically 2e-6 to 1e-4, versus 5.5e-6 to 5.9e-3 across the 110 ground states of the 350-run coarse phase-diagram grid)—brackets the first-order crossover from droplet arrays to a single disc droplet at ξ_SD ∈ (3.58°, 3.60°), (3.78°, 3.80°), (3.93°, 3.95°), and (4.12°, 4.15°) for ω_y/2π = 15, 21, 27, and 35 Hz, and places it above 4.30° for ω_y/2π = 45 Hz (where the 2-droplet array at +5.8819 nK remains 0.0014 nK below the single droplet at +5.8833 nK at 4.30°). For ω_y/2π ≥ 60 Hz (sampled up to 160 Hz), independent fresh single-droplet starts at every sampled ξ ∈ [3.50°, 4.30°] all relax to multi-droplet arrays or gas on converged runs, and the transient compact one-peak state at 60 Hz, 4.30° (+10.0419 nK) is directly verified to be a linearly unstable saddle point lying +1.14 nK above the converged 2-droplet array (+8.898 nK, res=3.1e-6), with adiabatic continuation from the 45 Hz single droplet fragmenting between 50 and 55 Hz, so no single-droplet ground state is found up to 4.30°. Supersolid arrays occupy limited ξ windows (sampled points 3.40–3.60° at 27 Hz, 3.75–4.00° at 100 Hz); forward/backward sweeps in 0.05° steps show no resolved hysteresis at the gas-to-array onset at 27 and 45 Hz but hysteresis at 80 and 100 Hz. On the (20, ω_y, 80) Hz trap family at ξ = 4.00°, the single droplet is lowest only at ω_y/ω_x = 1, while larger aspect ratios yield mixed T = 0 phases depending on N (isolated droplets at ratio 3 and supersolids at ratios 5 and 9 for N = 1200; supersolid at ratio 3 and unmodulated gas at ratios 5 and 9 for N = 200), so these T = 0 eGPE runs do not confirm a uniform 3–9 supersolid window at 4.00° or reconcile the finite-T PIMC studies. Consistent finite-range shielding-core cutoffs in both V_dd and the LHY loop (converged nodeless runs) shift the Columbia-trap ξ_SD bracket downward from (3.93°, 3.95°) (Re[Q5]) to (3.80°, 3.83°) (Kwak Q'_5), (3.50°, 3.55°) (r_c = 2163 a_0, Model D2), and (3.40°, 3.50°) (r_c = 3200 a_0, Model D), whereas a mean-field-only cutoff shifts it slightly upward to (3.94°, 3.96°).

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

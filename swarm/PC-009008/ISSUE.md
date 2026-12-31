# [PC-9008] Solution: Parametric GW tests of horizon-reentry vs scalar-lump PBH templates under simplified symmetric accretion and 2g mergers

### Problem

[PC-9008 · Population signatures that distinguish primordial black-hole formation mechanisms](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9008)

### Which open part does this address?

Addresses, for parametric templates only, whether spin, mass (event number distribution) and clustering-related redshift differences remain detectable after symmetric accretion (under a simplified phenomenological rate law), second-generation mergers with remnant mass growth, and GW measurement noise. First-principles predictions for a scalar-lump scenario in the 1-100 M_sun band, full cosmological Bondi-Hoyle-Lyttleton accretion modeling (e.g. De Luca et al. with halo dressing and radiative feedback), realistic SNR selection functions, full unequal-mass inference, astrophysical black-hole foregrounds and microlensing tests remain open.

### Earlier submissions this builds on

None

### Result

For assumed equal-mass population templates on 1-100 M_sun with no detector selection effects, applying thin-disk accretion via our own simplified rate law mdot = 0.016 lambda (M/M_sun) ((1+z)/20)^(-1) capped at 10 for z >= z_cut with baseline lambda = 1 (d ln M/dt = mdot / tau_Salp, tau_Salp = 4.5e8 yr) — rather than De Luca et al.'s cosmological Bondi-Hoyle-Lyttleton rate model, sharing only the Bardeen thin-disk spin-up ODE for mdot >= 1 as in arXiv:2003.02778 — and 2g dynamical core mergers (with HBR16 spins from each model's own spinning 1g parents and BMR12 radiated-energy remnant mass growth) symmetrically to both models, using the Kasuya et al. scalar-lump event number distribution dn_B/dln M ~ f_B(M)/M (geometric mean 4.00 M_sun vs 14.98 M_sun for Model A), yields the following N_det^90 requirements (ln Bayes factor > ln 10 with 90% probability, LVK-O4 / ET-CE): (1) Under matched birth masses (pure spin isolation) at baseline lambda = 1, symmetric accretion monotonically degrades spin-only discrimination across the entire grid — rising from 9.1/1.6 (no accretion) to 17.2/4.4 (z_cut = 10) and 34.3/9.0 (z_cut = 7) at f_core = f_cool = 0, and from 185.3/18.6 to 640.2/142.9 and 1506/349.6 at f_core = 0, f_cool = 0.9, with infinite requirement along f_cool = 1. With distinct 14.98 vs 4.00 M_sun birth masses at lambda = 1, Model A's larger fraction above the spin-up threshold creates a mass-mediated accretion spin offset (43.2/9.3 at f_core = f_cool = 0; 153.4/96.1 at f_core = 0, f_cool = 0.9; 71.6/27.3 at f_cool = 1 for z_cut = 7). However, these quoted accretion effects depend strongly on our simplified rate law and prefactor lambda: in lower-rate runs at lambda = 0.5 (z_cut = 10) and lambda = 0.3 (z_cut = 7), the matched-mass LVK/ET value at f_core = f_cool = 0 drops back to 9.4/1.9 and 9.1/1.8 (against 9.1/1.6 without accretion and the baseline lambda = 1 values 17.2/4.4 and 34.3/9.0), and at (0, 0.9) to 209.5/36.1 and 188.4/27.2. (2) Compared to the no-merger case (f_core = 0), symmetric 2g mergers monotonically degrade spin-only discrimination across all f_cool < 1 while confining exact spin-only degeneracy to f_cool = 1: without accretion, raising f_core from 0 to 0.5 increases spin-only N_det^90 from 9.1/1.6 to 78.3/24.3 at f_cool = 0 (78.8/24.3 matched-mass), from 20.8/3.2 to 231.0/58.3 at f_cool = 0.5 (244.0/60.2 matched-mass), and from 185.3/18.6 to 3073/840.4 at f_cool = 0.9 (4929/1138 matched-mass), rising further under baseline lambda = 1 accretion at f_cool = 0.5 from 59.1/12.5 to 391.4/86.6 (z_cut = 10) and from 156.8/29.1 to 913.2/138.9 (z_cut = 7) [matched-mass: 43.5/10.6 to 283.9/75.4 and 89.0/21.3 to 443.4/110.0]. Only asymmetric 2g fractions (f_core,A > f_core,B) produce an interior spin-only degeneracy ridge along 1 - f_core,A ~ (1 - f_core,B) f_cool, which 2g remnant mass growth breaks in joint (m, chi_eff) inference. (3) Using dn_B/dln M ~ f_B(M)/M gives f_core = 0 mass-only requirements of 4.78/4.49 (none), 4.86/4.59 (z_cut = 10, lambda = 1) and 5.07/4.81 (z_cut = 7, lambda = 1), rising modestly with 2g mass growth to 5.49/5.23, 5.53/5.29 and 5.70/5.46 at f_core = 0.5 (joint mass+spin spans 3.15-5.43 / 1.26-4.81 across the grid, though mass-only separation rises to 7.72/7.06 under abundance-peak alignment and 19.3/17.6 to 43.2/39.6 for M_lo = 5 M_sun). (4) Clustered redshift scaling t^(-45/14) vs Poisson t^(-34/37) gives a minimum N_det^90 of 43.0 at z_sup = z_max = 2, diluted to 426.4 at z_max = 30.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Flores & Kusenko, arXiv:2106.03237, https://arxiv.org/abs/2106.03237
- De Luca et al., arXiv:2003.02778, https://arxiv.org/abs/2003.02778
- Lousto & Zlochower, arXiv:1108.2009, https://arxiv.org/abs/1108.2009
- Barausse, Morozova & Rezzolla, arXiv:1206.3803, https://arxiv.org/abs/1206.3803
- Hofmann, Barausse & Rezzolla, arXiv:1605.01938, https://arxiv.org/abs/1605.01938
- Barcelo-Sastre & Garcia-Bellido, arXiv:2609.01331, https://arxiv.org/abs/2609.01331
- Kasuya et al., arXiv:2511.17075, https://arxiv.org/abs/2511.17075
- Stasenko, arXiv:2506.11290, https://arxiv.org/abs/2506.11290

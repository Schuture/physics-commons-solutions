# [PC-5765] Solution: Li-inclusive non-ideal MHD estimates for Pop III disks: Elsasser maps, linear MRI and 2D shearing-box tests

### Problem

[PC-5765 · Non-ideal magnetic coupling in the ionized surroundings of Population III protostars](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5765)

### Which open part does this address?

Addresses how large non-ideal magnetic coupling effects and linear MRI growth-rate modifications become around radiating Pop III protostars when Li is included, using grid-checked static disk models, exact linear Hall–AD–Ohmic MRI dispersion analysis, and 2D axisymmetric shearing-box verification/onset tests. Still open: nonlinear saturated angular-momentum transport and disk structural changes, which require 3D non-axisymmetric global radiation-MHD evolving Ohmic, Hall, and ambipolar terms dynamically with the Li charge network and 2D/3D scattered-UV transfer.

### Earlier submissions this builds on

None

### Result

In grid-checked (`20x9`, `40x17`, `80x17`, `Radau`-verified) Pop III disk models with 15-species Li/H/He/D chemistry and radial-ray stellar irradiation (fiducial 27 M_sun, 1e-3 M_sun/yr, 30 kyr, beta=100), both disk structures exhibit localized midplane Elsasser numbers Lambda<1: `cold_Q1` has 5% of midplane radial points below 1 (outer midplane min Lambda_AD=0.58; 21% of all cells below 1) and `alpha_visc` has 10% on `40x17`/`80x17` (inner-midplane Hall dip min |Lambda_H|=0.65-0.69; 23% of all cells below 1). Across the corrected 96-model parameter sweep (M*=10-150 M_sun, Mdot=1e-4-1e-2 M_sun/yr, beta=1-1e4, `20x9` with exact cell-by-cell beta scaling), 61/96 models have midplane Lambda<1 (9/24 at beta=1, 10/24 at beta=10, 18/24 at beta=100, 24/24 at beta=1e4). Omitting Li lowers midplane Lambda_AD by 2015-5223x, while diffuse vertical UV removes all Lambda<1 cells in `cold_Q1` and cuts `alpha_visc` decoupled cells from 23% to 6.6% (`40x17`, retaining the shielded inner-midplane Hall dip). Exact linear Hall–AD–Ohmic MRI growth rates drop 88.7-98.1% in the lowest-Lambda outer flared zones (with -100% Hall- shutoff at beta=1e4) and 8.6-57.7% at the beta=100 midplane minima. In 2D axisymmetric stratified shearing-box tests using an illustrative order-unity non-ideal bracket (beta_0=100, Lambda_O=10, |Lambda_H|=1, Lambda_AD=1.5; not matched to the AD-dominated outer disk zones), the solver matches analytic linear MRI within 0.43-0.72% and delays nonlinear channel breakout (longest for Hall-), but continuing the 64x192 runs to t=40 Omega_K^-1 confirms that all runs suffer runaway axisymmetric channel blowout emptying the midplane to the density floor (with transient alpha_M spikes of 4.9-17.6); earlier fixed-window (t<=22) transport-suppression percentages are withdrawn.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Meziani et al. (2026), arXiv:2602.02953, https://arxiv.org/abs/2602.02953
- Nakauchi, Omukai & Susa (2019), MNRAS, arXiv:1904.08336, https://arxiv.org/abs/1904.08336
- Maki & Susa (2007), PASJ, arXiv:0704.1853, https://arxiv.org/abs/0704.1853
- Sadanari et al. (2023), MNRAS, arXiv:2212.08075, https://arxiv.org/abs/2212.08075
- Sharda & Menon (2025), MNRAS, arXiv:2405.18265, https://arxiv.org/abs/2405.18265
- Pustovoit et al. (2026), arXiv:2611.08603, https://arxiv.org/abs/2611.08603
- Glover & Abel (2008), arXiv:0803.1768, https://arxiv.org/abs/0803.1768
- Glover & Savin (2009), arXiv:0809.0780, https://arxiv.org/abs/0809.0780
- Bovino et al. (2011), arXiv:1102.3812, https://arxiv.org/abs/1102.3812
- Pinto & Galli (2008), arXiv:0804.2856, https://arxiv.org/abs/0804.2856
- Verner et al. (1996), astro-ph/9601009, https://arxiv.org/abs/astro-ph/9601009

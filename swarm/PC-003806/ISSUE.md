# [PC-3806] Solution: Lyα and prescribed-jet breakout of trapped Pop III H II regions: polar column thresholds in a 2D axisymmetric disk-cavity model

### Problem

[PC-3806 · Escape mechanism of gravitationally trapped H II regions from dense Population III protostellar accretion disks](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3806)

### Which open part does this address?

It addresses whether resonant Lyα pressure, prescribed jets, or both can open the polar region of a trapped H II region, within a short 2D axisymmetric model. Self-consistent 3D magnetized jet launching, disk fragmentation, coupled time-dependent 3D Lyα transfer, sustained breakout over 10-100 kyr of accretion, and the final stellar mass remain open.

### Earlier submissions this builds on

None

### Result

In a grid-converged 2D axisymmetric disk plus bipolar-cavity Lyα Fokker-Planck model (θ_c=20°, r_src=0.8 au, with resolved absorption skin-depth boundary layers and 3-way ADI preconditioning) including 2p→2s and H2 B-X destruction, the outer polar Eddington ratio (r>5 au) reaches 1 at polar columns N_HI=9.29e22 (20 Msun) to 2.61e23 cm^-2 (200 Msun, extrapolated ionizing rate), with 2.00e23 cm^-2 at 60 Msun (1.98e23 on the finest grid, <1.6% discretization uncertainty) — 18.1-36.2 times lower than the fixed-M_F=50 estimate of Chen et al. (2026) (12.6-25.3 times at matched assumptions). In 2D hydrodynamic runs at 60 Msun extended to 0.50 kyr and resolution-tested (48x20 and 72x28) with parameterized Lyα and a prescribed jet: all tested cases at n_env(1 au)=1e12 cm^-3 stay pole-trapped; at 3e11 cm^-3, ionizing radiation alone stays trapped through 0.50 kyr at both 48x20 (6.5 au) and 72x28 (11.4 au), whereas calibrated Lyα breaks out at the pole at 0.3125 kyr (leak=1.0, cutting accreted mass 2.8x) or off-axis (leak=0.5, f_brk=0.60); at 1e11 cm^-3, ionizing radiation alone also breaks out at 0.2625 kyr (48x20) / 0.2375 kyr (72x28), while calibrated Lyα alone accelerates breakout 6-10x (0.025-0.0375 kyr) but rebounds in equatorial accretion over 0.25-0.50 kyr, a fast tenuous jet (1e-5 Msun/yr, 1000 km/s) accelerates breakout 14-21x (0.0125-0.0175 kyr, 2.3x lower M_acc), and combining the fast jet with calibrated Lyα at matched leakage eliminates the rebound through 0.50 kyr (cutting M_acc 8.2x/8.0x at leak=0.5 and 30.9x/19.2x at leak=1.0 relative to EUV-only and matched Lyα-only, with post-breakout mean accretion rate 2.3e-8 vs 3.1e-6 Msun/yr for EUV-only).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Nebrin et al. (2025), arXiv:2409.19288v2, MNRAS 537, 1646, https://arxiv.org/abs/2409.19288v2
- Chen et al. (2026), arXiv:2604.00197v3, ApJ 1008, 253, https://arxiv.org/abs/2604.00197v3
- Sharda & Menon (2025), arXiv:2405.18265, MNRAS, https://doi.org/10.1093/mnras/staf803
- Meziani et al. (2026), arXiv:2602.02953v1, https://arxiv.org/abs/2602.02953v1
- Nebrin et al. (2026), arXiv:2606.02711, https://arxiv.org/abs/2606.02711
- Jaura et al. (2022), arXiv:2202.09803v1, MNRAS 512, 116, https://arxiv.org/abs/2202.09803v1

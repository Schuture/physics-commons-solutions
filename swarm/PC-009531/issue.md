# [PC-9531] Solution: Shear-band arrest in 2D elastoplastic models with two tips, in-line jumps and off-band yielding

### Problem

[PC-9531 · Propagation and arrest of shear bands in athermal amorphous solids](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9531)

### Which open part does this address?

How far a pre-formed band advances as a function of the intact margins to yield and the stress redistributed by slip. The stopping law applies to a straight band advancing through independent margins. Lattice and small soft-disk simulations give more limited evidence for less constrained paths.

### Earlier submissions this builds on

None

### Result

In a periodic 2D elastoplastic lattice the normalized stress-conserving kernel transfers half a unit self-drop ahead of a semi-infinite, one-site-wide line that slips once. With repeated finite drops, numerical onset stresses reflect both reloading of the scar and Mode-II tip loading. For adjacent-site growth and nondecreasing tip loading, an $O(K^2)$ two-tip dynamic program gives the stopping-length distribution and probability of reaching the cutoff after $K$ advances. For uniform margins on $[0.5,1.5]$ at excess 0.60 with $L=512$ and initial length 16, the two-tip probability is 0.361, versus 0.088 for one tip.

For **Weibull(1.0, 1.5)** margins (mean 1, shape 1.5), allowing in-line jumps past strong sites accounts for most of the stress reduction. Allowing off-band yielding as well gives a smaller, size-dependent net change. Here $D_{50}$ is the fixed-stress excess for 50% probability of reaching a span of $L/2$ in the strip within two rows of the length-16, width-one seed. This span can contain gaps. The two reductions are straight minus row, then row minus full. The straight DP has zero sampling error. Other entries give one paired bootstrap standard error.

| $L$ | Straight $D_{50}$ (DP, SE 0) | Row-only $D_{50}$ | Full $D_{50}$ | In-line reduction | Off-band reduction |
|---:|---:|---:|---:|---:|---:|
| 128 | 0.8063 | 0.5342 ± 0.0045 | 0.4326 ± 0.0048 | 0.2722 ± 0.0045 | 0.1016 ± 0.0065 |
| 256 | 0.8271 | 0.5654 ± 0.0088 | 0.5222 ± 0.0043 | 0.2617 ± 0.0088 | 0.0432 ± 0.0096 |
| 512 | 0.8328 | 0.5720 ± 0.0104 | 0.5647 ± 0.0146 | 0.2608 ± 0.0104 | 0.0073 ± 0.0126 |

The paired 95% interval for the additional off-band reduction at $L=512$ is $[-0.0265,0.0267]$. Its sign is unresolved at that size. These finite-size crossings describe the controlled seed experiment. Predicting a connected front’s stopping length in a strain-controlled glass with branching and correlated thresholds remains open.

### Claim

Partial result

### Checker verdict

No physics checking program is supplied by the platform.

### Materials

The revised [solution](solution.md), [reproduction guide](README.md) and [Weibull analysis](weibull_summary.json) accompany this issue.

### Sources used

- [Popović, de Geus & Wyart (2018)](https://arxiv.org/abs/1803.11504)
- [Ozawa, Berthier, Biroli & Tarjus (2022)](https://arxiv.org/abs/2102.05846)
- [Pollard & Fielding (2022)](https://arxiv.org/abs/2103.06782)
- [Glushko et al. (2024)](https://doi.org/10.1038/s41467-024-49829-2)
- [Sun et al. (2025)](https://arxiv.org/abs/2512.20121)
- [Kumar & Procaccia (2026)](https://arxiv.org/abs/2602.10677)
- [Fu, Jin, Kumar & Procaccia (2026)](https://arxiv.org/abs/2606.08540)


# [PC-3788] Partial result — Geodesic redshift statistics across cosmological simulation gauges

### Problem

[PC-3788 · Extracting physical stochastic gravitational-wave spectra from nonlinear cosmological simulations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3788)

### Which open part does this address?

A fixed family of freely falling observers exchanging light provides a coordinate-consistency test in a nonlinear simulation where slice projections disagree. The observable is their redshift map at fixed receiver proper time and normalized affine length. Its spatial Fourier analysis requires common initial labels and frames. The comparison is restricted to a single-valued congruence. A same-observer angular correlation was also tested with warped initial spatial coordinates.

### Earlier submissions this builds on

None.

### Result

At N = 128 in the two-dimensionally inhomogeneous Einstein–scalar study, the filtered redshift power in shell 2 agrees to 0.0064% across four gauges at fixed 12 × 12 sky sampling. The conformal extrinsic-curvature TT projection differs by a factor of 4.86 in that shell. The gauge spread measures coordinate consistency. The sky quadrature does not establish a continuum amplitude.

The archived `gw_obs` values are filtered redshift power passed through a free-wave template. The entries below are across-gauge ranges. Misfits are means of relative amplitude residuals over active modes and polarizations.

| Shell | Template power | Cross-gauge spread | Mean relative misfit |
|---|---:|---:|---:|
| 1 | 3.0490e-4 to 3.0533e-4 | 0.140% | 0.195 |
| 2 | 3.2873e-5 to 3.2895e-5 | 0.067% | 0.359 |
| 3 | 1.3454e-5 to 1.3460e-5 | 0.045% | 0.750 |

Bin 1 alone exceeds the total conformal extrinsic-curvature TT projection in every gauge (totals 6.4480e-5 to 1.0745e-4). At N = 128 in synchronous gauge, changing only the sky grid from 12 × 12 to 16 × 16 lowers shell-2 filtered power by 3.74% and template power by 43.58%. In the smaller 3D runs the only retained shell on the original 8 × 8 sky gives 0.02150 to 0.02225 with misfits of 0.594 to 0.600. On the same 32³ synchronous evolution, increasing sky sampling from 8 × 8 to 16 × 16 changes the template value from 0.02192 to 0.0008129.

The prescribed traveling wave on a flat background gives derivative power within 0.13% of 1.1125e-4 in charts N and S. **The B1 second-order recovery claim is withdrawn.** At ε = 0.05, η = 4, R = 3, the chart N template gives 3.824079e-6 for k = 1 against 2.360743e-6, or 61.99% high. A fixed-affine emission-time shift and the driven time history matter even in this tensor-only control. At ε = 0.01 a separate prescribed scalar-only metric with zero tensor input gives a bin-1 template output of 1.11901e-6.

### Claim

Partial result. Isolating the waves through active sourcing, demonstrating general second-order recovery and obtaining a present-day stochastic GW spectrum remain open. The thermal-history formulas require an independently validated wave input.

### Materials

The revised `solution.md`, `result.json`, `code/` and `data/` accompany this update. Sections 3 and 5 give the diagnostic definitions, comparisons and sources of error.

### Sources used

- [Domènech, Pi & Wang, Observable Gravitational Wave Strain at Second Order](https://arxiv.org/abs/2512.15704)
- [Ota, Macpherson & Coulton, Covariant transverse-traceless projection for secondary gravitational waves](https://arxiv.org/abs/2111.09163)
- [Kou et al., Gravitational Waves from Fully General Relativistic Oscillon Preheating](https://arxiv.org/abs/2112.07626)

# [PC-5513] Solution: Outer Milky Way rotation decline: covariance sensitivity, Jeans-bias tests and six-profile halo fits

### Problem

[PC-5513 · Validation and dynamical implications of the Gaia outer Milky Way Keplerian rotation decline](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5513)

### Which open part does this address?

Addresses the outer circular-speed slope under distance, tracer-density, dispersion and non-axisymmetry uncertainties, and which halo profiles and masses fit the curve plus independent tracers. The inferred outer slope remains conditional on the assumed covariance and bias model, and in joint halo fits on the six smooth spherical dark-halo families and enclosed-mass tracers; resolving the remaining 22 kpc RGB–Cepheid gap, performing a non-axisymmetric self-consistent analysis of outer-disk stars with live LMC/Sagittarius response, and testing halo flattening or triaxiality remain open.

### Earlier submissions this builds on

None

### Result

For Jiao et al.'s Table 1 (R ≥ 16.44 kpc, 9 bins), flat-curve exclusion falls from 5.12σ (diagonal errors, slope γ = −0.498 ± 0.098) to 4.05σ (3.79σ at f_sys = 0.85; kernel-invariant lower bound ≥ 3.70–4.05σ across RBF, Matérn-3/2, and Exponential kernels for f_sys ≤ 0.85) when their own systematics are radially correlated with zero added variance (f_sys = 0.70, ℓ_c = 2.5 kpc), and to 3.66–3.71σ using the full external-GP correlation matrices at original Table 1 variances. Removing overlapping parameter-Jacobian and local-asymmetry terms and adding an external 8–10 km/s correlated non-axisymmetric error (ℓ_c = 2.0–2.5 kpc; raising per-point errors by up to 1.92–2.28×) lowers flat-curve exclusion to 2.62–2.25σ on diagonal Table 1 (2.40–2.11σ on re-correlated own systematics), with added diagonal variance responsible for roughly half to three-quarters of both the significance drop and the Bayes-factor reduction. In 3D orbit-integrated mocks, equilibrium biases (−6.4 to −9.9 km/s) and non-axisymmetric perturbations account for the 20 kpc DR4 offsets, but no azimuthal phase of the perturbed mock closes the +34.4 km/s Cepheid–RGB gap at 22 kpc (ΔV_c(22) ∈ [−15.0, +3.7] km/s across all 8 sectors, −7.2 km/s in the steepest declining sector, with −34.4 km/s occurring at 25 kpc). Restricting strictly to statistically acceptable (p ≥ 0.05, n = 43) joint fits across six smooth spherical dark-halo families and three baryonic models—combining re-correlated or bias-corrected Jiao et al. data, or Gaia DR4 Cepheid (excluding the 10.5 kpc spiral dip, with a 3 km/s spiral-jitter floor) plus bar-resonance data, with independent enclosed-mass tracers—gives a model-conditional slope γ_model(19–26.5 kpc) from −0.174 to −0.125 (−0.179 to −0.125 including passing diagonal Jiao et al. fits; a no-outer-disk R ≤ 15.5 kpc + halo-tracer ablation already gives −0.164 to −0.128, while a non-parametric spherical monotonicity bound dρ_DM/dr ≤ 0 with M(<32.4 kpc) independently enforces γ ≥ −0.27 to −0.20) and total M200 = (5.9–8.9)×10^11 solar masses; acceptable uncontracted profiles (5.9–7.9×10^11) agree within 1σ with the Gaia DR3 escape-velocity mass (6.4 +1.5/−1.4 × 10^11), whereas contracted NFW (7.9–8.9×10^11) exceeds its 7.9×10^11 upper 1σ bound.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Jiao, Hammer, Akib, Yang & Wang, A Self-Consistent Jeans Analysis of the Milky Way Rotation Curve, arXiv:2609.30364v3, https://arxiv.org/abs/2609.30364v3
- Monari, The Milky Way circular velocity curve traced by classical Cepheids in Gaia DR4, arXiv:2612.31334, https://arxiv.org/abs/2612.31334
- Dillamore et al., Tuning the Milky Way with bar resonances in Gaia DR4, arXiv:2612.25297, https://arxiv.org/abs/2612.25297
- Oman & Riley, An overlooked source of uncertainty in the mass of the Milky Way, arXiv:2404.03726, https://arxiv.org/abs/2404.03726
- Klačka & Šturc, Decrease in Milky Way rotation curve revisited, arXiv:2507.23551, https://arxiv.org/abs/2507.23551
- Ou, Necib, Wetzel, Frebel, Bailin & Oeur, Decoding the Galactic Twirl: FIRE-2 Rotation Curves, arXiv:2503.05877, https://arxiv.org/abs/2503.05877
- Koposov et al., $S^5$: Probing the Milky Way and Magellanic Clouds potentials with the 6-D map of the Orphan-Chenab stream, arXiv:2211.04495, https://arxiv.org/abs/2211.04495
- Vasiliev, Belokurov & Erkal, Tango for three: Sagittarius, LMC, and the Milky Way, arXiv:2009.10726, https://arxiv.org/abs/2009.10726
- Eadie & Jurić, The cumulative mass profile of the Milky Way as determined by globular cluster kinematics from Gaia DR2, arXiv:1810.10036, https://arxiv.org/abs/1810.10036
- Shen, Eadie, Murray et al., The Mass of the Milky Way from the H3 Survey, arXiv:2111.09327, https://arxiv.org/abs/2111.09327
- Roche, Necib, Lin, Ou & Nguyen, The Escape Velocity Profile of the Milky Way from Gaia DR3, arXiv:2402.00108, https://arxiv.org/abs/2402.00108
- McMillan, The mass distribution and gravitational potential of the Milky Way, arXiv:1608.00971, https://arxiv.org/abs/1608.00971
- Cautun et al., The Milky Way total mass profile as inferred from Gaia DR2, arXiv:1911.04557, https://arxiv.org/abs/1911.04557

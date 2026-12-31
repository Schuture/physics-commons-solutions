# [PC-5617] Solution: Model study of diamond persistence under terapascal ramps and shock-inferred BC8 boundaries in carbon

### Problem

[PC-5617 · Reconciling terapascal ramp-compression persistence of diamond with the shock-inferred diamond–BC8–liquid triple point in carbon](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5617)

### Which open part does this address?

It addresses whether a common equilibrium phase diagram with finite transformation rates can account for the diffraction, ramp-smoothness and shock data, answering yes only conditionally within this model (with the 5 TPa ramp claim narrowed strictly to the absence of a resolved phase-transition signature, not a match to Smith et al.'s absolute stress–density locus). It remains open whether diamond actually persists to 5 TPa or converts sluggishly to simple cubic, what the temperatures along the ramps are, how initial sample porosity (3.2491 vs 3.515 g/cm³) and residual uniaxial stress explain the 4–8% density offset against Smith et al.'s 5 TPa data, and whether atomistic simulations support the assumed heterogeneous nucleation and high-pressure mobility or reveal a shear instability.

### Earlier submissions this builds on

None

### Result

In a model combining a Benedict-type five-phase carbon EOS (replacing Benedict et al.'s PURGATORIO liquid electron-thermal model with a calibrated 4-electron Sommerfeld surrogate, plus fitted energy shifts), parameterized nucleation-growth kinetics, zero-porosity full-density scalar plastic heating, synthetic XRD and 1D ramp hydrodynamics, variants with diamond–BC8–liquid triple points at 794–900 GPa and 7200–7872 K are compatible with the shock, 2 TPa XRD, and 5 TPa ramp-smoothness observations only under stated parameter and pathway choices, including BC8 crystallizing along the modeled 2 ns decaying-shock path only with a scalar heterogeneous nucleation factor (f_het = 0.10–0.25; the model has no crystal-orientation variable), while one constructed variant with the 300 K diamond–BC8 boundary shifted to 1.5 TPa (EOS-R) gives X_BC8 < 1e-21 along that modeled shock path. At 2 TPa, diamond persistence (<10% transformed) under the stiffest strength model requires a Taylor–Quinney factor below 0.72–0.80 (CVD/single crystal) or 0.41–0.45 (10 nm nanocrystalline). At 5 TPa, the modeled peak-temperature ceiling of about 3400 K (shifting over 3020–3790 K for dT_0/dP in [0.08, 0.24] K/GPa) is a direct consequence of the assumed VFT diffusivity-arrest law T_0(P) = 2100 K + 0.16 P extrapolated well beyond the roughly 1.2–2.2 TPa MD calibration range rather than an independent test of whether diamond persists, and above that mobility threshold suppressing resolved wave-splitting troughs requires sufficiently sluggish, broad conversion to simple cubic (transition width ΔP_10->90 >= 800 GPa without a sharp amorphization knee). Tested directly against Smith et al.'s (2014) Extended Data Table 1, however, our full-density, zero-porosity EOS-B diamond paths overpredict density by +4.2–5.6% (+1.23–1.66 σ_ρ) at 2920 ± 82 GPa and +8.0% (+1.20–1.21 σ_ρ) at 4929 ± 323 GPa (+9.4–10.0% for hydrostatic SC), reflecting unmodeled 7.6% initial sample porosity (3.2491 vs 3.515 g/cm³) and residual uniaxial stress (cf. arXiv:2110.06889); the 5 TPa claim is therefore narrowed strictly to the absence of a resolved transition signature.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Benedict et al., Phys. Rev. B 89, 224109 (2014), arXiv:1311.4577, https://arxiv.org/abs/1311.4577
- Smith et al., Nature 511, 330 (2014), LLNL-JRNL-651775, https://www.osti.gov/servlets/purl/1169258
- Swift et al. (2021), arXiv:2004.03071, https://arxiv.org/abs/2004.03071
- Lazicki et al., Nature 589, 532 (2021)
- González-Cataldo et al., Phys. Rev. B 104, 134104 (2021), arXiv:2110.06889, https://arxiv.org/abs/2110.06889
- Nguyen-Cong et al., J. Phys. Chem. Lett. 15, 1152 (2024), arXiv:2401.08884, https://arxiv.org/abs/2401.08884
- Martoňák et al., Phys. Rev. B 113, L220101 (2026), arXiv:2509.00423, https://arxiv.org/abs/2509.00423
- Sun et al. (2026), arXiv:2611.06045, https://arxiv.org/abs/2611.06045

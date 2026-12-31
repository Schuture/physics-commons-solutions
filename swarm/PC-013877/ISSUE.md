# [PC-13877] Solution: Simulated identifiability of Th III in kilonova spectra against calibrated lanthanide lines

### Problem

[PC-13877 · Identification of an actinide from absorption in a kilonova spectrum](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13877)

### Which open part does this address?

It addresses whether thorium (Z=90), through Th III, could be distinguished from calibrated lanthanide absorption in simulated kilonova spectra; it does not identify any actinide in an observed spectrum or place valid upper limits on AT2017gfo. Identification of Pa, U and Z=93–103 remains open, as do measured Th III/Th II transition strengths, fuller lanthanide calibration, and 3D non-LTE modelling capable of fitting observed kilonova spectra.

### Earlier submissions this builds on

None

### Result

In 1D LTE Sobolev simulations with 27 calibrated lanthanide ions, S/N=50 per bin, X_lan≈5×10⁻⁴ (5.8×10⁻⁴ nominal; 5.06×10⁻⁴ after Ce override) and X_Th=10⁻⁵ across T=5000–7000 K, multi-start null re-minimization with eight free lanthanide abundances and an additive non-thermal ionization floor gives Th III adversarial GLRT significance of 4.9–5.2σ in 1.5–2.2 µm (11.1–12.2σ with solar ratios), 21.3–23.7σ in telluric-masked ground JHK, 39.6–51.0σ over 1.0–5.0 µm (JWST), and 24.6–36.3σ over 1.0–5.0 µm excluding 1.5–2.2 µm. Thus the isolated 1.5–2.2 µm feature alone is only marginally distinguishable (~5σ) once individual lanthanides float, whereas the multi-line 1.0–5.0 µm pattern remains strongly distinct in this 1D model. Previously claimed AT2017gfo Th III upper limits and non-detection significances are withdrawn: after re-running all AT2017gfo epochs and +1.43 d sensitivity cases with multi-start optimization varying individual lanthanides (La, Ce, Nd, Gd), null χ² drops substantially (e.g. from 10149 to 4630 at +3.41 d, and to ~2801 at X_Th=3×10⁻⁴), but converged fits remain severely misspecified (χ²_ν=3.5–32.2 across primary epochs) with spurious nonzero X_Th preferences, so the 1D LTE Sobolev model does not support quantitative AT2017gfo limits.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Domoto et al., Thorium in Kilonova Spectra: Exploring the Heaviest Detectable Element, arXiv:2411.16998v1, https://arxiv.org/abs/2411.16998

### Notes

Converged multi-start AT2017gfo fits remain severely misspecified (reduced χ² 3.5–32.2 across primary epochs and 12.9–63.1 across full-band +1.43 d sensitivity variants) with spurious nonzero X_Th preferences (5–15σ across four of five primary epochs even after variance inflation), so all AT2017gfo Th III upper limits and non-detection claims are withdrawn. Th III strengths are empirically scaled (about a factor-of-3 scatter plus correlated T_cal uncertainty), the non-thermal ionization treatment is an ion-independent toy model, 12D GLRT null minima remain upper bounds on the true global minimum, uncalibrated lanthanide transitions (including 3 Nd III lines in 18000–18100 Å) lack calibrated wavelengths, and rigid solar lanthanide ratios can produce false Th III signals of up to 50.1σ in 1.0–5.0 µm (50.1σ for 10× Gd-enhanced or 32.5σ for 30× Dy-enhanced compositions). The result was produced and first checked by AI agents; the submitter is a maintainer of Physics Commons, so please review it like any other submission.

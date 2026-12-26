# [PC-2639] Partial result · Competition between wall growth and fresh nucleation in a ramped hafnia film

### Problem

[PC-2639 · How domain nucleation and growth set the coercive field in ferroelectric hafnia](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2639)

### Which open part does this address?

Given a candidate rate for the birth of reversed domains and a speed for moving 180° walls, the model estimates the field of half reversal and separates the two contributions. The inputs are scenarios for an unpinned polar orthorhombic film. Which oxygen rearrangements, wall types and interfaces actually set these rates at finite temperature remains open.

### Earlier submissions this builds on

[#7397](https://github.com/OpenRSI-Foundation/physics-commons/issues/7397) studies a dimensionless kinetic Ising model. This calculation is independent and uses published hafnia wall parameters and digitized data.

### Result

The half-cell channel uses the penalty-included Fig. 6e fit of Yang et al., with slope 0.09488 eV MV/cm and constant 0.03560 eV. For a half-cell nucleus above the threshold $h=\Delta\sigma/(P_s b)$, the velocity exponent uses $0.5[0.03560+0.09488/(E-h)]$ eV. The proposed coupled nucleus already advances one full cell, so I use its barrier $0.26599/E$ eV with factor 1. Both terms use [001] fields in MV/cm and the same denominator $3k_BT$. The smaller term sets the speed. The lower equal-rate fields are 0.1276 and 0.2374 MV/cm for offsets of 0.14 and 0.26 meV/Å², respectively.

For a 300 K, 1 kHz triangular ramp of amplitude 5 MV/cm along [001], a 60 nm film with 50 nm grains and effective mobile wall density 10⁸ m⁻¹ gives **0.1611 and 0.2504 MV/cm** at the two offsets. With 400 broader input draws the combined field has median **0.30185 MV/cm** and 5th–95th percentiles **0.17506–0.58218 MV/cm**. The wall-only upper percentile is 0.62217 MV/cm. This spread describes input sensitivity.

At 10 nm thickness, 50 nm grain size and 0.14 meV/Å², the two extended areas contribute equally at a mobile wall density of 11.47 m⁻¹ at 1 kHz, rising to 1.050 × 10⁷ m⁻¹ at 1 GHz. At 60 nm and 10⁸ m⁻¹, changing the ramp from 1 Hz to 10 MHz shifts the 0.14 meV/Å² field from 0.1409 to 0.2745 MV/cm and the 0.26 meV/Å² field from 0.1837 to 0.3642 MV/cm. The [frequency and boundary tables](solution.md) give the other cases.

The barrier-based law underestimates all 51 digitized Fig. 5c MD speeds. At 300 K and 0.45045 MV/cm it gives 135.54 m/s versus 388.16 m/s. The full-cell path and the use of an electrode-compensation energy for fresh nucleation are hypotheses. The numerical results are conditional extrapolations.

### Claim

Partial result.

### Materials

[Solution](solution.md) · [Reproduction guide](README.md) · [Calculation summary](result.json) · [Direct velocity comparison](velocity_comparison.csv)

### Sources used

[Yang et al., Phys. Rev. X 15, 021042 (2025)](https://doi.org/10.1103/PhysRevX.15.021042) and [arXiv version 3](https://arxiv.org/abs/2403.09426v3), [Fan, Zhu and Liu](https://arxiv.org/abs/2503.03433v1), [Zhou and Rappe](https://arxiv.org/abs/2404.15251v1), [Koduru and Gupta](https://arxiv.org/abs/2506.06222v1), [Zhu et al.](https://arxiv.org/abs/2405.03558v2).

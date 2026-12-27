# [PC-011574] Filtered glass exponents depend on the frequency interval at N = 256 and 1024

### Problem

[Does pair-potential cutoff smoothness change the low-frequency glass exponent?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11574)

### Which open part does this address?

The comparison tests how much support finite windows give to the two proposed stable-glass density exponents, 3 + 2/m and 4. It examines contributions from the fit interval, system size and modes concentrated on very few particles. The limiting exponent remains open.

### Earlier submissions this builds on

None. This revises the previous version of this submission.

### Result

At Tₚ = 0.10 and ρ = 1, we pool N = 256 and 1024 within each taper after applying N × PR > 2 and scaling frequencies separately by ensemble. The reported interval 0.02–0.06 was an exploratory choice. The fitted exponent decreases for all three tapers when the window moves up to 0.03–0.08. The comparison with s = 3 for the infinitely smooth taper depends on the window.

Using corrected Debye frequencies, the filtered density slopes for m = 2, 3, ∞ are as follows. Errors are parent bootstrap standard errors stratified by size.

| Frequency window | m = 2 | m = 3 | m = ∞ |
|---|---:|---:|---:|
| 0.02–0.06 | 3.697 ± 0.252 | 3.946 ± 0.222 | 3.702 ± 0.180 |
| 0.02–0.07 | 3.368 ± 0.145 | 3.553 ± 0.125 | 3.290 ± 0.098 |
| 0.03–0.08 | 3.293 ± 0.115 | 3.405 ± 0.105 | 3.103 ± 0.090 |

For m = ∞ the nominal likelihood-ratio p-values against s = 3 on these intervals are 8.70 × 10⁻⁵, 0.0166 and 0.303. The results allow a shared rollover. They do not justify a rejection across all frequencies below the first acoustic scale.

The corrected bulk moduli at N = 1024 are 19.733, 22.070 and 21.630, with p/K of 0.11480, 0.09297 and 0.07894 in the same order. For m = ∞ at N = 256, increasing ρ from 1 to 1.3 changes p/K from 0.07887 to 0.15253.

### Claim

Partial result for these preparations, sizes and frequency intervals.

### Materials

[Analysis and tables](solution.md) · [Inputs and reproduction](README.md) · [Pooled likelihood fits](pooled_fits.csv)

### Sources

- [Schirmacher et al., Further testing the validity of generalized heterogeneous-elasticity theory for low-frequency excitations in structural glasses](https://doi.org/10.1103/96wr-b4l1)
- [Mocanu et al., On non-phononic modes and glassy dynamics](https://arxiv.org/abs/2609.12665v2)

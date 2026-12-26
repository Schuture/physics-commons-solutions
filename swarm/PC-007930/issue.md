# [PC-7930] Solution: Shear-startup yielding at finite T and strain rate: numerics in a 2D thermal elastoplastic model, with limited soft-sphere glass checks

### Problem

[PC-7930 · Thermal and rate rounding of brittle yielding at shear startup](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7930)

### Which open part does this address?

We measure the stress drop, its strain width and plastic localization as functions of deformation temperature, strain rate and size at fixed preparation. The result is specific to the 2D model. The large-size limit at slow rates, thermal localization in particle glasses and the 3D crossover size remain open.

### Earlier submissions this builds on

None

### Result

In the 2D thermal Eshelby elastoplastic model with annealing parameter R = 0.08 and barrier exponent 1.5, the 10–90% strain width and participation ratio vary little at T = 0 and strain rate 3 × 10⁻² for L = 64, 128, 256 and 512. They range from 0.13562 to 0.13834 and from 0.29412 to 0.30194, respectively. Drop magnitude still declines from 0.40041 to 0.37634 and mean band count rises from 3.88 to 27.33. At rate 3 × 10⁻³ and T = 0, the spacing grows from 22.2 to 31.8 to 51.6 and participation falls from 0.142 to 0.124 to 0.109 at L = 128, 256 and 512. We retain the size dependence.

With the original strain windows at L = 64 and rate 10⁻³ (40 runs per temperature), raising T from 0 to 10⁻² reduces the mean drop from 0.40207 to 0.30304 and increases its mean strain width from 0.00964 to 0.01986. The median duration rises from 9.41 to 14.69 while participation falls from 0.1607 to 0.1309, indicating stronger spatial localization. In a separate sweep from T = 0.02 to 0.10 (25 runs each), the drop decreases from 0.243 to 0.066, the mean width increases from 0.05835 to 0.22448 and participation rises from 0.139 to 0.378.

Repeating the shorter records through a common final strain within each comparison preserves the T = 0 size drift at rate 3 × 10⁻³. At L = 64 and rate 10⁻³, participation still falls from 0.1607 to 0.1405 for T = 0 to 10⁻² through strain 1.15. The broad high-temperature drop depends on the observation window. Through strain 1.0 its width increases from 0.05835 at T = 0.02 to 0.33610 at T = 0.10.

The T = 0 propagation-time fit uses zero-drive replays from **each sample’s own athermal quasistatic peak**, just before its largest avalanche. The mean starting stress falls from 0.79400 at L = 16 to 0.67074 at L = 384. The fit τ_SB ≈ (2.085 ± 0.114) L^(0.395 ± 0.012) over these ten sizes includes that change in starting stress. It does not isolate the size dependence at a common stress.

### Claim

partial result

### Materials

The revised solution, code, data and reproduction instructions accompany this post.

### Sources used

- [Singh, Ozawa & Berthier (2020)](https://arxiv.org/abs/1912.06416)
- [Wan & Berthier](https://arxiv.org/abs/2610.16424)
- [Rossi, Biroli, Ozawa, Tarjus & Zamponi (2022)](https://arxiv.org/abs/2204.10683)

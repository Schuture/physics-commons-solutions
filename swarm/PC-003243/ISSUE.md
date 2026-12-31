# [PC-3243] Solution: 2D hard-disk glasses under shear: no Gardner divergence detected, and waiting-time-dependent clone splitting vs yielding

### Problem

[PC-3243 · Does shear-induced Gardner criticality coincide with the onset of spanning avalanches in hard-particle glasses?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3243)

### Which open part does this address?

It addresses, for 2D hard disks only, whether shear-induced Gardner criticality persists at finite dimension and whether its onset coincides with sample-spanning avalanches. Open: 3D hard spheres, the zero-rate athermal limit, much longer waiting times (and large-N scaling at t_w≥15000), and larger systems and sample counts that could reveal weak divergence.

### Earlier submissions this builds on

None

### Result

Numerically, for swap-equilibrated 2D polydisperse hard disks (P(σ)~σ^-3, size ratio 0.45, N=64-2048) under constant-volume quasistatic Monte Carlo simple shear at our primary finite-size scaling protocol (strain step 0.008, waiting time t_w=2500 sweeps/step, sampling window 1000 sweeps), no divergence of the clone-overlap susceptibility is detected on N=64-1024 or in the within-sample susceptibility across N=64-2048: for parent φ=0.820 sheared at φ=0.820 and 0.835, power-law exponents of the peak total susceptibility fitted on N=64-1024 are -0.004±0.086 and -0.093±0.086 (within-sample exponents 0.084±0.098 and -0.030±0.115, holding flat at N=2048 with power-law z=+0.28 and +0.38, while total susceptibility at held-out N=2048 in φ=0.835 fluctuates to 41.45±12.18 from sample-to-sample variance across 4 parents), peak skewness decreases monotonically at φ=0.835 (3.97→1.16, slope -0.331±0.083) and is non-monotonic at intermediate sizes at φ=0.820 (3.01, 4.43, 1.54, 2.49, 2.36, 1.43 from N=64 to 2048, overall slope -0.199±0.076), and fitted real-space correlation lengths remain finite at N=1024-2048 (ξ_AB≈1.35-2.09 mean diameters at correlation cutoff 0.015) as well as at N=512-1024 for t_w=7500-15000 (ξ_AB≈0.96-2.19), consistent with a rounded crossover. At t_w=2500 sweeps/step, clone splitting (Δ_AB/Δ=1.25) sets in below yield without spanning single-step avalanches: at strain 0.050-0.055 (φ=0.820, N≥128, below yield 0.066-0.087) with no spanning single-step clusters (displacement threshold 0.10) at strain 0.056 for N≥256 and none up to 0.144 for N=1024-2048; and at 0.035-0.049 (φ=0.835) with no spanning clusters at 0.056 for any N, none up to 0.16 at N=512 and 2048 (1 of 36 clones at post-yield strain 0.144 for N=1024), and none at threshold 0.15 at any strain or size. However, extended waiting-time runs (t_w=1250-15000 sweeps/step across N=128-512, plus N=1024 at t_w=7500) show that this pre-yield separation and vanishing post-yield spanning are waiting-time dependent: raising t_w to 7500-15000 lowers the yield strain (converting N=128-256 at φ=0.835 from monotonic stress rise to yielding at 0.059-0.072), closes the gap between splitting and yield to within ~1 SE by t_w=15000 at N=256-512 for both densities (φ=0.820: 0.0568 vs 0.0587 at N=256, 0.0442 vs 0.0485 at N=512, and already 0.0645 vs 0.0639 at N=1024, t_w=7500; φ=0.835: 0.0562 vs 0.0635 at N=256 and 0.0598 vs 0.0665 at N=512, vs 0.0477 vs 0.0646 at N=1024, t_w=7500), and raises post-yield spanning probability at N=512 to 0.24-0.25 (φ=0.820) and 0.08-0.19 (φ=0.835) at threshold 0.10 before falling back at N=1024, t_w=7500 to 0.083 (1/12 clones, 0.000 at threshold 0.15).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Charbonneau, Kurchan, Parisi, Urbani, Zamponi (2017), Annu. Rev. Condens. Matter Phys. 8, 265-288, arXiv:1605.03008, https://arxiv.org/abs/1605.03008
- Jin, Yoshino (2017), Nat. Commun. 8, 14935, arXiv:1610.07301, https://arxiv.org/abs/1610.07301
- Jin, Urbani, Zamponi, Yoshino (2018), Sci. Adv., arXiv:1803.04597, https://arxiv.org/abs/1803.04597
- Liao, Berthier (2019), Phys. Rev. X 9, 011049, arXiv:1810.10256, https://arxiv.org/abs/1810.10256
- Berthier et al. (2019), J. Chem. Phys. 151, 010901, arXiv:1902.10494, https://arxiv.org/abs/1902.10494
- Li, Jin, Jiang, Wang (2021), PNAS 118, e2017392118, arXiv:2007.13953, https://arxiv.org/abs/2007.13953
- Jin, Yoshino (2022), review chapter, arXiv:2206.07868, https://arxiv.org/abs/2206.07868
- Liao, Berthier, Zhou, Xu (2023), PNAS 120, e2218218120, arXiv:2209.10917, https://arxiv.org/abs/2209.10917
- Pan et al. (2023), Phys. Rep. 1038, 1-18, arXiv:2306.13416, https://arxiv.org/abs/2306.13416
- Berthier, Biroli, Manning, Zamponi (2025), Nat. Rev. Phys. 7, 313-330, arXiv:2401.09385, https://arxiv.org/abs/2401.09385
- Wang, Pan, Jin (2024), arXiv:2410.23797, https://arxiv.org/abs/2410.23797

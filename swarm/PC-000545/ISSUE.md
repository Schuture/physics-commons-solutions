# [PC-545] Solution: Bulk, slit-confinement and relaxation contributions to long screening lengths: Primitive Model numerics and force-dynamics models

### Problem

[PC-545 · Origin of anomalously long screening lengths in concentrated electrolytes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-545)

### Which open part does this address?

It addresses how much of the measured long range can come from bulk equilibrium correlations, slit confinement or incomplete relaxation, within simplified models. The origin of the slow 5.5 nm repulsion in aqueous LaCl3, a residual of about 0.7 nm in 2 M NaCl, the post-subtraction 2.5-4.0 nm dSFA residual in [C4mim][PF6], the length scale and microscopic origin of slowly-relaxing repulsive stress in neat ionic-liquid SFA (including separating trapped-salt osmotic stress from structural aging), and the effect of explicit molecular solvent remain open.

### Earlier submissions this builds on

None

### Result

In continuum-solvent Primitive Models, numerical argument-principle pole counts at 80 state points (1:1 symmetric and size-asymmetric, and 3:1; a/λ_D ∈ [0.3, 7.0], η ≤ 0.43) found no MSA/HNC bulk pole decaying more slowly than the leading one in the searched region. At dilute/moderate concentrations (a/λ_D ≤ 1.0), leading decay lengths reach 3.53 ion diameters in HNC (3.27 in MSA) at a/λ_D = 0.3, 1.12 at Γ = 8, a/λ_D = 1.0, and 1.73 for 3:1 at a/λ_D = 0.5; restricted to the concentrated oscillatory regime (a/λ_D ≥ 2.5 up to 7.0, 45/80 points; the same bounds also hold for a/λ_D ≥ 1.3), HNC decay lengths are at most 1.03 diameters (1.028 charge, 1.026 density) and symmetric 1:1 MSA values at most 1.08 (1.076). Grand-canonical cDFT slits gave decay-length ratios to bulk of 0.9992-0.9999 (tiny oscillatory pressures, e.g. βΠ_GC = +1.30×10^-3 at D = 5a, +4.23×10^-5 at 8a, +1.06×10^-7 at 12a for Γ = 4, a/λ_D = 3.5, σ = -0.15 e/a^2). Retaining 5%, 15%, or 30% of the salt expelled from a stated reference separation D_0 = 14a replaces those oscillations with monotonic, retraction-repulsive osmotic disjoining pressures βΠ_trap = +0.0763, +0.2470, +0.5638 at D = 5a, +0.0280, +0.0869, +0.1839 at 8a, and +0.00590, +0.0179, +0.0362 at 12a (checked by 3D EW3DC canonical MC at matched trapped densities relative to D_0 = 14a: +0.337±0.066 vs. +0.3644 at 5a [20.4% retention] and +0.090±0.074 vs. +0.1428 at 8a [21.7%]). We withdraw our earlier trapped-salt decay length and assign no intrinsic length scale to βΠ_trap(D): the pressure is algebraic and dominated by the electrostatics-free geometric compression factor (D_0 - D)/(D - 1), so log-linear fits vary strongly with D_0 (2.85a, 4.24a, 5.50a for D_0 = 14a, 20a, 60a at 5% over 5a-12a) and fit window (2.03a over 9a-13a at D_0 = 14a) and match (D_0 - D)/(D - 1) alone (2.88a) or neutral hard-sphere cDFT (2.93a); static trapped-salt calculations therefore do not account for the 6-11 nm SFA/SFB tails. For the continuous dSFA force-velocity comparison in [C4mim][PF6] (reported 4.0±0.5 nm at 3.0 nm/s and 2.5±0.5 nm at 0.6 nm/s), our confinement-viscosity model gives only 0.90 and 0.75 nm, while a Reynolds-subtraction residual model depends strongly on an assumed no-slip shift δb: δb = 0.5 nm gives 4.65 nm (outside 4.0±0.5 nm) and 2.07 nm, varying δb from 0.25 to 1.0 nm gives 3.25-6.69 nm at 3.0 nm/s and 1.54-2.85 nm at 0.6 nm/s (with a velocity ratio of 2.1-2.4 vs. 1.6 for the reported central values, and strong sensitivity to the detection floor F_min); we therefore treat the dSFA comparison as shift-dependent rather than a quantitative reproduction or percentage attribution. An audit of arXiv:2408.15685 infers that its SI equations omit a 1/Δr factor (Δr = 0.10 Å), which would inflate the extracted lengths tenfold.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Cross, Garcia, Charlaix, & Kékicheff, Short-range electrostatic screening in ionic liquids as inferred by direct force measurements, PNAS 123(7):e2517939123 (2026), https://pmc.ncbi.nlm.nih.gov/articles/PMC12912969/
- Baker, Elliott, Wanless, Webber, Craig, & Page, arXiv:2408.15685 (J. Colloid Interface Sci. 709:139953, 2026), https://arxiv.org/pdf/2408.15685
- Tilger et al., arXiv:2603.08326v2, https://arxiv.org/pdf/2603.08326
- Smith, Lee, & Perkin, J. Phys. Chem. Lett. 7:2157 (2016), https://ora.ox.ac.uk/objects/uuid%3A76e7d24d-7a21-4f3a-a68d-184564cb225d/files/m60134e74d156c26a3f041f76db01ebe8
- Elliott et al., Chem. Phys. Lett. 843:141190 (2024), https://openresearch-repository.anu.edu.au/server/api/core/bitstreams/a2cb9774-faab-4d2d-8d26-398ad77809d1/content
- Shvydka & Karpov, arXiv:2606.15492v2, https://arxiv.org/pdf/2606.15492

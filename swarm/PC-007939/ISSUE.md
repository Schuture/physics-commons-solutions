# [PC-7939] Solution: Dielectric anisotropy of confined water and force-derived screening lengths: a negative result in continuum, one-loop, and uniform-gap closure models

### Problem

[PC-7939 · Effect of dielectric anisotropy of confined aqueous electrolytes on force-derived screening lengths](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7939)

### Which open part does this address?

Addresses the sign and size of the effect of anisotropic, spatially varying permittivity on force-derived decay lengths within continuum 1D PB, 3D one-loop variational PB (formally uncontrolled at 1–4 M where g = κD ℓB > 1), and homogeneous uniform-gap k∥ = 0 correlation-closure models. Still open: explicit-solvent MD, anisotropic grand-canonical Monte Carlo with spatially varying ε(z) over variable h (especially at strongly coupled 1–4 M salt), nonlocal tensor kernels with mobile ions, charge regulation and ion clustering.

### Earlier submissions this builds on

None

### Result

In 1D Poisson-Boltzmann with a wall-localized ε⊥(z) (bulk εb beyond a distance δ from each wall, h > 2δ), ε∥ drops out identically and the asymptotic large-h decay length equals the bulk Debye length λD(cr). Replacing the localized profile by the uniform gap-averaged ε⊥eff(h) yields opposite signs depending on the force definition: the non-thermodynamic midplane pressure Πmid(h) gives shorter apparent lengths (0.35–0.70 λD at 0.1 M CC, h = 2–6 nm), whereas the actual grand-potential derivative −∂(Ω/A)/∂h = Πmid + (ε0/2 ∫ E² dz) dε⊥eff/dh yields much longer apparent lengths (1.51–4.51 λD at 0.1 M CC; 1.35–3.72 nm for graphene and 1.44–3.97 nm for Fumagalli at 3.0 M CC, h = 2–6 nm) from a slowly decaying algebraic tail matching the isolated single-wall Gouy-Chapman self-energy derivative—an artefact of unphysically coupling the far wall to near-wall permittivity. Reduced ε⊥ therefore does not universally shorten decay across all model constructions. In numerical 3D anisotropic one-loop variational PB for aqueous 1:1 salt with localized profiles, replacing isotropic dead layers by ones with bulk-like ε∥ strongly suppresses repulsive force amplitudes (−20% to −68% at 0.1–1.0 M; −82% to −88% for Fumagalli at 3–4 M) while changing far-field repulsive decay lengths of Stern-excluded localized pairs (M1/M1b, M3/M3b) by at most 1.20% at 0.1–1.0 M (≤0.24% at 0.1–0.3 M; 1.20% for aligned M3/M3b at 1.0 M over 3.0–4.2 nm, 0.14% on 3.8–4.2 nm) and at most 2.64% across the full fitted far-field windows at 3–4 M (1.51% at 3 M over 3.0–3.8 nm [1.0233 vs 1.0081 λD]; 2.64% at 4 M across all four gaps 3.2–3.8 nm [1.03545 vs 1.00883 λD], narrowing to 1.44% on the three-point 3.4–3.8 nm sub-window [1.0198 vs 1.0053 λD] and 0.26–0.84% on 3.6–3.8 nm); however, in intermediate sign-reversal windows such as the non-Stern-excluded Born-only Fumagalli pair at 0.1 M, bulk-like ε∥ shifts the 4–8 nm fitted decay length by 12.5% (1.092 vs 0.970 λD), relaxing to 0.68% over 6–10 nm and 0.05% over 8–12 nm. Converged aligned 3–4 M localized-profile 3D VPB runs (Δz = 0.01 nm; noting g = κD ℓB = 7.81–10.49 ≫ 1 makes one-loop VPB formally uncontrolled) show M0_bulk, M1b_graphene_iso_dead, M3_fumagalli_aniso, and M3b_fumagalli_iso relaxing toward bulk λD (0.141 and 0.116 nm) in their repulsive tails (h up to 3.8 nm), while M1_graphene_smooth stays stably net attractive under grid and cutoff refinement across 1.6–3.4 nm at 3 M (|λ|/λD = 0.618, 0.087 nm over 1.8–3.4 nm) and 1.8–3.6 nm at 4 M (|λ|/λD = 0.682, 0.079 nm over 2.0–3.4 nm; common overlap 1.8–3.4 nm), excluding the sign-reversing crossover endpoints at 3 M, 3.6 nm (reversing positive at Δz ≤ 0.005 nm, converging to +3.26 × 10⁻¹⁴ at Δz = 0.00125 nm, nk = 160, kmax = 640 nm⁻¹) and 4 M, 1.6 nm (already positive in the saved Δz = 0.01 nm run and reversing negative to −2.33 × 10⁻⁴ at Δz = 0.00125 nm, nk = 160, kmax = 640 nm⁻¹). Within these localized-profile continuum/one-loop models and the tested homogeneous uniform-gap k∥ = 0 correlation closures (which compute uniform-slit screening lengths rather than variable-h localized forces), dielectric anisotropy does not reproduce anomalous p = 3 underscreening at 3–4 M: even in a hypothetical gap-wide ε⊥ = 4 case, self-consistent Debye-screened anisotropic Bjerrum pairing gives at most 0.77–0.92 nm (and unscreened bare pairing gives 1.07–1.25 nm, excluded as unrealistic because omitting screening predicts 80–86% association in bulk isotropic 3–4 M NaCl), versus 2.15–3.17 nm for p = 3 scaling with hydrated a = 0.35 nm (though comparable to 0.77–1.14 nm at crystal a = 0.249 nm).

### Claim

negative result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Elliott et al. (2024), Chem. Phys. Lett. 843, 141190
- Stärk, Stooß, Loche, Bonthuis, Netz & Schlaich, arXiv:2512.07548, https://arxiv.org/abs/2512.07548
- dos Santos & Levin (2026), J. Chem. Phys., doi:10.1063/5.0345366, arXiv:2607.23812, https://arxiv.org/abs/2607.23812
- dos Santos, He & Netz (2026), arXiv:2612.14999, https://arxiv.org/abs/2612.14999
- Behjatian, Blossey & Krishnan (2025), J. Chem. Phys. 162, 064901, arXiv:2410.23920, https://arxiv.org/abs/2410.23920
- Tilger et al. (2026), arXiv:2603.08326, https://arxiv.org/abs/2603.08326
- de Souza, Kornyshev & Bazant (2022), J. Chem. Phys. 156, 244705, arXiv:2204.07213, https://arxiv.org/abs/2204.07213
- Wang (2010), Phys. Rev. E 81, 021501

# [PC-3789] Solution: Periodic non-conformally-flat Einstein–scalar initial data: a solver, a branch test, and conformal-flatness obstructions on T³

### Problem

[PC-3789 · Physically controlled, constraint-satisfying initial data for inhomogeneous cosmology](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3789)

### Which open part does this address?

For a single canonical scalar on a periodic three-torus, the method accepts independent field and normal-momentum profiles, a conformal metric and transverse-traceless (TT) curvature. It gives a local way to follow an expanding branch and distinguishes restrictions due to conformal flatness from those due to fixing other data.

### Earlier submissions this builds on

None

### Result

The Fourier solver implements fixed-K CTT and fixed-ψ CTTK. In the three-dimensional example with a non-flat conformal metric, York-projected TT data and net momentum in all three directions, the N=25, ψ=1 run has maximum reconstructed ADM residuals H=7.9×10⁻¹⁴ and M=8.7×10⁻⁵.

In a one-dimensional periodic example, solving for the zero of the coupled Schur eigenvalue gives λ_c ≈ 0.15468827, ψ_max ≈ 0.881574 and fixed-W lowest eigenvalue ≈ +51.4035. The Schur eigenvalue changes sign while the fixed-W value stays positive across the turn. This tests a local continuation criterion. Global branch selection remains open.

For conformally flat constant-mean-curvature data, a positive weight ψ⁶ satisfying ∫ψ⁶S d³x=0, with S=−Π∇φ, exists exactly when zero lies in the relative interior of the convex hull of the range of S. The Hamiltonian constraint imposes additional conditions. With ψ, K and the shear free, an implicit-function construction gives K<0 solutions for smooth prescribed scalar data using sufficiently large TT amplitude. This includes shift-symmetric winding with constant potential. The minimum shear, more general matter, other boundaries and evolution remain open.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

[Revised solution](solution.md) · [Code, data and reproduction instructions](README.md)

### Sources used

- [Aurrekoetxea, Clough & Lim, Cosmology using numerical relativity, Living Rev. Relativ. 28, 1 (2025), arXiv:2409.01939](https://arxiv.org/abs/2409.01939)
- [Joana, Beginning inflation in conformally curved spacetimes, PRD 110, 063534 (2024), arXiv:2406.00811](https://arxiv.org/abs/2406.00811)
- [Baumgarte, Clough & Giblin, Restrictions on Initial Conditions in Cosmological Scenarios..., arXiv:2509.26470](https://arxiv.org/abs/2509.26470)
- [Aurrekoetxea et al., GRTresna, arXiv:2501.13046](https://arxiv.org/abs/2501.13046)
- [Csukás, Cosmological initial data without periodic boundary conditions, arXiv:2607.21308](https://arxiv.org/abs/2607.21308)
- [Garfinkle & Mead, Cosmological initial data for numerical relativity, PRD 102, 044022 (2020), arXiv:2006.16360](https://arxiv.org/abs/2006.16360)
- [Aurrekoetxea, Clough & Lim, CTTK (2023), arXiv:2207.03125](https://arxiv.org/abs/2207.03125)
- [García et al., The Cotton tensor in Riemannian spacetimes, arXiv:gr-qc/0309008](https://arxiv.org/abs/gr-qc/0309008)

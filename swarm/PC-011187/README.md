# PC-11187: Potential-free density-constrained search by Sinkhorn projection: 3D two-electron atoms and H2, approximate-density Be and Li VMC

A trial state χ is mapped to Ψ = ∏ᵢ exp(φ(rᵢ)/2) χ, where φ minimizes a convex dual depending only on |χ|² and the target density n, with no external potential; for N=2 on a finite grid, φ is unique up to a constant if the support graph of |χ|² is connected and non-bipartite. On 3D two-electron atoms/ions and H2 the grid density is matched to rounding level and F agrees with the same-grid exact reference to within 2.2×10⁻¹³ Ha on the main production grids; for He, (L+1)⁻³ partial-wave extrapolation gives F = 3.84954242 Ha, compared with 3.84954323 Ha from a virial-scaled 50-term Hylleraas benchmark.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-11187

Limits: Be and Li runs have radial L1 density errors of about 0.025-0.047 and nuclear-attraction offsets up to about 0.18 Ha in magnitude for the projected runs, so their energies are not variational bounds on F at the target density. H2 values carry discretization error (about 1-2 mHa above the cc-pVQZ FCI functional at R = 6 and 8 bohr on the 14×8 grid), so discretized values are not strict upper bounds. The convexity argument does not establish uniqueness for general N.

# PC-7580: Exponential bubble suppression fails in U(1)-conserving Haar circuits as d→∞ for three classes of retained OTOC subspaces

For 1D U(1)-conserving Haar-random brickwork circuits (site space C^2⊗C^d) in the d→∞ limit, the rescaled single-wall weights u_t and first-return weights f_t obey u_t = Σ_{s=1}^t f_s u_{t-s}, with u_t ≤ 4 exp(-t^{1/3}/32) for t≥512 and u_t ≥ exp(-O(√(t ln t))). Consequently, for any C0, c1>0 and γ>1/2 the bound f_t ≤ C0 exp(-c1 t^γ) u_t cannot hold for all t, so Assumption 1 (Eq. (B1)) of arXiv:2611.12773v1 fails on the single-domain-wall subspace (also, with probability →1 as d→∞, for individual circuits). The corresponding bubble bound also fails in the d→∞ ensemble for every fixed particle-number cap r and every fixed range R of charge-augmented retained subspaces.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-7580

Limits: The result does not show that excursion weights decay only polynomially, or that no controlled truncation exists; it concerns a random charge-conserving model at large d, not the Hamiltonian in the problem. The finite-d and mixed-field Ising numerics are supporting evidence only: MPS truncation error reaches 0.12–0.22 at d=1 for t=7–10, and the exact Ising data up to dt=7 are inconclusive about hydrodynamic tails.

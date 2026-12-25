# PC-9328: Exact persistence-gap formulas on regular N-gons and torus grids, showing polynomial decay of Λ_ΠΠ across separated scales

For k=1, with 1≤r_i<r_j and Λ_ΠΠ as defined in the problem: the regular N-gon on S^1 with VR bandwidths r_j<N/3 has Λ_ΠΠ = 1−sqrt(1−S(r_i)/S(r_j)), S(r)=r(r+1)(2r+1)/6, and the torus grid Z_L^d (N=L^d, ℓ∞, r_j<L/3) has Λ_ΠΠ = 1−sqrt(1−r_i(r_i+1)(2r_i+1)^d/(r_j(r_j+1)(2r_j+1)^d)). Hence for fixed r_i, fixed d and r_j proportional to L, Λ_ΠΠ = Θ(N^{-(1+2/d)}) (d=1 being the N-gon scaling Θ(N^{-3})), so a general Ω(1/polylog N) lower bound on this gap cannot hold.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-9328

Limits: The k=2 torus bound assumes a one-dimensional zero-Fourier-mode second homology, checked numerically only for r_j=1..4, and the N-gon critical-death estimate is only an upper bound. Random and Fibonacci point-cloud trends are finite-size numerical evidence (N at most 128, with non-monotonic behaviour in some runs), not asymptotic theorems.

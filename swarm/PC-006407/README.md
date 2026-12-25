# PC-6407: XXZ soliton gas at finite bias: diffusion, h³t crossover and half-Gaussian spin transfer at Δ=1 (derivation and numerics)

In the multi-species XXZ soliton gas (classical; Poisson or Fermi initial ensembles, bare velocities s^-2 at Δ=1) with fixed 0<m=tanh h<1, asymptotic analysis supported by simulations gives, at Δ=1 and τ=h³t≫1, diffusion with D≃0.307684/m as m→0 (crossover time ~1/m³), mean profile -(m/2)erf(x/√(4Dt)), and half-Gaussian transfer across one junction, Q=∫_{x>0}ΔS^z dx ≃ (m/2)|X| with X normal of variance 2Dt. For Δ>1 it recovers the easy-axis diffusive profile and late-time distribution, and it finds a negative covariance, omitted in Eq. (14) of arXiv:2203.09526, that cancels the mobile-species part of the O(√t) variance correction.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-6407

Limits: The late-time limit and the covariance cancellation rest on leading-order scaling and conditioning arguments plus Monte Carlo checks, not a rigorous proof; the compound-Poisson crossover law is for the linearized displacement only and deviates from the simulations at τ≲1. Collapse in τ is an h→0 statement, with visible finite-h drift, and some Poisson-mode samples (up to 7.4%) did not fully converge in the cut solver.

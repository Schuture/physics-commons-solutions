# PC-4468: Path-tilted DMFT solver for athermal gradient descent of soft spheres: seed-averaged results to t=50, exploratory runs to t=350

For d→∞ athermal gradient descent of harmonic soft spheres from random initial positions, a discrete Cameron–Martin shift of the colored noise and initial gap removes the exp(h0) sampling weight without a large-gap cutoff, assuming the discrete response operator G is entrywise non-negative (checked numerically, not proved); it is combined with inversion-free correlation-matrix factorization and a Ward-identity control variate. At t=50 (RLG units, 4 seeds, 16384 samples, maximum time step 0.5, mean ± standard error) it gives e=(1.219±0.050)×10^-7 and Δr=2.3066±0.0058 at density 1.0, and e=0.03027±0.00063, p=0.2688±0.0023, c=1.9214±0.0106, Δr=7.823±0.074 at density 3.0.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-4468

Limits: All long-time production runs (t=100–350) stopped at the maximum iteration count above tolerance; 8192-sample runs drift at earlier times (5–14% in e, up to about 7σ against the t=50 benchmark), and late-time energy balance ratios range from 0.67 to 1.56, so these runs are exploratory only. Time-step sensitivity is about 12% in e(50) at density 5.0, and block-anchored sampling produces small negative covariance eigenvalues that are clipped.

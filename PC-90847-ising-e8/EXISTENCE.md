# The mass spectral measure exists

The Lean theorem speaks about every measure ρ that satisfies the defining limit: a^(3/4) S(⌊s/a⌋) → ∫ e^(−ms) ρ(dm) for every s > 0 as a → 0, where S(n) is the sum over a row of the truncated two-point function at distance n in the field a^(15/8) h. It does not prove that such a ρ exists. Existence follows from published theorems and the argument below. It is not formalised.

1. The rescaled magnetization field converges in law on the plane as a → 0 (Camia, Garban and Newman, arXiv:1307.3926, Theorem 1.4).
2. Uniform fourth-moment bounds (Camia, Jiang and Newman, arXiv:2111.05134, Lemma 1) turn this into convergence of covariances tested against smooth functions.
3. The truncated two-point function is at most C a^(1/4) |x−y|^(−1/4) exp(−B|x−y|), uniformly in a (Camia, Jiang and Newman, arXiv:1707.02668, Theorem 1). So the test function may be constant in the space direction, and the row sums K_a(s) = a^(3/4) S(⌊s/a⌋) converge to K(s) after averaging in s over any interval.
4. The limit is K(s) = ∫ e^(−ms) ρ(dm) with a finite measure ρ (Camia, Jiang and Newman, arXiv:1910.12742, Theorem 1 and Corollary 1). It is continuous on (0, ∞).
5. K_a is nonincreasing in s, because the transfer matrix is positive. Nonincreasing functions whose averages over intervals converge to those of a continuous function converge at every point: for ε > 0, the mean of K_a over [s, s+ε] is at most K_a(s), and the mean over [s−ε, s] is at least K_a(s); let a → 0 and then ε → 0.

Hence the defining limit holds for every s > 0, and ρ is determined by its Laplace transform.

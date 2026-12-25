# PC-13553: Partial results on coupling dense Boolean oracles with hidden bit flips: exponent bound b ≤ 1/2 and couplings for structured classes

On the even middle slice (N=2m≥8, density deficit at most (2+ln N)/(N ln 2)), every coupling with the uniform table gives a T=1 dummy-query algorithm error at least 1/(2√(2N)), which forces b ≤ 1/2. Explicit couplings are given for several classes of (1-δ)-dense laws: exchangeable laws (error ≤ 12√δ for every algorithm), affine sources and their mixtures (≤ δ, via Edmonds' matroid polytope), and bounded-degree Markov random fields and DAGs (≤ 2C_Δ δ, with C_0=1/2 and C_Δ=2Δ2^Δ for Δ≥1). For block products, adaptive T-query algorithms err with probability at most (2+8T²)·max_j η_j, where η_j is the per-block expected maximal flip probability, which gives constants C=120, a=2, b=1/2 for blocks of exchangeable laws.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-13553

Limits: Nothing here covers general dense distributions, and a full positive answer would imply the Aaronson-Ambainis simulation conjecture. The T² dependence and the exponentially large C_Δ are likely loose, and a √(ln(1/δ)) gap remains between the lower bound and the exchangeable upper bound. The numerical block-product check uses a stronger block-level oracle rather than a full bit-query simulation.

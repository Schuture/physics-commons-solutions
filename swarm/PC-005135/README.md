# PC-5135: Filter-free (eta=1/2) combinatorial gap amplification for noncommuting Hamiltonians via asymmetric noisy readout, with a degree gap in a narrow window

For any fixed b>=1 and K>=2 and eps_in(ln n)^b >= 2^{-(1/4)(ln n)^K}, the claim is a reduction in which honest players use only unitary/CPTP operations (eta=1/2) with the unmodified tensor-network map. It gives completeness <= 2^{-polylog n} and soundness eps_out = min(eps_in(ln n)^b, eps_max(n)). Protocol A (asymmetric noisy repetition readout ANRep(2^-L, 2^-s)) covers eps_in <= (ln n)^{-(2b+1.01)} with D, log Sigma = polylog(n). Protocol B (symmetric noise 1/2 - 2^-s with a threshold check) covers larger gaps with D, log Sigma = 2^{polyloglog n}. A no-go lemma shows the original symmetric NRep(gamma) at eta=1/2 fails in the low-gap regime.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-5135

Limits: The degree/alphabet guarantee of Theorem 9.3 item 1 is matched only up to a (ln n)^0.01 loss; the window above uses Protocol B's larger parameters. The weakest step is integrating the asymmetric readout with the zero-error multiparty computation theorem and the detectability-lemma steps of the source paper. Numerical checks are small-case sanity checks, not a proof, and the write-up has minor inconsistencies in a soundness constant (1/250 vs 1/200).

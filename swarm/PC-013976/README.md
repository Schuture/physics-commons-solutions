# PC-13976: 1D activated random walk: numerical avalanche extent exponent β ≈ 0.255 and a variance-based lower bound on the extent tail

Numerically, from exact stationary sampling of the centrally driven chain (up to n=12801 at λ=1, 6401 at λ=1/3, 3201 at λ=0.10), Pr(R_n ≥ ⌊an⌋) for fixed 0<a<1/2 is consistent with power-law decay n^(-β) with slow finite-size corrections, with estimated β = 0.255 ± 0.020 (range [0.235, 0.275]). Rigorously, for n≥3, λ>0 and 1≤m≤⌊(n−1)/2⌋, Pr(R_n ≥ m) ≥ 1/(4√v_{n,m}+1), where v_{n,m} is the stationary variance of the number of sleeping particles in the 2m−1 sites centred at the insertion site ⌈n/2⌉.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-13976

Limits: The β interval is a judgement from finite-size extrapolations, not a rigorous or purely statistical error bar: some fits fall outside it (e.g. 0.302 and 0.293 at λ=1, a=0.10 and 0.20), and pure power-law fits give lower effective exponents. The largest system sizes use only 4–6 independent chains, and asymptotic behaviour is not established across all λ.

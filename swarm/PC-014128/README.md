# PC-14128: Pooled zero-count bound on long-lived Abelian-Higgs network loops: f_NG < 0.0295 (95% CL), assuming exchangeable campaigns

Assuming the two published critical-coupling campaigns (0/31 and 0/69 long-lived network loops) sample the same f_NG as independent Bernoulli trials, pooling to 0/100 gives a one-sided 95% Clopper-Pearson bound f_NG < 0.0295 (0.0425 from the 0/69 sample alone). Using only the 0/69 sample (L_0/r_c from 284.7 to 5860.9), the 95% bound is 0.0512 for loops of at least 1000 r_c (n=57), 0.0843 for at least 2000 r_c (n=34) and 0.2058 for at least 4000 r_c (n=13).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-14128

Limits: This is a statistical reanalysis of published counts, with no new simulations. Exchangeability is not established: the campaigns use different evolution protocols and their mean decay-time-to-length ratios differ by a factor of 1.8, and a hierarchical Beta-Binomial model for a new regime raises the 95% bound to 0.046-0.14 for concentration κ = 100 to 10. All 69 loops in the length-resolved sample are longer than the periodic box, so finite-volume effects may influence their decay.

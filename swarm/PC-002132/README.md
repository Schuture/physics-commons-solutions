# PC-2132: Power-law avalanche windows and finite-size scaling in synchronous irregular Brunel networks: a numerical partial result

In simulations of current-based delta-synapse Brunel E/I LIF networks (N=5000, f=0.1), strict power-law windows (at least 1 decade, KS≤0.03, likelihood ratio R>2 against exponential and lognormal) occurred only in strongly bursty states, for size in 11/26 active runs and for both size and duration in 5/26. At C_E=400, g=5, η=0.8, J=0.4 mV, D=1.8 ms, f=0.02, N=2000 to 128000, the 99.9% quantiles grew from 36 to 584 spikes and from 8.0 to 116.7 bins while physical burst duration stayed bounded (about 4-8 ms); at N=128000 the bump-free fits give τ=1.978, α=2.239 and (α−1)/(τ−1)=1.267, against a mean-size exponent of 1.342 [1.305, 1.371] fitted on T=2 to 12.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-2132

Limits: The crackling relation is not general: it failed at all tested sizes at g=6, η=0.75 and at N=32000 in the main family, and the N=128000 flank ratio lies just outside the mean-size exponent's confidence interval. Cutoff growth is in shrinking mean-ISI bins rather than physical time, and the N=128000 run covers only 3.0 s. The slow-rate Poisson analysis is an asymptotic argument assuming a slowly varying rate, not a rigorous proof for the network.

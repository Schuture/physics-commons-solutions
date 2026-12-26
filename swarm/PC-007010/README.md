# PC-7010: Branch-flip tempered SMC for field-level f_NL Fisher information in a local quadratic bias model with PNG

For a local quadratic bias map with Gaussian white noise and f_NL^fid=0, marginalizing (b1, b2, σ_ε) on identical modes, tempered SMC with likelihood-preserving branch flips, an Edgeworth prior score, a Stein control variate and split-cloud Fisher estimates matches a three-times-larger-ensemble run of itself to 1.9-4.3% in σ(f_NL) on four 1D ΛCDM benchmarks (N=8, 16). The estimated R = σ(summaries)/σ(full map), local/equilateral, is 5.49/4.01 for P+B and 2.60/2.58 for P+B+T in 1D (N=64, k_max=0.40 h/Mpc, η=√2|b2|σ_δ/|b1|=1, SNR=5), and 3.37/3.84 and 2.10/1.92 on a 3D 4^3 grid (k_max=0.605 h/Mpc, η=0.99, SNR≈5).

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-7010

Limits: Sky-sampling errors on σ(full map) are 6-17% in 1D and 8-28% in 3D, P+B ratios vary strongly with grid size, and high-order composite-operator covariances are ill-conditioned. Sharp-k anti-aliasing (N=16, no branch flips) lowers the P+B ratio to about 2.2-2.5. The full reruns of the method benchmark and the 1D and 3D correlator experiments were not repeated in verification.

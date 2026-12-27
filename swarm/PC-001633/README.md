# PC-1633: Weak support for square-root AMOC scaling in CESM equilibria, and why Ψ(26°N) may show little critical slowing down

On six CESM1.0.5 constant-forcing equilibria (F_H = 0 to 0.495 Sv, F_c fixed at 0.5025 Sv, 150-yr tails), square-root beats linear only modestly (RMSE 0.256 vs 0.312 Sv, fitted exponent 0.65-0.77), and the preference reverses on the five hosed runs alone (linear 0.229 vs square-root 0.279 Sv, exponent 0.88). Under a linear Ornstein-Uhlenbeck slow-mode model with freshwater capacitance 5.95 yr and diffusivity 0.00432 Sv² yr from the CESM quasi-equilibrium run, linearly detrended slow-mode variance in Ψ(26°N) is capped at 0.16% (70-yr window) and 0.45% (200-yr window) of the fast variance of 0.365 Sv², consistent with no detectable critical slowing down.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-1633

Limits: The equilibrium fits rest on only six runs, and capacitance and diffusivity come from the quasi-equilibrium run rather than the equilibrium branches. The predicted relaxation times (about 41 and 100 yr at F_H = 0.18 and 0.45 Sv) are well below the direct fits (178 ± 73 and 295 ± 122 yr), so agreement there is only order-of-magnitude at best. The cross-model results are diagnostic comparisons, and Bern3D does show rising lag-one autocorrelation before collapse.

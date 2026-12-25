# PC-4157: No RS or K-step RSB glass in a truncated high-d replica functional for canonical stealthy ground states, 0<χ<1/2

Assume the d→∞ replica functional F_n = -(1/2) ln det'Q + χ ln det(γ⁻¹I + C(Q)), C_ab = exp[-(Q_aa+Q_bb-2Q_ab)/2], obtained by neglecting p≥3 momentum-conservation cumulants and anisotropic fluctuations. Then for all 0<χ<1/2 and γ∈(0,∞] there is no finite-cage replica-symmetric stationary point (n≥0) and no K-step RSB stationary point in the hierarchies analyzed (Parisi ordering with q_0=0, or q_0>0 at n=1; cloned ordering with q_0=0). The harmonically pinned Franz-Parisi branch, ε̂(y) = 2/y - 2χ/(e^{y/2}-1), has replicon eigenvalue λ_R > 2(1-2χ)/y² > 0, so it shows no Gardner instability.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-4157

Limits: The reduction to F_n is not rigorous: only leading omitted terms are estimated as vanishing at large d, and continuous full RSB is checked only numerically on discretized profiles. The hard-sphere mapping (χ far below φ̂_d ≈ 4.8068) is heuristic, and the text argues it is not structurally exact. Monte Carlo at d=4,6 agrees with finite-d pinned-branch theory to within about 2% for the listed d=4 runs at χ≤0.37 and d=6 at χ≈0.18, but deviations reach about 6-8% at χ≈0.39-0.40 and 10% in d=2 at χ≈0.41.

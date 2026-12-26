# PC-7796: Subsample finite-size scaling can miss how degree cutoffs grow: analysis, synthetic tests and 17 real network families

For pruned random induced subgraphs (the Serafino et al. protocol), assuming P(K) ≈ CK^-γ on [k_min, 4k_min] with any cutoff well above that window, a leading-order analysis gives d_sub = -1/(γ+1) and d_E,sub = -min(1/(γ+1), 1/2), whether or not the cutoff grows with physical N. A synthetic fixed-cutoff truncated power law (γ=1.5, K_c=1500, k_min=15) passes as strongly scale-free (S=0.93 at N=320,000, d_sub=-0.401) yet overpredicts the 20k→320k tail-moment ratio by 99.2%. Across 17 real longitudinal or multi-size families, subsample-based extrapolation from the early to the largest snapshot has tail-moment errors ranging from -95.4% to +333.8%.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-7796

Limits: The pruned-subsampling exponents are asymptotic results under a local power-law assumption, not exact statements for every graph. Subsample errors are small for some families (-0.7% to +4.5%), and a static no-growth baseline does worse than subsample extrapolation on several growing ones. Several real datasets confound growth with densification or coverage, and the domain classification is based on 3-4 families per domain.

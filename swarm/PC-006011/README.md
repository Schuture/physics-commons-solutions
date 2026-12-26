# PC-6011: 2D scalar elastoplastic models with diffusive stress propagation: partial agreement with overdamped MD yielding exponents

In 2D scalar Picard-type elastoplastic models on periodic lattices (L ≤ 512, uniform thresholds σ_Y = 1, ν₂ = 0.70), compressible overdamped diffusive stress propagation with yielding-rate exponent η = 0.5 (D_T = 4) gives numerically z/d_f = 1.45 from avalanche power spectra and Herschel–Bulkley β = 1.56 ± 0.02, against 2D MD literature values 1.63 and 1.80 ± 0.10; at η = 0, β = 0.98 ± 0.03 versus 1.43 ± 0.04 for instantaneous redistribution. Fits of quasistatic avalanche durations at L = 32 and 64, D_T = 0.25–64 and instantaneous, to T = T_inst(L) + c L^z_d / D_T^α give z_d = 1.94 ± 0.04 and 2.08 ± 0.08 (α ≈ 1.05) for η = 0 and 0.5, suggesting an asymptotic z = 2 rather than the MD value 1.55 ± 0.1.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-6011

Limits: z = 2 is an extrapolation from numerical fits, mainly at L = 32 and 64, not a proof, and the link to the MD value as a pre-asymptotic effect is an interpretation. The results are limited to 2D scalar models, mostly with uniform thresholds; some flow-curve fits have large reduced χ² (7.05 for the η = 0.5 β), and halving the time step shifts the flow stress by about 0.003–0.006.

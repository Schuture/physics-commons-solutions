# PC-3616: Darwin-quasistatic bound Q ≤ μ0·σmax·ω0·R²/π² for non-magnetic lossy resonators in a ball, giving V_min ∝ δ³Q^(3/2)

In the Darwin quasistatic approximation, for a non-magnetic resonator in a ball of radius R with local conductivity σ(r) ≤ σmax, dielectric ε0 ≤ ε'(r) ≤ εmax and bounded loss tangent, with kmax·R ≪ 1, ringing poles satisfy Q ≤ (μ0·σmax·ω0·R²/π²)[1+O(kmax·R)] = (2/π²)(R/δ)²[1+O(kmax·R)], where δ = √(2/(μ0·σmax·ω0)). To leading order this gives V_min ≥ (√2π⁴/3)·δ³·Q_min^(3/2) ≈ 45.919·δ³·Q_min^(3/2); with vacuum insulation the bound is Q ≤ μ0·σmax·ω0·R²/[π²(1−3.56778|k̃0·R|²)] for |k̃0·R| < 0.5294, where k̃0 is the vacuum wavenumber at the complex pole frequency.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-3616

Limits: The bound holds only within the Darwin approximation (radiation and transverse vacuum displacement current neglected), and the divergence-free 1/π² sphere eigenvalue is classical prior work. Near-attainment (99.99% in numerical multilayer-shell dissipation calculations) requires layers much thinner than δ²/R, which can fall below the electron mean free path and is subject to transposition and self-resonance limits. The geometry comparisons are numerical or model-specific benchmarks, not optimality proofs for those shape classes.

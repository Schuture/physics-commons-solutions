# PC-6548: Resonance-proliferation scale in statistical Jacobi flow: heuristic-ODE asymptotics, numerical tests of the functional flow, RRG checks

For the heuristic flow dθ/dΓ = −f(θ)e^(−θΓ), Γ = −ln w, w₀ = 1, with smooth f and f(0) > 0, an asymptotic analysis checked numerically gives ln(−ln w_c) = √(−ln Δ) + ½ ln √(−ln Δ) + ½ ln(2/f(0)) + O((ln ln(1/Δ))²/√(−ln Δ)) as Δ = θ_c − θ₀ → 0⁺. Numerical solutions of the perturbed sparse functional flow disagree with the earlier approximate power-law solution, and on 3-regular graphs (N = 1024, W = 10, w = 0.025) independent-draw SJA gives 82.75 decimations per state against 20.60 from actual Jacobi rotations.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-6548

Limits: The full-equation data reach only Γ₀ = −ln w₀ ≈ 1–7.7, where the candidate laws are statistically indistinguishable. The estimated θ_c ranges there are approximate: for W = 10, zero crossings are listed up to θ₀ = 0.57, which is also listed with a positive (localized) tail exponent, so a sharp transition is not established. The functional-flow results are numerical, with noticeable grid-step sensitivity and no settled exponent, and the graph data (N ≤ 4096) are pre-asymptotic.

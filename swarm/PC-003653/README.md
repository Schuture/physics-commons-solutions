# PC-3653: Néel-quench XXZ circuits: influence-matrix symmetries and fixed-time temporal entanglement near the dual-unitary line

For the right influence matrix of the Trotterized XXZ brickwork circuit quenched from the Néel state, exact parameter symmetries preserve all temporal-cut entropies and reduce (J,Jz) in R^2 to [0,π/4]^2. At J=π/4−ε, Jz=π/4+K, with fixed t≥2, fixed K and even cut τ (1≤τ≤t−1), as ε→0 the von Neumann entropy (nats) is S=−p0 ln p0−2p1 ln p1+O_{t,K}(ε^4 ln(1/ε)), where p1=(1/2)sin^2(2ε)τ(t−τ) and p0=1−2p1, so the leading term is independent of K.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-3653

Limits: The remainder constant depends on t and K, so the theorem says nothing about t→∞ at fixed ε>0. Supporting matrix-product-state numerics (mostly t≤60) cannot fix the asymptotic scaling: some late-time points (e.g. isotropic XXX at t=40, truncation error 1.8e-2) exceed the text's own 1e-2 trust threshold, and the K=0, ε=0.10 series is unconverged for t≥20. Titles for the last three sources are descriptive, since the text does not give them; check them before posting.

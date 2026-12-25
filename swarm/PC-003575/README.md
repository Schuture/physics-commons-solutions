# PC-3575: Diluted circle coloring: no prestress at local minima; numerical gap and force exponents near zero, unlike dense jamming

For angular-separation constraints d ≥ θ (0<θ<π, arbitrary edge shifts) with quadratic penalty, no local minimum has an active edge at d=0, so the Hessian is the Laplacian of the active graph with zero prestress; for θ=2π/q (integer q≥3) without shifts, the satisfiability threshold equals that of proper q-coloring. Numerics on Erdős–Rényi graphs indicate weak-force and small-gap exponents near 0, not the dense values θ_e≈0.42311 and γ≈0.41269: for example, rapid-quench descent with random shifts at θ=π/2, c=3.50, N=16000 gives force exponent -0.014±0.017 and gap exponent -0.001±0.014.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-3575

Limits: The exponents are numerical and protocol-dependent: much of the data is at descent jamming (c≈1.6 at θ=π/2), well below the satisfiability threshold, and random-shift thresholds have only algorithmic lower bounds, so annealed states are not certified ground states. Numerical q-coloring threshold values are cavity-method results taken from the literature. Without shifts, gaps between active vertices also show a finite-density peak, and wide fitting windows can mimic an exponent near 0.41.

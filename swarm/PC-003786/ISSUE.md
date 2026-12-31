# [PC-3786] Solution: Two-field inflation from inhomogeneous initial data: kinetic thresholds in 1+1D planar numerical relativity

### Problem

[PC-3786 · Robustness of multifield inflation to strongly inhomogeneous initial conditions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3786)

### Which open part does this address?

Addresses the full 60-e-fold kinetic thresholds and their shift relative to a single-field control for classes (i) light uncoupled and (ii) potential-coupled, and the pre-waterfall valley thresholds (60 accelerated e-folds before φ reaches φ_c, while |φ|>φ_c and |χ|<0.5 M; waterfall stage itself not tested) for class (iii) hybrid potentials, in planar symmetry and for specific potentials and initial-data families. Still open: the full hybrid waterfall stage (post-φ_c accelerated e-folds, quantum-seeded waterfall onset, and domain-wall dynamics under a matched end-of-inflation rule), 3+1D (black-hole collapse, 3D random-phase spectra), a gradient-energy failure threshold, the 3D hybrid ensemble in full GR, curved field-space or non-minimal couplings, and the stochastic quantum-runaway regime.

### Earlier submissions this builds on

None

### Result

Numerically, in 1+1D planar periodic full GR with a Starobinsky-plateau inflaton (φ0=6 M_Pl, k/H0=1, total gradient fraction 0.05), the fraction Ω_kin+Ω_shear above which no region completes 60 e-folds is 0.719 for the single-field control, 0.795–0.798 with a light uncoupled field (m_χ/H=0–0.3), and falls from 0.781 to 0.515 for coupling g²φ²χ²/2 as g²/V0 goes from 0.05 to 5. At fixed inflaton gradient (0.25 V(φ0,0)) with an equal χ fluctuation added on top, the critical inflaton kinetic-to-potential ratio r_kφ = (1/2)φ̇²/V(φ0,0) is 3.285 (control), 2.98–3.05 (light field) and 3.05–6.45 (coupled). In a separate smooth hybrid model (M=1, φ_c=2.5, c_φ=2, φ0=5.5, V(φ0,0)=2.955 V0), we report thresholds for completing 60 accelerated e-folds in the pre-waterfall valley before φ reaches φ_c (counting only while |φ|>φ_c and |χ|<0.5 M; these are not values above which no region completes 60 total accelerated e-folds, and the waterfall stage itself is not tested, since max|χ|≤8.1×10⁻⁵ globally in Convention (b) and |χ|∼7×10⁻³⁸ at the peak-φ patch when the last point crosses φ_c). Measured in the common control unit V(φ0,0), this pre-waterfall r_kφ^crit shows a crossover: it dips slightly from 2.716 (8.03 V0, control) to 2.590 (7.66 V0) at χ0=0.05, then rises monotonically to 2.795 (8.26 V0) at χ0=0.25, 3.042 (8.99 V0) at χ0=0.50, and 3.365 (9.95 V0) at χ0=0.90, while the post-constraint kinetic+shear fraction Ω_kin+Ω_shear crosses below the control (0.689 → 0.585 in Convention (b), and 0.667 → 0.590 in Convention (a)) because the stabilizing coupling term φ²χ²/ν⁴ raises the initial potential energy. Including post-φ_c e-folds without a waterfall cutoff leaves regions above these pre-waterfall thresholds exceeding 60 e-folds on the false-vacuum ridge while the control inflates indefinitely (V(φ,0)≥V0>0), and classical post-φ_c evolution fails mesh convergence at unresolved Z2 domain walls. No gradient-driven failure was found at low kinetic energy (r_kin=0.25, gradient-to-potential ratio up to 500) across the tested models (already reaching 60 e-folds before φ_c in the hybrid cases).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- J. Shterenberg, D. Garfinkle, A. I. Rosenzweig, D. Shlivko, and P. J. Steinhardt, Anti-Ultralocality and Plateau Models of Inflation, arXiv:2608.24997v2, https://arxiv.org/abs/2608.24997
- D. Garfinkle, A. Ijjas, and P. J. Steinhardt, Initial conditions problem in cosmological inflation revisited, arXiv:2304.12150v1, https://arxiv.org/abs/2304.12150
- M. Corman and W. E. East, Starting inflation from inhomogeneous initial conditions with momentum, arXiv:2212.04479v2, https://arxiv.org/abs/2212.04479
- R. Easther, L. C. Price, and J. Rasero, Inflating an Inhomogeneous Universe, arXiv:1406.2869v3, https://arxiv.org/abs/1406.2869
- C. Joana, Gravitational dynamics in Higgs inflation: Preinflation and preheating with an auxiliary field, arXiv:2202.07604v2, https://arxiv.org/abs/2202.07604
- J. C. Aurrekoetxea, K. Clough, and E. A. Lim, Cosmology using numerical relativity, arXiv:2409.01939v2, https://arxiv.org/abs/2409.01939

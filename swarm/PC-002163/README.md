# PC-002163: Opposite Chiral Responses to Rotation in Effective Models and Lattice QCD

This folder contains the solution text, exact symbolic proofs, bounded-cylinder numerical solver, and reproducible benchmark data for **PC-002163** within a mean-field, spatially uniform 2-flavor Polyakov–Linear-Sigma-Model with quarks (PLSM$_q$) solved under identical causal cylindrical boundary conditions for both real angular velocity $\Omega$ ($|\Omega|R < 1$) and imaginary angular velocity $\Omega_I$ (with full complex SU(3) Polyakov loop $L = re^{i\phi}$).

## Main Results

1. **Finite-$R$ Analyticity Strip, Located Complex Lee–Yang Branch Points, and Global-Minimum $C$-Breaking (Theorem 1):**
   - For fixed $(\sigma, L)$ with $L \in (-1/3, 1)$, $\Omega_{\rm pot}(\sigma, L; T, \Omega)$ is holomorphic and even on $|\operatorname{Re}\Omega| < 1/R$ (natural boundary $\operatorname{Re}\Omega = \pm 1/R$). The followed $C$-even equilibrium branch continues analytically in $w = \Omega^2$ around $\Omega = 0$ with Taylor convergence radius $\Omega_{\rm branch}(R, T) = \min(1/R, |\Omega_{\rm sing}(R, T)|)$, so small-$\Omega_I$ continuation cannot reverse the sign of $dT_{1/2}/d\Omega^2|_0$.
   - Directly locating and Argument-Principle-certifying the nearest principal-sheet Lee–Yang branch point ($g_\sigma = g_L = \det\mathcal{M}_{2\times 2} = 0$) at $T = T_{1/2}$ gives exact Taylor analyticity radii $|\Omega_{\rm LY}|R$ strictly inside $|\Omega|R < 1$, shrinking monotonically across $RT = 0.69 \to 3.94$ from **$0.778$ to $0.198$** ($\kappa_g = 0$) and from **$0.532$ to $0.200$** ($\kappa_g = -20$). Within this 2-flavor PLSM$_q$ model, these complex singularities set the fixed-$T$ Taylor convergence radius (note that the fixed-$T$ Taylor breakdown reported in arXiv:2307.05755, Appendix Fig. 7, is for the quenched pure-gauge Polyakov loop at $\beta = 5.7$, $T \approx 297$ MeV without quarks, and is not explained by the singularities of this quark-coupled model).
   - First-order Takada $C$-breaking transitions of the global minimum occur far outside the unit disk ($\Omega_{I,C}R = 7.87$–$14.90$ at $R = 2$ fm), while the followed $C$-even branch remains smooth and locally stable ($\det\mathcal{M}_{2\times 2} > 0$, $M_{L_i L_i} > 0$) through every onset.

2. **Fixed-Parameter Fermionic No-Go and Coupled Chiral–Polyakov Thresholds for Gluonic $K_{2,g}$ and Total $K_2$ (Theorem 2):**
   - For models whose **quark and meson parameters do not depend on $\Omega$** (with $\Omega$-independent vacuum subtraction and $\sigma$-independent mode spectra: spectral, Dirichlet, massless MIT-bag), $\partial_L \mathcal{I}_g \ge 0$ implies $\partial\sigma/\partial\Omega^2|_0 < 0$ and $dT_{1/2}/d\Omega^2|_0 < 0$ (Corollary 2.1). Models with explicit $\Omega$-dependent quark/meson couplings evade this no-go without a gluonic term (e.g., Nunes et al., PRD 111, 056026 (2025), arXiv:2412.14541), while rotation-dependent Polyakov-loop potentials supplying $\partial_L\mathcal{I}_g < 0$ already obtain catalysis (e.g., Sun et al., PRD 109, 116017 (2024), arXiv:2402.16595).
   - With $\Omega$-independent quark/meson parameters and an added negative gluonic moment of inertia $\mathcal{I}_g = \kappa_g R^2 T^4 L^2$ ($\partial_L\mathcal{I}_g < 0$), coupled Hessian inversion gives strictly ordered deconfinement and chiral thresholds ($\Lambda_d < \Lambda_\chi$) separating Regimes I (joint suppression), II (split response: $dT_d/d\Omega^2 > 0$, $dT_\chi/d\Omega^2 < 0$), and III (simultaneous catalysis).
   - **Gluonic $K_{2,g}$ vs. Total $K_2 = K_{2,g} + K_{2,q}$ at the Chiral Sign-Flip Threshold** (Table 3.1 of `solution.md`; spectral BC, $T_0 = 270$ MeV, normalized by total static PLSM$_q$ pressure $P_0$):
     - **Gluonic part alone:** $K_{2,g}^{\rm crit,\;\chi} \equiv \mathcal{I}_g^{\rm crit,\;\chi}/(P_0 R^2)$ lies between **$-6.12$ and $-5.25$** across $R = 1, 2, 3, 5$ fm ($-6.71$ at $R = 2$ fm, $T_0 = 208$ MeV; $[-6.52, -4.23]$ across all four BCs at $R = 2$ fm).
     - **Quark part:** $K_{2,q} \equiv \mathcal{I}_q/(P_0 R^2)$ lies in **$[+3.65, +7.82]$** ($+3.04$ at $T_0 = 208$ MeV).
     - **Total dimensionless moment of inertia $K_2 = K_{2,g} + K_{2,q}$ at the chiral threshold:** **$-1.61$** at $R = 1$ fm ($-3.67$ at $R = 2$ fm, $T_0 = 208$ MeV) and **positive, $+0.93$, $+1.40$, $+1.70$**, at $R = 2, 3, 5$ fm ($+0.93$ to $+2.21$ across all four BCs at $R = 2$ fm; deconfinement total threshold $K_2^{\rm crit,\;d}$ is positive in every case: $[+1.23, +2.89]$ in Table 3.1 and $[+2.66, +3.13]$ across all four BCs). Chiral catalysis in this fixed-parameter PLSM$_q$ model therefore requires a negative *gluonic* inertia ($K_{2,g} < 0$), not necessarily a negative *total* $K_2$.

## File Inventory

- `solution.md`: Full derivation, proofs, tables, literature comparison, and caveats.
- `result.json`: Structured summary of claims, prior-work comparison, and verification metadata.
- `verify_theorems_symbolic.py`: SymPy exact algebraic proofs of Theorem 1a, Lemma 1a–1e, Theorem 2 gap identity, generalized $\Omega$-dependent parameter response (Nunes et al. arXiv:2412.14541), Sun et al. (arXiv:2402.16595) polarized Polyakov-loop inertia derivative, and Takada $2\pi$-periodicity.
- `plsmq_rot.py`: Numba-accelerated bounded-cylinder PLSM$_q$ solver across four BCs, complex-$L$ SU(3) Weyl alcove, analytic $\Omega = 0$ Hessian and $K_2 = K_{2,g} + K_{2,q}$ decomposition, complex Lee–Yang locator with Argument-Principle certification, and radial mode profiles.
- `continuation_and_fractal.py`: Exact on-axis arXiv:2609.34858 Eq. (77) solver, Chebyshev even-Taylor extractor, and anchored Taylor/Padé continuation routines.
- `run_all.py`: Single-command deterministic offline verification suite generating `results_data.json` (including direct numerical reproductions of Sun et al. arXiv:2402.16595 and Nunes et al. arXiv:2412.14541).
- `results_data.json`: Full machine-readable numerical outputs backing every table in `solution.md`.

## Reproduction

Run the entire symbolic and numerical verification suite offline (single-core, deterministic, zero warnings):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -W always run_all.py
```

To run only the exact symbolic proofs (< 2 seconds):

```bash
python3 -W always verify_theorems_symbolic.py
```

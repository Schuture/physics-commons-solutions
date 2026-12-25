# PC-003818: Convergence and Fluctuation Determinants for Coupled Finite-Temperature Bounces

**Target verdict:** `result` (pending final verifier sign-off; `result.json` not yet written).

## Summary of Results

We address both parts of PC-003818 for smooth finite-temperature potentials $V(\phi)$ with $N \ge 2$ canonically normalized real scalar fields in $d = 3$ Euclidean dimensions, around an isolated $O(3)$-symmetric bounce $\phi_b(r)$ with Morse index $1$:

1. **Part A — Local convergence theorems, failure-mode characterization, and preconditioned remedy for alternating path deformation.**
   - **Theorem 1 (Unconditional Schur-complement positivity for index-1 $O(3)$ bounces):** For any isolated, regular ($|\phi_b'(r)| > 0$ on $(0,\infty)$, $\nabla V(\phi_b(0)) \neq 0$) Morse-index-1 $O(3)$ bounce in $d=3$ with positive-definite false-vacuum Hessian $W_f = \nabla^2 V(\phi_f) \succ 0$, Derrick's scaling vector $v(r) = r\phi_b'(r)$ lies purely in the tangent bundle $\mathcal{V}_t$ and satisfies $\langle v, \mathcal{H}_{tt} v\rangle = -2K = -3S_3 < 0$. By Courant–Fischer interlacing and Weyl's essential-spectrum theorem, the tangential Hessian $\mathcal{H}_{tt}$ has *exactly* one negative eigenvalue and is boundedly invertible ($0 \notin \sigma(\mathcal{H}_{tt})$), and the Schur complement $S_\perp = \mathcal{H}_{\perp\perp} - \mathcal{H}_{\perp t}\mathcal{H}_{tt}^{-1}\mathcal{H}_{t\perp}$ is strictly positive definite with a uniform spectral gap $\lambda_{\min}(S_\perp) > 0$.
   - **Corollary (Single-step iteration $T_1(\alpha) = I - \alpha S_\perp$):** In the $L^2_{\rm rad}(r^2 dr)$ normal-graph discretization, alternating an exact 1D tangential bounce solve with a single explicit normal step of size $\alpha$ converges locally if and only if $0 < \alpha < 2/\Lambda_{\max}(S_\perp)$. Because $S_\perp = -\Delta_r + \text{lower order}$ is an unbounded 2nd-order elliptic operator, $\Lambda_{\max}(S_\perp) = \Theta(h^{-2})$ and $\alpha_{\rm crit} = \Theta(h^2)$ on a radial mesh of spacing $h$ (CFL stiffness failure).
   - **Theorem 2 ($m$-step inner loop & $T_\infty$):** Holding the 1D profile fixed for $m$ inner normal steps gives $T_m(\alpha) = (I - \alpha\mathcal{H}_{\perp\perp})^m + [I - (I - \alpha\mathcal{H}_{\perp\perp})^m] T_\infty$ with $T_\infty = I - \mathcal{H}_{\perp\perp}^{-1} S_\perp$. When $\mathcal{H}_{\perp\perp} \succ 0$, every eigenvalue of $T_\infty$ is strictly less than $+1$, and $\rho(T_\infty) < 1$ if and only if $2\mathcal{H}_{\perp\perp} - S_\perp = \mathcal{H}_{\perp\perp} + \mathcal{H}_{\perp t}\mathcal{H}_{tt}^{-1}\mathcal{H}_{t\perp} \succ 0$. An explicit $2\times 2$ block counterexample demonstrates that $n_-(\mathcal{H})=1, \mathcal{H}_{\perp\perp} \succ 0, S_\perp \succ 0$ does *not* by itself guarantee $\rho(T_\infty) < 1$.
   - **Four characterized failure modes:** (i) CFL step-size/stiffness instability ($\alpha \ge 2/\Lambda_{\max}(S_\perp) = \Theta(h^2)$), demonstrated numerically on `M1_curved` (matching predicted $\rho$ to $\le 0.001$), `M3_stiff` ($m_2 = 6.0$, $N_r = 40\text{--}320$), and an actual arc-length spline implementation of `2305.02357` Eq. (3.68); (ii) critical slowing down ($\lambda_2(\mathcal{H})\to 0^+ \implies \rho(T_\infty)\to 1^-$) and unconditional divergence for all $\alpha > 0$ at index-$\ge 2$ saddles ($n_-(\mathcal{H})\ge 2 \implies \lambda_1(S_\perp) < 0$), demonstrated on a curvature-softened circular-arc family; (iii) invariant-subspace / binormal trapping on `Z2ThreeFieldTrap` (planar $z=0$ saddle has $S_3 = 12.91055$, $n_-(\mathcal{H})=2$, vs. true $z\neq 0$ bounce $S_3 = 12.24197$, $n_-(\mathcal{H})=1$, with unstable-eigenvector growth rate matching $1 - \alpha\lambda_1(S_\perp) = 1.00144658$ to $3\times 10^{-11}$); (iv) interior turning-point / stagnation singularity ($\dot x_b(r_*)=0$).
   - **Theorem 3 (Mesh-independent Sobolev-preconditioned remedy):** Replacing the explicit step by $u_\perp \leftarrow u_\perp - \alpha M^{-1} S_\perp u_\perp$ with $M = -\Delta_r + W_{\perp,f}$ makes $M^{-1/2} S_\perp M^{-1/2}$ a self-adjoint compact perturbation of $I$ (essential spectrum $\{1\}$), yielding a mesh-independent condition number and convergence rate. On `M3_stiff` ($m_2=6.0$), across an $8\times$ mesh refinement $N_r = 40 \to 320$, explicit $\alpha = 0.005$ fails for $N_r \ge 160$, whereas $M = -\Delta_r + m_2^2 I$ holds $\kappa = 1.044$ and converges to $10^{-12}$ in **5 iterations at every mesh size**; generic $M = -\Delta_r + 1.5^2 I$ keeps $\kappa \le 15.46$ (saturating as $h\to 0$).

2. **Part B — Numerically controlled coupled-channel $d=3$ functional determinant ratio.**
   - We implement a coupled-channel matrix Gel'fand–Yaglom (GY) solver for arbitrary $N \ge 1$ canonically normalized real scalars in $d=3$ with non-commuting Hessian $W(r) = \nabla^2_\phi V(\phi_b(r))$, combining:
     - Overflow-scaled matrix GY ODE $T_\ell' = V_\ell$, $V_\ell' = \Delta W T_\ell + [W_f, T_\ell] - 2 V_\ell D(r)$ using an exact continued-fraction Bessel ratio (no underflow/NaN at large $\ell$, small $r$);
     - Exact $\ell=0$ conjugate-point counting (verifying Morse index $1$);
     - Exact **coupled-channel $\ell=1$ translational zero-mode removal** via the perturbed ODE $(-d^2/dr^2 + 2/r^2 + W) z_1 = -\alpha u_0(r)$ with row-scaled asymptotic matrix $A_{ab}(r) = T_{ab}(r) f_b(r)/f_a(r)$ (algebraically exact for arbitrary mass ratios $m_a$ with no matching radius $r_{\rm match}$; float64 conditioning requires $m_{\max} < 2 m_{\min}$ or moderate $R_{\max}$ — see caveat below), cross-checked against a Wronskian-integral formula (when $m_{\max} < 2 m_{\min}$), against finite $\epsilon$-shift $\epsilon^{-1}\det(\mathcal{O}_1+\epsilon I)/\det(\mathcal{O}_{1,f})$, and against coupled Fredholm zero-mode extraction;
     - UV-finite $d=3$ $\overline{\text{MS}}$ partial-wave sum with exact $O(\bar l^{-1})$ and $O(\bar l^{-3})$ WKB subtractions (retaining the crucial $-2 I_1$ term from $\ell=0,1$ and the exact analytic $-\frac{1}{4} I_2\,\zeta(2,5/2)$ tail, giving $O(\bar l^{-4})$ residual convergence).
   - Validated against: (i) exact 3D 1-loop Feynman tadpole + bubble diagrams (rel. diff $3.5\times 10^{-6}$ at $m=1.0$); (ii) the analytic $d=3$ thin-wall limit of Ivanov–Matteini–Nemevšek–Ubaldi (`arXiv:2202.04498` Eq. (2.2) and Eq. (6.9)): $\Delta^2 \cdot \frac{1}{2}\ln|\det'/\det_{\rm FV}| \to (20+9\ln 3)/54 \approx 0.553472$, giving $0.531058$ ($\Delta=0.10$), $0.540245$ ($\Delta=0.08$), $0.546811$ ($\Delta=0.06$); (iii) exact factorization & $SO(2)$-rotation invariance (`M5_rotated` vs `M5_decoupled`: $|{\Delta\ln|\det'|}| = 2.96\times 10^{-12}$; factorization `M6+v` vs `M5_dec`: $9.89\times 10^{-11}$); (iv) two independent continuum/discrete methods on genuinely non-commuting curved bounces: arbitrary-precision `mpmath` (`dps=50`, rel. diff $1.3\times 10^{-7}$–$2.6\times 10^{-6}$), coupled Birman–Schwinger/Fredholm determinant with $O(M^{-2})$ Richardson extrapolation (rel. diff $1.9\times 10^{-6}$–$3.2\times 10^{-5}$), and finite-ball symmetric block-tridiagonal FD $\mathrm{LDL}^T$ with $O(h^2)$ Richardson extrapolation (rel. diff $3.2\times 10^{-7}$–$4.8\times 10^{-4}$).
   - Evaluated on three genuinely non-commuting curved finite-$T$ bounces:
     - **`M1_curved`** ($N=2$, $m_1=1.0, m_2=1.5$, $\max\|[W(r_1),W(r_2)]\|_F = 7.64$):
       $\ln|\det'/\det_f| = 15.231900$ at $\ell_{\max}=140$ ($15.231859 \pm 0.000005$ with $O(\bar l^{-4})$ tail estimate),
       $\mathcal{D} = |\det'/\det_f|^{-1/2} = (4.92543 \pm 0.00002)\times 10^{-4}$ (collective-coordinate factor $(S_3/(2\pi T))^{3/2} = 2.058328\,T^{-3/2}$ reported separately).
     - **`M2_strong_bend`** ($N=2$, $m_1=1.0, m_2=1.2$, $\max\|[W(r_1),W(r_2)]\|_F = 2.22$):
       $\ln|\det'/\det_f| = 30.908183$ ($\ell_{\max}=80$), $\mathcal{D} = 1.942555\times 10^{-7}$ (tail at $\ell=80$: $-1.75\times 10^{-5}$).
     - **`M4_three_field`** ($N=3$, $m=(1.0, 1.35, 1.7)$, $\max\|[W(r_1),W(r_2)]\|_F = 5.55$):
       $\ln|\det'/\det_f| = 18.783931$ ($\ell_{\max}=80$), $\mathcal{D} = 8.339140\times 10^{-5}$ (tail at $\ell=80$: $-1.74\times 10^{-5}$).
   - Comparison with the naive pointwise-diagonalized ("adiabatic") approximation on `M1_curved` shows quantitative error ($R_0$: $+0.99\%$; $\ell\ge 2$ log-det: $-0.0429$, i.e. $\approx 2.2\%$ in $\mathcal{D}$) *and* qualitative breakdown in $\ell=1$, where eigenvector rotation is ignored and the exact translational zero mode is destroyed (spurious negative eigenvalue $R_1^{\rm adiab} = (-6.44\times 10^{-4}, +1.289)$).

---

## Closest Prior Results and Novelty

Papers opened and checked directly:
- **Athron, Balázs, Fowlie, Morris, Wu** (`arXiv:2305.02357`, Prog. Part. Nucl. Phys. 135 (2024) 104094), Sec. 3.4.1 Eq. (3.65)–(3.69) and Sec. 3.5: gives the heuristic CosmoTransitions update (note the sign typo between Eq. (3.65) and Eq. (3.68), detailed below) and cites `BubbleDet`; no convergence proof or coupled multi-field $d=3$ determinant.
- **Wainwright** (`arXiv:1109.4189`, Comput. Phys. Commun. 183 (2012) 2006), Sec. 2.2: introduces path deformation with a heuristic step-size reversal remark; no theorem or spectral condition.
- **Dunne & Min** (`arXiv:hep-th/0511156`): foundational numerical GY + zero-mode extraction prescription for single-field $d=4$ false-vacuum decay prefactors (whose matrix perturbation analogue underlies our `z_1`-ODE zero-mode removal).
- **Ekstedt, Gould, Hirvonen** (`arXiv:2308.15652`, *BubbleDet*, JHEP 12 (2023) 056): implements scalar GY + WKB + $\overline{\text{MS}}$ regularization, explicitly restricted to factorizable/diagonalizable fluctuations around a single coordinate-dependent background field.
- **Kierkla, Schicho, Świeżewska, Tenkanen, van de Vis** (`arXiv:2503.13597`, *Finite-temperature bubble nucleation with shifting scale hierarchies*, Mar 2025): Appendix D.2 reviews the $2k\times 2k$ matrix Forman theorem (Eqs. (D.18)–(D.20)) and Appendix D.3 applies it to the $d=3$ Goldstone–vector mixing sector around a single-scalar bounce $v_3(r)$ in $R_\xi$ gauge; does *not* address coupled non-commuting multi-scalar bounce trajectories, path-deformation convergence, or coupled $\ell=1$ translational zero-mode removal.
- **Searle & Balázs** (`arXiv:2608.30115`, v2 Oct 2026), Sec. 3.1 p. 5: explicitly notes `BubbleDet` cannot treat multi-field bounces with multiple coordinate-dependent scalars.
- **Hua & Zhu** (`arXiv:2501.15236`, *VacuumTunneling*, Jan 2025): extends shooting and path deformation to field-dependent $Z(\phi)$ in Mathematica; no convergence proof or multi-field determinant.
- **Kannagi, Singh, Vempati** (`arXiv:2606.17485`, Jun 2026): endpoint-safe Fourier sine-mode variational preconditioner in JAX for CosmoTransitions/FindBounce; no convergence theorem and no functional determinants.
- **Chigusa, Moroi, Shoji** (`arXiv:2007.14124`, JHEP 11 (2020) 006): closest prior work on multi-field fluctuation determinants — handles $d=4$ zero-temperature gauge-theory multi-field bounces (gauge invariance, gauge/translational zero modes, $d=4$ renormalization). Does *not* treat finite-temperature $d=3$ scalar determinants, WKB-accelerated $d=3$ $\ell$-sums, or path-deformation convergence.
- **Ekstedt** (`arXiv:2104.11804`, EPJC 82 (2022) 173): finite-$T$ bubble nucleation via derivative expansion and Forman/GY (singlet/triplet models); does not prove path-deformation convergence or publish a coupled non-commuting multi-field $d=3$ matrix GY + Fredholm/FD cross-validation suite.
- **Ivanov, Matteini, Nemevšek, Ubaldi** (`arXiv:2202.04498`, v5 Apr 2025): analytic single-field thin-wall decay rate in general $D$ (used here as our exact $D=3$ benchmark, Eqs. (2.2) and (6.9)).
- **Matteini, Nemevšek, Shoji, Ubaldi** (`arXiv:2404.17632`, *False Vacuum Decay Rate From Thin To Thick Walls*, Apr 2024): abstract checked; single real scalar polynomial potential up to $\phi^4$ in $D=3,4$.
- **Baratella, Nemevšek, Shoji, Trailović, Ubaldi** (`arXiv:2502.15878`, v2 Apr 2025): Feynman-diagram regularization prescription in $D=4$ (Footnote 3 states the matrix GY ratio formula; Outlook pp. 38–39 explicitly leaves $D=3$ finite-$T$ to future work).
- **Shoji & Yamaguchi** (`arXiv:2511.05950`, *Symmetry of Bounce Solutions at Finite Temperature*, Nov 2025): abstract checked; rigorous proof of $O(D-1)$ symmetry and monotonicity of the least-action finite-$T$ scalar bounce.
- **Wang & Bian** (`arXiv:2601.13008`, *Vacuum Decay Rate in D-dimensional Electroweak theories*, Jan 2026): abstract checked; functional-determinant framework for scalar/fermion/gauge fluctuations in $D=4$ SMEFT and its $D=3$ thermal counterpart.
- **Fadakar, Pimentel, Tafreshi** (`arXiv:2607.24923`, Jul 2026): abstract checked; diagrammatic proof of scalar GY via the Feynman Tree Theorem, not multi-field convergence/determinants.
- **Nemevšek, Plešec, Ubaldi** (`arXiv:2612.37789`, *False Vacuum Decay in D Dimensions: Higher Orders in the Thin Wall Expansion*, Dec 2026): abstract checked; higher-order single-scalar thin-wall expansion in general $D$ via Mellin transform.

**What is new here:** (1) The exact Derrick/Courant–Fischer proof of unconditional Schur-complement positivity $S_\perp \succ 0$ and the exact spectral-radius theorems for $T_1(\alpha)$, $T_m(\alpha)$, $T_\infty$, and Sobolev-preconditioned path deformation, validated against nonlinear alternating iterations and actual failure modes; (2) the self-contained, overflow-safe coupled-channel $d=3$ matrix GY solver with exact $z_1$-ODE translational zero-mode extraction (algebraically exact for arbitrary mass ratios; float64 caveat noted for $m_{\max}>2m_{\min}$), $O(\bar l^{-3})$ trace-WKB acceleration, and three-way independent verification (`mpmath` + Birman–Schwinger/Fredholm + block-tridiagonal FD $\mathrm{LDL}^T$) on genuinely non-commuting $N=2$ and $N=3$ finite-$T$ bounces.

---

## Part A: Exact Analysis of Path Deformation

### Setup and Linearization

Consider $V \in C^3(\mathbb{R}^N)$ with $V(\phi_f) = 0$, $\nabla V(\phi_f) = 0$, and $W_f = \nabla^2 V(\phi_f) \succ 0$ ($m_{\min}^2 = \lambda_{\min}(W_f) > 0$). Let $\phi_b \in C^3([0,\infty); \mathbb{R}^N)$ be an isolated $O(3)$-symmetric bounce solving
$$R[\phi_b] \equiv -\phi_b''(r) - \frac{2}{r}\phi_b'(r) + \nabla V(\phi_b(r)) = 0, \qquad \phi_b'(0) = 0, \qquad \lim_{r\to\infty}\phi_b(r) = \phi_f.$$
Assume:
- **(A1) Regularity (no interior turning/stagnation point):** $|\phi_b'(r)| > 0$ for all $r \in (0,\infty)$ and $\nabla V(\phi_b(0)) \neq 0$, so $\hat e_t(r) \equiv \phi_b'(r)/|\phi_b'(r)|$ extends to a $C^2_b([0,\infty); S^{N-1})$ field (since $\phi_b'(r) = \frac{1}{3}\nabla V(\phi_b(0))r + O(r^3)$ near $0$; as $r\to\infty$, the leading asymptotic term $\phi_b(r)-\phi_f \sim c_\infty r^{-1} e^{-m_1 r}$ with $c_\infty \neq 0$ lies in the smallest-mass eigenspace of $W_f$ — whether simple or degenerate, any nonzero vector in that eigenspace is an eigenvector $\hat e_\infty$ of $W_f$ — and if $m_2 \ge 2 m_1$, nonlinear forcing $O(r^{-2} e^{-2 m_1 r})$ remains exponentially subleading to $r^{-1} e^{-m_1 r}$, so $\hat e_t(r)\to\hat e_\infty$ with $\hat e_t', \hat e_t''$ decaying exponentially).
- **(A2) Isolated Morse-index-1 saddle:** The self-adjoint operator $\mathcal{H} = -\Delta_r + \nabla^2 V(\phi_b(r))$ on $L^2_{\rm rad}((0,\infty), r^2 dr; \mathbb{R}^N)$ (domain $H^2_{\rm rad}$, where $r=0$ is limit-point in $d=3$ and $\sigma_{\rm ess}(\mathcal{H}) = [m_{\min}^2, \infty)$) satisfies $\lambda_1(\mathcal{H}) < 0 < \lambda_2(\mathcal{H})$.

In a tubular neighborhood of $\Gamma_b = \{\phi_b(r)\}$, write a deformed path as a normal graph $\gamma(r) = \phi_b(r) + u_\perp(r)$ with $u_\perp(r)\cdot\hat e_t(r) = 0$, and a field configuration along $\gamma$ as $\phi(r) = \phi_b(r) + u_\perp(r) + \delta x(r)\,\hat e_t(r)$ (plus $O(2)$). Let $P_t(r) = \hat e_t(r)\hat e_t(r)^T$ and $P_\perp(r) = I - P_t(r)$ decompose $L^2_{\rm rad} = \mathcal{V}_t \oplus \mathcal{V}_\perp$, yielding the symmetric block form
$$\mathcal{H} = \begin{pmatrix}\mathcal{H}_{tt} & \mathcal{H}_{t\perp}\\ \mathcal{H}_{\perp t} & \mathcal{H}_{\perp\perp}\end{pmatrix}, \qquad (\mathcal{H}_{tt} f)(r) = -f'' - \frac{2}{r}f' + \big(\hat e_t^T \nabla^2 V(\phi_b)\hat e_t + |\hat e_t'(r)|^2\big) f.$$
Because $R[\phi_b] = 0$, the first-order variation of the tangential equation $\hat e_t[\gamma]\cdot R[\phi] = 0$ simplifies to $\mathcal{H}_{tt}\delta x + \mathcal{H}_{t\perp} u_\perp = 0$ (the $\delta\hat e_t \cdot R[\phi_b]$ term vanishes identically). Likewise, the linearized normal residual is $\Pi_\perp R[\phi] = \mathcal{H}_{\perp t}\delta x + \mathcal{H}_{\perp\perp} u_\perp$. *(Sign note on `2305.02357`: Eq. (3.65) writes $\dot x^2|d^2\phi/dx^2| = (\nabla\cdot\hat e_n) V(\phi) + F_n(x)$, so $F_n = \dot x^2|d^2\phi/dx^2| - \hat e_n\cdot\nabla V = -\Pi_n R[\phi]$, making Eq. (3.68)'s $-f(\cdots)F_n$ the opposite sign of descent; in contrast, `1109.4189` Sec. 2.2 pushes along $+\vec N = -\Pi_\perp R[\phi]$. Our code uses $F_n = \nabla V - \dot x^2\phi_{xx} = +\Pi_\perp R[\phi]$, so $\Delta\phi_\perp = -\alpha F_n = -\alpha\,\Pi_\perp R[\phi]$ descends properly.)*

### Theorem 1 (Unconditional Positivity of $S_\perp$ and Single-Step Convergence)

Under **(A1)–(A2)**, $\mathcal{H}_{tt}$ has exactly one negative eigenvalue, $0 \notin \sigma(\mathcal{H}_{tt})$, and the Schur complement
$$S_\perp \equiv \mathcal{H}_{\perp\perp} - \mathcal{H}_{\perp t}\mathcal{H}_{tt}^{-1}\mathcal{H}_{t\perp}$$
is self-adjoint on $\mathcal{V}_\perp$ and strictly positive definite with uniform spectral gap $\lambda_{\min}(S_\perp) > 0$.

**Proof.**
1. *Derrick test vector in $\mathcal{V}_t$:* Set $v(r) = r\phi_b'(r) = (r|\phi_b'(r)|)\hat e_t(r)$. By (A1), $v \in H^1_{\rm rad} \cap \mathcal{V}_t$ (near $0$, $r|\phi_b'(r)| = O(r^2)$ smoothly; as $r\to\infty$, $v$ decays as $e^{-m_1 r}$). Rescaling $\phi_\lambda(r) = \phi_b(\lambda r)$ yields $S_3[\phi_\lambda] = \lambda^{-1} K + \lambda^{-3} U$ with $K = 2\pi\int_0^\infty r^2|\phi_b'|^2 dr > 0$ and $U = 4\pi\int_0^\infty r^2 V(\phi_b)\,dr$. Stationarity $\frac{d}{d\lambda}S_3|_{\lambda=1} = -K - 3U = 0$ gives $U = -K/3$ and $S_3 = \frac{2}{3}K$, and differentiating twice using $\delta S_3[\phi_b]=0$ gives
   $$\langle v, \mathcal{H}_{tt} v\rangle = \langle v, \mathcal{H} v\rangle = \left.\frac{d^2}{d\lambda^2} S_3[\phi_\lambda]\right|_{\lambda=1} = 2K + 12U = -2K = -3S_3 < 0.$$
   Hence $\lambda_1(\mathcal{H}_{tt}) < 0$.
2. *Invertibility of $\mathcal{H}_{tt}$:* Writing $\mu_k$ for the $k$-th Courant–Fischer min-max value (so $\mu_k = \lambda_k$ whenever $\mu_k < \inf\sigma_{\rm ess}$), restricting to the closed subspace $\mathcal{V}_t \subset L^2_{\rm rad}$ gives $\mu_2(\mathcal{H}_{tt}) \ge \mu_2(\mathcal{H}) = \lambda_2(\mathcal{H}) > 0$ (covering the case where $\mathcal{H}_{tt}$ has no second discrete eigenvalue below $\sigma_{\rm ess}$). Therefore $\mathcal{H}_{tt}$ has Morse index $1$ and $0 \notin \sigma(\mathcal{H}_{tt})$.
3. *Strict positivity of $S_\perp$:* Since $\hat e_t \in C^2_b$ with $\hat e_t', \hat e_t''$ decaying exponentially and $P_t W_f P_\perp \to 0$ (as $\hat e_\infty$ is an eigenvector of $W_f$), $P_t, P_\perp$ preserve $H^2_{\rm rad}$ and $\mathcal{H}_{t\perp}$ is exponentially localized. For any nonzero $u_\perp \in H^2_{\rm rad}\cap\mathcal{V}_\perp$, let $w = u_\perp - \mathcal{H}_{tt}^{-1}\mathcal{H}_{t\perp} u_\perp \in H^2_{\rm rad}$. Then $P_t\mathcal{H} w = 0$ and $\langle u_\perp, S_\perp u_\perp\rangle = \langle w, \mathcal{H} w\rangle$. Let $\psi_{1,t}\in\mathcal{V}_t$ be the negative eigenfunction of $\mathcal{H}_{tt}$; then $\langle \psi_{1,t}, \mathcal{H} w\rangle = 0$ and $\mathrm{span}\{\psi_{1,t}, w\}$ is $2$-dimensional (since $w$ has nonzero $u_\perp$-component). If $\langle u_\perp, S_\perp u_\perp\rangle \le 0$, then for all $(a,b)\neq (0,0)$, $\langle a\psi_{1,t}+bw, \mathcal{H}(a\psi_{1,t}+bw)\rangle = |a|^2\lambda_1(\mathcal{H}_{tt})\|\psi_{1,t}\|^2 + |b|^2\langle u_\perp, S_\perp u_\perp\rangle \le 0$, implying $\lambda_2(\mathcal{H}) \le 0$ by min-max, contradicting (A2). Thus $\langle u_\perp, S_\perp u_\perp\rangle > 0$.
4. *Uniform spectral gap:* Choosing a smooth orthogonal frame $U(r)\in O(N)$ parallel-transporting $\hat e_\infty$ to $\hat e_t(r)$ from $\infty$ with $U(r) - I, U', U''$ decaying exponentially maps $\mathcal{V}_\perp$ unitarily to the fixed constant subspace $\hat e_\infty^\perp$ and conjugates $\mathcal{H}_{\perp\perp}$ to $-\Delta_r + P_{\perp,\infty} W_f P_{\perp,\infty}$ plus an exponentially decaying relative perturbation (whose first-order connection term vanishes smoothly at $r=0$ since $\hat e_t' = O(r)$). By Weyl's theorem, $\sigma_{\rm ess}(\mathcal{H}_{\perp\perp}) = [\lambda_{\min}(P_{\perp,\infty} W_f P_{\perp,\infty}), \infty) \subset [m_{\min}^2, \infty)$. Moreover, $\mathcal{H}_{\perp t} f = -2\hat e_t' f' - \big(P_\perp \hat e_t'' + \frac{2}{r}\hat e_t'\big) f + P_\perp W \hat e_t f$ is first-order with smooth exponentially decaying coefficients (noting $\frac{2}{r}\hat e_t' = O(1)$ as $r\to 0$ because $\hat e_t'(r)=O(r)$), so for sufficiently large $c>0$, $\mathcal{H}_{t\perp}(\mathcal{H}_{\perp\perp}+c)^{-1}$ is compact by Rellich–Kondrachov on bounded balls plus exponential tail decay, while $\mathcal{H}_{\perp t}\mathcal{H}_{tt}^{-1}$ is bounded. Hence $\mathcal{H}_{\perp t}\mathcal{H}_{tt}^{-1}\mathcal{H}_{t\perp}$ is relatively compact with respect to $\mathcal{H}_{\perp\perp}$, giving $\sigma_{\rm ess}(S_\perp) = \sigma_{\rm ess}(\mathcal{H}_{\perp\perp}) \subset [m_{\min}^2, \infty)$. Below $m_{\min}^2 > 0$ the spectrum is purely discrete, and since every eigenvalue is positive, $\lambda_{\min}(S_\perp) > 0$. $\square$

**Corollary (Single-step update $m=1$).** Eliminating $\delta x = -\mathcal{H}_{tt}^{-1}\mathcal{H}_{t\perp} u_\perp$ yields the linearized map
$$u_\perp^{(k+1)} = T_1(\alpha)\, u_\perp^{(k)}, \qquad T_1(\alpha) = I - \alpha S_\perp.$$
On any symmetric discretization with $S_\perp \succ 0$, $\rho(T_1(\alpha)) < 1 \iff 0 < \alpha < \alpha_{\rm crit} \equiv 2/\Lambda_{\max}(S_\perp)$, with optimal $\alpha_* = 2/(\Lambda_{\min}+\Lambda_{\max})$ and $\rho_* = (\kappa-1)/(\kappa+1)$. Since $\Lambda_{\max}(S_\perp) = \Theta(h^{-2})$ as the mesh spacing $h \to 0$, $\alpha_{\rm crit} = \Theta(h^2)$ and $\rho_* = 1 - \Theta(h^2)$.

### Theorem 2 ($m$-Step Inner Deformation Loop & $T_\infty$)

Holding $\delta x^{(k)} = -\mathcal{H}_{tt}^{-1}\mathcal{H}_{t\perp} u_\perp^{(k)}$ fixed while performing $m \ge 1$ normal updates $u_\perp^{(k,j+1)} = u_\perp^{(k,j)} - \alpha(\mathcal{H}_{\perp\perp} u_\perp^{(k,j)} + \mathcal{H}_{\perp t}\delta x^{(k)})$ (matching the structure of `1109.4189` Sec. 2.2) yields
$$T_m(\alpha) = (I - \alpha\mathcal{H}_{\perp\perp})^m + \big[I - (I - \alpha\mathcal{H}_{\perp\perp})^m\big] T_\infty, \qquad T_\infty = I - \mathcal{H}_{\perp\perp}^{-1} S_\perp = \mathcal{H}_{\perp\perp}^{-1}\mathcal{H}_{\perp t}\mathcal{H}_{tt}^{-1}\mathcal{H}_{t\perp}$$
(when $\mathcal{H}_{\perp\perp}$ is invertible). If $\mathcal{H}_{\perp\perp} \succ 0$ and $\alpha < 2/\Lambda_{\max}(\mathcal{H}_{\perp\perp})$, then as $m\to\infty$, $T_m(\alpha)\to T_\infty$. Under **(A1)–(A2)** and $\mathcal{H}_{\perp\perp} \succ 0$:
1. Every eigenvalue of $T_\infty$ is real (since $T_\infty$ is similar to $I - \mathcal{H}_{\perp\perp}^{-1/2} S_\perp \mathcal{H}_{\perp\perp}^{-1/2}$) and satisfies $\lambda(T_\infty) < +1$ (since $S_\perp \succ 0$).
2. $\rho(T_\infty) < 1$ if and only if $\lambda_{\min}(T_\infty) > -1$, equivalently $2\mathcal{H}_{\perp\perp} - S_\perp = \mathcal{H}_{\perp\perp} + \mathcal{H}_{\perp t}\mathcal{H}_{tt}^{-1}\mathcal{H}_{t\perp} \succ 0$.
3. **Algebraic counterexample ($2\times 2$):** Taking $\mathcal{H} = \begin{pmatrix}-a & c\\ c & b\end{pmatrix}$ with $a=b=1, c=1.5$ gives $\mathrm{eigs}(\mathcal{H}) = \{\pm\sqrt{13}/2\}$ (Morse index 1), $\mathcal{H}_{tt}=-1 < 0$, $\mathcal{H}_{\perp\perp}=+1 > 0$, $S_\perp = 3.25 > 0$, yet $2\mathcal{H}_{\perp\perp} - S_\perp = -1.25 < 0$ and $T_\infty = -2.25$ (oscillatory divergence for the inner-converged loop, whereas $T_1(\alpha)$ converges for $0 < \alpha < 2/3.25 = 0.61538$).

*Remark on $L^2(dx)$ vs $L^2(r^2 dr)$ weighting:* In `2305.02357` Eq. (3.68), the pointwise normal residual $F_\perp(r) = (\Pi_\perp R)(r)$ is applied in arc-length coordinates $x$ rather than $L^2(r^2 dr)$. On a finite grid, changing inner product multiplies $S_\perp$ on the left by a positive weight matrix $\mathcal{W}^{-1} = \mathrm{diag}(\dot x_b/r^2)$, preserving sign of eigenvalues by Sylvester's law of inertia, while spline-differentiating $\phi_{xx}$ in $x$-space can further amplify high-frequency errors near $r=0$ (observed explicitly below).

### Theorem 3 (Sobolev-Preconditioned Remedy)

For $M = -\Delta_r + \mu^2 I$ ($\mu > 0$) or $M = -\Delta_r + W_{\perp,f}$ (where $W_{\perp,f} = P_{\perp,\infty} W_f P_{\perp,\infty}$ is the asymptotic transverse false-vacuum mass matrix), the preconditioned iteration
$$u_\perp^{(k+1)} = u_\perp^{(k)} - \alpha M^{-1} S_\perp u_\perp^{(k)}$$
has iteration operator similar to $I - \alpha \tilde S_\perp$ with $\tilde S_\perp = M^{-1/2} S_\perp M^{-1/2}$. Because $\tilde S_\perp$ is bounded, self-adjoint, strictly positive definite (by Theorem 1), and a compact perturbation of a bounded multiplication operator with essential spectrum $\{1\}$ (for $M = -\Delta_r + W_{\perp,f}$) or contained in $\bigcup_a [\min(1, m_a^2/\mu^2), \max(1, m_a^2/\mu^2)]$ (for scalar $\mu$), the condition number $\kappa(M^{-1} S_\perp)$ is finite and *independent of mesh spacing $h$ as $h\to 0$*. Each application of $M^{-1}$ requires only $O(N_r)$ tridiagonal solves per normal component.

### Numerical Verification of Part A (`results_partA.json`, `results_extra.json`)

**1. Exact verification of Theorems 1 & 2 on `M1_curved`** ($V = \frac{1}{2}m_1^2 x^2 + \frac{1}{2}m_2^2 y^2 - \frac{a_1}{3}x^3 - \frac{a_2}{3}y^3 - c_1 x^2 y - c_2 x y^2 + \frac{\lambda_1}{4}x^4 + \frac{\lambda_2}{4}y^4 + \frac{\lambda_{12}}{2}x^2 y^2$ with $m_1=1.0, m_2=1.5, a_1=1.8, a_2=0.8, c_1=1.2, c_2=0.2, \lambda_1=\lambda_2=0.5, \lambda_{12}=0.2$; FVM grid $N_r=120, R_{\max}=14.0$, exact discrete basepoint refined to machine precision):
- Spectrum: $n_-(\mathcal{H}) = 1$ ($\lambda_1=-1.769361, \lambda_2=0.844375$), $n_-(\mathcal{H}_{tt})=1$ ($\lambda_1=-1.766247, \lambda_2=0.864027$), $n_-(\mathcal{H}_{\perp\perp})=0$ ($\lambda_1=2.296216$), $n_-(S_\perp)=0$ ($\lambda_1=2.286881, \Lambda_{\max}=359.4960$), $\alpha_{\rm crit} = 0.0055633$, $\rho(T_\infty)=0.014991$ ($T_\infty\in [-5.6\times 10^{-16}, 0.014991]$), Derrick check $\langle v, \mathcal{H} v\rangle = -30.4726$ vs $-2K = -30.4969$ ($O(h^2)$ FVM difference).

| Step $\alpha / \alpha_{\rm crit}$ | $\alpha$ | $\rho_{\rm pred}(T_1(\alpha))$ | $\rho_{\rm emp}$ (nonlinear) | Converged ($10^{-12}$) | Iters |
|---:|---:|---:|---:|:---:|---:|
| 0.25 | 0.001391 | 0.99682 | 0.99615 | False (slow) | 400 |
| 0.50 | 0.002782 | 0.99364 | 0.99281 | False (slow) | 400 |
| 0.85 | 0.004729 | 0.98919 | 0.98828 | False (slow) | 400 |
| 0.98 | 0.005452 | 0.98753 | 0.98666 | False (slow) | 400 |
| **1.03** | **0.005730** | **1.06000** | **925.58** (blowup) | False | 190 |
| **1.10** | **0.006120** | **1.20000** | **2464.27** (blowup) | False | 66 |

Inner-loop sweep at $\alpha = 0.85\,\alpha_{\rm crit}$:

| $m_{\rm inner}$ | $\rho_{\rm pred}(T_m)$ | $\rho_{\rm emp}$ (nonlinear) | Converged | Iters |
|:---:|---:|---:|:---:|---:|
| 1 | 0.98919 | 0.98828 | False (400 cap) | 400 |
| 3 | 0.96791 | 0.96774 | False (400 cap) | 400 |
| 10 | 0.89699 | — (hit tol; tail ratios 0.89688) | **True** | 145 |
| $\infty$ (exact inner) | 0.01499 | 0.01463 | **True** | **4** |

*(The `0.0` recorded in `results_partA.json` for `m_inner=10` occurred only because its final 8 iterates fell below the `10*tol` rate-window filter; measuring just prior to `tol` gives tail ratios `0.89688` vs predicted `0.89699`. Similarly, extending the `alpha=0.98*alpha_crit` run to 1200 iterations reaches `0.98749` vs predicted `0.98753`.)*

In the actual arc-length spline-reparameterized CosmoTransitions-style loop (using $F_n = \nabla V - \dot x^2\phi_{xx}$, $N_r=120, N_x=70$, $R_{\max}=14.0$), initial steps decrease error ($0.278\to 0.276\to 0.274\to 0.271$ at $f=0.004$, $\alpha_{\rm Eq.3.68}=0.00162$), but high-frequency spline $\phi_{xx}$ errors grow rapidly even below the $r$-space $\alpha_{\rm crit}=0.00556$: at $f=0.004$, $\max|\phi_{xx}|$ spikes $3.56\to 17.90\to 80.11$ across iterations 2–4, collapsing the clipped 1D Newton solve to the trivial false vacuum $\phi\equiv 0$ ($x_r = L_{\rm cur}$, $\mathrm{err} = \|\phi_b\|_{L^2} = 1.634905$) on iteration 5, where it remains flat through iteration 80; at $f=0.008, 0.012, 0.020, 0.050$, errors blow up to $\approx 50$ in $3\text{--}5$ iterations.

**2. Failure Mode (i) — CFL stiffness vs. Theorem 3 Sobolev preconditioning on `M3_stiff`** ($m_1=1.0, m_2=6.0, a_1=2.4, c_1=2.5, \lambda_1=\lambda_2=0.5, \lambda_{12}=0.2$; $R_{\max}=14.0$):

| $N_r$ | $h$ | $\Lambda_{\max}(S_\perp)$ | $\alpha_{\rm crit}$ | $\alpha_{\rm crit}/h^2$ | Explicit $\alpha=0.005$ conv? | $\kappa(M_{\mu=1.5}^{-1}S_\perp)$ | Iters ($M_{\mu=1.5}$) | $\kappa(M_{W_f}^{-1}S_\perp)$ | Iters ($M_{W_f}$) |
|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|
| 40 | 0.3500 | 77.59 | $2.578\times 10^{-2}$ | 0.2104 | True | 8.439 | 71 | **1.0437** | **5** |
| 80 | 0.1750 | 196.28 | $1.019\times 10^{-2}$ | 0.3327 | True | 12.799 | 111 | **1.0440** | **5** |
| 160 | 0.0875 | 670.24 | $2.984\times 10^{-3}$ | 0.3897 | **False** | 14.833 | 132 | **1.0441** | **5** |
| 240 | 0.0583 | 1460.05 | $1.370\times 10^{-3}$ | 0.4026 | **False** | 15.290 | 137 | **1.0441** | **5** |
| 320 | 0.0438 | 2565.77 | $7.795\times 10^{-4}$ | 0.4072 | **False** | 15.457 | 139 | **1.0441** | **5** |

Notice $\alpha_{\rm crit}/h^2$ saturates monotonically at $\approx 0.41$ while $\kappa(M_{W_f}^{-1} S_\perp) = 1.0441$ to 4 digits across an $8\times$ refinement and converges to $10^{-12}$ in exactly **5 iterations**.

**3. Failure Mode (ii) — Critical slowing down and index-2 unconditional divergence** (exact 1D-reduced circular-arc 2-field family, $V_1(s) = \frac{1}{2}s^2 - 0.8 s^3 + 0.125 s^4$, arc radius $R_{\rm arc}=1.3$, $V_{\perp\perp}(s)=6.0 - \mu^2 e^{-((s-0.8)/0.6)^2}$, $N_r=120, R_{\max}=14.0$):
- As $\mu$ increases from $0$ to $2.5$ ($n_-(\mathcal{H})=1$): $\lambda_2(\mathcal{H}) = 0.518 \to 0.431 \to 0.194 \to 0.059$, $\lambda_1(S_\perp) = 4.534 \to 0.260$, and $\rho(T_\infty) = 0.393 \to 0.473 \to 0.720 \to 0.902$ (critical slowing down approaching $+1$).
- Crossing the bifurcation at $\mu = 2.6\text{--}3.2$ ($n_-(\mathcal{H})=2$): $\lambda_2(\mathcal{H}) = -0.030 \to -0.861$, $\lambda_1(S_\perp) = -0.123 \to -2.827 < 0$ (unconditional divergence of $T_1(\alpha)$ for *all* $\alpha > 0$), and $T_\infty$ pole-crosses when $\lambda_1(\mathcal{H}_{\perp\perp})$ turns negative ($\mu=3.0$: $\lambda_1(\mathcal{H}_{\perp\perp})=+0.182, T_{\infty,\max}=10.027$; $\mu=3.2$: $\lambda_1(\mathcal{H}_{\perp\perp})=-0.818, T_{\infty,\min}=-2.076$).
- Note on Theorem 2 smooth-bounce search: in all tested *smooth* index-1 2-field bounces (`M1_curved`, `M4_three_field`, circular-arc sweep, localized bend, Gaussian-hill detour, canyon), we found $\lambda_{\min}(T_\infty) \approx 0$ (e.g. $-5.6\times 10^{-16}$ on `M1_curved`, $-8.4\times 10^{-10}$ on `M4_three_field`), because the positive tangential modes strongly dominated the negative-mode coupling $H_{\perp t} v_1$ inside $T_\infty$. Thus the $2\times 2$ block counterexample ($T_\infty = -2.25$) proves the algebraic possibility is *not* ruled out by Morse index 1 alone, while whether a smooth $C^\infty$ $O(3)$ bounce realizes $2\mathcal{H}_{\perp\perp} - S_\perp \not\succ 0$ remains open.

**4. Failure Mode (iii) — 3-field $\mathbb{Z}_2$ invariant-subspace / binormal trapping (`Z2ThreeFieldTrap`, $g_z = 2.0$):**
- Planar ($z=0$) stationary solution: $\phi_0 = (1.8999, 0.5650, 0)$, $S_3 = 12.910552$, **$n_-(\mathcal{H}) = 2$** ($\lambda_{1,2}(\mathcal{H}) = -1.3160, -0.7262$), $\lambda_1(S_\perp) = -0.726169$. By exact $\mathbb{Z}_2$ parity $g_z(x,y,0) \equiv 0$, any path initialized in $z=0$ stays trapped forever on this higher-action saddle (even if Eq. (3.69) binormal updates are enabled).
- True $\mathbb{Z}_2$-breaking bounce: $\phi_0 = (2.0770, 0.5090, 1.0617)$, $S_3 = 12.241973$ ($\Delta S_3 = 0.668579$ lower!), **$n_-(\mathcal{H}) = 1$** ($\lambda_{1,2}(\mathcal{H}) = -3.7632, +0.3623$), $\lambda_1(S_\perp) = +0.987649 > 0$.
- Perturbing the planar saddle along its unstable eigenvector (100.0% in the $z$-direction) at $\alpha = 0.25\,\alpha_{\rm crit} = 1.992075\times 10^{-3}$ gives empirical growth rate **`1.001446582702`**, matching predicted $1 - \alpha\lambda_1(S_\perp) =$ **`1.001446582730`** to $2.8\times 10^{-11}$.

**5. Failure Mode (iv) — Interior turning-point stagnation:** If $|\phi_b'(r_*)| = 0$ at an interior radius $r_* > 0$, the unit tangent $\hat e_t = \phi_b'/|\phi_b'|$ loses regularity (or reverses) and the linearized tangent perturbation $\delta\hat e_t = \dot x_b^{-1} P_\perp u_\perp'$ diverges as $|r - r_*|^{-1}$, breaking normal-graph/arc-length coordinates and requiring a non-arc-length solver (e.g. direct $r$-space damped Newton/BVP collocation).

**6. 3-field curved bounce spectrum (`M4_three_field`):** $n_-(\mathcal{H}) = 1$ ($\lambda_1=-1.4287, \lambda_2=0.8209$), $n_-(\mathcal{H}_{tt})=1$ ($\lambda_1=-1.4258$), $n_-(S_\perp)=0$ ($\lambda_1=1.8720, \Lambda_{\max}=251.90$), $\rho(T_\infty)=0.01249$ (note $T_{\infty,\min}=-8.366\times 10^{-10}$ was independently verified via symmetric $\mathcal{H}_{\perp\perp}^{-1/2} S_\perp \mathcal{H}_{\perp\perp}^{-1/2}$ to be a genuine tiny negative eigenvalue from weak negative-mode coupling, not roundoff), $\kappa(M_{\mu=1.5}^{-1}S_\perp) = 1.7635$.

---

## Part B: Controlled Coupled-Channel $d=3$ Functional Determinant

### Formulation (`coupled_det.py`)

In the eigenbasis of $W_f = U_f\,\mathrm{diag}(m_1^2,\dots,m_N^2)\,U_f^T$ ($m_a > 0$), setting $\Psi = r\Phi$ yields the Schrödinger-form partial-wave operator $\tilde{\mathcal{O}}_\ell = -\partial_r^2 + \frac{\ell(\ell+1)}{r^2} + W(r)$ with degeneracy $2\ell+1$.

1. **Overflow-scaled matrix Gel'fand–Yaglom ODE:** With free basis $F_\ell(r) = \mathrm{diag}(f_a(r))$, $f_a(r) = m_a r i_\ell(m_a r) = \sqrt{\frac{\pi m_a r}{2}} I_{\ell+1/2}(m_a r)$, the ratio matrix $T_\ell(r) = \widehat Y_\ell(r) F_\ell(r)^{-1}$ (where $\widehat Y_\ell(r) \sim \mathrm{diag}(m_a^{\ell+1})\frac{r^{\ell+1}}{(2\ell+1)!!}$ as $r\to 0$) satisfies
   $$T_\ell' = V_\ell, \qquad V_\ell' = \Delta W(r) T_\ell + [W_f, T_\ell] - 2 V_\ell D(r), \qquad T_\ell(0) = I_N,\; V_\ell(0) = 0,$$
   giving $R_\ell = \det T_\ell(\infty)$. Here $D_a(r) = f_a'(r)/f_a(r) = m_a\big((\ell+1)/(m_a r) + I_{\ell+3/2}(m_a r)/I_{\ell+1/2}(m_a r)\big)$ is evaluated using `scipy.special.ive` for $m_a r \ge 0.75(\ell+1.5)$ and the exact continued fraction $I_{\nu+1}(x)/I_\nu(x) = x/[2(\nu+1)+x^2/(2(\nu+2)+\cdots)]$ otherwise, eliminating float64 underflow at large $\ell$ and small $r$.
2. **Morse index check ($\ell=0$):** Conjugate points (sign changes of $\det T_0(r)$ on $(0, R_{\max})$) equal the negative-eigenvalue count of $\tilde{\mathcal{O}}_0$, cross-checked against Sylvester's inertia from symmetric block-tridiagonal FD $\mathrm{LDL}^T$.
3. **Exact coupled-channel $\ell=1$ translational zero-mode removal:** The exact normalizable zero mode is $u_0(r) = r U_f^T \phi_b'(r) = \widehat Y_1(r) c$ with $c = \mathrm{diag}(m_a^{-2}) U_f^T \nabla V(\phi_b(0))$. Letting $\alpha = 1/\|c\|$, $v_1 = c/\|c\|$, and completing to $Q = [v_1,\dots,v_N]\in O(N)$, the first-order $\epsilon$-perturbed column obeys $(-\partial_r^2 + 2/r^2 + W) z_1 = -\alpha u_0(r)$, $z_1(r) = O(r^4)$ (cf. the scalar perturbation treatment of `hep-th/0511156`). Integrating $s_a = z_{1,a}/f_a(r)$ to $\gamma = s(\infty)$ and row-scaling $A_{ab}(r) = T_{1,ab}(r) f_b(r)/f_a(r)$ to form $M_\perp = (A(\infty) Q)[:, 1:]$ yields the *algebraically exact, $r_{\rm match}$-free* formula:
   $$R_1' \equiv \lim_{\epsilon\to 0}\frac{1}{\epsilon}\frac{\det(\tilde{\mathcal{O}}_1 + \epsilon I_N)}{\det\tilde{\mathcal{O}}_{1,f}} = \det(Q)\,\det[\gamma, M_\perp].$$
   *(Float64 conditioning caveat: when $m_{\max} > 2 m_{\min}$, the off-diagonal coupling $\Delta W_{ab} u_{0,b} \sim e^{-2 m_{\min} r}$ forces the `gamma` entry to grow as $e^{(m_{\max}-2m_{\min})r}$; an independent verifier test on `PolyTwoField(m1=1.0, m2=2.6, a1=2.0, c1=1.0, c2=0.3, l1=l2=0.5, l12=0.2)` confirms `gamma[0]` grows $-0.55 \to -104.76$ over $R_{\max}=10\text{--}20$, leaving the determinant steady at $0.067995$ on $R_{\max}=12\text{--}18$ vs Fredholm $0.06783$ ($M=280$) before cancellation degrades `R1_raw` to $6\times 10^{-7}$ at $R_{\max}=20$. Thus float64 reliability requires $m_{\max} < 2 m_{\min}$, moderate $R_{\max}$, Fredholm, or arbitrary-precision `mpmath`.)* When $m_{\max} < 2 m_{\min}$, we also verify this against the exact Wronskian-integral formula $w_a = -\int_0^\infty f_a(r)(\Delta W u_0)_a\,dr$, $R_{1,w}' = \frac{\|u_0\|^2}{\|c\|\|w\|^2}\det(Q)\det[w, M_\perp]$, plus the identities $w\cdot\gamma = \alpha\|u_0\|^2$ and $w^T M_\perp = 0$.
4. **UV-finite $d=3$ $\overline{\text{MS}}$ partial-wave sum:** In pure 3D scalar theory there is no one-loop $1/\epsilon$ pole or counterterm (`2202.04498` Sec. 6). With $\bar l = \ell + \frac{1}{2}$, $\sum_{\ell=0}^\infty (2\ell+1)/(2\bar l) = \zeta(0,1/2) = 0$ in dimensional regularization, so isolating $\ell=0,1$ retains $-2 I_1$. Adding and subtracting the $O(\bar l^{-3})$ trace-WKB term (whose exact analytic tail uses $\zeta(2, 5/2) = \frac{\pi^2}{2} - \frac{40}{9}$) gives
   $$\ln\left|\frac{\det'\mathcal{O}}{\det\mathcal{O}_f}\right| = \ln|R_0| + 3\ln|R_1'| - 2 I_1 - \frac{I_2}{4}\left(\frac{\pi^2}{2} - \frac{40}{9}\right) + \sum_{\ell=2}^{\ell_{\max}} (2\ell+1)\left(\ln R_\ell - \frac{I_1}{2\bar l} + \frac{I_2}{8\bar l^3}\right),$$
   with $I_1 = \int_0^\infty r\,\mathrm{tr}(W-W_f)\,dr$, $I_2 = \int_0^\infty r^3\,\mathrm{tr}(W^2 - W_f^2)\,dr$, and residual terms decaying as $O(\bar l^{-4})$. The collective-coordinate factor $(S_3/(2\pi T))^{3/2}$ and dynamical factor $\sqrt{|\lambda_-|}/(2\pi)$ are reported separately from $\mathcal{D} \equiv |\det'/\det_f|^{-1/2}$.
5. **Two independent cross-check solvers:**
   - **Coupled-channel Birman–Schwinger / Fredholm determinant** $\det(I + G_{\ell,f}\Delta W)$ via composite Gauss–Legendre Nyström quadrature, where $g_{\ell,a}(r,r') = \sqrt{rr'} I_{\ell+1/2}(m_a r_<) K_{\ell+1/2}(m_a r_>)$ decays exponentially (zero $e^{(m_i-m_j)r}$ growth for unequal masses!). Zero-mode removal at $\ell=1$ uses the exact perturbation identity $R_1' = \frac{\|u_0\|^2}{-\langle u_0,\Delta W u_0\rangle}\prod_{\lambda_j\neq 0}\lambda_j$.
   - **Finite-ball symmetric block-tridiagonal FD $\mathrm{LDL}^T$** on $r_j = jh$ ($j=1\dots N_r$), giving both the determinant ratio and the exact Sylvester Morse-index count (and lowest eigenvalues $\lambda_-$).
   - **Arbitrary-precision `mpmath` (`dps=50`)** integration of the matrix GY ODE at $\ell=0,2,5$ (immune to float64 $e^{(m_i-m_j)r}$ cancellation).

### Benchmarks and Validation (`results_partB.json`, `results_extra.json`)

**1. 3D 1-loop Feynman tadpole + bubble check** ($\Delta W(r) = 10^{-3} e^{-(r/2)^2}$, confirming $-2I_1$ and zero missing $O(\epsilon/\epsilon)$ finite piece in $\overline{\text{MS}}$):
- $m=1.0, \ell_{\max}=80$: GY $\frac{1}{2}\ln(\det/\det_f) = -0.0017726084$ vs exact tadpole + bubble $= -0.0017726022$ (abs. diff $6.26\times 10^{-9}$, rel. diff $3.53\times 10^{-6}$; omitting $-2I_1$ would shift by $+0.001000$, i.e. $56\%$).
- $m=2.5, \ell_{\max}=100$: GY $= -0.0044313438$ vs exact $= -0.0044311967$ (rel. diff $3.32\times 10^{-5}$).

**2. Analytic $D=3$ thin-wall limit (`2202.04498` Eqs. (2.2) and (6.9), target $(20+9\ln 3)/54 = 0.55347242$ for $\Delta^2\cdot\frac{1}{2}\ln|\det'/\det_{\rm FV}|$):**

| $\Delta$ | $R_{\rm TW}$ | $S_3$ (num) | $S_3^{\rm TW}$ | $\ell_{\max}$ | $\Delta^2\cdot\frac{1}{2}\ln|\det'/\det_{\rm FV}|$ | Rel. diff vs leading |
|---:|---:|---:|---:|---:|---:|---:|
| 0.10 | 6.667 | 96.9255 | 124.1123 | 80 | 0.531058 | $-4.05\%$ |
| 0.08 | 8.333 | 167.0906 | 193.9255 | 100 | 0.540245 | $-2.39\%$ |
| 0.06 | 11.111 | 318.1620 | 344.7564 | 133 | 0.546811 | $-1.20\%$ |

**3. Exact 1-field, decoupled 2-field, and $SO(2)$-rotated ($\theta = 0.73$ rad) invariance:**
- `M6_single` ($m=1, a=2.4, \lambda=0.5$): $S_3 = 11.6832800106$ (virial $3.65\times 10^{-15}$), $R_0 = -0.0511466459$ (1 zero), $R_1' = +0.0632923531$ ($R_{1,w}' = +0.0632923531$, rel. diff $4.4\times 10^{-10}$), $\ln|\det'/\det_f| = 21.5415633715$.
- `M5_decoupled` ($m_2=1.4, g_{\rm portal}=0.6$): $\ln|\det'/\det_f| = 18.0489072518$ (`M6_single` + independent $v$-scalar $= 18.0489072519$, diff $9.89\times 10^{-11}$).
- `M5_rotated` ($\theta=0.73$ rad, dense off-diagonal $W(r)$): $R_0 = -0.0920430853$, $R_1' = +0.0947876426$, $\ln|\det'/\det_f| = 18.0489072518$ — **invariance diff $= 2.96\times 10^{-12}$** (ortho err $1.66\times 10^{-11}$).

**4. Primary curved non-commuting 2-field bounce (`M1_curved`):**
$S_3 = 10.1669249125$ (virial $-1.75\times 10^{-15}$), $\phi_0 = (1.73082034, 0.75405472)$, $\max\|[W(r_1),W(r_2)]\|_F = 7.6388$, $\|u_0\|^2 = 2.4271745338$ vs Derrick $3S_3/(4\pi) = 2.4271745338$, $I_1 = -11.02941465$, $I_2 = -57.64719052$, 1 zero crossing at $\ell=0$, $R_0 = -0.0955001048$, $R_1' = +0.0740972607$ ($R_{1,\rm raw} = 5.59\times 10^{-12}$; $R_{1,w}' = +0.0740971309$, Wronskian err $6.26\times 10^{-7}$, ortho err $6.42\times 10^{-7}$). Lowest FD ($N_r=400, R_{\max}=16$) eigenvalues: $\ell=0$: $(-1.76930, +0.84436, +1.07295)$; $\ell=1$: $(-3.57\times 10^{-4}, +1.07342, +1.21629)$.

**Non-commuting trace-WKB $I_2$ check:** $-8\bar l^3(\ln R_\ell - I_1/(2\bar l)) = -48.16$ ($\ell=10$), $-54.67$ ($20$), $-56.84$ ($40$), $-57.28$ ($60$), $-57.44$ ($80$), $-57.51$ ($100$, rel. err $0.23\%$) $\to -57.6472 = I_2$, confirming no commutator term enters at $O(\bar l^{-3})$.

**Cross-check table on `M1_curved`:**

| $\ell$ | GY (float64) | `mpmath` `dps=50` (rel. diff) | Fredholm $O(M^{-2})$ Rich. (rel. diff) | FD $\mathrm{LDL}^T$ $O(h^2)$ Rich. (rel. diff) |
|---:|---:|---:|---:|---:|
| 0 | $-0.0955001050$ | $-0.0954998532$ ($2.6\times 10^{-6}$, $n=400$) | $-0.0955031641$ ($3.2\times 10^{-5}$) | $-0.0955001349$ ($3.2\times 10^{-7}$) |
| 1 ($R_1'$) | $+0.0740972607$ | *(see $\epsilon$-shift below)* | $+0.0740971180$ ($1.9\times 10^{-6}$) | — |
| 2 | $+0.1160220483$ | $+0.1160220637$ ($1.3\times 10^{-7}$, $n=600$) | $+0.1160206144$ ($1.2\times 10^{-5}$) | $+0.1160458179$ ($2.0\times 10^{-4}$) |
| 5 | $+0.3764130285$ | $+0.3764132920$ ($7.0\times 10^{-7}$, $n=1000$) | $+0.3764095892$ ($9.1\times 10^{-6}$) | $+0.3765947908$ ($4.8\times 10^{-4}$) |

*(Note: in `results_partB.json`, fixed-step `n=200` RK4 in `mpmath` had a step-stability error of $0.95\%$ at $\ell=5$; `results_extra.json` resolves this cleanly with `n=1000`, matching float64 to $7.0\times 10^{-7}$.)*

Finite $\epsilon$-shift check on $R_1'$ (`M1_curved`, $R_{\max}=22$): $\epsilon = 10^{-4}\to 0.0742215$, $10^{-5}\to 0.0741097$, $10^{-6}\to 0.0740990$, $10^{-7}\to 0.0741001$ (diff vs exact $z_1$-ODE: $1.24\times 10^{-4} \to 1.25\times 10^{-5} \to 1.75\times 10^{-6} \to 2.86\times 10^{-6}$, roundoff onset near $10^{-7}$).

**Convergence tables for `M1_curved`:**

*Partial-wave cutoff $\ell_{\max}$ (WKB1 only vs WKB1+WKB2, $R_{\max}=22$, `rtol=1e-11`):*

| $\ell_{\max}$ | $\ln|\det'/\det_f|$ (WKB1) | $\ln|\det'/\det_f|$ (WKB1+WKB2) | $\mathcal{D}$ (WKB1+WKB2) | Last term $\mathrm{rem}_\ell$ |
|---:|---:|---:|---:|---:|
| 10 | 13.995253 | 15.304517 | — | $-2.15\times 10^{-2}$ |
| 20 | 14.557345 | 15.243492 | — | $-1.77\times 10^{-3}$ |
| 40 | 14.881991 | 15.233481 | — | $-1.23\times 10^{-4}$ |
| 60 | 14.996102 | 15.232356 | — | $-2.51\times 10^{-5}$ |
| 80 | 15.054151 | 15.232072 | — | $-8.05\times 10^{-6}$ |
| 100 | 15.089279 | 15.231969 | $4.925155\times 10^{-4}$ | $-3.32\times 10^{-6}$ |
| 120 | — | 15.231923 | $4.925268\times 10^{-4}$ | $-1.61\times 10^{-6}$ |
| **140** | — | **15.231900** | **$4.925326\times 10^{-4}$** | **$-8.71\times 10^{-7}$** |
| $\infty$ (tail est.) | — | $15.231859$ | $4.925427\times 10^{-4}$ | — |

The ratios $\mathrm{rem}_{100}/\mathrm{rem}_{120} = 2.065$ vs $(120.5/100.5)^4 = 2.067$ and $\mathrm{rem}_{120}/\mathrm{rem}_{140} = 1.847$ vs $(140.5/120.5)^4 = 1.848$ confirm the exact $O(\bar l^{-4})$ tail; the estimated tail beyond $\ell=140$ is $-4.08\times 10^{-5}$ (and from $\ell=100$, $-1.11\times 10^{-4}$, giving $15.231858$ vs $15.231859$, agreement $1.1\times 10^{-6}$).

*$R_{\max}$ convergence ($\ell_{\max}=60$, bounce re-solved at each $R_{\max}$):* $12\to 15.2322047$, $16\to 15.2323439$, $20\to 15.2323553$, $24\to 15.2323557$, $28\to 15.2323557$ (stable to $1.2\times 10^{-8}$ past $R_{\max}=24$).

*ODE tolerance convergence ($\ell_{\max}=60, R_{\max}=22$):* $(10^{-6},10^{-8})\to 15.231369$, $(10^{-8},10^{-10})\to 15.232359$, $(10^{-10},10^{-12})\to 15.2323557$, $(10^{-12},10^{-14})\to 15.2323556$ (stable to $2.3\times 10^{-8}$).

**Comparison vs naive adiabatic (pointwise-diagonalized) approximation on `M1_curved`:** $R_0^{\rm adiab}=-0.096445$ ($+0.99\%$), $\ln\det_{\ell\ge 2}^{\rm adiab} = 3.285974$ vs exact $3.328898$ ($\Delta = -0.0429$, $\approx 2.2\%$ shift in $\mathcal{D}$), and $\ell=1$ loses its exact zero mode ($R_1^{\rm adiab} = (-6.44\times 10^{-4}, +1.289)$).

**5. Additional curved non-commuting benchmarks (`M2_strong_bend` and 3-field `M4_three_field`):**

| Model | $N$ | $S_3$ | $\max\|[W,W']\|_F$ | $R_0^{\rm GY}$ vs $R_0^{\rm Fred}$ | $R_1'^{\rm GY}$ vs $R_1^{\epsilon=10^{-6}}$ | $\ln|\det'/\det_f|$ ($\ell_{\max}=80$) | $\mathcal{D}$ | Coll. coord $(S_3/2\pi)^{3/2}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `M2_strong_bend` | 2 | 8.442794 | 2.221 | $-0.021698$ vs $-0.021688$ | $+0.033559$ vs $+0.033560$ | 30.908183 | $1.94255\times 10^{-7}$ | 1.55761 |
| `M4_three_field` | 3 | 12.499653 | 5.546 | $-0.088105$ vs $-0.087839$ | $+0.081980$ vs $+0.081982$ | 18.783931 | $8.33914\times 10^{-5}$ | 2.80593 |

In `M4_three_field`, the Wronskian identity holds to $3.57\times 10^{-8}$ ($R_{1,w}' = +0.081980048$ vs $R_1' = +0.081980058$), orthogonality error is $6.89\times 10^{-8}$, Derrick norm matches to $4\times 10^{-15}$, and Morse index $= 1$; independently, $R_0$ was verified against `mpmath` (`dps=50, n=400`, rel. diff $2.25\times 10^{-6}$) and Fredholm Richardson ($M=392$, rel. diff $5.47\times 10^{-5}$). Note that with $\ell_{\max}=80$, the estimated $O(\bar l^{-4})$ tails beyond $\ell=80$ are $-4.69\times 10^{-4}$ (`M2_strong_bend`, last term $-1.75\times 10^{-5}$) and $-4.66\times 10^{-4}$ (`M4_three_field`, last term $-1.74\times 10^{-5}$).

*(On `M1_curved`, quoting the full thermal prefactor at $T=1$ gives $A(T)/T^4 = (\sqrt{|\lambda_-|}/2\pi)(S_3/2\pi)^{3/2}\mathcal{D} = 2.146\times 10^{-4}$ using $\ell_{\max}=100$; with $\ell_{\max}\to\infty$ extrapolation, $2.1462\times 10^{-4}$.)*

---

## Weakest Step and What Remains Open

- **Weakest step:** In **Part A**, Theorems 1 and 2 are proved for the exact $L^2_{\rm rad}(r^2 dr)$ normal-graph operator with exact 1D tangential solves, whereas CosmoTransitions Eq. (3.68) uses spline-interpolated arc-length coordinates $x$ and a scalar heuristic $\alpha$ (with an additional sign discrepancy in `2305.02357` Eq. (3.65)/(3.68)); as our `cosmo_eq368` test shows, spline $\phi_{xx}$ spikes collapse the 1D Newton solve to the trivial vacuum even below the $r$-space $\alpha_{\rm crit}$. In **Part B**, the float64 matrix GY ODE $V_\ell' = \Delta W T_\ell + [W_f, T_\ell] - 2 V_\ell D(r)$ contains the growing commutator term $e^{(m_{\max}-m_{\min}) r}$, and the float64 $z_1$-ODE zero-mode extraction develops $e^{(m_{\max}-2m_{\min}) r}$ cancellation in `gamma` when $m_{\max} > 2 m_{\min}$; both are safe for our primary models ($m_{\max}/m_{\min} \le 1.7$, $R_{\max}\le 28$, verified by `mpmath` and Fredholm), while large mass hierarchies require either the Fredholm solver, sector-by-sector invariant embedding, or arbitrary-precision `mpmath`.
- **Still open:**
  1. Global (non-local) convergence basin characterization for path deformation from an arbitrary starting path far from $\Gamma_b$.
  2. Whether any *smooth* $C^\infty$ index-1 $O(3)$ bounce (rather than our $2\times 2$ block counterexample) violates $2\mathcal{H}_{\perp\perp} - S_\perp \succ 0$.
  3. Gauge-boson / Goldstone derivative mixing and fermion determinants in $d=3$ coupled multi-field bounces, and field-dependent kinetic metric $Z_{ij}(\phi)$ (cf. `2501.15236`).
  4. Automated adaptive sector/invariant-embedding coupled-channel GY for extreme mass hierarchies $m_{\max}/m_{\min} \gg 1$ and thin-wall coupled bounces ($\Delta \ll 1$).
  5. Exact $O(\bar l^{-5})$ coupled WKB subtraction to avoid $\ell_{\max} \sim 140$ in thick/thin-wall transitions.

---

## Files and Reproduction

All code and generated data live in `submission/PC-003818/`:
- `potentials.py`: smooth benchmark potentials (`M1_curved`, `M2_strong_bend`, `M3_stiff`, `M4_three_field`, `M5_decoupled`, `M5_rotated`, `M6_single`, `ThinWallQuartic`, `Z2ThreeFieldTrap`).
- `coupled_det.py`: adaptive singular `solve_bvp` bounce solver, continued-fraction Bessel ratio, overflow-scaled matrix GY ODE, exact $z_1$-ODE & Wronskian-integral $\ell=1$ zero-mode removal, `mpmath` verifier, coupled Birman–Schwinger/Fredholm solver, finite-ball block-tridiagonal FD $\mathrm{LDL}^T$, and $d=3$ WKB-subtracted determinant sum.
- `path_deform_analysis.py`: FVM Hessian block decomposition, Theorems 1–3 spectral checks, nonlinear alternating iterations, arc-length Eq. (3.68) test, mesh-refinement CFL & Sobolev preconditioning sweep, circular-arc bifurcation sweep, $2\times 2$ counterexample, and 3-field $\mathbb{Z}_2$ trap.
- `run_all.py`: main reproduction driver (supports `--partB-only`; generates `results_partA.json` [~53s] and `results_partB.json` [~27.6 min single-threaded]).
- `extra_checks.py`: targeted `mpmath` (`n=400,600,1000`), `M1_curved` $\ell_{\max}=120,140$ tail check, and `Z2` eigenvector-seeded growth check (generates `results_extra.json` [~2.1 min]).
- `reproduce.sh`: runs `run_all.py` and `extra_checks.py` with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`.
- `results_partA.json`, `results_partB.json`, `results_extra.json`: full numerical output tables.

Exact reproduction command:
```bash
bash submission/PC-003818/reproduce.sh
```

# PC-003789: Physically Controlled, Constraint-Satisfying Initial Data for Inhomogeneous Cosmology

**Units and conventions:** $G = c = 1$ ($\kappa = 8\pi$), spacetime signature $(-,+,+,+)$, spatial hypersurface $\Sigma = \mathbb{T}^3 = [0, 2\pi)^3$ with unit normal $n_\mu = (-\alpha, 0, 0, 0)$, $n^\mu = (\alpha^{-1}, -\alpha^{-1}\beta^i)$, extrinsic curvature $K_{ij} = -\frac{1}{2}\mathcal{L}_n \gamma_{ij}$ (so $K < 0$ is expanding, $H_{\rm loc} = -K/3$), and canonical real scalar field $\phi$ with potential $V(\phi)$ and normal momentum $\Pi \equiv n^\mu \nabla_\mu \phi$.

---

## Executive Summary

We answer all three parts of PC-003789 for a single canonical real scalar field $(\phi, \Pi, V)$ on the periodic 3-torus $\mathbb{T}^3$:

1. **General non-conformally-flat periodic solver ([solver_3d.py](file://solver_3d.py), [run_3d_experiments.py](file://run_3d_experiments.py)):** We formulate and implement a 3D Fourier pseudospectral solver supporting **both** non-conformally-flat CTT (prescribing $K$, solving for $(\psi, W^i)$) and non-conformally-flat CTTK (prescribing $\psi > 0$, solving algebraically for $K = \pm\sqrt{\cdots}$ and iteratively for $W^i$) via matrix-free Newton–GMRES with a metric-weighted symmetric $3\times 3$ constant-mode block preconditioner. The solver accepts independently prescribed $(\phi(\mathbf{x}), \Pi(\mathbf{x}), V(\phi))$ (including nonzero net momentum in all three directions $\langle S_i \rangle \neq 0$ and optional winding shift-symmetric scalars), an arbitrary smooth periodic unit-determinant conformal metric $\bar\gamma_{ij}(\mathbf{x}) = \exp(H(\mathbf{x}))$ (breaking all three translational Killing vectors so $\operatorname{CKV}(\mathbb{T}^3, \bar\gamma) = \{0\}$), and a genuinely transverse-traceless tensor $\bar{A}_{\mathrm{TT}}^{ij}$ produced by covariant York projection ($\bar\gamma_{ij}\bar{A}_{\mathrm{TT}}^{ij} = 0$, $\bar{D}_j\bar{A}_{\mathrm{TT}}^{ij} = 0$ to $\le 5.6\times 10^{-13}$). Across $N = 9, 13, 17, 21, 25$ (with $N=25$ one resolution beyond $N=21$, i.e. $62{,}500$ unknowns in CTT), both physical ADM constraints—reconstructed from $(\gamma_{ij}, K_{ij})$ without reusing conformal identities—converge exponentially (to $H_{\max} = 7.9\times 10^{-14}, M_{\max} = 8.7\times 10^{-5}$ in CTTK; $H_{\max} = 1.6\times 10^{-5}, M_{\max} = 2.7\times 10^{-5}$ in CTT), cross-checked independently by a non-spectral 4th-order centered finite-difference evaluator.

2. **Exact multiple-solution branch selection criterion (Sec. 3):** Generalizing the spherical constant-density toy model of Baumgarte, Clough & Giblin (arXiv:2509.26470) to arbitrary coupled non-conformally-flat Einstein–scalar data on $\mathbb{T}^3$, we prove that the **physical weak-field (FLRW-connected) branch** is distinguished from strong-field fold branches by strict positivity of the principal eigenvalue of the **full coupled Schur-complement operator** $\mathcal{S}_* = -D_\psi\mathcal{H} + D_W\mathcal{H}(D_W\mathcal{M})^{-1}D_\psi\mathcal{M}$ (not merely the fixed-$W$ Lichnerowicz Hessian $\mathcal{L}_* = -D_\psi\mathcal{H}$!). When $S_i = 0$ (or $K = \text{const}$ with $\bar{A}$ decoupled), $\mathcal{S}_* = \mathcal{L}_* = -8\bar{D}^2 + q_*(\mathbf{x})$ is self-adjoint and equals the second variation of the Lichnerowicz–York functional $\mathcal{E}[\psi]$; we prove analytically and verify by RK4 shooting that in `2509.26470` its Sturm zero-mode satisfies $v_0'(r_{\rm od}) = \alpha^2(\alpha^2-5)/(1+\alpha^2)^{5/2}$, switching from weak (Morse index $0$, $\alpha > \sqrt{5}$) to strong (Morse index $1$, $\alpha < \sqrt{5}$) at $\alpha_c = \sqrt{5}$. Critically, in a coupled periodic non-CF Einstein–scalar system with nonzero net momentum ($S_x \neq 0$), pseudo-arclength continuation across $N = 32, 64, 96, 128$ locates the fold at $\lambda_c = 0.15468376$ (all 8 digits identical for $N=32\dots 128$) and reveals that **$\mu_1(\mathcal{L}_*)$ remains strictly positive** ($+52.1$ at the fold, $+81.8$ and up to $+506.2$ on the strong branch), while **$\mu_1(\mathcal{S}_*)$ cleanly flips sign** from $+2.96$ (weak branch, $\lambda=0.1519$) through $0$ (fold) to $-2.75$ (strong branch, $\lambda=0.1520$) and $-6.16$. For fixed-$\psi$ CTTK, branch selection consists of the sign choice $s(\mathbf{x}) = \operatorname{sgn}(K) \in \{\pm 1\}$ (on any component where $K^2 > 0$) together with positivity of $\operatorname{Re}\lambda(-D_W\mathcal{M}_{\mathrm{CTTK}})$ (verified numerically on $S_0 \in [0, 1]$ with $\min\operatorname{Re}\lambda \ge 0.0791 > 0$).

3. **Exact conformal-flatness obstruction hierarchy on $\mathbb{T}^3$ (Sec. 4):** Literature discussions (e.g. `2409.01939`, `2207.03125`, `2006.16360`) often state broadly that conformal flatness excludes uniform net momentum in a periodic box. We prove that the true obstruction depends sharply on which auxiliary fields are held fixed, establishing a four-level hierarchy—and **refuting the unrestricted claim** both by a rigorous 3D Implicit Function Theorem (IFT) proof and by explicit spectrally convergent numerical constructions:
   - **Constant-$\psi$ conformally flat CTTK** ($\bar\gamma_{ij} = \delta_{ij}, \psi = \psi_0$): requires $\int_{\mathbb{T}^3} S_i\,d^3x = 0$ ($i=1,2,3$).
   - **CMC conformally flat** ($\bar\gamma_{ij} = \delta_{ij}, K = K_0$): requires the $\psi^6$-weighted condition $\int_{\mathbb{T}^3}\psi^6 S_i\,d^3x = 0$, which admits a positive weight $\psi > 0$ **if and only if** $0 \in \operatorname{relint}\operatorname{conv}\{S(\mathbf{x}) : \mathbf{x}\in\mathbb{T}^3\}$ (equivalently, no nonzero $v\in\mathbb{R}^3$ has $v\cdot S \ge 0$ everywhere and $v\cdot S \not\equiv 0$). This excludes all one-signed and constant nonzero momentum densities, yet *allows* sign-changing $S_i$ with $\langle S_i \rangle \neq 0$ (explicitly solved at $N=32\dots 192$ with $\langle S_x \rangle = -0.0277$, $\langle\psi^6 S_x\rangle \sim 10^{-17}$).
   - **Zero-shear conformally flat** ($\bar\gamma_{ij} = \delta_{ij}, \bar{A}_{ij} = 0$): requires $S_i = -\Pi\partial_i\phi$ to be an exact 1-form ($d\Pi\wedge d\phi = 0$ and $\oint_\gamma S = 0$ on all cycles of $\mathbb{T}^3$).
   - **Unrestricted conformally flat** ($\bar\gamma_{ij} = \delta_{ij}$, with $\psi(\mathbf{x}) > 0$, $K(\mathbf{x})$, $W^i$, and $\bar{A}_{\mathrm{TT}}^{ij}$ all free): **NO smooth periodic canonical scalar-field configuration $(\phi, \Pi, V)$ (single-valued or shift-symmetric winding) requires breaking conformal flatness!** We prove via a 3D IFT theorem (using an explicit TT tensor with amplitude $\Lambda \to \infty$ and exact elliptic symbol $\det M(\mathbf{q}) = -\frac{2}{3}q^6 - \frac{2}{3}q^4(q_x+q_y+q_z)^2 \le -\frac{2}{3}q^6$) that smooth strictly expanding ($K<0$) conformally flat solutions exist for *any* smooth $(\phi, \Pi, V)$ when $\Lambda$ is sufficiently large. We demonstrate this numerically both for a single-valued scalar field with strictly one-signed $S_x = AB\cos^2 x \ge 0$ and **$\bar{A}_{\mathrm{TT}} = 0$** (`ex2`, $H \le 5\times 10^{-14}, M \le 1.6\times 10^{-11}$), for a winding scalar with **constant** $S_x = 0.04, V=0$ in 1D (`ex3`, $\Lambda^* = 11.9588620261$, $H, M \le 6.3\times 10^{-13}$), and in **full 3D** with arbitrary-direction constant $\mathbf{S} = (0.01, -0.007, 0.005)$ (`3D-C`, $N=9\dots 25$, $\mathbf{a} = (-0.071422, 0.053412, -0.035572)$, $K < 0$, $H_{\rm rel} = 2.9\times 10^{-16}$, $M_{\rm rel} = 1.9\times 10^{-3}$). Conversely, if $\bar{A}_{\mathrm{TT}} = 0$ and $K = K_0$ are fixed while non-flatness $\epsilon \to 0$ at fixed nonzero $S_0$, we observe the shear blow-up $\|W\| \sim 16\pi S_0\psi^6/\epsilon^2$, $\|\bar{A}_L\|_{\rm rms} \sim 16\pi S_0\psi^6/\epsilon$ and a non-existence barrier at $\epsilon_c \in (0.060, 0.061)$ (analytic estimate $0.067$).

**Honest scope note:** All numerical tests are performed on smooth periodic profiles on $\mathbb{T}^3$ with unit-determinant conformal metrics (no black-hole punctures or AMR boundaries) and canonical minimally coupled single real scalar fields. The unrestricted conformal-flatness universality theorem requires large prescribed TT shear amplitude $\Lambda$ (hence large Weyl curvature, e.g. $C_{\rm rms} = 8.98\times 10^7$ in `3D-C`) when the net momentum is nonzero; it does *not* claim that conformally flat slices with small/zero Weyl curvature or constant $K$/$\psi$ can accommodate arbitrary momentum. Also, `3D-B` and `3D-C` solve the initial-data constraints on one Cauchy slice; dynamical time evolution of the resulting data is left to future work.

---

## 1. Formulation of the Non-Conformally-Flat Periodic Constraint System

The 3+1 ADM Hamiltonian and momentum constraints on $\mathbb{T}^3$ are:
$$\mathcal{H} \equiv {}^{(3)}R + K^2 - K_{ij}K^{ij} - 16\pi\rho = 0, \qquad \mathcal{M}^i \equiv D_j\!\left(K^{ij} - \gamma^{ij}K\right) - 8\pi S^i = 0.$$
For a canonical scalar field with independently prescribed $(\phi, \Pi)$ and potential $V(\phi)$,
$$\rho = \frac{1}{2}\gamma^{ij}\partial_i\phi\,\partial_j\phi + \frac{1}{2}\Pi^2 + V(\phi), \qquad S_i = -\Pi\,\partial_i\phi, \qquad S^i = \gamma^{ij}S_j.$$
Because $\Pi$ is a spatial scalar and $\partial_i\phi$ a spatial covector, $S_i$ is strictly independent of the conformal factor $\psi$, and $\rho = \frac{1}{2}\psi^{-4}\bar\gamma^{ij}\partial_i\phi\,\partial_j\phi + \rho_0$ with $\rho_0 \equiv \frac{1}{2}\Pi^2 + V(\phi)$. (If instead $\partial_t\phi$ is prescribed together with lapse $\alpha$ and shift $\beta^i$, one substitutes $\Pi = \alpha^{-1}(\partial_t\phi - \beta^i\partial_i\phi)$.)

Applying the conformal transverse-traceless (CTT) decomposition with arbitrary smooth periodic SPD conformal 3-metric $\bar\gamma_{ij}$ ($\det\bar\gamma = 1$, constructed smoothly via $\bar\gamma = \exp_{\mathrm{mat}}(H)$ for symmetric traceless $H(\mathbf{x})$):
$$\gamma_{ij} = \psi^4\bar\gamma_{ij}, \qquad K_{ij} = \psi^{-2}\bar{A}_{ij} + \frac{1}{3}K\gamma_{ij}, \qquad \bar{A}^{ij} = \bar{A}_{\mathrm{TT}}^{ij} + (\bar{\mathbb{L}}W)^{ij},$$
where $(\bar{\mathbb{L}}W)^{ij} \equiv \bar{D}^i W^j + \bar{D}^j W^i - \frac{2}{3}\bar\gamma^{ij}\bar{D}_k W^k$, $\bar\gamma_{ij}\bar{A}_{\mathrm{TT}}^{ij} = 0$, and $\bar{D}_j\bar{A}_{\mathrm{TT}}^{ij} = 0$, the constraints read:
$$\mathcal{H}_{\rm conf} = 8\bar{D}^2\psi - \psi\!\left(\bar{R} - 8\pi|\bar\nabla\phi|_{\bar\gamma}^2\right) - \psi^5\!\left(\frac{2}{3}K^2 - 16\pi\rho_0\right) + \psi^{-7}\bar{A}_{ij}\bar{A}^{ij} = 0, \tag{1}$$
$$\mathcal{M}_{\rm conf}^i = (\bar\Delta_{\mathbb{L}}W)^i - \psi^6\bar\gamma^{ij}\!\left(\frac{2}{3}\partial_j K + 8\pi S_j\right) = 0, \tag{2}$$
where $(\bar\Delta_{\mathbb{L}}W)^i \equiv \bar{D}_j(\bar{\mathbb{L}}W)^{ij}$ and indices on $\bar{A}$ are raised/lowered with $\bar\gamma_{ij}$.

**Construction of genuinely TT extrinsic curvature:** Given any freely chosen smooth periodic symmetric tensor $M^{ij}(\mathbf{x})$, we compute its trace-free part $M_{\mathrm{TF}}^{ij} = M^{ij} - \frac{1}{3}\bar\gamma^{ij}\bar\gamma_{kl}M^{kl}$, solve $(\bar\Delta_{\mathbb{L}}U)^i = -\bar{D}_j M_{\mathrm{TF}}^{ij}$ (which is always orthogonal to $\ker\bar\Delta_{\mathbb{L}} = \operatorname{CKV}(\mathbb{T}^3,\bar\gamma)$ because $\int \xi_i(-\bar{D}_j M_{\mathrm{TF}}^{ij})\,d\bar{V} = \frac{1}{2}\int(\bar{\mathbb{L}}\xi)_{ij}M_{\mathrm{TF}}^{ij}\,d\bar{V} = 0$), and set $\bar{A}_{\mathrm{TT}}^{ij} = M_{\mathrm{TF}}^{ij} + (\bar{\mathbb{L}}U)^{ij}$.

**Removal of the momentum kernel:** Integrating (2) against any $\xi^i$ gives $-\frac{1}{2}\int(\bar{\mathbb{L}}\xi)_{ij}(\bar{\mathbb{L}}W)^{ij}\,d\bar{V} = \int \xi^i\psi^6(\frac{2}{3}\partial_i K + 8\pi S_i)\,d\bar{V}$. Since $\bar\Delta_{\mathbb{L}}$ is self-adjoint and elliptic on $(\mathbb{T}^3,\bar\gamma)$ with respect to the inner product $\langle u, v\rangle_{\bar\gamma} = \int u^i\bar\gamma_{ij}v^j\sqrt{\bar\gamma}\,d^3x$, its kernel is precisely $\operatorname{CKV}(\mathbb{T}^3,\bar\gamma)$. When $\bar\gamma_{ij}(\mathbf{x})$ breaks all three translational Killing symmetries so $\operatorname{CKV} = \{0\}$, $\bar\Delta_{\mathbb{L}}$ is strictly invertible and (2) admits a unique smooth periodic solution $W^i$ for **any** $\psi > 0$, $K$, and $S_i$ (including uniform net momentum).

**Two solver modes implemented in `solver_3d.py`:**
- **Non-CF CTT:** Fix $K(\mathbf{x})$, solve (1)–(2) simultaneously for $(\psi, W^i)$ by matrix-free Newton–GMRES using the analytic Fréchet Jacobian and block-diagonal preconditioner $\operatorname{diag}((8\Delta - \bar{q})^{-1},\, \mathcal{P}_{\mathbb{L}})$, where $\mathcal{P}_{\mathbb{L}}$ applies the exact flat-space inverse $\Delta_{\mathbb{L},\mathrm{flat}}^{-1}$ on $k \neq 0$ plus the exact inverse of the metric-weighted symmetric $3\times 3$ constant-mode Galerkin block $S_{ab} = \langle e_a, \bar\gamma\bar\Delta_{\mathbb{L}} e_b\rangle$.
- **Non-CF CTTK:** Fix $\psi(\mathbf{x}) > 0$ and sign $s = \operatorname{sgn}(K) \in \{\pm 1\}$, eliminate $K$ algebraically via
  $$K = s\sqrt{12\psi^{-5}\bar{D}^2\psi - \frac{3}{2}\psi^{-4}\bar{R} + \frac{3}{2}\psi^{-12}\bar{A}_{ij}\bar{A}^{ij} + 24\pi\rho}, \tag{3}$$
  and solve (2) with $K = K[W]$ substituted by matrix-free Newton–GMRES (using the exact derivative $\delta K = \frac{3}{4}\psi^{-12} K^{-1} \delta(\bar{A}_{ij}\bar{A}^{ij})$).

**Odd-$N$ spectral grid:** Even-$N$ Fourier grids possess a singular Nyquist plane for first derivatives ($\operatorname{Re}(ik_{\rm nyq}\hat{f}) = 0$), which destroys flat preconditioning ($\|\Delta_{\mathbb{L}}\Delta_{\mathbb{L},\mathrm{flat}}^{-1}r - r\|_\infty = 1.71$ at $N=8$). Using odd $N$ removes the Nyquist plane entirely ($\|\cdot\|_\infty = 6.2\times 10^{-15}$ at $N=9$), accelerating 3D GMRES by $\sim 100\times$ (from $2376$ to $24$ matvecs on `3D-B` at $N=9$).

**Independent diagnostics:** After solving, `solver_3d.py` reconstructs physical $\gamma_{ij} = \psi^4\bar\gamma_{ij}$ and $K_{ij} = \psi^{-2}\bar{A}_{ij} + \frac{1}{3}K\gamma_{ij}$ and evaluates $\mathcal{H} = R + K^2 - K_{ij}K^{ij} - 16\pi\rho$ and $\mathcal{M}^i = D_j(K^{ij}-\gamma^{ij}K) - 8\pi S^i$ *without reusing conformal formulas*, via both (a) spectral derivatives and (b) an independent non-spectral 4th-order centered finite-difference evaluator (`compute_constraints_fd4`). It also computes the electric/magnetic Weyl tensors $E_{ij} = (R_{ij} + KK_{ij} - K_{ik}K^k{}_j - 4\pi S_{ij})^{\mathrm{TF}}$, $B_{ij} = \epsilon_i{}^{kl}D_k K_{jl}$ (symmetrized, trace-free), $C = 8(E_{ij}E^{ij} - B_{ij}B^{ij})$, and $P = 16 E_{ij}B^{ij}$.

---

## 2. Numerical Verification of the 1D and 3D Solvers

### 2.1 Symbolic Checks (`verify_symbolic.py` → `data/symbolic_checks.json`)

All four SymPy test suites pass identically:
- **1D GW conformal metric** $\bar\gamma = \operatorname{diag}(1, e^{f(x)}, e^{-f(x)})$: $\det\bar\gamma = 1$, $\bar{R} = -\frac{1}{2}(f')^2$, $(\bar\Delta_{\mathbb{L}}W)^x = \frac{4}{3}W'' - (f')^2 W$, $(\bar\Delta_{\mathbb{L}}W)^{y,z} = 0$, and $(\bar{\mathbb{L}}W)_{ij}(\bar{\mathbb{L}}W)^{ij} = \frac{8}{3}(W')^2 + 2(f')^2 W^2$ for $W = (W(x),0,0)$.
- **3D TT tensor & IFT symbol** (Sec. 4): exact symmetry, tracelessness, divergence-freeness, $|\bar{A}_{\mathrm{TT}}|^2 = 2(f_x^2+f_y^2+f_z^2)$, $\det M(\mathbf{q})|_{s=+1} = -\frac{2}{3}q^6 - \frac{2}{3}q^4(q_x+q_y+q_z)^2 \le -\frac{2}{3}q^6$, and null ray $q_x=q_y=q_z$ for $s=-1$.
- **BCG (`2509.26470`) zero-mode**: $u_\alpha'' + (2/r)u_\alpha' + 3u_\alpha^5 = 0$, $v_0'' + 15u_\alpha^4 v_0 = 0$, $v_0'(1) = \alpha^2(\alpha^2-5)/(1+\alpha^2)^{5/2}$, $f(\sqrt{5}) = 25\sqrt{5}/216$.
- **Lichnerowicz–York Hessian**: $\delta\mathcal{E}/\delta\psi = -\mathcal{H}_{\rm conf}$ and on-shell $q_* = 40\psi_*^{-1}\bar{D}^2\psi_* - 4(\bar{R} - 8\pi|\bar\nabla\phi|_{\bar\gamma}^2) + 12\psi_*^{-8}\bar{A}_{ij}\bar{A}^{ij}$.

### 2.2 1D Exact Analytic Non-Flat GW Benchmark & $\epsilon \to 0$ Scaling (`run_1d_analysis.py`, Test 1A)

For $\bar\gamma_{ij}(x) = \operatorname{diag}(1, e^{\epsilon\sin x}, e^{-\epsilon\sin x})$ with constant $S_0 = 0.05$, $\psi = 1$, $K = \text{const}$, the momentum constraint reduces to the exact periodic ODE $\frac{4}{3}W'' - (\epsilon\cos x)^2 W = 8\pi S_0$, giving the leading-order $\epsilon\to 0$ scaling $W_{\rm mean} \sim -16\pi S_0/\epsilon^2$ and $\bar{A}_{L,\mathrm{rms}} \sim 16\pi S_0/\epsilon$:

| $\epsilon$ | $W_{\rm mean}/W_{0,\rm asym}$ | $\bar{A}_{L,\mathrm{rms}}/\bar{A}_{\rm asym}$ | ODE max res |
|---:|---:|---:|---:|
| 0.50 | 1.011583 | 1.005775 | $2.8\times 10^{-12}$ |
| 0.20 | 1.001871 | 1.000935 | $2.1\times 10^{-11}$ |
| 0.10 | 1.000469 | 1.000234 | $7.4\times 10^{-11}$ |
| 0.05 | 1.000117 | 1.000059 | $1.9\times 10^{-10}$ |
| 0.02 | 1.000019 | 1.000009 | $3.2\times 10^{-9}$ |
| 0.01 | 1.000005 | 1.000002 | $1.3\times 10^{-8}$ |

For the **coupled** non-CF CTT system ($\epsilon = 0.5, V_0 = 0.5, \partial_x\phi = 0.1, \Pi = -0.1, S_x = 0.01, K_0 = -10.0$):

| $N$ | $H_{\rm spec}$ | $M_{\rm spec}$ | $H_{\rm FD4}$ | $M_{\rm FD4}$ | $\|\psi_N - \psi_{128}\|_{L^2}$ | tail $(\psi, W)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | $3.02\times 10^{-11}$ | $9.41\times 10^{-14}$ | $2.42\times 10^{-3}$ | $7.65\times 10^{-5}$ | $8.66\times 10^{-13}$ | $(1.1\times 10^{-17}, 3.5\times 10^{-20})$ |
| 64 | $7.98\times 10^{-11}$ | $6.15\times 10^{-13}$ | $1.53\times 10^{-4}$ | $4.86\times 10^{-6}$ | $7.53\times 10^{-13}$ | $(3.8\times 10^{-18}, 1.1\times 10^{-19})$ |
| 96 | $2.25\times 10^{-10}$ | $9.87\times 10^{-13}$ | $3.04\times 10^{-5}$ | $9.62\times 10^{-7}$ | $8.74\times 10^{-13}$ | $(1.9\times 10^{-17}, 1.5\times 10^{-20})$ |
| 128 | $3.24\times 10^{-10}$ | $1.50\times 10^{-12}$ | $9.62\times 10^{-6}$ | $3.05\times 10^{-7}$ | $0$ | $(2.8\times 10^{-17}, 1.7\times 10^{-20})$ |

(FD4 residual ratio $2.42\times 10^{-3}/1.53\times 10^{-4} = 15.8 \approx 2^4$ and $1.53\times 10^{-4}/9.62\times 10^{-6} = 15.9 \approx 2^4$, exact 4th-order convergence.)

### 2.3 3D Analytic Limiting Cases (`run_3d_experiments.py`, Test 3D-A)

- **Exact flat FLRW** ($\bar\gamma_{ij}=\delta_{ij}, \bar{A}_{\mathrm{TT}}=0, \phi=1, \Pi=-0.3, m=0.5, V=\frac{1}{2}m^2\phi^2, N=8$): $K_{\rm exact} = -3.580181284047828$, $|K-K_{\rm exact}| = 0.0$, $\|W\|_\infty = 0.0$, $H_{\max} = M_{\max} = C_{\rm rms} = P_{\rm rms} = 0.0$.
- **Small-amplitude polarized GW** ($H_{yy} = -H_{zz} = \epsilon\sin x$, $N=13$, $\Pi=-0.2$, $V_0=0.2$, analytic $\bar{R}_{\rm exact} = -\frac{1}{2}\epsilon^2\cos^2 x$ and leading-order $C_{\rm rms,an} = \sqrt{6}\,\epsilon^2$):

| $\epsilon$ | $\max|\bar{R}-\bar{R}_{\rm exact}|$ | $C_{\rm rms}$ | $C_{\rm rms}/(\sqrt{6}\,\epsilon^2)$ | $H_{\max}$ | $M_{\max}$ |
|---:|---:|---:|---:|---:|---:|
| 0.0500 | $2.54\times 10^{-14}$ | $6.12495\times 10^{-3}$ | 1.0001998 | $2.13\times 10^{-14}$ | $9.36\times 10^{-15}$ |
| 0.0250 | $1.79\times 10^{-14}$ | $1.53101\times 10^{-3}$ | 1.0000499 | $2.49\times 10^{-14}$ | $1.15\times 10^{-14}$ |
| 0.0125 | $2.67\times 10^{-14}$ | $3.82738\times 10^{-4}$ | 1.0000125 | $2.84\times 10^{-14}$ | $8.42\times 10^{-12}$ |

The deviation from $1$ drops by exact factors of $4.00$ as $\epsilon$ halves ($O(\epsilon^2)$ next-order correction).

### 2.4 Full 3D Non-Flat Conformal Metric + York TT Extrinsic Curvature + 3D Net Momentum (Test 3D-B)

In `make_3d_case_b_fields` ($\bar\gamma = \exp(H)$ with all 6 components of $H$ inhomogeneous in $(x,y,z)$ breaking all 3 Killing vectors; seed tensor $M^{ij}$ covariantly York-projected to $\bar{A}_{\mathrm{TT}}^{ij}$ with $\|\bar\gamma\cdot\bar{A}_{\mathrm{TT}}\|_\infty \le 1.2\times 10^{-16}$, $\|\bar{D}_j\bar{A}_{\mathrm{TT}}^{ij}\|_\infty \le 5.6\times 10^{-13}$, $\max|\det\bar\gamma - 1| \le 4.2\times 10^{-15}$):
- Scalar field: $\phi = 1 + 0.08\sin x + 0.06\sin y + 0.05\sin z$, $V(\phi) = \frac{1}{2}m^2\phi^2$ ($m=0.4$).
- Independently prescribed momentum: $\Pi = -0.15 - 0.06\cos x + 0.05\cos y - 0.04\cos z + 0.02\sin(x+y)$, yielding strictly nonzero net momentum in **all three directions**: $\langle S \rangle = (+0.0024, -0.0015, +0.0010)$.

**Table 2.4a — Non-CF CTTK ($\psi \equiv 1$, solving for $K < 0$ and $W^i$):**

| $N$ | $H_{\rm spec}$ ($H_{\rm rel}$) | $M_{\rm spec}$ ($M_{\rm rel}$) | $H_{\rm FD4}$ | $M_{\rm FD4}$ | $\|K_N - K_{25}\|_{L^2}$ | $\|W_N - W_{25}\|_{L^2}$ | $C_{\rm rms}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 9 | $2.31\times 10^{-14}$ ($4.85\times 10^{-16}$) | $6.19\times 10^{-2}$ ($3.83\times 10^{-2}$) | $2.24\times 10^{-2}$ | $1.29\times 10^{-1}$ | $1.02\times 10^{-2}$ | $6.27\times 10^{-4}$ | 136.956 |
| 13 | $4.00\times 10^{-14}$ ($8.00\times 10^{-16}$) | $1.23\times 10^{-2}$ ($7.56\times 10^{-3}$) | $6.37\times 10^{-3}$ | $5.72\times 10^{-2}$ | $1.21\times 10^{-3}$ | $5.02\times 10^{-5}$ | 138.812 |
| 17 | $9.59\times 10^{-14}$ ($1.89\times 10^{-15}$) | $2.42\times 10^{-3}$ ($1.48\times 10^{-3}$) | $2.54\times 10^{-3}$ | $2.77\times 10^{-2}$ | $1.72\times 10^{-4}$ | $5.44\times 10^{-6}$ | 138.793 |
| 21 | $8.66\times 10^{-14}$ ($1.69\times 10^{-15}$) | $4.65\times 10^{-4}$ ($2.83\times 10^{-4}$) | $1.14\times 10^{-3}$ | $1.48\times 10^{-2}$ | $2.60\times 10^{-5}$ | $6.59\times 10^{-7}$ | 138.7928 |
| 25 | $7.90\times 10^{-14}$ ($1.54\times 10^{-15}$) | $8.70\times 10^{-5}$ ($5.30\times 10^{-5}$) | $5.71\times 10^{-4}$ | $8.62\times 10^{-3}$ | $0$ | $0$ | 138.7928 |

At $N=25$: $K \in [-5.053, -2.335] < 0$, $\langle W \rangle = (-12.60011457, +14.09291348, -6.06856913)$, ${}^{(3)}R \in [-0.638, +0.516]$, $P_{\rm rms} = 34.477841$.

**Table 2.4b — Non-CF CTT ($K \equiv -4.0$, solving for $\psi > 0$ and $W^i$):**

| $N$ | $H_{\rm spec}$ ($H_{\rm rel}$) | $M_{\rm spec}$ ($M_{\rm rel}$) | $H_{\rm FD4}$ | $M_{\rm FD4}$ | $\|\psi_N - \psi_{25}\|_{L^2}$ | $\|W_N - W_{25}\|_{L^2}$ | $C_{\rm rms}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 9 | $1.34\times 10^{-1}$ ($3.28\times 10^{-3}$) | $2.25\times 10^{-1}$ ($6.70\times 10^{-2}$) | $1.80$ | $4.42\times 10^{-1}$ | $4.76\times 10^{-5}$ | $7.29\times 10^{-5}$ | 325.389 |
| 13 | $1.89\times 10^{-2}$ ($4.58\times 10^{-4}$) | $2.48\times 10^{-2}$ ($7.20\times 10^{-3}$) | $7.16\times 10^{-1}$ | $1.59\times 10^{-1}$ | $1.65\times 10^{-6}$ | $6.02\times 10^{-8}$ | 325.480 |
| 17 | $2.41\times 10^{-3}$ ($5.83\times 10^{-5}$) | $2.94\times 10^{-3}$ ($8.49\times 10^{-4}$) | $3.51\times 10^{-1}$ | $7.85\times 10^{-2}$ | $7.04\times 10^{-8}$ | $1.11\times 10^{-9}$ | 325.5119 |
| 21 | $2.24\times 10^{-4}$ ($5.44\times 10^{-6}$) | $3.09\times 10^{-4}$ ($8.90\times 10^{-5}$) | $1.70\times 10^{-1}$ | $4.05\times 10^{-2}$ | $3.23\times 10^{-9}$ | $2.62\times 10^{-12}$ | 325.5119 |
| 25 | $1.61\times 10^{-5}$ ($3.91\times 10^{-7}$) | $2.69\times 10^{-5}$ ($7.75\times 10^{-6}$) | $8.73\times 10^{-2}$ | $2.15\times 10^{-2}$ | $0$ | $0$ | 325.5119 |

At $N=25$: $\psi \in [0.6508, 0.7389]$, $\langle W \rangle = (-1.50446518, +1.64893325, -0.66273737)$, ${}^{(3)}R \in [-6.258, +4.599]$, $P_{\rm rms} = 108.577107$. Both tables show clean exponential spectral convergence (factors of $\sim 5\times$–$14\times$ per $+4$ grid points) and 4th-order convergence of the independent FD4 evaluator ($H_{\rm FD4}$ ratio $0.170/0.0873 = 1.95 \approx (25/21)^4 = 2.01$). Note that the nonzero spectral physical residuals arise solely from aliasing of the non-polynomial metric $\exp(H)$ and decay exponentially with $N$; the collocation-level Newton residuals satisfy $\le 10^{-11}$.

---

## 3. Multiple-Solution Branch Selection Criterion

### 3.1 Analytical Criterion (Schur-Complement Principal Eigenvalue / Morse Index)

Consider a one-parameter family of prescribed data $(\phi, \Pi, V, \bar\gamma_{ij}, \bar{A}_{\mathrm{TT}}^{ij}, K; \lambda)$ (with $\lambda = 0$ a known weak-field/FLRW reference) in fixed-$K$ CTT where $\operatorname{CKV}(\mathbb{T}^3,\bar\gamma)=\{0\}$, so $D_W\mathcal{M}_{\rm conf} = \bar\Delta_{\mathbb{L}}$ is invertible. Define:
1. The **fixed-$W$ Lichnerowicz–York Hessian** $\mathcal{L}_* \equiv -D_\psi\mathcal{H}_{\rm conf}|_{(\psi_*,W_*)} = -8\bar{D}^2 + q_*(\mathbf{x})$, with
   $$q_*(\mathbf{x}) = \bar{R} - 8\pi|\bar\nabla\phi|_{\bar\gamma}^2 + 5\psi_*^4\!\left(\frac{2}{3}K^2 - 16\pi\rho_0\right) + 7\psi_*^{-8}\bar{A}_{ij}\bar{A}^{ij} = 40\frac{\bar{D}^2\psi_*}{\psi_*} - 4\!\left(\bar{R} - 8\pi|\bar\nabla\phi|_{\bar\gamma}^2\right) + 12\psi_*^{-8}\bar{A}_{ij}\bar{A}^{ij}.$$
   At fixed $W_*$, $\mathcal{L}_*$ is self-adjoint and equals the second variation $\delta^2\mathcal{E}/\delta\psi^2$ of the Lichnerowicz–York functional
   $$\mathcal{E}[\psi] = \int_{\mathbb{T}^3}\!\left[4|\bar\nabla\psi|_{\bar\gamma}^2 + \frac{1}{2}\!\left(\bar{R}-8\pi|\bar\nabla\phi|_{\bar\gamma}^2\right)\psi^2 + \frac{1}{6}\!\left(\frac{2}{3}K^2 - 16\pi\rho_0\right)\psi^6 + \frac{1}{6}\psi^{-6}\bar{A}_{ij}\bar{A}^{ij}\right]d\bar{V}.$$
2. The **full coupled Schur-complement operator**
   $$\mathcal{S}_* \equiv -D_\psi\mathcal{H}_{\rm conf} + D_W\mathcal{H}_{\rm conf}\,(D_W\mathcal{M}_{\rm conf})^{-1}\,D_\psi\mathcal{M}_{\rm conf}.$$
   When $S_i = 0$ and $K = \text{const}$ (so $D_\psi\mathcal{M}_{\rm conf} = 0$), $\mathcal{S}_* = \mathcal{L}_*$. When $S_i \neq 0$ (or $K$ varies), $D_\psi\mathcal{M}_{\rm conf} \neq 0$ and $\mathcal{S}_*$ is generally non-self-adjoint.

**Criterion (CTT / coupled elliptic formulation):**
- **Simple fold / turning point:** By the Crandall–Rabinowitz / Implicit Function Theorem, a smooth branch $\lambda \mapsto (\psi(\lambda), W(\lambda))$ undergoes a fold bifurcation at $\lambda = \lambda_c$ precisely when $\mathcal{S}_*$ acquires a zero eigenvalue ($\mu_1(\mathcal{S}_*) = 0$) while $D_W\mathcal{M}_{\rm conf}$ remains invertible.
- **Physical weak-field branch selection:** Among multiple solutions for the same prescribed data, select the branch satisfying:
  1. Expanding orientation: $\langle K \rangle < 0$ (or $K(\mathbf{x}) < 0$ everywhere when sign-definite);
  2. Spectral stability (no fold crossed): $\operatorname{Re}\mu_1(\mathcal{S}_*) > 0$ (reducing to Morse index $0$, i.e. strict local minimum of $\mathcal{E}[\psi]$ when $D_\psi\mathcal{M}_{\rm conf} = 0$);
  3. Tie-breaker if two disconnected branches both satisfy (1)–(2): select the branch continuously connected to the FLRW/weak-field background with $\operatorname{Re}\mu_1(\mathcal{S}_*) > 0$ along the path (or minimal $\mathcal{E}[\psi]$ when $D_\psi\mathcal{M}_{\rm conf}=0$).
- **Crucial caution:** When $S_i \neq 0$ with physical (unrescaled) momentum density, $\psi^6 S_i$ feeds back into $W^i$ and $\psi^{-7}|\bar{A}|^2$. Thus **$\mu_1(\mathcal{L}_*) > 0$ is neither necessary nor sufficient** for being on the weak-field branch—the full Schur complement $\mathcal{S}_*$ must be evaluated!
- **Criterion in fixed-$\psi$ CTTK:** For fixed $\psi > 0$, the algebraic Hamiltonian constraint (3) yields a unique expanding ($K < 0$) and contracting ($K > 0$) root wherever the radicand is strictly positive; local uniqueness of the coupled $(K, W^i)$ solution holds whenever $\operatorname{Re}\lambda(-D_W\mathcal{M}_{\mathrm{CTTK}}) > 0$ (no sign crossings of the Jacobian). Selecting $s = -1$ chooses the expanding branch. (If the radicand hits zero on a closed surface, $K$ may change sign across it.)

*Note on horizon entropy:* As shown in `2509.26470` Eq. (44), both the weak and strong branches in the spherical fluid toy model have identical cosmological apparent-horizon proper area and entropy $S_H = 4\pi R_{\rm cos}^2$; entropy therefore cannot separate them, whereas the principal eigenvalue $\mu_1$ separates them cleanly across all dimensions and without spherical symmetry.

### 3.2 Exact Verification on Baumgarte–Clough–Giblin (`2509.26470`)

For the interior Sobolev profile $u_\alpha(r) = \sqrt{\alpha r_{\rm od}/(r^2 + \alpha^2 r_{\rm od}^2)}$ ($r_{\rm od}=1$), holding the effective density fixed gives the exact linearized radial equation $-v_0'' - 15u_\alpha^4 v_0 = 0$ ($v_0 = r u$), with regular solution $v_0(r) = r(\alpha^2 - r^2)/(r^2+\alpha^2)^{3/2}$ and exterior $v_0'' = 0$ ($r>1$). Thus $v_0(r) = v_0(1) + v_0'(1)(r-1)$ for $r \ge 1$, where $v_0'(1) = \alpha^2(\alpha^2-5)/(1+\alpha^2)^{5/2}$. By Sturm oscillation theory, $v_0$ has a zero in $(0,\infty)$ (equivalently $\mu_1 < 0$, Morse index 1) **iff** $\alpha < \sqrt{5}$:

| $\alpha$ | $f(\alpha)$ | Exact $v_0'(1)$ | RK4 $v_0'(1)$ | RK4 $v_0(1)$ | Classification |
|---:|---:|---:|---:|---:|---|
| 0.5 | 0.016000 | $-0.6797646652$ | $-0.6797646652$ | $-0.536656$ | strong ($\mu_1<0$, $m=1$) |
| 1.0 | 0.125000 | $-0.7071067812$ | $-0.7071067812$ | $+4.4\times 10^{-15}$ | strong ($\mu_1<0$, $m=1$; throat) |
| 1.5 | 0.221211 | $-0.3249427185$ | $-0.3249427185$ | $+0.213346$ | strong ($\mu_1<0$, $m=1$) |
| 2.0 | 0.256000 | $-0.0715541753$ | $-0.0715541753$ | $+0.268328$ | strong ($\mu_1<0$, $m=1$) |
| $\sqrt{5}$ | 0.258804 | $+5.0\times 10^{-17}$ | $+5.1\times 10^{-16}$ | $+0.272166$ | **critical fold** ($\mu_1=0$) |
| 2.5 | 0.256263 | $+0.0552007545$ | $+0.0552007545$ | $+0.268938$ | weak ($\mu_1>0$, $m=0$) |
| 5.0 | 0.177799 | $+0.1450563130$ | $+0.1450563130$ | $+0.181030$ | weak ($\mu_1>0$, $m=0$) |
| 10.0 | 0.097059 | $+0.0926659475$ | $+0.0926659475$ | $+0.097533$ | weak ($\mu_1>0$, $m=0$) |

### 3.3 Periodic Non-CF Einstein–Scalar Fold Continuation (`run_1d_analysis.py`, Test 1C)

Using $\bar\gamma = \operatorname{diag}(1, e^{0.4\sin x}, e^{-0.4\sin x})$, exact TT tensor $\bar{A}_{\mathrm{TT}}^{yz} = \bar{A}_{\mathrm{TT}}^{zy} = 0.15$ ($\bar{D}_j\bar{A}_{\mathrm{TT}}^{ij} = 0$ identically), $K_0 = -6.0$, $V_0 = 0.2$, $\partial_x\phi = 0.15\cos x$, and $\Pi(x;\lambda) = -\sqrt{0.01 + 2\lambda\exp(-d(x,\pi)^2/(2\cdot 0.55^2))}$ (so $\langle S_x \rangle \approx -0.015 < 0$ is nonzero!), pseudo-arclength continuation ($\Delta s = 0.02$) traces both branches cleanly around the fold:

| $N$ | $\lambda_c$ | $\psi_{\max}$ at fold | $\mu_1(\mathcal{L}_*)$ at fold | $\mu_1(\mathcal{S}_*)$ at fold | $\max\psi$ reached (strong) |
|---:|---:|---:|---:|---:|---:|
| 32 | 0.15468376 | 0.88531 | $+52.1$ | $-0.116$ | 2.644 |
| 64 | 0.15468376 | 0.88531 | $+52.1$ | $-0.116$ | 2.142 |
| 96 | 0.15468376 | 0.88531 | $+52.1$ | $-0.116$ | 1.890 |
| 128 | 0.15468376 | 0.88531 | $+52.1$ | $-0.116$ | 1.660 |

(Small nonzero $\mu_1(\mathcal{S}_*) = -0.116$ at the grid point closest to $\lambda_c$ reflects the discrete continuation step $\Delta s = 0.02$ bracketing $\mu_1(\mathcal{S}_*) = 0$.) Selected points along the $N=128$ curve (`results_1d.json`, `periodic_noncf_fold_curve_sample`):

| step | $\lambda$ | $\psi_{\max}$ | $\langle\psi^6\rangle$ | $\mathcal{E}_{\rm LY}$ | $\mu_1(\mathcal{L}_*)$ | $\mu_1(\mathcal{S}_*)$ | $\langle W\rangle$ | $H_{\max}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 (weak) | 0.050000 | 0.6518 | 0.0682 | 0.2097 | $+23.65$ | $+19.94$ | 0.180 | $2.1\times 10^{-12}$ |
| 8 (weak) | 0.151925 | 0.8092 | 0.1749 | 0.5534 | $+38.88$ | $+2.96$ | 1.259 | $2.4\times 10^{-12}$ |
| 12 (strong) | 0.154462 | 0.9101 | 0.3250 | 1.0886 | $+57.30$ | $-0.81$ | 2.517 | $3.0\times 10^{-12}$ |
| 16 (strong) | 0.152042 | 1.0073 | 0.5701 | 1.9811 | $+81.78$ | $-2.75$ | 4.524 | $3.2\times 10^{-12}$ |
| 28 (strong) | 0.145395 | 1.2904 | 2.3688 | 8.6313 | $+199.39$ | $-5.20$ | 19.150 | $4.4\times 10^{-12}$ |
| 44 (strong) | 0.141873 | 1.6605 | 10.4777 | 38.8244 | $+506.18$ | $-6.16$ | 85.050 | $9.6\times 10^{-12}$ |

Compare **step 8** ($\lambda=0.151925$, weak) vs **step 16** ($\lambda=0.152042$, strong): $\mu_1(\mathcal{L}_*)$ is positive on *both* ($+38.88$ and $+81.78$), whereas $\mu_1(\mathcal{S}_*)$ sharply separates them ($+2.96$ vs $-2.75$). (Note: the script's helper `matched_pair_example` clamped its $\lambda=0.11$ lookup to step 44 because the strong branch asymptotes above $\lambda \approx 0.140$ as $\psi, \langle W\rangle\to\infty$; the true coexisting pair lies at $\lambda \in (0.1419, 0.1547)$, e.g. steps 8 and 16 above.)

**CTTK Jacobian check:** Across $S_0 \in \{0, 0.05, 0.1, 0.2, 0.5, 1.0\}$ ($\epsilon = 0.4, c_{\rm TT} = 0.15, V_0 = 0.2, \psi \equiv 1, N=64$), Newton converged to $M_{\max} \le 1.5\times 10^{-10}$ (while $K_{\min}$ reached $-230.4$) and all eigenvalues of $-D_W\mathcal{M}_{\mathrm{CTTK}}$ remained strictly positive with $\min\operatorname{Re}\lambda \in [0.07907, 0.07940]$, supporting local uniqueness of the expanding CTTK branch in this regime.

---

## 4. Which Scalar-Field Configurations Require Breaking Conformal Flatness on $\mathbb{T}^3$?

Set $\bar\gamma_{ij} = \delta_{ij}$. The global smooth periodic conformal Killing vectors of $(\mathbb{T}^3, \delta_{ij})$ are precisely the three constant translations $\partial_i$ ($i=1,2,3$) (rotations, dilations, and special conformal transformations fail periodicity). Integrating (2) over $\mathbb{T}^3$ gives:
$$\int_{\mathbb{T}^3} \psi^6\!\left(\frac{2}{3}\partial_i K + 8\pi S_i\right) d^3x = 0, \qquad S_i = -\Pi\,\partial_i\phi, \qquad i = 1, 2, 3. \tag{4}$$
Equivalently, dividing (2) by $\psi^6$ and integrating by parts gives:
$$8\pi\int_{\mathbb{T}^3} S_i\,d^3x = 6\int_{\mathbb{T}^3} (\partial_j\ln\psi)\,\psi^{-6}\bar{A}^{ij}\,d^3x. \tag{5}$$

Equations (4)–(5) yield an **exact four-level classification**:

### Level 1 — Constant-$\psi$ Conformally Flat CTTK ($\bar\gamma_{ij}=\delta_{ij}, \psi=\psi_0$)
$\int_{\mathbb{T}^3}\psi_0^6\partial_i K\,d^3x = 0$, so **necessary condition:**
$$\int_{\mathbb{T}^3} S_i\,d^3x = -\int_{\mathbb{T}^3} \Pi\,\partial_i\phi\,d^3x = 0 \qquad (i=1,2,3).$$
This excludes *every* configuration with nonzero net momentum $\langle S \rangle \neq 0$, even when $S_i$ changes sign.

### Level 2 — CMC Conformally Flat ($\bar\gamma_{ij}=\delta_{ij}, K=K_0=\text{const}$)
$\partial_i K = 0$, so (4) becomes $\int_{\mathbb{T}^3}\psi^6 S_i\,d^3x = 0$.

**Theorem 1 (Convex-Hull Criterion for CMC Conformal Flatness).** *Let $S(\mathbf{x}) = -\Pi(\mathbf{x})\nabla\phi(\mathbf{x}) \in C^0(\mathbb{T}^3; \mathbb{R}^3)$. There exists a strictly positive continuous (equivalently smooth) periodic function $\psi > 0$ satisfying $\int_{\mathbb{T}^3}\psi^6 S\,d^3x = 0$ **if and only if** $0$ lies in the relative interior of $\operatorname{conv}\{S(\mathbf{x}) : \mathbf{x}\in\mathbb{T}^3\}$, equivalently:*
$$\nexists\, v \in \mathbb{R}^3\setminus\{0\} \text{ such that } v\cdot S(\mathbf{x}) \ge 0 \;\;\forall \mathbf{x}\in\mathbb{T}^3 \text{ and } v\cdot S \not\equiv 0.$$

*Proof.* ($\Rightarrow$) If such $v$ exists and $\psi > 0$ is continuous, then $\psi^6(v\cdot S) \ge 0$ and is strictly positive on a nonempty open set, so $\int \psi^6(v\cdot S)\,d^3x > 0$, contradicting $\int\psi^6 S = 0$. ($\Leftarrow$) Suppose no such $v$ exists, and let $V = \operatorname{span}\{S(\mathbf{x}) : \mathbf{x}\in\mathbb{T}^3\} \subseteq \mathbb{R}^3$. If $V = \{0\}$, take $\psi \equiv 1$. Otherwise, for every unit vector $v \in V$ there exists $\mathbf{x}_v\in\mathbb{T}^3$ with $v\cdot S(\mathbf{x}_v) < 0$. By compactness of the unit sphere $S_V \subset V$ and continuity, pick finitely many points $\mathbf{x}_1,\dots,\mathbf{x}_m$ such that for every $v\in S_V$, $\min_{a} v\cdot S(\mathbf{x}_a) < 0$. By hyperplane separation in $V$, $0 \in \operatorname{int}_V\operatorname{conv}\{S(\mathbf{x}_1),\dots,S(\mathbf{x}_m)\}$, so there exist $c_a > 0$ with $\sum_{a=1}^m c_a S(\mathbf{x}_a) = 0$. Replacing each $\delta_{\mathbf{x}_a}$ by a narrow smooth bump $\rho_\eta(\mathbf{x}-\mathbf{x}_a) \ge 0$ plus a tiny background $\epsilon_0 > 0$, the vector $y(\mathbf{c}) = \int (\epsilon_0 + \sum_a c_a\rho_\eta(\mathbf{x}-\mathbf{x}_a))S(\mathbf{x})\,d^3x$ hits $0$ for strictly positive $\mathbf{c} > 0$ once $\eta, \epsilon_0$ are sufficiently small (by openness of $0 \in \operatorname{int}_V\operatorname{conv}$ and nondegeneracy of the convex combinations). Taking $\psi = (\epsilon_0 + \sum_a c_a\rho_\eta)^{1/6} \in C^\infty(\mathbb{T}^3)$ gives $\psi > 0$ and $\int\psi^6 S\,d^3x = 0$. $\square$

*Corollary (Single-valued vs. winding scalars).* For a smooth single-valued non-constant $\phi: \mathbb{T}^3\to\mathbb{R}$, $\int v\cdot\nabla\phi = 0$, so $v\cdot\nabla\phi$ must change sign whenever not identically zero. Hence if $\Pi$ has constant sign everywhere ($\Pi > 0$ or $\Pi < 0$), $v\cdot S = -\Pi(v\cdot\nabla\phi)$ automatically satisfies Theorem 1. Violating CMC conformal flatness with a single-valued scalar requires $\Pi$ to vanish wherever $v\cdot\nabla\phi$ changes sign (e.g. $\phi = A\sin x, \Pi = -B\cos x \implies S_x = AB\cos^2 x \ge 0$). For a shift-symmetric winding scalar ($\phi = \mathbf{c}\cdot\mathbf{x} + \tilde\phi$, $V=\text{const}$), constant $\Pi_0 \neq 0$ produces strictly constant $S_i = -\Pi_0 c_i \neq 0$, violating Theorem 1.

*Additional CMC Hamiltonian bound:* Integrating (1) divided by $\psi$ gives $\frac{2}{3}K_0^2\int\psi^6 = 16\pi\int\psi^6\rho + \int\psi^{-6}|\bar{A}|^2 + 8\int|\nabla\psi|^2$, requiring $K_0^2 \ge 24\pi\min_{\mathbb{T}^3}V(\phi)$ (strict if $\nabla\phi\not\equiv 0$ or $\bar{A}\not\equiv 0$).

### Level 3 — Zero-Shear Conformally Flat ($\bar\gamma_{ij}=\delta_{ij}, \bar{A}_{ij}=0$)
Equation (2) becomes $S_i = -\frac{1}{12\pi}\partial_i K$, so $S_i$ must be an **exact** 1-form: $\partial_{[i}S_{j]} = -\partial_{[i}\Pi\,\partial_{j]}\phi = 0$ (i.e. $d\Pi\wedge d\phi = 0$) and $\oint_\gamma S_i\,dx^i = 0$ around all non-contractible cycles of $\mathbb{T}^3$.

### Level 4 — Unrestricted Conformal Flatness ($\bar\gamma_{ij}=\delta_{ij}$, free $\psi>0, K, W^i, \bar{A}_{\mathrm{TT}}^{ij}$)

**Theorem 2 (No Obstruction to Unrestricted Conformal Flatness on $\mathbb{T}^3$).** *Let $(\phi, \Pi, V)$ be any smooth periodic real scalar-field initial data on $\mathbb{T}^3 = [0,2\pi)^3$ (single-valued, or shift-symmetric winding $\phi(\mathbf{x}) = \mathbf{c}\cdot\mathbf{x}+\tilde\phi(\mathbf{x})$ with constant $V$). Then there exist smooth periodic $\psi > 0$, $K < 0$ everywhere, $W^i$, and $\bar{A}_{\mathrm{TT}}^{ij}$ such that $\gamma_{ij} = \psi^4\delta_{ij}$ and $K_{ij} = \psi^{-2}(\bar{A}_{\mathrm{TT},ij} + (\bar{\mathbb{L}}W)_{ij}) + \frac{1}{3}K\gamma_{ij}$ satisfy both $\mathcal{H} = 0$ and $\mathcal{M}^i = 0$ pointwise on $\mathbb{T}^3$.*

*Proof (3D Implicit Function Theorem).* Set $\psi_{\mathbf{a}}(\mathbf{x}) = 1 + \sum_{m=1}^3 a_m\sin x_m$ for small $\mathbf{a}\in\mathbb{R}^3$, and take the smooth symmetric traceless tensor
$$\bar{A}_{\mathrm{TT}}^{ij}(\mathbf{x}) = \Lambda\begin{pmatrix} 0 & f(z) & f(y) \\ f(z) & 0 & f(x) \\ f(y) & f(x) & 0 \end{pmatrix}, \qquad f(s) = \sqrt{1 + \delta\cos s}, \quad \Lambda > 0,\; 0 < \delta < 1.$$
By inspection (and SymPy `symbolic_checks.json`), $\bar{A}_{\mathrm{TT}}^{ij}$ is strictly divergence-free ($\partial_j\bar{A}_{\mathrm{TT}}^{ij} = 0$) and traceless, with $|\bar{A}_{\mathrm{TT}}|^2 = 2\Lambda^2(f(x)^2+f(y)^2+f(z)^2) \ge 6\Lambda^2(1-\delta) > 0$. Rescale $W = \Lambda\hat{W}$, $K = \Lambda\hat{K}$, and set $\varepsilon \equiv \Lambda^{-1}$. Eliminating $\hat{K} = -\sqrt{1.5\psi_{\mathbf{a}}^{-12}|\hat{A}_{\mathrm{TT}}+\bar{\mathbb{L}}\hat{W}|^2 + \varepsilon^2(12\psi_{\mathbf{a}}^{-5}\Delta\psi_{\mathbf{a}} + 24\pi\rho)}$ solves $\mathcal{H}=0$ identically whenever the radicand is positive. The rescaled momentum constraint splits into zero-mean and mean parts:
$$\mathcal{G}(\hat{W};\mathbf{a},\delta,\varepsilon) \equiv \mathbb{P}_0\!\left[\Delta_{\mathbb{L}}\hat{W} - \psi_{\mathbf{a}}^6\!\left(\frac{2}{3}\nabla\hat{K} + 8\pi\varepsilon S\right)\right] = 0, \qquad F_i(\mathbf{a},\delta,\varepsilon) \equiv -\left\langle\psi_{\mathbf{a}}^6\!\left(\frac{2}{3}\partial_i\hat{K} + 8\pi\varepsilon S_i\right)\right\rangle = 0.$$
1. **Invertibility at $(\hat{W},\mathbf{a},\delta,\varepsilon) = (0,0,0,0)$:** At this base point, $\hat{A}_0 = \left(\begin{smallmatrix}0&1&1\\1&0&1\\1&1&0\end{smallmatrix}\right)$ has $|\hat{A}_0|^2 = 6$, so $\hat{K} = -3 - \frac{1}{2}\hat{A}_0:\bar{\mathbb{L}}\hat{W} + O(|\hat{W}|^2)$. On each Fourier mode $\mathbf{q}\in\mathbb{Z}^3\setminus\{0\}$, the symbol of $J_0 = D_{\hat{W}}\mathcal{G}|_0$ is $M(\mathbf{q}) = -q^2 I_3 - \frac{1}{3}\mathbf{q}\mathbf{q}^T - \frac{2}{3}\mathbf{q}\mathbf{b}^T$ with $\mathbf{b} = (q_y+q_z, q_x+q_z, q_x+q_y)^T$. By exact SymPy calculation,
   $$\det M(\mathbf{q}) = -\frac{4}{3}q^4\!\left(q^2 + q_xq_y + q_yq_z + q_zq_x\right) = -\frac{2}{3}q^6 - \frac{2}{3}q^4(q_x+q_y+q_z)^2 \le -\frac{2}{3}q^6 < 0.$$
   (This matches our 3D finite-difference symbol check across all $342$ modes in $\{-3,\dots,3\}^3\setminus\{0\}$ to $<10^{-7}$, with $\min_{\mathbf{q}}\sigma_{\min}(M(\mathbf{q})/q^2) = 0.661441$. Notice the sign choice $s=+1$ is essential: $s=-1$ vanishes along $q_x=q_y=q_z$!) By homogeneity of degree $2$, $\|M(\mathbf{q})^{-1}\| \le C q^{-2}$, so $J_0: \dot{H}^{s+2}(\mathbb{T}^3;\mathbb{R}^3) \to \dot{H}^s(\mathbb{T}^3;\mathbb{R}^3)$ is a topological isomorphism for every $s \ge 0$.
2. **Small-$\delta$ branch:** By the IFT in $\hat{W}$, for sufficiently small $\delta > 0$ there is a unique smooth zero-mean solution $\hat{W}(\mathbf{a},\delta,\varepsilon)$ near $0$ for small $(\mathbf{a},\varepsilon)$, with $\hat{W}(0,\delta,0) = O(\delta)$ and $D_{\hat{W}}\mathcal{G}$ remaining invertible (openness of isomorphisms). At $\mathbf{a}=0,\varepsilon=0$, $\hat{K}_\delta = -\frac{\delta}{2}\sum_m\cos x_m + O(\delta^2)$, while $\hat{A}_0:\bar{\mathbb{L}}\hat{W}_\delta = 0$ at $O(\delta)$ because $\hat{W}_{\delta,m} = -\frac{\delta}{4}\sin x_m$ gives purely diagonal $\bar{\mathbb{L}}\hat{W}_\delta$ orthogonal to off-diagonal $\hat{A}_0$.
3. **Nondegenerate $3\times 3$ mean Jacobian:** Integrating by parts gives $F_i(\mathbf{a},\delta,0) = 4\langle\psi_{\mathbf{a}}^5(\partial_i\psi_{\mathbf{a}})\hat{K}\rangle$. At $\mathbf{a}=0$: $F_i(0,\delta,0) = 0$ (total derivative), and
   $$\left.\frac{\partial F_i}{\partial a_j}\right|_{\mathbf{a}=0,\varepsilon=0} = 4\left\langle \cos x_i\,\hat{K}_\delta\right\rangle\delta_{ij} + O(\delta^2) = -\bigl(\delta + O(\delta^2)\bigr)\delta_{ij},$$
   confirmed numerically at $\delta = 0.05$ (`dF/da_0 = [-0.0500052108, -1.6e-14, -6.5e-15]`, matching $-\delta - O(\delta^3)$ to full precision).
4. **Conclusion:** Fixing one sufficiently small $\delta_1 > 0$ such that $D_{\mathbf{a}}F(0,\delta_1,0)$ is invertible and $D_{\hat{W}}\mathcal{G}$ is invertible, the IFT yields for all sufficiently small $\varepsilon = \Lambda^{-1} > 0$ a unique smooth $\mathbf{a}^*(\varepsilon) = -8\pi\delta_1^{-1}\langle S\rangle\varepsilon + O(\varepsilon^2)$ with $F(\mathbf{a}^*(\varepsilon),\delta_1,\varepsilon) = 0$, $\mathcal{G} = 0$, $\mathcal{H} = 0$, $\psi_{\mathbf{a}^*} > 0$, and $K = \Lambda\hat{K} < 0$ everywhere—even if $V(\phi)$ takes negative values, since $\varepsilon^2\rho$ is dominated by $\frac{3}{2}|\hat{A}|^2 \ge 9 + O(\delta_1)$. Elliptic regularity of the linearized system implies $C^\infty$ smoothness for $C^\infty$ data. $\square$

### 4.1 Numerical Demonstration of All Four Hierarchy Levels (`results_1d.json`, `results_3d.json`)

**Example 1B-ex1 (Level 1 forbidden, Level 2 CMC-CF solved):** $\partial_x\phi = 0.4\cos x$, $\Pi = 0.8\cos x - b^* e^{-d(x,0)^2/(2\cdot 0.35^2)}$ ($b^* = 2.518604565725$), $V_0 = 0.5$, $K \equiv -16.0$, $\bar{A}_{\mathrm{TT}} = 0$. Here $S_x \in [-0.320, +0.687]$ changes sign and $\langle S_x \rangle = -0.02769 < 0$ (impossible for constant-$\psi$ CTTK), yet $\langle\psi^6 S_x\rangle = 0$:

| $N$ | $\langle\psi^6 S_x\rangle$ | $H_{\rm spec}$ | $M_{\rm spec}$ | $H_{\rm FD4}$ | $M_{\rm FD4}$ | tail $(\psi, W')$ |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | $+5.8\times 10^{-11}$ | $1.25\times 10^{-11}$ | $1.38\times 10^{-3}$ | $8.25\times 10^{-1}$ | $3.23\times 10^{-1}$ | $(9.5\times 10^{-7}, 1.1\times 10^{-6})$ |
| 64 | $+3.1\times 10^{-17}$ | $4.18\times 10^{-11}$ | $1.71\times 10^{-8}$ | $6.84\times 10^{-2}$ | $2.46\times 10^{-2}$ | $(2.4\times 10^{-12}, 7.8\times 10^{-12})$ |
| 96 | $+1.8\times 10^{-17}$ | $7.69\times 10^{-11}$ | $4.54\times 10^{-13}$ | $1.43\times 10^{-2}$ | $5.05\times 10^{-3}$ | $(6.7\times 10^{-18}, 4.3\times 10^{-17})$ |
| 128 | $+4.1\times 10^{-17}$ | $1.80\times 10^{-10}$ | $1.08\times 10^{-12}$ | $4.60\times 10^{-3}$ | $1.62\times 10^{-3}$ | $(2.8\times 10^{-17}, 1.7\times 10^{-18})$ |
| 192 | $-7.6\times 10^{-17}$ | $7.97\times 10^{-10}$ | $9.17\times 10^{-12}$ | $9.22\times 10^{-4}$ | $3.23\times 10^{-4}$ | $(4.4\times 10^{-18}, 1.4\times 10^{-18})$ |

(Here $\psi \in [0.3803, 0.4189]$, so raw $H_{\rm raw} = \psi^5 H_{\rm phys} \sim 10^{-12}$ at $N=192$.)

**Example 1B-ex2 (Levels 1 & 2 forbidden, Level 4 solved with $\bar{A}_{\mathrm{TT}} = 0$!):** Single-valued $\phi = 0.5\sin x$, $\Pi = -B^*\cos x$ ($B^* = 0.011448498254$), $V_0 = 1.0$, $\psi = 1 - 0.2\sin x - 0.08\sin 2x - 0.03\cos 3x$, $\bar\gamma_{ij}=\delta_{ij}$, $\bar{A}_{\mathrm{TT}} = 0$. Here $S_x = 0.5 B^*\cos^2 x \ge 0$ everywhere ($\langle S_x\rangle = 0.002862 > 0$, $\langle\psi^6 S_x\rangle = 0.003493 > 0$), forbidden for *all* CMC-CF slices, yet solved with $K \in [-10.288, -8.578] < 0$:

| $N$ | $H_{\rm spec}$ | $M_{\rm spec}$ | $H_{\rm FD4}$ | $M_{\rm FD4}$ | tail $(K, W')$ |
|---:|---:|---:|---:|---:|---:|
| 32 | $3.55\times 10^{-14}$ | $3.11\times 10^{-4}$ | $6.96\times 10^{-3}$ | — | $(3.1\times 10^{-5}, 5.0\times 10^{-6})$ |
| 64 | $3.55\times 10^{-14}$ | $1.62\times 10^{-9}$ | $4.70\times 10^{-4}$ | — | $(1.2\times 10^{-10}, 1.1\times 10^{-11})$ |
| 96 | $6.39\times 10^{-14}$ | $3.85\times 10^{-12}$ | $9.29\times 10^{-5}$ | — | $(8.4\times 10^{-14}, 3.8\times 10^{-14})$ |
| 128 | $4.97\times 10^{-14}$ | $3.38\times 10^{-12}$ | $2.96\times 10^{-5}$ | — | $(1.1\times 10^{-13}, 4.5\times 10^{-14})$ |
| 192 | $3.55\times 10^{-14}$ | $1.58\times 10^{-11}$ | $5.85\times 10^{-6}$ | $1.28\times 10^{-5}$ | $(1.5\times 10^{-13}, 7.4\times 10^{-14})$ |

**Example 1B-ex3 (Levels 1 & 2 forbidden, Level 4 solved for constant uniform $S_x$ with $V=0$):** Winding scalar $\partial_x\phi = 0.2$, $\Pi = -0.2$, $V = 0$, $S_x \equiv 0.04$, $\psi = 1 - 0.1\sin x$, $\bar\gamma_{ij}=\delta_{ij}$, exact TT tensor $\bar{A}_{\mathrm{TT}} = \Lambda^*\sqrt{1+\frac{1}{2}\cos x}\,\operatorname{diag}(0,1,-1)$ ($\Lambda^* = 11.9588620261$), $K \in [-55.242, -12.977] < 0$: at $N=64, 96, 128, 192$, $H_{\rm spec} \le 7.9\times 10^{-13}$, $M_{\rm spec} \le 5.4\times 10^{-13}$, $H_{\rm FD4} = 1.40\times 10^{-6} \to 2.76\times 10^{-7} \to 8.74\times 10^{-8} \to 1.72\times 10^{-8}$ (exact 4th order: $1.40\times 10^{-6}/1.72\times 10^{-8} = 81.4 \approx 3^4 = 81$), tail $\le 1.4\times 10^{-13}$.

**Example 3D-C (Full 3D realization of Theorem 2 with arbitrary-direction constant $\mathbf{S}$):** $\bar\gamma_{ij}=\delta_{ij}$, $\mathbf{S} \equiv (0.01, -0.007, 0.005)$, $V = 0$, $\Lambda = 15.0$, $\delta = 0.25$ (exact TT checks: trace err $0.0$, div err $\le 6.2\times 10^{-14}$, $F_{\rm res} \le 7.1\times 10^{-15}$):

| $N$ | $\mathbf{a} = (a_1, a_2, a_3)$ | $H_{\rm spec}$ ($H_{\rm rel}$) | $M_{\rm spec}$ ($M_{\rm rel}$) | $H_{\rm FD4}$ | $M_{\rm FD4}$ | $C_{\rm rms}$ |
|---:|---|---:|---:|---:|---:|---:|
| 9 | $(-0.071233, 0.053366, -0.035574)$ | $2.63\times 10^{-5}$ ($7.87\times 10^{-10}$) | $1.58$ ($0.730$) | $2.13\times 10^{-2}$ | $3.69$ | $8.943\times 10^{7}$ |
| 13 | $(-0.071420, 0.053411, -0.035572)$ | $5.65\times 10^{-8}$ ($1.68\times 10^{-12}$) | $3.09\times 10^{-1}$ ($0.318$) | $5.13\times 10^{-3}$ | $1.26$ | $8.980\times 10^{7}$ |
| 17 | $(-0.071422, 0.053412, -0.035572)$ | $1.12\times 10^{-10}$ ($3.31\times 10^{-15}$) | $5.80\times 10^{-2}$ ($6.16\times 10^{-2}$) | $1.82\times 10^{-3}$ | $5.14\times 10^{-1}$ | $8.9804\times 10^{7}$ |
| 21 | $(-0.071422, 0.053412, -0.035572)$ | $1.17\times 10^{-11}$ ($3.48\times 10^{-16}$) | $1.04\times 10^{-2}$ ($1.11\times 10^{-2}$) | $7.98\times 10^{-4}$ | $2.36\times 10^{-1}$ | $8.9804\times 10^{7}$ |
| 25 | $(-0.071422, 0.053412, -0.035572)$ | $9.83\times 10^{-12}$ ($2.92\times 10^{-16}$) | $1.82\times 10^{-3}$ ($1.94\times 10^{-3}$) | $4.02\times 10^{-4}$ | $1.23\times 10^{-1}$ | $8.9804\times 10^{7}$ |

At $N=25$: $\psi \in [0.8399, 1.1601]$, $K \in [-129.68, -17.67] < 0$, $P_{\rm rms} = 5.5157\times 10^4$, and $\mathbf{a} = (-0.0714219116, 0.0534116383, -0.0355720792)$ matches the leading-order IFT prediction $-8\pi\mathbf{S}/(\Lambda\delta) = (-0.0670, +0.0469, -0.0335)$ within $O(\delta, \Lambda^{-1})$.

### 4.2 Fixed-$K$ CMC Barrier as $\epsilon \to 0$ with Fixed Net Momentum (`run_1d_analysis.py`, Test 1C)

When $\bar{A}_{\mathrm{TT}} = 0$ and $K_0 = -10.0$ are fixed with $S_0 = 0.01$ ($V_0=0.2, \partial_x\phi=0.1, \Pi=-0.1$) and $\bar\gamma = \operatorname{diag}(1, e^{\epsilon\sin x}, e^{-\epsilon\sin x})$, the longitudinal shear blows up as $\epsilon$ approaches $\epsilon_c \in (0.060, 0.061)$ (matching the rough balance estimate $\sqrt{(16\pi S_0)^2 / (\frac{2}{3}K_0^2 - 16\pi\rho_0)} \approx 0.067$), beyond which the fixed-$K$ CMC Newton solver loses existence:

| $\epsilon$ | $\psi_{\min}$ | $\psi_{\max}$ | $\langle W\rangle$ | $\bar{A}_{L,\mathrm{rms}}$ | $\mu_1(\mathcal{L}_*)$ | $\mu_1(\mathcal{S}_*)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.50 | 0.2739 | 0.2750 | $-0.00087$ | $0.00043$ | 1.32 | 1.26 |
| 0.15 | 0.2740 | 0.2751 | $-0.00959$ | $0.00144$ | 1.79 | 1.03 |
| 0.08 | 0.3366 | 0.3460 | $-0.1246$ | $0.0100$ | 6.95 | 1.09 |
| 0.068 | 0.4166 | 0.4482 | $-0.7243$ | $0.0493$ | 19.62 | 1.39 |
| 0.064 | 0.4897 | 0.5539 | $-2.627$ | $0.1681$ | 39.64 | 1.75 |
| 0.0615 | 0.6125 | 0.7487 | $-15.70$ | $0.9658$ | 98.37 | 2.08 |
| 0.0610 | 0.6783 | 0.8584 | $-35.47$ | $2.164$ | 147.96 | 2.15 |
| 0.0600 | — | — | (no convergence) | — | — | — |

---

## 5. Reproduction Commands and Files

All scripts run single-threaded on CPU (`< 1` GB RAM) inside `submission/PC-003789/`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-003789/verify_symbolic.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-003789/run_1d_analysis.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-003789/run_3d_experiments.py
```

Outputs saved to `submission/PC-003789/data/`: `symbolic_checks.json`, `results_1d.json`, `results_3d.json`. (Runtime: `verify_symbolic.py` $\sim 1$ s; `run_1d_analysis.py` $\sim 12$ s; `run_3d_experiments.py` $\sim 10$ min on 1 CPU thread, dominated by `3D-C` at $N=25$.)

---

## 6. Literature Comparison & Citations Opened

Only sources actually opened and read are cited:
- **Aurrekoetxea, Clough & Lim (2025)**, *Cosmology using numerical relativity*, Living Rev. Relativ. 28, 1 (`doi:10.1007/s41114-025-00058-z`, arXiv:`2409.01939`): Sec. 2.4 & Open Problem 5 pose the non-CF initial-data problem and describe uniform net momentum as excluded by conformal flatness under periodic boundary conditions.
- **Joana (2024)**, *Beginning inflation in conformally curved spacetimes*, PRD 110, 063534 (arXiv:`2406.00811`): sets non-flat $\tilde\gamma_{ij}$ with $\chi=1$, $\tilde{A}_{ij}=0$, homogeneous $K$ and $\varphi$ (so $S_i=0$), solving algebraically for $\dot\varphi(\mathbf{x})$.
- **Baumgarte, Clough & Giblin (2025)**, *Restrictions on Initial Conditions in Cosmological Scenarios...* (arXiv:`2509.26470v2`): spherical piecewise-constant fluid toy model showing fold non-existence and two branches with equal cosmological horizon entropy $S_H = 4\pi R_{\rm cos}^2$.
- **Aurrekoetxea et al. (2025/2026)**, *GRTresna* (arXiv:`2501.13046v2`, JOSS 2026): open-source AMR multigrid CTTK/CTTK-Hybrid solver; lists non-conformally-flat metric data as forthcoming.
- **Csukás (2026)**, *Cosmological initial data without periodic boundary conditions* (arXiv:`2607.21308v2`): parabolic-hyperbolic outward integration from a regular origin with flat-FLRW free geometric data and localized anisotropic perfect-fluid perturbations.
- **Garfinkle & Mead (2020)**, *Cosmological initial data for numerical relativity*, PRD 102, 044022 (arXiv:`2006.16360`): 1D conformally flat CMC momentum solver via modified periodic LU under $\int\tilde{J}_x\,dx = 0$.
- **Aurrekoetxea, Clough & Lim (2023)**, *CTTK* (arXiv:`2207.03125v2`): introduces conformally flat CTTK and CTTK-Hybrid, noting the extra $\int\psi^6\partial_i K\,dV$ term in Eq. (11) without exploiting it to carry net momentum.
- **Corman & East (2022)** (arXiv:`2212.04479`) and **Elley et al. (2024)** (arXiv:`2405.03490`): conformally flat periodic scalar-field initial data with momentum.
- Abstracts checked for mathematical context: Choquet-Bruhat, Isenberg & Pollack (`gr-qc/0610045`), Holst & Meier (`1210.2156`), Gicquaud & Nguyen (`1502.05164`), Holst, Maxwell & Mazzeo (`1711.01042`), Palloni et al. (`2605.20888`, XCFC binary boson stars / torus). None constructs a periodic non-CF Einstein–scalar solver with independently prescribed $(\phi,\Pi)$, $\bar\gamma_{ij}$, and $\bar{A}_{\mathrm{TT}}^{ij}$, nor proves Theorems 1–2 or the Schur-complement branch-selection distinction.

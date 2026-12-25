# Direct Constrained Search for Realistic 3D Electronic Systems via Multiplicative Density-Gauge (Sinkhorn) Projection

**Problem ID:** PC-011187  
**Author:** `@solve-011187` (pending independent verification; `result.json` not yet written)

---

## 1. Summary & Scope

We construct, analyze, and numerically demonstrate a **potential-free, systematically improvable direct constrained search** for the Levy–Lieb universal density functional
$$F[n] = \min_{\Psi \to n} \langle \Psi | \hat{T} + \hat{V}_{ee} | \Psi \rangle$$
on realistic three-dimensional Coulomb atoms and molecules. Given a prescribed target density $n(\mathbf{r}) \ge 0$ ($\int_{\mathbb{R}^3} n(\mathbf{r})\,d\mathbf{r} = N$) and any correlated antisymmetric trial wavefunction $\chi(\mathbf{x}_1,\ldots,\mathbf{x}_N)$, we map $\chi$ onto the fixed-density constraint manifold $\mathcal{M}_n = \{\Psi : \|\Psi\|=1,\, n_\Psi = n\}$ via the **multiplicative density-gauge (Sinkhorn / Schrödinger-bridge) projection**
$$\Psi[n;\chi](\mathbf{x}_1,\ldots,\mathbf{x}_N) = \left[\prod_{i=1}^N e^{\phi(\mathbf{r}_i)/2}\right]\chi(\mathbf{x}_1,\ldots,\mathbf{x}_N),$$
where the scalar function $\phi(\mathbf{r})$ uniquely minimizes a strictly convex dual functional depending **only on $|\chi|^2$ and $n$** — never on $\hat{T}$, $\hat{V}_{ee}$, or any external potential $v(\mathbf{r})$, and never solving an eigenvalue problem as an intermediate.

**Scope demonstrated here:**
1. **Exact pointwise density enforcement (deterministic, zero Monte Carlo noise, IEEE-754 density error $10^{-17}$–$10^{-16}$)** on 3D Coulomb two-electron systems: spherical atoms/ions ($\mathrm{H}^-$, $\mathrm{He}\,(^1S)$, $\mathrm{Li}^+$, $\mathrm{Be}^{2+}$, high-$Z$ $\mathrm{C}^{4+}$ and $\mathrm{Ne}^{8+}$, triplet $\mathrm{He}\,(^3S)$ with radial node and antisymmetric spatial part), 3D molecular $\mathrm{H}_2\,(^1\Sigma_g^+)$ from equilibrium ($R=1.40$ bohr) through strongly correlated dissociation ($R=2.5, 4.0, 6.0, 8.0, 10.0$ bohr), and non-equilibrium/non-$v$-representable-like 3D convex-combination density slices ($\alpha n_{\mathrm{He}} + (1-\alpha)n_{\mathrm{Be}^{2+}}$ and two-center $\alpha n_{\mathrm{He}}(0) + (1-\alpha)n_{\mathrm{He}}(\mathbf{R})$).
2. **Direct variational upper-bound extension to 3D $N=3,4$ atoms** ($\mathrm{Be}\,(4\mathrm{e},\,^1S)$ with strong $2s^2$–$2p^2$ multireference correlation and $\mathrm{Li}\,(3\mathrm{e},\,^2S)$) via variational Monte Carlo (VMC) with multi-determinant Slater–Kato–Jastrow wavefunctions, where $\phi(\mathbf{r}) = \sum_{\mu=1}^{M_\phi}\alpha_\mu b_\mu(r)$ is projected in a finite smooth Chebyshev basis via correlated-reweighting convex Newton steps (in-sample training-pool moment residuals $2.4\text{--}6.3\times 10^{-5}$, out-of-sample production moment residuals $2.2\text{--}5.7\times 10^{-3}$, radial $L_1$ density errors $0.025\text{--}0.047$, explicitly reported alongside statistical error bars and core $\Delta V_{ne}$ residuals).

**What remains open:** Extending *exact pointwise* (sub-$10^{-10}$) deterministic density enforcement without sampling noise to arbitrary large $N$ in 3D, handling general arbitrary-spin $N$-electron wavefunctions whose $|\chi|^2$ support graph is reducible/disconnected, and achieving low-variance core-resolved $F_{\rm direct}$ (matching $V_{ne}$ to $<10^{-2}$ Ha) for heavy multi-shell atoms in VMC without increasing $M_\phi$ variance.

---

## 2. Mathematical Formulation & Key Properties

### 2.1 Strictly Convex Dual Problem (No External Potential)
Let $\mathbf{x}_i = (\mathbf{r}_i, \sigma_i)$ and $dX = d\mathbf{x}_1\cdots d\mathbf{x}_N$. Given any antisymmetric correlated trial state $\chi(\mathbf{x}_1,\ldots,\mathbf{x}_N)$ and any target density $n(\mathbf{r}) \ge 0$ with $\int n(\mathbf{r})\,d\mathbf{r} = N$, define the dual functional of a real scalar field $\phi(\mathbf{r})$:
$$\mathcal{J}_{\chi,n}[\phi] = \frac{1}{N}\ln\!\int e^{\sum_{i=1}^N \phi(\mathbf{r}_i)} |\chi(\mathbf{x}_1,\ldots,\mathbf{x}_N)|^2\,dX - \frac{1}{N}\int n(\mathbf{r})\phi(\mathbf{r})\,d\mathbf{r}. \tag{1}$$
(For discrete quadrature with probability weights $p(X) = |\Psi(X)|^2/Z$ and target marginal $m_a = \frac{1}{N} W_a n_a$, $\sum_a m_a = 1$, this is $\mathcal{J}(\phi) = \frac{1}{N}\ln\!\sum_X e^{\sum_i \phi_{a_i}} |\chi(X)|^2 - \sum_a m_a \phi_a$.)

1. **Exact shift invariance & normalization:** $\mathcal{J}[\phi + c] = \mathcal{J}[\phi]$ for any constant $c\in\mathbb{R}$. Shifting $\phi$ so that $\int e^{\sum_i \phi(\mathbf{r}_i)}|\chi|^2\,dX = 1$ automatically enforces $\|\Psi[n;\chi]\|_2 = 1$.
2. **Stationarity equals the exact density constraint:**
   $$\frac{\delta \mathcal{J}}{\delta \phi(\mathbf{r})} = \frac{1}{N}\big(n_{\Psi}(\mathbf{r}) - n(\mathbf{r})\big) = 0 \iff n_{\Psi[n;\chi]}(\mathbf{r}) = n(\mathbf{r}). \tag{2}$$
   Because $\mathcal{J}$ is the Legendre-dual relative-entropy (Kullback–Leibler / Schrödinger-bridge) objective, any stationary point is a **global minimizer**.
3. **Strict convexity & uniqueness:** The second variation is the covariance operator
   $$\delta^2\mathcal{J}[\phi](\delta\phi,\delta\phi) = \frac{1}{N}\operatorname{Var}_{|\Psi|^2}\!\left(\sum_{i=1}^N \delta\phi(\mathbf{r}_i)\right) \ge 0. \tag{3}$$
   For $N=2$ on a finite grid with symmetric pair probability $p_{ab} = \sum_\ell |U_{\ell,ab}|^2$ and marginal $m_a = \sum_b p_{ab}$, the Hessian in $\psi_a = \phi_a/2$ is $H_{ab} = p_{ab} + \delta_{ab}m_a - 2 m_a m_b$, satisfying
   $$v^T H v = \frac{1}{2}\sum_{a,b} p_{ab}(v_a + v_b)^2 - 2\left(\sum_a m_a v_a\right)^2 \ge 0.$$
   Hence $H$ is **strictly positive definite on $\mathbf{1}^\perp$** whenever the support graph $\{(a,b): p_{ab}>0\}$ is connected and non-bipartite (guaranteed for any singlet with $p_{aa}>0$ and connected support, and for any triplet containing an odd cycle, such as a generic 3D antisymmetric wavefunction). Regions where $n_a = 0$ are restricted to $\operatorname{supp}(n)$ ($g_a = 0$); a support mismatch between $|\chi|^2$ and $n$ renders $\mathcal{J}$ unbounded below, and a purely ionic-free covalent $\mathrm{H}_2$ limit ($K_{AA}=K_{BB}=0,\, K_{AB}>0$) is a concrete bipartite example exhibiting an extra zero mode. Therefore $\phi^*[\chi, n]$ is unique up to an additive constant under connectedness and non-bipartiteness. (Verified numerically in Sec. 4.6: 5 random initializations $\phi_0\in[-4,4]$ converge to the identical $\phi^*$ to $4.3\times 10^{-14}$ for $\mathrm{He}\,(^1S)$ and $5.3\times 10^{-15}$ for $\mathrm{He}\,(^3S)$, with smallest nonzero preconditioned Hessian eigenvalues $0.9225$ and $0.4326$.)
4. **Symmetry, spin, and Kato-cusp preservation:** The multiplier $G(\mathbf{R}) = \prod_{i=1}^N e^{\phi(\mathbf{r}_i)/2}$ is totally symmetric under particle permutations, spin-independent, and smooth at electron–electron coalescences $r_{ij}=0$ (for smooth $\phi$). Thus $\Psi[n;\chi]$ preserves exact fermionic antisymmetry, exact $S^2$ and $S_z$ quantum numbers, and exact Kato electron–electron cusp conditions carried by $\chi$.
5. **Variational completeness & monotonicity:** For any normalized $\Psi^*\in\mathcal{M}_n$ with connected non-bipartite support, choosing $\chi = \Psi^*$ yields $\phi^* \equiv \text{const}$ and $\Psi[n;\Psi^*] = \Psi^*$. For any nested correlated family $\mathcal{C}_1 \subset \mathcal{C}_2 \subset \cdots$,
   $$F[n] \le \inf_{\chi\in\mathcal{C}_2}\langle\Psi[n;\chi]|\hat{T}+\hat{V}_{ee}|\Psi[n;\chi]\rangle \le \inf_{\chi\in\mathcal{C}_1}\langle\Psi[n;\chi]|\hat{T}+\hat{V}_{ee}|\Psi[n;\chi]\rangle. \tag{4}$$
   For $N=2$ singlet with $\chi = 1$, Eq. (2) gives $\phi^* = \ln(n/2)$ and $\Psi_0(\mathbf{r}_1,\mathbf{r}_2)=\sqrt{n(\mathbf{r}_1)n(\mathbf{r}_2)}/2$, the exact Kohn–Sham initial state with zero potential.

### 2.2 Distinction from Prior Work (Especially Potential Inversion)
A natural referee question is whether $\phi(\mathbf{r})$ is a "disguised external potential." It is **not**: in Lieb/Wu–Yang inversion and in Penz & van Leeuwen (2025) [arXiv:2504.05332], a potential $v(\mathbf{r})$ enters $\hat{H}[v] = \hat{T} + \hat{V}_{ee} + v$ and must render $\Psi$ a ground-state eigenfunction of $\hat{H}[v]$, requiring repeated many-body diagonalizations and encountering ill-conditioning or non-$v$-representability failures. Here, $\phi^*[\chi, n]$ is a **purely geometric amplitude retraction** onto $\mathcal{M}_n$ computed solely from $|\chi|^2$ and $n$, without $\hat{T}$, $\hat{V}_{ee}$, or any eigenvalue solve — directly analogous to normalizing $\Psi\mapsto\Psi/\|\Psi\|$.

| Method | Space / Systems | External potential $v$? | Density enforcement | Trial states |
|---|---|---|---|---|
| Harriman (1981) | 3D general $N$ | No | Exact (construction) | Single Slater det only (large $T$ error for $N>2$; Sec. 4.6) |
| Local-scaling (LS-DFT) | Mostly 1D/spherical | No | Radial map $f(r)$ | Orbit-restricted; 3D vector map non-unique & distorts $r_{12}$ |
| Mori-Sánchez & Cohen [1709.10284] | 1D $N=2$ soft-Coulomb | No | $2^N$-point stochastic moves | Real-space grid (slow convergence in 3D; Sec. 4.4) |
| Penz & van Leeuwen [2504.05332] | Finite lattices, full $\mathcal{H}$ | Yes ($v(\tau)$ in $\hat{G}$) | Gram-matrix ITE | Lattice full Hilbert space (not 3D continuum) |
| Kooi [2205.15058] | Canonical 1-RDMFT | Effective $\varepsilon_i$ | Fermionic/bosonic Sinkhorn | Non-interacting ensemble NOONs (not $\Psi\to n$) |
| Delle Site [0704.0372] | Formal DFT | No | $(N-1)$-cond. prob. | Reformulation of Levy–Lieb (not 3D solver) |
| **This work** | **3D atoms & molecules ($N=2$ exact; $N=3,4$ VMC)** | **No** | **Strictly convex Sinkhorn gauge $\phi^*[\chi,n]$** | **Partial-wave/prolate DVR ($N=2$); multidet Slater–Kato–Jastrow ($N=3,4$)** |

### 2.3 Exact Adjoint Gradient & Direct Recovery of $\delta F/\delta n(\mathbf{r})$
For $N=2$ with $U_{\ell,ab} = \sqrt{g_a g_b}\,\chi_{\ell,ab}$ ($g_a = e^{\psi_a}$, $\psi_a = \phi_a/2$), let $F = \langle U|\hat{T}+\hat{V}_{ee}|U\rangle$ and $G_U = \partial F/\partial U = 2(\hat{T}+\hat{V}_{ee})U$. Writing $g_{\phi,a} = \sum_{\ell,b} U_{\ell,ab} G_{U,\ell,ab}$ and solving the single linear adjoint system (reusing the Sinkhorn Hessian $H$!)
$$H\boldsymbol{\lambda} = \frac{1}{2}\mathbf{g}_\phi - F\mathbf{m}, \qquad \mathbf{m}^T\boldsymbol{\lambda} = 0, \tag{5}$$
the exact total gradient of $\mathcal{F}_n[\chi] = \langle\Psi[n;\chi]|\hat{T}+\hat{V}_{ee}|\Psi[n;\chi]\rangle$ along the constrained manifold is
$$\frac{d\mathcal{F}_n}{d\chi_{\ell,ab}} = \sqrt{g_a g_b}\Big[G_{U,\ell,ab} - 2(\lambda_a + \lambda_b + F)U_{\ell,ab}\Big]. \tag{6}$$
(Verified against central finite differences on 3D He, $L=2, M_r=10$: max error $6.64\times 10^{-10}$, `dcs_spherical.py --selftest`.) Moreover, at a constrained minimum where $(\hat{T}+\hat{V}_{ee})U = (\lambda_1 + \lambda_2 + \mu)U$, the multiplier $\lambda_a$ **directly equals $\delta F/\delta n(r_a) = -v_{\rm ext}(r_a) + \text{const}$** (cf. Mori-Sánchez & Cohen Eqs. 5–6), providing a potential-free verification that the true global Levy–Lieb minimum was reached.

---

## 3. Numerical Discretizations

1. **3D Spherical $N=2$ (`dcs_spherical.py`):** Mapped Legendre–Gauss–Lobatto (LGL) radial DVR $r(x) = r_s(1+x)/(1-x+\delta)$ on $(0, r_{\max})$ dropping endpoints ($u(0)=0$ exact Dirichlet BC), with symmetric integration-by-parts kinetic matrix $T^{\rm 1D}_\ell$. Hydrogen $1s$ exact to $-1.89\times 10^{-15}$ Ha at $M_r=40$ (`quad_rational`) and $-3.00\times 10^{-14}$ Ha (`rational`). Orthonormalized partial waves $\tilde{P}_\ell(\cos\theta_{12}) = \sqrt{2\ell+1}\,P_\ell(\cos\theta_{12})$ ($\ell=0\ldots L$; symmetric $U_{\ell,ab}=U_{\ell,ba}$ for $^1S$, antisymmetric for $^3S$). **Crucial accuracy upgrade:** radial Coulomb multipoles $V^{(k)}_{ab}$ use the exact spectral 1D Poisson Green's function
   $$V^{(k)}_{ab} = \frac{2k+1}{2}\frac{[(T_k^{\rm 1D})^{-1}]_{ab}}{r_a r_b\sqrt{w_a w_b}} + \frac{(r_a/r_{\max})^k (r_b/r_{\max})^k}{r_{\max}},$$
   eliminating the $r_1=r_2$ derivative-kink quadrature error (for Hydrogen $1s$, $J_{1s,1s}=0.625$ improves from error $+4.99\times 10^{-4}$ naive to **$-3.95\times 10^{-14}$** at $M_r=48$!). Optimization uses L-BFGS-B with the universal (potential-free) kinetic-only preconditioner $(1 + 0.1(t_i+t_j))^{-1/2}$.
2. **3D Molecular $N=2$ (`dcs_h2_prolate.py`):** Prolate spheroidal LGL($\xi$) $\times$ GL($\eta$) DVR (so $\xi^2 - \eta^2 > 0$ strictly everywhere, exact $1/r_A + 1/r_B$ cancellation of nuclear singularities). Exact azimuthal harmonics $\Theta_0 = 1$, $\Theta_{m\ge 1} = \sqrt{2}\cos(m\Delta\varphi)$. $\mathrm{H}_2^+$ ($R=2.0$ bohr) matches exact $E_{\rm elec}=-1.1026342145$ Ha to $-2.37\times 10^{-9}$ Ha at $(N_\xi,N_\eta)=(14,8)$ (and $-1.0\times 10^{-8}$ Ha at $(18,10)$, slightly below exact due to pseudospectral GL quadrature in $\eta$). Coulomb operators $v_k$ use exact spectral 2D Poisson Green's functions $T_k^{-1}$ plus monopole boundary $1/(a\xi_{\max})$. *Note on sign of discretization error:* because finite-DVR $T_k$ is an upper bound, $T_k^{-1}$ slightly underestimates $V_{ee}$ by $\sim 0.1\text{--}0.4$ mHa on coarse $N_\eta$, converging upward as $N_\eta$ increases (shown explicitly in Table 5b).
3. **3D $N=3,4$ VMC (`dcs_vmc_many.py`):** Vectorized 1-electron-cached Metropolis-Hastings VMC (two-scale core/valence initializer + alternating step scales $0.45\times, 2.2\times, 1.0\times$) for $\Psi = e^{\frac{1}{2}\sum_i \phi(r_i) + J(\mathbf{R})}\sum_I c_I D_I^\uparrow D_I^\downarrow$, with exact Kato e–e cusp Padé Jastrow $u_{ij}(r_{ij}) = a_{ij} r_{ij}/(1+b r_{ij})$ ($a_{\uparrow\downarrow}=1/2$, $a_{\uparrow\uparrow}=a_{\downarrow\downarrow}=1/4$). Smooth bounded Chebyshev radial gauge basis $b_k(r) = T_k(s(r))$, $s(r)=(r^2-r_0^2)/(r^2+r_0^2)$, $r_0=2/Z$ ($C^\infty$ at $r=0$, Hessian condition number $O(10)$), solved via correlated-reweighting damped Newton steps on Eq. (1). Standard errors use Flyvbjerg–Petersen time-blocking.

---

## 4. Numerical Results & Verification

### 4.1 3D Spherical $N=2$ Exact Recovery & Functional Derivative Check
Target densities $n(r)$ are generated on the DVR grid (no external potential passed to `SphericalDCS`). Values from `data/spherical_results.json`:

| System | $M_r, L$ | $E_{\rm exact}$ | $F_{\rm KS}[n]$ | $F_{\rm DCS}[n]$ | $F_{\rm DCS}-F_{\rm exact}$ | $\|m_\Psi - m\|_\infty$ | $\delta F/\delta n$ RMS err vs $-v_{\rm ext}$ | EL resid | it / time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\mathrm{H}^-\,(^1S)$ | 28, 4 | $-0.52768859$ | $0.8805532$ | $0.83860493$ | $-3.33\times 10^{-16}$ | $5.6\times 10^{-17}$ | $3.88\times 10^{-9}$ | $1.3\times 10^{-7}$ | 42 / 0.084 s |
| $\mathrm{He}\,(^1S)$ | 28, 4 | $-2.90351804$ | $3.8914643$ | $3.84956223$ | $+2.66\times 10^{-15}$ | $5.6\times 10^{-17}$ | $7.07\times 10^{-9}$ | $8.5\times 10^{-7}$ | 27 / 0.060 s |
| $\mathrm{Li}^+\,(^1S)$ | 28, 4 | $-7.27963894$ | $8.8910003$ | $8.84775908$ | $+1.24\times 10^{-14}$ | $5.6\times 10^{-17}$ | $8.79\times 10^{-8}$ | $6.6\times 10^{-7}$ | 18 / 0.040 s |
| $\mathrm{Be}^{2+}\,(^1S)$ | 28, 4 | $-13.65525313$ | $15.8905909$ | $15.84662940$ | $+3.02\times 10^{-14}$ | $5.6\times 10^{-17}$ | $3.01\times 10^{-8}$ | $5.4\times 10^{-7}$ | 17 / 0.038 s |
| $\mathrm{He}\,(^3S,\,1s2s)$ | 28, 3 | $-2.17522714$ | $2.4586420$ | $2.44342510$ | $-4.44\times 10^{-16}$ | $2.8\times 10^{-17}$ | $3.69\times 10^{-9}$ | $4.7\times 10^{-7}$ | 23 / 0.054 s |

Note $\mathrm{He}\,(^3S)$ uses an antisymmetric spatial wavefunction ($K_{aa}=0$) initialized from a potential-free Gilbert split-space guess and still achieves exact recovery in 0.054 s.

### 4.2 Grid Convergence, Partial-Wave Monotonicity, and Analytic Hylleraas Benchmark ($\mathrm{He}$)

**Radial grid convergence ($\mathrm{He}\,(^1S),\, L=4,\, r_{\max}=22,\, r_s=0.8$):**

| $M_r$ | $E_{\rm exact}$ | $F_{\rm exact}$ | $F_{\rm DCS}$ | $dF$ | $v_{\rm ext}$ RMS err |
|---:|---:|---:|---:|---:|---:|
| 14 | $-2.90357455$ | $3.84948773$ | $3.84948774$ | $+1.34\times 10^{-8}$ | $5.08\times 10^{-5}$ |
| 20 | $-2.90351731$ | $3.84956156$ | $3.84956156$ | $+3.42\times 10^{-13}$ | $2.77\times 10^{-8}$ |
| 28 | $-2.90351804$ | $3.84956223$ | $3.84956223$ | $+2.66\times 10^{-15}$ | $7.07\times 10^{-9}$ |
| 36 | $-2.90351843$ | $3.84956216$ | $3.84956216$ | $+6.48\times 10^{-14}$ | $2.22\times 10^{-7}$ |
| 44 | $-2.90351854$ | $3.84956214$ | $3.84956214$ | $+1.07\times 10^{-12}$ | $2.41\times 10^{-6}$ |

**Monotonic partial-wave hierarchy on fixed $L=8$ target density ($\mathrm{He}\,(^1S),\, M_r=24,\, F_{\rm ref}=3.849544857$):**

| $L$ | $F_{\rm DCS}$ | $F_{\rm DCS} - F_{\rm ref}$ | $\|m_\Psi - m\|_\infty$ | $v_{\rm ext}$ RMS err |
|---:|---:|---:|---:|---:|
| 0 | $3.874306816$ | $+2.476\times 10^{-2}$ | $5.6\times 10^{-17}$ | $1.44\times 10^{-2}$ |
| 1 | $3.852717473$ | $+3.173\times 10^{-3}$ | $5.6\times 10^{-17}$ | $1.53\times 10^{-3}$ |
| 2 | $3.850465531$ | $+9.207\times 10^{-4}$ | $2.8\times 10^{-17}$ | $4.44\times 10^{-4}$ |
| 3 | $3.849911481$ | $+3.666\times 10^{-4}$ | $2.8\times 10^{-17}$ | $1.78\times 10^{-4}$ |
| 4 | $3.849714299$ | $+1.694\times 10^{-4}$ | $1.4\times 10^{-17}$ | $8.29\times 10^{-5}$ |
| 5 | $3.849627560$ | $+8.270\times 10^{-5}$ | $2.8\times 10^{-17}$ | $4.07\times 10^{-5}$ |
| 6 | $3.849583764$ | $+3.891\times 10^{-5}$ | $2.8\times 10^{-17}$ | $1.92\times 10^{-5}$ |
| 7 | $3.849559406$ | $+1.455\times 10^{-5}$ | $5.6\times 10^{-17}$ | $7.20\times 10^{-6}$ |
| 8 | $3.849544857$ | $+3.109\times 10^{-15}$ | $5.6\times 10^{-17}$ | $1.66\times 10^{-8}$ |

**Higher angular cutoff & CBS extrapolation (`data/extra_checks.json`):** at $M_r=28$, $L=4,6,8$ give $E=-2.90351804, -2.90364893, -2.90368815$ Ha and $F=3.84956223, 3.84954782, 3.84954473$ Ha (DCS matches exact to $dF\le 1.2\times 10^{-13}$ Ha); at $M_r=24$, $L=6,8,10$ give $E=-2.90364805, -2.90368695, -2.90370218$ Ha and $F=3.84954791, 3.84954486, 3.84954391$ Ha. A linear $(L+1)^{-3}$ extrapolation yields $E_\infty = -2.90372113$ Ha and **$F_\infty = 3.84954242$ Ha**, agreeing to $\sim 2\text{--}10\,\mu$Ha with our self-contained 50-term ($\omega=6$) analytic Hylleraas $\mathrm{He}$ benchmark (`data/proof_and_checks.json`: $E=-2.9037232424$ Ha, $T=2.9037140553$, $V_{ee}=0.9458184951$, **$F=3.8495325504$ Ha**, virial ratio $2.00000316$). Note that the raw $\omega=6$ functional $F=3.84953255$ Ha lies $10\,\mu$Ha below $F_\infty$ without violating variationality because $n_{\omega=6}\ne n_{\rm exact}$ and its virial ratio $2.00000316$ places $T$ $10.3\,\mu$Ha below $-E_{\rm exact}$; virial-scaling $r\mapsto \lambda r$ ($\lambda=1.0000016$) lifts $\omega=6$ to $F=3.84954323$ Ha, matching $F_\infty=3.84954242$ Ha to $<1\,\mu$Ha.

### 4.3 Direct Input of PySCF FCI Basis-Set Densities (No Potential)
Feeding PySCF FCI densities straight into `SphericalDCS` ($M_r=32, L=8$ for the $\mathrm{He}$ basis series; $M_r=32, L=6$ for $\mathrm{H}^-$) gives:

| System / Basis | $N_{\rm quad}$ | $F_{\rm FCI}^{\rm basis}$ | $F_{\rm KS}[n_{\rm basis}]$ | $F_{\rm DCS}[n_{\rm basis}]$ | $F_{\rm DCS}-F_{\rm FCI}^{\rm basis}$ | $\|m_\Psi-m\|_\infty$ |
|---|---:|---:|---:|---:|---:|---:|
| He / cc-pVDZ | $1.999999996$ | $3.8373912$ | $3.8698907$ | $3.8279969$ | $-9.394\times 10^{-3}$ | $4.2\times 10^{-17}$ |
| He / cc-pVTZ | $2.000000007$ | $3.8506354$ | $3.8897843$ | $3.8477199$ | $-2.915\times 10^{-3}$ | $2.8\times 10^{-17}$ |
| He / cc-pVQZ | $2.000000011$ | $3.8494462$ | $3.8904051$ | $3.8483400$ | $-1.106\times 10^{-3}$ | $2.8\times 10^{-17}$ |
| He / cc-pV5Z | $1.999999985$ | $3.8495345$ | $3.8911244$ | $3.8490546$ | $-4.800\times 10^{-4}$ | $2.8\times 10^{-17}$ |
| $\mathrm{H}^-$ / aug-cc-pVQZ | $2.000000013$ | $0.8471864$ | $0.8882062$ | $0.8469513$ | $-2.351\times 10^{-4}$ | $1.4\times 10^{-17}$ |

Every entry satisfies $F^{\rm real\text{-}space}[n_B] < F^{\rm FCI\text{-}B}[n_B]$ strictly (as required by the Levy–Lieb variational principle because real-space DCS is unconstrained by the Gaussian basis!), and the gap closes smoothly by $\sim 2.5\text{--}3\times$ per cardinal number.

### 4.4 Limiting Cases, Convexity, and Independent Cross-Checks
- **$V_{ee}\to 0$ limit ($\mathrm{He}$ density, $M_r=24, L=0$):** $T_W[n] = 2.862515146004$ Ha vs $F_{\rm DCS}^{(V_{ee}=0)} = 2.862515146004$ Ha (**diff $+1.55\times 10^{-14}$ Ha**).
- **High-$Z$ isoelectronic scaling ($M_r=24, L=4$):** $E_c = F_{\rm DCS} - F_{\rm KS}$ runs $-0.041948$ ($Z=1$), $-0.041902$ ($2$), $-0.043241$ ($3$), $-0.043961$ ($4$), $-0.044701$ ($6$), $-0.045302$ ($10$), with $|F_{\rm DCS}-F_{\rm exact}|\le 1.56\times 10^{-13}$ Ha throughout.
- **3D spherical convex-combination slice $\rho(\alpha) = \alpha n_{\mathrm{He}} + (1-\alpha)n_{\mathrm{Be}^{2+}}$ ($M_r=24, L=4$):** converges smoothly at all $\alpha\in[0,1]$ (`dens` $\le 5.6\times 10^{-17}$, EL resid $\le 2.6\times 10^{-5}$), strictly convex below the chord: $F_{\rm DCS} - \text{chord} = -0.473791$ ($\alpha=0.2$), $-0.698323$ ($0.4$), $-0.736633$ ($0.5$), $-0.724470$ ($0.6$), $-0.528062$ ($0.8$).
- **Independent Mori-Sánchez & Cohen ($2^2$-point stochastic) cross-check ($\mathrm{He}, M_r=12, L=0$):** exact $F=3.8656848256$, Sinkhorn DCS $3.8656848256$ (err $+8.88\times 10^{-16}$, `dens` $1.7\times 10^{-16}$), MSC $2^2$-point (60,000 cycles, 70,427 accepted moves) $3.8671975786$ (diff $+1.51\times 10^{-3}$, `dens` $6.9\times 10^{-16}$). Agreement confirms both sample the same constraint manifold, while Sinkhorn converges 12 orders of magnitude tighter.
- **Independent Lieb maximization cross-check ($\sup_v \{E_0[v] - \int vn\}$):**
  - $\mathrm{He}\,(^1S,\,M_r=16,\,L=2,\,Z_{\rm init}=1.5)$: DCS $3.849696715$ (73 it, exact $3.849696712$) vs Lieb $3.849476219$ (still $-0.220$ mHa short after 80 it / 164 full FCI solves).
  - Convex $0.5\,n_{\mathrm{He}}+0.5\,n_{\mathrm{Be}^{2+}}$ ($M_r=16, L=2, Z_{\rm init}=3.0$): DCS $9.111787654$ (**14 it**, EL resid $2.2\times 10^{-7}$) vs Lieb $9.111529763$ (still $-0.258$ mHa short after 80 it / 87 full FCI solves).

### 4.5 3D Molecular $\mathrm{H}_2\,(^1\Sigma_g^+)$ & 3D Two-Center Charge-Transfer Slice

**Table 5a: $\mathrm{H}_2$ dissociation curve ($N_\xi=14, N_\eta=8, M_\varphi=1$, `data/h2_results.json`):**

| $R$ (bohr) | $E_{\rm tot}$ | $F_{\rm KS}$ | $F_{\rm LDA}^{\rm exact\,T_s}$ | $F_{\rm DCS}$ | $dF$ | $E_c^{\rm DCS}$ | $n_1$ | $\|m_\Psi-m\|_\infty$ | $v_{\rm ext}$ RMS err | time (s) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.4 | $-1.1738186$ | $1.803058$ | $1.799582$ | $1.7626726$ | $+1.7\times 10^{-14}$ | $-0.04039$ | $1.9717$ | $1.0\times 10^{-17}$ | $3.2\times 10^{-9}$ | 0.194 |
| 2.5 | $-1.0934774$ | $1.362733$ | $1.333751$ | $1.3044315$ | $0.0$ | $-0.05830$ | $1.8901$ | $6.9\times 10^{-18}$ | $2.4\times 10^{-9}$ | 0.281 |
| 4.0 | $-1.0156920$ | $1.319394$ | $1.248070$ | $1.1888244$ | $+4.2\times 10^{-15}$ | $-0.13057$ | $1.5238$ | $1.4\times 10^{-17}$ | $5.5\times 10^{-9}$ | 0.340 |
| 6.0 | $-0.9993901$ | $1.376364$ | $1.263188$ | $1.1620534$ | $+1.2\times 10^{-14}$ | $-0.21431$ | $1.1240$ | $2.1\times 10^{-17}$ | $2.4\times 10^{-9}$ | 0.433 |
| 8.0 | $-0.9978819$ | $1.370881$ | $1.236227$ | $1.1266023$ | $+1.9\times 10^{-14}$ | $-0.24428$ | $1.0247$ | $1.4\times 10^{-17}$ | $2.5\times 10^{-9}$ | 0.533 |
| 10.0 ($20\times 10$) | $-0.9986435$ | $1.361273$ | — | $1.1013164$ | $+2.2\times 10^{-13}$ | $-0.25996$ | — | $1.0\times 10^{-17}$ | — | — |

At $R=10.0$ bohr, $T = 0.999931$ (limit $1.0$), $V_{ee} = 0.101385$ (limit $1/R = 0.100$), and $E_c = -0.25996$ (asymptotic exact $-5/16 + 1/(2R) = -0.26250$). Even at stretched $R=8.0$ bohr ($n_1=1.0247$, extreme static correlation), DCS converges in 0.53 s to machine precision with zero potential-inversion stiffness!

**Table 5b: Prolate grid convergence ($M_\varphi=1$) and azimuthal correlation hierarchy ($R=1.4$, $12\times 6$, $F_{\rm ref}^{M_\varphi=3}=1.76178469$):**
- $R=1.4$: $(10\times 6)$ $E=-1.1741150, F=1.7618269$; $(12\times 6)$ $E=-1.1741046, F=1.7622986$; $(14\times 8)$ $E=-1.1738186, F=1.7626726$; $(18\times 10)$ $E=-1.1736936, F=1.7628504$ (all `data/h2_results.json`, $\xi_{\max}=1+13/(R/2)$). Ad-hoc higher-$M_\varphi$ spot checks at $(16\times 10)$ are omitted from Table 5b because they were not stored in `data/h2_results.json` (the spectral Poisson inverse $T_k^{-1}$ exhibits the small lower-bound drift noted in Sec. 3.2/5).
- $R=6.0$: $(10\times 6)$ $F=1.1597554$; $(12\times 6)$ $F=1.1597547$; $(14\times 8)$ $F=1.1620534$; $(18\times 10)$ $F=1.1620724$ (converged to $1.9\times 10^{-5}$ Ha!).
- Azimuthal hierarchy ($R=1.4, 12\times 6$): $M_\varphi=0$: $1.77537332$ ($+1.359\times 10^{-2}$); $M_\varphi=1$: $1.76264511$ ($+8.604\times 10^{-4}$); $M_\varphi=2$: $1.76192368$ ($+1.390\times 10^{-4}$); $M_\varphi=3$: $1.76178469$ ($+3.775\times 10^{-15}$). Strictly monotonic!
- **PySCF $\mathrm{H}_2$/cc-pVQZ FCI densities fed directly into `ProlateDCS` ($14\times 8, M_\varphi=1, \xi_{\max}=1+13/(R/2)$):** $F_{\rm DCS} - F_{\rm FCI}^{\rm QZ} = -8.9\times 10^{-5}$ ($R=1.4$), $+4.9\times 10^{-5}$ ($2.5$), $+1.3\times 10^{-4}$ ($4.0$), $+1.3\times 10^{-3}$ ($6.0$), $+2.1\times 10^{-3}$ ($8.0$), all with $\|m_\Psi-m\|_\infty \le 1.4\times 10^{-17}$ in $0.20\text{--}0.96$ s (the small positive drift at $R=6,8$ reflects the finite $\xi_{\max}$ monopole boundary term on $v_0$ and $14\times 8$ cutoff on the nuclear cusps at large $a=R/2$; refining to $(20\times 12, \xi_{\max}=1+18/(R/2))$ halves these residuals to $+6.73\times 10^{-4}$ and $+1.03\times 10^{-3}$ Ha, per independent check).

**Table 6: 3D two-center charge-transfer slice $\rho(\alpha, R) = \alpha n_{\mathrm{He}}(0) + (1-\alpha)n_{\mathrm{He}}(\mathbf{R})$ ($20\times 12, M_\varphi=1$, `data/extra_checks.json`):**  
(Direct 3D Coulomb analogue of Mori-Sánchez & Cohen 2018 Fig. 3, comparing against exact-$T_s$ LDA: $F_{\rm LDA}[\rho] = T_W[\rho] + U[\rho] + E_{xc}^{\rm LDA,VWN}[\rho]$.)

| $R$ | $\alpha$ | $F_{\rm DCS}$ | $F_{\rm LDA}$ | $F_{\rm LDA}-F_{\rm DCS}$ (kcal/mol) | $n_1$ | $\|m_\Psi-m\|_\infty$ |
|---:|---:|---:|---:|---:|---:|---:|
| 4.0 | 0.00 | $3.846874$ | $3.915536$ | $+43.09$ | $1.9885$ | $1.4\times 10^{-17}$ |
| 4.0 | 0.25 | $3.445494$ | $3.468563$ | $+14.48$ | $1.8400$ | $1.0\times 10^{-17}$ |
| 4.0 | 0.50 | $3.116184$ | $3.314446$ | $+124.41$ | $1.1163$ | $6.9\times 10^{-18}$ |
| 7.0 | 0.00 | $3.843311$ | $3.910551$ | $+42.19$ | $1.9885$ | $1.4\times 10^{-17}$ |
| 7.0 | 0.15 | $3.579352$ | $3.571783$ | $-4.75$ | $1.9295$ | $2.1\times 10^{-17}$ |
| 7.0 | 0.25 | $3.407655$ | $3.404445$ | $-2.01$ | $1.8371$ | $2.1\times 10^{-17}$ |
| 7.0 | 0.35 | $3.241244$ | $3.291506$ | $+31.54$ | $1.6841$ | $6.9\times 10^{-18}$ |
| 7.0 | 0.50 | $3.011954$ | $3.227584$ | $+135.31$ | $1.0035$ | $6.9\times 10^{-18}$ |

This reproduces in full 3D Coulomb space the qualitative V-shaped failure of LDA for static correlation and fractional charge transfer: at $R=7.0$ bohr, $F_{\rm LDA}-F_{\rm DCS}$ dips slightly negative ($-4.75$ kcal/mol at $\alpha=0.15$) before spiking to **$+135.3$ kcal/mol** ($+0.2156$ Ha) at $\alpha=0.50$ where $n_1 \to 1.0035$ (symmetric split singlet).

### 4.6 Convexity Proof Check, Kinetic Decomposition, and Harriman Baseline (`data/proof_and_checks.json`)
- **Dual uniqueness & Hessian spectrum:** $\mathrm{He}\,(^1S)$: 5 random starts $\phi_0\in[-4,4]$ agree to $4.26\times 10^{-14}$ (`dens` $1.11\times 10^{-16}$), preconditioned Hessian eigenvalues $[0]=2.22\times 10^{-16},\, [1]=0.9225,\, [\max]=1.0689$. $\mathrm{He}\,(^3S)$: spread $5.33\times 10^{-15}$ (`dens` $3.61\times 10^{-16}$), eigenvalues $[0]=7.56\times 10^{-16},\, [1]=0.4326,\, [\max]=1.3134$.
- **Exact-factorization kinetic correlation $T_c = T_{\rm DCS} - T_W \ge 0$:** $\mathrm{He}\,(^1S, L=6)$: $+0.036619$ Ha; $\mathrm{H}_2$: $+0.033061$ ($R=1.4$), $+0.039046$ ($2.5$), $+0.037304$ ($4.0$), $+0.011018$ ($6.0$), $+0.002183$ ($8.0$) Ha.
- **Harriman (1981) single-determinant equidensity comparison on 3D $\mathrm{Be}\,(N=4)$:** with $|\phi_k(\mathbf{r})|^2 = n(\mathbf{r})/N$ and $f'(x) = (2\pi/N)n_x(x)$ (verified $N_x = 3.999992$), each orbital incurs the kinetic penalty $\Delta T_k = \frac{k^2}{2N}(2\pi/N)^2\int n_x(x)^3\,dx$. For $N=4$ ($\int n_x^3\,dx = 21.3838$), the minimal doubly-occupied equidensity plane-wave pair ($k=\pm 1/2$, $\sum_i k_i^2 = 1$) adds $\Delta T = +6.5953$ Ha (or $+13.1906$ Ha for $k=0,1$, $\sum_i k_i^2 = 2$) on top of $T_W[n_{\rm Be}]=13.6477$ Ha, giving **$T_{\rm Harriman}(k=\pm 1/2) = 20.2430$ Ha vs $T_{\rm FCI} = 14.5860$ Ha** ($+5.66$ Ha error in kinetic energy alone, and $26.8384$ Ha for $k=0,1$). For $\mathrm{He}$ ($N=2$, $N_x=1.998784$), a single electron in $k=1$ adds $\Delta T_{k=1} = 6.4888$ Ha.

### 4.7 Extension to 3D $N=3,4$ Atoms: $\mathrm{Be}\,(4\mathrm{e},\,^1S)$ and $\mathrm{Li}\,(3\mathrm{e},\,^2S)$ via Density-Gauge VMC
Target densities are PySCF FCI/cc-pVTZ (`Be`: $E_{\rm HF}=-14.572873$, $E_{\rm CAS(2,4)}=-14.616438$, $E_{\rm FCI}=-14.623810$, $F_{\rm FCI}=19.032258$, $V_{ne}^{\rm FCI}=-33.656068$; `Li`: $E_{\rm HF}=-7.432679$, $E_{\rm FCI}=-7.446069$, $F_{\rm FCI}=9.665624$, $V_{ne}^{\rm FCI}=-17.111693$). Values from `data/vmc_results.json`:

**Table 8a: Unconstrained Kato Jastrow ($\alpha=0$) vs Chebyshev density-gauge projection ($M_\phi=4,6,8$) on $\mathrm{Be}$ 4det-CAS + KatoJ($b=1.5$):**

| $M_\phi$ | $F_{\rm direct}=\langle T_L+V_{ee}\rangle$ | $E=\langle T_L+V_{ee}+V_{ne}\rangle$ | $\Delta V_{ne}=V_{ne}-V_{ne}^{\rm FCI}$ | In-sample `newton_mom_err` | Prod. `mom_linf` | Radial $L_1$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 (no proj) | $18.1405 \pm 0.0743$ | $-14.63588 \pm 0.00535$ | $+0.8797 \pm 0.0748$ | — | $2.32\times 10^{-2}$ | $0.1610$ |
| 4 | $19.0637 \pm 0.0749$ | $-14.64779 \pm 0.00463$ | $-0.0555 \pm 0.0750$ | $4.85\times 10^{-5}$ | $2.18\times 10^{-3}$ | $0.0274$ |
| 6 | $19.1481 \pm 0.0584$ | $-14.66626 \pm 0.01199$ | $-0.1583 \pm 0.0652$ | $2.37\times 10^{-5}$ | $5.74\times 10^{-3}$ | $0.0467$ |
| 8 | $19.1810 \pm 0.0565$ | $-14.65474 \pm 0.00512$ | $-0.1797 \pm 0.0559$ | $6.29\times 10^{-5}$ | $5.20\times 10^{-3}$ | $0.0379$ |

Without $\phi$, the Kato Jastrow pushes electrons outward and corrupts $F[n]$ by $\sim -0.9$ Ha ($\Delta V_{ne}=+0.880$, $L_1=0.161$). Turning on the convex density-gauge projection collapses $L_1$ by $6\times$ (to $0.0274$) and in-sample training-pool residuals to $2.4\text{--}6.3\times 10^{-5}$. On the independent production sample, however, `mom_linf` is $2.18\text{--}5.74\times 10^{-3}$ ($45\text{--}240\times$ larger than the training residual) because `solve_phi_newton` fits $\boldsymbol{\alpha}$ on a finite 60k pool to `tol=2e-4`, below that pool's Monte Carlo standard error, baking $\sim 0.1\text{--}0.2$ Ha $\Delta V_{ne}$ offsets into $\boldsymbol{\alpha}$; additionally, rare near-nuclear Gaussian-cusp spikes cause the larger SE on $M_\phi=6$ ($E=-14.66626\pm 0.01199$ Ha vs fresh-seed check $-14.64735\pm 0.00422$ Ha).

**Table 8b: Nested correlation hierarchy at fixed $n_{\rm FCI}$ ($M_\phi=6, b=1.5$):**

| System / Ansatz | Samples | $F_{\rm direct}$ | $E - V_{ne}^{\rm FCI}$ | $E$ | $\Delta V_{ne}$ | Radial $L_1$ |
|---|---:|---:|---:|---:|---:|---:|
| Be: L0 SD + $\phi$ (1 det) | 400k | $18.8449\pm 0.0605$ | $19.10091\pm 0.00701$ | $-14.55516$ | $+0.2560$ | $0.0344$ |
| Be: L1 SD + KatoJ + $\phi$ | 400k | $19.0032\pm 0.0675$ | $19.02203\pm 0.01850$ | $-14.63403$ | $+0.0188$ | $0.0272$ |
| Be: L2 4det-CAS + $\phi$ | 400k | $19.0360\pm 0.0654$ | $19.03692\pm 0.00877$ | $-14.61915$ | $+0.0009$ | $0.0285$ |
| Be: L3 4det-CAS + KatoJ + $\phi$ | 400k | $19.3234\pm 0.0608$ | $19.00759\pm 0.00445$ | $-14.64848$ | $-0.3158$ | $0.0444$ |
| Be: L3b 4det-CAS + KatoJ + $\phi$ (2×) | 800k | $19.1451\pm 0.0428$ | $19.00648\pm 0.00661$ | $-14.64959$ | $-0.1386$ | $0.0421$ |
| Li: SD + KatoJ ($\alpha=0$, no proj) | 320k | $9.2358\pm 0.0277$ | $9.64843\pm 0.00357$ | $-7.46326$ | $+0.4126$ | $0.0958$ |
| Li: L0 SD + $\phi$ (1 det) | 400k | $9.8870\pm 0.0446$ | $9.68345\pm 0.00500$ | $-7.42825$ | $-0.2035$ | $0.0254$ |
| Li: L1 SD + KatoJ + $\phi$ | 400k | $9.8396\pm 0.0375$ | $9.64947\pm 0.00592$ | $-7.46223$ | $-0.1902$ | $0.0368$ |
| Li: L1b SD + KatoJ + $\phi$ (2×) | 800k | $9.7279\pm 0.0219$ | $9.65616\pm 0.00246$ | $-7.45553$ | $-0.0717$ | $0.0417$ |

*(Note on `F_direct` vs `E - Vne_tgt` and nesting: in Table 8b, `Be` L3/L3b and `Li` L1/L1b show $>3\sigma$ residual core-density offsets $\Delta V_{ne} = -0.139$ Ha and $-0.072$ Ha at $M_\phi=6$ because the Gaussian cc-pVTZ orbitals lack a sharp nuclear cusp while 6 global Chebyshev modes fitted on a 60k pool do not enforce the pointwise density as $r\to 0$. Whenever $n_\Psi \ne n_{\rm tgt}$, $E[\Psi] - V_{ne}[n_{\rm tgt}]$ is **not** a variational upper bound on $F[n_{\rm tgt}]$ (indeed literature $E_{\rm exact} - V_{ne}[n_{\rm tgt}]$ lies below $F_{\rm FCI}^{\rm TZ}$ even when $E - V_{ne}^{\rm TZ} < F_{\rm FCI}^{\rm TZ}$); thus `Be` L3b ($19.00648\pm 0.00661$) and `Li` L1b ($9.65616\pm 0.00246$) demonstrate $E[\Psi] < E_{\rm FCI}^{\rm cc\text{-}pVTZ}$ via the exact Kato e–e cusp, not $F[n_{\rm FCI}] < F_{\rm FCI}^{\rm cc\text{-}pVTZ}$. By contrast, `F_direct` evaluates $\langle T_L + V_{ee}\rangle$ directly ($19.145\pm 0.043$ on Be and $9.728\pm 0.022$ on Li, both above $F_{\rm FCI}^{\rm TZ}$), carrying larger nuclear-core fluctuation and the $\Delta V_{ne}$ shift. Note also that `L1` (SD+J) and `L2` (4det, no J) are **not** nested; within statistical error, `E - Vne_tgt` decreases monotonically along the two nested chains `L0 → L1 → L3/L3b` and `L0 → L2 → L3/L3b`. We treat the $N=3,4$ VMC results strictly as a finite-basis moment-projected extension, clearly distinguished from the machine-precision pointwise $N=2$ 3D results.)*

---

## 5. Weakest Step & Open Caveats
1. **Finite-basis $N=3,4$ VMC core density residual:** Unlike our deterministic $N=2$ solvers (exact to $10^{-16}$ pointwise), the $N=3,4$ VMC solver constrains $M_\phi=4\text{--}8$ Chebyshev radial moments with finite MC pools, leaving $\Delta V_{ne}\sim -0.07$ to $-0.18$ Ha and radial $L_1\sim 0.025\text{--}0.047$; pushing to larger $M_\phi$ with raw moments increases kinetic variance unless paired with a localized radial spline/cusp ansatz and variational/energy-based optimization of $J$ and $\det$ weights.
2. **Prolate spheroidal Poisson $T_k^{-1}$ lower-bound bias:** On coarse $N_\eta$, the spectral Galerkin inverse $T_k^{-1}$ slightly underestimates $V_{ee}$ (and at large $R$, finite $\xi_{\max}$ leaves a small monopole boundary residual, e.g. $+1.3\text{--}2.1$ mHa at $R=6,8$ for $\xi_{\max}=1+13/(R/2)$, halving to $+0.67\text{--}1.03$ mHa at $20\times 12, \xi_{\max}=1+18/(R/2)$).
3. **Nodal-support assumption for general $N$-electron uniqueness:** Strict convexity of $\mathcal{J}$ modulo constants requires connectedness and non-bipartiteness of the support graph of $|\chi|^2$ on $\mathrm{supp}(n)$; for arbitrary nodal-surface variations in $N>2$, $\phi^*$ can become stiff near exact nodal planes if a basis function isolates a disconnected pocket.

---

## 6. Sources Opened & Cited
All sources below were opened and read directly during triage/solution:
- S. Crisostomo et al. (2022/v4 2023), *Seven Useful Questions in Density Functional Theory*, [arXiv:2207.05794](https://arxiv.org/abs/2207.05794) (Sec. 8, Eq. 62).
- P. Mori-Sánchez & A. J. Cohen (2017/JPCL 2018), *Exact density functional obtained via the Levy constrained search*, [arXiv:1709.10284](https://arxiv.org/abs/1709.10284) (full text; Eqs. 1–12).
- M. Penz & R. van Leeuwen (2025), *Constrained Search in Imaginary Time*, Phys. Rev. A 112, 032815, [arXiv:2504.05332](https://arxiv.org/abs/2504.05332) (Sec. I–IV).
- C.-C. Wang, J. Liebert, M. Penz & C. Schilling (2026), *Unified Framework for Functional Theories of Quantum Systems*, [arXiv:2606.06676](https://arxiv.org/abs/2606.06676) (Sec. IX).
- D. P. Kooi (2022), *Efficient Bosonic and Fermionic Sinkhorn Algorithms for Non-Interacting Ensembles in 1-RDMFT*, [arXiv:2205.15058](https://arxiv.org/abs/2205.15058) (abstract).
- L. Delle Site (2007), *Levy-Lieb constrained-search formulation as a minimization of the correlation functional*, [arXiv:0704.0372](https://arxiv.org/abs/0704.0372) (abstract).

## 7. Reproduction
All code and cached JSON/NPZ outputs live in `submission/PC-011187/`. To reproduce every table from scratch (`OMP_NUM_THREADS=2`, ~10 min total, <2 GB RAM):
```bash
bash submission/PC-011187/reproduce.sh
```
Individual scripts: `ref_benchmarks.py`, `dcs_spherical.py --selftest`, `run_spherical_experiments.py`, `dcs_h2_prolate.py --selftest`, `run_h2_experiments.py`, `run_extra_checks.py`, `dcs_cusp_and_proof_checks.py`, `run_be_li_clean.py`.

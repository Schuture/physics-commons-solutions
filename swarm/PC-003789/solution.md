# PC-003789: Physically Controlled, Constraint-Satisfying Initial Data for Inhomogeneous Cosmology

**Units and conventions.** We use $G = c = 1$ ($\kappa = 8\pi$), signature $(-,+,+,+)$, spatial hypersurface $\Sigma = \mathbb{T}^3 = [0, 2\pi)^3$ with unit normal $n_\mu = (-\alpha, 0, 0, 0)$, $n^\mu = (\alpha^{-1}, -\alpha^{-1}\beta^i)$, extrinsic curvature $K_{ij} = -\frac{1}{2}\mathcal{L}_n \gamma_{ij}$ (so $K < 0$ is expanding, $H_{\rm loc} = -K/3$), and a canonical real scalar field $\phi$ with potential $V(\phi)$ and normal momentum $\Pi \equiv n^\mu \nabla_\mu \phi$.

---

## Executive summary

This partial result addresses three questions for a single canonical scalar on a periodic slice. We prescribe the normal momentum $\Pi$ itself, so $S_i=-\Pi\,\partial_i\phi$ is independent of the unknown conformal factor. Throughout, $\langle\cdot\rangle$ denotes a coordinate average, including when reporting the mean of $S_i$.

1. **Constructing initial data.** [solver_3d.py](solver_3d.py) takes the conformal metric, transverse-traceless (TT) curvature, scalar gradient, momentum and potential values. In CTT we prescribe $K$ and solve for $\psi,W^i$. In CTTK we prescribe $\psi>0$ and the sign of $K$, eliminate $K$ and solve for $W^i$. [Test 3D-B](run_3d_experiments.py) uses a non-flat conformal metric, a York-projected TT seed and nonzero mean momentum in all three directions. At $N=25$ the reconstructed physical Hamiltonian and momentum residual maxima are $7.90\times10^{-14}$ and $8.70\times10^{-5}$ for CTTK, and $1.61\times10^{-5}$ and $2.69\times10^{-5}$ for CTT. These are numerical tests. Solvability for arbitrary prescribed data is a separate question.

2. **Choosing a branch.** For expanding data one can follow a specified weak-field reference and check the full coupled linearization along that path (§3). In the 1D periodic CTT example, solving for a zero of the Schur eigenvalue gives $\lambda_c\simeq 0.15468827$, $\psi_{\max}\simeq0.881574$ and lowest fixed-$W$ eigenvalue $\mu_1(\mathcal L_*)\simeq+51.4035$. At the same prescribed $\lambda=0.152$ on the two branches, the Schur eigenvalues have opposite signs while the fixed-$W$ eigenvalues are both positive. This is a local diagnostic, with no assertion of global uniqueness or dynamical stability.

3. **When conformal flatness restricts the scalar.** With constant $\psi$ a flat conformal metric requires $\langle S\rangle=0$. For constant $K$, Theorem 1 characterizes the existence of a positive weight satisfying the **momentum** compatibility condition $\int\psi^6 S\,d^3x=0$. The Hamiltonian gives an additional bound in (6). Zero total shear requires the momentum one-form to be exact. When $\psi,K,W$ and the TT tensor can all be chosen, Theorem 2 constructs expanding conformally flat solutions for smooth prescribed scalar data, using sufficiently large TT amplitude. This includes a single-valued scalar and, with constant potential, shift-symmetric winding. The construction does not prescribe a small shear or control the resulting Weyl curvature.

The scope is one periodic Cauchy slice. Global branch selection, the minimum shear compatible with a given momentum, extensions to other matter or boundary conditions and subsequent evolution remain open.

---

## 1. Formulation of the Non-Conformally-Flat Periodic Constraint System

We impose the 3+1 ADM Hamiltonian and momentum constraints on $\mathbb{T}^3$,
$$\mathcal{H} \equiv {}^{(3)}R + K^2 - K_{ij}K^{ij} - 16\pi\rho = 0, \qquad \mathcal{M}^i \equiv D_j\!\left(K^{ij} - \gamma^{ij}K\right) - 8\pi S^i = 0.$$
For a canonical scalar field with independently prescribed $(\phi, \Pi)$ and potential $V(\phi)$,
$$\rho = \frac{1}{2}\gamma^{ij}\partial_i\phi\,\partial_j\phi + \frac{1}{2}\Pi^2 + V(\phi), \qquad S_i = -\Pi\,\partial_i\phi, \qquad S^i = \gamma^{ij}S_j.$$
Because $\Pi$ is a spatial scalar and $\partial_i\phi$ a spatial covector, $S_i$ is strictly independent of the conformal factor $\psi$, and $\rho = \frac{1}{2}\psi^{-4}\bar\gamma^{ij}\partial_i\phi\,\partial_j\phi + \rho_0$ with $\rho_0 \equiv \frac{1}{2}\Pi^2 + V(\phi)$. (If instead $\partial_t\phi$ is prescribed together with lapse $\alpha$ and shift $\beta^i$, one substitutes $\Pi = \alpha^{-1}(\partial_t\phi - \beta^i\partial_i\phi)$.)

Choose a smooth periodic symmetric positive definite conformal metric $\bar\gamma$ with $\det\bar\gamma=1$. For example, set $\bar\gamma=\exp_{\rm mat}(H)$ for symmetric traceless $H(\mathbf x)$. The conformal transverse-traceless (CTT) decomposition is
$$\gamma_{ij} = \psi^4\bar\gamma_{ij}, \qquad K_{ij} = \psi^{-2}\bar{A}_{ij} + \frac{1}{3}K\gamma_{ij}, \qquad \bar{A}^{ij} = \bar{A}_{\mathrm{TT}}^{ij} + (\bar{\mathbb{L}}W)^{ij},$$
where $(\bar{\mathbb{L}}W)^{ij} \equiv \bar{D}^i W^j + \bar{D}^j W^i - \frac{2}{3}\bar\gamma^{ij}\bar{D}_k W^k$, $\bar\gamma_{ij}\bar{A}_{\mathrm{TT}}^{ij} = 0$, and $\bar{D}_j\bar{A}_{\mathrm{TT}}^{ij} = 0$. The conformal constraints are
$$\mathcal{H}_{\rm conf} = 8\bar{D}^2\psi - \psi\!\left(\bar{R} - 8\pi|\bar\nabla\phi|_{\bar\gamma}^2\right) - \psi^5\!\left(\frac{2}{3}K^2 - 16\pi\rho_0\right) + \psi^{-7}\bar{A}_{ij}\bar{A}^{ij} = 0, \tag{1}$$
$$\mathcal{M}_{\rm conf}^i = (\bar\Delta_{\mathbb{L}}W)^i - \psi^6\bar\gamma^{ij}\!\left(\frac{2}{3}\partial_j K + 8\pi S_j\right) = 0, \tag{2}$$
where $(\bar\Delta_{\mathbb{L}}W)^i \equiv \bar{D}_j(\bar{\mathbb{L}}W)^{ij}$ and indices on $\bar{A}$ are raised/lowered with $\bar\gamma_{ij}$.

**Momentum kernel.** Testing (2) against a vector $\xi$ and integrating by parts gives
$$
-\tfrac12\int (\bar{\mathbb L}\xi)_{ij}(\bar{\mathbb L}W)^{ij}\,d\bar V
=\int \xi^i\psi^6\left(\tfrac23\partial_i K+8\pi S_i\right)d\bar V .
$$
Thus the kernel of the self-adjoint elliptic vector Laplacian is exactly the conformal Killing fields (CKVs). For **fixed** smooth $\psi>0,K,S$, (2) has a unique solution when this kernel is trivial. With CKVs the right side must vanish for each of them, and $W$ is fixed only modulo the kernel. Breaking coordinate translations alone does not certify that all CKVs are absent. See also the discussion of the kernel in [Garfinkle and Mead, §§II–III](https://arxiv.org/pdf/2006.16360).

**TT data.** A prescribed TT tensor can be used directly. To construct one from a symmetric seed $M^{ij}$, set
$$
M_{\rm TF}^{ij}=M^{ij}-\tfrac13\bar\gamma^{ij}\bar\gamma_{kl}M^{kl},\qquad
(\bar\Delta_{\mathbb L} U)^i=-\bar D_j M_{\rm TF}^{ij},\qquad
\bar A_{\rm TT}^{ij}=M_{\rm TF}^{ij}+(\bar{\mathbb L} U)^{ij}.
$$
The projection source is orthogonal to every CKV because $\int \xi_i(-\bar D_j M_{\rm TF}^{ij})\,d\bar V=\tfrac12\int(\bar{\mathbb L}\xi)_{ij} M_{\rm TF}^{ij}\,d\bar V=0$. The resulting TT data are independent of the kernel representative for $U$.

**Two solver modes.** Both use matrix-free Newton–GMRES with analytic Jacobian actions and a backtracking line search in [solver_3d.py](solver_3d.py).

- In **CTT** prescribe $K(\mathbf x)$ and solve (1) and (2) simultaneously for $\psi>0,W^i$. A scalar Fourier preconditioner uses $8\Delta-\bar q$ with a constant approximation to the potential in §3.1.
- In **CTTK** prescribe $\psi(\mathbf x)>0$ and a sign $s=\pm1$. Equation (1) gives
  $$K=s\sqrt{12\psi^{-5}\bar D^2\psi-\tfrac32\psi^{-4}\bar R+\tfrac32\psi^{-12}|\bar A|^2+24\pi\rho} .\tag{3}$$
  Substitute $K[W]$ into (2) and solve for $W$. For a positive radicand the derivative is $\delta K=\tfrac34\psi^{-12}K^{-1}\delta|\bar A|^2$. A nonpositive initial radicand precludes this iteration from that guess.

The vector preconditioner uses the flat inverse on modes $k\ne0$ and, when well conditioned, the inverse of the symmetrized metric-weighted constant-mode block with entries $\langle\bar\gamma_{ai}(\bar\Delta_{\mathbb L}e_b)^i\rangle$. The $e_b$ are coordinate basis vectors. The 3D refinement tests use odd grids because a real first derivative on an even Fourier grid annihilates the Nyquist mode in the differentiated direction. This can give additional discrete null modes when forming a second-order operator with successive first derivatives.

**Independent diagnostics.** The 3D code reconstructs $\gamma_{ij},K_{ij}$ and evaluates the physical ADM expressions above with spectral derivatives and again with fourth-order centered finite differences (`compute_constraints_fd4`). We report the maximum absolute Hamiltonian residual and maximum physical norm of the momentum residual. The relative residuals divide by the grid maximum of the sum of absolute term sizes, using the physical norm of each vector term in the momentum equation. For the latter the divergence is a single term. The code also computes
$$
E_{ij}=(R_{ij}+KK_{ij}-K_{ik}K^k{}_j-4\pi S_{ij})^{\rm TF},\qquad
B_{ij}=(\epsilon_i{}^{kl}D_k K_{jl})^{\rm STF},
$$
where $S_{ij}$ is the spatial stress, with trace-free part $(\partial_i\phi\,\partial_j\phi)^{\rm TF}$, and STF indicates symmetric trace-free projection. The reported invariants are $C=8(E_{ij}E^{ij}-B_{ij}B^{ij})$ and $P=16 E_{ij}B^{ij}$ in the chosen orientation.

---

## 2. Numerical Verification of the 1D and 3D Solvers

### 2.1 Symbolic Checks (`verify_symbolic.py` → `data/symbolic_checks.json`)

The symbolic checks cover five calculations.

- **1D GW conformal metric.** For $\bar\gamma = \operatorname{diag}(1, e^{f(x)}, e^{-f(x)})$ we obtain $\det\bar\gamma = 1$, $\bar{R} = -\frac{1}{2}(f')^2$, $(\bar\Delta_{\mathbb{L}}W)^x = \frac{4}{3}W'' - (f')^2 W$, $(\bar\Delta_{\mathbb{L}}W)^{y,z} = 0$, and $(\bar{\mathbb{L}}W)_{ij}(\bar{\mathbb{L}}W)^{ij} = \frac{8}{3}(W')^2 + 2(f')^2 W^2$ for $W = (W(x),0,0)$.
  The constant TT components $\bar A_{\rm TT}^{yz}=\bar A_{\rm TT}^{zy}=c$ in §3.3 add $2c^2$ to this norm, with zero cross term. We check both TT conditions symbolically. For $Q_{ij}=\bar R_{ij}-\tfrac14\bar R\bar\gamma_{ij}$, the [Cotton tensor](https://arxiv.org/abs/gr-qc/0309008) has component
  $$
  \bar D_xQ_{yy}-\bar D_yQ_{yx}=\tfrac14 e^f\big[(f')^3-2f^{(3)}\big].
  $$
  At $x=0$ with $f=0.4\sin x$ this equals $27/125$, ruling out conformal flatness for the metric in the fold test.
- **3D TT tensor and symbol** (§4). The unit-amplitude tensor $T_\delta$ is symmetric, trace-free and divergence-free, with $|T_\delta|^2=2(f(x)^2+f(y)^2+f(z)^2)$. For the specified sign of $T_0$ the linearized determinant obeys $\det M(\mathbf q)\le-\tfrac23 q^6$. Reversing the tensor sign gives a null ray $q_x=q_y=q_z$.
- **BCG (`2509.26470`) zero mode.** The identities are $u_\alpha'' + (2/r)u_\alpha' + 3u_\alpha^5 = 0$, $v_0'' + 15u_\alpha^4 v_0 = 0$, $v_0'(1) = \alpha^2(\alpha^2-5)/(1+\alpha^2)^{5/2}$, $f(\sqrt{5}) = 25\sqrt{5}/216$.
- **Lichnerowicz–York Hessian.** We check $\delta\mathcal{E}/\delta\psi = -\mathcal{H}_{\rm conf}$ and on-shell $q_* = 40\psi_*^{-1}\bar{D}^2\psi_* - 4(\bar{R} - 8\pi|\bar\nabla\phi|_{\bar\gamma}^2) + 12\psi_*^{-8}\bar{A}_{ij}\bar{A}^{ij}$.
- **Flat CMC identity** (6) in §4, Level 2. The difference between $\mathcal H_{\rm conf}/\psi$ and the right integrand minus the left integrand is exactly $8\nabla\cdot(\nabla\psi/\psi)$.

### 2.2 Non-flat 1D benchmark and $\epsilon \to 0$ scaling (`run_1d_analysis.py`, Test 1A)

For $\bar\gamma_{ij}(x) = \operatorname{diag}(1, e^{\epsilon\sin x}, e^{-\epsilon\sin x})$ with constant $S_0 = 0.05$, $\psi = 1$, $K = \text{const}$, the momentum constraint reduces to the exact periodic ODE $\frac{4}{3}W'' - (\epsilon\cos x)^2 W = 8\pi S_0$, giving the leading-order $\epsilon\to 0$ scaling $W_{\rm mean} \sim -16\pi S_0/\epsilon^2$ and $\bar{A}_{L,\mathrm{rms}} \sim 16\pi S_0/\epsilon$. The table uses $N=64$ and tests only (2).

| $\epsilon$ | $W_{\rm mean}/W_{0,\rm asym}$ | $\bar{A}_{L,\mathrm{rms}}/\bar{A}_{\rm asym}$ | ODE max res |
|---:|---:|---:|---:|
| 0.50 | 1.011583 | 1.005775 | $2.8\times 10^{-12}$ |
| 0.20 | 1.001871 | 1.000935 | $2.1\times 10^{-11}$ |
| 0.10 | 1.000469 | 1.000234 | $7.4\times 10^{-11}$ |
| 0.05 | 1.000117 | 1.000059 | $1.9\times 10^{-10}$ |
| 0.02 | 1.000019 | 1.000009 | $3.2\times 10^{-9}$ |
| 0.01 | 1.000005 | 1.000002 | $1.3\times 10^{-8}$ |

For the coupled non-CF CTT test we take $\epsilon = 0.5, V_0 = 0.5, \partial_x\phi = 0.1, \Pi = -0.1, S_x = 0.01, K_0 = -10.0$ and zero TT part. This is the shift-symmetric winding case. At the same constant $K$ the nonzero constant momentum is incompatible with a flat conformal metric by §4, Level 2. In this 1D reduction $M$ denotes the covariant $x$ component, and the independent FD4 check uses centered differences in the reduced expressions.

| $N$ | $H_{\rm spec}$ | $M_{\rm spec}$ | $H_{\rm FD4}$ | $M_{\rm FD4}$ | $\lVert \psi_N - \psi_{128}\rVert_{L^2}$ | tail $(\psi, W)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | $3.02\times 10^{-11}$ | $9.41\times 10^{-14}$ | $2.42\times 10^{-3}$ | $7.65\times 10^{-5}$ | $8.66\times 10^{-13}$ | $(1.1\times 10^{-17}, 3.5\times 10^{-20})$ |
| 64 | $7.98\times 10^{-11}$ | $6.15\times 10^{-13}$ | $1.53\times 10^{-4}$ | $4.86\times 10^{-6}$ | $7.53\times 10^{-13}$ | $(3.8\times 10^{-18}, 1.1\times 10^{-19})$ |
| 96 | $2.25\times 10^{-10}$ | $9.87\times 10^{-13}$ | $3.04\times 10^{-5}$ | $9.62\times 10^{-7}$ | $8.74\times 10^{-13}$ | $(1.9\times 10^{-17}, 1.5\times 10^{-20})$ |
| 128 | $3.24\times 10^{-10}$ | $1.50\times 10^{-12}$ | $9.62\times 10^{-6}$ | $3.05\times 10^{-7}$ | $0$ | $(2.8\times 10^{-17}, 1.7\times 10^{-20})$ |

The FD4 Hamiltonian residual decreases by factors of $15.8$ and $15.9$ on doubling $N$ from 32 to 64 and then to 128, consistent with fourth-order convergence.

### 2.3 3D Analytic Limiting Cases (`run_3d_experiments.py`, Test 3D-A)

**Exact flat FLRW.** With $\bar\gamma_{ij}=\delta_{ij}, \bar{A}_{\mathrm{TT}}=0, \phi=1, \Pi=-0.3, m=0.5, V=\frac{1}{2}m^2\phi^2, N=8$, we find $K_{\rm exact} = -3.580181284047828$, $|K-K_{\rm exact}| = 0.0$, $\lVert W\rVert_\infty = 0.0$, $H_{\max} = M_{\max} = C_{\rm rms} = P_{\rm rms} = 0.0$.

**Small-amplitude polarized GW.** At $H_{yy} = -H_{zz} = \epsilon\sin x$, $N=13$, $\Pi=-0.2$, $V_0=0.2$ we compare with the analytic values $\bar{R}_{\rm exact} = -\frac{1}{2}\epsilon^2\cos^2 x$ and leading-order $C_{\rm rms,an} = \sqrt{6}\,\epsilon^2$.

| $\epsilon$ | $\max\lvert\bar{R}-\bar{R}_{\rm exact}\rvert$ | $C_{\rm rms}$ | $C_{\rm rms}/(\sqrt{6}\,\epsilon^2)$ | $H_{\max}$ | $M_{\max}$ |
|---:|---:|---:|---:|---:|---:|
| 0.0500 | $2.54\times 10^{-14}$ | $6.12495\times 10^{-3}$ | 1.0001998 | $2.13\times 10^{-14}$ | $9.36\times 10^{-15}$ |
| 0.0250 | $1.79\times 10^{-14}$ | $1.53101\times 10^{-3}$ | 1.0000499 | $2.49\times 10^{-14}$ | $1.15\times 10^{-14}$ |
| 0.0125 | $2.67\times 10^{-14}$ | $3.82738\times 10^{-4}$ | 1.0000125 | $2.84\times 10^{-14}$ | $8.42\times 10^{-12}$ |

The deviation from unity decreases by a factor of about four on each halving of $\epsilon$, consistent with an $O(\epsilon^2)$ relative correction. At the origin the component of the Cotton tensor computed in §2.1 is $\epsilon/2+\epsilon^3/4$. Its largest absolute error over these three tests is $1.51\times10^{-13}$.

### 2.4 Full 3D Non-Flat Conformal Metric + York TT Extrinsic Curvature + 3D Net Momentum (Test 3D-B)

The function `make_3d_case_b_fields` in [run_3d_experiments.py](run_3d_experiments.py) specifies all six components of $H$ in $\bar\gamma=\exp(H)$ and the seed $M^{ij}$. The metric varies in all three coordinate directions. As a numerical test of non-conformal flatness, $\bar D_x Q_{yy}-\bar D_y Q_{yx}$ at the origin is approximately $-0.04976754$ on both the $N=21$ and $25$ grids, using the definition of $Q$ in §2.1. At $N=25$ the projected TT tensor has maximum absolute trace $1.18\times10^{-16}$ and maximum divergence component $5.65\times10^{-13}$. The maximum determinant error is $4.00\times10^{-15}$.

We prescribe the scalar field $\phi = 1 + 0.08\sin x + 0.06\sin y + 0.05\sin z$, $V(\phi) = \frac{1}{2}m^2\phi^2$ ($m=0.4$).
We prescribe its normal momentum independently, $\Pi = -0.15 - 0.06\cos x + 0.05\cos y - 0.04\cos z + 0.02\sin(x+y)$, giving $\langle S \rangle = (+0.0024, -0.0015, +0.0010)$. For the fixed $\psi=1$ in Table 2.4a, this mean excludes a flat conformal metric by §4, Level 1.

**Table 2.4a — Non-CF CTTK ($\psi \equiv 1$, solving for $K < 0$ and $W^i$)**

| $N$ | $H_{\rm spec}$ ($H_{\rm rel}$) | $M_{\rm spec}$ ($M_{\rm rel}$) | $H_{\rm FD4}$ | $M_{\rm FD4}$ | $\lVert K_N - K_{25}\rVert_{L^2}$ | $\lVert W_N - W_{25}\rVert_{L^2}$ | $C_{\rm rms}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 9 | $2.31\times 10^{-14}$ ($4.85\times 10^{-16}$) | $6.19\times 10^{-2}$ ($3.83\times 10^{-2}$) | $2.24\times 10^{-2}$ | $1.29\times 10^{-1}$ | $1.02\times 10^{-2}$ | $6.27\times 10^{-4}$ | 136.956 |
| 13 | $4.00\times 10^{-14}$ ($8.00\times 10^{-16}$) | $1.23\times 10^{-2}$ ($7.56\times 10^{-3}$) | $6.37\times 10^{-3}$ | $5.72\times 10^{-2}$ | $1.21\times 10^{-3}$ | $5.02\times 10^{-5}$ | 138.812 |
| 17 | $9.59\times 10^{-14}$ ($1.89\times 10^{-15}$) | $2.42\times 10^{-3}$ ($1.48\times 10^{-3}$) | $2.54\times 10^{-3}$ | $2.77\times 10^{-2}$ | $1.72\times 10^{-4}$ | $5.44\times 10^{-6}$ | 138.793 |
| 21 | $8.66\times 10^{-14}$ ($1.69\times 10^{-15}$) | $4.65\times 10^{-4}$ ($2.83\times 10^{-4}$) | $1.14\times 10^{-3}$ | $1.48\times 10^{-2}$ | $2.60\times 10^{-5}$ | $6.59\times 10^{-7}$ | 138.7928 |
| 25 | $7.90\times 10^{-14}$ ($1.54\times 10^{-15}$) | $8.70\times 10^{-5}$ ($5.30\times 10^{-5}$) | $5.71\times 10^{-4}$ | $8.62\times 10^{-3}$ | $0$ | $0$ | 138.7928 |

At $N=25$ we obtain $K \in [-5.053, -2.335]$, $\langle W \rangle = (-12.60011457, +14.09291348, -6.06856913)$, ${}^{(3)}R \in [-0.638, +0.516]$, $P_{\rm rms} = 34.477841$.

**Table 2.4b — Non-CF CTT ($K \equiv -4.0$, solving for $\psi > 0$ and $W^i$)**

| $N$ | $H_{\rm spec}$ ($H_{\rm rel}$) | $M_{\rm spec}$ ($M_{\rm rel}$) | $H_{\rm FD4}$ | $M_{\rm FD4}$ | $\lVert \psi_N - \psi_{25}\rVert_{L^2}$ | $\lVert W_N - W_{25}\rVert_{L^2}$ | $C_{\rm rms}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 9 | $1.34\times 10^{-1}$ ($3.28\times 10^{-3}$) | $2.25\times 10^{-1}$ ($6.70\times 10^{-2}$) | $1.80$ | $4.42\times 10^{-1}$ | $4.76\times 10^{-5}$ | $7.29\times 10^{-5}$ | 325.389 |
| 13 | $1.89\times 10^{-2}$ ($4.58\times 10^{-4}$) | $2.48\times 10^{-2}$ ($7.20\times 10^{-3}$) | $7.16\times 10^{-1}$ | $1.59\times 10^{-1}$ | $1.65\times 10^{-6}$ | $6.02\times 10^{-8}$ | 325.480 |
| 17 | $2.41\times 10^{-3}$ ($5.83\times 10^{-5}$) | $2.94\times 10^{-3}$ ($8.49\times 10^{-4}$) | $3.51\times 10^{-1}$ | $7.85\times 10^{-2}$ | $7.04\times 10^{-8}$ | $1.11\times 10^{-9}$ | 325.5119 |
| 21 | $2.24\times 10^{-4}$ ($5.44\times 10^{-6}$) | $3.09\times 10^{-4}$ ($8.90\times 10^{-5}$) | $1.70\times 10^{-1}$ | $4.05\times 10^{-2}$ | $3.23\times 10^{-9}$ | $2.62\times 10^{-12}$ | 325.5119 |
| 25 | $1.61\times 10^{-5}$ ($3.91\times 10^{-7}$) | $2.69\times 10^{-5}$ ($7.75\times 10^{-6}$) | $8.73\times 10^{-2}$ | $2.15\times 10^{-2}$ | $0$ | $0$ | 325.5119 |

At $N=25$ we obtain $\psi \in [0.6508, 0.7389]$, $\langle W \rangle = (-1.50446518, +1.64893325, -0.66273737)$, ${}^{(3)}R \in [-6.258, +4.599]$, $P_{\rm rms} = 108.577107$. The physical spectral momentum residual decreases rapidly in both tests. The CTT Hamiltonian residual also decreases rapidly, while the CTTK Hamiltonian is near roundoff throughout for $\psi=1$. The independent finite-difference residuals decrease more slowly. For instance, in CTT the last two FD4 Hamiltonian errors have ratio $0.170/0.0873\simeq1.95$ compared with $(25/21)^4\simeq2.01$. The largest conformal Newton residuals at the collocation nodes across the five grids are $2.91\times10^{-12}$ for CTTK and $9.02\times10^{-12}$ for CTT. Discrete derivatives of nonlinear products need not obey the continuum identities, so the residuals reconstructed from the physical fields can be substantially larger.

---

## 3. Multiple-Solution Branch Selection Criterion

### 3.1 Local selection along a specified family

Consider a one-parameter family of free data $(\phi,\Pi,V,\bar\gamma,\bar A_{\rm TT},K)$ in fixed-$K$ CTT. Assume that $D_W\mathcal M_{\rm conf}=\bar\Delta_{\mathbb L}$ is invertible on the sector being solved, after imposing any compatibility conditions and fixing any kernel. Then (2) determines $W=W(\psi,\lambda)$ locally. Write $F(\psi,\lambda)=\mathcal H_{\rm conf}(\psi,W(\psi,\lambda),\lambda)$.

**Fixed-$W$ operator.** At a solution, $\mathcal L_*=-D_\psi\mathcal H_{\rm conf}=-8\bar D^2+q_*$ with
$$
q_* = \bar R-8\pi|\bar\nabla\phi|_{\bar\gamma}^2
   +5\psi_*^4\left(\tfrac23 K^2-16\pi\rho_0\right)
   +7\psi_*^{-8}|\bar A|^2.
$$
Using (1) to eliminate $\tfrac23 K^2-16\pi\rho_0$ yields
$$
q_* = 40\frac{\bar D^2\psi_*}{\psi_*}-4\left(\bar R-8\pi|\bar\nabla\phi|_{\bar\gamma}^2\right)
   +12\psi_*^{-8}|\bar A|^2 .
$$
This self-adjoint operator is the second variation at **fixed** $W_*$ of
$$
\mathcal E[\psi]=\int_{\mathbb T^3}\left[
4|\bar\nabla\psi|_{\bar\gamma}^2
+\tfrac12(\bar R-8\pi|\bar\nabla\phi|_{\bar\gamma}^2)\psi^2
+\tfrac16(\tfrac23 K^2-16\pi\rho_0)\psi^6
+\tfrac16\psi^{-6}|\bar A|^2\right]d\bar V.
$$

**Coupled operator.** Differentiating (2) gives $W_\psi=-(D_W\mathcal M_{\rm conf})^{-1}D_\psi\mathcal M_{\rm conf}$. Thus the negative reduced Jacobian is
$$
\mathcal S_*=-F_\psi=\mathcal L_*+
 D_W\mathcal H_{\rm conf}\,(D_W\mathcal M_{\rm conf})^{-1}D_\psi\mathcal M_{\rm conf}.
$$
If $\tfrac23 dK+8\pi S=0$, in particular for CMC and $S=0$, the second term vanishes. Otherwise $\mathcal S_*$ can be non-self-adjoint. In the numerical tables $\mu_1(\mathcal S_*)$ refers to the eigenvalue with least real part, real and isolated near the observed crossing. There is no general ordering of complex eigenvalues by sign.

**Local fold test.** Invertibility of $F_\psi$ makes the solution locally a graph over $\lambda$. A zero mode signals a loss of invertibility. To identify a simple fold one must also check nondegeneracy. In the discretization (or in an index-zero Fredholm setting with a smooth reduced map), suppose $F_\psi$ has one-dimensional kernel and cokernel with right and left null vectors $u,\ell$. Require
$$
\ell^T F_\lambda\ne0,\qquad \ell^T F_{\psi\psi}[u,u]\ne0 .
$$
Here $\ell^T$ denotes dual pairing. The first condition makes the augmented derivative onto. Choose a local branch coordinate $m$ with $\psi_m=u$ at the singular point. Differentiating $F=0$ once and twice there, and projecting with $\ell^T$, gives
$$
\lambda_m=0,\qquad
\lambda_{mm}=-\frac{\ell^T F_{\psi\psi}[u,u]}{\ell^T F_\lambda}.
$$
A negative value is a local maximum. Section 3.3 tests these conditions numerically in the 1D sector.

**Choice of solution.** To select an expanding weak-field solution, choose $K<0$ and continue from a specified regular small-field solution as the prescribed profiles are varied. Follow the connected segment up to its first loss of regularity. For a reference with positive least real part, a simple real mode of least real part crossing zero at a fold distinguishes the two nearby sides. In the decoupled self-adjoint case positivity gives a strict local minimum of $\mathcal E$ with Morse index zero. In the coupled problem the fixed-$W$ test can miss the turn. Positivity alone cannot establish connection to the reference, and no preference is inferred from this test for disconnected branches or for a complex pair crossing the imaginary axis. The labels “weak” and “strong” in §3.3 refer to the two sides traced from the specified starting solution.

For fixed-$\psi$ CTTK, (3) has one expanding root for a given $W$ wherever the radicand is positive. Use $s=-1$ for expansion, and require an invertible derivative of the remaining momentum equations for local continuation. If the radicand reaches zero the elimination and its derivative need separate treatment. The sign choice by itself gives no global uniqueness of $W$.

### 3.2 Decoupled radial check

In the [spherical model of Baumgarte, Clough and Giblin, equations (10)–(15)](https://arxiv.org/html/2509.26470v2), set $r_{\rm od}=1$. The interior profile is proportional to $u_\alpha(r)=\sqrt{\alpha/(r^2+\alpha^2)}$ and the matching function is $f(\alpha)=\alpha^5/(1+\alpha^2)^3$. It reaches its maximum at $\alpha=\sqrt5$.

Holding the effective source fixed, write $v=r\,\delta\psi$. The radial zero-mode equation inside is $-v''-15u_\alpha^4v=0$ with $v(0)=0$. Outside, $\delta\psi$ must decay and $v''=0$, so exterior matching imposes $v'(1)=0$ for a zero mode. The regular interior solution with $v_0'(0)=1/\alpha$ gives
$$
v_0(r)=\frac{r(\alpha^2-r^2)}{(r^2+\alpha^2)^{3/2}},\qquad
v_0'(1)=\frac{\alpha^2(\alpha^2-5)}{(1+\alpha^2)^{5/2}} .
$$

In this table $\mu_1$ and the Morse index refer to the radial operator **on $[0,1]$** with $v(0)=v'(1)=0$. Its only zero crossing for $\alpha>0$ is at $\sqrt5$, where the regular solution has no internal nodes, hence it is the lowest mode. At large $\alpha$ the potential tends uniformly to zero and the lowest eigenvalue is positive. For $1<\alpha<\sqrt5$ the quadratic form on $v_0$ is $v_0(1)v_0'(1)<0$. Continuity and absence of other zeros give exactly one negative eigenvalue for all $0<\alpha<\sqrt5$. This argument makes no assertion of a positive spectral gap on the exterior half-line. The shooting check uses 4000 RK4 steps on $[0,1]$.

| $\alpha$ | $f(\alpha)$ | Exact $v_0'(1)$ | RK4 $v_0'(1)$ | RK4 $v_0(1)$ | Classification |
|---:|---:|---:|---:|---:|---|
| 0.5 | 0.016000 | $-0.6797646652$ | $-0.6797646652$ | $-0.536656$ | strong ($\mu_1<0$, $m=1$) |
| 1.0 | 0.125000 | $-0.7071067812$ | $-0.7071067812$ | $+4.4\times 10^{-15}$ | strong ($\mu_1<0$, $m=1$) |
| 1.5 | 0.221211 | $-0.3249427185$ | $-0.3249427185$ | $+0.213346$ | strong ($\mu_1<0$, $m=1$) |
| 2.0 | 0.256000 | $-0.0715541753$ | $-0.0715541753$ | $+0.268328$ | strong ($\mu_1<0$, $m=1$) |
| $\sqrt{5}$ | 0.258804 | $0$ | $+5.1\times 10^{-16}$ | $+0.272166$ | **critical fold** ($\mu_1=0$) |
| 2.5 | 0.256263 | $+0.0552007545$ | $+0.0552007545$ | $+0.268938$ | weak ($\mu_1>0$, $m=0$) |
| 5.0 | 0.177799 | $+0.1450563130$ | $+0.1450563130$ | $+0.181030$ | weak ($\mu_1>0$, $m=0$) |
| 10.0 | 0.097059 | $+0.0926659475$ | $+0.0926659475$ | $+0.097533$ | weak ($\mu_1>0$, $m=0$) |

### 3.3 Periodic non-CF Einstein–scalar fold (Test 1C)

We retain the original test profiles. Set $f=0.4\sin x$, $\bar\gamma=\operatorname{diag}(1,e^f,e^{-f})$, $\bar A_{\rm TT}^{yz}=\bar A_{\rm TT}^{zy}=0.15$ with all other components zero, $K_0=-6$, $V_0=0.2$, and
$$
\partial_x\phi=0.15\cos x,\qquad
g(x)=\exp\left(-\frac{d(x,\pi)^2}{2(0.55)^2}\right),\qquad
\Pi(x;\lambda)=-\sqrt{0.01+2\lambda g(x)}.
$$
Here $d$ is shortest distance on the circle. The periodically extended Gaussian is continuous with a small derivative jump at the antipode, so we do not assume exponential spatial convergence for this test. The tensor is trace-free and divergence-free by the diagonal metric and $y,z$ independence. These two directions retain Killing vectors. We restrict to $x$ dependence with $W^i=(W,0,0)$, and the other two momentum equations vanish. In this sector
$$
P W=8\pi\psi^6 S_x,\qquad P=\tfrac43\partial_x^2-(f')^2,\qquad
|\bar A|^2=\tfrac83(W')^2+2(f')^2W^2+2(0.15)^2.
$$
The integral of $-W P W$ is $\int[\tfrac43(W')^2+(f')^2W^2]\,dx$, positive for any nonzero periodic $W$. This justifies eliminating $W$ in this sector. At the turn $\langle S_x\rangle\simeq-0.01530$.

**Locating the turn.** [fold_1d.py](fold_1d.py), called by [run_1d_analysis.py](run_1d_analysis.py), starts at $\lambda=0.05$ with Newton iteration from $\psi=1$. Pseudo-arclength continuation uses $\lVert (\delta\psi,\delta\lambda)\rVert^2=\langle(\delta\psi)^2\rangle+(\delta\lambda)^2$. At $N=128$, $\Delta s=0.02$, steps 10 and 11 bracket a Schur sign change, from $+0.717551$ to $-0.115759$. The largest sampled $\lambda$ is **step 11**, with $\lambda=0.154683762861$, $\psi_{\max}=0.885315$ and $\mu_1(\mathcal L_*)=52.1461$. This point is already on the strong side.

Within the bracket use $m=\langle\psi\rangle$ as a local coordinate. For each trial $m$ we initialize from the secant and Newton-solve $F(\psi,\lambda)=0$, $\langle\psi\rangle=m$ for **both** $\psi$ and $\lambda$, recomputing $W$ from $P$ each time. In particular $P W_\psi[u]=48\pi\psi^5 S_xu$ and $P W_\lambda=8\pi\psi^6\partial_\lambda S_x$. Brent's method then zeros the real eigenvalue of $-F_\psi$ with least real part as a function of $m$ (absolute and relative tolerances $10^{-13}$ in $m$). The Newton corrector requires the maximum absolute update to be below $10^{-12}$ and the maximum absolute residual of its bordered system to be below $10^{-10}$. The continuation samples supply only the bracket and initial guesses.

![The parameter reaches a maximum at mean psi 0.800687. The Schur eigenvalue passes through zero there. The step-11 sample lies to the right at mean psi 0.803663.](data/fold.png)

*Figure 1.* At $N=128$ the same mean $\psi$ marks the maximum of $\lambda$ and the zero of $\mu_1(\mathcal S_*)$. The orange point is the largest sampled $\lambda$ for $\Delta s=0.02$. The lines connect states corrected at fixed mean, using a magnified vertical scale for the parameter offset.

**Spatial refinement at $\Delta s=0.02$.** These are the corrected states. $H_\infty$ and $M_\infty$ are the maximum absolute residuals of (1) and the $x$ component of (2) at collocation points. The extra digits expose the size of the numerical differences.

| $N$ | $\lambda_c$ | $\psi_{\max}$ | $\mu_1(\mathcal L_*)$ | $\mu_1(\mathcal S_*)$ | $H_\infty$ | $M_\infty$ |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 0.154688269468 | 0.881573933 | 51.4035023 | $+2.98\times10^{-13}$ | $1.47\times10^{-13}$ | $1.71\times10^{-13}$ |
| 64 | 0.154688270169 | 0.881573933 | 51.4035022 | $+1.40\times10^{-13}$ | $2.74\times10^{-12}$ | $6.93\times10^{-13}$ |
| 96 | 0.154688270305 | 0.881573933 | 51.4035022 | $-6.30\times10^{-13}$ | $1.40\times10^{-12}$ | $1.76\times10^{-12}$ |
| 128 | 0.154688270355 | 0.881573933 | 51.4035021 | $+4.34\times10^{-12}$ | $3.33\times10^{-12}$ | $4.39\times10^{-12}$ |

**Between grid points.** We also evaluate (1)–(2) at $x_j=(j+1/2)2\pi/N$ using Fourier interpolation and differentiation of both $\psi$ and $W$, with the prescribed profiles evaluated directly at $x_j$. These points were excluded from the solve. The maximum absolute residuals $(H,M)$ decrease from $(3.38\times10^{-6},4.14\times10^{-8})$ at $N=32$ to $(2.03\times10^{-8},1.23\times10^{-8})$ at $N=128$ (see `midpoint_residuals`). The much smaller nodal residuals in the table measure how accurately the discrete equations were solved.

**Continuation step at fixed $N=128$.** The last column is the refined value minus the largest sampled $\lambda$ on the traced arc. We used 44 steps for $\Delta s=0.02$ and 30, 60 and 120 steps for the three smaller step sizes, respectively. Each trace includes both sides of the turn.

| $\Delta s$ | Sample step | Sampled maximum | $\mu_1(\mathcal S_*)$ there | Refined $\lambda_c$ | Difference |
|---:|---:|---:|---:|---:|---:|
| 0.0200 | 11 | 0.154683762861 | $-0.115759$ | 0.154688270355 | $4.5075\times10^{-6}$ |
| 0.0100 | 22 | 0.154685145368 | $-0.096403$ | 0.154688270355 | $3.1250\times10^{-6}$ |
| 0.0050 | 44 | 0.154685450260 | $-0.091584$ | 0.154688270355 | $2.8201\times10^{-6}$ |
| 0.0025 | 87 | 0.154688257012 | $+0.006306$ | 0.154688270355 | $1.3343\times10^{-8}$ |

Changing $N$ from 32 to 128 moves the refined value by about $8.9\times10^{-10}$. At $N=128$ the $\Delta s=0.02$ sampling error alone is about $4.51\times10^{-6}$. Agreement across spatial grids at one step size cannot test this error. We report **$\lambda_c\approx0.15468827$**, **$\psi_{\max}\approx0.881574$** and **$\mu_1(\mathcal L_*)\approx+51.4035$** as numerical estimates.

**Turning-point check.** At $N=128$ solving for the zero of $d\lambda/dm$ using the bordered Newton matrix gives $\lambda=0.154688270355$ at $m\simeq0.800687135$. At the Schur zero the two smallest singular values of $F_\psi$ are about $1.3\times10^{-11}$ and $53.02$. With $\langle u\rangle=1$, $\lVert \ell\rVert_2=1$, we get $|\ell^T F_\lambda|\simeq278.95$ and $|\ell^T F_{\psi\psi}[u,u]|\simeq291.04$. The resulting $\lambda_{mm}\simeq-1.04336$ agrees with $-1.04341$ from a centered second difference of the corrected states at $m\pm0.001$. This supports a simple maximum of the discretized branch.

**Independent differential-equation check.** [verify_fold_bvp.py](verify_fold_bvp.py) uses adaptive boundary-value collocation, without any continuation data. The coefficients of the reduced equations are even about $x=0,\pi$. On $[0,\pi]$ we solve for $(\psi,W)$, a coupled null vector $(u,v)$ at fixed $\lambda$, and a fixed-$W$ eigenfunction $e$, with unknown parameters $\lambda,\mu$. In addition to (1) and (2) in this sector we impose
$$
P v =48\pi\psi^5 S_x u,\qquad
\mathcal L_*u=\psi^{-7}\left[\tfrac{16}{3}W'v'+4(f')^2Wv\right],\qquad
\mathcal L_* e=\mu e.
$$
All five fields have Neumann conditions at both ends, with $u(\pi)=e(\pi)=1$. Even reflection gives periodic fields. The computed $e$ is positive on the probe grid, as expected for the lowest fixed-$W$ eigenfunction. At solver tolerances $10^{-5},10^{-7},10^{-9}$ the estimates of $\lambda$ are $0.154688271924$, $0.154688270422$, $0.154688270416$. The last run gives $\psi_{\max}=0.881573933$ and $\mu=51.4035021$. Its $\lambda$ differs from the $N=128$ Fourier estimate by $6.1\times10^{-11}$ (see [data/fold_bvp.json](data/fold_bvp.json)). The difference measures agreement of these two calculations, without a rigorous continuum error bound.

**Two solutions at identical free data.** We also correct both sides at fixed $\lambda=0.152$, using the nearby continuation points only as starting guesses.

| $N=128$ | $\psi_{\max}$ | $\langle\psi^6\rangle$ | $\langle W\rangle$ | $\mu_1(\mathcal L_*)$ | $\mu_1(\mathcal S_*)$ | $H_\infty$ | $M_\infty$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Weak | 0.810001 | 0.175776 | 1.26612 | $+39.0022$ | $+2.91676$ | $3.78\times10^{-12}$ | $2.48\times10^{-12}$ |
| Strong | 1.008696 | 0.574737 | 4.56208 | $+82.1990$ | $-2.77483$ | $3.18\times10^{-12}$ | $1.09\times10^{-11}$ |

The fixed-$W$ eigenvalue is positive on both sides. The Schur sign distinguishes this pair. The saved $N=128$ grid values include both solutions and the corrected fold, with the coupled null mode and the fixed-$W$ eigenfunction at the fold. [verify_revision.py](verify_revision.py) checks their equations by direct FFT differentiation. See `test_1c` in [data/results_1d.json](data/results_1d.json), specifically `periodic_noncf_fold_convergence`, `periodic_noncf_fold_step_check`, `matched_pair_example` and `periodic_noncf_fold_curve_sample`.

**Fixed-$\psi$ CTTK check.** For $\epsilon=0.4$, $c_{\rm TT}=0.15$, $V_0=0.2$, $\psi=1$, $N=64$, and $\partial_x\phi=-\Pi=\sqrt{S_0}$, the six tested values $S_0\in\{0,0.05,0.1,0.2,0.5,1\}$ give a smallest real part of the spectrum of $-D_W\mathcal M_{\rm CTTK}$ between $0.07907$ and $0.07940$ in the $x$ sector. This tests local regularity at the computed points only.

---

## 4. Which Scalar-Field Configurations Require Breaking Conformal Flatness on $\mathbb{T}^3$?

Set $\bar\gamma_{ij}=\delta_{ij}$. On the flat torus the only periodic conformal Killing vectors are translations. Indeed the Fourier symbol of $\Delta_{\mathbb L}$ is $-|q|^2 I-qq^T/3$ and is invertible for every nonzero $q$. Integrating (2) gives
$$\int_{\mathbb T^3}\psi^6\left(\tfrac23\partial_iK+8\pi S_i\right)d^3x=0,\qquad S_i=-\Pi\,\partial_i\phi,\qquad i=1,2,3.\tag{4}$$
Another identity follows from writing the divergence of the total conformal shear on the left in (2), dividing by $\psi^6$ and integrating by parts,
$$8\pi\int_{\mathbb T^3}S_i\,d^3x=6\int_{\mathbb T^3}(\partial_j\ln\psi)\,\psi^{-6}\bar A^{ij}\,d^3x.\tag{5}$$

We distinguish four choices of free data. Levels 1–3 give restrictions under different assumptions. Level 4 allows all these geometric quantities to vary.

### Level 1 — Constant-$\psi$ conformally flat CTTK

For $\psi=\psi_0>0$ constant the integral of $\psi_0^6\partial_i K$ vanishes, so (4) requires
$$\int_{\mathbb T^3} S_i\,d^3x=-\int_{\mathbb T^3}\Pi\,\partial_i\phi\,d^3x=0\qquad (i=1,2,3).$$
This excludes nonzero mean momentum even if $S_i$ changes sign.

### Level 2 — CMC conformally flat ($K=K_0$ constant)

Equation (4) now reads $\int_{\mathbb T^3}\psi^6S_i\,d^3x=0$. For fixed smooth $\psi$ and smooth data it is the compatibility condition for the flat periodic momentum equation, as seen from the symbol above.

**Theorem 1 (positive weights for CMC momentum compatibility).** Let $S$ be a continuous periodic vector field, here $-\Pi\nabla\phi$. A strictly positive continuous $\psi$ satisfying $\int\psi^6 S\,d^3x=0$ exists if and only if $0$ is in the relative interior of the convex hull of the range of $S$. Whenever such a weight exists, one can take $\psi$ smooth.

*Proof.* By finite-dimensional separation the relative interior condition is equivalent to the absence of a vector $v$ with $v\cdot S\ge 0$ everywhere and $v\cdot S\not\equiv0$. Such a vector would give $\int\psi^6 v\cdot S\,d^3x>0$ for every positive weight, by continuity.

Conversely, assume there is no such vector. Put $U=\operatorname{span}\{S(x)\}$. If $U=\{0\}$ take $\psi=1$. Otherwise every unit vector $v\in U$ has $v\cdot S(x)<0$ somewhere. Compactness of the unit sphere in $U$ gives finitely many points $x_a$ and a uniform $r>0$ such that $\min_a v\cdot S(x_a)<-r$ for all these $v$. For sufficiently narrow smooth nonnegative unit-integral bumps $\rho_a$ about $x_a$, the vectors $y_a=\int\rho_a S\,d^3x$ are within $r/2$ of $S(x_a)$. Thus their convex hull contains the ball of radius $r/2$ about zero in $U$, by separation. Choose $\eta>0$ small so that $-\eta\int S\,d^3x$ lies in this ball and write it as $\sum_a c_a y_a$ with $c_a\ge0$ and $\sum_a c_a=1$. Then $\psi=(\eta+\sum_a c_a\rho_a)^{1/6}$ has all the required properties. $\square$

For a smooth single-valued $\phi$ with $\Pi$ nowhere zero, $\psi^6=1/|\Pi|$ already gives a balancing weight, since $\int\nabla\phi\,d^3x=0$. In contrast, $\phi=A\sin x$, $\Pi=-B\cos x$ with $AB>0$ gives $S_x=AB\cos^2x$, excluding every CMC solution with flat conformal metric. A pure winding profile $\phi=\mathbf c\cdot\mathbf x$ with $\mathbf c\ne0$, constant $\Pi_0\ne0$ and constant potential gives $S=-\Pi_0\mathbf c$, also excluded. Winding is an optional shift-symmetric extension in which $d\phi$ is periodic and $\phi$ is understood on the cover.

**Additional CMC Hamiltonian bound.** Theorem 1 concerns the momentum compatibility condition alone. The same $\psi$ must also satisfy (1). For $\bar\gamma=\delta$ and constant $K=K_0$, divide (1) by $\psi>0$ and integrate with the flat measure $d^3x$ on $\mathbb T^3$. Periodicity gives
$$
\int \frac{\Delta\psi}{\psi}
=-\int\nabla(\psi^{-1})\cdot\nabla\psi
=\int\frac{|\nabla\psi|^2}{\psi^2}.
$$
With $\rho_0=\tfrac12\Pi^2+V(\phi)$ and $|\bar A|^2=\bar A_{ij}\bar A^{ij}$ for the **total** conformal shear, this yields
$$
\frac{2}{3}K_0^2\int\psi^4
=16\pi\int\psi^4\rho_0
+8\pi\int|\nabla\phi|^2
+\int\psi^{-8}|\bar A|^2
+8\int\frac{|\nabla\psi|^2}{\psi^2}.
\tag{6}
$$
Since $\rho_0\ge V(\phi)\ge\min_{\mathbb T^3}V(\phi)$ and $\int\psi^4>0$, dropping nonnegative terms gives
$$K_0^2\ge24\pi\min_{\mathbb T^3}V(\phi).$$
The inequality is strict if any of $\Pi$, $\nabla\phi$, $\bar A$ or $\nabla\psi$ is nonzero somewhere. This is a necessary condition for CMC conformally flat data. The symbolic calculation in §2.1 and the nonconstant-$\psi$ check in §4.1 test (6).

### Level 3 — Zero-Shear Conformally Flat ($\bar\gamma_{ij}=\delta_{ij}, \bar{A}_{ij}=0$)
Equation (2) becomes $S_i = -\frac{1}{12\pi}\partial_i K$, so $S_i$ must be an **exact** 1-form. This requires $\partial_{[i}S_{j]} = -\partial_{[i}\Pi\,\partial_{j]}\phi = 0$ (i.e. $d\Pi\wedge d\phi = 0$) and $\oint_\gamma S_i\,dx^i = 0$ around all non-contractible cycles of $\mathbb{T}^3$.

### Level 4 — Unrestricted conformal flatness

**Theorem 2 (existence with free geometric data).** For a smooth periodic canonical scalar profile and normal momentum on $\mathbb T^3$, with smooth potential, there exist smooth periodic $\psi>0$, $K<0$, $W$ and $\bar A_{\rm TT}$ giving a solution of (1)–(2) with $\bar\gamma=\delta$. The same construction applies to a shift-symmetric winding profile $\phi=\mathbf c\cdot\mathbf x+\tilde\phi$ with periodic $\tilde\phi$ and constant $V$.

*Proof.* Take $\psi_{\mathbf a}=1+\sum_{m=1}^3 a_m\sin x_m$ for small $\mathbf a$, and $\bar A_{\rm TT}=\Lambda T_\delta$ with
$$
T_\delta=\begin{pmatrix}0&f(z)&f(y)\\ f(z)&0&f(x)\\ f(y)&f(x)&0\end{pmatrix},
\qquad f(t)=\sqrt{1+\delta\cos t}.
$$
Each off-diagonal entry is independent of both coordinates used as its indices. Thus $T_\delta$ is divergence-free and trace-free, and $|T_\delta|^2\ge6(1-|\delta|)$ for $|\delta|<1$. Write $\varepsilon=1/\Lambda$, $W=\Lambda\hat W$, $K=\Lambda\hat K$. With $\psi=\psi_{\mathbf a}$, equation (3) on the expanding branch becomes
$$
\hat K=-\sqrt{\tfrac32\psi^{-12}|T_\delta+\bar{\mathbb L}\hat W|^2
              +\varepsilon^2(12\psi^{-5}\Delta\psi+24\pi\rho)}.
$$
Let $\mathbb P_0 Z=Z-\langle Z\rangle$ remove the mean. The rescaled momentum residual is
$$
R=\Delta_{\mathbb L}\hat W-\psi^6\left(\tfrac23\nabla\hat K+8\pi\varepsilon S\right).
$$
First solve $\mathcal G=\mathbb P_0 R=0$ with mean-zero $\hat W$. Then vary the three parameters $\mathbf a$ to solve $F=\langle R\rangle=0$.

**Mean-zero equations.** Fix an integer $s\ge2$ and use the mean-zero vector Sobolev spaces $H^{s+2}_0\to H^s_0$ on the torus (subscript 0 here denotes zero mean). At $(\hat W,\mathbf a,\delta,\varepsilon)=(0,0,0,0)$, $\psi=1$, $|T_0|^2=6$ and $\hat K=-3$. The radicand is 9. In a neighborhood of this point $\psi$ and the radicand are uniformly positive by Sobolev embedding. Products and smooth composition in $H^{s+1}$ show that $\mathcal G$ is smooth as a map of $\hat W$ and the three sets of parameters.

The variation of $\hat K$ with respect to $\hat W$ at the base point is $-\tfrac12 T_0:\bar{\mathbb L}\,\delta\hat W$. With $q^2=\mathbf q^T\mathbf q$ and $\mathbf b=T_0\mathbf q$, the symbol of $D_{\hat W}\mathcal G$ on a nonzero Fourier mode is
$$
M(\mathbf q)=-q^2 I_3-\tfrac13\mathbf q\mathbf q^T-\tfrac23\mathbf q\mathbf b^T .
$$
The rank-one determinant formula, also checked in [verify_symbolic.py](verify_symbolic.py), gives
$$
\det M(\mathbf q)=-\tfrac23 q^6-\tfrac23 q^4(q_x+q_y+q_z)^2\le-\tfrac23 q^6 .
$$
The inverse on the unit sphere is bounded by compactness, hence $\lVert M^{-1}\rVert\le C q^{-2}$. This yields an isomorphism on the stated spaces. The implicit function theorem gives a unique nearby mean-zero $\hat W(\mathbf a,\delta,\varepsilon)$ solving $\mathcal G=0$, depending smoothly on the parameters.

**Three mean equations.** At $\mathbf a=0$, $\varepsilon=0$ the mean vanishes for every small $\delta$ by periodicity. Denote the corresponding $\hat K$ by $\hat K_\delta$. To first order,
$$
\hat W_m(0,\delta,0)=-\tfrac\delta4\sin x_m+O(\delta^2),
\qquad
\hat K_\delta=-3-\tfrac\delta2\sum_m\cos x_m+O(\delta^2).
$$
Indeed the first-order longitudinal tensor for this $\hat W$ is diagonal, orthogonal to $T_0$. Expanding $|T_\delta|^2=6+2\delta\sum_m\cos x_m$ gives the stated $\hat K_\delta$, and $(\Delta_{\mathbb L}\hat W)_m=\tfrac\delta3\sin x_m+O(\delta^2)$ agrees with $\tfrac23\partial_m\hat K_\delta$. Uniqueness of the linear solve fixes the first-order terms.

Integration by parts on the solution of $\mathcal G=0$ gives
$$
F_i=4\langle\psi^5(\partial_i\psi)\hat K\rangle-8\pi\varepsilon\langle\psi^6 S_i\rangle .
$$
Since $\partial_i\psi=a_i\cos x_i$, its derivative at $(\mathbf a,\delta,\varepsilon)=(0,\delta,0)$ is
$$
(B_\delta)_{ij}=\partial_{a_j}F_i=4\delta_{ij}\langle\cos x_i\,\hat K_\delta\rangle
=(-\delta+O(\delta^2))\delta_{ij}.
$$
Fix a sufficiently small $\delta>0$ so $B_\delta$ is invertible. At $\mathbf a=0$, $F=-8\pi\varepsilon\langle S\rangle$ exactly. A second application of the implicit function theorem gives a local solution
$$
\mathbf a^*(\varepsilon)=8\pi\varepsilon B_\delta^{-1}\langle S\rangle+O_\delta(\varepsilon^2).
$$
Here $B_\delta^{-1}=-\delta^{-1}(I+O(\delta))$. Replacing $B_\delta$ by $-\delta I$ is an additional small-$\delta$ approximation.

**Reconstruction and smoothness.** For all sufficiently large $\Lambda$ this solution remains in the positive neighborhood, even for bounded negative values of $V(\phi)$. The algebraic choice of $\hat K$ enforces (1), with $K<0$. Both projections of $R$ vanish, giving (2). To see smoothness in space, translate all prescribed coefficient functions together by a small vector $h$, including the chosen $\psi$ and $T_\delta$. Their dependence on $h$ is smooth in every required Sobolev norm. The derivative of $\mathcal G$ in $\hat W$ remains invertible by openness. Local uniqueness therefore identifies the smooth solution map in $h$ with the translates of $\hat W$ itself, since translations commute with the equations and the mean projection. All spatial derivatives of $\hat W$ thus belong to $H^{s+2}$, and $\hat K$ is smooth as well. $\square$

Consequently none of the scalar profiles in Theorem 2 alone forces a non-flat conformal metric if these geometric data are all free. Fixing $K$, $\psi$ or the TT tensor changes the question. The construction gives no bound on the minimum shear or on how small the curvature can be made.

### 4.1 Examples and numerical check of the CMC balance

For the flat 1D tests `Wp` in [run_1d_analysis.py](run_1d_analysis.py) denotes the longitudinal component $B=(\bar{\mathbb L}W)^{xx}=\tfrac43 W'$. Its contribution to $|\bar A|^2$ is $\tfrac32B^2$. The 1D momentum residuals below are the absolute maxima of the physical covariant $x$ component. The examples tune one parameter to meet the mean condition. They illustrate the distinctions among the levels above.

**1B-ex1, sign-changing momentum at constant $K$.** Take $\partial_x\phi=0.4\cos x$, $\Pi=0.8\cos x-b\exp[-d(x,0)^2/(2\cdot0.35^2)]$, $V_0=0.5$, $K=-16$ and $\bar A_{\rm TT}=0$. At $N=96$ we tune $b$ to $b^*\simeq2.518604565725$ by solving the weighted momentum condition, then hold it fixed as $N$ varies. Here $S_x$ ranges from about $-0.320$ to $+0.687$ and $\langle S_x\rangle\simeq-0.02769$. Constant $\psi$ is excluded. The CMC solution has nonconstant $\psi$.

| $N$ | $\langle\psi^6 S_x\rangle$ | $H_{\rm spec}$ | $M_{\rm spec}$ | $H_{\rm FD4}$ | $M_{\rm FD4}$ | Abs. defect in (6), per unit volume |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | $+5.83\times10^{-11}$ | $1.25\times10^{-11}$ | $1.38\times10^{-3}$ | $8.25\times10^{-1}$ | $3.23\times10^{-1}$ | $4.55\times10^{-10}$ |
| 64 | $+3.15\times10^{-17}$ | $4.18\times10^{-11}$ | $1.71\times10^{-8}$ | $6.84\times10^{-2}$ | $2.46\times10^{-2}$ | $6.55\times10^{-13}$ |
| 96 | $+1.78\times10^{-17}$ | $7.69\times10^{-11}$ | $4.54\times10^{-13}$ | $1.43\times10^{-2}$ | $5.05\times10^{-3}$ | $1.20\times10^{-13}$ |
| 128 | $+3.99\times10^{-18}$ | $1.80\times10^{-10}$ | $3.89\times10^{-13}$ | $4.60\times10^{-3}$ | $1.62\times10^{-3}$ | $3.70\times10^{-12}$ |
| 192 | $+6.48\times10^{-17}$ | $7.96\times10^{-10}$ | $1.23\times10^{-12}$ | $9.22\times10^{-4}$ | $3.23\times10^{-4}$ | $6.08\times10^{-13}$ |

**Check of (6).** We divide each integral by $(2\pi)^3$ and use periodic grid means. At $N=96$ the left side is $4.154506805525955$. The four terms on the right, in order, are approximately $0.900593940567$, $2.010619298297$, $1.221329821056$ and $0.021963745605$. Their unrounded sum is $4.154506805526075$. The last term uses the first derivative matrix on $\psi$, whereas the Hamiltonian solve uses the second derivative matrix. The $N=96$ row includes the sampled $\psi$ and $B$ for a direct check. The term-by-term results are stored as `flat_cmc_balance` under `test_1b.ex1_sign_changing_cmc_cf` in [data/results_1d.json](data/results_1d.json). At high resolution roundoff is visible in $H_{\rm spec}$, since $\mathcal H_{\rm phys}=-\psi^{-5}\mathcal H_{\rm conf}$ and $\psi_{\min}\simeq0.38$.

**1B-ex2, one-signed momentum with zero TT part.** For a single-valued $\phi=0.5\sin x$ take $\Pi=-B^*\cos x$, $V_0=1$, $\psi=1-0.2\sin x-0.08\sin 2x-0.03\cos 3x$ and $\bar A_{\rm TT}=0$. The mean residual vanishes numerically at $B^*\simeq0.011448498254$ tuned on the $N=128$ grid. Here $S_x=0.5B^*\cos^2x\ge0$, $\langle S_x\rangle\simeq0.002862$ and $\langle\psi^6 S_x\rangle\simeq0.003493$. Levels 1 and 2 exclude these matter data, as does Level 3 because of the nonzero period of $S$. Allowing nonzero longitudinal shear and varying $K$ gives $K$ between about $-10.288$ and $-8.578$ at $N=192$.

| $N$ | $H_{\rm spec}$ | $M_{\rm spec}$ | $H_{\rm FD4}$ | $M_{\rm FD4}$ |
|---:|---:|---:|---:|---:|
| 32 | $3.55\times10^{-14}$ | $3.11\times10^{-4}$ | $6.96\times10^{-3}$ | $1.43\times10^{-2}$ |
| 64 | $3.55\times10^{-14}$ | $1.62\times10^{-9}$ | $4.70\times10^{-4}$ | $9.69\times10^{-4}$ |
| 96 | $6.39\times10^{-14}$ | $3.85\times10^{-12}$ | $9.29\times10^{-5}$ | $2.01\times10^{-4}$ |
| 128 | $4.97\times10^{-14}$ | $3.38\times10^{-12}$ | $2.96\times10^{-5}$ | $6.43\times10^{-5}$ |
| 192 | $3.55\times10^{-14}$ | $1.58\times10^{-11}$ | $5.85\times10^{-6}$ | $1.28\times10^{-5}$ |

**1B-ex3, constant momentum.** A winding field with $\partial_x\phi=0.2$, $\Pi=-0.2$, $V=0$ has $S_x=0.04$. Use $\psi=1-0.1\sin x$ and the TT tensor $\bar A_{\rm TT}=\Lambda^*\sqrt{1+\tfrac12\cos x}\operatorname{diag}(0,1,-1)$. At the initial $B=0$ the derivative of $K$ with respect to $B$ vanishes. On an even grid, the alternating Nyquist mode is then annihilated by both the first derivative and the mean constraint on $B$. We use a minimum-norm least-squares step for this first linear solve and ordinary Newton steps thereafter.

The computed $\Lambda^*$ is $11.9588620507$ at $N=32$ and $11.9588620261$ at $N=64,96,128,192$ to the precision shown. At $N=192$, $K$ ranges from about $-55.242$ to $-12.977$. Across these grids $H_{\rm spec}<10^{-12}$ and $M_{\rm spec}<10^{-12}$. From $N=32$ to $192$, the FD4 Hamiltonian residuals are $2.23\times10^{-5}$, $1.40\times10^{-6}$, $2.76\times10^{-7}$, $8.74\times10^{-8}$ and $1.72\times10^{-8}$. The FD4 momentum residual falls from $3.77\times10^{-2}$ to $4.70\times10^{-5}$.

**3D-C, constant vector momentum.** Take $\mathbf S=(0.01,-0.007,0.005)$, $\nabla\phi=\mathbf S/\sqrt{|\mathbf S|}$, $\Pi=-\sqrt{|\mathbf S|}$ and $V=0$. We use the ansatz of Theorem 2 with $\Lambda=15$, $\delta=0.25$, solving the mean-zero momentum equations for $W$ inside a three-parameter Newton solve for $\mathbf a$. For this example we require the conformal momentum residual to have mean below $10^{-12}$ in each component and mean-zero part below $5\times10^{-12}$ in maximum norm. These tolerances apply before reconstructing the physical fields. The table reports the physical residuals.

| $N$ | $\mathbf{a} = (a_1, a_2, a_3)$ | $H_{\rm spec}$ ($H_{\rm rel}$) | $M_{\rm spec}$ ($M_{\rm rel}$) | $H_{\rm FD4}$ | $M_{\rm FD4}$ | $C_{\rm rms}$ |
|---:|---|---:|---:|---:|---:|---:|
| 9 | $(-0.071233, 0.053366, -0.035574)$ | $2.63\times 10^{-5}$ ($7.87\times 10^{-10}$) | $1.58$ ($0.730$) | $2.13\times 10^{-2}$ | $3.69$ | $8.943\times 10^{7}$ |
| 13 | $(-0.071420, 0.053411, -0.035572)$ | $5.65\times 10^{-8}$ ($1.68\times 10^{-12}$) | $3.09\times 10^{-1}$ ($0.318$) | $5.13\times 10^{-3}$ | $1.26$ | $8.980\times 10^{7}$ |
| 17 | $(-0.071422, 0.053412, -0.035572)$ | $1.14\times 10^{-10}$ ($3.37\times 10^{-15}$) | $5.80\times 10^{-2}$ ($6.16\times 10^{-2}$) | $1.82\times 10^{-3}$ | $5.14\times 10^{-1}$ | $8.9804\times 10^{7}$ |
| 21 | $(-0.071422, 0.053412, -0.035572)$ | $1.27\times 10^{-11}$ ($3.76\times 10^{-16}$) | $1.04\times 10^{-2}$ ($1.11\times 10^{-2}$) | $7.98\times 10^{-4}$ | $2.36\times 10^{-1}$ | $8.9804\times 10^{7}$ |
| 25 | $(-0.071422, 0.053412, -0.035572)$ | $1.15\times 10^{-11}$ ($3.42\times 10^{-16}$) | $1.82\times 10^{-3}$ ($1.94\times 10^{-3}$) | $4.02\times 10^{-4}$ | $1.23\times 10^{-1}$ | $8.9804\times 10^{7}$ |

At $N=25$ the maximum absolute mean component is $3.38\times10^{-17}$ and the maximum absolute mean-zero component is $1.97\times10^{-12}$ in the conformal momentum equation. We find $\psi\in[0.8399,1.1601]$ and $K\in[-129.68,-17.67]$ to the shown precision. The initial approximation $-8\pi\mathbf S/(\Lambda\delta)\simeq(-0.0670,0.0469,-0.0335)$ can be compared with the converged coefficients in the table. The large $C_{\rm rms}$ illustrates the curvature cost in this example.

### 4.2 Fixed-$K$ scan toward a flat conformal metric (Test 1C)

Fix $\bar A_{\rm TT}=0$, $K_0=-10$, $S_0=0.01$, $V_0=0.2$, $\partial_x\phi=0.1$, $\Pi=-0.1$ and take $\bar\gamma=\operatorname{diag}(1,e^{\epsilon\sin x},e^{-\epsilon\sin x})$. The longitudinal shear grows sharply at the smaller sampled $\epsilon$. Starting from $\psi=1$ at each $\epsilon$, the $N=64$ Newton solve reached the stopping tolerance at $0.061$ and failed to do so at $0.060$. This scan neither locates a fold nor establishes a nonexistence threshold. At exactly $\epsilon=0$ the CMC momentum obstruction in Level 2 applies.

| $\epsilon$ | $\psi_{\min}$ | $\psi_{\max}$ | $\langle W\rangle$ | $\bar{A}_{L,\mathrm{rms}}$ | $\mu_1(\mathcal{L}_*)$ | $\mu_1(\mathcal{S}_*)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.50 | 0.2739 | 0.2750 | $-0.00087$ | $0.00043$ | 1.32 | 1.26 |
| 0.15 | 0.2740 | 0.2751 | $-0.00959$ | $0.00144$ | 1.79 | 1.03 |
| 0.08 | 0.3366 | 0.3460 | $-0.1246$ | $0.0100$ | 6.95 | 1.09 |
| 0.070 | 0.3948 | 0.4189 | $-0.4711$ | $0.0330$ | 15.32 | 1.29 |
| 0.064 | 0.4897 | 0.5539 | $-2.627$ | $0.1681$ | 39.64 | 1.75 |
| 0.0615 | 0.6125 | 0.7487 | $-15.70$ | $0.9658$ | 98.37 | 2.08 |
| 0.0610 | 0.6783 | 0.8584 | $-35.47$ | $2.164$ | 147.96 | 2.15 |
| 0.0600 | — | — | (no convergence) | — | — | — |

---

## 5. Reproducing the results

Run from the directory containing [README.md](README.md). The scripts use Python 3 with NumPy, SciPy and SymPy. The reported calculations used Python 3.10.19, NumPy 2.2.6, SciPy 1.15.3 and SymPy 1.14.0.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 verify_symbolic.py
python3 run_1d_analysis.py
python3 verify_fold_bvp.py
python3 verify_revision.py
python3 run_3d_experiments.py
```

The first three scripts regenerate the [symbolic identities](data/symbolic_checks.json), [1D results](data/results_1d.json) and [independent fold check](data/fold_bvp.json). The fourth, [verify_revision.py](verify_revision.py), tests the analytic derivatives against centered differences and checks the fold bracket, saved fields, eigenfunctions, two solutions at equal $\lambda$, independent boundary-value result and integral balance. The last script regenerates the [3D results](data/results_3d.json). To regenerate Figure 1 after the 1D run, use `python3 plot_fold.py` with Matplotlib installed.

Near-roundoff errors, iteration counts and timings can vary by machine. All $N$ values are numbers of grid points per coordinate direction. Differences labeled $L^2$ in the tables are grid RMS values after Fourier upsampling to the reference resolution (averaged over components as well for $W$). The 1D tail is the largest magnitude among the last four normalized real-FFT coefficients.

---

## 6. Relation to earlier work

- [Aurrekoetxea, Clough and Lim, *Cosmology using numerical relativity*, §2.4](https://arxiv.org/html/2409.01939v2) discuss integrability, conformal flatness and the uniform momentum example. Their [CTTK paper, equations (11) and (16)–(17)](https://arxiv.org/pdf/2207.03125) gives the periodic momentum condition and fixed-$\psi$ approach for flat conformal geometry. Section 4 above keeps the weighted derivative of $K$ when both $K$ and $\psi$ vary.
- [Garfinkle and Mead, *Cosmological initial data for numerical relativity*, §§III–IV](https://arxiv.org/pdf/2006.16360) treat the periodic kernel and specify a rescaled scalar velocity $Q=\psi^6\Pi$ in the one-field example. Here $\Pi$ is prescribed directly, retaining the coupling through $\psi^6$.
- [Joana, *Beginning inflation in conformally curved spacetimes*, §II.2](https://arxiv.org/html/2406.00811v1) uses a non-flat metric, homogeneous scalar field and an algebraically determined field velocity. The solver here takes both scalar profiles as inputs.
- [Aurrekoetxea et al., *GRTresna*, version 2](https://arxiv.org/html/2501.13046v2) describe a multigrid implementation with adaptive refinement and list non-conformally-flat metric data as a future feature in that version. Our tests use uniform periodic Fourier grids.
- [Csukás, *Cosmological initial data without periodic boundary conditions*](https://arxiv.org/abs/2607.21308) evolves a parabolic-hyperbolic constraint system from a regular origin, with flat-FLRW geometric free data and anisotropic perfect-fluid perturbations. The periodic scalar-field problem has a different momentum compatibility condition.
- [Baumgarte, Clough and Giblin, *Restrictions on Initial Conditions in Cosmological Scenarios*](https://arxiv.org/html/2509.26470v2) exhibit a two-branch fluid model. Section 3.2 uses it as a radial check. Section 3.3 tests coupling to the momentum solve in a separate periodic scalar example.

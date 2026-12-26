# PC-003818 — Convergence and fluctuation determinants for coupled finite-temperature bounces

## Scope and results

This is a **partial result** for canonically normalized real scalar fields at fixed temperature. We take the relevant isolated $O(3)$ decay saddle as the target. The local analysis gives a condition for staying on its branch. Comparing different saddles still requires finding them, checking their fluctuation indices and comparing their actions.

* **Part A.** For a regular bounce with one negative radial mode, a positive gap in the rest of the radial spectrum and the regularity specified below, the tangential operator is invertible. Solving the tangential equation gives a positive, gapped normal Schur complement $S_\perp$. On a symmetric discretization preserving these properties, the one-step **linearized** iteration contracts precisely for $0<\alpha<2/\lambda_{\max}(S_\perp)$. Theorems 2 and 3 treat multiple inner steps and Sobolev preconditioning. A separate moving-spline experiment shows ordinary step-size sensitivity. Its old step was about 12 times the arc-length estimate on 70 points. At 0.75 of the estimate the error decreased on every one of 800 updates on both grids tested.
* **Part B.** We validate an implementation of the coupled three-dimensional scalar determinant ratio on curved two- and three-field bounces. For `M1_curved` the renormalized $\ln|\det'\mathcal O/\det\mathcal O_f|$ is $15.231900$ at $\ell_{\max}=140$ and about $15.231859$ after estimating the remaining tail. The corresponding scalar factor is about $4.92543\times10^{-4}$ in benchmark units. The translational collective-coordinate factor is separate, $(S_3/(2\pi T))^{3/2}=2.05833\,T^{-3/2}$. These digits describe a numerical extrapolation. The convergence and cross-check tables give its sensitivity.

## Closest prior work and contribution

**Part B.** The closest prior work is Andreas Ekstedt, [*Higher-Order Corrections to the Bubble-Nucleation Rate at Finite Temperature*, arXiv:2104.11804](https://arxiv.org/abs/2104.11804). It already treats the problem of coupled scalar fluctuations in $d=3$.

| Prior result | Location in Ekstedt |
|---|---|
| Matrix Gel'fand–Yaglom (GY) method for coupled scalars and leading large-$\ell$ term | [Appendix B.1, Eqs. (B.12)–(B.13)](https://arxiv.org/pdf/2104.11804#page=36) |
| Removal of the translational mode for two tunneling scalars | [Sec. 5.2, Eq. (5.23)](https://arxiv.org/pdf/2104.11804#page=18) |
| Extension to any number of tunneling scalars | [Appendix D, especially Eqs. (D.5) and (D.9)](https://arxiv.org/pdf/2104.11804#page=41) |
| Numerical two-scalar example | [Sec. 6.4](https://arxiv.org/pdf/2104.11804#page=30) |

The contributions here are a way to **evaluate the same zero-mode prescription** by differentiating a single rotated regular column, an additional trace subtraction through $(\ell+1/2)^{-3}$ for the coupled sum, and reproducible benchmarks with independent checks of low partial waves. Part B connects the column formula to the normalized cofactor in Eq. (D.9) and compares them numerically. They share homogeneous solutions. The Fredholm and finite-difference methods provide distinct checks of selected partial waves. Higher-order WKB acceleration itself is familiar, for example in [Ekstedt, Gould and Hirvonen, *BubbleDet*, arXiv:2308.15652, Eq. (42)](https://arxiv.org/pdf/2308.15652#page=13).

**Part A.** [Blinov and Morrissey, *Vacuum Stability and the MSSM Higgs Mass*, arXiv:1310.4174, Appendix A](https://arxiv.org/pdf/1310.4174#page=16) already use scaling at fixed path and the single negative mode to argue that the bounce action is minimal under path deformations. Theorem 1 makes the local operator statement explicit. It establishes invertibility of the tangential block, accounts for tangent–normal mixing in the second variation, and obtains a spectral gap for the reduced Hessian. The iteration criteria use that operator. A direction with negative quadratic form need not be an eigenvector.

The alternating update is motivated by [Wainwright, arXiv:1109.4189, Sec. 2.2 and Fig. 5](https://arxiv.org/pdf/1109.4189#page=7), which already discusses amplification of short-wavelength errors by large steps, and [Athron et al., arXiv:2305.02357, Sec. 3.4.1](https://arxiv.org/pdf/2305.02357#page=44). The earlier platform reference, [Hua and Zhu, arXiv:2501.15236](https://arxiv.org/abs/2501.15236), treats wave-function renormalization in bounce computations. We take the kinetic metric to be the identity throughout.

## Part A — Local analysis of path deformation

### Setup and linearization

Suppress $T$ in $V(\phi,T)$ and set $V(\phi_f)=0$. Assume $V\in C^3$, $\nabla V(\phi_f)=0$ and $W_f=\nabla^2 V(\phi_f)\succ0$. Write
$$
 R[\phi]=-\phi''-\frac2r\phi'+\nabla V(\phi),\qquad
 \mathcal H=-\Delta_r+W(r),\quad W(r)=\nabla^2 V(\phi_b(r)).
$$
Here $R[\phi_b]=0$, $\phi_b'(0)=0$ and $\phi_b(\infty)=\phi_f$. We use the radial inner product with measure $4\pi r^2dr$ and form domain $H^1_{\rm rad}$. The regular extension at the origin corresponds to $r\eta(r)$ vanishing there for a radial fluctuation $\eta$. Only the radial sector is used in Part A. Translations have $\ell=1$.

* **(A1) Regular path.** Assume $|\phi_b'|>0$ on $(0,\infty)$, $\nabla V(\phi_b(0))\ne0$, and a bounded $C^2$ unit tangent $e=\phi_b'/|\phi_b'|$ with bounded derivatives, $e'=O(r)$ at zero. The regular expansion begins with $\phi_b'=r\nabla V(\phi_b(0))/3+O(r^3)$. Assume exponential localization of the bounce relative to $\phi_f$ and convergence of $e$ to a constant eigenvector $e_\infty$ of $W_f$, with $e',e''$ decaying exponentially. If the amplitude in the lightest mass eigenspace vanishes, the leading tail may lie in a heavier eigenspace. We impose these frame conditions explicitly.
* **(A2) Nondegeneracy.** Assume the first two min-max values satisfy $\mu_1(\mathcal H)<0<d_*=\mu_2(\mathcal H)$. The second may be the bottom of the essential spectrum. This explicitly excludes a radial zero mode. Isolation of a stationary configuration by itself would not imply this Hessian condition.

In a regular local normal-graph chart, use $r$ on the original path as a label. Write $P_t=ee^T$, $P_\perp=I-P_t$. A first variation of a configuration on a perturbed path has the form $e\,\delta x+u$, with $e^T u=0$. Here $\delta x$ changes the profile along the path and $u$ changes the path normally. These are first-order coordinates. A numerical path parameterization must allow this chart, including the allowed endpoint variations.

On tangent and normal fields write
$$
 \mathcal H=\begin{pmatrix} A&B\\ B^*&C\end{pmatrix},\qquad
 A=\mathcal H_{tt}=-\Delta_r+e^TWe+|e'|^2,\quad
 B=\mathcal H_{t\perp},\quad C=\mathcal H_{\perp\perp}.
$$
The variation of a projection acting on the base residual vanishes because $R[\phi_b]=0$. Consequently the linearized tangential equation is $A\delta x+Bu=0$ and the linearized normal residual is $B^*\delta x+Cu$. Our sign convention is to update by **minus** the projected residual. With a unit-speed path $\phi(x)$ its normal component is $P_\perp(\nabla V-\dot x^2\phi_{xx})$, where $\dot x=dx/dr$. This specifies the sign independently of the convention for the constraining force.

### Theorem 1 — Tangential invertibility and the reduced Hessian

Under (A1)–(A2), $A$ has one negative eigenvalue and a bounded inverse. The reduced normal operator
$$
 S_\perp=C-B^*A^{-1}B
$$
is self-adjoint and has a strictly positive lower bound. In particular the negative direction is accounted for by the profile solve even when $B\ne0$.

**Proof.** First use the fixed-path scaling argument of [Blinov and Morrissey, Appendix A, Eqs. (A.6)–(A.11)](https://arxiv.org/pdf/1310.4174#page=17). In our convention $\phi_\lambda(r)=\phi_b(\lambda r)$,
$$
 S_3[\phi_\lambda]=\lambda^{-1}K+\lambda^{-3}U,\qquad
 K=2\pi\int_0^\infty r^2|\phi_b'|^2\,dr,\quad
 U=4\pi\int_0^\infty r^2 V(\phi_b)\,dr .
$$
Stationarity gives $U=-K/3$ and $S_3=2K/3$. The variation $v=r\phi_b'=e\,r|\phi_b'|$ is tangential and belongs to the form domain. The second derivative at $\lambda=1$ is
$$
 q_{\mathcal H}[v]=2K+12U=-2K=-3S_3<0 .
$$
Here the quadratic form denotes the second derivative, so the coefficient of $(\lambda-1)^2$ is $-K$. With the inverse scaling of Eq. (A.7) one obtains the same coefficient by expanding $\lambda K+\lambda^3 U$. Only the sign is needed. In fact $R[\phi_\lambda](r)=(1-\lambda^2)\nabla V(\phi_b(\lambda r))$, so $\mathcal H v=-2\nabla V(\phi_b)$, which can have a normal component on a curved path. The test establishes a negative direction for $A$ even in that case. Restriction of the form to tangential fields gives $\mu_2(A)\ge\mu_2(\mathcal H)=d_*>0$ by min-max. Thus the first spectral value of $A$ is a single negative eigenvalue, and zero belongs to its resolvent.

For clarity about the operator domains, the mixed block has only first-order derivatives. In the scalar tangential coordinate $a$,
$$
 B^*a=-2e'a'-\left(P_\perp e''+2e'/r\right)a+P_\perp We\,a .
$$
It maps $H^1$ boundedly to $L^2$ by (A1), so $B$ maps normal $L^2$ into tangential $H^{-1}$ by duality. The inverse of $A$ maps $H^{-1}$ to $H^1$. Indeed for large $c>0$ the form norm of $A+c$ is equivalent to $H^1$, and $(A+c)^{1/2}A^{-1}(A+c)^{1/2}=I+cA^{-1}$ is bounded on $L^2$. Thus $B^*A^{-1}B$ is a bounded symmetric perturbation of the self-adjoint operator $C$ defined by the restricted form. This also defines the Schur complement on the normal form domain.

For nonzero normal $u$ in that domain let $w=(-A^{-1}Bu,u)$. It is $\mathcal H$-form orthogonal to every tangent vector and $q_{\mathcal H}[w]=q_{S_\perp}[u]$. Let $p$ be the embedded negative eigenvector of $A$. In the two-dimensional span of $p,w$, a unit vector $z=a p+b w$ attains a Rayleigh quotient at least $d_*$ by min-max. Since $q_{\mathcal H}[p]<0$, we have $b\ne0$ and
$$
 d_*\|z\|^2\le q_{\mathcal H}[z]
   =|a|^2 q_{\mathcal H}[p]+|b|^2 q_{S_\perp}[u]
   \le |b|^2 q_{S_\perp}[u].
$$
The normal projection of $z$ is $b u$, so $\|z\|^2\ge |b|^2\|u\|^2$. This gives $q_{S_\perp}[u]\ge d_*\|u\|^2$. The argument uses orthogonality for the Hessian form, and allows the negative eigenvector of the **full** Hessian to have normal components. $\square$

### Corollary — One explicit step and a local starting condition

Take a symmetric finite-dimensional discretization in the corresponding weighted coordinates. Require an invertible tangential block of index one and the same full index and positive gap, or check $A$ invertible and $S_\perp\succ0$ directly. Start sufficiently close to the target in a regular normal-graph chart. Require a continuously differentiable local update that follows the nearby nontrivial tangential solution, with the residual and projection linearizations above. In particular the tangential solver must remain on that branch, with no switch to the false vacuum or a different bounce.

By the implicit function theorem the local profile response is $\delta x=-A^{-1}Bu$ to first order. One normal step therefore has derivative
$$
 T_1=I-\alpha S_\perp,\quad
 \rho(T_1)=\max_i |1-\alpha\lambda_i(S_\perp)|,\qquad
 \rho(T_1)<1\ \Longleftrightarrow\ 0<\alpha<\alpha_r=\frac{2}{\lambda_{\max}(S_\perp)}.
$$
For the linear map the minimizing step is $2/(\lambda_{\min}+\lambda_{\max})$ and its radius is $(\kappa-1)/(\kappa+1)$, for $\kappa=\lambda_{\max}/\lambda_{\min}$. The target is a fixed point. Under the strict inequality, continuity bounds the derivative norm by a constant below one in a small ball around it. The update then maps that ball into itself and converges there. At the upper endpoint the worst linear multiplier is $-1$, so this test does not decide nonlinear behavior there. Above it the linearized map has an unstable direction.

For the usual quasi-uniform second-order radial meshes, the largest eigenvalue scales as $h^{-2}$ when the lower-order correction is uniformly bounded. Thus $\alpha_r$ scales as $h^2$. The continuum $S_\perp$ is unbounded on $L^2$ and the discrete explicit-step interval shrinks under refinement.

### Theorem 2 — Multiple normal steps

On the same grid, hold the tangential solution fixed for $m$ normal steps. Iterating $u_{j+1}=(I-\alpha C)u_j-\alpha B^*\delta x$ gives, for invertible $C$,
$$
 T_m=(I-\alpha C)^m+[I-(I-\alpha C)^m]T_\infty,\qquad
 T_\infty=I-C^{-1}S_\perp .
$$
If $C\succ0$ and $0<\alpha<2/\lambda_{\max}(C)$, then $T_m\to T_\infty$. For $C,S_\perp\succ0$, similarity to $I-C^{-1/2}S_\perp C^{-1/2}$ gives real eigenvalues strictly below $+1$. The remaining condition for $\rho(T_\infty)<1$ is $2C-S_\perp\succ0$.

For example $\mathcal H=\left(\begin{smallmatrix}-1&1.5\\1.5&1\end{smallmatrix}\right)$ has eigenvalues $\pm\sqrt{13}/2$, $A=-1$, $C=1$ and $S_\perp=3.25$. Then $T_\infty=-2.25$ while $T_1$ contracts for $0<\alpha<2/3.25$. This is an algebraic counterexample to inferring stability of an inner-converged loop from these block signs. It leaves realization by a smooth index-one bounce open.

### Theorem 3 — Sobolev preconditioning

Use a smooth orthonormal frame for the normal bundle with bounded derivative, for example one transported along $e$. Write $M=-\Delta_r+\mu^2 I$, $\mu>0$, or use the limiting transverse mass matrix in that frame in place of $\mu^2 I$. In the $M$ energy norm the derivative of the preconditioned step $I-\alpha M^{-1}S_\perp$ is represented by $I-\alpha M^{-1/2}S_\perp M^{-1/2}$.

To see the mesh dependence, the form of $C$ is the radial gradient energy of the normal field plus a bounded potential. The bounded correction in Theorem 1 gives
$$
 \|u'\|^2-c_0\|u\|^2\le q_{S_\perp}[u]\le
 \|u'\|^2+c_0\|u\|^2 .
$$
Indeed, $\|u'\|^2\le (1+c_0/d_*)q_{S_\perp}[u]$ by Theorem 1. Together with $q_{S_\perp}[u]\ge d_*\|u\|^2$ this makes the reduced form equivalent to the $H^1$ norm squared and hence to the form of $M$. The frame change preserves this equivalence. Thus the symmetrically preconditioned spectrum is bounded above and away from zero. In a parallel normal frame with the matching asymptotic mass matrix, the normalized operator differs from the identity by a compact operator. The potential difference and frame corrections then decay at infinity. Local compactness of $H^1\hookrightarrow L^2$ on balls and truncation of the decaying coefficients give compactness of these terms in the form norm. For the mixed term, $B^*A^{-1}B$ is bounded on $L^2$ and $B^*$ has localized coefficients. Its output outside large balls is uniformly small on bounded inputs, and the left $M^{-1/2}$ supplies local compactness.

The condition-number bound passes directly to conforming restrictions of the two forms. For discretize-then-eliminate schemes it requires uniform analogues of the gap, the mixed-block bound and the discrete energy equivalence. It does not apply to an arbitrary change of grid or interpolation rule. The step interval uses the largest **preconditioned** eigenvalue in the corollary. On a radial grid applying the model inverse can use one tridiagonal solve per normal component. The small dense matrices in the tests allow direct spectral comparisons.

### Radial numerical checks

The potentials and starting profiles are in `potentials.py` and `path_deform_analysis.py`. The primary example `M1_curved` has
$$
 V(x,y)=\tfrac12(m_1^2 x^2+m_2^2 y^2)-\tfrac13(a_1x^3+a_2 y^3)
 -c_1x^2y-c_2xy^2+\tfrac14(\lambda_1x^4+\lambda_2 y^4)
 +\tfrac12\lambda_{12}x^2y^2 ,
$$
with $(m_1,m_2,a_1,a_2,c_1,c_2,\lambda_1,\lambda_2,\lambda_{12})=(1,1.5,1.8,0.8,1.2,0.2,0.5,0.5,0.2)$. Field components $x,y$ here are distinct from the arc-length variable below. Model parameters specify a slice at a chosen temperature.

We discretize $-\Delta_r$ by a cell-centered flux difference with zero inner flux and a zero exterior value for the perturbation. Multiplication by $\sqrt{w_j}$, $w_j=r_j^2 h$, makes the Hessian symmetric. The numerical bounce is refined by Newton iteration on this grid. We take unit tangents from the smooth boundary-value solution at the cell centers. The nonlinear tests in `run_nonlinear_path_deform` keep this frame fixed and solve the tangential projection of the nonlinear residual by Newton. They test the local block linearization. A moving path with spline reparameterization is tested separately.

On `M1_curved` with $N_r=120$, $R=14$, the lowest two radial eigenvalues are $-1.769361,0.844375$. For $A$ they are $-1.766247,0.864027$. The minimum of $C$ is $2.296216$, and $S_\perp$ has extreme eigenvalues $2.286881,359.4960$. Thus $\alpha_r=0.00556334$ and $\rho(T_\infty)=0.014991$. For the scaling test the discrete quadratic form is $-30.4726$ versus $-2K=-30.4969$. The mesh and frame introduce discretization error.

The following runs start with a seeded weighted normal perturbation of norm $10^{-4}$ (seed 123), with a target norm of $10^{-12}$. We report the median of the last ten available ratios at the iteration cap. It can measure a transient rate if several modes still contribute. For runs that grow outside the local region the stopping time is more informative than the final ratio.

| $\alpha/\alpha_r$ | Predicted $\rho(T_1)$ | Median late ratio | Outcome |
|---:|---:|---:|---|
| 0.25 | 0.99682 | 0.99615 | decreasing at cap of 400 |
| 0.50 | 0.99364 | 0.99281 | decreasing at cap |
| 0.85 | 0.98919 | 0.98828 | decreasing at cap |
| 0.98 | 0.98753 | 0.98666 | decreasing at cap |
| 1.03 | 1.06000 | — | growth past $10^3$ |
| 1.10 | 1.20000 | — | growth past $10^3$ |

For $\alpha=0.85\alpha_r$ and $m=1,3,10$, the predicted radii are $0.98919,0.96791,0.89699$. With ten inner steps the norm first passed the target at outer step 145. The median of the last eight ratios whose denominators exceed ten times the stopping tolerance is $0.89646$. Direct Newton solution of the inner normal equation at fixed tangential coordinate took four outer steps (late ratio $0.01463$). See `results_partA.json`, `M1_curved`.

### Spline step-size test

The radial condition above **does not set the step size on a uniform arc-length grid**. Here `run_arclength_cosmo_test` uses a scale inspired by [Athron et al., Eq. (3.68)](https://arxiv.org/pdf/2305.02357#page=44). It redistributes points by cumulative chord length, fits a natural cubic spline, runs a damped tangential quasi-Newton iteration with clipping, and takes one explicit normal step. Only the far endpoint $\phi_b(14)$ is held fixed during the normal update. The starting path is displaced by $0.15\sin(\pi x/L)$ along the sampled normal. The scale is held fixed at $\alpha=f\,d_\phi/g_{\max}$ using the endpoint distance and maximum gradient on the unperturbed sampled path. The radial profile uses $N_r=120$, $R=14$. This is an illustrative algorithm, without the adaptive step or smoothing choices of a production package.

**Origin of the arc-length estimate.** For a scalar displacement $y$ on uniform knots with fixed end variations, the natural spline second derivatives $M_j$ satisfy
$$
 M_{j-1}+4M_j+M_{j+1}=\frac{6}{\Delta x^2}(y_{j-1}-2y_j+y_{j+1}),\qquad M_0=M_{N_x-1}=0 .
$$
Thus the eigenvalues of $-D_{xx}$ on interior sine modes with $\theta=k\pi/(N_x-1)$ are $6(1-\cos\theta)/[(2+\cos\theta)\Delta x^2]$, bounded by $12/\Delta x^2$. For the frozen curvature term $+\dot x^2D_{xx}$ the nonzero decay rates are eigenvalues of $\mathrm{diag}(|\dot x|)(-D_{xx})\mathrm{diag}(|\dot x|)$. The explicit step has multiplier $1-\alpha\lambda$ on a mode of decay rate $\lambda$. A conservative scale for this principal term is therefore
$$
 \widehat\alpha_x=\frac{(\Delta x)^2}{6\,\max_r|\dot x|^2},\qquad \Delta x=\frac{L}{N_x-1}.
$$
Potential forces, the moving normal, the free escape endpoint, the tangential solve and redistribution all affect the full iteration. The estimate is a diagnostic for short-wavelength stiffness. It gives no sharp threshold for that full map.

**Reference grid.** We solve the unperturbed boundary-value problem (BVP) out to $R=22$. The 400 samples on $[0,14]$ used to initialize the spline give $L=1.89292657$ (trapezoidal integral of $|\phi_b'|$), $\max|\dot x|=0.97109951$ and $d_\phi/g_{\max}=0.40399034$. For $N_x=70$, $\Delta x=0.02743372$ and $\widehat\alpha_x=1.3301194\times10^{-4}$. The original $f=0.004$ means $\alpha=0.001615961$, below $\alpha_r$ but **$12.149\,\widehat\alpha_x$**. The weighted error initially falls from $0.277976$ to $0.271432$ after three updates, even as the maximum knot value of $\|\phi_{xx}\|$ grows from $3.615$ to $23.767$. After four updates the latter reaches $106.276$, the clipped profile is at the far endpoint on all radial cells (fifth profile evaluation) and the error jumps to $1.634905$. This is consistent with **ordinary explicit step-size instability on the spline grid**. It supplies no evidence for a separate breakdown below that grid's stability scale.

**Controls with the same initialization on each grid.** We set $f=0.75\,\widehat\alpha_x/(d_\phi/g_{\max})$ and keep it fixed. Let $E_k^2=\sum_j w_j\|\phi_{\rm spline}(x_j^{(k)})-\phi_b(r_j)\|^2$, evaluated **after** the profile solve following $k$ normal updates. Thus $E_0$ precedes the first normal step.

| $N_x$ | $\widehat\alpha_x$ | $f$ | $\alpha$ | $E_0$ | $E_{80}$ | $E_{400}$ | $E_{800}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 70 | 0.000133012 | 0.000246934 | 0.0000997590 | 0.277976 | 0.269292 | 0.239891 | 0.210233 |
| 25 | 0.001099427 | 0.002041064 | 0.0008245701 | 0.277492 | 0.219123 | 0.098037 | 0.037515 |

On **both grids** $E_{k+1}<E_k$ on all 800 updates. At the same fourth update on 70 points, $\max\|\phi_{xx}\|$ was $3.610$ with the reduced step. Recomputing $6\alpha\max|\dot x|^2/(\Delta x)^2$ using each current chord length and the maximum finite-difference speed on the radial grid gave maxima $0.83824$ and $0.83823$, respectively. As a further check, `spline_check.py` constructs the actual interior natural-spline matrix from interpolated unit vectors and weights it with the initial knot speeds. The largest-rate mode on 70 points has frozen multipliers $-25.306$ at the old step and $-0.624$ at the reduced step. The corresponding 25-point values are $-2.002$ and $-0.532$. The standard-library check in `verify_tables.py` independently recomputes the highest rate from the saved knot speeds by a tridiagonal eigenvalue test. Both calculations concern the frozen curvature term only.

![Weighted profile error against normal updates for the original and reduced spline steps](spline_steps.svg)

*The two panels have different axis ranges.* The original step also exceeds the 25-point estimate by a factor of $1.470$, with endpoint collapse after 17 updates. For the controls the finer grid takes a smaller step. At nearly equal accumulated step $k\alpha\simeq0.08$, $E_{800}=0.210233$ on 70 points and $E_{97}=0.209323$ on 25 points.

The clipped inner iteration reached its 20-step cap without passing its $10^{-11}$ residual test in these runs. Neither reduced-step run attained a 95% reduction in $E$ by step 800. We infer finite-run error reduction, leaving asymptotic spline convergence open. The reference values, full error and step-ratio histories, decrease counts and inner stopping diagnostics are in `results_spline.json`. The original large-step sweep is retained under `M1_curved.cosmo_eq368` in `results_partA.json`.

### Refinement, branch selection and other failure modes

**Stiffness.** For `M3_stiff`, $m_2=6$, $R=14$, the fixed explicit step $0.005$ eventually exceeds the radial bound. The two preconditioned steps use the minimizing spectral step on each grid. The target is the same $10^{-12}$ weighted normal norm.

| $N_r$ | $h$ | $\alpha_r$ | $\alpha_r/h^2$ | Explicit reaches target | $\kappa$ at $\mu=1.5$ | Steps | $\kappa$ at $\mu=6$ | Steps |
|---:|---:|---:|---:|:---:|---:|---:|---:|---:|
| 40 | 0.35000 | 0.025775 | 0.2104 | yes | 8.439 | 71 | 1.0437 | 5 |
| 80 | 0.17500 | 0.010189 | 0.3327 | yes | 12.799 | 111 | 1.0440 | 5 |
| 160 | 0.08750 | 0.002984 | 0.3897 | no | 14.833 | 132 | 1.0441 | 5 |
| 240 | 0.05833 | 0.001370 | 0.4026 | no | 15.290 | 137 | 1.0441 | 5 |
| 320 | 0.04375 | 0.0007795 | 0.4072 | no | 15.457 | 139 | 1.0441 | 5 |

**Softening.** In the discrete circular-arc test (`bifurcation_arc_sweep`) the reduced potential is $s^2/2-0.8s^3+0.125s^4$, the arc radius is $1.3$ and the transverse potential curvature is $6-\mu^2\exp[-((s-0.8)/0.6)^2]$. At $\mu=0,1.5,2.3,2.5$ the second radial eigenvalue falls through $0.518,0.431,0.194,0.059$ and $\rho(T_\infty)$ rises through $0.393,0.473,0.720,0.902$. Between $\mu=2.5$ and $2.6$ the full index changes from one to two with the tangent index still one. The smallest reduced eigenvalue goes from $0.260$ to $-0.123$. For invertible $A$, block elimination is a congruence, so $n_-(S_\perp)=n_-(\mathcal H)-n_-(A)$ on this grid. Each negative reduced eigenvalue gives a growing direction of $T_1$ for every positive step. Simply reducing $\alpha$ cannot stabilize that direction.

**Invariant subspace.** The `Z2ThreeFieldTrap` potential is even in $z$. Initializing exactly in $z=0$ and preserving parity confines the iteration to that plane. At $g_z=2$ the planar solution has $S_3=12.910552$ and two negative radial eigenvalues ($-1.3160,-0.7262$ on $N_r=100$, $R=14$). A symmetry-breaking seed finds a lower-action solution with $z(0)=1.0617$, $S_3=12.241973$ and just one negative radial eigenvalue on this grid. This is a local saddle comparison. For example, the quartic on $x=z,\ y=0$ is $(\lambda_1+\lambda_3-2g_z)x^4/4=-3x^4/4$ at these couplings. The example tests trapping without identifying a stable global phase. In `results_extra.json`, seeding specifically along the unstable normal eigenvector of the planar solution gives a growth ratio $1.001446582702$ versus $1-\alpha\lambda_{\min}(S_\perp)=1.001446582730$ at $\alpha=0.001992075$. A random seed can initially decay as its stable components relax. A useful diagnostic is to check the full radial index, perturb a trapped path out of the invariant subspace and compare actions of the resulting saddles.

**Loss of the chart.** An interior zero of $|\phi_b'|$ invalidates (A1). The variation $\delta e=P_\perp u'/|\phi_b'|$ can be singular there. A direct radial boundary-value solver avoids dividing by the path speed. This is a coordinate warning, without an assertion that the target decay saddle has a turning point.

Finally, on `M4_three_field` at $N_r=100$, $R=14$, the two lowest radial eigenvalues are $-1.4287,0.8209$. The minimum of $A$ is $-1.4258$, the minimum of $S_\perp$ is $1.8720$, and $\rho(T_\infty)=0.01249$. The tests in this section use `results_partA.json` unless specified otherwise.

## Part B — Coupled scalar determinant in three dimensions

### Matrix GY system and normalization

We use the coupled radial construction in [Ekstedt, Appendix B.1](https://arxiv.org/pdf/2104.11804#page=36). Work in the mass basis of $W_f=U_f\,\mathrm{diag}(m_a^2)U_f^T$, $m_a>0$. In this part $W,W_f$ in matrix products denote their forms in that basis and $\Delta W=W-W_f$. For each magnetic quantum number, multiplication of a radial fluctuation by $r$ gives
$$
 \widetilde{\mathcal O}_\ell=-\partial_r^2+\frac{\ell(\ell+1)}{r^2}I+W(r),\qquad
 \widetilde{\mathcal O}_{\ell,f}=-\partial_r^2+\frac{\ell(\ell+1)}{r^2}I+W_f.
$$
There are $2\ell+1$ copies. We assume just one negative mode and only the three translational zero modes in the full fluctuation spectrum. A prime removes the latter. We keep the absolute value of the negative eigenvalue in the determinant.

Let $F_\ell=\mathrm{diag}(f_a)$, $f_a=m_a r\,i_\ell(m_a r)=\sqrt{\pi m_a r/2}\,I_{\ell+1/2}(m_a r)$. Normalize the regular matrix $\widehat Y_\ell$ solving $\widetilde{\mathcal O}_\ell\widehat Y_\ell=0$ to the same leading behavior as $F_\ell$ at zero. On a ball with outer Dirichlet data the GY ratio is $R_\ell(R)=\det T_\ell(R)$ for $T_\ell=\widehat Y_\ell F_\ell^{-1}$. Direct differentiation gives
$$
 T_\ell'=V_\ell,\qquad V_\ell'=\Delta W\,T_\ell+[W_f,T_\ell]-2V_\ell D,\qquad
 T_\ell(0)=I,\quad V_\ell(0)=0 ,
$$
where $D=F_\ell' F_\ell^{-1}$. With $\nu=\ell+1/2$,
$$
 D_a=(\ell+1)/r + m_a I_{\nu+1}(m_a r)/I_\nu(m_a r).
$$
`coupled_det.py` uses a small-argument series, a truncated continued fraction for the ratio, or exponentially scaled Bessel functions. The commutator is essential for coupled fields with unequal false-vacuum masses. The scaling helps manage the diagonal growth but off-diagonal entries can still be ill-conditioned.

We solve the bounce by singular collocation (`solve_bvp`), imposing the leading decaying Robin condition on the displacement from $\phi_f$ in each mass channel at $R$. The determinant equations use this profile up to $R$, an approximation to the infinite-domain result. The default driver integrates the regular waves $\ell\ge2$ in bands with common adaptive DOP853 steps, sharing profile evaluations. The Bessel ratios in a band are obtained by downward recurrence from its highest order. Angular momenta stay uncoupled. The $\ell=0,1$ calculations and the individual-wave comparisons use separate integrations. A sampled sign-change count of $\det T_0(r)$ checks for simple conjugate points. It can miss an even multiplicity or unresolved crossings, so we also use block finite-difference inertia on the primary example.

### Removing translations and comparison with Ekstedt

[Ekstedt, Sec. 5.2, Eq. (5.23)](https://arxiv.org/pdf/2104.11804#page=18) and [Appendix D, Eqs. (D.5)–(D.9)](https://arxiv.org/pdf/2104.11804#page=42) already introduce a spectral shift and remove the translational mode for coupled scalars. The calculation below rotates the regular solution basis and integrates the derivative of just the column that becomes the zero mode. It avoids choosing a particular component for division.

For $\ell=1$ the regular translational solution, in the radial $dr$ norm, is
$$
 u_0=rU_f^T\phi_b'=\widehat Y_1 c,\qquad
 c=\mathrm{diag}(m_a^{-2})U_f^T\nabla V(\phi_b(0)).
$$
This follows by differentiating the bounce equation and matching the $r^2/3$ coefficient at zero. Its norm satisfies $\|u_0\|^2=\int u_0^T u_0\,dr=3S_3/(4\pi)$. Each translation has norm squared $S_3$ before thermal rescaling, since the angular integral in a single direction gives $4\pi/3$.

Use the relative determinant with a common shift $\epsilon$ of the bounce and free operators, with the same regular origin normalization on both sides. Its coefficient of $\epsilon$ at a simple radial zero is $R_1'$. Equivalently one differentiates at zero on a large ball and takes the large-$R$ limit. The derivative of the free normalization multiplies a vanishing unshifted determinant in this limit. Taking $R\to\infty$ with a **fixed nonzero** shift on only the numerator would introduce an extensive free contribution.

Complete $c/\|c\|$ to the first column of $Q\in O(N)$. Define $A_1=F_1^{-1}\widehat Y_1$ with entries $(A_1)_{ab}=(T_1)_{ab} f_b/f_a$ (here $T_1$ denotes the $\ell=1$ GY matrix). The first column of $A_1 Q$ tends to zero. Differentiating the regular equation gives
$$
 \widetilde{\mathcal O}_1 z_1=-u_0/\|c\|,\qquad z_1=O(r^4)\quad(r\to0).
$$
Let $\gamma=\lim_{R\to\infty}F_1(R)^{-1}z_1(R)$ and $M_\perp$ be the last $N-1$ columns of $A_1(\infty)Q$. Only the derivative of the vanishing column contributes by multilinearity. Hence
$$
 \boxed{R_1'=\det(Q)\det[\,\gamma,M_\perp\,].}
$$
The routine `matrix_gy_l1_zeromode_exact` integrates $z_{1,a}/f_a$ and evaluates this expression at finite $R$. It uses no intermediate matching radius. Separate limits of the scaled columns are assumed. For example, exponential localization $\Delta W=O(e^{-m_{\min}r}/r)$ and $m_{\max}<2m_{\min}$ suppress the products $\Delta W_{ab} f_b/f_a$ at infinity. The coupled tests have $m_{\max}/m_{\min}\le1.7$. For larger splittings such products may grow, and individual limits or floating-point cancellations require separate treatment.

**Connection to the cofactor.** Write $A=A_1(\infty)$ in the remainder of this subsection and introduce
$$
 w_a=-\int_0^\infty f_a(r)\,(\Delta W u_0)_a\,dr
      =\lim_{R\to\infty}(f_a'u_{0,a}-f_a u_{0,a}')(R).
$$
The equality follows by differentiating the boundary expression. The homogeneous and inhomogeneous Wronskians give $Ac=0$, $w^T A=0$ and $w^T\gamma=\|u_0\|^2/\|c\|$. For example $(u_0^T z_1'-u_0'^Tz_1)'=u_0^T u_0/\|c\|$. The column formula therefore also gives
$$
 R_{1,w}'=\frac{\|u_0\|^2}{\|c\|\,\|w\|^2}\det(Q)\det[\,w,M_\perp\,].
$$
For a simple zero, $\operatorname{adj}(A)=\eta c w^T$. The determinant derivative is $\eta\|u_0\|^2$, so for $c_1 w_1\ne0$ the same answer is
$$
 R_{1,\mathrm{cof}}'=\frac{\|u_0\|^2}{c_1 w_1}\,\det A_{\widehat 1,\widehat 1}.
$$
The hats delete row and column one. This is Ekstedt's Eq. (D.9) in our free-normalized basis. In the basis normalized to $r$ at zero the first free solution is $3f_1/(m_1^2r)$. For a nonzero first-channel decaying tail, $w_1\sim-2f_1(R)R\,\phi_{b,1}''(R)$ in mass coordinates, $c_1=3\phi_{b,1}''(0)/m_1^2$, and the full angular norm in (D.9) is $4\pi\|u_0\|^2$. These factors convert its boundary denominator and minor to the expression above.

`zero_mode_check.py` uses the lightest-channel integral for $w_1$ and the principal minor of $T_1$, equal to the corresponding minor of $A_1$ by diagonal similarity. It uses one bounce computed out to 22 for each model and varies the endpoint for the determinant calculation and quadrature. The comparison tests normalization and zero-mode extraction. It shares the homogeneous GY solutions and does not estimate the error of the entire determinant.

| Model | $R$ | $R_{1,\mathrm{cof}}'$ | $R_1'$ from $z_1$ | Relative difference |
|---|---:|---:|---:|---:|
| `M1_curved` | 14 | 0.074097331246 | 0.074097403505 | $9.75\times10^{-7}$ |
| | 18 | 0.074097261726 | 0.074097262741 | $1.37\times10^{-8}$ |
| | 22 | 0.074097260722 | 0.074097260737 | $2.03\times10^{-10}$ |
| `M4_three_field` | 14 | 0.081980174108 | 0.081980289703 | $1.41\times10^{-6}$ |
| | 18 | 0.081980059189 | 0.081980060808 | $1.98\times10^{-8}$ |
| | 22 | 0.081980057528 | 0.081980057552 | $2.89\times10^{-10}$ |

The full-vector integral uses the more slowly converging heavy-channel tails too. At $R=22$ it yields $0.074097130880$ and $0.081980048441$ respectively. The three-radius data, including the factors of the cofactor expression, are in `results_zero_mode.json`.

### Renormalized partial-wave sum

The leading subtraction follows [Ekstedt, Appendix B, Eqs. (B.1)–(B.2) and (B.13)](https://arxiv.org/pdf/2104.11804#page=36). For the smooth localized benchmark profiles we also subtract the next trace term. In the mass basis let
$$
 I_1=\int_0^\infty r\,\mathrm{tr}(W-W_f)\,dr,\qquad
 I_2=\int_0^\infty r^3\,\mathrm{tr}(W^2-W_f^2)\,dr.
$$
The second integrand involves a difference of squares, including the cross term with $W_f$.

To see the coefficients, set $t=\ln r$, $\widehat Y_\ell=r^{1/2}X(t)$ and $U=r^2 W$. The logarithmic derivative $P=X'X^{-1}$ obeys $P'+P^2=\nu^2 I+U$, with primes now in $t$. The formal large-$\nu$ solution on the growing branch is
$$
 P=\nu I+\frac{U}{2\nu}-\frac{U'}{4\nu^2}
   +\frac{U''-U^2}{8\nu^3}
   +\frac{(-U''+2U^2)'}{16\nu^4}+\cdots .
$$
Subtract the free expression and integrate the trace in $t$ to get the log determinant. Total derivatives cancel at the endpoints for smooth exponentially localized differences. Through this order one needs no simultaneous diagonalization. The WKB expansion gives $\ln R_\ell\sim I_1/(2\nu)-I_2/(8\nu^3)+O(\nu^{-5})$. We test its use for extrapolation numerically below.

We use dimensional regularization in $3-2\epsilon$ dimensions with $\overline{\mathrm{MS}}$ subtraction and no added finite counterterm. The pure three-dimensional scalar determinant has no one-loop logarithmic divergence here. The regulated sum of the leading, degeneracy-weighted constant is zero, equivalently $\zeta(0,1/2)=0$. Separating $\ell=0,1$ thus leaves $-2I_1$. The next subtraction is summable, with $\zeta(2,5/2)=\pi^2/2-40/9$. In this convention the finite-cutoff approximation in benchmark mass units is
$$
 \begin{aligned}
 L_K={}&\ln|R_0|+3\ln|R_1'|-2I_1-\frac{I_2}{4}\zeta(2,5/2)
             +\sum_{\ell=2}^{K} b_\ell,\\
 b_\ell={}&(2\ell+1)\left(\ln R_\ell-\frac{I_1}{2\nu}+\frac{I_2}{8\nu^3}\right).
 \end{aligned}
$$
The desired log ratio is $L_\infty$ and $\mathcal D=\exp(-L_\infty/2)$. A primed radial ratio $R_1'$ has dimension mass$^{-2}$. The logarithm uses its numerical value in the chosen units ($m_1=1$ in the coupled benchmarks), and $\mathcal D$ has dimension mass$^3$. The three copies of $R_1'$ account for removal of the translation triplet. The collective-coordinate factor $(S_3/(2\pi T))^{3/2}$ is applied separately. A dynamical growth factor is outside $\mathcal D$. For clarity, the legacy field `A_over_T4_at_T1` in the two-field output multiplies $\mathcal D_{100}$ by the collective factor at $T=1$ and an assumed frequency $\sqrt{|\lambda_-^{\rm FD}|}/(2\pi)$. Only `D_factor` represents the scalar determinant factor.

### Independent checks and benchmark data

**Low partial waves.** The checks below share the collocation bounce. They separate the numerical representation of its fluctuation operator from errors in the background itself.

* In the Fredholm method the kernel is $G_{\ell,f}\Delta W$, with free radial Green function
  $g_{\ell,a}(r,r')=\sqrt{rr'}\,I_\nu(m_a r_<)K_\nu(m_a r_>)$.
  Composite Gauss–Legendre quadrature gives a matrix for $I+G_{\ell,f}\Delta W$. For $\ell=1$ the right null vector is $u_0$ and a left null vector is $\Delta W u_0$. The shift derivative in the null direction is $\|u_0\|^2/(-\langle u_0,\Delta W u_0\rangle)$ since $G_{1,f}\Delta W u_0=-u_0$. We multiply this by the product of the other eigenvalues, omitting the one closest to zero.
* A second method discretizes $\widetilde{\mathcal O}_\ell$ on $r_j=jR/(N_r+1)$, $1\le j\le N_r$, with zero endpoint values. A block $LDL^T$ recursion gives the determinant ratio and inertia from the successive Schur pivots. For $\ell=1$ we divide the raw finite-dimensional determinant ratio by its isolated eigenvalue nearest zero **before** extrapolating. This removes the discretized translation without using either column or cofactor data.
* An additional integration check uses `mpmath` with 50 decimal digits and fixed-step RK4 for the GY system. This checks the ODE integration with different arithmetic and step control. The input profile and potential evaluation are still in double precision.

For `M1_curved` the bounce has $S_3=10.16692491$, $\phi_b(0)=(1.73082034,0.75405472)$ and $\|u_0\|^2=2.42717453$, in agreement with $3S_3/(4\pi)$. The largest sampled commutator norm is $7.639$ (Frobenius norm over pairs of 40 radii in $[0,8]$). The moments are $I_1=-11.02941465$, $I_2=-57.64719052$. The raw $\ell=1$ determinant at $R=22$ is about $5.6\times10^{-12}$, and there is one sampled $\ell=0$ sign change. The finite-difference spectra at $R=16$, $N_r=400$ start at $(-1.76930,0.84436,1.07295)$ for $\ell=0$ and $(-0.000357,1.07342,1.21629)$ for $\ell=1$. The small discrete shift is not used as a physical unstable mode.

The following table gives the ratios and the relative differences between each check and the corresponding adaptive GY integration. The reference for the Fredholm and finite-difference comparisons uses $R=22$ and their discretizations use $R=16$. The two GY integrations compared with one another use $R=20$. Differences include the indicated truncations. More digits and the unextrapolated sequences are in `results_partB.json` and `results_extra.json`.

| $\ell$ | GY at $R=22$ | Higher-precision RK4 | Fredholm extrapolation | Finite-difference extrapolation |
|---:|---:|---:|---:|---:|
| 0 | $-0.095500105$ | $-0.095499853$ ($2.6\times10^{-6}$) | $-0.095503164$ ($3.2\times10^{-5}$) | $-0.095500117$ ($1.2\times10^{-7}$) |
| 1 (primed) | $0.074097261$ | — | $0.074097118$ ($1.9\times10^{-6}$) | $0.074104268$ ($9.5\times10^{-5}$) |
| 2 | $0.116022048$ | $0.116022064$ ($1.3\times10^{-7}$) | $0.116020614$ ($1.2\times10^{-5}$) | $0.116045525$ ($2.0\times10^{-4}$) |
| 5 | $0.376413027$ | $0.376413292$ ($7.0\times10^{-7}$) | $0.376409589$ ($9.1\times10^{-6}$) | $0.376592889$ ($4.8\times10^{-4}$) |

The following finite-difference check isolates the translation in **both** coupled models used for the cofactor comparison. The lowest eigenvalue moves toward zero from below as the grid is refined. The next eigenvalue exceeds $1.07$ at all six sizes. The grid radius is 16 in every row.

| Model | $N_r$ | Lowest eigenvalue | Raw ratio | Raw ratio / lowest eigenvalue |
|---|---:|---:|---:|---:|
| `M1_curved` | 200 | $-1.420389\times10^{-3}$ | $-1.058061\times10^{-4}$ | 0.074490943 |
|  | 400 | $-3.566651\times10^{-4}$ | $-2.647050\times10^{-5}$ | 0.074216674 |
|  | 800 | $-8.937615\times10^{-5}$ | $-6.625672\times10^{-6}$ | 0.074132440 |
| `M4_three_field` | 200 | $-1.034712\times10^{-3}$ | $-8.512916\times10^{-5}$ | 0.082273252 |
|  | 400 | $-2.598539\times10^{-4}$ | $-2.132540\times10^{-5}$ | 0.082066895 |
|  | 800 | $-6.511849\times10^{-5}$ | $-5.340056\times10^{-6}$ | 0.082005226 |

The quadrature sizes were $192,336,576$ and the finite-difference sizes $200,400,800$. The displayed Richardson estimates use the last two sizes, modeling errors as proportional to $M^{-2}$ for $M$ quadrature nodes and $h^2$ for $h=16/(N_r+1)$. With $q=(h_{400}/h_{800})^2=(801/401)^2$ the finite-difference estimate is $(qR_{800}-R_{400})/(q-1)$, where the subscripts denote grid sizes. For `M4_three_field` this gives $0.081984601$ compared with $0.081980058$ from the column calculation, a relative difference of $5.54\times10^{-5}$. The key `fd_checks` in `results_zero_mode.json` holds both sequences. The `M1_curved` finite-difference sequence here is the same one used in the low partial-wave table.

These extrapolations are diagnostics, especially for Fredholm where both panel count and quadrature order vary. With 200 RK4 steps the $\ell=5$ error was about $0.95\%$. The table uses the finer 400, 600 and 1000 steps for $\ell=0,2,5$, respectively.

For the separate **finite-ball** shift diagnostic the code divides the shifted numerator by the unshifted free determinant and by $\epsilon$, at fixed $R=22$. For $\epsilon=10^{-4},10^{-5},10^{-6},10^{-7}$ this gives $0.0742215,0.0741097,0.0740990,0.0741001$. Very small shifts amplify any residual nonzero determinant and roundoff. The cofactor comparison above avoids this division.

### Cutoff, radius and tolerance checks for M1

Define WKB1 by subtracting only the leading term and WKB2 by the two subtractions in $L_K$. At $R=22$, with relative and absolute integration tolerances $10^{-11},10^{-13}$, the results are

| $K$ | WKB1 log ratio | WKB2 log ratio | $\exp(-L_K/2)$ | Last $b_K$ |
|---:|---:|---:|---:|---:|
| 10 | 13.995253 | 15.304517 | $4.749703\times10^{-4}$ | $-2.15\times10^{-2}$ |
| 20 | 14.557345 | 15.243492 | $4.896861\times10^{-4}$ | $-1.77\times10^{-3}$ |
| 30 | 14.770717 | 15.235573 | $4.916287\times10^{-4}$ | $-3.77\times10^{-4}$ |
| 40 | 14.881991 | 15.233481 | $4.921433\times10^{-4}$ | $-1.23\times10^{-4}$ |
| 60 | 14.996102 | 15.232356 | $4.924204\times10^{-4}$ | $-2.51\times10^{-5}$ |
| 80 | 15.054151 | 15.232072 | $4.924902\times10^{-4}$ | $-8.05\times10^{-6}$ |
| 100 | 15.089279 | 15.231969 | $4.925155\times10^{-4}$ | $-3.32\times10^{-6}$ |
| 120 | 15.112818 | 15.231923 | $4.925268\times10^{-4}$ | $-1.61\times10^{-6}$ |
| 140 | 15.129689 | 15.231900 | $4.925326\times10^{-4}$ | $-8.71\times10^{-7}$ |

As a check of the trace coefficient, $-8\nu^3(\ln R_\ell-I_1/(2\nu))$ at $\ell=10,20,40,60,80,100$ gives $-48.16,-54.67,-56.84,-57.28,-57.44,-57.51$, approaching $I_2=-57.6472$. This is a coupled example where $W$ at different radii does not commute.

**Angular tail.** From $K=100$ to $140$ the log changes by $0.04041$ with WKB1 and $6.94\times10^{-5}$ with WKB2. For WKB2 the expected $\nu^{-4}$ behavior of $b_\ell$ suggests an omitted sum of order $K^{-3}$. Fit $b_\ell\simeq C_K/(\ell+1/2)^4$ by $C_K=(K+1/2)^4 b_K$. The integral estimate in `extra_checks.py` is $\delta_K=(K+1/2)b_K/3$. We also sum this same model on the discrete angular grid, giving $\widetilde\delta_K=C_K\zeta(4,K+3/2)$.

| $K$ | Integral estimate $\delta_K$ | $L_K+\delta_K$ | Discrete model $L_K+\widetilde\delta_K$ |
|---:|---:|---:|---:|
| 100 | $-1.1125\times10^{-4}$ | 15.231857858 | 15.231859507 |
| 120 | $-6.4604\times10^{-5}$ | 15.231858622 | 15.231859422 |
| 140 | $-4.0772\times10^{-5}$ | 15.231858967 | 15.231859400 |

We can test this model on a known interval. With $C_{100}$ fixed before using any higher waves, the predicted contribution of $\ell=101,\ldots,140$ is $-6.93171\times10^{-5}$. Direct summation gives $-6.93687\times10^{-5}$ (`verify_tables.py`).

The integral-corrected values at 100 and 140 differ by $1.11\times10^{-6}$. At 140 the two summation rules differ by $4.33\times10^{-7}$ in the log. Both give about $15.231859$, or $\mathcal D\simeq4.92543\times10^{-4}$. They assume the same leading power and share the computed partial waves, so this agreement does not certify a total error bound.

**Radial cutoff.** Re-solving the bounce each time at $K=60$ gives

| $R$ | 12 | 16 | 20 | 24 | 28 |
|---|---:|---:|---:|---:|---:|
| $L_{60}$ | 15.2322047 | 15.2323439 | 15.2323553 | 15.2323557 | 15.2323557 |

The last change is about $1.2\times10^{-8}$. This tests the combined bounce and determinant endpoint sensitivity at a common angular cutoff.

**ODE tolerance.** Keeping the same bounce at $R=22$ gives

| Relative, absolute tolerances | $10^{-6},10^{-8}$ | $10^{-8},10^{-10}$ | $10^{-10},10^{-12}$ | $10^{-12},10^{-14}$ |
|---|---:|---:|---:|---:|
| $L_{60}$ | 15.23203543 | 15.23235679 | 15.23235564 | 15.23235563 |

The final change in $L_{60}$ is $9.2\times10^{-9}$. For the primed wave, the implementation caps the requested tolerances at $10^{-11},10^{-13}$. As a check on sharing the adaptive steps, `extra_checks.py` reintegrates $\ell=2,5,40,100,140$ separately. The largest relative difference in $R_\ell$ is $6.87\times10^{-11}$ for `M1_curved`. For `M4_three_field`, comparing $\ell=2,80$ in `run_all.py` gives a maximum of $2.07\times10^{-12}$. These are tests of the numerical integration at selected waves.

**Effect of mixing.** At $K=100$, replacing $W(r)$ by its sorted eigenvalues and dropping basis derivatives gives $R_0=-0.096445$ and a subtracted $\ell\ge2$ contribution of $3.285974$ versus $3.328898$ for the coupled calculation. Its two raw $\ell=1$ scalar ratios are $-6.44\times10^{-4}$ and $1.289$. They fail to reproduce the translation zero. Each number is a channel determinant ratio.

### Further benchmarks and checks

The same coupled computation at $R=22$, $K=80$ with masses $(1,1.2)$ for `M2_strong_bend` and $(1,1.35,1.7)$ for `M4_three_field` gives the following **finite-cutoff** results. The commutator uses the same 40-point sample as for `M1_curved`.

| Model | $N$ | $S_3$ | Max sampled commutator | $R_0$ | $R_1'$ | $L_{80}$ | $\exp(-L_{80}/2)$ | $(S_3/2\pi)^{3/2}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `M2_strong_bend` | 2 | 8.442794 | 2.221 | $-0.021698$ | 0.033559 | 30.908183 | $1.94255\times10^{-7}$ | 1.55761 |
| `M4_three_field` | 3 | 12.499653 | 5.546 | $-0.088105$ | 0.081980 | 18.783931 | $8.33914\times10^{-5}$ | 2.80593 |

The last weighted terms are $-1.75\times10^{-5}$ and $-1.74\times10^{-5}$, suggesting remaining logarithmic tails of order $-4.7\times10^{-4}$ in each case. At $R=16$ the unextrapolated Fredholm $R_0$ values are $-0.021688$ (336 nodes) and $-0.087839$ (240 nodes). At $R=22$ the $\epsilon=10^{-6}$ checks of the primed wave give $0.033560$ and $0.081982$. These comparisons are less extensive than for the primary benchmark.

**Weak perturbation and finite part.** For a single scalar with $\Delta W=a\exp[-(r/b)^2]$, $a=10^{-3}, b=2$, there is no zero mode. For the half-log, the first two terms of the expansion in $a$ are the dimensionally regularized tadpole $-m a b^3\sqrt{\pi}/8$ and the bubble
$$
 -\tfrac14\int\frac{d^3k}{(2\pi)^3}
 |\Delta W(k)|^2\frac{\arctan(k/(2m))}{4\pi k},\qquad
 \Delta W(k)=a(\sqrt\pi b)^3 e^{-k^2 b^2/4}.
$$
For $m=1,K=80$ the GY half-log is $-0.0017726084$ versus $-0.0017726022$ through second order (relative difference $3.53\times10^{-6}$). For $m=2.5,K=100$ the values are $-0.0044313438$ and $-0.0044311967$. The differences include the finite cutoff and neglected higher powers of $a$. Omitting $-2I_1$ in the log would raise the half-log by $I_1=ab^2/2=0.002$.

**Factorization and rotation.** At $K=60$, `M6_single` gives $21.54156337$ for the log ratio. In `M5_decoupled` a second field has mass squared $1.4^2+0.6\,\phi_b^2$. Adding its single-channel log gives $18.04890725$, an absolute difference of $3.58\times10^{-10}$ from the matrix calculation. Rotating the two fields by $0.73$ rad (`M5_rotated`) changes the log by $2.08\times10^{-10}$. This checks basis handling in a problem diagonalizable by a constant rotation.

**Single-field thin wall.** For $V(s)=(s^2-1)^2/8-\Delta(s+1)$ up to a constant, the leading target for $\Delta^2 L_\infty/2$ is $(20+9\ln 3)/54=0.55347242$ from [Ivanov, Matteini, Nemevšek and Ubaldi, arXiv:2202.04498, Eq. (2.2)](https://arxiv.org/pdf/2202.04498#page=6), with the field reflected. The numerical trend tests this limit. It does not establish accuracy for coupled thin walls.

| $\Delta$ | $S_3$ | $K$ | $\Delta^2 L_K/2$ | Difference from leading term |
|---:|---:|---:|---:|---:|
| 0.10 | 96.9255 | 80 | 0.531058 | $-4.05\%$ |
| 0.08 | 167.0906 | 100 | 0.540245 | $-2.39\%$ |
| 0.06 | 318.1620 | 133 | 0.546811 | $-1.20\%$ |

## Limits and open questions

* The local step test assumes regular coordinates, an accurate solve on the intended branch and a symmetric discretization with the stated spectrum. Basin selection from arbitrary paths, convergence of an actual moving-spline algorithm and a smooth bounce realizing the inner-loop counterexample remain open.
* The determinant results are numerical tests on smooth localized profiles. Mass hierarchies can degrade the scaled-column representation. Coupled thin walls, extreme mass ratios, additional zero modes, gauge and fermion sectors and field-dependent kinetic terms need separate analysis. The benchmark is a scalar factor and does not fix real-time thermal dynamics.

## Files and reproduction

From the directory containing this file, with Python 3, NumPy, SciPy and mpmath available, run

```bash
python3 spline_check.py
python3 zero_mode_check.py
```

These reproduce the two review checks without running the full determinant sum. For all tables run

```bash
bash reproduce.sh
```

* `potentials.py` contains the model definitions. `path_deform_analysis.py` implements the weighted radial blocks, nonlinear iterations and spline loop. `coupled_det.py` contains the boundary-value solver, determinant methods and subtraction.
* `run_all.py` writes `results_partA.json` and `results_partB.json`. Use `--partA-only` or `--partB-only` to select a part. `extra_checks.py` reads the Part B result at cutoff 100, extends the sum to 140 and writes `results_extra.json`, including the refined RK4 and instability checks.
* `spline_check.py` and `zero_mode_check.py` write `results_spline.json` and `results_zero_mode.json`. `plot_spline.py` redraws `spline_steps.svg` from the saved histories. The scripts use one numerical thread. Small differences in late digits are possible with different libraries.
* `python3 verify_tables.py` uses the standard library to check the stored data without solving any ODEs. It repeats the spectral and spline arithmetic, cofactor comparisons, Richardson extrapolations and partial-wave summation up to 140.


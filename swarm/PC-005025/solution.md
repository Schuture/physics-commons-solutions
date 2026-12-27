# PC-005025 · Sparse dual bounds for square 2D photonic design SDPs

**Partial answer.** For the discrete dipole-power problem below, a sparse dual log-barrier solver with exact elimination of the non-design fields returns verified upper bounds within $10^{-4}$ relative error of the SDP optimum at $N=2,3,4,5,6,8,12$. This is an **instance-by-instance** statement. The evidence for accuracy includes independently checked feasible SDP moments. Computing those reference moments uses dense matrices. The sparse solver alone certifies the upper side.

The earlier stopping test gave a false impression of accuracy at $N=3,4,5,6,8$. The earlier speedup also depended on retaining all non-design fields in the Clarabel model. At closely matched objective errors, reduced polarization Clarabel took fewer CPU seconds at $N=2,3,4$, while the calibrated sparse solver took fewer at $N=5,6,8$ and used roughly 5.7–46× less peak memory at $N=6,8$. **However, when the dense dual-barrier Newton method in `reference.py` is run as a solver baseline with the same upper-bound check on one core, it is faster than the sparse solver at every tested size $N=2,3,4,5,6,8,12$ (by factors of 1.24–6.42× against the fixed schedule), returns strictly tighter verified bounds (relative excess below $2.7\times10^{-9}$), and uses comparable peak process memory (77.9–94.7 MiB versus 76.2–78.5 MiB).** At these sizes, the gains over Clarabel therefore do **not** show that exploiting sparsity saves time or memory; any expected advantage of the sparse solver over dense methods at larger sizes ($N>12$) is **untested**. Sections 2 and 6 give the corrections and measurements.

## 1. Problem and normalization

We keep the submitted square-grid instance family, following the local binary-material formulation in [Gertler et al., supplementary sections I and III](https://arxiv.org/pdf/2303.17691). A square design of side $N$ grows in both directions. Write $L=N+6$, $n=L^2$ for the number of complex field samples, $D$ for the central $N\times N$ set, $m=N^2$ and $Q$ for its complement. Coordinates start at zero. The shell is one air cell and two absorbing cells on each side. For the 2D scalar TM field, $h=\lambda/10$, $k^2=(\pi/5)^2$, $\chi_c=4+0.2i$, $s=k^2\chi_c$. With zero exterior values, use the five-point negative Laplacian $K$ (diagonal 4, adjacent entries $-1$) and
$$
 L_0=K-k^2 I,\qquad L_1=L_0-sI,\qquad
 L_b=L_0-k^2\operatorname{diag}(\chi_b).
$$
At $(j,l)$ let $a=\max(0,2-\min(j,l,L-1-j,L-1-l))$. Then $\chi_b=2i(a/2)^2$. This is the lossy border called `w_pml=2` in the code. No continuum or absorbing-layer convergence claim is involved.

The unit source $\xi$ is at $o=(2,\lfloor L/2\rfloor)$, outside the design. Set $v=L_b^{-1}\xi$ and $P=\operatorname{Im}v_o$. We maximize $f(\psi)=\operatorname{Im}\psi_o/P$ so vacuum gives 1. The normalization rule is fixed, with $P$ recomputed for each grid. Write $r_j=L_j\psi-\xi$ for $j=0,1,b$. Require
$$
  \overline{r_{0i}}\,r_{1i}=0\quad(i\in D),\qquad
  r_{bi}=0,\quad |r_{bi}|^2=0\quad(i\in Q).
$$
Complex equalities impose both real and imaginary parts. At each design node the first condition selects either material. Homogenize with last coordinate $t$, replacing $\xi$ by $t\xi$ and the numerator of $f$ by $\operatorname{Im}(\bar t\psi_o)$. The linear shell equations become $\bar t\,r_{bi}=0$. Lift each form $[\psi;t]^\dagger C[\psi;t]$ to $\operatorname{tr}(CX)$ with a complex Hermitian moment matrix $X\succeq0$, $X_{tt}=1$, and drop the rank restriction. Denote its optimum by $p^*$. Every physical solution gives a rank-one feasible matrix, so $p^*_{\rm phys}\le p^*$. The objective tolerance below concerns $p^*$, irrespective of any relaxation gap to binary designs.

## 2. What the original gap measured

The posted RDLB-LDL code solved for linear multipliers on $Q$, while keeping the coefficients of $|r_{bi}|^2$ at $\rho=500$ on the main runs. In particular, the original dual field block had to be positive on **all** field directions with this finite penalty. Positivity on the subspace satisfying the homogeneous shell equations is a weaker requirement. Optimizing the linear multipliers alone does not remove this restriction.

For $B=L_b[Q,:]$, a barrier iterate with $M\succ0$ and center $\psi$ suggests the moment matrix
$$
 \widehat X =
 \begin{pmatrix}\psi\psi^\dagger+\mu M^{-1}&\psi\\
 \psi^\dagger&1\end{pmatrix}.
$$
Even at $B\psi=\xi_Q$ its shell squared residuals are $\mu\operatorname{diag}(BM^{-1}B^\dagger)>0$ for $\mu>0$. The center power $p$ need not be a primal lower bound. Write $c$ for the vector of lifted equality residuals and $d$ for the maximum of the Lagrangian $f-\nu^T c$ at fixed multipliers $\nu$. In exact arithmetic the covariance subtracts $\operatorname{tr}(M\mu M^{-1})=\mu n$ from the Lagrangian at its maximizing center. Thus
$$
 d-p=\mu n-\nu^T c(\widehat X).
$$
The constraint term can cancel the barrier term. At $N=5$ even the posted $p=2.6493402155$ exceeds the posted upper estimate $2.6492260342$. The old `rel_gap` was $|d-p|/\max(1,|d|)$, an internal stopping test used together with a residual threshold. Neither that test nor a solver's status establishes the error in the returned upper bound.

The table compares the numbers posted as `d_cert` against the new brackets from Section 5. “Residual” is the old `feas_all`, the maximum of the gradient norm and the linear and squared shell residual norms, all measured entrywise. Both internal measures met the nominal threshold. The old increment `d_cert - d_val` was less than $7.3\times10^{-9}$ in absolute objective in every row. It cannot account for the five misses. The comparison includes optimization and arithmetic effects as well as the finite penalty. Bounds are rounded outward where indicated. Relative excess is displayed to limited precision, with the full intervals in `data/scaling_summary.json`.

<!-- TABLE:old -->

| $N$ | $n$ | SDP interval (outward) | Posted bound | Internal gap | Residual | Old excess |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 64 | [1.0000000000, 1.0000000001] | 1.0000000998 | 7.86e-05 | 5.45e-05 | 9.978e-08 |
| 3 | 81 | [3.0460602519, 3.0460602529] | 3.0465730952 | 5.93e-05 | 6.64e-05 | 0.0001684 |
| 4 | 100 | [2.5740610789, 2.5740610806] | 2.5749690231 | 7.74e-05 | 6.38e-05 | 0.0003527 |
| 5 | 121 | [2.6485294908, 2.6485294934] | 2.6492260342 | 4.31e-05 | 4.32e-05 | 0.000263 |
| 6 | 144 | [3.4491563730, 3.4491563767] | 3.4499908494 | 3.87e-05 | 5.52e-05 | 0.0002419 |
| 8 | 196 | [5.5742597638, 5.5742597703] | 5.5749770740 | 9.54e-05 | 6.16e-05 | 0.0001287 |
| 12 | 324 | [5.4287797543, 5.4287797688] | 5.4291887501 | 9.28e-05 | 9.15e-05 | 7.534e-05 |

<!-- END:old -->

In particular, the $10^{-4}$ claim fails at five of these seven sizes. The two remaining sizes pass by the new comparison. The earlier labels `Solved` and `Certified_NearTol` in the archived `data/bench_results.json` have no standing as objective guarantees. We withdraw the earlier near-tolerance interpretation on larger grids, the tolerance claims for ancillary regimes, and fits mixing converged and capped runs. We do not rely on the old floating-point assembly margins or on the old single-point mpmath check as proofs for any revised result.

## 3. Exact elimination at the SDP level

### 3.1 Design-field coordinates

Let $x=\psi_D$ and partition $L_b$ into blocks $L_{DD},J^T,J,F$ in $(D,Q)$ order. The finite-difference matrix is complex symmetric, so the transpose here is ordinary. With $F$ invertible,
$$
 \psi_Q=F^{-1}(\xi_Q t-Jx),\qquad
 A=L_{DD}-J^T F^{-1}J,\qquad b=-J^T F^{-1}\xi_Q,
 \qquad a=\xi_Q^T F^{-1}\xi_Q .
$$
Then $r_{0D}=Ax-bt$, $r_{1D}=(A-sI)x-bt$ and $\psi_o=a t+b^T x$. At $t=1$, $f=f_0+\operatorname{Re}(c^\dagger x)$ with $f_0=\operatorname{Im}a/P$ and $c=i\bar b/P$.

To see why substitution preserves the relaxation, put $E=[J\ F\ {-\xi_Q}]$. The lifted squared residuals are the diagonal of $E X E^\dagger$. Their sum is $\|E X^{1/2}\|_F^2$, hence every column of $X^{1/2}$ satisfies the shell equations. Equivalently, $X=T Y T^\dagger$ for the linear substitution $T:(x,t)\mapsto(x,\psi_Q,t)$ and a reduced $Y\succeq0$ with $Y_{tt}=1$. Conversely any such $Y$ respects all shell constraints upon lifting back, including the redundant identity $\sum_{i\in Q}\operatorname{Im}(\bar r_{bi}\psi_i)=0$ used in the original. The design constraints and power are pulled back by the same congruence. This argument applies at arbitrary rank.

### 3.2 Polarization coordinates

An equivalent, convenient Clarabel baseline uses $z=r_{0D}$. For coordinate injection $S_D$ and $G=L_b^{-1}$,
$$
 \psi=v t+G S_D z,\quad
 r_{1D}=K_z z-h_z t,\quad
 K_z=I-sG_{DD},\quad h_z=s v_D.
$$
The constraints become $\bar z_i(K_z z-h_z t)_i=0$, and the power is $|t|^2+\operatorname{Im}(\bar t\,G_{oD}z)/P$. Since $z=Ax-bt$ and $A$ is invertible when $F$ and $L_b$ are, these too are congruent SDPs. Section 5 verifies the inversions for each reported grid. Both reductions retain all $2m$ real design equations. Neither places a penalty on a non-design node.

## 4. Revised sparse solver, dense Newton baseline, and Clarabel models

Write $R=[A,-b]$, $S=[A-sI,-b]$ in field coordinates or $R=[I,0]$, $S=[K_z,-h_z]$ in polarization coordinates. The objective matrix is
$$
 C=\begin{pmatrix}0&c/2\\c^\dagger/2& f_0\end{pmatrix}
$$
with Section 3.1's $c,f_0$ in field coordinates and $c=i\overline{G_{oD}}^T/P$, $f_0=1$ in polarization coordinates. Let $e$ be the last coordinate vector, $d=u-iw$ with real multipliers $y=(u,w)$, and $\operatorname{Herm}V=(V+V^\dagger)/2$. The reduced dual minimizes $U$ subject to
$$
 Z(U,y)=Uee^\dagger-C+\operatorname{Herm}(R^\dagger\operatorname{diag}(d)S)
 =\begin{pmatrix}H&g\\g^\dagger&U-k\end{pmatrix}\succeq0 .
$$
The trace against any feasible reduced moment is $U-f$. Thus positive semidefiniteness alone verifies an upper bound, without a strong-duality assumption. For $H\succ0$, the minimum at fixed $y$ is $D(y)=k+g^\dagger H^{-1}g$. In field coordinates $k=f_0-u^T|b|^2$.

The certificate also has an interpretation in the original unreduced dual. Pull its unpenalized slack back by the invertible coordinates $(x,t,r_{bQ})$, obtaining blocks $\begin{pmatrix}Z&V\\V^\dagger&W\end{pmatrix}$ with $Z$ in field coordinates. For our strictly positive $Z$ choose the common squared-residual multiplier $1+\|W-V^\dagger Z^{-1}V\|_F$. It adds that multiple of the identity to $W$. Since the Frobenius norm bounds the spectral norm, the Schur complement becomes positive. All linear shell and redundant multipliers can be zero. This is an existence formula at the same $U$. The supplied certificate checks $Z$ directly.

### 4.1 Sparse RDLB-LDL with the shell removed

`reduced.py` minimizes $D(y)-\mu\log\det H$ in field coordinates. Set $x_*=-H^{-1}g$, $r=Ax_*-b$, $q=r-sx_*$. The gradient consists of the real and imaginary parts of
$$
 -\bar r\odot q - \mu\operatorname{diag}((A-sI)H^{-1}A^\dagger).
$$
The initial $d_i=i/s$ has $H\succ0$ here. In polarization coordinates its field block is $\operatorname{Im}(s)I/|s|^2+(G_{DD}-G_{DD}^\dagger)/(2i)$. The second term is PSD by $\operatorname{Im}_H G=-G^\dagger(\operatorname{Im}_H L_b)G\succeq0$, where $\operatorname{Im}_H V=(V-V^\dagger)/(2i)$. The field version follows by congruence.

Only the design perimeter couples to the shell. Its dense Schur block has order $O(N)$ and the other rows retain local stencils. The solver uses a two-cell nested-dissection separator on the interior, putting the perimeter last. It factors one complex Hermitian $H$ by sparse $LDL^\dagger$ and uses Takahashi selected inversion on the fill pattern. The support of each row product is contained in that pattern. The C routines assemble the matrix and contract the selected entries by column, without storing a dense derivative tensor. The iterative storage is proportional to the factor nonzeros, the original matrix pattern, and $m$ times a fixed L-BFGS history length. The factorization uses a chordal fill graph with growing fronts. The solver avoids decomposing the SDP itself into separately constrained small PSD cones.

The fixed schedule starts at $\mu=0.05$, decreases by a factor of five down to $10^{-4}/m$, and warm-starts the multipliers. L-BFGS keeps 60 pairs, resetting them at each stage. The stage gradient threshold is $\max(2\cdot10^{-5},0.01\mu)$ with up to 1,000 iterations and backtracking. The schedule only proposes candidates. The internal gap compares the computed dual objective with the trial field power as in Section 2.

Three stages hit the cap at $N=8$ and five at $N=12$. At $N=12$ even the last stage stopped at the cap with gradient infinity norm $0.00411$ and internal gap $1.81\times10^{-4}$. The independently checked relative excess was at most $2.112\times10^{-6}$. Thus the internal gap can also overstate the objective error.

### 4.2 Exactly reduced Clarabel

`reduced.py` forms the affine slack before passing it to Clarabel 0.11.1. For either coordinate choice the real PSD constraint has order $2m+1$ instead of $2n+1$. Realify $H$ as the block matrix with rows $(\operatorname{Re}H,-\operatorname{Im}H)$ and $(\operatorname{Im}H,\operatorname{Re}H)$, stack the real and imaginary parts of $g$, and keep one last real coordinate. A common phase makes any homogeneous coordinate real without changing the quadratic form. The code packs the upper triangle by columns, scaling off-diagonal entries by $\sqrt2$.

We enable [Clarabel's chordal decomposition](https://clarabel.org/stable/user_guide_chordal/) with compact storage and set absolute gap, relative gap and feasibility tolerances to $10^{-6}$. The polarization baseline uses `clique_graph`. Its dense Green coupling leaves a single cone. The separate design-field baseline uses the same sparse operators as RDLB-LDL, with merging disabled so the decomposition is visible when available. Section 6 distinguishes those cases. We check the returned multipliers for both baselines. The raw Clarabel cost alone need not be an upper bound.

### 4.3 Dense dual-barrier Newton baseline (`reference.py`)

To separate the effect of exploiting sparsity from the effect of avoiding a general-purpose conic IPM, we also benchmark the dense dual-barrier Newton method in `reference.py` (`newton(prob)`, default `last_mu=1e-10`) as an upper-bound solver baseline (`--engine newton`). It eliminates the shell via polarization coordinates, forms the $(2m+1)\times(2m+1)$ real Newton Hessian directly from the rank-one outer products of the $m+1$ augmented slack inverse without lifting constraints into an $\binom{2m+2}{2}$-dimensional `svec` cone, and follows the barrier path down to $\mu=10^{-10}$ (including its six final primal projection steps, left unmodified). In the solver comparison (`--engine newton`), its returned multipliers `y` are verified by the **exact same** Section 5.1 upper-bound check `FieldData(N).bound(y)` used for the sparse and Clarabel solvers, omitting the separate dense ball-arithmetic primal check `lower_bound(N, T)`. Asymptotically, dense Newton requires $\Theta(m^2)=\Theta(N^4)$ storage and $\Theta(m^3)=\Theta(N^6)$ flops per step, whereas sparse nested-dissection $LDL^\dagger$ uses $\Theta(N^2\log N)$ factor nonzeros; however, Section 6 shows that at all tested sizes $N\le 12$ the dense baseline is faster, strictly tighter, and within 16.2 MiB of the sparse solver's total peak RSS.

## 5. Verifying feasibility and true objective error

### 5.1 Upper witness

Each new solver log contains $N$, the entire $y$ and a checked $U$. `verify.py` treats the saved binary64 entries as exact dyadic numbers. It uses 192-bit Arb/Acb ball arithmetic from [python-flint](https://python-flint.readthedocs.io/en/latest/acb_mat.html) and rebuilds the specified stencil from $\pi$ and rational parameters including $\operatorname{Im}\chi_c=1/5$. No floating-point matrix assembled by a solver is trusted.

Complex symmetric elimination of the shell in the augmented background matrix with last column $(-\xi,0)^T$ gives $[A,-b;-b^T,-a]$. Further elimination gives the negative vacuum response at the source as the final scalar. Each required background pivot excludes zero, and the interval for $P$ is positive. The checker assembles the upper triangle of $Z(0,y)$ using field coordinates and performs Hermitian elimination. Each of its first $m$ real pivots must have a strictly positive lower endpoint. The last pivot encloses $-D(y)$. The checker rounds its negation upward, then checks that adding the resulting $U$ makes this last pivot strictly positive. An inconclusive test is a failure. The same procedure and precision apply to every solver.

### 5.2 Feasible moments for the lower side

We use an independent **dense reference** to assess accuracy. `reference.py` solves small polarization-coordinate dual barriers by Newton steps on the entire augmented slack, including $U$. It reduces $\mu$ down to $10^{-10}$ and uses projected $\mu Z^{-1}$ to propose a Hermitian second moment $T_z$.

Here is the proposal step in more detail. With $a=(y,U)$ let $Z(a)=\mathcal A^*a-C$, where $\mathcal A$ returns the real and imaginary design equations followed by the last diagonal entry. Set $b_{\rm eq}=(0,\ldots,0,1)$ and $D_\mu=\mu Z^{-1}$. For the objective $U-\mu\log\det Z$ the code solves
$$
 \mathcal A(D_\mu\,(\mathcal A^*q)\,D_\mu)=\mathcal A(D_\mu)-b_{\rm eq}
$$
and backtracks along the Newton direction $\mu q$. For the moment proposal it starts at $Y=D_\mu$ and applies six corrections with the same left side, right side $\mathcal A(Y)-b_{\rm eq}$, and update $Y\gets Y-D_\mu(\mathcal A^*q)D_\mu$. It retains only the Hermitian leading block $T_z$ of the result. These floating-point steps are heuristic. We establish feasibility separately as follows.

For the candidate lifted matrix $Y_z=\begin{pmatrix}T_z&\eta\\\eta^\dagger&1\end{pmatrix}$ the exact constraints are
$$
 \operatorname{diag}(K_z T_z)_i = h_{z,i}\overline{\eta_i}.
$$
The checker solves the full background equations for the source and all design-unit right-hand sides using complex balls. It checks $h_{z,i}\ne0$ and defines $\eta_i$ by the conjugate of the exact quotient above. Thus the equalities hold by construction. It checks the stored $T_z$ is Hermitian and verifies $W=T_z-\eta\eta^\dagger\succ0$ by a congruence. An approximate inverse Cholesky factor $V$ is used only as a candidate transform. In balls every diagonal of $VWV^\dagger$ exceeds the sum of off-diagonal moduli in that row. This proves positivity and also forces $V$ nonsingular. Consequently $Y_z$ is feasible. The lower endpoint of $1+\operatorname{Im}(G_{oD}\eta)/P$ and the vacuum value 1 give a lower bound $L_*$ by taking their maximum. This is an SDP lower bound, with no inference that $Y_z$ is a binary design.

### 5.3 Acceptance rule

Using Section 5.1 on the reference multipliers gives $R_*$, so $1\le L_*\le p^*\le R_*$. For a solver's verified $U$,
$$
 \max(0,U/R_*-1)\ \le\ (U-p^*)/p^*\ \le\ U/L_*-1.
$$
We require **$10000U\le10001L_*$** using exact rational comparisons of stored endpoints. The widest reference interval is below $1.5\times10^{-8}$ in absolute objective. A small residual, pairwise agreement between solvers or a physical heuristic alone would not supply this test.

### 5.4 Independent integer check

`portable.py` also verifies both endpoints using only the Python standard library. It encloses the full grid inverse by a banded complex symmetric factorization and inverse recursion, including a series enclosure of $\pi$. It checks the augmented polarization slack at the saved $U$ and the primal covariance directly by Hermitian elimination. All enclosures use Gaussian integer midpoints on a $2^{-448}$ lattice with integer error radii. This dense audit is separate from the timed checks. [The certificate notes](CERTIFICATES.md) give the rounding rules and matrix identities.

## 6. Timings and scope

### 6.1 Fixed settings, dense Newton baseline, and common acceptance criterion

All runs use the Section 1 instances. Each worker is a fresh Linux process pinned to the same single logical CPU on an AMD EPYC 7302 in one contiguous session. BLAS, OpenMP, Rayon, Clarabel and FLINT use one thread. CPU seconds are process time; wall seconds match CPU seconds within 2% across all worker logs in this uncontended session, and both are reported. Peak resident set size is Linux `ru_maxrss` divided by 1024 in **MiB**, including imports and verification. We make no subtraction for an estimated interpreter baseline.

Both clocks start after identical imports and before building the physical instance. Totals include the vacuum normalization, elimination, matrix construction, solver setup, optimization and the complete Section 5.1 upper check. “Check CPU” is the included verification component. The times exclude Python startup, file output and the separate two-sided reference calculation. For fixed sparse ($N=2$–$12$), dense Newton (`newton` and `newton_floor`, $N=2$–$12$), reduced polarization Clarabel ($N=2$–$8$), active-chordal field Clarabel ($N=2$–$6$), and calibrated sparse ($N=2$–$8$ against polarization Clarabel; $N=3$–$6$ against field Clarabel), every main table entry is the component-wise median of three fresh post-pilot runs. The default sparse and Clarabel methods each had one earlier pilot (excluded from medians at $N=2$–$8$ for sparse and polarization Clarabel, and at $N=2$–$6$ for field Clarabel). Calibration runs are described below. The logs include the individual times, memory measurements, raw costs and multipliers. Repeated candidates on the same schedule gave identical verified endpoints.

Every reported success uses the same $10^{-4}$ true relative error criterion, checked **after** solving. “Excess cap” is $U/L_*-1$ rounded up. The $U$ columns round upward to ten decimal places. The caps use the original full-precision endpoints.

**Sparse field solver, fixed schedule.** Factor counts include the diagonal of the lower triangular factor $L_f$. Steps count accepted L-BFGS updates across all barrier stages.

<!-- TABLE:fixed -->

| $N$ | nnz($L_f$) | Steps | Sparse $U$ | Excess cap | CPU | Check CPU | Wall | MiB |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 10 | 77 | 1.0000001324 | 1.324e-7 | 0.047 | 0.010 | 0.047 | 76.6 |
| 3 | 45 | 270 | 3.0460713747 | 3.652e-6 | 0.108 | 0.017 | 0.108 | 76.5 |
| 4 | 136 | 507 | 2.5740673539 | 2.438e-6 | 0.195 | 0.028 | 0.195 | 76.2 |
| 5 | 321 | 792 | 2.6485375168 | 3.031e-6 | 0.336 | 0.045 | 0.336 | 77.2 |
| 6 | 634 | 1544 | 3.4491619493 | 1.617e-6 | 0.719 | 0.069 | 0.719 | 76.8 |
| 8 | 1726 | 4433 | 5.5742644858 | 8.471e-7 | 3.201 | 0.145 | 3.202 | 77.2 |
| 12 | 6929 | 5866 | 5.4287912188 | 2.112e-6 | 13.766 | 0.500 | 13.768 | 78.5 |

<!-- END:fixed -->

**Dense Newton baseline (`reference.py`) with the identical upper-bound check.** Each worker runs `newton(prob)` (unmodified, `last_mu=1e-10`) followed only by `FieldData(N).bound(y)`, excluding `lower_bound(N, T)`. “Sparse/Newton CPU” divides the fixed-schedule sparse median CPU time above by the dense Newton median CPU time (values above 1 favor dense Newton). “Newton/Sparse RSS” divides dense Newton's median peak RSS by the fixed-schedule sparse median peak RSS.

<!-- TABLE:newton -->

| $N$ | Steps | Newton $U$ | Excess cap | CPU | Check CPU | Wall | MiB | Sparse/Newton CPU | Newton/Sparse RSS |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 128 | 1.0000000001 | 2.221e-16 | 0.038 | 0.010 | 0.038 | 78.3 | 1.24 | 1.02 |
| 3 | 132 | 3.0460602529 | 2.955e-10 | 0.048 | 0.017 | 0.048 | 77.9 | 2.24 | 1.02 |
| 4 | 138 | 2.5740610806 | 6.216e-10 | 0.068 | 0.028 | 0.068 | 78.1 | 2.86 | 1.02 |
| 5 | 140 | 2.6485294934 | 9.440e-10 | 0.100 | 0.045 | 0.101 | 78.5 | 3.34 | 1.02 |
| 6 | 158 | 3.4491563767 | 1.044e-9 | 0.165 | 0.070 | 0.165 | 78.5 | 4.35 | 1.02 |
| 8 | 201 | 5.5742597703 | 1.149e-9 | 0.498 | 0.145 | 0.499 | 79.9 | 6.42 | 1.04 |
| 12 | 271 | 5.4287797688 | 2.653e-9 | 4.403 | 0.498 | 4.403 | 94.7 | 3.13 | 1.21 |

<!-- END:newton -->

Across **every tested size** $N=2,3,4,5,6,8,12$, dense Newton is strictly faster than the fixed-schedule sparse solver (by factors of 1.24× to 6.42×; at $N=6,8,12$ the medians are 0.165, 0.498 and 4.403 CPU seconds against 0.719, 3.201 and 13.766 CPU seconds, with completely disjoint three-run ranges at every size), and also faster than the calibrated sparse runs in Sections 6.2–6.3. Simultaneously, dense Newton delivers strictly tighter certified upper bounds than both sparse schedules and both Clarabel baselines at every size (relative excess below $2.7\times10^{-9}$, two to three orders of magnitude tighter than sparse and Clarabel). Its total peak RSS stays within 1.3–2.7 MiB of the sparse solver at $N=2$–$8$ (77.9–79.9 MiB vs. 76.2–77.2 MiB) and is 94.7 MiB vs. 78.5 MiB at $N=12$ (a 16.2 MiB, 1.21× difference). The six final primal projection steps inside unmodified `newton(prob)` account for only ~0.5–1% of total CPU time (~24 ms at $N=12$).

The per-step cost explains why dense Newton wins at these sizes. At $N=12$, one sparse factorization and selected inversion takes about 2.0 ms (already 7.3× cheaper than one dense Newton step at about 14.5 ms), and ~89% of `solve_sparse`'s time is spent inside the compiled C sparse $LDL^\dagger$ factorization (~38%) and Takahashi selected inversion (~51%), with only ~5% Python overhead. Dense Newton still wins because the first-order L-BFGS schedule requires 5,866 accepted steps (6,579 factorizations, hitting the 1,000-iteration stage cap on five stages), whereas second-order Newton reaches $\mu=10^{-10}$ in 271 steps. As a sensitivity check (`--engine newton_floor`), stopping dense Newton at the **same** barrier floor $\mu_{\rm end}=10^{-4}/m$ used by fixed-schedule sparse matches the central-path excess within 0.5% at $N=3$–$8$ and remains 5.4× tighter at $N=12$ (where sparse hits stage caps), while widening dense Newton's CPU advantage to 1.75–7.50× (medians of three fresh runs):

<!-- TABLE:newton_floor -->

| $N$ | Final $\mu$ | Steps | Newton $U$ | Excess cap | CPU | MiB | Sparse/Newton CPU | Newton/Sparse RSS |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 2.5e-05 | 69 | 1.0000001370 | 1.370e-7 | 0.027 | 76.4 | 1.75 | 1.00 |
| 3 | 1.111e-05 | 79 | 3.0460713686 | 3.650e-6 | 0.039 | 75.7 | 2.77 | 0.99 |
| 4 | 6.25e-06 | 85 | 2.5740673381 | 2.432e-6 | 0.055 | 77.5 | 3.52 | 1.02 |
| 5 | 4e-06 | 89 | 2.6485375087 | 3.028e-6 | 0.083 | 77.9 | 4.07 | 1.01 |
| 6 | 2.778e-06 | 107 | 3.4491619410 | 1.615e-6 | 0.139 | 78.3 | 5.19 | 1.02 |
| 8 | 1.563e-06 | 158 | 5.5742644623 | 8.429e-7 | 0.427 | 79.8 | 7.50 | 1.03 |
| 12 | 6.944e-07 | 227 | 5.4287818603 | 3.880e-7 | 3.960 | 94.2 | 3.48 | 1.20 |

<!-- END:newton_floor -->

**Plain conclusion on sparsity at the tested sizes.** Because the dense Newton baseline in `reference.py` beats the sparse solver in CPU time and objective accuracy at every tested size $N=2$–$12$ while using comparable peak memory, **the runtime and memory gains over Clarabel at these sizes do not demonstrate that exploiting sparsity saves time or memory**. Those gains over Clarabel reflect eliminating the non-design shell and avoiding general-purpose conic IPM lifting overhead ($\binom{2m+2}{2}$-dimensional `svec` cones and KKT matrices), which dense Newton avoids just as effectively—at $N=3,4,5,6,8$, dense Newton is also 1.63×, 3.04×, 10.91×, 42.42× and 267.31× faster than reduced polarization Clarabel, using 44.8× less peak RSS at $N=8$ (79.9 vs. 3,579.7 MiB). Although dense Newton's $\Theta(m^2)=\Theta(N^4)$ storage and $\Theta(m^3)=\Theta(N^6)$ per-step work grow faster asymptotically than the sparse nested-dissection factor (notice the Sparse/Newton CPU ratio drops from 6.42× at $N=8$ to 3.13× at $N=12$, while sparse also hits iteration caps on five stages at $N=12$), **any expected time or memory advantage of exploiting sparsity at larger sizes ($N>12$) is untested here**.

**Clarabel with the shell eliminated in polarization coordinates.** The cone order is $2m+1$. For example, the $N=6$ raw cost falls below the reference interval. Recomputing $U$ at the returned $y$ corrects the small infeasibility of that scalar.

<!-- TABLE:polar -->

| $N$ | PSD order | Raw cost | Clarabel $U$ | Excess cap | CPU | Check CPU | Wall | MiB |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 9 | 1.0000000129 | 1.0000000258 | 2.572e-8 | 0.016 | 0.010 | 0.016 | 75.6 |
| 3 | 19 | 3.0460601286 | 3.0460637289 | 1.142e-6 | 0.079 | 0.017 | 0.080 | 80.3 |
| 4 | 33 | 2.5740613020 | 2.5740616881 | 2.367e-7 | 0.207 | 0.028 | 0.209 | 91.8 |
| 5 | 51 | 2.6485297108 | 2.6485302361 | 2.814e-7 | 1.096 | 0.045 | 1.097 | 165.1 |
| 6 | 73 | 3.4491561962 | 3.4491573455 | 2.820e-7 | 7.015 | 0.070 | 7.017 | 442.4 |
| 8 | 129 | 5.5742619582 | 5.5742683404 | 1.539e-6 | 133.243 | 0.145 | 133.256 | 3579.7 |

<!-- END:polar -->

At $N=8$ (64 design cells, 196 complex field samples including the shell), the three post-pilot polarization Clarabel runs took 132.649–135.510 CPU seconds (median 133.243 s) and 3,579.7 MiB peak RSS, with verified relative excess about 1.8 times the fixed sparse solver's (and over 1,300 times dense Newton's).

As a sensitivity check we also ran this reduced Clarabel model once per size from $N=2$ through 6 at a nominal $10^{-4}$. Despite a `Solved` status at $N=6$, the actual excess there exceeds $2.18\times10^{-4}$. This is why we retain the tighter Clarabel setting across sizes.

<!-- TABLE:loose -->

| $N$ | Clarabel $U$ | Excess cap | Pass | CPU | Wall | MiB |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1.0000060321 | 6.033e-6 | yes | 0.016 | 0.016 | 78.1 |
| 3 | 3.0461474516 | 2.863e-5 | yes | 0.078 | 0.079 | 77.8 |
| 4 | 2.5741773822 | 4.519e-5 | yes | 0.183 | 0.185 | 91.9 |
| 5 | 2.6486746848 | 5.483e-5 | yes | 0.912 | 0.913 | 165.8 |
| 6 | 3.4499097986 | 2.185e-4 | no | 5.588 | 5.590 | 442.2 |

<!-- END:loose -->

### 6.2 Matching the achieved errors more closely against Clarabel

A common tolerance can still leave one solver substantially more accurate. We also compare the sparse solver against the same polarization Clarabel runs after calibrating the final sparse barrier parameter by size. For this **retrospective** comparison only, `match.py` takes the ratio of the two pilot excesses above the reference midpoint (Clarabel divided by sparse), multiplies the default final $\mu$ by that ratio and rounds to four significant figures. The vacuum case $N=2$ is sensitive to the gradient threshold. There we use a tighter threshold $\max(2\cdot10^{-8},0.01\mu)$ and choose the closest excess from five pilot barrier endpoints near $1.08\times 10^{-5}$ (see `data/study/vacuum_pilots.json`). Calibration uses no timing measurements. The three new sparse runs start from the original strict initialization. The pilot and dense reference costs are excluded from these timings. This experiment compares sparse against Clarabel at similar error and does not predict the correct barrier parameter on unseen grids.

Both error columns bound relative excess. “Mismatch cap” bounds the difference in excess as a fraction of the Clarabel excess. Times and MiB here refer to the calibrated sparse runs. Both cost ratios are the polarization Clarabel median from Section 6.1 divided by the corresponding calibrated sparse median. A CPU ratio below one favors Clarabel.

<!-- TABLE:matched -->

| $N$ | Final $\mu$ | Sparse $U$ | Clarabel cap | Sparse cap | Mismatch cap | CPU | Wall | MiB | CPU ratio | RSS ratio |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1.08e-05 | 1.0000000259 | 2.572e-8 | 2.582e-8 | 0.41% | 0.054 | 0.054 | 76.3 | 0.30 | 0.99 |
| 3 | 3.473e-06 | 3.0460637361 | 1.142e-6 | 1.144e-6 | 0.21% | 0.111 | 0.112 | 76.1 | 0.71 | 1.06 |
| 4 | 6.059e-07 | 2.5740616916 | 2.367e-7 | 2.380e-7 | 0.58% | 0.227 | 0.227 | 76.3 | 0.92 | 1.20 |
| 5 | 3.708e-07 | 2.6485302438 | 2.814e-7 | 2.843e-7 | 1.04% | 0.374 | 0.374 | 76.9 | 2.93 | 2.15 |
| 6 | 4.836e-07 | 3.4491573565 | 2.820e-7 | 2.852e-7 | 1.14% | 0.771 | 0.771 | 77.5 | 9.10 | 5.71 |
| 8 | 2.839e-06 | 5.5742683173 | 1.539e-6 | 1.535e-6 | 0.28% | 3.189 | 3.189 | 77.6 | 41.79 | 46.12 |

<!-- END:matched -->

At $N=2,3,4,5,6,8$ the achieved relative excesses agree within 1.2% **of one another** (within 0.28% at $N=8$). For two checked endpoints $U_S,U_C$ with $U_C>R_*$ this follows directly from
$$
 \left|\frac{U_S-p^*}{U_C-p^*}-1\right|
 =\frac{|U_S-U_C|}{U_C-p^*} \le \frac{|U_S-U_C|}{U_C-R_*}.
$$

At $N=2,3,4$ polarization Clarabel uses fewer CPU seconds than the calibrated sparse solver. At $N=5,6,8$ the calibrated sparse solver uses fewer than polarization Clarabel, by factors of about 2.93, 9.10 and 41.79, with disjoint three-run CPU ranges at every size (for example, at $N=6$ they are 0.767–0.787 seconds for calibrated sparse and 6.972–7.033 seconds for Clarabel, compared with 0.165–0.170 seconds for dense Newton; at $N=8$ they are 3.182–3.207 seconds for calibrated sparse and 132.649–135.510 seconds for Clarabel, compared with 0.496–0.499 seconds for dense Newton). The peak memory ratio against polarization Clarabel grows to about 5.71-fold at $N=6$ and 46.12-fold at $N=8$, but as Section 6.1 shows, dense Newton uses nearly the same peak memory as sparse (78.5 vs. 77.5 MiB at $N=6$; 79.9 vs. 77.6 MiB at $N=8$) while running 4.66× faster than calibrated sparse at $N=6$ and 6.40× faster at $N=8$ and achieving strictly tighter bounds.

### 6.3 Design-field baseline with active chordal decomposition

The polarization model retained a single dense cone with chordal decomposition enabled. To compare with **active** chordal decomposition we pass the design-field model to Clarabel with `merge=none`, keeping compact storage. The block counts are taken from the solver log in `data/field.log`. For example, the two largest reported triangle lengths at $N=6$ are 2,080 each, corresponding to blocks of order 64 in a model of initial order 73. In a separate $N=6$ test with `clique_graph`, the field formulation returned `NumericalError`. That failed run supplies no bound or speed comparison. Section 6.2 uses the faster polarization baseline for its Clarabel ratios.

<!-- TABLE:field -->

| $N$ | PSD blocks | Clarabel $U$ | Excess cap | CPU | Wall | MiB |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 2 | 1.0000000476 | 4.760e-8 | 0.019 | 0.019 | 77.7 |
| 3 | 2 | 3.0460620804 | 6.003e-7 | 0.115 | 0.117 | 80.4 |
| 4 | 2 | 2.5740616751 | 2.316e-7 | 0.603 | 0.604 | 106.9 |
| 5 | 4 | 2.6485302595 | 2.903e-7 | 3.584 | 3.586 | 250.7 |
| 6 | 10 | 3.4491582937 | 5.569e-7 | 23.926 | 23.933 | 683.8 |

<!-- END:field -->

For $N=3,4,5,6$ we also calibrated the sparse endpoint to the **decomposed field runs**. The same pilot ratio rule as in Section 6.2 uses field Clarabel in place of polarization Clarabel. This is a separate series of sparse runs. The mismatch is bounded by 4.2% of the field Clarabel excess, with the largest difference at $N=4$. Here the cost ratios divide the field Clarabel medians above by these sparse medians. For example, at $N=4$ field Clarabel used 2.97 times the sparse CPU time, while polarization Clarabel used 0.92 times the sparse CPU time in its own matched comparison, and dense Newton remained faster than all three (0.068 s at $N=4$ and 0.165 s at $N=6$).

<!-- TABLE:fieldpairs -->

| $N$ | Final $\mu$ | Sparse $U$ | Clarabel cap | Sparse cap | Mismatch cap | CPU | Wall | MiB | CPU ratio | RSS ratio |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 1.826e-06 | 3.0460620892 | 6.003e-7 | 6.032e-7 | 0.49% | 0.111 | 0.111 | 75.9 | 1.04 | 1.06 |
| 4 | 5.93e-07 | 2.5740616998 | 2.316e-7 | 2.412e-7 | 4.16% | 0.203 | 0.204 | 77.3 | 2.97 | 1.38 |
| 5 | 3.825e-07 | 2.6485302672 | 2.903e-7 | 2.932e-7 | 1.01% | 0.373 | 0.374 | 77.1 | 9.60 | 3.25 |
| 6 | 9.561e-07 | 3.4491583031 | 5.569e-7 | 5.596e-7 | 0.50% | 0.741 | 0.741 | 77.3 | 32.30 | 8.85 |

<!-- END:fieldpairs -->

The posted **32.7–71.9×** time and **5.4–30.9×** total peak RSS ratios concerned only the original **uncompressed** chordal model at nominal $10^{-6}$ versus the old finite-penalty method at nominal $10^{-4}$. They also used Clarabel's optimization time against the sparse total. The archived upper estimates of both methods miss the common objective target at $N=3,4,5,6$. Those ratios do not measure time or memory at matched accuracy. We withdraw the incremental-RSS ratios and any general speedup claim.

![Verified objective excess, processor time and peak memory](scaling_plots.png)

The top panel shows the upper endpoints of the relative excess intervals for the posted values, fixed sparse schedule, reduced polarization Clarabel and the dense Newton baseline (`reference.py`, whose $N=2$ excess cap is $2.22\times10^{-16}$, below the plotted axis). The lower panels show three-run median CPU time (including the common dual check) and peak process memory across all tested sizes $N=2$–$12$ for dense Newton, the fixed sparse schedule, and both reduced Clarabel baselines.

### 6.4 Cost of establishing accuracy

The upper certificate travels with each solver output. The independent primal check and reference construction (`--engine reference`) run both dense Newton and the dense 192-bit ball-arithmetic `lower_bound(N, T)` check. Their combined reference-worker costs are below. Most of the extra time and memory relative to `--engine newton` in Section 6.1 comes from the ball-arithmetic full-grid Green solve and primal congruence check rather than the dense Newton iteration itself. For an end-to-end two-sided audit from scratch these costs must also be accounted for. They can be shared across all solvers on one grid.

<!-- TABLE:ref -->

| $N$ | CPU | Wall | MiB |
| ---: | ---: | ---: | ---: |
| 2 | 0.099 | 0.099 | 83.2 |
| 3 | 0.116 | 0.116 | 86.6 |
| 4 | 0.181 | 0.181 | 90.4 |
| 5 | 0.281 | 0.281 | 97.3 |
| 6 | 0.512 | 0.512 | 104.9 |
| 8 | 1.247 | 1.247 | 128.4 |
| 12 | 7.566 | 7.569 | 215.1 |

<!-- END:ref -->

For a single two-sided audit at $N=6$, adding one reference run to each Section 6.2 median gives 1.283 CPU seconds for the calibrated sparse solver and 7.527 for polarization Clarabel. Taking the larger of the two separate process peaks in each case gives 104.9 and 442.4 MiB. These are sums and maxima of recorded measurements, with calibration still excluded. At $N=12$ the verified sparse upper bound uses 78.5 MiB in its run (and dense Newton with the same upper check uses 94.7 MiB in 4.403 s), while constructing and certifying the two-sided reference takes 7.566 s and 215.1 MiB. The latter cost prevents interpreting the sparse solver as a low-memory procedure that autonomously detects the requested accuracy.

### 6.5 What the factor counts and incremental memory measure

Small process RSS differences can hide the actual algorithmic storage beneath the ~72 MiB Python/library import footprint. Across $N=2,3,4,5,6,8,12$, measured median incremental peak RSS above imports (`peak_mib - import_rss_mib`, recorded in `data/scaling_summary.json`) stays at 3.8–6.2 MiB for fixed-schedule sparse and 5.4–7.6 MiB for dense Newton at $N=2$–$8$, rising to 22.5 MiB for dense Newton at $N=12$ (versus 369.8 MiB at $N=6$ and 3,507.3 MiB at $N=8$ for reduced polarization Clarabel). At $N=2,3,4$ even the reduced factor pattern is dense. The $N=12$ factor has 6,929 entries (`0.24 MiB` for complex factor, selected inverse and 32-bit row indices) and maximum column length 71, while the dense arrays allocated inside `reference.py`'s Newton loop (`P, Q, W, K, U, V, UR, VR, Z, L, R`) total `7.98 MiB` (`0.64 MiB` for the real Hessian `K` alone). A symbolic check (`fill.py`, `data/fill.json`) continues the same ordering without optimizing: at $N=16,32,64$ the sparse factor counts are 16,546, 123,130 and 771,786 (maximum columns 99, 211 and 435), taking `0.57`, `4.23` and `26.5 MiB`, whereas `reference.py`'s dense working arrays grow as $\Theta(N^4)$ to `25.1`, `400.5` and `6,402 MiB` (`2.01`, `32.0` and `512.1 MiB` for `K` alone). However, this symbolic comparison excludes other workspace, supplies no evidence of convergence for the sparse solver at $N>12$, and leaves any runtime or memory crossover over dense Newton **untested**.

## 7. Reproduction and limitations

The upper witnesses and the second moments for the lower checks are included. From this folder, `python3 -I -S -B portable.py --N 5` verifies one instance without dependencies. Omit `--N 5` for all sizes. After installing the packages in `requirements.txt`, the following also check the recorded witnesses, summaries and tables without compiling C or running any optimizer.

```sh
python3 -B replay.py --compact
python3 -B analyze_and_plot.py --check
```

For a quick single-size check use `python3 -B replay.py --N 5`. To rebuild the numerical experiments, see [the reproduction instructions](README.md). `validation.py` compares the two reductions against the full finite-difference equations, checks real cone packing, compares sparse assembly, inverse contractions and gradient against dense operations and finite differences, enumerates the 16 binary $N=2$ designs and tests rejection of four invalid witnesses or endpoints.

As a numerical cross-check, `validation.py` lifts the saved polarization moments back to the full grid using a separate dense inverse action. Across the seven sizes the largest absolute residual of the original SDP equalities is below $2.01\times10^{-14}$. The largest difference from the reported moment power is below $1.96\times10^{-14}$. These double-precision checks in `data/supplemental_checks.json` test the coordinate conventions. The error guarantees use the enclosures in Section 5.

This remains a **partial** answer to PC-005025. Both sides of the grid grow, but the comparison covers small instances ($N=2$–$12$), and on all of them the dense Newton baseline in `reference.py` is faster than the sparse solver, produces strictly tighter verified bounds, and uses comparable peak memory. Consequently, these benchmarks do not show that exploiting sparsity saves time or memory at the tested sizes, and any expected advantage at larger sizes ($N>12$) is untested. The supplied upper check uses sparse elimination and growing fronts. It gives no a priori guarantee of convergence or of sufficient interval precision at larger sizes. Demonstrating a practical time or memory advantage over dense Newton on larger grids, finding a low-memory way to decide objective accuracy without a separate dense reference, and handling lossless or high-contrast media and full-vector 3D Maxwell remain open here. No accuracy conclusion is drawn from the old scalar 3D or factorization-free trials.

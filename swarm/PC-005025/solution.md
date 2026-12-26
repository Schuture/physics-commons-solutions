# PC-005025 · Sparse dual bounds for square 2D photonic design SDPs

**Partial answer.** For the discrete dipole-power problem below, a sparse dual log-barrier solver with exact elimination of the non-design fields returns verified upper bounds within $10^{-4}$ relative error of the SDP optimum at $N=2,3,4,5,6,8,12$. This is an **instance-by-instance** statement. The evidence for accuracy includes independently checked feasible SDP moments. Computing those reference moments uses dense matrices. The sparse solver alone certifies the upper side.

The earlier stopping test gave a false impression of accuracy at $N=3,4,5,6,8$. The earlier speedup also depended on retaining all non-design fields in the Clarabel model. With an exactly reduced baseline the faster solver depends on size. Sections 2 and 6 give the corrections and measurements.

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
Complex equalities impose both real and imaginary parts. At each design node the first condition selects either material. Homogenize with last coordinate $t$, replacing $\xi$ by $t\xi$ and the numerator of $f$ by $\operatorname{Im}(\bar t\psi_o)$. Lift the products to a complex Hermitian moment matrix $X\succeq0$, $X_{tt}=1$, and drop the rank restriction. Denote its optimum by $p^*$. Every physical solution gives a rank-one feasible matrix, so $p^*_{\rm phys}\le p^*$. The objective tolerance below concerns $p^*$, irrespective of any relaxation gap to binary designs.

## 2. What the original gap measured

The posted RDLB-LDL code solved for linear multipliers on $Q$, while keeping the coefficients of $|r_{bi}|^2$ at $\rho=500$ on the main runs. In particular, the original dual field block had to be positive on **all** field directions with this finite penalty. Positivity on the subspace satisfying the shell equations is a weaker requirement. Optimizing the linear multipliers alone does not remove this restriction.

For $B=L_b[Q,:]$, a barrier iterate with $M\succ0$ and center $\psi$ suggests the moment matrix
$$
 \widehat X =
 \begin{pmatrix}\psi\psi^\dagger+\mu M^{-1}&\psi\\
 \psi^\dagger&1\end{pmatrix}.
$$
Even at $B\psi=\xi_Q$ its shell squared residuals are $\mu\operatorname{diag}(BM^{-1}B^\dagger)>0$ for $\mu>0$. The center power $p$ is **not a primal lower bound**. In exact arithmetic, for the maximizing center of the Lagrangian $f-\nu^T c$,
$$
 d-p=\mu n-\nu^T c(\widehat X).
$$
The constraint term can cancel the barrier term. At $N=5$ even the posted $p=2.6493402155$ exceeds the posted upper estimate $2.6492260342$. The old `rel_gap` was $|d-p|/\max(1,|d|)$, an internal stopping test used together with a residual threshold. Neither that test nor a solver's status establishes the error in the returned upper bound.

The table compares the actual numbers posted as `d_cert` against the new brackets from Section 5. It includes termination and arithmetic effects as well as the finite penalty. We do not attribute the whole excess to a single cause. All bounds in tables are rounded outward where indicated. Relative excess is displayed to limited precision, with the full intervals in `data/scaling_summary.json`.

<!-- TABLE:old -->

| $N$ | $n$ | SDP interval (outward) | Posted bound | Internal gap | Old excess |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 64 | [1.0000000000, 1.0000000001] | 1.0000000998 | 7.86e-05 | 9.978e-08 |
| 3 | 81 | [3.0460602519, 3.0460602529] | 3.0465730952 | 5.93e-05 | 0.0001684 |
| 4 | 100 | [2.5740610789, 2.5740610806] | 2.5749690231 | 7.74e-05 | 0.0003527 |
| 5 | 121 | [2.6485294908, 2.6485294934] | 2.6492260342 | 4.31e-05 | 0.000263 |
| 6 | 144 | [3.4491563730, 3.4491563767] | 3.4499908494 | 3.87e-05 | 0.0002419 |
| 8 | 196 | [5.5742597638, 5.5742597703] | 5.5749770740 | 9.54e-05 | 0.0001287 |
| 12 | 324 | [5.4287797543, 5.4287797688] | 5.4291887501 | 9.28e-05 | 7.534e-05 |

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

## 4. Revised sparse solver and Clarabel models

Write $R=[A,-b]$, $S=[A-sI,-b]$ in field coordinates or $R=[I,0]$, $S=[K_z,-h_z]$ in polarization coordinates. Let $C$ represent the homogeneous objective, $e$ the last coordinate vector, $d=u-iw$ with real multipliers $y=(u,w)$, and $\operatorname{Herm}V=(V+V^\dagger)/2$. The reduced dual minimizes $U$ subject to
$$
 Z(U,y)=Uee^\dagger-C+\operatorname{Herm}(R^\dagger\operatorname{diag}(d)S)
 =\begin{pmatrix}H&g\\g^\dagger&U-k\end{pmatrix}\succeq0 .
$$
The trace against any feasible reduced moment is $U-f$. Thus positive semidefiniteness alone verifies an upper bound, without a strong-duality assumption. For $H\succ0$, the minimum at fixed $y$ is $D(y)=k+g^\dagger H^{-1}g$. In field coordinates $k=f_0-u^T|b|^2$.

The certificate can also be interpreted in the original unreduced dual. Pull its unpenalized slack back by the invertible coordinates $(x,t,r_{bQ})$, obtaining blocks $[Z,V;V^\dagger,W]$. For our strictly positive $Z$ one may choose the common squared-residual multiplier $1+\|W-V^\dagger Z^{-1}V\|_F$. It adds that multiple of the identity to $W$ and makes the Schur complement positive. All linear shell and redundant multipliers can be zero. This is an existence formula at the same $U$. The economical certificate checks $Z$ directly.

### 4.1 Sparse RDLB-LDL with the shell removed

`reduced.py` minimizes $D(y)-\mu\log\det H$ in field coordinates. Set $x_*=-H^{-1}g$, $r=Ax_*-b$, $q=r-sx_*$. The gradient consists of the real and imaginary parts of
$$
 -\bar r\odot q - \mu\operatorname{diag}((A-sI)H^{-1}A^\dagger).
$$
The initial $d_i=i/s$ has $H\succ0$ here. In polarization coordinates its field block is $\operatorname{Im}(s)I/|s|^2+(G_{DD}-G_{DD}^\dagger)/(2i)$. The second term is PSD by $\operatorname{Im}_H G=-G^\dagger(\operatorname{Im}_H L_b)G\succeq0$, where $\operatorname{Im}_H V=(V-V^\dagger)/(2i)$. The field version follows by congruence.

Only the design perimeter couples to the shell. Its dense Schur block has order $O(N)$ and the other rows retain local stencils. The solver uses a two-cell nested-dissection separator on the interior, putting the perimeter last. It factors one complex Hermitian $H$ by sparse $LDL^\dagger$ and uses Takahashi selected inversion on the fill pattern. The support of each row product is contained in that pattern. The C routines assemble the matrix and contract the selected entries by column, without storing a dense derivative tensor. The iterative storage is proportional to the factor nonzeros, the original matrix pattern, and $m$ times a fixed L-BFGS history length. Elimination still creates fill. This method avoids a decomposition into separately constrained small PSD cones.

The fixed schedule starts at $\mu=0.05$, decreases by a factor of five down to $10^{-4}/m$, and warm-starts the multipliers. L-BFGS keeps 60 pairs, resetting them at each stage. The stage gradient threshold is $\max(2\cdot10^{-5},0.01\mu)$ with up to 1,000 iterations and backtracking. The schedule only proposes candidates. The recorded gradient and internal gap are diagnostics. At $N=12$ the last stage hit its cap. We use the independent objective check there too.

### 4.2 Exactly reduced Clarabel

`reduced.py` forms the affine slack before passing it to Clarabel 0.11.1. For either coordinate choice the real PSD constraint has order $2m+1$ instead of $2n+1$. Realify $H$ as the block matrix with rows $(\operatorname{Re}H,-\operatorname{Im}H)$ and $(\operatorname{Im}H,\operatorname{Re}H)$, stack the real and imaginary parts of $g$, and keep one last real coordinate. A common phase makes any homogeneous coordinate real without changing the quadratic form. The code packs the upper triangle by columns, scaling off-diagonal entries by $\sqrt2$.

We enable [Clarabel's chordal decomposition](https://clarabel.org/stable/user_guide_chordal/) with compact storage and set absolute gap, relative gap and feasibility tolerances to $10^{-6}$. The polarization baseline uses `clique_graph`. Its dense Green coupling leaves a single cone. The separate design-field baseline uses the same sparse operators as RDLB-LDL, with merging disabled so the decomposition is visible when available. Section 6 distinguishes those cases. We check the returned multipliers for both baselines. The raw Clarabel cost alone need not be an upper bound.

## 5. Verifying feasibility and true objective error

### 5.1 Upper witness

Each new solver log contains $N$, the entire $y$ and a checked $U$. `verify.py` treats the saved binary64 entries as exact dyadic numbers. It uses 192-bit Arb/Acb ball arithmetic from [python-flint](https://python-flint.readthedocs.io/en/latest/acb_mat.html) and rebuilds the specified stencil from $\pi$ and rational parameters including $\operatorname{Im}\chi_c=1/5$. No floating-point matrix assembled by a solver is trusted.

Complex symmetric elimination of the shell in the augmented background matrix with last column $(-\xi,0)^T$ gives $[A,-b;-b^T,-a]$. Further elimination gives the negative vacuum response at the source as the final scalar. Each required background pivot excludes zero, and the interval for $P$ is positive. The checker assembles the upper triangle of $Z(0,y)$ using field coordinates and performs Hermitian elimination. Each of its first $m$ real pivots must have a strictly positive lower endpoint. The last pivot encloses $-D(y)$. The checker rounds its negation upward, then checks that adding the resulting $U$ makes this last pivot strictly positive. An inconclusive test is a failure. The same procedure and precision apply to every solver.

### 5.2 Feasible moments for the lower side

We use an independent **dense reference** to assess accuracy. `reference.py` solves small polarization-coordinate dual barriers by Newton steps on the entire augmented slack, including $U$. It reduces $\mu$ down to $10^{-10}$ and uses projected $\mu Z^{-1}$ to propose a Hermitian second moment $T_z$. The construction is heuristic. Feasibility follows from the following separate check, not the Newton residual.

For the candidate lifted matrix $Y_z=[T_z,\eta;\eta^\dagger,1]$ the exact constraints are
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

### 6.1 Fixed settings and common acceptance criterion

All runs use the Section 1 instances. Each worker is a fresh Linux process pinned to one logical CPU on an AMD EPYC 7302. BLAS, OpenMP, Rayon, Clarabel and FLINT use one thread. CPU seconds are process time. Wall seconds include descheduling on a shared machine, which varied substantially between runs. We use CPU time for the ratios and also give elapsed time. Peak resident set size is Linux `ru_maxrss` divided by 1024 in **MiB**, including imports and verification. We make no subtraction for an estimated interpreter baseline.

Both clocks start after identical imports and before building the physical instance. Totals include the vacuum normalization, elimination, matrix construction, solver setup, optimization and the complete Section 5.1 upper check. “Check CPU” is the included verification component. They exclude Python startup, file output and the separate reference calculation. For $N=2$ through 6 we give component-wise medians of three fresh runs after one pilot for each main method. The remaining sizes and the separate field check are single runs. The logs include the individual times, memory measurements, raw costs and multipliers. Repeated candidates on the same schedule gave identical verified endpoints.

Every reported success uses the same $10^{-4}$ true relative error criterion, checked **after** solving. “Excess cap” is $U/L_*-1$ rounded up. The $U$ columns round upward to ten decimal places. The caps use the original full-precision endpoints.

**Sparse field solver, fixed schedule.** Factor counts include the diagonal of the lower triangular factor.

<!-- TABLE:fixed -->

| $N$ | nnz($L$) | Steps | Sparse $U$ | Excess cap | CPU | Check CPU | Wall | MiB |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 10 | 77 | 1.0000001324 | 1.324e-7 | 0.076 | 0.014 | 0.421 | 76.7 |
| 3 | 45 | 270 | 3.0460713747 | 3.652e-6 | 0.175 | 0.025 | 0.887 | 75.9 |
| 4 | 136 | 507 | 2.5740673539 | 2.438e-6 | 0.290 | 0.040 | 1.324 | 76.6 |
| 5 | 321 | 792 | 2.6485375168 | 3.031e-6 | 0.499 | 0.068 | 2.354 | 76.5 |
| 6 | 634 | 1544 | 3.4491619493 | 1.617e-6 | 1.116 | 0.105 | 5.942 | 77.2 |
| 8 | 1726 | 4433 | 5.5742644858 | 8.471e-7 | 5.390 | 0.241 | 22.503 | 77.6 |
| 12 | 6929 | 5866 | 5.4287912188 | 2.112e-6 | 22.609 | 0.761 | 96.505 | 78.6 |

<!-- END:fixed -->

**Clarabel with the shell eliminated in polarization coordinates.** The cone order is $2m+1$. For example, the $N=6$ raw cost falls below the reference interval. Recomputing $U$ at the returned $y$ corrects the small infeasibility of that scalar.

<!-- TABLE:polar -->

| $N$ | PSD order | Raw cost | Clarabel $U$ | Excess cap | CPU | Check CPU | Wall | MiB |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 9 | 1.0000000129 | 1.0000000258 | 2.572e-8 | 0.021 | 0.012 | 0.079 | 78.1 |
| 3 | 19 | 3.0460601286 | 3.0460637289 | 1.142e-6 | 0.102 | 0.024 | 0.500 | 78.6 |
| 4 | 33 | 2.5740613020 | 2.5740616881 | 2.367e-7 | 0.278 | 0.042 | 1.399 | 91.5 |
| 5 | 51 | 2.6485297108 | 2.6485302361 | 2.814e-7 | 1.492 | 0.067 | 7.274 | 165.2 |
| 6 | 73 | 3.4491561962 | 3.4491573455 | 2.820e-7 | 9.510 | 0.108 | 50.238 | 442.1 |

<!-- END:polar -->

As a sensitivity check we also ran this reduced Clarabel model once per size at a nominal $10^{-4}$. Despite a `Solved` status at $N=6$, the actual excess there exceeds $2.18\times10^{-4}$. This is why we retain the tighter Clarabel setting across sizes.

<!-- TABLE:loose -->
<!-- END:loose -->

### 6.2 Matching the achieved errors more closely

A common tolerance can still leave one solver substantially more accurate. We also compare with the same Clarabel runs after calibrating the final sparse barrier parameter by size. For this **retrospective** comparison only, `match.py` takes the ratio of the two pilot excesses above the reference midpoint (Clarabel divided by sparse), multiplies the default final $\mu$ by that ratio and rounds to four significant figures. The vacuum case $N=2$ is sensitive to the gradient threshold. There we use a tighter threshold $\max(2\cdot10^{-8},0.01\mu)$ and choose the closest excess from five pilot barrier endpoints near $1.08\times 10^{-5}$ (see `data/study/vacuum_pilots.json`). Calibration uses no timing measurements. The three new sparse runs start from the original strict initialization. The pilot and dense reference costs are excluded from these timings. This experiment compares cost at similar error and does not predict the correct barrier parameter on unseen grids.

Here both ratios are the polarization Clarabel median from Section 6.1 divided by the corresponding calibrated sparse median. A CPU ratio below one favors Clarabel.

<!-- TABLE:matched -->

| $N$ | Final $\mu$ | Sparse $U$ | Excess cap | CPU | Wall | MiB | CPU ratio | RSS ratio |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1.08e-05 | 1.0000000259 | 2.582e-8 | 0.085 | 0.525 | 75.6 | 0.25 | 1.03 |
| 3 | 3.473e-06 | 3.0460637361 | 1.144e-6 | 0.174 | 0.668 | 75.3 | 0.59 | 1.04 |
| 4 | 6.059e-07 | 2.5740616916 | 2.380e-7 | 0.335 | 1.300 | 76.7 | 0.83 | 1.19 |
| 5 | 3.708e-07 | 2.6485302438 | 2.843e-7 | 0.587 | 2.335 | 77.0 | 2.54 | 2.15 |
| 6 | 4.836e-07 | 3.4491573565 | 2.852e-7 | 1.200 | 4.870 | 76.8 | 7.93 | 5.76 |

<!-- END:matched -->

At $N=2,3,4,5,6$ the achieved relative excesses agree within 1.2% **of one another**. For two checked endpoints $U_S,U_C$ the fractional mismatch of the excesses is bounded by $|U_S-U_C|/(U_C-R_*)$. We use that test even when the reference interval is very narrow. At $N=2,3,4$ Clarabel uses fewer CPU seconds. At $N=5,6$ the sparse run uses fewer, by factors of about 2.54 and 7.93. At $N=4$ the wall-time ordering is reversed, a reason to avoid inferring a universal crossover. The peak memory difference is small at the smallest sizes and increases to about 5.76-fold at $N=6$.

### 6.3 A genuinely decomposed baseline

The polarization model is a strong reduced baseline, but enabling chordal decomposition did not split its dense cone. To also compare with **active** chordal decomposition we pass the design-field model to Clarabel with `merge=none`, keeping compact storage. The block counts are taken from the solver log in `data/field.log`. In a separate $N=6$ test with `clique_graph`, the field formulation returned `NumericalError`. That failed run supplies no bound or speed comparison. We use the faster polarization baseline for the ratios in Section 6.2.

<!-- TABLE:field -->

| $N$ | PSD blocks | Clarabel $U$ | Excess cap | CPU | Wall | MiB |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 2 | 1.0000000476 | 4.760e-8 | 0.025 | 0.141 | 78.9 |
| 3 | 2 | 3.0460620804 | 6.003e-7 | 0.151 | 0.799 | 81.5 |
| 4 | 2 | 2.5740616751 | 2.316e-7 | 0.828 | 5.246 | 107.7 |
| 5 | 4 | 2.6485302595 | 2.903e-7 | 5.005 | 34.667 | 250.8 |
| 6 | 10 | 3.4491582937 | 5.569e-7 | 33.615 | 226.671 | 683.6 |

<!-- END:field -->

The posted **32.7–71.9×** time and **5.4–30.9×** total peak RSS ratios concerned only the original **uncompressed** chordal model at nominal $10^{-6}$ versus the old finite-penalty method at nominal $10^{-4}$. They also used Clarabel's optimization time against the sparse total. The archived upper estimates of both methods miss the common objective target at $N=3,4,5,6$. Those ratios do not measure time or memory at matched accuracy. We withdraw the incremental-RSS ratios and any general speedup claim.

![Verified objective excess, processor time and peak memory](scaling_plots.png)

### 6.4 Cost of establishing accuracy

The upper certificate travels with each solver output. The independent primal check and reference construction make a separate, **dense** benchmark. Their combined reference-worker costs, including checking both endpoints, are below. For an end-to-end audit from scratch these costs must also be accounted for. They can be shared across all solvers on one grid.

<!-- TABLE:ref -->

| $N$ | CPU | Wall | MiB |
| ---: | ---: | ---: | ---: |
| 2 | 0.135 | 0.396 | 82.7 |
| 3 | 0.154 | 0.600 | 86.6 |
| 4 | 0.250 | 1.078 | 90.4 |
| 5 | 0.401 | 1.373 | 96.1 |
| 6 | 0.720 | 2.752 | 104.6 |
| 8 | 1.821 | 6.435 | 128.4 |
| 12 | 10.979 | 41.777 | 214.8 |

<!-- END:ref -->

For example, at $N=12$ the verified sparse upper bound uses under 80 MiB in its run, while constructing and checking the reference takes about 215 MiB. The latter cost prevents interpreting this as a low-memory procedure that autonomously detects the requested accuracy.

### 6.5 What the factor counts measure

Small process RSS differences can hide the actual sparse storage. At $N=2,3,4$ even the reduced factor pattern is dense. The $N=12$ factor has 6,929 entries and maximum column length 71. A symbolic check (`fill.py`, `data/fill.json`) continues the same ordering without optimizing. At $N=16,32,64$ the counts are 16,546, 123,130 and 771,786, with maximum columns 99, 211 and 435. At $N=64$ the complex factor and selected inverse plus 32-bit row indices alone take $36\times771786/2^{20}\simeq26.5$ MiB. This excludes other workspace and supplies no evidence of convergence at these sizes.

## 7. Reproduction and limitations

The upper witnesses and the second moments for the lower checks are included. From this folder, `python3 -I -S -B portable.py --N 5` verifies one instance without dependencies. Omit `--N 5` for all sizes. After installing the packages in `requirements.txt`, the following also check the recorded witnesses, summaries and tables without compiling C or running either optimizer.

```sh
python3 -B replay.py --compact
python3 -B analyze_and_plot.py --check
```

For a quick single-size check use `python3 -B replay.py --N 5`. To rebuild the numerical experiments, see [the reproduction instructions](README.md). `validation.py` compares the two reductions against the full finite-difference equations, checks real cone packing, compares sparse assembly, inverse contractions and gradient against dense operations and finite differences, enumerates the 16 binary $N=2$ designs and tests rejection of invalid primal and dual witnesses.

This remains a **partial** answer to PC-005025. Both sides of the grid grow, but the matched comparison covers small instances. The supplied upper check uses sparse elimination and growing fronts. It gives no a priori guarantee of convergence or of sufficient interval precision at larger sizes. A practical low-memory way to decide objective accuracy without a separate dense reference, scaling past these grids, and performance for lossless or high-contrast media and full-vector 3D Maxwell remain open here. No accuracy conclusion is drawn from the old scalar 3D or factorization-free trials.

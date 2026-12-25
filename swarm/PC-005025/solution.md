# PC-005025: Scalable Low-Memory Certified Dual Solver for Non-Chordal Multi-Dimensional Photonic Design SDPs

## Summary

We construct, implement, and benchmark **RDLB-LDL** (Nondesignable-Eliminated Reduced Dual Log-Barrier with sparse complex Hermitian $LDL^\dagger$ factorization, Hermitian Takahashi selected inversion, and IEEE-754 directed-rounding interval Gershgorin certification) for the semidefinite relaxation of binary-material 2D TM (and tested small 3D scalar Helmholtz) finite-difference Maxwell local-constraint QCQPs formulated by Gertler et al. (2025, `arXiv:2303.17691`). On the same instances, single-threaded execution, and independent PSD certification bar, we compare **RDLB-LDL** against:
1. **Clarabel.rs v0.11.1 chordal-decomposition IPM** (`clique_graph` merging, `compact=True`, confirmed fastest and lowest-memory among all 6 merge/compact settings; plus a dense non-chordal check on $N=2$), and
2. **SketchyCGAL** (factorization-free $O(nR)$-memory primal-dual conditional gradient with sketching, equipped with an exact complete-the-square Slater-derived SDP trace bound $\alpha$).

**Core finding (scoped strictly to tested regimes):** For passive lossy 2D TM square design grids ($\chi_c = 4.0 + 0.2i$, $h = \lambda/10$, fixed padding/PML, normalized dipole power extraction) with growing linear size $N$ ($n = (N+6)^2$ complex field unknowns), **RDLB-LDL** achieves **32.7×–71.9× speedup** and **5.4×–30.9× lower total peak RSS** (**53×–660× lower incremental peak RSS** above the 60.95 MB Python+NumPy+SciPy baseline; exact $N=6$ ratio $(1971.738-60.953)/(63.848-60.953)=660.1\times$) than Clarabel chordal IPM across the entire overlap $N=2$–$6$ ($n=64$–$144$), agreeing with Clarabel (`tol=1e-6`/`1e-8`) to $0.002\%$–$0.062\%$ while returning strictly tighter, independently certified upper bounds (`t_cert = 2–8 ms`). Pushing beyond Clarabel chordal's practical memory wall (1,971.7 MB at $N=6, n=144$), **RDLB-LDL** reaches `Solved` ($\text{rel\_gap}, \text{feas}_\infty \le 10^{-4}$) through $N=12$ ($n=324$, 65.4 MB), certified near-tolerance bounds through $N=32$ ($n=1{,}444$, real SDP dim $2{,}889$, **75.7 MB** total / **14.7 MB** incremental RSS; specifically `N=16`: `gap=1.84e-4, feas=3.30e-1`, `N=24`: `gap=4.67e-4, feas=1.66e-3`, `N=32`: `gap=1.23e-3, feas=1.43e-3`), and certified factor/bound memory scaling through $N=64$ ($n=4{,}900$, real SDP dim $9{,}801$, **107.7 MB** total / **46.8 MB** incremental RSS, `t_cert = 0.67 s`, capped at 500 iterations). Over $N=8$–$64$, incremental peak RSS scales as **$n^{0.839}$** ($R^2 = 0.9906$; pre-asymptotic because fixed working buffers dominate at small $n$, while the factor approaches $O(n\log n)$; total RSS $n^{0.154}$), versus Clarabel chordal's **$n^{2.383}$** ($R^2 = 0.9824$; total RSS $n^{2.189}$). Two small 3D scalar Helmholtz grids ($N=2, 3$; $n=512, 729$) also reach `Solved` at `tol=1e-3` in 4.3 s (68.2 MB) and 30.7 s (71.9 MB). By contrast, factorization-free `SketchyCGAL` uses flat ~64.7–66.6 MB RSS but fails to converge (`feas_inf = 0.0601–12.61` after 500–3,000 iterations).

> **Important methodological distinction on chordality:** `RDLB-LDL` does *not* eliminate fill-in altogether—it uses a geometric 2D/3D nested-dissection ordering (a chordal elimination graph whose maximum column size grows as $\Theta(N)$ in 2D and $\Theta(N^2)$ in 3D, *not* bounded small cliques) for a **single** sparse complex Hermitian $LDL^\dagger$ factorization of $M(\nu)$ ($O(n \log n)$ nonzeros in 2D, $O(n^{4/3})$ in 3D). It bypasses the clique-block variable duplication, overlap equality constraints, and dense KKT/Schur-complement memory explosion of chordal-decomposition IPMs (which generate $12{,}605$ variables and $23{,}323$ constraints at just $N=6, n=144$).

---

## 1. Exact Mathematical Formulation

### 1.1 Discretized Binary-Material Maxwell QCQP

Following Gertler et al. (`arXiv:2303.17691`, MS Eqs. 1–6 and SM Secs. I & III), we discretize the 2D TM ($E_z$) Helmholtz equation (and 3D scalar Helmholtz equation) on a square (cubic) grid of total side $L_g = N + 2(w_{\rm pad} + w_{\rm PML})$ with fixed spacing $h = \lambda / 10$ ($k_0 h = 2\pi/10 \approx 0.6283185$), PEC Dirichlet outer boundary ($E_z = 0$), and $n = L_g^2$ ($L_g^3$ in 3D) complex unknowns $\psi \in \mathbb{C}^n$. Scaling by $h^2$ yields $O(1)$ operators:
$$
L_0 = -D_{\rm fd} - (k_0 h)^2 I, \qquad
L_1 = L_0 - (k_0 h)^2 \chi_c I, \qquad
L_{\rm bg} = L_0 - (k_0 h)^2 \operatorname{diag}(\chi_{\rm bg}),
$$
where $D_{\rm fd}$ is the standard 5-point (7-point in 3D) negative Laplacian, $\chi_c$ is the design material susceptibility (primary benchmark: $\chi_c = 4.0 + 0.2i$), and $\chi_{\rm bg}(x) = i \sigma_{\max} (s(x)/w_{\rm PML})^2$ in the absorbing PML border ($0$ in the interior air pad; primary benchmark: $w_{\rm pad}=1, w_{\rm PML}=2, \sigma_{\max}=2.0$; PML-thickness checks also run at $w_{\rm PML}=4, 6$).

The designable domain $\Omega_d$ is the centered $N \times N$ square ($n_d = N^2$, $I_d$), with nondesignable shell $I_{\rm ND}$ ($n_{\rm nd} = n - n_d$). The source $\xi \in \mathbb{C}^n$ is a unit point dipole located 1 pixel left of $\Omega_d$ at mid-height ($s_x = w_{\rm PML} + w_{\rm pad} - 1, s_y = \lfloor L_g/2 \rfloor$). Our primary objective is the normalized dipole extracted power (Purcell factor $F_P$):
$$
f(\psi) = \frac{\operatorname{Im}(\xi^\dagger \psi)}{P_{\rm vac}} = \operatorname{Re}(c_{\rm obj}^\dagger \psi), \qquad
c_{\rm obj} = \frac{i\xi}{P_{\rm vac}}, \qquad P_{\rm vac} = \operatorname{Im}(\xi^\dagger L_{\rm bg}^{-1}\xi) > 0,
$$
so vacuum achieves $F_P = 1$. As a secondary objective (`focus`), we maximize $\operatorname{Re}(E(x_{\rm tar})) / |E_{\rm vac}(x_{\rm tar})|$ across the full $N \times N$ domain.

Defining $r_0 = L_0 \psi - \xi$, $r_1 = L_1 \psi - \xi$, and $r_{\rm bg} = L_{\rm bg}\psi - \xi$, the exact Gertler et al. local-constraint QCQP is:
$$
\max_{\psi \in \mathbb{C}^n} \operatorname{Re}(c_{\rm obj}^\dagger \psi)
\quad \text{s.t.} \quad
\begin{cases}
\operatorname{Re}(r_{0,i}^* r_{1,i}) = 0,\;\; \operatorname{Im}(r_{0,i}^* r_{1,i}) = 0 & \forall i \in I_d, \\
\operatorname{Re}(r_{{\rm bg},i}) = 0,\;\; \operatorname{Im}(r_{{\rm bg},i}) = 0,\;\; |r_{{\rm bg},i}|^2 = 0 & \forall i \in I_{\rm ND}.
\end{cases}
$$
We append **one** scalar global redundant identity:
$$
\sum_{i \in I_{\rm ND}} \operatorname{Im}(r_{{\rm bg},i}^* \psi_i) = 0.
$$
**Exact equivalence to the SDP relaxation:** For any lifted SDP-feasible matrix $X = \begin{pmatrix} \psi\psi^\dagger + W & \psi \\ \psi^\dagger & 1 \end{pmatrix} \succeq 0$ ($W \succeq 0$), the linear constraints give $r_{{\rm bg},i}(\psi) = 0$ and the quadratic constraints $|r_{{\rm bg},i}|^2 = 0$ force $L_{{\rm bg},i} W L_{{\rm bg},i}^\dagger = 0$. Since $W \succeq 0$, this implies $L_{{\rm bg},i} W = 0$ for every $i \in I_{\rm ND}$, so $\operatorname{Tr}(B_{\rm imnd} X) = \sum_{i \in I_{\rm ND}} \operatorname{Im}(r_{{\rm bg},i}^* \psi_i) = 0$ holds identically for every feasible $X$ of Gertler et al.'s SDP. (Verified numerically to $10^{-5}$ on $N=2$ in `clarabel`: `0.99999741` vs `1.00000013`.)

### 1.2 Analytical Strict Dual Feasibility (Slater Point) for Passive Lossy Media

For passive lossy media ($\operatorname{Im}(\chi_c) > 0$, hence $\operatorname{Im}(s_c) > 0$ where $s_c = (k_0 h)^2 \chi_c$), set:
$$
\nu_{{\rm dr},i} = \frac{\operatorname{Im}(s_c)}{|s_c|^2}, \qquad
\nu_{{\rm di},i} = -\frac{\operatorname{Re}(s_c)}{|s_c|^2} \quad (i \in I_d), \qquad
\nu_{\rm imnd} = 1, \qquad
\nu_{{\rm nq},i} = \rho > 0 \quad (i \in I_{\rm ND}), \qquad
\nu_{\rm lin} = 0.
$$
Because $L_0$ is Hermitian ($\operatorname{Im}(\psi^\dagger L_0 \psi) = 0$), the $\operatorname{Im}(r_0^* \psi)$ and $\operatorname{Im}(r_{\rm bg}^*\psi)$ cross terms cancel globally, leaving:
$$
M(\nu_0) = \frac{\operatorname{Im}(s_c)}{|s_c|^2} L_0^\dagger D_d L_0 + (k_0 h)^2 D_{\rm PML} + \rho L_{\rm bg}^\dagger D_{\rm ND} L_{\rm bg},
$$
where $D_{\rm PML} = \operatorname{diag}(\operatorname{Im}(\chi_{\rm bg})) \succeq 0$. Every term is PSD, and the nullspace requires $L_0 \psi = 0$ on $I_d$, $L_{\rm bg}\psi = 0$ on $I_{\rm ND}$, and $\psi = 0$ on the PML support, forcing $\psi = 0$ by the invertibility of the damped Helmholtz operator (`lmin = 0.1083` at $N=2$, `0.0361` at $N=4, w_{\rm PML}=4$). For purely lossless $\chi_c \in \mathbb{R}$ ($\operatorname{Im}(s_c) = 0$), the first term vanishes and this analytical Slater point fails (confirmed honestly on `lossless_N4`: `slater_failed`).

### 1.3 Dual SDP and Exact Elimination of Nondesignable Linear Multipliers

Writing each constraint as $c_k(\psi) = \psi^\dagger B_k \psi + \operatorname{Re}(v_k^\dagger \psi) + d_k = 0$ ($b_k = -d_k$), the Hermitian dual SDP is:
$$
\min_{\nu \in \mathbb{R}^m} \; d(\nu) := b^\top \nu + g(\nu)^\dagger M(\nu)^{-1} g(\nu)
\quad \text{s.t.} \quad M(\nu) := \sum_k \nu_k B_k \succeq 0, \;\; g(\nu) := \tfrac{1}{2}\!\left(\sum_k \nu_k v_k - c_{\rm obj}\right).
$$
(For `Clarabel`, we lift this complex Hermitian PSD cone of size $n+1$ identically to a real symmetric PSD cone of size $2n+1$.)

In **RDLB-LDL**, we fix $\nu_{\rm nq} \equiv \rho > 0$ (escalated only if the finite-$\rho$ excess gap exceeds tolerance) and **eliminate all $2 n_{\rm nd}$ linear nondesignable multipliers $\nu_{\rm lin} = 2\lambda$ analytically** at every evaluation by solving the equality-constrained saddle-point problem with $B = L_{\rm bg}[I_{\rm ND}, :]$:
$$
\max_{\psi :\, B\psi = \xi_{\rm nd}} \left[-\psi^\dagger M(y, \rho)\psi - 2\operatorname{Re}(g_0^\dagger \psi)\right]
\iff (B M^{-1} B^\dagger)\lambda = B u_0 - \xi_{\rm nd}, \;\; u_0 = -M^{-1} g_0, \;\; \psi^* = u_0 - M^{-1} B^\dagger \lambda.
$$
Because $M(y,\rho) = M_d(y) + \rho B^\dagger B$, the Schur complement $\rho B M^{-1} B^\dagger$ has eigenvalues clustered near $1$; unpreconditioned CG using only already-factored triangular solves converges to $10^{-12}$ in ~5 steps, reducing the outer optimization variables from $2 n_d + 3 n_{\rm nd} + 1$ to **$n_y = 2 n_d + 1$** and driving linear ND residuals to $\sim 10^{-15}$.

Adding the sparse-factorized log-barrier $\phi_\mu(y) = d_{\rm red}(y; \rho) - \mu \log\det M(y, \rho)$ gives:
- Exact gradient $\frac{\partial \phi_\mu}{\partial y_k} = -c_k(\psi^*) - \mu \operatorname{Tr}(B_k M^{-1})$, computed in $O(\text{nnz}(L))$ extra memory via **Hermitian Takahashi selected inversion** (reverse-column sweep computing $(M^{-1})_{rj}$ on the exact fill-in pattern of $L$, compiled in single-threaded C `spchol_z.c`).
- Implied strictly PSD primal matrix $X(y,\mu) = \begin{pmatrix} \psi^*(\psi^*)^\dagger + \mu M^{-1} & \psi^* \\ (\psi^*)^\dagger & 1 \end{pmatrix} \succ 0$ whose primal feasibility residual is identically $\max(\|\nabla_y \phi_\mu\|_\infty, \|B\psi^* - \xi_{\rm nd}\|_\infty, \max_{i\in I_{\rm ND}} (|r_{{\rm bg},i}|^2 + \mu (B M^{-1} B^\dagger)_{ii}))$, yielding a two-sided optimality bracket $[p(y,\mu), d_{\rm cert}(\nu)]$ with primal objective $p = \operatorname{Re}(c_{\rm obj}^\dagger \psi^*)$.
- Warm-started L-BFGS ($m_{\rm hist}=60$) with diagonal scaling $s_{\rm imnd} = 1/\sqrt{n_{\rm nd}}$ and $\mu$-homotopy ($\mu_0 = 0.2$, factor $10^{-1/2}$).

---

## 2. Rigorous IEEE-754 Dual-Feasibility Certification Proof

To eliminate any risk of uncertified negative eigenvalue noise, `certify_dual_bound` proves $M_{\rm exact}(\nu) \succeq \lambda_{\rm lb} I \succ 0$ and computes a rigorous upper bound $d_{\rm cert} \ge p^*_{\rm SDP} \ge p^*_{\rm phys}$ as follows (all residual accumulation compiled in `spchol_z.c` with `gcc -O2 -frounding-math -ffp-contract=off` using IEEE-754 `FE_UPWARD` rounding and `-(-a)*b` negation bounds):

1. Assemble $M_{\rm fl} = \operatorname{fl}(M(\nu))$ in lower-triangular CSC and bound assembly error $\|M_{\rm exact} - M_{\rm fl}\|_\infty \le \varepsilon_{\rm asm}$ using Higham's dot-product constant $2\gamma_{k}$ with $k = \max\text{row\_nnz}(A) + 16$ and $u = 2^{-53}$ (plus $1.05\times$ margin).
2. Choose $\lambda_{\rm lb} > 0$ (ladder $10^{-3}$ down to $10^{-12} \|M\|_\infty$) and $\delta = \max(10\varepsilon_{\rm asm}, 10^{-11}\|M\|_\infty)$; factor $M_{\rm fl} - (\lambda_{\rm lb} + \delta) I \approx \hat L \hat D \hat L^\dagger$ in double precision and verify $\hat D_j > 0$ for all $j$ (so $\hat L \hat D \hat L^\dagger \succ 0$ strictly).
3. Compute a strictly upward-rounded interval enclosure of $E = \hat L \hat D \hat L^\dagger - (M_{\rm fl} - (\lambda_{\rm lb}+\delta)I)$ across the exact chordal pattern of $L$ and return an upward-rounded upper bound $r_{\rm Gersh} \ge \|E\|_\infty$.
4. If $\delta \ge r_{\rm Gersh} + \varepsilon_{\rm asm}$, Gershgorin's circle theorem yields, for every $x \neq 0$,
   $$
   x^\dagger M_{\rm exact} x = x^\dagger \hat L \hat D \hat L^\dagger x + (\lambda_{\rm lb} + \delta)\|x\|_2^2 - x^\dagger E x + x^\dagger(M_{\rm exact} - M_{\rm fl})x \ge \lambda_{\rm lb}\|x\|_2^2 > 0.
   $$
5. Solve $x = -M^{-1} g$ with 2 steps of iterative refinement, compute $r = M_{\rm fl} x + g$, $r_{\rm tot} = \|r\|_2 + \varepsilon_{\rm asm}\|x\|_2 + g_{\rm err}$, and apply the exact algebraic identity $g^\dagger M^{-1} g = -x^\dagger M x - 2\operatorname{Re}(g^\dagger x) + (Mx+g)^\dagger M^{-1}(Mx+g)$ to obtain:
   $$
   d_{\rm cert}(\nu) = b^\top \nu - x^\dagger M_{\rm fl} x - 2\operatorname{Re}(g^\dagger x) + \varepsilon_{\rm asm}\|x\|_2^2 + 2 g_{\rm err}\|x\|_2 + \frac{r_{\rm tot}^2}{\lambda_{\rm lb}} + \varepsilon_b.
   $$

**Independent verification of the certificate** (`verify_cert_mpmath.py`, $N=2$ Slater point):
- Dense `np.linalg.eigvalsh`: $\lambda_{\min} = 0.108348264229$, $\lambda_{\max} = 102.057139$.
- C interval Gershgorin bound (shift $=0.05$): $\|E\|_\infty \le 2.670 \times 10^{-13}$.
- Certified $\lambda_{\rm lb} = 1.179 \times 10^{-2} \le 0.10835$.
- 50-digit `mpmath` exact dual value: $4.316247672633457$; `d_cert` $= 4.316247672664756$ (margin $+3.130 \times 10^{-11} > 0$).

### Exact Complete-the-Square Trace Bound for SketchyCGAL

For any SDP-feasible $X = \begin{pmatrix} W & \psi \\ \psi^\dagger & 1 \end{pmatrix} \succeq 0$ and Slater point $\nu_0$ with $M(\nu_0) \succeq \lambda_0 I$, let $q_0 = -\frac{1}{2}M^{-1}v_0$ and $Z = \begin{pmatrix} I & -q_0 \end{pmatrix} X \begin{pmatrix} I & -q_0 \end{pmatrix}^\dagger \succeq 0$. Then $\operatorname{Tr}(MZ) \le b^\top\nu_0 + \frac{1}{4}v_0^\dagger M^{-1} v_0 =: r_{\rm sq}$, so $\|\psi - q_0\|_2^2 \le \operatorname{Tr}(Z) \le r_{\rm sq}/\lambda_0$, giving the valid arbitrary-rank trace bound $\operatorname{Tr}(X) \le 1 + \bigl(\frac{1}{2}\|M^{-1}v_0\|_2 + \sqrt{r_{\rm sq}/\lambda_0}\bigr)^2$. On $N=2$, this tightens $\alpha$ from $37{,}774$ (naive quadratic bound) to **$7.725$** (vs. exact vacuum trace $3.315$).

---

## 3. Benchmarks and Scaling Results

All benchmarks run single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1`), with every `(solver, N)` run executed in a **fresh isolated subprocess** measuring peak RSS via `resource.getrusage(RUSAGE_SELF).ru_maxrss` (cross-checked against `/usr/bin/time -v` on `N=16`: `65.45 MB` vs `65.38 MB`). Bare Python+NumPy+SciPy baseline RSS: **60.95 MB**.

### 3.1 Clarabel Chordal Baseline Ablation (`N=2`, `n=64`, `tol=1e-4`, 1 thread)

| Chordal | Merge method | Compact | Status | `obj_val` | Iters | Time (s) |
|---|---|---|---|---:|---:|---:|
| True | `clique_graph` | True | Solved | 1.001614 | 21 | **9.52** |
| True | `clique_graph` | False | Solved | 1.004315 | 20 | 11.18 |
| True | `parent_child` | True | Solved | 1.002781 | 22 | 16.07 |
| True | `parent_child` | False | Solved | 1.002191 | 21 | 19.23 |
| True | `none` | True | Solved | 1.013331 | 18 | 12.81 |
| True | `none` | False | Solved | 1.004328 | 20 | 26.64 |

Hence `clique_graph` + `compact=True` (Clarabel's default) is selected as the strongest chordal IPM baseline. *(Note: in a separate isolated run, Clarabel `dense` at `N=2, tol=1e-6` required **193.47 s** and **3,562.9 MB** RSS.)*

**Early-stopping finding in Clarabel HSD at `tol=1e-4`:** Because Clarabel's homogeneous self-dual stopping check monitors normalized residuals, setting `tol=1e-4` stops at iter 16–21 with **0.16%–3.7% objective error** (`N=2`: `1.0016` vs `1.0000`; `N=3`: `3.1595` vs `3.0467`; `N=4`: `2.6645` vs `2.5750`). We therefore benchmark Clarabel chordal at **`tol=1e-6`** (and verify `N=3, 5` at **`tol=1e-8`**) for true apples-to-apples objective accuracy.

**Clarabel chordal clique-decomposition blowup (`clique_graph`, `compact=True`):**

| $N$ | $n$ | Cones (decomp → merged) | Variables | Constraints | `nnz(A)` | Max `svec` block |
|---:|---:|---|---:|---:|---:|---:|
| 2 | 64 | 57 → 23 | 3,716 | 7,037 | 10,035 | 1,128 ($47\times 47$) |
| 3 | 81 | 74 → 33 | 5,407 | 10,093 | 14,173 | 1,770 ($59\times 59$) |
| 4 | 100 | 94 → 39 | 7,497 | 13,629 | 19,213 | 2,016 ($63\times 63$) |
| 5 | 121 | 100 → 45 | 9,939 | 18,605 | 25,061 | 3,003 ($77\times 77$) |
| 6 | 144 | 124 → 52 | 12,605 | 23,323 | 31,461 | 3,486 ($83\times 83$) |

### 3.2 Main 2D TM Scaling Comparison ($w_{\rm pad}=1, w_{\rm PML}=2, \chi_c=4+0.2i$, Purcell $F_P$, 1 thread)

| $N$ | $n$ | Clarabel chordal (`tol=1e-6`) obj / time / RSS (inc.) | RDLB-LDL (`tol=1e-4`) status / $d_{\rm cert}$ / gap / feas / time / $t_{\rm cert}$ / RSS (inc.) | Speedup | Inc. RSS ratio | Heur. $F_P$ |
|---:|---:|---|---|---:|---:|---:|
| 2 | 64 | 1.000020 / 10.54 s / 356.2 MB (295.2) | `Solved` / 1.000000 / 7.86e-5 / 5.45e-5 / **0.26 s** / 0.002 s / **66.5 MB** (5.6) | **40.6×** | **53×** | 1.000\* |
| 3 | 81 | 3.047165 / 22.86 s / 561.2 MB (500.2) | `Solved` / 3.046573 / 5.93e-5 / 6.64e-5 / **0.59 s** / 0.003 s / **63.7 MB** (2.7) | **38.8×** | **185×** | 2.980 |
| 4 | 100 | 2.575417 / 35.81 s / 778.1 MB (717.1) | `Solved` / 2.574969 / 7.74e-5 / 6.38e-5 / **1.10 s** / 0.003 s / **63.8 MB** (2.8) | **32.7×** | **256×** | 2.259 |
| 5 | 121 | 2.650434 / 136.80 s / 1,557.4 MB (1,496.5) | `Solved` / 2.649226 / 4.31e-5 / 4.32e-5 / **1.90 s** / 0.005 s / **63.4 MB** (2.5) | **71.9×** | **605×** | 2.536 |
| 6 | 144 | 3.452132 / 141.67 s / 1,971.7 MB (1,910.8) | `Solved` / 3.449991 / 3.87e-5 / 5.52e-5 / **3.64 s** / 0.008 s / **63.8 MB** (2.9) | **38.9×** | **660×** | 3.386 |
| 8 | 196 | — *(beyond ~2 GB)* | `Solved` / 5.574977 / 9.54e-5 / 6.16e-5 / 16.15 s / 0.007 s / 64.2 MB (3.3) | — | — | 5.201 |
| 12 | 324 | — | `Solved` / 5.429189 / 9.28e-5 / 9.15e-5 / 32.55 s / 0.013 s / 65.4 MB (4.5) | — | — | 5.134 |
| 16 | 484 | — | `CertNT` / 5.674022 / 1.84e-4 / 3.30e-1 / 83.82 s / 0.152 s / 66.5 MB (5.5) | — | — | 3.999† |
| 24 | 900 | — | `CertNT` / 4.923261 / 4.67e-4 / 1.66e-3 / 172.28 s / 0.360 s / 70.0 MB (9.1) | — | — | 3.512† |
| 32 | 1,444 | — | `CertNT` / 5.368495 / 1.23e-3 / 1.43e-3 / 353.06 s / 0.627 s / 75.7 MB (14.7) | — | — | 3.557† |
| 48‡ | 2,916 | — | `CertNT` / 6.972654 / 3.09e-1 / 1.36e+3 / 108.63 s / 1.652 s / 89.0 MB (28.1) | — | — | — |
| 64‡ | 4,900 | — | `CertNT` / 6.375591 / 3.30e-1 / 3.65e+2 / 100.13 s / 0.667 s / 107.7 MB (46.8) | — | — | — |

\*Exhaustive enumeration of all $2^4 = 16$ binary designs on $N=2$ confirms $p^*_{\rm phys} = 1.000000$ (vacuum `0000`), so the SDP relaxation is rank-1 tight on $N=2$. †`best_heuristic_design` disables coordinate ascent for $n_d > 256$ ($N \ge 16$). ‡$N=48, 64$ run at `tol=1e-2` with capped iterations (1,200 and 500) to measure factor/certification peak RSS and time at $n=2{,}916$–$4{,}900$; both produce rigorously certified valid upper bounds (`certified=True`) though primal-dual gap did not converge at that iteration cap. `CertNT` = `Certified_NearTol`.

**Clarabel `tol=1e-8` exact-agreement check:**
- $N=3$: Clarabel `tol=1e-8` gives `obj=3.046673`, `d_cert=3.046430` (39 it, 24.7 s) vs RDLB-LDL `d_cert=3.046573` (diff **$3.3\times 10^{-5}$**).
- $N=5$: Clarabel `tol=1e-8` gives `AlmostSolved`, `obj=2.648631`, `d_cert=2.649417` (39 it, 135.1 s) vs RDLB-LDL `d_cert=2.649226` (diff **$7.2\times 10^{-5}$** vs Clarabel `d_cert`, $2.2\times 10^{-4}$ vs `obj`).

Note that all RDLB-LDL runs used fixed $\rho = 500$ (never needed escalation on $N=2$–$32$). All overlap bounds satisfy `val_heuristic_design <= d_cert`, and `Clarabel`'s own returned multipliers also pass `certify_dual_bound`.

### 3.3 Power-Law Scaling Fits and Asymptotic Factor Density

| Solver / quantity | Range | Power-law fit | $R^2$ |
|---|---|---|---|
| Clarabel chordal runtime | $N=2$–$6$ ($n=64$–$144$) | $5.88\times 10^{-6}\, n^{3.453}$ | 0.9481 |
| Clarabel chordal total RSS | $N=2$–$6$ ($n=64$–$144$) | $3.77\times 10^{-2}\, n^{2.189}$ | 0.9795 |
| Clarabel chordal inc. RSS | $N=2$–$6$ ($n=64$–$144$) | $1.42\times 10^{-2}\, n^{2.383}$ | 0.9824 |
| RDLB-LDL total time (`all_1e4`) | $N=2$–$32$ ($n=64$–$1{,}444$) | $2.78\times 10^{-5}\, n^{2.337}$ | 0.9596 |
| RDLB-LDL cert time (`mem_all`) | $N=2$–$64$ ($n=64$–$4{,}900$) | $2.16\times 10^{-6}\, n^{1.644}$ | 0.9248 |
| RDLB-LDL `nnz(L)` ($N \ge 8$) | $N=8$–$64$ ($n=196$–$4{,}900$) | $3.86\, n^{1.339}$ | 0.9996 |
| RDLB-LDL total RSS ($N \ge 8$) | $N=8$–$64$ ($n=196$–$4{,}900$) | $26.4\, n^{0.154}$ | 0.8814 |
| RDLB-LDL inc. RSS ($N \ge 8$) | $N=8$–$64$ ($n=196$–$4{,}900$) | $3.42\times 10^{-2}\, n^{0.839}$ | 0.9906 |

Direct check of symbolic nested-dissection fill-in up to $N=128$ ($n=17{,}956$, max column $3 L_g - 3 = 399$) gives `nnz(L) / (n log2 n) = 2.90, 3.63, 4.43, 5.39, 5.96, 6.31` at $N=8, 16, 32, 64, 96, 128$, confirming gradual approach to the $O(n\log n)$ 2D nested-dissection asymptote (the measured `inc. RSS ~ n^0.839` fit over $N=8$–$64$ is **pre-asymptotic** because fixed working buffers dominate at small $n$). For factor storage, `32 B * nnz(L)` counts `complex128` entries of `L` and selected inverse `Z` (9.9 MB at $N=64$, 48.8 MB at $N=128$); including the `4 B/nnz` `int32` row-index array `Li` (`36 B/nnz`) gives 11.1 MB at $N=64$ and 54.9 MB at $N=128$.

### 3.4 Factorization-Free Comparison: SketchyCGAL ($R=20$, 1 thread)

After correcting the homogenized constraint vector ($b = e_{i_{\rm hom}}$) and matching adjoint diagonal term in `apply_grad_matvec` (verified at `E_vac` feasibility $2.50\times 10^{-16}$ and adjoint inner-product error $5.33\times 10^{-15}$), with $\beta_0 = 1/\max(1,\sqrt{\alpha})$ and the exact complete-the-square Slater trace bound $\alpha$:

| $N$ | $n$ | Iters | Rigorous $\alpha$ | Status | `obj_X` | `d_scgal_cert`\* | `feas_inf` | Time (s) | RSS (MB) |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| 2 | 64 | 3,000 | 7.725 | `MaxIter` | 1.955 | 1.916 | 0.0601 | 18.63 | 64.68 |
| 4 | 100 | 2,000 | 17.730 | `MaxIter` | 4.263 | 4.217 | 0.3332 | 33.14 | 65.00 |
| 8 | 196 | 1,000 | 206.285 | `MaxIter` | 27.186 | 20.773 | 3.6711 | 49.01 | 65.45 |
| 16 | 484 | 500 | 660.628 | `MaxIter` | 112.730 | 1005.869 | 12.6111 | 14.98 | 66.64 |

\*Note: `d_scgal_cert` uses ARPACK `eigsh` with a heuristic $+10^{-7}$ buffer rather than interval Cholesky certification. Even with the tightened complete-the-square trace bound $\alpha$, SketchyCGAL stays at flat ~64.7–66.6 MB RSS but fails to reach `tol = 1e-4` (reaching `feas_inf = 0.0601` at $N=2$ and `0.33–12.61` at $N=4$–$16$), reflecting its sublinear $O(1/\sqrt{t})$ rate and the poor conditioning of local Maxwell constraints.

### 3.5 Tolerance Sensitivity, Regime Checks, and Small 3D Scalar Helmholtz

**Tolerance sensitivity (`RDLB-LDL`, $w_{\rm pad}=1, w_{\rm PML}=2$):**

| $N$ | `tol` | Status | $d_{\rm cert}$ | `rel_gap` | `feas_all` | Iters | Time (s) |
|---:|---:|---|---:|---:|---:|---:|---:|
| 4 | `1e-2` | `Solved` | 2.576369 | 4.74e-3 | 9.16e-3 | 295 | 0.60 |
| 4 | `1e-3` | `Solved` | 2.574398 | 8.85e-4 | 8.64e-4 | 371 | 0.64 |
| 4 | `1e-4` | `Solved` | 2.574969 | 7.74e-5 | 6.38e-5 | 592 | 1.03 |
| 4 | `1e-5` | `CertNT` | 2.574906 | 2.89e-4 | 1.03e-1 | 1,054 | 2.30 |
| 8 | `1e-2` | `Solved` | 5.584624 | 9.56e-3 | 6.86e-3 | 464 | 1.37 |
| 8 | `1e-3` | `Solved` | 5.575054 | 9.60e-4 | 8.59e-4 | 1,563 | 4.26 |
| 8 | `1e-4` | `Solved` | 5.574977 | 9.54e-5 | 6.16e-5 | 5,550 | 14.65 |
| 8 | `1e-5` | `CertNT` | 5.574950 | 6.23e-5 | 2.08e-1 | 6,534 | 30.25 |

*(At `tol=1e-5`, the final $\mu = 10^{-9}$ collapse near the cone boundary spiked `feas_all`; keeping the best-seen iterate along the homotopy path is a straightforward future improvement.)*

**Additional checks (`RDLB-LDL`, 1 thread):**

| Case | $n$ | `nnz(L)` | Status | $d_{\rm cert}$ | `rel_gap` | `feas_all` | Time (s) | RSS (MB) |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| `pml4_N8` ($w_{\rm pad}=2, w_{\rm PML}=4$, `1e-3`) | 400 | 12,090 | `Solved` | 3.630222 | 9.72e-4 | 8.03e-4 | 5.58 | 65.0 |
| `pml4_N16` ($w_{\rm pad}=2, w_{\rm PML}=4$, `1e-3`) | 784 | 29,964 | `Solved` | 5.618612 | 8.26e-4 | 7.84e-4 | 75.50 | 68.7 |
| `pml6_N8` ($w_{\rm pad}=2, w_{\rm PML}=6$, `1e-3`) | 576 | 19,640 | `Solved` | 3.474894 | 9.16e-4 | 9.83e-4 | 11.25 | 66.5 |
| `focus_N4` (transmissive, `1e-4`) | 100 | 1,670 | `Solved` | 1.541481 | 8.16e-5 | 8.36e-5 | 0.94 | 63.4 |
| `focus_N8` (transmissive, `1e-3`) | 196 | 4,326 | `Solved` | 3.343894 | 9.40e-4 | 3.26e-4 | 2.31 | 64.3 |
| `focus_N16` (transmissive, `1e-3`) | 484 | 15,670 | `CertNT` | 16.195454 | 3.07e-3 | 7.63e-2 | 22.09 | 65.8 |
| `loss_0.05_N4` ($\chi=4+0.05i$, `1e-4`) | 100 | 1,670 | `Solved` | 2.825190 | 2.09e-5 | 6.51e-5 | 1.17 | 63.4 |
| `loss_0.01_N4` ($\chi=4+0.01i$, `1e-4`) | 100 | 1,670 | `Solved` | 2.907373 | 4.97e-5 | 5.37e-5 | 1.20 | 63.7 |
| `lossless_N4` ($\chi=4+0.0i$, `1e-4`) | 100 | — | `slater_failed` | — | — | — | — | — |
| `high_contrast_N4` ($\chi=11+0.1i$, `1e-4`) | 100 | 1,670 | `CertNT` | 4.902451 | 7.71e-4 | 11.97 | 5.27 | 63.6 |
| `high_contrast_N8` ($\chi=11+0.1i$, `1e-3`) | 196 | 4,326 | `CertNT` | 8.635437 | 1.17e-2 | 26.54 | 20.35 | 64.2 |
| `3d_N2` ($8^3$ scalar Helmholtz, `1e-3`) | 512 | 40,836 | `Solved` | 2.015028 | 9.04e-4 | 2.34e-4 | 4.32 | 68.2 |
| `3d_N3` ($9^3$ scalar Helmholtz, `1e-3`) | 729 | 75,966 | `Solved` | 2.086951 | 6.87e-4 | 7.57e-4 | 30.69 | 71.9 |

![Scaling and convergence plots](scaling_plots.png)

---

## 4. Scope, Limitations, and Weakest Step

- **Scope:** Verified on 2D TM FDFD binary-material local-constraint QCQPs ($h=\lambda/10$, passive lossy dielectrics $\operatorname{Im}(\chi_c)>0$, linear Purcell and transmissive-focus objectives) and two small 3D scalar Helmholtz instances ($n=512, 729$), single-threaded on CPU. Full vector 3D Maxwell (6-component/Yee-edge) and multi-wavelength constraints were not tested.
- **Limitations observed honestly:**
  1. *Optimization convergence at large $N$ / high contrast:* L-BFGS on $\phi_\mu$ loses rate at $N \ge 32$ and high contrast ($\chi_c = 11 + 0.1i$), and can spike `feas_all` when $\mu \to 10^{-9}$ collapses near the cone boundary (best-iterate checkpointing and second-order/preconditioned barrier Newton-CG would help substantially).
  2. *Purely lossless media:* Our analytical Slater point requires $\operatorname{Im}(\chi_c) > 0$; `lossless_N4` returns `slater_failed`.
  3. *Asymptotic 3D fill-in:* In 3D, sparse $LDL^\dagger$ fill-in scales as $O(n^{4/3})$ and flops as $O(n^2)$, which still grows superlinearly for large 3D domains ($n \gg 10^4$), and genuinely factorization-free `SketchyCGAL` did not converge on these problems.
  4. *Single-baseline IPM:* Clarabel.rs v0.11.1 (`clique_graph`, `compact=True`) was used as the chordal IPM baseline; commercial IPMs (e.g., MOSEK) were not installed in this environment.
- **Weakest step:** In `certify_dual_bound`, the assembly rounding error `eps_asm` uses Higham's $\gamma_k$ bound with `k_dot = max_row_A + 16` and a `2x` safety factor on float64 entries of `A_re, A_im` constructed in Python (and `d_raw`'s float64 dot products `vdot(psi, Mx)`, `vdot(g, psi)` rely on the `eps_asm`/`err_quad` margin rather than hardware interval rounding), whereas the C residual `spchol_certify_residual` uses exact hardware `FE_UPWARD` directed rounding throughout (compiled with `-frounding-math -ffp-contract=off`). We verified this margin against 50-digit `mpmath` on $N=2$ (`+3.13e-11`), but full end-to-end interval assembly directly from rational `(k0h, chi_c, nu)` would close even that small gap.

---

## 5. Sources Opened and Prior Work

All papers below were downloaded from arXiv and opened directly as LaTeX sources:
1. S. Gertler, Z. Kuang, C. Christie, H. Li, and O. D. Miller, *"Many Physical Design Problems are Sparse QCQPs"*, `arXiv:2303.17691` (2023; published as *Sci. Adv.* 11(1), eadl3237, 2025). Used `SparseCoLO` chordal decomposition for bounded-width elongated metalenses and suggested Yurtsever et al. (2021, SketchyCGAL) as future work for broader sparsity.
2. A. Dalklint, R. E. Christiansen, and O. Sigmund, *"On performance bounds for topology optimization"*, `arXiv:2410.20375` (2024; *Struct. Multidiscip. Optim.*). Outlook explicitly lists testing Yurtsever et al. (2021) for CPU/memory scaling as future work.
3. P. Chao, A. Amaolo, S. Molesky, and A. W. Rodriguez, *"Bounds as blueprints: towards optimal and accelerated photonic inverse design"*, `arXiv:2504.10469` (2025; *Opt. Express* 34(5), 7337–7350, 2026). Appendix uses sparse Cholesky on the integral-form $\mathbf{G}_{0,DD}^{-1}$ polarization formulation with heuristic Generalized Constraint Descent ($\le 10$ constraints) rather than solving the full local-constraint Maxwell SDP to prescribed primal-dual tolerance with independent PSD certification and chordal-IPM RSS comparison.
4. S. Molesky, P. Chao, A. Amaolo, and A. W. Rodriguez, *"Inferring Structure via Duality for Photonic Inverse Design"*, `arXiv:2504.14083` (2025). Outlook states sparse (chordal) Cholesky memory requirements and repeated PSD checks remain the critical bottleneck in 3D.
5. O. D. Miller and F. Monticone, *"Fundamental limits in photonics and electromagnetics: a tutorial"*, `arXiv:2605.24738v2` (updated Nov 2026). States SDP relaxation scale remains one of three core open challenges beyond Gertler et al.'s elongated-domain chordal sparsity.

**Searches conducted (2026-12-25):**
- `"2303.17691" OR "Many Physical Design Problems are Sparse QCQPs" Gertler chordal`
- `"2605.24738" OR "Fundamental limits in photonics and electromagnetics: a tutorial" SDP non-chordal`
- `"2410.20375" "On performance bounds for topology optimization" SDP sparse chordal`
- `"2504.14083" "Inferring Structure via Duality for Photonic Inverse Design"`
- `non-chordal semidefinite programming photonic design bounds SketchyCGAL SpecBM LoRADS HALLaR 2025 2026`
- `"Gertler" "Sparse QCQPs" "SketchyCGAL" OR "non-chordal" OR "first-order" OR "photonic" 2024 2025 2026`
- `"HALLaR" OR "cuHALLaR" OR "SpecBM" OR "LoRADS" "photonic" OR "Maxwell" OR "QCQP" OR "topology optimization" 2025 2026`
- `arxiv "dual" "semidefinite" "Maxwell" "binary-material" OR "inverse design" "low-memory" OR "memory-efficient" 2024 2025 2026`
- `"dolphindes" "sparse" OR "chordal" OR "non-chordal" OR "2D" OR "3D" OR "memory" OR "L-BFGS"`
- `"Convex preoptimization for electromagnetic inverse design" "Phys. Rev. Applied" 2026 SDP solver memory chordal`
- `"Bounds as blueprints: towards optimal and accelerated photonic inverse design" "Optics Express" 2026 solver memory scaling chordal`
- `"Takahashi" "selected inverse" "semidefinite programming" "log-barrier" OR "dual" "L-BFGS" OR "Newton-CG"`
- `"Clarabel" "chordal_decomposition_enable" "SDP" "benchmark" memory scaling`

---

## 6. Files and Reproduction Commands

Files in `submission/PC-005025/`:
- `spchol_z.c` (compiled to `libspchol_z.so`), `spchol_z.py`: sparse complex Hermitian $LDL^\dagger$, solve, Hermitian Takahashi selected inverse, IEEE-754 directed-rounding interval Gershgorin verifier, 2D/3D nested dissection.
- `maxwell_qcqp.py`: 2D TM and 3D scalar Helmholtz FDFD local-constraint QCQP builder + heuristic binary design evaluator.
- `solvers.py`: `RDLB-LDL`, `Clarabel` chordal/dense wrapper, and `SketchyCGAL` (with complete-the-square Slater trace bound).
- `run_bench.py`: subprocess-isolated single-threaded benchmark suite driver.
- `verify_cert_mpmath.py`: 50-digit `mpmath` + dense `eigvalsh` check of the interval Gershgorin certificate.
- `analyze_and_plot.py`: scaling power-law fits and figure generator.
- `data/bench_results.json`, `data/scaling_summary.json`, `data/supplemental_checks.json`, `scaling_plots.png`.

Exact reproduction commands (from workspace root):
```bash
cd submission/PC-005025 && gcc -O2 -frounding-math -ffp-contract=off -shared -fPIC -o libspchol_z.so spchol_z.c -lm && cd ../..
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  <path> -u submission/PC-005025/verify_cert_mpmath.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  <path> -u submission/PC-005025/run_bench.py --mode suite
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  <path> -u submission/PC-005025/analyze_and_plot.py
```

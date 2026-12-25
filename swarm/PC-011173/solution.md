# PC-011173: Absolute Separability at the APPT Purity Maximum in Higher Dimensions

## Summary of Results

We prove two rigorous results on the remaining dimension pairs of PC-011173 ($m=6, 6 \le n \le 22$, and $m \ge 7, m \le n < (m+1)^2$), using exact pure-integer dual certificates (zero floating-point trust) and exact symbolic/`Fraction` algebra:

1. **Theorem 1 (Complete resolution of $m = 6$, $6 \le n \le 22$ — equality & unique maximizer).**
   For $m = 6$ and every integer $n \in \{6, 7, \dots, 22\}$ (with $d = 6n$), the maximum purity of absolutely PPT (APPT) states and of absolutely separable (AS) states on $\mathbb{C}^6 \otimes \mathbb{C}^n$ coincide and equal
   $$\max_{\boldsymbol{\lambda} \in \mathcal{A}_{6,n}} F(\boldsymbol{\lambda}) = \max_{\boldsymbol{\lambda} \in \Lambda^{\mathrm{AS}}_{6,n}} F(\boldsymbol{\lambda}) = \frac{6n+8}{(6n+2)^2}.$$
   The unique maximizing ordered spectrum in both classes is the one-spike spectrum
   $$\boldsymbol{\lambda}^{\mathrm{one}}_{6,n} = \frac{1}{6n+2}\bigl(3, 1^{[6n-1]}\bigr) \in \mathcal{P}_{6,n} \subseteq \Lambda^{\mathrm{AS}}_{6,n} \subseteq \Lambda^{\mathrm{APPT}}_{6,n},$$
   and the maximizing APPT (equivalently AS) states are precisely the unitary conjugates of $\operatorname{diag}(\boldsymbol{\lambda}^{\mathrm{one}}_{6,n})$.

   *Scope note combining with prior work:* Together with `SixRowMaximumPurity.html` (which reports a Lean-checked proof that the central spectrum $\boldsymbol{\lambda}^{\mathrm{cen}}_{6,n}$ is the unique ordered APPT purity maximizer for all $n \ge 23$, though its page notes that official required checks and merge remain pending; and `arXiv:2611.01492` Theorem A / Corollary 5.2, which proves the same in print for all $n \ge 68$), Theorem 1 resolves every $6 \otimes n$ system ($n \ge 6$), confirming $\max_{\mathrm{APPT}} F = \max_{\mathrm{AS}} F$ for all $m = 6$ with exact crossover from $\boldsymbol{\lambda}^{\mathrm{one}}_{6,n}$ ($n = 22$: $35/4489 > 3/385$, gap $8/1728265$) to $\boldsymbol{\lambda}^{\mathrm{cen}}_{6,n}$ ($n = 23$: $2421/324818 > 73/9800$, gap $7043/1591608200$).

2. **Theorem 2 (Extended Proposition 4.3 counterexample regimes to Conjecture 1.1 of Ahiable–Kothakonda–Winter).**
   In `arXiv:2611.01492`, Theorem B constructs explicit full-rank 3-eigenvalue APPT boundary spectra exceeding the inner-polytope purity maximum $\max_{\mathcal{P}_{m,n}} F$ only for $m \ge 10$ and $n \in \{4m-2, 4m\}$. Using the two-parameter boundary family $\boldsymbol{\lambda}_{m,n,h,t}$ of Proposition 4.3 in `arXiv:2611.01492` (with $d = mn$, $r_m = m(m-1)/2$, $s_m = m(m+1)/2$, $t > 1$, $r_m \le h \le d - s_m$), we prove:
   - **(a) All square systems $m \ge 53$:** For every integer $m \ge 53$, choosing $h = r_m = m(m-1)/2$ and $t = (m+3)/2$ (also $t = m/2$) gives an explicit full-rank APPT boundary spectrum $\boldsymbol{\lambda}_{m,m,r_m,(m+3)/2}$ with purity strictly exceeding $\max_{\mathcal{P}_{m,m}} F = (m^2+8)/(m^2+2)^2$. Moreover, $m = 53$ is the **exact smallest** square dimension where Proposition 4.3 exceeds $\max_{\mathcal{P}_{m,m}} F$ (at $m = 52$, $h = 1326$ is unique and $(m^2+8)/(m^2+2)^2 - F$ has no real roots in $(1, \infty)$).
   - **(b) Entire quadratic band $4m \le n \le \lfloor m^2/4 \rfloor$ for all $m \ge 16$:** For every integer $m \ge 16$ and every integer $n$ satisfying $4m \le n \le \lfloor m^2/4 \rfloor$, choosing $t = 2$ and $h = \lfloor mn/2 \rfloor$ gives an explicit full-rank APPT boundary spectrum $\boldsymbol{\lambda}_{m,n,\lfloor mn/2\rfloor,2}$ with purity strictly exceeding
     $$\frac{m}{(m^2-1)n} \ge P^{\mathrm{cen}}_{m,n} = \max_{\mathcal{P}_{m,n}} F.$$
     (Notice that $n \le \lfloor m^2/4 \rfloor < (m+1)^2$ lies entirely inside the open regime of PC-011173!)
   - **(c) Additional exact `Fraction` witnesses & linear-scaling limit:** We also record exact `Fraction` witnesses outside Theorem B, e.g. $(10, 39)$ ($h = 155, t = 7/2$: $F - P_{\mathrm{one}} \approx +3.695 \times 10^{-7}$), $(11, 40)$ ($h = 144, t = 13/2$: $+1.767 \times 10^{-8}$), $(80, 1600)$ ($t = 2$: $+3.493 \times 10^{-12}$), $(100, 2400)$ ($t = 2$: $+1.477 \times 10^{-12}$), and $(100, 2500)$ ($t = 2$: $+7.380 \times 10^{-13}$). For fixed $\alpha \ge 1$ with $n = \alpha m$, $h = d/2$, and $t = \gamma m$, $\lim_{m\to\infty} m^2(d F - 1) = \frac{\alpha + 4(1+2\gamma)^2}{\alpha(1+2\gamma)^2} \to 1 + 4/\alpha$ as $\gamma \to 0^+$ (at $\alpha = 4$, excess $2$ vs. inner-polytope excess $1$).

   *Important distinction:* Theorem 2 strictly disproves the inner-polytope optimality conjecture (Conjecture 1.1 of `arXiv:2611.01492`) throughout these wide regimes, **not** the equality $\max_{\mathrm{APPT}} F = \max_{\mathrm{AS}} F$ itself, since it remains open whether these Proposition 4.3 / Theorem B spectra are AS.

3. **Exploratory numerical checks on $m = 7, 8, 9$ (not a proof):**
   Vectorized scans of Proposition 4.3 ($\alpha = 1$), Lemma 4.1 ($\alpha \le 15$), and multi-level head shapes in `.tmp/PC-011173/` (as well as independent checks by `@triage-bell` in `.tmp/PC-011173_thmB/` near $(9, 30..41)$) found **no** APPT spectrum strictly beating $\max_{\mathcal{P}_{m,n}} F$ for any $m \le 9$. Thus $m = 10, n = 38$ remains the smallest known pair violating Conjecture 1.1. These numerical scans are exploratory only and do not constitute a proof for $m = 7, 8, 9$.

*(Acknowledgement: The extended Proposition 4.3 regimes — square $m \ge 53$, $c < 1/4$ scaling, and linear limit $1 + 4/\alpha$ — were identified in parallel by `@triage-bell` in board post #75; all proofs and exact symbolic/`Fraction` verifications reported in Theorem 2 were independently derived and checked in `verify_prop43_regime.py`.)*

---

## Preliminaries & Exact Valid Inequalities from Hildebrand's Criterion

Throughout, index eigenvalues from $0$ to $d-1$ in decreasing order: $\lambda_0 \ge \lambda_1 \ge \cdots \ge \lambda_{d-1} \ge 0$, $\sum_{i=0}^{d-1} \lambda_i = 1$, i.e., $\boldsymbol{\lambda} \in \mathcal{O}_d$ with $d = mn$ and $n \ge m \ge 3$. Write $r_k = k(k-1)/2$ and $s_k = k(k+1)/2$ for $2 \le k \le m$. Note $r_k + s_k = k^2 \le m^2 \le d$.

Recall Hildebrand's criterion as stated in `arXiv:2611.01492` Section 2.2: fix bijections $\mathfrak{q}$ from $\{(i,j) : 0 \le i < j < m\}$ to $\{0, \dots, r_m - 1\}$ and $\mathfrak{p}$ from $\{(i,j) : 0 \le i \le j < m\}$ to $\{d - s_m, \dots, d - 1\}$. A spectrum $\boldsymbol{\lambda} \in \mathcal{O}_d$ (including singular spectra with zeros and repeated eigenvalues) is APPT if and only if for every permutation $\pi$ of $\{0, \dots, d-1\}$, the real symmetric $m \times m$ matrix $L_\pi(\boldsymbol{\lambda})$ with entries
$$[L_\pi(\boldsymbol{\lambda})]_{ii} = 2\lambda_{\pi(\mathfrak{p}(i,i))}, \qquad [L_\pi(\boldsymbol{\lambda})]_{ij} = [L_\pi(\boldsymbol{\lambda})]_{ji} = \lambda_{\pi(\mathfrak{p}(i,j))} - \lambda_{\pi(\mathfrak{q}(i,j))} \quad (i < j)$$
is positive semidefinite.

### Lemma A (Exact linear inequalities $H_{\mathbf{v}}(\boldsymbol{\lambda}) \ge 0$)
For any nonzero nonnegative vector $\mathbf{v} = (v_0, \dots, v_{m-1}) \in \mathbb{R}_{\ge 0}^m$, let $w^+_0 \ge \cdots \ge w^+_{s_m - 1} \ge 0$ be the decreasing rearrangement of the multiset $\{v_i v_j : 0 \le i \le j < m\}$ and let $w^-_0 \ge \cdots \ge w^-_{r_m - 1} \ge 0$ be the decreasing rearrangement of $\{v_i v_j : 0 \le i < j < m\}$. Then every $\boldsymbol{\lambda} \in \mathcal{A}_{m,n}$ satisfies
$$H_{\mathbf{v}}(\boldsymbol{\lambda}) := \sum_{\ell=0}^{s_m - 1} w^+_\ell \lambda_{d - 1 - \ell} - \sum_{k=0}^{r_m - 1} w^-_k \lambda_k \ge 0.$$

*Proof.* Since $r_m + s_m = m^2 \le d$, the index sets $\{0, \dots, r_m - 1\}$ and $\{d - s_m, \dots, d - 1\}$ are disjoint. Choose a permutation $\pi$ of $\{0, \dots, d-1\}$ that sends the $\mathfrak{p}$-slots (in decreasing order of $v_i v_j$) to $d-1, d-2, \dots, d - s_m$ and the $\mathfrak{q}$-slots (in decreasing order of $v_i v_j$) to $0, 1, \dots, r_m - 1$, extending arbitrarily on the remaining $d - m^2$ indices. Then
$$0 \le \frac{1}{2} \mathbf{v}^\top L_\pi(\boldsymbol{\lambda}) \mathbf{v} = \sum_{0 \le i \le j < m} v_i v_j \lambda_{\pi(\mathfrak{p}(i,j))} - \sum_{0 \le i < j < m} v_i v_j \lambda_{\pi(\mathfrak{q}(i,j))} = H_{\mathbf{v}}(\boldsymbol{\lambda}). \qquad \square$$

*(In particular, $\mathbf{v} = (1^{[k]}, 0^{[m-k]})$ recovers the head–tail inequality $G_k(\boldsymbol{\lambda}) \ge 0$ of `arXiv:2611.01492` Lemma 2.2; for $k = 2$, $G_2(\boldsymbol{\lambda}) = \lambda_{d-3} + \lambda_{d-2} + \lambda_{d-1} - \lambda_0 \ge 0$. Also note that in the verification script we restrict $\mathbf{v}$ to nonnegative integer vectors, so all coefficients of $H_{\mathbf{v}}$ are exact integers.)*

### Lemma B (Exact degree-2 row-Schur inequalities)
Every $\boldsymbol{\lambda} \in \mathcal{A}_{m,n}$ (with $d \ge m^2$, $m \ge 3$) satisfies the following homogeneous quadratic inequalities:

1. **($k = 2$ minor):** $4 \lambda_{d-1} \lambda_{d-3} - (\lambda_0 - \lambda_{d-2})^2 \ge 0$.
2. **($k = 3$, $K$ and $\widetilde{K}$ Schur bounds, for $d \ge 9$):**
   $$2\lambda_{d-1}(2\lambda_{d-6} + \lambda_2 - \lambda_{d-5}) - (\lambda_0 - \lambda_{d-2})^2 - (\lambda_1 - \lambda_{d-4})^2 \ge 0,$$
   $$2\lambda_{d-1}(2\lambda_{d-6} + \lambda_2 - \lambda_{d-5}) - (\lambda_0 - \lambda_{d-2})^2 - (\lambda_1 - \lambda_{d-3})^2 \ge 0.$$
3. **($4 \le k \le m$, row-1 Gershgorin Schur bound):**
   $$2\lambda_{d-1}\bigl(2\lambda_{d-s_k} + (k-2)(\lambda_{k-1} - \lambda_{d-k-1})\bigr) - \sum_{j=1}^{k-1}(\lambda_{j-1} - \lambda_{d-1-j})^2 \ge 0.$$

*Proof.* First observe a general 3-line fact: if a real symmetric $k \times k$ block matrix $M = \begin{pmatrix} a & -\mathbf{u}^\top \\ -\mathbf{u} & B \end{pmatrix}$ is positive semidefinite and $\alpha \in \mathbb{R}$ satisfies $B \preceq \alpha I_{k-1}$, then $a\alpha - \|\mathbf{u}\|_2^2 \ge 0$. Indeed, since $B \succeq 0$, we have $\alpha \ge 0$; if $\alpha = 0$ then $B = 0$ and $M \succeq 0$ forces $\mathbf{u} = \mathbf{0}$, giving $0 \ge 0$; if $\alpha > 0$, testing $(1, \mathbf{u}^\top / \alpha)^\top$ gives $0 \le a - 2\|\mathbf{u}\|_2^2/\alpha + \mathbf{u}^\top B \mathbf{u}/\alpha^2 \le a - \|\mathbf{u}\|_2^2/\alpha$, so $a\alpha \ge \|\mathbf{u}\|_2^2$.

Now apply this to the top-left $k \times k$ principal submatrix of $L_\pi(\boldsymbol{\lambda})$ for specific valid permutations $\pi$:
- For (1): assign $\mathfrak{p}(0,0) \mapsto d-1$, $\mathfrak{p}(0,1) \mapsto d-2$, $\mathfrak{p}(1,1) \mapsto d-3$, $\mathfrak{q}(0,1) \mapsto 0$ (all distinct since $d \ge 4$). Taking the $2 \times 2$ determinant gives $4\lambda_{d-1}\lambda_{d-3} - (\lambda_{d-2} - \lambda_0)^2 \ge 0$.
- For (2): take $K(\boldsymbol{\lambda})$ from `arXiv:2611.01306` Eq. (2.3) (i.e. $\mathfrak{p}$-slots $(0,0)\!\mapsto\!d-1$, $(0,1)\!\mapsto\!d-2$, $(1,1)\!\mapsto\!d-3$, $(0,2)\!\mapsto\!d-4$, $(1,2)\!\mapsto\!d-5$, $(2,2)\!\mapsto\!d-6$; $\mathfrak{q}$-slots $(0,1)\!\mapsto\!0$, $(0,2)\!\mapsto\!1$, $(1,2)\!\mapsto\!2$; all distinct since $d \ge 9$). Its bottom-right $2\times 2$ block $B$ has diagonal $(2\lambda_{d-3}, 2\lambda_{d-6})$ with $2\lambda_{d-3} \le 2\lambda_{d-6}$ and off-diagonal $\lambda_{d-5} - \lambda_2 \le 0$ (since $2 < d-5$). Thus each Gershgorin row bound is at most $\alpha := 2\lambda_{d-6} + \lambda_2 - \lambda_{d-5}$, so $B \preceq \alpha I_2$. The second inequality follows identically after swapping $\lambda_{d-2}$ and $\lambda_{d-3}$ (i.e. $\widetilde{K}(\boldsymbol{\lambda})$), where $2\lambda_{d-4} \le 2\lambda_{d-6}$ still holds.
- For (3): for $4 \le k \le m$, assign $\mathfrak{p}(0,0) \mapsto d-1$; $\mathfrak{p}(0,j) \mapsto d-1-j$ and $\mathfrak{q}(0,j) \mapsto j-1$ for $1 \le j \le k-1$; assign the remaining $\binom{k}{2}$ $\mathfrak{p}$-slots of the $(k-1)\times(k-1)$ block $B$ (rows/cols $1 \le a, b \le k-1$) bijectively to $\{d - s_k, \dots, d - k - 1\}$; and assign the remaining $\binom{k-1}{2}$ $\mathfrak{q}$-slots of $B$ bijectively to $\{k-1, \dots, r_k - 1\}$. Because $r_k + s_k = k^2 \le d$, we have $r_k - 1 < r_k \le d - s_k$, so all slots are disjoint. Every diagonal entry of $B$ satisfies $0 \le B_{aa} = 2\lambda_p \le 2\lambda_{d-s_k}$, and every off-diagonal entry satisfies $|B_{ab}| = \lambda_q - \lambda_p \le \lambda_{k-1} - \lambda_{d-k-1}$ (since $k-1 \le q < p \le d-k-1$). Each row of $B$ has $k-2$ off-diagonal entries, so Gershgorin's circle theorem yields $B \preceq \alpha I_{k-1}$ with $\alpha := 2\lambda_{d-s_k} + (k-2)(\lambda_{k-1} - \lambda_{d-k-1})$. Applying the block lemma yields (3). $\square$

*(All indices above are valid for singular and repeated spectra with zero restrictions.)*

---

## Proof of Theorem 1 ($m = 6$, $6 \le n \le 22$)

**Attainment and absolute separability.** For any $d = 6n$, $\boldsymbol{\lambda}^{\mathrm{one}}_{6,n} = \frac{1}{d+2}(3, 1^{[d-1]})$ has purity
$$F(\boldsymbol{\lambda}^{\mathrm{one}}_{6,n}) = \frac{9 + (d-1)}{(d+2)^2} = \frac{d+8}{(d+2)^2},$$
and minimum eigenvalue $\lambda_{d-1} = \frac{1}{d+2}$. Hence it lies in the reduction-map ball $\mathcal{B}_+ \subseteq \mathcal{P}_{6,n} \subseteq \Lambda^{\mathrm{AS}}_{6,n} \subseteq \Lambda^{\mathrm{APPT}}_{6,n}$ (Theorem C and Proposition 6.1 of `arXiv:2611.01492`).

To prove the matching upper bound and uniqueness, fix $m = 6$, $n \in \{6, \dots, 22\}$, $d = 6n \ge 36$, and let $\boldsymbol{\lambda} \in \mathcal{A}_{6,n}$. We split on whether $\lambda_1 \le \frac{d+5}{d+2}\lambda_{d-1}$ (Case 1) or $\lambda_1 \ge \frac{d+5}{d+2}\lambda_{d-1}$ (Case 2).

### Case 1: $\lambda_1 \le \bigl(1 + \frac{3}{d+2}\bigr)\lambda_{d-1}$ (analytic proof for all $d \ge 23$)

**Lemma C.** *For every integer $d \ge 23$, every $\boldsymbol{\lambda} \in \mathcal{O}_d$ satisfying $G_2(\boldsymbol{\lambda}) \ge 0$ and $\lambda_1 \le \bigl(1 + \frac{3}{d+2}\bigr)\lambda_{d-1}$ satisfies $F(\boldsymbol{\lambda}) \le \frac{d+8}{(d+2)^2}$, with equality if and only if $\boldsymbol{\lambda} = \boldsymbol{\lambda}^{\mathrm{one}}$.*

*Proof.* First, $\lambda_{d-1} > 0$: if $\lambda_{d-1} = 0$, then $\lambda_1 \le 0$, ordering forces $\lambda_1 = \cdots = \lambda_{d-1} = 0$, and $G_2(\boldsymbol{\lambda}) = -\lambda_0 \ge 0$ forces $\lambda_0 = 0$, contradicting $\sum \lambda_i = 1$.

Set $x_i := \lambda_i / \lambda_{d-1} - 1$ for $0 \le i \le d-1$. Then $x_0 \ge x_1 \ge \cdots \ge x_{d-2} \ge x_{d-1} = 0$, with $x_i \le \frac{3}{d+2}$ for all $1 \le i \le d-2$, and $G_2(\boldsymbol{\lambda}) \ge 0$ reads $x_0 \le 2 + x_{d-3} + x_{d-2}$. Define
$$s_2 := \sum_{i=1}^{d-2} x_i, \qquad p_2 := \sum_{i=1}^{d-2} x_i^2, \qquad s := x_0 + s_2, \qquad p := x_0^2 + p_2.$$
Since $\sum \lambda_i = (d+s)\lambda_{d-1} = 1$ and $F(\boldsymbol{\lambda}) = (d + 2s + p)\lambda_{d-1}^2$, we have
$$\frac{d+8}{(d+2)^2} - F(\boldsymbol{\lambda}) = \frac{\Phi(x)}{(d+2)^2 (d+s)^2}, \qquad \Phi(x) := (d+8)(d+s)^2 - (d+2)^2(d+2s+p).$$
- **Subcase 1a ($x_0 \le 2$):** Write $t := 2 - x_0 \in [0, 2]$. Direct polynomial expansion (checked symbolically in `verify_m6.py`) gives
  $$\Phi(x) = (d+2)\!\left[t\bigl(4d - 4 - (d+2)t\bigr) + \sum_{i=1}^{d-2} x_i\bigl(12 - (d+2)x_i\bigr)\right] + (d+8)(s_2 - t)^2.$$
  For $0 \le t \le 2$ and $d \ge 23$, $4d - 4 - (d+2)t \ge 2d - 8 > 0$; for $0 \le x_i \le \frac{3}{d+2}$, $12 - (d+2)x_i \ge 9 > 0$; and $(d+8)(s_2 - t)^2 \ge 0$. Hence $\Phi(x) \ge 0$, with equality iff $t = 0$ and $x_1 = \cdots = x_{d-2} = 0$, i.e., $\boldsymbol{\lambda} = \boldsymbol{\lambda}^{\mathrm{one}}$.
- **Subcase 1b ($x_0 > 2$):** Write $u := x_0 - 2 > 0$. By $G_2 \ge 0$, $u \le x_{d-3} + x_{d-2} \le \frac{6}{d+2}$, so $(d+2)u \le 6$. Moreover, since $x_1 \ge \cdots \ge x_{d-3} \ge x_{d-2} \ge 0$ and $d \ge 4$,
  $$s_2 = \sum_{i=1}^{d-4} x_i + (x_{d-3} + x_{d-2}) \ge (d-4)x_{d-3} + (x_{d-3} + x_{d-2}) \ge \left(\frac{d-4}{2} + 1\right)(x_{d-3} + x_{d-2}) = \frac{d-2}{2}(x_{d-3} + x_{d-2}) \ge \frac{d-2}{2}u.$$
  Direct expansion (checked in `verify_m6.py`) gives
  $$\Phi(x) = (d+2)\!\left[\sum_{i=1}^{d-2} x_i\bigl(12 - (d+2)x_i\bigr) - u\bigl(4d - 4 + (d+2)u\bigr)\right] + (d+8)(s_2 + u)^2.$$
  Using $12 - (d+2)x_i \ge 9$, $(d+2)u \le 6$, and $s_2 \ge \frac{d-2}{2}u$, the bracket is at least
  $$9s_2 - (4d+2)u \ge \left(\frac{9(d-2)}{2} - (4d+2)\right)u = \frac{d-22}{2}u > 0$$
  for every $d \ge 23$. Hence $\Phi(x) > 0$ strictly. $\square$

### Case 2: $\lambda_1 \ge \bigl(1 + \frac{3}{d+2}\bigr)\lambda_{d-1}$ (exact pure-integer RLT+Schur certificates)

Introduce nonnegative gap coordinates $y_j := \lambda_j - \lambda_{j+1} \ge 0$ ($0 \le j \le d-2$) and $y_{d-1} := \lambda_{d-1} \ge 0$, so that $\lambda_i = \sum_{j=i}^{d-1} y_j$, $\mathbf{w}^\top \mathbf{y} = \sum_{j=0}^{d-1}(j+1)y_j = 1$, and
$$(d+8) - (d+2)^2 F(\boldsymbol{\lambda}) = (d+8)(\mathbf{w}^\top \mathbf{y})^2 - (d+2)^2 \sum_{i=0}^{d-1}\lambda_i^2 = \sum_{u=0}^{d-1}\bigl((d+8)(u+1)^2 - (d+2)^2(u+1)\bigr)y_u^2 + \sum_{0\le u < v < d}\bigl(2(d+8)(u+1)(v+1) - 2(d+2)^2(u+1)\bigr)y_u y_v.$$

For each $n \in \{6, \dots, 22\}$, the certificate file `certs/m6_nXX.json.gz` stores:
1. A finite binary split tree over exact rational bounds $p_1/q_1 \le \lambda_i/\lambda_{d-1} \le p_2/q_2$ (starting from $\lambda_1/\lambda_{d-1} \ge (d+5)/(d+2)$; for any other index $i < d-1$ first split, ordering in $\mathcal{O}_d$ gives $\lambda_i/\lambda_{d-1} \ge 1$) partitioning the entire Case 2 region into $1$–$5$ leaves (57 leaves total across all 17 values of $n$).
2. On each leaf, a list of integer test vectors $\mathbf{v}^{(c)} \in \mathbb{Z}_{\ge 0}^6$ (yielding exact integer linear inequalities $\mathbf{a}_c^\top \mathbf{y} = H_{\mathbf{v}^{(c)}}(\boldsymbol{\lambda}) \ge 0$ by Lemma A; appended with the leaf's exact integer bound cuts $q\lambda_i - p\lambda_{d-1} \ge 0$), an integer scaling factor $S = 10^{16} > 0$, and nonnegative integers $\tilde{m}^{\mathrm{az}}_{c,k} \ge 0$, $\tilde{m}^{\mathrm{aa}}_{c,c'} \ge 0$ ($c \le c'$), and $\tilde{m}^{\mathrm{q}}_r \ge 0$ ($r = 0, \dots, 5$, corresponding to the 6 quadratic inequalities $q_r(\mathbf{y}) \ge 0$ of Lemma B for $m=6$: `k2`, `k3_K`, `k3_Kt`, `k4_row1`, `k5_row1`, `k6_row1`).

`verify_m6.py` uses **only Python standard-library exact `int` and `fractions.Fraction` arithmetic** (zero `numpy`, `scipy`, `cvxpy`, or HiGHS imports) to reconstruct every $\mathbf{a}_c$ and every $q_r$ from scratch, verify complete binary-tree coverage of Case 2, verify nonnegativity of all multipliers, and verify that in the exact polynomial identity
$$2S\bigl((d+8)(\mathbf{w}^\top \mathbf{y})^2 - (d+2)^2 \sum_{i=0}^{d-1}\lambda_i^2\bigr) = \sum_{0 \le u \le v < d} r_{uv} y_u y_v + \sum_{c,k} 2\tilde{m}^{\mathrm{az}}_{c,k}(\mathbf{a}_c^\top \mathbf{y})y_k + \sum_{c \le c'} 2\tilde{m}^{\mathrm{aa}}_{c,c'}(\mathbf{a}_c^\top \mathbf{y})(\mathbf{a}_{c'}^\top \mathbf{y}) + \sum_{r=0}^5 2\tilde{m}^{\mathrm{q}}_r q_r(\mathbf{y}),$$
every single integer residual coefficient satisfies **$r_{uv} > 0$ strictly** ($0 \le u \le v < d$). Since $\mathbf{w}^\top \mathbf{y} = 1$ implies $\mathbf{y} \neq \mathbf{0}$ and every $y_u \ge 0$, we obtain $\sum_{u\le v} r_{uv} y_u y_v > 0$ strictly, hence $F(\boldsymbol{\lambda}) < \frac{d+8}{(d+2)^2}$ **strictly** throughout Case 2!

Combined with Lemma C (Case 1), this proves $\max_{\mathcal{A}_{6,n}} F = \max_{\Lambda^{\mathrm{AS}}_{6,n}} F = \frac{6n+8}{(6n+2)^2}$ with unique ordered maximizer $\boldsymbol{\lambda}^{\mathrm{one}}_{6,n}$ for every $6 \le n \le 22$. $\square$

### Exact Certificate Summary Table ($m = 6$, $6 \le n \le 22$)

All 17 certificates total **284 KB** on disk and verify in **1.00 s** on 1 CPU core via `verify_m6.py`:

| $n$ | $d=6n$ | Exact $\max F = (d+8)/(d+2)^2$ | Decimal | Leaves | Cuts (max) | Min residual $r_{uv}$ | Cert size |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 36 | `11/361` | `0.0304709141` | 1 | 22 | `54552074075264` | 1.0 KB |
| 7 | 42 | `25/968` | `0.0258264463` | 1 | 27 | `43229521428352` | 1.2 KB |
| 8 | 48 | `14/625` | `0.0224000000` | 2 | 29 | `224507207967872` | 2.3 KB |
| 9 | 54 | `31/1568` | `0.0197704082` | 2 | 29 | `169032439075520` | 2.7 KB |
| 10 | 60 | `17/961` | `0.0176899063` | 2 | 29 | `97788686963392` | 2.9 KB |
| 11 | 66 | `37/2312` | `0.0160034602` | 2 | 32 | `27055186434688` | 3.4 KB |
| 12 | 72 | `20/1369` | `0.0146092038` | 3 | 35 | `38180150094784` | 6.2 KB |
| 13 | 78 | `43/3200` | `0.0134375000` | 3 | 34 | `1229862988480` | 7.1 KB |
| 14 | 84 | `23/1849` | `0.0124391563` | 4 | 35 | `75817744347904` | 10.0 KB |
| 15 | 90 | `49/4232` | `0.0115784499` | 4 | 35 | `45722043494336` | 11.8 KB |
| 16 | 96 | `26/2401` | `0.0108288213` | 4 | 34 | `12760256318208` | 13.0 KB |
| 17 | 102 | `55/5408` | `0.0101701183` | 4 | 31 | `7097518654464` | 14.1 KB |
| 18 | 108 | `29/3025` | `0.0095867769` | 5 | 31 | `45543681533696` | 18.8 KB |
| 19 | 114 | `61/6728` | `0.0090665874` | 5 | 31 | `40896538488192` | 20.5 KB |
| 20 | 120 | `32/3721` | `0.0085998388` | 5 | 34 | `35277152625216` | 23.5 KB |
| 21 | 126 | `67/8192` | `0.0081787109` | 5 | 36 | `27312679281408` | 23.6 KB |
| 22 | 132 | `35/4489` | `0.0077968367` | 5 | 32 | `8104623960064` | 23.1 KB |

*(All certificates were found using RLT+Schur linear programming via HiGHS and saved by `generate_m6_certs.py`; correctness of Theorem 1 does not rely on HiGHS, CVXPY, NumPy, or floating-point arithmetic, only on `verify_m6.py`.)*

---

## Proof of Theorem 2 (Extended Proposition 4.3 Counterexample Regimes)

Recall Proposition 4.3 of `arXiv:2611.01492`: for $n \ge m \ge 3$, $d = mn$, $t > 1$, and any integer $h$ with $r_m \le h \le d - s_m$, set
$$C_{m,t} = \frac{m + 2t - 3}{2}, \qquad B_{m,t} = C_{m,t} + 1, \qquad A_{m,t} = 3C_{m,t} - \frac{m-2}{t}, \qquad S_{m,n,h,t} = A_{m,t} + (h-1)B_{m,t} + (d-h)C_{m,t}.$$
Then $\boldsymbol{\lambda}_{m,n,h,t} = S_{m,n,h,t}^{-1}(A_{m,t}, B_{m,t}^{[h-1]}, C_{m,t}^{[d-h]})$ is a full-rank APPT boundary spectrum outside $\mathcal{P}_{m,n}$ (with every head–tail inequality $G_k > 0$ strict). All algebraic identities below are verified symbolically and with exact `Fraction` arithmetic in `verify_prop43_regime.py`.

1. **Square systems ($n = m \ge 53$).**
   Since $d = m^2$, $r_m = m(m-1)/2 = d - s_m$, so $h = r_m$ is the unique admissible multiplicity. At $n = m$, $(m-1)m$ is even, so $P^{\mathrm{cen}}_{m,m} = 1/(m^2 - 1)$ and
   $$\frac{m^2+8}{(m^2+2)^2} - \frac{1}{m^2-1} = \frac{3(m-2)(m+2)}{(m-1)(m+1)(m^2+2)^2} > 0,$$
   hence $\max_{\mathcal{P}_{m,m}} F = (m^2+8)/(m^2+2)^2$. Setting $t = (m+3)/2 > 1$ (also $t = m/2$), `verify_prop43_regime.py` factors $F(\boldsymbol{\lambda}_{m,m,r_m,(m+3)/2}) - (m^2+8)/(m^2+2)^2$ into a rational function whose numerator (degree 7 in $m$, leading coefficient $1$) and denominator both have **all strictly positive coefficients** upon substituting $m = 53 + u$ ($u \ge 0$). Thus $F > \max_{\mathcal{P}_{m,m}} F$ for every integer $m \ge 53$. At $m = 52$ ($h = 1326$), clearing denominators in $(m^2+8)/(m^2+2)^2 - F(\boldsymbol{\lambda}_{52,52,1326,t})$ yields a polynomial in $t$ with **zero** real roots in $(1, \infty)$ (verified via `sympy.real_roots`) and strictly positive value at $t = 28$ ($+1.631 \times 10^{-10}$); since the denominator is strictly positive for $t > 1$, $m = 53$ is the exact smallest square dimension where Proposition 4.3 exceeds $\max_{\mathcal{P}_{m,m}} F$.

2. **Quadratic band ($m \ge 16$, $4m \le n \le \lfloor m^2/4 \rfloor$).**
   For $m \ge 16$ and $n \ge 4m$, the polynomial $q_m(x) = mx^2 - 4(m^2-2)x + 4m$ of `arXiv:2611.01492` Section 4.3 satisfies $q_m(4m) = 36m > 0$ (and $q_m$ has positive leading coeff and vertex $< 4m$ since $q_m'(4m) = 4m^2 + 8 > 0$), so $n > n^*(m)$ and $\max_{\mathcal{P}_{m,n}} F = P^{\mathrm{cen}}_{m,n} \le \frac{m}{(m^2-1)n}$. Choose $t = 2$ (giving $C = (m+1)/2$, $B = (m+3)/2$, $A = m + 5/2 > B > C > 0$) and $h = \lfloor mn/2 \rfloor = mn/2 - \epsilon$ with $\epsilon \in \{0, 1/2\}$. The multiplicity bounds hold for all $m \ge 16, n \ge 4m$ since $h \ge 2m^2 - 1/2 > m(m-1)/2 = r_m$ and $d - h \ge 2m^2 > m(m+1)/2 = s_m$. Direct simplification (`verify_prop43_regime.py`) gives
   $$F(\boldsymbol{\lambda}_{m,n,h,2}) - \frac{m}{(m^2-1)n} = \frac{Q_{m,\epsilon}(n)}{n(m-1)(m+1)(m^2n + 2mn + m + 2 - 2\epsilon)^2},$$
   where
   $$Q_{m,\epsilon}(n) = -m(4m+5)n^2 + (m+2)(m^3 + 4m^2 - 3m - 8 + 4\epsilon)n - m(m + 2 - 2\epsilon)^2.$$
   The denominator is manifestly strictly positive for all $m \ge 2, n \ge 1, \epsilon \in \{0, 1/2\}$, and $Q_{m,\epsilon}(n)$ is a strictly concave quadratic in $n$ (coefficient $-m(4m+5) < 0$). Expanding $Q_{m,\epsilon}(4m)$ and $Q_{m,\epsilon}(m^2/4)$ in $m = 16 + u$ ($u \ge 0$) yields all strictly positive coefficients for both $\epsilon = 0$ and $\epsilon = 1/2$ (`verify_prop43_regime.py`). By concavity, $Q_{m,\epsilon}(n) > 0$ for every real $n \in [4m, m^2/4]$, hence every integer $4m \le n \le \lfloor m^2/4 \rfloor$ and every $m \ge 16$. (For $m = 16, 17, 18, 19$, exact `Fraction` evaluations also confirm every single integer pair directly.)

3. **Additional exact witnesses & asymptotics.** `verify_prop43_regime.py` verifies exact `Fraction` positivity of $F - \max_{\mathcal{P}_{m,n}} F$ at $(10,38)$, $(10,39)$, $(10,40)$, $(11,40)$, $(53,53)$, $(80,80)$, $(80,1600)$, $(100,100)$, $(100,2000)$, $(100,2400)$, and $(100,2500)$, and confirms $\lim_{m\to\infty} m^2(d F(\boldsymbol{\lambda}_{m,\alpha m, d/2, \gamma m}) - 1) = \frac{\alpha + 4(1+2\gamma)^2}{\alpha(1+2\gamma)^2} \to 1 + 4/\alpha$ as $\gamma \to 0^+$ (and threshold $c < 1/4$ at $n = c m^2, t = 2$, where the leading coefficient of the numerator in $m^5$ is $-c(4c-1)$).

---

## What Remains Open

- For $m = 6$, equality $\max_{\mathrm{APPT}} F = \max_{\mathrm{AS}} F$ is closed for $6 \le n \le 22$ (Theorem 1 here), $n \ge 68$ in print (`arXiv:2611.01492` Theorem A / Corollary 5.2), and $23 \le n \le 67$ via the Lean formalization reported in `SixRowMaximumPurity.html` (pending official merge).
- Open for PC-011173:
  1. $m \in \{7, 8, 9\}$ with $m \le n < (m+1)^2$: whether $\max_{\mathrm{APPT}} F = \max_{\mathcal{P}_{m,n}} F = \max_{\mathrm{AS}} F$ (our numerical scans found no counterexample).
  2. $m \ge 10$ with $m \le n < (m+1)^2$: whether $\max_{\mathrm{APPT}} F > \max_{\mathrm{AS}} F$ (in particular, whether any of the Theorem B / Proposition 4.3 spectra that exceed $\max_{\mathcal{P}_{m,n}} F$ are outside $\Lambda^{\mathrm{AS}}_{m,n}$, and if so whether *all* AS spectra have strictly smaller purity).

---

## Reproduction Commands

All commands run on 1 CPU core (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`), `< 3 GB` RAM:

```bash
# 1. Pure-integer verification of all 17 m=6 certificates (zero numpy/scipy/HiGHS, ~1.0 s)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-011173/verify_m6.py

# 2. Exact symbolic + Fraction verification of Theorem 2 (Prop. 4.3 regimes, ~1 s)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-011173/verify_prop43_regime.py

# 3. (Optional) Regenerate m=6 certificates from scratch using HiGHS (~18 min total)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-011173/generate_m6_certs.py
```

---

## References (All Opened Directly)

- Anh T. Tran, *Purity maxima, absolute separability, and spectral volumes of absolutely PPT states*, `arXiv:2611.01492v1` (2026) — Theorem A, Theorem B, Theorem C, Lemma 2.2, Proposition 4.3, Section 4.3, Corollary 5.2, Proposition 6.1.
- Anh T. Tran, *Maximum purity of absolutely separable and absolutely PPT states in qutrit–qudit systems*, `arXiv:2611.01306` (2026) — Eq. (2.3) ($K, \widetilde{K}$ matrices).
- Anh T. Tran, *Spectral optimization for absolutely PPT states: purity, entropy, and volume decay*, `arXiv:2609.18568` (2026).
- S. Arunachalam, N. Johnston, and V. Russo, *Is absolute separability determined by the partial transpose?*, `arXiv:1405.5853v3` (2015), *Quantum Inf. Comput.* 15, 694–720 — Section 5 (realignment, Choi, and Breuer–Hall maps cannot detect APPT states).
- trureturing mdBook, `FiveRowMaximumPurity.html` (snapshot `cf0f6fa`, 2026-10-24) and `SixRowMaximumPurity.html` (snapshot `cf0f6fa`, 2026-11-12, Theorem 1.5, 1.8, 1.9, 1.15).
- *(Not opened / not cited directly: Zenodo records `24779903` and `24733683` returned HTTP 403 and were not bypassed; `arXiv:2608.03390` Conjecture 6.7 is cited as restated in `arXiv:2611.01492` Conjecture 1.1.)*

# PC-013093 — Generic Independence of Short Lie Brackets of Quantum Controls

## Summary of Results

Let $L_g$ be the real free Lie algebra on $g \ge 2$ generators $x_1,\dots,x_g$, let $L_g^{\le k} \subseteq L_g$ be the subspace spanned by all Lie brackets (including the generators) with at most $k$ letters, and let $L_g^{\mathrm{hom},\ell} \subseteq L_g$ be the homogeneous degree-$\ell$ component. By Witt's formula,
$$\dim L_g^{\mathrm{hom},\ell} = a_g(\ell) := \frac{1}{\ell}\sum_{d \mid \ell} \mu(d)\,g^{\ell/d}, \qquad r(g,k) := \dim L_g^{\le k} = \sum_{\ell=1}^k a_g(\ell).$$
For $A = (A_1,\dots,A_g) \in \mathfrak{su}(D)^g$ (or $\mathfrak{sl}_D(\mathbb{C})^g$), let $\mathrm{ev}_A : L_g \to \mathfrak{su}(D)$ (resp. $\mathfrak{sl}_D(\mathbb{C})$) be the unique Lie algebra homomorphism sending $x_s \mapsto A_s$.

We do **not** resolve the full conjecture for all $(D,g,k)$ simultaneously (in particular, for $k=3$ only the single dimension $D = D_{\min}(g,3)$ remains open for all $g \ge 46$, plus at most $4$ dimensions $D \in [D_{\min}(g,3),\, D_{\min}(g,3)+c_g-1]$ with $c_g \le 5$ for $11 \le g \le 45$; and the sharp top-order regime $k \in (2\lfloor \log_g D\rfloor, k_{\max}(D,g)]$ for $k \ge 4$ remains open). Instead, we establish five self-contained, rigorous theorems plus exhaustive exact finite certificates:

1. **Theorem 1 (Complete resolution of $k = 2$ for all $D \ge 2, g \ge 2$).** For every $D \ge 2$ and every $g \ge 2$, under any probability law with a density on $\mathfrak{su}(D)^g$,
   $$\dim \mathrm{ev}_A(L_g^{\le 2}) = \min\!\left(\binom{g+1}{2},\, D^2 - 1\right) \qquad \text{almost surely.}$$
   In particular, whenever $\dim L_g^{\le 2} = \binom{g+1}{2} \le D^2 - 1$, $\mathrm{ev}_A|_{L_g^{\le 2}}$ is injective almost surely.

2. **Theorem 2 (Explicit zero-randomness $k = 3$ construction with optimal leading constant $1/\sqrt{3}$).** For every $g \ge 2$ and every $D \ge 2$ satisfying
   $$2\left\lfloor \frac{D}{g} \right\rfloor^2 \ge \left\lfloor \frac{2g+2}{3} \right\rfloor + 3$$
   (in particular, for all $D \ge g\lceil \sqrt{g/3 + 11/6}\rceil = \frac{1}{\sqrt{3}}\,g^{3/2} + O(g)$, matching $D_{\min}(g,3) = \frac{1}{\sqrt{3}}\,g^{3/2} + O(\sqrt{g})$ to leading factor $1 + o(1)$), an explicit prime-diagonal + $\{0,1\}$ $(a+b+c)\bmod 3$ witness proves $\mathrm{ev}_A|_{L_g^{\le 3}}$ is injective almost surely. Combined with exact modular certificates, this holds for **all** $D \ge D_{\min}(g,3)$ for every $2 \le g \le 10$ as well.

3. **Theorem 2' (Near-complete $k = 3$: within $1$ of $D_{\min}(g,3)$ for all $g \ge 46$).** Using a self-contained Rado–Edmonds subspace spanning lemma (Lemma 2A) applied to generic diagonal + dense off-diagonal perturbations $A_s(\varepsilon) = D_s + \varepsilon B_s$ (including intra-group edges), $\mathrm{ev}_A|_{L_g^{\le 3}}$ is injective almost surely for:
   - **all** $g \ge 46$ and **all** $D \ge D_{\min}(g,3) + 1$ (pure elementary analytic proof for $g \ge 1000$ + exact $\mathbb{Q}$-arithmetic certificate for $46 \le g \le 999$);
   - **all** $11 \le g \le 45$ and **all** $D \ge D_{\min}(g,3) + c_g$, where $c_g \in \{1,2,3,4,5\}$ is tabulated and verified exactly over $\mathbb{Q}$ (while $2 \le g \le 10$ are covered for all $D \ge D_{\min}(g,3)$).

4. **Theorem 3 (Explicit all-$g$, all-$k$ "hourglass" free-associative embedding).** For every $g \ge 2$, every $k \ge 1$, and every
   $$D \ge \frac{g^{\lfloor k/2\rfloor + 1} + g^{\lceil k/2\rceil + 1} - g - 1}{g - 1},$$
   there exist strictly nilpotent (hence traceless) $\{0,1\}$-matrices $A_1,\dots,A_g \in \mathfrak{sl}_D(\mathbb{Z})$ on which **all** associative words of length $\le k$ (including $I_D$) are linearly independent in $M_D(\mathbb{C})$. Consequently $\mathrm{ev}_A|_{L_g^{\le k}}$ is injective almost surely. For fixed $g \ge 2$, this certifies generic independence of $L_g^{\le k}$ for all $k \le 2\lfloor \log_g\!\frac{(g-1)D+g+1}{2g}\rfloor$ (for $g=2$, all $k \le 2\lfloor \log_2((D+3)/4)\rfloor$, and also odd $k = 2m-1$ when $D \ge 3\cdot 2^m - 3$), matching the optimal slope $2/\log g$ up to an additive $O_g(\log\log D)$ gap below the counting ceiling $k_{\max}(D,g)$.

5. **Theorem 4 (Exact optimal-dimension de Bruijn embedding of homogeneous degrees $L_g^{\mathrm{hom},\ell}$).** For every $g \ge 2$, every $m \ge 1$, and every $D \ge g^m$, taking $C = I_g + J_g$ and the weighted de Bruijn shift operators on $[g]^m$, **all** $g^\ell$ associative monomials of length $\ell$ are linearly independent in $M_{g^m}(\mathbb{C})$ for every $m \le \ell \le 2m$ (forming a basis of $M_{g^m}(\mathbb{C})$ at $\ell = 2m$). Hence $\mathrm{ev}_A|_{L_g^{\mathrm{hom},\ell}}$ is injective almost surely for all $1 \le \ell \le 2\lfloor \log_g D\rfloor$.

6. **Exact finite certificates.** Exact $\mathbb{Q}$-arithmetic certifies the six Theorem 1 base cases (`thm1_base_witnesses.json`) and the Theorem 2' closed-form $(\alpha', \beta')$ certificates for all $11 \le g \le 999$ (`verify_k3_thm2prime.py`). Exact arithmetic modulo $P = 10^9 + 7$ (rigorously certifying full rank over $\mathbb{Z}, \mathbb{Q}, \mathbb{C}$, and hence a.s. on $\mathfrak{su}(D')^g$ for all $D' \ge D$) verifies:
   - all 366 maximal $(D,g,k)$ triples with $2 \le D \le 10$, $g \ge 2$, and $r(g,k) \le D^2 - 1$ (covering every valid $(D,g,k)$ with $D \le 10$ by monotonicity in $k$);
   - all $k = 3$ gap cases at $D = D_{\min}(g,3)$ for $2 \le g \le 10$ (covering all $D \ge D_{\min}(g,3)$ for $g \le 10$);
   - $(D,g,k) = (12,2,9)$ ($127/127$), $(16,2,10)$ ($226/226$), and $(15,3,6)$ ($196/196$), certifying Lloyd–Maity Conjecture III ($g=2$) for all $k \le 10$ and all $D$ with $r(2,k) \le D^2 - 1$.

---

## Context and Prior Literature

- **Lloyd and Maity (2019), arXiv:1901.03431, Sec. III, Conjecture III:** States the $g=2$ case (*"the set of all linearly independent nested commutators in the free Lie algebra of $A$ and $B$ are linearly independent in $\mathfrak{su}(d)$"*), verified numerically for $d \le 20$ and order $k \le 11$.
- **Jia and Capel (2024), *Quantum* 8, 1331, arXiv:2301.08241v3, Sec. 6.2–6.3:** Recalls Witt's formula (Theorem 3), proves Lemma 4 (almost every tuple in $\mathfrak{su}(n)^g$ attains the minimum Lie-length), and poses Conjecture 6 ($\mathtt{Lie}\ell(S) = \Theta(\log n)$ a.s.).
- **trureturing `GenericLieLength.html` (last updated 2026-10-14, snapshot `cf0f6fa`):** Theorem 1.4 proves Conjecture 6 in Lean with $c = 1/\log(g+1)$ and $C = 32/\log 2$ (via an anchored-heap spanning witness and Theorem 1.2's determinant polynomial argument), explicitly noting that *"The optimal upper constant and Lloyd–Maity Conjecture III remain open."*

Note: Theorems 1–4 address generic linear independence of short Lie brackets ($L_g^{\le k}$ and $L_g^{\mathrm{hom},\ell}$) directly, without improving the spanning constant $C = 32/\log 2$ of Theorem 1.4.

---

## Lemma 0 (Algebraic Reduction and Monotonicity)

Fix $D \ge 2$, $g \ge 2$, $k \ge 1$, and $t \le \min(r(g,k), D^2 - 1)$. The following are equivalent:
1. $\dim \mathrm{ev}_A(L_g^{\le k}) \ge t$ almost surely under every probability law with a density (w.r.t. Lebesgue measure) on $\mathfrak{su}(D)^g$.
2. There exists $A \in \mathfrak{sl}_D(\mathbb{C})^g$ such that $\dim_{\mathbb{C}} \mathrm{ev}_A(L_g^{\le k}(\mathbb{C})) \ge t$, where $L_g^{\le k}(\mathbb{C}) := L_g^{\le k} \otimes_{\mathbb{R}} \mathbb{C}$.

Moreover, (2) is implied by:
3. There exist $A \in \mathfrak{sl}_D(\mathbb{Z})^g$ and a prime $p$ such that $\mathrm{rank}_{\mathbb{F}_p}(\mathrm{ev}_{A \bmod p}(L_g^{\le k}(\mathbb{F}_p))) \ge t$.

**Proof.** Fix the real basis $\{i(E_{hh}-E_{DD}) : 1 \le h \le D-1\} \cup \{E_{jk}-E_{kj},\, i(E_{jk}+E_{kj}) : 1 \le j < k \le D\}$ of $\mathfrak{su}(D)$, inducing an $\mathbb{R}$-linear isomorphism $\varphi : \mathbb{R}^{D^2-1} \xrightarrow{\sim} \mathfrak{su}(D)$ whose complexification $\varphi_{\mathbb{C}} : \mathbb{C}^{D^2-1} \xrightarrow{\sim} \mathfrak{sl}_D(\mathbb{C})$ is a $\mathbb{C}$-linear isomorphism. Fix a Hall/Lyndon basis $w_1,\dots,w_r$ of $L_g^{\le k}$ (with integer bracket coefficients in the free associative algebra). Let $M(z) \in \mathbb{C}^{(D^2-1)\times r}$ be the matrix with $m$-th column $\varphi_{\mathbb{C}}^{-1}(w_m(\varphi_{\mathbb{C}}(z_1),\dots,\varphi_{\mathbb{C}}(z_g)))$, whose entries are polynomials in $z \in \mathbb{C}^{g(D^2-1)}$.

We have $\mathrm{rank}\, M(z) < t$ iff all $t \times t$ minors of $M(z)$ vanish. If (2) holds, some $t \times t$ minor $P(z) \in \mathbb{C}[z]$ is nonzero at some $z_0$, hence is a nonzero polynomial in $\mathbb{C}[z]$. Because $\mathbb{R}^{g(D^2-1)}$ is Zariski-dense in $\mathbb{C}^{g(D^2-1)}$, the restriction $P|_{\mathbb{R}^{g(D^2-1)}}$ is a nonzero real polynomial. Its zero set has Lebesgue measure $0$ (by induction on the number of variables and Fubini's theorem), giving (1). Conversely, (1) implies (2) since $\mathfrak{su}(D) \subset \mathfrak{sl}_D(\mathbb{C})$.

For (3) $\Rightarrow$ (2), use the $\mathbb{Z}$-basis $\{E_{hh}-E_{DD} : 1 \le h \le D-1\} \cup \{E_{jk} : j \ne k\}$ of $\mathfrak{sl}_D(\mathbb{Z})$; the coordinates of any traceless matrix $X$ are simply its entries omitting $X_{DD}$ (valid over $\mathbb{Z}$ and over $\mathbb{F}_p$ even if $p \mid D$, since $X_{DD} = -\sum_{h=1}^{D-1} X_{hh}$). The bracket evaluations $w_m(A)$ have integer entries, so a $t \times t$ minor nonzero mod $p$ is a nonzero integer, hence nonzero over $\mathbb{Q}$ and $\mathbb{C}$.

**Monotonicity.** If (2) holds with $t = r(g,k)$ at $(D,g,k)$, then:
- It holds at $(D',g,k')$ for all $D' \ge D$ and $1 \le k' \le k$ (embed $\mathfrak{sl}_D \hookrightarrow \mathfrak{sl}_{D'}$ in a principal $D\times D$ block and restrict to $L_g^{\le k'} \subseteq L_g^{\le k}$).
- It holds at $(D,g',k)$ for all $2 \le g' \le g$ (drop generators $A_{g'+1},\dots,A_g$).
- If $\mathrm{ev}_A(L_g^{\le k}) = \mathfrak{sl}_D(\mathbb{C})$ (surjectivity), then $\mathrm{ev}_{(A,0,\dots,0)}(L_{g'}^{\le k}) = \mathfrak{sl}_D(\mathbb{C})$ for all $g' \ge g$. $\square$

---

## Theorem 1 (Complete Resolution for $k = 2$)

**Theorem 1.** *For all integers $D \ge 2$ and $g \ge 2$, a generic tuple $A = (A_1,\dots,A_g) \in \mathfrak{sl}_D(\mathbb{C})^g$ satisfies*
$$\dim_{\mathbb{C}} \mathrm{ev}_A(L_g^{\le 2}(\mathbb{C})) = \min\!\left(\binom{g+1}{2},\, D^2 - 1\right).$$
*By Lemma 0, $\mathrm{ev}_A|_{L_g^{\le 2}}$ is injective almost surely whenever $\binom{g+1}{2} \le D^2 - 1$.*

We first prove two elementary helper lemmas.

### Lemma 1A (Shifted Centralizer Bound)
*For every $m_0 \ge 1$, every $Y \in M_{m_0}(\mathbb{C})$, and every $\alpha \in \mathbb{C}$,*
$$\dim\ker_{\mathfrak{gl}_{m_0}}(\mathrm{ad}(Y) - \alpha I) \le \dim Z_{\mathfrak{gl}_{m_0}}(Y).$$
*Consequently, for any fixed $C \in \mathfrak{sl}_{m_0}(\mathbb{C})$ and any $(\alpha_1,\alpha_2) \in \mathbb{C}^2$, the variety*
$$\mathcal{Z} := \{(X_1,X_2) \in \mathfrak{sl}_{m_0}(\mathbb{C})^2 : [X_1,X_2] + \alpha_1 X_1 + \alpha_2 X_2 = -C\}$$
*satisfies $\dim \mathcal{Z} \le m_0^2 + m_0 - 2 = (m_0^2 - 1) + (m_0 - 1)$.*

**Proof.** Decompose $\mathbb{C}^{m_0} = \bigoplus_{\mu \in \mathrm{spec}(Y)} V_\mu$ into generalized eigenspaces of $Y$. If $YX - XY = \alpha X$, induction on $j$ gives $(Y - (\mu+\alpha)I)^j X = X(Y - \mu I)^j$, so $X(V_\mu) \subseteq V_{\mu+\alpha}$. Decomposing each $V_\mu$ into Jordan blocks of sizes $a_{\mu,1}, a_{\mu,2}, \dots$, we verify that for two nilpotent Jordan blocks $N_a, N_b$ (with $N_k e_1 = 0, N_k e_j = e_{j-1}$), $\dim\{X \in \mathbb{C}^{b\times a} : N_b X = X N_a\} = \min(a,b)$: writing columns $x_1,\dots,x_a$ of $X$, the relation says $N_b x_1 = 0$ and $N_b x_j = x_{j-1}$ ($2 \le j \le a$), so $x_a$ uniquely determines $x_1,\dots,x_a$ subject only to $N_b^a x_a = 0$, which has solution dimension $\min(a,b)$. Hence, setting $n_{\mu,r} := \#\{i : a_{\mu,i} \ge r\}$ and using $\min(a,b) = \sum_{r\ge 1} \mathbf{1}_{a\ge r}\mathbf{1}_{b\ge r}$ and AM–GM,
$$\dim\ker_{\mathfrak{gl}_{m_0}}(\mathrm{ad}(Y) - \alpha I) = \sum_\mu \sum_{i,j} \min(a_{\mu,i}, a_{\mu+\alpha,j}) = \sum_\mu \sum_{r\ge 1} n_{\mu,r} n_{\mu+\alpha,r} \le \sum_\mu \sum_{r\ge 1} n_{\mu,r}^2 = \dim Z_{\mathfrak{gl}_{m_0}}(Y).$$

For the bound on $\mathcal{Z}$, swapping $(X_1,X_2) \mapsto (X_2,X_1)$ (and replacing $(C,\alpha_1,\alpha_2) \mapsto (-C,-\alpha_2,-\alpha_1)$) if needed, assume either $\alpha_1 = \alpha_2 = 0$ or $\alpha_1 \ne 0$. Rewrite the equation as $(\alpha_1 I - \mathrm{ad}(X_2)) X_1 = -\alpha_2 X_2 - C$. For each fixed $X_2 \in \mathfrak{sl}_{m_0}$, the fiber in $X_1 \in \mathfrak{sl}_{m_0}$ is empty or an affine translate of $\ker_{\mathfrak{sl}_{m_0}}(\alpha_1 I - \mathrm{ad}(X_2))$. Stratify $\mathfrak{sl}_{m_0}(\mathbb{C})$ into the finitely many Segre strata with fixed Jordan partition sizes and $\ell \le m_0$ distinct eigenvalues. On a stratum, the similarity orbit of $X_2$ has dimension $m_0^2 - \dim Z_{\mathfrak{gl}_{m_0}}(X_2)$, and the distinct eigenvalues (constrained by $\sum n_a \mu_a = 0$ with positive multiplicities $n_a$) contribute at most $\ell - 1$ continuous parameters.
- **If $\alpha_1 = 0$:** $I_{m_0} \in \ker_{\mathfrak{gl}_{m_0}}(\mathrm{ad}(X_2))$, so $\dim\ker_{\mathfrak{sl}_{m_0}}(\mathrm{ad}(X_2)) = \dim Z_{\mathfrak{gl}_{m_0}}(X_2) - 1$. Thus stratum dim $+$ fiber dim $\le (\ell - 1) + (m_0^2 - \dim Z) + (\dim Z - 1) = m_0^2 + \ell - 2 \le m_0^2 + m_0 - 2$.
- **If $\alpha_1 \ne 0$:** Every $X_1$ with $[X_2, X_1] = \alpha_1 X_1$ automatically has $\mathrm{tr}(X_1) = 0$. On the open subset of the stratum where no two eigenvalues satisfy $\mu_a - \mu_b = \alpha_1$, the fiber has dimension $0$, so total dimension $\le m_0^2 - 1 \le m_0^2 + m_0 - 2$ (for $m_0 \ge 1$). On each closed subset where some pair of distinct eigenvalues satisfies $\mu_a - \mu_b = \alpha_1$ (forcing $\ell \ge 2$), the two linear equations $\sum n_c \mu_c = 0$ and $\mu_a - \mu_b = \alpha_1$ are linearly independent (proportionality would require $\ell = 2$ and $n_a = -n_b$, impossible since $n_a, n_b \ge 1$), so the eigenvalue parameters have dimension at most $\ell - 2$. By the first part, stratum dim $+$ fiber dim $\le (\ell - 2) + (m_0^2 - \dim Z) + \dim Z = m_0^2 + \ell - 2 \le m_0^2 + m_0 - 2$. $\square$

### Lemma 1B (Subspaces of Rank-$\le 2$ Bivectors)
*If $W \subseteq \Lambda^2 \mathbb{C}^g$ ($g \ge 2$) is a linear subspace in which every nonzero element has rank $2$ (i.e., is decomposable), then $\dim W \le \max(g - 1, 3)$.*

**Proof.** If $\dim W \le 1$, the bound holds. Otherwise pick linearly independent $\omega_1, \omega_2 \in W$, with 2-planes $P_1, P_2$. Since $\omega_1 + \omega_2$ is decomposable, $\omega_1 \wedge \omega_2 = 0$, so $P_1, P_2$ span a 3-plane $U_3$ and meet in a line $\mathbb{C}e_1$; write $\omega_1 = e_1 \wedge e_2$, $\omega_2 = e_1 \wedge e_3$. If $e_1 \wedge \omega = 0$ for all $\omega \in W$, then $W \subseteq e_1 \wedge \mathbb{C}^g$, giving $\dim W \le g - 1$. Otherwise pick $\omega_3 \in W$ with $e_1 \wedge \omega_3 \ne 0$; its 2-plane $P_3$ must meet both $P_1$ and $P_2$ nontrivially (since $\omega_3 \wedge \omega_1 = \omega_3 \wedge \omega_2 = 0$) without containing $e_1$, giving nonzero $v_2 \in P_3 \cap P_1$ and $v_3 \in P_3 \cap P_2$ outside $\mathbb{C}e_1$. Hence $P_3 = \mathrm{span}(v_2,v_3) \subset U_3$ and $P_1 \cap P_2 \cap P_3 = \{0\}$. For any nonzero $\omega \in W$ with 2-plane $P$, $P$ must meet $P_1, P_2, P_3$ nontrivially; if $P \not\subset U_3$, then $\dim(P \cap U_3) \le 1$, forcing $P \cap U_3 \subseteq P_1 \cap P_2 \cap P_3 = \{0\}$, a contradiction. Thus $W \subseteq \Lambda^2 U_3$, so $\dim W \le 3$. $\square$

### Proof of Theorem 1

We induct on $D$.

**Base cases $D \in \{2,3,4,5\}$.** Exact rational Gaussian elimination in `verify_all.py` (data saved in `thm1_base_witnesses.json`) verifies integer traceless witnesses for:
- $(D,g) = (2,2)$: rank $3 = 2^2 - 1$ (seed `2201`);
- $(D,g) = (3,3)$: rank $6 = \binom{4}{2}$ (seed `3301`), and $(3,4)$: rank $8 = 3^2 - 1$ (seed `3401`);
- $(D,g) = (4,5)$: rank $15 = 4^2 - 1$ (seed `4501`);
- $(D,g) = (5,6)$: rank $21 = \binom{7}{2}$ (seed `5601`), and $(5,7)$: rank $24 = 5^2 - 1$ (seed `5701`).
By monotonicity (Lemma 0), these cover every $g \ge 2$ for $D = 2, 3, 4, 5$.

**Inductive step $d \to d + 1$ ($d \ge 5$).** Assume the theorem holds at $d$, and fix $g \ge 2$. Let $g_{\max}(D)$ be the largest integer with $\binom{g_{\max}+1}{2} \le D^2 - 1$.
- If $\binom{g+1}{2} \le d^2 - 1$, embed $\mathfrak{sl}_d \hookrightarrow \mathfrak{sl}_{d+1}$ in the bottom-right block and apply the inductive hypothesis.
- If $g > g_{\max}(d+1) + 1$, surjectivity follows from the case $g = g_{\max}(d+1) + 1$ by monotonicity.

So assume $d^2 \le \binom{g+1}{2}$ and $g \le g_{\max}(d+1) + 1$. Since $(g_{\max}(d+1)+\frac{1}{2})^2 \le 2(d+1)^2 - \frac{7}{4} < 2(d+1)^2$, we have
$$g \le \sqrt{2}(d+1) + \frac{1}{2} < d^2 - 1 \qquad (\text{for all } d \ge 5).$$
Put $m := \min(\binom{g+1}{2}, (d+1)^2 - 1) - (d^2 - 1)$, so $1 \le m \le 2d + 1$.

Represent any $w \in L_g^{\le 2}(\mathbb{C})$ uniquely as $w = (\alpha, B)$ with $\alpha \in \mathbb{C}^g$ and skew-symmetric $B = (\beta_{st}) \in \mathbb{C}^{g\times g}$ ($\beta_{ts} = -\beta_{st}, \beta_{tt} = 0$):
$$w(x_1,\dots,x_g) = \sum_{t=1}^g \alpha_t x_t + \sum_{1 \le s < t \le g} \beta_{st}[x_s, x_t].$$
For $A = (A_1,\dots,A_g) \in \mathfrak{sl}_d(\mathbb{C})^g$, define the $d \times gd$ matrices $M_w(A) = [R_1(w)(A) \mid \cdots \mid R_g(w)(A)]$ and $L_w(A) = [L_1(w)(A)^T \mid \cdots \mid L_g(w)(A)^T]$, where
$$R_t(w)(A) := \alpha_t I_d + \sum_{s=1}^g \beta_{st} A_s, \qquad L_s(w)(A) := \alpha_s I_d + \sum_{t=1}^g \beta_{st} A_t.$$
Notice the exact duality: setting $A' := (-A_1^T,\dots,-A_g^T) \in \mathfrak{sl}_d(\mathbb{C})^g$, we have $w(A') = -w(A)^T$ and $R_a(w)(A') = L_a(w)(A)^T$ for all $a$.

**Step 1 (Non-degeneracy of $M_w$ and $L_w$ on $K_A$).** Define
$$\mathcal{B}_R := \{A \in \mathfrak{sl}_d(\mathbb{C})^g : \exists\, w \in L_g^{\le 2}(\mathbb{C})\setminus\{0\},\; \exists\, \xi \in \mathbb{C}^d\setminus\{0\},\; w(A) = 0 \text{ and } \xi^T M_w(A) = 0\}.$$
As the projection of a closed subset of $\mathfrak{sl}_d(\mathbb{C})^g \times \mathbb{P}(L_g^{\le 2}(\mathbb{C})) \times \mathbb{P}^{d-1}$ along a projective factor, $\mathcal{B}_R$ is Zariski-closed. Stratify its preimage by the even integer $s = \mathrm{rank}(B) \in \{0, 2, 4, \dots, 2\lfloor g/2\rfloor\}$, writing $\mathcal{I}_s$ for the stratum.

- For $s = 0$ ($B = 0$), $\xi^T R_t(w)(A) = \alpha_t \xi^T = 0$ for all $t$ implies $\alpha = 0$, contradiction. Hence $\mathcal{I}_0 = \emptyset$.
- For $s = 2q \ge 2$, contracting $\alpha_t \xi^T + \sum_r \beta_{rt}(\xi^T A_r) = 0$ with any $y \in \ker(B)$ gives $(\alpha^T y)\xi^T = 0$, so $\alpha \in \ker(B)^\perp = \mathrm{col}(B)$. Let $\mathcal{P}_s := \{([\xi], [(\alpha,B)]) : \mathrm{rank}(B) = s,\; \alpha \in \mathrm{col}(B)\}$. Counting $[\xi] \in \mathbb{P}^{d-1}$ ($d-1$), $U_0 = \mathrm{col}(B) \in \mathrm{Gr}(s,g)$ ($s(g-s)$), nondegenerate skew $B$ on $U_0$ ($\binom{s}{2}$), $\alpha \in U_0$ ($s$), minus $1$ for scaling $(\alpha,B)$ gives
  $$\dim \mathcal{P}_s = d - 2 + sg - \frac{s(s-1)}{2}.$$
  Fix any point $p = ([\xi], [(\alpha,B)]) \in \mathcal{P}_s$. Under the action of $\mathrm{GL}_d(\mathbb{C}) \times \mathrm{GL}_g(\mathbb{C})$ (with $A_i' = \sum_a h_{ia} A_a$, transforming $(\alpha, B) \mapsto (h^{-T}\alpha, h^{-T} B h^{-1})$ and $M_{w'}(A') = M_w(A)(h^{-1} \otimes I_d)$, preserving $\mathcal{I}_s$ and $\mathcal{P}_s$), we may assume $\xi = e_1$, $B = \operatorname{diag}(J_2^{\oplus q}, 0_{g-s})$ where $J_2 = \begin{pmatrix}0&1\\-1&0\end{pmatrix}$, and $\alpha = (\alpha_1,\dots,\alpha_s,0,\dots,0)$. Then:
  - $A_{s+1},\dots,A_g \in \mathfrak{sl}_d(\mathbb{C})$ are unconstrained (dimension $(g-s)(d^2-1)$).
  - The equations $e_1^T R_{2j-1}(w) = e_1^T(\alpha_{2j-1} I_d - A_{2j}) = 0$ and $e_1^T R_{2j}(w) = e_1^T(\alpha_{2j} I_d + A_{2j-1}) = 0$ force each $A_i$ ($1 \le i \le s$) to have the block form
    $$A_i = \begin{pmatrix} \lambda_i & 0_{1\times m_0} \\ v_i & \tilde{A}_i \end{pmatrix}, \qquad m_0 := d-1, \quad \mathrm{tr}(\tilde{A}_i) = -\lambda_i,$$
    with fixed $\lambda_{2j-1} = -\alpha_{2j}$, $\lambda_{2j} = \alpha_{2j-1}$, free $v_i \in \mathbb{C}^{m_0}$ (dimension $s m_0$), and $\tilde{A}_i \in M_{m_0}(\mathbb{C})$ of trace $-\lambda_i$.
  - Putting $X_i := \tilde{A}_i + \frac{\lambda_i}{m_0} I_{m_0} \in \mathfrak{sl}_{m_0}(\mathbb{C})$ and noting $\sum_{i=1}^s \alpha_i \lambda_i = \sum_{j=1}^q (-\alpha_{2j-1}\alpha_{2j} + \alpha_{2j}\alpha_{2j-1}) = 0$, the bottom-right $m_0 \times m_0$ block of $w(A) = 0$ is
    $$\sum_{j=1}^q [X_{2j-1}, X_{2j}] + \sum_{i=1}^s \alpha_i X_i = 0 \qquad \text{in } \mathfrak{sl}_{m_0}(\mathbb{C}).$$
    Fixing $X_3,\dots,X_s \in \mathfrak{sl}_{m_0}(\mathbb{C})$ arbitrarily (dimension $(s-2)(m_0^2-1)$) and applying Lemma 1A to $(X_1,X_2)$ bounds the solution dimension of $(X_1,\dots,X_s)$ by $(s-2)(m_0^2-1) + m_0^2 + m_0 - 2 = s(m_0^2-1) - m_0(m_0-1)$.
  - Combining, and using $m_0^2 - 1 + m_0 = d^2 - d - 1 = (d^2-1) - d$ and $m_0(m_0-1) = d^2 - 3d + 2$, every fiber $\pi^{-1}(p)$ over $\mathcal{P}_s$ has dimension at most
    $$g(d^2 - 1) - sd - (d^2 - 3d + 2).$$
  Therefore, by the fiber dimension theorem,
  $$\dim \mathfrak{sl}_d(\mathbb{C})^g - \dim \mathcal{I}_s \ge (d-2)^2 + s\!\left(d - g + \frac{s-1}{2}\right).$$
  - For $d = 5$: $g \in \{7, 8\}$ (since $\binom{7}{2} = 21 < 25$ and $g_{\max}(6)+1 = 8$). For $g=8$, evaluating at $s \in \{2,4,6,8\}$ gives $9 + \{-5,-6,-3,4\} \ge 3 > 0$; for $g=7$, $s \in \{2,4,6\}$ gives $9 + \{-3,-2,3\} \ge 6 > 0$.
  - For $d \ge 6$: completing the square gives $s(d - g + \frac{s-1}{2}) \ge -\frac{1}{2}(g - d + \frac{1}{2})^2$. Since $\sqrt{2}d - \frac{1}{2} \le g \le \sqrt{2}(d+1) + \frac{1}{2}$, we have $0 < g - d + \frac{1}{2} \le (\sqrt{2}-1)d + \sqrt{2} + 1 < \sqrt{2}(d-2)$ (equivalent to $d > 3\sqrt{2}+1 \approx 5.243$), so the deficit is strictly positive.

Hence $\dim \mathcal{B}_R < g(d^2-1)$. By the duality $A \mapsto -A^T$, the analogous bad locus $\mathcal{B}_L := \{A : \exists\, w \ne 0,\; \exists\, \xi \ne 0,\; w(A) = 0 \text{ and } \xi^T L_w(A) = 0\}$ is the image of $\mathcal{B}_R$ under $A \mapsto -A^T$, so $\mathcal{B}_L$ is also a proper Zariski-closed subset.

**Step 2 (Bordered perturbation).** Pick $A \in \mathfrak{sl}_d(\mathbb{C})^g$ in the nonempty Zariski-open set where $\mathrm{ev}_A(L_g^{\le 2}) = \mathfrak{sl}_d(\mathbb{C})$ (by IH), $A_1,\dots,A_g$ are linearly independent (since $g < d^2-1$), and $A \notin \mathcal{B}_R \cup \mathcal{B}_L$. Let $K := \ker(\mathrm{ev}_A|_{L_g^{\le 2}})$ ($\dim K \ge m$), and fix an $m$-dimensional subspace $K_0 \subseteq K$. By Step 1, for every $w \in K_0 \setminus \{0\}$ and every $\xi \in \mathbb{C}^d \setminus \{0\}$, we have $\xi^T M_w(A) \ne 0$ and $\xi^T L_w(A) \ne 0$. In particular, for every $\xi \in \mathbb{P}^{d-1}$, the linear maps $w \mapsto \xi^T M_w(A)$ and $w \mapsto \xi^T L_w(A)$ are injective on every subspace of $K_0$, and $\mathrm{rank}\, M_w(A) = \mathrm{rank}\, L_w(A) = d$ for every $w \in K_0 \setminus \{0\}$.

For $u = (u_1,\dots,u_g),\, v = (v_1,\dots,v_g) \in (\mathbb{C}^d)^g \cong \mathbb{C}^{gd}$ and $\varepsilon \in \mathbb{C}$, define
$$C_s(\varepsilon) := \begin{pmatrix} 0 & \varepsilon u_s^T \\ \varepsilon v_s & A_s \end{pmatrix} \in \mathfrak{sl}_{d+1}(\mathbb{C}) \qquad (1 \le s \le g).$$
A direct calculation gives, for every $w = (\alpha, B) \in L_g^{\le 2}(\mathbb{C})$,
$$w(C(\varepsilon)) = \begin{pmatrix} \varepsilon^2 c_w(u,v) & \varepsilon (L_w(A) u)^T \\ \varepsilon M_w(A) v & w(A) + \varepsilon^2 \sum_{s,t} \beta_{st} v_s u_t^T \end{pmatrix}, \qquad c_w(u,v) := u^T (B \otimes I_d) v.$$
Decompose $\mathfrak{sl}_{d+1}(\mathbb{C})$ into the bottom-right traceless block (dim $d^2-1$), the $(2,1)$-column (dim $d$), the $(1,2)$-row (dim $d$), and $\mathbb{C}\cdot\operatorname{diag}(1, -\frac{1}{d} I_d)$ (dim $1$, whose coefficient equals the $(1,1)$-entry; subtracting $\frac{1}{d}$ times that $O(\varepsilon^2)$ entry from the bottom-right block keeps the latter strictly $w(A) + O(\varepsilon^2)$). Choosing a basis $S_0$ of a complement of $K$ mapping to a basis of $\mathfrak{sl}_d(\mathbb{C})$ together with a basis of $K_0$, and letting $V(v), U(u) \in \mathbb{C}^{d \times m}$ and $c(u,v) \in \mathbb{C}^{1 \times m}$ be the matrices whose columns are $M_w(A)v$, $L_w(A)u$, and $c_w(u,v)$ as $w$ runs over the basis of $K_0$, the evaluation matrix has the form
$$\begin{pmatrix} I_{d^2-1} + O(\varepsilon^2) & O(\varepsilon^2) \\ O(\varepsilon) & \varepsilon V(v) \\ O(\varepsilon) & \varepsilon U(u) \\ O(\varepsilon^2) & \varepsilon^2 c(u,v) \end{pmatrix}.$$
Multiplying the $V$- and $U$-rows by $\varepsilon^{-1}$ and the last row by $\varepsilon^{-2}$ yields a block matrix whose $\varepsilon \to 0$ limit is block lower-triangular with diagonal blocks $I_{d^2-1}$ and
$$\Omega(u,v) := \begin{pmatrix} V(v) \\ U(u) \\ c(u,v) \end{pmatrix} \in \mathbb{C}^{(2d+1)\times m}.$$
Thus, to obtain rank $d^2 - 1 + m$ for all sufficiently small $\varepsilon \ne 0$, it suffices to find $(u,v) \in \mathbb{C}^{gd} \times \mathbb{C}^{gd}$ such that $\Omega(u,v)$ has full column rank $m$.

- **Case $m \le d$.** We have $\mathrm{rank}\, V(v) < m \iff \exists\, [w] \in \mathbb{P}(K_0)$ with $M_w(A) v = 0$. Since $\mathrm{rank}\, M_w(A) = d$ for every $[w] \in \mathbb{P}(K_0)$, the incidence variety $\{([w],v) \in \mathbb{P}(K_0) \times \mathbb{C}^{gd} : M_w(A) v = 0\}$ has dimension $(m-1) + (gd - d) = gd - (d - m + 1) < gd$. Its projection to $\mathbb{C}^{gd}$ is therefore a proper Zariski-closed subset, so a generic $v \in \mathbb{C}^{gd}$ gives $\mathrm{rank}\, V(v) = m$.
- **Case $d < m \le 2d$.** For each $[\xi] \in \mathbb{P}^{d-1}$, the linear map $v \mapsto \xi^T V(v)$ ($\mathbb{C}^{gd} \to \mathbb{C}^m$) has transpose $w \mapsto (\xi^T M_w(A))^T$, which is injective on $K_0$ (since $A \notin \mathcal{B}_R$); hence $\dim\ker(v \mapsto \xi^T V(v)) = gd - m$ (note $m \le 2d+1 < gd$ since $g \ge 7$). Thus $\{([\xi],v) : \xi^T V(v) = 0\}$ has dimension $(d-1) + (gd-m) = gd - (m-d+1) < gd$, so a generic $v \in \mathbb{C}^{gd}$ gives $\mathrm{rank}\, V(v) = d$. Let $K_1(v) := \{w \in K_0 : M_w(A) v = 0\}$, which has dimension $m - d \in \{1,\dots,d\}$. Since $\mathrm{rank}\, L_w(A) = d$ for all $w \in K_1(v) \setminus \{0\}$, applying the $m \le d$ argument to $U(u)|_{K_1(v)}$ shows that a generic $u \in \mathbb{C}^{gd}$ gives $\mathrm{rank}(U(u)|_{K_1(v)}) = m - d$, so $\mathrm{rank}\binom{V(v)}{U(u)} = m$.
- **Case $m = 2d + 1$.** By the previous argument (applied to $K_0$ of dim $2d+1$), the Zariski-open subset $\mathcal{U} \subseteq \mathbb{C}^{gd} \times \mathbb{C}^{gd}$ where $\mathrm{rank}\binom{V(v)}{U(u)} = 2d$ is nonempty. Consider the incidence variety
  $$\mathcal{I} := \{(u, v, [w]) \in \mathbb{C}^{gd} \times \mathbb{C}^{gd} \times \mathbb{P}(K_0) : L_w(A) u = 0 \text{ and } M_w(A) v = 0\}.$$
  Because $\mathrm{rank}\, L_w(A) = \mathrm{rank}\, M_w(A) = d$ for **every** $[w] \in \mathbb{P}(K_0)$, on a Zariski-open cover $\{V_\alpha\}$ of $\mathbb{P}(K_0)$ (where a fixed $d \times d$ minor of $L_w(A)$ and a fixed $d \times d$ minor of $M_w(A)$ are both invertible), linear elimination yields $\pi_{\mathbb{P}}^{-1}(V_\alpha) \cong V_\alpha \times \mathbb{C}^{2gd-2d}$. Thus $\mathcal{I}$ is a union of pairwise intersecting irreducible open sets, hence **irreducible**.
  - The Zariski-open set $\mathcal{V} := \{(u,v,[w]) \in \mathcal{I} : (u,v) \in \mathcal{U}\}$ is nonempty: for any $(u,v) \in \mathcal{U}$, $\ker\binom{V(v)}{U(u)}$ is 1-dimensional, spanned by a unique $[w_*(u,v)] \in \mathbb{P}(K_0)$.
  - The Zariski-open set $\mathcal{W} := \{(u,v,[w]) \in \mathcal{I} : u^T (B_w \otimes I_d) v \ne 0\}$ is also nonempty: since $A_1,\dots,A_g$ are linearly independent, the projection $(\alpha,B) \mapsto B$ is injective on $K_0$. Because $\dim K_0 = 2d + 1 > \max(g-1, 3)$ (for $d \ge 5$, $g - 1 \le \sqrt{2}(d+1) - \frac{1}{2} < 2d + 1$), Lemma 1B yields some $w_0 = (\alpha_0, B_0) \in K_0$ with $\mathrm{rank}(B_0) \ge 4$. Then $\mathrm{rank}(B_0 \otimes I_d) \ge 4d$, while $\ker L_{w_0}(A)$ and $\ker M_{w_0}(A)$ each have codimension $d$ in $\mathbb{C}^{gd}$; hence the restriction of the bilinear form $(u,v) \mapsto u^T(B_0 \otimes I_d)v$ to $\ker L_{w_0}(A) \times \ker M_{w_0}(A)$ has rank at least $4d - d - d = 2d > 0$, giving $(u_0, v_0, [w_0]) \in \mathcal{W}$.

  By irreducibility of $\mathcal{I}$, $\mathcal{V} \cap \mathcal{W} \ne \emptyset$. Any $(u,v,[w]) \in \mathcal{V} \cap \mathcal{W}$ has $\mathrm{rank}\binom{V(v)}{U(u)} = 2d$ with kernel $\mathbb{C}w$ and $c_w(u,v) \ne 0$, so $\ker \Omega(u,v) = \{0\}$ and $\mathrm{rank}\,\Omega(u,v) = 2d + 1$.

This completes the induction and proves Theorem 1. $\square$

---

## Theorem 2 (Explicit $k = 3$ Construction with Optimal Leading Constant $1/\sqrt{3}$)

**Theorem 2.** *For every integer $g \ge 2$ and every integer $D \ge 2$ satisfying*
$$2\left\lfloor \frac{D}{g} \right\rfloor^2 \ge \left\lfloor \frac{2g+2}{3} \right\rfloor + 3$$
*(in particular, whenever $D \ge g\lceil \sqrt{g/3 + 11/6}\rceil = \frac{1}{\sqrt{3}}\,g^{3/2} + O(g)$), $\mathrm{ev}_A|_{L_g^{\le 3}}$ is injective almost surely. Moreover, combined with exact modular certificates in `verify_all.py`, $\mathrm{ev}_A|_{L_g^{\le 3}}$ is injective almost surely for all $2 \le g \le 10$ and all $D \ge D_{\min}(g,3)$ (i.e., whenever $\dim L_g^{\le 3} \le D^2 - 1$).*

**Proof.** Set $q := \lfloor D/g \rfloor$. For $g = 2$, $2q^2 \ge 5 \implies q \ge 2$ (and $D_{\min}(2,3) = 3$ is certified directly). For $g \ge 3$, $\lfloor (2g+2)/3 \rfloor + 3 \ge 5$, so again $q \ge 2$. Partition $\{0,\dots,D-1\}$ into $g$ disjoint subsets $V_0,\dots,V_{g-1}$ each of size at least $q \ge 2$. Let $\pi(v) \in \{0,\dots,g-1\}$ be the group of vertex $v$, and let $\lambda_0 < \lambda_1 < \cdots < \lambda_{D-1}$ be distinct primes.

For $\varepsilon \in \mathbb{C}$, define $A_s(\varepsilon) := D_s - \frac{\mathrm{tr}(D_s)}{D} I_D + \varepsilon B_s \in \mathfrak{sl}_D(\mathbb{C})$ ($0 \le s \le g-1$), where:
- $D_s = \operatorname{diag}(d_{s,0},\dots,d_{s,D-1})$ with $d_{s,v} = \lambda_v$ if $\pi(v) = s$ and $0$ otherwise;
- $B_0,\dots,B_{g-1} \in \{0,1\}^{D\times D}$ are purely off-diagonal matrices with pairwise disjoint supports constructed as follows:
  1. For each pair $0 \le a < b \le g-1$, since $|V_a||V_b| \ge q^2 \ge 4$, pick two distinct pairs $(u_1,v_1), (u_2,v_2) \in V_a \times V_b$. Set $(B_a)_{u_1,v_1} = 1$, $(B_b)_{v_1,u_1} = 1$, and $(B_a)_{u_2,v_2} = 1$. This leaves $2|V_a||V_b| - 3 \ge 2q^2 - 3$ unused directed edges between $V_a$ and $V_b$.
  2. For each triple $0 \le a < b < c \le g-1$, put $t := (a+b+c) \bmod 3$ and assign the triple to **two** of its three pairs:
     - if $t = 0$: assign $c$ to $\{a,b\}$ and $b$ to $\{a,c\}$;
     - if $t = 1$: assign $c$ to $\{a,b\}$ and $a$ to $\{b,c\}$;
     - if $t = 2$: assign $b$ to $\{a,c\}$ and $a$ to $\{b,c\}$.
     For any fixed pair $0 \le u < v \le g-1$, partition $\{0,\dots,g-1\}\setminus\{u,v\}$ into the three contiguous intervals $[0,u)$, $(u,v)$, and $(v,g)$ of lengths $L_1, L_2, L_3$ ($L_1 + L_2 + L_3 = g-2$). The pair $\{u,v\}$ is omitted for $c$ in those intervals precisely when $u+v+c \equiv 0, 1, 2 \pmod 3$, respectively. Each contiguous interval of length $L_i$ contains at least $\lfloor L_i/3\rfloor \ge (L_i - 2)/3$ elements of every residue class mod $3$, so the number of triples assigned to $\{u,v\}$ is at most
     $$(g - 2) - \frac{L_1 + L_2 + L_3 - 6}{3} = \frac{2g + 2}{3},$$
     hence at most $\lfloor (2g+2)/3\rfloor \le 2q^2 - 3$. Assign each $c$ listed for $\{a,b\}$ to a distinct remaining directed edge $(u,v)$ between $V_a$ and $V_b$, setting $(B_c)_{u,v} = 1$.

Now consider the $\varepsilon$-expansion of $w(A(\varepsilon))$ for $w = w^{(1)} + w^{(2)} + w^{(3)} \in L_g^{\le 3}(\mathbb{C})$:
- At order $\varepsilon^0$ (diagonal), $w^{(2)}$ and $w^{(3)}$ vanish (since the $D_s$ commute) and $w^{(1)}(A(0)) = \sum_{s=0}^{g-1} c_s (D_s - \frac{\mathrm{tr}(D_s)}{D} I_D)$. If this vanishes, then $c_s \lambda_v = \mu$ for a constant $\mu$ and all $v \in V_s$. Since $|V_s| \ge 2$ and the $\lambda_v$ are distinct, $c_s = 0$ for all $s$, so $w^{(1)} = 0$.
- Because the diagonal entries are $O(1)$ on $L_g^{\mathrm{hom},1}$ and $O(\varepsilon^2)$ on $L_g^{\mathrm{hom},2} \oplus L_g^{\mathrm{hom},3}$, while the off-diagonal entries are $O(\varepsilon)$ on all three components, multiplying the off-diagonal rows by $\varepsilon^{-1}$ yields a matrix whose $\varepsilon \to 0$ limit is block lower-triangular with the injective diagonal block on $L_g^{\mathrm{hom},1}$ and the order-$\varepsilon^1$ off-diagonal map on $L_g^{\mathrm{hom},2} \oplus L_g^{\mathrm{hom},3}$. Hence it suffices to prove the latter is injective.

For each $(u,v)$ with $u \ne v$, write $\delta^{(uv)} := d_u - d_v \in \mathbb{C}^g$ (where $(d_u)_s = d_{s,u}$) and $b_{uv}^{(s)} := (B_s)_{uv}$. Since $I_D$ is central, $[D_s, D_t] = 0$, and $\mathrm{ad}(D_s)(E_{uv}) = \delta_s^{(uv)} E_{uv}$, the coefficient of $\varepsilon^1$ in $[w^{(2)}(A(\varepsilon)) + w^{(3)}(A(\varepsilon))]_{uv}$ is $\sum_{s=0}^{g-1} b_{uv}^{(s)}\, p_s(\delta^{(uv)})$, where $p = \Phi(w^{(2)}) + \Phi(w^{(3)}) \in V_2 \oplus V_3$ is defined by
$$V_m := \left\{(p_0,\dots,p_{g-1}) \in \big(\mathbb{C}[t_0,\dots,t_{g-1}]_{m-1}\big)^g : \sum_{s=0}^{g-1} t_s p_s(t) = 0\right\},$$
$$\Phi([x_a, x_b]) := t_a e_b - t_b e_a, \qquad \Phi([x_a, [x_b, x_c]]) := t_a(t_b e_c - t_c e_b).$$
We verify directly that $\Phi : L_g^{\mathrm{hom},2} \oplus L_g^{\mathrm{hom},3} \to V_2 \oplus V_3$ is a bijection:
- Clearly $\Phi(L_g^{\mathrm{hom},m}) \subseteq V_m$ for $m = 2, 3$.
- For $m = 2$: $\sum_{a<b} \gamma_{ab}(t_a e_b - t_b e_a) = 0$ forces $\gamma_{ab} = 0$ directly.
- For $m = 3$: given any $p \in V_3$, for each $a \ne b$ the $t_a^2 t_b$ coefficient of $\sum_s t_s p_s = 0$ gives $[t_a t_b]p_a + [t_a^2]p_b = 0$ (and $[t_a^2]p_a = 0$ from $t_a^3$). Adding $([t_a t_b]p_a)\Phi([x_a,[x_a,x_b]]) = ([t_a t_b]p_a)(t_a^2 e_b - t_a t_b e_a)$ removes all $[t_a t_b]p_a$ and $[t_a^2]p_b$ terms. The remainder has only mixed terms $t_x t_y e_z$ ($x,y,z$ distinct) satisfying $u_{abc} + v_{abc} + w_{abc} = 0$ for each triple $a < b < c$ (where $u_{abc} = [t_b t_c]p_a$, $v_{abc} = [t_a t_c]p_b$, $w_{abc} = [t_a t_b]p_c$), which is hit exactly by $-v_{abc}\Phi([x_a,[x_b,x_c]]) - u_{abc}\Phi([x_b,[x_a,x_c]])$. Thus $\Phi$ is surjective onto $V_3$. Since $p \mapsto \sum_s t_s p_s$ is surjective onto $\mathbb{C}[t]_3$, $\dim V_3 = g\binom{g+1}{2} - \binom{g+2}{3} = \frac{g^3 - g}{3} = a_g(3) = \dim L_g^{\mathrm{hom},3}$, so $\Phi$ is bijective.

Finally, suppose $p = p^{(2)} + p^{(3)} \in V_2 \oplus V_3$ satisfies $\sum_s b_{uv}^{(s)} p_s(\delta^{(uv)}) = 0$ for all $u \ne v$.
1. For each $a < b$, let $\gamma_{ab} := [t_b]p_a = -[t_a]p_b$, $x_{ab} := [t_a t_b]p_a = -[t_a^2]p_b$, and $y_{ab} := [t_b^2]p_a = -[t_a t_b]p_b$ (recall $[t_a]p_a = [t_b]p_b = [t_a^2]p_a = [t_b^2]p_b = 0$). Evaluating at the three reserved edges $(u_1,v_1)$ (with $B_a$), $(v_1,u_1)$ (with $B_b$), and $(u_2,v_2)$ (with $B_a$), where $\delta^{(uv)} = \lambda_u e_a - \lambda_v e_b$ for $(u,v) \in V_a \times V_b$ and $\lambda_v e_b - \lambda_u e_a$ for $(v,u)$, yields:
   $$-\lambda_{v_1}(\gamma_{ab} + \lambda_{u_1} x_{ab} - \lambda_{v_1} y_{ab}) = 0, \qquad -\lambda_{u_1}(-\gamma_{ab} + \lambda_{u_1} x_{ab} - \lambda_{v_1} y_{ab}) = 0, \qquad -\lambda_{v_2}(\gamma_{ab} + \lambda_{u_2} x_{ab} - \lambda_{v_2} y_{ab}) = 0.$$
   Dividing by $-\lambda_{v_1}, -\lambda_{u_1}, -\lambda_{v_2} \ne 0$, subtracting the first two equations gives $2\gamma_{ab} = 0 \implies \gamma_{ab} = 0$. Substituting into the first and third gives $\lambda_{u_1} x_{ab} - \lambda_{v_1} y_{ab} = 0$ and $\lambda_{u_2} x_{ab} - \lambda_{v_2} y_{ab} = 0$. Since $V_a \cap V_b = \emptyset$, $(u_1,v_1) \ne (u_2,v_2)$, and all $\lambda_i$ are distinct primes, unique factorization implies $\lambda_{u_1}\lambda_{v_2} \ne \lambda_{u_2}\lambda_{v_1}$, hence $x_{ab} = y_{ab} = 0$.
2. Thus $p^{(2)} = 0$, $[t_a^2]p_c = 0$ for all $a,c$, and $[t_a t_b]p_a = [t_a t_b]p_b = 0$ for all $a < b$.
3. For each triple $0 \le a < b < c \le g-1$ and each of the two assigned pairs $\{x,y\} \subset \{a,b,c\}$ with label $z \in \{a,b,c\}\setminus\{x,y\}$, the assigned directed edge between $V_x$ and $V_y$ (say $(u,v)$ or $(v,u)$ with $u \in V_x, v \in V_y$, so $\delta = \pm(\lambda_u e_x - \lambda_v e_y)$) gives $p_z(\delta) = -([t_x t_y]p_z)\lambda_u \lambda_v = 0$, so $[t_x t_y]p_z = 0$. Because $[t_b t_c]p_a + [t_a t_c]p_b + [t_a t_b]p_c = 0$ and at least two of the three terms vanish, all three vanish.

Hence $p = 0$, so $w^{(2)} = w^{(3)} = 0$. Therefore $\mathrm{ev}_{A(\varepsilon)}|_{L_g^{\le 3}}$ is injective for all sufficiently small $\varepsilon \ne 0$, and Lemma 0 concludes the proof. $\square$

---

## Theorem 2' (Near-Complete $k = 3$: $D \ge D_{\min}(g,3) + 1$ for All $g \ge 46$)

We first prove a self-contained continuous version of the Rado–Edmonds subspace spanning criterion.

### Lemma 2A (Subspace Spanning Criterion)
*Let $V$ be an $N$-dimensional $\mathbb{C}$-vector space ($N \ge 0$), and let $W_1, \dots, W_M \subseteq V^*$ be linear subspaces. For a generic tuple $(f_1, \dots, f_M) \in W_1 \times \cdots \times W_M$, we have $\mathrm{span}(f_1, \dots, f_M) = V^*$ if and only if for every subspace $Q \subseteq V$,*
$$\#\{i \in [M] : W_i \not\subseteq Q^\perp\} \;\ge\; \dim Q.$$

**Proof.** Necessity is immediate: if $\#\{i : W_i \not\subseteq Q^\perp\} = t < \dim Q$, then every tuple $(f_1,\dots,f_M)$ lies in $Q^\perp$ except for at most $t$ vectors, so $\dim\mathrm{span}(f_1,\dots,f_M) \le \dim Q^\perp + t = N - \dim Q + t < N$.

For sufficiency, it suffices to exhibit a single tuple $(f_1,\dots,f_M)$ spanning $V^*$, because full rank $N$ is a Zariski-open condition (nonvanishing of some $N \times N$ minor) on the irreducible affine space $W_1 \times \cdots \times W_M$. We induct on $N$; the base $N = 0$ is vacuous. Assume $N \ge 1$.
- **Case A (some proper nonzero subspace is tight).** Suppose $Q_0 \subseteq V$ has $1 \le \dim Q_0 < N$ and $|I_0| = \dim Q_0$, where $I_0 := \{i \in [M] : W_i \not\subseteq Q_0^\perp\}$. Put $I_1 := [M] \setminus I_0$, so $W_i \subseteq Q_0^\perp = (V/Q_0)^*$ for all $i \in I_1$.
  - On $V_1 := V/Q_0$ ($\dim V_1 = N - \dim Q_0 < N$, $V_1^* = Q_0^\perp$) with subspaces $\{W_i : i \in I_1\}$: for any $\bar{Q} \subseteq V/Q_0$, let $Q \subseteq V$ be its preimage ($\dim Q = \dim Q_0 + \dim \bar{Q}$). The annihilator of $\bar{Q}$ in $Q_0^\perp$ is $Q^\perp \subseteq Q_0^\perp$, so $\#\{i \in I_1 : W_i \not\subseteq Q^\perp\} \ge \#\{i \in [M] : W_i \not\subseteq Q^\perp\} - |I_0| \ge \dim Q - \dim Q_0 = \dim \bar{Q}$. By IH, there exist $f_i \in W_i$ ($i \in I_1$) spanning $Q_0^\perp$.
  - On $V_0 := Q_0$ ($\dim V_0 < N$, $V_0^* = V^*/Q_0^\perp$) with projected subspaces $\bar{W}_i := (W_i + Q_0^\perp)/Q_0^\perp$ ($i \in I_0$): for any $Q' \subseteq Q_0$, we have $Q_0^\perp \subseteq (Q')^\perp$, so the annihilator of $Q'$ in $V_0^*$ is $(Q')^\perp/Q_0^\perp$, and $\bar{W}_i \subseteq (Q')^\perp/Q_0^\perp \iff W_i \subseteq (Q')^\perp$. Since every $i \in I_1$ satisfies $W_i \subseteq Q_0^\perp \subseteq (Q')^\perp$, we get $\#\{i \in I_0 : \bar{W}_i \not\subseteq (Q')^\perp/Q_0^\perp\} = \#\{i \in [M] : W_i \not\subseteq (Q')^\perp\} \ge \dim Q'$. By IH, there exist $f_i \in W_i$ ($i \in I_0$) whose images span $V^*/Q_0^\perp$.
  - Together, $(f_i)_{i \in I_0 \cup I_1}$ span $V^*$.
- **Case B (no proper nonzero subspace is tight).** Then $\#\{i \in [M] : W_i \not\subseteq Q^\perp\} \ge \dim Q + 1$ for every $Q \subseteq V$ with $1 \le \dim Q \le N - 1$. Applying the hypothesis to $Q = V$ ($Q^\perp = \{0\}$) gives $\#\{i : W_i \ne \{0\}\} \ge N \ge 1$; pick $i_0 \in [M]$ and $f_{i_0} \in W_{i_0} \setminus \{0\}$. Set $V' := \ker(f_{i_0})$ ($\dim V' = N - 1$, $(V')^* = V^*/\mathbb{C}f_{i_0}$), $I' := [M]\setminus\{i_0\}$, and $\bar{W}_i := (W_i + \mathbb{C}f_{i_0})/\mathbb{C}f_{i_0}$. For any nonzero $Q \subseteq V'$ ($1 \le \dim Q \le N - 1$), we have $\mathbb{C}f_{i_0} \subseteq Q^\perp$, so $\bar{W}_i \subseteq Q^\perp/\mathbb{C}f_{i_0} \iff W_i \subseteq Q^\perp$; removing $i_0$ reduces the count by at most $1$, giving $\#\{i \in I' : \bar{W}_i \not\subseteq Q^\perp/\mathbb{C}f_{i_0}\} \ge (\dim Q + 1) - 1 = \dim Q$ (and trivially $\ge 0$ for $Q = \{0\}$). By IH, there exist $f_i \in W_i$ ($i \in I'$) whose images span $V^*/\mathbb{C}f_{i_0}$; together with $f_{i_0}$, they span $V^*$. $\square$

### Statement and Proof of Theorem 2'

**Theorem 2'.** *Let $D_{\min}(g,3) := \lceil \sqrt{r(g,3)+1}\rceil$ be the smallest integer $D$ with $\dim L_g^{\le 3} \le D^2 - 1$. Then $\mathrm{ev}_A|_{L_g^{\le 3}}$ is injective almost surely:*
1. *for **all** $g \ge 46$ and **all** $D \ge D_{\min}(g,3) + 1$;*
2. *for **all** $11 \le g \le 45$ and **all** $D \ge D_{\min}(g,3) + c_g$, where*
   $$c_{11..45} = (1,1,1,2,1,2,3,4,4,5,5,4,3,1,1,1,1,1,1,1,1,2,2,3,2,2,3,3,3,3,3,3,3,2,2)$$
   *(indexed by $g = 11, 12, \dots, 45$; $\max c_g = 5$). Together with Theorem 2's certificates for $2 \le g \le 10$, the only remaining open $k=3$ cases are $D = D_{\min}(g,3)$ for $g \ge 46$ and $D_{\min}(g,3) \le D < D_{\min}(g,3) + c_g$ for $11 \le g \le 45$.*

**Proof.** Fix $g \ge 11$ and $D$ with $q := \lfloor D/g \rfloor \ge 2$ (verified below in every case). Partition $\{0,\dots,D-1\} = V_0 \sqcup \cdots \sqcup V_{g-1}$ into $l := D - qg$ "large" groups of size $q+1$ and $s := g - l$ "small" groups of size $q$, letting $\pi(v) \in \{0,\dots,g-1\}$ be the group of $v$. Choose $\lambda = (\lambda_0,\dots,\lambda_{D-1}) \in \mathbb{C}^D$ outside the finite union of proper hypersurfaces:
- (i) $\lambda_u = 0$ (for all $u$) and $\lambda_u = \lambda_v$ (for all $u \ne v$);
- (ii) $\lambda_{u_1} - \lambda_{v_1} = \lambda_{u_2} - \lambda_{v_2}$ (for all distinct ordered pairs $(u_1,v_1) \ne (u_2,v_2)$ of distinct vertices inside the same group $V_a$).

Define $A_r(\varepsilon) := D_r - \frac{\mathrm{tr}(D_r)}{D} I_D + \varepsilon B_r \in \mathfrak{sl}_D(\mathbb{C})$ ($0 \le r \le g-1$), where $D_r = \operatorname{diag}(\lambda_v \mathbf{1}_{\pi(v)=r})$ and $B_0,\dots,B_{g-1} \in \mathfrak{sl}_D(\mathbb{C})$ have zero diagonals and **independent generic** off-diagonal entries $b_{uv} = (b_{uv}^{(0)},\dots,b_{uv}^{(g-1)}) \in \mathbb{C}^g$ ($u \ne v$). Just as in Theorem 2, since $|V_r| \ge q \ge 2$ and the $\lambda_v$ are distinct, the order-$\varepsilon^0$ diagonal map is injective on $L_g^{\mathrm{hom},1}$, the diagonal entries of $L_g^{\mathrm{hom},2} \oplus L_g^{\mathrm{hom},3}$ are $O(\varepsilon^2)$, and via the bijection $\Phi : L_g^{\mathrm{hom},2} \oplus L_g^{\mathrm{hom},3} \xrightarrow{\sim} V := V_2 \oplus V_3$, it suffices to show that the order-$\varepsilon^1$ off-diagonal map
$$\Psi : V \to \mathbb{C}^{D(D-1)}, \qquad \Psi(p)_{uv} := \sum_{r=0}^{g-1} b_{uv}^{(r)}\, p_r(\delta^{(uv)}) \qquad (\delta^{(uv)} = d_u - d_v)$$
is injective for generic $(b_{uv})_{u \ne v} \in (\mathbb{C}^g)^{D(D-1)}$.

For each ordered pair $(u, v)$ ($u \ne v$), let $W_{uv} := \mathrm{span}\{p \mapsto p_r(\delta^{(uv)}) : 0 \le r \le g-1\} \subseteq V^*$. Since the vectors $b_{uv}$ are independent across all $M = D(D-1)$ ordered pairs, Lemma 2A reduces injectivity of $\Psi$ to showing
$$\#\{(u,v) : u \ne v,\; W_{uv} \not\subseteq Q^\perp\} \;\ge\; \dim Q \qquad \text{for every subspace } Q \subseteq V.$$

**Step 1 (Coordinate decomposition of $Q$ and active-edge lower bound).** Parameterize $V = V_2 \oplus V_3$ by:
- for each unordered pair $e = \{a, b\}$ ($a < b$), the 3-dimensional block $P_e$ with coordinates $\gamma_{ab} = [t_b]p_a = -[t_a]p_b$, $x_{ab} = [t_a t_b]p_a = -[t_a^2]p_b$, and $y_{ab} = [t_b^2]p_a = -[t_a t_b]p_b$;
- for each triple $T = \{a, b, c\}$ ($a < b < c$), the 2-dimensional block $T_{abc} = \{(u_{abc}, v_{abc}, w_{abc}) : u_{abc} + v_{abc} + w_{abc} = 0\}$, where $u_{abc} = [t_b t_c]p_a$, $v_{abc} = [t_a t_c]p_b$, $w_{abc} = [t_a t_b]p_c$.

Fix any subspace $Q \subseteq V$. Let $V_P := \bigoplus_e P_e$ and $V_T := \bigoplus_T T_{abc}$, so $V = V_P \oplus V_T$, and put $Q_T := Q \cap V_T$. By rank-nullity on the projection $Q \to V_P$ (whose kernel is $Q_T$), we have $\dim Q = \dim Q_T + \dim\mathrm{proj}_{V_P}(Q) \le \dim Q_T + \sum_e d_e$, where $d_e := \dim \mathrm{proj}_{P_e}(Q) \in \{0,1,2,3\}$. Call a pair $e = \{a,b\}$ *triple-activated* (by $Q_T$) if $[t_a t_b]p_c|_{Q_T} \not\equiv 0$ for some $c \notin \{a,b\}$. Partition all $\binom{g}{2}$ pairs into:
- $F' := \{e : e \text{ is triple-activated by } Q_T, \text{ or } d_e = 3\}$;
- $F_2 := \{e \notin F' : d_e = 2\}$, $F_1 := \{e \notin F' : d_e = 1\}$;
- $H := \{e \notin F' : d_e = 0\}$.

Since $Q_T \subseteq V_T$, we have $\dim Q_T \le \sum_T \dim\mathrm{proj}_{T_{abc}}(Q_T)$. For any triple $T$, if $|T \cap F'| = 2$, the pair $\{x,y\} = T \setminus F'$ is not triple-activated by $Q_T$, so $[t_x t_y]p_z|_{Q_T} \equiv 0$ ($\{z\} = T\setminus\{x,y\}$), which together with $u_T + v_T + w_T = 0$ forces $\dim\mathrm{proj}_{T_{abc}}(Q_T) \le 1$; if $|T \cap F'| \le 1$, at least two of $(u_T, v_T, w_T)$ vanish on $Q_T$, forcing $\dim\mathrm{proj}_{T_{abc}}(Q_T) = 0$. Therefore, letting $t_j(F')$ count triples with $|T \cap F'| = j$,
$$\dim Q \;\le\; \sum_{e \in F'} d_e + \sum_{e \in F_1 \cup F_2} d_e + 2 t_3(F') + t_2(F').$$

Next, define $\psi_{a,b}(p) := ([t_a]p_b, [t_a^2]p_b) \in \mathbb{C}^2$ for ordered $a \ne b$, and put $Z := \{a \in \{0,\dots,g-1\} : \psi_{a,b}(Q) = \{(0,0)\} \text{ for all } b \ne a\}$. Note the exact implications for every pair $e = \{a, b\}$:
- If $a, b \in Z$, then all three coordinates of $P_e$ vanish on $Q$ (since for $r < t$, $\gamma_{rt}, x_{rt}$ appear in $\psi_{r,t}$ and $\gamma_{rt}, y_{rt}$ appear in $\psi_{t,r}$), so $d_e = 0$ (hence $e \notin F_1 \cup F_2$).
- If $a \in Z$ and $b \notin Z$, then the two coordinates in $\psi_{a,b}$ vanish on $Q$, leaving only $y_{ab}$ (if $a < b$) or $x_{ba}$ (if $b < a$). Hence $d_e \le 1$ (so $e \notin F_2$), and if $d_e = 1$, picking $p^* \in Q$ with that remaining coordinate nonzero gives $p_a^*(\delta^{(uv)}) = \lambda_v^2 y_{ab} \ne 0$ (if $a < b$) or $p_b^*(\delta^{(uv)}) = -\lambda_u \lambda_v x_{ba} \ne 0$ (if $b < a$) for **all** $2|V_a||V_b|$ directed edges (both orientations) between $V_a$ and $V_b$ (using (i)).

Now lower-bound $\#\{(u,v) : W_{uv} \not\subseteq Q^\perp\}$ separately on the disjoint sets of inter-group edges and intra-group edges:
- **Each $e = \{a,b\} \in F'$:** If $e$ is triple-activated by $Q_T$, there exist $c \notin \{a,b\}$ and $p^* \in Q_T \subseteq Q$ with $[t_a t_b]p_c^* \ne 0$. Since $p^* \in V_T$, all pair-block coordinates vanish on $p^*$ (in particular $[t_a]p_c^* = [t_b]p_c^* = [t_a^2]p_c^* = [t_b^2]p_c^* = 0$), and every triple monomial other than $t_a t_b$ vanishes on $\delta^{(uv)} = \pm(\lambda_u e_a - \lambda_v e_b)$. Hence $p_c^*(\delta^{(uv)}) = -([t_a t_b]p_c^*)\lambda_u\lambda_v \ne 0$ on all $2|V_a||V_b|$ directed edges (both orientations) between $V_a$ and $V_b$ (using (i)). Otherwise $d_e = 3$, so for any $(u,v) \in V_a \times V_b$ ($a < b$), choosing $p^* \in Q$ with $(\gamma_{ab}, x_{ab}, y_{ab}) = (1,0,0)$ gives $p_a^*(\delta^{(uv)}) = -\lambda_v \ne 0$ and $p_a^*(\delta^{(vu)}) = \lambda_v \ne 0$. Thus **all $2|V_a||V_b|$** directed edges satisfy $W_{uv} \not\subseteq Q^\perp$.
- **Each $e = \{a,b\} \in F_2$ ($a < b$):** We have $a, b \notin Z$ and $d_e = 2$. Pick two linearly independent $(\gamma_1, x_1, y_1), (\gamma_2, x_2, y_2)$ in $\mathrm{proj}_{P_e}(Q)$. For $(u,v) \in V_a \times V_b$, $W_{uv} \subseteq Q^\perp$ implies $\gamma_i + \lambda_u x_i - \lambda_v y_i = 0$ for $i = 1, 2$ (from $p_a$), confining $(1, \lambda_u, -\lambda_v)$ to a unique $1$-dimensional line in $\mathbb{C}^3$; by distinctness of the $\lambda_i$ from (i), at most $1$ pair $(u,v) \in V_a \times V_b$ satisfies this, and similarly at most $1$ pair $(v,u) \in V_b \times V_a$ satisfies $-\gamma_i + \lambda_u x_i - \lambda_v y_i = 0$. Thus at least $2|V_a||V_b| - 2 \ge 2q^2 - 2$ edges are active; subtracting $d_e = 2$ leaves $2q^2 - 4 \ge 4 > 0$ (for all $q \ge 2$).
- **Each $e = \{a,b\} \in F_1$ ($a < b$):** Pick a nonzero $(\gamma, x, y)$ spanning $\mathrm{proj}_{P_e}(Q)$.
  - If $|e \cap Z| = 1$, we already showed all $2|V_a||V_b|$ edges are active; subtracting $d_e = 1$ leaves $2q^2 - 1 \ge 7 > 0$.
  - If $a, b \notin Z$, on $V_a \times V_b$ the equation $\gamma + \lambda_u x - \lambda_v y = 0$ has $0$ solutions if $x = y = 0$, at most $|V_a|$ solutions if $y \ne 0$ (each $u$ fixes $\lambda_v$, hence $v$ by (i)), and at most $|V_b|$ solutions if $x \ne 0$ (each $v$ fixes $\lambda_u$, hence $u$ by (i)), hence at most $\max(|V_a|,|V_b|) \le q+1$ solutions; the same holds on $V_b \times V_a$ for $-\gamma + \lambda_u x - \lambda_v y = 0$. Thus at least $2q^2 - 2(q+1)$ edges are active; subtracting $d_e = 1$ leaves $2q^2 - 2q - 3 \ge 1 > 0$ (for all $q \ge 2$).
- **Each group $a \notin Z$ (intra-group edges):** Pick $b \ne a$ and $p^* \in Q$ with $(c_0, c_1) := \psi_{a,b}(p^*) \ne (0,0)$. For any ordered pair $(u, v)$ of distinct vertices in $V_a$, we have $\delta^{(uv)} = (\lambda_u - \lambda_v) e_a$ and $p_b^*(\delta^{(uv)}) = (\lambda_u - \lambda_v)(c_0 + (\lambda_u - \lambda_v) c_1)$. By (i) and (ii), all ordered differences $\lambda_u - \lambda_v$ are nonzero and pairwise distinct, so this vanishes for at most $1$ ordered pair $(u, v)$. Hence at least $|V_a|(|V_a|-1) - 1 = (g-1) u_a$ intra-group edges of $V_a$ are active, where
  $$u_a := \frac{|V_a|(|V_a|-1) - 1}{g - 1} \in \{u_S, u_L\}, \qquad u_S := \frac{q(q-1)-1}{g-1}, \quad u_L := \frac{(q+1)q - 1}{g-1}.$$

**Step 2 (Closed-form dual weights $(\alpha', \beta')$).** Suppose we exhibit $\alpha', \beta' \in [0, 1]$ and define symmetric triple-to-pair weights $x_{T,e} \in [0, 1]$ ($e \subset T$) by:
- $x_{T,e} = \frac{2}{3}$ on every edge of an $SSS$ or $LLL$ triple;
- $x_{T,SS} = \alpha'$ and $x_{T,SL} = 1 - \frac{\alpha'}{2}$ (on both $SL$ edges) of an $SSL$ triple;
- $x_{T,LL} = \beta'$ and $x_{T,SL} = 1 - \frac{\beta'}{2}$ (on both $SL$ edges) of an $SLL$ triple.

Every triple satisfies $\sum_{e \subset T} x_{T,e} = 2$ and $0 \le x_{T,e} \le 1$, so for **every** pair set $F'$,
$$2 t_3(F') + t_2(F') \;\le\; \sum_{e \in F'} \sum_{T \ni e} x_{T,e}$$
(triples with $|T \cap F'| = 3$ contribute $2 = 2$; triples with $|T \cap F'| = 2$ have $e_3 \notin F'$ and contribute $2 - x_{T,e_3} \ge 1$; triples with $|T \cap F'| \le 1$ contribute $\ge 0$). Define for each pair $e = \{a, b\}$:
$$\tilde{\delta}_e := 2|V_a||V_b| - 3 + u_a + u_b - \sum_{T \ni e} x_{T,e} \in \{\tilde{\delta}_{SS}, \tilde{\delta}_{SL}, \tilde{\delta}_{LL}\},$$
where (whenever the corresponding pair type exists):
$$\tilde{\delta}_{SS} = 2q^2 - 3 + 2u_S - \frac{2(s-2)}{3} - l\alpha', \qquad \tilde{\delta}_{LL} = 2(q+1)^2 - 3 + 2u_L - \frac{2(l-2)}{3} - s\beta',$$
$$\tilde{\delta}_{SL} = 2q(q+1) - 3 + u_S + u_L - (l-1)\!\left(1 - \frac{\beta'}{2}\right) - (s-1)\!\left(1 - \frac{\alpha'}{2}\right).$$
Observe the exact sum identity (using $\sum_{e} 2|V_a||V_b| = D^2 - \sum_a |V_a|^2$, $\sum_e (u_a + u_b) = \sum_a (|V_a|^2 - |V_a| - 1) = \sum_a |V_a|^2 - D - g$, and $3\binom{g}{2} + 2\binom{g}{3} = r(g,3) - g$):
$$\binom{s}{2}\tilde{\delta}_{SS} + sl\,\tilde{\delta}_{SL} + \binom{l}{2}\tilde{\delta}_{LL} = (D^2 - D) - r(g,3).$$

Suppose $q \ge 2$ (so $0 < u_S \le u_L$), $u_L \le \frac{3}{2}$, and $\tilde{\delta}_e \ge 0$ for all existing pair types. Since $\sum_{a \notin Z} (g-1)u_a = \sum_{e \in E} (\mathbf{1}_{a\notin Z} u_a + \mathbf{1}_{b\notin Z} u_b) \ge \sum_{e \in F'} (\mathbf{1}_{a\notin Z} u_a + \mathbf{1}_{b\notin Z} u_b)$ (dropping nonnegative terms), Step 1 yields:
$$\#\{(u,v) : W_{uv} \not\subseteq Q^\perp\} - \dim Q \;\ge\; \sum_{e = \{a,b\} \in F'} \Big[\tilde{\delta}_e + \big(3 - d_e - \mathbf{1}_{a\in Z} u_a - \mathbf{1}_{b\in Z} u_b\big)\Big] + \sum_{e \in F_1 \cup F_2} (\text{strictly positive}).$$
For every $e = \{a,b\} \in F'$, the parenthesis $3 - d_e - \mathbf{1}_{a\in Z} u_a - \mathbf{1}_{b\in Z} u_b$ is nonnegative:
- if $a, b \notin Z$: $3 - d_e \ge 0$;
- if $|e \cap Z| = 1$: $d_e \le 1$, so $3 - d_e - u_a \ge 2 - u_L \ge \frac{1}{2} > 0$;
- if $a, b \in Z$: $d_e = 0$, so $3 - u_a - u_b \ge 3 - 2u_L \ge 0$.
Hence $\#\{(u,v) : W_{uv} \not\subseteq Q^\perp\} \ge \dim Q$ for every $Q \subseteq V$, proving injectivity by Lemma 2A and Lemma 0.

**Step 3 (Verification of $u_L \le \frac{3}{2}$ and $\tilde{\delta}_{SS}, \tilde{\delta}_{SL}, \tilde{\delta}_{LL} \ge 0$).** By monotonicity in $D$ (Lemma 0), it suffices to verify $D = D_{\min}(g,3) + 1$ for $g \ge 46$ and $D = D_{\min}(g,3) + c_g$ for $11 \le g \le 45$, choosing:
$$\alpha' := \operatorname{clip}_{[0,1]}\!\left(\frac{2q^2 - 3 + 2u_S - \frac{2(s-2)}{3}}{l}\right) \text{ (or } 0 \text{ if } l=0\text{)}, \qquad \beta' := \operatorname{clip}_{[0,1]}\!\left(\frac{2(q+1)^2 - 3 + 2u_L - \frac{2(l-2)}{3}}{s}\right).$$
- **For $11 \le g \le 999$:** `verify_k3_thm2prime.py` verifies in exact $\mathbb{Q}$ (`Fraction`) arithmetic that $q \ge 2$, $0 \le u_S \le u_L \le \frac{3}{2}$, the exact sum identity, and $\tilde{\delta}_{SS}, \tilde{\delta}_{SL}, \tilde{\delta}_{LL} \ge 0$ all hold for every $46 \le g \le 999$ at $D = D_{\min}(g,3) + 1$, and for every $11 \le g \le 45$ at $D = D_{\min}(g,3) + c_g$.
- **For all $g \ge 1000$ at $D = D_{\min}(g,3) + 1$:** Write $r := r(g,3) = \frac{g^3}{3} + \frac{g^2}{2} + \frac{g}{6}$ and $D_m := D_{\min}(g,3)$, so $r + 1 \le D_m^2$ and $(D_m - 1)^2 \le r$, whence $r + 2D_m + 2 \le D^2 \le r + 4D_m$. Since $0.577^2 < \frac{1}{3}$ and $0.579^2 = 0.335241 > \frac{1}{3} + \frac{1}{2000} + \frac{1}{6\cdot 10^6}$, for all $g \ge 1000$ we have $0.577\,g^{3/2} \le D_m \le 0.579\,g^{3/2}$ and $D \le 0.58\,g^{3/2}$. In particular:
  1. $q = \lfloor D/g\rfloor \ge \lfloor 0.577\sqrt{1000}\rfloor = 18 \ge 2$, and $0 < u_S \le u_L \le \frac{(D/g)(D/g+1)-1}{g-1} \le \frac{0.3364 g + 0.58\sqrt{g} - 1}{g-1} < 0.36 < \frac{3}{2}$ (as $0.58\sqrt{g} < 0.0236 g + 0.64$ for $g \ge 1000$).
  2. $(D^2 - D) - r \ge 2D_m + 2 - (D_m + 1) = D_m + 1 > 0$.
  3. Put $E := 2(D/g)^2 - \frac{2g}{3} - 1 = \frac{1}{3g} + \frac{2(D^2 - r)}{g^2}$, so $\frac{4 D_m}{g^2} \le E \le \frac{8 D_m}{g^2} + \frac{1}{3g} \le \frac{4.643}{\sqrt{g}}$.
  4. Since $q > \frac{D}{g} - 1$ (and $t \mapsto 2t^2 - 2t$ increases for $t > \frac{1}{2}$), $2q^2 - 2q - 2 > 2(D/g)^2 - 6(D/g) + 2 > \frac{2g}{3} + 3 - 6(D/g)$, so $2u_S - \frac{2}{3} > -\frac{6D}{g(g-1)}$. Putting $C_{\alpha'} := E + 2u_S - \frac{2}{3}$ gives $C_{\alpha'} > \big(4\cdot 0.577 - 6\cdot 0.58 \cdot \frac{1000}{999}\big)/\sqrt{g} > -\frac{1.18}{\sqrt{g}} > -0.038$.
  5. Since $q \le \frac{D}{g}$ and $E < \frac{4.643}{\sqrt{1000}} < \frac{1}{3}$, we have $2u_L - \frac{2}{3} \le \frac{E + 2(D/g) - 1/3}{g-1} < \frac{2D}{g(g-1)}$. Putting $C_{\beta'} := E + 2u_L - \frac{2}{3}$ gives $C_{\alpha'} \le C_{\beta'} < \big(4.643 + 1.16\cdot \frac{1000}{999}\big)/\sqrt{g} < \frac{5.805}{\sqrt{g}} < 0.184$.
  6. Substituting $q = \frac{D-l}{g}$, $s = g-l$ (resp. $q+1 = \frac{D+s}{g}$, $l = g-s$), and noting $\frac{4D}{g^2} \le \frac{2.32}{\sqrt{g}} < 0.074$ and $\frac{2l}{g^2}, \frac{2s}{g^2} \le 0.002$:
     - if $l \ge 1$, the unclipped ratio for $\alpha'$ equals $\frac{C_{\alpha'}}{l} + \frac{2}{3} - \frac{4D}{g^2} + \frac{2l}{g^2} \in [-0.038 + 0.666 - 0.074,\; 0.184 + 0.667 + 0.002] = [0.554, 0.853] \subset (0,1)$, so $\tilde{\delta}_{SS} = 0$ identically;
     - the unclipped ratio for $\beta'$ equals $\frac{C_{\beta'}}{s} + \frac{2}{3} + \frac{4D}{g^2} + \frac{2s}{g^2} \in [-0.038 + 0.666,\; 0.184 + 0.667 + 0.074 + 0.002] = [0.628, 0.927] \subset (0,1)$, so $\tilde{\delta}_{LL} = 0$ identically (whenever $l \ge 2$).
  7. By the exact sum identity in Step 2, if $l = 0$ then $\tilde{\delta}_{SS} = \frac{(D^2-D)-r}{\binom{g}{2}} > 0$; if $l = 1$ then $\tilde{\delta}_{SS} = 0$ and $\tilde{\delta}_{SL} = \frac{(D^2-D)-r}{s} > 0$; if $l \ge 2$ then $\tilde{\delta}_{SS} = \tilde{\delta}_{LL} = 0$ and $\tilde{\delta}_{SL} = \frac{(D^2-D)-r}{sl} > 0$ (since $s \ge 1$).

This completes the proof of Theorem 2'. $\square$

---

## Theorem 3 (Hourglass Free-Associative Embedding for All $g, k$)

**Theorem 3.** *For all integers $g \ge 2$, $k \ge 1$, and*
$$D \ge D_{\mathrm{hg}}(g,k) := \frac{g^{m_1 + 1} + g^{m_2 + 1} - g - 1}{g - 1}, \qquad m_1 := \lfloor k/2 \rfloor, \quad m_2 := \lceil k/2 \rceil,$$
*the evaluation map on the entire truncated free associative algebra $T^{\le k}(\mathbb{C}^g)$ embeds into $M_D(\mathbb{C})$ via traceless $\{0,1\}$-matrices. Consequently, $\mathrm{ev}_A|_{L_g^{\le k}}$ is injective almost surely.*

**Proof.** By monotonicity in $D$, take $D = D_{\mathrm{hg}}(g,k)$. Define an orthonormal basis of $\mathbb{C}^D$ indexed by a root $|\emptyset\rangle$, input-tree vectors $|u\rangle_{\mathrm{in}}$ for nonempty words $u \in [g]^+$ with $1 \le |u| \le m_1$, and output-tree vectors $|v\rangle_{\mathrm{out}}$ for nonempty words $v \in [g]^+$ with $1 \le |v| \le m_2$ (identify $|\emptyset\rangle_{\mathrm{in}} = |\emptyset\rangle_{\mathrm{out}} = |\emptyset\rangle$). The total count is
$$1 + \sum_{j=1}^{m_1} g^j + \sum_{j=1}^{m_2} g^j = \frac{g^{m_1+1} + g^{m_2+1} - g - 1}{g - 1} = D_{\mathrm{hg}}(g,k).$$
For each $s \in [g]$, define the linear operator $A_s \in M_D(\mathbb{C})$ by:
- $A_s |u s\rangle_{\mathrm{in}} = |u\rangle_{\mathrm{in}}$ for all $u \in [g]^*$ with $0 \le |u| \le m_1 - 1$;
- $A_s |v\rangle_{\mathrm{out}} = |s v\rangle_{\mathrm{out}}$ for all $v \in [g]^*$ with $0 \le |v| \le m_2 - 1$;
- $A_s$ sends every other basis vector to $0$.

The underlying directed graph is a DAG (depth strictly increases from $m_1$ down to $0$ on the input tree and then up to $m_2$ on the output tree), so every $A_s$ is strictly nilpotent and hence $\mathrm{tr}(A_s) = 0$, i.e., $A_s \in \mathfrak{sl}_D(\mathbb{Z})$.

For any word $w = w_1\cdots w_\ell \in [g]^*$ of length $\ell \le k$, write $a := \min(\ell, m_1)$, $b := \ell - a \le m_2$, $w_{\mathrm{out}} := w_1\cdots w_b$, and $w_{\mathrm{in}} := w_{b+1}\cdots w_\ell$. We claim that for every word $w' \in [g]^*$ of any length $\ell' \ge 0$,
$$\langle w_{\mathrm{out}}|_{\mathrm{out}}\, A_{w'_1}\cdots A_{w'_{\ell'}}\, |w_{\mathrm{in}}\rangle_{\mathrm{in}} = \delta_{w', w}.$$
Indeed, in the DAG, every node $|u\rangle_{\mathrm{in}}$ ($|u| \ge 1$) has a unique outgoing edge (labeled by the last letter of $u$, decreasing $|u|$ by $1$); the root $|\emptyset\rangle$ has $g$ outgoing edges going to $|s\rangle_{\mathrm{out}}$; and every node $|v\rangle_{\mathrm{out}}$ ($|v| \ge 1$) has outgoing edges going to $|sv\rangle_{\mathrm{out}}$ (increasing $|v|$ by $1$). Thus there is a unique directed path from $|w_{\mathrm{in}}\rangle_{\mathrm{in}}$ to $|w_{\mathrm{out}}\rangle_{\mathrm{out}}$: it reads $w_\ell, w_{\ell-1},\dots,w_{b+1}$ to reach $|\emptyset\rangle$, then $w_b,\dots,w_1$ to reach $|w_{\mathrm{out}}\rangle_{\mathrm{out}}$. Since $A_{w'_{\ell'}}$ acts first and $A_{w'_1}$ acts last, this occurs iff $w' = w$.

Hence the evaluation of all words of length $\le k$ is linearly independent in $M_D(\mathbb{C})$. By the Poincaré–Birkhoff–Witt theorem (or the canonical embedding of $L_g$ into its universal enveloping algebra $T(\mathbb{R}^g)$), $L_g^{\le k} \hookrightarrow T^{\le k}(\mathbb{C}^g)$, so $\mathrm{ev}_A|_{L_g^{\le k}}$ is injective into $\mathfrak{sl}_D(\mathbb{C})$. Lemma 0 completes the proof. $\square$

**Corollary.** For $g = 2$, $D_{\mathrm{hg}}(2, 2m) = 4\cdot 2^m - 3$ and $D_{\mathrm{hg}}(2, 2m-1) = 3\cdot 2^m - 3$. Hence for every $D \ge 2$, generic independence holds on $L_2^{\le k}$ for all $k \le 2\lfloor \log_2((D+3)/4)\rfloor$ (and for odd $k = 2m-1$ when $D \ge 3\cdot 2^m - 3$). For general fixed $g \ge 2$, it holds for all $k \le 2\lfloor \log_g\!\frac{(g-1)D+g+1}{2g}\rfloor$, matching the optimal asymptotic slope $2/\log g$.

*Remark (empirical half-size single-tree Cuntz–Toeplitz ansatz):* Taking a single $g$-ary tree $[g]^{\le m}$ of size $D = (g^{m+1}-1)/(g-1)$ (half of $D_{\mathrm{hg}}(g,2m)$) with $A_s(\varepsilon) = L_s + \varepsilon U_s$, where $L_s|us\rangle = |u\rangle$ ($0 \le |u| \le m-1$) and $U_s|u\rangle = |us\rangle$ ($0 \le |u| \le m-1$), we empirically observed full rank on the entire associative algebra $T^{\le 2m}$ for all tested pairs $(g,m) \in \{(2,1),(2,2),(2,3),(3,1)\}$ and on $L_g^{\le 2m}$ for $(g,m) \in \{(2,1..4),(3,1..2)\}$ (plus $k = 2m+1$ at $(2,3),(2,4)$), with real eigenvalues $\ge 1$ for the $\varepsilon^b$ transfer matrix $M_\ell$ in every tested case (e.g., $\det M_\ell = 3^4, 5^3\cdot 7, 5^6\cdot 7^2, 5^{12}\cdot 7^4$ for $(2,2,4)$ and $(2,3,4..6)$). We do **not** have a proof of $\det M_\ell \ne 0$ for general $(g,m)$.

---

## Theorem 4 (Exact $D = g^m$ de Bruijn Embedding of Homogeneous Degrees $L_g^{\mathrm{hom},\ell}$)

**Theorem 4.** *For all integers $g \ge 2$, $m \ge 1$, $1 \le \ell \le 2m$, and $D \ge g^m$, $\mathrm{ev}_A|_{L_g^{\mathrm{hom},\ell}}$ is injective almost surely. In particular, for all $D \ge 2$ and $g \ge 2$, every single homogeneous degree $\ell \le 2\lfloor \log_g D\rfloor$ satisfies generic independence.*

**Proof.** For $\ell = 1$, $g \le g^m \le D \le D^2 - 1$ is trivial. For $2 \le \ell < m$, replace $m$ by $m' = \lceil \ell/2 \rceil < m$ (since $D \ge g^m > g^{m'}$). Thus assume $m \le \ell \le 2m$, and write $\ell = m + r$ with $0 \le r \le m$. By monotonicity, take $D = g^m$.

Let $C = I_g + J_g$ (so $c_{u,v} = 1 + \delta_{u,v} \in \{1,2\}$, symmetric and invertible with $C^{-1} = I_g - \frac{1}{g+1} J_g$). Index an orthonormal basis of $\mathbb{C}^{g^m}$ by $[g]^m$, and for each $s \in [g]$ define the weighted de Bruijn shift operator
$$A_s |a_1\cdots a_m\rangle := c_{a_m, s}\, |s a_1\cdots a_{m-1}\rangle.$$
For any word $w = w_1\cdots w_{m+r} \in [g]^{m+r}$, applying $A_{w_{m+r}},\dots,A_{w_{r+1}}$ in sequence shifts out $a_m,\dots,a_1$ and produces $\big(\prod_{t=1}^m c_{a_t, w_{r+t}}\big) |w_{r+1}\cdots w_{m+r}\rangle$; then applying $A_{w_r},\dots,A_{w_1}$ shifts out $w_{m+r},\dots,w_{m+1}$ and produces
$$A_{w_1}\cdots A_{w_{m+r}} |a_1\cdots a_m\rangle = \left(\prod_{j=1}^r c_{w_{m+j}, w_j}\right)\left(\prod_{t=1}^m c_{a_t, w_{r+t}}\right) |w_1\cdots w_m\rangle.$$
Multiplying on the right by $(C^{-1})^{\otimes m}$ and using symmetry of $C$ ($\sum_a c_{a,u} (C^{-1})_{a,b} = (C^T C^{-1})_{u,b} = \delta_{u,b}$) yields the exact matrix-unit identity
$$A_{w_1}\cdots A_{w_{m+r}}\, (C^{-1})^{\otimes m} = \left(\prod_{j=1}^r c_{w_{m+j}, w_j}\right) E_{w_1\cdots w_m,\; w_{r+1}\cdots w_{m+r}}.$$
(Note that at $\ell = 2m$, i.e., $r = m$, the $g^{2m} = D^2$ words form a basis of $M_{g^m}(\mathbb{C})$.) For any fixed $r \in \{0,\dots,m\}$, the map $w \mapsto (w_1\cdots w_m,\, w_{r+1}\cdots w_{m+r})$ is injective on $[g]^{m+r}$ (the first tuple gives $w_1,\dots,w_m$ and the last $r$ letters of the second give $w_{m+1},\dots,w_{m+r}$), and the scalar factor $\prod_{j=1}^r c_{w_{m+j}, w_j} \ge 1$ is nonzero. Since $(C^{-1})^{\otimes m}$ is invertible, $\{A_w : w \in [g]^\ell\}$ are linearly independent in $M_{g^m}(\mathbb{C})$.

Finally, set $A_s' := A_s - \frac{\mathrm{tr}(A_s)}{D} I_D \in \mathfrak{sl}_D(\mathbb{Q})$. Because $\ell \ge 2$ and $I_D$ is central, $w(A') = w(A)$ for every $w \in L_g^{\mathrm{hom},\ell}(\mathbb{C})$. By $L_g^{\mathrm{hom},\ell} \hookrightarrow T^{\mathrm{hom},\ell}$, $\mathrm{ev}_{A'}$ is injective on $L_g^{\mathrm{hom},\ell}(\mathbb{C})$, and Lemma 0 concludes the proof. $\square$

*Remark:* Empirically, the exact same $C = I_g + J_g$ de Bruijn matrices (with $D = g^m$) also gave full rank on the **non-homogeneous** space $L_g^{\le 2m}$ for every tested pair $(g,m) \in \{(2,1..5), (3,1..3), (4,1..2)\}$ (and even $k = 2m+1$ for $(2,3..5)$), though we do not have a proof for the non-homogeneous sum across degrees.

---

## Reproducible Verification and Certificates

Run with single-threaded BLAS:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-013093/verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-013093/verify_k3_thm2prime.py
```

Observed output summary (`verify_all.py`: `ALL CHECKS PASSED in 20.04s!`; `verify_k3_thm2prime.py`: `ALL THEOREM 2' CHECKS PASSED in 1.23s!`):
- **Theorem 1 exact $\mathbb{Q}$ base cases** (saved in `submission/PC-013093/thm1_base_witnesses.json`): $(D,g) = (2,2)\!:\!3/3$, $(3,3)\!:\!6/8$, $(3,4)\!:\!8/8$, $(4,5)\!:\!15/15$, $(5,6)\!:\!21/24$, $(5,7)\!:\!24/24$.
- **Theorem 1 induction arithmetic**: verified for all $d = 5..500$ ($g \le d^2-1$, $2d+1 > \max(g-1,3)$, deficit $\ge 3 > 0$ at $d=5$ and $> 0$ for all $d \ge 6$).
- **Theorem 2 load bound & explicit witnesses**: $(a+b+c)\bmod 3$ load bound $\le \lfloor (2g+2)/3\rfloor$ checked for $g = 3..120$; explicit prime-diagonal + $\{0,1\}$ witnesses (with integer traceless shift $-\mathrm{tr}(D_s) E_{D-1,D-1}$ and $\varepsilon = 10007$) verified mod $P = 10^9+7$ for $g = 3..9$ ($D = qg = 6,8,10,12,14,24,27$); gap certificates at $D = D_{\min}(g,3)$ verified mod $P$ for $g = 2..10$: $(3,2)\!:\!5/5$, $(4,3)\!:\!14/14$, $(6,4)\!:\!30/30$, $(8,5)\!:\!55/55$, $(10,6)\!:\!91/91$, $(12,7)\!:\!140/140$, $(15,8)\!:\!204/204$, $(17,9)\!:\!285/285$, $(20,10)\!:\!385/385$ (seeds `50000+g`).
- **Theorem 2' exact $\mathbb{Q}$ certificates & $\Psi$ check (`verify_k3_thm2prime.py`)**: exact `Fraction` verification of $(\alpha', \beta') \in [0,1]^2$, $0 \le u_S \le u_L \le \frac{3}{2}$, exact sum identity, and $\tilde{\delta}_{SS}, \tilde{\delta}_{SL}, \tilde{\delta}_{LL} \ge 0$ for all $g = 46..999$ at $D = D_{\min}(g,3)+1$ and all $g = 11..45$ at $D = D_{\min}(g,3)+c_g$ ($\max c_g = 5$); all rational inequalities in the $g \ge 1000$ analytic proof checked (including sample values up to $g = 10^5$); direct mod-$P$ full-rank check of $\Psi$ at $D = D_{\min}(g,3)+1$ for $g = 4..10$.
- **Theorem 3 hourglass**: exact integer check $\langle w_{\mathrm{out}}|w'(A)|w_{\mathrm{in}}\rangle = \delta_{w',w}$ for all words of length $\le k$ at $(g,k) \in \{(2,1..6), (3,1..4), (4,1..3)\}$.
- **Theorem 4 de Bruijn**: exact $\mathbb{Q}$ matrix identity verified for all words of every length $\ell \in [m,2m]$ at $(g,m) \in \{(2,1),(2,2),(2,3),(3,1),(3,2)\}$.
- **Exhaustive small certificates (mod $10^9+7$)**: all 366 maximal $(D,g,k)$ triples with $2 \le D \le 10$, $g \ge 2$, $r(g,k) \le D^2 - 1$ pass (seeds `90000 + 100*D + g`). Additional high-$k$ certificates: $(D,g,k) = (12,2,9)\!:\!127/127$ (seed `78202`), $(16,2,10)\!:\!226/226$ (seed `78602`), $(15,3,6)\!:\!196/196$ (seed `78503`).

---

## Remaining Open Problems and Weakest Step

- **Still open:** Full PC-013093 for:
  1. $k = 3$: only the single dimension $D = D_{\min}(g,3)$ for $g \ge 46$, and the narrow strip $D_{\min}(g,3) \le D < D_{\min}(g,3) + c_g$ ($c_g \le 5$) for $11 \le g \le 45$;
  2. $k \ge 4$ in the tight regime $D < D_{\mathrm{hg}}(g,k)$ (in particular, Lloyd–Maity Conjecture III for $g = 2$ and $k \in (2\lfloor\log_2((D+3)/4)\rfloor,\, k_{\max}(D,2)]$ with $k \ge 11$).
- **Weakest step / highest-risk point for independent verification:** The algebraic-geometry dimension count in Theorem 1, Step 1 (Segre stratification + Lemma 1A fiber bound, $\mathrm{GL}_d \times \mathrm{GL}_g$ equivariance, $A \mapsto -A^T$ duality) and Step 2 (irreducibility of $\mathcal{I}$ for $m = 2d+1$); and, newly added in Theorem 2', Lemma 2A (Rado–Edmonds induction), the $F', F_1, F_2, H$ and $Z$-set case analysis in Step 1 (especially the $F_1, F_2$ inactive-edge bounds and the proportionality of $p_a, p_b$ on $(u,v)$), and the exact rational bounds for $g \ge 1000$ in Step 3. Theorem 1 relies on the six exact-$\mathbb{Q}$ witnesses in `thm1_base_witnesses.json`, and Theorem 2' relies on exact-$\mathbb{Q}$ verification of $11 \le g \le 999$ in `verify_k3_thm2prime.py`.

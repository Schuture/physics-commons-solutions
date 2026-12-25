# Solution — PC-015100: Quantum Reed–Solomon Subsystem Product Codes (Distance Collapse, Supercode Barriers, and Polynomial-Time Decoders)

**Verdict recommendation:** `partial` (establishes five rigorous results—both sharp unconditional **no-go/distance-collapse theorems** separating plain RS subsystem products from [BGV26]'s tower-field construction, and **unconditional `poly(n, log q)`-time decoders** for [BGV26] Def. 4.1 at $u=2$ and for $u=3$ dual-tensor RS codes up to $\Omega_\epsilon(N^{2/3})$ errors without 3-fold product expansion—plus a complete reduction from constant-fraction $\Omega_{\rho,\epsilon}(N)$ decoding at $u=3$ to relaxed initialization `DecInit` via a new Vector-Valued Base-Locus Lemma. Full $\mathrm{poly}(N, \log q)$-time decoding of [BGV26]'s $u = \log n$ tower-field construction up to $N^{1-o(1)}$ errors, including noisy syndromes, remains open.)

---

## 1. Exact Problem Setup and Relationship to Prior Work

We follow two source papers:
- **[GG25]** L. Golowich and V. Guruswami, *"Near-Asymptotically-Good Quantum Codes with Transversal CCZ Gates and Sublinear-Weight Parity-Checks"*, FOCS 2025 (`arXiv:2510.06798v1`, 8 Oct 2025). Def. 3.21–3.22 define the subsystem product $Q = \bigotimes_{i=1}^t Q_i = (Q_X, Q_Z)$ of CSS codes $Q_i = (Q_{iX}, Q_{iZ})$ with $Q_X = \bigotimes_i Q_{iX}$, $Q_Z = \bigotimes_i Q_{iZ}$, dimension $k = \prod_i k_i$ (Prop. 3.23), and distance
  $$d(Q) = \min_{c \in ((Q_X + Q_Z^\perp) \setminus Q_Z^\perp) \cup ((Q_Z + Q_X^\perp) \setminus Q_X^\perp)} |c|.$$
  Def. 3.10 defines a quantum Reed–Solomon code over $E = \mathbb{F}_q$ with $\mathrm{RS}(q, k)^\perp = \mathrm{RS}(q, q-k)$ (Lemma 3.7). Thm. 4.3 proves $d(Q) \ge \min\{\prod_i \rho_{iX} n_i, \prod_i \rho_{iZ} n_i\}$, where $\rho_{iZ}$ is the product-expansion of $(Q_{1X}^\perp, \dots, Q_{i-1,X}^\perp, Q_{iZ})$ (and symmetrically for $\rho_{iX}$). Thm. 5.2, Prop. 6.1, and Cor. 6.7 give a $\mathrm{poly}(n, q)$-time $\delta$-decoder for $t = 2$ quantum RS subsystem products on $E_i = \mathbb{F}_q$ ($q = n$) whenever $\dim(Q_{1Z}), \dim(Q_{1X}^\perp) + \dim(Q_{2Z}) \le (1-\epsilon)n$ (and symmetrically for $X$). (Inspection of [GG25] Lemma 5.6 shows the runtime is actually $\mathrm{poly}(n, \log q)$ on arbitrary evaluation sets $E_1, E_2 \subseteq \mathbb{F}_q$ of size $n$.) Thm. 8.1 establishes $t$-fold product expansion for randomly punctured *tensor* RS codes over exponentially large fields, not 1D RS codes.
- **[BGV26]** N. P. Breuckmann, L. Golowich, and U. Vazirani, *"Fault-Tolerant Quantum Computation with Adversarial Errors"*, FOCS 2026 (`arXiv:2608.16857`). Def. 4.1 takes disjoint $A_i, E_i \subseteq \mathbb{F}_q$ ($|A_i| = k_i \le \ell_i \le |E_i| = n_i$) and $\beta_i \in (\mathbb{F}_q^*)^{E_i}$, setting
  $$(Q_{iX})^\perp = \beta_i * \mathrm{ev}_{E_i}\!\big(\mathbb{F}_q[X]_{A_i}^{[0,\ell_i)}\big), \qquad Q_{iZ} = \beta_i * \mathrm{ev}_{E_i}\!\big(\mathbb{F}_q[X]^{[0,\ell_i)}\big),$$
  where $\mathbb{F}_q[X]_{A_i}^{[0,\ell_i)}$ denotes polynomials of degree $< \ell_i$ vanishing on $A_i$. Over the tower $q = q_0^{\prod_i n_i'}$ ($q_0 \ge \max n_i$, $n_i' \ge n_i$), Thm. 4.2 constructs explicit $A_i, E_i$ yielding $d_X \ge \prod_i (\ell_i - k_i + 1)$ and $d_Z \ge \prod_i (n_i - \ell_i + 1)$ for all $u \ge 1$ (e.g. $k_i = n/2$, $\ell_i = 3n/4$, $u = \log n$). Lemma 5.2 reduces fault-tolerant error correction to classical decoding of the subsystem product (implemented as unbounded-time `CF_*` gates in [BGV26]).
- **[DH26]** C. Ding and M.-H. Hsieh, *"Uniform Three-Fold Product Expansion of Algebraic-Geometry Codes over a Fixed Field"*, `arXiv:2611.08172v1` (5 Nov 2026). Prop. 4.18 and Cor. 4.19 introduce the additive witness $x_{\mathrm{add}}(u,v,w) = 1 - (u+v+w)^{q-1} = \mathbf{1}[u+v+w=0]$ on $\mathbb{F}_q^3$ (weight $q^2$) and $(\mathbb{F}_q^*)^3$ (weight $(q-1)(q-2)$), proving $x_{\mathrm{add}} \in S_3(\mathrm{RS}_M) = \mathrm{RS}_M^{\boxplus 3}$ iff $M \ge M_q^*$, with $M_q^* = q/4 - 1$ ($p=2, q \ge 4$) and $M_q^* = q/3 - 1$ ($p=3$), collapsing equal-rate 3-fold RS product expansion to $\le 1/n$ on rates $(1/4, 1/2)$ ($p=2$) and $(1/3, 1/2)$ ($p=3$). They also construct explicit fixed-field AG codes over $\mathbb{F}_{729}$ with uniform 3-fold product expansion (Thm. A / 11.2).

**Why naive extension of [GG25] fails—and what *does* work.** Extending [GG25] Cor. 6.7 from $u=2$ to $u=3$ requires addressing (i) whether 3-fold quantum RS subsystem products even have linear distance in the [GG25] rate-sum regime, (ii) whether [BGV26]'s tower-field $Q_1 \otimes Q_2 \otimes Q_3$ survives the classical supercode relaxation $Q_Z' \subseteq Q_{1X}^\perp \boxplus Q_{2X}^\perp \boxplus Q_{3Z}$, (iii) how to decode [BGV26] Def. 4.1 in $\mathrm{poly}(n, \log q)$ (not $\mathrm{poly}(q)$!) time despite the exponentially large field $q$, and (iv) how to decode $C_1 \boxplus C_2 \boxplus C_3$ without assuming 3-fold RS product expansion. Below we settle (i)–(iv) sharply across Theorems 1–5.

---

## 2. Theorem 1: Universal $u=3$ Quantum Distance Collapse of Plain RS Subsystem Products (All Characteristics $p \ge 2$)

**Theorem 1 (Unconditional distance collapse).** For **every** prime $p \ge 2$, there exist explicit constants $\epsilon_p > 0$ and $R_p > 0$ such that for every $m \ge 4$ (when $p = 2$) or every $m \ge 2$ (when $p \ge 3$), setting $q = p^m$ and $N = q^3$, there exist integers $0 < r_1 < r_2 < r_3 < q/2$ and $k_i = q - r_i$ such that the 3-factor quantum Reed–Solomon subsystem product $Q = Q_1 \otimes Q_2 \otimes Q_3$ with $Q_i = (\mathrm{RS}(q, k_i), \mathrm{RS}(q, k_i))$ over $E_i = \mathbb{F}_q$ satisfies:
1. **All [GG25] Thm. 4.3 rate-sum conditions with margin $\epsilon_p$:**
   $$k_1 \le (1-\epsilon_p)q, \qquad r_1 + k_2 \le (1-\epsilon_p)q, \qquad r_1 + r_2 + k_3 \le (1-\epsilon_p)q$$
   (and identically with $X \leftrightarrow Z$, since $Q_{iX} = Q_{iZ}$ and $Q_{iX}^\perp = Q_{iZ}^\perp = \mathrm{RS}(q, r_i)$);
2. **Constant logical rate:** $k/N = \prod_{i=1}^3 (q - 2r_i)/q^3 = R_p > 0$ (independent of $m$), locality $\le 3q = 3N^{1/3}$;
3. **Sublinear quantum distance:** $x_{\mathrm{add}} = \mathrm{ev}_{\mathbb{F}_q^3}\!\big(1 - (X_1 + X_2 + X_3)^{q-1}\big)$ lies in both $(Q_Z + Q_X^\perp) \setminus Q_X^\perp$ and $(Q_X + Q_Z^\perp) \setminus Q_Z^\perp$, so
   $$d_X(Q),\; d_Z(Q) \le \mathrm{wt}(x_{\mathrm{add}}) = q^2 = N^{2/3} = o(N).$$

Explicit parameters (all scaled by $s = q/D$):
| Characteristic | $D$ | $(r_1, r_2, r_3)/s$ | $\epsilon_p$ | Logical rate $R_p$ | Admissible witness $(w_1, w_2, w_3)$ |
|---|---|---|---|---|---|
| $p = 2$, $m \ge 4$ | $16$ | $(2, 3, 6)$ | $1/16 = 0.0625$ | $15/128 \approx 0.1172$ | $(2s, 4s, 10s - 1)$ |
| $p = 2$, $m \ge 5$ (alt.) | $32$ | $(4, 5, 10)$ | $1/32 = 0.03125$ | $99/512 \approx 0.1934$ | $(4s, 16s, 12s - 1)$ |
| $p = 3$, $m \ge 2$ | $9$ | $(1, 2, 4)$ | $1/9 \approx 0.1111$ | $35/729 \approx 0.0480$ | $(2s - 1, 3s, 4s)$ |
| $p = 5$, $m \ge 2$ | $25$ | $(2, 3, 6)$ | $1/25 = 0.0400$ | $5187/15625 \approx 0.3320$ | $(5s, 5s, 15s - 1)$ |
| Every $p \ge 7$, $m \ge 2$ | $p^2$ | $(c,\, tp+c,\, (t+1)p+t)$ | $(p-5)/(2p^2)$ | $3(p^2-2c)(p^2-2tp-2c)/p^6 > 0$ | $(ps,\, (tp+c)s,\, ((t+1)p+t+1)s - 1)$ |

where $c = (p+1)/2$ and $t = (p-3)/2$ for $p \ge 7$.

*Proof.*
By [GG25] Lemma 3.7, $Q_Z = \mathrm{ev}_{\mathbb{F}_q^3}(\mathbb{F}_q[X]^{[0,k_1)\times[0,k_2)\times[0,k_3)})$ and $Q_X^\perp = \mathrm{ev}_{\mathbb{F}_q^3}(\mathbb{F}_q[X]^{S_\perp})$ where $S_\perp = \{(e_1, e_2, e_3) \in [0,q)^3 : \exists i,\, e_i < r_i\}$. Expanding $x_{\mathrm{add}} = 1 - (X_1 + X_2 + X_3)^{q-1}$, the constant term $1$ has $(0,0,0) \in S_\perp$ (since $r_1 > 0$), and by Lucas's theorem the remaining monomials are those $(e_1, e_2, e_3)$ whose base-$p$ digits sum to $p-1$ without carries at every position $0, \dots, m-1$ (hence $e_1 + e_2 + e_3 = q-1$).

- **Membership $x_{\mathrm{add}} \in Q_Z + Q_X^\perp$.** Suppose $(e_1, e_2, e_3)$ is carry-free and not in $S_\perp$, so $e_i \ge r_i$ for all $i$. Since $r_1 < r_2 < r_3 < q/2$, we automatically have $e_1 \le q - 1 - r_2 - r_3 < q - r_1 = k_1$ and $e_2 \le q - 1 - r_1 - r_3 < q - r_2 = k_2$. It suffices to rule out $e_3 \ge k_3 = q - r_3$:
  - *$p = 2$, $(2,3,6)s$, $k_3 = 10s$:* If $e_3 \ge 10s = (1010)_2 s$, the remaining bits $q - 1 - e_3$ are at most $(0101)_2 s + (s-1) = 6s - 1$. One of $e_1, e_2$ does not receive the $4s$ bit and is therefore $\le 2s - 1 < r_1 < r_2$, contradiction.
  - *$p = 3$, $(1,2,4)s$, $k_3 = 5s$:* Write top two ternary digits as $(d_i, f_i)$. If $e_3 \ge 5s = (1,2)_3 s$, then either $d_3 = 2$ (so $d_1 = d_2 = 0$ and $e_1 + e_2 \le 3s - 1 < r_1 + r_2$), or $(d_3, f_3) = (1,2)$ (so $d_1 + d_2 = 1$ and $f_1 = f_2 = 0$, giving $\min(e_1, e_2) < s = r_1 < r_2$), contradiction.
  - *$p = 5$, $(2,3,6)s$, $k_3 = 19s = (3,4)_5 s$:* If $d_3 = 4$, then $d_1 = d_2 = 0$, forcing $f_1 \ge 2, f_2 \ge 3$ and $f_1 + f_2 \ge 5 > 4$ (carry). If $(d_3, f_3) = (3,4)$, then $f_1 = f_2 = 0$, forcing $d_1 \ge 1, d_2 \ge 1$ and $d_1 + d_2 \ge 2 > 1 = 4 - 3$, contradiction.
  - *Every $p \ge 7$, $(c, tp+c, (t+1)p+t)s$, $k_3 = ((t+1)p + (c+1))s$:* Since $d_2 \ge t$ and $d_3 \ge t+1$, we have $d_2 + d_3 \ge 2t + 1 = p - 2$, leaving only $(d_1, d_2, d_3) \in \{(1, t, t+1), (0, t+1, t+1), (0, t, t+2)\}$. In the first case $f_2 \ge c, f_3 \ge c+1 \implies f_2 + f_3 \ge 2c+1 = p+2 > p-1$; in the second $f_1 \ge c, f_3 \ge c+1 \implies f_1 + f_3 \ge p+2 > p-1$; in the third $f_1 \ge c, f_2 \ge c \implies f_1 + f_2 \ge 2c = p+1 > p-1$. All three carry, contradiction.

- **Rate-sum inequalities for $p \ge 7$.** We verify directly: $r_1 + r_2 + k_3 = ((2t+1)p + 3c + 1)s = ((p-2)p + (3p+5)/2)s = (p^2 - (p-5)/2)s$, giving margin $\epsilon_p = (p-5)/(2p^2) > 0$; $r_1 + k_2 = (p^2 - tp)s$ (margin $(p-3)/(2p) > \epsilon_p$); $k_1 = (p^2 - c)s$ (margin $(p+1)/(2p^2) > \epsilon_p$); and $2r_3 = ((p-1)p + p - 3)s = (p^2 - 3)s < q$, giving $q - 2r_3 = 3s > 0$. (The small-$p$ rows satisfy the same inequalities by arithmetic.)

- **Non-triviality $x_{\mathrm{add}} \notin Q_X^\perp$ via explicit dual logical $L_X$.** In every row of the table, the listed triple $(w_1, w_2, w_3)$ is base-$p$ carry-free summing to $q-1$ and satisfies $r_i \le w_i < k_i$ for all $i \in [3]$. Define the monomial vector $L_X := \mathrm{ev}_{\mathbb{F}_q^3}(X_1^{q-1-w_1} X_2^{q-1-w_2} X_3^{q-1-w_3})$. Because $r_i \le w_i < k_i$, we have $r_i \le q - 1 - w_i < k_i$ for all $i$, so $L_X \in Q_X \setminus Q_Z^\perp$ (hence $L_X$ is orthogonal to $Q_X^\perp$). Using $\sum_{x \in \mathbb{F}_q} x^a = -1$ if $a = q-1$ and $0$ for $0 \le a < 2q-2$, $a \ne q-1$ (with $0^0 = 1$, so $\sum_{x \in \mathbb{F}_q} 1 = q \equiv 0 \pmod p$), and noting $0 < q-1-w_i+e_i < 2q-2$ (since $w_i \ge r_i > 0$), only the term $(e_1, e_2, e_3) = (w_1, w_2, w_3)$ survives in the inner product:
  $$\langle L_X, x_{\mathrm{add}} \rangle = -\binom{q-1}{w_1, w_2, w_3} (-1)^3 = \binom{q-1}{w_1, w_2, w_3} \not\equiv 0 \pmod p.$$
  Hence $x_{\mathrm{add}} \notin Q_X^\perp$. Finally, $\mathrm{wt}(x_{\mathrm{add}}) = |\{(u,v,w) \in \mathbb{F}_q^3 : u+v+w = 0\}| = q^2 = N^{2/3}$. By $X \leftrightarrow Z$ symmetry, $x_{\mathrm{add}} \in (Q_X + Q_Z^\perp) \setminus Q_Z^\perp$ as well. $\square$

**Consequence (no-go for decoding).** No constant-$\delta$ decoder—even with unbounded running time—exists for these valid constant-rate, constant-$\epsilon_p$ 3-factor quantum RS subsystem products over $\mathbb{F}_{p^m}$ ($m \ge 4$ for $p=2$, $m \ge 2$ for odd $p$). (Note: for prime fields $m = 1$, every triple summing to $p-1$ is carry-free, so $(r_1, r_2, p-1-r_1-r_2)$ violates $e_3 < k_3$ and $x_{\mathrm{add}} \notin Q_Z + Q_X^\perp$; thus whether 3-factor RS subsystem products over prime fields $\mathbb{F}_p$ have linear distance remains open.)

*(Remark on $u \ge 4$ in char $2$:* The same construction yields $d_X, d_Z \le q^{u-1} = N^{1-1/u} = o(N)$ for any fixed $u \ge 3$ over $\mathbb{F}_{2^m}$, $m \ge u+1$; e.g. for $u = 4, m = 5$, $(r_1, r_2, r_3, r_4) = (2, 3, 6, 12)q/32$ has $\epsilon = 1/32$, rate $0.11108$, and witness $(4, 3, 8, 16)$—verified in Section 7.)

---

## 3. Theorem 2: Extensions of [DH26] Prop. 4.18 & [BGV26] $u=3$ Supercode Relaxation Barrier

**Theorem 2 (Unconditional classical & relaxation barriers).**
1. **Characteristic 2, arbitrary $u \ge 3$ (vanishing rate-sum collapse).** Let $q = 2^m$ with $m \ge u$ and let $x_{\mathrm{add}}^{(u)} = \mathrm{ev}_{\mathbb{F}_q^u}(1 - (X_1 + \cdots + X_u)^{q-1})$ (weight $q^{u-1}$). Then $x_{\mathrm{add}}^{(u)} \in S_u(\mathrm{RS}_M)$ iff $M \ge q/2^{u-1} - 1$. In particular, for $k = q/2^{u-1}$ (rate-sum $u/2^{u-1} \to 0$ as $u \to \infty$), $(\mathrm{RS}(q, k), \dots, \mathrm{RS}(q, k))$ is not $\rho$-product-expanding for any $\rho > 1/q$.
   *Proof.* By Lucas's theorem, monomials have pairwise disjoint binary 1-bits summing to $q-1$. By pigeonhole, the $u-1$ highest binary bits can land in at most $u-1$ of the $u$ exponents, so $\min_i e_i \le q/2^{u-1} - 1$; equality is attained by $(q/2, q/4, \dots, q/2^{u-1}, q/2^{u-1} - 1)$. Every axis-parallel line meets $x_{\mathrm{add}}^{(u)}$ in at most $1$ point, so $L(x_{\mathrm{add}}^{(u)}) \ge \mathrm{wt}(x_{\mathrm{add}}^{(u)})$; by [DH26] Def. 4.1 ($\rho q L(x) \le \mathrm{wt}(x)$), this forces $\rho \le 1/q$. $\square$

2. **Every prime $p \equiv 2 \pmod 3$, $u = 3$ (rate-sum $< 1$ collapse).** For $q = p^m$ and $u = 3$, let $M_q^*$ be the threshold of [DH26] Prop. 4.18. Write $p = 3t + 2$ ($t \ge 0$). Then for all $m \ge 1$,
   $$\frac{M_q^*}{q} \le \frac{2p - 1}{6p} = \frac{1}{3} - \frac{1}{6p} \quad (\text{attained asymptotically as } m \to \infty),$$
   so the rate-sum $3(M_q^* + 1)/q \to 1 - 1/(2p) < 1$ (e.g., $0.900$ for $p=5$, $21/22 \approx 0.9545$ for $p=11$). By contrast, for $p \equiv 1 \pmod 3$, $M_q^* = (q-1)/3$ exactly (rate-sum $> 1$).
   *Proof.* In base $p$, the top digits $(d_1, d_2, d_3)$ sum to $p - 1 = 3t + 1$. Since $3t + 1$ is not divisible by $3$, either some $d_i \le t - 1$ (giving $e_i \le t/p - 1/q < (2p-1)/(6p)$), or $(d_1, d_2, d_3)$ is a permutation of $(t+1, t, t)$. In the latter case, the remaining digit sums are $p - 1$ (even for odd $p$; for $p=2$, $\min \le 1/4 = (4-1)/12$), so $\min(e_2, e_3) \le \frac{1}{2}(e_2 + e_3) \le t/p + \frac{1}{2}(p-1) \sum_{j=2}^m p^{-j} \le t/p + 1/(2p) = (2t+1)/(2p) = (2p-1)/(6p)$, with equality in the limit using top digits $(t+1, t, t)$ and all lower digits $(0, (p-1)/2, (p-1)/2)$. For $p = 3t+1$, $(t, t, t)$ in every digit achieves $(q-1)/3$ and any smaller digit gives $< (q-1)/3$. $\square$

3. **[BGV26] Def. 4.1, $u = 3$ supercode relaxation barrier.** Let $Q = Q_1 \otimes Q_2 \otimes Q_3$ be a [BGV26] Def. 4.1 code in characteristic 2 with $E_i = \mathbb{F}_{q_0}$ ($q_0 = 2^m$, $N = q_0^3$), disjoint $A_i \subseteq \mathbb{F}_q$ ($|A_i| = k_i$), $g_i(X_i) = \prod_{a \in A_i}(X_i - a)$, and $k_i \le \ell_i \le q_0$. Scaling entry $(x_1, x_2, x_3)$ by $(\beta_1(x_1)g_1(x_1)\beta_2(x_2)g_2(x_2)\beta_3(x_3))^{-1}$ is a monomial isometry mapping the classical supercode $Q_{1X}^\perp \boxplus Q_{2X}^\perp \boxplus Q_{3Z}$ **onto** $\mathrm{RS}(q_0, \ell_1 - k_1) \boxplus \mathrm{RS}(q_0, \ell_2 - k_2) \boxplus \mathrm{RS}(q_0, \ell_3)$ (over $\mathbb{F}_q$). Whenever $\ell_1 - k_1, \ell_2 - k_2, \ell_3 \ge q_0/4$, the word
   $$w := (\beta_1 \otimes \beta_2 \otimes \beta_3) * \mathrm{ev}_{\mathbb{F}_{q_0}^3}\!\big(g_1(X_1) g_2(X_2)\, (1 - (X_1 + X_2 + X_3)^{q_0 - 1})\big)$$
   lies in $Q_{1X}^\perp \boxplus Q_{2X}^\perp \boxplus Q_{3Z}$, has weight $q_0^2 = N^{2/3}$, and lies **outside** $Q_Z + Q_X^\perp$ for all large $q_0$:
   - *Proof of $w \notin Q_X^\perp$ (for $k_3 \ge 1$ and $\ell_1 - k_1, \ell_2 - k_2 < q_0/2$):* If $w \in Q_X^\perp$, dividing by $(\beta_1 \beta_2 \beta_3 g_1 g_2)$ on $E_1 \times E_2 \times E_3$ and interpolating yields $x_{\mathrm{add}} = \tilde{h}_1 + \tilde{h}_2 + g_3(X_3) \tilde{h}_3$ with $\deg_{X_1}(\tilde{h}_1) < \ell_1 - k_1$, $\deg_{X_2}(\tilde{h}_2) < \ell_2 - k_2$, and $\tilde{h}_3 \in \mathbb{F}_q[X_1, X_2, X_3]^{[0,q_0)^2 \times [0,\ell_3-k_3)}$ (so $\deg_{X_3}(g_3 \tilde{h}_3) < \ell_3$). Choose any carry-free binary triple $(e_1, e_2, e_3)$ summing to $q_0 - 1$ with $e_1 \ge \ell_1 - k_1$ and $e_2 \ge \ell_2 - k_2$ (e.g., $(512, 272, 239)$ for $q_0 = 1024$ and $(32, 16, 15)$ for $q_0 = 64$, with $e_1 = q_0/2$ and $e_2$ any power-of-2 sum in $[\ell_2 - k_2, q_0/2)$). Extracting the coefficient of $X_1^{e_1} X_2^{e_2}$ yields the single nonzero monomial $X_3^{e_3} = g_3(X_3) [X_1^{e_1} X_2^{e_2}] \tilde{h}_3$, impossible for every $e_3 \ge 0$ (even $e_3 = 0$ if $\ell_2 - k_2 = q_0/2 - 1$) since $0 \in \mathbb{F}_{q_0} = E_3$ and $A_3 \cap E_3 = \emptyset$ imply $g_3(0) \ne 0$ and hence $g_3 \nmid X_3^{e_3}$.
   - *For [BGV26]'s symmetric parameters $k_i = q_0/2$, $\ell_i = 3q_0/4$ ($q_0 \ge 64$):* $d_Z(Q) \ge (q_0/4 + 1)^3 > q_0^2 = \mathrm{wt}(w)$, and $w \notin Q_X^\perp$ as above, so $w \in (Q_{1X}^\perp \boxplus Q_{2X}^\perp \boxplus Q_{3Z}) \setminus (Q_Z + Q_X^\perp)$.
   - *Even in the strict rate-sum $< 1$ regime ($q_0 \ge 1024$):* taking $\ell_1 - k_1 = \ell_2 - k_2 = 266$, $\ell_3 = 410$ (rate-sum $942/1024 \approx 0.920 < 1$) with $\ell_1 = \ell_2 = 983, k_3 = 205$ still gives $d_Z(Q) \ge 42^2 \cdot 615 = 1{,}084{,}860 > 1{,}048{,}576 = q_0^2 = \mathrm{wt}(w)$ and $w \in (Q_{1X}^\perp \boxplus Q_{2X}^\perp \boxplus Q_{3Z}) \setminus (Q_Z + Q_X^\perp)$.

   **Consequence.** Unlike [GG25] Prop. 6.1 for $u = 2$, any polynomial-time decoder for [BGV26] $u=3$ codes *cannot* simply relax $Q_Z + Q_X^\perp$ to $Q_{1X}^\perp \boxplus Q_{2X}^\perp \boxplus Q_{3Z}$ in characteristic 2, even at rate-sum $< 1$—it must enforce the vanishing constraints on $A_i$ directly (or exploit the extension-field structure).

---

## 4. Theorem 3: Unconditional $\mathrm{poly}(n, \log q)$-Time Decoder for [BGV26] Def. 4.1 at $u = 2$

Note that in [BGV26] Def. 4.1, the field size is $q = q_0^{n_1' n_2'} = \exp(N)$, so any $\mathrm{poly}(n, q)$-time algorithm is exponential in $N$. Here we achieve **$\mathrm{poly}(n, \log q)$** time for arbitrary $q$, arbitrary disjoint $A_i, E_i \subseteq \mathbb{F}_q$, and arbitrary twists $\beta_i \in (\mathbb{F}_q^*)^{E_i}$.

**Theorem 3 (Unconditional `BGV` $u=2$ decoder in $\mathrm{poly}(n, \log q)$).** Let $q$ be any prime power, $n \ge 1$, $\epsilon \in (0, 1)$, and $Q = Q_1 \otimes Q_2 = C(q, 2, (\ell_i, A_i, E_i, \beta_i)_{i \in [2]})$ be any [BGV26] Def. 4.1 code with $|E_1| = |E_2| = n$, $|A_i| = k_i \le \ell_i \le n$, $A_i \cap E_i = \emptyset$, and $\beta_i \in (\mathbb{F}_q^*)^{E_i}$.
- **Z-decoding:** If $(\ell_1 - k_1) + \ell_2 \le (1-\epsilon)n$ and $\ell_1 \le (1-\epsilon)n$, then there exists $\delta = \delta(\epsilon) > 0$ and a classical algorithm running in time $\mathrm{poly}(n, \log q)$ (independent of $\epsilon$) that, given any $c \in \mathbb{F}_q^{E_1 \times E_2}$ with $|c - \tilde{c}| \le \delta n^2$ for some $\tilde{c} \in Q_Z' := Q_Z + Q_X^\perp$, outputs a representative $c' \in Q_Z'$ of the exact coset $\tilde{c} + Q_X^\perp$.
- **X-decoding:** By [BGV26] Lemma 4.3, $(Q_Z, Q_X) = C(q, 2, (n + k_i - \ell_i, A_i, E_i, \beta_i')_{i \in [2]})$ (with $\beta_i' \in (\mathbb{F}_q^*)^{E_i}$ explicitly computable in $O(n^2)$ field operations), so the symmetric condition $\ell_1 - k_1 \ge \epsilon n$ and $\ell_1 + \ell_2 - k_2 \ge (1 + \epsilon)n$ gives a $\mathrm{poly}(n, \log q)$-time $X$-decoder.
- **Explicit constant-rate, linear-distance family over $q = q_0^{n^2}$:** Choose $k_1 = 0.6n$, $k_2 = 0.3n$, $\ell_1 = 0.8n$, $\ell_2 = 0.65n$ ($\epsilon = 0.15$). Then logical rate is $k_1 k_2 / n^2 = 0.18$, $d_X, d_Z \ge (0.20n)(0.35n) = 0.07 N$, and both $X$- and $Z$-decoding run in $\mathrm{poly}(n, \log q) = \mathrm{poly}(N, \log q_0)$ time.

*Algorithm (`BGV-u2-DecZ`).* Let $g_i(X_i) = \prod_{a \in A_i} (X_i - a)$ (so $g_i(x_i) \ne 0$ for all $x_i \in E_i$ since $A_i \cap E_i = \emptyset$).
1. **Monomial rescaling:** Define $c_{\mathrm{sc}}(x_1, x_2) := (\beta_1(x_1) g_1(x_1) \beta_2(x_2))^{-1} c(x_1, x_2)$.
2. **2D dual-tensor RS decode:** Run [GG25] Thm. 5.2 on $c_{\mathrm{sc}}$ with respect to $C_1 = \mathrm{RS}_{E_1}(q, \ell_1 - k_1)$ and $C_2 = \mathrm{RS}_{E_2}(q, \ell_2)$ (note $(\ell_1 - k_1) + \ell_2 \le (1-\epsilon)n$), obtaining $c_{0,\mathrm{sc}} \in C_1 \boxplus C_2$.
3. **$A_2$-quotient projection:** Set $F_{\mathrm{ev}}(x_1, x_2) := g_1(x_1) c_{0,\mathrm{sc}}(x_1, x_2)$, and compute the unique polynomial $F(X_1, X_2) \in \mathbb{F}_q[X_1, X_2]^{[0,n)^2}$ with $\mathrm{ev}_{E}(F) = F_{\mathrm{ev}}$. Split $F = A + g_1 B$ with $\deg_{X_2}(A) < \ell_2$ and $\deg_{X_1}(B) < \ell_1 - k_1$ (by placing all monomials with $X_2$-degree $< \ell_2$ into $A$ and all monomials with $X_2$-degree $\ge \ell_2$ into $g_1 B$).
4. For each $a_2 \in A_2$, run Welch–Berlekamp for $\mathrm{RS}_{E_1}(q, \ell_1)$ on $\mathrm{ev}_{E_1}(A(X_1, a_2))$ to find the unique error vector $r_{a_2} \in \mathbb{F}_q^{E_1}$ of weight $\le \epsilon n / 3$ such that $\mathrm{ev}_{E_1}(A(X_1, a_2)) - r_{a_2} \in \mathrm{RS}_{E_1}(q, \ell_1)$.
5. For each $x_1 \in E_1$, Lagrange-interpolate the unique polynomial $r(x_1, X_2) \in \mathbb{F}_q[X_2]^{[0, k_2)}$ satisfying $r(x_1, a_2) = r_{a_2}(x_1)$ for all $a_2 \in A_2$. Return $c'(x_1, x_2) := \beta_1(x_1)\beta_2(x_2)\big(F_{\mathrm{ev}}(x_1, x_2) - r(x_1, x_2)\big)$.

*Proof.*
Let $\rho = \rho(\epsilon) > 0$ and $\alpha = \alpha(\epsilon) \ge 1$ be the constants of [GG25] Thm. 3.28 and Thm. 5.2. Set $\eta := \min\{\epsilon/3,\, \rho \epsilon / 20\}$ and $\delta := \rho \eta / (2 \alpha)$.
1. **Distance of $Q_Z' / Q_X^\perp$.** Rescaling by $(\beta_1 g_1 \beta_2)^{-1}$ is a Hamming-weight-preserving isomorphism sending $Q_{1X}^\perp \mapsto C_1$ and $Q_{2Z} \mapsto C_2$, so $(C_1, C_2)$ has $\rho$-product expansion by [GG25] Thm. 3.28, and every nonzero element of $Q_Z' \setminus Q_X^\perp \subseteq Q_{1X}^\perp \boxplus Q_{2Z}$ has weight $\ge \rho \cdot \min(\ell_1 - k_1, n - \ell_2)$—more sharply, by [GG25] Lemma 4.9 applied to $(Q_{1X}^\perp, Q_{2Z})$ and $Q_{1Z}$ ($\dim Q_{1Z} = \ell_1 \le (1-\epsilon)n$, so $d(Q_{1Z}) = n - \ell_1 + 1 > \epsilon n$), every $z \in Q_Z' \setminus Q_X^\perp$ satisfies $|z| \ge (\rho n)(\epsilon n) = \rho \epsilon n^2$.
2. **Error decomposition.** Let $\tilde{c}_{\mathrm{sc}} = (\beta_1 g_1 \beta_2)^{-1} \tilde{c} \in C_1 \boxplus C_2$. Since $|c_{\mathrm{sc}} - \tilde{c}_{\mathrm{sc}}| = |c - \tilde{c}| \le \delta n^2$, [GG25] Thm. 5.2 yields $|c_{0,\mathrm{sc}} - c_{\mathrm{sc}}| \le \alpha \delta n^2$, hence $b_0 := c_{0,\mathrm{sc}} - \tilde{c}_{\mathrm{sc}} \in C_1 \boxplus C_2$ satisfies $|b_0| \le (\alpha + 1)\delta n^2 \le 2\alpha\delta n^2 = \rho \eta n^2$. By $\rho$-product expansion of $(C_1, C_2)$, write $b_0 = \mathrm{ev}_E(B_1 + B_2)$ with $\deg_{X_1}(B_1) < \ell_1 - k_1$, $\deg_{X_2}(B_2) < \ell_2$, and $|H_1|, |H_2| \le \eta n$, where $H_1 = \{x_2 \in E_2 : B_1(X_1, x_2) \not\equiv 0\}$ and $H_2 = \{x_1 \in E_1 : B_2(x_1, X_2) \not\equiv 0\}$. Let $A_2^{\mathrm{err}} \in \mathbb{F}_q[X_1, X_2]^{[0,n) \times [0,\ell_2)}$ be the unique $E_1 \times E_2$ interpolation of $g_1 \mathrm{ev}_E(B_2)$ (i.e., $g_1 B_2 \bmod \prod_{x_1 \in E_1}(X_1 - x_1)$, which preserves $\deg_{X_2} < \ell_2$ and vanishes identically in $X_2$ for all $x_1 \in E_1 \setminus H_2$), so $g_1 b_0 = \mathrm{ev}_E(g_1 B_1 + A_2^{\mathrm{err}})$.
3. **Exactness of Step 4.** Write $(\beta_1 \beta_2)^{-1} \tilde{c} = \mathrm{ev}_E(s_Z + g_1 B_Z + g_2 C_Z)$ with $s_Z \in \mathbb{F}_q[X]^{[0,\ell_1)\times[0,\ell_2)}$, $\deg_{X_1}(B_Z) < \ell_1 - k_1$, and $\deg_{X_2}(C_Z) < \ell_2 - k_2$. Note that $F$ has degree $< n$ in each variable, and for every $j_2 \ge \ell_2$, $[X_2^{j_2}] F \in g_1 \mathbb{F}_q[X_1]^{[0,\ell_1-k_1)}$ (since $c_{0,\mathrm{sc}} \in C_1 \boxplus C_2$). Hence the split $F = A + g_1 B$ with $\deg_{X_2}(A) < \ell_2$ and $\deg_{X_1}(B) < \ell_1 - k_1$ is exact. Because both sides of
   $$A(X_1, X_2) + g_1(X_1) B(X_1, X_2) \equiv s_Z(X_1, X_2) + g_1(X_1)(B_Z + B_1)(X_1, X_2) + g_2(X_2) C_Z(X_1, X_2) + A_2^{\mathrm{err}}(X_1, X_2)$$
   have degree $< n$ in each variable and agree on $E_1 \times E_2$ ($|E_i| = n$), they are equal identically in $\mathbb{F}_q[X_1, X_2]$. Evaluating at $X_2 = a_2 \in A_2$ kills $g_2(a_2) C_Z$ and gives
   $$A(X_1, a_2) = \underbrace{\big(s_Z + g_1(B_Z + B_1 - B)\big)(X_1, a_2)}_{\in\, \mathbb{F}_q[X_1]^{[0,\ell_1)}} + A_2^{\mathrm{err}}(X_1, a_2).$$
   Since $A_2^{\mathrm{err}}(x_1, X_2) \equiv 0$ for all $x_1 \in E_1 \setminus H_2$, we have $|\mathrm{ev}_{E_1}(A_2^{\mathrm{err}}(X_1, a_2))| \le |H_2| \le \eta n \le \epsilon n / 3 < (n - \ell_1 + 1)/2$. Hence Welch–Berlekamp for $\mathrm{RS}_{E_1}(q, \ell_1)$ recovers $r_{a_2} = \mathrm{ev}_{E_1}(A_2^{\mathrm{err}}(X_1, a_2))$ uniquely for every $a_2 \in A_2$!
4. **Membership $c' \in Q_Z'$ and coset equality.** In Step 5, for every $x_1 \in E_1$, $r(x_1, X_2)$ has $X_2$-degree $< k_2$ and vanishes identically for all $x_1 \in E_1 \setminus H_2$. Put $F' := F - r = (A - r) + g_1 B$. Since $\deg_{X_2}(A - r) < \ell_2$ and $\deg(g_2) = k_2 \le \ell_2$, Euclidean division by $g_2(X_2)$ writes $A - r = s(X_1, X_2) + g_2(X_2) q(X_1, X_2)$ with $\deg_{X_2}(s) < k_2$ and $\deg_{X_2}(q) < \ell_2 - k_2$. For every $a_2 \in A_2$, $s(X_1, a_2) = (A - r)(X_1, a_2) \in \mathbb{F}_q[X_1]^{[0,\ell_1)}$; since $|A_2| = k_2 > \deg_{X_2}(s)$, Lagrange interpolation gives $s \in \mathbb{F}_q[X]^{[0,\ell_1)\times[0,k_2)} \subseteq \mathbb{F}_q[X]^{[0,\ell_1)\times[0,\ell_2)}$. Thus $c' = (\beta_1 \otimes \beta_2)\,\mathrm{ev}_E(s + g_2 q + g_1 B) \in Q_Z + Q_{2X}^\perp + Q_{1X}^\perp = Q_Z'$. Moreover,
   $$|c' - \tilde{c}| \le |c' - \beta_1\beta_2 F_{\mathrm{ev}}| + |\beta_1\beta_2 F_{\mathrm{ev}} - \tilde{c}| \le |H_2| n + (|H_1| + |H_2|) n \le 3 \eta n^2 \le \frac{3}{20} \rho \epsilon n^2 < \rho \epsilon n^2 \le d(Q_Z' \setminus Q_X^\perp).$$
   Therefore $c' - \tilde{c} \in Q_X^\perp$.
5. **Runtime.** Every step uses only $\mathrm{poly}(n)$ field operations over $\mathbb{F}_q$ (linear systems of size $\mathrm{poly}(n)$, gcds of degree $\le n$, Welch–Berlekamp of length $n$, Lagrange interpolation over $|A_2| = k_2 \le n$ points; no iteration over $\mathbb{F}_q$), so total time is $\mathrm{poly}(n, \log q)$ (independent of $\epsilon$). *(Note: in Step 4, if $k_2 = 0$ there is nothing to interpolate; if [GG25] Thm. 5.2 or WB fails, output $0$.)* $\square$

---

## 5. Theorem 4: Unconditional $u=3$ Decoder up to $\Omega_\epsilon(N^{2/3})$ Errors (No 3-Fold Product Expansion!)

Despite Theorems 1–2 showing that 3-fold RS product expansion fails in characteristic 2 and for all $p \equiv 2 \pmod 3$, we can unconditionally decode $C_1 \boxplus C_2 \boxplus C_3$ up to weight $\Omega_\epsilon(n^2) = \Omega_\epsilon(N^{2/3})$—matching the exact weight scale of $x_{\mathrm{add}}$—using **only** 2-fold RS product expansion ([GG25] Thm. 3.28 & Thm. 5.2)!

**Theorem 4 (Unconditional $u=3$ bounded-distance $\alpha$-decoder).** Let $q$ be any prime power, $n \ge 1$, $\epsilon \in (0, 1)$, and for $i \in [3]$ let $C_i = \mathrm{RS}_{E_i}(q, k_i)$ with $|E_i| = n$ and $k_i + k_j \le (1-\epsilon)n$ for all $i \ne j$ (in particular, whenever $k_1 + k_2 + k_3 \le (1-\epsilon)n$). Let $\rho_2 = \rho_2(\epsilon) > 0$, $\alpha_2 = (1000/(\rho_2\epsilon))^2$, and $d_0^{(2)} = (\rho_2\epsilon n/1000)^2$ be the 2D parameters of [GG25] Thm. 5.2. Put
$$d_0 := \min\!\left(\frac{\epsilon}{9}\, d_0^{(2)},\; \frac{\rho_2 \epsilon^2}{40(\alpha_2 + 1)}\, n^2\right) = \Omega_\epsilon(n^2).$$
Then there is a $\mathrm{poly}(n, \log q)$-time algorithm (independent of $\epsilon$) that, given any $c \in \mathbb{F}_q^{E_1 \times E_2 \times E_3}$ with $d(c, C_1 \boxplus C_2 \boxplus C_3) \le d_0$, outputs $c_{\mathrm{out}} \in C_1 \boxplus C_2 \boxplus C_3$ satisfying
$$|c_{\mathrm{out}} - c| \le \frac{9 \alpha_2}{\epsilon}\, d(c, C_1 \boxplus C_2 \boxplus C_3) = O_\epsilon\big(d(c, C_1 \boxplus C_2 \boxplus C_3)\big).$$
*(Crucially, this requires **zero** 3-fold product expansion and holds identically in characteristic 2—even when $x_{\mathrm{add}} \in C_1 \boxplus C_2 \boxplus C_3$—and over arbitrary extension fields $\mathbb{F}_q$.)*

*Algorithm (`u3-BD-Decode`).* Fix a full-rank parity-check matrix $H_3 \in \mathbb{F}_q^{(n-k_3)\times n}$ for $C_3$ and a right inverse $H_3^+ \in \mathbb{F}_q^{n \times (n-k_3)}$ ($H_3 H_3^+ = I_{n-k_3}$).
1. **Syndrome projection:** Compute $s_3 := H_3^{(3)}(c) \in (\mathbb{F}_q^{n-k_3})^{E_1 \times E_2}$. For each $r \in [n-k_3]$, run 2D [GG25] Thm. 5.2 on the slice $s_3(\cdot,\cdot,r)$ with respect to $C_1 \boxplus C_2$, obtaining $s_3'(\cdot,\cdot,r) \in C_1 \boxplus C_2$.
2. **Lift to code:** Set $c_2 := (H_3^+)^{(3)}(s_3') \in C_1 \boxplus C_2 \subseteq C_1 \boxplus C_2 \boxplus C_3$, and set $y_0 := c_2 - c$.
3. **Pass 1 ($X_2$-planes):** For each $x_2 \in E_2$, run 2D [GG25] Thm. 5.2 on the plane $y_0(\cdot, x_2, \cdot)$ with respect to $C_1 \boxplus C_3$, obtaining $a_{x_2} \in C_1 \boxplus C_3$, and set $y_1(\cdot, x_2, \cdot) := y_0(\cdot, x_2, \cdot) - a_{x_2}$.
4. **Pass 2 ($X_1$-planes):** For each $x_1 \in E_1$, run 2D [GG25] Thm. 5.2 on the plane $y_1(x_1, \cdot, \cdot)$ with respect to $C_2 \boxplus C_3$, obtaining $a'_{x_1} \in C_2 \boxplus C_3$, and set $y_2(x_1, \cdot, \cdot) := y_1(x_1, \cdot, \cdot) - a'_{x_1}$.
5. **Output:** $c_{\mathrm{out}} := c + y_2$.

*Proof.*
Write $c = a + b$ with $a = a_1 + a_2 + a_3 \in C_1 \boxplus C_2 \boxplus C_3$ ($a_i \in C_i^{(i)}$) and $|b| = d(c, C_1 \boxplus C_2 \boxplus C_3) \le d_0$. Since $y_2 - y_0 \in (C_1^{(1)} + C_3^{(3)}) + (C_2^{(2)} + C_3^{(3)}) = C_1 \boxplus C_2 \boxplus C_3$ and $c_2 \in C_1 \boxplus C_2 \boxplus C_3$, we have $c_{\mathrm{out}} = c_2 + (y_2 - y_0) \in C_1 \boxplus C_2 \boxplus C_3$ unconditionally.

- **Step 1–2 analysis.** Let $E_b := \{(x_1, x_2) : b(x_1, x_2, \cdot) \ne 0\}$ ($|E_b| \le |b| \le d_0 \le d_0^{(2)}$). For each $r \in [n-k_3]$, $s_3(\cdot,\cdot,r) = H_3^{(3)}(a_1 + a_2)(\cdot,\cdot,r) + H_3^{(3)}(b)(\cdot,\cdot,r)$ with $|H_3^{(3)}(b)(\cdot,\cdot,r)| \le |E_b| \le |b| \le d_0^{(2)}$. Thus [GG25] Thm. 5.2 outputs $s_3'(\cdot,\cdot,r)$ such that $q_3^r := s_3'(\cdot,\cdot,r) - H_3^{(3)}(a_1 + a_2)(\cdot,\cdot,r) \in C_1 \boxplus C_2$ satisfies $|q_3^r| \le (\alpha_2 + 1)|b|$. By $\rho_2$-product expansion of $(C_1, C_2)$, write $q_3^r = p_1^r + p_2^r$ with $p_1^r \in C_1^{(1)}$, $p_2^r \in C_2^{(2)}$, and $|\mathrm{supp}_{E_2}(p_1^r)|, |\mathrm{supp}_{E_1}(p_2^r)| \le (\alpha_2 + 1)|b|/(\rho_2 n) < \epsilon n/4$ (by $d_0 < \frac{\rho_2 \epsilon}{4(\alpha_2+1)} n^2$). Since the final step of [GG25] Thm. 5.2 is Algorithm 3 (which leaves no nonzero $C_1$ or $C_2$ codeword within distance $< \epsilon n/2$ of a line of $t_3^r = s_3^r - s_3'^r = H_3^{(3)}(b)_r - p_1^r - p_2^r$), every $x_1 \in \mathrm{supp}_{E_1}(p_2^r)$ satisfies $|E_b \cap (\{x_1\} \times E_2)| + |\mathrm{supp}_{E_2}(p_1^r)| \ge \epsilon n/2$, hence $|E_b \cap (\{x_1\} \times E_2)| \ge \epsilon n/4$. Therefore $\mathrm{supp}_{E_1}(p_2^r) \subseteq B_1 := \{x_1 \in E_1 : |E_b \cap (\{x_1\} \times E_2)| \ge \epsilon n/4\}$ (independent of $r$), with $|B_1| \le 4|E_b|/(\epsilon n) \le 4|b|/(\epsilon n) < \epsilon n/8$. Lifting via $(H_3^+)^{(3)}$ gives $H_3^{(3)}(c_2 - a) = q_3 = p_1 + p_2$, so $c_2 - a = u_1 + u_2 + u_3$ with $u_1 = (H_3^+)^{(3)}(p_1) \in C_1^{(1)}$, $u_3 \in C_3^{(3)}$, and $u_2 = (H_3^+)^{(3)}(p_2) \in C_2^{(2)}$ supported strictly on $B_1 \times E_2 \times E_3$. Thus $y_0 = u_1 + u_2 + u_3 - b$.

- **Pass 1 analysis.** For each $x_2 \in E_2$, write $y_0|_{P_{2,x_2}} = (u_1 + u_3)|_{P_{2,x_2}} + (u_2 - b)|_{P_{2,x_2}}$, where $(u_1 + u_3)|_{P_{2,x_2}} \in C_1 \boxplus C_3$ and
  $$|(u_2 - b)|_{P_{2,x_2}}| \le |B_1| n + |b| \le \left(\frac{4}{\epsilon} + 1\right)|b| \le \frac{5}{\epsilon}|b| \le d_0^{(2)}.$$
  Hence 2D [GG25] Thm. 5.2 yields $y_1|_{P_{2,x_2}} = (u_2 - b)|_{P_{2,x_2}} - q_{x_2}$ with $q_{x_2} \in C_1 \boxplus C_3$ of weight $|q_{x_2}| \le (\alpha_2 + 1)(5/\epsilon)|b|$. By $\rho_2$-product expansion of $(C_1, C_3)$, write $q_{x_2} = p'_{1,x_2} + p'_{3,x_2}$ with $p'_{1,x_2} \in C_1^{(1)}$ ($X_3$-support $B_3(x_2)$), $p'_{3,x_2} \in C_3^{(3)}$ ($X_1$-support $S_1(x_2)$), and $|B_3(x_2)|, |S_1(x_2)| \le \frac{5(\alpha_2 + 1)}{\rho_2 \epsilon n}|b| < \epsilon n/8$ (by choice of $d_0$). By 2D Algorithm 3 on $P_{2,x_2}$:
  - for every $x_3 \in B_3(x_2)$, $|u_2|_{E_1\times\{x_2,x_3\}}| + |b|_{E_1\times\{x_2,x_3\}}| + |S_1(x_2)| \ge \epsilon n/2$. Since $|u_2|_{E_1\times\{x_2,x_3\}}| \le |B_1| < \epsilon n/8$ and $|S_1(x_2)| < \epsilon n/8$, we get $|b|_{E_1\times\{x_2,x_3\}}| \ge \epsilon n/4$, so $|B_3(x_2)| \le 4|b|_{P_{2,x_2}}|/(\epsilon n)$;
  - for every $x_1 \in B_1'(x_2) := S_1(x_2) \setminus B_1$, $u_2$ vanishes identically on $\{x_1, x_2\} \times E_3$, so $|b|_{\{x_1,x_2\}\times E_3}| \ge \epsilon n/2 - |B_3(x_2)| > \epsilon n/4$, hence $|B_1'(x_2)| \le 4|b|_{P_{2,x_2}}|/(\epsilon n)$.

  Therefore $y_1 = \big(u_2 - \sum_{x_2} p'_{3,x_2}|_{B_1}\big) + e_1$, where $u_2 - \sum_{x_2} p'_{3,x_2}|_{B_1} \in C_2^{(2)} + C_3^{(3)}$ and
  $$|e_1| \le |b| + n \sum_{x_2 \in E_2} \big(|B_3(x_2)| + |B_1'(x_2)|\big) \le |b| + \frac{8}{\epsilon} \sum_{x_2 \in E_2} |b|_{P_{2,x_2}}| = \left(1 + \frac{8}{\epsilon}\right)|b| \le \frac{9}{\epsilon}|b| \le d_0^{(2)}.$$

- **Pass 2 analysis.** For every $x_1 \in E_1$, $d(y_1|_{P_{1,x_1}}, C_2 \boxplus C_3) \le |e_1|_{P_{1,x_1}}| \le |e_1| \le d_0^{(2)}$, so 2D [GG25] Thm. 5.2 yields $|y_2|_{P_{1,x_1}}| \le \alpha_2 |e_1|_{P_{1,x_1}}|$. Summing over all $x_1 \in E_1$ gives $|y_2| \le \alpha_2 |e_1| \le \frac{9\alpha_2}{\epsilon}|b|$.

- **Runtime.** At most $3n$ calls to 2D [GG25] Thm. 5.2 plus $O(n^4)$ field operations, total time $\mathrm{poly}(n, \log q)$ (independent of $\epsilon$). $\square$

*(Subtle note: in Step 1, if $d(c, C_1\boxplus C_2\boxplus C_3) \le d_0$, we used $|H_3^{(3)}(b)_r| \le |b| \le d_0^{(2)}$, and in Pass 1/2 we also used the internal Algorithm 3 invariant of [GG25] Thm. 5.2 verbatim—confirmed in [GG25] Sec. 5.1, where the output is $c + y'$ with $y'$ returned by Algorithm 3.)*

---

## 6. Theorem 5: Vector-Valued Base-Locus Lemma & Conditional $u=3$ Constant-Fraction Reduction

Towards full $\Omega_{\rho,\epsilon}(N) = \Omega_{\rho,\epsilon}(n^3)$-weight decoding of $C_1 \boxplus C_2 \boxplus C_3$ and $Q_1 \otimes Q_2 \otimes Q_3$ when 3-fold $\rho$-product expansion holds (e.g., over families where $x_{\mathrm{add}}$ fails), we prove (i) a new geometric lemma eliminating algebraic-closure base-locus blowups in 3D locator decoding, and (ii) exact $u=3$ generalizations of [GG25] Algorithms 2, 3, and 4 (reducing full decoding completely to the single initialization subroutine `DecInit`).

**Lemma 5.1 (Vector-Valued Base-Locus Lemma).** Let $W$ be any finite-dimensional $\mathbb{F}_q$-vector space, $u \ge 0$, $1 \le d \le n$, $E = E_1 \times \cdots \times E_u$ ($|E_i| = n$), and let $V \subseteq A := W[X_1, \dots, X_u]^{[0, d)^u}$ be any $\mathbb{F}_q$-linear subspace. Writing $\kappa(x) := \mathrm{codim}_W(\{e(x) : e \in V\})$, we have
$$\sum_{x \in E} \kappa(x) \le \left(\frac{n}{d}\right)^u \mathrm{codim}_A(V).$$
*Proof.* For each $x \in E$, pick $L_x \subseteq W^*$ of dimension $\kappa(x)$ annihilating $\{e(x) : e \in V\}$, and let $\Phi_E : A \to \prod_{x \in E} L_x^*$ send $e \mapsto (\ell \mapsto \ell(e(x)))_{x \in E}$. Since $V \subseteq \ker \Phi_E$, $\mathrm{rk}(\Phi_E) \le \mathrm{codim}_A(V)$. We prove $\sum_{x \in E} \dim(L_x) \le (n/d)^u \mathrm{rk}(\Phi_E)$ by induction on $u$. For $u = 0$, $\Phi_E : W \to L^*$ is surjective, so $\mathrm{rk}(\Phi_E) = \dim L$. For $u \ge 1$, let $E' = E_1 \times \cdots \times E_{u-1}$, and for $a \in E_u$ let $m(a) := \mathrm{rk}(\Phi_{E' \times \{a\}})$. Order $E_u = \{a_1, \dots, a_n\}$ with $m(a_1) \ge \cdots \ge m(a_n)$. For each $t \in [d]$, select a list $T_t$ of $m(a_t)$ pairs $(x', \ell)$ ($\ell \in L_{(x', a_t)}$) giving linearly independent functionals on $W[X']^{[0,d)^{u-1}}$. We claim $\{e \mapsto \ell(e(x', a_t)) : t \in [d], (x', \ell) \in T_t\}$ is linearly independent on $A$: given a dependence $\sum_{t=1}^d \sum_{(x',\ell) \in T_t} c_{t,x',\ell} \ell(e(x', a_t)) = 0$, downward induction on $t = d, \dots, 1$ testing $e(X', X_u) = p(X') \prod_{i=1}^{t-1}(X_u - a_i) \in A$ kills all terms with $i < t$ (by the product) and $i > t$ (by induction), leaving $(\prod_{i<t}(a_t - a_i)) \sum_{T_t} c_{t,x',\ell} \ell(p(x')) = 0$ for all $p$, hence all $c_{t,x',\ell} = 0$. Thus $\mathrm{rk}(\Phi_E) \ge \sum_{t=1}^d m(a_t)$. By the IH and monotonicity $m(a_t) \le m(a_d) \le \frac{1}{d}\sum_{i=1}^d m(a_i)$ for $t > d$,
$$\sum_{x \in E} \dim(L_x) \le \left(\frac{n}{d}\right)^{u-1}\!\left(\sum_{t=1}^d m(a_t) + (n - d)m(a_d)\right) \le \left(\frac{n}{d}\right)^u \sum_{t=1}^d m(a_t) \le \left(\frac{n}{d}\right)^u \mathrm{rk}(\Phi_E). \qquad \square$$

*(Application to $u=3$ `Algorithm 1`: taking $W = \mathbb{F}_q[X_1]^{[0, d)}$, $u = 2$ on $E_2 \times E_3$, bounds $\sum_{(x_2, x_3)} \deg\gcd(g_1'^{x_2,x_3}(X_1), e_0(X_1, x_2, x_3)) \le (n/d)^2 \mathrm{codim}(V)$ directly over $\mathbb{F}_q$, avoiding algebraic-closure roots $\alpha \in \overline{\mathbb{F}}_q \setminus E_1$!)*

**Theorem 5.2 (Exact $u=3$ reduction of Algorithms 2, 3, and 4).** Let $C_i = \mathrm{RS}_{E_i}(q, k_i)$ ($|E_i| = n$), $k_1 + k_2 + k_3 \le (1-\epsilon)n$, $s \ge 0$ with $k_1 + k_2 + k_3 + 3s \le (1-\epsilon/2)n$, and $C_i' = \mathrm{RS}_{E_i}(q, k_i + s)$. Assume $(C_1, C_2, C_3)$ and $(C_1', C_2', C_3')$ are $\rho$-product-expanding ($\rho > 0$), and let $\rho_2, \alpha_2, d_0^{(2)} = (c_2 n)^2$ be the 2D parameters for $\epsilon/2$. There exist explicit constants $\delta_1 = \Omega_{\rho,\epsilon}(1)$, $\delta_0 = \Omega_{\rho,\epsilon}(1)$, and $\alpha = O_{\rho,\epsilon}(1)$ such that:
1. **(2-stage Algorithm 2 + 2D-augmented Algorithm 3):** Given any $c' \in C_1' \boxplus C_2' \boxplus C_3'$ with $|c' - c| \le \delta_1 n^3$ where $c = a + b$, $a \in C_1 \boxplus C_2 \boxplus C_3$, $|b| \le \delta_0 n^3$, a $\mathrm{poly}(n, \log q)$-time algorithm outputs $c_{\mathrm{out}} \in C_1 \boxplus C_2 \boxplus C_3$ with $|c_{\mathrm{out}} - c| \le \alpha |b|$:
   - *Step 2A:* For each $i \in [3]$ and $j_i \in [k_i, k_i + s)$, run 2D [GG25] Thm. 5.2 on $\mathrm{ev}([X_i^{j_i}] c')$ w.r.t. $C_j' \boxplus C_l'$, obtaining remainder $r_i^{j_i}$; set $c_1 := c' - \sum_{i, j_i} X_i^{j_i} r_i^{j_i}$.
   - *Step 2B:* For each pair $\{i, j\} \subset [3]$ (complement $\{l\}$) and $(j_i, j_j) \in [k_i, k_i+s) \times [k_j, k_j+s)$, run 1D Welch–Berlekamp for $C_l'$ on $\mathrm{ev}_{E_l}([X_i^{j_i}, X_j^{j_j}] c_1)$ to recover remainder $r_{ij}^{j_i, j_j}$; set $c_2 := c_1 - \sum_{i<j, j_i, j_j} X_i^{j_i} X_j^{j_j} r_{ij}^{j_i, j_j}$.
   - *Step 3 (2D-augmented peeling):* Set $y := c_2 - c$ and loop while either (a) some line $\ell$ in direction $i$ has $c_i \in C_i \setminus \{0\}$ with $|y|_\ell - c_i| < \epsilon n/2$ (subtract $c_i \otimes 1_\ell$), or (b) some plane $P_{i, x_i}$ has 2D [GG25] Thm. 5.2 (called with parameter $\epsilon/2$) returning $a_{2D} \in C_j \boxplus C_l$ with $|y|_{P_{i,x_i}} - a_{2D}| < |y|_{P_{i,x_i}}|$ (subtract $a_{2D} \otimes 1_{x_i}$). Output $c + y$.
2. **(2-stage Algorithm 4 — quantum subsystem decoder):** For $Q = Q_1 \otimes Q_2 \otimes Q_3$ with $r_i = \dim(Q_{iX}^\perp)$, $k_i = \dim(Q_{iZ})$, $r_1 + r_2 + k_3 \le (1-\epsilon)n$, $r_1 + k_2 \le (1-\epsilon)n$, $k_1 \le (1-\epsilon)n$, and $(Q_{1X}^\perp, Q_{2X}^\perp, Q_{3Z})$ $\rho$-product-expanding, given any $c_0 \in Q_{1X}^\perp \boxplus Q_{2X}^\perp \boxplus Q_{3Z}$ within $\delta_1' n^3$ of $\tilde{c}_Z \in Q_Z'$, (a) run 2D [GG25] Prop. 6.1 on $\mathrm{ev}([X_3^{j_3}] c_0)$ w.r.t. $Q_Z'^{(12)}$ for $j_3 \in [r_3, k_3)$, subtract remainders to get $c_1 \in Q_Z'$ (its internal Alg. 4 modifies lines of $Q_{2Z}$ indexed by $x_1 \in H_1^{(j_3)} \subseteq B_{3,1}$ from Alg. 3 on $c_{\mathrm{Alg3}}^{j_3}$, avoiding an $O(n)$ blowup summing over $j_3$, so Step 2B is already redundant); equivalently, replacing Prop. 6.1 with 2D [GG25] Thm. 5.2 (w.r.t. $Q_{1X}^\perp \boxplus Q_{2Z}$) and running (b) 1D Welch–Berlekamp for $Q_{1Z}$ on $\mathrm{ev}_{E_1}([X_2^{j_2}, X_3^{j_3}] c_1)$ for $(j_2, j_3) \in [r_2, k_2) \times [r_3, k_3)$ (noting $[X_2^{j_2}, X_3^{j_3}] h_2 = 0$ since $\deg_{X_2}(h_2) < r_2 \le j_2$) and subtracting remainders yields $c_2 \in Q_Z'$ with $c_2 - \tilde{c}_Z \in Q_X^\perp$.

*Proof sketch (full algebraic verification).*
In (1), write $c' - a = h_1 + h_2 + h_3$ with $h_i \in (C_i')^{(i)}$ and $|H_i| \le (\delta_1 + \delta_0)n^2/\rho$. In Step 2A, for $\delta_1, \delta_0$ small enough that $|H_i| \le d_0^{(2)}$ and $(\alpha_2 + 1)(\delta_1 + \delta_0)n/(\rho\rho_2) < \epsilon n/8$, 2D Algorithm 3 ensures $q_i^{j_i} := [X_i^{j_i}] h_i - r_i^{j_i} = p_{i,j}^{j_i} + p_{i,l}^{j_i}$ has $p_{i,j}^{j_i} \in (C_j')^{(j)}$ supported strictly on the $j_i$-independent set $B_{i,l} := \{x_l : |H_i \cap (E_j \times \{x_l\})| \ge \epsilon n/8\}$ of size $\le 8(\delta_1+\delta_0)n/(\rho\epsilon)$. Thus $c_1 - a = \sum_i h_i^{\mathrm{lo}} + \sum_{i \ne j} q_{i,j}$. In Step 2B, $[X_i^{j_i}, X_j^{j_j}] c_1$ equals a $C_l'$-codeword (from $a + h_l^{\mathrm{lo}} + q_{i,l} + q_{j,l} + q_{l,i} + q_{l,j}$) plus $[X_i^{j_i}, X_j^{j_j}](q_{i,j} + q_{j,i})$, whose support lies in $B_{i,l} \cup B_{j,l}$ of size $\le 16(\delta_1+\delta_0)n/(\rho\epsilon) < (n - k_l - s)/2$; hence 1D WB recovers $r_{ij}^{j_i,j_j}$ exactly, leaving $[X_1^{j_1}, X_2^{j_2}, X_3^{j_3}] c_2 = 0$ for all $j_i \ge k_i$ (so $c_2 \in C_1 \boxplus C_2 \boxplus C_3$ identically, and $|c_2 - c| \le (1 + 3/\rho + 96/(\rho\epsilon))(\delta_1 + \delta_0)n^3 =: M$). In Step 3, termination takes $\le n^3$ iterations since $|y|$ strictly decreases at every step; choosing $\delta_1, \delta_0$ so that $2M/(\rho n) \le \min(d_0^{(2)}/2, \rho_2 \epsilon n^2/(25\alpha_2))$, a minimum-line-count decomposition $a'' = y' + b = u_1 + u_2 + u_3$ satisfies $|U_3| \le 2M/(\rho n)$ and $|U_1(P_{3,x_3})| + |U_2(P_{3,x_3})| < \epsilon n/6$ for every $x_3 \notin B_3(b) := \{x_3 : |b|_{P_{3,x_3}}| > \min(d_0^{(2)}/2, \rho_2\epsilon n^2/(25\alpha_2))\}$ (otherwise $d(y'|_{P_{3,x_3}}, C_1 \boxplus C_2) \le |U_3| + |b|_{P_{3,x_3}}| \le 2\min(d_0^{(2)}/2, \rho_2\epsilon n^2/(25\alpha_2))$, while 2D $\rho_2$-expansion forces $|(u_1+u_2)|_{P_{3,x_3}}| \ge (\rho_2\epsilon/6)n^2$ and Step 3(b) with parameter $\epsilon/2$ strictly decreases $|y'|$). Every $(x_2, x_3) \in U_1$ must then satisfy $x_2 \in B_2(b)$, $x_3 \in B_3(b)$, or $|b|_{E_1\times\{x_2,x_3\}}| \ge \epsilon n/6$ (else Step 3(a) fires), giving $|U_1| \le n(|B_2(b)| + |B_3(b)|) + 6|b|/(\epsilon n) = O_{\rho,\epsilon}(|b|/n)$, hence $|y'| \le |b| + n(|U_1| + |U_2| + |U_3|) = O_{\rho,\epsilon}(|b|)$. Part (2) follows identically: using 2D [GG25] Prop. 6.1 directly, Alg. 4 modifies lines of $Q_{2Z}$ indexed by $x_1 \in H_1^{(j_3)} \subseteq B_{3,1}$ (from Alg. 3 on $c_{\mathrm{Alg3}}^{j_3}$), so the union over $j_3$ remains inside $B_{3,1}$; alternatively, using 2D [GG25] Thm. 5.2 in Step 2A and 1D WB for $Q_{1Z}$ in Step 2B (where $|B_{3,1}| < (n - k_1)/2$ and $[X_2^{j_2}, X_3^{j_3}] h_2 = 0$ since $\deg_{X_2}(h_2) < r_2 \le j_2$) leaves $c_2 \in Q_Z'$ with $c_2 - \tilde{c}_Z \in Q_X^\perp$. $\square$

*(Exact gap remaining for $u=3$ $\Omega_{\rho,\epsilon}(n^3)$ decoding: completing `DecInit` (`Algorithm 1`) to handle heavy planes $B_i(F)$ where $|F_j \cap P_{x_i}| > \alpha n$ without inflating $\mathrm{codim}(V^{(j)})$ at low dyadic peeling round $j = 0$.)*

---

## 7. Numerical Verification

Repro command (single CPU core):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-015100/verify_pc015100.py
```

```
=== [1] Theorem 1: Universal u=3 quantum distance collapse (all primes p >= 2) ===
  p=2 (2,3,6)/16, m=4   : q= 16, eps=0.06250, rate=0.11719, witness=(2, 4, 9) PASS
  p=2 (2,3,6)/16, m=6   : q= 64, eps=0.06250, rate=0.11719, witness=(8, 16, 39) PASS
  p=2 (2,3,6)/16, m=8   : q=256, eps=0.06250, rate=0.11719, witness=(32, 64, 159) PASS
  p=2 (4,5,10)/32, m=5  : q= 32, eps=0.03125, rate=0.19336, witness=(4, 16, 11) PASS
  p=3 (1,2,4)/9, m=2    : q=  9, eps=0.11111, rate=0.04801, witness=(1, 3, 4) PASS
  p=3 (1,2,4)/9, m=4    : q= 81, eps=0.11111, rate=0.04801, witness=(9, 27, 44) PASS
  p=5 (2,3,6)/25, m=2   : q= 25, eps=0.04000, rate=0.33197, witness=(5, 5, 14) PASS
  p=5 (2,3,6)/25, m=3   : q=125, eps=0.04000, rate=0.33197, witness=(25, 25, 74) PASS
  p=7 general, m=2      : q= 49, eps=0.02041, rate=0.01359, witness=(7, 18, 23) PASS
  p=11 general, m=2     : q=121, eps=0.02479, rate=0.00388, witness=(11, 50, 59) PASS
  p=13 general, m=2     : q=169, eps=0.02367, rate=0.00241, witness=(13, 72, 83) PASS
  p=17 general, m=2     : q=289, eps=0.02076, rate=0.00111, witness=(17, 128, 143) PASS
  p=19 general, m=2     : q=361, eps=0.01939, rate=0.00080, witness=(19, 162, 179) PASS
  p=23 general, m=2     : q=529, eps=0.01701, rate=0.00046, witness=(23, 242, 263) PASS
  p=7 general, m=3      : q=343, eps=0.02041, rate=0.01359, witness=(49, 126, 167) PASS
  Direct GF(16) check: wt=256, ALL 1340 Z-stabilizers = 0, <L_X, x_add> = 1 != 0 PASS
  Direct GF(9)  check: wt=81, ALL 245 Z-stabilizers = 0, <L_X, x_add> = (1, 0) != 0 PASS
  u=4 GF(32) (2,3,6,12)/32: eps=1/32, rate=0.11108, witness=(4, 3, 8, 16) PASS

=== [2] Theorem 2: Extensions of 2611.08172 Prop. 4.18 & BGV u=3 supercode barrier ===
  char-2 u=3, q= 32: M_q^*=  7, k_fail=  8, u*k/q=0.7500 PASS
  char-2 u=4, q= 32: M_q^*=  3, k_fail=  4, u*k/q=0.5000 PASS
  char-2 u=4, q= 64: M_q^*=  7, k_fail=  8, u*k/q=0.5000 PASS
  char-2 u=5, q= 64: M_q^*=  3, k_fail=  4, u*k/q=0.3125 PASS
  char-2 u=6, q=128: M_q^*=  3, k_fail=  4, u*k/q=0.1875 PASS
  p= 5 (≡2 mod 3), q= 25: M_q^*=  7, 3k/q=0.9600 (asymp lim 0.9000 < 1) PASS
  p= 5 (≡2 mod 3), q=125: M_q^*= 37, 3k/q=0.9120 (asymp lim 0.9000 < 1) PASS
  p=11 (≡2 mod 3), q=121: M_q^*= 38, 3k/q=0.9669 (asymp lim 0.9545 < 1) PASS
  p= 7 (≡1 mod 3), q= 49: M_q^*= 16 = (q-1)/3 PASS
  p=13 (≡1 mod 3), q=169: M_q^*= 56 = (q-1)/3 PASS
  BGV u=3 supercode barrier q0=  64: rate-sum=1.250, wt(g1g2 xadd)=4096 < d_Z>=4913 PASS
  BGV u=3 supercode barrier q0=1024: rate-sum=0.920, wt(g1g2 xadd)=1048576 < d_Z>=1084860 PASS

=== [3] Theorem 3: End-to-end BGV Def. 4.1 u=2 decoder over F_{13^2} (A_i cap E_i = empty) ===
  Z-dir k=(8,4) l=(10,7) (sum=9, s=1): 10/10 trials EXACT coset recovery in Q_Z'/Q_X^perp PASS
  X-dir-swap k=(8,3) l'=(10,8) (sum=10, s=1): 10/10 trials EXACT coset recovery in Q_Z'/Q_X^perp PASS

=== [4] Theorem 4: Unconditional u=3 d_0 = Omega_eps(n^2) alpha-decoder (real 2D-GG25) ===
  F_11 k=(2,2,2) s=2 [6 scattered pts         ]: |b|= 6, |c_out-c|= 6, |c_out-a|= 0, in_code=True PASS
  F_11 k=(2,2,2) s=2 [8 scattered pts         ]: |b|= 8, |c_out-c|= 8, |c_out-a|= 0, in_code=True PASS
  F_11 k=(2,2,2) s=2 [1 x-line (8 pts)        ]: |b|= 8, |c_out-c|=10, |c_out-a|=10, in_code=True PASS
  F_11 k=(2,2,2) s=2 [1 y-line (8 pts)        ]: |b|= 8, |c_out-c|=10, |c_out-a|=10, in_code=True PASS
  F_11 k=(2,2,2) s=2 [1 z-line (8 pts)        ]: |b|= 8, |c_out-c|=11, |c_out-a|=10, in_code=True PASS
  F_11 k=(2,2,2) s=2 [2x4 patch in x=0        ]: |b|= 8, |c_out-c|= 8, |c_out-a|= 0, in_code=True PASS
  GF(16) k=(4,4,4) s=1 [3 scattered pts         ]: |b|= 3, |c_out-c|= 3, |c_out-a|= 0, in_code=True PASS
  GF(16) k=(4,4,4) s=1 [1x3 patch in x=0        ]: |b|= 3, |c_out-c|= 3, |c_out-a|= 0, in_code=True PASS

=== [5] Theorem 5: Vector-Valued Base-Locus Lemma sum_x codim_W(V(x)) <= (n/d)^u codim(V) ===
  W=F_11[X1]^[0,3), u=2, n=11, d=3 (25 mixed/irred trials): max ratio=2.263 <= (n/d)^2=13.444 PASS

ALL PC-015100 VERIFICATIONS PASSED in 122.01s.
```

Full output saved in `submission/PC-015100/verify_output.txt`.

---

## 8. What Remains Open & Weakest Steps

1. **Main open target of PC-015100.** A $\mathrm{poly}(N, \log q)$-time decoder (both noiseless and single-shot noisy-syndrome, replacing the `CF_*` oracle in [BGV26] Lemma 5.2) for [BGV26]'s $u = \log n$ tower-field quantum RS subsystem product codes up to $N^{1-o(1)}$ errors (and even at $u = 3$ for [BGV26]'s symmetric $k = n/2, \ell = 3n/4$ parameters, where Theorem 2(3) blocks naive relaxation to $Q_{1X}^\perp \boxplus Q_{2X}^\perp \boxplus Q_{3Z}$ in char 2).
2. **Prime-field $u = 3$ plain RS subsystem products.** For $q = p$ prime ($m = 1$), $x_{\mathrm{add}}$ does not lie in $Q_Z + Q_X^\perp$; whether $Q_1 \otimes Q_2 \otimes Q_3$ over $\mathbb{F}_p$ in the [GG25] rate-sum regime has linear distance and admits a $\mathrm{poly}(p)$-time constant-$\delta$ decoder remains open.
3. **3-fold `DecInit` at weight $\Omega_{\rho,\epsilon}(n^3)$.** Theorem 5.2 reduces full $\Omega_{\rho,\epsilon}(N)$ decoding (assuming 3-fold $\rho$-product expansion) to `DecInit`, and Lemma 5.1 removes the algebraic-closure base-locus obstruction; handling heavy planes $B_i(F)$ in `DecInit` at low dyadic threshold rounds remains open.
4. **Weakest steps / caveats.**
   - Theorem 1's parameter $\epsilon_p = (p-5)/(2p^2)$ vanishes as $p \to \infty$ (while staying a strictly positive constant for every fixed characteristic $p$ as $m \to \infty$).
   - Theorem 3 covers [BGV26] Def. 4.1 at $u = 2$ with asymmetric $k_1 - k_2 \ge 2\epsilon n$ (not symmetric $k_1 = k_2$, where $(\ell_1-k_1)+\ell_2$ and its Lemma 4.3 dual cannot both be $\le (1-\epsilon)n$ simultaneously).
   - Theorem 4 achieves radius $d_0 = \Omega_\epsilon(n^2) = \Omega_\epsilon(N^{2/3})$ (sublinear in $N = n^3$, though matching the exact scale of $x_{\mathrm{add}}$), and relies on the internal Algorithm 3 invariant of [GG25] Thm. 5.2.
   - Theorem 5.2 is conditional on 3-fold $\rho$-product expansion and a `DecInit` subroutine at weight $\Omega_{\rho,\epsilon}(n^3)$; the quantum Step 2A invokes the Algorithm 3/4 support bound from [GG25] Prop. 6.1.

---

## 9. References (Opened Only)

- [BGV26] N. P. Breuckmann, L. Golowich, and U. Vazirani, *"Fault-Tolerant Quantum Computation with Adversarial Errors"*, FOCS 2026 (`arXiv:2608.16857v2`, 30 Sep 2026).
- [GG25] L. Golowich and V. Guruswami, *"Near-Asymptotically-Good Quantum Codes with Transversal CCZ Gates and Sublinear-Weight Parity-Checks"*, FOCS 2025 (`arXiv:2510.06798v1`, 8 Oct 2025).
- [DH26] C. Ding and M.-H. Hsieh, *"Uniform Three-Fold Product Expansion of Algebraic-Geometry Codes over a Fixed Field"*, `arXiv:2611.08172v1` (5 Nov 2026).

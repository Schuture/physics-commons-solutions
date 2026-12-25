# PC-003846: Fixed Scalar Moment Tests for Higher-Order Relative-Error State Designs

**Recommended verdict:** `partial`

**Observable:** $r(k) = 1$, $A_1(n, q, k) = |0^n\rangle\langle 0^n|^{\otimes k}$ (the $k$-th collision probability / inverse participation ratio $Z_k(\nu) = \mathrm{Tr}[A_1 M_k(\nu)] = \mathbb{E}_{U \sim \nu}[|\langle 0^n | U | 0^n\rangle|^{2k}]$, with strictly positive Haar denominator $Z_k(H) = D_{\mathrm{sym}}(q^n, k)^{-1} = \binom{q^n + k - 1}{k}^{-1} > 0$).

---

## 1. Exact Claim and Scope

PC-003846 asks, for fixed local dimension $q \ge 2$ and order $k \ge 3$, whether $r(k)$ fixed positive $k$-copy observables $A_j(n,q,k)$ (independent of the ensemble $\nu$, with $r(k)$ independent of $n$ and $\mathrm{Tr}[A_j M_k(H)] > 0$) certify $(1 - f(\varepsilon)) M_k(H) \preceq M_k(\nu) \preceq (1 + f(\varepsilon)) M_k(H)$ with $f(\varepsilon) \to 0$ uniformly in $n$ for *every* circuit ensemble $\nu$ built from a fixed sequence of independent Haar two-site gates with output single-site invariance.

We **do not** resolve the unrestricted problem for arbitrary fixed sequences of Haar two-site gates. Instead, we prove the positive conclusion with **$r(k) = 1$ and $A_1 = |0^n\rangle\langle 0^n|^{\otimes k}$** across the complete family of **block-twirled Haar circuits** (all $q \ge 2$, all $k \ge 3$, and $k = 2$ as a special case), plus a finite-depth genuine two-site Haar corollary with an explicit additive floor $\varepsilon_{\mathrm{floor}}$ (vanishing as block depth increases), an exact unconditional theorem for $n=3, q=2, k=3$, and exact algebraic/numerical barriers explaining why the local non-negativity method of [2510.23719v4] breaks down for $k \ge 3$.

Specifically, let $n = \sum_{b=1}^B m_b$ qudits be partitioned into $B \ge 2$ blocks of dimensions $d_b = q^{m_b}$, with $D = \prod_{b=1}^B d_b = q^n$ and $d_{\min} = \min_b d_b$. Let $H_b(X) = \mathbb{E}_{V \sim \mathrm{Haar}(U(d_b))}[V^{\otimes k} X (V^\dagger)^{\otimes k}]$ denote the $k$-copy Haar twirl on block $b$, and for any distinct blocks $u \ne v$ and any qudits $i \in B_u, j \in B_v$, define the inter-block Haar two-qudit step operator
$$K_{uv} := (H_u \otimes H_v)\, G_{ij}\, (H_u \otimes H_v),$$
where $G_{ij}(X) = \mathbb{E}_{U \sim \mathrm{Haar}(U(q^2))}[U_{ij}^{\otimes k} X (U_{ij}^\dagger)^{\otimes k}]$. Notice $K_{uv}$ is independent of the choice of $(i, j) \in B_u \times B_v$, and any ensemble ending with $\bigotimes_b H_b$ is automatically invariant under output single-site unitaries.

1. **Theorem 1 ($B = 2$ block-twirled Haar circuits, all $q \ge 2, k \ge 2$, uniform in $n$, aspect ratio, depth $t$, and $\varepsilon \to 0$).**
   Starting from $x_0 = M_k((H_1 \otimes H_2)|0^n\rangle)$ and applying any $t \ge 0$ inter-block Haar two-qudit gates $G_{i_s j_s}$ ($i_s \in B_1, j_s \in B_2$) interleaved with $H_1 \otimes H_2$ gives $M_k(\nu_t) = K_{12}^t(x_0)$. There exist explicit constants $d_0(q,k)$ and $\varepsilon_0(q,k) > 0$ (independent of $n, m_1, m_2, t$) such that whenever $d_{\min} = \min(d_1, d_2) \ge d_0(q,k)$, for **all** $t \ge 0$ and **all** $\varepsilon \ge 0$:
   $$\frac{Z_k(\nu_t)}{Z_k(H)} \le 1 + \varepsilon \implies (1 - f_{q,k}(\varepsilon)) M_k(H) \preceq M_k(\nu_t) \preceq (1 + f_{q,k}(\varepsilon)) M_k(H),$$
   with $f_{q,k}(\varepsilon) = 3\varepsilon$ for $0 \le \varepsilon < \varepsilon_0(q,k)$ and $f_{q,k}(\varepsilon) = \max(3\varepsilon, 2k!+1)$ (lower factor capped at $1$) for $\varepsilon \ge \varepsilon_0(q,k)$. (In fact $Z_k(\nu_t) \ge Z_k(H)$ holds automatically for all $t \ge 0$, so the one-sided test already covers the two-sided hypothesis $|Z_k(\nu_t)/Z_k(H) - 1| \le \varepsilon$.) For $k = 2$, $f_{q,2}(\varepsilon) = \frac{5}{3}\varepsilon$ holds for all $\varepsilon \ge 0$.

2. **Corollary 1b (Exact $B = 2, q = 2, k = 3$ for *all* $d_1, d_2 \ge 4$, i.e., all $m_1, m_2 \ge 2$, $n \ge 4$).**
   For $q = 2, k = 3$, the exact $3\times 3$ conjugacy-class transition matrix $K_3(d_1, d_2)$ is upper-triangular and entrywise non-negative for **all** $d_1, d_2 \ge 4$, yielding the sharp, threshold-free bound (for all $t \ge 0$ and all $\varepsilon \ge 0$):
   $$\frac{Z_3(\nu_t)}{Z_3(H)} \le 1 + \varepsilon \implies \left(1 - \frac{(d_1+1)(d_2+1)}{(d_1-1)(d_2-1)}\varepsilon\right) M_3(H) \preceq M_3(\nu_t) \preceq (1 + \varepsilon) M_3(H),$$
   and in particular $(1 - \frac{25}{9}\varepsilon) M_3(H) \preceq M_3(\nu_t) \preceq (1 + \varepsilon) M_3(H)$ uniformly in $d_1, d_2 \ge 4$, $t \ge 0$, and $\varepsilon \ge 0$.

3. **Theorem 2 (Multi-block $B \ge 2$ Haar-twirled circuits, all $q \ge 2, k \ge 2$).**
   - **(2a) Unique min-cut symmetric sweeps (uniform in $n$, aspect ratios, $r$, and $\varepsilon \to 0$):** Let $E = (e_1, \dots, e_L)$ define a connected multigraph on $[B]$ with a *unique* min-cut $\{A, A^c\}$ of size $c_{\min} \ge 1$, and let $S_E^{\mathrm{sym}} = K_{e_1}\cdots K_{e_L} K_{e_L}\cdots K_{e_1}$. For $d_{\min} \ge D_1(q, k, B, L, c_{\min})$ (independent of $n, r, \varepsilon$), all $r \ge 0$, and all $\varepsilon \ge 0$, $Z_k(\nu_r) \le (1+\varepsilon) Z_k(H)$ implies $(1 - f(\varepsilon)) M_k(H) \preceq M_k(\nu_r) \preceq (1 + f(\varepsilon)) M_k(H)$ with $f(\varepsilon) = 3\varepsilon$ for $\varepsilon < \varepsilon_1(q, k, B, L, c_{\min})$.
   - **(2b) Arbitrary connected sweeps (no unique-min-cut or symmetry requirement):** For any connected sequence $E = (e_1, \dots, e_L)$, any $\varepsilon \in (0, 1)$, and $d_{\min} \ge D_2(q, k, B, L, \varepsilon)$, for all $r \ge 0$, $|Z_k(\nu_r)/Z_k(H) - 1| \le \varepsilon$ implies $(1 - \frac{3}{2}\varepsilon) M_k(H) \preceq M_k(\nu_r) \preceq (1 + \frac{3}{2}\varepsilon) M_k(H)$. Moreover, in the exact limit $d_{\min} \to \infty$ (at fixed $q, k, B, t$), *every* finite edge sequence $E_t = (e_1, \dots, e_t)$ produces a strictly non-negative diagonal state in $S_k^B$, yielding constant $1$ (i.e., $f(\varepsilon) = \varepsilon$).

4. **Corollary 2c (Genuine finite-depth two-site Haar circuits with fixed additive floor $\varepsilon_{\mathrm{floor}}$).**
   Replacing each exact block twirl $H_b$ in Theorem 1 (or 2a) by a fixed two-site Haar circuit $\mathcal{B}_b$ forming a relative $\eta_0$-approximate unitary $k$-design on block $b$ (for $q = 2$ and sufficiently large $m_b$ with $2 \le k \le 4^{(1-\delta)m_b}$, `2612.28380v2` Theorem 2 provides 1D brickwall circuits of depth $O(k + \log(m_b/\eta_0))$), and appending a layer of single-site Haar gates at the output, yields a genuine fixed sequence of independent Haar two-site gates with output single-site invariance such that for any fixed $\varepsilon_{\mathrm{floor}} \in (0, \min(\varepsilon_0(q,k), 1/2))$ and corresponding fixed block error $\eta_0 = \varepsilon_{\mathrm{floor}} / (8 B (t_* + 1))$, for all $t \ge 0$ and all $\varepsilon \ge 0$ with $2\varepsilon + \varepsilon_{\mathrm{floor}} < \min(\varepsilon_0(q,k), 1/2)$:
   $$\left|\frac{Z_k(\tilde{\nu}_t)}{Z_k(H)} - 1\right| \le \varepsilon \implies (1 - 7\varepsilon - 3\varepsilon_{\mathrm{floor}}) M_k(H) \preceq M_k(\tilde{\nu}_t) \preceq (1 + 7\varepsilon + 3\varepsilon_{\mathrm{floor}}) M_k(H).$$
   **Important quantifier caveat:** Because $\tilde{\nu}_t$ must be fixed before $\varepsilon$ is tested, $\eta_0$ cannot depend on $\varepsilon$; thus this corollary has a *fixed* additive floor $3\varepsilon_{\mathrm{floor}}$ (arbitrarily small for larger fixed block depth $O(\log(1/\varepsilon_{\mathrm{floor}}))$, rather than vanishing as $\varepsilon \to 0$ at a fixed finite block depth).

5. **Proposition 3 (Unconditional $n = 3, q = 2, k = 3$ theorem and $k \ge 3$ barrier analysis).**
   - **(3a)** For $n = 3, q = 2, k = 3$, *every* fixed sequence of $t \ge 0$ independent Haar two-qubit gates with output single-site invariance satisfies $(1 - 2\varepsilon) M_3(H) \preceq M_3(\nu) \preceq (1 + \varepsilon) M_3(H)$ whenever $|Z_3(\nu)/Z_3(H) - 1| \le \varepsilon$ (with equality $1 - \lambda_{\min}(D_{\mathrm{sym}} M_3(\nu)) = 2(Z_3(\nu)/Z_3(H) - 1)$ for every $t \ge 1$).
   - **(3b)** For $k = 3$ and every $q \ge 2$, the local two-site Weingarten tensor has a strictly negative coefficient $T_2[e, (123), (132)] = -\frac{2(q^2-1)}{(q^2-2)(q^2+1)(q^2+2)} < 0$, and the canonical local-Weingarten $\ell_1$-to-$Z_3$ ratio on depth-2 1D brickwork OBC circuits exceeds $1$ for both $q = 2$ ($n = 4,6,8,10,12$: `1.083333` to `1.103713`) and $q = 3$ (where $S_3^n$ is linearly independent; $n = 4,6,8$: `1.022857, 1.025607, 1.024172`). Thus the literal non-negativity proof of [2510.23719v4] does not extend to $k \ge 3$.

---

## 2. Prior Literature and What Remains Open

### Closest prior results (all opened and read)
1. **Heinrich, Haferkamp, Roth, Helsen**, *"Anticoncentration is (almost) all you need"*, `arXiv:2510.23719v4` (28 Sep 2026; saved at `.tmp/papers/PC-003846/2510.23719.txt`). Theorem 1 proves PC-003846 for $k = 2$, $r(2) = 1$, $A_1 = |0^n\rangle\langle 0^n|^{\otimes 2}$ with $\varepsilon' = 2 \frac{q^n+1}{q^n-q}\frac{\varepsilon}{1-q^{-1}} \approx 4\varepsilon$, using non-negativity of the local permutation expansion $m_x \ge 0$ in $\{1, F\}^{\otimes n}$ and $\alpha_{|x|} = \frac{q^{|x|}+q^{n-|x|}}{q^n+1} \le \alpha_1 < 1$. On p. 4 they explicitly note that their technique fails for $k \ge 3$ because non-negativity in the local permutation basis holds for $k = 2$ only.
2. **Zhi Li**, *"Unstructured Random Circuits Form Unitary Designs Quickly"*, `arXiv:2612.28380v2` (24 Dec 2026; saved at `.tmp/PC-003846/2612.28380.txt`). Theorem 1 proves all-to-all $q=2$ relative $\varepsilon$-approximate unitary $k$-designs in $t_{\mathrm{rel}}^k(n,\varepsilon) = \Theta(n(k + \log(n/\varepsilon)))$ gates ($1 \le k \le 4^n$), and Theorem 2 proves 1D brickwall $q=2$ relative $\varepsilon$-approximate unitary $k$-designs in depth $d_{\mathrm{rel}}^k(n,\varepsilon) = \Theta_\delta(k + \log(n/\varepsilon))$ ($2 \le k \le 4^{(1-\delta)n}$). Does not address fixed $r(k)$ scalar moment tests for arbitrary fixed sequences of Haar two-site gates.
3. **Thabet, Teng, Puig, Holmes, Angrisani**, *"Brickwork circuits are approximate unitary 2-designs in logarithmic depth"*, `arXiv:2612.34759v1` (21 Dec 2026; saved at `.tmp/PC-003846/2612.34759.txt`). Treats $k = 2$ only.

### What remains open (`still_open`)
- Whether $r(k) = 1$ (with $A_1 = |0^n\rangle\langle 0^n|^{\otimes k}$) or some finite $r(k)$ independent of $n$ suffices for *unrestricted* fixed sequences of independent Haar two-site gates with output single-site invariance (for instance, 1D brickwork with no block twirls, or arbitrary DAGs of Haar two-site gates with constant block sizes $m_b = O(1)$), with $f(\varepsilon) \to 0$ uniformly in $n$.
- Closing the gap between $d_0(q,k)$ in Theorem 1 and all $d_1, d_2 \ge q$ for general $(q, k)$ beyond $q=2, k=3$ ($d_1, d_2 \ge 4$).
- Removing the fixed additive floor $3\varepsilon_{\mathrm{floor}}$ in Corollary 2c (when exact block twirls $H_b$ are replaced by finite-depth two-site Haar circuits fixed before $\varepsilon$ is chosen).
- Extending the empirical conjecture $\lambda_{\max}(D_{\mathrm{sym}} M_k(\nu)) = Z_k(\nu)/Z_k(H)$ (observed to machine precision on all tested circuits in our exploration, *not* proved here) to a theorem or finding a counterexample.

---

## 3. Complete Proofs

### Notation and Conventions
For $\sigma \in S_k$, let $P_\sigma$ act on $(\mathbb{C}^d)^{\otimes k}$ by $P_\sigma |i_1, \dots, i_k\rangle = |i_{\sigma^{-1}(1)}, \dots, i_{\sigma^{-1}(k)}\rangle$, which is a left unitary representation ($P_\sigma P_\tau = P_{\sigma\tau}$). Write $\#(\sigma)$ for the number of cycles of $\sigma$ (including fixed points), $|\sigma| := k - \#(\sigma)$ for its Cayley transposition length, $\mathrm{cyc}(\sigma)$ for its multiset of cycle lengths, and $\mathcal{T} \subset S_k$ for the conjugacy class of transpositions ($|\mathcal{T}| = \binom{k}{2}$). Note $\mathrm{Tr}[P_\sigma] = d^{\#(\sigma)}$, and the symmetric-subspace projector on $(\mathbb{C}^d)^{\otimes k}$ is $\Pi_{\mathrm{sym}}(d) = \frac{1}{k!} \sum_{\sigma \in S_k} P_\sigma$ with rank
$$D_{\mathrm{sym}}(d, k) = \binom{d+k-1}{k} = \frac{1}{k!} \prod_{j=0}^{k-1}(d+j) = \frac{d^k}{k!} F_k(d), \qquad F_k(x) := \prod_{j=1}^{k-1}\!\left(1 + \frac{j}{x}\right).$$
Comparing $\mathrm{Tr}[\Pi_{\mathrm{sym}}(d)] = D_{\mathrm{sym}}(d, k)$ gives the exact identity
$$\sum_{\pi \in S_k} d^{-|\pi|} = d^{-k} \sum_{\pi \in S_k} d^{\#(\pi)} = F_k(d). \tag{1}$$
We use the Hilbert–Schmidt inner product $\langle X, Y \rangle_{HS} := \mathrm{Tr}[X^\dagger Y]$, the operator norm $\|\cdot\|_\infty$ on matrices, and $\|\cdot\|_{\mathrm{op}}$ for the induced $\ell_2 \to \ell_2$ operator norm. Note $M_k(H) = \Pi_{\mathrm{sym}}(D) / D_{\mathrm{sym}}(D)$ and $Z_k(H) = \langle 0^n|^{\otimes k} M_k(H) |0^n\rangle^{\otimes k} = 1/D_{\mathrm{sym}}(D)$. Also, for any circuit of unitaries $W \in U(D)$, $W^{\otimes k}$ commutes with $\Pi_{\mathrm{sym}}(D)$, so $M_k(\nu) = \Pi_{\mathrm{sym}}(D) M_k(\nu) \Pi_{\mathrm{sym}}(D)$ is always supported on $\mathrm{Sym}^k(\mathbb{C}^D)$. Hence for any Hermitian $M_k(\nu)$,
$$\|D_{\mathrm{sym}}(D) M_k(\nu) - \Pi_{\mathrm{sym}}(D)\|_\infty \le \delta \iff (1 - \delta) M_k(H) \preceq M_k(\nu) \preceq (1 + \delta) M_k(H). \tag{2}$$

---

### Lemma 1 (Choi-State Identity and Uniform-in-$k$ Transposition Gap)
For any integers $q \ge 2$, $k \ge 2$, and any $\tau \in S_k$, define
$$\lambda_k(\tau) := \frac{1}{q^{2k}} \big\| G_2^{(q,k)}(I_q^{\otimes k} \otimes P_\tau) \big\|_{HS}^2,$$
where $G_2^{(q,k)}(X) = \mathbb{E}_{U \sim \mathrm{Haar}(U(q^2))}[U^{\otimes k} X (U^\dagger)^{\otimes k}]$. Then:
1. $\lambda_k(\tau) = \mathbb{E}_{U \sim \mathrm{Haar}(U(q^2))}\!\left[\prod_{L \in \mathrm{cyc}(\tau)} \mathrm{Tr}(\rho_U^L)\right]$, where $\rho_U$ is the normalized Choi density matrix on $\mathbb{C}^{q^2}$ of the unital CPTP channel $\Phi_U(X) := \frac{1}{q} \mathrm{Tr}_A[U(I_A \otimes X)U^\dagger]$ on $\mathbb{C}^q$ (with $\mathbb{C}^{q^2} = \mathcal{H}_A \otimes \mathcal{H}_B$).
2. $\lambda_k(e) = 1$, and $\lambda_k(\tau) = \frac{2}{q^2+1}$ for every transposition $\tau \in \mathcal{T}$.
3. For every $k \ge 3$ and every $\tau \in S_k$ with $|\tau| \ge 2$:
   $$0 < q^{-2|\tau|} \le \lambda_k(\tau) \le \lambda_3((123)) = \frac{5q^6 - 7q^4 - 6q^2 + 2}{q^4(q^2-2)(q^2+1)(q^2+2)} < \frac{1}{q^2+1} < \frac{2}{q^2+1}.$$

**Proof.**
Since $G_2^{(q,k)}$ is an orthogonal projection in $\langle \cdot, \cdot \rangle_{HS}$ (Haar average over unitary conjugations),
$$\lambda_k(\tau) = \frac{1}{q^{2k}} \big\langle I_A^{\otimes k} \otimes P_\tau,\; G_2^{(q,k)}(I_A^{\otimes k} \otimes P_\tau) \big\rangle_{HS} = \frac{1}{q^{2k}} \mathbb{E}_{U} \mathrm{Tr}_{A^{\otimes k} B^{\otimes k}}\!\left[(I_A^{\otimes k} \otimes P_\tau^\dagger) U^{\otimes k} (I_A^{\otimes k} \otimes P_\tau) (U^\dagger)^{\otimes k}\right].$$
Performing the partial trace over $A^{\otimes k}$ factors across copies:
$$\mathrm{Tr}_{A^{\otimes k}}\!\left[U^{\otimes k}(I_A^{\otimes k} \otimes P_\tau)(U^\dagger)^{\otimes k}\right] = q^k\, \Phi_U^{\otimes k}(P_\tau),$$
so $\lambda_k(\tau) = q^{-k} \mathbb{E}_U \mathrm{Tr}_{B^{\otimes k}}[P_\tau^\dagger \Phi_U^{\otimes k}(P_\tau)]$. The trace factors over the disjoint cycles of $\tau$. For a single cycle $c = (1, 2, \dots, L)$ (so $P_c = \sum_{\mathbf{i}} |i_L, i_1, \dots, i_{L-1}\rangle\langle i_1, \dots, i_L|$), taking indices modulo $L$:
$$\mathrm{Tr}\!\left[P_c^\dagger \Phi_U^{\otimes L}(P_c)\right] = \sum_{\mathbf{i}, \mathbf{j} \in [q]^L} \prod_{t=1}^L \langle j_{t-1} | \Phi_U(|i_{t-1}\rangle\langle i_t|) | j_t \rangle.$$
Define $\rho_U := \frac{1}{q} \sum_{i, i' = 1}^q |i\rangle\langle i'| \otimes \Phi_U(|i\rangle\langle i'|)$, which has matrix elements $\langle i, j | \rho_U | i', j' \rangle = \frac{1}{q} \langle j | \Phi_U(|i\rangle\langle i'|) | j' \rangle$. Since $\Phi_U$ is CP (Kraus operators $q^{-1/2}\langle a|_A U |b\rangle_A$) and unital ($\Phi_U(I_q) = I_q$), $\rho_U \succeq 0$ and $\mathrm{Tr}[\rho_U] = \frac{1}{q}\mathrm{Tr}[\Phi_U(I_q)] = 1$. Substituting into the cycle trace yields $q^L \mathrm{Tr}[\rho_U^L]$, proving (1).

For (2), $\tau = e$ has $k$ 1-cycles, so $\prod_L \mathrm{Tr}[\rho_U^L] = (\mathrm{Tr}[\rho_U])^k = 1$. A transposition has one 2-cycle and $k-2$ 1-cycles, giving $\mathbb{E}_U \mathrm{Tr}[\rho_U^2]$. Expanding $\langle i,j|\rho_U|i',j'\rangle = q^{-2}\sum_{a,b} U_{(a,j),(b,i)}\overline{U_{(a,j'),(b,i')}}$ gives
$$\mathrm{Tr}[\rho_U^2] = q^{-4}\sum_{\substack{i,j,i',j' \\ a,b,a',b'}} U_{(a,j),(b,i)} U_{(a',j'),(b',i')} \overline{U_{(a,j'),(b,i')}} \overline{U_{(a',j),(b',i)}}.$$
For each pair $(\alpha,\beta) \in S_2^2$ of row and column index pairings in the 2-copy Haar formula on $U(D)$ ($D = q^2$), the row sum is $q^3$ and the column sum is $q^3$ (e.g., $\alpha = e$ forces $j = j'$ leaving $a, a', j$ free; $\alpha = (12)$ forces $a = a'$ leaving $a, j, j'$ free). Using $\mathrm{Wg}_D(e) = \frac{1}{D^2-1}$ and $\mathrm{Wg}_D((12)) = -\frac{1}{D(D^2-1)}$,
$$\mathbb{E}_U \mathrm{Tr}[\rho_U^2] = q^{-4} \cdot 2 q^6 \left(\mathrm{Wg}_D(e) + \mathrm{Wg}_D((12))\right) = \frac{2q^2}{D(D+1)} = \frac{2}{q^2+1}.$$

For (3), let $p_1, \dots, p_{q^2} \ge 0$ be the eigenvalues of $\rho_U$, with $\sum_{r=1}^{q^2} p_r = 1$. By power-mean / Hölder inequality, $\mathrm{Tr}[\rho_U^L] = \sum_r p_r^L \ge q^{-2(L-1)}$, so $\prod_L \mathrm{Tr}[\rho_U^L] \ge q^{-2\sum(L-1)} = q^{-2|\tau|} > 0$ pointwise. For the upper bound, since $0 \le \mathrm{Tr}[\rho_U^L] \le 1$ and $p_r^L \le p_r^3$ for all $L \ge 3$:
- If $\tau$ has a cycle of length $L \ge 3$, then $\prod_{c} \mathrm{Tr}[\rho_U^{|c|}] \le \mathrm{Tr}[\rho_U^L] \le \mathrm{Tr}[\rho_U^3]$.
- Otherwise every nontrivial cycle has length $2$; since $|\tau| = \sum_c (|c|-1) \ge 2$, $\tau$ has at least two disjoint 2-cycles, so $\prod_c \mathrm{Tr}[\rho_U^{|c|}] \le (\mathrm{Tr}[\rho_U^2])^2$. By Cauchy–Schwarz, $(\sum_r p_r^2)^2 = (\sum_r p_r^{1/2} p_r^{3/2})^2 \le (\sum_r p_r)(\sum_r p_r^3) = \mathrm{Tr}[\rho_U^3]$.

Taking expectations gives $\lambda_k(\tau) \le \mathbb{E}_U \mathrm{Tr}[\rho_U^3] = \lambda_3((123))$. For $k = 3$ and $D = q^2 \ge 4 > 3$, the $S_3$ Gram matrix $G_D[\sigma, \rho] = D^{\#(\sigma^{-1}\rho)}$ is invertible, and exact symbolic evaluation (verified in `verify_pc003846.py`) gives
$$\lambda_3((123)) = \frac{v_{(123)}^T G_{q^2}^{-1} v_{(123)}}{q^6} = \frac{5q^6 - 7q^4 - 6q^2 + 2}{q^4(q^2-2)(q^2+1)(q^2+2)}, \qquad (v_\tau)_\sigma = q^{\#(\sigma) + \#(\tau\sigma^{-1})}.$$
Setting $x = q^2 \ge 4$,
$$\frac{1}{x+1} - \lambda_3((123)) = \frac{x^4 - 5x^3 + 3x^2 + 6x - 2}{x^2(x-2)(x+1)(x+2)}.$$
The denominator is strictly positive for $x \ge 4$. At $x = 4$, the numerator is $256 - 320 + 48 + 24 - 2 = 6 > 0$; for $x \ge 5$, it equals $x^3(x-5) + 3x^2 + 6x - 2 \ge 75 + 30 - 2 = 103 > 0$. Thus $\lambda_k(\tau) \le \lambda_3((123)) < \frac{1}{q^2+1} < \frac{2}{q^2+1}$. $\square$

*(Numerical cross-check: `verify_pc003846.py` verifies Lemma 1 across 14 $(k,q)$ tables for $k=2..6, q=2,3,4$, using exact pseudoinverse when $k > q^2$, plus exact rational values $\lambda_4((2,2)) = 751/4480$, $\lambda_4((4)) = 233/2240$ at $q=2$ and $3959/98415$, $997/76545$ at $q=3$, and Haar Monte Carlo confirmation of $\mathbb{E}_U \prod_L \mathrm{Tr}(\rho_U^L)$ at $q=2$ ($N=4000$) and $q=3$ ($N=1500$); all moments agree within $<4$ SE.)*

---

### Lemma 2 (Gram-Orthonormalized Operator Perturbation Bound for $K_{uv}$)
Let $u \ne v$ be two blocks of dimensions $d_u = q^{m_u}$, $d_v = q^{m_v} \ge q$. Define the normalized basis $\widehat{P}_{s,t} := (d_u d_v)^{-k/2} P_s^{(u)} \otimes P_t^{(v)}$ for $(s, t) \in S_k^2$, with Gram matrix $\mathcal{G}_{uv}[(a,b),(s,t)] := \langle \widehat{P}_{a,b}, \widehat{P}_{s,t} \rangle_{HS} = (\mathcal{G}_{d_u} \otimes \mathcal{G}_{d_v})[(a,b),(s,t)]$, where $(\mathcal{G}_d)_{a,s} := d^{-|a^{-1}s|}$. Let
$$\gamma_{uv} := F_k(d_u) F_k(d_v) - 1, \qquad \delta_{uv} := F_k(d_u/q) F_k(d_v/q) - 1.$$
Note $\gamma_{uv} \le \delta_{uv}$. Whenever $\delta_{uv} < 1$, $\mathcal{G}_{uv}$ is strictly positive definite, $\{e_{s,t} := \sum_{a,b} (\mathcal{G}_{uv}^{-1/2})_{(a,b),(s,t)} \widehat{P}_{a,b}\}$ is an orthonormal basis of $\mathrm{im}(H_u \otimes H_v)$, and the matrix $H_{uv}$ of $K_{uv}$ in $\{e_{s,t}\}$ is real symmetric, satisfies $0 \preceq H_{uv} \preceq I$, commutes with simultaneous left and right $S_k$ multiplication $(s, t) \mapsto (gsh, gth)$, and obeys
$$\|\mathcal{G}_{uv} - I\|_{\mathrm{op}} \le \gamma_{uv}, \qquad \|H_{uv} - D_{uv}\|_{\mathrm{op}} \le \frac{\delta_{uv} + \gamma_{uv}}{1 - \gamma_{uv}} \le \frac{2\delta_{uv}}{1 - \delta_{uv}},$$
where $D_{uv} := \mathrm{diag}(\lambda_k(s^{-1}t))$.

**Proof.**
By (1), $\mathcal{G}_d - I$ is real symmetric with zero diagonal and every row sum of absolute values equal to $F_k(d) - 1$. By Schur's test, $\|\mathcal{G}_d - I\|_{\mathrm{op}} \le F_k(d) - 1$, so every eigenvalue of $\mathcal{G}_{uv} = \mathcal{G}_{d_u} \otimes \mathcal{G}_{d_v}$ lies in $[1 - \gamma_{uv}, 1 + \gamma_{uv}]$ (since $F_k(d_u) F_k(d_v) - 1$ also equals the row sum of $\mathcal{G}_{uv} - I$). Because $H_u, H_v, G_{ij}$ are orthogonal projections in $\langle \cdot, \cdot \rangle_{HS}$, $K_{uv} = (H_u \otimes H_v) G_{ij} (H_u \otimes H_v)$ is self-adjoint, PSD, and a contraction in $\langle\cdot,\cdot\rangle_{HS}$; it also preserves real matrices because Haar measure is conjugation-invariant.

For $M_{uv}[(a,b),(s,t)] := \langle \widehat{P}_{a,b}, K_{uv} \widehat{P}_{s,t}\rangle_{HS}$, writing $P_s^{(u)} = P_s^{(u\setminus\{i\})} \otimes P_s^{(i)}$ and $P_t^{(v)} = P_t^{(j)} \otimes P_t^{(v\setminus\{j\})}$ and using that $G_{ij}$ acts only on $(i, j)$ gives
$$M_{uv}[(a,b),(s,t)] = \left(\frac{d_u}{q}\right)^{-|a^{-1}s|} \left(\frac{d_v}{q}\right)^{-|b^{-1}t|} O[(a,b),(s,t)],$$
where $O[(a,b),(s,t)] := q^{-2k} \langle G_2^{(q,k)}(P_a \otimes P_b),\, G_2^{(q,k)}(P_s \otimes P_t)\rangle_{HS}$. On the diagonal, since $P_s \otimes P_t = (P_s \otimes P_s)(I_q^{\otimes k} \otimes P_{s^{-1}t})$ and $P_s \otimes P_s$ is unitary and commutes with $G_2^{(q,k)}$, we obtain $O[(s,t),(s,t)] = \lambda_k(s^{-1}t)$ exactly. Off the diagonal, Cauchy–Schwarz and $\|G_2^{(q,k)}(P_s \otimes P_t)\|_{HS} \le \|P_s \otimes P_t\|_{HS} = q^k$ give $|O[(a,b),(s,t)]| \le 1$. Thus $M_{uv} - D_{uv}$ is real symmetric with zero diagonal and every absolute row sum at most $F_k(d_u/q) F_k(d_v/q) - 1 = \delta_{uv}$, so $\|M_{uv} - D_{uv}\|_{\mathrm{op}} \le \delta_{uv}$.

In the orthonormal basis $\{e_{s,t}\}$, $H_{uv} = \mathcal{G}_{uv}^{-1/2} M_{uv} \mathcal{G}_{uv}^{-1/2}$. Note $S := \mathcal{G}_{uv}^{-1/2} - I$ satisfies $\|S\|_{\mathrm{op}} \le (1-\gamma_{uv})^{-1/2} - 1$ (since $x \mapsto x^{-1/2}$ is strictly convex) and $\|\mathcal{G}_{uv}^{-1/2}\|_{\mathrm{op}} \le (1-\gamma_{uv})^{-1/2}$. Writing $H_{uv} - D_{uv} = \mathcal{G}_{uv}^{-1/2}(M_{uv}-D_{uv})\mathcal{G}_{uv}^{-1/2} + S D_{uv} \mathcal{G}_{uv}^{-1/2} + D_{uv} S$ and using $\|D_{uv}\|_{\mathrm{op}} = 1$ yields
$$\|H_{uv} - D_{uv}\|_{\mathrm{op}} \le \frac{\delta_{uv}}{1-\gamma_{uv}} + \left(\frac{1}{\sqrt{1-\gamma_{uv}}} - 1\right)\left(\frac{1}{\sqrt{1-\gamma_{uv}}} + 1\right) = \frac{\delta_{uv} + \gamma_{uv}}{1-\gamma_{uv}} \le \frac{2\delta_{uv}}{1-\delta_{uv}}.$$
Finally, $(s,t) \mapsto (gsh, gth)$ preserves $|a^{-1}s|$ and $|b^{-1}t|$ (hence commutes with $\mathcal{G}_{uv}$ and $\mathcal{G}_{uv}^{-1/2}$) and acts on $P_s \otimes P_t$ by unitary conjugation/multiplication commuting with $G_2^{(q,k)}$ (hence commutes with $M_{uv}$ and $H_{uv}$). $\square$

---

### Proof of Theorem 1 ($B = 2$, all $q \ge 2, k \ge 2$)
Let $g := \frac{1}{q^2+1} \le \frac{1}{5}$ and $|\mathcal{T}| = \binom{k}{2} \ge 1$. For $k \ge 3$, define
$$t_0(k) := \left\lceil \frac{\log(8 k! / |\mathcal{T}|)}{\log(7/5)} \right\rceil, \qquad \varepsilon_0(q, k) := \frac{1}{2} |\mathcal{T}| (2g)^{t_0(k)-1},$$
$$\eta_{\mathrm{req}}(q, k) := \min\!\left(\frac{g |\mathcal{T}|}{24 k!},\; \frac{\varepsilon_0(q,k)}{k!(2t_0(k)+1)}\right), \qquad \delta_{\mathrm{req}}(q, k) := \frac{\eta_{\mathrm{req}}(q,k)}{3}.$$
(For $k = 2$, where $p(2) = 2$ and Step 4 is unneeded since $R_t \equiv 0$, simply set $\eta_{\mathrm{req}}(q, 2) := \frac{g}{48}$, $\delta_{\mathrm{req}}(q, 2) := \frac{\eta_{\mathrm{req}}(q,2)}{3}$, and $d_0(q, 2) := q\lceil 4/\delta_{\mathrm{req}}(q, 2)\rceil$.)
Choose $d_0(q, k)$ so that $F_k(d_0(q,k)/q)^2 - 1 \le \delta_{\mathrm{req}}(q,k)$ (explicitly, $d_0(q,k) = q\lceil 2k(k-1)/\delta_{\mathrm{req}}(q,k)\rceil$ suffices since $F_k(x)^2 \le \exp(k(k-1)/x) \le e^{\delta_{\mathrm{req}}/2} \le 1 + \delta_{\mathrm{req}}$ for $\delta_{\mathrm{req}} \in (0, 1]$). Suppose $d_{\min} = \min(d_1, d_2) \ge d_0(q,k)$. Then $\gamma := \gamma_{12} \le \delta := \delta_{12} \le \delta_{\mathrm{req}} < \frac{1}{3}$, so $\eta := \frac{2\delta}{1-\delta} \le 3\delta \le \eta_{\mathrm{req}}$.

**Step 1 (Conjugacy-class compression).** Under $(s, t) \mapsto (gsh, gth)$, the orbits on $S_k^2$ are indexed by conjugacy classes $C \in \mathrm{Conj}(S_k)$ ($|\mathrm{Conj}(S_k)| = p(k)$): $\{(s, s\tau) : s \in S_k, \tau \in C\}$. The vectors $\tilde{w}_C := (k! |C|)^{-1/2} \sum_{s\in S_k, \tau\in C} e_{s, s\tau}$ are strictly orthonormal in $\langle\cdot,\cdot\rangle_{HS}$ and span the $(S_k \times S_k)$-invariant subspace $\mathcal{V}_{\mathrm{inv}}$, which contains $x_0 = M_k((H_1\otimes H_2)|0^n\rangle)$ and is preserved by $H_{12}, D_{12}, \mathcal{G}_{12}^{\pm 1/2}$. Let $H_C, D_C, \mathcal{G}_C$ denote their compressions to $\mathcal{V}_{\mathrm{inv}}$ in the basis $\{\tilde{w}_C\}$. By Lemma 2, $0 \preceq H_C \preceq I$ is real symmetric and $\|H_C - D_C\|_{\mathrm{op}} \le \eta$, where $D_C = \mathrm{diag}(\lambda_k(C))$.

Since $K_{12}(\Pi_{\mathrm{sym}}) = \Pi_{\mathrm{sym}}$ and $\Pi_{\mathrm{sym}} \in \mathcal{V}_{\mathrm{inv}}$, $v_0 := \Pi_{\mathrm{sym}}/\sqrt{D_{\mathrm{sym}}(D)}$ is a unit eigenvector of $H_C$ with eigenvalue $\mu_0 = 1$. Ordering the eigenvalues of $H_C$ as $1 = \mu_0 \ge \mu_1 \ge \cdots \ge \mu_{p(k)-1} \ge 0$ with orthonormal real eigenvectors $v_0, \dots, v_{p(k)-1}$ and using Lemma 1 + Weyl's inequality together with $\eta \le \frac{g|\mathcal{T}|}{24 k!} < \frac{g}{4}$:
- $\mu_0 = 1$ is simple,
- $\mu_1 \in [2g - \eta, 2g + \eta] \subseteq [\frac{7}{4}g, \frac{9}{4}g]$ is simple,
- for all $j \ge 2$, $0 \le \mu_j \le g + \eta \le \frac{5}{4}g$, so $\mu_j / \mu_1 \le \frac{5}{7}$.

Expanding $\tilde{w}_{\mathcal{T}} = \sum_{j=0}^{p(k)-1} c_j v_j$ (choosing the sign of $v_1$ so $c_1 \ge 0$) and noting $|\mu_j - 2g| \ge \frac{3}{4}g$ for all $j \ne 1$ (for $j=0$, $1 - 2g \ge \frac{3}{5} > \frac{3}{4}g$), we have
$$\left(\frac{3}{4}g\right)^2 \sum_{j\ne 1} c_j^2 \le \|(H_C - 2g I)\tilde{w}_{\mathcal{T}}\|_2^2 = \|(H_C - D_C)\tilde{w}_{\mathcal{T}}\|_2^2 \le \eta^2,$$
whence $\|v_1 - \tilde{w}_{\mathcal{T}}\|_2^2 = 2(1-c_1) \le 2(1-c_1^2) \le \frac{32}{9}(\eta/g)^2$, i.e., $\|v_1 - \tilde{w}_{\mathcal{T}}\|_2 \le \frac{2\eta}{g}$.

**Step 2 (Basis conversion).** Define $u_C := \frac{1}{k!}\sum_{s\in S_k, \tau\in C} P_s^{(1)} \otimes P_{s\tau}^{(2)}$ and $w_C := (k!|C|)^{-1/2}\sum_{s\in S_k, \tau\in C} \widehat{P}_{s, s\tau} = \frac{\sqrt{k!}}{D^{k/2}\sqrt{|C|}} u_C$. Note $u_{\{e\}} = \Pi_{\mathrm{sym}}(D)$, $\langle 0^n|^{\otimes k} u_C |0^n\rangle^{\otimes k} = |C|$, and $\|u_C\|_\infty \le |C|$. Any vector $Y = \frac{D^{k/2}}{\sqrt{k!}}\sum_C \tilde{y}_C \tilde{w}_C$ equals $\sum_C \frac{\hat{y}_C}{\sqrt{|C|}} u_C$ with $\hat{y} = \mathcal{G}_C^{-1/2} \tilde{y}$, so setting $Z_k^{\mathrm{rel}}(Y) := \langle 0^n|^{\otimes k} Y |0^n\rangle^{\otimes k}$ and $\mathbf{s} := (\sqrt{|C|})_C$ ($\|\mathbf{s}\|_2 = \sqrt{k!}$), Cauchy–Schwarz gives
$$Z_k^{\mathrm{rel}}(Y) = \langle \mathbf{s}, \hat{y}\rangle, \qquad \|Y\|_\infty \le \sum_C \sqrt{|C|}|\hat{y}_C| \le \sqrt{k!}\|\hat{y}\|_2.$$
For the initial state, $D_{\mathrm{sym}}(D) x_0 = \kappa \sum_C u_C$ where $\kappa := \frac{D_{\mathrm{sym}}(D)}{k! D_{\mathrm{sym}}(d_1) D_{\mathrm{sym}}(d_2)} = \frac{F_k(D)}{F_k(d_1)F_k(d_2)} \in [\frac{1}{1+\gamma}, 1]$. Thus its $\tilde{w}_C$-vector is $\tilde{x}_0 = \kappa \mathcal{G}_C^{1/2}\mathbf{s}$, and
$$D_{\mathrm{sym}}(D) M_k(\nu_t) = \Pi_{\mathrm{sym}}(D) + \sum_{j=1}^{p(k)-1} \mu_j^t Y_j, \qquad Y_j := \frac{D^{k/2}}{\sqrt{k!}} a_j v_j, \quad a_j := \langle v_j, \tilde{x}_0\rangle.$$
(Here $Y_0 = \Pi_{\mathrm{sym}}(D)$ exactly because $a_0 = \langle v_0, D_{\mathrm{sym}}(D) x_0\rangle_{HS} = \sqrt{D_{\mathrm{sym}}(D)}\mathrm{Tr}[x_0] = \sqrt{D_{\mathrm{sym}}(D)}$.)

**Step 3 (Regime $t \ge t_0(k)$).** Using $\|\mathcal{G}_C^{1/2} - I\|_{\mathrm{op}} \le \sqrt{1+\gamma} - 1 \le \frac{\gamma}{2} \le \frac{\eta}{4}$, $\|\mathcal{G}_C^{-1/2} - I\|_{\mathrm{op}} \le \frac{\gamma}{1-\gamma} \le \frac{\eta}{2}$, $\gamma \le \frac{\eta}{2} < \frac{1}{240}$, and $\|v_1 - \tilde{w}_{\mathcal{T}}\|_2 \le \frac{2\eta}{g}$ (note $\langle v_1, \mathcal{G}_C^{1/2}\mathbf{s}\rangle = \langle \tilde{w}_{\mathcal{T}}, \mathbf{s}\rangle + \langle v_1 - \tilde{w}_{\mathcal{T}}, \mathcal{G}_C^{1/2}\mathbf{s}\rangle + \langle \tilde{w}_{\mathcal{T}}, (\mathcal{G}_C^{1/2}-I)\mathbf{s}\rangle$):
$$|a_1 - \kappa\sqrt{|\mathcal{T}|}| \le \kappa\sqrt{k!}\!\left(\frac{2\eta}{g}\sqrt{1+\gamma} + \frac{\eta}{4}\right) \le \frac{3\eta}{g}\kappa\sqrt{k!}.$$
With $\hat{y}_1 := \mathcal{G}_C^{-1/2}(a_1 v_1)$ and $|a_1| \le \|\tilde{x}_0\|_2 \le \kappa\sqrt{1+\gamma}\sqrt{k!} \le \sqrt{2}\kappa\sqrt{k!}$,
$$\|\hat{y}_1 - \kappa\sqrt{|\mathcal{T}|}\mathbf{e}_{\mathcal{T}}\|_2 \le \|\mathcal{G}_C^{-1/2}-I\|_{\mathrm{op}}|a_1| + |a_1 - \kappa\sqrt{|\mathcal{T}|}| + \kappa\sqrt{|\mathcal{T}|}\|v_1 - \mathbf{e}_{\mathcal{T}}\|_2 \le \frac{6\eta}{g}\kappa\sqrt{k!}.$$
(Here $g \le \frac{1}{5}$ gives $\frac{\sqrt{2}}{2}\eta < \frac{\eta}{g}$.) Converting via $\mathbf{s}$ gives
$$|Z_k^{\mathrm{rel}}(Y_1) - \kappa|\mathcal{T}|| \le \frac{6 k! \eta}{g}\kappa \le \frac{1}{4}\kappa|\mathcal{T}|, \qquad \|Y_1\|_\infty \le \kappa|\mathcal{T}| + \frac{6 k! \eta}{g}\kappa \le \frac{5}{4}\kappa|\mathcal{T}|,$$
since $\eta \le \frac{g|\mathcal{T}|}{24 k!}$. Thus $Z_k^{\mathrm{rel}}(Y_1) \ge \frac{3}{4}\kappa|\mathcal{T}|$.

For the remainder $R_t := \sum_{j=2}^{p(k)-1} \mu_j^t Y_j$, orthogonality gives $\|\sum_{j\ge 2} \mu_j^t a_j v_j\|_2 \le \mu_2^t \|\tilde{x}_0\|_2 \le \mu_2^t \kappa\sqrt{1+\gamma}\sqrt{k!}$, so
$$|Z_k^{\mathrm{rel}}(R_t)| \le \|R_t\|_\infty \le \mu_2^t \kappa k! \sqrt{\frac{1+\gamma}{1-\gamma}} \le 2 \kappa k! \left(\frac{5}{7}\right)^t \mu_1^t \le \frac{1}{4}\kappa|\mathcal{T}|\mu_1^t \qquad (\forall t \ge t_0(k)).$$
Therefore, for all $t \ge t_0(k)$:
$$\frac{Z_k(\nu_t)}{Z_k(H)} - 1 = \mu_1^t Z_k^{\mathrm{rel}}(Y_1) + Z_k^{\mathrm{rel}}(R_t) \ge \frac{1}{2}\kappa|\mathcal{T}|\mu_1^t > 0,$$
$$\|D_{\mathrm{sym}}(D) M_k(\nu_t) - \Pi_{\mathrm{sym}}(D)\|_\infty \le \mu_1^t \|Y_1\|_\infty + \|R_t\|_\infty \le \frac{3}{2}\kappa|\mathcal{T}|\mu_1^t \le 3\!\left(\frac{Z_k(\nu_t)}{Z_k(H)} - 1\right).$$
By (2), $Z_k(\nu_t) \le (1+\varepsilon) Z_k(H)$ implies $(1-3\varepsilon) M_k(H) \preceq M_k(\nu_t) \preceq (1+3\varepsilon) M_k(H)$. (For $k = 2$, $R_t \equiv 0$, yielding constant $\frac{5/4}{3/4} = \frac{5}{3}$ for all $t \ge 0$ and all $\varepsilon \ge 0$, using $\eta_{\mathrm{req}}(q,2) = g/48$ and $d_0(q,2) = q\lceil 4/\delta_{\mathrm{req}}(q,2)\rceil$ directly without invoking $t_0(k)$ or Lemma 1(3).)

**Step 4 (Regime $0 \le t < t_0(k)$).** For $0 \le t < t_0(k)$, let $\hat{y}^{(t)} := \mathcal{G}_C^{-1/2} H_C^t \tilde{x}_0$ and $\mathbf{s}_t := D_C^t \mathbf{s}$. Then
$$\hat{y}^{(t)} - \mathbf{s}_t = (\mathcal{G}_C^{-1/2}-I) H_C^t \tilde{x}_0 + (H_C^t - D_C^t)\tilde{x}_0 + D_C^t(\kappa\mathcal{G}_C^{1/2} - I)\mathbf{s}.$$
Using $\|H_C\|_{\mathrm{op}}, \|D_C\|_{\mathrm{op}} \le 1$, $\|H_C^t - D_C^t\|_{\mathrm{op}} \le t\eta$, $1-\kappa \le \gamma \le \frac{\eta}{2}$, and $\sqrt{1+\gamma}-1 \le \frac{\gamma}{2} \le \frac{\eta}{4}$, we obtain $\|\hat{y}^{(t)} - \mathbf{s}_t\|_2 \le \sqrt{k!}\,\eta\big((t+\frac{1}{2})\sqrt{1+\gamma} + \frac{3}{4}\big) \le \sqrt{k!}\,\eta(2t_0(k)+1)$. Multiplying by $\sqrt{k!}$ yields
$$\left|\frac{Z_k(\nu_t)}{Z_k(H)} - \sum_C |C|\lambda_k(C)^t\right| \le k!\,\eta(2t_0(k)+1) \le \varepsilon_0(q,k).$$
Since $\sum_C |C|\lambda_k(C)^t \ge 1 + |\mathcal{T}|(2g)^{t_0(k)-1} = 1 + 2\varepsilon_0(q,k)$, we get $Z_k(\nu_t)/Z_k(H) - 1 \ge \varepsilon_0(q,k) > 0$. Hence any $\varepsilon < \varepsilon_0(q,k)$ excludes all $0 \le t < t_0(k)$. For $\varepsilon \ge \varepsilon_0(q,k)$, $\|D_{\mathrm{sym}}(D) M_k(\nu_t) - \Pi_{\mathrm{sym}}(D)\|_\infty \le \|D_{\mathrm{sym}}(D) M_k(\nu_t)\|_\infty + 1 \le 2k! + 1$ for all $t \ge 0$. $\square$

---

### Proof of Corollary 1b (Exact $B = 2, q = 2, k = 3$ for all $d_1, d_2 \ge 4$)
Let $1_C := \sum_{s\in S_3, \tau\in C} P_s^{(1)} \otimes P_{s\tau}^{(2)}$ for $C \in \{\{e\}, \mathcal{T}, \mathcal{C}\}$ (sizes $1, 3, 2$). Exact symbolic computation of $K_3(d_1, d_2) = G_C^{-1} M_C$ (verified in `verify_pc003846.py`) yields:
$$K_3(d_1, d_2) = \begin{pmatrix} 1 & \dfrac{9(d_1+d_2)(d_1 d_2 - 1)}{5(d_1^2-1)(d_2^2-1)} & \dfrac{3(10 d_1^2 + 63 d_1 d_2 + 10 d_2^2 - 68)}{80(d_1^2-1)(d_2^2-1)} \\[10pt] 0 & \dfrac{2 d_1^2 d_2^2 - 5 d_1^2 - 5 d_2^2 + 8}{5(d_1^2-1)(d_2^2-1)} & \dfrac{3(d_1+d_2)(11 d_1 d_2 - 26)}{80(d_1^2-1)(d_2^2-1)} \\[10pt] 0 & 0 & \dfrac{31 d_1^2 d_2^2 - 160 d_1^2 - 54 d_1 d_2 - 160 d_2^2 + 568}{160(d_1^2-1)(d_2^2-1)} \end{pmatrix}.$$
For all $d_1, d_2 \ge 4$, every denominator is positive and every numerator is non-negative:
- $K_3[0,1] > 0$, $K_3[0,2] > 0$ (since $63 d_1 d_2 \ge 1008 > 68$), $K_3[1,2] > 0$ (since $11 d_1 d_2 \ge 176 > 26$);
- $K_3[1,1]$: numerator is $(2d_1^2 - 5)d_2^2 - 5d_1^2 + 8 \ge 16(2d_1^2 - 5) - 5d_1^2 + 8 = 27d_1^2 - 72 \ge 360 > 0$;
- $K_3[2,2]$: numerator is $p(d_1,d_2) := (31d_1^2 - 160)d_2^2 - 54d_1 d_2 - 160d_1^2 + 568$. For $d_1, d_2 \ge 4$, $\partial_{d_2} p = 2(31d_1^2 - 160)d_2 - 54d_1 \ge 8(31d_1^2 - 160) - 54d_1 > 0$, and by symmetry $p(d_1,d_2) \ge p(4,4) = 2520 > 0$.

Since $M_3(\nu_0) = \frac{1}{36 D_{\mathrm{sym}}(d_1)D_{\mathrm{sym}}(d_2)}(1_{\{e\}} + 1_{\mathcal{T}} + 1_{\mathcal{C}})$ has positive coordinates, $M_3(\nu_t) = \sum_C \tilde{c}_C(t) 1_C$ satisfies $\tilde{c}_C(t) \ge 0$ for all $t \ge 0$. Set $\alpha(C) := \mathrm{Tr}[\Pi_{\mathrm{sym}}(D) (P_e^{(1)}\otimes P_{\tau_C}^{(2)})]/D_{\mathrm{sym}}(D)$. Exact evaluation gives
$$\alpha(\mathcal{T}) = \frac{d_1 + d_2}{d_1 d_2 + 1}, \qquad \alpha(\mathcal{C}) = \frac{d_1^2 + 3d_1 d_2 + d_2^2 + 1}{(d_1 d_2 + 1)(d_1 d_2 + 2)}, \qquad \alpha(\mathcal{T}) - \alpha(\mathcal{C}) = \frac{(d_1-1)(d_2-1)(d_1+d_2-1)}{(d_1 d_2 + 1)(d_1 d_2 + 2)} > 0.$$
Define $S := D_{\mathrm{sym}}(D)(18\tilde{c}_{\mathcal{T}}(t) + 12\tilde{c}_{\mathcal{C}}(t)) \ge 0$ and $\delta := D_{\mathrm{sym}}(D)(18\alpha(\mathcal{T})\tilde{c}_{\mathcal{T}}(t) + 12\alpha(\mathcal{C})\tilde{c}_{\mathcal{C}}(t)) \in [0, \alpha(\mathcal{T}) S]$. From $1 = \mathrm{Tr}[\Pi_{\mathrm{sym}} M_3(\nu_t)] = 6 D_{\mathrm{sym}}\tilde{c}_{\{e\}}(t) + \delta$ and $Z_3(\nu_t)/Z_3(H) = 6 D_{\mathrm{sym}}\tilde{c}_{\{e\}}(t) + S = 1 - \delta + S \ge 1 + (1 - \alpha(\mathcal{T})) S$, plus $\|\Pi_{\mathrm{sym}} 1_C \Pi_{\mathrm{sym}}\|_\infty \le 6|C|$, we get:
- Upper bound: $D_{\mathrm{sym}} M_3(\nu_t) \preceq (1 - \delta + S)\Pi_{\mathrm{sym}} = \frac{Z_3(\nu_t)}{Z_3(H)}\Pi_{\mathrm{sym}} \preceq (1+\varepsilon)\Pi_{\mathrm{sym}}$.
- Lower bound: $S \le \frac{\varepsilon}{1-\alpha(\mathcal{T})}$, so $D_{\mathrm{sym}} M_3(\nu_t) \succeq (1 - \delta - S)\Pi_{\mathrm{sym}} \succeq \big(1 - \frac{1+\alpha(\mathcal{T})}{1-\alpha(\mathcal{T})}\varepsilon\big)\Pi_{\mathrm{sym}} = \big(1 - \frac{(d_1+1)(d_2+1)}{(d_1-1)(d_2-1)}\varepsilon\big)\Pi_{\mathrm{sym}}$.
Since $d \mapsto \frac{d+1}{d-1}$ is decreasing on $d \ge 4$, the factor is at most $\frac{5\cdot 5}{3\cdot 3} = \frac{25}{9}$. $\square$

*(Remark: `verify_pc003846.py` also checks numerically that $K_3(q, d, d) \ge 0$ at $q=3, d \in \{9,27,81\}$ and $q=4, d \in \{16,64\}$, whereas for $k=4, q=2$, $K_5$ has strictly negative entries at all tested sizes including $d_1=d_2=1024$ (`-1.38e-9`), confirming Theorem 1's sign-agnostic spectral proof is needed for general $k \ge 4$.)*

---

### Proof Sketch / Complete Details of Theorem 2 ($B \ge 2$ Blocks)
Work on the global Gram-orthonormalized basis $e_\sigma := \bigotimes_{b=1}^B (\mathcal{G}_{d_b}^{-1/2}\widehat{P}^{(b)})_{\sigma_b}$ ($\sigma \in S_k^B$), where $\mathcal{G}_B = \bigotimes_{b=1}^B \mathcal{G}_{d_b}$ obeys $\|\mathcal{G}_B - I\|_{\mathrm{op}} \le \gamma_B := F_k(d_{\min})^B - 1$. Because $\mathcal{G}_B^{-1/2}$ factorizes across blocks, each step $K_e$ ($e=(u,v)$) is represented by $\widetilde{K}_e = H_{uv} \otimes I_{[B]\setminus\{u,v\}}$, so by Lemma 2,
$$\|\widetilde{K}_e - D_e\|_{\mathrm{op}} \le \eta := \frac{2\delta}{1-\delta}, \qquad \delta := F_k(d_{\min}/q)^2 - 1$$
(independent of $B$!), where $D_e = \mathrm{diag}(\lambda_k(\sigma_u^{-1}\sigma_v))$. Compress to the orthonormal orbit basis $\{\tilde{w}_{\mathcal{O}} : \mathcal{O} \in \mathfrak{O}\}$ of simultaneous left- and right-$S_k$-orbits on $S_k^B$, where $\mathbf{s}_{\mathcal{O}} = \sqrt{|\mathcal{O}|/k!}$ has $\|\mathbf{s}\|_2 = \sqrt{(k!)^{B-1}}$, $\kappa_B = F_k(D)/\prod_b F_k(d_b) \in [\frac{1}{1+\gamma_B}, 1]$, and converting from $\hat{y} = \mathcal{G}_{\mathfrak{O}}^{-1/2}\tilde{y}$ to $Z_k^{\mathrm{rel}}$ and $\|\cdot\|_\infty$ multiplies $\ell_2$ errors by $\sqrt{(k!)^{B-1}}$.

- **(2a) Unique min-cut symmetric sweep:** Let $W = \widetilde{K}_{e_L}\cdots \widetilde{K}_{e_1}$, $H_S = W^T W$ ($0 \preceq H_S \preceq I$, real symmetric), and $D_S = \mathrm{diag}(\Lambda(\sigma))$ with $\Lambda(\sigma) = \prod_{e=(u,v)\in E} \lambda_k(\sigma_u^{-1}\sigma_v)^2$. Telescoping gives $\|H_S - D_S\|_{\mathrm{op}} \le 2L\eta =: \eta_S$. Let $\Lambda_2 := (2g)^{2c_{\min}}$ and let $\mathcal{O}_*$ be the single $(S_k\times S_k)$-orbit of $(e\text{ on }A;\, \tau\text{ on }A^c)$ ($\tau \in \mathcal{T}$, size $k!|\mathcal{T}|$). For any $\sigma \notin \Delta_B \cup \mathcal{O}_*$, consider the subgraph keeping edges with $\sigma_u = \sigma_v$:
  - If it has $s \ge 3$ components $C_1, \dots, C_s$, then at most one component can have cut size $c_{\min}$ (otherwise two distinct components would give two distinct min-cuts $\{C_1, C_1^c\} \ne \{C_2, C_2^c\}$). Since each edge with $\sigma_u \ne \sigma_v$ is counted twice in $\sum_{i=1}^s c(C_i)$, the total number of such edges is at least $\frac{1}{2}(c_{\min} + (s-1)(c_{\min}+1)) \ge \frac{3}{2}c_{\min} + 1 > c_{\min} + 1$, giving $\Lambda(\sigma) \le (2g)^{2(c_{\min}+1)} \le \frac{4}{25}\Lambda_2 < \frac{1}{2}\Lambda_2$.
  - If it has $2$ components forming a non-minimal cut, it has $\ge c_{\min}+1$ crossing edges, giving $\Lambda(\sigma) \le \frac{4}{25}\Lambda_2 < \frac{1}{2}\Lambda_2$.
  - If its $2$ components are $\{A, A^c\}$, then $\sigma \notin \mathcal{O}_*$ implies $|\sigma_u^{-1}\sigma_v| \ge 2$ on all $c_{\min}$ crossing edges, so by Lemma 1 $\Lambda(\sigma) < g^{2c_{\min}} = 4^{-c_{\min}}\Lambda_2 < \frac{1}{2}\Lambda_2$.

  Set $r_0 := \lceil \frac{\log(8(k!)^{B-1}/|\mathcal{T}|)}{\log(7/5)}\rceil$ and $\varepsilon_1 := \frac{1}{2}|\mathcal{T}|\Lambda_2^{r_0-1}$. Choose $D_1(q,k,B,L,c_{\min})$ large enough that
  $$\frac{8\eta_S}{\Lambda_2} + 3\gamma_B \le \frac{|\mathcal{T}|}{4(k!)^{B-1}} \qquad \text{and} \qquad (k!)^{B-1}(4\gamma_B + 2r_0\eta_S) \le \varepsilon_1.$$
  Notice the first inequality automatically implies $\eta_S \le \frac{\Lambda_2}{32} < \frac{\Lambda_2}{8}$ and $\gamma_B \le \frac{1}{12} < \frac{1}{2}$. By Weyl's inequality, $\mu_0 = 1$ is simple, $\mu_1 \in [\frac{7}{8}\Lambda_2, \frac{9}{8}\Lambda_2]$ is simple, and $\mu_j \le \frac{5}{8}\Lambda_2$ for all $j \ge 2$ (hence $\mu_j/\mu_1 \le \frac{5}{7}$). Since $|\mu_j - \Lambda_2| \ge \frac{3}{8}\Lambda_2$ for all $j \ne 1$, we obtain $\|v_1 - \tilde{w}_{\mathcal{O}_*}\|_2 \le \frac{8\sqrt{2}}{3}\frac{\eta_S}{\Lambda_2} \approx 3.7712\,\frac{\eta_S}{\Lambda_2} \le \frac{4\eta_S}{\Lambda_2}$. Using $\|\mathcal{G}_{\mathfrak{O}}^{1/2}-I\|_{\mathrm{op}} \le \frac{\gamma_B}{2}$, $\|\mathcal{G}_{\mathfrak{O}}^{-1/2}-I\|_{\mathrm{op}} \le 2\gamma_B$, $\gamma_B \le \frac{1}{12}$, and $\sqrt{1+\gamma_B} \le \sqrt{13/12} \approx 1.0408$ yields (retaining the exact factor $\sqrt{1+\gamma_B}$ on $\|\mathcal{G}_{\mathfrak{O}}^{1/2}\mathbf{s}\|_2$ and $3.7712$ on $\|v_1 - \tilde{w}_{\mathcal{O}_*}\|_2$) $|a_1 - \kappa_B\sqrt{|\mathcal{T}|}| \le (\frac{4\eta_S}{\Lambda_2}+\frac{\gamma_B}{2})\kappa_B\sqrt{(k!)^{B-1}}$ (since $3.7712\sqrt{13/12} \approx 3.9252 < 4$) and $\|\hat{y}_1 - \kappa_B\sqrt{|\mathcal{T}|}\mathbf{e}_{\mathcal{O}_*}\|_2 \le (\frac{8\eta_S}{\Lambda_2}+3\gamma_B)\kappa_B\sqrt{(k!)^{B-1}} \le \frac{|\mathcal{T}|}{4\sqrt{(k!)^{B-1}}}\kappa_B$ (since $3.9252 + 3.7712 \approx 7.6964 < 8$ and $2\sqrt{13/12} + 0.5 \approx 2.5817 < 3$), whence $Z_k^{\mathrm{rel}}(Y_1) \ge \frac{3}{4}\kappa_B|\mathcal{T}|$ and $\|Y_1\|_\infty \le \frac{5}{4}\kappa_B|\mathcal{T}|$. Moreover $\sqrt{(1+\gamma_B)/(1-\gamma_B)} < 2$ bounds the remainder by $|Z_k^{\mathrm{rel}}(R_r)| \le \|R_r\|_\infty \le \frac{1}{4}\kappa_B|\mathcal{T}|\mu_1^r$ for all $r \ge r_0$, giving $Z_k(\nu_r)/Z_k(H) - 1 \ge \frac{1}{2}\kappa_B|\mathcal{T}|\mu_1^r > 0$ and $\|D_{\mathrm{sym}} M_k(\nu_r) - \Pi_{\mathrm{sym}}\|_\infty \le 3(Z_k(\nu_r)/Z_k(H) - 1)$. For $0 \le r < r_0$, $\|\hat{y}^{(r)} - \mathbf{s}_r\|_2 \le (4\gamma_B + 2r_0\eta_S)\sqrt{(k!)^{B-1}}$, so $|Z_k(\nu_r)/Z_k(H) - \sum_{\mathcal{O}} \frac{|\mathcal{O}|}{k!}\Lambda(\mathcal{O})^r| \le \varepsilon_1$, yielding $Z_k(\nu_r)/Z_k(H) - 1 \ge \varepsilon_1 > 0$. Thus $f(\varepsilon) = 3\varepsilon$ for $0 \le \varepsilon < \varepsilon_1$ and $\max(3\varepsilon, 2(k!)^{B-1}+1)$ for $\varepsilon \ge \varepsilon_1$, uniformly in $n$, aspect ratios, and $r \ge 0$. $\square$

- **(2b) Arbitrary connected sweep $S_E = K_{e_L}\cdots K_{e_1}$:** Let $\varepsilon \in (0, 1)$, set $r_* := \lceil \frac{\log(4(k!)^{B-1}/\varepsilon)}{\log((q^2+1)/2)}\rceil$, and choose $D_2(q,k,B,L,\varepsilon)$ so that $\gamma_B \le \min(\frac{1}{4}, \frac{\varepsilon}{32(k!)^{B-1}})$ and $r_* L \eta \le \frac{\varepsilon}{32(k!)^{B-1}}$. For $0 \le r \le r_*$, define $Y_r^{(\infty)} := \sum_{\mathcal{O}\in\mathfrak{O}} \Lambda_E(\mathcal{O})^r u_{\mathcal{O}}$ ($\Lambda_E(\sigma) = \prod_{e\in E}\lambda_k(\sigma_u^{-1}\sigma_v) \in [0,1]$) and $S_r := \sum_{\mathcal{O}\ne\Delta_B} \frac{|\mathcal{O}|}{k!}\Lambda_E(\mathcal{O})^r \ge 0$. Telescoping gives $\|\hat{y}^{(r)} - \mathbf{s}_r\|_2 \le (3.5\gamma_B + 2r_* L\eta)\sqrt{(k!)^{B-1}} \le \frac{\varepsilon}{4\sqrt{(k!)^{B-1}}}$ (for $\gamma_B \le \frac{1}{4}$, concavity/convexity gives $\|\mathcal{G}_{\mathfrak{O}}^{-1/2}-I\|_{\mathrm{op}} \le \frac{2/\sqrt{3}-1}{1/4}\gamma_B \approx 0.6188\gamma_B$, so term 1 is at most $0.6188\sqrt{5/4}\,\gamma_B \approx 0.6919\gamma_B$ and terms 1+3 total $\le 2.192\gamma_B < 3.5\gamma_B$), so both $|Z_k(\nu_r)/Z_k(H) - (1+S_r)|$ and $\|D_{\mathrm{sym}} M_k(\nu_r) - Y_r^{(\infty)}\|_\infty$ are at most $\frac{\varepsilon}{4}$. Since $\|Y_r^{(\infty)} - \Pi_{\mathrm{sym}}\|_\infty \le S_r$, $|Z_k(\nu_r)/Z_k(H) - 1| \le \varepsilon$ implies $S_r \le \frac{5}{4}\varepsilon$ and hence $\|D_{\mathrm{sym}} M_k(\nu_r) - \Pi_{\mathrm{sym}}\|_\infty \le \frac{3}{2}\varepsilon$. At $r = r_*$, connectedness implies $\Lambda_E(\sigma) \le \frac{2}{q^2+1}$ for all $\sigma \notin \Delta_B$, so $S_{r_*} \le (k!)^{B-1}(\frac{2}{q^2+1})^{r_*} \le \frac{\varepsilon}{4}$ and $\|D_{\mathrm{sym}} M_k(\nu_{r_*}) - \Pi_{\mathrm{sym}}\|_\infty \le \frac{\varepsilon}{2}$. Because each $K_e$ is a positive trace-preserving map fixing $M_k(H)$, $(1-\frac{\varepsilon}{2})M_k(H) \preceq M_k(\nu_r) \preceq (1+\frac{\varepsilon}{2})M_k(H)$ persists for all $r > r_*$. (Taking $d_{\min} \to \infty$ at fixed $q, k, B, t$ sends any finite edge sequence's moment operator to $Y_{E_t}^{(\infty)}$, whose non-negative coefficients yield $f(\varepsilon) = \varepsilon$.) $\square$

---

### Proof of Corollary 2c (Finite-Depth Two-Site Haar Approximation)
In Theorem 1 (with $B=2$), fix any $\varepsilon_{\mathrm{floor}} \in (0, \min(\varepsilon_0(q,k), 1/2))$ and set
$$t_* := \max\!\left(t_0(k),\; \left\lceil \frac{\log(3|\mathcal{T}|/\varepsilon_{\mathrm{floor}})}{\log(1/(\frac{9}{4}g))} \right\rceil\right), \qquad N_* := 2(t_* + 1), \qquad \eta_0 := \frac{\varepsilon_{\mathrm{floor}}}{8 N_*}.$$
Since $\mu_1 \le \frac{9}{4}g \le \frac{9}{20} < 1$, for all $t \ge t_*$ the ideal block-twirled ensemble satisfies $\|D_{\mathrm{sym}} M_k(\nu_{\mathrm{ideal}, t}) - \Pi_{\mathrm{sym}}\|_\infty \le \frac{3}{2}|\mathcal{T}|\mu_1^{t_*} \le \frac{1}{2}\varepsilon_{\mathrm{floor}}$. Replace each exact block twirl $H_b$ by a fixed two-site Haar circuit $\mathcal{B}_b$ satisfying $(1-\eta_0)H_b \preceq_{\mathrm{CP}} \mathcal{B}_b \preceq_{\mathrm{CP}} (1+\eta_0)H_b$ (for $q=2$ and sufficiently large $m_b$, `2612.28380v2` Theorem 2 gives 1D brickwall circuits of depth $O(k + \log(m_b/\eta_0))$ for $2 \le k \le 4^{(1-\delta)m_b}$), and append single-site Haar gates at the output (preserving $M_k(H)$ and the CP order).

Since $0 \preceq_{\mathrm{CP}} \mathcal{E}_i \preceq_{\mathrm{CP}} \mathcal{F}_i$ implies $\mathcal{E}_1\circ\mathcal{E}_2 \preceq_{\mathrm{CP}} \mathcal{F}_1\circ\mathcal{F}_2$, for all $0 \le t \le t_*$ (at most $N_*$ block twirls), using Bernoulli's inequality $(1-\eta_0)^{N_*} \ge 1 - \frac{1}{8}\varepsilon_{\mathrm{floor}} > 1 - \frac{1}{4}\varepsilon_{\mathrm{floor}}$ and $(1+\eta_0)^{N_*} \le e^{\varepsilon_{\mathrm{floor}}/8} \le 1 + \frac{1}{4}\varepsilon_{\mathrm{floor}}$:
$$\left(1 - \frac{\varepsilon_{\mathrm{floor}}}{4}\right) M_k(\nu_{\mathrm{ideal}, t}) \preceq M_k(\tilde{\nu}_t) \preceq \left(1 + \frac{\varepsilon_{\mathrm{floor}}}{4}\right) M_k(\nu_{\mathrm{ideal}, t}).$$
- If $0 \le t \le t_*$ and $Z_k(\tilde{\nu}_t) \le (1+\varepsilon) Z_k(H)$ with $2\varepsilon + \varepsilon_{\mathrm{floor}} < \min(\varepsilon_0(q,k), 1/2)$, then $Z_k(\nu_{\mathrm{ideal}, t})/Z_k(H) \le \frac{1+\varepsilon}{1-\varepsilon_{\mathrm{floor}}/4} \le 1 + 2\varepsilon + \frac{1}{2}\varepsilon_{\mathrm{floor}}$. Applying Theorem 1 gives $(1 - 6\varepsilon - \frac{3}{2}\varepsilon_{\mathrm{floor}}) M_k(H) \preceq M_k(\nu_{\mathrm{ideal}, t}) \preceq (1 + 6\varepsilon + \frac{3}{2}\varepsilon_{\mathrm{floor}}) M_k(H)$, and multiplying by $(1 \pm \frac{1}{4}\varepsilon_{\mathrm{floor}})$ yields $(1 - 7\varepsilon - 3\varepsilon_{\mathrm{floor}}) M_k(H) \preceq M_k(\tilde{\nu}_t) \preceq (1 + 7\varepsilon + 3\varepsilon_{\mathrm{floor}}) M_k(H)$ (since $1.5\varepsilon\varepsilon_{\mathrm{floor}} + 0.375\varepsilon_{\mathrm{floor}}^2 < \varepsilon_{\mathrm{floor}}$).
- If $t \ge t_*$, multiplying $(1 \pm \frac{1}{2}\varepsilon_{\mathrm{floor}}) M_k(H)$ at $t = t_*$ by $(1 \pm \frac{1}{4}\varepsilon_{\mathrm{floor}})$ gives $(1 - \varepsilon_{\mathrm{floor}}) M_k(H) \preceq M_k(\tilde{\nu}_{t_*}) \preceq (1 + \varepsilon_{\mathrm{floor}}) M_k(H)$, which is preserved by all subsequent positive unital channels ($\mathcal{B}_b$, $G_{ij}$, single-site Haar gates) for every $t > t_*$. (The same argument applies verbatim to Theorem 2a.) $\square$

---

### Proof of Proposition 3 (Exact $n=3, q=2, k=3$ and Barriers)
- **(3a) $n = 3, q = 2, k = 3$:** Under $U(2)^{\otimes 3} \times S_3$, $\mathrm{Sym}^3((\mathbb{C}^2)^{\otimes 3})$ (dimension $\binom{10}{3} = 120$) decomposes into five multiplicity-free blocks indexed by $(a_0, a_1, a_2) \in \{(0,0,0), (1,1,0), (1,0,1), (0,1,1), (1,1,1)\}$ (where $0 = (3)$ has $\dim V_0 = 4$ and $1 = (2,1)$ has $\dim V_1 = 2$), with block dimensions $(64, 16, 16, 16, 8)$. Writing $D_{\mathrm{sym}} M_3(\nu) = \sum_a r_a \Pi_a$, exact rational calculation (`verify_pc003846.py`) gives the action of $G_{01}$ on $(r_{000}, r_{110}, r_{101}, r_{011}, r_{111})^T$:
  $$G_{01} = \begin{pmatrix} 4/5 & 1/5 & 0 & 0 & 0 \\ 4/5 & 1/5 & 0 & 0 & 0 \\ 0 & 0 & 2/5 & 2/5 & 1/5 \\ 0 & 0 & 2/5 & 2/5 & 1/5 \\ 0 & 0 & 2/5 & 2/5 & 1/5 \end{pmatrix},$$
  and $G_{12}, G_{02}$ are obtained by permuting $(r_{110}, r_{101}, r_{011})$. Clearly $G_{01}$ preserves the cone $\mathcal{K} := \{r : r_{000} \ge r_{110}, r_{101}, r_{011} \ge r_{111} \ge 0\}$: setting $a = \frac{4}{5}r_{000}+\frac{1}{5}r_{110}$ and $b = \frac{2}{5}r_{101}+\frac{2}{5}r_{011}+\frac{1}{5}r_{111}$, we have $a - b = \frac{2}{5}(r_{000}-r_{101})+\frac{2}{5}(r_{000}-r_{011})+\frac{1}{5}(r_{110}-r_{111}) \ge 0$ and $b \ge r_{111} \ge 0$. The single-qubit Haar-initialized state $H_0 H_1 H_2 |0^3\rangle$ has $r = (\frac{15}{8}, 0, 0, 0, 0) \in \mathcal{K}$ (and any first gate touching qubit $j$ absorbs $H_j$ on its input, while output single-site invariance applies $H_j$ to untouched qubits). Since $|000\rangle^{\otimes 3} \in V_{(3)}^{\otimes 3}$, we have $Z_3(\nu)/Z_3(H) = r_{000}$ identically. After any $t \ge 1$ gates, the last gate outputs $(a, a, b, b, b)$ (up to permuting middle entries) with $a \ge b$, and trace normalization $80a + 40b = 120$ gives $1 - b = 2(a - 1)$, i.e., $(1 - 2\varepsilon) M_3(H) \preceq M_3(\nu) \preceq (1 + \varepsilon) M_3(H)$ (which holds trivially for $t = 0$ as well, since $\varepsilon \ge 7/8 \implies 1 - 2\varepsilon < 0$). $\square$

- **(3b) Breakdown of local non-negativity for $k = 3$:** Exact symbolic Weingarten evaluation of $T_2[e, p_2, \tau]$ for $k = 3$ and general $q$ (`verify_pc003846.py`) gives
  $$T_2[e, (123), (132)] = -\frac{2(q^2 - 1)}{(q^2 - 2)(q^2 + 1)(q^2 + 2)} < 0 \qquad (\forall q \ge 2),$$
  with sum $\sum_\tau T_2[e, (123), \tau] = \frac{5q^2+1}{(q^2+1)(q^2+2)}$. For depth-2 1D brickwork OBC circuits on $n = 2m$ qubits (layer 1 on $(0,1),(2,3),\dots,(2m-2,2m-1)$, layer 2 on $(1,2),\dots,(2m-3,2m-2)$), the canonical local-Weingarten tensor produced by applying $T_2$ gate-by-gate has strictly positive negativity ($\ell_1 / Z_3 > 1$) growing slightly with $n$ for $q=2$ (`n=4: 13/12 = 1.083333`, `n=6: 1.100694`, `n=8: 1.099609`, `n=10: 1.101451`, `n=12: 1.103713`; with $Z_3(2m) = 0.05 \cdot 25^{-(m-1)}$), and also strictly exceeding $1$ for $q = 3$, where $S_3^n$ is linearly independent on $(\mathbb{C}^3)^{\otimes n}$ (`n=4: 1.022857`, `n=6: 1.025607`, `n=8: 1.024172`).

---

## 4. Weakest Step and Honest Limitations

1. **Main scope gap vs. PC-003846:** Theorems 1 and 2 require exact block Haar twirls $H_b$ on blocks of size $d_b \ge d_0(q,k)$ (for $q=2, k=3$ in Corollary 1b, $d_1, d_2 \ge 4$, i.e., $m_b \ge 2$ qubits per block). Converting $H_b$ to genuine finite-depth two-site Haar circuits in Corollary 2c introduces a fixed additive floor $3\varepsilon_{\mathrm{floor}}$ (since the circuit must be fixed before $\varepsilon$ is specified). Unrestricted arbitrary sequences of Haar two-site gates with no block-twirl structure (e.g., standard 1D brickwork circuits at fixed depth $d$ and large $n$) remain open.
2. **Quantifier in Theorem 2b:** For multi-block sweeps *without* a unique min-cut (Theorem 2b), $D_2(q, k, B, L, \varepsilon)$ depends on $\varepsilon$, unlike Theorems 1 and 2a where $d_0$ and $D_1$ are independent of $\varepsilon$. (For multiple min-cuts, we numerically observed positive off-diagonal Perron–Frobenius coupling inside the min-cut subspace for `Path3`, `Tri3`, `Path4`, `Cycle4`, and checked exact $k=2$ formula $\frac{2(q^2-1)(q^2+3)}{(q^2+1)^3 d_1}$ for `Path3`, but did *not* prove this positivity for general graphs and $k \ge 3$.)
3. **Explicit block-size threshold in Theorem 1:** The general explicit $d_0(q,k)$ from Schur's test is conservative (e.g., $m_{\min} = 22$ for $q=2, k=3$; $m_{\min} = 27$ for $q=2, k=4$), though Corollary 1b closes $m_1, m_2 \ge 2$ completely for $q=2, k=3$.
4. **Proof step to scrutinize most closely during independent verification:** Lemma 1's index contraction establishing $\mathrm{Tr}[P_c^\dagger \Phi_U^{\otimes L}(P_c)] = q^L \mathrm{Tr}[\rho_U^L]$ and the exact factors in Steps 3–4 of Theorem 1 (especially the conversion $\hat{y} = \mathcal{G}_C^{-1/2}\tilde{y}$ and the `2t_0(k)+1` bound in Step 4), plus the Corollary 2c inequality for $t \le t_*$ and $t > t_*$. Also note in Corollary 2c that `2612.28380v2` Theorem 2 is stated for $q = 2$ and "sufficiently large $n$" (here $m_b$); general $q \ge 3$ requires an analogous finite-depth relative-error unitary $k$-design on $\mathbb{C}^{d_b}$.

---

## 5. Reproduction and Verification

**Command:**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-003846/verify_pc003846.py
```

**Files:**
- Verification script: `submission/PC-003846/verify_pc003846.py` (~3 s runtime, 1 CPU core)
- Structured output: `submission/PC-003846/verification_data.json`

**Summary of verified outputs (`ALL CHECKS PASSED`):**
- **Lemma 1:** Exact symbolic $\lambda_3((123))$ and $\frac{1}{x+1} - \lambda_3((123)) = \frac{x^4 - 5x^3 + 3x^2 + 6x - 2}{x^2(x-2)(x+1)(x+2)}$; exact rational $\lambda_4$ values at $q=2,3$; 14 $(k,q)$ tables ($k=2..6, q=2,3,4$) confirming $\max_{|\tau|\ge 2} \lambda_k(\tau) = \lambda_3((123)) < \frac{1}{q^2+1}$; Haar MC check of Choi-state formula at $q=2$ ($N=4000$) and $q=3$ ($N=1500$), all moments within $<4$ SE.
- **Lemma 2 & Theorem 1:**

| $(q, k)$ | $t_0(k)$ | $\varepsilon_0(q,k)$ | $\eta_{\mathrm{req}}(q,k)$ | $m_{\min}$ ($d_0 = q^{m_{\min}}$) | Verified `max_amp` ($t \ge t_0$) |
|---|---:|---:|---:|---:|---|
| $(2, 3)$ | 9 | `9.830e-04` | `8.623e-06` | 22 | `1.000165` (bal), `1.000001` ($d_2 = 2^5 d_1$) |
| $(3, 3)$ | 9 | `3.840e-06` | `3.368e-08` | 20 | `1.000059` (bal), `1.000160` ($d_2 = 3^5 d_1$) |
| $(4, 3)$ | 9 | `5.505e-08` | `4.829e-10` | 19 | threshold computed |
| $(2, 4)$ | 11 | `3.146e-04` | `5.699e-07` | 27 | `1.257730` (bal), `1.000003` ($d_2 = 2^5 d_1$) |
| $(3, 4)$ | 11 | `3.072e-07` | `5.565e-10` | 24 | threshold computed |
| $(2, 5)$ | 14 | `3.355e-05` | `9.642e-09` | 34 | threshold computed |

- **Corollary 1b ($B=2, q=2, k=3$):** Exact symbolic $K_3(d_1, d_2)$, $\alpha(\mathcal{T}), \alpha(\mathcal{C})$, trace-preservation check, and exact cancellation-free Schur–Weyl verification for $t=0..30$:
  - `(4, 4)`: `max_amp = 2.777778` (exact bound `25/9 = 2.777778`)
  - `(4, 8)`: `2.142857` (bound `2.142857`)
  - `(4, 64)`: `1.719577` (bound `1.719577`)
  - `(4, 1024)`: `1.669925` (bound `1.669925`)
  - `(8, 8)`: `1.653061` (bound `1.653061`)
  - `(8, 64)`: `1.326531` (bound `1.326531`)
  - `(16, 16)`: `1.284444` (bound `1.284444`)
  - `(64, 64)`: `1.064500` (bound `1.064500`)
  - `(1024, 1024)`: `1.003914` (bound `1.003914`)
- **Theorem 2 ($B=3, q=2, k=3$):** Unique min-cut symmetric sweep `[(0,1),(0,1),(1,2)]` at `(64,64,64)` has orbit dim 11, top 5 eigenvalues `[1.0, 0.160003, 0.037502, 0.025487, 0.00409]` ($\mu_2/\mu_1 = 0.2344 < 0.5$), `max_amp = 1.1259, 1.0328, 1.7196` at `(8,16,32), (64,64,64), (4,16,4)`. Path `[(0,1),(1,2)]` has `max_amp = 1.1958, 1.0323, 1.3463, 1.6688` at `(8,16,32), (64,64,64), (4,8,1024), (4,1024,4)`.
- **Proposition 3:** Exact $5\times 5$ matrix $G_{01}$ on $n=3, q=2, k=3$ verified rationally + 200 random circuits obeying $1 - r_{\min} = 2(r_{000} - 1)$; symbolic $T_2[e, (123), (132)]$ verified; exact depth-2 BW-OBC $\ell_1/Z_3$ verified for $q=2$ (`n=4..12`) and $q=3$ (`n=4..8`).

---

## 6. Literature Searches Performed

- `"2510.23719" OR "Anticoncentration is (almost) all you need" "relative-error" state design k=3 2026`
- `site:arxiv.org "relative-error" "state design" "anticoncentration" "collision" OR "moment" "k=3" 2026`
- `"Anticoncentration is (almost) all you need" "k" "higher" OR "moment" OR "3-design" OR "k-design" "Heinrich" 2026`
- `"inverse participation ratio" OR "frame potential" "relative-error" "state k-design" OR "state 3-design" "brickwork" 2026`
- `"relative-error" "state 3-design" OR "higher-order" "anticoncentration" "Heinrich" 2026`
- `"brickwork" "relative-error" "3-design" OR "k-design" "logarithmic depth" 2026`
- `"2510.23719" "3-design" OR "higher-order" OR "higher order" OR "brickwork" 2026`
- `"brickwork" "unitary 2-design" "logarithmic depth" "relative error" "Lean" 2026`
- `"Brickwork circuits are approximate unitary 2-designs in logarithmic depth" arxiv`
- `"brickwork" "all-to-all" "k-designs" "qubits" "relative error" "logarithmic depth" 2026`
- `site:borowiecki.dev "2609.35327" OR "2608.20297" OR "2606.26354" OR "2510.23719"`

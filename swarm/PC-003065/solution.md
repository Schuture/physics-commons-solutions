# Mazur bounds and small-chain entanglement dynamics of the Temperley–Lieb and pair-flip chains (PC-003065)

## Summary

We compare the open spin-1 biquadratic chain $H_{\mathrm{biq}} = \sum_{j=1}^{L-1} J_j (\mathbf{S}_j \cdot \mathbf{S}_{j+1})^2$, a Temperley–Lieb (TL) chain with $m=3$, with a three-state pair-flip (PF) chain of equal local bond norm. The conventional symmetries (staggered $SU(3)$ and staggered $U(1)^2$) are treated separately as controls.

**What the Mazur bound means here.** The Mazur bound equals the long-time autocorrelation for generic dynamics in the bond algebra (random circuits) and bounds the time-averaged autocorrelation from below for a fixed Hamiltonian. A larger bulk value for a static disordered Hamiltonian is not excluded by the results below.

1. **Full Hilbert space.** In the full Hilbert space the TL and PF Mazur bounds have the same scaling with $L$ and differ only in prefactors.
   - An exact recursion gives the normalized TL Mazur bound $\tilde{M}_{\mathrm{TL}}(j; m, L)$ for every traceless symmetric single-site operator, every site $j$, every $L$ and every $m = q + q^{-1} \ge 2$. This quantity was left open in Moudgalya and Motrunich [2108.10324] and in Hart [2308.00738].
   - Edge: $\lim_{L\to\infty} \tilde{M}_{\mathrm{TL}}(1; m, L) = \frac{m^2 - 4}{m^2 - 1}$, equal to $5/8$ at $m=3$. The PF value is $\left(\frac{m-2}{m-1}\right)^2 = 1/4$.
   - Bulk ($j = \xi L$, $m > 2$): $\tilde{M}_{\mathrm{TL}} \simeq C_{\mathrm{TL}}(m) / (2\sqrt{\xi(1-\xi)L})$ with $C_{\mathrm{TL}}(3) \approx 0.76144$. The PF constant is $C_{\mathrm{PF}}(3) \approx 0.20745$ (Hart). The TL constant comes from a Brownian-bridge argument with numerically solved weights. It agrees with the exact recursion up to $L=240$ but is not proved with error control.
   - This corrects the finite bulk value suggested by small-size numerics in [2305.06918, App. A.2]. At those sizes the entangled frozen subspace, whose weight decays as $(q/3)^L \approx (0.873)^L$, still carries most of the bound ($64.9\%$ at $L=10$).
   - Control: a non-fragmented chain with full staggered $SU(3)$ symmetry gives between $1/L$ and $2/L$.
2. **Largest classical component $\mathcal{K}_{\mathrm{PF}}(\emptyset)$.** Here the PF Mazur bound is zero at every site. The TL bound is not zero, because the component splits into entangled TL sectors whose multiplicities have a closed generating function. Exact values up to $L=10$, combined with a heuristic asymptotic argument, indicate an $O(1)$ edge value and $L^{-1/2}$ bulk decay in this component.
3. **Entanglement after a quench from product states in $\mathcal{K}_{\mathrm{PF}}(\emptyset)$.** For $L \le 12$ the late-time entropy density in TL is markedly below that of the pair-flip chain; whether the suppression persists as $L \to \infty$ is open. The ratio of the two falls from $0.946$ at $L=4$ to $0.595$ at $L=12$. The $L=12$ values use 6 initial states at $t=150$, where the PF entropy is still growing.

---

## 1. Models, Exact Basis Mapping, and Conventional Symmetry Controls

### 1.1 Exact mapping from spin-1 biquadratic to Temperley–Lieb ($m=3$)
For spin-1 operators $\mathbf{S}_j = (S_j^x, S_j^y, S_j^z)$, the two-site operator $\mathbf{S}_j \cdot \mathbf{S}_{j+1}$ has eigenvalues $-2, -1, +1$ on pair spin $S_{j,j+1} = 0, 1, 2$, respectively. Squaring gives eigenvalues $4, 1, 1$, hence
$$(\mathbf{S}_j \cdot \mathbf{S}_{j+1})^2 = \mathbf{1} + 3 |s\rangle\langle s|_{j,j+1}, \qquad |s\rangle = \frac{1}{\sqrt{3}}\big(|+-\rangle - |00\rangle + |-+\rangle\big).$$
In the Cartesian on-site basis $|0\rangle \equiv |x\rangle = \frac{1}{\sqrt{2}}(|-\rangle - |+\rangle)$, $|1\rangle \equiv |y\rangle = \frac{i}{\sqrt{2}}(|+\rangle + |-\rangle)$, $|2\rangle \equiv |z\rangle = |0\rangle$, the singlet becomes $|s\rangle = -\frac{1}{\sqrt{3}}(|00\rangle + |11\rangle + |22\rangle)$, so
$$(\mathbf{S}_j \cdot \mathbf{S}_{j+1})^2 = \mathbf{1} + e_{j,j+1}, \qquad e_{j,j+1} := \sum_{a,b \in \{0,1,2\}} |aa\rangle\langle bb|_{j,j+1}.$$
(Equivalently, rotating odd sites by $e^{i\pi S^y}$ maps $(\mathbf{S}_j\cdot\mathbf{S}_{j+1})^2 \to \mathbf{1} + e_{j,j+1}$ directly in the $S^z$ basis $|+\rangle, |0\rangle, |-\rangle$; both identities are verified to $<3\times 10^{-15}$ in `tl_mazur_exact.py`.) Up to the irrelevant additive constant $\sum_j J_j \mathbf{1}$, the open spin-1 biquadratic chain is
$$H_{\mathrm{TL}} = \sum_{j=1}^{L-1} J_j e_{j,j+1},$$
whose local generators satisfy the Temperley–Lieb algebra $\mathrm{TL}_L(m=3)$: $e_j^2 = m e_j$, $e_j e_{j\pm 1} e_j = e_j$, $[e_i, e_j] = 0$ ($|i-j| \ge 2$), with loop fugacity $m = q + q^{-1} = 3$, $q = \frac{3+\sqrt{5}}{2} = \phi^2$.

The matched three-state pair-flip reference chain is
$$H_{\mathrm{PF}} = \sum_{j=1}^{L-1} \sum_{a,b \in \{0,1,2\}} g_j^{ab} |aa\rangle\langle bb|_{j,j+1},$$
with generic real symmetric $3\times 3$ matrices $g_j$ normalized to identical local bond Frobenius norm $\|g_j\|_F = 3|J_j| = \|J_j e_{j,j+1}\|_F$.

### 1.2 Theorem 1: Conventional symmetry controls (staggered $U(1)^2$ vs staggered $SU(3)$)
The pair-flip bond algebra $\mathcal{A}_{\mathrm{PF}}$ conserves the staggered $U(1)^2$ charges $Q^a = \sum_{j=1}^L (-1)^j |a\rangle\langle a|_j$ ($a \in \{0,1,2\}$, $\sum_a Q^a = 0$ for even $L$). The Temperley–Lieb algebra $\mathcal{A}_{\mathrm{TL}}$ additionally conserves the global staggered $SU(3)$ symmetry ($\mathbf{3}$ on even sites, $\bar{\mathbf{3}}$ on odd sites), with off-diagonal generators $Q^{ab} = \sum_{j\text{ even}} |a\rangle\langle b|_j - \sum_{j\text{ odd}} |b\rangle\langle a|_j$ ($a \neq b$).

Let $O_j$ be any traceless color-diagonal single-site operator ($O_j = O_j^T$, $\operatorname{Tr} O_j = 0$, e.g. $Z_j = |0\rangle\langle 0|_j - |1\rangle\langle 1|_j$ with $\langle O_j^2 \rangle_\infty = \operatorname{Tr}(O_j^2)/m = 2/3$). Define the normalized Mazur bound of a commutant algebra $\mathcal{C}$ by
$$\tilde{M}_{\mathcal{C}}(O_j) := \frac{\|\Pi_{\mathcal{C}}(O_j)\|_{\mathrm{HS}}^2}{\|O_j\|_{\mathrm{HS}}^2},$$
where $\Pi_{\mathcal{C}}$ is the Hilbert–Schmidt orthogonal projection onto $\mathcal{C}$.

**Proposition 1.** *For any even $L$ and any traceless color-diagonal single-site operator $O_j$:*
1. *For a non-fragmented chain with only staggered $U(1)^2$ symmetry, $\tilde{M}_{U(1)^2}(O_j) = \frac{1}{L}$ identically for every site $j$.*
2. *For a non-fragmented chain with full staggered $SU(3)$ symmetry (e.g. bond algebra $\langle \{e_{j,j+1}\}, \{\mathrm{SWAP}_{j,j+2}\} \rangle$, whose commutant is the group algebra $\mathbb{C}[SU(3)]$),*
   $$\frac{1}{L} \;\le\; \tilde{M}_{SU(3)}(O_j) \;\le\; \frac{2}{L},$$
   *with $\tilde{M}_{SU(3)}(O_j) = \frac{1}{L} + \Theta(L^{-2})$.*

*Proof.* Every element $C \in \mathbb{C}[SU(3)]$ is invariant under permuting all $L/2$ even sites among themselves and all $L/2$ odd sites among themselves. Hence for even $j$, $\operatorname{Tr}(O_j C) = \frac{2}{L}\operatorname{Tr}(O_{\mathrm{even}} C)$ where $O_{\mathrm{even}} = \sum_{k=1}^{L/2} O_{2k}$ (and analogously $O_{\mathrm{odd}}$ for odd $j$). Consequently, $\Pi_{\mathbb{C}[SU(3)]}(O_{2k}) = \Pi_{\mathbb{C}[SU(3)]}(\frac{2}{L} O_{\mathrm{even}})$, whose squared Hilbert–Schmidt norm is bounded above by $\|\frac{2}{L} O_{\mathrm{even}}\|_{\mathrm{HS}}^2 = \frac{4}{L^2} \cdot \frac{L}{2} \|O_j\|_{\mathrm{HS}}^2 = \frac{2}{L} \|O_j\|_{\mathrm{HS}}^2$. The lower bound $1/L$ comes from the staggered Cartan generator $Q_O = O_{\mathrm{even}} - O_{\mathrm{odd}} \in \mathfrak{su}(3) \subset \mathbb{C}[SU(3)]$. Unlike $SU(2)$ (where $d_{abc}=0$ forces $\tilde{M}_{SU(2)} = 1/L$ identically), in $SU(3)$ the charge-conjugation-even uniform combination $O_{\mathrm{even}} + O_{\mathrm{odd}}$ overlaps with the quadratic adjoint operator $D_O = \sum_{b,c} d_{O,bc} Q^b Q^c \in \mathcal{U}(\mathfrak{su}(3))$, contributing an $O(L^{-2})$ excess. Direct exact commutant projection of $\langle e_{j,j+1}, \mathrm{SWAP}_{j,j+2}\rangle$ gives $\tilde{M}_{SU(3)}(O_j) = 0.32716049 = \frac{1}{4} + \frac{1.2346}{L^2}$ at $L=4$ and $0.20107679 = \frac{1}{6} + \frac{1.2388}{L^2}$ at $L=6$ (uniform across all sites $j$). $\square$

---

## 2. Exact PF-Sector Additivity and Exact Jones–Wenzl Recursion for Temperley–Lieb Mazur Bounds

### 2.1 Theorem 2: Exact PF-sector additivity (vanishing of inter-PF-sector intertwiners)
Since $\mathcal{A}_{\mathrm{TL}} \subset \mathcal{A}_{\mathrm{PF}}$, the Hilbert space decomposes under $\mathcal{A}_{\mathrm{TL}} \otimes \mathcal{C}_{\mathrm{TL}}$ as
$$\mathcal{H} = (\mathbb{C}^m)^{\otimes L} = \bigoplus_{\substack{n \equiv L \pmod 2 \\ 0 \le n \le L}} \Delta^{(L)}_n \otimes \mathcal{V}_n,$$
where $n = 2\lambda$ is the number of unpaired defects ("dots"), $D^{(L)}_n := \dim \Delta^{(L)}_n = \binom{L}{(L-n)/2} - \binom{L}{(L-n)/2-1}$, and $d_n := \dim \mathcal{V}_n = [n+1]_q$ with $[k]_q = \frac{q^k - q^{-k}}{q - q^{-1}}$ ($[k]_q = k$ for $m=2$). Here $\mathcal{V}_n = \operatorname{im}(p_n) \subset (\mathbb{C}^m)^{\otimes n}$ is the image of the $n$-strand Jones–Wenzl projector $p_n \in \mathrm{TL}_n(m)$ satisfying $p_n^2 = p_n$ and $e_i p_n = p_n e_i = 0$ for $1 \le i \le n-1$.

Every classical PF Krylov sector $\mathcal{K}_{\mathrm{PF}}(w)$ (labeled by its irreducible dot string $w$) is invariant under $\mathcal{A}_{\mathrm{TL}}$, so its orthogonal projector $P_{\mathrm{PF}}(w)$ lies in $\mathcal{C}_{\mathrm{TL}}$ and decomposes each commutant space orthogonally as $\mathcal{V}_n = \bigoplus_w \mathcal{V}_{n, w}$ with $\mathcal{K}_{\mathrm{PF}}(w) = \bigoplus_n \Delta^{(L)}_n \otimes \mathcal{V}_{n, w}$. Because any color-diagonal operator $O_j$ commutes with every $P_{\mathrm{PF}}(w)$, the partial trace $\operatorname{Tr}_{\Delta^{(L)}_n}(P_n O_j P_n)$ is strictly block-diagonal across $w$: **all non-Abelian intertwiners between distinct classical PF sectors have strictly zero trace overlap with $O_j$**. Therefore, the unnormalized Mazur bound $M_{\mathrm{TL}}(O_j) := \|\Pi_{\mathcal{C}_{\mathrm{TL}}}(O_j)\|_{\mathrm{HS}}^2 / m^L$ is strictly additive across PF sectors:
$$M_{\mathrm{TL}}(O_j) = \sum_{w} \frac{\dim \mathcal{K}_{\mathrm{PF}}(w)}{m^L} \, M_{\mathrm{TL}}\big(O_j \mid \mathcal{K}_{\mathrm{PF}}(w)\big), \qquad M_{\mathrm{TL}}\big(O_j \mid \mathcal{K}_{\mathrm{PF}}(w)\big) := \frac{\|\Pi_{\mathcal{C}_{\mathrm{TL}}}(P_{\mathrm{PF}}(w) O_j P_{\mathrm{PF}}(w))\|_{\mathrm{HS}}^2}{\dim \mathcal{K}_{\mathrm{PF}}(w)}.$$
Equivalently, in terms of the sector-variance-normalized Mazur bound $\tilde{M}_{\mathrm{TL}}(O_j \mid \mathcal{K}_{\mathrm{PF}}(w)) := M_{\mathrm{TL}}(O_j \mid \mathcal{K}_{\mathrm{PF}}(w)) / \langle O_j^2 \rangle_{\mathcal{K}_{\mathrm{PF}}(w)}$ (whenever $\langle O_j^2 \rangle_{\mathcal{K}_{\mathrm{PF}}(w)} > 0$),
$$\tilde{M}_{\mathrm{TL}}(O_j) = \sum_{w} \frac{\operatorname{Tr}_{\mathcal{K}_{\mathrm{PF}}(w)}(O_j^2)}{\operatorname{Tr}(O_j^2)} \, \tilde{M}_{\mathrm{TL}}\big(O_j \mid \mathcal{K}_{\mathrm{PF}}(w)\big),$$
where inside each PF sector, $M_{\mathrm{TL}}(O_j \mid \mathcal{K}_{\mathrm{PF}}(w)) = M_{\mathrm{PF}}(O_j \mid \mathcal{K}_{\mathrm{PF}}(w)) + \Delta M_{\mathrm{QHSF}}(O_j \mid \mathcal{K}_{\mathrm{PF}}(w))$. In particular, for the all-mobile empty-dot sector $\mathcal{K}_{\mathrm{PF}}(\emptyset)$ analyzed in Sec. 4, global $S_3$ color-permutation symmetry forces $\langle O_j^2 \rangle_{\mathcal{K}_{\mathrm{PF}}(\emptyset)} = \langle O_j^2 \rangle_\infty$ identically for every site $j$, so $\tilde{M}_{\mathrm{TL}}(O_j \mid \mathcal{K}_{\mathrm{PF}}(\emptyset)) = M_{\mathrm{TL}}(O_j \mid \mathcal{K}_{\mathrm{PF}}(\emptyset)) / \langle O_j^2 \rangle_\infty$ is exact without any variance mismatch. (Note also that Theorem 3 below holds for any traceless Hermitian single-site operator $O_j$, not just symmetric ones, by staggered-$SU(m)$ transitivity.)

### 2.2 Theorem 3: Exact Jones–Wenzl partial-trace recursion for $\tilde{M}_{\mathrm{TL}}(j; m, L)$
Using the Hilbert–Schmidt projection onto $\mathcal{C}_{\mathrm{TL}}$,
$$\tilde{M}_{\mathrm{TL}}(j; m, L) = \frac{1}{m^L \langle O_j^2 \rangle_\infty} \sum_{\substack{n \equiv L \pmod 2 \\ n \ge 1}} \frac{1}{D^{(L)}_n} \operatorname{Tr}_{\mathcal{V}_n}\!\left[ \Big(\operatorname{Tr}_{\Delta^{(L)}_n}(P_n O_j P_n)\Big)^2 \right].$$

**Lemma 1 (Planar Projection Lemma).** *For any traceless symmetric single-site operator $O_j$ ($O_j^T = O_j$, $\operatorname{Tr} O_j = 0$), every $L$, every site $j \in \{1,\dots,L\}$, and every $n$,*
$$\operatorname{Tr}_{\Delta^{(L)}_n}(P_n O_j P_n) = \sum_{r=1}^n \alpha^{(L, n)}_{j, r} \, M^{(n)}_r, \qquad M^{(n)}_r := p_n (\mathbf{1}_{r-1} \otimes O_r \otimes \mathbf{1}_{n-r}) p_n \in \operatorname{End}(\mathcal{V}_n),$$
*where the real coefficients $\alpha^{(L, n)}_{j, r}$ depend only on $(L, j, n, r, m)$ and are independent of the choice of traceless symmetric $O$.*

*Proof.* Expanding the matrix units of $\mathrm{TL}_L(m)$ in the planar diagram basis, $\operatorname{Tr}_{\Delta^{(L)}_n}(P_n O_j P_n)$ is a linear combination of planar $(n, n)$-diagrams sandwiched by $p_n$ on top and bottom with a single insertion of $O$ on one strand. Since $O^T = O$, strand reversals leave $O$ unchanged. Any diagram where the $O$-strand closes into a loop vanishes ($\operatorname{Tr} O = 0$), and any diagram containing a cap or cup on top or bottom is annihilated by $p_n$. By planarity, the only surviving diagrams consist of $n$ straight through-lines with $O$ placed on the $r$-th through-line ($1 \le r \le n$), which equals $M^{(n)}_r$. $\square$

**Lemma 2 (Exact Partial-Trace Recursion).** *Define the Chebyshev ratios $\rho_k := [k]_q / [k+1]_q$ ($\rho_0 = 0$, $\rho_k = (m - \rho_{k-1})^{-1}$). Tracing out the rightmost site $n$ of $M^{(n)}_r$ yields $\operatorname{Tr}_n(M^{(n)}_r) = \sum_{s=1}^{n-1} (\Phi_n)_{r, s} M^{(n-1)}_s$, where for $k = n - 1 \ge 1$:*
$$(\Phi_n)_{r, s} = (m - 2\rho_k)\delta_{r, s} + \rho_k^2 (\Phi_k)_{r, s} \mathbf{1}_{s \le k-1} \quad (1 \le r \le k),$$
$$(\Phi_n)_{k+1, s} = -2\rho_k \delta_{s, k} - \rho_k^2 \rho_{k-1} \delta_{s, k-1}.$$

*Proof.* Substitute the Jones–Wenzl recursion $p_{k+1} = (p_k \otimes \mathbf{1}) - R_k$ with $R_k = \rho_k (p_k \otimes \mathbf{1}) e_{k,k+1} (p_k \otimes \mathbf{1})$ into $\operatorname{Tr}_{k+1}(p_{k+1} O_r p_{k+1})$.
- For $1 \le r \le k$, $O_r$ acts trivially on site $k+1$. Term 1 gives $\operatorname{Tr}_{k+1}(p_k O_r p_k \otimes \mathbf{1}) = m M^{(k)}_r$. The two cross terms give $-2\rho_k p_k \operatorname{Tr}_{k+1}(e_{k,k+1}) p_k O_r p_k = -2\rho_k M^{(k)}_r$ since $\operatorname{Tr}_{k+1}(e_{k,k+1}) = \mathbf{1}_k$. The quadratic term uses $e_{k,k+1}(A_k \otimes \mathbf{1}_{k+1})e_{k,k+1} = e_{k,k+1} \otimes \operatorname{Tr}_k(A_k)$ with $A_k = p_k O_r p_k = M^{(k)}_r$, giving $+\rho_k^2 p_k(\operatorname{Tr}_k(M^{(k)}_r) \otimes \mathbf{1}_k) p_k = \rho_k^2 \sum_{s=1}^{k-1} (\Phi_k)_{r,s} M^{(k)}_s$.
- For $r = k+1$, Term 1 vanishes ($\operatorname{Tr} O = 0$). Cross terms use $\operatorname{Tr}_{k+1}(e_{k,k+1} O_{k+1}) = O_k^T = O_k$, giving $-2\rho_k M^{(k)}_k$. The quadratic term uses $e_{k,k+1}(p_k \otimes O_{k+1}) e_{k,k+1} = e_{k,k+1} \otimes \operatorname{Tr}_k(O_k p_k)$; applying the Jones–Wenzl recursion once to $p_k$ gives $\operatorname{Tr}_k(O_k p_k) = -\rho_{k-1} M^{(k-1)}_{k-1}$, yielding $-\rho_k^2 \rho_{k-1} M^{(k)}_{k-1}$. $\square$

**Theorem 3 (Exact Polynomial-Time Formula for $\tilde{M}_{\mathrm{TL}}(j; m, L)$).**
1. *The normalized dot-operator correlation matrix $G^{(n)}_{r, r'} := \frac{\operatorname{Tr}(M^{(n)}_r M^{(n)}_{r'})}{\operatorname{Tr}(O^2) [n+1]_q}$ satisfies $G^{(1)}_{1,1} = 1/m$, $G^{(n)}_{r, r'} = \rho_n \sum_{s=1}^{n-1} (\Phi_n)_{r,s} G^{(n-1)}_{s, r'}$ for $1 \le r' \le n-1$, with $G^{(n)}_{r,n} = G^{(n)}_{n,r}$ and $G^{(n)}_{n,n} = G^{(n)}_{1,1}$.*
2. *By the multiplicity-free branching rule $\Delta^{(\ell)}_n|_{\mathrm{TL}_{\ell-1}} = \Delta^{(\ell-1)}_{n-1} \oplus \Delta^{(\ell-1)}_{n+1}$ and the isometric capping map $\iota_{\mathrm{right}} : \mathcal{V}_n \hookrightarrow \mathcal{V}_{n+1} \otimes \mathbb{C}^m_\ell$ satisfying $\iota_{\mathrm{right}}^\dagger (M^{(n+1)}_r \otimes \mathbf{1}_\ell)\iota_{\mathrm{right}} = \rho_{n+1}\operatorname{Tr}_{n+1}(M^{(n+1)}_r)$, the coefficients $\alpha^{(L, n)}_{j, r}$ obey:*
   - *Base case ($\ell = j$, right boundary):*
     $$\alpha^{(j, n)}_{j, r} = \delta_{r, n}\Big( D^{(j-1)}_{n-1} - \rho_n \rho_{n+1} D^{(j-1)}_{n+1} \Big),$$
   - *Inductive step ($\ell = j+1, \dots, L$):*
     $$\alpha^{(\ell, n)}_{j, r} = \alpha^{(\ell-1, n-1)}_{j, r}\mathbf{1}_{r \le n-1} + \rho_{n+1}\sum_{s=1}^{n+1} \alpha^{(\ell-1, n+1)}_{j, s} (\Phi_{n+1})_{s, r}.$$
3. *The exact normalized Mazur bound for any site $j$ and any traceless symmetric $O_j$ is*
   $$\tilde{M}_{\mathrm{TL}}(j; m, L) = \frac{1}{m^{L-1}} \sum_{\substack{n \equiv L \pmod 2 \\ n \ge 1}} \frac{[n+1]_q}{D^{(L)}_n} \sum_{r, r'=1}^n \alpha^{(L, n)}_{j, r} \, G^{(n)}_{r, r'} \, \alpha^{(L, n)}_{j, r'}.$$

*Verification:* In `tl_mazur_exact.py`, Theorem 3 reproduces:
- $\tilde{M}_{\mathrm{TL}}(j; m=2, L) = 1/L$ at every site $j$ for $L=2,4,6,8$ to max error $5.55 \times 10^{-16}$.
- Independent brute-force $3^L$ exact commutant projection at $m=3$ for every site $j$ at $L=2,4,6,8$ to max error $2.11 \times 10^{-15}$.

---

## 3. Boundary and Bulk Asymptotics in the Full Space

### 3.1 Exact Boundary Limit ($j = 1$)
For $j = 1$, by left-right symmetry $\alpha^{(L,n)}_{1,r} = \delta_{r,1}\big(D^{(L-1)}_{n-1} - \rho_n \rho_{n+1} D^{(L-1)}_{n+1}\big)$, and $T_n := [n+1]_q G^{(n)}_{1,1}$ obeys $T_n = [n]_q - \frac{2}{m}[n-1]_q + \left(\frac{[n-2]_q}{[n]_q}\right)^2 T_{n-2}$. For $m > 2$, as $n \to \infty$, $\tau_\infty := \lim_{n\to\infty} G^{(n)}_{1,1}$ satisfies $\tau_\infty(1 - q^{-6}) = q^{-1} - 2q^{-2}/m = (1 - q^{-2})/m$, hence $\tau_\infty = \frac{q^2}{m(m^2 - 1)}$. In the sum over $n$, $D^{(L)}_n [n+1]_q / m^L$ concentrates at dot density $v = n_*/L = \frac{q - q^{-1}}{m} = \frac{\sqrt{m^2-4}}{m}$, where $D^{(L-1)}_{n-1}/D^{(L)}_n \to q/m$, $D^{(L-1)}_{n+1}/D^{(L)}_n \to q^{-1}/m$, and $\rho_n\rho_{n+1} \to q^{-2}$. Thus
$$\lim_{L\to\infty} \tilde{M}_{\mathrm{TL}}(j=1; m, L) = m \left(\frac{q - q^{-3}}{m}\right)^2 \frac{q^2}{m(m^2 - 1)} = \frac{(q^2 - q^{-2})^2}{m^2(m^2 - 1)} = \frac{m^2 - 4}{m^2 - 1}.$$
For $m=3$, $\lim_{L\to\infty}\tilde{M}_{\mathrm{TL}}(1; 3, L) = \frac{5}{8} = 0.625$ (vs $\frac{1}{4} = 0.25$ for PF: a $2.5\times$ enhancement; at $L=240$, $\tilde{M}_{\mathrm{TL}}(1; 3, 240) = 0.625525$).

### 3.2 Bulk Asymptotic Law ($j = \xi L$, $0 < \xi < 1$)
This derivation is a scaling argument, not a proof with error control. It is compared with the exact recursion in Sec. 3.3.

In the $n \to \infty$ limit ($\rho_k \to u = q^{-1}$), indexing by distance $d = n - r \ge 0$ from the right edge and shift $\delta = r - s \ge 0$, Lemma 2 solves in closed form as a **3-band** operator:
$$F(d, 0) = q(1 - u^{2d}), \qquad F(d, 1) = -2 u^{2d+1}, \qquad F(d, 2) = -u^{2d+3}, \qquad F(d, \delta \ge 3) = 0.$$
Outside the $O(1)$ boundary layer ($d \gg 1$), $u F(d, 0) \to 1$ and $F(d, 1), F(d, 2) = O(u^{2d}) \to 0$, so the $\ell \to \ell+1$ recursion reduces to simple ballot counting $\alpha^{(\ell,n)}_r = \alpha^{(\ell-1, n-1)}_r + \alpha^{(\ell-1, n+1)}_r$. Because $n$ drifts upward at velocity $v = \frac{\sqrt{m^2-4}}{m} > 0$, after $O(1)$ steps following $\ell = j$ the wavepacket exits the boundary layer with parity-resolved absorbed weights $(A_{\mathrm{same}}, A_{\mathrm{opp}})$ (obtained by solving a decoupled tridiagonal backward equation in $d$ numerically, with $A_{\mathrm{same}} - A_{\mathrm{opp}} = v$ exact by staggered $SU(m)$ conservation, verified to $1.2 \times 10^{-14}$). Thereafter, conditioned on ending at $n_* = vL$, the dot index $r$ follows a Brownian bridge with mean $\xi n_*$ and variance $\sigma_r^2 = \xi(1-\xi)(1-v^2)L = \frac{4\xi(1-\xi)}{m^2} L$. Integrating against the exponentially decaying bulk dot-correlation matrix $G_{\mathrm{bulk}}(\Delta r)$ (with $K_{\mathrm{even}} = \sum_{k \in \mathbb{Z}} G_{\mathrm{bulk}}(2k)$, $K_{\mathrm{odd}} = \sum_{k \in \mathbb{Z}} G_{\mathrm{bulk}}(2k+1)$, satisfying $K_{\mathrm{even}} - K_{\mathrm{odd}} = \frac{1}{\sqrt{m^2-4}}$ to $10^{-15}$) yields:
$$\tilde{M}_{\mathrm{TL}}(\xi L; m, L) \simeq \frac{C_{\mathrm{TL}}(m)}{2\sqrt{\xi(1-\xi) L}}, \qquad C_{\mathrm{TL}}(m) = \frac{m^2}{\sqrt{\pi}} \Big[(A_{\mathrm{same}}^2 + A_{\mathrm{opp}}^2) K_{\mathrm{even}} + 2 A_{\mathrm{same}} A_{\mathrm{opp}} K_{\mathrm{odd}}\Big].$$

| $m$ | $C_{\mathrm{TL}}(m)$ (asymptotic argument) | $C_{\mathrm{PF}}(m)$ (Hart [2308.00738]) | Bulk ratio $C_{\mathrm{TL}}/C_{\mathrm{PF}}$ | Edge $\tilde{M}_{\mathrm{TL}}(1,\infty)$ | Edge $\tilde{M}_{\mathrm{PF}}(1,\infty)$ |
|---:|---:|---:|---:|---:|---:|
| 3 | **0.7614406332** | **0.2074499858** | **3.670478** | **0.625000** ($5/8$) | 0.250000 ($1/4$) |
| 4 | 1.4801474050 | 0.3778526092 | 3.917261 | 0.800000 ($4/5$) | 0.444444 ($4/9$) |
| 5 | 2.1763646387 | 0.5417391330 | 4.017366 | 0.875000 ($7/8$) | 0.562500 ($9/16$) |
| 6 | 2.8387400242 | 0.6957276658 | 4.080246 | 0.914286 ($32/35$) | 0.640000 ($16/25$) |

At large $m$, $C_{\mathrm{TL}}(m) \sim m/\sqrt{\pi}$ whereas $C_{\mathrm{PF}}(m) \sim \sqrt{m/\pi}$: in TL, dimer hopping requires projecting onto the entangled singlet $|s\rangle$ (overlap $1/m$ with $|aa\rangle$), shrinking the diffusive dot localization length from $\sigma_r^{\mathrm{PF}} \sim \sqrt{L/m}$ to $\sigma_r^{\mathrm{TL}} = \sqrt{L}/m$ and boosting the bulk autocorrelation prefactor by $\sim \sqrt{m}$.

### 3.3 Exact finite-size table for $m=3$ up to $L=240$
From `data_mazur.json`:

| $L$ | $\tilde{M}_{\mathrm{TL}}(1)$ (edge) | $\tilde{M}_{\mathrm{TL}}^{\mathrm{EFS}}(1)$ | $\tilde{M}_{\mathrm{TL}}(L/2)$ (bulk) | $\tilde{M}_{\mathrm{TL}}^{\mathrm{EFS}}(L/2)$ | EFS share (bulk) | $\sqrt{L}\,\tilde{M}_{\mathrm{TL}}(L/2)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.681364 | 0.582011 | 0.533027 | 0.505480 | 94.8% | 1.066054 |
| 6 | 0.656124 | 0.443076 | 0.437866 | 0.376499 | 86.0% | 1.072548 |
| 8 | 0.645829 | 0.337430 | 0.378577 | 0.285806 | 75.5% | 1.070777 |
| 10 | 0.640541 | 0.256975 | 0.335162 | 0.217558 | 64.9% | 1.059876 |
| 12 | 0.637389 | 0.195704 | 0.301165 | 0.165674 | 55.0% | 1.043268 |
| 20 | 0.631878 | 0.065831 | 0.215968 | 0.055729 | 25.8% | 0.965839 |
| 40 | 0.628273 | 0.004320 | 0.135432 | 0.003657 | 2.7% | 0.856546 |
| 80 | 0.626598 | $1.86\times 10^{-5}$ | 0.089860 | $1.58\times 10^{-5}$ | 0.02% | 0.803729 |
| 120 | 0.626058 | $8.01\times 10^{-8}$ | 0.072013 | $6.78\times 10^{-8}$ | $<10^{-6}$ | 0.788862 |
| 200 | 0.625631 | $1.49\times 10^{-12}$ | 0.054984 | $1.26\times 10^{-12}$ | $<10^{-10}$ | 0.777597 |
| 240 | 0.625525 | $6.40\times 10^{-15}$ | 0.050016 | $5.42\times 10^{-15}$ | $<10^{-13}$ | 0.774849 |
| $\infty$ | **0.625000** | 0 | **0** ($\sim L^{-1/2}$) | 0 | 0 | **0.761441** |

At $L=120$, the spatial profile $2\sqrt{\xi(1-\xi)L}\,\tilde{M}_{\mathrm{TL}}(\xi L)$ evaluates to $0.8033$ ($\xi=1/4$), $0.7951$ ($\xi=1/3$), and $0.7889$ ($\xi=1/2$), consistent with the $\frac{1}{2\sqrt{\xi(1-\xi)}}$ profile. At $L \le 10$ the EFS sector ($\lambda = L/2$, decaying as $(q/3)^L \approx 0.87268^L$) still provides $65\text{--}95\%$ of the bulk Mazur bound, which explains why extrapolating small-size data linearly in $1/L$ suggests a finite bulk value.

---

## 4. Matched Large Product-Basis Component $\mathcal{K}_{\mathrm{PF}}(\emptyset)$: Autocorrelations

### 4.1 Exact Generating Function of Entangled TL Sectors in $\mathcal{K}_{\mathrm{PF}}(\emptyset)$
For even $L = 2k$, the all-mobile empty-dot PF component $\mathcal{K}_{\mathrm{PF}}(\emptyset)$ consists of all $3$-color strings reducing to the empty stack, with dimension $D_{\mathrm{PF}}(\emptyset, 2k)$ equal to the number of length-$2k$ return walks on the $3$-regular tree (generating function $A(z) = \sum_{k=0}^\infty D_{\mathrm{PF}}(\emptyset, 2k) z^k = \frac{4}{1 + 3\sqrt{1 - 8z}}$, hence $D_{\mathrm{PF}}(\emptyset, L) \sim \frac{3\sqrt{2}}{4\sqrt{\pi}} (2\sqrt{2})^L L^{-3/2}$).

Because $\mathcal{K}_{\mathrm{PF}}(\emptyset)$ is $\mathcal{A}_{\mathrm{TL}}$-invariant, it decomposes as $\mathcal{K}_{\mathrm{PF}}(\emptyset) = \bigoplus_{\lambda=0}^{L/2} \Delta^{(L)}_{2\lambda} \otimes \mathcal{V}_{2\lambda}^{(\emptyset)}$, where $d^{(\emptyset)}_\lambda := \dim \mathcal{V}_{2\lambda}^{(\emptyset)}$ is independent of $L$ (equal to the EFS dimension of $\mathcal{K}_{\mathrm{PF}}(\emptyset, 2\lambda)$: $1, 2, 7, 29, 130, 611, 2965, 14726, \dots$). Since $\sum_{k \ge \lambda} D^{(2k)}_{2\lambda} z^k = z^\lambda C(z)^{2\lambda+1}$ with $C(z) = \frac{1-\sqrt{1-4z}}{2z}$, setting $u = z C(z)^2$ ($C(z) = 1+u$, $z = \frac{u}{(1+u)^2}$) yields the exact closed generating function
$$\sum_{\lambda=0}^\infty d^{(\emptyset)}_\lambda u^\lambda = \frac{A\big(\frac{u}{(1+u)^2}\big)}{1+u} = \frac{4}{1 + u + 3\sqrt{1 - 6u + u^2}}.$$
Its dominant branch point is $u_* = 3 - 2\sqrt{2} = (1+\sqrt{2})^{-2}$, proving
$$d^{(\emptyset)}_\lambda \sim C_\emptyset (1 + \sqrt{2})^{2\lambda} \lambda^{-3/2} \qquad (\lambda \to \infty).$$
Maximizing $D^{(L)}_{2\lambda} d^{(\emptyset)}_\lambda$ shows that the sector weight inside $\mathcal{K}_{\mathrm{PF}}(\emptyset)$ concentrates around the strictly positive entangled-dot density
$$x_*^{(\emptyset)} := \frac{2\lambda_*^{(\emptyset)}}{L} = \frac{(1+\sqrt{2}) - (\sqrt{2}-1)}{(1+\sqrt{2}) + (\sqrt{2}-1)} = \frac{1}{\sqrt{2}} \approx 0.707107,$$
while the EFS fraction decays exponentially as $\frac{d^{(\emptyset)}_{L/2}}{D_{\mathrm{PF}}(\emptyset, L)} \sim \left(\frac{1+\sqrt{2}}{2\sqrt{2}}\right)^L = (0.853553)^L$ ($17.25\%$ at $L=10$, $12.45\%$ at $L=12$, $3.41\%$ at $L=20$).

### 4.2 Exact Sector-Restricted Mazur Bound and Generic Time-Averaged Autocorrelation
Because $\mathcal{P}_\emptyset^{(L)} \in \mathcal{C}_{\mathrm{TL}}$ commutes with color-diagonal $O_j$, the partial trace over $\Delta^{(L)}_n$ inside $\mathcal{K}_{\mathrm{PF}}(\emptyset)$ uses the **exact same coefficients** $\alpha^{(L,n)}_{j,r}$ from Theorem 3, replacing only $G^{(n)}$ by the EFS-projected correlation matrix $G^{(\emptyset, n)}_{r, r'} := \frac{\operatorname{Tr}(p_n^{(\emptyset)} O_r p_n^{(\emptyset)} O_{r'})}{\operatorname{Tr}(O^2) d^{(\emptyset)}_{n/2}}$:
$$\tilde{M}_{\mathrm{TL}}\big(j \mid \mathcal{K}_{\mathrm{PF}}(\emptyset)\big) = \frac{3}{D_{\mathrm{PF}}(\emptyset, L)} \sum_{\lambda=1}^{L/2} \frac{d^{(\emptyset)}_\lambda}{D^{(L)}_{2\lambda}} \sum_{r, r'=1}^{2\lambda} \alpha^{(L, 2\lambda)}_{j, r} \, G^{(\emptyset, 2\lambda)}_{r, r'} \, \alpha^{(L, 2\lambda)}_{j, r'}.$$
Exact evaluation (`data_mazur.json`) alongside generic unitary infinite-time averages $C_j(\infty \mid \mathcal{K}_{\mathrm{PF}}(\emptyset))$ (single generic $H_{\mathrm{TL}}$ vs norm-matched positive $H_{\mathrm{PF}}$) gives:

| $L$ | $\dim \mathcal{K}_{\mathrm{PF}}(\emptyset)$ | $\tilde{M}_{\mathrm{TL}}(1\mid\emptyset)$ | (EFS / mobile) | $C_1^{\mathrm{TL}}(\infty)$ | $C_1^{\mathrm{PF}}(\infty)$ | $\tilde{M}_{\mathrm{TL}}(L/2\mid\emptyset)$ | (EFS / mobile) | $C_{L/2}^{\mathrm{TL}}(\infty)$ | $C_{L/2}^{\mathrm{PF}}(\infty)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 0.333333 | (0.3333 / 0.0000) | — | — | 0.333333 | (0.3333 / 0.0000) | — | — |
| 4 | 15 | 0.411338 | (0.3347 / 0.0766) | 0.413940 | 0.131822 | 0.198073 | (0.1908 / 0.0073) | 0.239911 | 0.066394 |
| 6 | 87 | 0.450588 | (0.2541 / 0.1965) | 0.472938 | 0.212505 | 0.174121 | (0.1564 / 0.0177) | 0.261234 | 0.073921 |
| 8 | 543 | 0.475296 | (0.1869 / 0.2884) | 0.490290 | 0.243901 | 0.159398 | (0.1248 / 0.0346) | 0.196741 | 0.113330 |
| 10 | 3543 | 0.492192 | (0.1364 / 0.3558) | 0.507632 | 0.106630 | 0.146781 | (0.0957 / 0.0511) | 0.180292 | 0.026271 |

**Comparison inside $\mathcal{K}_{\mathrm{PF}}(\emptyset)$.** The limits below are extrapolations from $L \le 10$ and a heuristic argument, not proofs.
- **Pair-Flip:** $\tilde{M}_{\mathrm{PF}}(j \mid \mathcal{K}_{\mathrm{PF}}(\emptyset)) \equiv 0$ identically for all $j$ and $L$. The finite-$L$ values of $C_j^{\mathrm{PF}}(\infty)$ above are nonzero and do not fall steadily with $L$ in these single-Hamiltonian data. For a generic ergodic Hamiltonian they are expected to vanish as $L\to\infty$.
- **Temperley–Lieb:** At the edge ($j=1$), $\tilde{M}_{\mathrm{TL}}(1\mid\emptyset)$ **increases** monotonically through $L=10$ ($0.4922$) as $G^{(\emptyset,n)}_{1,1}$ converges monotonically ($0.1667 \to 0.2391 \to 0.2541 \to 0.2602 \to 0.2636$ for $n=2,\dots,10$); substituting the saddle point $x_*^{(\emptyset)} = 1/\sqrt{2}$ gives the estimate $\tilde{M}_{\mathrm{TL}}(1\mid\emptyset) \to 3\big(\frac{1+1/\sqrt{2}}{2} - q^{-2}\frac{1-1/\sqrt{2}}{2}\big)^2 G^{(\emptyset,\infty)}_{1,1} \approx 2.0776\,G^{(\emptyset,\infty)}_{1,1} \approx 0.56\text{--}0.58$. In the bulk ($j=L/2$), $G^{(\emptyset,n)}_{\mathrm{mid},\mathrm{mid}}$ increases steadily ($0.1363 \to 0.1564 \to 0.1738 \to 0.1849$); although the constraint $Q^z = 0$ enforces exact staggered row sum $\sum_{r'} (-1)^{r-r'} G^{(\emptyset,n)}_{r,r'} = 0$, this subtracts only an $O(1/n) = O(1/L)$ background, so the local peak, integrated against the $\sigma_r = \sqrt{L/8}$ Brownian bridge, suggests an $L^{-1/2}$ bulk bound. The PF bound is $0$.

---

## 5. Quench Bipartite Entanglement Dynamics in $\mathcal{K}_{\mathrm{PF}}(\emptyset)$

### 5.1 Exact Algebraic Constraints and Haar-TL Concavity Upper Bound
Consider a unitary quench $|\psi(t)\rangle = e^{-i H_{\mathrm{TL}} t}|\psi_0\rangle$ from a uniformly sampled product state $|\psi_0\rangle = |\psi_A\rangle \otimes |\psi_B\rangle \in \mathcal{K}_{\mathrm{PF}}(\emptyset)$ across the half-chain cut $A = [1..h] \mid B = [h+1..2h]$ ($h = L/2$).

1. **Krylov-dimension bound:** Because $H_{\mathrm{TL}} \in \mathrm{TL}_L(3) \cong \bigoplus_{\lambda=0}^h M_{D^{(L)}_{2\lambda}}(\mathbb{C})$ has at most $\sum_{\lambda=0}^h D^{(L)}_{2\lambda} = \binom{L}{h} \le 2^L$ distinct eigenvalues on the entire $3^L$-dimensional Hilbert space, the cyclic Krylov trajectory $\operatorname{span}\{e^{-i H_{\mathrm{TL}} t}|\psi_0\rangle : t \in \mathbb{R}\}$ has dimension at most $\binom{L}{h} \sim \sqrt{\frac{2}{\pi L}} 2^L$, exponentially smaller than $\dim \mathcal{K}_{\mathrm{PF}}(\emptyset) \sim (2\sqrt{2})^L L^{-3/2}$.
2. **Exact Haar-TL concavity upper bound & $\mathrm{TL}_h$-block structure:** To separate the sector structure from localization or integrability inside $\Delta^{(L)}_{2\lambda}$, consider the **maximum-scrambling** bond-algebra unitary ensemble $U = \bigoplus_{\lambda=0}^h (U_\lambda \otimes \mathbf{1}_{\mathcal{V}_{2\lambda}}) \in \mathcal{U}(\mathrm{TL}_L(3))$ with independent Haar-random $U_\lambda \in U(D^{(L)}_{2\lambda})$. By concavity of von Neumann entropy,
   $$\mathbb{E}_{U \in \mathcal{U}(\mathrm{TL}_L)}\!\big[S_1(\rho_A(U|\psi_0\rangle))\big] \;\le\; S_1\!\big(\operatorname{Tr}_B \rho_{\mathrm{Haar\text{-}TL}}(|\psi_0\rangle)\big) \;\le\; H(\{p_\lambda\}) + \sum_{\lambda=0}^h p_\lambda S_1(\rho_A^{(\lambda)}),$$
   where $\rho_{\mathrm{Haar\text{-}TL}}(|\psi_0\rangle) = \bigoplus_\lambda p_\lambda \big(\frac{\mathbf{1}_{\Delta^{(L)}_{2\lambda}}}{D^{(L)}_{2\lambda}} \otimes \hat{\sigma}_\lambda(|\psi_0\rangle)\big)$, $p_\lambda = \|P_{2\lambda}|\psi_0\rangle\|^2$, and $\hat{\sigma}_\lambda = \frac{1}{p_\lambda}\operatorname{Tr}_{\Delta^{(L)}_{2\lambda}}(P_{2\lambda}|\psi_0\rangle\langle\psi_0|P_{2\lambda})$. Because $\rho^{(\lambda)}_{AB}$ commutes with $\mathrm{TL}_h(3) \otimes \mathrm{TL}_h(3)$, its half-chain reduction is **exactly $\mathrm{TL}_h(3)$-block-diagonal**:
   $$\rho_A^{(\lambda)} = \bigoplus_{a} q_\lambda(a)\left(\frac{\mathbf{1}_{\Delta^{(h)}_a}}{D^{(h)}_a} \otimes \tau_{\lambda, a}(|\psi_0\rangle)\right), \qquad q_\lambda(a) = \frac{D^{(h)}_a}{D^{(L)}_{2\lambda}} \sum_{\substack{b \equiv a + 2\lambda \pmod 2 \\ |a-2\lambda| \le b \le \min(h, a+2\lambda)}} D^{(h)}_b,$$
   giving the exact decomposition
   $$S_1(\rho_A^{(\lambda)}) = H(q_\lambda) + \sum_{a} q_\lambda(a) \ln D^{(h)}_a + \sum_{a} q_\lambda(a) S_1\!\big(\tau_{\lambda, a}(|\psi_0\rangle)\big).$$
3. **Asymptotic link-state entropy density.** This is one contribution to the entropy and does not bound the total by itself. Averaging over uniform $|\psi_0\rangle \in \mathcal{K}_{\mathrm{PF}}(\emptyset)$ weights $\lambda$ by $\bar{p}_\lambda = D^{(L)}_{2\lambda} d^{(\emptyset)}_\lambda / D_{\mathrm{PF}}(\emptyset, L)$, which concentrates at $2\lambda_*^{(\emptyset)}/L = 1/\sqrt{2}$, where $q_\lambda(a)$ concentrates at $a_* / h = 1/\sqrt{2}$ (with $c = O(1)$ crossing arches, suppressed as $(3 - 2\sqrt{2})^{2c}$). Thus the link-state entropy density converges to
   $$s_{\mathrm{link}}^{(\emptyset)} := \lim_{L\to\infty} \frac{1}{h}\sum_\lambda \bar{p}_\lambda \sum_a q_\lambda(a) \ln D^{(h)}_a = H_2\!\left(\frac{2 + \sqrt{2}}{4}\right) = \ln(2\sqrt{2}) - \frac{1}{\sqrt{2}}\ln(1+\sqrt{2}) = \mathbf{0.416496},$$
   less than $40.1\%$ of the PF Page entropy density $s_{\mathrm{PF}} = \ln(2\sqrt{2}) = \mathbf{1.039721}$ (and far below the staggered-$SU(3)$ Page density $\ln 3 = \mathbf{1.098612}$). The remaining commutant contribution is not bounded analytically here. For the sizes studied, the commutant state $\hat{\sigma}_\lambda(|\psi_0\rangle)$ has low entropy, $\langle S_1(\hat{\sigma}_\lambda)\rangle/h \le 0.19$ through $L=10$, and this value still grows with $L$.

### 5.2 Numerical Comparison ($L=4\dots 10$ ED & Haar-TL; $L=12$ Sparse Krylov)
All values below are reproduced by `quench_entanglement.py` (`data_quench.json`) for uniformly sampled product states $|\psi_0\rangle \in \mathcal{K}_{\mathrm{PF}}(\emptyset)$, expressed as half-chain von Neumann entropy per half-chain site $s := S_1(L/2) / h$ ($h = L/2$):

#### Table A: Exact link-state entropy density & EFS fraction in $\mathcal{K}_{\mathrm{PF}}(\emptyset)$ ($L = 4 \dots 100$)
| $L$ | $h=L/2$ | $\dim \mathcal{K}_{\mathrm{PF}}(\emptyset)$ | $d_{\mathrm{EFS}} = d^{(\emptyset)}_{L/2}$ | EFS fraction | $\langle \ln D^{(h)}_a\rangle / h$ | $\langle H(q_\lambda)\rangle / h$ | $H(\bar{p}_\lambda) / h$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2 | 15 | 7 | 0.46667 | 0.000000 | 0.173513 | 0.495418 |
| 6 | 3 | 87 | 29 | 0.33333 | 0.079672 | 0.143734 | 0.407553 |
| 8 | 4 | 543 | 130 | 0.23941 | 0.118828 | 0.150059 | 0.347041 |
| 10 | 5 | 3,543 | 611 | 0.17245 | 0.155025 | 0.139509 | 0.302800 |
| 12 | 6 | 23,823 | 2,965 | 0.12446 | 0.180637 | 0.134669 | 0.269061 |
| 20 | 10 | 57,959,535 | 1,978,582 | 0.03414 | 0.247342 | 0.110202 | 0.188397 |
| 40 | 20 | $2.84\times 10^{16}$ | $3.95\times 10^{13}$ | 0.00139 | 0.314500 | 0.074955 | 0.111663 |
| 100 | 50 | $1.11\times 10^{43}$ | $1.11\times 10^{36}$ | $1.0\times 10^{-7}$ | 0.367061 | 0.039617 | 0.053758 |
| $\infty$ | $\infty$ | $\sim (2\sqrt{2})^L L^{-3/2}$ | $\sim (1+\sqrt{2})^L L^{-3/2}$ | 0 | **0.416496** | 0 | 0 |

#### Table B: Late-time quench entanglement density $S_1(L/2, \infty)/h$ and exact Haar-TL benchmarks ($L=4\dots 12$)
| $L$ ($h$) | Haar($\mathcal{K}_{\mathrm{PF}}$) $S_1/h$ | PF pos. $S_1/h$ | TL pos. $S_1/h$ | Ratio TL/PF (pos.) | TL unif. ($J_j=1$) $S_1/h$ | Haar-TL $S_1/h$ | Exact Concavity UB $S_1(\operatorname{Tr}_B\rho_{\mathrm{Haar\text{-}TL}})/h$ | $\langle S_1(\hat{\sigma}_\lambda)\rangle/h$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 (2) | 0.7965 | $0.6649 \pm 0.0142$ | $0.6290 \pm 0.0277$ | 0.9459 | $0.6288 \pm 0.0325$ | $0.6648 \pm 0.0195$ | $0.8010 \pm 0.0028$ | $0.0582 \pm 0.0184$ |
| 6 (3) | 0.8657 | $0.7029 \pm 0.0105$ | $0.5868 \pm 0.0077$ | 0.8349 | $0.5773 \pm 0.0065$ | $0.6171 \pm 0.0051$ | $0.7389 \pm 0.0063$ | $0.0990 \pm 0.0069$ |
| 8 (4) | 0.9069 | $0.7949 \pm 0.0129$ | $0.5444 \pm 0.0069$ | 0.6849 | $0.5674 \pm 0.0049$ | $0.5883 \pm 0.0044$ | $0.7068 \pm 0.0069$ | $0.1304 \pm 0.0058$ |
| 10 (5) | 0.9329 | $0.8483 \pm 0.0153$ | $0.5252 \pm 0.0156$ | **0.6191** | $0.5589 \pm 0.0082$ | $0.5779 \pm 0.0067$ | $0.6847 \pm 0.0096$ | $0.1503 \pm 0.0078$ |
| 12 (6)* | 0.9542 | $0.8666 \pm 0.0335$ | $0.5155 \pm 0.0393$ | **0.5948** | — | — | — | — |
| $\infty$ | 1.0397 ($\ln 2\sqrt{2}$) | — | open | open | open | open | — | — |

*\*At $L=12$ ($\dim=23{,}823$, sparse Krylov evolution from $6$ uniform product states), values shown are at $t=150$: in `positive` mode, TL saturates rapidly by $t=20$ ($S_{\mathrm{TL}} = 2.441 \to 3.073 \to 3.074 \to 3.093$ at $t = 5, 20, 80, 150$), whereas PF continues growing toward the Haar value $5.725$ ($S_{\mathrm{PF}} = 2.159 \to 3.777 \to 4.907 \to 5.200$ at $t=5, 20, 80, 150$, ratio $S_{\mathrm{TL}}/S_{\mathrm{PF}} = 1.130 \to 0.814 \to 0.626 \to 0.595$). In `zero_mean` ($T=\infty$) mode at $L=12$, the TL value is also lower: $S_{\mathrm{PF}}(150) = 3.654 \pm 0.370$ ($s=0.609$) vs $S_{\mathrm{TL}}(150) = 2.381 \pm 0.176$ ($s=0.397$), ratio $0.6515$. By contrast, a non-fragmented staggered-$SU(3)$ control ($H = \sum J_j e_{j,j+1} + \sum K_j \mathrm{SWAP}_{j,j+2}$) in $Q^a=0$ (`su3_control_L4_L6` in `data_quench.json`) gives $S_1/h = 0.7482 \pm 0.0160$ ($L=4$, $\dim=15$) and $0.8346 \pm 0.0072$ ($L=6$, $\dim=93$).*

#### Reading of the entanglement data
1. **Early and late times.** For $t \le 5$ the two models show similar entropy growth. At $L=12$ the TL entropy stops growing by $t \approx 20$ at $S_{\mathrm{TL}}/h \approx 0.52$, while the PF entropy is still growing at $t = 150$.
2. **Uniform and Haar-random TL dynamics.** Uniform $J_j \equiv 1$ ($0.5589 \pm 0.0082$ at $L=10$) and Haar-random unitaries in the bond algebra ($0.5779 \pm 0.0067$ at $L=10$, concavity upper bound $0.6847 \pm 0.0096$) give similarly low values. At these sizes the reduction is therefore not specific to one disorder realization or to the integrable point.
3. **Limits.** The trend in $L$ is not settled by sizes up to 12: from $L=8$ to $L=12$ the TL entropy density changes by amounts comparable with the statistical errors. An upper bound below $\ln(2\sqrt{2})$ for $L \to \infty$ is not proved.

---

## 6. Reproduction and Scope

- `tl_mazur_exact.py` writes `data_mazur.json` (about 35 s on 2 CPU threads).
- `quench_entanglement.py` writes `data_quench.json` (about 4 min on 2 CPU threads).

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 tl_mazur_exact.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 quench_entanglement.py
```

**Scope**
- The full-space recursion holds for all $L$, all sites $j$, all $m \ge 2$ and all traceless symmetric single-site operators. It was evaluated through $L=240$ at $m=3$.
- The bulk constant $C_{\mathrm{TL}}(m)$ comes from an asymptotic argument with numerically solved weights.
- The Mazur bound is a lower bound for a fixed Hamiltonian. Localization or extra conserved quantities could make the actual long-time value larger.
- The bounds inside $\mathcal{K}_{\mathrm{PF}}(\emptyset)$ are exact through $L=10$. Their large-$L$ behaviour is a heuristic extrapolation.
- The entanglement data cover $L=4$ to $10$ (exact diagonalization) and $L=12$ (Krylov evolution of 6 states up to $t=150$). The behaviour of the entropy density for $L \to \infty$ is open.

## References
- [2108.10324] S. Moudgalya, O. I. Motrunich, *Hilbert Space Fragmentation and Commutant Algebras*, Phys. Rev. X 12, 011050 (2022).
- [2109.00548] S. Moudgalya, B. A. Bernevig, N. Regnault, *Quantum Many-Body Scars and Hilbert Space Fragmentation: A Review of Exact Results*, Rep. Prog. Phys. 85, 086501 (2022).
- [2305.06918] Y. Li, P. Sala, F. Pollmann, *Hilbert Space Fragmentation in Open Quantum Systems*, Phys. Rev. Research 5, 043239 (2023).
- [2308.00738] O. Hart, *Exact Mazur bounds in the pair-flip model and beyond*, SciPost Phys. Core 7, 040 (2024).
- [2406.08567] Y. Li, F. Pollmann, N. Read, P. Sala, *Highly entangled stationary states from strong symmetries*, Phys. Rev. X 15, 011068 (2025).
- [2604.05218] Z. Zhou, T.-H. Yang, B.-T. Chen, *Quantum Hilbert Space Fragmentation and Entangled Frozen States*, arXiv:2604.05218.
- [2604.06461] Y. Han, O. Hart, A. Khudorozhkov, R. Nandkishore, *Quantum Fragmentation*, arXiv:2604.06461.
- [2610.20724] S. Gopalakrishnan, R. Vasseur, *Long-lived local coherences at high temperature from frozen domain walls*, arXiv:2610.20724. It uses a Mazur bound from quantum-group symmetry for transverse correlators in spin-1/2 Temperley–Lieb chains, which is a different observable and model.

# PPT Bound Entanglement Without Hidden Nonlocality Under Arbitrary Single-Copy Local Filtering

## Main Result

**Theorem.** Define the $2\times 4$ operator on $\mathbb{C}^2\otimes\mathbb{C}^4 = \mathbb{C}^2\otimes(\mathbb{C}^2\otimes\mathbb{C}^2)$ by
$$\tau_x := \frac{\sqrt{3}}{2}(\mathbb{I}_2\otimes\sigma_x) + \frac{1}{2}(\sigma_y\otimes\sigma_y), \qquad \tau_y := \frac{\sqrt{3}}{2}(\mathbb{I}_2\otimes\sigma_y) + \frac{1}{2}(\sigma_y\otimes\sigma_x), \qquad \tau_z := \sigma_z\otimes\mathbb{I}_2,$$
$$S_\tau := \sigma_x\otimes\tau_x + \sigma_y\otimes\tau_y + \sigma_z\otimes\tau_z, \qquad \rho_{2O} := \frac{1}{8}\!\left(\mathbb{I}_8 - \frac{1}{2}S_\tau\right),$$
$$\rho_{95} := \frac{19}{20}\rho_{2O} + \frac{1}{20}\frac{\mathbb{I}_8}{8} = \frac{1}{8}\!\left(\mathbb{I}_8 - \frac{19}{40}S_\tau\right).$$
Then $\rho_{95}$ is a valid finite-dimensional bipartite density matrix satisfying:
1. **Strict positivity & marginals:** $\rho_{95} = \rho_{95}^\dagger$, $\mathrm{Tr}\,\rho_{95} = 1$, exact eigenvalues $\{(1/160)^3, (1/8)^2, (39/160)^3\} > 0$, purity $\mathrm{Tr}\,\rho_{95}^2 = 2683/12800$, and maximally mixed marginals $\mathrm{Tr}_B\,\rho_{95} = \mathbb{I}_2/2$, $\mathrm{Tr}_A\,\rho_{95} = \mathbb{I}_4/4$.
2. **Positive partial transpose (PPT):** $\rho_{95}^{T_B} > 0$, with the exact same spectrum $\{(1/160)^3, (1/8)^2, (39/160)^3\}$.
3. **Entanglement (hence PPT bound entanglement):** The operator $W_{2O} := \mathbb{I}_8 + \frac{1}{\sqrt{2}}S_\tau$ is an entanglement witness ($\bra{a,b}W_{2O}\ket{a,b} \ge 0$ for all product vectors $\ket{a}\otimes\ket{b}$) satisfying $\mathrm{Tr}(W_{2O}\rho_{95}) = 1 - \frac{57\sqrt{2}}{80} \approx -0.007627 < 0$.
4. **No hidden nonlocality (for all single-copy local filters and all finite collections of local POVMs):** For *every* pair of linear filters $F_A:\mathbb{C}^2\to\mathbb{C}^{d_A}$ and $F_B:\mathbb{C}^4\to\mathbb{C}^{d_B}$ (including identity and dimension-increasing filters) with nonzero success probability $p_{\mathrm{succ}} = \mathrm{Tr}\!\big((F_A\otimes F_B)\rho_{95}(F_A^\dagger\otimes F_B^\dagger)\big) > 0$, the normalized post-filter state
$$\rho' = \frac{(F_A\otimes F_B)\rho_{95}(F_A^\dagger\otimes F_B^\dagger)}{p_{\mathrm{succ}}}$$
is Bell-local for all finite collections of local POVMs on Alice's and Bob's systems (in fact, it is unsteerable from Alice to Bob for all POVMs).

This answers PC-003112 in the **affirmative** with a completely rigorous, computer-verified, zero-trust proof. Every algebraic claim about $\rho_{95}$ and its $48$-fold symmetry group is verified exactly in SymPy (`rho95_exact.py`); the biased qubit POVM simulation theorem (Lemma 4) is verified in $28$-digit outward-rounded interval arithmetic (`mpmath.iv`, `lemma4_iv.py`; and all 12 pairs also passed at $35$-digit precision); both polyhedra $D_p$ and $D_{46}$ and all inscribed spheroids are verified in $35$–$40$-digit `mpmath` (`polyhedra.py`); the covering of the entire filter space is verified in $40$-digit `mpmath` (`geometry.py`); and every vertex local hidden state (LHS) certificate is verified directly against exact residuals using exact $2^{m-1}$-flip absorption and Gurvits–Barnum Theorem 1 (`cert_core.py`, `verify_all.py`).

*(Context: We also checked the $2\times 4$ state of Tendick, Kampermann, and Bruß, arXiv:1904.07899, noting Eq. (A2) omits a $1/8$ prefactor on the sum; the newly constructed $2O$-symmetric state $\rho_{95}$ has substantially cleaner exact structure and stronger symmetry than the TKB $2\times 4$ state.)*

---

## 1. Properties and Exact 48-Fold $O_h$ Symmetry of $\rho_{95}$

All identities below are checked symbolically in `submission/PC-003112/rho95_exact.py`.

1. **Spin-$3/2$ origin and algebra of $\tau_j$.** In terms of the standard $4$-dimensional spin-$3/2$ generators $(J_x, J_y, J_z)$, $\tau_j = \frac{13}{6}J_j - \frac{2}{3}J_j^3$ for $j\in\{x,y,z\}$. Each $\tau_j$ is Hermitian, traceless, and satisfies $\tau_j^2 = \mathbb{I}_4$. Their anticommutators are
$$A_{xy} := \{\tau_x,\tau_y\} = \sqrt{3}(\sigma_y\otimes\mathbb{I}_2), \qquad A_{yz} := \{\tau_y,\tau_z\} = \sqrt{3}(\sigma_z\otimes\sigma_y), \qquad A_{zx} := \{\tau_z,\tau_x\} = \sqrt{3}(\sigma_z\otimes\sigma_x),$$
which satisfy $A_{ij}^2 = 3\mathbb{I}_4$ and $\{A_{ij}, A_{jk}\} = 0$ for distinct pairs. Consequently, for any unit vector $\vec r = (r_x, r_y, r_z)\in S^2$,
$$(\vec r\cdot\vec\tau)^2 = \mathbb{I}_4 + (r_x r_y A_{xy} + r_y r_z A_{yz} + r_z r_x A_{zx}),$$
where the parenthesized operator squares to $3(r_x^2 r_y^2 + r_y^2 r_z^2 + r_z^2 r_x^2)\mathbb{I}_4 \le \mathbb{I}_4$ (since $(r_x^2+r_y^2+r_z^2)^2 \ge 3(r_x^2r_y^2+r_y^2r_z^2+r_z^2r_x^2)$). Therefore
$$\|\vec r\cdot\vec\tau\|_{\mathrm{op}} \le \sqrt{2} \qquad \forall\,\vec r\in S^2.$$

2. **Exact spectrum and marginals.** SymPy verifies $S_\tau^3 = 4S_\tau$, $\mathrm{Tr}\,S_\tau = 0$, and $\mathrm{Tr}\,S_\tau^2 = 24$. Hence the eigenvalues of $S_\tau$ lie in $\{-2, 0, +2\}$ with multiplicities $m(-2) + m(0) + m(2) = 8$, $2m(2) - 2m(-2) = 0$, and $4(m(2)+m(-2)) = 24$, yielding $\{-2^3, 0^2, +2^3\}$. Thus $\rho_{2O}$ has eigenvalues $\{0^3, (1/8)^2, (1/4)^3\} \ge 0$, and $\rho_{95}$ has eigenvalues $\{(1/160)^3, (1/8)^2, (39/160)^3\} > 0$. Both are real symmetric with unit trace and maximally mixed marginals ($\mathbb{I}_2/2$, $\mathbb{I}_4/4$) since $\mathrm{Tr}\,\sigma_j = \mathrm{Tr}\,\tau_j = 0$.

3. **Exact PPT proof.** Since $\tau_x^T = \tau_x$, $\tau_y^T = -\tau_y$, $\tau_z^T = \tau_z$, and $\sigma_y\sigma_j\sigma_y = -\sigma_j$ for $j\in\{x,z\}$ while $\sigma_y(-\sigma_y)\sigma_y = -\sigma_y$, we obtain
$$(\sigma_y\otimes\mathbb{I}_4)\rho_{95}^{T_B}(\sigma_y\otimes\mathbb{I}_4) = \frac{1}{8}\!\left(\mathbb{I}_8 + \frac{19}{40}S_\tau\right) > 0,$$
with the exact same positive spectrum $\{(1/160)^3, (1/8)^2, (39/160)^3\}$.

4. **Exact entanglement proof.** For any unit product vector $\ket{a}\otimes\ket{b}\in\mathbb{C}^2\otimes\mathbb{C}^4$, writing $\ket{a}\bra{a} = \frac{1}{2}(\mathbb{I}_2 + \vec r\cdot\vec\sigma)$ with $\vec r\in S^2$,
$$\bra{a,b}W_{2O}\ket{a,b} = 1 + \frac{1}{\sqrt{2}}\bra{b}\vec r\cdot\vec\tau\ket{b} \ge 1 - \frac{1}{\sqrt{2}}\|\vec r\cdot\vec\tau\|_{\mathrm{op}} \ge 0.$$
Hence $\mathrm{Tr}(W_{2O}\sigma) \ge 0$ for every separable state $\sigma$. Yet
$$\mathrm{Tr}(W_{2O}\rho_{95}) = 1 - \frac{19}{320\sqrt{2}}\mathrm{Tr}(S_\tau^2) = 1 - \frac{57\sqrt{2}}{80} < 0,$$
since $(57)^2\cdot 2 = 6498 > 6400 = 80^2$. Thus $\rho_{95}$ is entangled and PPT (hence bound entangled).

5. **Exact $48$-fold $O_h$ symmetry.** Let $V:\mathbb{C}^4\to(\mathbb{C}^2)^{\otimes 3}$ be the $\mathrm{Sym}^3(\mathbb{C}^2)$ isometry satisfying $V^\dagger(\frac{1}{2}\sum_{\ell=1}^3 \sigma_j^{(\ell)})V = J_j$. For any $U\in SU(2)$, letting $U_B := V^\dagger U^{\otimes 3} V\in U(4)$ gives $U_B J_j U_B^\dagger = \sum_k R(U)_{jk} J_k$, and since $\tau_j$ is a rotation-covariant polynomial in $J_j$, $(U\otimes U_B)S_\tau(U^\dagger\otimes U_B^\dagger)$ preserves $S_\tau$ whenever $R(U)$ is a signed permutation (i.e., lies in the chiral octahedral group $O$ of order $24$). In particular, SymPy explicitly verifies invariance of $S_\tau$ (and hence $\rho_{95}$) under:
   - $U_z^A = \mathrm{diag}\!\left(\frac{1-i}{\sqrt{2}}, \frac{1+i}{\sqrt{2}}\right)$ (acting on the Pauli basis as $\sigma_x\mapsto\sigma_y, \sigma_y\mapsto -\sigma_x, \sigma_z\mapsto\sigma_z$, i.e., Bloch vector $(r_x,r_y,r_z)\mapsto(-r_y,r_x,r_z)$) paired with $U_z^B = V^\dagger (U_z^A)^{\otimes 3} V$,
   - $U_c^A = \frac{1}{2}(\mathbb{I}_2 - i(\sigma_x+\sigma_y+\sigma_z))$ (acting as $\sigma_x\mapsto\sigma_y\mapsto\sigma_z\mapsto\sigma_x$, i.e., $(r_x,r_y,r_z)\mapsto(r_z,r_x,r_y)$) paired with $U_c^B = V^\dagger (U_c^A)^{\otimes 3} V$,
   - Complex conjugation $M\mapsto M^*$ (since $S_\tau^* = S_\tau$, flipping $y\mapsto -y$ on Alice's Bloch vector: $\sigma_x^*=\sigma_x, \sigma_y^*=-\sigma_y, \sigma_z^*=\sigma_z$).
   Direct group closure in `rho95_exact.py` confirms these three generators yield all $48$ signed permutation matrices ($O_h$).

---

## 2. Reduction to A→B POVM-Unsteerability on the Cholesky Wedge

**Lemma 1 (Reduction to normalized qubit filters; cf. Hirsch et al., arXiv:1606.02215 Thm. 1; Bowles et al., arXiv:1510.06721 Lemma 1).** *If for every nonzero $F_A:\mathbb{C}^2\to\mathbb{C}^2$ of the form*
$$F_A(z, r) = \begin{pmatrix} 1 & z \\ 0 & r \end{pmatrix}, \qquad z = x - iy, \quad r\in[0,1], \quad 0\le y\le x, \quad (x+1)^2 + y^2 \le 2 - r^2,$$
*the unnormalized operator $M(z, r) := (F_A(z,r)\otimes\mathbb{I}_4)\rho_{95}(F_A(z,r)^\dagger\otimes\mathbb{I}_4)$ admits an Alice-to-Bob LHS model for all finite qubit POVMs (i.e., $\mathrm{Tr}_A[(E_a\otimes\mathbb{I}_4)M(z,r)] = \int p(a|E,\lambda)\sigma_\lambda\,d\lambda$ with $\sigma_\lambda\ge 0$), then $\rho_{95}$ has no hidden nonlocality under arbitrary linear filters $F_A:\mathbb{C}^2\to\mathbb{C}^{d_A}$, $F_B:\mathbb{C}^4\to\mathbb{C}^{d_B}$ with nonzero success probability and arbitrary finite collections of local POVMs.*

*Proof.* Take any $F_A:\mathbb{C}^2\to\mathbb{C}^{d_A}$ and $F_B:\mathbb{C}^4\to\mathbb{C}^{d_B}$ with $p_{\mathrm{succ}} > 0$ (hence $F_A\ne 0, F_B\ne 0$).
1. **Bob's filter:** If $\tilde\rho := (F_A\otimes\mathbb{I}_4)\rho_{95}(F_A^\dagger\otimes\mathbb{I}_4)$ admits an A→B POVM-LHS decomposition $\mathrm{Tr}_A[(M_{a|x}\otimes\mathbb{I}_4)\tilde\rho] = \int p_A(a|x,\lambda)\sigma_\lambda\,d\lambda$ with $\sigma_\lambda\ge 0$, then for any local POVMs $\{M_{a|x}\}$ on $\mathbb{C}^{d_A}$ and $\{N_{b|y}\}$ on $\mathbb{C}^{d_B}$,
$$\mathrm{Tr}\!\big[(M_{a|x}\otimes N_{b|y})\rho'\big] = \frac{1}{p_{\mathrm{succ}}}\int p_A(a|x,\lambda)\,\mathrm{Tr}(N_{b|y} F_B\sigma_\lambda F_B^\dagger)\,d\lambda.$$
Setting $\tilde\sigma_\lambda := F_B\sigma_\lambda F_B^\dagger \ge 0$, $\pi(\lambda) := \mathrm{Tr}(\tilde\sigma_\lambda)/p_{\mathrm{succ}} \ge 0$ (which integrates to $1$ since $\sum_a p_A(a|x,\lambda)=1$ and $\sum_b N_{b|y}=\mathbb{I}_{d_B}$), and $p_B(b|y,\lambda) := \mathrm{Tr}(N_{b|y}\tilde\sigma_\lambda)/\mathrm{Tr}(\tilde\sigma_\lambda)$ for $\mathrm{Tr}(\tilde\sigma_\lambda) > 0$ yields an exact LHV model for $\rho'$ (the same argument as Lemma 1 of arXiv:1510.06721 / Theorem 1 of arXiv:1606.02215).
2. **Dimension-increasing / unitary reduction on Alice:** By singular value decomposition, $F_A = U_A D V_A^\dagger$ where $U_A:\mathbb{C}^2\to\mathbb{C}^{d_A}$ is an isometry ($U_A^\dagger U_A = \mathbb{I}_2$; if $d_A = 1$ or $\mathrm{rank}(F_A)=1$, then $(F_A\otimes\mathbb{I}_4)\rho_{95}(F_A^\dagger\otimes\mathbb{I}_4)$ is a product state, hence trivially A→B POVM-LHS). Pulling back any POVM $\{M_{a|x}\}$ on $\mathbb{C}^{d_A}$ to $\{U_A^\dagger M_{a|x} U_A\}$ on $\mathbb{C}^2$ gives a valid qubit POVM, so we may assume $F_A:\mathbb{C}^2\to\mathbb{C}^2$ is full rank (and scalar factors cancel upon normalization).
3. **$O_h$ symmetry reduction:** Write the positive operator $F_A^\dagger F_A = c(\mathbb{I}_2 + \vec w\cdot\vec\sigma)$ with $c > 0$ and $\|\vec w\| \le 1$. Since A→B POVM-unsteerability is invariant under local unitaries $(U_A\otimes U_B)(\cdot)(U_A^\dagger\otimes U_B^\dagger)$ and under complex conjugation $M\mapsto M^*$ (conjugating Alice's POVM effects $E_a\mapsto E_a^*$ and Bob's hidden states $\sigma_\lambda\mapsto\sigma_\lambda^*$ preserves positivity and POVM validity), the $48$-fold $O_h$ symmetry of $\rho_{95}$ lets us map $\vec w$ into the fundamental chamber
$$\mathcal{C}_T := \big\{\vec w = (w_x, w_y, w_z)\in\mathbb{R}^3 : 0 \le w_y \le w_x \le w_z, \;\|\vec w\| \le 1\big\}.$$
4. **Exact Cholesky parameterization:** Since $w_z \ge 0$, we have $1 + w_z \ge 1 > 0$. Define
$$z := x - iy := \frac{w_x - i w_y}{1 + w_z}, \qquad r := \frac{\sqrt{1 - \|\vec w\|^2}}{1 + w_z}.$$
A direct check shows
$$F_A(z,r)^\dagger F_A(z,r) = \begin{pmatrix} 1 & z \\ \bar z & |z|^2 + r^2 \end{pmatrix} = \frac{1}{1+w_z}\begin{pmatrix} 1+w_z & w_x-iw_y \\ w_x+iw_y & 1-w_z \end{pmatrix} = \frac{1}{c(1+w_z)} F_A^\dagger F_A.$$
Thus $F_A = \sqrt{c(1+w_z)}\,W F_A(z,r)$ for some unitary $W\in U(2)$, which cancels on Alice's POVMs. For the domain bounds: $0 \le w_y \le w_x$ gives $0 \le y \le x$; $0 \le w_z \le \|\vec w\| \le 1$ gives $r^2 \le \frac{1-w_z^2}{(1+w_z)^2} = \frac{1-w_z}{1+w_z} \le 1$, so $r\in[0,1]$; and $w_x \le w_z$ gives $x(1+w_z) \le w_z \implies w_z(1-x) \ge x$. Since $w_x \le w_z \le 1$, we have $x \le \frac{1}{2} < 1$, so $w_z \ge \frac{x}{1-x}$, and therefore
$$x^2 + y^2 + r^2 = |z|^2 + r^2 = \frac{1-w_z}{1+w_z} = \frac{2}{1+w_z} - 1 \le 2(1-x) - 1 = 1 - 2x \iff (x+1)^2 + y^2 \le 2 - r^2.$$
Note that $r = 0$ gives the rank-$1$ product state $|0\rangle\langle 0|\otimes A(z)$, which is trivially A→B POVM-LHS (and is also included in the $r\in[0, 0.080]$ slice below). $\square$

---

## 3. Analytic Reduction Lemmas

Write $\rho_{95}$ in $4\times 4$ block form $\rho_{95} = \begin{pmatrix} A & C \\ C^\dagger & B \end{pmatrix}$ and let $A(z) := A + z C^\dagger + \bar z C + |z|^2 B$. Then
$$M(z, r) = (F_A(z,r)\otimes\mathbb{I}_4)\rho_{95}(F_A(z,r)^\dagger\otimes\mathbb{I}_4) = \begin{pmatrix} A(z) & r(C + zB) \\ r(C^\dagger + \bar z B) & r^2 B \end{pmatrix}.$$

### Lemma 2 (Triangle Operator-Convexity and Geometric Slice Decomposition)
Let $\Delta = \mathrm{conv}\{z_1, z_2, z_3\}\subset\mathbb{C}$ be a triangle with diameter $h := \max_{k<\ell}|z_k - z_\ell|$, and let $0 < r_{\min} \le r_0 \le 1$ with $\alpha := r_0/r_{\min}$. Suppose each vertex $v\in\{1,2,3\}$ has $h_v \ge h$ and $A_0(z_v, h_v) := A(z_v) - \frac{h_v^2}{3}B \ge 0$, and define
$$M_{\mathrm{geom}}(z_v, r_0, h_v, \alpha) := \begin{pmatrix} A(z_v) - \frac{h_v^2}{3}B & r_0(C + z_v B) \\ r_0(C^\dagger + \bar z_v B) & \frac{r_0^2}{\alpha}B \end{pmatrix}.$$
If $M_{\mathrm{geom}}(z_v, r_0, h_v, \alpha)$ is A→B POVM-LHS for each $v\in\{1,2,3\}$, then $M(z, r)$ is A→B POVM-LHS for **every** $z\in\Delta$ and **every** $r\in[r_{\min}, r_0]$.

*Proof.* Write $z = \sum_{v=1}^3 \lambda_v z_v$ with $\lambda_v \ge 0, \sum_v \lambda_v = 1$. Since $B \ge 0$ and
$$V(\lambda) := \sum_{v=1}^3 \lambda_v |z_v|^2 - |z|^2 = \sum_{1\le u<v\le 3}\lambda_u\lambda_v |z_u - z_v|^2 \le \frac{h^2}{2}\!\left(1 - \sum_{v=1}^3 \lambda_v^2\right) \le \frac{h^2}{3}$$
(by Cauchy–Schwarz $(\sum_v \lambda_v)^2 \le 3\sum_v \lambda_v^2$), we have
$$A(z) = \sum_{v=1}^3 \lambda_v A_0(z_v, h_v) + \sum_{v=1}^3 \lambda_v \frac{h_v^2 - h^2}{3}B + \left(\frac{h^2}{3} - V(\lambda)\right)B.$$
Setting $s := r/r_0 \in [1/\alpha, 1]$, we obtain the exact identity
$$M(z, r) = s \sum_{v=1}^3 \lambda_v M_{\mathrm{geom}}(z_v, r_0, h_v, \alpha) + \begin{pmatrix} (1-s)\sum_v\lambda_v A_0(z_v, h_v) + \big(\sum_v\lambda_v\frac{h_v^2}{3} - V(\lambda)\big)B & 0 \\ 0 & s(s - \frac{1}{\alpha})r_0^2 B \end{pmatrix}.$$
Since $1 - s \ge 0$, $s(s - 1/\alpha) \ge 0$, $A_0(z_v, h_v)\ge 0$, and $B \ge 0$, the remainder is block-diagonal PSD (hence separable, hence A→B POVM-LHS). By convexity of the A→B POVM-LHS cone, $M(z, r)$ is A→B POVM-LHS. $\square$

### Lemma 3 (Asymmetric Protocol 2 for $r \in [0, r_{\mathrm{hi}}]$; cf. Hirsch et al., arXiv:1307.4404 Protocol 2)
Let $\mu > 0$, $0 < \eta_{\mathrm{cap}} \le 1$, and $r_{\mathrm{hi}} \le \eta_{\mathrm{cap}}\mu$. For any triangle $\Delta = \mathrm{conv}\{z_1, z_2, z_3\}$ with diameter $h \le h_v$ ($v=1,2,3$), define
$$A_0^{\mathrm{asym}}(z_v, h_v) := \frac{A(z_v) - \frac{h_v^2}{3}B - \mu^2 B}{1 + \eta_{\mathrm{cap}}^2}, \qquad M_{\mathrm{asym}}(z_v, h_v, \mu, \eta_{\mathrm{cap}}) := \begin{pmatrix} A_0^{\mathrm{asym}}(z_v, h_v) & \mu(C + z_v B) \\ \mu(C^\dagger + \bar z_v B) & \mu^2 B \end{pmatrix}.$$
If $A_0^{\mathrm{asym}}(z_v, h_v) \ge 0$ and $M_{\mathrm{asym}}(z_v, h_v, \mu, \eta_{\mathrm{cap}})$ admits an A→B **projective** LHS model for each $v\in\{1,2,3\}$, then $M(z, r)$ is A→B **POVM**-LHS for **every** $z\in\Delta$ and **every** $r\in[0, r_{\mathrm{hi}}]$.

*Proof.* By the same triangle identity as Lemma 2, it suffices to show $N(z_v, r) := \begin{pmatrix} A(z_v) - \frac{h_v^2}{3}B & r(C+z_v B) \\ r(C^\dagger+\bar z_v B) & r^2 B \end{pmatrix}$ is A→B POVM-LHS for each $v$ and every $r\in[0, \eta_{\mathrm{cap}}\mu]$. Set $t := r/\mu \in [0, \eta_{\mathrm{cap}}]$, $D := \mathrm{diag}(1, t^2)$, and $D^{1/2} := \mathrm{diag}(1, t)$. Given any finite qubit POVM $\{E_\ell\}$ (by splitting any rank-$2$ element into two rank-$1$ terms and coarse-graining classically at the end, assume each $E_\ell$ is rank-$1$ or $0$), define $q_k := \mathrm{Tr}(D E_k)/(1 + t^2) \ge 0$ (summing to $\mathrm{Tr}(D)/(1+t^2)=1$), rank-$1$ projectors $\tilde P_k := D^{1/2} E_k D^{1/2}/\mathrm{Tr}(D E_k)$ (for $q_k > 0$), and $w_\ell := \bra{0}E_\ell\ket{0} \ge 0$ ($\sum_\ell w_\ell = 1$). Alice samples $k$ with probability $q_k$, simulates $\{\tilde P_k, \mathbb{I}_2-\tilde P_k\}$ on $M_{\mathrm{asym}}$ via its projective LHS model, outputs $k$ on outcome $+$, and outputs $\ell$ with probability $w_\ell$ on outcome $-$. Since $q_\ell \tilde P_\ell = D^{1/2}E_\ell D^{1/2}/(1+t^2)$ and $\sum_k q_k(\mathbb{I}_2 - \tilde P_k) = \frac{1}{1+t^2}\mathrm{diag}(t^2, 1)$, multiplying the resulting assemblage by $(1 + t^2)$ reproduces
$$\mathrm{Tr}_A\!\left[(E_\ell\otimes\mathbb{I}_4)\left(\begin{pmatrix} A_0^{\mathrm{asym}} & r(C+z_v B) \\ r(C^\dagger+\bar z_v B) & r^2 B \end{pmatrix} + |0\rangle\langle 0|\otimes(t^2 A_0^{\mathrm{asym}} + \mu^2 B)\right)\right].$$
Adding the trivially separable (hence A→B POVM-LHS) operator $|0\rangle\langle 0|\otimes(\eta_{\mathrm{cap}}^2 - t^2)A_0^{\mathrm{asym}} \ge 0$ yields an exact A→B POVM-LHS model for $N(z_v, r)$, because $(1+\eta_{\mathrm{cap}}^2)A_0^{\mathrm{asym}} + \mu^2 B = A(z_v) - \frac{h_v^2}{3}B$. $\square$

*(Remark: Our proof also admits a 2-line proof that every qubit POVM satisfies $\eta(\xi)\ge 1/2$ for any qubit state $\xi$ — sample $k$ with $a_k = \frac{1}{2}\mathrm{Tr} E_k$, measure $\{E_k/(2a_k), \mathbb{I}_2 - E_k/(2a_k)\}$, output $k$ on $+$ and sample $\ell$ with $\mathrm{Tr}(\xi E_\ell)$ on $-$ — though our final slice schedule uses only Lemma 3 for $[0, 0.080]$ and Lemma 4 plus Hirsch et al. (2017) Lemma 2 for $[0.080, 1]$.)*

---

## 4. Certified Biased Qubit POVM Simulation (Lemma 4)

For a qubit state $\xi = \frac{1}{2}(\mathbb{I}_2 + \vec r_\xi\cdot\vec\sigma)$ and $\eta\in(0, 1]$, define the biased depolarizing channel on POVM effects by
$$\mathcal{N}_{\eta,\xi}(E) := \eta E + (1 - \eta)\,\mathrm{Tr}(\xi E)\,\mathbb{I}_2.$$
A qubit POVM $M = \{M_k\}$ is *projective-simulable* if it lies in the convex hull of classically post-processed dichotomic projective measurements (and trivial 1-outcome measurements $c_k \mathbb{I}_2$, which are themselves post-processed from any projective measurement ignoring the outcome).

**Lemma 4 (Biased Qubit POVM Simulation).** *For every pair $(p_{\max}, \eta)$ listed in Table 1, every finite-outcome qubit POVM $M = \{M_k\}_{k=1}^m$, and every qubit state $\xi$ with $\|\vec r_\xi\| \le p_{\max}$, the noisy POVM $\mathcal{N}_{\eta,\xi}(M)$ is projective-simulable. Moreover, for $p_{\max} = 0$ ($\xi = \mathbb{I}_2/2$), this holds for every $\eta < \sqrt{2/3}$ (in particular $\eta = 0.816$).*

| $p_{\max}$ | $\eta$ | $\varepsilon_{\mathrm{strict}}$ | $a = (1-\eta_{\mathrm{cert}})p_{\max}$ | `mpmath.iv` leaves | Max depth | Status |
|---:|---:|---:|---:|---:|---:|:---:|
| `0.998` | `0.750` | `0.00001` | `0.24949002` | `13,038` | `35` | PASS (`54.9s` at 28 dps; `137.9s` at 35 dps) |
| `0.995` | `0.750` | `0.00005` | `0.24870025` | `7,741`  | `31` | PASS (`32.1s` at 28 dps; `80.5s` at 35 dps) |
| `0.99`  | `0.750` | `0.0001`  | `0.247401`   | `5,631`  | `29` | PASS (`21.5s` at 28 dps; `59.7s` at 35 dps) |
| `0.98`  | `0.750` | `0.0001`  | `0.244902`   | `4,177`  | `26` | PASS (`12.0s` at 28 dps; `45.4s` at 35 dps) |
| `0.96`  | `0.750` | `0.0001`  | `0.239904`   | `2,777`  | `23` | PASS (`8.5s` at 28 dps; `31.4s` at 35 dps) |
| `0.91`  | `0.760` | `0.0001`  | `0.218309`   | `2,817`  | `22` | PASS (unused in final schedule; `8.9s` / `33.2s`) |
| `0.88`  | `0.775` | `0.0001`  | `0.197912`   | `4,613`  | `26` | PASS (`15.1s` at 28 dps; `55.3s` at 35 dps) |
| `0.83`  | `0.785` | `0.0001`  | `0.178367`   | `6,251`  | `27` | PASS (`20.6s` at 28 dps; `75.5s` at 35 dps) |
| `0.73`  | `0.795` | `0.0001`  | `0.149577`   | `9,189`  | `30` | PASS (`30.1s` at 28 dps; `147.7s` at 35 dps) |
| `0.60`  | `0.802` | `0.0001`  | `0.11874`    | `12,291` | `30` | PASS (`39.7s` at 28 dps; `192.3s` at 35 dps) |
| `0.31`  | `0.811` | `0.0001`  | `0.058559`   | `35,856` | `37` | PASS (`112.6s` at 28 dps; `651.1s` at 35 dps) |
| `0`     | `0.816` | analytic  | `0`          | — | — | Hirsch et al. (2017) Lemma 2 ($3\cdot 0.816^2 = 1.997568 < 2$) |

*Proof.* The case $p_{\max} = 0$ follows directly from Lemma 2 of Hirsch, Quintino, Vértesi, Navascués, and Brunner (arXiv:1609.06114), since $0.816 < \sqrt{2/3}$. For each $(p_{\max}, \eta, \varepsilon_{\mathrm{strict}})$ in Table 1, set $\eta_{\mathrm{cert}} := \eta + \varepsilon_{\mathrm{strict}} > \eta$ and $a := (1 - \eta_{\mathrm{cert}})p_{\max}$, noting $0 < a < 1 - \eta_{\mathrm{cert}}$.

1. **Reduction to $\xi = \frac{1}{2}(\mathbb{I}_2 + p_{\max}\sigma_z)$ and $\eta_{\mathrm{cert}}$.** By $SU(2)$ rotation covariance of $\mathcal{N}_{\eta,\xi}$ and convexity in $\xi$ (every state with $\|\vec r_\xi\| \le p_{\max}$ is a convex combination of states with $\|\vec r_\xi\| = p_{\max}$), it suffices to prove the statement for $\xi = \frac{1}{2}(\mathbb{I}_2 + p_{\max}\sigma_z)$. Moreover, $\mathcal{N}_{\eta,\xi}(M) = \frac{\eta}{\eta_{\mathrm{cert}}}\mathcal{N}_{\eta_{\mathrm{cert}},\xi}(M) + (1 - \frac{\eta}{\eta_{\mathrm{cert}}})\mathrm{Tr}(\xi M)\mathbb{I}_2$, so proving it for $\eta_{\mathrm{cert}}$ implies it for $\eta$.

2. **Reduction to 4-outcome rank-$1$ POVMs $\mathcal{R}_4$.** Given any finite-outcome POVM $M = \{M_k\}_{k=1}^m$, split each rank-$2$ effect into two rank-$1$ effects carrying the same label $k$, yielding a finite labeled collection of nonzero rank-$1$ effects $\{a_r(\mathbb{I}_2 + \vec u_r\cdot\vec\sigma)\}_{r=1}^{m'}$ summing to $\mathbb{I}_2$ ($\|\vec u_r\| = 1$). Whenever $m' \ge 5$, the $m'$ Hermitian matrices lie in a $4$-dimensional real vector space and are therefore $\mathbb{R}$-linearly dependent: $\sum_r \delta_r a_r(\mathbb{I}_2 + \vec u_r\cdot\vec\sigma) = 0$ with not all $\delta_r = 0$. Moving along $\pm t\delta_r$ until the first coefficient hits $0$ expresses the collection as a convex combination of two labeled rank-$1$ POVMs with strictly fewer nonzero effects. By induction and linearity of $\mathcal{N}_{\eta_{\mathrm{cert}},\xi}$, it suffices to prove $\mathcal{N}_{\eta_{\mathrm{cert}},\xi}(M)\in\mathcal{K}_4$ for all $M\in\mathcal{R}_4 := \{(a_k, \vec u_k)_{k=0}^3 : a_k\ge 0, \sum a_k = 1, \|\vec u_k\|=1, \sum a_k\vec u_k = 0\}$, where $\mathcal{K}_4$ is the set of $4$-outcome projective-simulable POVMs.

3. **Hahn–Banach peeling argument (no infinite series needed).** Note $\mathcal{R}_4$ is compact, and $\mathcal{K}_4$ is the convex hull of the $16$ continuous images of $S^2$ given by deterministic post-processings $\{q_k P_+(\vec b) + q'_k P_-(\vec b)\}_{k=0}^3$ ($q_k, q'_k\in\{0,1\}, \sum q_k = \sum q'_k = 1$), hence compact and convex by Carathéodory's theorem. Suppose for contradiction that $\mathcal{N}_{\eta_{\mathrm{cert}},\xi}(\mathcal{R}_4)\not\subseteq\mathcal{K}_4$. Then there exists a linear functional $L$ on $\mathrm{Herm}(\mathbb{C}^2)^4$ such that
$$L_{\mathcal{K}} := \max_{P\in\mathcal{K}_4} L(P) < L_{\max} := \max_{M\in\mathcal{R}_4} L(\mathcal{N}_{\eta_{\mathrm{cert}},\xi}(M)).$$
Let $M^* = \{a_k(\mathbb{I}_2 + \vec u_k\cdot\vec\sigma)\}_{k=0}^3\in\mathcal{R}_4$ attain $L_{\max}$. If at most $2$ weights $a_k$ are nonzero, then $M^*$ is either trivial ($a_0=1, \vec u_0=0$, impossible since $\|\vec u_0\|=1$) or projective ($a_0=a_1=\frac{1}{2}, \vec u_1=-\vec u_0$), so $\mathcal{N}_{\eta_{\mathrm{cert}},\xi}(M^*)\in\mathcal{K}_4$, contradiction. Thus at least $3$ weights are positive; if exactly $3$ are positive (say $a_3 = 0$), pad by setting $\vec u_3 := \vec u_2$. In all cases, $0\in\mathrm{conv}\{\vec u_0, \vec u_1, \vec u_2, \vec u_3\}\subset S^2$.

   Suppose there exist distinct $i, j\in\{0,1,2,3\}$ and $\vec b\in S^2$ such that
   $$(\vec u_i + a\hat z)\cdot\vec b > \eta_{\mathrm{cert}} \qquad \text{and} \qquad -(\vec u_j + a\hat z)\cdot\vec b > \eta_{\mathrm{cert}}. \tag{$\star$}$$
   Note $(i,j)$ cannot be a duplicate pair with $\vec u_i = \vec u_j$ (since $\eta_{\mathrm{cert}} > 0$), so both $a_i > 0$ and $a_j > 0$ (if index $3$ was selected in the $3$-outcome case, relabel it to $2$ since $\vec u_3 = \vec u_2$). Let $P\in\mathcal{K}_4$ be the projective measurement $\{P_+(\vec b), P_-(\vec b)\}$ outputting $i$ on $+$ and $j$ on $-$. For small $q\in(0, 1)$, define $M'_k = c_k(\mathbb{I}_2 + \vec u'_k\cdot\vec\sigma)$ by setting $c_k = a_k/(1-q), \vec u'_k = \vec u_k$ for $k\notin\{i,j\}$, and
   $$(1-q)c_i = a_i - \frac{q}{2}\!\left(1 - \frac{a}{\eta_{\mathrm{cert}}}b_z\right), \qquad (1-q)c_i\vec u'_i = a_i\vec u_i - \frac{q}{2\eta_{\mathrm{cert}}}\vec b,$$
   $$(1-q)c_j = a_j - \frac{q}{2}\!\left(1 + \frac{a}{\eta_{\mathrm{cert}}}b_z\right), \qquad (1-q)c_j\vec u'_j = a_j\vec u_j + \frac{q}{2\eta_{\mathrm{cert}}}\vec b.$$
   Direct substitution verifies $\sum_k c_k = 1$, $\sum_k c_k\vec u'_k = 0$, and the exact identity
   $$\mathcal{N}_{\eta_{\mathrm{cert}},\xi}(M^*) = q P + (1 - q)\mathcal{N}_{\eta_{\mathrm{cert}},\xi}(M').$$
   Moreover, $f_i(q) := \|(1-q)c_i\vec u'_i\|^2 - ((1-q)c_i)^2$ satisfies $f_i(0)=0$ and $f_i'(0) = -\frac{a_i}{\eta_{\mathrm{cert}}}\big((\vec u_i + a\hat z)\cdot\vec b - \eta_{\mathrm{cert}}\big) < 0$ by $(\star)$, and similarly $f_j(0)=0, f_j'(0)<0$. Hence for sufficiently small $q > 0$, we have $c_i, c_j > 0$ and $\|\vec u'_i\|, \|\vec u'_j\| < 1$. Decomposing each $M'_k$ as $c_k(1-\|\vec u'_k\|)\mathbb{I}_2 + c_k\|\vec u'_k\|(\mathbb{I}_2 + \hat u'_k\cdot\vec\sigma)$ and setting $r := \sum_k c_k(1 - \|\vec u'_k\|) \in (0, 1]$ gives $\mathcal{N}_{\eta_{\mathrm{cert}},\xi}(M') = r T + (1-r)\mathcal{N}_{\eta_{\mathrm{cert}},\xi}(M'')$, where $T\in\mathcal{K}_4$ is a trivial $1$-outcome mixture ($T_k = \frac{c_k(1-\|\vec u'_k\|)}{r}\mathbb{I}_2$) and (if $r < 1$) $M''\in\mathcal{R}_4$ is strictly rank-$1$ ($\sum c_k\|\vec u'_k\| = 1-r, \sum c_k\|\vec u'_k\|\hat u'_k = 0$). Applying $L$ yields
   $$L_{\max} = L(\mathcal{N}_{\eta_{\mathrm{cert}},\xi}(M^*)) \le q L_{\mathcal{K}} + (1-q)r L_{\mathcal{K}} + (1-q)(1-r)L_{\max} < L_{\max},$$
   a contradiction!

4. **Certified interval-arithmetic proof of $(\star)$.** Write $\vec u_k = (r_k\cos\phi_k, r_k\sin\phi_k, z_k)$ with $r_k = \sqrt{1-z_k^2}$. (If both poles $\pm\hat z$ appear, then $\vec b = -\hat z$ satisfies $(\star)$ immediately since $1 \pm a > \eta_{\mathrm{cert}}$; otherwise any pole vector has arbitrary $\phi_k$ and may be placed inside the largest azimuthal gap so that all cyclic gaps satisfy $g_k \le \pi$.) Reorder $(\vec u_0, \vec u_1, \vec u_2, \vec u_3)$ in cyclic azimuthal order; cyclically shift so $z_0 = \min_k z_k$ (hence $z_0 \le 0$ and $\max(z_1, z_2, z_3) \ge 0$ since $0\in\mathrm{conv}\{\vec u_k\}$), and reflect $\phi\mapsto -\phi$ if needed so $z_1 \le z_3$. If $(\star)$ fails for pair $(i, j)$, then the open spherical caps $C_i = \{\vec b : (\vec u_i + a\hat z)\cdot\vec b > \eta_{\mathrm{cert}}\}$ and $C_j = \{\vec b : -(\vec u_j + a\hat z)\cdot\vec b > \eta_{\mathrm{cert}}\}$ are disjoint, which (since $c := 1 + a^2 - \eta_{\mathrm{cert}}^2$ satisfies $c + 2az \ge (1-a)^2 - \eta_{\mathrm{cert}}^2 > 0$) rearranges to
   $$r_i r_j \cos(\Delta\phi_{ij}) \ge N(z_i, z_j) := \sqrt{c + 2az_i}\sqrt{c + 2az_j} - (z_i + a)(z_j + a) - \eta_{\mathrm{cert}}^2,$$
   forcing the shorter azimuthal arc distance $\Delta\phi_{ij} \le \Phi(z_i, z_j) := \arccos(N(z_i, z_j)/(r_i r_j))$ (and impossibility whenever $N > r_i r_j$). `submission/PC-003112/lemma4_iv.py` recursively partitions $[-1,0]\times[-1,1]^3$ using exact dyadic midpoints ($2\,\mathrm{mid} = \ell + h$ checked at every split in 45-dps `mpmath`) and proves in 28-digit outward-rounded interval arithmetic (`mpmath.iv`, using $\arccos(x) = 2\operatorname{atan2}(\sqrt{(1-x)/(1+x)}, 1)$; also independently passed at 35 digits) that every box in the canonical region violates $0\in\mathrm{conv}\{\vec u_0,\vec u_1,\vec u_2,\vec u_3\}$ under the pairwise bounds $\Phi$ (via (C0) unconditional cap overlap, (C1) cyclic gap sum $< 2\pi$, (C2)–(C4) 2-vs-2, 3-vs-1, and 1-vs-3 horizontal/vertical convex-hull balance, (C5)–(C6) Farkas separation along $\hat r_i$ and pair bisectors, and (C7) 4-branch cyclic gap propagation with radial/orthogonal Farkas separation). $\square$

*(Check on (C1)/(C3) strictness: Since $N(z_i, z_j)$ is strictly decreasing in $\eta$ whenever $c + 2az_i > 0$, if $(\star)$ fails at $\eta_{\mathrm{cert}}$ then $\Delta\phi_{ij} \le \Phi_{\eta_{\mathrm{cert}}}(z_i, z_j)$, and `lemma4_iv.py` enforces strict `< tp_lo` on all cyclic gap checks.)*

---

## 5. Exact Polyhedra, Continuous-PVM Embedding, and Residual Absorption

### 5.1 Inscribed spheroids verified in 35–40-digit `mpmath` (`polyhedra.py`)
We use only two centrally symmetric unit-vertex polyhedra:
- **$D_p$ ($m = 83$ axes, $166$ vertices, $328$ faces):** north/south poles plus $7$ staggered latitude rings at $\theta\in\{2.5^\circ, 6^\circ, 13^\circ, 25^\circ, 42^\circ, 62^\circ, 81^\circ\}$ (counts $6,8,10,12,14,16,16$) and their antipodes.
- **$D_{46}$ ($m = 46$ axes, $92$ vertices, $180$ faces):** $k=3$ geodesic subdivision of the regular icosahedron projected onto $S^2$.

For each polyhedron, `polyhedra.py` verifies in $35$–$40$-digit `mpmath` (zero reliance on `ConvexHull`): (i) unit norms to $<10^{-30}$ and exact antipodal pairing; (ii) closed oriented $2$-manifold with Euler characteristic $V - E + F = 2$; (iii) convexity across *every* vertex–facet pair ($\vec v_k\cdot\vec f \le d_f$); (iv) Oosterom–Strackee spherical triangle area sum matching $4\pi$ to $<10^{-26}$ (actual: $8.4\times 10^{-35}$ for $D_p$, $2.0\times 10^{-34}$ for $D_{46}$); and (v) strict ellipsoid inclusion $a_{xy}^2(f_x^2 + f_y^2) + b_z^2 f_z^2 < d_f^2$ on every facet plane for every used $(a_{xy}, b_z)$:
- $D_p$: $(0.8971, 0.9993)$ (margin $1.84\times 10^{-6}$), $(0.9084, 0.9990)$ ($8.89\times 10^{-7}$), $(0.9252, 0.9980)$ ($4.67\times 10^{-6}$), $(0.9339, 0.9970)$ ($9.10\times 10^{-6}$), $(0.9467, 0.9950)$ ($3.01\times 10^{-6}$).
- $D_{46}$: $(0.9716, 0.9716)$ (margin $4.70\times 10^{-5}$).

### 5.2 Exact continuous-PVM LHS embedding and $2^{m-1}$-flip residual absorption (`cert_core.py`)
Fix a vertex $v$ with normalized aligned matrix $M = (U_{\mathrm{ex}}^\dagger\otimes\mathbb{I}_4)(M_{\mathrm{raw}}/\mathrm{Tr}\,M_{\mathrm{raw}})(U_{\mathrm{ex}}\otimes\mathbb{I}_4)$ (where $U_{\mathrm{ex}}$ is polar-projected to exact unitarity, $\|U_{\mathrm{ex}}^\dagger U_{\mathrm{ex}} - \mathbb{I}_2\|_F < 10^{-13}$), Pauli decomposition $M = \frac{1}{2}(\mathbb{I}_2\otimes M_B + \sigma_x\otimes M_x + \sigma_y\otimes M_y + \sigma_z\otimes M_z)$, and certificate data $(\{\vec s_k\}_{k=1}^K \subset \{\pm 1\}^m, \{\sigma_k\}_{k=1}^K, R_0, R_1, \chi_x, \chi_y, \chi_z, \delta_{\mathrm{abs}}, \delta_1)$.

1. **Strict positivity lift:** Lift every Hermitian $4\times 4$ matrix $\sigma_k, R_0, R_1$ by $\varepsilon_{\mathrm{psd}} := \max(0, -\lambda_{\min}) + 10^{-13}$ (requiring $\lambda_{\min} \ge -10^{-8}$), yielding strictly PSD $\tilde\sigma_k, \tilde R_0, \tilde R_1 > 0$. Set $\chi_B := \sum_{k=1}^K \tilde\sigma_k \ge 0$ and define the Hermitian sign-moment residuals
   $$E_x := \sum_{k=1}^K s_{k,x}\tilde\sigma_k - \vec d_x\cdot\vec\chi \qquad (x = 1, \dots, m).$$
2. **Exact $2^{m-1}$-flip cancellation:** Writing each Hermitian $E_x = E_x^+ - E_x^-$ with $E_x^\pm \ge 0$ and $|E_x| = E_x^+ + E_x^-$, augment the nonnegative measure $\mu(\vec s) := \sum_{k:\vec s_k=\vec s}\tilde\sigma_k$ by
   $$\mu_{\mathrm{fix}}(\vec s) := \sum_{x=1}^m 2^{-(m-1)}\!\left(\mathbf{1}[s_x = +1]\,E_x^- + \mathbf{1}[s_x = -1]\,E_x^+\right) \ge 0.$$
   Setting $\Delta_E := \sum_{x=1}^m |E_x| \ge 0$, the combined measure $\tilde\mu := \mu + \mu_{\mathrm{fix}} \ge 0$ satisfies *exact* moment equations:
   $$\sum_{\vec s\in\{\pm 1\}^m}\tilde\mu(\vec s) = \chi_B + \Delta_E, \qquad \sum_{\vec s\in\{\pm 1\}^m} s_x\,\tilde\mu(\vec s) = \vec d_x\cdot\vec\chi \quad \forall\,x = 1, \dots, m.$$
3. **Spheroid embedding + Lemma 4:** For any projective measurement direction $\vec u\in S^2$, the point $\tilde u = (a_{xy} u_x, a_{xy} u_y, b_z u_z)$ lies inside the verified spheroid $\subseteq \mathrm{conv}\{\pm\vec d_x\}_{x=1}^m$, so $\tilde u = \sum_{x=1}^m (q_x^+ - q_x^-)\vec d_x$ with $q_x^\pm \ge 0, \sum_x (q_x^+ + q_x^-) = 1$. Using the response $p(a|\vec u, \vec s) = \sum_x (q_x^+\mathbf{1}[s_x=a] + q_x^-\mathbf{1}[s_x=-a])$ on Bob's hidden states $\tilde\mu(\vec s)$ yields an exact A→B projective-LHS model for the operator with Pauli blocks $(\chi_B + \Delta_E, a_{xy}\chi_x, a_{xy}\chi_y, b_z\chi_z)$. Composing with $\mathcal{N}_{\eta_p, \xi}$ (where $\xi = \frac{1}{2}(\mathbb{I}_2 + p_\xi\sigma_z)$ and $\eta_p$ is certified by Lemma 4 for $p_{\max} = p_\xi$) and adding the separable boundary term $|0\rangle\langle 0|\otimes\tilde R_0 + |1\rangle\langle 1|\otimes\tilde R_1$ yields an exact A→B POVM-LHS model (projective-LHS when $\eta_p = 1, p_\xi = 0$) for $\widehat{M}$ with Pauli blocks:
   $$\widehat{M}_B = \chi_B + \Delta_E + \tilde R_0 + \tilde R_1, \quad \widehat{M}_x = \eta_p a_{xy}\chi_x, \quad \widehat{M}_y = \eta_p a_{xy}\chi_y, \quad \widehat{M}_z = (1-\eta_p)p_\xi(\chi_B + \Delta_E) + \eta_p b_z\chi_z + \tilde R_0 - \tilde R_1.$$
4. **Exact absorption of $M - \widehat{M}$:** Letting $\xi' := \frac{1}{2}(\mathbb{I}_2 + (1-\eta_p)p_\xi\sigma_z) \ge 0$ and defining the target Pauli blocks $t_B = M_B - \frac{\delta_{\mathrm{abs}}+\delta_1}{4}\mathbb{I}_4$, $t_x = M_x$, $t_y = M_y$, $t_z = M_z - \frac{\delta_{\mathrm{abs}}}{4}(1-\eta_p)p_\xi\mathbb{I}_4$, with $\delta M$ the operator assembled from $t_j - \widehat{M}_{j,\mathrm{no}\,\Delta}$, we have the exact identity
   $$M - \widehat{M} = \underbrace{\xi' \otimes \left(\frac{\delta_{\mathrm{abs}}}{4}\mathbb{I}_4 - \Delta_E\right)}_{\text{Term I}} + \underbrace{\frac{\delta_1}{8}\!\left(\mathbb{I}_8 + \frac{8}{\delta_1}\delta M\right)}_{\text{Term II}}.$$
   - **Term I** is manifestly separable (a positive product operator) whenever $\sum_{x=1}^m \|E_x\|_F < \delta_{\mathrm{abs}}/4$, since $\|\Delta_E\|_{\mathrm{op}} \le \sum_x \|E_x\|_{\mathrm{op}} \le \sum_x \|E_x\|_F$.
   - **Term II** is exact-separable by **Gurvits & Barnum, Theorem 1** (quant-ph/0204159; *Phys. Rev. A* 66, 062311 (2002)): $\mathbb{I}_8 + \Delta$ is separable for every Hermitian $\Delta$ with $\|\Delta\|_F \le 1$, which holds whenever $\|\delta M\|_F \le \delta_1/8$.

   Both inequalities are verified in `cert_core.py` with explicit conservative floating-point and `mpmath`-rounding pads (`pad_E`, `pad_M`). Since separable operators are trivially A→B POVM-LHS, every certified vertex $M_{\mathrm{raw}}$ is **strictly, exactly** A→B POVM-LHS (projective-LHS for the Asymmetric Protocol 2 slice).

---

## 6. Domain Covering of $\mathcal{D}(r_{\min})$ and Slice Schedule (`geometry.py`, `certs/`)

For every slice $[r_{\min}, r_0]\subseteq[0, 1]$, we have $\mathcal{D}(r) \subseteq \mathcal{D}(r_{\min}) = \{(x,y) : 0\le y\le x, (x+1)^2+y^2 \le R^2\}$ where $R = \sqrt{2 - r_{\min}^2}$ and $\theta_{\max} = \arccos(1/(\sqrt{2}R)) - \pi/4 \in (0, \pi/12]$. By Cauchy–Schwarz, $\mathcal{D}(r_{\min})$ is contained in the convex pentagon $\mathrm{conv}\{O, p_0, t_0, t_1, p_2\}$ bounded by $y=0$, $y=x$, and the tangent lines to the circle $(x+1)^2+y^2=R^2$ at polar angles $0, \theta_{\max}/2, \theta_{\max}$ (or the single-tangent quad $\mathrm{conv}\{O, p_0, q, p_2\}$ when $|p_0 - p_2| \le 0.95\,h_{\mathrm{target}}$). For every slice in `certs/schedule.json`, `geometry.py` independently verifies in $40$-digit `mpmath`: (i) all outer boundary edges support the circle $(x+1)^2 + y^2 \le R^2$; (ii) the triangulation is a strictly CCW partition with no interior unmatched edges and exact polygon area; and (iii) every triangle's diameter is $\le h_v$ for all three of its vertices.

### Complete Certified Schedule Summary (`30 MB` total, 100% verified)
- **Total slices:** `61` (zero gaps covering $r\in[0, 1.000]$):
  - Slice `0`: Asymmetric Protocol 2 on $[0, 0.080]$ ($\mu = 0.20, \eta_{\mathrm{cap}} = 0.40, D_p (0.8971, 0.9993), p_\xi = 0, \eta_p = 1$, $V = 18$).
  - Slices `1–6`: $[0.080, 0.100]$, $D_p(0.8971, 0.9993)$, $p_{\max} = 0.998, \eta_p = 0.750$.
  - Slices `7–17`: $[0.100, 0.148]$, $D_p(0.9084, 0.9990)$, $p_{\max} = 0.995, \eta_p = 0.750$.
  - Slices `18–25`: $[0.148, 0.195]$, $D_p(0.9252, 0.9980)$, $p_{\max} = 0.99, \eta_p = 0.750$.
  - Slices `26–32`: $[0.195, 0.265]$, $D_p(0.9339, 0.9970)$, $p_{\max} = 0.98, \eta_p = 0.750$.
  - Slices `33–40`: $[0.265, 0.3913]$, $D_p(0.9339, 0.9970)$, $p_{\max} = 0.96, \eta_p = 0.750$.
  - Slices `41–43`: $[0.3913, 0.450]$, $D_{46}(0.9716, 0.9716)$, $p_{\max} = 0.96, \eta_p = 0.750$.
  - Slice `44`: $[0.450, 0.4725]$, $D_{46}(0.9716, 0.9716)$, $p_{\max} = 0.88, \eta_p = 0.775$.
  - Slice `45`: $[0.4725, 0.480]$, $D_p(0.9467, 0.9950)$, $p_{\max} = 0.88, \eta_p = 0.775$.
  - Slices `46–50`: $[0.480, 0.600]$, $D_{46}(0.9716, 0.9716)$, $p_{\max} = 0.83, \eta_p = 0.785$.
  - Slices `51–54`: $[0.600, 0.720]$, $D_{46}(0.9716, 0.9716)$, $p_{\max} = 0.73, \eta_p = 0.795$.
  - Slices `55–57`: $[0.720, 0.840]$, $D_{46}(0.9716, 0.9716)$, $p_{\max} = 0.60, \eta_p = 0.802$.
  - Slices `58–59`: $[0.840, 0.930]$, $D_{46}(0.9716, 0.9716)$, $p_{\max} = 0.31, \eta_p = 0.811$.
  - Slice `60`: $[0.930, 1.000]$, $D_{46}(0.9716, 0.9716)$, $p_{\max} = 0, \eta_p = 0.816$ (Hirsch et al. 2017 Lemma 2).
- **Total certified vertices:** `1,044` (exact `mpmath` `40`-dps tangent-pentagon/quad coverings, `0` failures).
- **Global worst-case verified margins (all `61` slices / `1,044` vertices, `16.4s` excluding Lemma 4):**
  - $\min \lambda_{\min}(A_0) = +0.034099 > 0$
  - $\min \lambda_{\min}(\sigma_k, R_0, R_1) = +4.230\times 10^{-8} > 0$ (strictly positive even before the $+10^{-13}$ Weyl pad)
  - $\max \sum_x \|E_x\|_F = 3.496\times 10^{-5}$ | $\min\mathrm{margin}_E = +5.906\times 10^{-6}$ | $\max\delta_{\mathrm{abs}} = 2.0\times 10^{-4}$
  - $\max \|\delta M\|_F = 5.593\times 10^{-11}$ | $\min\mathrm{margin}_M = +2.487\times 10^{-7}$ | $\max\delta_1 = 2.0\times 10^{-6}$
  - $\max K = 386$
- **Exact `mpmath.iv` Lemma 4 runtime:** `347.2s` for the `10` used pairs at `28 dps` (total `356.1s` incl. `(0.91, 0.760)`; all `12` pairs incl. `(0.51, 0.806)` also passed at `35 dps`, `122,342` leaves, `0` failures). Thus full `verify_all.py` completes in ~`6 min` on 1 core (<`1 GB` RAM).

---

## 7. Reproduction and Standalone Verification

Every artifact in `submission/PC-003112/` is verified independently (zero SDP solver imports, single core, $<1$ GB RAM) by:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
    python3 -u submission/PC-003112/verify_all.py
```
`verify_all.py` runs:
1. `rho95_exact.py` (exact SymPy verification of $\rho_{95}$, PPT, $W_{2O}$, and $O_h$ order $48$);
2. numerical sanity checks of the analytic lemmas (`eta(xi) >= 1/2`, Asymmetric Protocol 2, Cholesky triangle+slice decomposition, and exact $2^{m-1}$-flip cancellation);
3. `lemma4_iv.py` (28-digit outward-rounded `mpmath.iv` tag-guided dyadic tree verification of every used `(p_max, eta)` pair);
4. `polyhedra.py` (35–40-digit `mpmath` manifold, Euler, convexity, Girard-area, and spheroid checks for $D_p$ and $D_{46}$);
5. exact 40-digit `mpmath` interval coverage of $[0, 1]$ and `geometry.py` verification of every slice's triangular covering;
6. `cert_core.py` zero-trust verification of every vertex certificate in `certs/slice_XX.npz`.

## References
1. F. Hirsch, M. T. Quintino, J. Bowles, T. Vértesi, and N. Brunner, *Entanglement without hidden nonlocality*, arXiv:1606.02215 (2016).
2. J. Bowles, F. Hirsch, M. T. Quintino, and N. Brunner, *Sufficient criterion for guaranteeing that a two-qubit state is unsteerable*, arXiv:1510.06721 (2016).
3. F. Hirsch, M. T. Quintino, J. Bowles, and N. Brunner, *Genuine hidden quantum nonlocality*, arXiv:1307.4404 (2013).
4. F. Hirsch, M. T. Quintino, T. Vértesi, M. Navascués, and N. Brunner, *Better local hidden variable models for two-qubit Werner states and an upper bound on the Grothendieck constant $K_G(3)$*, arXiv:1609.06114 (2017).
5. M. Oszmaniec, L. Guerini, P. Wittek, and A. Acín, *Simulating positive-operator-valued measures with projective measurements*, arXiv:1609.06139 (2017).
6. L. Gurvits and H. Barnum, *Largest separable balls around the maximally mixed bipartite quantum state*, *Phys. Rev. A* **66**, 062311 (2002), quant-ph/0204159.
7. L. Tendick, H. Kampermann, and D. Bruß, *Activation of nonlocality in bound entanglement*, arXiv:1904.07899 (2020).

# PC-014479: Four-Party Fully Separable Zhang–Yeung Inequality

**Status:** `partial` (no counterexample $Z(\rho) < 0$ found; full resolution over all finite-dimensional fully separable four-party states remains open).

---

## 1. Problem Formulation and Conventions

Using natural logarithms $S(\rho_R) = -\mathrm{Tr}(\rho_R \ln \rho_R)$ and conditional mutual information $I(X:Y\mid Z) = S(XZ)+S(YZ)-S(Z)-S(XYZ)$, matching Fanizza (`arXiv:2612.06097`, Eq. (1.1)) and Sun (`arXiv:2612.03820`), the unconstrained four-party Zhang–Yeung functional is
$$Z(\rho) = 2I(A:B\mid C) + I(A:C\mid B) + I(B:C\mid A) + I(A:B\mid D) + I(C:D) - I(A:B).$$
Expanded in subset von Neumann entropies $S(I)$ (with $I \subseteq \{A,B,C,D\}$),
$$Z(\rho) = -2S(A)-2S(B)-S(C)+3S(AB)+3S(AC)+3S(BC)+S(AD)+S(BD)-S(CD)-4S(ABC)-S(ABD).$$
The coefficients sum to $0$ overall and on every party (balanced), and $Z$ is symmetric under $A \leftrightarrow B$. Writing the Ingleton functional as
$$\mathrm{Ing}(A,B;C,D) = I(A:B\mid C) + I(A:B\mid D) + I(C:D) - I(A:B),$$
we have the exact identity
$$Z = \mathrm{Ing}(A,B;C,D) + I(A:B\mid C) + I(A:C\mid B) + I(B:C\mid A).$$
Hence any state with $Z(\rho) < 0$ must violate Ingleton ($\mathrm{Ing}(A,B;C,D) < 0$) by quantum strong subadditivity (SSA).

**Open question:** Does $Z(\rho_{ABCD}) \ge 0$ hold for every finite-dimensional fully separable four-party state $\rho_{ABCD} = \sum_k p_k \, \rho_A^k \otimes \rho_B^k \otimes \rho_C^k \otimes \rho_D^k$?

As confirmed by both Fanizza (`arXiv:2612.06097`, Sec. 2) and Sun (`arXiv:2612.03820`, Sec. 1), the unconditioned four-party inequality $Z \ge 0$ remains open both for general quantum states and for fully separable states (whereas the five-party conditioned version $Z_Q \ge 0$ fails even for fully separable five-qubit states with four classical registers and one qubit memory, and for coherently purified five-party pure states). Note that the polymatroid-duality construction cannot produce a four-party counterexample because on three variables $\mathcal{C}_3 = \Gamma_3$ is closed under duality (`arXiv:2612.06097`, Remark 2.2).

---

## 2. Main Proved Results

All proofs below use only finite-dimensional quantum strong subadditivity ($I(U:V\mid W) \ge 0$) and the cited Hayden–Jozsa–Petz–Winter characterization of SSA equality (Theorem 5). Theorems 1, 2, 4, and 5 hold even when the quantum registers are **arbitrarily entangled**.

### Theorem 1 (`2c(AB) + 2q(CD)` satisfies $Z \ge 0$)
Let $\rho_{ABCD} = \sum_{a,b} p(a,b)\ket{ab}\bra{ab}_{AB} \otimes \rho_{CD}^{ab}$ be any finite-dimensional state that is classical on $A,B$ and arbitrarily quantum (possibly entangled) on $C,D$. Then $Z(\rho_{ABCD}) \ge 0$.

**Proof.** Introduce an auxiliary finite-dimensional register $X \cong C$ and define the five-party classical-quantum extension
$$\omega_{ABCDX} = \sum_{a,b} p(a,b)\ket{ab}\bra{ab}_{AB} \otimes \rho_{CD}^{ab} \otimes \rho_X^{ab}, \qquad \rho_X^{ab} := \mathrm{Tr}_D(\rho_{CD}^{ab}).$$
Because $\omega$ is a valid density matrix extending $\rho_{ABCD}$:
1. Conditioned on $(A,B)=(a,b)$, the state on $(CD,X)$ is the product $\rho_{CD}^{ab}\otimes \rho_X^{ab}$, so $I(X:CD\mid AB)_\omega = 0$.
2. For every subset $S \subseteq \{A,B\}$ (including $S = \emptyset$), tracing out $(AB\setminus S)CD$ gives $\omega_{SX} = \sum_s p(s)\ket{s}\bra{s}_S \otimes \sum_t p(t\mid s)\rho_X^{st}$, which equals $\omega_{SC} = \rho_{SC}$ up to the canonical isomorphism $X \cong C$; hence $S(SX)_\omega = S(SC)_\rho$.

Expanding the right-hand side below in subset entropies (verified with zero residual on every subset in `verify_all.py`, Section `[2]`) yields the exact identity:
$$\begin{aligned}
Z(\rho_{ABCD}) =\;& I(A:B\mid CX) + I(A:B\mid DX) + I(A:X\mid CD) + I(B:X\mid ACD) \\
&+ I(C:D\mid X) + I(C:X\mid A) + I(C:X\mid B) + I(C:X\mid ABD) \\
&+ I(D:X\mid A) + I(D:X\mid B) + I(D:X\mid ABC) - 3\,I(X:CD\mid AB).
\end{aligned}$$
Explicitly, the unreduced sum of the 11 CMIs minus $3I(X:CD\mid AB)$ simplifies to:
$$-2S(A)-2S(B)-S(X)+3S(AB)+S(AC)+S(BC)+S(AD)+S(BD)-S(CD)+2S(AX)+2S(BX)-S(ABC)-S(ABD)-3S(ABX),$$
and substituting $S(X)=S(C)$, $S(AX)=S(AC)$, $S(BX)=S(BC)$, $S(ABX)=S(ABC)$ recovers $Z(\rho_{ABCD})$ identically. (Every subset containing both $X$ and any element of $\{C,D\}$ cancels identically before substitution.) Since $I(X:CD\mid AB)_\omega = 0$ and each of the 11 remaining terms is nonnegative by quantum SSA, $Z(\rho_{ABCD}) \ge 0$. $\square$

---

### Theorem 2 (`2c(AC) + 2q(BD)` and `2c(BC) + 2q(AD)` satisfy $Z \ge 0$)
Let $\rho_{ABCD}$ be any finite-dimensional state that is classical on $A,C$ (or, symmetrically, classical on $B,C$) and arbitrarily quantum (possibly entangled) on the remaining two registers. Then $Z(\rho_{ABCD}) \ge 0$.

**Proof.** By $A \leftrightarrow B$ symmetry of $Z$, it suffices to treat the `2c(AC)+2q(BD)` case $\rho_{ABCD} = \sum_{a,c} p(a,c)\ket{ac}\bra{ac}_{AC} \otimes \rho_{BD}^{ac}$. Introduce $X \cong B$ and define
$$\omega_{ABCDX} = \sum_{a,c} p(a,c)\ket{ac}\bra{ac}_{AC} \otimes \rho_{BD}^{ac} \otimes \rho_X^{ac}, \qquad \rho_X^{ac} := \mathrm{Tr}_D(\rho_{BD}^{ac}).$$
Then $I(X:BD\mid AC)_\omega = 0$, and for every $S \subseteq \{A,C\}$ (including $\emptyset$), $S(SX)_\omega = S(SB)_\rho$. Expanding the following 11-CMI combination (verified with zero integer residual in `verify_all.py`, Section `[3]`) gives:
$$\begin{aligned}
Z(\rho_{ABCD}) =\;& I(A:B\mid DX) + I(A:C\mid BX) + I(A:X\mid CD) + I(B:X\mid A) \\
&+ I(B:X\mid C) + I(B:X\mid ACD) + I(C:D\mid X) + I(C:X\mid ABD) \\
&+ I(D:X\mid A) + I(D:X\mid B) + I(D:X\mid ABC) - 3\,I(X:BD\mid AC).
\end{aligned}$$
Before substitution, all terms containing both $X$ and any element of $\{B,D\}$ cancel identically, leaving
$$-2S(A)-S(B)-S(C)-S(X)+S(AB)+3S(AC)+S(BC)+S(AD)+S(BD)-S(CD)+2S(AX)+2S(CX)-S(ABC)-S(ABD)-3S(ACX).$$
Substituting $S(X)=S(B)$, $S(AX)=S(AB)$, $S(CX)=S(BC)$, $S(ACX)=S(ABC)$ recovers $Z(\rho_{ABCD})$ with zero residual. Since $I(X:BD\mid AC)_\omega = 0$, quantum SSA implies $Z(\rho_{ABCD}) \ge 0$. $\square$

---

### Corollary 3 (All `3c + 1q` states satisfy $Z \ge 0$)
Every finite-dimensional four-party state $\rho_{ABCD}$ that is classical on any three of its four registers (with the fourth register arbitrarily quantum, mixed or pure) satisfies $Z(\rho_{ABCD}) \ge 0$.

**Proof.** Every three-element subset of $\{A,B,C,D\}$ contains at least one of $\{A,B\}$, $\{A,C\}$, or $\{B,C\}$ ($\{A,B,C\} \supseteq \{A,B\}$, $\{A,B,D\} \supseteq \{A,B\}$, $\{A,C,D\} \supseteq \{A,C\}$, $\{B,C,D\} \supseteq \{B,C\}$). Theorems 1 and 2 therefore cover all four cases. $\square$

This contrasts sharply with the five-party conditioned inequality $Z_Q$, which Fanizza (`arXiv:2612.06097`, Theorem 1.1) violates with four classical registers and one qubit.

---

### Theorem 4 (All pure four-party quantum states satisfy $\mathrm{Ing} \ge 0$ and $Z \ge 0$)
For every finite-dimensional pure state $\ket{\psi}_{ABCD}$,
$$\mathrm{Ing}(A,B;C,D) = I(A:B\mid C) + I(C:D\mid A) \ge 0,$$
$$Z(\psi_{ABCD}) = 2I(A:B\mid C) + I(A:C\mid B) + I(B:C\mid A) + I(C:D\mid B) \ge 0.$$

**Proof.** Pure-state complement symmetry gives $S(ABCD)=0$ and $S(K)=S(K^c)$ for all $K \subseteq \{A,B,C,D\}$:
- For $\mathrm{Ing}$: $I(A:B\mid D) - I(A:B) + I(C:D) = [S(AD)+S(BD)-S(D)-S(ABD)] - [S(A)+S(B)-S(AB)] + [S(C)+S(D)-S(CD)]$. Using $S(AD)=S(BC)$, $S(BD)=S(AC)$, $S(ABD)=S(C)$, $S(AB)=S(CD)$, this becomes $S(AC)+S(BC)-S(A)-S(B) = [S(AC)+S(AD)-S(A)-S(ACD)] = I(C:D\mid A)$ (since $S(AD)=S(BC)$ and $S(ACD)=S(B)$). Similarly, using $S(BC)=S(AD)$ and $S(BCD)=S(A)$, we have $I(C:D\mid A) = I(C:D\mid B)$.
- Adding $I(A:B\mid C)$ yields $\mathrm{Ing}(A,B;C,D) = I(A:B\mid C) + I(C:D\mid A) \ge 0$, and adding $I(A:B\mid C)+I(A:C\mid B)+I(B:C\mid A)$ yields the formula for $Z(\psi_{ABCD}) \ge 0$ by quantum SSA. (All integer residuals vanish in `verify_all.py`, Section `[4]`.) $\square$

---

### Theorem 5 (Boundary $I(A:B\mid C)=I(A:C\mid B)=I(B:C\mid A)=0$ implies $Z \ge 0$)
Let $\rho_{ABCD}$ be any finite-dimensional quantum state (possibly entangled and possibly coherent across sectors on $ABCD$) satisfying
$$I(A:B\mid C) = I(A:C\mid B) = I(B:C\mid A) = 0.$$
Then there exist mutually orthogonal subspaces $\{\mathcal{H}_R^u\}_{u \in \mathcal{U}}$ inside $\mathrm{supp}(\rho_R)$ for each $R \in \{A,B,C\}$, with orthogonal projectors $\Pi_R^u$, positive weights $p_u > 0$ ($\sum_u p_u = 1$), and density matrices $\sigma_R^u$ supported on $\mathcal{H}_R^u$, such that:
1. $\rho_{ABC} = \sum_{u \in \mathcal{U}} p_u \, \sigma_A^u \otimes \sigma_B^u \otimes \sigma_C^u$.
2. The pinched state $\tilde{\rho}_{ABCD} = \sum_{u \in \mathcal{U}} (\Pi_A^u \otimes \Pi_B^u \otimes \Pi_C^u \otimes I_D)\rho_{ABCD}(\Pi_A^u \otimes \Pi_B^u \otimes \Pi_C^u \otimes I_D) = \sum_{u \in \mathcal{U}} p_u \, \rho_{ABCD}^u$ (where each $\rho_{ABCD}^u$ is a normalized density matrix with $\mathrm{Tr}_D \rho_{ABCD}^u = \sigma_A^u \otimes \sigma_B^u \otimes \sigma_C^u$) agrees with $\rho_{ABCD}$ on all $14$ proper nonempty subsets of $\{A,B,C,D\}$.
3. Consequently,
$$Z(\rho_{ABCD}) = \sum_{u \in \mathcal{U}} p_u \bigl[I(A:B\mid D)_{\rho^u} + I(C:D)_{\rho^u}\bigr] \ge 0,$$
with equality if and only if $I(A:B\mid D)_{\rho^u} = I(C:D)_{\rho^u} = 0$ for every $u \in \mathcal{U}$.

**Proof.**
*Step 1 (HJPW on $C$).* By the Hayden–Jozsa–Petz–Winter short quantum Markov chain characterization of SSA equality (Hayden, Jozsa, Petz, and Winter, *Commun. Math. Phys.* **246**, 359 (2004), `arXiv:quant-ph/0304007`; abstract and metadata verified), $I(A:B\mid C) = 0$ gives an orthogonal decomposition $\mathrm{supp}(\rho_C) = \bigoplus_{j \in \mathcal{J}} \mathcal{H}_{C_L^j} \otimes \mathcal{H}_{C_R^j}$ such that
$$\rho_{ABC} = \bigoplus_{j \in \mathcal{J}} q_j \, \rho_{AC_L^j}^j \otimes \rho_{C_R^j B}^j,$$
with $q_j > 0$, $\sum_j q_j = 1$, and normalized density matrices $\rho_{AC_L^j}^j, \rho_{C_R^j B}^j$. Let $\rho_A^j = \mathrm{Tr}_{C_L^j}\rho_{AC_L^j}^j$, $\rho_{C_L^j}^j = \mathrm{Tr}_A \rho_{AC_L^j}^j$, $\rho_B^j = \mathrm{Tr}_{C_R^j}\rho_{C_R^j B}^j$, and define the classical-quantum-quantum state $\tau_{ABJ} = \sum_j q_j \, \rho_A^j \otimes \rho_B^j \otimes \ket{j}\bra{j}_J$. Because the blocks over $j$ have mutually orthogonal supports on $C$,
$$S(BC) - S(ABC) = \sum_j q_j \bigl[S(C_L^j)^j - S(AC_L^j)^j\bigr],$$
and since $\tau_{AB} = \rho_{AB}$ and $\tau_B = \rho_B$,
$$I(A:J\mid B)_\tau = S(AB) + \Bigl(H(q)+\sum_j q_j S(B)^j\Bigr) - S(B) - \Bigl(H(q)+\sum_j q_j(S(A)^j+S(B)^j)\Bigr) = S(AB) - S(B) - \sum_j q_j S(A)^j.$$
Adding $\sum_j q_j I(A:C_L^j)_{\rho^j} = \sum_j q_j [S(A)^j + S(C_L^j)^j - S(AC_L^j)^j]$ gives the exact identity
$$I(A:C\mid B) = I(A:J\mid B)_\tau + \sum_j q_j \, I(A:C_L^j)_{\rho^j}.$$
Both terms are nonnegative, so $I(A:C\mid B) = 0$ forces $\rho_{AC_L^j}^j = \rho_A^j \otimes \rho_{C_L^j}^j$ for all $j$ and $I(A:J\mid B)_\tau = 0$. Symmetrically, $I(B:C\mid A) = 0$ forces $\rho_{C_R^j B}^j = \rho_{C_R^j}^j \otimes \rho_B^j$ for all $j$ and $I(B:J\mid A)_\tau = 0$. Setting $\rho_C^j := \rho_{C_L^j}^j \otimes \rho_{C_R^j}^j$ (mutually orthogonal across $j$), we obtain $\rho_{ABC} = \sum_j q_j \, \rho_A^j \otimes \rho_B^j \otimes \rho_C^j$.

*Step 2 (Connected components).* Applying HJPW to $I(A:J\mid B)_\tau = 0$ yields an orthogonal decomposition $\mathrm{supp}(\rho_B) = \bigoplus_k \mathcal{H}_{B_L^k} \otimes \mathcal{H}_{B_R^k}$ (with block projectors $\Pi_k^B$) and $\tau_{ABJ} = \bigoplus_k r_k \, \tau_{AB_L^k}^k \otimes \tau_{B_R^k J}^k$ ($r_k > 0$). Since $J$ is classical, write $\tau_{B_R^k J}^k = \sum_j r_{j\mid k} \, \sigma_{B_R^k}^{k,j} \otimes \ket{j}\bra{j}_J$. Projecting onto $\ket{j}\bra{j}_J$ gives
$$q_j \, \rho_A^j \otimes \rho_B^j = \bigoplus_k r_k r_{j\mid k} \, \tau_{AB_L^k}^k \otimes \sigma_{B_R^k}^{k,j}.$$
Tracing out $A$ shows that each $\rho_B^j$ is block-diagonal in $\{\Pi_k^B\}$ and $\mathrm{Tr}(\Pi_k^B \rho_B^j) = r_k r_{j\mid k}/q_j$. Sandwiching with $I_A \otimes \Pi_k^B$ and tracing out $B$ shows that whenever $\mathrm{Tr}(\Pi_k^B \rho_B^j) > 0$, we have $\rho_A^j = \mathrm{Tr}_{B_L^k}(\tau_{AB_L^k}^k) =: \alpha_A^k$, independent of $j$.

Define an equivalence relation on $\mathcal{J}$ as the transitive closure of "$j \sim j'$ if there exists $k$ with $\mathrm{Tr}(\Pi_k^B \rho_B^j) > 0$ and $\mathrm{Tr}(\Pi_k^B \rho_B^{j'}) > 0$," and let $\mathcal{U}$ be its equivalence classes. Along each edge, $\rho_A^j = \alpha_A^k = \rho_A^{j'}$, so $\rho_A^j =: \sigma_A^u$ is constant for all $j \in u$. Moreover, distinct classes $u \neq u'$ occupy disjoint sets of blocks $k$, so $\mathrm{supp}(\rho_B^j) \perp \mathrm{supp}(\rho_B^{j'})$ for all $j \in u, j' \in u'$.

Symmetrically, $I(B:J\mid A)_\tau = 0$ gives orthogonal projectors $\{\Pi_\ell^A\}$ spanning $\mathrm{supp}(\rho_A)$ and states $\{\beta_B^\ell\}$ such that every $\rho_A^j$ is block-diagonal in $\{\Pi_\ell^A\}$ and $\mathrm{Tr}(\Pi_\ell^A \rho_A^j) > 0 \implies \rho_B^j = \beta_B^\ell$. For any $u \in \mathcal{U}$, choose $\ell$ with $\mathrm{Tr}(\Pi_\ell^A \sigma_A^u) > 0$; then every $j \in u$ satisfies $\mathrm{Tr}(\Pi_\ell^A \rho_A^j) > 0$, hence $\rho_B^j = \beta_B^\ell =: \sigma_B^u$ is constant on $u$. For $u \neq u'$, no block $\ell$ can have both $\mathrm{Tr}(\Pi_\ell^A \sigma_A^u) > 0$ and $\mathrm{Tr}(\Pi_\ell^A \sigma_A^{u'}) > 0$, because otherwise picking $j \in u, j' \in u'$ would force $\sigma_B^u = \beta_B^\ell = \sigma_B^{u'}$, contradicting $\mathrm{supp}(\sigma_B^u) \perp \mathrm{supp}(\sigma_B^{u'})$. Thus $\{\sigma_A^u\}_u$ have mutually orthogonal supports on $A$, $\{\sigma_B^u\}_u$ on $B$, and setting $p_u = \sum_{j \in u} q_j$, $\sigma_C^u = p_u^{-1}\sum_{j \in u} q_j \rho_C^j$ gives mutually orthogonal supports on $C$ (since $\{\rho_C^j\}_j$ are mutually orthogonal). This proves (1).

*Step 3 (Lift to $ABCD$ and evaluation of $Z$).* Let $\Pi_R^u$ project onto $\mathrm{supp}(\sigma_R^u)$ ($R \in \{A,B,C\}$), set $\Pi_{ABC}^u = \Pi_A^u \otimes \Pi_B^u \otimes \Pi_C^u$, and set $Q = \sum_{u \in \mathcal{U}} \Pi_{ABC}^u$. By (1), $\mathrm{Tr}((\Pi_{ABC}^u \otimes I_D)\rho_{ABCD}) = \mathrm{Tr}(\Pi_{ABC}^u \rho_{ABC}) = p_u$, so $\mathrm{Tr}[(I_{ABC}-Q)\rho_{ABC}] = 0$. Since $\rho_{ABCD} \succeq 0$ and $I_{ABC}-Q \succeq 0$, this forces $((I_{ABC}-Q)\otimes I_D)\rho_{ABCD} = 0$, hence $\rho_{ABCD} = (Q \otimes I_D)\rho_{ABCD}(Q \otimes I_D) = \sum_{u,u'} (\Pi_{ABC}^u \otimes I_D)\rho_{ABCD}(\Pi_{ABC}^{u'} \otimes I_D)$. Thus $\tilde{\rho}_{ABCD} = \sum_u p_u \rho_{ABCD}^u$ is a valid density matrix with $\mathrm{Tr}_D \rho_{ABCD}^u = \sigma_A^u \otimes \sigma_B^u \otimes \sigma_C^u$. For any proper nonempty $K \subsetneq \{A,B,C,D\}$: if $K = \{A,B,C\}$ then $\tilde{\rho}_{ABC} = \rho_{ABC}$ by (1); otherwise some $R \in \{A,B,C\} \setminus K$ is traced out, and $\Pi_R^u \Pi_R^{u'} = 0$ for $u \neq u'$ kills every $u \neq u'$ cross-term in $\rho_{ABCD} = (Q\otimes I_D)\rho_{ABCD}(Q\otimes I_D)$, giving $\tilde{\rho}_K = \rho_K$. This proves (2).

Since $Z$ involves no $S(ABCD)$ term, $Z(\rho_{ABCD}) = Z(\tilde{\rho}_{ABCD})$. For every $K \subseteq \{A,B,C,D\}$ intersecting $\{A,B,C\}$, the blocks $\rho_K^u$ have mutually orthogonal supports across $u$, so $S(K)_{\tilde{\rho}} = H(p) + \sum_u p_u S(K)_{\rho^u}$. Substituting into $Z$:
- $I(A:B\mid C) = I(A:C\mid B) = I(B:C\mid A) = 0$.
- $I(A:B) = H(p) + \sum_u p_u I(A:B)_{\rho^u} = H(p)$ (since $\rho_{AB}^u = \sigma_A^u \otimes \sigma_B^u$).
- $I(A:B\mid D) = H(p) + \sum_u p_u [S(AD)_{\rho^u} + S(BD)_{\rho^u} - S(ABD)_{\rho^u}] - S(D)_\rho$.
- $I(C:D) = S(D)_\rho + \sum_u p_u [S(C)_{\rho^u} - S(CD)_{\rho^u}]$.

Both $H(p)$ and $S(D)_\rho$ cancel identically in $I(A:B\mid D) + I(C:D) - I(A:B)$, yielding
$$Z(\rho_{ABCD}) = \sum_{u \in \mathcal{U}} p_u \bigl[I(A:B\mid D)_{\rho^u} + I(C:D)_{\rho^u}\bigr] \ge 0$$
by SSA and nonnegativity of mutual information, with equality iff every summand vanishes. (Note that introducing the classical variable $U$ in $\omega_{ABCDU} = \sum_u p_u \rho_{ABCD}^u \otimes \ket{u}\bra{u}_U$ writes the two pieces as $I(A:B\mid D) = S(U\mid D)_\omega + \sum_u p_u I(A:B\mid D)_{\rho^u}$ and $I(C:D) = I(U:D)_\omega + \sum_u p_u I(C:D)_{\rho^u}$, where $S(U\mid D)_\omega$ can be strictly positive.) $\square$

*(Remark: In the classical case, Theorem 5 requires no HJPW machinery—only elementary conditional independence—and implies that any classical $Z(p) = 0, \mathrm{Ing}(p) \ge 0$ distribution decomposes via a deterministic $U = u(A) = u(B) = u(C)$ into components where $A,B,C$ are mutually independent, $A \perp B \mid (U,D)$, and $C \perp D \mid U$. Note that $C$ need not be independent of $(A,B)$ given $(U,D)$: e.g., $A,B,C \stackrel{\text{i.i.d.}}{\sim}\mathrm{Bern}(1/2)$ with $D = A \oplus B \oplus C$ satisfies $Z = \mathrm{Ing} = 0$ and $I(C:AB\mid D) = 1$ bit.)*

---

### Theorem 6 (No-Go for Fanizza-style $O(\varepsilon)$ $\varepsilon^2\ln(1/\varepsilon^2)$ perturbations on classical $Z=0, \mathrm{Ing}\ge 0$)
Let $p$ be any finite-alphabet four-party classical distribution with $Z(p) = 0$ and $\mathrm{Ing}(A,B;C,D)_p \ge 0$. Consider any finite-dimensional family of fully separable states
$$\rho_\varepsilon = \sum_{k=1}^m p_k \bigotimes_{R \in \{A,B,C,D\}} \rho_R^k(\varepsilon)$$
with fixed weights $p_k > 0$ ($\sum_k p_k = 1$), allowing arbitrary branch splittings $k \mapsto x(k) \in \mathcal{X}_A \times \mathcal{X}_B \times \mathcal{X}_C \times \mathcal{X}_D$ whose induced law is $p(x) = \sum_{k : x(k)=x} p_k$, and smooth local PSD perturbations around orthonormal bases $\mathcal{B}_R \supseteq \{\ket{r} : r \in \mathrm{supp}(p_R)\}$:
$$\rho_R^k(\varepsilon) = (1 - \varepsilon^2 \alpha_{k,R})\ket{r_k}\bra{r_k} + \varepsilon\bigl(\ket{r_k}\bra{\tau_{k,R}} + \ket{\tau_{k,R}}\bra{r_k}\bigr) + \varepsilon^2 \Sigma_{k,R} + O(\varepsilon^3),$$
where $r_k = x(k)_R$, $\langle r_k \mid \tau_{k,R} \rangle = 0$, $\langle r_k \mid \Sigma_{k,R} \mid r_k \rangle = 0$ (without loss of generality, absorbing any diagonal $O(\varepsilon^2)$ entry into $\alpha_{k,R}$), and $\Sigma_{k,R}^\perp := (I-\ket{r_k}\bra{r_k})\Sigma_{k,R}(I-\ket{r_k}\bra{r_k})$ satisfies $\Delta_{k,R} := \Sigma_{k,R}^\perp - \ket{\tau_{k,R}}\bra{\tau_{k,R}} \succeq 0$ and $\alpha_{k,R} = \mathrm{Tr}(\Sigma_{k,R}^\perp)$ (forced by $\rho_R^k(\varepsilon) \succeq 0$ and $\mathrm{Tr}\,\rho_R^k(\varepsilon)=1$). This covers pure or mixed states, complex amplitudes, arbitrary finite local dimensions, and simultaneous perturbations across all four registers.

Then
$$Z(\rho_\varepsilon) = \kappa \, (-\varepsilon^2 \ln \varepsilon^2) + O(\varepsilon^2) \qquad (\varepsilon \to 0^+)$$
with **$\kappa \ge 0$**. Thus no such perturbation yields a negative $\varepsilon^2\ln(1/\varepsilon^2)$ term.

**Proof.**
*Step 1 (Schur-complement asymptotic formula).* Fix any nonempty subset $I \subseteq \{A,B,C,D\}$ and split $\mathcal{H}_I = \mathcal{V}_0^I \oplus \mathcal{V}_1^I \oplus \mathcal{V}_{\ge 2}^I$, where $\mathcal{V}_0^I = \mathrm{span}\{\ket{z} : z \in \mathrm{supp}(p_I)\}$, $\mathcal{V}_1^I = \mathrm{span}\{\ket{w} \notin \mathcal{V}_0^I : d_H(w, \mathrm{supp}(p_I)) = 1\}$ (basis states in $\bigotimes_{R\in I}\mathcal{B}_R$ at Hamming distance $1$ from $\mathrm{supp}(p_I)$), and $\mathcal{V}_{\ge 2}^I = (\mathcal{V}_0^I \oplus \mathcal{V}_1^I)^\perp$. Write $\rho_I(\varepsilon) = \begin{pmatrix} A & G \\ G^\dagger & H \end{pmatrix}$ in $\mathcal{V}_0^I \oplus (\mathcal{V}_0^I)^\perp$, where $A = P_0 + \varepsilon A_1 + O(\varepsilon^2)$ with $P_0 = \mathrm{diag}(p_I(z))_{z \in \mathrm{supp}(p_I)} \succ 0$ and $\mathrm{diag}(A_1) = 0$.
- The $|\mathrm{supp}(p_I)|$ eigenvalues converging to the positive diagonal entries of $P_0$ contribute $H(p_I) + O(\varepsilon^2)$: for each distinct value $p_0 > 0$ of $P_0$ with spectral projection $\Pi_{p_0}$, the Riesz projection perturbation $P_{p_0}(\varepsilon) = \Pi_{p_0} + \varepsilon P_1 + O(\varepsilon^2)$ satisfies $P_{p_0}(\varepsilon)^2 = P_{p_0}(\varepsilon)$, so $\Pi_{p_0} P_1 + P_1 \Pi_{p_0} = P_1$. Multiplying on both sides by $\Pi_{p_0}$ and by $I - \Pi_{p_0}$ gives $\Pi_{p_0} P_1 \Pi_{p_0} = 0$ and $(I-\Pi_{p_0})P_1(I-\Pi_{p_0}) = 0$; since $\Pi_{p_0}$ commutes with $\rho_I(0)$, this gives $\mathrm{Tr}(P_1 \rho_I(0)) = 0$. Therefore $\sum_{s} (\lambda_s(\varepsilon) - p_0) = \mathrm{Tr}(P_{p_0}(\varepsilon)\rho_I(\varepsilon)) - p_0\,\mathrm{rank}(\Pi_{p_0}) = \varepsilon\,\mathrm{Tr}(\Pi_{p_0} A_1) + O(\varepsilon^2) = O(\varepsilon^2)$ (since $\mathrm{diag}(A_1) = 0$), while $|\lambda_s(\varepsilon) - p_0| = O(\varepsilon)$ by Weyl's inequality, canceling the linear term in $-\lambda\ln\lambda$.
- For the remaining eigenvalues $\nu_j(\varepsilon)$, congruence by $L = \begin{pmatrix} I & -A^{-1} G \\ 0 & I \end{pmatrix}$ (with $\|L - I\|_{\mathrm{op}} = O(\varepsilon)$) satisfies $L^\dagger \rho_I(\varepsilon) L = \mathrm{diag}(A, S(\varepsilon))$, where the Schur complement is $S(\varepsilon) = H - G^\dagger A^{-1} G \succeq 0$. For $w \in \mathcal{V}_1^I$ and $v \in \mathcal{V}_{\ge 2}^I$, the scaling is $G_{z,w} = \varepsilon (B_1)_{z,w} + O(\varepsilon^2)$, $G_{z,v} = O(\varepsilon^2)$, $H_{w,w'} = \varepsilon^2 (D_2)_{w,w'} + O(\varepsilon^3)$, $H_{w,v} = O(\varepsilon^3)$, and $H_{v,v'} = O(\varepsilon^4)$ (because Hamming distance $\ge 2$ gives $\langle w_R|\rho_R^k|w_R\rangle = O(\varepsilon^2)$ on at least two coordinates). Thus $S(\varepsilon) = (\varepsilon^2 S_2 \oplus 0) + O(\varepsilon^3)$ with $S_2 = D_2 - B_1^\dagger P_0^{-1} B_1 \succeq 0$.
- Applying Ostrowski's theorem to $\rho_I(\varepsilon) = (L^{-1})^\dagger \mathrm{diag}(A, S(\varepsilon)) L^{-1}$ gives $\nu_j(\varepsilon) = (1 + O(\varepsilon))\lambda_j(S(\varepsilon))$, and Weyl's inequality gives $|\lambda_j(S(\varepsilon)) - \varepsilon^2 \mu_j| = O(\varepsilon^3)$ where $\{\mu_j\}$ are the eigenvalues of $S_2 \oplus 0$. Summing $-\nu_j\ln\nu_j$ over the finitely many $j$ (each $\mu_j > 0$ gives $\mu_j(-\varepsilon^2\ln\varepsilon^2) + O(\varepsilon^2)$, and each $\mu_j = 0$ gives $0 \le \nu_j \le C\varepsilon^3$, hence $o(\varepsilon^2)$) gives
$$S(\rho_I(\varepsilon)) = H(p_I) + \mathrm{Tr}(S_2^I)(-\varepsilon^2 \ln \varepsilon^2) + O(\varepsilon^2).$$
Crucially, off-diagonal cross-register entries in $S_2^I$ (between single excitations on distinct $R, R' \in I$) do not affect $\mathrm{Tr}(S_2^I)$.

Computing each diagonal entry $(D_2 - B_1^\dagger P_0^{-1} B_1)_{w,w}$ for $w \in \mathcal{V}_1^I$ and splitting over the unique coordinate $R \in I$ with $d_H(x(k)_I, w) = 1$ (writing $y = w_{I\setminus\{R\}}$, $u = w_R$, $t_{k,R,u} := \langle u \mid \tau_{k,R} \rangle \in \mathbb{C}$, and $G_{I,y} := \{r : (y,r) \in \mathrm{supp}(p_I)\}$, noting $u \notin G_{I,y}$ because $w \notin \mathrm{supp}(p_I)$), we obtain $(B_1)_{(y,r), w} = \sum_{k:x(k)_I=(y,r)} p_k t_{k,R,u}^*$ and hence
$$\mathrm{Tr}(S_2^I) = \sum_{R \in I} \sum_{y \in \mathrm{supp}(p_{I\setminus\{R\}})} \sum_{u \in \mathcal{B}_R \setminus G_{I,y}} \Biggl[\sum_{r \in G_{I,y}} p_I(y,r)\,\mathrm{Var}(t_{\cdot,R,u} \mid X_I=(y,r)) + \sum_{k : x(k)_{I\setminus\{R\}}=y} p_k \langle u \mid \Delta_{k,R} \mid u \rangle\Biggr].$$
(When $I=\{R\}$, $y = \emptyset$ and $G_{\{R\},\emptyset} = \mathrm{supp}(p_R)$.) Since $Z(p) = 0$, summing over $I$ with coefficients $c_I$ yields $\kappa = \kappa_{\mathrm{coh}} + \kappa_{\mathrm{mix}}$, where:
$$\kappa_{\mathrm{mix}} = \sum_{R} \sum_{k=1}^m p_k \sum_{u \in \mathcal{B}_R \setminus \{r_k\}} \langle u \mid \Delta_{k,R} \mid u \rangle \Biggl(\sum_{I \ni R :\, u \notin G_I(x(k))} c_I\Biggr),$$
with $G_I(x) := G_{I, x_{I\setminus\{R\}}}$, and
$$\kappa_{\mathrm{coh}} = \sum_{R \in \{A,B,C,D\}} \sum_{r \in \mathrm{supp}(p_R)} \sum_{u \in \mathcal{B}_R \setminus \{r\}} L_{R,r,u}(t_{\cdot,R,u}), \qquad L_{R,r,u}(t) := \sum_{I \ni R} c_I V_r^u(t \mid I\setminus\{R\}),$$
where $V_r^u(t \mid Y) := \sum_{y : u \notin G_y} \Pr(X_R=r, X_Y=y)\,\mathrm{Var}(t \mid X_R=r, X_Y=y)$ (taking $G_y = \{r' : p(X_R=r', X_Y=y) > 0\}$; expectation and variance are under the branch law $p_k$ on $k \in \{1,\dots,m\}$).

*Step 2 ($\kappa_{\mathrm{mix}} \ge 0$).* For each $R, k, u \neq r_k$, we have $\langle u \mid \Delta_{k,R} \mid u \rangle \ge 0$. If $u \notin \mathrm{supp}(p_R)$, then $u \notin G_I(x(k))$ for all $I \ni R$, so $\sum_{I \ni R} c_I = 0$ by balance. If $u \in \mathrm{supp}(p_R)$, define $x^* = (x(k)_{-R}, u)$ and the valid classical law $p_\eta = (1-\eta)p + \eta\delta_{x^*}$ ($\eta \in (0,1)$). A subset marginal $p_{\eta, I}$ gains a new atom iff $I \ni R$ and $u \notin G_I(x(k))$, so $0 \le Z(p_\eta) = Z(p_\eta) - Z(p) = \eta\ln(1/\eta)\bigl(\sum_{I \ni R : u \notin G_I(x(k))} c_I\bigr) + O(\eta)$, forcing the coefficient to be $\ge 0$ as $\eta \to 0^+$.

*Step 3 ($\kappa_{\mathrm{coh}} \ge 0$).* Two elementary tools suffice for any complex random variable $t$:
- *(Conditional-variance bounds for $V_r^u$)* Let $Y \subseteq Z$, and for any $z$ write $y(z)$ for its projection onto $Y$. Whenever every $z$ with $\Pr(X_R=r, X_Z=z) > 0$ and $u \notin G_z$ also satisfies $u \notin G_{y(z)}$ (in particular, whenever $u \notin G_y$ for all $y$ with $\Pr(X_R=r, X_Y=y) > 0$), the law of total variance gives
  $$\begin{aligned}
  V_r^u(t \mid Y) &\ge \sum_{y : u \notin G_y} \sum_{\substack{z \text{ ext } y \\ \Pr(X_R=r,X_Z=z)>0}} \Pr(X_R=r, X_Z=z)\,\mathrm{Var}(t \mid X_R=r, X_Z=z) \\
  &= \sum_{\substack{z : \Pr(X_R=r,X_Z=z)>0 \\ u \notin G_{y(z)}}} \Pr(X_R=r, X_Z=z)\,\mathrm{Var}(t \mid X_R=r, X_Z=z) \ge V_r^u(t \mid Z),
  \end{aligned}$$
  since $\{z : \Pr(X_R=r, X_Z=z)>0,\, u \notin G_z\} \subseteq \{z : \Pr(X_R=r, X_Z=z)>0,\, u \notin G_{y(z)}\}$ and variances are nonnegative. Moreover, unconditionally for every $Y$,
  $$V_r^u(t \mid Y) \le \sum_{y : \Pr(X_R=r,X_Y=y)>0} \Pr(X_R=r, X_Y=y)\,\mathrm{Var}(t \mid X_R=r, X_Y=y) \le p_R(r)\,\mathrm{Var}(t \mid X_R=r).$$
- *(Orthogonal ANOVA decomposition for independent $X, Y$)* Writing $f = \mathbb{E}[t\mid X,Y]$, $f_0 = \mathbb{E}[t]$, $f_X = \mathbb{E}[t\mid X]-f_0$, $f_Y = \mathbb{E}[t\mid Y]-f_0$, $f_{XY} = f - f_0 - f_X - f_Y$, and $r_{\mathrm{res}} = t - f$, mutual orthogonality in $L^2$ gives nonnegative variances $\sigma_X^2, \sigma_Y^2, \sigma_{XY}^2, \sigma_{\mathrm{res}}^2$ with $\mathrm{Var}(t) = \sigma_X^2+\sigma_Y^2+\sigma_{XY}^2+\sigma_{\mathrm{res}}^2$, $\mathbb{E}[\mathrm{Var}(t\mid X)] = \sigma_Y^2+\sigma_{XY}^2+\sigma_{\mathrm{res}}^2$, $\mathbb{E}[\mathrm{Var}(t\mid Y)] = \sigma_X^2+\sigma_{XY}^2+\sigma_{\mathrm{res}}^2$, and $\mathbb{E}[\mathrm{Var}(t\mid XY)] = \sigma_{\mathrm{res}}^2$. Therefore:
  $$\begin{aligned}
  -2\mathrm{Var}(t) + 3\mathbb{E}[\mathrm{Var}(t\mid X)] + 3\mathbb{E}[\mathrm{Var}(t\mid Y)] - 4\mathbb{E}[\mathrm{Var}(t\mid XY)] &= \sigma_X^2 + \sigma_Y^2 + 4\sigma_{XY}^2 \ge 0, \tag{A}\\
  2\mathbb{E}[\mathrm{Var}(t\mid X)] + 3\mathbb{E}[\mathrm{Var}(t\mid Y)] - 4\mathbb{E}[\mathrm{Var}(t\mid XY)] &= 3\sigma_X^2 + 2\sigma_Y^2 + 5\sigma_{XY}^2 + \sigma_{\mathrm{res}}^2 \ge 0, \tag{A'}\\
  \mathbb{E}[\mathrm{Var}(t\mid X)] + \mathbb{E}[\mathrm{Var}(t\mid Y)] - \mathbb{E}[\mathrm{Var}(t\mid XY)] - \mathrm{Var}(t) &= \sigma_{XY}^2 \ge 0. \tag{B}
  \end{aligned}$$

By Theorem 5 (classical case), since $Z(p) = 0$ and $\mathrm{Ing}(p) \ge 0$, there is a partition into components $w \in \mathcal{U}$ determined identically by $A$, $B$, or $C$ (write $w = u(A) = u(B) = u(C)$), such that within each component $w$: (i) $A,B,C$ are mutually independent; (ii) $A \perp B \mid (U=w, D)$; and (iii) $C \perp D \mid (U=w)$. Fix any $R, r \in \mathrm{supp}(p_R), u \in \mathcal{B}_R \setminus \{r\}$:

1. **$R = A$ (and symmetrically $R = B$):** Let $w = u(r)$. We have
   $$L_{A,r,u}(t) = -2V_r^u(t\mid\emptyset)+3V_r^u(t\mid B)+3V_r^u(t\mid C)-4V_r^u(t\mid BC)+V_r^u(t\mid D)-V_r^u(t\mid BD).$$
   - *Subcase 1a ($u \in \mathrm{supp}(p_A)$ and $u(u) = w$):* Since $p_A(u)>0$, $V_r^u(t\mid\emptyset) = 0$. By (i), $p(A=u, B=b) > 0$, $p(A=u, C=c) > 0$, and $p(A=u, B=b, C=c) > 0$ for all $(b,c)$ occurring with $A=r$, so $V_r^u(t\mid B)=V_r^u(t\mid C)=V_r^u(t\mid BC)=0$. For every $(b,d)$ with $p(A=r, B=b, D=d) > 0$, we have $p(U=w, D=d) > 0$ and $p(B=b\mid U=w,D=d) > 0$; since $u(u)=w$, property (ii) gives $p(A=u, B=b, D=d) = p(A=u, D=d)\,p(B=b\mid U=w,D=d)$, so $u \notin G_{bd} \implies u \notin G_d$. The monotonicity bound therefore yields $V_r^u(t\mid D) - V_r^u(t\mid BD) \ge 0$, hence $L_{A,r,u}(t) \ge 0$.
   - *Subcase 1b ($u \notin \mathrm{supp}(p_A)$):* Then $u \notin G_y$ for all $y$ on every $Y \in \{\emptyset, B, C, BC, D, BD\}$. Monotonicity gives $V_r^u(t\mid D) - V_r^u(t\mid BD) \ge 0$, and since $B \perp C \mid (A=r)$ by (i), dividing the remaining four terms by $p_A(r)$ and applying (A) gives $L_{A,r,u}(t) \ge 0$.
   - *Subcase 1c ($u \in \mathrm{supp}(p_A)$ and $u(u) \neq w$):* Here $V_r^u(t\mid\emptyset) = 0$ (since $p_A(u) > 0$), while every $y$ occurring with $A=r$ on $Y \in \{B, C, BC, BD\}$ determines $U = w$, so $p(A=u, Y=y) = 0$ and hence $u \notin G_y$ for all such $y$ on $\{B, C, BC, BD\}$. Applying monotonicity to $B \subseteq BD$ gives $V_r^u(t\mid B) \ge V_r^u(t\mid BD)$, and dropping $V_r^u(t\mid D) \ge 0$ yields $L_{A,r,u}(t) \ge 2V_r^u(t\mid B)+3V_r^u(t\mid C)-4V_r^u(t\mid BC) \ge 0$ by (A') (with $X=B, Y=C$, independent given $A=r$).

2. **$R = C$:** Let $w = u(r)$. We have
   $$L_{C,r,u}(t) = -V_r^u(t\mid\emptyset)-V_r^u(t\mid D)+3V_r^u(t\mid A)+3V_r^u(t\mid B)-4V_r^u(t\mid AB).$$
   If $u \in \mathrm{supp}(p_C)$ and $u(u) = w$, then $p_C(u) > 0$, $p(C=u, D=d) > 0$ for all $d$ with $p(U=w,D=d)>0$ by (iii), and $p(C=u, A=a, B=b) > 0$ for all $(a,b)$ in component $w$ by (i), so every term vanishes. Otherwise ($u \notin \mathrm{supp}(p_C)$ or $u(u) \neq w$), every $y$ occurring with $C=r$ on $Y \in \{A,B,AB\}$ determines $U=w$, so $u \notin G_y$ for all such $y$ on $\{A,B,AB\}$. The unconditional upper bound on both $\emptyset$ and $D$ gives $-V_r^u(t\mid\emptyset)-V_r^u(t\mid D) \ge -2p_C(r)\,\mathrm{Var}(t\mid C=r)$; since $A \perp B \mid (C=r)$ by (i), inequality (A) gives $L_{C,r,u}(t) \ge p_C(r)(\sigma_A^2 + \sigma_B^2 + 4\sigma_{AB}^2) \ge 0$.

3. **$R = D$:** We have $L_{D,r,u}(t) = V_r^u(t\mid A)+V_r^u(t\mid B)-V_r^u(t\mid AB)-V_r^u(t\mid C)$. Since each conditioning variable $A,B,C,AB$ determines $U$ uniquely, $L_{D,r,u}(t) = \sum_{w : p(U=w,D=r)>0} L_{D,r,u}^{(w)}(t)$, where each $L_{D,r,u}^{(w)}$ sums only over $y$ in component $w$. Fix $w$:
   - If $p(U=w, D=u) > 0$, then by (iii), $p(C=c, D=u) > 0$ for all $c$ in component $w$ with $p(C=c, D=r) > 0$, so $V_{r,w}^u(t\mid C) = 0$. Define $S_A = \{a \text{ in } w : p(A=a, D=u) = 0\}$ and $S_B = \{b \text{ in } w : p(B=b, D=u) = 0\}$. Because $p(U=w, D=u) > 0$ and $A \perp B \mid (U=w, D=u)$ by (ii), for every $(a,b)$ in component $w$ we have $p(A=a,B=b,D=u) = p(U=w,D=u)^{-1} p(A=a,D=u)\,p(B=b,D=u)$, hence $u \notin G_{AB}(a,b) \iff a \in S_A \text{ or } b \in S_B$. Setting $q_{ab} := \Pr(A=a, B=b, D=r)$ (for $(a,b)$ in $w$, which implies $U=w$) and applying the law of total variance on each $a \in S_A$ and each $b \in S_B$ gives
     $$V_{r,w}^u(t\mid A) + V_{r,w}^u(t\mid B) \ge \sum_{a \in S_A,\, b:\, q_{ab}>0} q_{ab}\,\mathrm{Var}(t\mid a,b,r) + \sum_{a,\, b \in S_B:\, q_{ab}>0} q_{ab}\,\mathrm{Var}(t\mid a,b,r) \ge \sum_{(a\in S_A \text{ or } b\in S_B):\, q_{ab}>0} q_{ab}\,\mathrm{Var}(t\mid a,b,r) = V_{r,w}^u(t\mid AB),$$
     so $L_{D,r,u}^{(w)}(t) \ge 0$.
   - If $p(U=w, D=u) = 0$ (including $u \notin \mathrm{supp}(p_D)$), then $u \notin G_y$ for all $y$ in component $w$ and all $Y \in \{A,B,C,AB\}$. Dividing by $p(U=w, D=r)$ and conditioning on $(U=w, D=r)$, we have $A \perp B \mid (U=w, D=r)$ by (ii), so inequality (B) gives $\mathbb{E}[\mathrm{Var}(t\mid A)] + \mathbb{E}[\mathrm{Var}(t\mid B)] - \mathbb{E}[\mathrm{Var}(t\mid AB)] \ge \mathrm{Var}(t) \ge \mathbb{E}[\mathrm{Var}(t\mid C)]$, hence $L_{D,r,u}^{(w)}(t) \ge 0$.

Thus $\kappa = \kappa_{\mathrm{coh}} + \kappa_{\mathrm{mix}} \ge 0$. $\square$

*(Sharpness remark: The hypothesis $\mathrm{Ing}(p) \ge 0$ is essential. On the Matúš–Csirmaz 40-atom Ingleton-violating distribution `Ex:L` (`arXiv:1310.5957`) in ordering $(2,3,0,1)$, where $Z = 0.244231 > 0$ and $\mathrm{Ing} = -0.217306 < 0$, all four single-register quadratic forms have strictly negative eigenvalues: `verify_all.py` Section `[6]` gives fresh-direction $\lambda_{\min} = [-8.4\times 10^{-5}, -1.59\times 10^{-4}, -2.1\times 10^{-5}, -4.3\times 10^{-5}]$, and optimizing over all $(r,u)$ pairs gives $[-0.002465, -0.002771, -0.002160, -0.000043]$.)*

---

## 3. Verification of Known Bounds, LP Cones, and Benchmarks

All computations below are reproduced deterministically by `submission/PC-014479/verify_all.py` (1 CPU core, natural logs):

### 3.1 Literature sanity checks (`mpmath`, 50 digits)
- **Fanizza (`arXiv:2612.06097`, Theorem 1.1 & Sec. 3):** On the six-branch five-qubit family (`4c + 1q`), $Z_Q(\rho_0) = 0$ (verified to `2.67e-51`), and $Z_Q(\rho_\varepsilon)$ is strictly negative at $\varepsilon = 10^{-5}, 10^{-6}, 10^{-7}$ (`-7.5105069e-12`, `-2.9439889e-13`, `-5.1369271e-15`), with ratios to $\frac{1}{21}\varepsilon^2\ln\varepsilon^2$ equal to `0.0684972`, `0.223748`, `0.334641` (slow $1/\ln(1/\varepsilon^2)$ approach).
- **Sun (`arXiv:2612.03820`, Remark 1, WLK 10-atom distribution):** Classical $Z = 0.159153609986 > 0$; dual $Z^\perp = Z_E(\Psi) = -0.000287911934156$, matching $\frac{1}{500}\ln\frac{3^6 5^{1430} 7^{28} 241^{482}}{2^{402} 13^{494} 19^{494} 61^{488}}$ to `1.36e-50`.

### 3.2 LP outer-bound hierarchy (`scipy.optimize.linprog` HiGHS, normalized by $\sum_{i=1}^4 S(i) = 1$)
| Cone / constraints | $\min Z$ |
|---|---|
| Mixed 4-party (`SSA + WMO`) | `-0.200000` ($-1/5$) |
| `1c(C)` (`SSA + WMO + clMO(C)`) | `-0.166667` ($-1/6$) |
| `2c(AD)` (`SSA + WMO + clMO(A,D)`) | `-0.153846` ($-2/13$) |
| `2c(CD)` (`SSA + WMO + clMO(C,D)`) | `-0.142857` ($-1/7$) |
| 4-party Shannon (`SSA + MO`) | `-0.125000` ($-1/8$) |
| `Sep-K` (5-party `SSA + MO`, $I(A:B:C:D\mid K)=0$, $S(i\mid K)\ge 0$) | `-0.125000` ($-1/8$) |
| Pure 4-party (`SSA` + complement symmetry) | `0.000000` (Thm. 4) |
| `2c(AB) + Copy(C\|AB)` (5-party `SSA + WMO + clMO(A,B)`) | `0.000000` (Thm. 1) |
| `2c(AC) + Copy(B\|AC)` (5-party `SSA + WMO + clMO(A,C)`) | `0.000000` (Thm. 2) |

This identifies the exact boundary left open by the copy-lemma / pure-SSA method: `2c(CD)+2q(AB)`, `2c(AD)+2q(BC)` (sym. `2c(BD)+2q(AC)`), `1c+3q`, and `4q`.

### 3.3 Classical $Z/|\mathrm{Ing}|$ benchmarks (all verified in `verify_all.py`, Section `[9]`)
Because $Z = \mathrm{Ing} + I(A:B\mid C)+I(A:C\mid B)+I(B:C\mid A)$, finding $Z < 0$ is equivalent to finding a state with $\mathrm{Ing} < 0$ and $Z/|\mathrm{Ing}| < 0$ (whereas classical distributions always satisfy $Z/|\mathrm{Ing}| \ge 0$ when $\mathrm{Ing} < 0$).

| Distribution | Support / dims | $Z$ | $\mathrm{Ing}$ | $Z/|\mathrm{Ing}|$ |
|---|---|---:|---:|---:|
| Matúš–Csirmaz `Ex:4at`, $p=0.350457$ (`1310.5957`) | 4 atoms, `(2,2,2,2)` | `0.169828` | `-0.116474` | `1.458075` |
| Matúš–Csirmaz `Ex:4at`, $p=1/3$ | 4 atoms, `(2,2,2,2)` | `0.169899` | `-0.117783` | `1.442475` |
| Mao–Hassibi $S_5$ quadruple $(G_1,G_2;G_3,G_4)$ (`0910.1335`) | $S_5$ cosets | `1.257217` | `-0.064539` | `19.480107` |
| Matúš–Csirmaz `Ex:L` 40-atom, perm $(2,3,0,1)$ (`1310.5957`) | 40 atoms, `(4,4,4,4)` | `0.244231` | `-0.217306` | `1.123901` |
| `Ex:L` 24-atom ($s=t=0$, $8(p,q,r)=(0.77050,0.21724,0.01226)$) | 24 atoms, `(4,4,4,4)` | `0.226615` | `-0.234778` | `0.965232` |
| Symmetric 6-atom (`(0.38,0.48,0.14)`) | 6 atoms, `(2,3,2,3)` | `0.114071` | `-0.132071` | `0.863713` |
| Symmetric 6-atom (optimized: `(0.37595,0.47681,0.14724)`) | 6 atoms, `(2,3,2,3)` | `0.113544` | `-0.131934` | `0.860612` |
| Symmetric 10-atom (optimized, `(2,3,2,3)`) | 10 atoms, `(2,3,2,3)` | `0.104594` | `-0.127552` | `0.820012` |
| 16-atom `b4` (`(2,3,2,4)`, from orthogonal search) | 16 atoms, `(2,3,2,4)` | `0.09855902` | `-0.12315175` | `0.80030545` |

The 6-atom distribution is `(0,0,0,0),(1,1,1,1): w_0/2`, `(0,2,0,2),(1,2,1,2): w_1/2`, `(0,2,1,0),(1,2,0,1): w_2/2`; the 10-atom distribution adds `(0,0,1,0),(1,1,0,1)` and `(0,1,1,0),(1,0,0,1)`; and the 16 explicit probabilities of `b4` are hardcoded and verified in `verify_all.py`.

---

## 4. Exploratory Numerical Search Scope (Non-Proof)

The following exploratory searches were run during this study (scripts in `.tmp/PC-014479/`, plus independent orthogonal checks in `.tmp/PC-014479_alt/` by `triage-qi`), finding **zero** states with $Z < 0$:
- **Perturbation scans on classical $Z=0$ laws:** finite-group coset quadruples from $S_3, D_8, A_4, S_4, A_5, S_5$, plus 5000 sparse random optimized classical laws (515 with $Z=0$, 0 with $\mathrm{Ing}<0$). No genuine negative eigenvalue of $Q_{R,r,u}$ was found (consistent with Theorem 6; small numerical artifacts at $p_i \sim 10^{-13}$ disappeared upon enforcing $p_i \ge 10^{-4}$).
- **Group-covariant separable states:** abelian sumset states over $\mathbb{Z}_2, \dots, \mathbb{Z}_2^4$ ($n \le 16$), non-abelian class-function separable states on $S_3, D_8, Q_8, A_4, A_5, S_4, S_5, \mathrm{PSL}(2,7)$, perturbed Mao–Hassibi $S_5$, and 300 random $S_4$-covariant pure product states — all gave $\mathrm{Ing} \ge 0$ and $Z \ge 0$.
- **Direct Gram-matrix optimization (fully separable & general 4-qubit entangled):** multi-start PyTorch/SciPy searches across `2c(CD)+2q(AB)`, `2c(AD)+2q(BC)`, `1c+3q`, and `4q` ($d=2,3,4$) seeded from `Ex:4at`, `Ex:L`, the 6-atom family, and random initializations (plus general rank-2..16 entangled 4-qubit states, which reached $\mathrm{Ing}/S = -0.15478$ with $Z/|\mathrm{Ing}| \ge 1.4595$). No state achieved $Z < 0$ or beat the classical `b4` ratio `0.80030545`.
- **Diagnostic lesson (support drift vs. eigenbasis dephasing):** Comparing quantum $Z/|\mathrm{Ing}|$ to `CL(argmax)` creates large illusory gaps because smooth unitary rotations drift into tighter classical distributions (e.g., `.tmp/PC-014479/best_q48.npz` gave $Z/|\mathrm{Ing}| = 0.92634729$ quantum vs. `0.92629666` after local marginal eigenbasis dephasing, difference $+0.00005064$). Moreover, although a specific quantum state can sit below its *own* eigenbasis dephasing (e.g., `.tmp/PC-014479/best_exl_q.npz` gave `0.94796206` vs. eigenbasis dephasing `1.34376807`), it remained well above the classical minimum `0.80030545`.

*(Note on prior structured classes: as reviewed in Fanizza `arXiv:2612.06097`, Sec. 2 and Appendix A, every balanced classical entropy inequality — in particular $Z \ge 0$ — also holds for stabilizer states [Gross–Walter 2013, cited in `2612.06097`], bosonic Gaussian states [Rubboli et al. 2026 & Chan 2003, cited in `2612.06097`], and fermionic Gaussian states [`2612.06097`, Appendix A].)*

---

## 5. Remaining Open Gap

Proving or disproving $Z(\rho_{ABCD}) \ge 0$ for all finite-dimensional fully separable four-party states reduces to the regimes not covered by Theorems 1–5 and structured families above:
- `2c(CD) + 2q(AB)` and `2c(AD) + 2q(BC)` (sym. `2c(BD) + 2q(AC)`),
- `1c + 3q`,
- general `4q` fully separable states (note that the tightest classical ratios $Z/|\mathrm{Ing}| \approx 0.8003$ live in `(2,3,2,4)` with $\mathrm{Ing} < 0$, where all four single-register $\varepsilon^2\ln(1/\varepsilon^2)$ Hessians can have negative eigenvalues as on `Ex:L`, though no non-perturbative quantum perturbation was found to drive $Z$ below $0$).

---

## 6. Reproducibility

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-014479/verify_all.py
```

The script is fully self-contained (stdlib, `numpy`, `scipy`, `mpmath`), deterministic (fixed seed `20261225`), uses 1 core, completes in a few seconds, and exits with code `0` and `ALL CHECKS PASSED.`.

---

## 7. References (directly opened)

1. M. Fanizza, *Quantum entropies violate classical entropy inequalities without entanglement*, `arXiv:2612.06097` (LaTeX source inspected directly).
2. H. Sun, *Which Classical Entropy Inequalities Hold for Quantum States? A Five-Party Counterexample and the Pure Gaussian Cone*, `arXiv:2612.03820` (LaTeX source inspected directly).
3. P. Hayden, R. Jozsa, D. Petz, and A. Winter, *Structure of states which satisfy strong subadditivity of quantum entropy with equality*, *Commun. Math. Phys.* **246**(2), 359–374 (2004), `arXiv:quant-ph/0304007` (DOI `10.1007/s00220-004-1049-z`; arXiv abstract/metadata page inspected directly).
4. F. Matúš and L. Csirmaz, *Entropy region and convolution*, `arXiv:1310.5957` (LaTeX source inspected directly).
5. W. Mao and B. Hassibi, *Violating the Ingleton Inequality with Finite Groups*, `arXiv:0910.1335` (LaTeX source inspected directly).

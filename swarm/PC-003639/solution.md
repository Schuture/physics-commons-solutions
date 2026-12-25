# Algebraic Bethe Ansatz Structure of Medium-Range Spin-Chain Transfer Matrices

**Problem:** PC-003639 — *Algebraic Bethe ansatz from medium-range spin-chain transfer matrices*  
**Verdict:** `partial`

## Executive Summary

We analyze the medium-range Lax operators, monodromy matrices, and $R$-matrices **directly** (with no non-local mapping to a shorter ordinary XXZ chain) for both:

1. **Constrained range-4 model (the decisive test):** the Rydberg-constrained XXZ chain (`arXiv:2405.15848`, `cond-mat/9904042`, `arXiv:0706.2178`).
2. **Unconstrained range-3 companion:** the hard-rod deformed XXZ chain (`arXiv:2108.13724`, `arXiv:2611.29351`), which reduces at $\Delta = 0$ ($\eta = i\pi/2$) to the folded XXZ / $|U|=1$ Bariev model.

### What is rigorously proved

- **Range-4 constrained XXZ (Theorems 1–4, Propositions 1–2):**
  1. **Exact Lax operator, sign correction, and $R$-matrix (Sec. 1–2):** We identify a sign typo in `arXiv:2405.15848` Eq. (`eq:Laxr4`): the coefficient of $P_a P_b P_c$ must be $-(1 - 1/g)$ rather than $+(1 - 1/g)$, as the literal sign fails transfer-matrix commutativity at $L=6, a=0.7$ ($\|[t(0.2), t(0.5)]\|_\infty = 2.325 \times 10^{-3}$). Under standard right-to-left composition, $\mathcal{P}_{aj}\mathcal{P}_{bj}\mathcal{P}_{cj}|a'b'c'j'\rangle = |b'c'j'a'\rangle$ already matches $T_A = \mathcal{L}_{A,L-1}\cdots\mathcal{L}_{A,0}$. We also note a spurious factor of $i$ in `arXiv:0706.2178` Eq. (`c10`) for $M(k)$ (and a $\cos 2k_i$ typo in `cond-mat/9904042` Eq. (8)). We obtain the unique (within $\Pi_{BA} R_{AB} \Pi_{AB}$) 53-entry symbolic projected $25\times 25$ $R$-matrix $R_{AB}(u,v)$ and verify symbolically the $RLL$ relation (`0/123` nonzero entries fail), braiding unitarity in both directions (`0/625`, `0/625`), and regularity (`0/625`), plus numerical $125\times 125$ YBE ($1.15\times 10^{-14}$) and full unprojected $L=4$ $RTT$ ($4.52\times 10^{-16}$ at $a=0.8$, $1.05\times 10^{-15}$ at $a=0$). We prove $\mathbb{A}_1^2 = 0$, so the unprojected trace $\hat{t}(v) = \operatorname{tr}_A \hat{T}_A(v)$ preserves the Rydberg subspace $\mathcal{H}^{(\Pi)}$ automatically (zero leakage at $L=6$).
  2. **Exact `tWDK` $RTT$ exchange algebra and naive 2-term ABA obstruction (Sec. 3):** Transforming the 5-dimensional auxiliary space to the basis $(e_0, e_D, e_{\tilde W}, e_3, e_4)$, we derive the exact all-$L$ operator identity
     $$A(u)B_D(v) = L(u,-v)\,B_{\tilde W}(v)A(u) - \frac{g(u)g(v)^2}{uv(u-v)}\,B_{\tilde W}(u)A(v)$$
     directly from $R_{AB}(u,v)$ by eliminating $A(v)B_D(u)$ between two $RTT$ equations. We prove an exact **no-go result for naive single-entry 6-vertex ABA** at $M=1$: the off-shell defect $(t(u) - \Lambda_1(u,z))|\Psi_1(z)\rangle$ is proportional to $(z^L - 1)$ and spans a 3-dimensional subspace $\operatorname{span}\{B_{\tilde W}(u)|0\rangle, B_K(u)|0\rangle, B_3(u)|0\rangle\}$ with $z$-dependent coefficients (not a scalar multiple of $B_D(u)|0\rangle$ or $B(u)|0\rangle$). We further verify universal $x_1 \ge 1$ coefficients for $M=1,\dots,5$, exact $M=3$ off-shell corrections using $(F_1, F_2, F_3) = (T_{001,101}, T_{010,101}, T_{100,101})$, and an obstruction at $M=5, L=12$ where the $x_1=0$ defect leaves $\operatorname{span}\{B_3, F_1, F_2, F_3\}|\Psi_4\rangle$ with relative residual `0.188`.
  3. **Exact all-$L$, all-$n$ MPO$\times$MPS intertwiner theorem (Sec. 4, Theorem 1):** Directly from the $5\times 5$ Lax operator $\hat{\mathcal{L}}_j(v)$ acting on the $2^n$-dimensional Alcaraz–Lazo Zamolodchikov–Faddeev (ZF) algebra $\mathcal{A}_n = \langle E, \hat{X}_1, \dots, \hat{X}_n\rangle$, we construct explicit $5\times 2$ and $2\times 5$ intertwiners $\mathcal{R}, \mathcal{L}$ ($\mathcal{L}\mathcal{R} = I_2\otimes I$) satisfying:
     - exact rank-1 nilpotent decomposition $\mathbb{A}_0 = \mathcal{R}\operatorname{diag}(E, -vE)\mathcal{L} + \frac{g}{v}CW$ with $W\mathcal{R} = \mathcal{L}C = WC = W\mathbb{A}_1 = W\mathbb{A}_0 = W\mathbb{K}_{\text{per}} = \mathbb{K}_{\text{per}}C = 0$,
     - exact $2\times 2$ block upper-triangularization $\mathcal{L}\mathbb{A}_1\mathcal{R} = \begin{pmatrix}\sum_k L(v,z_k)B_k & -(g^2/v)E \\ 0 & -v\sum_k M(v,z_k)B_k\end{pmatrix}$ for **all** $n\ge 0$, where the $(1,0)$ block vanishes by the single 2-body identity $c(z_j,z_k) + S(z_k,z_j)c(z_k,z_j) = 0$.
     Together with the **on-shell cyclic lemma** for $\omega(O) = \langle\mathrm{full}|O|\emptyset\rangle$ (which holds if and only if the Bethe equations $z_k^L = \prod_{j\neq k} S(z_j, z_k)$ are satisfied), this proves directly from $\hat{\mathcal{L}}_j(v)$ for **all $L \ge 2$ and all $n \ge 0$** (under generic distinct nonzero roots with $1+az_j+z_jz_k\neq 0$ and $v \notin \{0, -z_1, \dots, -z_n\}$):
     $$\hat{t}(v)|\Psi_n^{\mathrm{on}}(z_1,\dots,z_n)\rangle = \left[\prod_{k=1}^n L(v,z_k) + (-v)^L\prod_{k=1}^n M(v,z_k)\right]|\Psi_n^{\mathrm{on}}(z_1,\dots,z_n)\rangle,$$
     reproducing the exact eigenvalues and Bethe equations of `cond-mat/9904042` and `arXiv:0706.2178`. Off-shell at $n=1$ ($y \ge 2$), the $(0,1)$ entry yields the exact wraparound defect proportional to $z_1^{-L} - 1$.
  4. **Exact $M$-independent monodromy raising operator $B_{\mathrm{per}}(v)$ (Sec. 4, Theorem 2):** The single linear combination of monodromy entries
     $$B_{\mathrm{per}}(v) = \operatorname{tr}_A\!\big(K_{\mathrm{per}}(v)\hat{T}_A(v)\big) = T_{000,010}(v) - \frac{g(v)}{v}\big(T_{000,100}(v) + T_{001,101}(v)\big)$$
     satisfies the exact intertwining relations $\mathbb{K}_{\mathrm{per}}\mathcal{R} = \mathcal{R}(\sigma^-\otimes I)$ and $\mathcal{L}\mathbb{K}_{\mathrm{per}} = (\sigma^-\otimes I)\mathcal{L}$ for all $n \ge 0$. Applying the same cyclic lemma proves for **all $L \ge 2$, all $n \ge 0$**, and all $v \notin \{0, -z_1, \dots, -z_n\}$:
     $$\Pi B_{\mathrm{per}}(v)|\Psi_n^{\mathrm{on}}(z_1,\dots,z_n)\rangle = -\frac{g(v)^2}{v}\left(\prod_{k=1}^n L(v,z_k)\right)|\Psi_{n+1}(-v, z_1,\dots,z_n)\rangle.$$
     We prove $\mathbb{A}_1^2 = 0$ prevents all bulk adjacent violations $(j, j+1)$ ($j=0,\dots,L-2$); only the seam pair $(L-1, 0)$ requires the outer projector $\Pi$.

- **Unconstrained range-3 hard-rod XXZ (Sec. 5, Proposition 3):**
  Verifying symbolically all 26 nonzero entries of `arXiv:2108.13724` Eq. (`R-hrdXXZ`) (`RLL`: `0/69`, unitarity: `0/256`, regularity: `0/256`, YBE: $1.62\times 10^{-14}$, $L=4$ $RTT$: $1.31\times 10^{-16}$), we identify the single commuting monodromy entry $B_{\mathrm{HR}}(v) \equiv T_{00,11}(v)$ satisfying exact closed $RTT$ relations directly from $R_{BA}(v,u)$:
  - $[B_{\mathrm{HR}}(u), B_{\mathrm{HR}}(v)] = 0$,
  - $A(u)B_{\mathrm{HR}}(v) = \rho_7(v,u)^{-1} B_{\mathrm{HR}}(v)A(u) - (\rho_5/\rho_7)(v,u) B_{\mathrm{HR}}(u)A(v) - (\rho_4/\rho_7)(v,u) T_{01}(u)T_{02}(v)$,
  - $D_3(u)B_{\mathrm{HR}}(v) = \rho_7(u,v)^{-1} B_{\mathrm{HR}}(v)D_3(u) - (\rho_5/\rho_7)(u,v) B_{\mathrm{HR}}(u)D_3(v) - (\rho_4/\rho_7)(u,v) T_{13}(u)T_{23}(v)$,
  - $D_1(u)B_{\mathrm{HR}}(v) = \rho_6(u,v)T_{13}(v)T_{01}(u) + \rho_5(u,v)D_1(v)B_{\mathrm{HR}}(u)$,
  - $D_2(u)B_{\mathrm{HR}}(v) = \rho_6(u,v)T_{23}(v)T_{02}(u) + \rho_5(u,v)D_2(v)B_{\mathrm{HR}}(u)$.
  We verify the exact identities $L_0(u, c(v)) = \rho_7(v,u)^{-1}$ and $\rho_7(v_k, v_j)/\rho_7(v_j, v_k) = S_{2,2}(c(v_j), c(v_k))$, reproduce the periodic eigenvalues and Bethe equations of `arXiv:2108.13724` Eq. (`bondBetheeq2`) for $N=1,\dots,4$ and $L=7,\dots,11$ (`7.4e-16`–`5.2e-15`), and show numerically (for $N=1,\dots,4, L=7,\dots,10$, to `3.6e-15`) that $B_{\mathrm{HR}}(v_1)\cdots B_{\mathrm{HR}}(v_N)|0\rangle$ equals the exact **off-shell** $N$-hard-rod Bethe state on all non-wraparound configurations ($0 \le x_1 < \dots < x_N \le L-2$, $x_{r+1}-x_r \ge 2$) with exact prefactor $\prod_k b(v_k) \prod_{j<k}\rho_7(v_k, v_j)^{-1}$ — and shifts immobile single particles ($T_{00,10}|0\rangle = |0\rangle$, $T_{00,01}|0\rangle = |1\rangle$) by $+2$ sites cleanly (`err = 0.0` at $N=1, M=1, L=8$). In the flipped convention, the $n=1$ 1-magnon intertwiner is $3\times 3$ with **identically zero** nilpotent remainder ($\mathcal{N} = 0$).

### Why the verdict is `partial` (honest gap)

Neither construction yet constitutes a **complete closed off-shell periodic ABA** built purely by iterating monodromy creation operators on $|0\rangle$ and cancelling unwanted terms via $RTT$:

1. For **range-4 constrained XXZ**, $B_{\mathrm{per}}(v_1)\cdots B_{\mathrm{per}}(v_M)|0\rangle$ does **not** equal $|\Psi_M(-v_1,\dots,-v_M)\rangle$ (at $L=8, M=3$, relative error is `0.981`) because Theorem 2 requires the input state $|\Psi_{n}^{\mathrm{on}}\rangle$ to satisfy the $n$-magnon Bethe equations before applying $B_{\mathrm{per}}(v)$. Moreover, no naive 1-entry 6-vertex exchange relation works even at $M=1$, and our $M=5, L=12$ test shows the $x_1=0$ unwanted term leaves $\operatorname{span}\{B_3, F_1, F_2, F_3\}|\Psi_4\rangle$. We have **not** proven whether a more elaborate (e.g., nested, dynamical, or higher-auxiliary-matrix) closed off-shell $RTT$-ABA exists.
2. For **range-3 hard-rod XXZ**, $B_{\mathrm{HR}}(v_1)\cdots B_{\mathrm{HR}}(v_N)|0\rangle$ **is** exact off-shell on non-wraparound configurations, but it omits all configurations containing a wraparound rod at $(L-1, 0)$, and the extra terms $T_{01}T_{02}$, $T_{13}T_{23}$, $D_1$, and $D_2$ in the periodic $RTT$ exchange are individually nonzero on periodic Bethe eigenstates (e.g. $\|D_1|\Psi\rangle\|/\|\Psi\| = 0.021\text{–}0.351$). We have also **not** constructed a closed proof of the off-shell formula for $B_{\mathrm{HR}}(v_1)\cdots B_{\mathrm{HR}}(v_N)|0\rangle$ or extended it to arbitrary $(N, M)$ mixed sectors on a periodic chain.
3. For the **other models** in `arXiv:2405.15848` (double golden chain) and `arXiv:2611.29351` (3-state antiferromagnet, Rydberg-blockade ladder, and deformed $\tilde{H}^{\mathrm{ECA}}(v_0)$), no ABA construction is given here.

---

## 1. Range-4 Constrained XXZ: Lax Operator, Corrections, and $R$-Matrix

Use local basis $|0\rangle = |\uparrow\rangle$ (empty), $|1\rangle = |\downarrow\rangle$ (Rydberg excitation), projectors $P = |0\rangle\langle 0|$, $N = |1\rangle\langle 1|$, and raising/lowering operators $\sigma^+ = |0\rangle\langle 1|$, $\sigma^- = |1\rangle\langle 0|$. The periodic Rydberg-blockade subspace is $\mathcal{H}^{(\Pi)} = \operatorname{span}\{|n_0,\dots,n_{L-1}\rangle : n_j n_{j+1} = 0\;\forall j \in \mathbb{Z}_L\}$, where indices are read modulo $L$.

### 1.1 Rescaled $5\times 5$ Lax operator and corrections to `arXiv:2405.15848`

In `arXiv:2405.15848` Eq. (`eq:Laxr4`), the $b=0$ constrained XXZ Lax operator is written as
$$\mathcal{L}_{abcj}(u) = \mathcal{P}_{aj}\mathcal{P}_{bj}\mathcal{P}_{cj}\!\left(1 - u P_a\sigma_b^-\sigma_c^+ P_j - \frac{u}{g(a,u)} P_a\sigma_b^+\sigma_c^- P_j + \left(1 - \frac{1}{g(a,u)}\right) P_a P_b P_c\right),$$
with $g(a,u) = 1 - au + u^2$. Under standard right-to-left operator composition, $\mathcal{P}_{aj}\mathcal{P}_{bj}\mathcal{P}_{cj}|a'b'c'j'\rangle = |b'c'j'; a'\rangle$ (verified on all 16 basis states in `verify_cxxz_aba.py`), which already matches the sweep direction $j = 0 \to L-1$ of $T_A(u) = \mathcal{L}_{A,L-1}(u)\cdots \mathcal{L}_{A,0}(u)$ (consistent with `arXiv:2405.15848` Eq. (`eq:lax2`) and `arXiv:2108.13724` Eq. (`Lacsekk`)). One sign typo must be corrected for transfer-matrix commutativity:

- The coefficient of $P_a P_b P_c$ must be $-(1 - 1/g(a,u)) = (au - u^2)/g(a,u)$ rather than $+(1 - 1/g(a,u))$. With the literal sign, the $(000,000; 0,0)$ entry is $(1 - 2au + 2u^2)/g(a,u)$ instead of $1/g(a,u)$, and at $L=6, a=0.7$ we find $\|[t_{\mathrm{lit}}(0.2), t_{\mathrm{lit}}(0.5)]\|_\infty = 2.325 \times 10^{-3}$.

Restricting the 3-site auxiliary space to the 5 allowed Rydberg triples ordered as
$$(000,\, 001,\, 010,\, 100,\, 101) \;\longleftrightarrow\; (0, 1, 2, 3, 4)$$
and multiplying by $g(u) \equiv 1 - au + u^2$, we define the rescaled Lax operator $\hat{\mathcal{L}}_j(u) = g(u)\,\tilde{\mathcal{L}}^{\mathrm{corr}}_{abcj}(u)$:
$$\hat{\mathcal{L}}_j(u) = \begin{pmatrix} P_j & 0 & 0 & g\sigma_j^- & 0 \\ \sigma_j^+ & 0 & 0 & gN_j & 0 \\ 0 & gP_j & -uP_j & 0 & g\sigma_j^- \\ 0 & -ugP_j & gP_j & 0 & 0 \\ 0 & 0 & g\sigma_j^+ & 0 & 0 \end{pmatrix}.$$
Equivalently, splitting by physical matrix elements $\hat{\mathcal{L}}_j(u) = P_0|0\rangle\langle 0| + Q_0|0\rangle\langle 1| + P_1|1\rangle\langle 0| + Q_1|1\rangle\langle 1|$ gives (with spectral parameter $v$):
$$P_0 = \begin{pmatrix} 1&0&0&0&0 \\ 0&0&0&0&0 \\ 0&g&-v&0&0 \\ 0&-vg&g&0&0 \\ 0&0&0&0&0 \end{pmatrix},\quad Q_0 = \begin{pmatrix} 0&0&0&0&0 \\ 1&0&0&0&0 \\ 0&0&0&0&0 \\ 0&0&0&0&0 \\ 0&0&g&0&0 \end{pmatrix},\quad P_1 = \begin{pmatrix} 0&0&0&g&0 \\ 0&0&0&0&0 \\ 0&0&0&0&g \\ 0&0&0&0&0 \\ 0&0&0&0&0 \end{pmatrix},\quad Q_1 = \begin{pmatrix} 0&0&0&0&0 \\ 0&0&0&g&0 \\ 0&0&0&0&0 \\ 0&0&0&0&0 \\ 0&0&0&0&0 \end{pmatrix}.$$

**Logarithmic derivative and relation to `cond-mat/9904042` and `arXiv:2405.15848`:** At $u=0$, $\mathcal{L}^{\mathrm{corr}}_{abcj}(0) = \mathcal{P}_{aj}\mathcal{P}_{bj}\mathcal{P}_{cj}$, and its derivative generates
$$H_{\mathcal{L}} \equiv \hat{t}(0)^{-1}\hat{t}'(0) + aL\,\mathbb{I} = \Pi\!\left[\sum_{j=0}^{L-1}\left(-P_j(\sigma_{j+1}^+\sigma_{j+2}^- + \sigma_{j+1}^-\sigma_{j+2}^+)P_{j+3} + a\,P_j P_{j+1} P_{j+2}\right)\right]\!\Pi.$$
(Checked at $L=6, a=0.7$ by centered finite difference $\epsilon=10^{-6}$: max error $1.21\times 10^{-10}$.) Since $\Pi(P_j P_{j+1} P_{j+2})\Pi = \Pi(1 - N_j - N_{j+1} - N_{j+2} + N_j N_{j+2})\Pi$, on the fixed-particle sector $\mathcal{N}^{(\Pi)} = M$:
$$H_{\mathcal{L}} = H_{t=1}^{\mathrm{AB}}(\Delta_{\mathrm{AB}} = -a) + a(L - 3M),$$
where $H_{t=1}^{\mathrm{AB}}(\Delta_{\mathrm{AB}}) = -\sum_j P_1(c_j^\dagger c_{j+1} + c_{j+1}^\dagger c_j + \Delta_{\mathrm{AB}} n_j n_{j+2})P_1$ is `cond-mat/9904042` Eq. (3) at $t=1$. Comparing with `cond-mat/9904042` Eq. (4) ($H_1(\Delta) = -\frac{1}{2}\sum P_1(\sigma_j^x\sigma_{j+1}^x+\sigma_j^y\sigma_{j+1}^y+\Delta\sigma_j^z\sigma_{j+2}^z)P_1$, whose interaction is $-2\Delta n_j n_{j+2} + \text{const}$), the parameter match is $a = -2\Delta$ (and relative to `arXiv:2405.15848`'s $H_{\mathrm{XXZ}}^{(\Pi)} = \frac{1}{2}\Pi\sum(X_jX_{j+1}+Y_jY_{j+1}+\Delta_z Z_j Z_{j+2})\Pi$, $-H_{\mathrm{XXZ}}^{(\Pi)}(\Delta_z = -a/2) = H_{\mathcal{L}} + \frac{a}{4}(8\mathcal{N}^{(\Pi)} - 3L)$, verified to $3.3\times 10^{-16}$ at $L=6$; note also that in `arXiv:2405.15848` the constant offset between Eq. (`eq:constrainedxxz`) at $(a,b)=(2\Delta,4\Delta)$ and $H_{\mathrm{XXZ}}^{(\Pi)}$ is $\frac{3}{2}\Delta L\Pi$, which equals $9\Delta\Pi$ only at $L=6$).

**Automatic Rydberg closure (Lemma 0):** Note $P_1, Q_1$ have nonzero rows only in $\{0,1,2\}$ and nonzero columns only in $\{3,4\}$. Hence
$$P_1^2 = P_1 Q_1 = Q_1 P_1 = Q_1^2 = 0.$$
Therefore every ordered product $\hat{\mathcal{L}}_{j_2}(v)\hat{\mathcal{L}}_{j_1}(v)$ annihilates any adjacent output pair $(n_{j_2}^{\mathrm{out}}, n_{j_1}^{\mathrm{out}}) = (1,1)$. In the cyclic trace $\hat{t}(v) = \operatorname{tr}_5(\hat{\mathcal{L}}_{L-1}(v)\cdots\hat{\mathcal{L}}_0(v))$, this applies to every cyclic pair $(j, j+1)$, so $\hat{t}(v)$ maps any state into $\mathcal{H}^{(\Pi)}$ automatically (verified exact `0.0` leakage at $L=6$).

### 1.2 Note on `arXiv:0706.2178` Eq. (`c10`)

In `arXiv:0706.2178` Eq. (`c10`), the printed formula for $M(k)$ reads
$$M_{\mathrm{print}}(k) = \frac{a_0 a_1 - c_1 c_2 - a_1 b_1 i e^{-ik}}{a_0 b_1 - b_1^2 e^{-ik}},$$
which contains a spurious factor of $i$ in $-a_1 b_1 i e^{-ik}$. Evaluating the geometric sum in Eq. (`c8`) directly yields
$$M(k) = \frac{a_0 a_1 - c_1 c_2 - a_1 b_1 e^{-ik}}{a_0 b_1 - b_1^2 e^{-ik}}.$$
(Verified symbolically in `verify_cxxz_aba.py`; at $(a_0,b_1,a_1,c_1,c_2,k)=(1.1,0.7,0.5,0.9,0.8,0.4)$, the discrepancy is $1.333$.)

---

## 2. Exact Projected $25\times 25$ $R$-Matrix and Full $RTT$ Algebra

Let $\Pi_{AB} = \operatorname{diag}(\delta_{a_3 b_1, 0})$ and $\Pi_{BA} = \operatorname{diag}(\delta_{b_3 a_1, 0})$ on $\mathbb{C}^5 \otimes \mathbb{C}^5$, and let $\mathcal{P}_{AB}$ swap the two 5-state auxiliary spaces. Solving the projected $RLL$ relation
$$R_{AB}(u,v)\,\hat{\mathcal{L}}_A(u)\,\hat{\mathcal{L}}_B(v) = \hat{\mathcal{L}}_B(v)\,\hat{\mathcal{L}}_A(u)\,R_{AB}(u,v)$$
with normalization $R_{(000,000)\leftarrow(000,000)} = 1$ yields a rational $25\times 25$ matrix with **53 nonzero entries** (embedded verbatim as `R_SYM_DATA` in `submission/PC-003639/verify_cxxz_aba.py`), **unique within the projected block $\Pi_{BA} R_{AB} \Pi_{AB}$** (441 variables, nullspace dimension 1 with $R_{00}=1$; the unprojected 625-variable $RLL$ system has 16 additional nullspace directions outside $\Pi_{BA} R_{AB} \Pi_{AB}$). All entries have denominators factoring into powers of $g(v) = 1 - av + v^2$, $av - 1$, and $h_{vu} = 1 - av + uv$.

Verified in `verify_cxxz_aba.py`:
- Symbolic $RLL$: **0/123** nonzero difference entries fail `sympy.cancel`.
- Symbolic braiding unitarity: $R_{BA}(v,u) R_{AB}(u,v) - \Pi_{AB} = 0$ (**0/625** bad) and $R_{AB}(u,v) R_{BA}(v,u) - \Pi_{BA} = 0$ (**0/625** bad).
- Symbolic regularity: $R_{AB}(u,u) - \Pi_{BA}\mathcal{P}_{AB} = 0$ (**0/625** bad).
- Numeric $125\times 125$ Yang–Baxter equation $R_{12}(u_1,u_2)R_{13}(u_1,u_3)R_{23}(u_2,u_3) = R_{23}(u_2,u_3)R_{13}(u_1,u_3)R_{12}(u_1,u_2)$ at $(u_1,u_2,u_3,a) = (0.23+0.1i, 0.51-0.17i, 0.83+0.29i, 0.7)$: Frobenius error $1.15\times 10^{-14}$.
- Full unprojected $L=4$ $RTT$ relation $R_{AB}(u,v)\hat{T}_A(u)\hat{T}_B(v) = \hat{T}_B(v)\hat{T}_A(u)R_{AB}(u,v)$: max entrywise error $1.05\times 10^{-15}$ ($a=0.0$) and $4.52\times 10^{-16}$ ($a=0.8$).
- Transfer-matrix commutativity $[\hat{t}(u), \hat{t}(v)] = 0$: $5.00\times 10^{-17}$ ($L=10, M=3$) and $3.20\times 10^{-17}$ ($L=12, M=4$).

---

## 3. Exact `tWDK`-Basis $RTT$ Algebra and Obstructions to Naive 6-Vertex ABA

Define the spectral-parameter-dependent auxiliary basis transformation $P_{\mathrm{tWDK}}(w)$ with columns $(e_0, e_D, e_{\tilde W}, e_3, e_4)$:
$$e_0 = |000\rangle,\quad e_D = |010\rangle - \frac{g(w)}{w}|100\rangle,\quad e_{\tilde W} = \frac{w}{aw-1}\big(|001\rangle + w|010\rangle\big),\quad e_3 = |100\rangle,\quad e_4 = |101\rangle,$$
and transformed monodromy $T'(w) = P_{\mathrm{tWDK}}(w)^{-1} \hat{T}(w) P_{\mathrm{tWDK}}(w)$, writing $A = T'_{0,0}$, $B_D = T'_{0,D}$, $B_{\tilde W} = T'_{0,\tilde W}$, $B_3 = T'_{0,3}$, and (in the unprimed auxiliary basis) $B_K = w\,\hat{T}_{0,1} + g(w)\,\hat{T}_{0,2}$.

On the ferromagnetic reference state $|0\rangle = |00\cdots 0\rangle$:
$$A(w)|0\rangle = |0\rangle,\qquad D_{DD}(w)|0\rangle = (-w)^L |0\rangle,\qquad D_{\tilde W\tilde W}(w)|0\rangle = D_{33}(w)|0\rangle = D_{44}(w)|0\rangle = 0,$$
$$B_D(w)|0\rangle = -\frac{g(w)^2}{w}\sum_{x=0}^{L-1}(-w)^x |x\rangle,\qquad B_{\tilde W}(w)|0\rangle = -\frac{g(w)^2}{w}\sum_{x=2}^{L-1}(-w)^x |x\rangle,\qquad B_3(w)|0\rangle = g(w)|x=0\rangle.$$

### 3.1 Exact all-$L$ `RTT` exchange relation yielding $L(u, -v)$

Define the 1-magnon eigenvalue functions and two-body $S$-matrix:
$$L(v, z) = \frac{g(v)^2}{z^2}\frac{1 - av - vz}{v + z},\qquad M(v, z) = \frac{g(v)^2}{vz}\frac{1 + az - vz}{v + z},\qquad S(z_a, z_b) = -\frac{z_b}{z_a}\frac{1 + az_b + z_a z_b}{1 + az_a + z_a z_b}.$$
Note the key identities
$$\frac{M(v, z)}{L(v, z)} = S(-v, z),\qquad S(z_a, z_b) S(z_b, z_a) = 1,\qquad g(u)g(v) - (u-v)^2 = h_{uv} h_{vu},$$
where $h_{uv} = 1 - au + uv$.

Taking row $(0,0)$ and columns $(0, D)$ and $(\tilde W, 0)$ of the transformed $RTT$ relation gives two exact symbolic operator equations (verified in `verify_cxxz_aba.py`):
$$A(u)B_D(v) = -\frac{(u-v)g(u)^2}{v^2 h_{vu}}\,B_{\tilde W}(v)A(u) + \frac{ug(u)}{vh_{vu}}\,A(v)B_D(u),$$
$$B_{\tilde W}(u)A(v) = \frac{ug(u)^2}{vg(v)h_{vu}}\,B_{\tilde W}(v)A(u) - \frac{u^2(u-v)}{g(v)^2 h_{vu}}\,A(v)B_D(u).$$
Eliminating $A(v)B_D(u)$ using $\mu = -\frac{g(u)g(v)^2}{uv(u-v)}$ and $g(u)g(v)-(u-v)^2 = h_{uv}h_{vu}$ gives the exact all-$L$ operator identity
$$A(u)B_D(v) = L(u,-v)\,B_{\tilde W}(v)A(u) - \frac{g(u)g(v)^2}{uv(u-v)}\,B_{\tilde W}(u)A(v).$$
(Verified numerically on $|0\rangle$ at $L=8, a=0.8$ across **all** $x = 0,\dots,7$: max error $1.11\times 10^{-15}$.)

### 3.2 Exact $M=1$ 3-term unwanted-term structure and obstruction to naive 2-term ABA

Even at $M=1$ (with $z = -v$ and off-shell $|\Psi_1(z)\rangle = \sum_{x=0}^{L-1} z^x |x\rangle$), the full transfer matrix defect decomposes exactly into **three** distinct monodromy entries:
$$\frac{\big(\hat{t}(u) - \Lambda_1(u,z)\big)|\Psi_1(z)\rangle}{z^L - 1} = -\frac{g(u)}{u(u-v)}\,B_{\tilde W}(u)|0\rangle + \frac{z\,L(u,z)}{g(u)^2(1-au)}\,B_K(u)|0\rangle + \frac{L(u,z) - (-u)^{L-2}g(u)^2/v}{g(u)}\,B_3(u)|0\rangle.$$
Verified at $L=8, 9, 10$ ($a=0.8$, $u=0.43+0.17i$, $z=0.31+0.13i$) to relative residual $1.4\text{–}2.7\times 10^{-16}$ and coefficient error $\le 1.9\times 10^{-15}$, with all three singular values bounded away from zero ($\{0.812, 0.442, 0.344\}$). In contrast, projecting onto $\operatorname{span}\{B_D(u)|0\rangle\}$ alone leaves relative residual `0.682` at $L=8, 9, 10$. Because the ratios among the three coefficients depend explicitly on $z$ (and $v = -z$), no single $z$-independent monodromy combination $B(u)$ satisfies a naive 2-term 6-vertex exchange relation $\hat{t}(u)B(v)|0\rangle = \Lambda_1(u,-v)B(v)|0\rangle + \beta(u,v)B(u)|0\rangle$.

### 3.3 Higher-magnon off-shell formulas and $M=5$ boundary obstruction

Defining $F_r(u) = \hat{T}_{r, 4}(u)$ ($r = 1, 2, 3$, i.e. auxiliary transitions $|101\rangle \to |001\rangle, |010\rangle, |100\rangle$):

- **Exact $M=3$ off-shell state formula:** With $v_k = -z_k$, $g_k = g(v_k)$, $|\Phi_1\rangle = B_D(v_3)|0\rangle$, $|\Phi_2\rangle = \big(B_D(v_2) - (g_2/v_2) z_3^{-L} F_1(v_2)\big)|\Phi_1\rangle$, and
  $$K_1 = \frac{-z_2 S(z_3,z_2)}{z_3-z_2}z_2^{-L} + \frac{-z_3 S(z_2,z_3)}{z_2-z_3}z_3^{-L},\qquad K_2 = z_2 z_3\!\left(\frac{-S(z_3,z_2)}{z_3-z_2}z_2^{-L} + \frac{-S(z_2,z_3)}{z_2-z_3}z_3^{-L}\right),$$
  we find numerically (verified to $4.6\times 10^{-16}$–$1.45\times 10^{-14}$ across $(a, L) \in \{(0,9), (0.8,9), (0.5,10), (-0.7,9)\}$) that
  $$\Pi\!\left[B_D(v_1) - \frac{g_1}{v_1}K_1 F_1(v_1) + \frac{g_1 K_2}{v_1(1+az_1)}F_2(v_1) + \frac{K_2}{1+az_1}F_3(v_1)\right]|\Phi_2\rangle \propto |\Psi_3(z_1, z_2, z_3)\rangle.$$
  When $(z_2, z_3)$ solve the 2-magnon Bethe equations, $K_1 = 1$ and $K_2 = 0$, collapsing directly to $B_{\mathrm{per}}(v_1)$ (Sec. 4).
- **Universal $x_1 \ge 1$ unwanted terms for $M=2,3,4,5$ and $M=5$ breakdown at $x_1=0$:** Choosing $(z_1,\dots,z_{M-1})$ to satisfy the first $M-1$ Bethe equations of the $M$-magnon system with $z_M = z_f$ free, the same universal coefficients $c_{\tilde W} = -\frac{g(u)}{u(u-v_f)}$ and $c_K = \frac{z_f L(u,z_f)}{g(u)^2(1-au)}$ cancel the unwanted term on **all** configurations with $x_1 \ge 1$ to machine precision (`3.0e-16` at $M=2, L=8$; `1.6e-15` at $M=3, L=9$; `3.2e-15` at $M=4, L=10$; `3.1e-15` at $M=5, L=12$). On the remaining $x_1 = 0$ sector, $\operatorname{span}\{B_3, F_1, F_2, F_3\}|\Psi_{M-1}(z_1,\dots,z_{M-1})\rangle$ fits to `4.0e-16`, `6.2e-16`, and `3.3e-15` for $M=2, 3, 4$ respectively — but **fails** at $M=5, L=12$ with relative residual `0.188` (on the 15-dimensional $x_1=0$ slice).

---

## 4. Exact All-$L$, All-$n$ Proofs Directly from $\hat{\mathcal{L}}_j(v)$

### 4.1 The Alcaraz–Lazo ZF algebra $\mathcal{A}_n$ and its matrix-product state

Fix $n \ge 0$, $L \ge 2$, $a \in \mathbb{C}$, and distinct nonzero parameters $z_1, \dots, z_n \in \mathbb{C}\setminus\{0\}$ such that $1 + az_j + z_jz_k \neq 0$ for all $j \neq k$. Let $\mathcal{A}_n$ be the unital associative algebra generated by $E, \hat{X}_1, \dots, \hat{X}_n$ subject to
$$E\hat{X}_k = z_k^{-1}\hat{X}_k E,\qquad \hat{X}_j\hat{X}_k = S(z_j, z_k)\hat{X}_k\hat{X}_j\;\;(j\neq k),\qquad \hat{X}_k^2 = 0.$$
It is bigraded by $(\deg_E, \deg_X)$ with $\deg_E(E)=1, \deg_E(\hat{X}_k)=0$, and $\deg_X(E)=0, \deg_X(\hat{X}_k)=1$. It acts faithfully on $\mathcal{F}_n = \mathbb{C}^{2^n}$ (basis $|I\rangle$, $I \subseteq \{1,\dots,n\}$) via
$$E|I\rangle = \!\left(\prod_{k\notin I} z_k\right)\!|I\rangle,\qquad \hat{X}_k|I\rangle = \begin{cases} 0 & k\in I, \\ z_k^{-1}\!\left(\prod_{j\in I,\,j>k} S(z_k,z_j)\right)\!|I\cup\{k\}\rangle & k\notin I. \end{cases}$$
(For $n=0$, $\mathcal{F}_0 = \mathbb{C}$, $E=1$, $\hat{X}$ empty.) Setting $X = \sum_{k=1}^n \hat{X}_k$, $B_k = \hat{X}_k E$, $B = XE$, and $\omega(O) = \langle\mathrm{full}|O|\emptyset\rangle$ (where $\mathrm{full}=\{1,\dots,n\}$), note $\omega(O) = 0$ unless $\deg_X(O) = n$, $E|\emptyset\rangle = Z_{\mathrm{tot}}|\emptyset\rangle$ with $Z_{\mathrm{tot}} = \prod_{k=1}^n z_k$, and $\langle\mathrm{full}|E = \langle\mathrm{full}|$.

The matrix-product state on $\mathcal{H}^{(\Pi)}$ is
$$|\Psi_n(z_1,\dots,z_n)\rangle = \sum_{\substack{0\le y_1 < \dots < y_n \le L-1 \\ \text{cyclic gaps}\ge 2}} \omega\!\big(E^{L-1-y_n} B E^{y_n-y_{n-1}-1} B \cdots B E^{y_1}\big)\,|y_1,\dots,y_n\rangle.$$
Pushing all $E$'s to the right using $E\hat{X}_k = z_k^{-1}\hat{X}_k E$ and $E^L|\emptyset\rangle = Z_{\mathrm{tot}}^L|\emptyset\rangle$ cancels $z_k^{\pm L}$ and $z_k^{\pm 1}$, giving the exact coordinate Bethe ansatz wavefunction
$$\omega\!\big(E^{L-1-y_n} B \cdots B E^{y_1}\big) = \sum_{\pi \in S_n} \left[\prod_{\substack{1\le r < s \le n \\ \pi(r) > \pi(s)}} S(z_{\pi(s)}, z_{\pi(r)})\right] \prod_{r=1}^n z_{\pi(r)}^{y_r}.$$
(Here $S(z_{\pi(s)}, z_{\pi(r)})$ counts inversions relative to the reference ordering $(n, n-1, \dots, 1)$ from left to right.)

### 4.2 Lemma 1 (On-shell cyclic functional lemma)

Suppose $z_1, \dots, z_n$ satisfy the Bethe equations
$$z_k^L = \prod_{j\neq k} S(z_j, z_k) \qquad (k = 1, \dots, n).$$
Then:
1. For any $O \in \mathcal{A}_n$ of homogeneous $E$-degree $L$ and any $k \in \{1,\dots,n\}$, $\omega(O\hat{X}_k) = \omega(\hat{X}_k O)$.
2. For any $U, V \in \mathcal{A}_n$ with $\deg_E(U) = 0$ and $\deg_E(V) = L$, $\omega(VU) = \omega(UV)$.
3. For any $O \in \mathcal{A}_n$, $\omega(OE) = Z_{\mathrm{tot}}\,\omega(EO)$.
4. For any $U, V \in \mathcal{A}_n$ with $U$ homogeneous of $E$-degree $1$ and $V$ homogeneous of $E$-degree $L-1$, $\omega(VU) = Z_{\mathrm{tot}}\,\omega(UV)$.

*Proof.* (1) By linearity take $O$ a monomial of $E$-degree $L$ and $X$-degree $n-1$ (other $X$-degrees give $0$ on both sides): $O = E^{a_1}\hat{X}_{i_1}E^{a_2}\cdots\hat{X}_{i_{n-1}}E^{a_n}$ with $\sum a_r = L$. If $k \in \{i_1,\dots,i_{n-1}\}$, both $O\hat{X}_k$ and $\hat{X}_k O$ vanish since $\hat{X}_k^2 = 0$. Otherwise $\{i_1,\dots,i_{n-1}\} = \{1,\dots,n\}\setminus\{k\}$; pushing all $E$'s right yields the same scalar $c = \prod_s z_{i_s}^{-(a_1+\dots+a_s)}$ for both, times an extra $z_k^{-L}\prod_{j\neq k} S(z_j, z_k)$ in $O\hat{X}_k$. By the Bethe equation this factor is $1$, so $O\hat{X}_k = \hat{X}_k O$ identically (and hence under $\omega$). (2) Follows from (1) by induction on $\deg_X(U)$, since every intermediate cyclic swap keeps $E$-degree $L$. (3) Immediate from $E|\emptyset\rangle = Z_{\mathrm{tot}}|\emptyset\rangle$ and $\langle\mathrm{full}|E = \langle\mathrm{full}|$. (4) Take $U = E U_0$ with $\deg_E(U_0)=0$ (or $U_0 E$); by (2) (or (1) iterated) applied to $VE$ (of $E$-degree $L$) and (3), $\omega(VEU_0) = \omega(U_0 VE) = Z_{\mathrm{tot}}\omega(EU_0 V)$. $\square$

### 4.3 Theorem 1 (Exact $2\times 2$ block upper-triangularization of $\hat{\mathcal{L}}_j(v)$)

Define $\mathbb{A}_0 = P_0\otimes E + Q_0\otimes B$, $\mathbb{A}_1 = P_1\otimes E + Q_1\otimes B$, and $\mathbb{K}_{\mathrm{per}} = K_{\mathrm{per}}(v)\otimes I$ in $\operatorname{Mat}_5(\mathcal{A}_n)$, where $K_{\mathrm{per}}(v) = E_{2,0} - \frac{g}{v}(E_{3,0} + E_{4,1})$. For any $v \in \mathbb{C}\setminus\{0, -z_1, \dots, -z_n\}$, define the $E$-degree-$0$ intertwiners
$$\mathcal{R} = \begin{pmatrix} I & 0 \\ X & 0 \\ X_2 & I \\ X_3 & -\frac{g}{v}I \\ X_4 & -\frac{g}{v}X \end{pmatrix},\qquad \mathcal{L} = \begin{pmatrix} I & 0 & 0 & 0 & 0 \\ Y_0 & -\frac{g}{v}I & I & 0 & 0 \end{pmatrix},$$
with
$$X_2 = \sum_{k=1}^n \frac{g}{v+z_k}\hat{X}_k,\qquad X_3 = \sum_{k=1}^n \frac{g(1-av-vz_k)}{z_k(v+z_k)}\hat{X}_k,$$
$$X_4 = g^2 X \sum_{k=1}^n \frac{\hat{X}_k}{z_k(v+z_k)},\qquad Y_0 = \frac{g}{v}\sum_{k=1}^n \frac{z_k}{v+z_k}\hat{X}_k.$$
Then for **all** $n \ge 0$ (identically in $\mathcal{A}_n$, off-shell):
1. **Left inverse:** $\mathcal{L}\mathcal{R} = I_2 \otimes I$.
2. **Rank-1 nilpotent decomposition of $\mathbb{A}_0$:**
   $$\mathbb{A}_0 = \mathcal{R}\mathcal{D}\mathcal{L} + \frac{g}{v}CW,\qquad \mathcal{D} = \begin{pmatrix} E & 0 \\ 0 & -vE \end{pmatrix},\quad C = \begin{pmatrix} 0 \\ 0 \\ 0 \\ (1-av)I \\ gX \end{pmatrix},\quad W = \begin{pmatrix} -EX & E & 0 & 0 & 0 \end{pmatrix}.$$
3. **Exact annihilation identities:**
   $$W\mathcal{R} = 0,\quad \mathcal{L}C = 0,\quad WC = 0,\quad W\mathbb{A}_1 = 0,\quad W\mathbb{A}_0 = 0,\quad W\mathbb{K}_{\mathrm{per}} = 0,\quad \mathbb{K}_{\mathrm{per}}C = 0.$$
   (Hence $\mathcal{N} \equiv \frac{g}{v}CW$ satisfies $\mathcal{N}^2 = \mathcal{N}\mathbb{A}_0 = \mathcal{N}\mathbb{A}_1 = \mathcal{N}\mathbb{K}_{\mathrm{per}} = \mathbb{K}_{\mathrm{per}}\mathcal{N} = \mathcal{N}\mathcal{R} = \mathcal{L}\mathcal{N} = 0$.)
4. **Exact $2\times 2$ block upper-triangularization of $\mathbb{A}_1$:**
   $$\mathcal{L}\mathbb{A}_1\mathcal{R} = M_1 \equiv \begin{pmatrix} \sum_{k=1}^n L(v,z_k)B_k & -\frac{g^2}{v}E \\ 0 & -v\sum_{k=1}^n M(v,z_k)B_k \end{pmatrix}.$$
5. **Exact intertwining of $\mathbb{K}_{\mathrm{per}}$:**
   $$\mathbb{K}_{\mathrm{per}}\mathcal{R} = \mathcal{R}(\sigma^-\otimes I),\qquad \mathcal{L}\mathbb{K}_{\mathrm{per}} = (\sigma^-\otimes I)\mathcal{L},\qquad \mathcal{L}\mathbb{K}_{\mathrm{per}}\mathcal{R} = \begin{pmatrix} 0 & 0 \\ I & 0 \end{pmatrix}.$$

*Proof.* Every identity is a direct 1–2 line calculation in $\mathcal{A}_n$ using $E\hat{X}_k = z_k^{-1}\hat{X}_k E$ and $B = XE$:
- **(1)** Only $(1,0)$ is nontrivial: $Y_0 - \frac{g}{v}X + X_2 = \sum_k \big[\frac{gz_k}{v(v+z_k)} - \frac{g}{v} + \frac{g}{v+z_k}\big]\hat{X}_k = 0$.
- **(2)** Rows 0, 1 of $\mathcal{R}\mathcal{D}\mathcal{L}$ are $[E,0,0,0,0]$ and $[XE,0,0,0,0] = [B,0,0,0,0]$; row 2 is $[X_2 E - v E Y_0,\, gE,\, -vE,\, 0,\, 0]$ with $X_2 E - v E Y_0 = \sum_k[\frac{g}{v+z_k} - \frac{g}{v+z_k}]\hat{X}_k E = 0$. For row 3: col 0 is $X_3 E + g E Y_0 = \sum_k \frac{g[v(1-av-vz_k)+z_k g]}{vz_k(v+z_k)}\hat{X}_k E = \frac{g(1-av)}{v}\sum_k z_k^{-1}\hat{X}_k E = \frac{g(1-av)}{v}EX$, cancelling $\frac{g}{v}C_3 W_0$; col 1 is $-\frac{g^2}{v}E + \frac{g(1-av)}{v}E = -vgE$ (since $1-av-g=-v^2$); cols 2–4 are $[gE,0,0]$. For row 4: col 0 is $X_4 E + g X E Y_0 = g^2 X\sum_k[\frac{1}{z_k(v+z_k)} + \frac{1}{v(v+z_k)}]\hat{X}_k E = \frac{g^2}{v}XEX$, cancelling $\frac{g}{v}C_4 W_0$; col 1 is $-\frac{g^2}{v}XE + \frac{g^2}{v}XE = 0$; cols 2–4 are $[gB,0,0]$.
- **(3)** $W\mathcal{R}_1 = -EX + EX = 0$, $W\mathcal{R}_2 = 0$; $\mathcal{L}C = 0$, $WC = 0$ by disjoint block indices; $W\mathbb{A}_1 = [0,0,0,g(-EXE + EXE),0] = 0$; $W\mathbb{A}_0 = W(\mathcal{R}\mathcal{D}\mathcal{L} + \frac{g}{v}CW) = 0$; $W\mathbb{K}_{\mathrm{per}} = 0$ (rows 0,1 of $K_{\mathrm{per}}$ vanish); $\mathbb{K}_{\mathrm{per}}C = 0$ (cols 3,4 of $K_{\mathrm{per}}$ vanish).
- **(4)**
  - $(0,0)$: $gEX_3 = \sum_k \frac{g^2(1-av-vz_k)}{z_k^2(v+z_k)}\hat{X}_k E = \sum_k L(v,z_k)B_k$.
  - $(0,1)$: $gE(-\frac{g}{v}I) = -\frac{g^2}{v}E$.
  - $(1,1)$: $-\frac{g^2}{v}(Y_0 E - XE + EX) = -\frac{g^2}{v}\sum_k\big[\frac{gz_k}{v(v+z_k)} - \frac{g}{v} + \frac{1}{z_k}\big]\hat{X}_k E = -\frac{g^2}{v}\sum_k\frac{v(1+az_k-vz_k)}{z_k(v+z_k)}\hat{X}_k E = -v\sum_k M(v,z_k)B_k$.
  - $(1,0)$: $gY_0 EX_3 - \frac{g^2}{v}XEX_3 + gEX_4 = \frac{g^3}{v}\sum_{j,k=1}^n c(z_j,z_k)\hat{X}_j\hat{X}_k E$, where
    $$c(z_j,z_k) = \frac{1}{z_k^2(v+z_k)}\!\left(-\frac{1-av-vz_k}{v+z_j} + \frac{1}{z_j}\right) = \frac{v(1+az_j+z_jz_k)}{z_jz_k^2(v+z_j)(v+z_k)}.$$
    Diagonal terms ($j=k$) vanish since $\hat{X}_k^2 = 0$. For $j < k$, using $\hat{X}_k\hat{X}_j = S(z_k, z_j)\hat{X}_j\hat{X}_k$ gives coefficient $c(z_j,z_k) + S(z_k,z_j)c(z_k,z_j) = 0$ identically!
- **(5)** Direct matrix multiplication: $\mathbb{K}_{\mathrm{per}}\mathcal{R}_1 = [0,0,I,-\frac{g}{v}I,-\frac{g}{v}X]^T = \mathcal{R}_2$, $\mathbb{K}_{\mathrm{per}}\mathcal{R}_2 = 0$; $\mathcal{L}_1\mathbb{K}_{\mathrm{per}} = 0$, $\mathcal{L}_2\mathbb{K}_{\mathrm{per}} = [I,0,0,0,0] = \mathcal{L}_1$. $\square$

*(Verified symbolically for all 15 identities at $n=0,1,2$ and numerically for $n=3$ [$8.38\times 10^{-15}$] and $n=4$ [$1.29\times 10^{-14}$] in `verify_cxxz_aba.py`.)*

### 4.4 Theorem 2 (Exact eigenvalues and $M$-independent raising operator $B_{\mathrm{per}}(v)$)

Let $L \ge 2$, $n \ge 0$, and let $(z_1,\dots,z_n)$ be distinct nonzero solutions of the Bethe equations $z_k^L = \prod_{j\neq k} S(z_j, z_k)$ with $1+az_j+z_jz_k \neq 0$, and let $v \in \mathbb{C}\setminus\{0, -z_1, \dots, -z_n\}$. Then:

**(a) Exact transfer-matrix eigenvalue:**
$$\hat{t}(v)|\Psi_n^{\mathrm{on}}(z_1,\dots,z_n)\rangle = \left[\prod_{k=1}^n L(v,z_k) + (-v)^L\prod_{k=1}^n M(v,z_k)\right]|\Psi_n^{\mathrm{on}}(z_1,\dots,z_n)\rangle.$$

**(b) Exact $M$-independent monodromy raising operator:** Setting $B_{\mathrm{per}}(v) = \operatorname{tr}_5(K_{\mathrm{per}}(v)\hat{T}(v)) = T_{000,010}(v) - \frac{g(v)}{v}(T_{000,100}(v) + T_{001,101}(v))$,
$$\Pi\,B_{\mathrm{per}}(v)|\Psi_n^{\mathrm{on}}(z_1,\dots,z_n)\rangle = -\frac{g(v)^2}{v}\left(\prod_{k=1}^n L(v,z_k)\right)|\Psi_{n+1}(-v, z_1,\dots,z_n)\rangle.$$
Moreover, $B_{\mathrm{per}}(v)|\Psi_n^{\mathrm{on}}\rangle$ has zero amplitude on every bulk non-Rydberg pair $(j, j+1)$ ($j=0,\dots,L-2$); only the seam pair $(L-1, 0)$ is nonzero before applying $\Pi$.

*Proof.* Note first that $\langle y|\hat{t}(v)|\Psi_n^{\mathrm{on}}\rangle = \omega(\operatorname{tr}_5(\mathbb{A}_{y_{L-1}}\cdots\mathbb{A}_{y_0}))$ and $\langle y|B_{\mathrm{per}}(v)|\Psi_n^{\mathrm{on}}\rangle = \omega(\operatorname{tr}_5(\mathbb{K}_{\mathrm{per}}\mathbb{A}_{y_{L-1}}\cdots\mathbb{A}_{y_0}))$ (for $y \in \mathcal{H}^{(\Pi)}$ of weight $n$ and $n+1$ respectively). Since $\mathbb{A}_1^2 = 0$, every bulk adjacent pair $(1,1)$ in $B_{\mathrm{per}}$ vanishes, while $\mathbb{A}_1\mathbb{K}_{\mathrm{per}}\mathbb{A}_1$ can be nonzero at the seam $(L-1,0)$.

In both traces, substitute $\mathbb{A}_0 = \mathcal{R}\mathcal{D}\mathcal{L} + \mathcal{N}$ with $\mathcal{N} = \frac{g}{v}CW$. Because $W\mathbb{A}_0 = W\mathbb{A}_1 = 0$, any $\mathcal{N}$ placed at site $j \ge 1$ is immediately annihilated by $\mathbb{A}_{y_{j-1}}$ to its right. Only site $j=0$ (if $y_0 = 0$) can contribute $\mathcal{N}$, yielding $\frac{g}{v}\sum_{a,b}\omega(Z_{a,b} C_b W_a)$ with $\deg_E(Z_{a,b} C_b) = L-1$ and $\deg_E(W_a) = 1$. Applying Lemma 1(4) directly to $V = Z_{a,b} C_b$ and $U = W_a$ yields $Z_{\mathrm{tot}}\frac{g}{v}\omega(\operatorname{tr}_5(WZC))$, which vanishes because the rightmost factor of $Z$ is either $\mathbb{A}_{y_{L-1}}$ (for $\hat{t}$) or $\mathbb{K}_{\mathrm{per}}$ (for $B_{\mathrm{per}}$), and $W\mathbb{A}_{y_{L-1}} = W\mathbb{K}_{\mathrm{per}} = 0$.

Thus every $\mathbb{A}_0$ is replaced by $\mathcal{R}\mathcal{D}\mathcal{L}$. Since $y \in \mathcal{H}^{(\Pi)}$ has $y_j y_{j+1} = 0$ cyclically, no two $\mathbb{A}_1$'s are adjacent.
- For **(a)**, apply Lemma 1(2) if $(y_{L-1}, y_0) = (0,1)$ (moving $\mathcal{R}$ left-to-right) or $(1,0)$ (moving $\mathcal{L}$ right-to-left) to reduce every $\mathbb{A}_1$ to $\mathcal{L}\mathbb{A}_1\mathcal{R} = M_1$, giving $\omega(\operatorname{tr}_2(M_{y_{L-1}}\cdots M_{y_0}))$ with $M_0 = \mathcal{D}$. (For $n=0$, $\mathbb{A}_0^L = \mathcal{R}\mathcal{D}^L\mathcal{L}$ gives $1 + (-v)^L$.) Since $M_0, M_1$ are upper triangular, $\operatorname{tr}_2 = (\cdot)_{00} + (\cdot)_{11}$. Because the algebra relations of $\mathcal{A}_n$ are homogeneous in each $\hat{X}_k$ separately, rescaling $\hat{X}_k \mapsto L(v,z_k)\hat{X}_k$ (resp. $M(v,z_k)\hat{X}_k$) extracts $\prod_{k=1}^n L(v,z_k)$ from $(M_{\mathrm{prod}})_{00}$ and $(-v)^L\prod_{k=1}^n M(v,z_k)$ from $(M_{\mathrm{prod}})_{11}$, leaving the MPS amplitude of $|y\rangle$.
- For **(b)**, the three allowed boundary pairs $(y_{L-1}, y_0)$ reduce to $\omega((M_{y_{L-1}}\cdots M_{y_0})_{01})$ as follows:
  - $(0,0)$: wrap $\mathcal{L}$ via Lemma 1(2) to obtain $\mathcal{L}\mathbb{K}_{\mathrm{per}}\mathcal{R} M_{y_{L-1}}\cdots M_{y_0}$;
  - $(0,1)$: use $\mathbb{K}_{\mathrm{per}}\mathcal{R} = \mathcal{R}(\sigma^-\otimes I)$ (Thm. 1(5)), then wrap $\mathcal{R}$ via Lemma 1(2) to obtain $(\sigma^-\otimes I) M_{y_{L-1}}\cdots M_{y_0}$;
  - $(1,0)$: wrap $\mathcal{L}$ via Lemma 1(2), then use $\mathcal{L}\mathbb{K}_{\mathrm{per}} = (\sigma^-\otimes I)\mathcal{L}$ (Thm. 1(5)) to obtain $(\sigma^-\otimes I) M_{y_{L-1}}\cdots M_{y_0}$.

  Now expand $(M_{y_{L-1}}\cdots M_{y_0})_{01}$ for $0 \le y_1 < \dots < y_{n+1} \le L-1$. Exactly one occupied site $y_p$ ($p=1,\dots,n+1$) uses $M_1[0,1] = -(g^2/v)E$; the $y_p$ sites $0,\dots,y_p-1$ lie in block $1$ and contribute $(-v)^{y_p}$; the occupied sites $y_r$ ($r > p$) contribute $\sum_k L(v,z_k)\hat{X}_k E$ and those with $r < p$ contribute $\sum_k M(v,z_k)\hat{X}_k E = \sum_k L(v,z_k)S(-v,z_k)\hat{X}_k E$. Pushing all $E$'s right (using $E^L|\emptyset\rangle = Z_{\mathrm{tot}}^L|\emptyset\rangle$) cancels $z_k^{\pm L}$ and $z_k^{\pm 1}$, giving
  $$-\frac{g^2}{v}\!\left(\prod_{k=1}^n L(v,z_k)\right)\sum_{p=1}^{n+1}(-v)^{y_p}\sum_{\sigma \in S_n}\left[\prod_{r=1}^{p-1} S(-v,z_{\sigma(r)})\right]\!\left[\prod_{\substack{r<s \\ r,s\neq p,\, \sigma'(r)>\sigma'(s)}} S(z_{\sigma'(s)}, z_{\sigma'(r)})\right]\prod_{r\neq p} z_{\sigma'(r)}^{y_r},$$
  where $\sigma'$ indexes the $n$ remaining rapidities $\{z_1,\dots,z_n\}$ at positions $r \neq p$. Setting $w_0 = -v, w_k = z_k$, this sum runs over all $\pi \in S_{n+1}$ (with $\pi(p)=0$ and the inversions involving $0$ giving $\prod_{r=1}^{p-1} S(w_0, w_{\pi(r)})$), matching the MPS/CBA amplitude of $|\Psi_{n+1}(-v, z_1,\dots,z_n)\rangle$ term by term! $\square$

**Off-shell origin of the Bethe equations:** When $\{z_k\}$ are off-shell at $n=1$, for $y \ge 2$ the nilpotent term $\mathcal{N}$ does not appear at $j=0$ and $\mathcal{R},\mathcal{L}$ only fail to wrap around across $M_1[0,1]$, yielding
$$\big(\hat{t}(v) - \Lambda_1(v,z_1)\big)|\Psi_1(z_1)\rangle\big|_y = -\frac{g(v)^3}{v^2}\frac{z_1}{v+z_1}\big(z_1^{-L} - 1\big)z_1^{L-1}(-v)^y \qquad (y \ge 2).$$
(Verified to $1.18\times 10^{-16}$ at $L=8$ in `verify_cxxz_aba.py`.) Thus the vanishing of the $(0,1)$ wraparound defect enforces $z_1^L = 1$.

**Honest limitation:** Because Lemma 1 requires the input state $|\Psi_n^{\mathrm{on}}\rangle$ to be on-shell, iterating $B_{\mathrm{per}}$ directly on $|0\rangle$ fails to produce the multi-magnon Bethe state: at $L=8, M=3$ with exact 3-magnon roots $(z_1, z_2, z_3)$, the vector $\Pi B_{\mathrm{per}}(-z_1)\Pi B_{\mathrm{per}}(-z_2)\Pi B_{\mathrm{per}}(-z_3)|0\rangle$ has relative error `0.981` against $|\Psi_3^{\mathrm{on}}(z_1,z_2,z_3)\rangle$.

---

## 5. Companion Result: Unconstrained Range-3 Hard-Rod XXZ (`arXiv:2108.13724`, `arXiv:2611.29351`)

We work directly with the $4\times 4$ Lax operator $\mathcal{L}_{a,b,j}(u) = \mathcal{P}_{a,j}\mathcal{P}_{b,j}\big(\check{\mathcal{L}}^{(\mathrm{XXZ})}_{a,j}(u)P^\bullet_b + P^\circ_b\big)$ of `arXiv:2108.13724` Eq. (`hrdefXXZ1`) in the convention $|0\rangle = |\uparrow\rangle = P^\circ$ (empty), $|1\rangle = |\downarrow\rangle = P^\bullet$ (occupied), with $b(u) = \sinh\eta/\sinh(u+\eta)$ and $c(u) = \sinh u/\sinh(u+\eta)$. (At $\eta = i\pi/2$, $\Delta = \cosh\eta = 0$ reproduces the folded XXZ / $|U|=1$ Bariev chain, matching the $\Rep(\mathbb{Z}_2)$ Ising-zigzag representation in `arXiv:2611.29351` Eq. (`eq:H-zigzag`).)

In auxiliary basis $(00, 01, 10, 11) \leftrightarrow (0,1,2,3)$, splitting $\mathcal{L}_j(u)$ by $(n_j^{\mathrm{out}}, n_j^{\mathrm{in}})$ gives:
$$P_0 = \begin{pmatrix} 1&0&0&0 \\ 0&0&0&0 \\ 0&1&0&0 \\ 0&0&0&c \end{pmatrix},\quad Q_0 = \begin{pmatrix} 0&0&0&0 \\ 1&0&0&0 \\ 0&0&0&0 \\ 0&b&0&0 \end{pmatrix},\quad P_1 = \begin{pmatrix} 0&0&1&0 \\ 0&0&0&0 \\ 0&0&0&b \\ 0&0&0&0 \end{pmatrix},\quad Q_1 = \begin{pmatrix} 0&0&0&0 \\ 0&0&1&0 \\ 0&c&0&0 \\ 0&0&0&1 \end{pmatrix}.$$

### 5.1 Symbolic $R$-matrix verification and exact $RTT$ relations

With the 26-entry $16\times 16$ $R$-matrix $R_{BA}(v,u)$ of `arXiv:2108.13724` Eq. (`R-hrdXXZ`) (with $\lambda = v, \mu = u$; `verify_hardrod_aba.py` uses the entries of Eq. (`R-hrdXXZ`) verbatim without flipping $R$, which satisfies $RLL$ with the spin-flipped Lax operator $\mathcal{L}_j$ obtained by reversing both physical and auxiliary basis orderings $(00,01,10,11) \leftrightarrow (11,10,01,00)$, while flipping $R$ matches the unflipped $\mathcal{L}_j$), `verify_hardrod_aba.py` verifies in rational variables $(x,y,q) = (e^u, e^v, e^\eta)$:
- Symbolic $RLL$: **0/69** bad entries; braiding unitarity: **0/256** bad; regularity $R_{BA}(u,u) = \mathcal{P}_{BA}$: **0/256** bad.
- Numeric $64\times 64$ YBE: $1.62\times 10^{-14}$; full unprojected $L=4$ $RTT$: $1.31\times 10^{-16}$.
- Exact symbolic identities matching the bulk 1-rod eigenvalue $L_0(u, z) = z^{-1}(c_u + b_u^2/(z - c_u))$ and hard-rod 2-body scattering $S_{2,2}(z_a, z_b) = -(z_b/z_a)(z_a z_b + 1 - 2\Delta z_b)/(z_a z_b + 1 - 2\Delta z_a)$ ($\Delta = \cosh\eta$):
  $$L_0(u, c(v)) = \frac{1}{\rho_7(v,u)} = \frac{\sinh(v-u+\eta)\sinh(v+\eta)}{\sinh(v-u)\sinh(v)},\qquad \frac{\rho_7(v_k, v_j)}{\rho_7(v_j, v_k)} = S_{2,2}\big(c(v_j), c(v_k)\big).$$

Setting $B_{\mathrm{HR}}(v) \equiv T_{00,11}(v)$, $A = T_{00,00}$, $D_1 = T_{01,01}$, $D_2 = T_{10,10}$, $D_3 = T_{11,11}$, the $RTT$ relation $R_{BA}(v,u)T_B(v)T_A(u) = T_A(u)T_B(v)R_{BA}(v,u)$ yields directly:
$$\begin{aligned}
[B_{\mathrm{HR}}(u), B_{\mathrm{HR}}(v)] &= 0, \\
A(u)B_{\mathrm{HR}}(v) &= \frac{1}{\rho_7(v,u)}B_{\mathrm{HR}}(v)A(u) - \frac{\rho_5(v,u)}{\rho_7(v,u)}B_{\mathrm{HR}}(u)A(v) - \frac{\rho_4(v,u)}{\rho_7(v,u)}T_{01}(u)T_{02}(v), \\
D_3(u)B_{\mathrm{HR}}(v) &= \frac{1}{\rho_7(u,v)}B_{\mathrm{HR}}(v)D_3(u) - \frac{\rho_5(u,v)}{\rho_7(u,v)}B_{\mathrm{HR}}(u)D_3(v) - \frac{\rho_4(u,v)}{\rho_7(u,v)}T_{13}(u)T_{23}(v), \\
D_1(u)B_{\mathrm{HR}}(v) &= \rho_6(u,v)T_{13}(v)T_{01}(u) + \rho_5(u,v)D_1(v)B_{\mathrm{HR}}(u), \\
D_2(u)B_{\mathrm{HR}}(v) &= \rho_6(u,v)T_{23}(v)T_{02}(u) + \rho_5(u,v)D_2(v)B_{\mathrm{HR}}(u).
\end{aligned}$$
(Checked on $|0\rangle$ at $L=7$: $A(u)B_{\mathrm{HR}}(v)|0\rangle$ residual $5.53\times 10^{-16}$, $D_3(u)B_{\mathrm{HR}}(v)|0\rangle$ residual $2.31\times 10^{-18}$, $[B_{\mathrm{HR}}(u), B_{\mathrm{HR}}(v)]|0\rangle$ residual $1.39\times 10^{-17}$.)

### 5.2 Proposition 3 (Off-shell hard-rod creation and periodic eigenvalues)

- **Off-shell $N$-rod state (verified numerically for $N=1..4, L=7..10$, NOT yet proved analytically for general $N, L$):** Acting on $|0\rangle = |00\cdots 0\rangle$, $B_{\mathrm{HR}}(u_1)\cdots B_{\mathrm{HR}}(u_N)|0\rangle$ is supported exclusively on non-wraparound $N$-hard-rod states $|x_1, x_1+1, \dots, x_N, x_N+1\rangle$ ($0 \le x_1 < \dots < x_N \le L-2$, $x_{r+1}-x_r \ge 2$) and agrees with
  $$\left(\prod_{k=1}^N b(u_k)\right)\sum_{\substack{0\le x_1<\dots<x_N\le L-2 \\ x_{r+1}-x_r\ge 2}} \sum_{\pi\in S_N}\left[\prod_{j<k}\frac{1}{\rho_7(u_{\pi(k)}, u_{\pi(j)})}\right]\left(\prod_{r=1}^N c(u_{\pi(r)})^{x_r}\right)|x_1,x_1+1,\dots,x_N,x_N+1\rangle$$
  to $1.33\times 10^{-16}$ ($N=1,L=7$), $8.68\times 10^{-16}$ ($N=2,L=7$), $1.38\times 10^{-15}$ ($N=3,L=8$), and $3.61\times 10^{-15}$ ($N=4,L=10$).
- **Immobile single particles:** $T_{00,10}(u)|0\rangle = |x=0\rangle$, $T_{00,01}(u)|0\rangle = |x=1\rangle$, and $T_{10,11}(u)|0\rangle = b(u)c(u)^{L-1}|x=L-1\rangle$. Acting with $B_{\mathrm{HR}}(v)$ on $|x_m = 2\rangle$ ($L=8$) yields the exact 6-term state $\sum_{x_r \in \{0,1,2\}} b(v)c(v)^{x_r}|x_r, x_r+1, 4\rangle + \sum_{x_r \in \{4,5,6\}} b(v)c(v)^{x_r-1}|2, x_r, x_r+1\rangle$ (error `0.0`), reproducing the $+2$-site shift / $S_{1,2}(k,p) = e^{-i(k-2p)}$ phase of `arXiv:2108.13724` Eq. (`bondpsi`).
- **Periodic eigenvalues and Bethe equations:** Cancelling the $B_{\mathrm{HR}}(u)$ unwanted term between $A(u)B_{\mathrm{HR}}(v)$ and $D_3(u)B_{\mathrm{HR}}(v)$ (using $\lim_{u\to v_k} \frac{(\rho_5/\rho_7)(u,v_k)}{(\rho_5/\rho_7)(v_k,u)} = -1$) reads off
  $$\Lambda_N^{\mathrm{HR}}(u; \{v_j\}) = \prod_{j=1}^N \frac{1}{\rho_7(v_j, u)} + c(u)^L \prod_{j=1}^N \frac{1}{\rho_7(u, v_j)},\qquad c(v_k)^L = \prod_{j\neq k} \frac{\rho_7(v_k, v_j)}{\rho_7(v_j, v_k)} = \prod_{j\neq k} S_{2,2}\big(c(v_j), c(v_k)\big),$$
  matching `arXiv:2108.13724` Eq. (`bondBetheeq2`) at $M=0$! Verified across $N=1..4, L=7..11$ to `7.4e-16`–`5.2e-15`.
- **Site-flipped $n=1$ $3\times 3$ intertwiner with $\mathcal{N} = 0$:** Swapping $|0\rangle \leftrightarrow |1\rangle$ (so $|1\rangle$ is a mobile 1-magnon), $\mathbb{A}_0 = \mathcal{R}_3 \operatorname{diag}(E, sE, -sE)\mathcal{L}_3$ ($s = \sqrt{c}$) holds **with identically zero nilpotent remainder** ($\mathcal{N} = 0$), and $\mathcal{L}_3 \mathbb{A}_1 \mathcal{R}_3$ is block upper-triangular (verified symbolically in `verify_hardrod_aba.py`).
- **Honest periodic-boundary gap:** Because $B_{\mathrm{HR}}(v_1)\cdots B_{\mathrm{HR}}(v_N)|0\rangle$ omits all configurations containing the wraparound rod $(L-1, 0)$ (1, 4, 6, 15, 10, and 20 configurations omitted in the six tested cases), it does not directly construct periodic eigenstates, and the $D_1, D_2$ terms remain individually nonzero on periodic eigenstates ($\|D_1|\Psi\rangle\|/\|\Psi\| = 0.021\text{–}0.351$, $\|D_2|\Psi\rangle\|/\|\Psi\| = 0.012\text{–}0.344$).

---

## 6. Summary of Verification Data and Reproduction

Both verification scripts are completely self-contained (zero imports from `.tmp/`), single-threaded, use `< 4 GB` RAM, and write compact JSON summaries.

**Exact reproduction command:**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
TMPDIR=./.tmp/PC-003639 python3 submission/PC-003639/verify_cxxz_aba.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
TMPDIR=./.tmp/PC-003639 python3 submission/PC-003639/verify_hardrod_aba.py
```

- `verify_cxxz_aba.py` (19.43 s) $\to$ `cxxz_verification.json`:
  - Symbolic `R_sym` (`53` entries): `RLL` `0/123`, unitarity `0/625` & `0/625`, regularity `0/625`, YBE `1.15e-14`, $L=4$ $RTT$ `1.05e-15` ($a=0$) & `4.52e-16` ($a=0.8$), $L=6$ Rydberg leakage `0.0`, $[t(u),t(v)]$ `5.00e-17` ($L=10,M=3$) & `3.20e-17` ($L=12,M=4$).
  - Symbolic `tWDK` elimination: `0` residual; numeric $L=8$ all-$x$ error `1.11e-15`.
  - Symbolic intertwiner ($n=0,1,2$): all 15 identities `== 0`; general-$n$ $c(z_j,z_k)+S(z_k,z_j)c(z_k,z_j)=0$; numeric $n=3$ `8.38e-15`, $n=4$ `1.29e-14`; off-shell $n=1, L=8$ $M_{01}$ defect ($y\ge 2$) `1.18e-16`.
  - Eigenvalues & $B_{\mathrm{per}}$ (one size beyond $L=13$):

| $a$ | $L$ | $M$ | $\hat{t}(v)$ rel. err | $\Pi B_{\mathrm{per}}(v)$ rel. err |
|---:|---:|---:|---:|---:|
| 0.8 | 6 | 3 (max) | `3.01e-16` | `1.29e-15` |
| 0.8 | 7 | 1 | `3.13e-16` | `1.22e-16` |
| 0.8 | 8 | 2 | `1.10e-15` | `3.48e-16` |
| 0.8 | 8 | $3\to 4$ (max) | — | `1.85e-15` |
| 0.8 | 10 | 3 | `4.85e-14` | `1.32e-15` |
| 0.8 | 12 | 4 | `2.30e-15` | `1.92e-15` |
| 0.0 | 12 | 5 | `3.40e-15` | `9.05e-16` |
| 0.5 | 13 | 5 | `3.62e-14` | `1.26e-15` |
| 0.8 | 14 | 4 | `5.11e-15` | `2.42e-15` |
| 0.2 | 14 | 5 | `2.78e-15` | `9.61e-15` |

  - Full-spectrum ED vs BA ($a=0.8$): $L=6$ matches $1/1, 6/6, 5/5$ distinct $E$ (with `M=3` singular/missed by random init; physical $M=3$ root separately verified above to `3.01e-16`), $L=7$ matches $1/1, 7/7, 7/8, 1/4$ distinct $E$ (`max_res_H <= 1.4e-15`), $L=8$ matches $1/1, 8/8, 10/12, 4/10, 0/1$ distinct $E$ (`max_res_H <= 4.3e-15`, noting `M=4` has maximal-filling singular states $|0,2,4,6\rangle \pm |1,3,5,7\rangle$).
  - Note: automated homotopy+random init did not exhaustively retrieve all complex-string roots at $L=7, M=3$ and $L=8, M=2,3$; every retrieved root matches both $H_{\mathcal{L}}$ and $\hat{t}(v)$ to $\le 6.2\times 10^{-15}$.
  - Obstructions: $M=1$ 3-basis residual `1.4e-16`–`2.7e-16` vs $B_D$-only `0.682`; $M=3$ off-shell formula `4.6e-16`–`1.45e-14`; $M=5, L=12$ $x_1\ge 1$ universal residual `3.14e-15` vs $x_1=0$ residual `0.188`; iterated $B_{\mathrm{per}}^3|0\rangle$ at $L=8$ residual `0.981`.

- `verify_hardrod_aba.py` (4.48 s) $\to$ `hardrod_verification.json`:
  - Symbolic `R_hr` (`26` entries): `RLL` `0/69`, unitarity `0/256`, regularity `0/256`, `L0 == 1/rho7`, `rho7_ratio == S22`, YBE `1.62e-14`, $L=4$ $RTT$ `1.31e-16`.
  - Vacuum $RTT$ ($L=7$): $A(u)B_{\mathrm{HR}}(v)|0\rangle$ `5.53e-16`, $D_3(u)B_{\mathrm{HR}}(v)|0\rangle$ `2.31e-18`, $[B_{\mathrm{HR}}(u), B_{\mathrm{HR}}(v)]|0\rangle$ `1.39e-17`.
  - Off-shell $B_{\mathrm{HR}}^N|0\rangle$: `1.33e-16` ($N=1,L=7$), `8.68e-16` ($N=2,L=7$), `1.38e-15` ($N=3,L=8$), `3.61e-15` ($N=4,L=10$).
  - Periodic eigenvalues ($N=1..4, L=7..11$, one size beyond $L=10$): `9.69e-16` ($1,7$), `2.90e-15` ($2,7$), `5.21e-15` ($3,8$), `4.29e-15` ($3,10$), `7.40e-16` ($4,10,\eta=0.9i$), `1.10e-15` ($4,11,\eta=0.9i$).
  - $N=1$ rod + $M=1$ particle ($L=8$): `0.0`.
  - Site-flipped $n=1$ $3\times 3$ intertwiner ($\mathcal{N}=0$): exact symbolic zero.

## References (All Opened and Read Directly)

1. L. Corcoran, M. de Leeuw, and B. Pozsgay, *Integrable models on Rydberg atom chains*, SciPost Phys. 18, 139 (2025), `arXiv:2405.15848` (Secs. 2–4, 7.1, 9; Eq. `eq:Laxr4`, `eq:constrainedxxz`).
2. F. C. Alcaraz and M. J. Lazo, *Exactly solvable interacting vertex models*, J. Stat. Mech. (2007) P08008, `arXiv:0706.2178` (Secs. 3–4; Eqs. `c0`–`c34`).
3. F. C. Alcaraz and R. Z. Bariev, *An exactly solvable constrained XXZ chain*, `cond-mat/9904042` (Eqs. 3–4, 8–9; note Eq. (8) prints $\cos 2k_i$ whereas the single-particle energy above it prints $\cos k$).
4. B. Pozsgay, T. Gombor, and A. Hutsalyuk, *Integrable hard rod deformation of the Heisenberg spin chains*, Phys. Rev. E 104, 064124 (2021), `arXiv:2108.13724` (Secs. 3–5; Eqs. `bondpsi`, `bondBetheeq2`, `hrdefXXZ1`, `R-hrdXXZ`).
5. Y. Miao and K. Fukai, *A Novel Algebraic Approach to Medium-Range Solvable Models*, `arXiv:2611.29351` (Secs. 3–6; Eq. `eq:H-zigzag`).
6. *(Related vertex-model ABA, abstract consulted via arXiv search)* M. J. Martins and P. B. Ramos, *Exact solution of the lattice vertex model analog of the coupled Bariev XY chains*, `cond-mat/9701020` (ABA for a lattice vertex analog of coupled Bariev XY chains using Hecke algebra symmetry, distinct from the range-4 constrained XXZ and range-3 hard-rod XXZ Lax operators studied here).

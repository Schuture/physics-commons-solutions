# Exact Maximal Quantum Value of the Elegant Joint Measurement Bilocal Witness (`PC-011626`)

## Main Result

**Theorem 1 (Exact complex quantum optimum).**
Consider the bilocal network $A \leftarrow \rho_{AB_1} \otimes \rho_{B_2C} \rightarrow C$, where $\rho_{AB_1}$ and $\rho_{B_2C}$ are arbitrary independent density operators (pure or mixed, trace-class positive operators of unit trace) on arbitrary complex Hilbert spaces $\mathcal{H}_A \otimes \mathcal{H}_{B_1}$ and $\mathcal{H}_{B_2} \otimes \mathcal{H}_C$ (finite- or separable infinite-dimensional). Let Alice and Charlie each perform three arbitrary binary POVMs $\{E_{\pm|x}\}_{x=1}^3$ and $\{F_{\pm|z}\}_{z=1}^3$ with outcomes $a,c\in\{+1,-1\}$, and let Bob perform a single four-outcome POVM $\{M_b\}_{b=0}^3$ on $\mathcal{H}_{B_1}\otimes\mathcal{H}_{B_2}$ whose outcomes are labeled by the regular tetrahedron vertices
$$m_0 = (+1,+1,+1), \quad m_1 = (+1,-1,-1), \quad m_2 = (-1,+1,-1), \quad m_3 = (-1,-1,+1),$$
so that $b^1 b^2 b^3 = +1$ and $B^y = \sum_{b=0}^3 m_b^y M_b$ ($y\in\{1,2,3\}$). Define (Tavakoli, Gisin, and Branciard, *Phys. Rev. Lett.* **126**, 220401 (2021), `arXiv:2006.16694`):
$$S = \sum_{y=1}^3 \langle B^y C_y \rangle - \sum_{x=1}^3 \langle A_x B^x \rangle, \qquad T = \sum_{\substack{x,y,z\in\{1,2,3\}\\ x,y,z\text{ distinct}}} \langle A_x B^y C_z \rangle, \qquad S_{\mathrm{TGB}} = \frac{S}{3} - T.$$
Let $Z = \max(\mathcal{C}_{\mathrm{other}})$ be the maximum absolute value of all remaining 51 one-, two-, and three-party correlators:
- 9 one-party: $\langle A_x\rangle, \langle B^y\rangle, \langle C_z\rangle$;
- 21 two-party: $\langle A_x B^y\rangle$ ($x\neq y$), $\langle B^y C_z\rangle$ ($y\neq z$), and $\langle A_x C_z\rangle$ (all $x,z$);
- 21 three-party: $\langle A_x B^y C_z\rangle$ with $|\{x,y,z\}|\le 2$.

Then over **all** complex quantum bilocal strategies with $Z = 0$,
$$\sup S_{\mathrm{TGB}} = 4,$$
and the supremum is **attained** by the two-singlet, Pauli-observable, Elegant Joint Measurement (EJM) strategy of Tavakoli, Gisin, and Branciard (2021). In particular, no other quantum states, measurements, or Hilbert-space dimensions can exceed $4$.

**Theorem 2 (Bonus: strict real–complex separation).**
If all density operators and measurement effects are restricted to **real** Hilbert spaces (real symmetric operators), then every real quantum bilocal strategy with $Z = 0$ satisfies
$$S_{\mathrm{TGB}} \le \frac{77}{20} = 3.85 < 4,$$
certified by an independent exact-rational sum-of-squares proof (`cert_real_77_20.json`). (At a higher numerical SDP level `d3_lam23M_R` we further obtain $S_{\mathrm{TGB}}^{\mathrm{real}} \le 3.673928$.) Since the classical (hence trivially real, diagonal) bilocal model from `arXiv:2006.16694` footnote 3 (`\label{footnote_biloc_model_theta_pi_2}` at $\theta = \pi/2, V_1 = V_2 = 1$ — uniform $\alpha = -\vec{m}_a$, $\gamma = +\vec{m}_c$, deterministic $A_x = \alpha_x$, $C_z = \gamma_z$, and $p(b|\alpha,\gamma)=1$ iff $-\alpha = \vec{m}_b = \gamma$ or $\det(-\alpha,\vec{m}_b,\gamma)>0$) satisfies $Z = 0$ with $S = 0$, $T = -3$, hence $S_{\mathrm{TGB}} = 3$, this establishes $3 \le \sup_{\mathbb{R}} S_{\mathrm{TGB}} \le 3.85 < 4 = \sup_{\mathbb{C}} S_{\mathrm{TGB}}$.

*(Note: Theorem 1 works verbatim for product states $\omega_1 \otimes_{\min} \omega_2$ on unital $C^*$-algebras as well, since the proof uses only algebraic relations, positivity $\omega(P^\dagger P)\ge 0$, Hermiticity $\omega(X^\dagger)=\overline{\omega(X)}$, and factorization $\omega(w_A w_C) = \omega(w_A)\omega(w_C)$.)*

---

## Why Prior SDP Bounds Stopped at 4.366 / 4.380

The strongest prior published upper bounds are from Klep, Magron, Volčič, and Wang, *"State polynomials: positivity, optimization and nonlinear Bell inequalities"*, *Math. Program.* **207**, 645–691 (2024) (`arXiv:2301.12513`, Example 8.1.3 `\label{exaZ0}`):
- Real setting: $4.46613$ ($d=3$, 1.94 s), $4.37666$ ($d=4$, 5346 s), and $4.36605$ ($d=5$, 566,979 s via `COSMO`, 4 PSD blocks of sizes $3838,3838,3838,3739$ and $1{,}352{,}093$ affine constraints).
- Complex setting: $4.46665$ ($d=3$, 20.1 s) and $4.37951$ ($d=4$, 47,138 s, 4 PSD blocks of sizes $1012,1012,1012,958$ and $210{,}501$ affine constraints).

Direct inspection of `arXiv:2301.12513` (Section 8.1.3) and its companion code `NCTSSOS/examples/stateopt.jl` (line 132: `statepop([statepoly(supp, coe)], n, d, constraint="unipotent", vargroup=[3;3;3], TS=false, solve=true, bilocal=[3;7], zero_moments=zero_moments)`) reveals a major omission: **it modeled Bob as performing three arbitrary non-commuting binary observables** $B_1, B_2, B_3$ with $B_y^2 = I$, omitting both commutativity $[B_y, B_{y'}] = 0$ and the four-outcome relation $B_1 B_2 B_3 = +I$.

By contrast, Bob's single four-outcome measurement dilates to four orthogonal projectors $\Pi_0,\Pi_1,\Pi_2,\Pi_3$ summing to $I$ (equivalently, commuting involutions $B^y$ with $B^1 B^2 B^3 = +I$), collapsing Bob's operator algebra to the 4-element abelian algebra $\mathbb{C}^4$. Combined with a degree-2 scalar extension $\lambda(A_x A_y), \lambda(C_z C_w)$ and $G_{48} = S_4 \times \mathbb{Z}_2$ symmetry, the SDP drops straight to $4$ on a 76-element basis (largest irrep block $13\times 13$) in $0.07$ s, yielding a fully exact rational certificate.

---

## Complete Proof of Theorem 1

### Step 1: Reduction to Projective Measurements (Exact in Finite and Infinite Dimensions)

Given any bilocal strategy $(\mathcal{H}_A, \mathcal{H}_{B_1}, \mathcal{H}_{B_2}, \mathcal{H}_C, \rho_{AB_1}, \rho_{B_2C}, \{E_{\pm|x}\}, \{F_{\pm|z}\}, \{M_b\})$:

1. **Alice (and analogously Charlie).** Attach three local qubit ancillas to $\mathcal{H}_A$: set $\tilde{\mathcal{H}}_A = \mathcal{H}_A \otimes (\mathbb{C}^2)^{\otimes 3}$ and $\tilde\rho_{AB_1} = \rho_{AB_1} \otimes |000\rangle\langle 000|$. On $\mathcal{H}_A \otimes \mathbb{C}^2_x$ ($x\in\{1,2,3\}$), since $E_{+|x}$ and $E_{-|x} = I_A - E_{+|x}$ are commuting positive contractions, the Halmos operator
   $$U_x = \begin{pmatrix} \sqrt{E_{+|x}} & -\sqrt{E_{-|x}} \\ \sqrt{E_{-|x}} & \sqrt{E_{+|x}} \end{pmatrix}$$
   is an exact unitary ($U_x^\dagger U_x = U_x U_x^\dagger = I$). Define the self-adjoint involution $A_x = U_x^\dagger (I_A \otimes \sigma_z^{(x)}) U_x \otimes I_{\text{other}}$. Then $A_x = A_x^\dagger$, $A_x^2 = I$, and $\langle 000| A_x |000\rangle = E_{+|x} - E_{-|x}$ for every $x\in\{1,2,3\}$. The same construction on $\tilde{\mathcal{H}}_C = \mathcal{H}_C \otimes (\mathbb{C}^2)^{\otimes 3}$ gives self-adjoint involutions $C_z$ ($C_z^2 = I$) with $\langle 000| C_z |000\rangle = F_{+|z} - F_{-|z}$.

2. **Bob.** Set $\mathcal{H}_B = \mathcal{H}_{B_1} \otimes \mathcal{H}_{B_2}$. Define the isometry $W : \mathcal{H}_B \to \mathcal{H}_B \otimes \mathbb{C}^4$ by $W|\phi\rangle = \sum_{b=0}^3 (\sqrt{M_b}|\phi\rangle)\otimes |b\rangle$, which satisfies $W^\dagger W = \sum_{b=0}^3 M_b = I_B$ so $WW^\dagger$ is an orthogonal projection. Enlarge $\mathcal{H}_{B_1}$ to $\tilde{\mathcal{H}}_{B_1} = \mathcal{H}_{B_1} \otimes \mathbb{C}^5$ (keeping the two sources strictly independent by replacing $\tilde\rho_{AB_1}$ with $\tilde\rho_{AB_1} \otimes |0\rangle\langle 0|_{\mathbb{C}^5}$). Identifying $\tilde{\mathcal{H}}_B = \mathcal{H}_B \oplus (\mathcal{H}_B \otimes \mathbb{C}^4)$, the self-adjoint operator
   $$U_B = \begin{pmatrix} 0 & W^\dagger \\ W & I_{\mathcal{H}_B\otimes\mathbb{C}^4} - WW^\dagger \end{pmatrix}$$
   satisfies $U_B^\dagger U_B = U_B^2 = I_{\tilde{\mathcal{H}}_B}$ in arbitrary (finite or infinite) dimension. Define
   $$\Pi_0 = U_B^\dagger \big(I_B \otimes (|0\rangle\langle 0| + |1\rangle\langle 1|)\big) U_B, \qquad \Pi_b = U_B^\dagger \big(I_B \otimes |b+1\rangle\langle b+1|\big) U_B \quad (b=1,2,3).$$
   Then $\Pi_b = \Pi_b^\dagger$, $\Pi_b \Pi_{b'} = \delta_{bb'}\Pi_b$, $\sum_{b=0}^3 \Pi_b = I_{\tilde{\mathcal{H}}_B}$, and since $U_B(|\phi\rangle\otimes|0\rangle) = \sum_{b=0}^3 (\sqrt{M_b}|\phi\rangle)\otimes|b+1\rangle$, we have $\langle 0|_{\mathbb{C}^5} \Pi_b |0\rangle_{\mathbb{C}^5} = M_b$ for all $b$. Setting $B^y = \sum_{b=0}^3 m_b^y \Pi_b$ gives commuting self-adjoint involutions with $B^1 B^2 B^3 = +I$, reproducing all joint probabilities $p(a,b,c|x,z)$ and hence all 63 one-, two-, and three-party correlators identically.

Let $\omega(X) = \mathrm{Tr}[(\tilde\rho_{AB_1}\otimes\tilde\rho_{B_2C}) X]$. Note:
- $A_x, \Pi_b, C_z$ are bounded self-adjoint operators commuting across parties.
- For any word $w_A$ in $\{A_1,A_2,A_3\}$ and $w_C$ in $\{C_1,C_2,C_3\}$, bilocal independence implies exact factorization:
  $$\omega(w_A w_C) = \omega(w_A)\,\omega(w_C).$$
- For any finite product of scalars $s = \prod_\ell \omega(u_\ell)$ and any operator word $v$, scalar linearity gives $s\,\omega(v) = \prod_\ell \omega(u_\ell)\cdot \omega(v)$.
- For every operator $P = \sum_i c_i \big(\prod_{a\in\mathrm{pref}_i}\omega(a)\big) w_{A,i} \Pi_0 w_{C,i}$, positivity gives $\omega(P^\dagger P) \ge 0$ (and real).
- Moreover, $\omega(a^*) = \overline{\omega(a)}$ for every atom $a = (w_A, b, w_C)$, where $a^* = (\mathrm{rev}(w_A), b, \mathrm{rev}(w_C))$. (In real Hilbert spaces, we additionally have $\omega(w_A) = \mathrm{Tr}(\tilde\rho_A w_A) = \mathrm{Tr}(\tilde\rho_A^T w_A^T) = \omega(\mathrm{rev}(w_A))$ and similarly $\omega(w_C) = \omega(\mathrm{rev}(w_C))$, with no partial reversal applied to atoms containing $\Pi_b$.)

### Step 2: Symmetry Group $G_{48} = S_4 \times \mathbb{Z}_2$ and Conjugation Averaging

For any permutation $\pi \in S_3$ and any sign triple $s = (s_1,s_2,s_3) \in \{\pm 1\}^3$ with $s_1 s_2 s_3 = +1$, define the relabeling
$$A_x \mapsto s_x A_{\pi(x)}, \qquad C_z \mapsto s_z C_{\pi(z)}, \qquad B^y \mapsto s_y B^{\pi(y)}.$$
This induces the vertex permutation $\Pi_b \mapsto \Pi_{\mathrm{bmap}(b)}$ on $\{0,1,2,3\}$ determined by $m_{\mathrm{bmap}(b)}^{\pi(y)} = s_y m_b^y$ (forming $S_4$ of order 24). Together with the $\mathbb{Z}_2$ party swap $(A_x, B^y, C_z) \mapsto (-C_x, B^y, -A_z)$, we obtain the order-48 group $G_{48} = S_4 \times \mathbb{Z}_2$. Every $g \in G_{48}$ maps any valid quantum bilocal strategy $\omega$ with $Z=0$ to another valid quantum bilocal strategy $\omega_g = \omega \circ g$ satisfying the same operator algebra, bilocal factorization, all 51 $Z=0$ equations, and the exact same witness value $\omega_g(S_{\mathrm{TGB}}) = \omega(S_{\mathrm{TGB}})$.

Define the real-valued linear functional on formal products of scalar atoms $K = (a_1,\dots,a_r)$ by
$$L(K) := \frac{1}{96}\sum_{g\in G_{48}}\bigl(\omega_g(K) + \overline{\omega_g(K)}\bigr) = \frac{1}{48}\sum_{g\in G_{48}} \mathrm{Re}\,\omega_g(K),$$
where $\omega_g(a_1,\dots,a_r) = \prod_{\ell=1}^r \omega_g(a_\ell)$. Then:
1. $L(K) = L(\mathrm{avg}_{96}(K))$ for every formal polynomial, where $\mathrm{avg}_{96}(K) = \frac{1}{96}\sum_{g\in G_{48}}(g(K) + g(K)^*)$.
2. $L(4 - S_{\mathrm{TGB}}) = 4 - S_{\mathrm{TGB}}(\omega)$ (exact, since $4 - S_{\mathrm{TGB}}$ is $G_{48}$- and conjugation-invariant).
3. For every `sum` identity $e = \big(\prod_{a\in\mathrm{oth}} a\big)\big(\sum_{b=0}^3 (w_A, b, w_C) - (w_A, -1, w_C)\big)$, we have $\omega_g(e) = 0$ for all $g$, hence $L(e) = 0$.
4. For every `z0` identity $e = \big(\prod_{a\in\mathrm{oth}} a\big)\big(\sum_{b=0}^3 c_b (w_A, b, w_C)\big)$ where $\sum_{b=0}^3 c_b (w_A, b, w_C)$ is one of the 51 auxiliary correlators, $\omega_g(e) = 0$ for all $g$, hence $L(e) = 0$.
5. Every formal monomial containing a single-party atom $(A_x, -1, ())$ or $((), -1, C_z)$ evaluates to $0$ under every $\omega_g$ (since $\langle A_x\rangle = \langle C_z\rangle = 0$ in $Z=0$), hence under $L$.
6. For any real vector $v = (v_i)_{i=0}^{75}$ and basis elements $p_i = (\mathrm{pref}_i, w_{A,i}, w_{C,i})$, letting $P_{g,v} = \sum_i v_i \big(\prod_{a\in\mathrm{pref}_i}\omega_g(a)\big) w_{A,i} \Pi_0 w_{C,i}$, we have
   $$L\!\Big(\big(\textstyle\sum_i v_i p_i\big)^* \Pi_0 \big(\textstyle\sum_i v_i p_i\big)\Big) = \frac{1}{48}\sum_{g\in G_{48}} \omega_g(P_{g,v}^\dagger P_{g,v}) \ge 0.$$

### Step 3: Exact Rational Sum-of-Squares Certificate

Consider the 76-element $H_{12}$-closed basis $\mathcal{B}$ (where $H_{12} = S_3 \times \mathbb{Z}_2$ is the stabilizer of $\Pi_0$ in $G_{48}$):
$$\mathcal{B} = \bigl\{(1, w_A, w_C) : |w_A|\le 2,\; |w_C|\le 2,\; |w_A|+|w_C|\le 3\bigr\} \;\cup\; \bigl\{(\lambda(A_x A_y), 1, 1),\, (\lambda(C_z C_w), 1, 1) : x\neq y,\; z\neq w\bigr\},$$
with $64 + 12 = 76$ elements (all words reduced via $A_x^2 = C_z^2 = I$).

From the dual solution of the $H_{12}$-block-diagonalized state-polynomial SDP on $\mathcal{B}$ (solved in $0.07$ s by `CLARABEL`), we extract the $76\times 76$ PSD matrix $G^*$ supported on the exact 68-dimensional rational kernel $\ker(M_0(\mathrm{EJM}))$ (since $M_0(\mathrm{EJM}) \in \mathbb{Q}^{76\times 76}$ has exact rank 8) and the 34 equality multipliers $y^* \in \mathbb{Q}^{34}$. Solving the exact $124\times 124$ rational stationarity system over $\mathbb{Q}$ (`sympy.Matrix.LUsolve`) automatically yields dual objective exactly equal to $4$, and exact rational $LDL^T$ factorization certifies $G^* = \sum_{j=1}^{68} d_j v_j v_j^T$ with **all 68 pivots strictly positive** ($d_j \in \mathbb{Q}_{>0}$, $\min_j d_j \approx 3.076\times 10^{-3}$, $\max_j d_j \approx 0.5655$).

The standalone stdlib-only verifier `verify_certificate.py` loads `cert_exact_4.json` and checks in exact `fractions.Fraction` arithmetic (zero floating point, zero SDP solver):
1. All 68 weights satisfy $d_j > 0$.
2. All 48 group elements preserve $B^y = \sum_b m_b^y \Pi_b$, $S_{\mathrm{TGB}}$, and $Z=0$.
3. Every equality term in `eq_terms` is either a valid `sum` identity or one of the 51 valid `z0` auxiliary correlators (count explicitly verified to be 51).
4. Expanding $\mathrm{avg}_{96}\!\left(\sum_{j=1}^{68} d_j (\sum_i v_{j,i} p_i)^* \Pi_0 (\sum_i v_{j,i} p_i) - \sum_{m=1}^{34} y_m e_m\right)$ in the free bilocal *-algebra and dropping 171 monomials containing vanishing 1-party factors $\lambda(A_x)$ or $\lambda(C_z)$ yields **exactly** $4 - S_{\mathrm{TGB}}$ (0 discrepancies across all 49 remaining monomials; elapsed 7.02 s).

Hence $4 - S_{\mathrm{TGB}}(\omega) = \frac{1}{48}\sum_{g\in G_{48}} \sum_{j=1}^{68} d_j\,\omega_g(P_{g,v_j}^\dagger P_{g,v_j}) \ge 0$, i.e., $S_{\mathrm{TGB}}(\omega) \le 4$ for every complex quantum bilocal strategy with $Z=0$.

### Step 4: Exact Attainment by EJM

`verify_certificate.py` also verifies in exact $\mathbb{Q}[i]$ Pauli matrix algebra that the two-singlet state $|\psi^-\rangle\langle\psi^-|^{\otimes 2}$, Pauli observables $A_x = \sigma_x$, $C_z = \sigma_z$, and Bob's four rank-1 EJM projectors
$$P_b = \frac{1}{4}\!\left(I_4 + \frac{1}{2}\sum_{x=1}^3 m_b^x (\sigma_x \otimes I - I \otimes \sigma_x) - \frac{1}{2}\sum_{x,y,z\text{ distinct}} m_b^y (\sigma_x \otimes \sigma_z)\right)$$
satisfy $P_b = P_b^\dagger$, $P_b P_{b'} = \delta_{bb'} P_b$, $\mathrm{Tr}(P_b) = 1$, $\sum_{b=0}^3 P_b = I_4$, all 51 auxiliary correlators vanish identically, $S = 3$, $T = -3$, and $S_{\mathrm{TGB}} = 4$. (By Step 3, we also verified directly on the EJM family $(\theta, V_1, V_2)$ that the exact rational Gram sum reproduces $4 - S_{\mathrm{TGB}}(\theta, V_1, V_2)$ to $\sim 10^{-15}$, vanishing at $\theta = 0, V_1 = V_2 = 1$.)

---

## Numerical Progression Table and Independent Cross-Checks

| Model / Relaxation | Bob algebra | Setting | Basis size (blocks) | Upper bound | Time |
|---|---|---|---:|---:|---:|
| Klep et al. `2301.12513`, $d=3$ | non-abelian | real | (130,105,105,105) | `4.46613` | 1.94 s |
| Klep et al. `2301.12513`, $d=4$ | non-abelian | real | (678,678,678,646) | `4.37666` | 5,346 s |
| Klep et al. `2301.12513`, $d=5$ (`COSMO`) | non-abelian | real | (3838,3838,3838,3739) | `4.36605` | 566,979 s |
| Klep et al. `2301.12513`, $d=3$ | non-abelian | complex | (178,134,134,134) | `4.46665` | 20.1 s |
| Klep et al. `2301.12513`, $d=4$ | non-abelian | complex | (1012,1012,1012,958) | `4.37951` | 47,138 s |
| Our `d=2`, no state-poly | abelian $\mathbb{C}^4$ | complex | 28 (full) | `4.57422213` | 0.25 s |
| Our `d=3`, no state-poly | abelian $\mathbb{C}^4$ | complex | 88 (10,7,6,7,15,14) | `4.37436853` | 0.16 s |
| Our `d=3`, no state-poly | abelian $\mathbb{C}^4$ | real | 88 (10,7,6,7,15,14) | `4.00439445` | 0.13 s |
| Our `op2 + lam2_w0` (sym) | abelian $\mathbb{C}^4$ | complex | 40 (6,3,2,3,7,6) | `4.12242132` | 0.03 s |
| Our `op2 + lam2_w0` (**no-sym** Hermitian) | abelian $\mathbb{C}^4$ | complex | 4×(80×80 realified) | `4.12242092` | 74.95 s |
| Our `op2 + lam2_w0` (sym) | abelian $\mathbb{C}^4$ | real | 40 (6,3,2,3,7,6) | `4.12137056` | 0.02 s |
| Our `op2 + lam2_w0` (**no-sym** real) | abelian $\mathbb{C}^4$ | real | 4×(40×40) | `4.12137052` | 4.5 s |
| Our `op3e2_none` ($\mathcal{B}$ above) | abelian $\mathbb{C}^4$ | complex | 76 (9,6,5,6,13,12) | **`3.99999998`** | 0.07 s |
| **Exact rational cert (`cert_exact_4.json`)** | abelian $\mathbb{C}^4$ | **complex** | 76 (rank-68 $G^*\succeq 0$) | **`4` (exact)** | **7.02 s verify** |
| Our `op3e2_none` ($\mathcal{B}$ above) | abelian $\mathbb{C}^4$ | real | 76 (9,6,5,6,13,12) | `3.81963126` | 0.05 s |
| **Exact rational cert (`cert_real_77_20.json`)** | abelian $\mathbb{C}^4$ | **real** | 76 (rank-76 $G^*\succ 0$) | **`77/20 = 3.85`** | **6.94 s build+verify** |
| Our `d2_lam2_tot3` | abelian $\mathbb{C}^4$ | real | 148 (15,12,11,12,25,24) | `3.79881332` | 0.35 s |
| Our `d3_lam23M` | abelian $\mathbb{C}^4$ | real | 280 (27,24,21,22,47,46) | `3.67392780` | 6.58 s |

*(Every SDP basis in `spop_sym.py` was also independently sanity-checked on random bilocal strategies across dimensions $(2,2),(2,3),(3,2),(3,3),(2,4)$ with brute-force $G_{48}$ averaging: canonicalization error $\le 8.3\times 10^{-17}$, all block minimum eigenvalues $\ge -7.5\times 10^{-16}$.)*

Multi-start augmented-Lagrangian optimization (`.tmp/PC-011626/seesaw.py`, not included in `submission/PC-011626/`) confirmed $S_{\mathrm{TGB}} \approx 3.99999993$ ($Z=4.4\times 10^{-8}$) for $2\times 2$ rank-1 complex and $3.99999986$ ($Z=2.4\times 10^{-8}$) for $2\times 2$ full-POVM complex; for $2\times 2$ full-POVM real it reached only $1.667$ (whereas the classical $\theta=\pi/2$ bilocal model above is real and achieves $3$).

---

## Remaining Open Questions

1. **Exact real quantum maximum.** We proved $3 \le \sup_{\mathbb{R}} S_{\mathrm{TGB}} \le \frac{77}{20} = 3.85 < 4$ (and numerically $\le 3.673928$ at level `d3_lam23M_R`), but the exact real quantum supremum (and whether real quantum strategies can even exceed the conjectured classical bilocal bound $3$ when $Z=0$) remains open.
2. **General $Z > 0$ inequality.** The nonlinear inequality $S_{\mathrm{TGB}} \le 3 + 5Z$ (for general $Z > 0$) and its maximal quantum violation as a function of $Z$ remain separate questions (our certificate proves the exact $Z=0$ slice).
3. **Self-testing / rigidity.** Whether $S_{\mathrm{TGB}} = 4$ with $Z = 0$ uniquely self-tests the two-singlet, Pauli, and EJM strategy (up to local isometries and complex conjugation) was not addressed here.

---

## Files and Reproduction Commands

- `verify_certificate.py`: standalone stdlib-only exact `fractions.Fraction` verifier (verifies EJM attainment in $\mathbb{Q}[i]$ and exact `0 == 0` polynomial identity).
- `cert_exact_4.json` (1.8 MB): exact rational SoS certificate proving $S_{\mathrm{TGB}} \le 4$ for all complex quantum bilocal strategies with $Z=0$.
- `cert_real_77_20.json` (426 KB): exact rational SoS certificate proving $S_{\mathrm{TGB}} \le 77/20 = 3.85 < 4$ for all real quantum bilocal strategies with $Z=0$.
- `build_rational_cert.py`: regenerates `cert_exact_4.json` from scratch (`CLARABEL` + `sympy`, ~18 s).
- `build_real_cert.py`: regenerates and inline-verifies `cert_real_77_20.json` (`CLARABEL` + `sympy`, ~11 s).
- `spop_sym.py`: $G_{48}$-orbit + $H_{12}$-block-diagonalized state-polynomial SDP solver reproducing the progression table.
- `verify_nosym.py`: zero-symmetry, zero-conjugation-averaging complex Hermitian cross-check SDP (`4.12242092`).
- `check_real_bound.py`: random real-strategy sanity check + zero-symmetry real SDP cross-check (`4.12137052`).

Commands (single-threaded):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011626/verify_certificate.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011626/verify_certificate.py submission/PC-011626/cert_real_77_20.json
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011626/build_rational_cert.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011626/build_real_cert.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011626/spop_sym.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011626/verify_nosym.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011626/check_real_bound.py
```

## References (All Opened Directly)

1. A. Tavakoli, N. Gisin, and C. Branciard, *"Bilocal Bell inequalities violated by the quantum Elegant Joint Measurement"*, *Phys. Rev. Lett.* **126**, 220401 (2021); `arXiv:2006.16694`.
2. I. Klep, V. Magron, J. Volčič, and J. Wang, *"State polynomials: positivity, optimization and nonlinear Bell inequalities"*, *Math. Program.* **207**, 645–691 (2024); `arXiv:2301.12513` (and `https://github.com/wangjie212/NCTSSOS/blob/master/examples/stateopt.jl`, line 132).
3. A. Tavakoli, A. Pozas-Kerstjens, M.-X. Luo, and M.-O. Renou, *"Bell nonlocality in networks"*, *Rep. Prog. Phys.* **85**, 056001 (2022); `arXiv:2104.10700` (abstract opened).

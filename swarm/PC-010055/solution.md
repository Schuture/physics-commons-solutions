# Disproof of Low-Order Additivity of Doubly Minimized Sandwiched Rényi Mutual Information

**Problem:** PC-010055 — Low-order additivity of doubly minimized sandwiched Rényi mutual information for $\alpha \in [1/2, 2/3)$.

**Answer:** **FALSE** on the entire open interval $\alpha \in (1/2, 2/3)$ (and even when both the bipartite state $\rho_{AB}$ and the correlated reference states $\sigma_{AA'}, \tau_{BB'}$ are restricted to be strictly positive definite, on $\mathbb{C}^2 \otimes \mathbb{C}^2$). The single endpoint $\alpha = 1/2$ remains open (see Section 5).

---

## 1. Main Results

For density operators $\rho, \sigma$ on a finite-dimensional Hilbert space and $\alpha \in [1/2, 1)$, let
$$\tilde{Q}_\alpha(\rho \| \sigma) := \operatorname{Tr}\!\left[\left(\sigma^{\frac{1-\alpha}{2\alpha}} \rho \sigma^{\frac{1-\alpha}{2\alpha}}\right)^\alpha\right], \qquad \tilde{D}_\alpha(\rho \| \sigma) := \frac{1}{\alpha - 1} \log_b \tilde{Q}_\alpha(\rho \| \sigma),$$
with $\tilde{D}_\alpha(\rho \| \sigma) = +\infty$ when $\tilde{Q}_\alpha(\rho \| \sigma) = 0$ (here $b > 1$ is any fixed logarithm base; we quote numerical gaps in bits, $b = 2$). For a bipartite state $\rho_{AB}$ on $A \otimes B$, define
$$J_\alpha(\rho_{AB}) := \tilde{I}_\alpha^{\downarrow\downarrow}(A : B)_\rho = \inf_{\sigma_A \in S(A),\, \tau_B \in S(B)} \tilde{D}_\alpha(\rho_{AB} \| \sigma_A \otimes \tau_B) = \frac{1}{1-\alpha} \log_b \frac{1}{M_\alpha(\rho_{AB})},$$
where $M_\alpha(\rho_{AB}) := \sup_{\sigma_A \in S(A),\, \tau_B \in S(B)} \tilde{Q}_\alpha(\rho_{AB} \| \sigma_A \otimes \tau_B) \in (0, 1]$. Thus strict subadditivity $J_\alpha(\rho_{AB} \otimes \rho_{A'B'}) < 2 J_\alpha(\rho_{AB})$ is equivalent to strict supermultiplicativity $M_\alpha(\rho_{AB} \otimes \rho_{A'B'}) > M_\alpha(\rho_{AB})^2$.

Let $\{|\Phi^\pm\rangle, |\Psi^\pm\rangle\}$ be the standard Bell basis of $\mathbb{C}^2 \otimes \mathbb{C}^2$,
$$|\Phi^\pm\rangle := \frac{|00\rangle \pm |11\rangle}{\sqrt{2}}, \qquad |\Psi^\pm\rangle := \frac{|01\rangle \pm |10\rangle}{\sqrt{2}}.$$
For $\epsilon \in (0, 1/2)$, define the rank-2 two-qubit state
$$\rho_\epsilon := (1 - \epsilon) |\Phi^+\rangle\langle\Phi^+| + \epsilon |\Phi^-\rangle\langle\Phi^-|,$$
and for $\eta > 0$, $\delta \ge 0$ with $\eta + \delta < 1$, define the two-qubit reference state
$$\sigma_{\eta, \delta} := (1 - \eta - \delta)|\Phi^+\rangle\langle\Phi^+| + \eta|\Phi^-\rangle\langle\Phi^-| + \frac{\delta}{2}\big(|\Psi^+\rangle\langle\Psi^+| + |\Psi^-\rangle\langle\Psi^-|\big).$$
Note that $\sigma_{\eta,\delta} \succ 0$ whenever $\eta, \delta > 0$ and $\eta + \delta < 1$.

### Theorem 1 (Failure of additivity on all of $(1/2, 2/3)$)
For every $\alpha \in (1/2, 2/3)$, set $\gamma := \frac{1-\alpha}{\alpha} \in (1/2, 1)$ and $c := 2^{-\gamma} = 2^{1 - 1/\alpha} \in (1/2, 2^{-1/2})$. Then for all sufficiently small $\epsilon > 0$,
$$J_\alpha(\rho_\epsilon \otimes \rho_\epsilon) < 2 J_\alpha(\rho_\epsilon),$$
witnessed explicitly by the strictly positive-definite correlated reference states $\sigma_{AA'} = \tau_{BB'} = \sigma_{2c\epsilon,\, \epsilon^2} \succ 0$ (and also by the rank-2 Bell-diagonal state $\sigma_{2c\epsilon,\, 0}$). In fact,
$$\liminf_{\epsilon \to 0^+} \frac{2 J_\alpha(\rho_\epsilon) - J_\alpha(\rho_\epsilon \otimes \rho_\epsilon)}{\epsilon^{2\gamma}} \ge \frac{\alpha}{(1-\alpha)\ln b}\, 2^{-2\gamma^2}\big(2^{2\gamma} - 2\big) > 0.$$
Moreover, the full-rank state $\rho_{\epsilon, \zeta} := (1 - \zeta)\rho_\epsilon + \frac{\zeta}{4} I_4 \succ 0$ with $\zeta = \epsilon^5$ also satisfies $J_\alpha(\rho_{\epsilon, \zeta} \otimes \rho_{\epsilon, \zeta}) < 2 J_\alpha(\rho_{\epsilon, \zeta})$ for all sufficiently small $\epsilon > 0$, witnessed by the same strictly positive-definite reference $\sigma_{AA'} = \tau_{BB'} = \sigma_{2c\epsilon,\, \epsilon^2} \succ 0$.

### Theorem 2 (Certified concrete counterexamples, including a classical separable reference)
Using rigorous `mpmath.iv` interval-arithmetic branch-and-bound on the exact 3D reduced single-copy bound of Lemma 2 and independent 50-digit full $16\times 16$ matrix evaluations, strict non-additivity is certified at the following explicit rational parameters (reproduced by `submission/PC-010055/verify_counterexample.py`, output saved in `submission/PC-010055/certificates.json`):

| $\alpha$ | $\epsilon$ | $\eta$ | $\delta$ | Certified $U \ge M_\alpha(\rho_\epsilon)$ | Certified $\sqrt{L} \le \sqrt{\tilde{Q}_\alpha(\rho_\epsilon^{\otimes 2}\|\sigma_{\eta,\delta}^{\otimes 2})}$ | Certified $2J_\alpha(\rho_\epsilon) - J_\alpha(\rho_\epsilon^{\otimes 2})$ (bits) | Full $16\times 16$ diff |
|---|---|---|---|---|---|---|---|
| $11/20 = 0.55$ | $1/10$ | $4/25$ | $1/10000$ | $0.69131556977$ | $0.69151289563$ | $\ge +0.001830$ | $1.9\times 10^{-29}$ |
| $29/50 = 0.58$ | $1/10$ | $8/25$ | $1/1000$ | $0.68626621968$ | $0.68688949765$ | $\ge +0.006237$ | $1.2\times 10^{-30}$ |
| $3/5 = 0.60$ | $1/10$ | $49/100$ | $1/1000$ | $0.68673312214$ | $0.68718203627$ | $\ge +0.004714$ | $2.8\times 10^{-31}$ |
| $5/8 = 0.625$ | $1/20$ | $49/100$ | $1/1000$ | $0.67053545626$ | $0.67165011174$ | $\ge +0.012780$ | $6.3\times 10^{-31}$ |
| $16/25 = 0.64$ | $1/100$ | $1/10$ | $1/1000$ | $0.64682257585$ | $0.64720507189$ | $\ge +0.004738$ | $9.8\times 10^{-31}$ |
| $33/50 = 0.66$ | $1/1000$ | $1/20$ | $1/100000$ | $0.63410467181$ | $0.63418079564$ | $\ge +0.001019$ | $1.0\times 10^{-29}$ |

Two additional certified witnesses at $\alpha = 5/8$, $\epsilon = 1/20$:
1. **Classical (separable, zero-entanglement) rank-2 reference:** Setting $\eta = 1/2, \delta = 0$ gives $\sigma_{AA'} = \tau_{BB'} = \frac{1}{2}(|00\rangle\langle 00| + |11\rangle\langle 11|)$, achieving $\tilde{Q}_{5/8}(\rho_{1/20}^{\otimes 2} \| \sigma_{1/2,0}^{\otimes 2}) \ge 0.450778303501 > U^2 = 0.449617798108$, hence $2J_{5/8}(\rho_{1/20}) - J_{5/8}(\rho_{1/20}^{\otimes 2}) \ge +0.009917$ bits ($16\times 16$ diff $2.0\times 10^{-31}$). Thus entanglement in the reference factors is not required to violate additivity.
2. **Full-rank state and full-rank reference:** For $\rho_{1/20, 10^{-5}} = (1 - 10^{-5})\rho_{1/20} + 10^{-5} I_4/4 \succ 0$ and $\sigma_{49/100, 1/1000} \succ 0$, we obtain $M_{5/8}(\rho_{1/20,10^{-5}})^2 \le (U + (10^{-5})^{5/8})^2 = 0.450624021761 < (1 - 10^{-5})^{5/4} L = 0.45110823368$, hence $2J_{5/8}(\rho_{1/20,10^{-5}}) - J_{5/8}(\rho_{1/20,10^{-5}}^{\otimes 2}) \ge +0.004132$ bits.

*(Note: For $\alpha = 5/8$, the exact numerical gap $2J_{5/8}(\rho_{1/20}) - J_{5/8}(\rho_{1/20}^{\otimes 2})$ is $\approx +0.025581$ bits; the certified lower bounds are slightly smaller solely because branch-and-bound stopped at the midpoint target between the estimated $M_\alpha(\rho_\epsilon)$ and $\sqrt{L}$.)*

---

## 2. Relation to Prior Literature

- **Burri (2026b)**, *Doubly minimized Petz and sandwiched Rényi mutual information: Properties*, IEEE Trans. Inf. Theory 72(6), 4115–4139 (`arXiv:2406.01699v3`, updated 2026-04-05), Theorem 3(d) Eq. (3.31) proves additivity of $\tilde{I}_\alpha^{\downarrow\downarrow}$ for all $\alpha \in [2/3, \infty]$, using duality (Theorem 3(e), Eqs. (3.32)–(3.35)) with dual order $\beta = \frac{\alpha}{2\alpha - 1}$ and Sion's minimax theorem. For $\alpha \in (1/2, 2/3)$, $\beta > 2$ and concavity of $\sigma_A \mapsto \tilde{Q}_\beta(\rho_{AC} \| \sigma_A^{-1} \otimes \mu_C)$ breaks down. Theorem 3(q)–(s) also settle pure states, $AC$-independent states, and CC states for all $\alpha \in [1/2, \infty]$.
- **Li & Yao (2024)**, *Operational Interpretation of the Sandwiched Rényi Divergence of Order 1/2 to 1 as Strong Converse Exponents*, Commun. Math. Phys. 405, 22 (`arXiv:2209.00554`), conjectured additivity for all $\alpha \in [1/2, \infty]$ (as cited in `arXiv:2406.01699v3`, ref. [49]).
- **Rubboli, Regula, Berta, Lami, Tomamichel (2026)**, *Entropic measures of quantum information* (`arXiv:2611.08254v1`, 2026-11-05), Section on Rényi mutual information (Eqs. (227)–(229)), explicitly restates as open whether additivity of $\tilde{I}_\alpha^{\downarrow\downarrow}$ extends from $[2/3, \infty]$ to $[1/2, \infty]$.
- **What is new:** Theorem 1 completely refutes additivity of $\tilde{I}_\alpha^{\downarrow\downarrow}$ at every order $\alpha \in (1/2, 2/3)$ using an explicit two-qubit rank-2 (or full-rank) state family, showing that Burri's threshold $\alpha = 2/3$ is **exact** (sharp) on $(1/2, \infty]$. The threshold $\alpha = 2/3$ emerges transparently in our proof as the point where $2\gamma = \frac{2(1-\alpha)}{\alpha}$ crosses $1$ (so $2^{2\gamma} > 2 \iff \alpha < 2/3$).

---

## 3. Complete Proof of Theorem 1

Fix $\alpha \in (1/2, 2/3)$, and set
$$\gamma := \frac{1-\alpha}{\alpha} \in \left(\frac{1}{2}, 1\right), \qquad c := 2^{-\gamma} = 2^{1 - 1/\alpha} \in \left(\frac{1}{2}, \frac{1}{\sqrt{2}}\right), \qquad \kappa := 1 - 2^{1 - 2\gamma} \in (0, 1).$$
Note the elementary identities:
$$\alpha\gamma = 1 - \alpha, \qquad \alpha(1 + \gamma) = 1, \qquad 2c = 2^{1-\gamma} > 1, \qquad 2\gamma \in (1, 2),$$
$$2^\alpha c^{1-\alpha} = 2^{\alpha - \gamma(1-\alpha)} = 2^{\alpha - (1-\alpha)^2/\alpha} = 2^{(2\alpha-1)/\alpha} = 2^{1-\gamma} = 2c, \qquad 2^{2\alpha}(2c)^{1-\alpha} = 4c, \qquad 2c^\alpha = 2^{1-\alpha\gamma} = 2^\alpha.$$
Also observe that $1 + \gamma > 2\gamma$ (since $\gamma < 1$) and $2 > 2\gamma$ (since $\gamma < 1$), so $O(\epsilon^{1+\gamma} + \epsilon^2) = o(\epsilon^{2\gamma})$ as $\epsilon \to 0^+$.

Let $V : \mathbb{C}^2 \to \mathbb{C}^2 \otimes \mathbb{C}^2$ be the isometry $V|i\rangle = |ii\rangle$ ($i \in \{0, 1\}$), and let $|\pm\rangle := \frac{|0\rangle \pm |1\rangle}{\sqrt{2}}$. Then $\rho_\epsilon = V \tilde{\rho}_\epsilon V^\dagger$, where
$$\tilde{\rho}_\epsilon := (1-\epsilon)|+\rangle\langle+| + \epsilon|-\rangle\langle-| = \frac{1}{2}\begin{pmatrix} 1 & 1-2\epsilon \\ 1-2\epsilon & 1 \end{pmatrix}.$$
Here and below, for any positive semidefinite operator $M$ and $p > 0$, we use the standard convention $0^p = 0$.

### Lemma 1 (Exact single-copy reduction)
For any $\epsilon \in (0, 1/2)$ and any $\sigma_A, \tau_B \in S(\mathbb{C}^2)$, let $u_A, u_B \in [0, 1/2]$ be the smaller eigenvalues of $\sigma_A, \tau_B$, and put
$$a_0 := \frac{(1-u_A)^\gamma + u_A^\gamma}{2}, \quad d_A := \frac{(1-u_A)^\gamma - u_A^\gamma}{2} \ge 0, \quad p_A := a_0^2 - d_A^2 = \big(u_A(1-u_A)\big)^\gamma,$$
with $b_0, d_B, p_B$ defined identically from $u_B$. Then $\sigma_A^\gamma = a_0 I + a_x X + a_y Y + a_z Z$ and $\tau_B^\gamma = b_0 I + b_x X + b_y Y + b_z Z$ with $a_x^2 + a_y^2 + a_z^2 = d_A^2$ and $b_x^2 + b_y^2 + b_z^2 = d_B^2$. Writing $a_z = d_A t_A$ and $b_z = d_B t_B$ with $t_A, t_B \in [-1, 1]$ (setting $t_A = 0$ if $d_A = 0$, similarly for $t_B$), we have
$$\tilde{Q}_\alpha(\rho_\epsilon \| \sigma_A \otimes \tau_B) = h(T, D) := \left(\frac{T + \sqrt{T^2 - 4D}}{2}\right)^\alpha + \left(\frac{T - \sqrt{T^2 - 4D}}{2}\right)^\alpha,$$
where
$$T = a_0 b_0 + a_z b_z + (1-2\epsilon)(a_x b_x - a_y b_y), \qquad D = \epsilon(1-\epsilon)\Big[p_A p_B + p_A d_B^2(1-t_B^2) + p_B d_A^2(1-t_A^2)\Big],$$
satisfying $T \ge 0$ and $0 \le D \le T^2/4$. Moreover, $h(T, D)$ is nondecreasing in both $T$ and $D$ on $\{(T, D) : T \ge 0,\, 0 \le D \le T^2/4\}$.

**Proof.** Note $\frac{1-\alpha}{2\alpha} = \frac{\gamma}{2}$. Since $Y Y^\dagger$ and $Y^\dagger Y$ share the same nonzero eigenvalues for any operator $Y$, taking $Y = (\sigma_A^{\gamma/2} \otimes \tau_B^{\gamma/2}) V \tilde{\rho}_\epsilon^{1/2}$ gives
$$\tilde{Q}_\alpha(\rho_\epsilon \| \sigma_A \otimes \tau_B) = \operatorname{Tr}\!\left[\big(\tilde{\rho}_\epsilon^{1/2} H \tilde{\rho}_\epsilon^{1/2}\big)^\alpha\right], \qquad H := V^\dagger(\sigma_A^\gamma \otimes \tau_B^\gamma) V = \sigma_A^\gamma \odot \tau_B^\gamma,$$
where $\odot$ is the entrywise (Hadamard) product in the computational basis $\{|0\rangle, |1\rangle\}$. Writing $\sigma_A^\gamma$ and $\tau_B^\gamma$ in $\{|0\rangle, |1\rangle\}$ yields
$$H = \begin{pmatrix} (a_0+a_z)(b_0+b_z) & (a_x - i a_y)(b_x - i b_y) \\ (a_x + i a_y)(b_x + i b_y) & (a_0-a_z)(b_0-b_z) \end{pmatrix} \succeq 0.$$
The $2\times 2$ positive semidefinite matrix $K := \tilde{\rho}_\epsilon^{1/2} H \tilde{\rho}_\epsilon^{1/2}$ therefore has trace
$$T = \operatorname{Tr}(\tilde{\rho}_\epsilon H) = \frac{1}{2}(H_{00} + H_{11}) + (1-2\epsilon)\operatorname{Re}(H_{01}) = a_0 b_0 + a_z b_z + (1-2\epsilon)(a_x b_x - a_y b_y)$$
and determinant
$$D = \det(\tilde{\rho}_\epsilon)\det(H) = \epsilon(1-\epsilon)\Big[(a_0^2 - a_z^2)(b_0^2 - b_z^2) - (a_x^2 + a_y^2)(b_x^2 + b_y^2)\Big].$$
Substituting $a_0^2 - a_z^2 = p_A + d_A^2(1-t_A^2)$, $b_0^2 - b_z^2 = p_B + d_B^2(1-t_B^2)$, $a_x^2 + a_y^2 = d_A^2(1-t_A^2)$, and $b_x^2 + b_y^2 = d_B^2(1-t_B^2)$ cancels the $d_A^2 d_B^2(1-t_A^2)(1-t_B^2)$ term and yields the claimed expression for $D$. Since $K \succeq 0$, its eigenvalues $\lambda_\pm = \frac{1}{2}(T \pm \sqrt{T^2 - 4D})$ are real and nonnegative, so $T \ge 0$ and $0 \le D \le T^2/4$.

For monotonicity of $h$ on the interior $\{T > 0,\, 0 < D < T^2/4\}$, write $\Delta := \sqrt{T^2 - 4D} > 0$. Then $\partial_T \lambda_+ = \frac{\lambda_+}{\Delta}$, $\partial_T \lambda_- = -\frac{\lambda_-}{\Delta}$, and $\partial_D \lambda_\pm = \mp \frac{1}{\Delta}$, so
$$\frac{\partial h}{\partial T} = \frac{\alpha}{\Delta}(\lambda_+^\alpha - \lambda_-^\alpha) > 0, \qquad \frac{\partial h}{\partial D} = \frac{\alpha}{\Delta}(\lambda_-^{\alpha - 1} - \lambda_+^{\alpha - 1}) > 0$$
because $\lambda_+ > \lambda_- > 0$ and $\alpha \in (0, 1)$. By continuity, $h$ is nondecreasing in both $T$ and $D$ on the closed region $\{T \ge 0,\, 0 \le D \le T^2/4\}$. $\square$

### Lemma 2 (Exact 3D upper reduction)
With notation as in Lemma 1, define $r := \max(1 - t_A^2, 1 - t_B^2) \in [0, 1]$ and $\phi_\epsilon(r) := 1 - \sqrt{1 - 4\epsilon(1-\epsilon)r} \ge 0$. Set
$$\hat{T}_\epsilon(u_A, u_B, r) := \frac{1}{2}\Big((1-u_A)^\gamma(1-u_B)^\gamma + u_A^\gamma u_B^\gamma\Big) - d_A d_B\, \phi_\epsilon(r),$$
$$\hat{D}_\epsilon(u_A, u_B, r) := \epsilon(1-\epsilon)\Big[p_A p_B + (p_A d_B^2 + p_B d_A^2) r\Big].$$
Then $\hat{T}_\epsilon \ge T \ge 0$, $\hat{D}_\epsilon \ge D \ge 0$, and
$$\tilde{Q}_\alpha(\rho_\epsilon \| \sigma_A \otimes \tau_B) \le \hat{f}_\epsilon(u_A, u_B, r) := h\!\Big(\hat{T}_\epsilon(u_A, u_B, r),\, \min\!\big(\hat{D}_\epsilon(u_A, u_B, r),\, \hat{T}_\epsilon(u_A, u_B, r)^2/4\big)\Big).$$
Furthermore, equality at $r = 1$ (i.e., $t_A = t_B = 0$, $a_y = b_y = 0$, $a_x, b_x \ge 0$) is achieved by $\sigma_A = (1-u_A)|+\rangle\langle+| + u_A|-\rangle\langle-|$ and $\tau_B = (1-u_B)|+\rangle\langle+| + u_B|-\rangle\langle-|$, which yields, for $u_A = u_B = s \in [0, 1/2]$,
$$Q_1^X(\epsilon, \alpha, s) := \left[\frac{1-\epsilon}{2}\big((1-s)^{2\gamma} + s^{2\gamma}\big)\right]^\alpha + \Big[\epsilon(1-s)^\gamma s^\gamma\Big]^\alpha.$$

**Proof.** By Cauchy–Schwarz, $a_x b_x - a_y b_y \le \sqrt{a_x^2+a_y^2}\sqrt{b_x^2+b_y^2} = d_A d_B \sqrt{1-t_A^2}\sqrt{1-t_B^2}$. Replacing $t_A, t_B$ by $|t_A|, |t_B|$ can only increase $a_z b_z$ while leaving $D$ unchanged. Writing $|t_A| = \sin\psi_A$, $|t_B| = \sin\psi_B$ with $\psi_A, \psi_B \in [0, \pi/2]$ and assuming without loss of generality that $\psi_A \le \psi_B$, we have $r = \cos^2\psi_A$ and $x := \psi_B - \psi_A \in [0, \pi/2 - \psi_A]$. Then
$$\begin{aligned}
1 - \Big(|t_A t_B| + (1-2\epsilon)\sqrt{1-t_A^2}\sqrt{1-t_B^2}\Big)
&= 1 - \cos x + 2\epsilon \cos\psi_A \cos(\psi_A + x) \\
&= 1 - (1 - 2\epsilon r)\cos x - 2\epsilon\sqrt{r(1-r)}\sin x \\
&\ge 1 - \sqrt{(1-2\epsilon r)^2 + 4\epsilon^2 r(1-r)} = 1 - \sqrt{1 - 4\epsilon(1-\epsilon)r} = \phi_\epsilon(r),
\end{aligned}$$
where the inequality is Cauchy–Schwarz. Since $a_0 b_0 + d_A d_B = \frac{1}{2}((1-u_A)^\gamma(1-u_B)^\gamma + u_A^\gamma u_B^\gamma)$, we obtain $T \le \hat{T}_\epsilon(u_A, u_B, r)$. Since $1 - t_A^2 \le r$ and $1 - t_B^2 \le r$, we also have $D \le \hat{D}_\epsilon(u_A, u_B, r)$. Because $D \le T^2/4 \le \hat{T}_\epsilon^2/4$, we get $D \le \min(\hat{D}_\epsilon, \hat{T}_\epsilon^2/4) \le \hat{T}_\epsilon^2/4$, so monotonicity of $h$ from Lemma 1 implies $\tilde{Q}_\alpha(\rho_\epsilon \| \sigma_A \otimes \tau_B) \le \hat{f}_\epsilon(u_A, u_B, r)$.

For $\sigma_A = \tau_B = (1-s)|+\rangle\langle+| + s|-\rangle\langle-|$, we have $a_z = b_z = a_y = b_y = 0$, $a_x = b_x = d_A = d_B$, so $H = (a_0^2 + d_A^2)|+\rangle\langle+| + (a_0^2 - d_A^2)|-\rangle\langle-| = \frac{(1-s)^{2\gamma}+s^{2\gamma}}{2}|+\rangle\langle+| + (1-s)^\gamma s^\gamma|-\rangle\langle-|$, which commutes with $\tilde{\rho}_\epsilon$ and yields $Q_1^X(\epsilon, \alpha, s)$. $\square$

*(Remark on $Q_1^X(\epsilon, \alpha, c\epsilon)$: Evaluating $Q_1^X$ at $s = c\epsilon$ for small $\epsilon > 0$ gives
$$\begin{aligned}
Q_1^X(\epsilon, \alpha, c\epsilon)
&= 2^{-\alpha}\Big[1 - (1 + 2c\gamma)\epsilon + c^{2\gamma}\epsilon^{2\gamma} + O(\epsilon^2)\Big]^\alpha + c^{1-\alpha}\epsilon(1 - c\epsilon)^{\alpha\gamma} \\
&= 2^{-\alpha}\Big[1 + \big(2c - \alpha - 2\alpha c\gamma\big)\epsilon + \alpha c^{2\gamma}\epsilon^{2\gamma} + O(\epsilon^2)\Big] \\
&= 2^{-\alpha}\Big[1 + \alpha(2c - 1)\epsilon + \alpha c^{2\gamma}\epsilon^{2\gamma} + O(\epsilon^2)\Big],
\end{aligned}$$
using $2^\alpha c^{1-\alpha} = 2c$ and $\alpha\gamma = 1 - \alpha$. Since $2c - 1 > 0$, we have $Q_1^X(\epsilon, \alpha, c\epsilon) > 2^{-\alpha}$ for all sufficiently small $\epsilon > 0$.)*

### Lemma 3 (Two-copy lower bound)
For any $\epsilon \in (0, 1/2)$ and any $\eta > 0$, $\delta \ge 0$ with $\eta + \delta < 1$, let $p_2 := (1-\epsilon)^2 + \epsilon^2 = 1 - 2\epsilon + 2\epsilon^2$ and $q_2 := 2\epsilon(1-\epsilon)$. Then
$$\tilde{Q}_\alpha(\rho_\epsilon^{\otimes 2} \| \sigma_{\eta,\delta} \otimes \sigma_{\eta,\delta}) \ge \left[\frac{p_2}{4}\Big((1-\eta-\delta)^{2\gamma} + \eta^{2\gamma}\Big)\right]^\alpha + \left[\frac{q_2}{2}(1-\eta-\delta)^\gamma \eta^\gamma\right]^\alpha,$$
with equality when $\delta = 0$. Moreover, with $\delta > 0$, setting $p_0 = 1-\eta-\delta$, $p_1 = \eta$, $p_2' = \delta/2$, $h_{u+} = (p_0^{2\gamma}+p_1^{2\gamma})/2$, $h_{u-} = p_0^\gamma p_1^\gamma$, $h_v = (p_2')^{2\gamma}$, the exact value is
$$\tilde{Q}_\alpha(\rho_\epsilon^{\otimes 2} \| \sigma_{\eta,\delta}^{\otimes 2}) = \lambda_{+,1}^\alpha + \lambda_{+,2}^\alpha + \left(\frac{q_2}{2} h_{u-}\right)^\alpha + \left(\frac{q_2}{2} h_v\right)^\alpha,$$
where $\lambda_{+,1}, \lambda_{+,2}$ are the eigenvalues of $\frac{1}{2}\begin{pmatrix} h_{u+} p_2 & (1-2\epsilon)\sqrt{h_{u+} h_v} \\ (1-2\epsilon)\sqrt{h_{u+} h_v} & h_v p_2 \end{pmatrix}$.

**Proof.** Regrouping subsystems as $(AA')(BB')$, the isometry $V^{\otimes 2} : \mathbb{C}^2 \otimes \mathbb{C}^2 \to (\mathbb{C}^2_A \otimes \mathbb{C}^2_{A'}) \otimes (\mathbb{C}^2_B \otimes \mathbb{C}^2_{B'})$ defined by $V^{\otimes 2}|ij\rangle = |ij\rangle_{AA'} |ij\rangle_{BB'}$ satisfies $\rho_\epsilon^{\otimes 2} = V^{\otimes 2} \tilde{\rho}_\epsilon^{\otimes 2} (V^{\otimes 2})^\dagger$. As in Lemma 1,
$$\tilde{Q}_\alpha(\rho_\epsilon^{\otimes 2} \| \sigma_{\eta,\delta}^{\otimes 2}) = \operatorname{Tr}\!\left[\big(H_2^{1/2} \tilde{\rho}_\epsilon^{\otimes 2} H_2^{1/2}\big)^\alpha\right], \qquad H_2 := \sigma_{\eta,\delta}^\gamma \odot \sigma_{\eta,\delta}^\gamma.$$
In the computational basis $\{|00\rangle, |01\rangle, |10\rangle, |11\rangle\}$, setting $s_0 := (p_0^\gamma + p_1^\gamma)/2$ and $d_0 := (p_0^\gamma - p_1^\gamma)/2$, we have
$$\sigma_{\eta,\delta}^\gamma = \begin{pmatrix} s_0 & 0 & 0 & d_0 \\ 0 & (p_2')^\gamma & 0 & 0 \\ 0 & 0 & (p_2')^\gamma & 0 \\ d_0 & 0 & 0 & s_0 \end{pmatrix} \implies H_2 = \begin{pmatrix} s_0^2 & 0 & 0 & d_0^2 \\ 0 & h_v & 0 & 0 \\ 0 & 0 & h_v & 0 \\ d_0^2 & 0 & 0 & s_0^2 \end{pmatrix}.$$
Passing to the orthonormal basis $\{|u_+\rangle, |v_+\rangle, |u_-\rangle, |v_-\rangle\}$ where $|u_\pm\rangle := \frac{|00\rangle \pm |11\rangle}{\sqrt{2}}$ and $|v_\pm\rangle := \frac{|01\rangle \pm |10\rangle}{\sqrt{2}}$, $H_2$ is diagonal:
$$H_2 = \operatorname{diag}(h_{u+}, h_v, h_{u-}, h_v),$$
since $s_0^2 + d_0^2 = (p_0^{2\gamma} + p_1^{2\gamma})/2 = h_{u+}$ and $s_0^2 - d_0^2 = p_0^\gamma p_1^\gamma = h_{u-}$. In the same basis, using $\tilde{\rho}_\epsilon^{\otimes 2} = \frac{1}{4}\begin{pmatrix} 1 & r_0 & r_0 & r_0^2 \\ r_0 & 1 & r_0^2 & r_0 \\ r_0 & r_0^2 & 1 & r_0 \\ r_0^2 & r_0 & r_0 & 1 \end{pmatrix}$ with $r_0 = 1 - 2\epsilon$, we find $\frac{1+r_0^2}{2} = p_2$ and $\frac{1-r_0^2}{2} = q_2$, so $\tilde{\rho}_\epsilon^{\otimes 2}$ is block-diagonal:
$$\tilde{\rho}_\epsilon^{\otimes 2} = \frac{1}{2}\begin{pmatrix} p_2 & r_0 \\ r_0 & p_2 \end{pmatrix}_{u_+, v_+} \oplus \frac{1}{2}\begin{pmatrix} q_2 & 0 \\ 0 & q_2 \end{pmatrix}_{u_-, v_-}.$$
This gives the exact formula immediately. (Note that $\det\begin{pmatrix} p_2 & r_0 \\ r_0 & p_2 \end{pmatrix} = p_2^2 - r_0^2 = q_2^2$.) When $\delta = 0$, $h_v = 0$ and the formula reduces to $(\frac{p_2}{2} h_{u+})^\alpha + (\frac{q_2}{2} h_{u-})^\alpha$. When $\delta > 0$, compressing the positive semidefinite matrix $H_2^{1/2}\tilde{\rho}_\epsilon^{\otimes 2} H_2^{1/2}$ to $\mathrm{span}\{|u_+\rangle, |u_-\rangle\}$ yields $\operatorname{diag}(\frac{p_2}{2} h_{u+}, \frac{q_2}{2} h_{u-})$, so Cauchy interlacing implies $\tilde{Q}_\alpha(\rho_\epsilon^{\otimes 2} \| \sigma_{\eta,\delta}^{\otimes 2}) \ge (\frac{p_2}{2} h_{u+})^\alpha + (\frac{q_2}{2} h_{u-})^\alpha$. $\square$

Choosing $\eta = 2c\epsilon$ and $\delta = \epsilon^2$ (so $\eta, \delta > 0$ and $\eta + \delta < 1$ for all $\epsilon \in (0, 1/4)$), since $2\gamma \in (1, 2)$ we have $(1 - 2c\epsilon - \epsilon^2)^{2\gamma} = 1 - 4c\gamma\epsilon + O(\epsilon^2)$, $(\epsilon^{2\gamma})^2 = \epsilon^{4\gamma} = o(\epsilon^2)$, and $\epsilon \cdot \epsilon^{2\gamma} = o(\epsilon^2)$. Therefore Lemma 3 gives
$$\begin{aligned}
\tilde{Q}_\alpha(\rho_\epsilon^{\otimes 2} \| \sigma_{2c\epsilon, \epsilon^2}^{\otimes 2})
&\ge 2^{-2\alpha}\Big[1 - (2 + 4c\gamma)\epsilon + (2c)^{2\gamma}\epsilon^{2\gamma} + O(\epsilon^2)\Big]^\alpha + (2c)^{1-\alpha}\epsilon(1 - O(\epsilon))^\alpha \\
&= 2^{-2\alpha}\Big[1 + \big(4c - 2\alpha - 4\alpha c\gamma\big)\epsilon + \alpha(2c)^{2\gamma}\epsilon^{2\gamma} + O(\epsilon^2)\Big] \\
&= 2^{-2\alpha}\Big[1 + 2\alpha(2c - 1)\epsilon + \alpha(2c)^{2\gamma}\epsilon^{2\gamma} + O(\epsilon^2)\Big],
\end{aligned}$$
using $2^{2\alpha}(2c)^{1-\alpha} = 4c$ and $\alpha\gamma = 1 - \alpha$. (The exact same lower bound holds for $\sigma_{2c\epsilon, 0}$.)

### Lemma 4 (Asymptotic upper bound on $M_\alpha(\rho_\epsilon)$)
For every fixed $\delta \in (0, c/2)$, there exists $\epsilon_1(\alpha, \delta) > 0$ and a constant $C(\alpha, \delta) > 0$ such that for all $\epsilon \in (0, \epsilon_1(\alpha, \delta))$,
$$M_\alpha(\rho_\epsilon) \le 2^{-\alpha}\Big[1 + \alpha(2c - 1)\epsilon + \alpha(c + \delta)^{2\gamma}\epsilon^{2\gamma} + C(\alpha, \delta)\big(\epsilon^{1+\gamma} + \epsilon^2\big)\Big].$$

**Proof.** By Lemma 2, it suffices to bound $\hat{f}_\epsilon(u_A, u_B, r)$ over all $(u_A, u_B, r) \in [0, 1/2]^2 \times [0, 1]$. Put $s := (u_A + u_B)/2 \in [0, 1/2]$, and write $\lambda_\pm$ for the two roots associated with $(\hat{T}_\epsilon, \min(\hat{D}_\epsilon, \hat{T}_\epsilon^2/4))$.

*Universal bounds.* By concavity of $\log$, $(1-u_A)^\gamma(1-u_B)^\gamma \le (1-s)^{2\gamma}$ and $u_A^\gamma u_B^\gamma \le s^{2\gamma}$. Since $\phi_\epsilon(r) \ge 0$ and $s \mapsto (1-s)^{2\gamma} + s^{2\gamma}$ is convex on $[0, 1/2]$ (as $2\gamma > 1$) taking values $1$ at $s = 0$ and $2^{1-2\gamma} = 1 - \kappa$ at $s = 1/2$,
$$\hat{T}_\epsilon \le \frac{1}{2}\big((1-s)^{2\gamma} + s^{2\gamma}\big) \le \frac{1}{2}(1 - 2\kappa s).$$
Similarly, using $p_A \le u_A^\gamma$, $p_B \le u_B^\gamma$, $d_A^2, d_B^2 \le 1/4$, $r \le 1$, log-concavity of $t^\gamma$, concavity of $t^\gamma$, and $s^\gamma \le 2^{-\gamma} < 1$,
$$\hat{D}_\epsilon \le \epsilon\left(u_A^\gamma u_B^\gamma + \frac{1}{4}(u_A^\gamma + u_B^\gamma)\right) \le \epsilon\left(s^{2\gamma} + \frac{1}{2} s^\gamma\right) \le \frac{3}{2}\epsilon s^\gamma.$$

*Region 1: $\hat{T}_\epsilon \le 1/4$.* By concavity of $t \mapsto t^\alpha$, $\hat{f}_\epsilon = \lambda_+^\alpha + \lambda_-^\alpha \le 2^{1-\alpha}\hat{T}_\epsilon^\alpha \le 2^{1-3\alpha} < 2^{-\alpha} < Q_1^X(\epsilon, \alpha, c\epsilon)$ for all small $\epsilon$, since $\alpha > 1/2$.

*Region 2: $\hat{T}_\epsilon > 1/4$ and $s > K\epsilon$, where $K := 24(\alpha\kappa)^{-1/\alpha}$.* Here $\lambda_+ \ge \hat{T}_\epsilon/2 > 1/8$, so $\lambda_- \le \hat{D}_\epsilon / \lambda_+ \le 8\hat{D}_\epsilon \le 12\epsilon s^\gamma$. Using $\lambda_+^\alpha \le \hat{T}_\epsilon^\alpha \le 2^{-\alpha}(1 - 2\alpha\kappa s)$ (concavity of $t^\alpha$) and $\alpha\gamma = 1 - \alpha$,
$$\hat{f}_\epsilon \le 2^{-\alpha}\Big(1 - 2\alpha\kappa s + (24\epsilon)^\alpha s^{1-\alpha}\Big) = 2^{-\alpha}\left(1 - 2\alpha\kappa s + \left(\frac{24\epsilon}{s}\right)^\alpha s\right) \le 2^{-\alpha}(1 - \alpha\kappa s) < 2^{-\alpha} < Q_1^X(\epsilon, \alpha, c\epsilon)$$
for all small $\epsilon$.

*Region 3: $\hat{T}_\epsilon > 1/4$ and $s \le K\epsilon$.* Write $u_A = \tilde{u}_A \epsilon$ and $u_B = \tilde{u}_B \epsilon$, so $(\tilde{u}_A, \tilde{u}_B, r)$ ranges over the fixed compact set $\Omega := [0, 2K]^2 \times [0, 1]$. Uniformly on $\Omega$ as $\epsilon \to 0^+$:
- $(1 - u_A)^\gamma = 1 - \gamma u_A + O(\epsilon^2)$, $(1 - u_B)^\gamma = 1 - \gamma u_B + O(\epsilon^2)$, $u_A^\gamma, u_B^\gamma = O(\epsilon^\gamma)$, and $d_A d_B = \frac{1}{4} - O(\epsilon^\gamma)$.
- Rationalizing $\phi_\epsilon(r)$ gives $\phi_\epsilon(r) = \frac{4\epsilon(1-\epsilon)r}{1 + \sqrt{1 - 4\epsilon(1-\epsilon)r}} = 2\epsilon r + O(\epsilon^2)$. (In fact, $\phi_\epsilon(r) \ge 2\epsilon(1-\epsilon)r$ identically.)
- Hence
  $$\hat{T}_\epsilon \le \frac{1}{2}\Big[1 - \gamma(\tilde{u}_A + \tilde{u}_B)\epsilon - r\epsilon + \tilde{u}_A^\gamma \tilde{u}_B^\gamma \epsilon^{2\gamma} + O(\epsilon^{1+\gamma} + \epsilon^2)\Big].$$
- Since $\hat{T}_\epsilon = \frac{1}{2}(1 - O(\epsilon))$ and $\hat{D}_\epsilon = O(\epsilon^{1+\gamma})$, we have $\lambda_+ = \frac{1}{2}(1 - O(\epsilon))$ uniformly on $\Omega$ (for all sufficiently small $\epsilon$), and therefore
  $$\lambda_- \le \frac{\hat{D}_\epsilon}{\lambda_+} = 2\hat{D}_\epsilon(1 + O(\epsilon)) \le \frac{\epsilon^{1+\gamma}}{2}\Big((\tilde{u}_A^\gamma + \tilde{u}_B^\gamma) r + 4\tilde{u}_A^\gamma \tilde{u}_B^\gamma \epsilon^\gamma\Big)\big(1 + O(\epsilon)\big).$$

Define the continuous function $G : \Omega \to \mathbb{R}$ by
$$G(\tilde{u}_A, \tilde{u}_B, r) := -\alpha\gamma(\tilde{u}_A + \tilde{u}_B) - \alpha r + r^\alpha(\tilde{u}_A^\gamma + \tilde{u}_B^\gamma)^\alpha.$$
We claim that $G(\tilde{u}_A, \tilde{u}_B, r) \le \alpha(2c - 1)$ on $\Omega$, with equality **uniquely** at $(\tilde{u}_A, \tilde{u}_B, r) = (c, c, 1)$. Indeed, putting $\tilde{s} = (\tilde{u}_A + \tilde{u}_B)/2$, strict concavity of $t \mapsto t^\gamma$ gives $\tilde{u}_A^\gamma + \tilde{u}_B^\gamma \le 2\tilde{s}^\gamma$ with equality iff $\tilde{u}_A = \tilde{u}_B = \tilde{s}$, so
$$G(\tilde{u}_A, \tilde{u}_B, r) \le -2(1-\alpha)\tilde{s} + (2r)^\alpha \tilde{s}^{1-\alpha} - \alpha r.$$
If $r = 0$, the right-hand side is $-2(1-\alpha)\tilde{s} \le 0 < \alpha(2c-1)$. If $r > 0$, set $y := \tilde{s}/(rc) \ge 0$; since $2 c^\alpha = 2^{1-\alpha\gamma} = 2^\alpha$, this equals
$$2cr\big(y^{1-\alpha} - (1-\alpha)y\big) - \alpha r \le 2c\alpha r - \alpha r = \alpha(2c-1) r \le \alpha(2c-1),$$
because $y \mapsto y^{1-\alpha} - (1-\alpha)y$ is strictly concave on $[0, \infty)$ with unique maximum $\alpha$ at $y = 1$, and $2c - 1 > 0$. Equality holds iff $\tilde{u}_A = \tilde{u}_B = \tilde{s} = rc$ and $r = 1$, i.e., $(c, c, 1)$.

Split $\Omega$ using $B_\delta := \{(\tilde{u}_A, \tilde{u}_B, r) \in \Omega : |\tilde{u}_A - c| < \delta,\; |\tilde{u}_B - c| < \delta,\; r > 1 - \delta\}$:
- *Subregion 3a ($\Omega \setminus B_\delta$):* By compactness and continuity, $\sup_{\Omega \setminus B_\delta} G = \alpha(2c-1) - \eta_\delta$ for some $\eta_\delta > 0$. Using subadditivity $(A + B)^\alpha \le A^\alpha + B^\alpha$ (for $A, B \ge 0$, $\alpha \in (0, 1)$) on $\lambda_-^\alpha$ gives $\lambda_-^\alpha \le 2^{-\alpha}\epsilon\, r^\alpha(\tilde{u}_A^\gamma + \tilde{u}_B^\gamma)^\alpha + O(\epsilon^{2-\alpha} + \epsilon^2)$ uniformly on $\Omega \setminus B_\delta$ (since $\alpha(1+\gamma) = 1$ and $\alpha(1+2\gamma) = 2 - \alpha$). Combining with $\lambda_+^\alpha \le \hat{T}_\epsilon^\alpha \le 2^{-\alpha}(1 + \alpha(2\hat{T}_\epsilon - 1))$ yields
  $$\hat{f}_\epsilon \le 2^{-\alpha}\Big[1 + \big(\alpha(2c-1) - \eta_\delta\big)\epsilon + O(\epsilon^{2\gamma} + \epsilon^{2-\alpha} + \epsilon^{1+\gamma} + \epsilon^2)\Big] < Q_1^X(\epsilon, \alpha, c\epsilon)$$
  for all sufficiently small $\epsilon$, because $2\gamma > 1$, $2 - \alpha > 1$, and $1 + \gamma > 1$.
- *Subregion 3b ($B_\delta$):* Here $\tilde{u}_A, \tilde{u}_B \in (c/2, c+\delta)$ and $r \in (1-\delta, 1]$ (note $1 - \delta > 1/2$ since $\delta < c/2 < 1/2$). Hence $A := (\tilde{u}_A^\gamma + \tilde{u}_B^\gamma) r \ge (c/2)^\gamma > 0$ is bounded uniformly away from $0$, while $B := 4\tilde{u}_A^\gamma \tilde{u}_B^\gamma \epsilon^\gamma = O(\epsilon^\gamma)$. By concavity of $t^\alpha$, $(A + B)^\alpha \le A^\alpha + \alpha A^{\alpha - 1} B = A^\alpha + O(\epsilon^\gamma)$, so
  $$\lambda_-^\alpha \le 2^{-\alpha}\epsilon\, r^\alpha(\tilde{u}_A^\gamma + \tilde{u}_B^\gamma)^\alpha + O(\epsilon^{1+\gamma} + \epsilon^2).$$
  Adding $\lambda_+^\alpha \le 2^{-\alpha}(1 + \alpha(2\hat{T}_\epsilon - 1))$, applying $G(\tilde{u}_A, \tilde{u}_B, r) \le \alpha(2c-1)$, and using $\tilde{u}_A^\gamma \tilde{u}_B^\gamma \le (c+\delta)^{2\gamma}$ yields
  $$\hat{f}_\epsilon \le 2^{-\alpha}\Big[1 + \alpha(2c-1)\epsilon + \alpha(c+\delta)^{2\gamma}\epsilon^{2\gamma} + O(\epsilon^{1+\gamma} + \epsilon^2)\Big].$$

Since $Q_1^X(\epsilon, \alpha, c\epsilon)$ is already smaller than this bound (for small $\epsilon$, as $c < c + \delta$), combining Regions 1, 2, 3a, and 3b completes the proof of Lemma 4. $\square$

### Proof of Theorem 1
Since $2\gamma = \frac{2(1-\alpha)}{\alpha} > 1$, we have $2^{2\gamma} > 2$, so we may pick $\delta \in (0, c/2)$ small enough that $(2c)^{2\gamma} - 2(c+\delta)^{2\gamma} > 0$. Squaring Lemma 4 (using $2 > 2\gamma$ and $1 + \gamma > 2\gamma$) yields
$$M_\alpha(\rho_\epsilon)^2 \le 2^{-2\alpha}\Big[1 + 2\alpha(2c-1)\epsilon + 2\alpha(c+\delta)^{2\gamma}\epsilon^{2\gamma} + O(\epsilon^{1+\gamma} + \epsilon^2)\Big].$$
Subtracting this from the lower bound in Lemma 3 at $\eta = 2c\epsilon, \delta' = \epsilon^2$ gives
$$\tilde{Q}_\alpha(\rho_\epsilon^{\otimes 2} \| \sigma_{2c\epsilon,\epsilon^2}^{\otimes 2}) - M_\alpha(\rho_\epsilon)^2 \ge 2^{-2\alpha}\alpha\Big[(2c)^{2\gamma} - 2(c+\delta)^{2\gamma}\Big]\epsilon^{2\gamma} - O(\epsilon^{1+\gamma} + \epsilon^2) > 0$$
for all sufficiently small $\epsilon > 0$. Hence $M_\alpha(\rho_\epsilon \otimes \rho_\epsilon) > M_\alpha(\rho_\epsilon)^2$, i.e., $J_\alpha(\rho_\epsilon \otimes \rho_\epsilon) < 2 J_\alpha(\rho_\epsilon)$. Dividing $\frac{1}{(1-\alpha)\ln b}\ln\frac{M_\alpha(\rho_\epsilon^{\otimes 2})}{M_\alpha(\rho_\epsilon)^2}$ by $\epsilon^{2\gamma}$, taking $\liminf_{\epsilon \to 0^+}$, and then letting $\delta \to 0^+$ gives
$$\liminf_{\epsilon \to 0^+} \frac{2 J_\alpha(\rho_\epsilon) - J_\alpha(\rho_\epsilon \otimes \rho_\epsilon)}{\epsilon^{2\gamma}} \ge \frac{\alpha}{(1-\alpha)\ln b}\, c^{2\gamma}(2^{2\gamma} - 2) = \frac{\alpha}{(1-\alpha)\ln b}\, 2^{-2\gamma^2}(2^{2\gamma} - 2) > 0.$$

**Proof of the full-rank state corollary.** Let $\rho_{\epsilon, \zeta} := (1 - \zeta)\rho_\epsilon + \frac{\zeta}{4} I_4 \succ 0$ for $\zeta \in (0, 1)$. First, for any finite-dimensional positive semidefinite matrices $X, Y$ and $\alpha \in (0, 1)$, we recall the subadditivity $\operatorname{Tr}[(X+Y)^\alpha] \le \operatorname{Tr}[X^\alpha] + \operatorname{Tr}[Y^\alpha]$: from the integral representation $t^\alpha = \frac{\sin(\pi\alpha)}{\pi} \int_0^\infty \frac{t}{t+s} s^{\alpha-1}\,ds$ and operator antitonicity of inversion, for every $s > 0$,
$$\begin{aligned}
\operatorname{Tr}\!\big[(X+Y)(X+Y+s)^{-1}\big]
&= \operatorname{Tr}\!\big[X^{1/2}(X+Y+s)^{-1}X^{1/2}\big] + \operatorname{Tr}\!\big[Y^{1/2}(X+Y+s)^{-1}Y^{1/2}\big] \\
&\le \operatorname{Tr}\!\big[X^{1/2}(X+s)^{-1}X^{1/2}\big] + \operatorname{Tr}\!\big[Y^{1/2}(Y+s)^{-1}Y^{1/2}\big]
= \operatorname{Tr}\!\big[X(X+s)^{-1}\big] + \operatorname{Tr}\!\big[Y(Y+s)^{-1}\big],
\end{aligned}$$
and integrating against $\frac{\sin(\pi\alpha)}{\pi} s^{\alpha-1}\,ds$ gives the claim. Applying this to $X = (1-\zeta)\sigma^{\gamma/2}\rho_\epsilon\sigma^{\gamma/2}$ and $Y = \frac{\zeta}{4}\sigma^\gamma$ for any $\sigma \in S(\mathbb{C}^4)$ yields
$$\tilde{Q}_\alpha(\rho_{\epsilon,\zeta} \| \sigma) \le (1-\zeta)^\alpha \tilde{Q}_\alpha(\rho_\epsilon \| \sigma) + \zeta^\alpha \cdot 4^{-\alpha}\operatorname{Tr}[\sigma^{1-\alpha}] \le M_\alpha(\rho_\epsilon) + \zeta^\alpha,$$
where $\operatorname{Tr}[\sigma^{1-\alpha}] \le 4^\alpha(\operatorname{Tr}\sigma)^{1-\alpha} = 4^\alpha$ by Hölder's inequality (concavity of $t^{1-\alpha}$). Thus $M_\alpha(\rho_{\epsilon,\zeta}) \le M_\alpha(\rho_\epsilon) + \zeta^\alpha$.

On two copies, $\rho_{\epsilon,\zeta}^{\otimes 2} \succeq (1-\zeta)^2 \rho_\epsilon^{\otimes 2}$, so for any $\sigma_{AA'}, \tau_{BB'}$ with $M := \sigma_{AA'}^{\gamma/2} \otimes \tau_{BB'}^{\gamma/2}$, we have $M \rho_{\epsilon,\zeta}^{\otimes 2} M \succeq (1-\zeta)^2 M \rho_\epsilon^{\otimes 2} M$. By Weyl's eigenvalue monotonicity, every eigenvalue of the left-hand side is at least $(1-\zeta)^2$ times the corresponding eigenvalue of the right-hand side, hence
$$\tilde{Q}_\alpha(\rho_{\epsilon,\zeta}^{\otimes 2} \| \sigma_{AA'} \otimes \tau_{BB'}) \ge (1-\zeta)^{2\alpha} \tilde{Q}_\alpha(\rho_\epsilon^{\otimes 2} \| \sigma_{AA'} \otimes \tau_{BB'}).$$
Taking $\zeta = \epsilon^5$ gives $\zeta^\alpha = \epsilon^{5\alpha} = o(\epsilon^2) = o(\epsilon^{2\gamma})$ (since $\alpha > 1/2 \implies 5\alpha > 5/2 > 2 > 2\gamma$) and $(1-\zeta)^{2\alpha} = 1 - O(\epsilon^5)$, so $\tilde{Q}_\alpha(\rho_{\epsilon,\zeta}^{\otimes 2} \| \sigma_{2c\epsilon,\epsilon^2}^{\otimes 2}) > M_\alpha(\rho_{\epsilon,\zeta})^2$ for all sufficiently small $\epsilon > 0$. $\square$

---

## 4. Verification of Theorem 2 and Reproduction

The script `submission/PC-010055/verify_counterexample.py` performs:
1. Rigorous `mpmath.iv` (`iv.dps = 30`) branch-and-bound maximization of the 3D upper-bound function $\hat{f}_\epsilon(u_A, u_B, r)$ (Lemma 2) over $[0, 1/2]^2 \times [0, 1]$ (reduced to $u_A^{(0)} \le u_B^{(1)}$ by $A \leftrightarrow B$ symmetry), combining a monotone interval enclosure with a centered-form mean-value theorem / monotonicity enclosure using exact analytic partial derivatives of $\hat{f}_\epsilon$ (checked by asserting that the enclosure upper bounds all $3^3$ grid points on sample boxes).
2. Rigorous `mpmath.iv` evaluation of Lemma 3's exact closed-form two-copy value $\tilde{Q}_\alpha(\rho_\epsilon^{\otimes 2} \| \sigma_{\eta,\delta}^{\otimes 2})$, cross-checked against a completely independent 50-digit `mpmath` computation on the **full $16 \times 16$ matrices** in $(A, A', B, B')$ ordering (agreeing to $\le 1.0 \times 10^{-29}$ on every case).
3. Direct verification of the classical separable reference $\sigma_{1/2,0} = \frac{1}{2}(|00\rangle\langle 00| + |11\rangle\langle 11|)$ and the full-rank corollary $\rho_{1/20, 10^{-5}} \succ 0$ at $\alpha = 5/8$.
4. Sanity check at Burri's threshold $\alpha = 2/3$ ($\epsilon \in \{1/10, 1/100, 1/1000\}$), where the gap is strictly negative ($-0.0485, -0.00838, -0.00168$), consistent with Theorem 3(d) of `arXiv:2406.01699v3`.
5. Numerical check of the Cauchy–Schwarz angle identity $\phi_\epsilon(r) = 1 - \sqrt{1 - 4\epsilon(1-\epsilon)r}$ over 4,100 test triples (maximum residual $-4.54\times 10^{-10} \le 0$).

**Reproduction command** (runs in ~84 s on 1 CPU core, <200 MB RAM):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 submission/PC-010055/verify_counterexample.py
```

---

## 5. What Remains Open ($\alpha = 1/2$)

Additivity at the single endpoint **$\alpha = 1/2$**, where
$$J_{1/2}(\rho_{AB}) = -2 \log_b \sup_{\sigma_A \in S(A),\, \tau_B \in S(B)} F(\rho_{AB}, \sigma_A \otimes \tau_B)$$
is determined by the maximum Uhlmann root fidelity $F(\rho, \sigma) = \operatorname{Tr}[(\sigma^{1/2}\rho\sigma^{1/2})^{1/2}]$ to product states, **remains open**.

For our family $\rho_\epsilon$ at $\alpha = 1/2$ ($\gamma = 1$), $Q_1^X(\epsilon, 1/2, s) = \sqrt{(1-\epsilon)(1/2 - t)} + \sqrt{\epsilon t}$ with $t = s(1-s) \in [0, 1/4]$ attains exact maximum $1/\sqrt{2}$ (at $t = \epsilon/2$), and Lemma 3's two-copy value attains exact maximum $1/2 = (1/\sqrt{2})^2$ (by Cauchy–Schwarz), so the violation vanishes as $\alpha \to (1/2)^+$. Numerical searches (local correlated Hessian tests and multi-start `L-BFGS-B` two-copy optimization) over random full-rank and rank-2/3 two-qubit states (identical and distinct), qubit–qutrit states, Bell-diagonal/isotropic/Werner/antisymmetric states ($d = 2, 3$), Horodecki mixtures, and skewed dephased states found no violation at $\alpha = 1/2$ above optimizer tolerance ($\sim 2\times 10^{-8}$). Whether $J_{1/2}$ is globally additive for all finite-dimensional bipartite states or fails in some untested class/dimension is an intriguing open question.

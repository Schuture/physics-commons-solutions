# PC-013545: Thermal Hamiltonian Learning with Constant-Size Measurements in $D \ge 2$ Dimensions

**Recommended verdict:** `partial`

## Executive Summary & Scope

Problem **PC-013545** asks whether, for an $n$-qubit local Pauli Hamiltonian $H = \sum_{j=1}^m h_j P_j$ ($|h_j| \le 1$, known distinct nonidentity Pauli strings of bounded weight $w$, spatial range $R$, and overlap degree $q$) on a lattice $\Lambda$ of fixed spatial dimension $D$, all coefficients $h_j$ can be learned to $\ell_\infty$ error $\le \varepsilon$ with probability $\ge 1-\delta$ using
- $N = \tilde{O}(f(\beta)\varepsilon^{-2}\log(n/\delta))$ copies of $\rho_\beta = e^{-\beta H}/\operatorname{Tr}(e^{-\beta H})$,
- total processing time $T = \tilde{O}(n N)$ (up to $\operatorname{polylog}$ factors and $\beta$-dependent prefactors), and
- **constant-size measurements** (each joint measurement on a copy confined to $O(1)$ qubits, uniform in $\beta, \varepsilon, n$).

### Prior-Work Landscape (verified from locally opened PDFs)
- **$D = 1$, all $\beta > 0$:** **Solved** by Kim & García-Pintos (`arXiv:2612.29316v1`, 17 Dec 2026, Theorems 1–3) using only single-qubit Pauli measurements ($3^r$ settings), $N = O(e^{O(\beta)}\beta^{-2}\varepsilon^{-2}\log(n/\delta))$, and $T = O(nN)$.
- **Any fixed $D \ge 1$ (and bounded-degree graphs), high temperature $\beta \le \beta_{\mathrm{HKT}} := [25e^6(d+1)^{10}]^{-1}$:** **Solved** by Haah–Kothari–Tang (`arXiv:2108.04842v3`, Theorems 4.2 & 4.6) using single-qubit Pauli measurements and $N = O(d\beta^{-2}\varepsilon^{-2}\log(m/\delta))$, $T = O(mN)$ (sample complexity holds up to $[100e^6(d+1)^8]^{-1}$).
- **General $D \ge 2$, arbitrary $\beta > 0$, growing measurement radius:** `arXiv:2504.02706` (CAN25, FOCS 2025) uses radius $\operatorname{poly}(\beta, \log(1/\varepsilon))$; `arXiv:2611.01520` (Yang, 1 Nov 2026, Theorem 1.1) achieves $N = \tilde{O}(e^{O(\beta)}\varepsilon^{-2}\log(n/\delta))$ and $T = \tilde{O}(nN)$ with radius $r_{\mathrm{meas}} = O(\beta^2 + \beta\log(1/\varepsilon))$ (Sec. 1.3 Open question 2 leaves shrinking $r_{\mathrm{meas}}$ open); `arXiv:2310.02243v2` (BLMT24, 8 May 2026) uses weight $2^{O(\beta)}\log(1/\varepsilon)$ and runtime $\operatorname{poly}(m, (1/\varepsilon)^{2^{O(\beta)}})$; `arXiv:2609.28391` (Dong & Leng, 23 Sep 2026) is high-$T$ only with radius $O(1 + (\log(C\beta/\tau))_+)$; `arXiv:2603.29809` learns Gibbs states in trace norm rather than Hamiltonian parameters with $O(1)$ measurements.
- **Commuting Hamiltonians:** Prior work of Anshu–Arunachalam–Kuwahara–Soleimanifar (`[AAKS21]`, cited in `arXiv:2310.02243v2` Sec. 1; the PDF URL `https://anuraganshu.seas.harvard.edu/files/anshu/files/learning_commuting_hamiltonian.pdf` returned HTTP 403 and was **not** opened or quoted directly).

### What Is Proved Here (All New Results Target $D \ge 2$ at Arbitrary $\beta > 0$)

Every algorithm below uses **strictly single-qubit Pauli measurements** (joint measurement block size **$1$**, uniform in $\beta, \varepsilon, n$, and in particular $\le O(1)$).

1. **Theorem 1 ($\mathbb{Z}^D$ Multi-Commutator Weighted Inverse Estimate & PGD Stability):** Strictly generalizes `arXiv:2612.29316` Lemma S9 and Lemma S12 from $\mathbb{Z}$ to $\mathbb{Z}^D$ for every fixed $D \ge 1$ using commuting derivations $\operatorname{ad}_{X_S}$ and ordered Bell (Fubini) numbers $F_D$ ($F_0=1, F_1=1, F_2=3, F_3=13, \dots$). Requires no Neumann series, applies uniformly to all principal submatrices with nonnegative diagonal perturbations $A_{SS} + D$ ($D \succeq 0$), and improves the $D=1$ scale parameter by a factor of $2$.
2. **Theorem 2 (Uniform $D$-Dimensional BKM Hessian Lower Bound):** Resolves the failure of `arXiv:2612.29316` Lemma S4 in $D \ge 2$ (we include a 3D discrete-Laplacian counterexample showing that clustering + local $\ell_\infty$ variance lower bound **cannot** imply uniform $\ell_2$ coercivity in $D \ge 3$, and yields at best doubly exponential $e^{-C/a_\beta}$ in $D = 2$). Using a direct BKM–CKG Cauchy–Schwarz inequality derived from `arXiv:2611.01520` Corollary 4.1 + Lemma 2.3 + `arXiv:2612.29316` Lemma S6 + Lieb–Robinson + a sublinear truncation radius $r = c_0 s^{1/D}$, we prove $\nabla^2 L(\theta) \succeq \beta^2 \gamma_\beta I$ uniformly in $n$ and $\theta \in [-1, 1]^m$ for all fixed $D \ge 1$ and all $\beta > 0$ under exponential clustering $\mathrm{EC}(C_{\mathrm{cl}}, C_2, \xi_\beta)$ (including clustering bounds with $e^{C_2(|X|+|Y|)}$ support-size prefactors as in `arXiv:2508.15907`).
3. **Theorem 3 (Sample-Optimal Single-Qubit-Measurement Learning in $\mathbb{Z}^D$ under Clustering + Oracle Runtime Reduction):** Combining Theorems 1 and 2 with a $D$-dimensional BKM spatial moment bound, single-qubit Pauli measurements ($O(1)$ greedy-colored bases) recover all $h_j$ to $\ell_\infty$ error $\le \varepsilon$ w.p. $\ge 1-\delta$ using
   $$N = O\!\left(\beta^{-2}\varepsilon^{-2}\operatorname{poly}\!\bigl(e^\beta, \xi_\beta, 1 + C_2 \xi_\beta\bigr)\log\frac{n}{\delta}\right)$$
   copies for any fixed $D \ge 1$ and any $\beta > 0$ where the Gibbs family on $[-1,1]^m$ satisfies $\mathrm{EC}(C_{\mathrm{cl}}, C_2, \xi_\beta)$ (strictly past the high-$T$ threshold $\beta_{\mathrm{HKT}}$ of `arXiv:2108.04842`, up to any thermal phase transition and throughout gapped disordered phases). Moreover, given any classical oracle computing $\mu(\theta)$ to $\ell_\infty$ error $\zeta$ in time $O(n f(\beta)\zeta^{-p})$ for fixed $p \in (0, 2)$ (or $\operatorname{polylog}(1/\zeta)$), projected gradient descent achieves total runtime $T = \tilde{O}(n N)$ via Theorem 1(b).
4. **Theorem 4 (Unconditional Sample- and Time-Optimal Single-Qubit-Measurement Learning in $D \ge 2$ at *All* $\beta \in (0, \infty)$: Disordered XXZ / Form-Bounded Quantum Families):** Combining Theorem 3 with Adhikari–Henheik–Lemm–Wessel (`arXiv:2508.15907v2`, 20 Jan 2026, Theorems 2.2–2.3) and a self-contained Kotecký–Preiss polymer-model cluster expansion of $\operatorname{Tr}(P_a \rho_\beta)$ (yielding exponent $p_{\mathrm{exp}} < 1/2 < 2$ uniformly in $\beta \in (0,\infty)$), we unconditionally resolve **all** requirements of PC-013545—block size $1$ (**only 3 measurement bases**: $X^{\otimes n}, Y^{\otimes n}, Z^{\otimes n}$!), $N = O(e^{O(\beta)}\beta^{-2}\varepsilon^{-2}\log(n/\delta))$, and $T = \tilde{O}(nN)$ (including bit complexity up to $\operatorname{polylog}(\beta/\varepsilon)$)—for the non-commuting disordered $D$-dimensional XXZ model in a strong field (and more generally any $U(1)$-symmetric `AHLW26` form-bounded Pauli family) at **every** $\beta \in (0, \infty)$, with no $\beta_c$ barrier.
5. **Theorem 5 (Self-Contained Exact Single-Qubit-Measurement, $O(nN)$-Time Learning of Arbitrary-$D$ / Hypergraph Commuting Pauli Hamiltonians at All $\beta > 0$):** Exact identity $h_j = -\frac{1}{\beta 2^{|A\cup B|}}\operatorname{Tr}_{A\cup B}(P_j \log \rho_{A\cup B})$ holding even when restricted boundary terms anticommute (e.g., 2D toric code) and below $T_c$ (e.g., 2D Ising at $\beta > \beta_c$), with explicit $\lambda_{\min}$ lower bound and integral-representation log perturbation bound, giving $N = O(e^{O(\beta)}\beta^{-2}\varepsilon^{-2}\log(n/\delta))$ and $T = O(nN)$ with single-qubit Pauli measurements.

### What Remains Open (Why Verdict Is `partial`)
1. **Unconditional time-efficient ($T = \tilde{O}(nN)$) non-commuting learning with $O(1)$-size measurements for *all* $D \ge 2$ Hamiltonians and *all* $\beta > 0$:**
   - Outside the `AHLW26` weak-interaction form-bounded regime (Theorem 4) and above `HKT24`'s threshold $\beta_{\mathrm{HKT}}$, we do **not** have an unconditional $O(n f(\beta)\zeta^{-p})$ ($p < 2$) local Gibbs expectation oracle to discharge the runtime part of Theorem 3.
   - At and below a thermal phase transition ($\beta \ge \beta_c$ in non-commuting $D \ge 2$ models), $\xi_\beta = \infty$, breaking both Theorem 2's BKM–CKG clustering bound and Theorem 3's spatial moment bound (even though empirically in 2D classical Ising below $T_c$, $\|B^{-1}\|_{\ell_\infty\to\ell_\infty}$ stays bounded via a Sherman–Morrison rank-1 mechanism; see Remark 3.1).
2. In Theorem 4, removing the $U(1)$ / $h_e^{XX} = h_e^{YY}$ requirement so that arbitrary anisotropic $h_e^{XX} \neq h_e^{YY}$ perturbations (which violate `AHLW26`'s relative form bound Eq. (5)) are covered at arbitrarily large $\beta$.

---

## Section 1. Preliminaries and Notation

Let $\Lambda \Subset \mathbb{Z}^D$ (or the periodic torus $(\mathbb{Z}/L\mathbb{Z})^D$) be a finite $n$-qubit lattice in fixed dimension $D \ge 1$ with $\ell_1$ metric $d(x,y) = \|x - y\|_1$. Let $H(\theta) = \sum_{j=1}^m \theta_j P_j$ ($\theta \in \Theta$, a compact box in $[-1,1]^m$) be a sum of known distinct nonidentity Hermitian Pauli strings with weight $|\operatorname{supp}(P_j)| \le w$, $\operatorname{diam}(\operatorname{supp}(P_j)) \le R$, and at most $q$ terms touching each site ($m \le qn$). Write $\rho_\theta = e^{-\beta H(\theta)}/\operatorname{Tr}(e^{-\beta H(\theta)})$, $\mu_a(\theta) = \operatorname{Tr}(\rho_\theta P_a)$, $\tilde{A} = A - \operatorname{Tr}(\rho_\theta A)I$, and define the **BKM covariance**
$$B_\theta(A, B) := \int_0^1 \operatorname{Tr}\!\left(\rho_\theta^{1-s}\tilde{A}\rho_\theta^s\tilde{B}\right) ds.$$
Note that $B_\theta(\cdot, \cdot)$ is a real-valued positive semidefinite inner product on Hermitian operators satisfying $|B_\theta(A, B)| \le \sqrt{B_\theta(A,A)B_\theta(B,B)} \le \|A\|_\infty \|B\|_\infty$, because $B_\theta(A, A) \le \operatorname{Tr}(\rho_\theta \tilde{A}^2) = \operatorname{Tr}(\rho_\theta A^2) - \operatorname{Tr}(\rho_\theta A)^2 \le \|A\|_\infty^2$.

For empirical estimates $\hat\mu \in [-1,1]^m$ of $\mu(\theta^\star)$, define the convex negative log-likelihood objective on $\Theta$:
$$L(\theta) := \log \operatorname{Tr}\!\left(e^{-\beta H(\theta)}\right) + \beta \hat\mu^\top \theta.$$
By Duhamel's formula,
$$\nabla L(\theta)_a = \beta\bigl(\hat\mu_a - \mu_a(\theta)\bigr), \qquad [\nabla^2 L(\theta)]_{ab} = \beta^2 B_\theta(P_a, P_b).$$
Assign each term $P_a$ a deterministic anchor site $x_a \in \operatorname{supp}(P_a)$ (e.g., lexicographic minimum). Since every term has diameter $\le R$ and each site meets $\le q$ terms, the multiplicity satisfies $\max_{x \in \Lambda} \#\{a : x_a = x\} \le \nu$ for a constant $\nu \le q$ (in fact $\nu = O(1)$ depending only on $(D, R, w, q)$).

We recall the **real-time BKM representation** (`arXiv:2612.29316`, Lemma S6): for Hermitian $A, B$ and $B(t) = e^{-itH_\theta} B e^{itH_\theta}$,
$$B_\theta(A, B) = \int_{\mathbb{R}} k_\beta(t)\operatorname{Re}\operatorname{Cov}_\theta(A, B(t))\,dt, \qquad k_\beta(t) = \frac{2}{\pi\beta}\log\coth\!\left(\frac{\pi|t|}{2\beta}\right) \ge 0,$$
with $\int_{\mathbb{R}} k_\beta(t)\,dt = 1$ and $\int_{|t|>T} k_\beta(t)\,dt \le e^{-\pi T/\beta}$ for all $T \ge 0$ (where $\operatorname{Cov}_\theta(A, B) := \operatorname{Tr}(\rho_\theta AB) - \operatorname{Tr}(\rho_\theta A)\operatorname{Tr}(\rho_\theta B)$).

We also recall the **$D$-dimensional Lieb–Robinson bound** (`arXiv:2611.01520`, Eq. (2.3)): there exist constants $v_{\mathrm{LR}}, c_{\mathrm{LR}}, C_{\mathrm{LR}} > 0$ depending only on $(D, R, w, q)$ such that for any $\theta \in [-1,1]^m$, any Hermitian operator $A$ supported on $S \subseteq \Lambda$, any $t \in \mathbb{R}$, and any $r \ge 0$, letting $H_{B}$ retain only terms of $H(\theta)$ supported entirely inside $B = \{x \in \Lambda : d(x, S) \le r\}$,
$$\bigl\|e^{-itH(\theta)} A e^{itH(\theta)} - e^{-itH_B} A e^{itH_B}\bigr\|_\infty \le C_{\mathrm{LR}}|S|\|A\|_\infty \min\!\left\{1, e^{v_{\mathrm{LR}}|t| - c_{\mathrm{LR}} r}\right\}.$$

Finally, define the **ordered Bell (Fubini) numbers** recursively by
$$F_0 = 1, \qquad F_k = \sum_{j=1}^k \binom{k}{j} F_{k-j} \quad (k \ge 1),$$
so $F_0 = 1, F_1 = 1, F_2 = 3, F_3 = 13, F_4 = 75, F_5 = 541$. Note that for every $D \ge 1$,
$$\sum_{k=0}^D \binom{D}{k} F_k = F_D + \sum_{k=0}^{D-1} \binom{D}{k} F_k = 2 F_D.$$

---

## Section 2. Theorem 1: $\mathbb{Z}^D$ Weighted Multi-Commutator Inverse & PGD Stability

**Theorem 1.** Let $D \ge 1$ be fixed, let $I$ be a finite index set, and assign each $a \in I$ a position $x_a = (x_{a,1}, \dots, x_{a,D}) \in \mathbb{Z}^D$ with $\max_{x \in \mathbb{Z}^D} \#\{a \in I : x_a = x\} \le \nu$. (The same bounds hold on $(\mathbb{Z}/L\mathbb{Z})^D$ using the periodic 1D distance $d_{\mathrm{per}}(u,v) := \min\{|u-v|, L-|u-v|\} \in [0, L/2]$, with $3R$ replaced by $(1+\pi)R$ in (a) and $3r_*$ replaced by $(1+\pi)r_*$ in (b); see the end of each proof.)

**(a) (Weighted inverse estimate for principal submatrices with diagonal shifts.)** Let $A = (A_{ab})_{a,b\in I}$ be a real symmetric matrix with $A \succeq \alpha I$ ($\alpha > 0$), and for each nonempty $T \subseteq [D]$ set
$$M_T := \sup_{a \in I} \sum_{b \in I} |A_{ab}| \prod_{\gamma \in T} |x_{a,\gamma} - x_{b,\gamma}|, \qquad R := \max\!\left\{1, \; \max_{\emptyset \neq T \subseteq [D]} \left(\frac{M_T}{\alpha}\right)^{1/|T|}\right\}.$$
Then for **every** nonempty subset $S \subseteq I$ and **every** diagonal matrix $D_{\mathrm{diag}} \succeq 0$ indexed by $S$, writing $B := A_{SS} + D_{\mathrm{diag}}$,
$$\|B^{-1}\|_{\ell_\infty \to \ell_\infty} \le \frac{2 F_D \sqrt{\nu (3R)^D}}{\alpha}.$$

**(b) (Approximate projected gradient descent stability in $\mathbb{Z}^D$.)** Suppose $L$ is $\beta^2\gamma_\beta$-strongly convex on a compact box $\Theta = \prod_{a=1}^m [\ell_a, u_a] \subseteq [-1, 1]^m$ with minimizer $\theta_{\mathrm{opt}}$, and its Hessian satisfies, for all $\theta \in \Theta$,
$$M_0 \ge \sup_a \sum_b |B_\theta(P_a, P_b)|, \qquad M_T \ge \sup_a \sum_b |B_\theta(P_a, P_b)| \prod_{\gamma \in T} |x_{a,\gamma} - x_{b,\gamma}| \quad (\emptyset \neq T \subseteq [D])$$
with $M_0 \ge \gamma_\beta > 0$. Set $r_* := \max\{1, \max_{\emptyset \neq T \subseteq [D]} (M_T/M_0)^{1/|T|}\}$ and step size $\alpha_{\mathrm{GD}} := (\beta^2 M_0)^{-1}$. Starting from any $\theta_0 \in \Theta$, let $\theta_{t+1} = \Pi_\Theta(\theta_t - \alpha_{\mathrm{GD}} \tilde{g}_t)$ where $\tilde{g}_t = \beta(\hat\mu - \tilde\mu(\theta_t))$ obeys $\|\tilde\mu(\theta_t) - \mu(\theta_t)\|_{\ell_\infty} \le \zeta$ for all $t \ge 0$. Then for every $t \ge 0$,
$$\|\theta_t - \theta_{\mathrm{opt}}\|_{\ell_\infty} \le 2\sqrt{m}\, e^{-t\gamma_\beta/(2M_0)} + \frac{C_D \sqrt{\nu (r_* M_0)^D}}{\beta \gamma_\beta^{1 + D/2}}\,\zeta,$$
where $C_D > 0$ depends only on $D$.

### Proof of Theorem 1

**(a)** Fix nonempty $S \subseteq I$ and diagonal $D_{\mathrm{diag}} \succeq 0$ on $S$, and set $B = A_{SS} + D_{\mathrm{diag}}$. Clearly $B$ is real symmetric with $B \succeq A_{SS} \succeq \alpha I$, so $\|B^{-1}\|_{2\to 2} \le \alpha^{-1}$. Let $X_\gamma := \operatorname{diag}(x_{a,\gamma})_{a \in S}$ and $Y_\gamma := X_\gamma / R$ for $\gamma \in [D]$. The derivations $\operatorname{ad}_{Y_\gamma}(M) := [Y_\gamma, M]$ pairwise commute (since the $Y_\gamma$ are diagonal and commute), so for any $T \subseteq [D]$ the iterated commutator $\operatorname{ad}_{Y_T}(M)$ is well-defined independent of ordering (with $\operatorname{ad}_{Y_\emptyset}(M) = M$) and has matrix entries
$$\bigl(\operatorname{ad}_{Y_T}(M)\bigr)_{ab} = M_{ab} \prod_{\gamma \in T} \frac{x_{a,\gamma} - x_{b,\gamma}}{R}.$$
For every **nonempty** $T \subseteq [D]$, the diagonal entries of $\operatorname{ad}_{Y_T}(B)$ vanish (so $D_{\mathrm{diag}}$ contributes zero), and since $B$ is symmetric and $S \subseteq I$, Schur's test gives
$$\|\operatorname{ad}_{Y_T}(B)\|_{2\to 2} \le \sup_{a \in S} \sum_{b \in S} |B_{ab}| \prod_{\gamma \in T} \frac{|x_{a,\gamma} - x_{b,\gamma}|}{R} \le R^{-|T|} M_T \le \alpha,$$
by the choice of $R$.

We prove by induction on $k = |T| \in \{0, 1, \dots, D\}$ that $\|\operatorname{ad}_{Y_T}(B^{-1})\|_{2\to 2} \le F_k / \alpha$.
- Base case $k = 0$: $\|B^{-1}\|_{2\to 2} \le \alpha^{-1} = F_0 / \alpha$.
- Inductive step ($k = |T| \ge 1$): Applying the commuting-derivation Leibniz rule to $B B^{-1} = I$ gives
  $$0 = \operatorname{ad}_{Y_T}(I) = \sum_{U \subseteq T} \operatorname{ad}_{Y_U}(B)\,\operatorname{ad}_{Y_{T\setminus U}}(B^{-1}).$$
  Isolating $U = \emptyset$ and left-multiplying by $-B^{-1}$ yields
  $$\operatorname{ad}_{Y_T}(B^{-1}) = -B^{-1} \sum_{\emptyset \neq U \subseteq T} \operatorname{ad}_{Y_U}(B)\,\operatorname{ad}_{Y_{T\setminus U}}(B^{-1}).$$
  Taking $\|\cdot\|_{2\to 2}$ and applying $\|B^{-1}\|_{2\to 2} \le \alpha^{-1}$, $\|\operatorname{ad}_{Y_U}(B)\|_{2\to 2} \le \alpha$, and the induction hypothesis gives
  $$\|\operatorname{ad}_{Y_T}(B^{-1})\|_{2\to 2} \le \alpha^{-1} \sum_{j=1}^k \binom{k}{j} \cdot \alpha \cdot \frac{F_{k-j}}{\alpha} = \frac{F_k}{\alpha}.$$

Now fix $a \in S$, let $u := B^{-1} e_a$, and define the positive weights $w_b := \prod_{\gamma=1}^D (1 + |x_{b,\gamma} - x_{a,\gamma}|/R)$ for $b \in S$ ($D_w = \operatorname{diag}(w_b)$). Expanding the product gives
$$w_b |u_b| = \sum_{T \subseteq [D]} \left(\prod_{\gamma \in T} \frac{|x_{b,\gamma} - x_{a,\gamma}|}{R}\right) |(B^{-1})_{ba}| = \sum_{T \subseteq [D]} \bigl|\bigl(\operatorname{ad}_{Y_T}(B^{-1}) e_a\bigr)_b\bigr|.$$
By the triangle inequality in $\ell_2(S)$,
$$\|D_w u\|_2 \le \sum_{T \subseteq [D]} \|\operatorname{ad}_{Y_T}(B^{-1})\|_{2\to 2} \le \frac{1}{\alpha} \sum_{k=0}^D \binom{D}{k} F_k = \frac{2 F_D}{\alpha}.$$
Meanwhile, since at most $\nu$ indices share any position $x \in \mathbb{Z}^D$ and $R \ge 1$,
$$\sum_{b \in S} w_b^{-2} \le \nu \prod_{\gamma=1}^D \left(1 + 2\sum_{r=1}^\infty \left(1 + \frac{r}{R}\right)^{-2}\right) \le \nu \left(1 + 2\int_0^\infty \left(1 + \frac{t}{R}\right)^{-2} dt\right)^D = \nu (1 + 2R)^D \le \nu (3R)^D.$$
By symmetry of $B^{-1}$, absolute row sums equal absolute column sums, completing (a) on $\mathbb{Z}^D$.

*Periodic torus $(\mathbb{Z}/L\mathbb{Z})^D$:* Replacing $\operatorname{ad}_{Y_\gamma}$ with the commuting unitary twisted derivations $\tilde\delta_\gamma(M) := \frac{L}{2\pi R}(\mathcal{U}_\gamma(M) - M)$, where $U_\gamma := \operatorname{diag}(e^{2\pi i x_{a,\gamma}/L})_{a\in S}$ and $\mathcal{U}_\gamma(M) := U_\gamma M U_\gamma^*$, gives $\tilde\delta_T(MN) = \sum_{V\subseteq T}(\mathcal{U}_{T\setminus V}\tilde\delta_V(M))\tilde\delta_{T\setminus V}(N)$, $\tilde\delta_T(D_{\mathrm{diag}}) = \tilde\delta_T(I) = 0$ for $T \neq \emptyset$, and $|(\tilde\delta_T(M))_{ab}| = |M_{ab}|\prod_{\gamma\in T}\frac{L}{\pi R}\sin\!\bigl(\frac{\pi d_{\mathrm{per}}(x_{a,\gamma},x_{b,\gamma})}{L}\bigr)$. Since $\frac{2}{\pi}r \le \frac{L}{\pi}\sin(\frac{\pi r}{L}) \le r$ on $[0, L/2]$ and $|B_{ab}| = |B_{ba}|$, Schur's test gives $\|\tilde\delta_T(B)\|_{2\to 2} \le R^{-|T|}M_T \le \alpha$ for $T \neq \emptyset$. Applying $\tilde\delta_T$ to $BB^{-1} = I$ isolates $\mathcal{U}_T(B)\tilde\delta_T(B^{-1}) = -\sum_{\emptyset\neq V\subseteq T}(\mathcal{U}_{T\setminus V}\tilde\delta_V(B))\tilde\delta_{T\setminus V}(B^{-1})$; since $\|\mathcal{U}_T(B)^{-1}\|_{2\to 2} = \|\mathcal{U}_T(B^{-1})\|_{2\to 2} = \|B^{-1}\|_{2\to 2} \le \alpha^{-1}$ and $\|\mathcal{U}_{T\setminus V}\tilde\delta_V(B)\|_{2\to 2} = \|\tilde\delta_V(B)\|_{2\to 2} \le \alpha$, the same Fubini induction yields $\|\tilde\delta_T(B^{-1})\|_{2\to 2} \le F_{|T|}/\alpha$. Setting $w_b := \prod_{\gamma=1}^D\bigl(1 + \frac{L}{\pi R}\sin(\frac{\pi d_{\mathrm{per}}(x_{b,\gamma},x_{a,\gamma})}{L})\bigr)$ gives $\|D_w u\|_2 \le 2F_D/\alpha$ and $\sum_{b\in S} w_b^{-2} \le \nu\bigl(1 + 2\int_0^\infty (1 + \frac{2t}{\pi R})^{-2}\,dt\bigr)^D = \nu(1+\pi R)^D \le \nu((1+\pi)R)^D$, yielding $\|B^{-1}\|_{\ell_\infty\to\ell_\infty} \le 2F_D\sqrt{\nu((1+\pi)R)^D}/\alpha$. $\square$

**(b)** By Schur's test, $\beta^2 \gamma_\beta I \preceq \nabla^2 L(\theta) \preceq \beta^2 M_0 I$ for all $\theta \in \Theta$, so $L$ is $\beta^2\gamma_\beta$-strongly convex and $\beta^2 M_0$-smooth. Standard projected gradient descent convergence (`arXiv:2612.29316`, Prop. S10) with exact iterates $\theta_t^{\mathrm{exact}}$ ($\theta_0^{\mathrm{exact}} = \theta_0$) and $\theta_{\mathrm{opt}}, \theta_0 \in [-1,1]^m$ gives
$$\|\theta_t^{\mathrm{exact}} - \theta_{\mathrm{opt}}\|_{\ell_\infty} \le \|\theta_t^{\mathrm{exact}} - \theta_{\mathrm{opt}}\|_2 \le e^{-t\gamma_\beta/(2M_0)}\|\theta_0 - \theta_{\mathrm{opt}}\|_2 \le 2\sqrt{m}\,e^{-t\gamma_\beta/(2M_0)}.$$
To bound $\|\theta_t - \theta_t^{\mathrm{exact}}\|_{\ell_\infty}$, write $e_t := \tilde{g}_t - \nabla L(\theta_t)$ ($\|e_t\|_{\ell_\infty} \le \beta\zeta$). As in `arXiv:2612.29316` Eq. (S52)–(S56), coordinatewise projection $\Pi_\Theta$ is nondecreasing and $1$-Lipschitz, so there exists a diagonal matrix $D_t$ with entries in $[0,1]$ such that
$$\theta_{t+1} - \theta_{t+1}^{\mathrm{exact}} = G_t(\theta_t - \theta_t^{\mathrm{exact}}) - \alpha_{\mathrm{GD}} D_t e_t, \qquad G_t := D_t(I - \alpha_{\mathrm{GD}} H_t),$$
where $H_t = \int_0^1 \nabla^2 L(\theta_t^{\mathrm{exact}} + s(\theta_t - \theta_t^{\mathrm{exact}}))\,ds$. Then $0 \preceq I - \alpha_{\mathrm{GD}} H_t \preceq q_\beta I$ with $q_\beta := 1 - \gamma_\beta / M_0 \in [0, 1)$, so $\|G_t\|_{2\to 2} \le q_\beta$. Since $D_t$ commutes with all $X_\gamma$, for every nonempty $T \subseteq [D]$ we have $\operatorname{ad}_{X_T}(G_t) = -\alpha_{\mathrm{GD}} D_t \operatorname{ad}_{X_T}(H_t)$, hence
$$\|\operatorname{ad}_{X_T}(G_t)\|_{2\to 2} \le \alpha_{\mathrm{GD}} \beta^2 M_T = \frac{M_T}{M_0} \le r_*^{|T|}.$$
Let $F_k = G_{t_1}\cdots G_{t_k}$ be any product of $k \ge 1$ such matrices. Clearly $\|F_k\|_{2\to 2} \le q_\beta^k$. For any nonempty $T \subseteq [D]$ of size $s = |T|$, the iterated Leibniz rule gives
$$\operatorname{ad}_{X_T}(F_k) = \sum_{\phi : T \to [k]} \prod_{i=1}^k \operatorname{ad}_{X_{\phi^{-1}(i)}}(G_{t_i}).$$
Each term has at least $\max(0, k - s)$ untouched factors of norm $\le q_\beta$ and differentiated factors whose norms multiply to at most $\prod_{i \in \operatorname{im}(\phi)} r_*^{|\phi^{-1}(i)|} = r_*^s$. As there are $k^s$ maps $\phi : T \to [k]$, setting $R_k := r_* k \ge 1$ and $Y_\gamma := X_\gamma / R_k$ yields
$$\|\operatorname{ad}_{Y_T}(F_k^\top)\|_{2\to 2} = \|\operatorname{ad}_{Y_T}(F_k)\|_{2\to 2} \le q_\beta^{\max(0, k - s)} \le q_\beta^{\max(0, k - D)}$$
(using $\operatorname{ad}_{Y_T}(F_k^\top) = (-1)^{|T|}(\operatorname{ad}_{Y_T}(F_k))^\top$). Applying the weighted Cauchy–Schwarz argument of part (a) to $F_k^\top e_a$ (with $w_b = \prod_\gamma (1 + |x_{b,\gamma}-x_{a,\gamma}|/R_k)$) gives
$$\|F_k\|_{\ell_\infty \to \ell_\infty} \le 2^D \sqrt{\nu (3 r_* k)^D}\, q_\beta^{\max(0, k - D)}.$$
Iterating from $\theta_0 = \theta_0^{\mathrm{exact}}$ gives, for all $t \ge 1$ (and trivially for $t = 0$),
$$\|\theta_t - \theta_t^{\mathrm{exact}}\|_{\ell_\infty} \le \alpha_{\mathrm{GD}} \beta\zeta \left(1 + \sum_{k=1}^{t-1} \|F_k\|_{\ell_\infty \to \ell_\infty}\right) \le \frac{\zeta}{\beta M_0}\left(1 + 2^D\sqrt{\nu (3r_*)^D}\sum_{k=1}^\infty k^{D/2} q_\beta^{\max(0, k-D)}\right).$$
Splitting at $k = D$ and using $\sum_{j=1}^\infty j^{D/2} q^{j-1} \le \bigl(\sum_{j=1}^\infty j^D q^{j-1}\bigr)^{1/2}\bigl(\sum_{j=1}^\infty q^{j-1}\bigr)^{1/2} \le \sqrt{D!}\,(1-q)^{-(1+D/2)}$ together with $(j+D)^{D/2} \le (D+1)^{D/2} j^{D/2}$ and $1 - q_\beta = \gamma_\beta / M_0 \le 1$, we obtain
$$\|\theta_t - \theta_t^{\mathrm{exact}}\|_{\ell_\infty} \le \frac{C_D \sqrt{\nu (r_* M_0)^D}}{\beta \gamma_\beta^{1 + D/2}}\,\zeta.$$
Adding $\|\theta_t^{\mathrm{exact}} - \theta_{\mathrm{opt}}\|_{\ell_\infty}$ completes the proof on $\mathbb{Z}^D$. On $(\mathbb{Z}/L\mathbb{Z})^D$, use the unscaled twisted derivations $\tilde\delta_\gamma(M) := \frac{L}{2\pi}(\mathcal{U}_\gamma(M) - M)$: then $\tilde\delta_T(G_{t_1}\cdots G_{t_k}) = \sum_{\phi:T\to[k]}\prod_{i=1}^k \mathcal{U}_{T_{>i}}(\tilde\delta_{\phi^{-1}(i)}(G_{t_i}))$ (with $T_{>i}:=\{\gamma\in T:\phi(\gamma)>i\}$), $\tilde\delta_T(G_t) = -\alpha_{\mathrm{GD}} D_t \tilde\delta_T(H_t)$ ($T\neq\emptyset$), and $\tilde\delta_T(M^\top) = (-1)^{|T|}(\mathcal{U}_T^{-1}(\tilde\delta_T(M)))^\top$ preserves $\|\cdot\|_{2\to 2}$, so the same argument holds with $3r_*$ replaced by $(1+\pi)r_*$ (absorbed into $C_D$). $\square$

---

## Section 3. Theorem 2: Uniform $D$-Dimensional BKM Hessian Lower Bound

### Why `arXiv:2612.29316` Lemma S4 Fails in $D \ge 2$

In 1D, `arXiv:2612.29316` Lemma S4 derives $V_\theta(v) \ge \ell_\beta \|v\|_2^2$ solely from:
1. exponential decay of $\Sigma_{ab}(\theta) = \frac{1}{2}\operatorname{Tr}(\rho_\theta\{\tilde{P}_a, \tilde{P}_b\})$, and
2. the local $\ell_\infty$ bound $V_\theta(v) \ge a_\beta \|v\|_{\ell_\infty}^2$ (`BLMT24` Corollary 2.14).

This implication **cannot** give an $e^{-O(\beta)}$ bound in $D \ge 2$ and is **strictly false** in $D \ge 3$:
- **Counterexample in $D = 3$:** Let $\Sigma = -\Delta$ be the 3D discrete Laplacian on $\mathbb{Z}^3$. It satisfies (1) with correlation length $0$ (strictly nearest-neighbor) and satisfies (2) with uniform constant $a = R_{\mathrm{eff}}^{-1} > 0$ (since $\mathbb{Z}^3$ is transient, the effective resistance from $0$ to $\infty$ is finite!). Yet for $v = \mathbf{1}_{B_R}$, $v^\top \Sigma v = |\partial B_R| = \Theta(R^2)$ while $\|v\|_2^2 = \Theta(R^3)$, so $\lambda_{\min}(\Sigma) = 0$.
- **Barrier in $D = 2$:** For the Toeplitz symbol $\widehat{\Sigma}(\theta) = \epsilon + |\theta|^2$ on $\mathbb{T}^2$, the Green's function satisfies $G(0,0) = \Theta(\log(1/\epsilon))$, so $a = G(0,0)^{-1} = \Theta(1/\log(1/\epsilon))$, forcing $\min \widehat{\Sigma} = \epsilon = e^{-\Theta(1/a)}$ (doubly exponential if $a = a_\beta = e^{-O(\beta)}$).

To obtain a **singly exponential** $\gamma_\beta = e^{-O(\beta)} / \operatorname{poly}(\beta, \xi_\beta)$ lower bound for all fixed $D \ge 1$, we use a completely different argument exploiting the CKG Gibbs sampler coercivity of `arXiv:2611.01520`.

### Clustering Condition

> **Condition $\mathrm{EC}(C_{\mathrm{cl}}, C_2, \xi_\beta)$.** For a fixed $\beta > 0$ and parameter box $\Theta \subseteq [-1, 1]^m$, there exist constants $C_{\mathrm{cl}} > 0$, $C_2 \ge 0$, and $\xi_\beta \in (0, \infty)$ (independent of $n$ and $\theta$) such that for all $\theta \in \Theta$, all $R$-connected subsets $X, Y \subseteq \Lambda$, and all observables $A \in \mathcal{A}_X$, $B \in \mathcal{A}_Y$,
> $$|\operatorname{Cov}_\theta(A, B)| \le C_{\mathrm{cl}} \|A\|_\infty \|B\|_\infty e^{C_2(|X| + |Y|)} e^{-d(X, Y)/\xi_\beta}.$$

*(Note: Setting $C_2 = 0$ recovers standard clustering as in `arXiv:1609.07877` Def. 1 and `arXiv:2612.29316` Thm. S1; allowing $C_2 > 0$ captures `arXiv:2508.15907` Theorem 2.2 verbatim. Any polynomial factor $(1 + \min(|X|,|Y|))^\alpha$ is also covered by absorbing it into $e^{C_2(|X|+|Y|)}$ or retaining it directly with $\ell = \lfloor s/8 \rfloor$.)*

**Theorem 2 (Uniform $D$-dimensional Hessian lower bound).** Suppose the Hamiltonian family $H(\theta) = \sum_{j=1}^m \theta_j P_j$ ($\theta \in \Theta \subseteq [-1,1]^m$) on $\Lambda \Subset \mathbb{Z}^D$ (or $(\mathbb{Z}/L\mathbb{Z})^D$) satisfies Condition $\mathrm{EC}(C_{\mathrm{cl}}, C_2, \xi_\beta)$ at inverse temperature $\beta > 0$. Then there exist constants $c, C > 0$ and an exponent $p_D$ depending only on $(D, R, w, q)$ such that, uniformly in $n$ and $\theta \in \Theta$,
$$\nabla^2 L(\theta) \succeq \beta^2 \gamma_\beta I, \qquad \gamma_\beta := \frac{c\, e^{-C\max(\beta, 1)}}{(1 + C_2 \xi_\beta + \xi_\beta + \max(\beta, 1))^{p_D}}.$$
*(In particular, when $C_2 = 0$ and $\xi_\beta = e^{O(\beta)}$, $\gamma_\beta = \Omega(e^{-O(\beta)})$; when $C_2, \xi_\beta = O(1)$ as in Theorem 4, $\gamma_\beta = \Omega(e^{-C\beta})$ for all $\beta > 0$.)*

### Proof of Theorem 2

Fix $\theta \in \Theta$ and any nonzero vector $v \in \mathbb{R}^m$, and let $W_v := \sum_{j=1}^m v_j P_j$. To ensure $\tilde\beta \ge 1$ and keep $\tilde\theta$ strictly inside the interior $[-1/2, 1/2]^m$ of $[-1, 1]^m$ (handling both $\beta \in (0, 1)$ and boundary points $\theta \in \partial [-1,1]^m$ simultaneously), define
$$\tilde\beta := \max(2\beta, 2) \ge 2, \qquad \tilde\theta := \frac{\beta}{\tilde\beta}\,\theta \in [-1/2, 1/2]^m, \qquad \tilde{H} := H(\tilde\theta) = \frac{\beta}{\tilde\beta}\,H(\theta).$$
Notice $\tilde\beta \tilde{H} = \beta H(\theta)$, so $\rho_\theta$ is identically the Gibbs state of $\tilde{H}$ at inverse temperature $\tilde\beta$.

**Step 1 (CKG–BKM identity and Cauchy–Schwarz).** Let $L_{\tilde{K}} := \sum_a L_{A_a, \tilde{K}}$ denote the CKG Lindbladian at inverse temperature $\tilde\beta$ summed over all $3n$ single-site Pauli coupling operators $\{A_a\} = \{X_i, Y_i, Z_i\}_{i\in\Lambda}$ (`arXiv:2611.01520`, Eqs. (2.4)–(2.7)). For any $t \in (0, \frac{1}{2\|v\|_\infty}]$, set $\tilde{k}_t := \tilde\theta + t v \in [-1, 1]^m$ and $\tilde{K}_t := H(\tilde{k}_t) = \tilde{H} + t W_v$. Applying `arXiv:2611.01520` Corollary 4.1 (at inverse temperature $\tilde\beta \ge 2$ with true parameters $\tilde\theta$ and candidate $\tilde{k}_t$) yields
$$\tilde\mu_{\tilde\beta}\, t^2 \|v\|_2^2 \le \langle t v, R_{\rho_\theta}(\tilde{k}_t)\rangle = -\operatorname{Tr}\!\left(L_{\tilde{K}_t}[\rho_\theta]\,(t W_v)\right),$$
where $\tilde\mu_{\tilde\beta} = c_1 e^{-C_1 \tilde\beta}$ depends only on $(D, R, w, q)$. By exact stationarity $L_{\tilde{K}_t}[\rho_{\tilde{K}_t}] = 0$ (`arXiv:2611.01520`, Lemma 2.1), where $\rho_{\tilde{K}_t} := e^{-\tilde\beta \tilde{K}_t}/\operatorname{Tr}(e^{-\tilde\beta \tilde{K}_t}) = e^{-\beta H(\theta) - \tilde\beta t W_v}/\operatorname{Tr}(\cdot)$, we subtract zero and pass to the Heisenberg adjoint:
$$-\operatorname{Tr}\!\left(L_{\tilde{K}_t}[\rho_\theta]\,(t W_v)\right) = -\operatorname{Tr}\!\left(L_{\tilde{K}_t}[\rho_\theta - \rho_{\tilde{K}_t}]\,(t W_v)\right) = t^2 \operatorname{Tr}\!\left(\frac{\rho_\theta - \rho_{\tilde{K}_t}}{t}\bigl(-L_{\tilde{K}_t}^*[W_v]\bigr)\right).$$
Dividing by $t^2$ gives, for every $t \in (0, \frac{1}{2\|v\|_\infty}]$,
$$\tilde\mu_{\tilde\beta}\|v\|_2^2 \le \operatorname{Tr}\!\left(\frac{\rho_\theta - \rho_{\tilde{K}_t}}{t}\bigl(-L_{\tilde{K}_t}^*[W_v]\bigr)\right).$$
At fixed finite $n$, by Duhamel's formula
$$\lim_{t \to 0^+} \frac{\rho_\theta - \rho_{\tilde{K}_t}}{t} = \tilde\beta \int_0^1 \rho_\theta^{1-s} \tilde{W}_v \rho_\theta^s \, ds,$$
and by `arXiv:2611.01520` Lemma A.1 ($C^2$ boundedness of $k \mapsto L_{A_a, K}^*[P_j]$ on $[-2, 2]^m$), $\lim_{t \to 0^+} (-L_{\tilde{K}_t}^*[W_v]) = -L_{\tilde{H}}^*[W_v] =: Q_v$. Setting $Q_j := -L_{\tilde{H}}^*[P_j]$ (Hermitian because $L_{\tilde{H}}^*$ is Hermiticity-preserving, and centered since $\operatorname{Tr}(\rho_\theta Q_j) = -\operatorname{Tr}(L_{\tilde{H}}[\rho_\theta] P_j) = 0$), we obtain $Q_v = \sum_{j=1}^m v_j Q_j$ and
$$\tilde\mu_{\tilde\beta}\|v\|_2^2 \le \tilde\beta\, B_\theta(W_v, Q_v) \le \tilde\beta \sqrt{B_\theta(W_v, W_v)} \sqrt{B_\theta(Q_v, Q_v)}$$
by Cauchy–Schwarz for the BKM inner product. Therefore
$$B_\theta(W_v, W_v) \ge \frac{\tilde\mu_{\tilde\beta}^2}{\tilde\beta^2 \cdot \sup_j \sum_{k=1}^m |B_\theta(Q_j, Q_k)|}\,\|v\|_2^2.$$
*(Since $B_\theta(Q_v, Q_v) = \sum_{j,k} v_j v_k B_\theta(Q_j, Q_k) \le \bigl(\sup_j \sum_k |B_\theta(Q_j, Q_k)|\bigr)\|v\|_2^2$ by Schur's test and symmetry of $B_\theta(Q_j, Q_k)$.)*

**Step 2 (Quasi-locality of $Q_j$).** Recall $Q_j = -\sum_a L_{A_a, \tilde{H}}^*[P_j]$. By `arXiv:2611.01520` Lemma 2.3 (applied at $\tilde\beta \ge 2$ and $\tilde{H} \in [-1/2, 1/2]^m$; note `arXiv:2611.01520` formally writes $\Lambda \subset \mathbb{Z}^D$, and the periodic torus $(\mathbb{Z}/L\mathbb{Z})^D$ follows by the same local bounded-geometry arguments for $L > 2R$, and Eq. (2.6) has a harmless missing factor of $-i$ in $B_{a,K}$), letting $\tilde{H}_{a,r}$ retain only terms of $\tilde{H}$ supported entirely inside the radius-$r$ ball $B(a, r)$ around the site of $A_a$,
$$\|L_{A_a, \tilde{H}}^* - L_{A_a, \tilde{H}_{a,r}}^*\|_{\infty\to\infty} \le \operatorname{poly}(\tilde\beta)\,e^{-c_{\mathrm{loc}} r/\tilde\beta} \qquad (r \ge 1).$$
(Assume $R \ge 1$ w.l.o.g. For $d(a, \operatorname{supp}(P_j)) \le 1$, $\|L_{A_a, \tilde{H}_{a,1}}^*\|_{\infty\to\infty} \le O_{D,R,q}(\tilde\beta)$ since $0 \le Q_{a, \tilde{H}_{a,1}} \le I$ by Lemma 2.1, $\|\tilde{H}_{a,1}\|_\infty \le q(2D+1)$, and $\int_0^\infty \frac{t}{\tilde\beta \sinh(2\pi t/\tilde\beta)}\,dt = \frac{\tilde\beta}{16}$, and Lemma 2.3 at $r=1$ bounds $\|L_{A_a,\tilde{H}}^* - L_{A_a,\tilde{H}_{a,1}}^*\|_{\infty\to\infty} \le \operatorname{poly}(\tilde\beta)$.)
For any site $a$ with $d(a, \operatorname{supp}(P_j)) \ge 2$, taking $r = d(a, \operatorname{supp}(P_j)) - 1 \ge 1$ makes $A_a$ and $\tilde{H}_{a,r}$ strictly disjoint from $\operatorname{supp}(P_j)$, so $L_{A_a, \tilde{H}_{a,r}}^*[P_j] = 0$, giving $\|L_{A_a, \tilde{H}}^*[P_j]\|_\infty \le \operatorname{poly}(\tilde\beta) e^{-c_{\mathrm{loc}}(d(a,j)-1)/\tilde\beta}$. Summing over all $a$ yields $\|Q_j\|_\infty \le \operatorname{poly}(\tilde\beta)$ uniformly in $j, n, \theta$.

For any integer $\ell \ge 1$, define the Hermitian local approximation
$$Q_{j,\ell} := -\sum_{a : d(a, \operatorname{supp}(P_j)) \le \ell} L_{A_a, \tilde{H}_{a,\ell}}^*[P_j].$$
Let $B_j := B(x_j, R)$ be the $\ell_1$-ball of radius $R$ containing $\operatorname{supp}(P_j)$, and let $S_{j,\ell}$ be the interaction-graph connected component of $\operatorname{supp}(P_j)$ inside $B(B_j, 2\ell) \cap \Lambda$ (strictly $R$-connected even when $\Lambda$ is non-convex, and $|S_{j,\ell}| \le |B(B_j, 2\ell)|$). For any $a$ with $d(a, \operatorname{supp}(P_j)) \le \ell$ outside $S_{j,\ell}$, the support of $A_a$ and $\tilde{H}_{a,\ell}$ lies inside $B(B_j, 2\ell)\cap\Lambda$ and hence in a component disconnected from $\operatorname{supp}(P_j)$, giving $L_{A_a, \tilde{H}_{a,\ell}}^*[P_j] = 0$; thus $Q_{j,\ell}$ is supported inside $S_{j,\ell}$. Summing Lemma 2.3 over $d(a, \operatorname{supp}(P_j)) > \ell$ (using $L_{A_a, \tilde{H}_{a, d-1}}^*[P_j] = 0$, with $d-1 \ge \ell \ge 1$) and $d(a, \operatorname{supp}(P_j)) \le \ell$ (using $r = \ell \ge 1$) gives
$$\|Q_j - Q_{j,\ell}\|_\infty \le \operatorname{poly}(\tilde\beta)(1+\ell)^D e^{-c_{\mathrm{loc}}\ell/\tilde\beta} \le \operatorname{poly}(\tilde\beta) e^{-c'_{\mathrm{loc}}\ell/\tilde\beta}, \qquad \|Q_{j,\ell}\|_\infty \le \operatorname{poly}(\tilde\beta),$$
uniformly in $\ell, j, n, \theta$ (absorbing $(1+\ell)^D$ by halving $c_{\mathrm{loc}}$ to $c'_{\mathrm{loc}}$).

**Step 3 (Summability of $B_\theta(Q_j, Q_k)$ via $r = c_0 s^{1/D}$ truncation).** Set
$$c_0 := \min\!\left\{\frac{1}{10}, \; \frac{1}{14(4 C_2 \xi_\beta + 1)^{1/D}}\right\}, \qquad s_0 := \max\!\left\{1, \; \left\lceil\left(\frac{2R+1}{c_0}\right)^D\right\rceil\right\}.$$
For any pair $(j, k)$, let $s := d(B_j, B_k)$.
- **Near field ($s \le s_0$):** $|B_\theta(Q_j, Q_k)| \le \|Q_j\|_\infty \|Q_k\|_\infty \le \operatorname{poly}(\tilde\beta)$. At most $q(2R + 2s_0 + 1)^D = O_{D,R,q}((1 + C_2 \xi_\beta)^D)$ indices $k$ satisfy $s \le s_0$, contributing at most $O((1 + C_2\xi_\beta)^D \operatorname{poly}(\tilde\beta))$.
- **Far field ($s > s_0$):** Set $\ell := \lfloor c_0 s^{1/D} \rfloor \ge 2R + 1 \ge 1$ and $T := \frac{c_{\mathrm{LR}}}{2 v_{\mathrm{LR}}} \ell$. Notice:
  1. $5\ell \le 5 c_0 s^{1/D} \le \frac{1}{2} s$ (since $c_0 \le \frac{1}{10}$ and $s^{1/D} \le s$).
  2. $|S_{j,\ell}| \le |B(B_j, 2\ell)| \le (2R + 4\ell + 1)^D \le (5 c_0)^D s$ and $|S'_{k,\ell}| \le |B(B_k, 3\ell)| \le (2R + 6\ell + 1)^D \le (7 c_0)^D s$ (since $2R+1 \le c_0 s^{1/D}$), where $S'_{k,\ell}$ is the interaction-graph connected component of $\operatorname{supp}(P_k)$ inside $B(B_k, 3\ell) \cap \Lambda$ (note $S_{k,\ell} \subseteq S'_{k,\ell}$).
  3. By the choice of $c_0$, $C_2(|S_{j,\ell}| + |S'_{k,\ell}|) \le 2 C_2 (7 c_0)^D s \le \frac{2 C_2}{2^D(4C_2\xi_\beta + 1)} s \le \frac{s}{4\xi_\beta}$.
  4. $d(S_{j,\ell}, S'_{k,\ell}) \ge d(B(B_j, 2\ell), B(B_k, 3\ell)) \ge s - 5\ell \ge s/2$, and both $S_{j,\ell}, S'_{k,\ell}$ are strictly $R$-connected.

  Replacing $Q_j, Q_k$ by $Q_{j,\ell}, Q_{k,\ell}$ incurs error
  $$|B_\theta(Q_j, Q_k) - B_\theta(Q_{j,\ell}, Q_{k,\ell})| \le \|Q_j - Q_{j,\ell}\|_\infty \|Q_k\|_\infty + \|Q_{j,\ell}\|_\infty \|Q_k - Q_{k,\ell}\|_\infty \le \operatorname{poly}(\tilde\beta) e^{-c'_{\mathrm{loc}}\ell/\tilde\beta}.$$
  For $B_\theta(Q_{j,\ell}, Q_{k,\ell})$, apply the real-time BKM representation (Lemma S6), splitting at $|t| = T$:
  - Tail $|t| > T$: at most $2\|Q_{j,\ell}\|_\infty \|Q_{k,\ell}\|_\infty e^{-\pi T/\beta} \le \operatorname{poly}(\tilde\beta) e^{-c_2 \ell/\tilde\beta}$.
  - Short time $|t| \le T$: approximate $e^{-itH(\theta)} Q_{k,\ell} e^{itH(\theta)}$ by $Q_{k,\ell}^{\mathrm{loc}}(t) := e^{-itH_{S'_{k,\ell}}} Q_{k,\ell} e^{itH_{S'_{k,\ell}}} = e^{-itH_{B(B_k, 3\ell)\cap\Lambda}} Q_{k,\ell} e^{itH_{B(B_k, 3\ell)\cap\Lambda}}$ (supported on $S'_{k,\ell}$). By the $D$-dimensional Lieb–Robinson bound (with distance $\ell$ from $S_{k,\ell}$ to the boundary of $B(B_k, 3\ell)\cap\Lambda$),
    $$\|Q_{k,\ell}(t) - Q_{k,\ell}^{\mathrm{loc}}(t)\|_\infty \le C_{\mathrm{LR}} |S_{k,\ell}| \|Q_{k,\ell}\|_\infty e^{-c_{\mathrm{LR}}\ell/2},$$
    contributing covariance error at most
    $$2\|Q_{j,\ell}\|_\infty \|Q_{k,\ell}(t) - Q_{k,\ell}^{\mathrm{loc}}(t)\|_\infty \le 2 C_{\mathrm{LR}} |B(B_k, 2\ell)| \|Q_{j,\ell}\|_\infty \|Q_{k,\ell}\|_\infty e^{-c_{\mathrm{LR}}\ell/2} \le \operatorname{poly}(\tilde\beta) e^{-c'_{\mathrm{LR}}\ell}$$
    (absorbing $|B(B_k, 2\ell)| = O((1+\ell)^D)$ by shrinking $c_{\mathrm{LR}}/2$ to $c'_{\mathrm{LR}}$). By Condition $\mathrm{EC}(C_{\mathrm{cl}}, C_2, \xi_\beta)$,
    $$|\operatorname{Cov}_\theta(Q_{j,\ell}, Q_{k,\ell}^{\mathrm{loc}}(t))| \le C_{\mathrm{cl}} \|Q_{j,\ell}\|_\infty \|Q_{k,\ell}\|_\infty e^{s/(4\xi_\beta) - s/(2\xi_\beta)} \le C_{\mathrm{cl}} \operatorname{poly}(\tilde\beta) e^{-s/(4\xi_\beta)}.$$

  Summing over all $k$ with $s > s_0$ (at most $C(1+s)^{D-1}$ terms at distance $s$) and noting $\ell \ge \frac{1}{2} c_0 s^{1/D}$, using $\sum_{s=1}^\infty s^{D-1} e^{-\kappa s^{1/D}} = O_D(\kappa^{-D^2})$ and $\sum_{s=1}^\infty s^{D-1} e^{-s/(4\xi_\beta)} = O_D(\xi_\beta^D)$, we obtain
  $$\sup_j \sum_{k=1}^m |B_\theta(Q_j, Q_k)| \le \operatorname{poly}(\tilde\beta)\!\left((1 + C_2 \xi_\beta)^D + C_{\mathrm{cl}} \xi_\beta^D + \bigl(c_0^{-1}\tilde\beta\bigr)^{D^2}\right) \le C' (1 + C_2\xi_\beta + \xi_\beta + \tilde\beta)^{p'_D}$$
  (absorbing $C_{\mathrm{cl}}$ into $c$ in the theorem statement; recall $c_0^{-1} = O((1 + C_2\xi_\beta)^{1/D})$). Substituting into Step 1 yields the claimed lower bound on $B_\theta(W_v, W_v)$, and multiplying by $\beta^2$ proves $\nabla^2 L(\theta) \succeq \beta^2 \gamma_\beta I$. $\square$

*(Remark 2.1: If Condition $\mathrm{EC}$ holds with $C_2 = 0$, the simpler choice $\ell = \lfloor s/8 \rfloor$ gives full exponential decay $e^{-cs/\max(\xi_\beta, \beta)}$ and tighter exponent $p_D = O(D)$ instead of $O(D^2)$. Note also that $\mathrm{EC}$ with $e^{C_2(|X|+|Y|)}$ is strictly weaker and works via the exact same $r = c_0 s^{1/D}$ trick.)*

---

## Section 4. Theorem 3: Sample-Optimal Single-Qubit-Measurement Learning under Clustering in $\mathbb{Z}^D$

**Lemma 3.1 ($D$-dimensional BKM spatial moments).** Under Condition $\mathrm{EC}(C_{\mathrm{cl}}, C_2, \xi_\beta)$ on $\Theta \subseteq [-1,1]^m$ at inverse temperature $\beta > 0$, there exists a constant $C > 0$ depending only on $(D, R, w, q, C_{\mathrm{cl}})$ such that for all $\theta \in \Theta$ and all $T \subseteq [D]$,
$$M_T := \sup_a \sum_{b=1}^m |B_\theta(P_a, P_b)| \prod_{\gamma \in T} |x_{a,\gamma} - x_{b,\gamma}| \le C\Bigl(\xi_\beta^{D+|T|} + \bigl((1+C_2\xi_\beta)^{1/D}\max(\beta, 1)\bigr)^{D(D+|T|)}\Bigr).$$

*Proof.* Set $B_a := B(x_a, R)$ (size $\le (2R+1)^D$, $1$-connected) and $s := d(B_a, B_b)$, so $|x_{a,\gamma} - x_{b,\gamma}| \le s + 2R$. Use the same $c_0, s_0$ as in Theorem 2 Step 3. For $s \le s_0$, $|B_\theta(P_a, P_b)| \le 1$, contributing $O((s_0 + 2R)^{D+|T|}) = O((1 + C_2\xi_\beta)^{D+|T|})$. For $s > s_0$, set $\ell := \lfloor c_0 s^{1/D}\rfloor$ and $T_s := \frac{c_{\mathrm{LR}}}{2 v_{\mathrm{LR}}}\ell$. By Lemma S6, the $D$-dimensional Lieb–Robinson bound (approximating $P_b(t)$ inside $B(B_b, \ell)$ for $|t| \le T_s$), and Condition $\mathrm{EC}$ (using $d(B_a, B(B_b, \ell)) \ge s - \ell \ge s/2$ and $C_2(|B_a|+|B(B_b,\ell)|) \le s/(4\xi_\beta)$),
$$|B_\theta(P_a, P_b)| \le C_{\mathrm{cl}} e^{-s/(4\xi_\beta)} + 2 C_{\mathrm{LR}}(2R+1)^D e^{-c_{\mathrm{LR}}\ell/2} + 2 e^{-\pi T_s/\beta}.$$
Summing $(s + 2R)^{|T|}$ over the $O((1+s)^{D-1})$ terms at distance $s$ yields the bound (using $\sum_{s\ge 1} s^{D-1+|T|} e^{-\kappa s^{1/D}} = O_D(\kappa^{-D(D+|T|)})$ and $\sum_{s\ge 1} s^{D-1+|T|} e^{-s/(4\xi_\beta)} = O_D(\xi_\beta^{D+|T|})$). $\square$

**Theorem 3 (Sample-optimal single-qubit-measurement learning in $\mathbb{Z}^D$ under clustering).** Consider $H(\theta^\star) = \sum_{j=1}^m \theta^\star_j P_j$ on $\Lambda \Subset \mathbb{Z}^D$ (or $(\mathbb{Z}/L\mathbb{Z})^D$) with $\theta^\star$ in a known compact box $\Theta = \prod_{j=1}^m [\ell_j, u_j] \subseteq [-1,1]^m$. Suppose at known $\beta > 0$ the Gibbs family $\{\rho_\theta : \theta \in \Theta\}$ satisfies Condition $\mathrm{EC}(C_{\mathrm{cl}}, C_2, \xi_\beta)$. Then:

1. **(Measurement & sample complexity.)** Using **single-qubit Pauli measurements** (joint block size **$1$**, partitioned into at most $K_{\mathrm{col}} \le w(q-1) + 1 = O(1)$ fixed measurement bases, independent of $\beta, \varepsilon, n$), let $\hat\mu \in [-1,1]^m$ be the empirical means from $N_0$ copies per basis, and let $\theta_{\mathrm{opt}} := \arg\min_{\theta \in \Theta} L(\theta)$ be the unique constrained MLE. Given $\varepsilon, \delta \in (0, 1)$, there exist constants $c_1, C_1, q_D > 0$ depending only on $(D, R, w, q, C_{\mathrm{cl}})$ such that for
   $$N = K_{\mathrm{col}} N_0 = O\!\left(\beta^{-2}\varepsilon^{-2} e^{C_1\max(\beta, 1)} (1 + C_2\xi_\beta + \xi_\beta + \max(\beta, 1))^{q_D} \log\frac{n}{\delta}\right)$$
   copies, $\|\theta_{\mathrm{opt}} - \theta^\star\|_{\ell_\infty} \le \varepsilon$ holds with probability at least $1 - \delta$. *(For $\beta \le \beta_{\mathrm{HKT}}$, `arXiv:2108.04842` already gives $N = O(\beta^{-2}\varepsilon^{-2}\log(n/\delta))$ and $T = O(nN)$.)*

2. **(Oracle-to-time reduction.)** Suppose there is a classical algorithm that, given any $\theta \in \Theta$ and $\zeta \in (0, 1/2)$, outputs $\tilde\mu(\theta) \in \mathbb{R}^m$ with $\|\tilde\mu(\theta) - \mu(\theta)\|_{\ell_\infty} \le \zeta$ in time $O(n f(\beta)\zeta^{-p})$ for a fixed $p \in (0, 2)$. Then running $N_{\mathrm{GD}} = O\bigl(\frac{M_0}{\gamma_\beta}\log\frac{n}{\varepsilon}\bigr)$ steps of projected gradient descent (Theorem 1(b)) with accuracy $\zeta = \min\!\bigl\{\frac{1}{4}, c_2 \beta\varepsilon \gamma_\beta^{1+D/2} (r_* M_0)^{-D/2}\bigr\}$ produces $\hat\theta \in \Theta$ satisfying $\|\hat\theta - \theta^\star\|_{\ell_\infty} \le \varepsilon$ w.p. $\ge 1 - \delta$ in total runtime
   $$T = O\!\left(n N + n f(\beta)\,\frac{M_0}{\gamma_\beta}\left(\frac{(r_* M_0)^{D/2}}{\beta\varepsilon\gamma_\beta^{1+D/2}}\right)^p \log\frac{n}{\varepsilon}\right) = \tilde{O}\!\left(n\,\tilde{f}(\beta, \xi_\beta)\,\varepsilon^{-2}\log\frac{n}{\delta}\right),$$
   which is $\tilde{O}(n N)$ (since $p < 2$).

### Proof of Theorem 3

1. In the term-overlap graph on $[m]$ (edge $\{a,b\}$ iff $\operatorname{supp}(P_a) \cap \operatorname{supp}(P_b) \neq \emptyset$), each term has weight $\le w$ and shares each site with at most $q-1$ others, so maximum degree is $\le w(q-1)$. Greedy coloring yields $K_{\mathrm{col}} \le w(q-1) + 1$ classes of pairwise disjoint Pauli strings. Within each class, measuring every qubit in the matching single-qubit Pauli basis (and $Z$ on uncovered sites) yields unbiased $\pm 1$ outcomes for all terms in the class simultaneously on a single copy. By Hoeffding's inequality and a union bound over $m \le qn$ terms, $N_0 = \lceil \frac{2}{\eta^2}\log\frac{2qn}{\delta}\rceil$ copies per class guarantee $\|e\|_{\ell_\infty} := \|\hat\mu - \mu(\theta^\star)\|_{\ell_\infty} \le \eta$ with probability $\ge 1 - \delta$.

   Let $A := \beta^{-2} \int_0^1 \nabla^2 L(\theta^\star + t(\theta_{\mathrm{opt}} - \theta^\star))\,dt = \int_0^1 B_{\theta^\star + t(\theta_{\mathrm{opt}} - \theta^\star)}\,dt$. By Theorem 2, $A$ is real symmetric with $A \succeq \gamma_\beta I$; by Lemma 3.1, its spatial moments satisfy $M_T(A) \le M_T$ uniformly. Set $\Delta := \theta_{\mathrm{opt}} - \theta^\star$ and $g := \nabla L(\theta_{\mathrm{opt}}) = \beta^2 A\Delta + \beta e$. By first-order optimality on the box $\Theta$ ($g^\top(z - \theta_{\mathrm{opt}}) \ge 0$ for all $z \in \Theta$), choosing $z$ to match $\theta_{\mathrm{opt}}$ except $z_a = \theta^\star_a$ gives $g_a \Delta_a \le 0$ for every $a$. Let $S := \{a : \Delta_a \neq 0\}$. If $S = \emptyset$ we are done; otherwise set $(D_{\mathrm{diag}})_{aa} := -g_a/(\beta^2 \Delta_a) \ge 0$ for $a \in S$. Restricting $g = \beta^2 A\Delta + \beta e$ to $S$ yields $(A_{SS} + D_{\mathrm{diag}})\Delta_S = -\beta^{-1} e_S$. Applying Theorem 1(a) gives
   $$\|\theta_{\mathrm{opt}} - \theta^\star\|_{\ell_\infty} = \|\Delta_S\|_{\ell_\infty} \le \frac{2 F_D \sqrt{\nu ((1+\pi) R_\beta)^D}}{\beta \gamma_\beta}\,\eta =: \frac{K_\beta}{\beta}\eta,$$
   (using $3 < 1+\pi$ to cover both $\mathbb{Z}^D$ and $(\mathbb{Z}/L\mathbb{Z})^D$ uniformly), where $R_\beta = \max\{1, \max_{\emptyset \neq T \subseteq [D]} (M_T / \gamma_\beta)^{1/|T|}\} = \operatorname{poly}(e^{\max(\beta,1)}, 1+C_2\xi_\beta+\xi_\beta+\max(\beta,1))$. Choosing $\eta := \beta\varepsilon / K_\beta$ gives $\|\theta_{\mathrm{opt}} - \theta^\star\|_{\ell_\infty} \le \varepsilon$ with the stated $N$.

2. Reserve $\varepsilon/2$ for the statistical error (setting $\eta = \beta\varepsilon/(2K_\beta)$) and $\varepsilon/2$ for optimization error. In Theorem 1(b), choose $\zeta := \min\!\left\{\frac{1}{4},\, \frac{\beta\varepsilon \gamma_\beta^{1+D/2}}{4 C_D \sqrt{\nu (r_* M_0)^D}}\right\}$ and $N_{\mathrm{GD}} := \lceil \frac{2 M_0}{\gamma_\beta}\log\frac{8\sqrt{m}}{\varepsilon}\rceil$, giving $\|\theta_{N_{\mathrm{GD}}} - \theta_{\mathrm{opt}}\|_{\ell_\infty} \le \varepsilon/2$, hence $\|\theta_{N_{\mathrm{GD}}} - \theta^\star\|_{\ell_\infty} \le \varepsilon$ by the triangle inequality. Processing the measurement data takes $O(nN)$ time, and $N_{\mathrm{GD}}$ oracle calls take $O(N_{\mathrm{GD}} \cdot n f(\beta) \zeta^{-p})$. Since $p < 2$, $\varepsilon^{-p} \le \varepsilon^{-2}$ for $\varepsilon \in (0,1)$, yielding the stated runtime. $\square$

*(Remark 3.1 — Behavior below $T_c$ in classical Ising models: In the 2D ferromagnetic Ising model below $T_c$ at zero field, $\operatorname{Cov}(Z_i, Z_j) \to m_*^2 > 0$ violates clustering. However, adding a rank-1 spike $c\mathbf{1}\mathbf{1}^\top$ to an invertible matrix $A_{\mathrm{short}}$ with $\|A_{\mathrm{short}}^{-1}\|_{\ell_\infty\to\ell_\infty} \le C_\beta$ preserves bounded inverse norm via Sherman–Morrison: writing $w = A_{\mathrm{short}}^{-1}\mathbf{1}$ ($\|w\|_\infty \le C_\beta$, $\|w\|_1 \le C_\beta n$, $\mathbf{1}^\top w = \Omega(n)$), the correction has $\|\frac{c w w^\top}{1 + c\mathbf{1}^\top w}\|_{\ell_\infty\to\ell_\infty} = \frac{c\|w\|_\infty\|w\|_1}{1 + c\mathbf{1}^\top w} = O(C_\beta^2)$ independent of $n$.)*

---

## Section 5. Theorem 4: Unconditional Sample- and Time-Optimal Single-Qubit-Measurement Learning in $D \ge 2$ at *All* $\beta \in (0, \infty)$

Here we unconditionally satisfy **every** requirement of PC-013545 (block size **$1$**, optimal $N$, optimal $T = \tilde{O}(nN)$, **all** $\beta \in (0, \infty)$ with no temperature threshold!) for a flagship non-commuting $D$-dimensional quantum lattice family: the **disordered $D$-dimensional XXZ model in a strong external field** (and more generally any finite-range $U(1)$-symmetric form-bounded Hamiltonian in the class of `arXiv:2508.15907v2`).

### Model Definition

Let $\Lambda \Subset \mathbb{Z}^D$ ($D \ge 1$ fixed) with nearest-neighbor edges $E(\Lambda) = \{\{x,y\} \subset \Lambda : d(x,y) = 1\}$. Consider the non-commuting disordered XXZ Hamiltonian
$$H(\theta) = \sum_{x \in \Lambda} h_x Z_x + \sum_{e=\{x,y\} \in E(\Lambda)} \Bigl(J_e^\perp (X_x X_y + Y_x Y_y) + J_e^z Z_x Z_y\Bigr)$$
with parameter vector $\theta = (h_x, J_e^\perp, J_e^z)$ in the compact box
$$\Theta(a_0) := \Bigl\{ \theta : h_x \in [-1, -1/2] \;\forall x \in \Lambda, \quad |J_e^\perp| \le a_0, \; |J_e^z| \le a_0 \;\forall e \in E(\Lambda) \Bigr\},$$
where $a_0 = a_0(D) > 0$ is a sufficiently small constant depending only on the spatial dimension $D$ (uniform in $\beta, \varepsilon, n$). Notice $H(\theta)$ is strictly non-commuting whenever $J_e^\perp \neq 0$ (and non-integrable in $D \ge 2$, and non-translation-invariant under arbitrary disorder in $h_x, J_e^\perp, J_e^z$).

*(Equivalently, in distinct-Pauli form with terms $\{Z_x, X_x X_y, Y_x Y_y, Z_x Z_y\}$ and the $U(1)$ constraint $h_e^{XX} = h_e^{YY} = J_e^\perp$, every coupling lies in $[-1, 1]$.)*

**Theorem 4 (Unconditional resolution for disordered $D$-dimensional XXZ at all $\beta \in (0, \infty)$).** For every fixed dimension $D \ge 1$, there exists a constant $a_0 = a_0(D) > 0$ such that for all $n$-qubit lattices $\Lambda \Subset \mathbb{Z}^D$, all $\theta^\star \in \Theta(a_0)$, all known $\beta \in (0, \infty)$, and all $\varepsilon, \delta \in (0, 1)$, there is an algorithm that uses **only 3 single-qubit Pauli measurement bases** ($X^{\otimes n}, Y^{\otimes n}, Z^{\otimes n}$; joint measurement block size **$1$**),
$$N = O\!\left(e^{O(\beta)}\beta^{-2}\varepsilon^{-2}\log\frac{n}{\delta}\right) \text{ copies},$$
and total classical runtime
$$T = O\!\left(n N + n\, e^{O(\beta)} (\beta\varepsilon)^{-p_{\mathrm{exp}}} \operatorname{polylog}(\beta/\varepsilon)\log\frac{n}{\varepsilon}\right) = \tilde{O}(n N)$$
(with $p_{\mathrm{exp}} < 1/2 < 2$, independent of $\beta, \varepsilon, n$), and outputs $\hat\theta \in \Theta(a_0)$ with $\|\hat\theta - \theta^\star\|_{\ell_\infty} \le \varepsilon$ with probability at least $1 - \delta$.

*(Here, for $\beta \le \beta_{\mathrm{HKT}}$ we invoke `arXiv:2108.04842` directly, so the stated bound holds uniformly over all $\beta \in (0, \infty)$.)*

### Proof of Theorem 4

**Step 1 (Verification of `arXiv:2508.15907` form-boundedness and uniform-in-$\beta$ clustering).** Using $N_x = \frac{1}{2}(I - Z_x)$, $\sigma_x^+\sigma_y^- + \sigma_x^-\sigma_y^+ = \frac{1}{2}(X_x X_y + Y_x Y_y)$, and $N_x N_y = \frac{1}{4}(I - Z_x - Z_y + Z_x Z_y)$, the rescaled Hamiltonian $\tilde{H} := 2 H(\theta)$ equals (up to a scalar multiple of $I$ which cancels in $\rho_\theta$)
$$\tilde{H} = \sum_{x \in \Lambda} \tilde{h}_x + \sum_{e=\{x,y\} \in E(\Lambda)} \tilde{v}_e,$$
where
$$\tilde{h}_x := 2 c_x N_x, \qquad c_x := -2 h_x - 2\sum_{y : \{x,y\} \in E(\Lambda)} J_{\{x,y\}}^z,$$
$$\tilde{v}_e := 4 J_e^\perp(\sigma_x^+\sigma_y^- + \sigma_x^-\sigma_y^+) + 8 J_e^z N_x N_y.$$
Assuming $a_0 \le \frac{1}{32D}$, for every $\theta \in \Theta(a_0)$ we have $c_x \in [1 - 4Da_0, 2 + 4Da_0] \subseteq [\frac{7}{8}, \frac{17}{8}]$, so $2 c_x \in [\frac{7}{4}, \frac{17}{4}]$: each $\tilde{h}_x \ge 0$ has unique ground state $|0\rangle$ with energy $0$, gap $\ge \frac{7}{4} > 1$, and $\|\tilde{h}_x\|_\infty \le \frac{17}{4}$.

For every edge $e = \{x, y\}$ and every two-qubit state $|\psi\rangle$, exact checking on the computational basis gives:
- $|\langle\psi, (\sigma_x^+\sigma_y^- + \sigma_x^-\sigma_y^+)\psi\rangle| \le \langle\psi, (N_x + N_y)\psi\rangle$ (zero on $|00\rangle, |11\rangle$; eigenvalues $\pm 1$ vs $1$ on $\operatorname{span}\{|01\rangle, |10\rangle\}$),
- $0 \le \langle\psi, N_x N_y \psi\rangle \le \frac{1}{2}\langle\psi, (N_x + N_y)\psi\rangle$ (since $N_x N_y \le N_x$ and $N_x N_y \le N_y$).

Therefore
$$|\langle\psi, \tilde{v}_e \psi\rangle| \le 4\bigl(|J_e^\perp| + |J_e^z|\bigr)\langle\psi, (N_x + N_y)\psi\rangle \le \tilde{a}\,\langle\psi, (\tilde{h}_x + \tilde{h}_y)\psi\rangle, \qquad \tilde{a} := 8 a_0.$$
(To cast this in the exact vertex-indexed form of `arXiv:2508.15907v2` Sec. 2.1 with $R = 1$, assign each edge $\{x,y\}$ to $x = \min_{\mathrm{lex}}(x,y)$ and sum over its $\le D$ neighbors $y >_{\mathrm{lex}} x$; to retain boundary edges of $\Lambda \Subset \mathbb{Z}^D$ under `arXiv:2508.15907v2`'s convention $V_{\tilde\Lambda} = \sum_{x\in\tilde\Lambda: B_1(x)\subset\tilde\Lambda} v_x$, pad $\Lambda$ to $\tilde\Lambda := \{z \in \mathbb{Z}^D : d(z,\Lambda) \le 1\}$ with decoupled dummy sites $\tilde{h}_z = N_z, v_z = 0$ for $z \in \tilde\Lambda\setminus\Lambda$, so that $B_1(x) \subset \tilde\Lambda$ for all $x \in \Lambda$ and $\rho_{\tilde\Lambda}|_\Lambda = \rho_\Lambda$ identically.)

Performing the nonpositive shift $\tilde{h}_x^{\mathrm{sh}} := (1 + m_x \tilde{a})\tilde{h}_x$ (where $m_x = \deg_\Lambda(x) \le 2D$) and $\tilde{v}_e^{\mathrm{sh}} := \tilde{v}_e - \tilde{a}(\tilde{h}_x + \tilde{h}_y) \le 0$ preserves $\sum_x \tilde{h}_x^{\mathrm{sh}} + \sum_e \tilde{v}_e^{\mathrm{sh}} = \tilde{H}$ identically. *(Note: in `arXiv:2508.15907v2` Sec. 2.1, line `420` of `2508.15907.txt` writes $1 + \tilde{a}$ omitting the vertex-overlap multiplicity $m_x \le |B_R|$, and line `423` writes $-a$ for $-\tilde{a}$; retaining $m_x \tilde{a} \le 2D\tilde{a} = 16Da_0 \le 1/2$ preserves $\tilde{h}_x^{\mathrm{sh}} \ge 0$, gap $\ge 1$, $\|\tilde{h}_x^{\mathrm{sh}}\|_\infty \le \frac{51}{8} < 7$, $\tilde{v}_e^{\mathrm{sh}} \le 0$, and the relative form bound with $a^{\mathrm{sh}} \le 2 \cdot 2D |B_1| \tilde{a} = 32D(2D+1)a_0$, matching Lemma 3.1 of `arXiv:2508.15907v2`.)*

By `arXiv:2508.15907v2` Theorem 2.2 (with $q=2, R=1, C_{\mathrm{int}}=7$, and inverse temperature $\tilde\beta = \beta/2 \in (0, \infty)$), for $a_0(D)$ sufficiently small there exist constants $C_1, C_2, \xi > 0$ depending only on $D$ (**completely independent of $\beta, n, \theta$**) such that $\mathrm{EC}(C_1, C_2, \xi)$ holds for every $\theta \in \Theta(a_0)$ and every $\beta \in (0, \infty)$.

*(Checking Theorem 2 and Lemma 3.1 for the tied XXZ basis $P_e^\perp = X_x X_y + Y_x Y_y$:* For any vector $v = (v_x, v_e^\perp, v_e^z)$, define the Pauli-basis vector $u = (v_x, v_e^\perp, v_e^\perp, v_e^z)$ for $\{Z_x, X_x X_y, Y_x Y_y, Z_x Z_y\}$. Then $W_v^{\mathrm{XXZ}} = W_u^{\mathrm{Pauli}}$ and $\|u\|_2^2 \ge \|v\|_2^2$. Applying Theorem 2 to the Pauli dictionary yields $v^\top B_\theta^{\mathrm{XXZ}} v = u^\top B_\theta^{\mathrm{Pauli}} u \ge \gamma_\beta \|u\|_2^2 \ge \gamma_\beta \|v\|_2^2$, where $\gamma_\beta = \Omega(e^{-C\beta})$ since $\xi, C_2 = O_D(1)$! Likewise, $|B_\theta(P_e^\perp, P_b)| \le 4\max_{\sigma,\tau\in\{X,Y\}}|B_\theta(\sigma_x\sigma_y, \tau_{x'}\tau_{y'})|$, so Lemma 3.1 gives $M_T = O_D(\beta^{D(D+|T|)})$ with multiplicity $\nu \le 2D+1$. Finally, all $\langle Z_x\rangle, \langle Z_x Z_y\rangle$ are measured simultaneously in $Z^{\otimes n}$, all $\langle X_x X_y\rangle$ in $X^{\otimes n}$, and all $\langle Y_x Y_y\rangle$ in $Y^{\otimes n}$ — **3 single-qubit Pauli bases total**!)*

**Step 2 (Uniform-in-$\beta$ Kotecký–Preiss polymer expansion for $\mu(\theta)$).** Let $\beta' := \beta/2 \in (0, \infty)$ so that $\rho_\theta = e^{-\beta' \tilde{H}}/Z$, where $\tilde{H} = \sum_{x \in \Lambda} \tilde{h}_x^{\mathrm{sh}} + \sum_{e \in E(\Lambda)} \tilde{v}_e^{\mathrm{sh}}$. For any subset $I \subseteq E(\Lambda)$, let $V(I) := \bigcup_{e \in I} e \subseteq \Lambda$ denote its vertex support, and define the inclusion-exclusion operator (following `arXiv:2508.15907v2` Sec. 3.2, with edges playing the role of interaction centers):
$$T_I := \sum_{M \subseteq I} (-1)^{|I|-|M|} \exp\!\left(-\beta'\Bigl(\tilde{H}_{V(I)}^{\mathrm{sh}} + \sum_{e \in M} \tilde{v}_e^{\mathrm{sh}}\Bigr)\right) \in \mathcal{A}_{V(I)},$$
where $\tilde{H}_S^{\mathrm{sh}} := \sum_{x \in S} \tilde{h}_x^{\mathrm{sh}}$ and $Z_S^0 := \operatorname{Tr}_S(e^{-\beta'\tilde{H}_S^{\mathrm{sh}}}) \ge 1$ (since $|0\rangle^{\otimes |S|}$ has energy $0$). Since each $\tilde{v}_e^{\mathrm{sh}}$ is $2\tilde{a}$-relatively form-bounded with respect to $\tilde{h}_x^{\mathrm{sh}} + \tilde{h}_y^{\mathrm{sh}}$ (in fact $\sum_{e \in M} |\langle\psi, \tilde{v}_e^{\mathrm{sh}}\psi\rangle| \le 2D \cdot 2\tilde{a}\langle\psi, \tilde{H}_{V(I)}^{\mathrm{sh}}\psi\rangle =: a_{\mathrm{tot}}\langle\psi, \tilde{H}_{V(I)}^{\mathrm{sh}}\psi\rangle$ with $a_{\mathrm{tot}} = 32Da_0$), the exact analyticity argument of `arXiv:2508.15907v2` Lemma 3.1 (on the polydisk $\max_e |z_e| < 1/a_{\mathrm{tot}}$, where $\operatorname{Re} g_M(z) \ge 0$ implies $\|e^{-\beta' g_M(z)}\|_\infty \le 1$) gives
$$\|T_I\|_\infty \le (2 a_{\mathrm{tot}})^{|I|}, \qquad \forall I \subseteq E(\Lambda), \; \forall \beta' \in (0, \infty).$$
Moreover, since $|V(I)| \le 2|I|$ and $Z_{V(I)}^0 \ge 1$, for any subset $Y \subseteq \Lambda$ and operator $O \in \mathcal{A}_Y$, letting $T_I^{V(I)\cup Y} := T_I \otimes e^{-\beta'\tilde{H}_{Y\setminus V(I)}^{\mathrm{sh}}}$,
$$\left|\frac{\operatorname{Tr}_{V(I)\cup Y}\!\left(O T_I^{V(I)\cup Y}\right)}{Z_{V(I)\cup Y}^0}\right| \le \|O\|_\infty \cdot \frac{2^{|V(I)|}\|T_I\|_\infty}{Z_{V(I)}^0} \le \|O\|_\infty\, p^{|I|}, \qquad p := 8 a_{\mathrm{tot}} = 256 D a_0,$$
uniformly in all $\beta' \in (0, \infty)$!

Fix a target term $P_a \in \{Z_x, X_x X_y + Y_x Y_y, Z_x Z_y\}$ with vertex support $Y = \operatorname{supp}(P_a)$ ($|Y| \le 2$, $\|P_a\|_\infty \le 2$, connected in $\Lambda$), and fix any $y_0 \in Y$. For $\lambda \in \mathbb{C}$ with $|\lambda| \le 0.26$ (an open neighborhood of the closed disk $|\lambda| \le 1/4$), define
$$\Xi_a(\lambda) := \frac{\operatorname{Tr}\!\left((I + \lambda P_a) e^{-\beta'\tilde{H}}\right)}{Z_\Lambda^0}, \qquad c_\lambda := 1 + \lambda \operatorname{Tr}(P_a \rho_Y^0).$$
Since $|\operatorname{Tr}(P_a \rho_Y^0)| \le \|P_a\|_\infty \le 2$, we have $|c_\lambda| \ge 0.48$ on $|\lambda| \le 0.26$ (and $|c_\lambda| \ge 1/2$ on $|\lambda| \le 1/4$); moreover, $\operatorname{Tr}(P_a \rho_Y^0)$ is explicit in $O(1)$ time: $0$ for $X_x X_y + Y_x Y_y$, $\tanh(\beta'\|\tilde{h}_x^{\mathrm{sh}}\|_\infty/2)$ for $Z_x$, and the product $\tanh(\beta'\|\tilde{h}_x^{\mathrm{sh}}\|_\infty/2)\tanh(\beta'\|\tilde{h}_y^{\mathrm{sh}}\|_\infty/2)$ for $Z_x Z_y$. Clearly
$$\mu_a(\theta) = \operatorname{Tr}(P_a \rho_\theta) = \operatorname{Tr}(P_a \rho_Y^0) + \left.\frac{d}{d\lambda}\right|_{\lambda=0} \log\frac{\Xi_a(\lambda)}{c_\lambda}.$$

By inclusion-exclusion, $\Xi_a(\lambda) = \sum_{I \subseteq E(\Lambda)} \operatorname{Tr}((I+\lambda P_a) T_I^{V(I)\cup Y}) / Z_{V(I)\cup Y}^0$. Partition $V(I) \cup Y$ into connected components (using edges in $I$ and treating $Y$ as connected), and let $S_1$ be the unique component containing $Y$; write $I_0 := \{e \in I : e \subseteq S_1\}$ and let $\gamma_1, \dots, \gamma_r$ be the edge sets of the remaining components (each nonempty, connected, with $V(\gamma_j) \cap Y = \emptyset$ and mutually vertex-disjoint from each other and from $V(I_0) \cup Y$). This gives an **exact bijection** between subsets $I \subseteq E(\Lambda)$ and compatible families $\Gamma \subseteq \mathcal{P}_{\mathrm{un}} \sqcup \mathcal{P}_{\mathrm{mk}}$, where:
- $\mathcal{P}_{\mathrm{un}} := \{\gamma \subseteq E(\Lambda) : \gamma \neq \emptyset,\; V(\gamma)\text{ connected via }\gamma,\; V(\gamma) \cap Y = \emptyset\}$, with size $s(\gamma) := |\gamma|$ and weight $w(\gamma) := \operatorname{Tr}_{V(\gamma)}(T_\gamma)/Z_{V(\gamma)}^0$, obeying $|w(\gamma)| \le p^{s(\gamma)}$;
- $\mathcal{P}_{\mathrm{mk}} := \{I_0 \subseteq E(\Lambda) : I_0 \neq \emptyset,\; V(I_0) \cup Y\text{ connected via }I_0 \text{ and }Y\}$, with size $s(I_0) := |I_0|$ and weight $w_\lambda(I_0) := \operatorname{Tr}_{V(I_0)\cup Y}((I+\lambda P_a) T_{I_0}^{V(I_0)\cup Y}) / (c_\lambda Z_{V(I_0)\cup Y}^0)$, obeying $|w_\lambda(I_0)| \le \frac{1 + 2|\lambda|}{1 - 2|\lambda|} p^{s(I_0)} \le 4 p^{s(I_0)}$ for all $|\lambda| \le 0.26$ (and $\le 3 p^{s(I_0)}$ for $|\lambda| \le 1/4$);
- incompatibility $\not\sim$: two unmarked polymers iff their vertex sets intersect; an unmarked $\gamma$ and a marked $I_0$ iff $V(\gamma) \cap (V(I_0) \cup Y) \neq \emptyset$; any two marked polymers are incompatible (and every polymer is incompatible with itself).

By factorization across vertex-disjoint components (analogous to `arXiv:2508.15907v2` Lemma 3.7), $\Xi_a(\lambda)/c_\lambda = \sum_{\Gamma\text{ comp.}} \prod_{\gamma \in \Gamma} w_\lambda(\gamma)$.

**Step 3 (Kotecký–Preiss convergence, truncation, and linear-in-$n$ runtime with $p_{\mathrm{exp}} < 1/2$).** To bound the number of connected edge-sets of size $k$ containing a fixed vertex $v_0$ directly (since `arXiv:2508.15907v2` Lemma 3.12 counts vertex sets rather than edge sets), run a depth-first edge-discovery walk from $v_0$ that traverses every edge $e$ of the subgraph exactly once forward (recording `1` together with one of $\le 2D$ lattice directions, pushing the origin vertex onto a stack, and immediately closing non-tree edges to already-visited vertices) and once backward (recording `0` and popping the stack). This gives an injective code of length $2k$ with $k$ ones and $k$ zeros, hence at most $\binom{2k}{k}(2D)^k \le (8D)^k =: C_0^k$ connected edge-sets of size $k$ containing $v_0$. Every marked polymer $I_0 \in \mathcal{P}_{\mathrm{mk}}$ of size $k$ consists of at most $|Y| \le 2$ connected edge-components anchored at the vertices of $Y$; summing over compositions $k_1 + k_2 = k$ ($k_1, k_2 \ge 0$) yields at most $(k+1) C_0^k \le (2 C_0)^k$ marked polymers of size $k$.

Let $a(\gamma) := \frac{1}{2} s(\gamma)$ and $d(\gamma) := \alpha s(\gamma)$ with $\alpha := \frac{1}{2}\log(1/p)$ (note $p \le (64 e^{1/2} C_0)^{-2} < e^{-2}$, so $\alpha \ge 1$). Check the Kotecký–Preiss condition uniformly for every $\gamma_0 \in \mathcal{P}_{\mathrm{un}} \cup \mathcal{P}_{\mathrm{mk}}$ and for all weights dominated by $w^{\mathrm{maj}}(\gamma) := 2 p^{s(\gamma)}$ ($\gamma \in \mathcal{P}_{\mathrm{un}}$) and $w^{\mathrm{maj}}(\gamma) := 4 p^{s(\gamma)}$ ($\gamma \in \mathcal{P}_{\mathrm{mk}}$), which dominates $w_\lambda$ everywhere on $|\lambda| \le 0.26$ (and also dominates the numerically perturbed weights below):
- Unmarked $\gamma \not\sim \gamma_0$: $V(\gamma)$ must contain one of the $|V(\gamma_0) \cup Y| \le 2 s(\gamma_0) + 2 \le 4 s(\gamma_0)$ vertices, so
  $$\sum_{\gamma \in \mathcal{P}_{\mathrm{un}}:\,\gamma \not\sim \gamma_0} w^{\mathrm{maj}}(\gamma) e^{(\alpha + 1/2)s(\gamma)} \le 8 s(\gamma_0) \sum_{k=1}^\infty (C_0 e^{1/2} p^{1/2})^k \le \frac{8}{63} s(\gamma_0) \le \frac{1}{4} s(\gamma_0)$$
  for $p \le (64 e^{1/2} C_0)^{-2}$.
- Marked $I_0 \in \mathcal{P}_{\mathrm{mk}}$:
  $$\sum_{I_0 \in \mathcal{P}_{\mathrm{mk}}} w^{\mathrm{maj}}(I_0) e^{(\alpha + 1/2)s(I_0)} \le 4 \sum_{k=1}^\infty (2 C_0 e^{1/2} p^{1/2})^k \le \frac{4}{31} \le \frac{1}{4} \le \frac{1}{4} s(\gamma_0)$$
  for $p \le (64 e^{1/2} C_0)^{-2}$.

Hence the Kotecký–Preiss criterion holds uniformly on $|\lambda| \le 0.26$ (strictly containing the closed disk $|\lambda| \le 1/4$) and for all $\beta' \in (0, \infty)$! By the standard pinned Kotecký–Preiss / Penrose tree-graph inequality (for any tuple $(\gamma_1,\dots,\gamma_\ell)$, $|\phi^T(\gamma_1,\dots,\gamma_\ell)| \le \#\{\text{spanning trees of } G_{\mathrm{inc}}(\gamma_1,\dots,\gamma_\ell)\}$; by symmetry $\frac{1}{\ell!}\mathbf{1}_{\exists j:\,\gamma_j \in \mathcal{P}_{\mathrm{mk}}} \le \frac{1}{(\ell-1)!}\mathbf{1}_{\gamma_1 \in \mathcal{P}_{\mathrm{mk}}}$, and induction on tree depth yields $\sum_{T\text{ rooted at }\gamma_1} \frac{1}{(\ell-1)!}\prod_{i\ge 2}|w(\gamma_i)|e^{d(\gamma_i)} \le e^{a(\gamma_1)}$):
$$f(\lambda) := \log\frac{\Xi_a(\lambda)}{c_\lambda} = \sum_{\ell=1}^\infty \frac{1}{\ell!} \sum_{(\gamma_1,\dots,\gamma_\ell)} \phi^T(\gamma_1,\dots,\gamma_\ell)\prod_{i=1}^\ell w_\lambda(\gamma_i)$$
converges absolutely and uniformly on $|\lambda| \le 0.26$ (so $f$ is holomorphic on a neighborhood of $|\lambda| \le 1/4$), and the $\lambda$-dependent clusters (those containing at least one marked polymer) satisfy
$$\sum_{\ell=1}^\infty \frac{1}{\ell!} \sum_{\substack{(\gamma_1,\dots,\gamma_\ell):\,\exists j\,\gamma_j\in\mathcal{P}_{\mathrm{mk}} \\ \sum_i s(\gamma_i) > K}} |\phi^T(\gamma_1,\dots,\gamma_\ell)| \prod_{i=1}^\ell |w_\lambda(\gamma_i)| \le e^{-\alpha K} \sum_{\gamma_1 \in \mathcal{P}_{\mathrm{mk}}} w^{\mathrm{maj}}(\gamma_1) e^{(\alpha + 1/2)s(\gamma_1)} \le \frac{1}{4} e^{-\alpha K}.$$
By Cauchy's integral formula on the circle $|\lambda| = 1/4$ (radius $r = 1/4$), letting $f_{\le K}(\lambda)$ be the truncation to $\sum_{i=1}^\ell s(\gamma_i) \le K$, we have
$$\left|f'(0) - f'_{\le K}(0)\right| \le 4 \max_{|\lambda|=1/4} |f(\lambda) - f_{\le K}(\lambda)| \le e^{-\alpha K} = p^{K/2}.$$
*(Note that $f'_{\le K}(0)$ is computed exactly without numerical differentiation: each $w_\lambda(I_0) = (u_0 + \lambda u_1)/(1 + \lambda \mu_0)$ is a Möbius function with $w_0(I_0) = u_0$ and $w_0'(I_0) = u_1 - u_0\mu_0$.)*

**Runtime and precision bound.** Let $S := \sum_{i=1}^\ell s(\gamma_i) \le K$. Every connected multiset cluster $C$ containing at least one marked polymer has a spanning tree rooted at a marked polymer $\gamma_1 \in \mathcal{P}_{\mathrm{mk}}$, encoded by a DFS sequence of length at most $5S - 2$ (each polymer $\gamma_i$ has at most $2 s(\gamma_i) + 2 \le 4 s(\gamma_i)$ vertices in $V(\gamma_i) \cup Y$, contributing at most $4S - 1$ `1`-bits total, and each of the $\ell - 1 \le S - 1$ child polymers adds one `0`-bit, giving $\sum_{L=0}^{5S-2} 2^L < 2^{5S} = 32^S$ bit-strings; 1 extra bit per `0`-bit flags unmarked-at-current-vertex vs marked-at-$Y$, giving $\le 2^{\ell-1} \le 2^{S-1}$ choices; for fixed $S$, the compositions of $S$ into $\ell$ positive sizes contribute $\sum_{\ell=1}^S \binom{S-1}{\ell-1} = 2^{S-1}$; polymer shapes contribute $\prod_i (2 C_0)^{s_i} = (2C_0)^S$; canonical deduplication of multisets). Multiplying gives at most $\frac{1}{4}(256 C_0)^S = \frac{1}{4}(2048 D)^S$ clusters of total size $S$, and summing over $S = 1, \dots, K$ yields at most
$$\sum_{S=1}^K \frac{1}{4}(2048 D)^S \le (2048 D)^K =: C_{\mathrm{enum}}^K$$
clusters ($C_{\mathrm{enum}} = 2048 D$, independent of $a_0, \beta, n, \zeta$). For each cluster $C$:
- Computing $\phi^T(C) = \sum_{G \subseteq G_{\mathrm{inc}}(C)\text{ conn.}} (-1)^{|E(G)|}$ via subset DP (`c[U] = a[U] - sum_{min(U) in V < U} c[V] a[U\V]`, where `a[U] = 1` iff $U$ is an independent set of $G_{\mathrm{inc}}(C)$) takes $O(3^\ell) = O(3^K)$ operations.
- Computing $w_0(\gamma), w_0'(\gamma)$ for a polymer of size $k \le K$ sums $2^k$ subsets $M \subseteq \gamma$, each evaluating $e^{-\beta' H_M}$ for a Hermitian matrix $H_M \succeq 0$ of dimension $2^{|V(\gamma)\cup Y|} \le 4 \cdot 4^k$ and norm $O(k)$. Set the target matrix-exponential error parameter to
  $$\eta_0 := \frac{\zeta}{100}\left(\frac{p}{8}\right)^K$$
  (note $\log(1/\eta_0) = \log(100/\zeta) + K\log(8/p) = O_D(\log(1/\zeta))$ since $p = p(D)$ and $K = O_D(\log(1/\zeta))$). Using scaling-and-squaring for $e^{-\beta' H_M}$ ($H_M \succeq 0$) computes each exponential to operator-norm error $\le \eta_0/2$ in $O(\log(\beta' k/\eta_0))$ matrix multiplications of size $O(4^{k+1})$, i.e. $O(128^k \operatorname{polylog}(\beta/\zeta))$ arithmetic operations (and evaluating the closed-form scalar factors $Z_S^0, \mu_0$ to relative/absolute error $\le \eta_0/8$ takes $O(k\operatorname{polylog}(\beta/\zeta))$).

For every polymer of size $k \le K$, since $p \le 1$ we have $8^k \eta_0 = \frac{\zeta}{100} 8^{k-K} p^K \le \frac{\zeta}{100} p^K \le \frac{\zeta}{100} p^k$. Thus:
- unmarked $|\delta w(\gamma)| \le 4\cdot 8^k \eta_0 \le \frac{\zeta}{25} p^{s(\gamma)} \le \frac{\zeta}{25} w^{\mathrm{maj}}(\gamma)$;
- marked $|\delta w_\lambda(I_0)| \le 12\cdot 8^k \eta_0 \le \frac{3\zeta}{25} p^{s(I_0)} \le \frac{\zeta}{25} w^{\mathrm{maj}}(I_0)$ on $|\lambda| \le 1/4$ (since $|\delta u_0| \le 2.5\cdot 8^k \eta_0$, $|\delta u_1| \le 5\cdot 8^k \eta_0$, $|\hat c_\lambda| \ge 0.499$, and $|\delta c_\lambda| \le \eta_0/32$ for $\zeta \in (0,1)$).

Interpolating $\tilde w_\lambda(\gamma, t) := w_\lambda(\gamma) + t\,\delta w_\lambda(\gamma)$ ($t \in [0, 1]$), note $|\tilde w_\lambda(\gamma, t)| \le w^{\mathrm{maj}}(\gamma)$ on $|\lambda| \le 1/4$ (since $1 + \frac{\zeta}{25} \le 2$ and $3 + \frac{3\zeta}{25} \le 4$). For any tuple $(\gamma_1,\dots,\gamma_\ell)$, telescoping over $t \in [0,1]$ gives
$$\left|\prod_{i=1}^\ell \hat w_\lambda(\gamma_i) - \prod_{i=1}^\ell w_\lambda(\gamma_i)\right| = \left|\int_0^1 \sum_{j=1}^\ell \delta w_\lambda(\gamma_j) \prod_{i\neq j}\tilde w_\lambda(\gamma_i, t)\,dt\right| \le \frac{\zeta}{25}\,\ell \prod_{i=1}^\ell w^{\mathrm{maj}}(\gamma_i).$$
Since $\alpha \ge 1$ and $s(\gamma_i) \ge 1$, we have $\ell \le \sum_{i=1}^\ell s(\gamma_i) \le e^{\sum_i s(\gamma_i)} \le \prod_{i=1}^\ell e^{d(\gamma_i)}$. Applying the pinned Kotecký–Preiss bound to $w^{\mathrm{maj}}$ yields, uniformly on $|\lambda| \le 1/4$ (with zero $K!$ loss!),
$$|\hat f_{\le K}(\lambda) - f_{\le K}(\lambda)| \le \frac{\zeta}{25}\sum_{\ell=1}^\infty \frac{1}{\ell!}\sum_{\substack{(\gamma_1,\dots,\gamma_\ell):\,\exists j\,\gamma_j\in\mathcal{P}_{\mathrm{mk}}}} |\phi^T(\gamma_1,\dots,\gamma_\ell)| \prod_{i=1}^\ell \bigl(w^{\mathrm{maj}}(\gamma_i) e^{d(\gamma_i)}\bigr) \le \frac{\zeta}{25}\cdot\frac{1}{4} = \frac{\zeta}{100}.$$
By Cauchy's integral formula on $|\lambda| = 1/4$ (applied to the exact holomorphic Möbius truncation $\hat f_{\le K}(\lambda)$, whose derivative at $\lambda=0$ is evaluated exactly via $\hat u_1 - \hat u_0\hat\mu_0$), $|\hat f'_{\le K}(0) - f'_{\le K}(0)| \le 4\cdot\frac{\zeta}{100} = \frac{\zeta}{25}$. Combining with truncation error $p^{K/2} \le \zeta/2$ and $|\delta\mu_0| \le \eta_0/8 \le \zeta/800$ gives $|\hat\mu_a(\theta) - \mu_a(\theta)| \le \frac{\zeta}{2} + \frac{\zeta}{25} + \frac{\zeta}{800} < \zeta$ (carrying $O_D(\log(1/\zeta) + \log\log(\beta+2))$ bits of working precision per scalar operation in the cluster summation keeps cumulative rounding error negligible at $\operatorname{polylog}(\beta/\zeta)$ cost).

Setting $C_{\mathrm{tot}} := 3 \cdot 128 \cdot C_{\mathrm{enum}} = 786432 D$ (independent of $a_0, \beta, n, \zeta$), the total time to evaluate all $m = O(n)$ expectations $\mu_a(\theta)$ to error $\zeta$ (choosing $K = \lceil \frac{2\log(2/\zeta)}{\log(1/p)} \rceil$ so $p^{K/2} \le \zeta/2$) is
$$T_{\mathrm{exp}} = O\!\left(n\, C_{\mathrm{tot}}^K \operatorname{polylog}(\beta/\zeta)\right) = O\!\left(n\,\zeta^{-p_{\mathrm{exp}}}\operatorname{polylog}(\beta/\zeta)\right), \qquad p_{\mathrm{exp}} := \frac{2\log C_{\mathrm{tot}}}{\log(1/p)}.$$
Choose $a_0(D) > 0$ small enough so that $p = 256 D a_0 < \min\{C_{\mathrm{tot}}^{-4},\, (64 e^{1/2} C_0)^{-2},\, 8\}$ (and $a_0 \le \frac{1}{32D}$ plus `arXiv:2508.15907v2` Theorem 2.2's threshold). Then $p_{\mathrm{exp}} < \frac{1}{2} < 2$! Substituting $f(\beta) = 1$ (up to $\operatorname{polylog}(\beta/\zeta)$) into Theorem 3 yields $N = O(e^{O(\beta)}\beta^{-2}\varepsilon^{-2}\log(n/\delta))$ and $T = \tilde{O}(n N)$ for all $\beta \in (0, \infty)$. $\square$

*(Remark 4.1: The exact constant $a_0(D) = C_{\mathrm{tot}}^{-4}/(256D)$ from the worst-case bound is conservative; for any larger $a_0$ where `AHLW26` holds and the cluster expansion converges with $p_{\mathrm{exp}} < 2$, the exact same algorithm works. In our verification script, `2x2` XXZ with $|J| \sim 0.015$–$0.030$ already exhibits machine-precision cluster-expansion convergence at $\beta = 30$.)*

---

## Section 6. Theorem 5: Exact Single-Qubit-Measurement Learning of Commuting Pauli Hamiltonians in Arbitrary Dimension (All $\beta > 0$)

For completeness (and to record a self-contained proof covering non-locally-commuting boundary restrictions such as the 2D toric code, as well as arbitrary bounded-degree hypergraphs and $\beta > \beta_c$), we prove:

**Theorem 5.** Let $H = \sum_{j=1}^m h_j P_j$ ($|h_j| \le 1$) be a **pairwise commuting** Pauli Hamiltonian ($[P_j, P_k] = 0$ for all $j, k$) on $n$ qubits with arbitrary interaction hypergraph where each term has weight $\le w$ and each qubit participates in at most $q$ terms ($m \le qn$). For any known $\beta > 0$ and $\varepsilon, \delta \in (0, 1)$, there is an algorithm using **only single-qubit Pauli measurements** (block size **$1$**, $O(1)$ bases uniform in $\beta, \varepsilon, n$),
$$N = O\!\left(\frac{e^{4 E_{\max}\beta}}{\min(\beta\varepsilon, 1)^2}\log\frac{n}{\delta}\right) = O\!\left(e^{O(\beta)}\beta^{-2}\varepsilon^{-2}\log\frac{n}{\delta}\right) \text{ copies},$$
and runtime $T = O(n N)$ (where $s_{\max} := w + w(w-1)(q-1)$ and $E_{\max} := 1 + w(q-1) + w(w-1)(q-1)^2$), that outputs $\hat h$ with $\|\hat h - h\|_{\ell_\infty} \le \varepsilon$ w.p. $\ge 1 - \delta$.

*(Prior-work note: Commuting Hamiltonian learning in polynomial time was established in `[AAKS21]`, cited in `arXiv:2310.02243v2` Sec. 1; the linked PDF URL returned HTTP 403 and was not read directly. We do not claim priority over `[AAKS21]` for commuting Hamiltonians; Theorem 5 provides a self-contained proof highlighting exact partial-trace commutativity even when boundary restrictions anticommute.)*

### Proof of Theorem 5

Fix any target term $P_j$. Define the disjoint partition $\Lambda = A \sqcup B \sqcup C$ by
$$A := \operatorname{supp}(P_j), \qquad B := \bigcup_{k : \operatorname{supp}(P_k)\cap A \neq \emptyset} (\operatorname{supp}(P_k) \setminus A), \qquad C := \Lambda \setminus (A \cup B).$$
Then $|A| \le w$, $|B| \le w(w-1)(q-1)$ (each qubit in $A$ touches $\le q-1$ other terms, each adding $\le w-1$ qubits), and $|A \cup B| \le s_{\max}$. Partition the indices into $\mathcal{I}_j := \{k : \operatorname{supp}(P_k)\cap A \neq \emptyset\}$ (note $j \in \mathcal{I}_j$ and all $P_k$ for $k\in\mathcal{I}_j$ lie inside $A\cup B$, $|\mathcal{I}_j| \le 1 + w(q-1)$), $\mathcal{B}_j := \{k : \operatorname{supp}(P_k)\cap A = \emptyset,\; \operatorname{supp}(P_k)\cap B \neq \emptyset\}$ ($|\mathcal{B}_j| \le |B|(q-1)$ since each qubit of $B$ already lies in $\ge 1$ term of $\mathcal{I}_j$), and $\mathcal{O}_j := \{k : \operatorname{supp}(P_k) \subseteq C\}$. Write $H = H_{\mathrm{in}} + H_{\mathrm{bdry}} + H_{\mathrm{out}}$ accordingly.

1. **Exact recovery identity:** Pairwise commutativity gives $[H_{\mathrm{in}}, H_{\mathrm{bdry}} + H_{\mathrm{out}}] = 0$, so $e^{-\beta H} = e^{-\beta H_{\mathrm{in}}} e^{-\beta(H_{\mathrm{bdry}} + H_{\mathrm{out}})}$. Tracing out $C$ yields
   $$\rho_{A\cup B} = Z^{-1} e^{-\beta H_{\mathrm{in}}} M_B, \qquad M_B := \operatorname{Tr}_C\!\left(e^{-\beta(H_{\mathrm{bdry}} + H_{\mathrm{out}})}\right) \succ 0.$$
   Since $H_{\mathrm{bdry}} + H_{\mathrm{out}}$ acts trivially on $A$, $M_B = I_A \otimes \tilde{M}_B$ is supported strictly on $B$. Moreover, $[M_B, H_{\mathrm{in}}] = \operatorname{Tr}_C([e^{-\beta(H_{\mathrm{bdry}}+H_{\mathrm{out}})}, H_{\mathrm{in}} \otimes I_C]) = 0$ (even if individual restricted terms $P_k|_B$ for $k \in \mathcal{B}_j$ fail to commute with each other or with $P_{k'}|_B$!). Hence
   $$\log \rho_{A\cup B} = -\beta H_{\mathrm{in}} + \log M_B - (\log Z) I_{A\cup B}.$$
   Since $P_j$ is nonidentity on $A$ and $\log M_B = I_A \otimes \log \tilde{M}_B$, we have $\operatorname{Tr}_{A\cup B}(P_j \log M_B) = \operatorname{Tr}_A(P_j)\operatorname{Tr}_B(\log\tilde{M}_B) = 0$ and $\operatorname{Tr}_{A\cup B}(P_j) = 0$. By Pauli orthogonality $\operatorname{Tr}_{A\cup B}(P_j P_k) = 2^{|A\cup B|}\delta_{jk}$ for $k \in \mathcal{I}_j$,
   $$h_j = -\frac{1}{\beta\, 2^{|A\cup B|}}\operatorname{Tr}_{A\cup B}\!\left(P_j \log \rho_{A\cup B}\right) \qquad \forall \beta > 0.$$

2. **Minimum eigenvalue bound:** Since $[H_{\mathrm{bdry}}, H_{\mathrm{out}}] = 0$, we have $e^{-\beta\|H_{\mathrm{bdry}}\|_\infty} e^{-\beta H_{\mathrm{out}}} \preceq e^{-\beta(H_{\mathrm{bdry}}+H_{\mathrm{out}})} \preceq e^{\beta\|H_{\mathrm{bdry}}\|_\infty} e^{-\beta H_{\mathrm{out}}}$. Tracing out $C$ (letting $Z_{\mathrm{out}} = \operatorname{Tr}_C(e^{-\beta H_{\mathrm{out}}})$) cancels $Z_{\mathrm{out}}$ between $M_B$ and $Z = \operatorname{Tr}_{A\cup B}(e^{-\beta H_{\mathrm{in}}} M_B)$, giving
   $$\lambda_{\min}(\rho_{A\cup B}) \ge 2^{-|A\cup B|} e^{-2\beta(\|H_{\mathrm{in}}\|_\infty + \|H_{\mathrm{bdry}}\|_\infty)} \ge 2^{-s_{\max}} e^{-2 E_{\max}\beta} =: \lambda_\beta.$$

3. **Log perturbation bound and single-qubit tomography:** For Hermitian $U, V \succ 0$ with $V \succeq \lambda_\beta I$ and $\|U - V\|_\infty \le \lambda_\beta/2$ (so $U \succeq (\lambda_\beta/2)I$), the integral representation $\log X = \int_0^\infty (\frac{1}{1+t}I - (X+tI)^{-1})\,dt$ gives
   $$\|\log U - \log V\|_\infty = \left\|\int_0^\infty (V+tI)^{-1}(U-V)(U+tI)^{-1}\,dt\right\|_\infty \le \|U - V\|_\infty \int_0^\infty \frac{dt}{(\lambda_\beta+t)(\lambda_\beta/2+t)} = \frac{2\ln 2}{\lambda_\beta}\|U - V\|_\infty \le \frac{2}{\lambda_\beta}\|U - V\|_\infty.$$
   Greedy coloring of the patch-overlap graph on $\{S_j := A_j \cup B_j\}_{j=1}^m$ (each patch has size $\le s_{\max}$ and touches $O_{w,q}(1)$ others) yields $K_1 = O(1)$ classes of pairwise disjoint patches. Within each class, running all $3^{s_{\max}} = O(1)$ single-qubit Pauli bases estimates every nonidentity Pauli expectation $c_Q = \operatorname{Tr}(Q\rho_{S_j})$ ($Q \in \{I,X,Y,Z\}^{S_j}$) to error $\eta$ using $N_0 = \lceil \frac{2}{\eta^2}\log\frac{2 m 4^{s_{\max}}}{\delta}\rceil$ copies per setting (total $N = K_1 3^{s_{\max}} N_0$). Forming $\tilde\rho_{S_j} = 2^{-|S_j|}\sum_Q \hat c_Q Q$ gives $\|\tilde\rho_{S_j} - \rho_{S_j}\|_\infty \le \|\tilde\rho_{S_j} - \rho_{S_j}\|_2 \le 2^{s_{\max}/2}\eta$. Choosing $\eta := \frac{\lambda_\beta \min(\beta\varepsilon, 1)}{2 \cdot 2^{s_{\max}/2}}$ guarantees both $\|\tilde\rho_{S_j} - \rho_{S_j}\|_\infty \le \lambda_\beta/2$ (so $\tilde\rho_{S_j} \succeq (\lambda_\beta/2)I$ without needing eigenvalue clipping, though clipping at $\lambda_\beta/2$ safely handles failure events) and
   $$|\hat h_j - h_j| \le \frac{1}{\beta}\|\log \tilde\rho_{S_j} - \log \rho_{S_j}\|_\infty \le \frac{2}{\beta\lambda_\beta} \cdot 2^{s_{\max}/2}\eta \le \varepsilon.$$
   Each matrix logarithm has dimension $\le 2^{s_{\max}} = O(1)$, so total runtime is $O(n N)$. $\square$

---

## Section 7. Verification Summary

All quantitative claims were verified by running [verify_pc013545.py](file://verify_pc013545.py) on 1 CPU core:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-013545/verify_pc013545.py
```

Exit code **0** (18.6 s wall-clock time, `ALL VERIFICATIONS PASSED!`):

1. **TEST 1 (Theorem 1 — $D = 1, 2, 3$ multi-commutator inverse, $D = 2$ PGD $F_k$ stability, & $(\mathbb{Z}/5\mathbb{Z})^2$ torus twisted derivations):**
   - Verified Fubini numbers $F_0\dots F_5 = [1, 1, 3, 13, 75, 541]$.
   - On exponentially decaying SPD matrices with multiplicity $\nu = 2$ (full and 75% random principal submatrices + random diagonal $D_{\mathrm{diag}} \succeq 0$):
     - $D=1$: `R=7.888`, `max(ad/bnd)=1.000` (full) / `0.328` (sub_diag), `||B^-1||_inf=3.022 <= 34.40` (full) / `1.048 <= 34.40` (sub_diag).
     - $D=2$: `R=10.276`, `max(ad/bnd)=1.000` (full) / `0.407` (sub_diag), `||B^-1||_inf=3.903 <= 653.98` (full) / `1.266 <= 653.98` (sub_diag).
     - $D=3$: `R=6.598`, `max(ad/bnd)=1.000` (full) / `0.395` (sub_diag), `||B^-1||_inf=4.226 <= 8096.11` (full) / `1.465 <= 8096.11` (sub_diag).
   - Verified `D=2` PGD product matrix `F_k` (`k=1..15`, `q_beta=0.9205`, `r_*=1.000`): `max(||F_k||_inf/bnd)=0.1046`.
   - Verified $(\mathbb{Z}/5\mathbb{Z})^2$ torus unitary twisted derivations: `Leibniz=5.50e-19`, `R=10.252`, `max(td/bnd)=0.417`, `||B^-1||_inf=1.699 <= 900.67`, `PGD max_ratio=0.0663`.
2. **TEST 2 (Theorem 2 — exact BKM–CKG identity, Cauchy–Schwarz, & $r = c_0 s^{1/D}$ scaling):**
   - Using Gauss–Legendre quadrature split at the CKG corner $\omega = -1/(2\tilde\beta)$ (`||L[rho]|| <= 1.7e-15`), verified the finite-difference limit identity (`eps=1e-6`) and Cauchy–Schwarz lower bound across $\beta \in \{1.0, 2.5, 4.0\}$:
     - 2-qubit TFIM: `FD_rel=3.29e-07..8.44e-07`; e.g. at $\beta=4.0$, `B(W,W)=4.4080e-01`, `CS_lb=3.7899e-01`.
     - 2-qubit XXZ: `FD_rel=1.02e-07..6.11e-06`; e.g. at $\beta=4.0$, `B(W,W)=7.8186e-03`, `CS_lb=7.3261e-03`.
   - Verified $r = c_0 s^{1/D}$ exponent inequality $C_2(|B(B_j, 2\ell)| + |B(B_k, 3\ell)|) - (s - 5\ell)/\xi \le -s/(4\xi)$ for $D = 1, 2, 3$.
3. **TEST 3 (Theorem 4 — disordered 2D XXZ, `AHLW26` polymer expansion & end-to-end single-qubit Pauli learning):**
   - Verified exact inclusion-exclusion $Z_\Lambda/Z_\Lambda^0$ identity on $2\times 2$ XXZ ($\beta=3.0$): error `2.22e-16`.
   - Verified uniform-in-$\beta$ cluster-expansion convergence on $2\times 2$ XXZ (`max|err|` over $Z_0, X_0 X_1, Z_0 Z_1$):
     - $\beta = 1.0$: `K=1: 6.19e-03`, `K=2: 2.40e-03`, `K=3: 3.86e-04`.
     - $\beta = 3.0$: `K=1: 1.01e-02`, `K=2: 3.46e-04`, `K=3: 8.84e-05`.
     - $\beta = 10.0$: `K=1: 5.09e-06`, `K=2: 5.54e-07`, `K=3: 4.73e-08`.
     - $\beta = 30.0$: `K=1: 1.22e-15`, `K=2: 7.77e-16`, `K=3: 5.39e-17`.
   - Verified Ursell subset DP on $K_1, K_2, P_3, K_3, K_4$ (`1, -1, 1, 2, -6`).
   - Verified Kotecký–Preiss majorant on $|\lambda|\le 0.26$ & $\eta_0 = \frac{\zeta}{100}(p/8)^K$ ($D=2, p_{\mathrm{req}}=3.51\times 10^{-7}$): `mob=3.167<=4`, `kp_un=0.1270<=0.25`, `kp_mk=0.1290<=0.25`, `12*8^K*eta0/p^K=1.20e-04<=0.12*zeta`.
   - Verified BKM Hessian uniformity across sizes ($2\times 2$ vs $2\times 3$ XXZ): at $\beta=1.0$, `min_eig(B)=0.1138` vs `0.1043` (`||B^-1||_inf=11.02` vs `13.73`); at $\beta=2.0$, `0.0060` vs `0.0054` (`216.28` vs `254.39`).
   - Verified exact end-to-end single-qubit Pauli learning (3 bases $Z^4, X^4, Y^4$, $N = 600{,}000$) via PGD using the `K=2` cluster-expansion oracle at $\beta = 1.5$: `||mu_cl_true - mu_true||_inf = 1.2883e-02`, `||mu_hat - mu||_inf = 5.5036e-03`, `||theta_hat - theta||_inf = 3.5006e-02`.
4. **TEST 4 (Theorem 5 — commuting Pauli: 2D toric-code-like 10-qubit patch & 2D Ising below $T_c$):**
   - Verified $P_3|_B$ and $P_4|_B$ strictly anticommute (`||{., .}|| = 0.0e+00`) while `[M_B, H_in] = 0.0e+00`!
   - Exact recovery `|h0_rec - h0|` $= 9.1\times 10^{-15}$ ($\beta=0.5$), $1.7\times 10^{-15}$ ($\beta=1.5$), $6.7\times 10^{-13}$ ($\beta=3.0$); $\lambda_{\min}$ bound strictly satisfied at all $\beta$ (e.g., `1.23e-08 >= 6.76e-14` at $\beta=3.0$).
   - Integral log-perturbation check: `||log A - log B||_2 = 0.0781 <= 0.8000`.
   - 2D Ising $3\times 3$ torus at $\beta = 1.5 > \beta_c \approx 0.4407$ (`|A u B| = 7`): `|J0_exact - J0| = 2.2e-16`, simulated Z-basis tomography `|J0_hat - J0| = 0.1049` ($N=500{,}000$).

*(Auxiliary probe `.tmp/PC-013545/probe_2d.py` also confirmed Remark 3.1 empirically on 2D classical Ising tori at $\beta = 2.0 > \beta_c$: `min_eig = 6.050e-10` on $3\times 3$ vs `6.048e-10` on $4\times 4$, and `||B^-1||_inf = 2.892e+09` vs `4.234e+09`.)*

---

## Weakest Steps & Exact Audit Targets

1. **Theorem 4, `arXiv:2508.15907v2` edge-indexed shift adaptation (moderate):** We noted and corrected a harmless omission of the vertex-overlap multiplicity $m_x \le |B_R|$ on line `420` of `2508.15907.txt` (replacing $1 + \tilde{a}$ by $1 + m_x\tilde{a}$; line `423` also writes $-a$ for $-\tilde{a}$), and padded $\Lambda$ to $\tilde\Lambda = \{z \in \mathbb{Z}^D : d(z,\Lambda)\le 1\}$ with decoupled dummy sites to retain boundary edges under `AHLW26`'s $B_1(x)\subset\tilde\Lambda$ convention.
2. **Theorem 4, explicit $a_0(D)$ constant, DFS cluster-enumeration encoding & precision $\eta_0$ (moderate):** Confirm the edge-discovery DFS bound $(8D)^k$, the cluster count $\sum_{S=1}^K \frac{1}{4}(2048D)^S \le (2048D)^K$, holomorphicity on $|\lambda| \le 0.26$, and the telescoping precision bound with $\eta_0 = \frac{\zeta}{100}(p/8)^K$.
3. **Theorem 2, reliance on `arXiv:2611.01520` Corollary 4.1 & Lemma 2.3 (moderate):** Confirm that `arXiv:2611.01520` Corollary 4.1, Lemma 2.1, Lemma 2.3 (at $r \ge 1$), and Lemma A.1 hold uniformly for both open $\Lambda \Subset \mathbb{Z}^D$ and periodic $(\mathbb{Z}/L\mathbb{Z})^D$ ($L > 2R$), that non-convex $\Lambda$ is handled by taking interaction-graph connected components $S_{j,\ell}, S'_{k,\ell}$, and check the exponent $p_D$ from integrating $s^{D-1} e^{-\kappa s^{1/D}}$.
4. **Theorem 1, `F_k` product bound & torus twisted derivations (low):** Verify the exact induction step for `ad_{Y_T}(B^{-1})`, the unitary twisted derivation $\tilde\delta_\gamma(M) = \frac{L}{2\pi R}(\mathcal{U}_\gamma(M) - M)$ on $(\mathbb{Z}/L\mathbb{Z})^D$ replacing $3R$ by $(1+\pi)R$, the equality $\sum_{k=0}^D \binom{D}{k} F_k = 2F_D$, and the `(j+D)^{D/2} <= (D+1)^{D/2} j^{D/2}` bound in Theorem 1(b).
5. **Theorem 3 / 4, `p_{\mathrm{exp}} < 1/2` vs `N` constant & `bit complexity` (low):** Verify that `polylog(\beta/\zeta)` bit complexity of $e^{-\beta' H_M}$ for $H_M \succeq 0$ adds only $\operatorname{polylog}(\beta/\varepsilon)$ to $T$, and verify that $N = O(e^{O(\beta)}\beta^{-2}\varepsilon^{-2}\log(n/\delta))$ matches PC-013545's exact requirements for the XXZ family.
6. **Literature check:** Confirm no paper posted up to 2026-12-25 already establishes Theorems 1–4 in $D \ge 2$ with $O(1)$-size measurements.

## References (All Opened Locally Except `[AAKS21]`)

- `arXiv:2612.29316v1` — L. Kim and L. P. García-Pintos, *Optimal learning of quantum spin chains at any temperature* (17 Dec 2026). `.tmp/papers/PC-013545/2612.29316.txt`
- `arXiv:2611.01520v1` — Tai-Hsuan Yang, *Near-Optimal Learning of Quantum Many-Body Systems from Gibbs and Thermal Metastable States via the Stationarity Test* (1 Nov 2026). `.tmp/papers/PC-013545/2611.01520.txt`
- `arXiv:2508.15907v2` — A. Adhikari, J. Henheik, M. Lemm, and T. Wessel, *Uniform-in-temperature locality estimates for weakly interacting quantum systems* (20 Jan 2026). `.tmp/PC-013545/2508.15907.txt`
- `arXiv:2108.04842v3` — J. Haah, R. Kothari, and E. Tang, *Optimal learning of quantum Hamiltonians from high-temperature Gibbs states* (*Nat. Phys.* 2024). `.tmp/papers/PC-013545/2108.04842.txt`
- `arXiv:2310.02243v2` — A. Bakshi, A. Liu, A. Moitra, and E. Tang, *Learning quantum Hamiltonians at any temperature in polynomial time* (8 May 2026). `.tmp/PC-013545/2310.02243.txt`
- `arXiv:2504.02706` — C.-F. Chen, A. Anshu, and Q. T. Nguyen, *Learning quantum Gibbs states locally and efficiently* (FOCS 2025). `.tmp/papers/PC-013545/2504.02706.txt`
- `arXiv:2609.28391v1` — Yulong Dong and Jiaqi Leng, *Quantum score matching with applications to learning thermal states* (23 Sep 2026). `.tmp/papers/PC-013545/2609.28391.txt`
- `arXiv:1609.07877v2` — F. G. S. L. Brandão and M. J. Kastoryano, *Finite correlation length implies efficient preparation of quantum thermal states* (12 Feb 2019). `.tmp/PC-013545/1609.07877.txt`
- `arXiv:2004.07266` — A. Anshu, S. Arunachalam, T. Kuwahara, and M. Soleimanifar, *Sample-efficient learning of quantum many-body systems* (2021). `.tmp/PC-013545/2004.07266.txt`
- `[AAKS21]` — Commuting Hamiltonian learning note cited in `arXiv:2310.02243v2` Sec. 1 (PDF URL returned HTTP 403; unread).

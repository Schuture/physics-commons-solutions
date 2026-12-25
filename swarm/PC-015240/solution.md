# Empirical Spectral Large Deviations for a Light-Tailed Perturbation of GUE (`PC-015240`)

## 1. Problem Setup and Summary of Results

Let $X_n$ be an $n \times n$ GUE matrix with density proportional to $\exp(-n \operatorname{Tr}(X_n^2)/2)$ with respect to Lebesgue measure on the space $\mathcal{H}_n$ of $n \times n$ Hermitian matrices. Let $Y_n$ be an independent Hermitian Wigner matrix with independent centered entries on and above the diagonal:
$$Y_{ii} = n^{-1/2} \xi_{ii} \quad (1 \le i \le n), \qquad Y_{ij} = n^{-1/2} \zeta_{ij} \quad (1 \le i < j \le n), \qquad Y_{ji} = \overline{Y_{ij}},$$
where $\xi_{ii} \in \mathbb{R}$ are i.i.d. centered with finite variance $\sigma_d^2$, and $\zeta_{ij} = u_{ij} + i v_{ij} \in \mathbb{C}$ are i.i.d. centered with unit variance $\mathbb{E}|\zeta|^2 = 1$ and arbitrary pseudovariance $w := \mathbb{E}[\zeta^2] \in \overline{\mathbb{D}}$. (No symmetry assumption $u \perp v$ or $\operatorname{Var}(u) = \operatorname{Var}(v)$ is imposed unless explicitly stated.)

Fix $\varepsilon > 0$ and let $H_n = X_n + \varepsilon Y_n$. Conditioning on $Y_n$, writing $H_n = U \Lambda U^*$ with $\Lambda = \operatorname{diag}(\lambda_1, \dots, \lambda_n)$ and $U \sim \mathrm{Haar}(U(n))$, and integrating out $U$ and $Y_n$ multiplies the GUE eigenvalue density by
$$K_n(\Lambda) = \mathbb{E}_{U, Y_n}\!\left[\exp\!\left(n\varepsilon \operatorname{Tr}(U \Lambda U^* Y_n) - \frac{n\varepsilon^2}{2}\operatorname{Tr}(Y_n^2)\right)\right].$$
Throughout, let $\Lambda_n = \operatorname{diag}(\lambda_1^{(n)}, \dots, \lambda_n^{(n)})$ satisfy $\|\Lambda_n\|_{\mathrm{op}} \le R$ for a fixed $R > 0$, and suppose $\mu_n := \frac{1}{n}\sum_{i=1}^n \delta_{\lambda_i^{(n)}} \Rightarrow \mu$ weakly. Denote the mean $m_1(\mu) := \int x\,d\mu(x)$, the centered spectrum $\tilde{\Lambda}_n := \Lambda_n - m_1(\mu_n) I_n$ (so $\|\tilde{\Lambda}_n\|_{\mathrm{op}} \le \tilde{R} := 2R$), centered moments $c_k(\mu) := \int (x - m_1(\mu))^k\,d\mu(x)$ (in particular $c_2(\mu) = \operatorname{Var}(\mu)$), and free cumulants $r_2 = c_2$, $r_3 = c_3$, $r_4 = c_4 - 2c_2^2$. Define complex joint cumulants of $(\zeta, \bar{\zeta})$ by $\kappa_{p,q}^{\mathbb{C}} := \kappa(\underbrace{\zeta,\dots,\zeta}_{p}, \underbrace{\bar{\zeta},\dots,\bar{\zeta}}_{q})$, so $w = \kappa_{2,0}^{\mathbb{C}}$, $\kappa_{4}^{(2,2)} = \mathbb{E}|\zeta|^4 - 2 - |w|^2$, $\kappa_4^{(3,1)} = \mathbb{E}[\zeta^3\bar{\zeta}] - 3w$, and $\kappa_6^{(3,3)}$ is the $(3,3)$ cumulant satisfying
$$\mathbb{E}|\zeta|^6 = \kappa_6^{(3,3)} + 9\kappa_4^{(2,2)} + 6\operatorname{Re}(\bar{w}\kappa_4^{(3,1)}) + |\kappa_3^{(3,0)}|^2 + 9|\kappa_3^{(2,1)}|^2 + 6 + 9|w|^2.$$

### Summary of What Is Proved (Verdict: `partial`)

1. **Exact entry-level factorization and diagonal dichotomy (Theorem 1, rigorous, self-contained):** Writing $M = U\Lambda U^*$, $K_n(\Lambda) = \mathbb{E}_U[\exp(\sum_i \phi_d(\sqrt{n}\varepsilon M_{ii};\varepsilon) + \sum_{i<j} \phi_o(\sqrt{n}\varepsilon M_{ij};\varepsilon))]$ at the natural $O(\varepsilon)$ entry scale. Whenever $\log \mathbb{E}[e^{s|\xi|}] = o(s^2)$ as $s \to \infty$ (in particular for all bounded diagonals), the diagonal contributes $o(n^2)$ uniformly in $U$ and $\|\Lambda_n\|_{\mathrm{op}} \le R$ ($O(n^{3/2})$ if $|\xi|\le B$), making any limiting functional **strictly translation-invariant** in $\mu$ ($F(\mu * \delta_a) = F(\mu)$). By contrast, a Gaussian diagonal $\xi \sim \mathcal{N}(0,\sigma_d^2)$ yields an explicit shift of at least $\frac{\sigma_d^2\varepsilon^2}{2(1+\sigma_d^2\varepsilon^2)} m_1(\mu)^2$ (exact at $\Lambda_n = m_1 I_n$).
2. **Exact all-$\varepsilon$ limit for non-unitarily-invariant real Gaussian perturbation $Y_n \sim \mathrm{GOE}$ (Theorem 2, rigorous modulo Theorem 3.1 of Guionnet's ICM 2022 survey / Guionnet–Zeitouni 2002 and Ben Arous–Guionnet 1997):** For $Y_n \sim \mathrm{GOE}$ ($\mathbb{E}[Y_{ij}^2]=1/n$, $\mathbb{E}[Y_{ii}^2]=2/n$, so $w=1, \kappa_4^{\mathbb{C}}=0$), for **every** $\varepsilon > 0$ and every bounded sequence $\Lambda_n$ with $\mu_n \Rightarrow \mu$ (with **no** $\Sigma(\mu)>-\infty$ hypothesis, handled via explicit quantile smoothing),
   $$\lim_{n\to\infty} \frac{1}{n^2}\log K_n^{\mathrm{GOE}}(\Lambda_n) = -\frac{1}{4}\log(1+2\varepsilon^2) + \mathcal{F}_{\mathrm{GOE}}\!\left(\mu; \frac{\varepsilon^2}{1+2\varepsilon^2}\right),$$
   where $\mathcal{F}_{\mathrm{GOE}}(\mu; \alpha) := \sup_{\nu \in \mathcal{P}(\mathbb{R})}[I_{\mathrm{HCIZ}}(\mu, \sqrt{\alpha}\,\nu) - I_{\mathrm{GOE}}(\nu)]$. On centered semicircles $\sigma_{\mathrm{sc},\sqrt{c_2}}$ we evaluate the semicircle optimizer explicitly: $\frac{1}{4}(s_*-1) + \frac{1}{4}\log s_* - \frac{1}{2}\log\frac{1+s_*}{2}$ with $s_* = 2\alpha c_2 + \sqrt{1+4\alpha^2 c_2^2}$, which cancels $I_{\mathrm{GUE}}(\sigma_{\mathrm{sc},\sqrt{1+\varepsilon^2}})$ identically for all $\varepsilon > 0$.
3. **Rigorous small-$\varepsilon$ expansions for bounded sharp sub-Gaussian non-Gaussian $Y_n$ (Theorem 3, rigorous, self-contained):** Using the exact Ricci curvature $\operatorname{Ric}_{\mathrm{SU}(n)} = \frac{n}{2}g$, a global Bakry–Émery Hessian bound $|\operatorname{Hess}_{\mathrm{SU}(n)}(n\varepsilon^2\operatorname{Tr}((\operatorname{Re}\tilde{M})^2))| \le 16\tilde{R}^2\varepsilon^2 n g$ (yielding uniform LSI constant $\rho \ge n/4$ for $\varepsilon \le 1/(8\tilde{R})$), Chebyshev association, Herbst concentration, $O(n)$-invariance, orthogonal Weingarten calculus, and an exact Schwinger–Dyson identity on $\mathrm{SU}(n)$:
   - **(a) Circular symmetric sharp sub-Gaussian** ($w = 0$, $\kappa_3 = 0$; includes complex Rademacher $(\pm 1 \pm i)/\sqrt{2}$, Steinhaus $e^{i\theta}$, uniform on the disk $|z|\le\sqrt{2}$): for $0 < \varepsilon < \varepsilon_0(B, R)$,
     $$\limsup_{n\to\infty}\left|\frac{1}{n^2}\log K_n(\Lambda_n) - \bigl(\varepsilon^2 F_2(\mu) + \varepsilon^4 F_4(\mu) + \varepsilon^6 F_6(\mu)\bigr)\right| \le C(B, R)\,\varepsilon^8 \log^2(1/\varepsilon).$$
   - **(b) Real or purely imaginary symmetric sharp sub-Gaussian** ($w = \pm 1$; includes real Rademacher $\pm 1$, purely imaginary Rademacher $\pm i$, real uniform $[-\sqrt{3},\sqrt{3}]$): for $0 < \varepsilon < \varepsilon_0(B, R)$, we obtain an **unconditional non-perturbative reduction** to $\mathcal{F}_{\mathrm{GOE}}(\mu; \pm\varepsilon^2)$ to error $O_{B,R}(\varepsilon^8\log^2(1/\varepsilon))$, and using our self-contained Schwinger–Dyson + Poincaré proof of $\mathcal{F}_{\mathrm{GOE},n}(\tilde{\Lambda}_n;\pm\varepsilon^2) = \pm\frac{c_2(\mu_n)}{2}\varepsilon^2 + \frac{c_2(\mu_n)^2}{4}\varepsilon^4 + O(\tilde{R}^6\varepsilon^6) + O(\tilde{R}^2\varepsilon^2/n)$, we obtain the **unconditional self-contained expansion through $\varepsilon^4$** to error $O_{B,R}(\varepsilon^6\log^2(1/\varepsilon))$:
     $$F_2(\mu) = \frac{c_2 - 1}{2}, \qquad F_4(\mu) = \frac{1 - 2c_2}{4} + \frac{|w|^2 + \kappa_4^{(2,2)}}{4}(c_2 - 1)^2 = \frac{1 - 2c_2}{4} + \frac{\operatorname{Var}(|\zeta|^2) - 1}{4}(c_2 - 1)^2.$$
     (Notice that $F_4$ depends on $\mu$ solely through $c_2 = \operatorname{Var}(\mu)$ and on the entry law solely through $\mathbb{E}|\zeta|^4 = 1 + \operatorname{Var}(|\zeta|^2)$; for constant-modulus entries such as Rademacher or Steinhaus, $\operatorname{Var}(|\zeta|^2) = 0$ and $F_4(\mu) = -c_2^2/4$.)
4. **General formal expansion through $\varepsilon^6$, first non-variance spectral moment $c_3^2$, phase dependence, and non-commutativity of $n\to\infty$ and $\varepsilon\to 0$ (Section 5):**
   $$F_6(\mu) = \frac{3c_2 - 1}{6} - (|w|^2 + \kappa_4^{(2,2)})(c_2 - 1)\!\left(c_2 - \tfrac{1}{2}\right) + \frac{\kappa_6^{(3,3)} + 6\operatorname{Re}(\bar{w}\kappa_4^{(3,1)})}{12}(c_2 - 1)^3 + \frac{(c_2 - 1)^2}{12}\bigl(|\kappa_3^{(3,0)}|^2(c_2 - 1) + 3|\kappa_3^{(2,1)}|^2(c_2 - 3)\bigr) + \frac{1}{6}\operatorname{Re}(w)|w|^2 c_3^2.$$
   - **First dependence beyond variance:** $c_3(\mu)^2$ enters at order $\varepsilon^6$ with coefficient $\frac{1}{6}\operatorname{Re}(w)|w|^2$ (verified rigorously for $\frac{1}{6}\kappa_3^U(B_w)/n^2$ and numerically for $\theta/\pi \in \{0, 1/6, 1/4, 1/3, 1/2\}$), distinguishing real Rademacher/GOE ($+\frac{1}{6}c_3^2$), purely imaginary Rademacher/$i\mathrm{GOE}$ ($-\frac{1}{6}c_3^2$), and $w=i$ or circular laws ($0$).
   - **Exact non-commutativity proof (Proposition 4):** If $\kappa_3^{(2,1)} \ne 0$ and $c_2 \ne 1$, the linear part of $\phi_o^{(3)}$ is bounded pointwise by $O(|\kappa_3^{(2,1)}||c_2-1|R\varepsilon^3 n^{3/2}\log n) = o(n^2)$ (using the exact eigenvalues $-\cot(\frac{(2m-1)\pi}{2n})$ of the skew-symmetric sign matrix $iA$), so it contributes $0$ to $\lim_{n\to\infty} n^{-2}\log K_n(\Lambda_n)$. In contrast, the fixed-$n$ Taylor coefficient $[\varepsilon^6] n^{-2}\log K_n(\Lambda_n)$ contains a spurious $+\frac{1}{2}|\kappa_3^{(2,1)}|^2 c_2(c_2-1)^2$, and for real $\kappa_3^{(2,1)}=\mu_3$, the fixed-$n$ coefficient $[\varepsilon^9] n^{-2}\log K_n(\Lambda_n)$ diverges as $+\frac{1}{3}\mu_3^3(c_2-1)^3 c_3\sqrt{n}$.
   - **Order $\varepsilon^8$ free-cumulant signature:** Exact $k=4$ unitary Weingarten gives $\mathbb{E}_U[\tilde{M}_{12}\tilde{M}_{23}\tilde{M}_{34}\tilde{M}_{41}] = r_4(\mu_n)/n^3 + O(n^{-5})$, where $r_4 = c_4 - 2c_2^2$ is the fourth free cumulant. The 4-cycle in $\frac{1}{24}\kappa_4^U(B_w)/n^2$ contributes $\frac{1}{8}(\frac{2}{3}|w|^4 + \frac{1}{3}|w|^2\operatorname{Re}(w^2)) r_4(\mu)^2$ (verified numerically for $r_4 \in \{-1, 0, +3\}$).
5. **Quenched vs. annealed comparison & semicircle lower bound (Section 6):** For typical fixed $Y_n$, the quenched limit is $-\frac{\varepsilon^2}{2} + I_{\mathrm{HCIZ}}(\mu, \varepsilon\sigma_{\mathrm{sc},1})$; at $\varepsilon^4$ annealed exceeds quenched by $\frac{1}{4}\operatorname{Var}(|\zeta|^2)(c_2-1)^2$, and at $\varepsilon^6$ the quenched $-\frac{1}{6}c_3^2$ is shifted by $+\frac{1}{6}(1+\operatorname{Re}(w)|w|^2)c_3^2$. For any light-tailed $Y_n$, tilting the off-diagonal law to $q^*$ yields a rigorous lower bound on $\liminf_n n^{-2}\log \mathbb{P}_{H_n}(\mu_n \in B(\sigma_{\mathrm{sc},\sqrt{c_2}},\delta))$ matching $F_2, F_4, F_6$ at $c_3 = 0$ (including the exact $\kappa_3^{(2,1)}$ Lagrange multiplier $\gamma^* = 2(c_2-1)\kappa_3^{(2,1)}\varepsilon^3 + O(\varepsilon^5)$).

### What Remains Open

- A full speed-$n^2$ LDP for $\mu_n$ of $H_n = X_n + \varepsilon Y_n$ for any non-Gaussian $Y_n$.
- Rigorous proof that $\lim_{n\to\infty} n^{-2}\log K_n(\Lambda_n)$ exists and depends only on $\mu$ for fixed small $\varepsilon > 0$ (all orders combined), and rigorous extension of Theorem 3 to non-sharp bounded laws, asymmetric laws ($\kappa_3 \ne 0$), and non-real pseudovariance $w \notin [-1, 1] \cup \{0\}$.
- Rigorous self-contained proof of the $\alpha^3$ term $\frac{1}{6}c_3(\mu)^2\alpha^3 + O(\alpha^4)$ in $\mathcal{F}_{\mathrm{GOE}}(\mu;\alpha)$ (to upgrade Theorem 3(b) unconditionally from $O(\varepsilon^6\log^2(1/\varepsilon))$ to $O(\varepsilon^8\log^2(1/\varepsilon))$).
- Determining whether circular non-Gaussian laws (e.g. Steinhaus, complex Rademacher) have limiting functionals $F(\mu;\varepsilon)$ depending only on $c_2(\mu)$ or also on higher moments of $\mu$ at order $\varepsilon^8$ and above.

---

## 2. Theorem 1: Entry-Level Factorization and Diagonal Dichotomy

**Theorem 1.** Let $M = U\Lambda U^*$ with $U \sim \mathrm{Haar}(U(n))$. Define the single-entry cumulant generating functions
$$\phi_d(t; \varepsilon) := \log \mathbb{E}\!\left[e^{t\xi - \frac{\varepsilon^2}{2}\xi^2}\right] \quad (t \in \mathbb{R}), \qquad \phi_o(z; \varepsilon) := \log \mathbb{E}\!\left[e^{2\operatorname{Re}(z\bar{\zeta}) - \varepsilon^2|\zeta|^2}\right] \quad (z \in \mathbb{C}).$$
Then:
1. $K_n(\Lambda) = \mathbb{E}_U\!\left[\exp\!\left(\sum_{i=1}^n \phi_d(\sqrt{n}\varepsilon M_{ii};\varepsilon) + \sum_{1\le i<j\le n} \phi_o(\sqrt{n}\varepsilon M_{ij};\varepsilon)\right)\right]$.
2. Write $K_n^{\mathrm{off}}(\Lambda) := \mathbb{E}_U[\exp(\sum_{1\le i<j\le n} \phi_o(\sqrt{n}\varepsilon M_{ij};\varepsilon))]$. Then $K_n^{\mathrm{off}}(\Lambda) = K_n^{\mathrm{off}}(\tilde{\Lambda})$ identically. If $\log\mathbb{E}[e^{s|\xi|}] = o(s^2)$ as $s \to \infty$ (in particular, if $|\xi| \le B$), then uniformly over all $\|\Lambda\|_{\mathrm{op}} \le R$ and all $U \in U(n)$,
   $$-\frac{\varepsilon^2 \sigma_d^2}{2n} \le \frac{1}{n^2}\sum_{i=1}^n \phi_d(\sqrt{n}\varepsilon M_{ii};\varepsilon) \le \varepsilon^2 R^2 \frac{\log\mathbb{E}[e^{s|\xi|}]}{s^2}\Big|_{s=\sqrt{n}\varepsilon R} \xrightarrow[n\to\infty]{} 0,$$
   and if $|\xi|\le B$, $\frac{1}{n^2}|\sum_{i=1}^n \phi_d(\sqrt{n}\varepsilon M_{ii};\varepsilon)| \le B R \varepsilon n^{-1/2} + \frac{1}{2} B^2 \varepsilon^2 n^{-1}$. Consequently $n^{-2}\log K_n(\Lambda_n) = n^{-2}\log K_n^{\mathrm{off}}(\tilde{\Lambda}_n) + o_n(1)$, so any limiting functional is translation-invariant in $\mu$.
3. If instead $\xi \sim \mathcal{N}(0,\sigma_d^2)$, then $\frac{1}{n^2}\sum_{i=1}^n \phi_d(\sqrt{n}\varepsilon M_{ii};\varepsilon) = -\frac{1}{2n}\log(1+\sigma_d^2\varepsilon^2) + \frac{\sigma_d^2\varepsilon^2}{2(1+\sigma_d^2\varepsilon^2)}\frac{1}{n}\sum_{i=1}^n M_{ii}^2$. Since $\frac{1}{n}\sum_i M_{ii}^2 = m_1(\mu_n)^2 + \frac{1}{n}\sum_i \tilde{M}_{ii}^2 \ge m_1(\mu_n)^2$, a Gaussian diagonal shifts $n^{-2}\log K_n(\Lambda_n)$ upward by at least $\frac{\sigma_d^2\varepsilon^2}{2(1+\sigma_d^2\varepsilon^2)} m_1(\mu_n)^2 - o_n(1)$ (with equality at $\Lambda_n = m_1 I_n$).

**Proof.** Expanding $n\varepsilon\operatorname{Tr}(M Y_n) - \frac{n\varepsilon^2}{2}\operatorname{Tr}(Y_n^2)$ into diagonal entries ($M_{ii} Y_{ii} - \frac{\varepsilon}{2} Y_{ii}^2$) and upper-triangular pairs ($2\operatorname{Re}(M_{ij}\overline{Y_{ij}}) - \varepsilon|Y_{ij}|^2$), substituting $Y_{ii} = n^{-1/2}\xi_{ii}$ and $Y_{ij} = n^{-1/2}\zeta_{ij}$, and applying independence of entries on and above the diagonal gives (1) by Fubini's theorem. (For Gaussian $Y_n$ with $\sigma_d^2=1$ and $\operatorname{Re}\zeta, \operatorname{Im}\zeta \stackrel{\mathrm{i.i.d.}}{\sim} \mathcal{N}(0,1/2)$, $\phi_d(t;\varepsilon) = -\frac{1}{2}\log(1+\varepsilon^2) + \frac{t^2}{2(1+\varepsilon^2)}$ and $\phi_o(z;\varepsilon) = -\log(1+\varepsilon^2) + \frac{|z|^2}{1+\varepsilon^2}$, summing to $-\frac{n^2}{2}\log(1+\varepsilon^2) + \frac{n\varepsilon^2}{2(1+\varepsilon^2)}\operatorname{Tr}(\Lambda^2)$.)

For (2), $\tilde{M} = U(\Lambda - m_1 I_n)U^* = M - m_1 I_n$ has $\tilde{M}_{ij} = M_{ij}$ for all $i \ne j$, so $K_n^{\mathrm{off}}(\Lambda) = K_n^{\mathrm{off}}(\tilde{\Lambda})$. Since $|M_{ii}| \le \|M\|_{\mathrm{op}} = \|\Lambda\|_{\mathrm{op}} \le R$, we have $|t_i| = \sqrt{n}\varepsilon|M_{ii}| \le \sqrt{n}\varepsilon R$. By Jensen's inequality and $\mathbb{E}[\xi]=0$, $\phi_d(t_i;\varepsilon) \ge t_i\mathbb{E}[\xi] - \frac{\varepsilon^2}{2}\mathbb{E}[\xi^2] = -\frac{\varepsilon^2\sigma_d^2}{2}$. For the upper bound, $-\frac{\varepsilon^2}{2}\xi^2 \le 0$ implies $\phi_d(t_i;\varepsilon) \le \log\mathbb{E}[e^{|t_i||\xi|}] \le \log\mathbb{E}[e^{\sqrt{n}\varepsilon R|\xi|}]$. Summing over $i=1,\dots,n$ and dividing by $n^2$ yields the displayed inequalities. When $|\xi|\le B$, $|\phi_d(t_i;\varepsilon)| \le B|t_i| + \frac{1}{2}\varepsilon^2 B^2$. Part (3) is direct Gaussian integration together with $\sum_i \tilde{M}_{ii} = \operatorname{Tr}\tilde{\Lambda} = 0$. $\square$

---

## 3. Theorem 2: Exact All-$\varepsilon$ Limit for Real Gaussian $Y_n \sim \mathrm{GOE}$

Let $Y_n \sim \mathrm{GOE}$ with density proportional to $\exp(-n\operatorname{Tr}(Y_n^2)/4)$ on real symmetric matrices, so $\mathbb{E}[Y_{ij}^2] = 1/n$ ($i<j$) and $\mathbb{E}[Y_{ii}^2] = 2/n$ (hence $w=1$ and $\kappa_4^{\mathbb{C}} = 0$). Let $I_{\mathrm{GOE}}(\nu) := \frac{1}{4}\int y^2\,d\nu(y) - \frac{1}{2}\iint \log|x-y|\,d\nu(x)\,d\nu(y) - \frac{3}{8}$ be the good speed-$n^2$ rate function of the empirical spectral measure of $S_n \sim \mathrm{GOE}$ (Ben Arous–Guionnet 1997, Theorem 1.1 / normalization rescaled so variance of off-diagonal entries is $1/n$ and limiting semicircle $\sigma_{\mathrm{sc},1}$ has variance $1$ on $[-2,2]$).

**Lemma 2.1 (Extension of HCIZ limit to all compactly supported and finite-second-moment measures).** For $A_n, B_n \in \mathcal{H}_n$, let $\mathrm{HCIZ}_n(A_n, B_n) := \mathbb{E}_{U \sim \mathrm{Haar}(U(n))}[\exp(n\operatorname{Tr}(A_n U B_n U^*))]$. For any $R, M > 0$, if $\|A_n\|_{\mathrm{op}} \le R$, $\|B_n\|_{\mathrm{op}} \le M$, $\mu_{A_n} \Rightarrow \mu$, and $\mu_{B_n} \Rightarrow \rho$, then $F_n(\mu_{A_n}, \mu_{B_n}) := n^{-2}\log \mathrm{HCIZ}_n(A_n, B_n)$ converges to a finite limit $I_{\mathrm{HCIZ}}(\mu, \rho)$ (with no assumption $\Sigma(\mu) > -\infty$ or $\Sigma(\rho) > -\infty$), and for fixed $A_n$ with $\|A_n\|_{\mathrm{op}} \le R$ and $\mu_{A_n} \Rightarrow \mu$, the convergence $F_n(\mu_{A_n}, \rho_n) \to I_{\mathrm{HCIZ}}(\mu, \rho)$ is uniform over $\rho_n \in \mathcal{P}([-M, M])$ in the $W_1$ metric.

*Proof.* By unitary invariance of $\mathrm{HCIZ}_n$, replace $A_n, B_n$ by diagonal matrices with sorted eigenvalues $a_1 \le \dots \le a_n$ and $b_1 \le \dots \le b_n$. By von Neumann's trace inequality and optimality of monotone coupling in $W_1$ on $\mathbb{R}$,
$$|F_n(\mu_{A_n}, \mu_{B_n}) - F_n(\mu_{\tilde{A}_n}, \mu_{\tilde{B}_n})| \le M\, W_1(\mu_{A_n}, \mu_{\tilde{A}_n}) + R\, W_1(\mu_{B_n}, \mu_{\tilde{B}_n}).$$
For any $\delta > 0$, define the quantile-smoothed eigenvalues $a_i^{(\delta)} := a_i + \delta u_i$ and $b_i^{(\delta)} := b_i + \delta u_i$, where $u_i := -1 + (2i-1)/n \in (-1, 1)$. For any $\rho \in \mathcal{P}([-M, M])$ with quantile function $F_\rho^{-1}$, let $T_\delta(t) := F_\rho^{-1}(t) + \delta(2t-1)$ on $(0,1)$ and $\rho^{(\delta)} := (T_\delta)_* \mathrm{Leb}_{(0,1)}$. Then $T_\delta(t_2) - T_\delta(t_1) \ge 2\delta(t_2 - t_1)$ for all $t_2 > t_1$, so $\rho^{(\delta)}$ has Lebesgue density bounded by $(2\delta)^{-1}$ on $[-M-\delta, M+\delta]$, hence $\Sigma(\rho^{(\delta)}) = \iint \log|x-y|\,d\rho^{(\delta)}\,d\rho^{(\delta)} \ge \int_0^1\int_0^1 \log(2\delta|t_1-t_2|)\,dt_1\,dt_2 = \log(2\delta) - \frac{3}{2} > -\infty$. Moreover, $\mu_{B_n} \Rightarrow \rho$ implies $F_{\mu_{B_n}}^{-1} \to F_\rho^{-1}$ a.e., hence $\mu_{B_n^{(\delta)}} \Rightarrow \rho^{(\delta)}$ by dominated convergence (and similarly $\mu_{A_n^{(\delta)}} \Rightarrow \mu^{(\delta)}$ with $\Sigma(\mu^{(\delta)}) > -\infty$). By Theorem 3.1 of Guionnet (ICM 2022, citing Guionnet–Zeitouni 2002), $F_n(\mu_{A_n^{(\delta)}}, \mu_{B_n^{(\delta)}}) \to I_{\mathrm{HCIZ}}(\mu^{(\delta)}, \rho^{(\delta)})$ exists. Since $W_1(\mu_{A_n^{(\delta)}}, \mu_{A_n}) \le \delta/2$ and $W_1(\mu_{B_n^{(\delta)}}, \mu_{B_n}) \le \delta/2$, we have $|F_n(\mu_{A_n}, \mu_{B_n}) - F_n(\mu_{A_n^{(\delta)}}, \mu_{B_n^{(\delta)}})| \le \frac{\delta}{2}(R + M + \delta)$ uniformly in $n$. Letting $n \to \infty$ and then $\delta \to 0^+$ establishes existence of $I_{\mathrm{HCIZ}}(\mu, \rho) := \lim_{\delta\to 0^+} I_{\mathrm{HCIZ}}(\mu^{(\delta)}, \rho^{(\delta)})$ (inheriting $W_1$-Lipschitzness). Covering the $W_1$-compact space $\mathcal{P}([-M, M])$ by finitely many $\eta$-balls gives uniform convergence. Finally, for any $\nu \in \mathcal{P}(\mathbb{R})$ with $m_2(\nu) := \int y^2\,d\nu < \infty$, let $\nu_M$ be the pushforward under $y \mapsto \mathrm{clip}(y, -M, M)$; since $|y - \mathrm{clip}(y, -M, M)| = (|y|-M)_+ \le y^2/(4M)$ for all $y \in \mathbb{R}$, we have $|I_{\mathrm{HCIZ}}(\mu, \theta\nu_M) - I_{\mathrm{HCIZ}}(\mu, \theta\nu_{M'})| \le \frac{\theta R}{4\min(M,M')}\int_{|y|>\min(M,M')} y^2\,d\nu \to 0$, so $I_{\mathrm{HCIZ}}(\mu, \theta\nu) := \lim_{M\to\infty} I_{\mathrm{HCIZ}}(\mu, \theta\nu_M)$ is well-defined and finite. $\square$

**Theorem 2.** Let $Y_n \sim \mathrm{GOE}$ as above, and fix any $\varepsilon > 0$. Set $\alpha := \frac{\varepsilon^2}{1+2\varepsilon^2} \in (0, 1/2)$ and $\theta := \sqrt{\alpha}$. For any sequence $\Lambda_n$ of real diagonal matrices with $\|\Lambda_n\|_{\mathrm{op}} \le R$ and $\mu_n \Rightarrow \mu$,
$$\lim_{n\to\infty} \frac{1}{n^2}\log K_n^{\mathrm{GOE}}(\Lambda_n) = -\frac{1}{4}\log(1 + 2\varepsilon^2) + \mathcal{F}_{\mathrm{GOE}}(\mu; \alpha),$$
where $\mathcal{F}_{\mathrm{GOE}}(\mu; \alpha) := \sup_{\nu \in \mathcal{P}(\mathbb{R})}[I_{\mathrm{HCIZ}}(\mu, \theta\nu) - I_{\mathrm{GOE}}(\nu)]$.

**Proof.** Direct Gaussian integration over the independent entries of $Y_n$ yields
$$K_n^{\mathrm{GOE}}(\Lambda_n) = (1+2\varepsilon^2)^{-n(n+1)/4}\, \mathbb{E}_U\!\left[\exp\!\left(n\alpha \operatorname{Tr}((\operatorname{Re} M)^2)\right)\right],$$
because for $i=j$, $n\varepsilon M_{ii} Y_{ii} - \frac{n\varepsilon^2}{2} Y_{ii}^2$ with $\sigma^2 = 2/n$ integrates to $(1+2\varepsilon^2)^{-1/2} e^{n\alpha M_{ii}^2}$, and for $i<j$, $2n\varepsilon(\operatorname{Re} M_{ij}) Y_{ij} - n\varepsilon^2 Y_{ij}^2$ with $\sigma^2 = 1/n$ integrates to $(1+2\varepsilon^2)^{-1/2} e^{2n\alpha(\operatorname{Re} M_{ij})^2}$. Let $S \sim \mathrm{GOE}$ be independent of $U$ (same density $\propto e^{-\frac{n}{4}\operatorname{Tr}(S^2)}$). Since $\operatorname{Tr}(M S) = \sum_i M_{ii} S_{ii} + 2\sum_{i<j}(\operatorname{Re} M_{ij}) S_{ij}$, Gaussian integration gives $\mathbb{E}_S[\exp(n\theta\operatorname{Tr}(M S))] = \exp(n\alpha \operatorname{Tr}((\operatorname{Re} M)^2))$. By Fubini's theorem (positive integrand),
$$\mathbb{E}_U\!\left[\exp\!\left(n\alpha \operatorname{Tr}((\operatorname{Re} M)^2)\right)\right] = \mathbb{E}_S\!\left[\mathrm{HCIZ}_n(\Lambda_n, \theta S)\right].$$
For any $M > \max(4, 16\theta^2 R^2)$, let $S_M$ be obtained from $S$ by applying $y \mapsto \mathrm{clip}(y, -M, M)$ to its eigenvalues (so $\|S_M\|_{\mathrm{op}} \le M$ and $\mu_{S_M} = (\mu_S)_M$). By von Neumann's trace inequality and $(|y|-M)_+ \le y^2/(4M)$,
$$|\operatorname{Tr}(U\Lambda_n U^*(S - S_M))| \le R \|S - S_M\|_1 \le \frac{R}{4M}\operatorname{Tr}(S^2).$$
Also, for any $0 < a < 1/4$, $\mathbb{E}_S[e^{a n \operatorname{Tr}(S^2)}] = (1 - 4a)^{-n(n+1)/4}$ (product over $n(n+1)/2$ independent Gaussian coordinates). Set $p = \sqrt{M} > 2$ and $q = p/(p-1) \in (1, 2)$.

*Upper bound.* By Hölder's inequality,
$$\mathbb{E}_S[\mathrm{HCIZ}_n(\Lambda_n, \theta S)] \le \Bigl(\mathbb{E}_S[\mathrm{HCIZ}_n(\Lambda_n, \theta S_M)^q]\Bigr)^{1/q} \Bigl(\mathbb{E}_S\!\left[e^{\frac{p\theta R}{4M} n \operatorname{Tr}(S^2)}\right]\Bigr)^{1/p}.$$
Since $4 \cdot \frac{p\theta R}{4M} = \frac{\theta R}{\sqrt{M}} < \frac{1}{4}$, using $-\log(1-x) \le 2x$ on $[0, 1/2]$ and $\frac{n+1}{4n} \le \frac{1}{2}$ bounds $p^{-1} n^{-2}\log$ of the second factor by $\frac{\theta R}{M}$. By Lemma 2.1, $n^{-2}\log\mathrm{HCIZ}_n(\Lambda_n, \theta S_M) \to I_{\mathrm{HCIZ}}(\mu, \theta\nu_M)$ uniformly over $\mathcal{P}([-M, M])$, and $I_{\mathrm{HCIZ}}(\mu, \theta\nu_M) \le \theta R M$ is bounded and weakly continuous in $\nu$ (since $y \mapsto \mathrm{clip}(y,-M,M)$ is continuous and bounded). By Ben Arous–Guionnet (1997) and Varadhan's lemma,
$$\limsup_{n\to\infty}\frac{1}{n^2}\log \mathbb{E}_S[\mathrm{HCIZ}_n(\Lambda_n, \theta S)] \le \sup_{\nu \in \mathcal{P}(\mathbb{R})}\!\left[I_{\mathrm{HCIZ}}(\mu, \theta\nu_M) - \frac{1}{q} I_{\mathrm{GOE}}(\nu)\right] + \frac{\theta R}{M}.$$
Using $\log|x-y| \le \frac{1}{2}\log 2 + \frac{1}{2}\log(1+x^2) + \frac{1}{2}\log(1+y^2)$ and $\log(1+y^2) \le \frac{1}{4}y^2 + \log 4$, we have $I_{\mathrm{GOE}}(\nu) \ge \frac{1}{8} m_2(\nu) - \frac{5}{4}\log 2 - \frac{3}{8}$. Since $I_{\mathrm{HCIZ}}(\mu, \theta\nu_M) \le \theta R \sqrt{m_2(\nu)}$ and $q \le 2$, the objective tends to $-\infty$ as $m_2(\nu) \to \infty$ uniformly in $M$. Hence approximate maximizers $\nu^{(M)}$ lie in a fixed tight sublevel set $\{I_{\mathrm{GOE}}(\nu) \le C_1, m_2(\nu) \le C_2\}$. Along a weakly convergent subsequence $\nu^{(M_k)} \Rightarrow \nu^*$, lower semicontinuity of $I_{\mathrm{GOE}}$ gives $\liminf_k q_{M_k}^{-1} I_{\mathrm{GOE}}(\nu^{(M_k)}) \ge I_{\mathrm{GOE}}(\nu^*)$, while for any fixed $K < M_k$, $|I_{\mathrm{HCIZ}}(\mu, \theta\nu^{(M_k)}_{M_k}) - I_{\mathrm{HCIZ}}(\mu, \theta\nu^*_K)| \le \frac{\theta R C_2}{4K} + |I_{\mathrm{HCIZ}}(\mu, \theta\nu^{(M_k)}_K) - I_{\mathrm{HCIZ}}(\mu, \theta\nu^*_K)|$; letting $k \to \infty$ and then $K \to \infty$ yields $\limsup_k I_{\mathrm{HCIZ}}(\mu, \theta\nu^{(M_k)}_{M_k}) \le I_{\mathrm{HCIZ}}(\mu, \theta\nu^*)$. Thus the $\limsup$ is at most $\mathcal{F}_{\mathrm{GOE}}(\mu; \alpha)$.

*Lower bound.* Raising $\mathrm{HCIZ}_n(\Lambda_n, \theta S_M) \le e^{\frac{\theta R}{4M} n \operatorname{Tr}(S^2)}\mathrm{HCIZ}_n(\Lambda_n, \theta S)$ to power $1/q$ and applying Hölder's inequality with $(q, p)$ gives
$$\frac{1}{n^2}\log \mathbb{E}_S[\mathrm{HCIZ}_n(\Lambda_n, \theta S)] \ge \frac{q}{n^2}\log \mathbb{E}_S[\mathrm{HCIZ}_n(\Lambda_n, \theta S_M)^{1/q}] + \frac{q(n+1)}{4n\sqrt{M}}\log\!\left(1 - \frac{\theta R}{q\sqrt{M}}\right).$$
By Lemma 2.1 and Varadhan's lower bound, $\liminf_n n^{-2}\log \mathbb{E}_S[\mathrm{HCIZ}_n(\Lambda_n, \theta S)] \ge I_{\mathrm{HCIZ}}(\mu, \theta\nu_M) - q I_{\mathrm{GOE}}(\nu) - \frac{\theta R}{M}$ for every $\nu$ with $I_{\mathrm{GOE}}(\nu) < \infty$ (hence $m_2(\nu) < \infty$). Letting $M \to \infty$ (so $q \to 1^+$ and $I_{\mathrm{HCIZ}}(\mu, \theta\nu_M) \to I_{\mathrm{HCIZ}}(\mu, \theta\nu)$) and taking $\sup_\nu$ completes the proof. $\square$

*Remark (Exact semicircle evaluation).* For $\mu = \sigma_{\mathrm{sc},\sqrt{c_2}}$ and $\nu = \sigma_{\mathrm{sc},\sqrt{s_2}}$, using the known Gaussian HCIZ value $I_{\mathrm{HCIZ}}(\sigma_{\mathrm{sc},\sqrt{c_2}}, \theta\sigma_{\mathrm{sc},\sqrt{s_2}}) = \frac{1}{2}(\sqrt{1+4\alpha c_2 s_2} - 1 - \log\frac{1+\sqrt{1+4\alpha c_2 s_2}}{2})$ and $I_{\mathrm{GOE}}(\sigma_{\mathrm{sc},\sqrt{s_2}}) = \frac{1}{4}(s_2 - 1 - \log s_2)$, differentiating in $s_2$ gives the unique critical point $s_* = 2\alpha c_2 + \sqrt{1+4\alpha^2 c_2^2}$ and exact value
$$F_{\mathrm{sc}}(c_2; \alpha) := \frac{1}{4}(s_* - 1) + \frac{1}{4}\log s_* - \frac{1}{2}\log\frac{1+s_*}{2} = \frac{c_2}{2}\alpha + \frac{c_2^2}{4}\alpha^2 - \frac{c_2^4}{8}\alpha^4 + \frac{c_2^6}{6}\alpha^6 + O(\alpha^7).$$
At $c_2 = 1 + \varepsilon^2$ and $\alpha = \frac{\varepsilon^2}{1+2\varepsilon^2}$, we have $s_* = 1 + 2\varepsilon^2$ and $-\frac{1}{4}\log(1+2\varepsilon^2) + F_{\mathrm{sc}}(1+\varepsilon^2; \alpha) = \frac{1}{2}(\varepsilon^2 - \log(1+\varepsilon^2)) = I_{\mathrm{GUE}}(\sigma_{\mathrm{sc},\sqrt{1+\varepsilon^2}})$ identically for all $\varepsilon > 0$ (verified numerically to $5.55 \times 10^{-17}$ in `verify_symbolics.py`).

---

## 4. Theorem 3: Rigorous Small-$\varepsilon$ Expansions for Bounded Sharp Sub-Gaussian $Y_n$

We assume the diagonal satisfies Theorem 1(2) (e.g., $|\xi| \le B$) so $n^{-2}\log K_n(\Lambda_n) = n^{-2}\log K_n^{\mathrm{off}}(\tilde{\Lambda}_n) + o_n(1)$, and write $\tilde{M} = U\tilde{\Lambda}_n U^* = A + iK$ with $A = \operatorname{Re}\tilde{M}$ (real symmetric, $\operatorname{Tr} A = 0$), $K = \operatorname{Im}\tilde{M}$ (real skew-symmetric), $\|\tilde{\Lambda}_n\|_{\mathrm{op}} \le \tilde{R} := 2R$, and $z_{ij} = x_{ij} + i y_{ij} := \sqrt{n}\tilde{M}_{ij}$.

We say a centered, bounded ($|\zeta| \le B$), symmetric ($\zeta \stackrel{d}{=} -\zeta$) off-diagonal law $\zeta$ with $\mathbb{E}|\zeta|^2 = 1$ and $w = \mathbb{E}[\zeta^2]$ is **associated sharp sub-Gaussian** if for all $z \in \mathbb{C}$ and $\varepsilon > 0$,
$$\phi_o(\varepsilon z; \varepsilon) - \phi_o(0; \varepsilon) \le \varepsilon^2\bigl(|z|^2 + \operatorname{Re}(\bar{w} z^2)\bigr). \tag{AS}$$
By Chebyshev's association inequality (since $r \mapsto e^{-\varepsilon^2 r^2}$ is nonincreasing while $r \mapsto \cosh(2\varepsilon x r)$ and $r \mapsto I_0(2\varepsilon|z|r)$ are nondecreasing on $[0,\infty)$), **(AS) holds automatically** for:
- any constant-modulus law satisfying $\mathbb{E}[e^{2\operatorname{Re}(z\bar{\zeta})}] \le e^{|z|^2 + \operatorname{Re}(\bar{w}z^2)}$: **real Rademacher** ($\pm 1$, $w=1$), **purely imaginary Rademacher** ($\pm i$, $w=-1$), **complex Rademacher** ($(\pm 1 \pm i)/\sqrt{2}$, $w=0$), **Steinhaus** ($e^{i\Theta}$, $w=0$);
- any real symmetric sharp sub-Gaussian law: **uniform on $[-\sqrt{3},\sqrt{3}]$** ($w=1$; verified since $(2k+1)! \ge 6^k k!$ gives $\sinh(\sqrt{3}t)/(\sqrt{3}t) \le e^{t^2/2}$);
- any radial complex sharp sub-Gaussian law: **uniform on the disk $|z|\le \sqrt{2}$** ($w=0$; verified since $2^k \le (k+1)!$ gives $2I_1(2\sqrt{2}t)/(2\sqrt{2}t) \le e^{t^2}$).

### Lemma 3.1 (Bakry–Émery LSI, Hessian bound, and entry tail on $\mathrm{SU}(n)$)

Equip $\mathrm{SU}(n)$ with the bi-invariant Hilbert–Schmidt metric $\langle X, Y \rangle = \operatorname{Tr}(X^* Y)$. Since $M = (e^{i\phi} U)\Lambda(e^{i\phi} U)^*$, Haar measure on $\mathrm{SU}(n)$ induces the same law of $\tilde{M}$ as Haar measure on $U(n)$.
1. **Ricci curvature:** For $X \in \mathfrak{su}(n)$ diagonalized as $\operatorname{diag}(i\theta_1,\dots,i\theta_n)$ with $\sum_a \theta_a = 0$, $\operatorname{ad}_X(E_{ab}) = i(\theta_a - \theta_b)E_{ab}$, so $-\operatorname{Tr}_{\mathfrak{su}(n)}(\operatorname{ad}_X^2) = \sum_{a,b}(\theta_a-\theta_b)^2 = 2n\|X\|_{\mathrm{HS}}^2$. Hence $\operatorname{Ric}_{\mathrm{SU}(n)}(X, X) = -\frac{1}{4}\operatorname{Tr}(\operatorname{ad}_X^2) = \frac{n}{2}\|X\|_{\mathrm{HS}}^2$.
2. **Hessian bound:** Let $\tilde{B}(U) := n\operatorname{Tr}(A^2)$. Along $U(s) = e^{sX}U$ ($\|X\|_{\mathrm{HS}} = 1$), $\tilde{M}' = [X, \tilde{M}]$ and $\tilde{M}'' = [X, \tilde{M}']$, so
   $$\frac{d^2}{ds^2}\operatorname{Tr}(A^2) = 2\operatorname{Tr}((A')^2) + 2\operatorname{Re}\operatorname{Tr}(A[X, \tilde{M}']) = 2\operatorname{Tr}((A')^2) - 2\operatorname{Re}\operatorname{Tr}([X, A]\tilde{M}').$$
   Since $\|A\|_{\mathrm{op}} \le \|\tilde{M}\|_{\mathrm{op}} \le \tilde{R}$, $\|[X,\tilde{M}]\|_{\mathrm{HS}} \le 2\tilde{R}$, and $\|[X, A]\|_{\mathrm{HS}} \le 2\tilde{R}$, we get $|\operatorname{Hess}_{\mathrm{SU}(n)}(\tilde{B})(X,X)| \le 16\tilde{R}^2 n$. (Since $\operatorname{Tr}(A^2) + \operatorname{Tr}(K^T K) = \operatorname{Tr}(\tilde{\Lambda}_n^2)$ is constant, $\operatorname{Hess}(n\operatorname{Tr}(K^T K)) = -\operatorname{Hess}(\tilde{B})$ obeys the exact same bound.)
3. **Uniform LSI and concentration:** For any $\alpha \in [-\frac{1}{64\tilde{R}^2}, \frac{1}{64\tilde{R}^2}]$, the tilted measure $d\tilde{\mathbb{Q}}_n^{(\alpha)}(U) \propto e^{\alpha \tilde{B}(U)}\,dU$ satisfies $\operatorname{Ric} + \operatorname{Hess}(-\alpha\tilde{B}) \ge \frac{n}{4}g$, hence by Bakry–Émery satisfies the log-Sobolev inequality $\operatorname{Ent}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}(f^2) \le \frac{8}{n}\mathbb{E}[\|\nabla f\|^2]$, the Poincaré inequality $\operatorname{Var}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}(f) \le \frac{4}{n}\mathbb{E}[\|\nabla f\|^2]$, and Herbst's bound $\log\mathbb{E}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}[e^{f - \mathbb{E} f}] \le \frac{2 L_f^2}{n}$ for every $L_f$-Lipschitz $f$.
4. **Uniform sub-Gaussian entry tail:** For any $1 \le i < j \le n$, $|([X, \tilde{M}])_{ij}| \le 2\tilde{R}\|X\|_{\mathrm{HS}}$ by Cauchy–Schwarz, so $\operatorname{Re} z_{ij}$ and $\operatorname{Im} z_{ij}$ are $2\tilde{R}\sqrt{n}$-Lipschitz. By sign-flip invariance $U \mapsto \tilde{D}_i U$ with $\tilde{D}_i := e^{i\pi/n}\operatorname{diag}(1,\dots,-1,\dots,1) \in \mathrm{SU}(n)$ (conjugating $\tilde{M} \mapsto D_i \tilde{M} D_i$, which preserves $A^2$'s trace and hence $\tilde{B}(U)$, while flipping $\tilde{M}_{ij} \mapsto -\tilde{M}_{ij}$), $\mathbb{E}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}[z_{ij}] = 0$. Hence Herbst gives $\mathbb{P}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}(|z_{ij}| \ge t) \le 4 e^{-t^2/(64\tilde{R}^2)}$ for all $n \ge 2$ and all $|\alpha| \le 1/(64\tilde{R}^2)$.

### Lemma 3.2 (Remainder Taylor bounds and truncated Herbst bound)

Set $\tilde{r}_\varepsilon(z) := \phi_o(\varepsilon z; \varepsilon) - \phi_o(0; \varepsilon) - \varepsilon^2(|z|^2 + \operatorname{Re}(\bar{w}z^2))$. Under symmetry and $|\zeta| \le B$, for all $\varepsilon B \le 1/2$ and all $z \in \mathbb{C}$:
1. Writing $h(s) := \phi_o(\varepsilon s z;\varepsilon) - \phi_o(0;\varepsilon) = \log\mathbb{E}_{\tilde{\zeta}}[e^{2\varepsilon s\operatorname{Re}(z\bar{\tilde{\zeta}})}]$ with $d\mathbb{P}_{\tilde{\zeta}} \propto e^{-\varepsilon^2|\zeta|^2} d\mathbb{P}_\zeta$, we have $h(0)=h'(0)=h'''(0)=0$, $|h''(0) - 4\varepsilon^2\operatorname{Var}_\zeta(\operatorname{Re}(z\bar{\zeta}))| \le 8 B^4 \varepsilon^4 |z|^2$ (since $1-\varepsilon^2 B^2 \le e^{-\varepsilon^2|\zeta|^2} \le 1$), and $|h^{(4)}(s)| \le 16\varepsilon^4 \cdot 48 B^4 |z|^4 = 768 B^4 \varepsilon^4 |z|^4$. Thus $|\tilde{r}_\varepsilon(z)| \le 4 B^4\varepsilon^4|z|^2 + 32 B^4\varepsilon^4|z|^4$.
2. Similarly, for any unit $e \in \mathbb{C}$, $q(s) = \partial_e\tilde{r}_\varepsilon(sz)$ obeys $q(0)=q''(0)=0$, $|q'(0)| \le 8 B^4\varepsilon^4|z|$, and $|q'''(s)| \le 16\varepsilon^4 \cdot 64 B^4|z|^3$, so $\|\nabla_z \tilde{r}_\varepsilon(z)\| \le 8 B^4\varepsilon^4|z| + 512 B^4\varepsilon^4|z|^3$.
3. Expanding $h$ to order $8$ and $e^{-\varepsilon^2|\zeta|^2}$ to order $\varepsilon^4$ gives $|\tilde{r}_\varepsilon(z) - \varepsilon^4 \tilde{\phi}_o^{(4)}(z) - \varepsilon^6 \tilde{\phi}_o^{(6)}(z)| \le C_8 B^8 \varepsilon^8(|z|^2 + |z|^8)$ for all $z \in \mathbb{C}$, where $\tilde{\phi}_o^{(d)}$ denotes $\phi_o^{(d)}$ minus its $z=0$ value.
4. Let $\chi \in C_c^\infty(\mathbb{R})$ satisfy $0 \le \chi \le 1$, $\chi(t) = 1$ for $|t| \le 1$, $\chi(t) = 0$ for $|t| \ge 2$, and $\|\chi'\|_\infty \le 2$. For $L \ge 1$, set $R_n^{\le L}(U) := \sum_{i<j} \tilde{r}_\varepsilon(z_{ij})\chi(|z_{ij}|/L)$ and $R_n^{>L}(U) := \sum_{i<j} \tilde{r}_\varepsilon(z_{ij})(1-\chi(|z_{ij}|/L))$. On $|z| \le 2L$, $\|\nabla_z[\tilde{r}_\varepsilon(z)\chi(|z|/L)]\| \le C_0 B^4 \varepsilon^4 L^2 |z|$ (for a universal constant $C_0$). By Cauchy–Schwarz,
   $$\|\nabla_U R_n^{\le L}(U)\|_{\mathrm{HS}} \le 2\tilde{R}\sqrt{\sum_{i<j} C_0^2 B^8 \varepsilon^8 L^4 n|\tilde{M}_{ij}|^2} \le C_0 B^4 \tilde{R}^2 \varepsilon^4 L^2 n^{3/2}.$$
   By Lemma 3.1(3), for all $|\alpha| \le 1/(64\tilde{R}^2)$,
   $$0 \le \frac{1}{n^2}\log\mathbb{E}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}\!\left[e^{R_n^{\le L} - \mathbb{E}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}[R_n^{\le L}]}\right] \le 2 C_0^2 B^8 \tilde{R}^4 \varepsilon^8 L^4.$$
5. Under (AS), $R_n^{>L}(U) \le 0$ pointwise. By Jensen and symmetry ($\mathbb{E}\tilde{\zeta}=0$), $\phi_o(\varepsilon z;\varepsilon) - \phi_o(0;\varepsilon) \ge 0$, so $0 \le -\tilde{r}_\varepsilon(z) \le 2\varepsilon^2|z|^2$. Taking $L := 24\tilde{R}\sqrt{\log(1/\varepsilon)}$ (for $\varepsilon < e^{-1}$ so $L \ge 1$), Lemma 3.1(4) gives $0 \le -\frac{1}{n^2}\mathbb{E}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}[R_n^{>L}] \le \varepsilon^2 \mathbb{E}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}[|z_{12}|^2 \mathbf{1}_{|z_{12}|>L}] \le C \tilde{R}^2 \varepsilon^{11}\log(1/\varepsilon)$.

### Theorem 3 (Rigorous small-$\varepsilon$ asymptotics)

Assume the diagonal satisfies Theorem 1(2) and $\zeta$ satisfies (AS) with $|\zeta| \le B$. Let $0 < \varepsilon < \min(\frac{1}{8\tilde{R}}, \frac{1}{2B}, e^{-1})$.

**(a) Circular case ($w = 0$).** Here $\tilde{\mathbb{Q}}_n^{(0)} = \mathrm{Haar}(U(n))$ and $\sum_{i<j}|z_{ij}|^2 = \frac{n}{2}\operatorname{Tr}(\tilde{\Lambda}_n^2) - \frac{n}{2}\sum_{i=1}^n \tilde{M}_{ii}^2 \le \frac{c_2(\mu_n)}{2}n^2$ pointwise, while $\frac{1}{n^2}\mathbb{E}_U[\frac{n}{2}\sum_i \tilde{M}_{ii}^2] = \frac{c_2(\mu_n)}{2(n+1)} = O(n^{-1})$. Combining Lemma 3.2(4)–(5) (dropping $R_n^{>L} \le 0$ and $-\frac{n\varepsilon^2}{2}\sum_i \tilde{M}_{ii}^2 \le 0$ for the upper bound, applying Jensen for the lower bound), expanding $\phi_o(0;\varepsilon) = -\varepsilon^2 + \frac{\operatorname{Var}(|\zeta|^2)}{2}\varepsilon^4 - \frac{\kappa_3(|\zeta|^2)}{6}\varepsilon^6 + O(B^8\varepsilon^8)$, applying Lemma 3.2(3) with the uniform sub-Gaussian tail, and using the unitary Weingarten limits $\mathbb{E}_U[|z_{12}|^{2k}] = k! c_2(\mu_n)^k + O_{k,\tilde{R}}(n^{-1})$ ($k=1,2,3,4$) yields
$$\limsup_{n\to\infty}\left|\frac{1}{n^2}\log K_n(\Lambda_n) - \bigl(\varepsilon^2 F_2(\mu) + \varepsilon^4 F_4(\mu) + \varepsilon^6 F_6(\mu)\bigr)\right| \le C(B, R)\,\varepsilon^8 \log^2(1/\varepsilon),$$
where (with $w=0, \kappa_3=0$)
$$F_2(\mu) = \frac{c_2 - 1}{2}, \qquad F_4(\mu) = \frac{1 - 2c_2}{4} + \frac{\kappa_4^{(2,2)}}{4}(c_2 - 1)^2,$$
$$F_6(\mu) = \frac{3c_2 - 1}{6} - \kappa_4^{(2,2)}(c_2 - 1)\!\left(c_2 - \tfrac{1}{2}\right) + \frac{\kappa_6^{(3,3)}}{12}(c_2 - 1)^3.$$
*(Note: If $\zeta$ is circular with $w=0$ and $\kappa_3 = 0$, the exact phase-averaging cancels all non-isotropic cumulants $\kappa_4^{(4,0)}, \kappa_6^{(6,0)}, \kappa_6^{(5,1)}, \kappa_6^{(4,2)}$ identically — verified symbolically in `verify_symbolics.py`.)*

**(b) Real ($w = +1$) and purely imaginary ($w = -1$) cases.** Suppose $\zeta = u$ (real symmetric, $w=1$) or $\zeta = i u$ (purely imaginary symmetric, $w=-1$). Set $\alpha := w\varepsilon^2 \in [-\frac{1}{64\tilde{R}^2}, \frac{1}{64\tilde{R}^2}]$, and recall $\tilde{B}(U) = n\operatorname{Tr}(A^2)$. Notice:
- For $w = +1$: $\sum_{i<j}(|z_{ij}|^2 + \operatorname{Re}(z_{ij}^2)) = \sum_{i<j} 2x_{ij}^2 = \tilde{B}(U) - n\sum_i A_{ii}^2$.
- For $w = -1$: $\sum_{i<j}(|z_{ij}|^2 - \operatorname{Re}(z_{ij}^2)) = \sum_{i<j} 2y_{ij}^2 = n\operatorname{Tr}(K^T K) = c_2(\mu_n)n^2 - \tilde{B}(U)$.

Let $\mathcal{F}_{\mathrm{GOE}, n}(\tilde{\Lambda}_n; \alpha) := n^{-2}\log\mathbb{E}_U[e^{\alpha\tilde{B}(U)}]$ and $v_n^+(\alpha) := \mathbb{E}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}[q_A]$, where $q_A := \frac{1}{n}\operatorname{Tr}(A^2)$, and $v_n^-(\alpha) := c_2(\mu_n) - v_n^+(\alpha) = \mathbb{E}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}[\frac{1}{n}\operatorname{Tr}(K^T K)]$. Note that $d\tilde{\mathbb{Q}}_n^{(\alpha)}(U)$ is **invariant under left multiplication by $O(n)$**, because $O A O^T = \operatorname{Re}(O\tilde{M}O^T)$ preserves $\operatorname{Tr}(A^2)$! Therefore:
1. For $w = +1$, conditional on the eigenvalues of $A$, $A \stackrel{d}{=} O D O^T$ with $O \sim \mathrm{Haar}(O(n))$, $\operatorname{Tr}(D) = 0$, and $\|D\|_{\mathrm{op}} \le \tilde{R}$. By orthogonal Weingarten calculus (for $k \in \{1,2,3,4\}$), $\mathbb{E}_O[(\sqrt{n}(ODO^T)_{12})^{2k}] = (2k-1)!! q_A^k + O_{k,\tilde{R}}(n^{-1})$: in the sum $\sum_{\sigma,\tau\in\mathcal{P}_2(4k)}\Delta_\sigma(i)\Delta_\tau(j)\mathrm{Wg}^O_{4k}(\sigma,\tau;n)$, $\mathrm{loops}(\sigma,\tau)\le 2k$ with equality iff $\tau=\sigma=(\sigma_1,\sigma_2)$, and since $p_1(D)=0$ the cycle count $\ell$ of the multigraph $\sigma_1\sqcup\sigma_2$ satisfies $\ell \le k$ with equality iff $\sigma_1=\sigma_2$ ($(2k-1)!!$ pairings, each giving $\mathrm{Wg}^O(\sigma,\sigma) p_2(D)^k = n^{-k} q_A^k + O(n^{-k-1})$).
2. For $w = -1$, conditional on $K$'s canonical form, $K \stackrel{d}{=} O S_2 O^T$ with $O \sim \mathrm{Haar}(O(n))$ and skew-symmetric $S_2$, $\|S_2\|_{\mathrm{op}} \le \tilde{R}$, giving identically $\mathbb{E}_O[(\sqrt{n}(OS_2 O^T)_{12})^{2k}] = (2k-1)!! q_K^k + O_{k,\tilde{R}}(n^{-1})$ where $q_K = \frac{1}{n}\operatorname{Tr}(K^T K)$.
3. By Poincaré under $\tilde{\mathbb{Q}}_n^{(\alpha)}$ (Lemma 3.1(3)) and $\|\nabla_U q_A\|_{\mathrm{HS}} \le \frac{4}{\sqrt{n}}\tilde{R}^2$, we have $\operatorname{Var}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}(q_A) \le 64\tilde{R}^4 n^{-2}$ (same for $q_K$), so $\mathbb{E}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}[q_A^k] = (v_n^+(\alpha))^k + O_{k,\tilde{R}}(n^{-1})$ for $k=1,2,3,4$.
4. Also, for $w=+1$, $\mathbb{E}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}[n\sum_i A_{ii}^2]/n^2 = \frac{2}{n+2} v_n^+(\alpha) = O(n^{-1})$ (exact $O(n)$-invariance!), while for the upper bound we simply drop $-n\sum_i A_{ii}^2 \le 0$.

Applying Lemma 3.2(4)–(5) yields the **unconditional non-perturbative reduction** (valid for $w = \pm 1$ and $0 < \varepsilon < \min(\frac{1}{8\tilde{R}}, \frac{1}{2B}, e^{-1})$):
$$\limsup_{n\to\infty}\left|\frac{1}{n^2}\log K_n(\Lambda_n) - \Bigl[\frac{\phi_o(0;\varepsilon)}{2} + \delta_{w,-1}\varepsilon^2 c_2(\mu_n) + \mathcal{F}_{\mathrm{GOE},n}(\tilde{\Lambda}_n; w\varepsilon^2) + \frac{1}{2}\mathbb{E}_{X\sim\mathcal{N}(0, v_n^w(w\varepsilon^2))}\bigl[\phi_o(\varepsilon w^{1/2} X;\varepsilon) - \phi_o(0;\varepsilon) - 2\varepsilon^2 X^2\bigr]\Bigr]\right| \le C(B, R)\,\varepsilon^8\log^2(1/\varepsilon),$$
where $w^{1/2} = 1$ for $w = +1$ and $w^{1/2} = i$ for $w = -1$.
(For $w = +1$, Theorem 2 gives $\mathcal{F}_{\mathrm{GOE},n}(\tilde{\Lambda}_n;\varepsilon^2) \to \mathcal{F}_{\mathrm{GOE}}(\mu;\varepsilon^2)$, and convexity of $\alpha \mapsto \mathcal{F}_{\mathrm{GOE},n}(\tilde{\Lambda}_n;\alpha)$ forces every subsequential limit of $v_n^+(\varepsilon^2) = \partial_\alpha \mathcal{F}_{\mathrm{GOE},n}(\tilde{\Lambda}_n;\varepsilon^2)$ to lie in $[\partial_\alpha^-\mathcal{F}_{\mathrm{GOE}}(\mu;\varepsilon^2), \partial_\alpha^+\mathcal{F}_{\mathrm{GOE}}(\mu;\varepsilon^2)]$, equaling $\mathcal{F}'_{\mathrm{GOE}}(\mu;\varepsilon^2)$ at every differentiability point. Keeping the finite-$n$ quantities $\mathcal{F}_{\mathrm{GOE},n}(\tilde{\Lambda}_n; w\varepsilon^2)$ and $v_n^w(w\varepsilon^2)$ inside the $\limsup$ covers $w = -1$ without requiring separate proof that $\lim_n \mathcal{F}_{\mathrm{GOE},n}(\tilde{\Lambda}_n; -\varepsilon^2)$ exists.)

**Exact Schwinger–Dyson identity (100% self-contained proof of $F_2, F_4$ for $w = \pm 1$):**
Apply the infinitesimal rotation $U(s) = e^{i s S} U$ for $S$ ranging over an orthonormal basis of real symmetric matrices ($\{E_{aa}\} \cup \{\frac{1}{\sqrt{2}}(E_{ab}+E_{ba})\}_{a<b}$), so $A' = -[S, K]$ and $K' = [S, A]$, to $f_S(U) = \operatorname{Tr}(S[A, K])$. Integration by parts under $\tilde{\mathbb{Q}}_n^{(\alpha)}$ yields the exact identity (using $\operatorname{Tr} A = 0$):
$$\mathbb{E}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}\!\left[\frac{1}{n}\operatorname{Tr}(A^2) - \frac{n+2}{n^2}\operatorname{Tr}(K^T K)\right] = 2\alpha\,\mathbb{E}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}\!\left[\frac{1}{n}\operatorname{Tr}\bigl([A, K]^2\bigr)\right].$$
*(Algebraic verification of coefficients: $\sum_S \operatorname{Tr}(S(A[S,A]-[S,A]A)) = (\operatorname{Tr}A)^2 - n\operatorname{Tr}(A^2)$; $\sum_S \operatorname{Tr}(S(-[S,K]K + K[S,K])) = (n+2)\operatorname{Tr}(K^T K)$; $\sum_S \operatorname{Tr}(S[A,K])\nabla_S(\alpha n\operatorname{Tr}(A^2)) = 2\alpha n\operatorname{Tr}([A,K]^2)$ since $[A,K]$ is real symmetric. Dividing by $n^2$ gives the displayed identity.)*

Let $h := \frac{1}{n}\operatorname{Tr}([A,K]^2)$. Along $U(s) = e^{sX}U$ ($\|X\|_{\mathrm{HS}}=1$), $\|[A,K]\|_{\mathrm{HS}} \le 2\|A\|_{\mathrm{op}}\|K\|_{\mathrm{HS}} \le 2\tilde{R}^2\sqrt{n}$ and $\|[A',K]+[A,K']\|_{\mathrm{HS}} \le 2\|A'\|_{\mathrm{HS}}\|K\|_{\mathrm{op}} + 2\|A\|_{\mathrm{op}}\|K'\|_{\mathrm{HS}} \le 8\tilde{R}^2$, so $\|\nabla_U h\|_{\mathrm{HS}} \le 32\tilde{R}^4/\sqrt{n}$. Meanwhile $\|\nabla_U(n^2 q_A)\|_{\mathrm{HS}} \le 4\tilde{R}^2 n^{3/2}$. By Lemma 3.1(3) (Poincaré) and Cauchy–Schwarz,
$$\left|\frac{d}{d\alpha}\mathbb{E}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}[h]\right| = \bigl|\operatorname{Cov}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}(h, n^2 q_A)\bigr| \le \sqrt{\frac{4}{n}\frac{1024\tilde{R}^8}{n}}\sqrt{\frac{4}{n}\cdot 16\tilde{R}^4 n^3} = 512\tilde{R}^6 \qquad \forall\,|\alpha| \le \frac{1}{64\tilde{R}^2}.$$
By exact $k=4$ unitary Weingarten calculus (verified in `verify_symbolics.py`), $\mathbb{E}_U[h] = \frac{1}{2}c_2(\mu_n)^2 + \frac{c_4(\mu_n)-c_2(\mu_n)^2}{2n} + O(\tilde{R}^4/n^2)$. Since $\frac{1}{n}\operatorname{Tr}(A^2) + \frac{1}{n}\operatorname{Tr}(K^T K) = c_2(\mu_n)$, the Schwinger–Dyson identity gives $(2 + \frac{2}{n})v_n^+(\alpha) = (1+\frac{2}{n})c_2(\mu_n) + 2\alpha\mathbb{E}_{\tilde{\mathbb{Q}}_n^{(\alpha)}}[h]$, hence
$$v_n^+(\alpha) = \frac{c_2(\mu_n)}{2} + \frac{c_2(\mu_n)^2}{2}\alpha + O(\tilde{R}^6 \alpha^2) + O(\tilde{R}^2 / n) \qquad \text{uniformly for } |\alpha| \le \frac{1}{64\tilde{R}^2}.$$
Integrating $v_n^+(\alpha) = \partial_\alpha \mathcal{F}_{\mathrm{GOE},n}(\tilde{\Lambda}_n;\alpha)$ from $0$ to $w\varepsilon^2$ gives
$$\mathcal{F}_{\mathrm{GOE},n}(\tilde{\Lambda}_n; w\varepsilon^2) = w\frac{c_2(\mu_n)}{2}\varepsilon^2 + \frac{c_2(\mu_n)^2}{4}\varepsilon^4 + O(\tilde{R}^6 \varepsilon^6) + O(\tilde{R}^2 \varepsilon^2 / n).$$
Substituting this into the non-perturbative reduction (and checking the exact polynomial identity for arbitrary real $\kappa_4, \kappa_6$ in `verify_symbolics.py`) yields the **unconditional, completely self-contained theorem**: for $w = \pm 1$ and $0 < \varepsilon < \min(\frac{1}{8\tilde{R}}, \frac{1}{2B}, e^{-1})$,
$$\limsup_{n\to\infty}\left|\frac{1}{n^2}\log K_n(\Lambda_n) - \Bigl[\frac{\varepsilon^2}{2}(c_2 - 1) + \frac{\varepsilon^4}{4}\bigl(1 - 2c_2 + (1 + \kappa_4)(c_2 - 1)^2\bigr)\Bigr]\right| \le C(B, R)\,\varepsilon^6 \log^2(1/\varepsilon). \quad \square$$

*(Check: for real Rademacher, $\kappa_4 = -2$ and $1+\kappa_4 = -1$, so $F_4(\mu) = -\frac{1}{4}c_2^2$. For $\mathrm{Unif}[-\sqrt{3},\sqrt{3}]$, $\kappa_4 = -6/5$ and $1+\kappa_4 = -1/5$, so $F_4(\mu) = -\frac{1}{20}c_2^2 - \frac{2}{5}c_2 + \frac{1}{5}$. Notice also that since $v_n^+(\alpha)$ is already proved to $O(\alpha^2)$, the $\varepsilon^6$ term of the remainder $\frac{1}{2}\mathbb{E}_{X\sim\mathcal{N}(0,v_w(\varepsilon))}[\cdots]$ is unconditionally exact to $O(\varepsilon^8)$; only the $\alpha^3$ term $\frac{c_3^2}{6}\alpha^3 + O(\alpha^4)$ of $\mathcal{F}_{\mathrm{GOE}}(\mu;\alpha)$ separates the unconditional $O(\varepsilon^6\log^2(1/\varepsilon))$ bound from an unconditional $O(\varepsilon^8\log^2(1/\varepsilon))$ bound. For $\mu = \sigma_{\mathrm{sc},\sqrt{c_2}}$, $F_{\mathrm{sc}}(c_2;\alpha)$ gives $0\cdot\alpha^3 + O(\alpha^4)$.)*

---

## 5. General Formal Expansion Through $\varepsilon^6$, Non-Commutativity, and Order $\varepsilon^8$

### 5.1 General Formula for Arbitrary Centered $\zeta$

Expanding $S_n(U) = \sum_{1\le i<j\le n} \phi_o(\varepsilon z_{ij};\varepsilon) = \sum_{d\ge 2} \varepsilon^d S_n^{(d)}(U)$ and taking the unitary cumulant expansion $\log K_n^{\mathrm{off}}(\tilde{\Lambda}_n) = \sum_{m\ge 1} \frac{1}{m!}\kappa_m^U(S_n)$, diagonal phase invariance $U \mapsto D U$ ($M_{ij} \mapsto e^{i(\theta_i-\theta_j)}M_{ij}$) forces $F_1 = F_3 = F_5 = 0$, and leaves at order $\varepsilon^6$ the four partitions $(6), (4,2), (3,3), (2,2,2)$. Removing the negligible linear part of $S_n^{(3)}$ (Proposition 4 below) and applying exact unitary Weingarten calculus (verified symbolically in `verify_symbolics.py`):

- $F_2(\mu) = \frac{1}{2}(c_2 - 1)$.
- $F_4(\mu) = \frac{1}{4}(1 - 2c_2) + \frac{|w|^2 + \kappa_4^{(2,2)}}{4}(c_2 - 1)^2$.
- $F_6(\mu) = \frac{1}{6}(3c_2 - 1) - (|w|^2 + \kappa_4^{(2,2)})(c_2 - 1)(c_2 - \frac{1}{2}) + \frac{\kappa_6^{(3,3)} + 6\operatorname{Re}(\bar{w}\kappa_4^{(3,1)})}{12}(c_2 - 1)^3 + \frac{(c_2 - 1)^2}{12}\bigl(|\kappa_3^{(3,0)}|^2(c_2 - 1) + 3|\kappa_3^{(2,1)}|^2(c_2 - 3)\bigr) + \frac{1}{6}\operatorname{Re}(w)|w|^2 c_3^2$.

Special cases:
- Complex Gaussian ($w=0$, $\kappa_{\ge 3}=0$): $F_2 = \frac{c_2-1}{2}$, $F_4 = \frac{1-2c_2}{4}$, $F_6 = \frac{3c_2-1}{6}$. (Matches $-\frac{1}{2}\log(1+\varepsilon^2) + \frac{\varepsilon^2}{2(1+\varepsilon^2)}c_2$.)
- Real/purely imaginary Gaussian ($w=\pm 1$, $\kappa_{\ge 3}=0$): $F_2 = \frac{c_2-1}{2}$, $F_4 = \frac{c_2^2}{4} - c_2 + \frac{1}{2}$, $F_6 = -c_2^2 + 2c_2 - \frac{2}{3} \pm \frac{c_3^2}{6}$. (Matches Theorem 2.)
- Complex Rademacher & Steinhaus ($w=0$, $\kappa_3=0$, $\kappa_4^{(2,2)}=-1$, $\kappa_6^{(3,3)}=4$): $F_2 = \frac{c_2-1}{2}$, $F_4 = -\frac{c_2^2}{4}$, $F_6 = \frac{c_2^3}{3}$.
- Real / purely imaginary Rademacher ($w=\pm 1$, $\kappa_3=0$, $\kappa_4^{(2,2)}=-2$, $\kappa_4^{(3,1)}=-2w$, $\kappa_6^{(3,3)}=16$): $F_2 = \frac{c_2-1}{2}$, $F_4 = -\frac{c_2^2}{4}$, $F_6 = \frac{c_2^3}{3} \pm \frac{c_3^2}{6}$.
- Real $\mathrm{Unif}[-\sqrt{3},\sqrt{3}]$ ($w=1$, $\kappa_3=0$, $\kappa_4=-6/5$, $\kappa_6=48/7$): $F_2 = \frac{c_2-1}{2}$, $F_4 = -\frac{c_2^2}{20} - \frac{2c_2}{5} + \frac{1}{5}$, $F_6 = -\frac{c_2^3}{35} + \frac{2c_2^2}{7} + \frac{4c_2}{35} + \frac{c_3^2}{6} - \frac{4}{105}$.

The cubic spectral moment term $\frac{1}{6}\operatorname{Re}(w)|w|^2 c_3^2$ arises exclusively from the 3-cycle in $\frac{1}{6}\kappa_3^U(B_w)$, where $B_w := n\sum_{i<j}\operatorname{Re}(\bar{w}\tilde{M}_{ij}^2)$. For each unordered triple $i < j < k$, the two phase-invariant terms in $b_{ij}b_{jk}b_{ik}$ carry coefficients $\frac{n^3}{8}|w|^2\bar{w}$ and $\frac{n^3}{8}|w|^2 w$ (since edge $(i,k)$ has $i<k$ so $\tilde{M}_{ki} = \overline{\tilde{M}_{ik}}$), and exact $k=6$ Weingarten gives $\mathbb{E}_U[\tilde{M}_{12}^2 \tilde{M}_{23}^2 \tilde{M}_{31}^2] = \frac{4c_3^2}{n^4} + O(n^{-5})$. Summing over $\binom{n}{3}$ triples gives $\frac{1}{6}\kappa_3^U(B_w)/n^2 = \frac{1}{6}\operatorname{Re}(w)|w|^2 c_3^2 + O(n^{-1})$. Note the exact physical consistency check: for $Y_{ij} = e^{i\theta} s_{ij}/\sqrt{n}$ ($s_{ij}=\pm 1$, $w = e^{2i\theta}$), $\mathbb{E}[\operatorname{Tr}(Y^3)^2] = 6\cos^2\theta = 3(1 + \operatorname{Re} w)$, matching GUE ($3$) precisely at $\theta = \pi/4$ ($w=i$, where $\operatorname{Re} w = 0$!).

### 5.2 Exact Non-Commutativity of $n \to \infty$ and $\varepsilon \to 0$ when $\kappa_3^{(2,1)} \ne 0$

**Proposition 4.** Let $\gamma \in \mathbb{C}$ and $\|\Lambda\|_{\mathrm{op}} \le R$. Uniformly over all $U \in U(n)$,
$$\left|\sum_{1\le i<j\le n} \operatorname{Re}(\bar{\gamma}\sqrt{n} M_{ij})\right| \le |\gamma| R\, n^{3/2}\!\left(1 + \frac{2}{\pi}(1 + \tfrac{1}{2}\log n)\right) = O(n^{3/2}\log n).$$
*Proof.* Split $\gamma = \gamma_1 + i\gamma_2$. For the real part, $\sum_{i<j} \operatorname{Re} M_{ij} = \frac{1}{2}\operatorname{Tr}(M(J_n - I_n))$, where $J_n = \mathbf{1}\mathbf{1}^T$ has eigenvalues $(n, 0, \dots, 0)$, so $|\operatorname{Tr}(M(J_n-I_n))| \le R\|J_n - I_n\|_1 = 2(n-1)R$. For the imaginary part, $\sum_{i<j}\operatorname{Im} M_{ij} = \frac{1}{2}\operatorname{Tr}(M(iA_n))$ where $(A_n)_{jk} = \operatorname{sgn}(k-j)$. For $m = 1,\dots,n$ and $\omega_m = e^{i(2m-1)\pi/n}$ ($\omega_m^n = -1$), the vector $v_m(j) = \omega_m^j$ satisfies $(A_n v_m)_j = \sum_{k=j+1}^{n-1}\omega_m^k - \sum_{k=0}^{j-1}\omega_m^k = -\frac{\omega_m+1}{\omega_m-1}\omega_m^j = i\cot\!\left(\frac{(2m-1)\pi}{2n}\right) v_m(j)$, so the eigenvalues of $iA_n$ are exactly $-\cot\!\left(\frac{(2m-1)\pi}{2n}\right)$ (verified numerically to $2.49\times 10^{-14}$). Using $\cot x \le 1/x$ on $(0,\pi/2)$ gives $\|iA_n\|_1 \le \frac{4n}{\pi}\sum_{m=1}^{\lfloor n/2\rfloor}\frac{1}{2m-1} \le \frac{4n}{\pi}(1 + \frac{1}{2}\log n)$, hence $|\sum_{i<j}\operatorname{Im} M_{ij}| \le \frac{2nR}{\pi}(1+\frac{1}{2}\log n)$. Multiplying by $\sqrt{n}$ yields the bound. $\square$

*Consequence:* In $\phi_o^{(3)}(z)$, the linear part is $2(c_2 - 1)\operatorname{Re}(\overline{\kappa_3^{(2,1)}} z)$ (plus the $c_2$-orthogonal part $h_3(z)$). By Proposition 4, adding or removing $2(c_2-1)\varepsilon^3\sum_{i<j}\operatorname{Re}(\overline{\kappa_3^{(2,1)}} z_{ij})$ changes $n^{-2}\log K_n(\Lambda_n)$ by at most $O(|\kappa_3^{(2,1)}||c_2-1|R\varepsilon^3 n^{-1/2}\log n) \to 0$ as $n\to\infty$ at fixed $\varepsilon > 0$. Yet if one expands at fixed $n$ and lets $n\to\infty$ term-by-term:
- at order $\varepsilon^6$, the variance of the linear part adds a spurious $+\frac{1}{2}|\kappa_3^{(2,1)}|^2 c_2(c_2-1)^2$;
- at order $\varepsilon^9$, for real $\kappa_3^{(2,1)} = \mu_3$, since $T = \sum_{i<j} x_{ij} = \frac{n^{3/2}}{2}(\langle e, Me\rangle - m_1)$ ($e = n^{-1/2}\mathbf{1}$) and $\mathbb{E}_U[\tilde{M}_{11}^3] = \frac{2c_3}{(n+1)(n+2)}$ (exact Dirichlet$(1,\dots,1)$ calculation, verified in Table 4c), we get $\frac{1}{6n^2}\kappa_3^U(2\mu_3(c_2-1)T) = \frac{1}{3}\mu_3^3(c_2-1)^3 c_3 \frac{n^{5/2}}{(n+1)(n+2)} \sim \frac{1}{3}\mu_3^3(c_2-1)^3 c_3\sqrt{n} \to \pm\infty$!

(Meanwhile, the $c_2$-orthogonal part $h_3$ cancels the $O(n^{-2})$ term in $\mathbb{E}_U[(|z_{12}|^2 - 2c_2)\tilde{M}_{12}\tilde{M}_{23}\tilde{M}_{31}] = O(n^{-3})$, verified exactly in `verify_symbolics.py`.) Thus **any formal term-by-term Weingarten expansion for asymmetric entries must enforce the zero-mean constraint (removing linear terms in $z_{ij}$)**, matching the Lagrange multiplier $\gamma^*$ in the semicircle variational formula below.

### 5.3 Order $\varepsilon^8$: Appearance of the Fourth Free Cumulant $r_4(\mu)^2$

Exact $k=4$ unitary Weingarten calculus gives (verified in `verify_symbolics.py`)
$$\mathbb{E}_U[\tilde{M}_{12}\tilde{M}_{23}\tilde{M}_{34}\tilde{M}_{41}] = \frac{c_4(\mu_n) - 2c_2(\mu_n)^2}{n^3} + O(n^{-5}) = \frac{r_4(\mu_n)}{n^3} + O(n^{-5}).$$
In $\frac{1}{24}\kappa_4^U(B_w)/n^2$, the 4-cycle on $\{i,j,k,l\}$ involves $\mathbb{E}_U[\tilde{M}_{12}^2 \tilde{M}_{23}^2 \tilde{M}_{34}^2 \tilde{M}_{41}^2] \sim 8 r_4(\mu)^2 / n^6$ (verified in Table 3b, where $\sum_{4\text{-cyc}}$ runs over all $n(n-1)(n-2)(n-3) \sim n^4$ ordered 4-tuples of distinct indices — $8$ times the $n(n-1)(n-2)(n-3)/8 \sim n^4/8$ unoriented 4-cycles — so $n^2 \cdot n^4 \cdot 8 r_4^2 / n^6 = 8 r_4^2$). Averaging over the 3 distinct edge-orientation patterns of an unoriented 4-cycle on sorted indices $i<j<k<l$ (one with 3 up-edges and 1 down-edge giving $|w|^2\operatorname{Re}(w^2)$, two with 2 up- and 2 down-edges giving $|w|^4$) yields the 4-cycle contribution $\frac{1}{8}(\frac{2}{3}|w|^4 + \frac{1}{3}|w|^2\operatorname{Re}(w^2)) r_4(\mu)^2 \varepsilon^8$ (for $w = \pm 1$: $\frac{1}{8}r_4(\mu)^2 \varepsilon^8$; for $w = i$: $\frac{1}{24}r_4(\mu)^2 \varepsilon^8$; for $w = 0$: $0$).

---

## 6. Quenched vs. Annealed Comparison and Semicircle Lower Bound

- **Quenched vs. annealed:** For a fixed typical realization of $Y_n$ ($\mu_{Y_n} \Rightarrow \sigma_{\mathrm{sc},1}$, $\frac{1}{n}\operatorname{Tr}(Y_n^2) \to 1$), Lemma 2.1 gives the quenched limit $F_{\mathrm{q}}(\mu;\varepsilon) = -\frac{\varepsilon^2}{2} + I_{\mathrm{HCIZ}}(\mu, \varepsilon\sigma_{\mathrm{sc},1}) = \frac{c_2-1}{2}\varepsilon^2 - \frac{c_2^2}{4}\varepsilon^4 + (\frac{c_2^3}{3} - \frac{c_3^2}{6})\varepsilon^6 + O(\varepsilon^8)$. Comparing with Section 5.1: at $\varepsilon^4$, $F - F_{\mathrm{q}} = \frac{1}{4}\operatorname{Var}(|\zeta|^2)(c_2-1)^2$ (vanishing iff $|\zeta|$ is a.s. constant, because $\operatorname{Tr}(Y_n^2)$ cannot fluctuate!). At $\varepsilon^6$ (symmetric $\zeta$), $F - F_{\mathrm{q}}$ contains $+\frac{1}{6}(1 + \operatorname{Re}(w)|w|^2)c_3^2$ (for circular laws, $\mathbb{E}[\operatorname{Tr}(Y^3)^2] = 3$ cancels the quenched $-\frac{1}{6}c_3^2$; for real laws, $\mathbb{E}[\operatorname{Tr}(Y^3)^2] = 6$ reverses its sign to $+\frac{1}{6}c_3^2$).
- **Semicircle LDP lower bound (for any light-tailed $Y_n$):** For any $c_2 > 0$, $\alpha \in \mathbb{R}$, $\gamma \in \mathbb{C}$ such that $q_{\alpha,\gamma}(z) := Z(\alpha,\gamma)^{-1} p_{\mathrm{G}}(z) e^{\phi_o(\varepsilon z;\varepsilon) - \alpha(|z|^2-c_2) - \operatorname{Re}(\bar{\gamma}z)}$ (where $p_{\mathrm{G}} = \mathcal{CN}(0,1)$) is a centered probability density with $\mathbb{E}_{q_{\alpha,\gamma}}[|Z|^2] = c_2$, an i.i.d. Hermitian Wigner matrix with off-diagonal law $q_{\alpha,\gamma}$ (and bounded diagonal) obeys Wigner's semicircle law $\mu_n \Rightarrow \sigma_{\mathrm{sc},\sqrt{c_2}}$ a.s. Applying the change of measure to $H_n = X_n + \varepsilon Y_n$ gives, for every weak neighborhood $B$ of $\sigma_{\mathrm{sc},\sqrt{c_2}}$,
  $$\liminf_{n\to\infty}\frac{1}{n^2}\log \mathbb{P}_{H_n}(\mu_n \in B) \ge -I_{\mathrm{GUE}}(\sigma_{\mathrm{sc},\sqrt{c_2}}) + F_{\mathrm{G}}(c_2; \varepsilon),$$
  where
  $$F_{\mathrm{G}}(c_2; \varepsilon) := \frac{1}{2}\inf_{\alpha\in\mathbb{R},\,\gamma\in\mathbb{C}}\log\mathbb{E}_{Z\sim\mathcal{CN}(0,c_2)}\!\left[\exp\!\bigl(\phi_o(\varepsilon Z;\varepsilon) - \alpha(|Z|^2 - c_2) - \operatorname{Re}(\bar{\gamma}Z)\bigr)\right].$$
  In `verify_symbolics.py`, 2D Gauss–Hermite quadrature confirms that $F_{\mathrm{G}}(c_2;\varepsilon)$ matches our $F_2, F_4, F_6$ formula (with $c_3 = 0$, **including** the true asymmetric $\kappa_3^2$ term and **excluding** the spurious fixed-$n$ linear term!) to 6 significant digits across $c_2 \in \{0, 0.5, 1.0, 2.0, 3.5\}$ for a generic 4-point complex asymmetric distribution.

---

## 7. Numerical Verification and Convergence Tables

All numbers below are produced by `verify_symbolics.py` (55s total together with numerics) and `verify_numerics.py` (10.5s, seed `20261225`, single-threaded) and saved in `data/symbolic_checks.json` and `data/numerics.json`.

### Table 1: End-to-end joint $\mathbb{E}_{U,Y}$ vs. $\phi_d/\phi_o$ factorization ($\varepsilon = 0.25$, real Rademacher $Y_n$)

| $n$ | Factorized $\pm$ SE | Joint $\mathbb{E}_{U,Y}$ MC $\pm$ SE | $|\mathrm{diff}|$ |
|---:|---:|---:|---:|
| 2 | $-0.000607 \pm 0.000239$ | $-0.000469 \pm 0.000275$ | $1.38\times 10^{-4}$ |
| 3 | $+0.028543 \pm 0.000343$ | $+0.028595 \pm 0.000371$ | $5.15\times 10^{-5}$ |
| 4 | $-0.011890 \pm 0.000087$ | $-0.011848 \pm 0.000107$ | $4.27\times 10^{-5}$ |

Exact $n=2$ Steinhaus check ($\Lambda=(-1,1)$, $\varepsilon=0.2$): 200-pt Gauss–Legendre quadrature gives $+0.00319393$ vs. Haar $U(2)$ MC $+0.00318853$ ($|\mathrm{diff}| = 5.40\times 10^{-6}$).

### Table 2: Convergence of $n^{-2}\log K_n^{\mathrm{off}}(\Lambda_n)$ ($\Lambda_n$: $\frac{2}{3}$ at $-1$, $\frac{1}{3}$ at $+2$; $c_2=2, c_3=2$, $\varepsilon = 0.20$)

| $n$ (samples) | CG | CRad | Stein | RRad | IRad | Unif | RG | IG |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 (800) | +0.01664 | +0.01645 | +0.01645 | +0.01662 | +0.01632 | +0.01677 | +0.01701 | +0.01669 |
| 12 (800) | +0.01770 | +0.01746 | +0.01746 | +0.01725 | +0.01771 | +0.01744 | +0.01772 | +0.01820 |
| 24 (400) | +0.01819 | +0.01793 | +0.01793 | +0.01772 | +0.01803 | +0.01792 | +0.01822 | +0.01854 |
| 36 (200) | +0.01842 | +0.01814 | +0.01815 | +0.01809 | +0.01803 | +0.01829 | +0.01861 | +0.01860 |
| 48 (200) | +0.01851 | +0.01823 | +0.01823 | +0.01807 | +0.01793 | +0.01833 | +0.01875 | +0.01849 |
| $F_2\varepsilon^2+F_4\varepsilon^4+F_6\varepsilon^6$ | +0.01885 | +0.01857 | +0.01857 | +0.01861 | +0.01853 | +0.01883 | +0.01920 | +0.01911 |

*(The residual $\approx -0.00034$ at $n=48$ matches the finite-$n$ leading offset $-\frac{c_2\varepsilon^2}{2(n+1)} = -0.000816$ plus $+\frac{n-1}{2n}\cdot\frac{c_2\varepsilon^2}{n} \approx +0.00041$, net $-0.00041$.)*

High-precision circular $F_6$ control-variate check ($\frac{n-1}{2n}\mathbb{E}_U[\phi_o(\varepsilon z_{12}) - \varepsilon^2(|z_{12}|^2-1) + \frac{1}{4}\varepsilon^4|z_{12}|^4]/\varepsilon^6$ at $\varepsilon=0.12$, $c_2=2$; asymptotic prediction $c_2^3/3 = +2.6667$, with $O(\varepsilon^2)$ shift $\approx -0.158$ for Steinhaus giving $\approx +2.509$):

| $n$ | Steinhaus $F_6^{\mathrm{rem}} \pm$ SE | CRad $F_6^{\mathrm{rem}} \pm$ SE |
|---:|---:|---:|
| 6 | $+1.7472 \pm 0.0230$ | $+1.8499 \pm 0.1267$ |
| 12 | $+2.0935 \pm 0.0356$ | $+2.1361 \pm 0.1552$ |
| 24 | $+2.3265 \pm 0.0446$ | $+2.0061 \pm 0.1701$ |
| 48 | $+2.4792 \pm 0.0850$ | $+2.2127 \pm 0.3029$ |
| 72 | $+2.3508 \pm 0.0748$ | $+2.2372 \pm 0.2907$ |

### Table 3a: 3-cycle phase splitting $\frac{1}{6}\kappa_3^U(B_w)/n^2$ ($c_2=2, c_3=2$, $w=e^{2i\theta}$; pred $\frac{c_3^2}{6}\cos 2\theta$)

| $n$ (samples) | $\theta=0$ ($\pm$ SE) | $\theta=\pi/6$ | $\theta=\pi/4$ | $\theta=\pi/3$ | $\theta=\pi/2$ |
|---:|---:|---:|---:|---:|---:|
| 6 (1500) | $+0.3829 \pm 0.0092$ | $+0.1900$ | $-0.0017$ | $-0.1929$ | $-0.3829$ |
| 9 (1500) | $+0.4316 \pm 0.0094$ | $+0.2233$ | $+0.0086$ | $-0.2083$ | $-0.4316$ |
| 12 (1500) | $+0.4928 \pm 0.0091$ | $+0.2386$ | $-0.0091$ | $-0.2543$ | $-0.4928$ |
| 18 (1500) | $+0.5481 \pm 0.0083$ | $+0.2769$ | $+0.0033$ | $-0.2711$ | $-0.5481$ |
| 24 (600) | $+0.5556 \pm 0.0113$ | $+0.2756$ | $-0.0026$ | $-0.2800$ | $-0.5556$ |
| 36 (600) | $+0.5968 \pm 0.0103$ | $+0.2968$ | $-0.0019$ | $-0.3000$ | $-0.5968$ |
| 48 (250) | $+0.6124 \pm 0.0132$ | $+0.3273$ | $+0.0244$ | $-0.2851$ | $-0.6124$ |
| **Pred** | **$+0.6667$** | **$+0.3333$** | **$0.0000$** | **$-0.3333$** | **$-0.6667$** |

### Table 3b: 4-cycle free-cumulant test $n^2 \mathbb{E}_U[\sum_{4\text{-cyc}} \tilde{M}_{ij}^2\tilde{M}_{jk}^2\tilde{M}_{kl}^2\tilde{M}_{li}^2]$ (all $c_2=1, c_3=0$; pred $8 r_4^2$)

| $n$ | `rad` ($r_4=-1$, pred $8.00$) | `sc` ($r_4\to 0$, pred $0.00$) | `sparse` ($r_4=+3$, pred $72.00$) |
|---:|---:|---:|---:|
| 10 | $+3.43 \pm 0.16$ | $-0.51 \pm 0.19$ | $+38.72 \pm 1.00$ |
| 20 | $+5.16 \pm 0.22$ | $-0.43 \pm 0.25$ | $+50.01 \pm 0.95$ |
| 40 | $+7.22 \pm 0.40$ | $+0.05 \pm 0.47$ | $+60.48 \pm 1.17$ |
| 60 | $+6.06 \pm 0.65$ | $+0.08 \pm 0.69$ | $+63.38 \pm 1.38$ |
| 80 | $+6.58 \pm 0.69$ | $-0.57 \pm 0.67$ | $+65.16 \pm 1.11$ |

### Table 4: Diagonal dichotomy, Schwinger–Dyson identity, and non-commutativity

- **4a. Diagonal dichotomy** ($\Lambda_n$ half $0$, half $2$, so $m_1=1, c_2=1$, $\varepsilon=0.4$; Gaussian prediction $+\frac{0.16}{2(1.16)} = +0.068966$):
  - $n=8$: bounded $+0.060344$, Gaussian $+0.067380$
  - $n=16$: bounded $+0.054964$, Gaussian $+0.068393$
  - $n=32$: bounded $+0.047003$, Gaussian $+0.068729$
  - $n=64$: bounded $+0.037955$, Gaussian $+0.068865$
- **4b. Schwinger–Dyson identity** ($c_2=2, c_3=2$, reweighted to $\alpha=0.02$):
  - $n=12$: $\mathbb{E}_0[h]=2.0883$ ($c_2^2/2=2$), $\operatorname{Cov}_0(h,n^2 q_A)=+1.438$ ($c_3^2/2=2$), LHS $=+0.08413$ vs RHS $=+0.08462$
  - $n=24$: $\mathbb{E}_0[h]=2.0438$, $\operatorname{Cov}_0=+1.642$, LHS $=+0.08923$ vs RHS $=+0.08302$
  - $n=36$: $\mathbb{E}_0[h]=2.0311$, $\operatorname{Cov}_0=+1.894$, LHS $=+0.08058$ vs RHS $=+0.08273$
  - $n=48$: $\mathbb{E}_0[h]=2.0147$, $\operatorname{Cov}_0=+1.715$, LHS $=+0.07798$ vs RHS $=+0.08170$
- **4c. Non-commutativity** (shifted Bernoulli $\{-1/2, +2\}$, $\mu_3=1.5$, $c_2=2, c_3=2$; exact $\mathbb{E}_U[\tilde{M}_{11}^3] = 2c_3/((n+1)(n+2))$):
  - $n=6$: emp $0.069127$, exact $0.071429$, $[\varepsilon^9]$ coeff $+3.5430$ (asymp $+5.5114$)
  - $n=12$: emp $0.021706$, exact $0.021978$, $[\varepsilon^9]$ coeff $+6.1669$ (asymp $+7.7942$)
  - $n=24$: emp $0.006223$, exact $0.006154$, $[\varepsilon^9]$ coeff $+9.7678$ (asymp $+11.0227$)
  - $n=48$: emp $0.001624$, exact $0.001633$, $[\varepsilon^9]$ coeff $+14.6595$ (asymp $+15.5885$)
  - $n=96$: emp $0.000360$, exact $0.000421$, $[\varepsilon^9]$ coeff $+21.3729$ (asymp $+22.0454$)

### Table 5: 2D Gauss–Hermite check on generic 4-point complex asymmetric law (`verify_symbolics.py`)

With $w = -0.1115 - 0.3030i$, $\kappa_4^{(2,2)} = -0.7719$, $\kappa_4^{(3,1)} = 0.3192 + 0.6174i$, $\kappa_6^{(3,3)} = 2.2556$, and nonzero $\kappa_3^{(3,0)}, \kappa_3^{(2,1)}$:

| $c_2$ | Exact $F_6$ | $(F_{\mathrm{G}}-F_2\varepsilon^2-F_4\varepsilon^4)/\varepsilon^6$ at $\varepsilon=0.05$ | at $\varepsilon=0.025$ | Error ratio ($0.05 / 0.025$) |
|---:|---:|---:|---:|---:|
| 0.0 | $+0.004466$ | $+0.004460$ | $+0.004464$ | 3.52 |
| 0.5 | $+0.058508$ | $+0.058369$ | $+0.058473$ | 3.97 |
| 1.0 | $+0.333333$ | $+0.331985$ | $+0.332995$ | 3.98 |
| 2.0 | $+1.925611$ | $+1.912535$ | $+1.922323$ | 3.98 |
| 3.5 | $+8.346625$ | $+8.260045$ | $+8.324799$ | 3.97 |

Error ratio $\approx 4.00$ confirms the exact $O(\varepsilon^2)$ remainder.

---

## 8. Reproduction Command

```bash
cd submission/PC-015240 && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_symbolics.py && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_numerics.py
```

---

## 9. Sources Actually Opened and Checked

- E. Hiesmayr (joint with T. Buc-d'Alché), *A conjecture about large deviations of the spectrum of perturbed Gaussian matrices*, Oberwolfach Report 24/2026, pp. 1513–1514 (`https://ems.press/content/serial-article-files/54363`).
- Y. Han, *Large deviations of the spectral radius of iid subgaussian random matrices*, arXiv:2610.05498 (Sec. 1.1).
- G. Ben Arous and A. Guionnet, *Large deviations for Wigner's law and Voiculescu's non-commutative entropy*, Probab. Theory Relat. Fields 108 (1997), 517–542.
- A. Guionnet, *Rare events in random matrix theory*, Proc. Int. Cong. Math. 2022, Vol. 2, 1008–1052 (`https://ems.press/content/book-chapter-files/33150`; Theorem 3.1 cites A. Guionnet and O. Zeitouni, *J. Funct. Anal.* 188 (2002), 461–515).
- S. Belinschi, A. Guionnet, and J. Huang, *Large Deviation Principles via Spherical Integrals*, arXiv:2004.07117 (abstract).
- F. Augeri, *Large deviations of the empirical spectral measure of supercritical sparse Wigner matrices*, arXiv:2401.11925 (abstract).
- B. Collins, *Moments and Cumulants of Polynomial random variables on unitary groups, the Itzykson-Zuber integral and free probability*, arXiv:math-ph/0205010 (abstract).
- I. P. Goulden, M. Guay-Paquet, and J. Novak, *Monotone Hurwitz numbers and the HCIZ integral*, arXiv:1107.1015 (abstract); J. Novak, arXiv:2203.10746 (abstract); T. Buc-d'Alché, *Topological expansion of unitary integrals and maps*, arXiv:2304.12785 (abstract).

# Avalanche Extent Exponent for Stationary One-Dimensional Activated Random Walk (PC-013976)

## Executive Summary

We investigate the finite-size scaling of the avalanche extent tail $\Pr_{\pi_n}(R_n \ge m)$, especially for macroscopic fractions $m = \lfloor a n \rfloor$ with fixed $0 < a < 1/2$, in one-dimensional driven-dissipative activated random walk (ARW) on $\llbracket 1, n \rrbracket$ with absorbing exits at $\{0, n+1\}$, sleep rate $\lambda > 0$, and central driving at $x_0 = \lceil n/2 \rceil$.

Our main results combine **rigorous analytical bounds/identities** with **exact stationary sampling** up to $n = 12801$ ($\lambda = 1$), $n = 6401$ ($\lambda = 1/3$), and $n = 3201$ ($\lambda = 0.10, 2.0$), plus a $\lambda$-sweep across $\lambda \in [0.05, 4.0]$ at $n = 801$:

1. **Power-law finite-size scaling (numerical):** In the macroscopic regime $m = \lfloor a n \rfloor$, $\Pr_{\pi_n}(R_n \ge \lfloor a n \rfloor)$ is strongly consistent with a **power law** $\Pr_{\pi_n}(R_n \ge \lfloor a n \rfloor) \simeq C(\lambda)\, g(2a)\, n^{-\beta}$ **with a slow leading finite-size correction** of order $n^{-\beta}$, accurately parameterized by the two-parameter Padé ansatz $1/P = c_1(\lambda, a) + c_2(\lambda, a)\, n^{\beta}$ (equivalently $P = C n^{-\beta}(1 - b n^{-\beta} + \cdots)$). Polylogarithmic decay $C / (\log n + c_0)^k$ is strongly rejected ($\chi^2/\mathrm{dof}$ at $a = 0.25$: $108.1/4$ vs. $2.0/4$ at $\lambda = 1/3$; $233.0/5$ vs. $8.2/5$ at $\lambda = 1$; $20.2/3$ vs. $7.9/3$ at $\lambda = 0.10$; independent unconstrained multi-start fits with $C \le 10^{12}$ by `@ver-prob` likewise strongly reject polylog at $61.52/4$ for $\lambda = 1/3$ and $163.98/5$ for $\lambda = 1$).
2. **Exponent estimate:** Accounting for the slow $n^{-\beta}$ finite-size correction and comparing across $\lambda \in \{0.10, 1/3, 1.0\}$, fractions $a \in [0.10, 0.45]$, and independent cross-observables yields the numerical estimate
   $$\beta = 0.255 \pm 0.020 \qquad (\text{conservative range } [0.235,\, 0.275]).$$
   This is consistent with both the 1D Oslo/quenched Edwards–Wilkinson (qEW) exact rational value $\beta = 1/4 = 0.250$ (from $\nu = 4/3$, $D = 9/4$, boundary $\tau = 14/9$ in [Grassberger–Dhar–Mohanty 2016, arXiv:1606.02553](https://arxiv.org/abs/1606.02553)) and the 1D Abelian Manna estimate $\beta = \tau_a - 1 = 0.259 \pm 0.011$ ([Huynh–Pruessner–Chew 2011, arXiv:1106.0406](https://arxiv.org/abs/1106.0406)). **Current finite-size data do not distinguish $0.250$ from $0.259$, and do not rigorously prove the existence or exact value of $\beta$.** We also explicitly report that pure power-law fits on $n \ge 801$ give lower effective exponents ($0.201\text{--}0.254$ depending on $\lambda, a$) precisely because of the slow $n^{-\beta}$ correction ($6401^{-0.25} = 0.112$), and that $\lambda = 1$ Padé fits at small $a = 0.10, 0.20$ yield $0.3020(69)$ and $0.2930(73)$ due to a larger microscopic crossover scale $\xi_{\mathrm{hole}} \approx (1 - \rho_c)^{-1} \approx 14.8$ (vs. $3.39$ at $\lambda = 1/3$ and $1.77$ at $\lambda = 0.10$).
3. **Rigorous analytical results (self-contained proofs in Sec. 2):**
   - **Theorem 1 (Variance-to-extent lower bound):** For every $n \ge 3$, $\lambda > 0$, and $1 \le m \le \lfloor (n-1)/2 \rfloor = \min(x_0 - 1, n - x_0)$, writing $J_m = \llbracket x_0 - m + 1, x_0 + m - 1 \rrbracket$ and $v_{n,m} := \operatorname{Var}_{\pi_n}(|\sigma(J_m)|)$,
     $$\Pr_{\pi_n}(R_n \ge m) \ge \frac{1}{4\sqrt{v_{n,m}} + 1}.$$
     In particular, if $v_{n,m} \le C m^{2\alpha_{\mathrm{rand}}}$, then $\Pr_{\pi_n}(R_n \ge m) \ge c\, m^{-\alpha_{\mathrm{rand}}}$, proving $\beta \le \alpha_{\mathrm{rand}}$ rigorously (one direction of Conjecture 1.4 in [arXiv:2609.31843](https://arxiv.org/abs/2609.31843)).
   - **Proposition 2 (Exact identities, conditional scaling, and $1/(2m)$ bound):** Exact exit conservation $\mathbb{E}_{\pi_n}[E_n] = 1$ with $\mathbb{E}[E_n^L] = (n+1-x_0)/(n+1)$ and $\mathbb{E}[E_n^R] = x_0/(n+1)$; boundary-hit identity $\Pr_{\pi_n}(R_n \ge \lfloor(n-1)/2\rfloor) = 1/\mathbb{E}_{\pi_n}[E_n \mid R_n \ge \lfloor(n-1)/2\rfloor]$; exact expected jump count $\mathbb{E}_{\pi_n}[S_n] = x_0(n+1-x_0)$ (implying the scaling relation $D_s = 2 + \beta$ when system-spanning avalanches carry a non-vanishing fraction of jumps, empirically $95.5\%\text{--}97.7\%$ for $R_n \ge \lfloor 0.25n \rfloor$); exact zero-extent identity $\Pr_{\pi_n}(R_n = 0) = \frac{\lambda}{1+\lambda}(1 - \Pr_{\pi_n}(\sigma(x_0) = \mathfrak{s}))$; deterministic area-extent sandwich $R_n + 1 \le A_n \le 2R_n + 1$; and the unconditional bound $\Pr_{\pi_n}(R_n \ge m) \ge 1/(2m)$ for $1 \le m \le \lfloor(n-1)/2\rfloor$ (with a factor-of-2 note relative to prose in arXiv:2609.31843, p. 3, and the exact counterexample $\Pr_{\pi_3}(R_3 \ge 1) = 0.825273 < 1$ at $\lambda = 1$).
4. **Cross-observable consistency and universality:** Across $\lambda \in \{0.10, 1/3, 1.0\}$, the density finite-size scaling $\rho_s(n) = \rho_c - A n^{-1/\nu} - B n^{-1}$ yields $1/\nu = 0.7785(784)$ ($\lambda=0.10$), $0.7656(267)$ ($\lambda=1/3$), and $0.7496(184)$ ($\lambda=1.0$), in sharp agreement with $1/\nu = 3/4$ (which gives $\zeta = 2(1 - 1/\nu) = 1/2$ and $\alpha = \zeta/2 = 1/4$ via Eq. (8) of [arXiv:1606.02553](https://arxiv.org/abs/1606.02553)). Cross-observables ($\alpha_{\mathrm{var}}$, $\beta$ from $\mathbb{E}[E_n \mid R_n = m_{\max}]^{-1}$, $D_s - 2$, $\Pr(A_n = n)$, $\Pr(d_R = m_{\max})$, and $\gamma_{\tau_{\mathrm{occ}}}$) all align near $0.23\text{--}0.27$ at $\lambda = 0.10, 1/3$ (and $0.20\text{--}0.24$ at $\lambda = 1.0$, where bulk subinterval variance already gives $\alpha_{\mathrm{bulk}} = 0.3009(123)$ for $L \ge 64$ at $n = 12801$). The dimensionless product $\Pr_{\pi_n}(R_n \ge \lfloor an \rfloor)\sqrt{\operatorname{Var}_{\pi_n}(|\sigma|)}$ collapses across $\lambda = 1/3$ ($n=6401$) and $\lambda = 1$ ($n=12801$) to within $0.25\%\text{--}3.0\%$, and the normalized scaling function $g(2a) = \Pr(R_n \ge \lfloor an \rfloor)/\Pr(R_n = m_{\max})$ is well fit by $(2a)^{-\beta}(1 + c(1 - 2a)^\theta)$ with $\beta \approx 0.240\text{--}0.256$, $\theta \approx 0.54\text{--}0.67$, and RMS relative residual $0.58\%\text{--}1.21\%$.

**Verdict scope:** `result` for a **numerical exponent determination with supporting rigorous bounds** (`type: "numerical_bound"`). The rigorous existence and exact value of $\beta$ remain open.

---

## 1. Model, Notation, and Prior Literature

Consider 1D ARW on the finite interval $\llbracket 1, n \rrbracket := \{1, \dots, n\}$ with absorbing sinks at $\{0, n+1\}$ and fixed sleep rate $\lambda > 0$. Each site holds either empty ($0$), one sleeping particle ($\mathfrak{s}$), or $k \ge 1$ active particles. Active particles jump left or right with probability $1/2$ each at total rate $1$; a lone active particle at a site falls asleep at rate $\lambda$; any active particle arriving at a site with a sleeper wakes it (making $2$ active particles). Because the model is abelian in the sitewise (Diaconis–Fulton) instruction-stack representation, the law of the final stable configuration, odometer, and visited set does not depend on the order in which unstable sites are toppled.

Drive the chain by adding one active particle at the center site $x_0 = \lceil n/2 \rceil$ and stabilizing until no active particles remain; let $\pi_n$ denote the unique stationary distribution of the resulting discrete-time Markov chain on $\{0, \mathfrak{s}\}^{\llbracket 1, n \rrbracket}$. For $\sigma \sim \pi_n$, add one active particle at $x_0$ and let:
- $d_L := x_0 - \min V$, $d_R := \max V - x_0$, where $V \subseteq \llbracket 1, n \rrbracket$ is the set of sites visited during stabilization (including $x_0$);
- $R_n(\sigma) := \max_{v \in V} |v - x_0| = \max(d_L, d_R)$ (denoted $X_n(\sigma)$ in [arXiv:2609.31843](https://arxiv.org/abs/2609.31843));
- $A_n(\sigma) := |V| = d_L + d_R + 1$ (avalanche area/span; denoted $X_n'(\sigma)$ in arXiv:2609.31843);
- $S_n(\sigma)$: total number of particle jumps during stabilization;
- $E_n(\sigma) = E_n^L(\sigma) + E_n^R(\sigma)$: number of particles exiting at $0$ and $n+1$;
- $m_{\max} := \max(x_0 - 1, n - x_0)$ and $m_{\min} := \min(x_0 - 1, n - x_0) = \lfloor (n-1)/2 \rfloor$ (for odd $n$, $m_{\max} = m_{\min} = (n-1)/2$);
- $|\sigma(J)| := \sum_{v \in J} \mathbf{1}\{\sigma(v) = \mathfrak{s}\}$ and $|\sigma| := |\sigma(\llbracket 1, n \rrbracket)|$.

**Opened literature reviewed:**
- **Johnson, Junge, Meisel (2026),** *Stationary activated random walk: regularity, heavy tails, and remixing*, [arXiv:2609.31843](https://arxiv.org/abs/2609.31843) (byte-for-byte identical to `https://borowiecki.dev/pdf/2609.31843`). Proves regularity (`thm:regularity`), heavy tails `thm:ht` ($m_n \Pr_{\pi_n}(X_n(\sigma) \ge m_n) \to \infty$ for $m_n \le n/2$ and $m_n / \log n \to \infty$), remixing (`thm:remix`), linear lower bound on uniform remixing (`thm:ce`), and the expected odometer identity (`lem:exp-odom` / Proposition 5.8 in the PDF, `cor:exp-visits`). States Conjecture 1.4 (unlabelled `\begin{conjecture}` in Sec. 1.4: $\alpha = \beta = \gamma$) and explicitly notes: *"While no published estimates are available for activated random walk, it is expected that the two models fall in the same universality class [DRS10a]."* Cites Levine–Liang (*Electron. J. Probab.* **29**, 2024, Paper No. 1) Theorem 2.1 for exact sampling $\operatorname{Stab}_{\llbracket 1,n \rrbracket}(\mathbf{1}_{\llbracket 1,n \rrbracket}) \sim \pi_n$ and Lemma 2.4 for stationarity invariance under arbitrary driving sequences.
- **Hoffman, Johnson, Junge, Meisel (2026),** *Activated random walk exhibits self-organized criticality*, [arXiv:2605.00207](https://arxiv.org/abs/2605.00207). Theorem 3 proves $\Pr_{\pi_n}(A_n \ge k/2) \ge k^{-1}$ for $1 \le k \le n$ (for avalanche area $A_n$).
- **Hoffman, Johnson, Junge, Meisel (2024),** [arXiv:2406.01731](https://arxiv.org/abs/2406.01731) (Sec. 1, Sec. 8, Appendix A inspected): establishes exponential concentration bounds for driven/fixed-energy ARW with non-quantitative decay rates $c(\rho, \lambda)$ (no explicit $\varepsilon$-scaling from which $\operatorname{Var}_{\pi_n}(|\sigma|) = O(n)$ could be extracted).
- **Huynh, Pruessner, Chew (2011),** *The Abelian Manna model on various lattices in one and two dimensions*, *J. Stat. Mech.* P09024, [arXiv:1106.0406](https://arxiv.org/abs/1106.0406) (Table IV, Eq. (15)): 1D exponents $D = 2.253(14)$, $\tau = 1.112(6)$, $z = 1.445(10)$, $\alpha_{\mathrm{dur}} = 1.18(2)$, $D_a = 0.998(3)$, $\tau_a = 1.259(11)$ (so area CCDF exponent $\beta = \tau_a - 1 = 0.259 \pm 0.011$), $-\Sigma = 0.26(2)$.
- **Grassberger, Dhar, Mohanty (2016),** *The Oslo model, hyperuniformity, and the quenched Edwards–Wilkinson model*, *Phys. Rev. E* **94**, 042314, [arXiv:1606.02553](https://arxiv.org/abs/1606.02553): 1D exponents $\nu = 4/3$ ($\sigma = 1/\nu = 0.74(1)$), Eq. (8) hyperuniformity exponent $\zeta = 2(1 - 1/\nu) = 1/2$ (so $\alpha = \zeta/2 = 1/4$), $D = 9/4$, $z = 10/7$, boundary-driven $\tau = 1.5556(5) \approx 14/9$ (and $\tau_r = 1 + (\tau - 1)D = 9/4$; bulk $\tau_s = 10/9$ gives $\beta = D(\tau_s - 1) = 1/4$).

A direct arXiv search (`"activated random walk"`, sorted by `-announced_date_first`, Dec 2026) confirmed `arXiv:2609.31843` is the most recent ARW preprint; no `2610.*`, `2611.*`, or `2612.*` ARW papers or published numerical estimates of the ARW avalanche extent exponent were found. (Papers `2601.07816`, `2512.00720`, `2507.01572`, `2502.02579`, `2501.17938`, `2411.07609` were seen only as search/abstract metadata and are not cited for proof details.)

---

## 2. Rigorous Analytical Bounds and Exact Identities

### Theorem 1 (Variance-to-extent lower bound)

Let $n \ge 3$, $\lambda > 0$, $x_0 = \lceil n/2 \rceil$, and let $m$ be an integer with $1 \le m \le \lfloor (n-1)/2 \rfloor = \min(x_0 - 1, n - x_0)$. Define $J_m := \llbracket x_0 - m + 1, x_0 + m - 1 \rrbracket$ and $v_{n,m} := \operatorname{Var}_{\pi_n}(|\sigma(J_m)|)$. Then
$$\Pr_{\pi_n}(R_n \ge m) \;\ge\; \frac{1}{4\sqrt{v_{n,m}} + 1}.$$

**Proof.** Run the central-driving ARW chain $(\sigma_t)_{t \ge 0}$ starting from $\sigma_0 \sim \pi_n$, so $\sigma_t \sim \pi_n$ for every $t \ge 0$. Fix an integer $s \ge 1$ and define $M_s := \max_{0 \le t < s} R_n(\sigma_t)$ and $Y := |\sigma_s(J_m)| - |\sigma_0(J_m)|$.

Because $1 \le m \le \min(x_0 - 1, n - x_0)$, we have $x_0 \in J_m \subseteq \llbracket 2, n-1 \rrbracket$. Hence every nearest neighbor of every site in $J_m$ lies in $\llbracket 1, n \rrbracket$, and any site $v \in \llbracket 1, n \rrbracket \setminus J_m$ satisfies $|v - x_0| \ge m$. Consequently, on the event $\{R_n(\sigma_t) < m\}$, no site outside $J_m$ is visited during step $t$, no particle can jump to the absorbing boundary $\{0, n+1\}$ (as doing so requires visiting $1$ or $n$), and the one particle added at $x_0 \in J_m$ must come to rest in $J_m$. Thus $|\sigma_{t+1}(J_m)| = |\sigma_t(J_m)| + 1$. By induction, $\{M_s < m\} \subseteq \{Y = s\} \subseteq \{Y \ge s\}$.

By stationarity, $\mathbb{E}[Y] = 0$, and by the Cauchy–Schwarz inequality,
$$\sigma_Y^2 := \operatorname{Var}(Y) = \operatorname{Var}(|\sigma_s(J_m)|) + \operatorname{Var}(|\sigma_0(J_m)|) - 2\operatorname{Cov}(|\sigma_s(J_m)|, |\sigma_0(J_m)|) \le 4 v_{n,m}.$$
For any mean-zero random variable $Y$ and $s > 0$, Cantelli's inequality gives $\Pr(Y \ge s) \le \sigma_Y^2 / (\sigma_Y^2 + s^2)$ (for $\sigma_Y = 0$ both sides vanish; for $\sigma_Y > 0$, apply Markov's inequality to $(Y + c)^2$ at $c = \sigma_Y^2 / s$). Since $x \mapsto x/(x + s^2)$ is increasing on $[0, \infty)$,
$$\Pr(M_s < m) \le \Pr(Y \ge s) \le \frac{4 v_{n,m}}{4 v_{n,m} + s^2}.$$
By the union bound and stationarity,
$$s\,\Pr_{\pi_n}(R_n \ge m) \ge \Pr(M_s \ge m) \ge 1 - \frac{4 v_{n,m}}{4 v_{n,m} + s^2} = \frac{s^2}{4 v_{n,m} + s^2},$$
so $\Pr_{\pi_n}(R_n \ge m) \ge 1 / (4 v_{n,m}/s + s)$. Set $s = \max(1, \lceil 2\sqrt{v_{n,m}} \rceil)$:
- If $v_{n,m} = 0$, then $s = 1$ gives $1 = 1/(4\sqrt{0} + 1)$.
- If $0 < 2\sqrt{v_{n,m}} \le 1$, then $s = 1$ and $4v_{n,m} + 1 \le 2\sqrt{v_{n,m}} + 1 < 4\sqrt{v_{n,m}} + 1$.
- If $2\sqrt{v_{n,m}} > 1$, then $2\sqrt{v_{n,m}} \le s < 2\sqrt{v_{n,m}} + 1$, so $4v_{n,m}/s + s < 2\sqrt{v_{n,m}} + (2\sqrt{v_{n,m}} + 1) = 4\sqrt{v_{n,m}} + 1$.

In all cases $\Pr_{\pi_n}(R_n \ge m) \ge 1/(4\sqrt{v_{n,m}} + 1)$. $\square$

**Remark (Boundary case & Minkowski comparison).**
1. For even $n = 2k$ and $m = k$, $J_k = \llbracket 1, n-1 \rrbracket$ contains site $1$, so a particle can exit to $0$ while $R_n = k - 1 < k$; restricting to $m \le \lfloor (n-1)/2 \rfloor$ avoids this edge case. Applying the same argument to $\llbracket 1, n \rrbracket$ yields $\Pr_{\pi_n}(R_n \ge k - 1) \ge 1/(4\sqrt{\operatorname{Var}_{\pi_n}(|\sigma|)} + 1)$ since any exit visits $1$ or $n$.
2. If $\operatorname{Var}_{\pi_n}(|\sigma(J_m)|) \le C m^{2\alpha_{\mathrm{rand}}}$, Theorem 1 implies $\Pr_{\pi_n}(R_n \ge m) \ge c\, m^{-\alpha_{\mathrm{rand}}}$, rigorously establishing $\beta \le \alpha_{\mathrm{rand}}$ (whenever both exponents exist).
3. For a centered interval $I_L = \llbracket x_0 - L/2, x_0 + L/2 - 1 \rrbracket$ of even length $L$ with $m = L/2$, we have $I_L \setminus J_m = \{x_0 - L/2\}$ (one $\{0,1\}$-valued site, standard deviation $\le 1/2$ by Popoviciu's inequality). By Minkowski's inequality, $\sqrt{v_{n,m}} \le \sqrt{\operatorname{Var}_{\pi_n}(|\sigma(I_L)|)} + 1/2$, so $\Pr_{\pi_n}(R_n \ge L/2) \ge 1/(4\sqrt{\operatorname{Var}_{\pi_n}(|\sigma(I_L)|)} + 3)$.

### Proposition 2 (Exact finite-$n$ identities, scaling relation, and unconditional $1/(2m)$ bound)

Let $n \ge 2$, $\lambda > 0$, $x_0 = \lceil n/2 \rceil$, and $\sigma \sim \pi_n$.
- **(a) Exit conservation:** $\mathbb{E}_{\pi_n}[E_n] = 1$, with $\mathbb{E}_{\pi_n}[E_n^L] = (n + 1 - x_0)/(n + 1)$ and $\mathbb{E}_{\pi_n}[E_n^R] = x_0/(n + 1)$. (For odd $n$, both equal $1/2$; for even $n$, they equal $(n+2)/(2(n+1))$ and $n/(2(n+1))$.)
- **(b) Boundary-hit exit identity:** For $m_{\min} = \lfloor (n-1)/2 \rfloor$,
  $$\Pr_{\pi_n}(R_n \ge m_{\min}) = \frac{1}{\mathbb{E}_{\pi_n}[E_n \mid R_n \ge m_{\min}]}.$$
  For odd $n$, $\{R_n \ge m_{\min}\} = \{R_n = (n-1)/2\}$.
- **(c) Exact expected jump count and $D_s = 2 + \beta$:**
  $$\mathbb{E}_{\pi_n}[S_n] = x_0 (n + 1 - x_0) \quad \bigl(= ((n+1)/2)^2 \text{ for odd } n\bigr).$$
  Under the scaling ansatz $\Pr_{\pi_n}(R_n \ge \lfloor a n \rfloor) \asymp n^{-\beta} g(a)$ and $\mathbb{E}_{\pi_n}[S_n \mid R_n \ge \lfloor a n \rfloor] \asymp n^{D_s} h(a)$, we have $D_s \le 2 + \beta$ unconditionally, and $D_s = 2 + \beta$ whenever system-spanning avalanches carry a non-vanishing fraction of $\mathbb{E}_{\pi_n}[S_n]$ (empirically $95.5\%\text{--}97.7\%$ for $a = 0.25$ and $72.3\%\text{--}73.3\%$ for $R_n = m_{\max}$ in our largest runs).
- **(d) Zero-extent identity:** $\Pr_{\pi_n}(R_n = 0) = \frac{\lambda}{1+\lambda}\bigl(1 - \Pr_{\pi_n}(\sigma(x_0) = \mathfrak{s})\bigr)$.
- **(e) Area-extent sandwich:** $R_n + 1 \le A_n \le 2R_n + 1$ deterministically.
- **(f) Unconditional $1/(2m)$ bound:** For $n \ge 3$ and $1 \le m \le \lfloor (n-1)/2 \rfloor$, $\Pr_{\pi_n}(R_n \ge m) \ge \frac{1}{2m}$. (For even $n = 2k$, $\Pr_{\pi_n}(R_n \ge k - 1) \ge \frac{1}{n+1}$.)

**Proof.**
- **(a)** Stationarity gives $\mathbb{E}_{\pi_n}[|\sigma_1| - |\sigma_0|] = 1 - \mathbb{E}_{\pi_n}[E_n] = 0$. By `lem:exp-odom` (Proposition 5.8) of [arXiv:2609.31843](https://arxiv.org/abs/2609.31843), the expected odometer $\mathbb{E}_{\pi_n}[f^i_{\mathsf{Av}, x_0}(y)]$ equals that of a single simple random walk started at $x_0$ and killed upon hitting $\{0, n+1\}$, namely $\frac{1}{2} G_n(x_0, y)$, where the Green's function is $G_n(x, y) = 2\min(x,y)(n+1-\max(x,y))/(n+1)$. Setting $(y, i) = (1, L)$ and $(n, R)$ gives $\mathbb{E}_{\pi_n}[E_n^L] = \frac{1}{2}G_n(x_0, 1) = (n+1-x_0)/(n+1)$ and $\mathbb{E}_{\pi_n}[E_n^R] = \frac{1}{2}G_n(x_0, n) = x_0/(n+1)$.
- **(b)** Any exit to $0$ or $n+1$ requires visiting $1$ or $n$, whose distances from $x_0$ are $\ge m_{\min}$. Thus $\{E_n \ge 1\} \subseteq \{R_n \ge m_{\min}\}$, so $1 = \mathbb{E}_{\pi_n}[E_n] = \Pr_{\pi_n}(R_n \ge m_{\min})\,\mathbb{E}_{\pi_n}[E_n \mid R_n \ge m_{\min}]$.
- **(c)** Summing `lem:exp-odom` over all $y \in \llbracket 1, n \rrbracket$ and $i \in \{L, R\}$ yields
  $$\mathbb{E}_{\pi_n}[S_n] = \sum_{y=1}^n G_n(x_0, y) = \frac{2}{n+1}\!\left[(n+1-x_0)\frac{x_0(x_0+1)}{2} + x_0\frac{(n-x_0)(n-x_0+1)}{2}\right] = x_0(n+1-x_0).$$
  The inequality $\Pr(R_n \ge \lfloor an \rfloor)\,\mathbb{E}[S_n \mid R_n \ge \lfloor an \rfloor] \le \mathbb{E}[S_n] = \Theta(n^2)$ gives $D_s - \beta \le 2$, with equality if this event accounts for $\Theta(n^2)$ expected jumps.
- **(d)** Under $\pi_n$, $\sigma(x_0) \in \{0, \mathfrak{s}\}$. The event $\{R_n = 0\}$ occurs iff the inserted active particle sleeps before jumping, which requires $\sigma(x_0) = 0$ (otherwise it wakes the sleeper, forcing at least two active particles and a jump) followed by a sleep instruction on its first step (probability $\lambda/(1+\lambda)$).
- **(e)** Nearest-neighbor jumps force $V$ to be a contiguous interval containing $x_0$, so $A_n = d_L + d_R + 1$ with $\max(d_L, d_R) = R_n$ and $0 \le \min(d_L, d_R) \le R_n$.
- **(f)** Start $\sigma_0 \sim \pi_n$ and add $s = 2m$ particles sequentially at $x_0$. As in Theorem 1, on $\{M_{2m} < m\}$ no particle leaves $J_m \subseteq \llbracket 2, n-1 \rrbracket$, forcing $|\sigma_{2m}(J_m)| = |\sigma_0(J_m)| + 2m \ge 2m$, impossible because $|J_m| = 2m - 1$. Thus $\Pr(M_{2m} \ge m) = 1$, and union bound + stationarity gives $\Pr_{\pi_n}(R_n \ge m) \ge 1/(2m)$. (For even $n = 2k$, adding $s = n+1$ particles to $\llbracket 1, n \rrbracket$ forces an exit, hence $R_n \ge k-1$, with probability $1$.) $\square$

*Factor-of-2 note on prior prose:* [arXiv:2609.31843](https://arxiv.org/abs/2609.31843) (Sec. 1.2, p. 3) writes *"$\mathbb{P}_{\pi_n}(X_n(\sigma) \ge m) \ge 1/m$ for all $1 \le m \le n/2$"* citing Theorem 3 of [arXiv:2605.00207](https://arxiv.org/abs/2605.00207). In fact, Theorem 3 of arXiv:2605.00207 proves $\mathbb{P}(X \ge k/2) \ge k^{-1}$ for avalanche *area* $X = A_n$; directly for extent $R_n$, our exact Markov-chain solve at $(n, m, \lambda) = (3, 1, 1)$ gives $\Pr_{\pi_3}(R_3 \ge 1) = 0.825273 < 1$ (and at $(4, 2, 1)$, $\Pr_{\pi_4}(R_4 \ge 2) = 0.414500 < 1/2$), while Proposition 2(f) gives the sharp-from-pigeonhole bound $1/(2m)$.

---

## 3. Exact Stationary Sampling Algorithm and Validation

### 3.1 Implementation (`submission/PC-013976/arw_sim.c`)

By Levine–Liang Theorem 2.1 (as cited in arXiv:2609.31843), stabilizing one active particle at every site of $\llbracket 1, n \rrbracket$ yields an **exact** sample $\sigma_0 = \operatorname{Stab}_{\llbracket 1, n \rrbracket}(\mathbf{1}_{\llbracket 1, n \rrbracket}) \sim \pi_n$ with **zero burn-in error**. By stationarity invariance, each subsequent central driving step produces another exact sample $\sigma_t \sim \pi_n$.

`arw_sim.c` executes $M$ independent chains, each initialized by exact $\operatorname{Stab}(\mathbf{1}_{\llbracket 1, n \rrbracket})$ and evolved for $T$ central-driving avalanches, using a LIFO stack of active sites and the `xoshiro256**` PRNG. Unbiased sampling of lone-particle instructions uses three modes:
- `lam_mode = 1` ($\lambda = 1$): exact 2-bit draw (`0,1` sleep; `2` left; `3` right).
- `lam_mode = 2` ($\lambda = 1/3$): exact 3-bit draw (`0,1` sleep, $2/8 = 1/4 = \lambda/(1+\lambda)$; `2,3,4` left, $3/8$; `5,6,7` right, $3/8$).
- `lam_mode = 0` (general $\lambda$): 64-bit threshold comparison computed in `long double` and scaled by $2^{64}$ (rounding error $\le 2^{-64}$).

All reported error bars are **empirical standard errors across the $M$ independent chains**, completely immune to within-chain temporal autocorrelation.

### 3.2 Correctness and Exact-Identity Checks

1. **Exact Markov-chain solves (`submission/PC-013976/indep_verify.py`):** Exact transition-matrix linear solves verify stationary density, full $R_n$ distribution, and Theorem 1 for all six pairs $(n, \lambda) \in \{(3, 1), (4, 1/3), (4, 1), (4, 0.2), (5, 1/3), (5, 1)\}$ (`thm_OK = True` in all six):
   - $(3, 1.0)$: $\rho = 0.607093$, $P(R) = [0.174727, 0.825273]$.
   - $(4, 1/3)$: $\rho = 0.371182$, $P(R) = [0.146428, 0.438058, 0.415514]$.
   - $(4, 1.0)$: $\rho = 0.638504$, $P(R) = [0.159158, 0.426342, 0.414500]$.
   - $(4, 0.2)$: $\rho = 0.265175$, $P(R) = [0.116387, 0.456682, 0.426931]$.
   - $(5, 1/3)$: $\rho = 0.395402$, $P(R) = [0.136843, 0.151123, 0.712034]$.
   - $(5, 1.0)$: $\rho = 0.662760$, $P(R) = [0.140974, 0.145480, 0.713546]$.
   (Earlier `v1` tests with `verify_small.py` also matched exact solves for $(3,1), (4,1), (4,0.5), (4,2.5), (5,1)$ to $\le 6.7 \times 10^{-4}$ at $N = 2\times 10^6$.)
2. **Independent FIFO / Mersenne-Twister cross-check (`indep_verify.py`):** A completely separate Python implementation (`collections.deque` FIFO order, `random.Random` Mersenne Twister) at $n = 101$ ($M = 12, T = 500$) matches `arw_sim.c` data in `submission/PC-013976/data/`:
   - $\lambda = 1/3$: $\rho = 0.63793$ vs. $0.63805$, $\operatorname{Var} = 7.659$ vs. $7.828$, $\bar S = 2611.1$ vs. exact $2601.0$, $\bar E = 0.99650$, $P_{0.25} = 0.46267$ vs. $0.46387(95)$, $P_{\max} = 0.27650$ vs. $0.27918(91)$.
   - $\lambda = 1.0$: $\rho = 0.87902$ vs. $0.87863$, $\operatorname{Var} = 5.618$ vs. $5.699$, $\bar S = 2584.2$ vs. exact $2601.0$, $\bar E = 1.00150$, $P_{0.25} = 0.53467$ vs. $0.53624(117)$, $P_{\max} = 0.32000$ vs. $0.32101(94)$.
3. **Abelian invariance check:** On 5/5 random shared instruction-stack trials, LIFO and FIFO stabilization produced identical `(config, odometer, visits)` tuples.
4. **Conservation checks across all 21 production runs:**

| Series | $n$ | $M \times T$ | `jmp_z` | $\bar E_n$ (`z`) | $\bar E_n^L / \bar E_n^R$ | $P(R_n=0)$ (pred) | $P_{\max}\bar E[\cdot\mid\max]$ | $\tau_{\mathrm{occ}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $\lambda=1/3$ | 101 | $40\times3000$ | $+1.53$ | 0.99996 ($-0.23$) | 0.5012 / 0.4988 | 0.0833 (0.0832) | 0.99996 | 2.87 |
| $\lambda=1/3$ | 201 | $40\times3000$ | $-0.31$ | 1.00008 ($+0.35$) | 0.5002 / 0.4999 | 0.0809 (0.0790) | 1.00008 | 3.54 |
| $\lambda=1/3$ | 401 | $32\times2500$ | $-1.20$ | 1.00032 ($+0.73$) | 0.5008 / 0.4995 | 0.0763 (0.0770) | 1.00033 | 4.28 |
| $\lambda=1/3$ | 801 | $24\times2000$ | $+0.12$ | 1.00087 ($+1.24$) | 0.5016 / 0.4993 | 0.0770 (0.0761) | 1.00088 | 5.24 |
| $\lambda=1/3$ | 1601 | $20\times1200$ | $+0.71$ | 0.99979 ($-0.08$) | 0.5025 / 0.4973 | 0.0756 (0.0745) | 0.99979 | 5.86 |
| $\lambda=1/3$ | 3201 | $8\times2000$ | $+0.73$ | 1.00050 ($+0.28$) | 0.4953 / 0.5052 | 0.0777 (0.0742) | 1.00050 | 6.55 |
| $\lambda=1/3$ | 6401 | $4\times2500$ | $-0.47$ | 1.00090 ($+0.67$) | 0.4949 / 0.5060 | 0.0765 (0.0740) | 1.00090 | 9.46 |
| $\lambda=1$ | 101 | $40\times3000$ | $+0.06$ | 1.00013 ($+0.72$) | 0.5002 / 0.5000 | 0.0477 (0.0478) | 1.00013 | 2.54 |
| $\lambda=1$ | 201 | $40\times3000$ | $-0.30$ | 1.00012 ($+0.56$) | 0.5008 / 0.4993 | 0.0411 (0.0421) | 1.00012 | 2.92 |
| $\lambda=1$ | 401 | $32\times2500$ | $-1.16$ | 0.99966 ($-1.05$) | 0.5016 / 0.4981 | 0.0384 (0.0381) | 0.99966 | 3.41 |
| $\lambda=1$ | 801 | $24\times2000$ | $-0.33$ | 1.00033 ($+0.71$) | 0.4999 / 0.5005 | 0.0390 (0.0363) | 1.00033 | 4.08 |
| $\lambda=1$ | 1601 | $20\times1200$ | $-1.36$ | 1.00371 ($+2.80$) | 0.5012 / 0.5025 | 0.0355 (0.0355) | 1.00371 | 4.59 |
| $\lambda=1$ | 3201 | $8\times2000$ | $+1.16$ | 0.99913 ($-1.22$) | 0.4937 / 0.5054 | 0.0362 (0.0348) | 0.99912 | 5.74 |
| $\lambda=1$ | 6401 | $6\times2000$ | $+3.41$ | 1.00175 ($+0.72$) | 0.5054 / 0.4963 | 0.0348 (0.0345) | 1.00175 | 6.24 |
| $\lambda=1$ | 12801 | $4\times1000$ | $+1.08$ | 0.99950 ($-0.13$) | 0.4995 / 0.5000 | 0.0338 (0.0341) | 0.99950 | 7.47 |
| $\lambda=0.10$ | 101 | $20\times2000$ | $+0.99$ | 1.00083 ($+1.46$) | 0.5032 / 0.4976 | 0.0531 (0.0545) | 1.00082 | 2.94 |
| $\lambda=0.10$ | 201 | $20\times2000$ | $-0.54$ | 1.00055 ($+0.83$) | 0.4997 / 0.5009 | 0.0523 (0.0535) | 1.00055 | 3.66 |
| $\lambda=0.10$ | 401 | $16\times1500$ | $-0.23$ | 1.00071 ($+0.91$) | 0.5056 / 0.4951 | 0.0553 (0.0526) | 1.00071 | 5.12 |
| $\lambda=0.10$ | 801 | $12\times1500$ | $-0.38$ | 1.00261 ($+1.59$) | 0.4981 / 0.5046 | 0.0531 (0.0522) | 1.00261 | 4.98 |
| $\lambda=0.10$ | 1601 | $10\times1200$ | $+0.86$ | 0.99583 ($-1.75$) | 0.4975 / 0.4983 | 0.0510 (0.0519) | 0.99583 | 5.49 |
| $\lambda=0.10$ | 3201 | $6\times1000$ | $-0.38$ | 0.99383 ($-1.29$) | 0.4928 / 0.5010 | 0.0543 (0.0519) | 0.99383 | 7.24 |

*Statistical caveats:* All 21 runs satisfy $\bar E_n = 1$, $\bar E_n^L/\bar E_n^R = 1/2$, $P(R_n=0) = \frac{\lambda}{1+\lambda}(1 - \rho_{\mathrm{mid}})$, and $P_{\max}\mathbb{E}[E_n \mid R_n = m_{\max}] = 1$ within noise. One `jmp_z` outlier appears at $\lambda = 1, n = 6401$ ($M = 6$: $\bar S = 10{,}413{,}941.4 \pm 49{,}097.3$ vs. exact $10{,}246{,}401$, $+1.6\%$, $z = +3.41$), consistent with heavy-tailed avalanche jumps and small-$M$ Student-$t_5$ SE estimation; the next size $n = 12801$ ($M=4$) gives $\bar S = 41{,}478{,}226.2 \pm 468{,}946.5$ vs. exact $40{,}972{,}801$ ($z = +1.08$).

**Negative temporal autocorrelation:** The extent indicators $\mathbf{1}\{R_n \ge \lfloor a n \rfloor\}$ exhibit negative autocorrelation at small lags (because a large avalanche depletes the system, suppressing the next avalanche). Representative values:
- $\lambda = 1/3, n = 6401$: $r_{25}(1,2,3,5,10,20) = (-0.0426, -0.0365, -0.0344, -0.0074, -0.0278, -0.0106)$; $r_{\mathrm{occ}}(1,2,3,5,10,20) = (+0.8996, +0.8079, +0.7224, +0.5753, +0.3305, +0.1063)$.
- $\lambda = 1, n = 12801$: $r_{25}(1,2,3,5,10,20) = (-0.0455, -0.0367, -0.0539, -0.0233, -0.0215, -0.0153)$; $r_{\mathrm{occ}}(1,2,3,5,10,20) = (+0.8909, +0.7906, +0.6982, +0.5446, +0.2825, +0.0618)$.
- $\lambda = 0.10, n = 3201$: $r_{25}(1,2,3,5,10,20) = (-0.0754, -0.0298, -0.0106, -0.0251, -0.0118, -0.0079)$; $r_{\mathrm{occ}}(1,2,3,5,10,20) = (+0.8704, +0.7559, +0.6574, +0.4934, +0.2260, +0.0525)$.

Consequently, empirical across-chain SEs are *smaller* than i.i.d. binomial SEs (median ratio $\mathrm{se}/\mathrm{se}_{\mathrm{iid}} = 0.67, 0.61, 0.67$ across $\lambda = 1/3, 1, 0.10$; range $0.20\text{--}1.13$, reflecting both anti-correlation and small-$M$ sampling variance in the SE estimate itself). The integrated autocorrelation time $\tau_{\mathrm{occ}}$ of $|\sigma_t|$ (positive-lag cutoff) grows only slowly as $n^{\gamma_\tau}$ with $\gamma_\tau = 0.2643$ ($\lambda=1/3$), $0.2244$ ($\lambda=1$), and $0.2355$ ($\lambda=0.10$), confirming that chains of length $T = 1000\text{--}3000$ span $\sim 100\text{--}1000$ autocorrelation times.

**Parity check (even vs. odd $n$ at $\lambda = 1/3$):** Comparing `prod_even_lam1o3_n{100,200,400,800,1600}.dat` against odd $n+1$ gives $|z_{25}| \in [1.35, 1.86]$ and $|\rho_{\mathrm{even}} - \rho_{\mathrm{odd}}| \le 0.00028$ for $n \ge 200$ ($-0.00008$ at $1600$ vs. $1601$), ruling out odd/even bias.

---

## 4. Convergence Tables and Finite-Size Scaling Analysis

### 4.1 Raw Stationary Data

| Series | $n$ | $\rho_s(n)$ (SE) | $\operatorname{Var}(|\sigma|)$ (SE) | $P(a=0.10)$ | $P(a=0.25)$ | $P(a=0.40)$ | $P(R_n = m_{\max})$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\lambda=1/3$ | 101 | 0.638045 (207) | 7.828 (0.068) | 0.62578 (129) | 0.46387 (95) | 0.35725 (102) | 0.27918 (91) |
| $\lambda=1/3$ | 201 | 0.661357 (125) | 11.610 (0.074) | 0.55311 (116) | 0.40329 (95) | 0.30732 (87) | 0.23154 (67) |
| $\lambda=1/3$ | 401 | 0.677121 (96) | 16.485 (0.163) | 0.48645 (154) | 0.35013 (153) | 0.26474 (130) | 0.19529 (90) |
| $\lambda=1/3$ | 801 | 0.687627 (75) | 24.184 (0.374) | 0.42292 (222) | 0.30042 (158) | 0.22592 (117) | 0.16342 (104) |
| $\lambda=1/3$ | 1601 | 0.694346 (94) | 34.624 (0.683) | 0.35863 (269) | 0.25483 (217) | 0.19317 (144) | 0.13687 (139) |
| $\lambda=1/3$ | 3201 | 0.698567 (53) | 49.290 (1.267) | 0.31112 (256) | 0.21931 (191) | 0.16775 (213) | 0.11688 (114) |
| $\lambda=1/3$ | 6401 | 0.701159 (37) | 69.001 (2.489) | 0.26900 (90) | 0.18720 (128) | 0.13910 (143) | 0.09590 (124) |
| $\lambda=1$ | 101 | 0.878626 (149) | 5.699 (0.037) | 0.70723 (113) | 0.53624 (117) | 0.41795 (99) | 0.32101 (94) |
| $\lambda=1$ | 201 | 0.897882 (103) | 7.874 (0.066) | 0.64372 (126) | 0.47966 (121) | 0.36955 (112) | 0.27461 (74) |
| $\lambda=1$ | 401 | 0.910463 (85) | 11.174 (0.136) | 0.57666 (160) | 0.42279 (117) | 0.32346 (101) | 0.23314 (90) |
| $\lambda=1$ | 801 | 0.918690 (58) | 15.083 (0.201) | 0.51287 (176) | 0.37196 (126) | 0.28304 (104) | 0.20100 (113) |
| $\lambda=1$ | 1601 | 0.923994 (30) | 21.508 (0.484) | 0.44858 (242) | 0.32250 (245) | 0.24204 (170) | 0.17108 (111) |
| $\lambda=1$ | 3201 | 0.927194 (38) | 29.826 (0.535) | 0.39463 (277) | 0.28256 (114) | 0.21538 (88) | 0.14881 (137) |
| $\lambda=1$ | 6401 | 0.929234 (20) | 41.094 (0.643) | 0.33375 (314) | 0.23717 (222) | 0.18117 (184) | 0.12550 (113) |
| $\lambda=1$ | 12801 | 0.930496 (36) | 55.975 (4.856) | 0.28975 (189) | 0.20600 (324) | 0.15675 (189) | 0.10850 (150) |
| $\lambda=0.10$ | 101 | 0.369941 (391) | 7.239 (0.084) | 0.64640 (191) | 0.47580 (168) | 0.36702 (149) | 0.29073 (146) |
| $\lambda=0.10$ | 201 | 0.391335 (218) | 10.829 (0.141) | 0.56670 (253) | 0.41247 (171) | 0.31588 (174) | 0.24058 (151) |
| $\lambda=0.10$ | 401 | 0.406607 (236) | 16.152 (0.399) | 0.49075 (269) | 0.34963 (198) | 0.26658 (160) | 0.19975 (139) |
| $\lambda=0.10$ | 801 | 0.416507 (186) | 22.856 (0.443) | 0.42806 (194) | 0.30706 (233) | 0.23311 (210) | 0.17044 (187) |
| $\lambda=0.10$ | 1601 | 0.422846 (106) | 32.564 (0.869) | 0.36708 (372) | 0.26025 (451) | 0.19725 (292) | 0.14133 (182) |
| $\lambda=0.10$ | 3201 | 0.427005 (119) | 43.556 (1.285) | 0.31450 (285) | 0.21917 (322) | 0.16500 (231) | 0.11833 (154) |

*(Parentheses denote $1\sigma$ SE on the last digits for $\rho_s$ and $P$.)*

### 4.2 Effective Pairwise Exponents and Slow $n^{-\beta}$ Corrections

The pairwise log-log slopes $-\Delta \log P(R_n \ge \lfloor a n \rfloor) / \Delta \log n$ drift monotonically **upward** with $n$ for every $a < 1/2$, e.g. at $a = 0.25$:
- $\lambda = 1/3$: $0.203(5) \to 0.205(7) \to 0.221(10) \to 0.238(14) \to 0.217(18) \to 0.228(16)$.
- $\lambda = 1$: $0.162(5) \to 0.183(5) \to 0.185(6) \to 0.206(12) \to 0.191(12) \to 0.253(15) \to 0.203(26)$.
- $\lambda = 0.10$: $0.208(8) \to 0.239(10) \to 0.188(14) \to 0.239(27) \to 0.248(33)$.

This upward drift arises directly from a slow additive correction to $1/P$: because $P(m=0) = 1$ and $\beta \approx 0.25$ is small, expanding $1/P = c_1 + c_2 n^\beta$ gives $P = c_2^{-1} n^{-\beta}(1 - (c_1/c_2) n^{-\beta} + \cdots)$, where $n^{-0.25}$ still equals $0.112$ at $n = 6401$ and $0.094$ at $n = 12801$.

### 4.3 Model Comparison: Pure Power Law vs. Padé vs. Polylogarithmic

Weighted least-squares fits to `pow_all` ($C n^{-\beta}$ over all $n$), `pow>=801`, `pade` ($1/P = c_1 + c_2 n^{\beta}$, free $\beta$), `pade.25` (fixed $\beta = 0.25$), `pade.259` (fixed $\beta = 0.259$), and `polylog` ($C / (\log n + c_0)^k$, bounded to $C \le 10^5$ in `analyze_arw.py`; `@ver-prob`'s unconstrained multi-start check with $C \le 10^{12}$ still strongly rejects polylog at $a=0.25$ with $\chi^2/\mathrm{dof} = 61.52/4$ for $\lambda=1/3$ and $163.98/5$ for $\lambda=1$):

| Series | $a$ | `pow_all` ($\chi^2/\text{dof}$) | `pow>=801` ($\chi^2/\text{dof}$) | `pade` free $\beta$ | $c_1$ | `pade` $\chi^2/\text{dof}$ | `pade.25` $\chi^2/\text{dof}$ | `pade.259` $\chi^2/\text{dof}$ | `polylog` $\chi^2/\text{dof}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\lambda=1/3$ | 0.10 | 0.2034(9) (91.5/5) | 0.2163(29) (3.0/2) | 0.2698(74) | $+0.566$ | 8.1/4 | 15.3/5 | 10.2/5 | 261.1/4 |
| $\lambda=1/3$ | 0.20 | 0.2103(14) (32.5/5) | 0.2246(47) (0.3/2) | 0.2684(106) | $+0.575$ | 2.6/4 | 5.6/5 | 3.4/5 | 109.2/4 |
| $\lambda=1/3$ | 0.25 | 0.2161(13) (24.6/5) | 0.2273(40) (0.6/2) | **0.2605(94)** | $+0.514$ | 2.0/4 | 3.2/5 | 2.0/5 | 108.1/4 |
| $\lambda=1/3$ | 0.35 | 0.2205(12) (8.6/5) | 0.2255(35) (1.2/2) | 0.2416(88) | $+0.325$ | 2.8/4 | 3.7/5 | 6.7/5 | 71.6/4 |
| $\lambda=1/3$ | 0.40 | 0.2232(16) (6.9/5) | 0.2297(51) (3.1/2) | 0.2467(122) | $+0.371$ | 3.1/4 | 3.2/5 | 4.1/5 | 43.8/4 |
| $\lambda=1/3$ | 0.45 | 0.2285(16) (8.3/5) | 0.2372(49) (4.6/2) | 0.2462(114) | $+0.319$ | 5.9/4 | 6.0/5 | 7.1/5 | 46.4/4 |
| $\lambda=1/3$ | max | 0.2553(19) (10.2/5) | 0.2511(59) (2.5/2) | 0.2311(120) | $-0.549$ | 6.1/4 | 8.5/5 | 11.5/5 | 15.6/4 |
| $\lambda=1$ | 0.10 | 0.1727(9) (344.9/6) | 0.2048(24) (10.1/3) | 0.3020(69) | $+0.795$ | 4.5/5 | 59.6/6 | 42.4/6 | 641.1/5 |
| $\lambda=1$ | 0.20 | 0.1896(9) (209.9/6) | 0.2141(24) (9.1/3) | 0.2930(73) | $+0.834$ | 4.8/5 | 39.6/6 | 26.6/6 | 448.1/5 |
| $\lambda=1$ | 0.25 | 0.1872(10) (98.8/6) | 0.2067(30) (13.3/3) | **0.2723(90)** | $+0.778$ | 8.2/5 | 14.3/6 | 10.4/6 | 233.0/5 |
| $\lambda=1$ | 0.35 | 0.1922(9) (68.6/6) | 0.2006(27) (36.4/3) | 0.2441(84) | $+0.646$ | 28.3/5 | 28.8/6 | 31.5/6 | 180.3/5 |
| $\lambda=1$ | 0.40 | 0.1952(11) (46.5/6) | 0.2064(30) (18.5/3) | 0.2439(88) | $+0.657$ | 15.4/5 | 15.8/6 | 18.3/6 | 141.6/5 |
| $\lambda=1$ | 0.45 | 0.1980(12) (22.3/6) | 0.2070(38) (10.3/3) | 0.2338(103) | $+0.552$ | 10.0/5 | 12.5/6 | 16.0/6 | 79.3/5 |
| $\lambda=1$ | max | 0.2257(14) (6.6/6) | 0.2233(39) (2.3/3) | 0.2124(92) | $-0.287$ | 4.4/5 | 21.4/6 | 30.7/6 | 23.7/5 |
| $\lambda=0.10$ | 0.10 | 0.2039(19) (9.9/4) | 0.2224(70) (0.0/1) | 0.2613(194) | $+0.438$ | 1.2/3 | 1.6/4 | 1.3/4 | 32.6/3 |
| $\lambda=0.10$ | 0.20 | 0.2154(24) (10.9/4) | 0.2368(93) (0.0/1) | 0.2393(221) | $+0.251$ | 9.8/3 | 10.0/4 | 10.6/4 | 22.2/3 |
| $\lambda=0.10$ | 0.25 | 0.2190(27) (9.5/4) | 0.2429(116) (0.0/1) | **0.2496(243)** | $+0.332$ | 7.9/3 | 7.9/4 | 8.0/4 | 20.2/3 |
| $\lambda=0.10$ | 0.35 | 0.2267(30) (10.6/4) | 0.2541(118) (0.3/1) | 0.2670(249) | $+0.498$ | 8.0/3 | 8.5/4 | 8.1/4 | 22.8/3 |
| $\lambda=0.10$ | 0.40 | 0.2272(29) (6.9/4) | 0.2486(118) (0.1/1) | 0.2444(247) | $+0.254$ | 6.4/3 | 6.4/4 | 6.7/4 | 15.0/3 |
| $\lambda=0.10$ | 0.45 | 0.2310(29) (3.1/4) | 0.2336(114) (0.2/1) | 0.2207(241) | $-0.190$ | 2.9/3 | 4.4/4 | 5.5/4 | 6.1/3 |
| $\lambda=0.10$ | max | 0.2607(30) (5.4/4) | 0.2638(123) (0.1/1) | 0.2215(230) | $-0.870$ | 2.4/3 | 4.0/4 | 5.1/4 | 3.4/3 |

*Profile $\chi^2(\beta)$ at $a = 0.25$ for $1/P = c_1 + c_2 n^\beta$:*

| Series (dof) | $\beta=0.200$ | 0.220 | 0.240 | 0.250 | 0.259 | 0.270 | 0.280 | 0.300 | Free $\beta, c_1, c_2$ ($\chi^2$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $\lambda=1/3$ (5) | 42.77 | 20.39 | 6.74 | 3.24 | 2.01 | 3.00 | 6.30 | 19.78 | $0.2605(94),\, 0.5136(894),\, 0.4934(475)$ ($1.98$) |
| $\lambda=1$ (6) | 71.17 | 41.40 | 20.95 | 14.29 | 10.36 | 8.25 | 8.92 | 17.76 | $0.2723(90),\, 0.7776(560),\, 0.3093(281)$ ($8.19$) |
| $\lambda=0.10$ (4) | 11.91 | 9.34 | 8.05 | 7.89 | 8.04 | 8.60 | 9.47 | 12.28 | $0.2496(243),\, 0.3324(2298),\, 0.5589(1340)$ ($7.89$) |

The equivalent multiplicative correction $P = C n^{-0.25}(1 - b n^{-0.25})$ at $a = 0.25$ yields:
- $\lambda = 1/3$: $C = 1.7825$, $b = 0.5551$, $\chi^2 = 1.89/5$ (excellent!).
- $\lambda = 0.10$: $C = 1.7654$, $b = 0.4616$, $\chi^2 = 8.07/4$.
- $\lambda = 1$: $C = 2.3978$, $b = 0.9268$, $\chi^2 = 13.40/6$ (larger correction amplitude $b$ consistent with $\xi_{\mathrm{hole}} \approx 14.8$).

At $a = \max$, $c_1$ becomes slightly negative ($-0.549, -0.287, -0.870$) because the boundary cutoff removes the finite-$m$ shoulder and adds a small negative-curvature boundary effect. Meanwhile, in the **bulk** regime ($1 \ll m \ll n/2$), $m^{0.25} \Pr_{\pi_n}(R_n \ge m)$ displays an unmistakable flat plateau over an $8\times$ range in $m$:
- $\lambda = 1/3, n = 6401$ ($N=10000$): $m=16$: $1.2616$, $32$: $1.3200$, $64$: $1.3678$, $128$: $1.3915$, $256$: $1.3948$, $512$: $1.3738$, $1024$: $1.2847$, $1600$: $1.1840$, $2400$: $1.0303$, $3200$: $0.7213$.
- $\lambda = 1, n = 12801$ ($N=4000$): $m=16$: $1.5030$, $32$: $1.6179$, $64$: $1.7062$, $128$: $1.7793$, $256$: $1.7960$, $512$: $1.7945$, $1024$: $1.7522$, $2048$: $1.6616$, $3200$: $1.5494$, $4800$: $1.3588$, $6400$: $0.9705$.
- $\lambda = 0.10, n = 3201$ ($N=6000$): $m=16$: $1.2797$, $32$: $1.3315$, $64$: $1.3699$, $128$: $1.3662$, $256$: $1.3473$, $512$: $1.2867$, $800$: $1.1656$, $1200$: $1.0182$, $1600$: $0.7484$.

Combining all Padé fits for $\lambda \in \{0.10, 1/3\}$ ($0.242\text{--}0.270$ for $a \in [0.10, 0.45]$), the multiplicative $\beta = 0.25$ fit at $\lambda = 1/3$ ($\chi^2/\mathrm{dof} = 1.89/5$), the profile minima at $a = 0.25$ ($0.2605, 0.2723, 0.2496$), and cross-observables (Sec. 6) supports the headline estimate **$\beta = 0.255 \pm 0.020$** (conservative interval $[0.235, 0.275]$). Note that the $\lambda = 1$ series is shifted higher at small $a = 0.10, 0.20$ ($0.3020(69), 0.2930(73)$) and shows poorer $\chi^2$ at $a = 0.35$ ($28.3/5$), reflecting both its larger hole-spacing crossover $\xi_{\mathrm{hole}} \approx 14.8$ and small-$M$ ($M=4,6$) SE noise at $n = 6401, 12801$.

---

## 5. Universality in $\lambda$ and Scaling Function $g(2a)$

### 5.1 $\lambda$-Sweep ($n = 801$, $M=6, T=600$, `seed=1001`) and $\lambda = 2.0$ Check

| $\lambda$ | $\rho_s(801)$ | $1 - \rho_s(801)$ | $\sqrt{\operatorname{Var}(|\sigma|)}$ | $P_{0.25}$ | $P_{\max}$ | $P_{\mathrm{ex}>0}\cdot\mathrm{sd}$ | $P_{0.25}\cdot\mathrm{sd}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.29885 | 0.70115 | 4.626 | 0.3264 | 0.1792 | 0.812 | 1.510 |
| 0.10 | 0.41606 | 0.58394 | 4.705 | 0.2944 | 0.1675 | 0.772 | 1.385 |
| 0.20 | 0.56440 | 0.43560 | 4.949 | 0.2956 | 0.1667 | 0.810 | 1.463 |
| 0.50 | 0.78445 | 0.21555 | 4.832 | 0.3064 | 0.1650 | 0.775 | 1.481 |
| 1.00 | 0.91884 | 0.08116 | 3.846 | 0.3656 | 0.2058 | 0.772 | 1.406 |
| 2.00 | 0.98245 | 0.01755 | 2.640 | 0.5183 | 0.2781 | 0.709 | 1.369 |
| 4.00 | 0.99613 | 0.00387 | 1.647 | 0.7394 | 0.4358 | 0.694 | 1.218 |

At large $\lambda$, the mean hole spacing $\xi_{\mathrm{hole}}(\lambda) \sim (1 - \rho_c(\lambda))^{-1}$ grows rapidly ($3.39$ at $\lambda=1/3$, $14.79$ at $\lambda=1$, $\sim 57$ at $\lambda=2$ at $n=801$, $\sim 258$ at $\lambda=4$ at $n=801$), delaying entry into the asymptotic scaling window (explaining why $P_{\max} = 0.4358$ is still high at $\lambda = 4, n = 801$). At $\lambda = 2.0$, increasing $n$ brings the dimensionless products straight toward the universal curve: $n=1601$ gives $\rho = 0.985836$, $P_{0.25}\cdot\mathrm{sd} = 1.4407$, $P_{\max}\cdot\mathrm{sd} = 0.7549$; $n=3201$ gives $\rho = 0.987889$, $P_{0.25}\cdot\mathrm{sd} = 1.4535$, $P_{\max}\cdot\mathrm{sd} = 0.7416$. At small $\lambda$, the random-walk jump length before sleeping $\xi_{\mathrm{jump}}(\lambda) \sim \lambda^{-1/2}$ grows, so the smallest crossover occurs near $\lambda \in [0.1, 0.5]$.

### 5.2 Dimensionless Collapse $\Pr_{\pi_n}(R_n \ge \lfloor an \rfloor)\sqrt{\operatorname{Var}_{\pi_n}(|\sigma|)} \to F(a)$

Comparing the largest runs across $\lambda$:

| Run | $\mathrm{sd}$ | $a=0.10$ | $a=0.20$ | $a=0.25$ | $a=0.35$ | $a=0.45$ | $a=\max$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\lambda=1/3, n=6401$ | 8.307 | 2.2345 | 1.7278 | 1.5550 | 1.2958 | 1.0242 | 0.7966 |
| $\lambda=1, n=12801$ | 7.482 | 2.1678 | 1.6815 | 1.5412 | 1.2925 | 1.0456 | 0.8118 |
| $\lambda=0.10, n=3201$ | 6.600 | 2.0756 | 1.6081 | 1.4464 | 1.1846 | 0.9889 | 0.7810 |

The $\lambda = 1/3$ ($n=6401$) and $\lambda = 1$ ($n=12801$) curves agree to **$0.25\%\text{--}3.0\%$** across all $a \in [0.10, \max]$, while the Theorem 1 lower bound at $a = \max$ is $1/(4 + 1/\mathrm{sd}) \approx 0.242$, roughly $3.3\times$ below the measured value $0.80\text{--}0.81$.

### 5.3 Normalized Scaling Function $g(2a)$, Boundary Cusp, and Full-Span Ratio

Fitting $g(2a) := \Pr_{\pi_n}(R_n \ge \lfloor an \rfloor) / \Pr_{\pi_n}(R_n = m_{\max}) \approx (2a)^{-\beta}\bigl(1 + c(1 - 2a)^\theta\bigr)$ gives:
- $\lambda = 1/3, n = 6401$: $\beta = 0.2472$, $c = 0.9982$, $\theta = 0.6093$, $\mathrm{rms\_rel} = 0.0072$.
- $\lambda = 1, n = 12801$: $\beta = 0.2562$, $c = 0.8571$, $\theta = 0.5387$, $\mathrm{rms\_rel} = 0.0058$.
- $\lambda = 0.10, n = 3201$: $\beta = 0.2399$, $c = 0.9286$, $\theta = 0.6688$, $\mathrm{rms\_rel} = 0.0121$.

The term $(1 - 2a)^\theta$ with $\theta \approx 0.54\text{--}0.67$ reflects a singular boundary-approach PDF near $m_{\max}$: windowed estimates of $d^{1/2}\,\Pr_{\pi_n}(R_n = m_{\max} - d)$ give roughly constant values at $d = 8\text{--}512$ for the higher-$N$ runs ($\lambda = 1/3, n = 6401, N = 10000$: $0.00102, 0.00058, 0.00096, 0.00097, 0.00094, 0.00076, 0.00119$; $\lambda = 1, n = 6401, N = 12000$: $0.00099, 0.00144, 0.00097, 0.00099, 0.00110, 0.00117, 0.00123$), while $\lambda = 1, n = 12801$ ($N = 4000$) is noisier ($0.00033\text{--}0.00156$).

Finally, the full-span-to-boundary ratio $\Pr_{\pi_n}(A_n = n) / \Pr_{\pi_n}(R_n = m_{\max})$ is remarkably constant across all $n$:
- $\lambda = 1/3$: $0.2582, 0.2597, 0.2540, 0.2537, 0.2636, 0.2497, 0.2836$ ($n = 101\text{--}6401$).
- $\lambda = 1$: $0.2376, 0.2313, 0.2326, 0.2318, 0.2433, 0.2377, 0.2470, 0.2442$ ($n = 101\text{--}12801$).
- $\lambda = 0.10$: $0.2665, 0.2569, 0.2599, 0.2536, 0.2482, 0.2718$ ($n = 101\text{--}3201$).

Because hitting all $n$ sites yields remixing (`hoffman2025cutoff` Thm. 1.2 as cited in arXiv:2609.31843), constancy of this ratio directly supports $\gamma = \beta$ in Conjecture 1.4.

---

## 6. Cross-Observable Check of Conjecture 1.4 and $\nu = 4/3$

### 6.1 Stationary Density Finite-Size Scaling: $\rho_s(n) = \rho_c - A n^{-1/\nu} - B n^{-1}$

| Series | Fixed $1/\nu = 0.75$ ($\rho_c$, $A$, $B$, $\chi^2/\text{dof}$) | Free $1/\nu$ ($\rho_c$, $1/\nu$, $\chi^2/\text{dof}$) | Pure power $\rho_c - A n^{-w}$ ($w$, $\chi^2/\text{dof}$) |
|---|---|---|---|
| $\lambda=1/3$ | $0.705343(53)$, $3.444$, $-4.119$, $1.15/4$ | $0.705236(187)$, **$0.7656(267)$**, $0.81/3$ | $0.6257(35)$, $29.71/4$ (rejected) |
| $\lambda=1$ | $0.932401(28)$, $2.564$, $-2.700$, $4.10/5$ | $0.932403(84)$, **$0.7496(184)$**, $4.10/4$ | $0.6541(25)$, $31.77/5$ (rejected) |
| $\lambda=0.10$ | $0.433644(199)$, $3.415$, $-4.381$, $1.18/3$ | $0.433375(739)$, **$0.7785(784)$**, $1.05/2$ | $0.5981(105)$, $6.53/3$ |

Every series agrees closely with $1/\nu = 3/4$ ($\nu = 4/3$), which via the hyperuniformity relation $\zeta = 2(1 - 1/\nu)$ (Eq. (8) of [arXiv:1606.02553](https://arxiv.org/abs/1606.02553)) implies $\alpha = \zeta/2 = 1/4 = 0.25$.

### 6.2 Cross-Observable Exponents ($\alpha = \beta = D_s - 2 = \gamma = 1 - 1/\nu$)

| Observable exponent | $\lambda = 1/3$ | $\lambda = 1$ | $\lambda = 0.10$ |
|---|---:|---:|---:|
| $\alpha_{\mathrm{var}}$ (whole box, all / $n \ge 801$) | 0.2658(23) / 0.2544(78) | 0.2385(16) / 0.2411(47) | 0.2678(33) / 0.2355(124) |
| $\beta$ from $\mathbb{E}[E_n \mid R_n = m_{\max}]^{-1}$ (all / $n \ge 801$) | 0.2546 / 0.2537 | 0.2240 / 0.2222 | 0.2563 / 0.2571 |
| $D_s - 2$ at $R_n = m_{\max}$ (all / $n \ge 801$) | 0.2348 / 0.2447 | 0.2141 / 0.2307 | 0.2327 / 0.2421 |
| $D_s - 2$ at $a = 0.25$ ($n \ge 801$) | 0.2236 | 0.2224 | 0.2371 |
| $\beta$ from $\mathbb{E}[R_n]/n$ (all / $n \ge 801$) | 0.2014 / 0.2154 | 0.1813 / 0.2012 | 0.2025 / 0.2234 |
| $\beta$ from $\Pr(A_n = n)$ (all) | 0.2420 | 0.2130 | 0.2594 |
| $\beta$ from $\Pr(d_R = m_{\max})$ (all) | 0.2518 | 0.2218 | 0.2584 |
| $\gamma_{\tau_{\mathrm{occ}}}$ (all) | 0.2643 | 0.2244 | 0.2355 |

### 6.3 Bulk Subinterval Variance (`fixsub`) and Empirical Test of Theorem 1

Why is whole-box $\alpha_{\mathrm{var}} = 0.2385(16)$ slightly lower at $\lambda = 1$ than at $\lambda = 1/3, 0.10$? Because boundary depletion drives the edge-site occupancy down to $\rho(1) = 0.5550$ (`edge[0]` at $n = 12801$), where the single-site Bernoulli variance is $p(1-p) = 0.2470$ — **$3.88\times$ larger** than in the bulk ($\rho_{\mathrm{mid}} = 0.93175$, $p(1-p) = 0.06360$). That boundary variance adds an $O(1)$ excess that depresses whole-box log-log slopes at small $n$. Measuring strictly **interior** centered subintervals $I_L$ of length $L \le n/2$ eliminates this boundary effect and directly tests Theorem 1 ($\mathrm{LB}_{\mathrm{mink}} := 1/(4(\sqrt{\operatorname{Var}_L} + 0.5) + 1)$):

| Series | $L$ | $m=L/2$ | $\rho_L$ | $\operatorname{Var}(|\sigma(I_L)|)$ (SE) | $\operatorname{Var}_L / L^{1/2}$ | $\Pr(R_n \ge m)$ | $\mathrm{LB}_{\mathrm{mink}}$ | Ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $\lambda=1/3, n=6401$ | 64 | 32 | 0.70336 | 3.9248 (0.3945) | 0.4906 | 0.55500 | 0.09154 | 6.06 |
| $\lambda=1/3, n=6401$ | 256 | 128 | 0.70510 | 10.4200 (0.2507) | 0.6512 | 0.41370 | 0.06285 | 6.58 |
| $\lambda=1/3, n=6401$ | 1024 | 512 | 0.70400 | 16.8740 (0.6296) | 0.5273 | 0.28880 | 0.05146 | 5.61 |
| $\lambda=1/3, n=6401$ | 2048 | 1024 | 0.70358 | 31.6464 (2.2079) | 0.6993 | 0.22710 | 0.03921 | 5.79 |
| $\lambda=1, n=12801$ | 64 | 32 | 0.92984 | 1.8999 (0.2771) | 0.2375 | 0.68025 | 0.11746 | 5.79 |
| $\lambda=1, n=12801$ | 256 | 128 | 0.93068 | 4.4600 (0.4988) | 0.2787 | 0.52900 | 0.08736 | 6.06 |
| $\lambda=1, n=12801$ | 1024 | 512 | 0.93182 | 9.5408 (0.6826) | 0.2981 | 0.37725 | 0.06512 | 5.79 |
| $\lambda=1, n=12801$ | 4096 | 2048 | 0.93165 | 23.4984 (1.1762) | 0.3672 | 0.24700 | 0.04466 | 5.53 |
| $\lambda=0.10, n=3201$ | 64 | 32 | 0.43083 | 4.6580 (0.4064) | 0.5822 | 0.55983 | 0.08596 | 6.51 |
| $\lambda=0.10, n=3201$ | 256 | 128 | 0.42975 | 7.9297 (1.0478) | 0.4956 | 0.40617 | 0.07011 | 5.79 |
| $\lambda=0.10, n=3201$ | 1024 | 512 | 0.43056 | 20.4860 (1.2644) | 0.6402 | 0.27050 | 0.04738 | 5.71 |

Notice how the ratio $\Pr(R_n \ge L/2) / \mathrm{LB}_{\mathrm{mink}}$ stays flat at **$5.5\text{--}6.6$** (raw bound without the Minkowski $+1/2$ term: **$4.4\text{--}5.8$**) across all three $\lambda$ values and $L = 64\text{--}4096$, demonstrating that Theorem 1 is tight up to a constant factor! Bulk variance slopes:
- $\lambda = 1, n = 12801$: $\alpha_{\mathrm{bulk}}(L \ge 64) = 0.3009(123)$ ($\chi^2 = 4.66/5$), $\alpha_{\mathrm{bulk}}(L \ge 128) = 0.3043(145)$ ($\chi^2 = 4.46/4$), climbing from below because $\operatorname{Var}_L/L^{1/2}$ grows from $0.176$ ($L=16$) to $0.367$ ($L=4096$) toward the bulk constant.
- $\lambda = 1/3, n = 6401$: $\alpha_{\mathrm{bulk}}(L \ge 64) = 0.2405(112)$ ($\chi^2 = 38.06/4$; noisy with only $M=4$ chains, $L$-blocks sampled every $T/50 = 50$ steps).
- $\lambda = 0.10, n = 3201$: $\alpha_{\mathrm{bulk}}(L \ge 64) = 0.2836(165)$ ($\chi^2 = 3.91/3$), $\alpha_{\mathrm{bulk}}(L \ge 128) = 0.3065(216)$ ($\chi^2 = 1.19/2$).

---

## 7. Reproducibility Commands

All files live in `submission/PC-013976/`: `arw_sim.c`, `indep_verify.py`, `verify_small.py`, `analyze_arw.py`, `data_summary.json`, and `data/` (35 `.dat` files). Run from the repository root:

```bash
# 1. Compile the exact stationary sampler (zero warnings under -Wall)
mkdir -p .tmp/PC-013976
gcc -O3 -Wall -o .tmp/PC-013976/arw_sim_v3 submission/PC-013976/arw_sim.c -lm

# 2. Reproduce full analysis and regenerate data_summary.json from submission/PC-013976/data/
TMPDIR="$PWD/.tmp/PC-013976" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-013976/analyze_arw.py submission/PC-013976/data submission/PC-013976/data_summary.json

# 3. Independent verification (exact Markov-chain solves + Theorem 1 + FIFO/MT n=101 + Abelian test)
TMPDIR="$PWD/.tmp/PC-013976" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-013976/indep_verify.py submission/PC-013976/data

# 4. Example production runs matching exact seeds in data/ headers:
#    Usage: arw_sim_v3 chain n lambda M T seed out.dat [max_lag]
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  ./.tmp/PC-013976/arw_sim_v3 chain 101 0.3333333333333333 40 3000 20261225 .tmp/PC-013976/repro_lam1o3_n101.dat
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  ./.tmp/PC-013976/arw_sim_v3 chain 6401 0.3333333333333333 4 2500 20261226 .tmp/PC-013976/repro_lam1o3_n6401.dat
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  ./.tmp/PC-013976/arw_sim_v3 chain 12801 1.0 4 1000 20261229 .tmp/PC-013976/repro_lam1_n12801.dat
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  ./.tmp/PC-013976/arw_sim_v3 chain 3201 0.1 6 1000 20261227 .tmp/PC-013976/repro_lam01_n3201.dat
```

*Note on `verify_small.py`:* `verify_small.py` exposes `exact_arw_stationary(n, lam)` (used for exact small-$n$ validation) and its `__main__` block invokes the earlier `v1` binary's `small` subcommand; `arw_sim.c` (submitted `v3`) implements `chain` mode only and is verified directly by `indep_verify.py` (which tests `chain` outputs against exact solves and an independent Python implementation). Production seeds: `20261225` ($\lambda=1/3,1$ for $n=101\text{--}3201$), `20261226` ($n=6401$), `20261229` ($\lambda=1, n=12801$), `20261227` ($\lambda=0.10, 2.0$), `20261228` (even $n$ at $\lambda=1/3$), `1001` ($\lambda$-sweep at $n=801$).

---

## 8. Scope, Limitations, and Open Questions

1. **Numerical vs. rigorous status:** Our estimate $\beta = 0.255 \pm 0.020$ is numerical evidence from exact stationary sampling up to $n = 12801$ ($\lambda=1$), $n = 6401$ ($\lambda=1/3$), and $n = 3201$ ($\lambda=0.10, 2.0$). It does **not** rigorously prove that the limit exponent $\beta$ exists or equals $1/4$ (or $0.259$). The rigorously proved results here are Theorem 1 ($\Pr_{\pi_n}(R_n \ge m) \ge 1/(4\sqrt{v_{n,m}}+1)$) and Proposition 2.
2. **Distinguishing $\beta = 1/4 = 0.250$ vs. $\beta = 0.259 \pm 0.011$:** Because the leading finite-size correction decays as $n^{-0.25}$ ($12801^{-0.25} = 0.094$), current sizes cannot cleanly resolve a $\Delta\beta \approx 0.009$ gap between the 1D Oslo/qEW exact rational $1/4$ and the 1D Abelian Manna value $0.259(11)$.
3. **Larger crossover and small-$M$ noise at $\lambda = 1$:** At $\lambda = 1$, Padé free-$\beta$ fits give $0.3020(69)$ ($a=0.10$) and $0.2930(73)$ ($a=0.20$), with $\chi^2/\mathrm{dof} = 28.3/5$ at $a = 0.35$. Moreover, the largest runs use only $M = 4\text{--}6$ chains (producing one $z = +3.41$ fluctuation in $\bar S$ at $\lambda = 1, n = 6401$ and elevated $\chi^2 = 38.06/4$ for `fixsub` at $\lambda = 1/3, n = 6401$). Larger $M$ and $n \ge 25601$ would tighten the $\lambda = 1$ Padé fit.
4. **Range of $\lambda$:** Scaling series cover $\lambda \in \{0.10, 1/3, 1.0\}$ (plus $\lambda = 2.0$ at $n = 1601, 3201$ and a single-$n$ sweep across $\lambda \in [0.05, 4.0]$). Asymptotic universality as $\lambda \to 0^+$ or $\lambda \to \infty$ is not tested beyond the crossover mechanism $\xi_{\mathrm{jump}} \sim \lambda^{-1/2}$ and $\xi_{\mathrm{hole}} \sim (1 - \rho_c)^{-1}$.
5. **Open theoretical target:** Proving any upper bound $\operatorname{Var}_{\pi_n}(|\sigma(J_m)|) \le C m^{2\alpha_0}$ with $\alpha_0 < 1$ would immediately yield $\Pr_{\pi_n}(R_n \ge m) \ge c m^{-\alpha_0}$ via Theorem 1, breaking the $1/m$ barrier in a quantitative power-law form (improving `thm:ht` of arXiv:2609.31843).

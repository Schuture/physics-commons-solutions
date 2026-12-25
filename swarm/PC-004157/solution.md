# PC-004157: Absence of a Glass Branch and Gardner Phase in the High-Dimensional Collective-Coordinate Replica Theory of Canonical Stealthy Ground States

## Summary

We analyze the high-dimensional ($d \to \infty$) limit of the canonical $T \to 0^+$ stealthy collective-coordinate ground-state ensemble for $0 < \chi = M/[d(N-1)] < 1/2$, following the thermodynamic limit $N \to \infty$ at fixed $d$ and then $d \to \infty$.

**Main finding (verdict: `partial`).** Both the proposed high-$d$ hard-sphere mapping of Morse, Steinhardt, and Torquato [arXiv:2404.16819] and the direct $d \to \infty$ collective-coordinate replica free energy indicate **no glass branch and no Gardner phase** for any $0 < \chi < 1/2$:

1. **Hard-sphere mapping diagnostic & structural critique.** Under the scaling $\widehat{\varphi} = 2^d \varphi / d = \chi$ proposed in [arXiv:2404.16819, Eq. (17)–(21)] (and even under the lattice relation $\widehat{\varphi} = 2\chi$ of Eq. (12)), the entire disordered stealthy regime $0 < \chi < 1/2$ maps to $\widehat{\varphi} \in (0, 1/2)$ (or $(0, 1)$), far below the exact $d \to \infty$ hard-sphere dynamical transition $\widehat{\varphi}_d = 4.80677870\ldots$ [arXiv:1404.6809; arXiv:1411.0826], where the Gardner line ends ($\widehat{\varphi}_G(\widehat{\varphi}_d) = \widehat{\varphi}_d$). Moreover, we show explicitly why the real-space hard-sphere mapping is **not** structurally exact in $d \to \infty$: the stealthy pair potential $v(\mathbf{r})$ is long-range and oscillating with a Kac-like turning point at $Kr = d/2$, giving an RPA liquid free energy $\beta f_{\mathrm{liq}} = d\chi \ln(1 + \beta\rho\tilde{v}_0)$, $g_2(0) = e^{-2d\chi} \to 0$, and a collective-coordinate log-determinant replica functional rather than the two-body hard-sphere Mayer functional.
2. **Direct collective-coordinate replica functional and exact non-existence theorems.** Via an exact Hubbard–Stratonovich transformation for $n$ replicas at finite temperature ($\gamma = \beta \rho \tilde{v}_0 \in (0, \infty]$) and in the $T \to 0^+$ limit ($\gamma \to \infty$), we obtain the leading $d \to \infty$ reduced replica functional
   $$\mathcal{F}_n(Q; \gamma) = -\frac{1}{2}\ln\det'(Q) + \chi \ln\det\!\big(\gamma^{-1} I + C(Q)\big), \qquad C_{ab}(Q) = \exp\!\left(-\frac{Q_{aa} + Q_{bb} - 2 Q_{ab}}{2}\right),$$
   where $Q_{ab} = \frac{K^2}{d}\mathbf{u}^a \cdot \mathbf{u}^b$ is the scaled cage overlap matrix on the zero-sum subspace $\sum_{a=1}^n \mathbf{u}^a = 0$. Within this functional we **prove analytically** that for all $0 < \chi < 1/2$ and all $\gamma \in (0, \infty]$:
   - **Theorem 1 (No RS glass):** No finite-cage ($0 < y < \infty$) replica-symmetric stationary point exists for any $n \ge 0$ or any finite-$d$ radial shell distribution of $|\mathbf{k}|/K \in (0, 1]$.
   - **Theorem 2 (No $K$-step RSB glass):** No $K$-step RSB stationary point exists for any $K \ge 1$, either in the Parisi continuation $0 < m_1 < \dots < m_K \le 1$ ($q_0 = 0$, or $q_0 > 0$ at $n = 1$) or in the cloned hierarchy $1 < m_K < \dots < m_1 = n$ ($q_0 = 0$); by induction every finite overlap escapes to $y_r = \infty$ ($q_r = 0$, liquid). The same boundary inequality holds in discretized continuous fRSB checks at $m_1 > 0$ ($K = 100, 200$) and in a bimodal $n = 2$ bound/unbound ansatz.
   - **Theorem 3 (Pinned Franz–Parisi branch & positive replicon):** Introducing an external harmonic pinning field $\frac{1}{2}\epsilon \sum_{i=1}^N |\mathbf{r}_i - \mathbf{r}_i^0|^2$ ($\hat{\epsilon} = \epsilon / K^2 > 0$) to an equilibrium ground state $\mathbf{r}^0$ produces a unique smooth branch $\tilde{y} = y/2$, $\hat{\epsilon}(y) = \frac{2}{y} - \frac{2\chi}{e^{y/2}-1}$ connecting continuously to the liquid ($y \to \infty$) as $\hat{\epsilon} \to 0^+$, with **strictly positive replicon eigenvalue** $\lambda_R(y) = \frac{2}{y^2}\left[1 - 2\chi\left(\frac{y/2}{e^{y/2}-1}\right)^2\right] > \frac{2(1-2\chi)}{y^2} > 0$ for all $y > 0$ and $0 < \chi < 1/2$.
3. **Marchenko–Pastur constraint Gram spectrum.** For typical disordered ground states in $d \to \infty$ (under factorized high-$k$ multi-point moments), the normalized $2M \times 2M$ constraint Gram matrix $H = \frac{2}{K^2} J J^T$ has Marchenko–Pastur moments with aspect ratio $2\chi \in (0, 1)$, supported on $[(1-\sqrt{2\chi})^2, (1+\sqrt{2\chi})^2]$, strictly gapped away from zero for all $0 < \chi < 1/2$ and closing only at $\chi = 1/2$.
4. **Verification.** All analytical bounds, integrals, and stability eigenvalues are verified numerically in [`verify_theory.py`](file://verify_theory.py) (with quadrature convergence tables and complex-step derivative checks to $10^{-11}\text{--}10^{-15}$), and the theoretical predictions are tested directly by canonical Hamiltonian Monte Carlo (HMC) and L-BFGS simulations in $d = 1, 2, 3, 4, 6, 8$ in [`simulate_stealthy.py`](file://simulate_stealthy.py) and [`postprocess_fdT.py`](file://postprocess_fdT.py).

**Why `partial` rather than a full rigorous theorem.** While Theorems 1–3 are completely rigorous proofs for $\mathcal{F}_n(Q; \gamma)$, deriving $\mathcal{F}_n(Q; \gamma)$ from the microscopic canonical measure under the sequential limit $\lim_{d\to\infty}\lim_{N\to\infty}\lim_{\beta\to\infty}$ drops the $p \ge 3$ momentum-conservation cumulants ($\mathbf{k}_1 + \dots + \mathbf{k}_p = 0$) and anisotropic single-particle fluctuations. We show explicitly that the leading omitted terms (the 2-loop sunset $\propto d^2 \chi^2 \bar{\alpha}_d \sim \frac{3}{2}\sqrt{\frac{6}{\pi}}\,d^{3/2}(3/4)^{d/2}\chi^2$, the 1-loop bubble log integral, the $p=4$ melon probability, and $O(1/d)$ anisotropic variance) vanish as $d \to \infty$, but we do **not** have a rigorous non-perturbative proof bounding all orders simultaneously or excluding hidden non-Gaussian/spatially correlated phases (see Section 8).

---

## 1. Model Definition and $T \to 0^+$ Measure

Consider $N$ classical particles $\mathbf{r}_1, \dots, \mathbf{r}_N \in F$ in a $d$-dimensional periodic box $F$ of volume $V = N/\rho$. Let $\mathcal{K}_+$ select one vector from each pair $\{\mathbf{k}, -\mathbf{k}\}$ of nonzero reciprocal lattice vectors with $0 < |\mathbf{k}| \le K$, with $M = |\mathcal{K}_+|$ and $\chi = M/[d(N-1)] \in (0, 1/2)$. In the thermodynamic limit $N \to \infty$ at fixed $d$ and $\rho$,
$$\chi = \frac{v_d K^d}{2 d \rho (2\pi)^d}, \qquad v_d = \frac{\pi^{d/2}}{\Gamma(1 + d/2)}.$$
With $\tilde{n}(\mathbf{k}) = \sum_{j=1}^N e^{-i\mathbf{k}\cdot\mathbf{r}_j} = \sqrt{N}[A(\mathbf{k}) + i B(\mathbf{k})]$ and positive weights $\tilde{v}(\mathbf{k}) > 0$ on $\mathcal{K}_+$ (zero for $|\mathbf{k}| > K$), the shifted collective-coordinate potential is
$$\Phi(\mathbf{r}^N) = \frac{1}{2V} \sum_{0 < |\mathbf{k}| \le K} \tilde{v}(\mathbf{k}) |\tilde{n}(\mathbf{k})|^2 = \rho \sum_{\mathbf{k} \in \mathcal{K}_+} \tilde{v}(\mathbf{k}) \big[A(\mathbf{k})^2 + B(\mathbf{k})^2\big].$$
(The constant $-\frac{N}{2V}\sum_{0<k\le K} \tilde{v}(\mathbf{k})$ drops out of the canonical measure.) The ground-state manifold $\mathcal{M} = \{\mathbf{r}^N \in F^N : A(\mathbf{k}) = B(\mathbf{k}) = 0 \ \forall \mathbf{k} \in \mathcal{K}_+\}$ is cut out by $2M = 2\chi d(N-1) < d(N-1)$ real equality constraints. At regular points where the $2M \times dN$ Jacobian $J(\mathbf{r}^N)$ has full row rank $2M$, the coarea formula gives the $T \to 0^+$ ($\beta \to \infty$) asymptotic partition function
$$Z_N(\beta) = \int_{F^N} \frac{d\mathbf{r}^N}{V^N} e^{-\beta \Phi(\mathbf{r}^N)} \sim \left(\frac{\pi}{\beta \rho}\right)^M \left(\prod_{\mathbf{k} \in \mathcal{K}_+} \tilde{v}(\mathbf{k})\right)^{-1} \int_{\mathcal{M}} \frac{d\mathcal{H}_{dN - 2M}(\mathbf{r}^N)}{V^N \sqrt{\det(J J^T)}}.$$
Because $\prod_{\mathbf{k}} \tilde{v}(\mathbf{k})^{-1}$ factors out, the canonical $T \to 0^+$ measure on regular points of $\mathcal{M}$ is independent of the positive weights $\tilde{v}(\mathbf{k})$. Without loss of generality, for the $\beta \to \infty$ limit we set $\tilde{v}(\mathbf{k}) = \tilde{v}_0 = 1/\rho$ on $0 < |\mathbf{k}| \le K$, and write $\gamma \equiv \beta \rho \tilde{v}_0$ (taking $\gamma \to \infty$ for $T \to 0^+$). In our HMC code, $\Phi_{\mathrm{code}} = \frac{1}{2}\sum_{\mathbf{k}\in\mathcal{K}_+} S(\mathbf{k})$ at temperature $T$, which corresponds to $\gamma = 1/(2T)$, i.e., $\gamma^{-1} = 2T$.

---

## 2. Hard-Sphere Mapping Entry Point and Structural Breakdown

### 2.1 Result under the [arXiv:2404.16819] mapping

In [arXiv:2404.16819] (Morse, Steinhardt, Torquato, *Phys. Rev. Research* 6, 033260, 2024), Sec. IV proposes $S(k, \chi) = g_2^{\mathrm{HS}}(r=k, \widehat{\varphi})$ with $\widehat{\varphi} = 2^d \varphi / d = \chi$ ($b(d) = 1$), yielding to first order
$$S(k) = \Theta(k - K)\big[1 + d\chi \alpha_d(k; K) + \mathcal{O}(\chi^2)\big], \qquad \alpha_d(t; 1) = I_{1 - t^2/4}\!\left(\frac{d+1}{2}, \frac{1}{2}\right),$$
where $I_x(a, b)$ is the regularized incomplete beta function. (The earlier scaling of [arXiv:1503.06436], $\varphi = b_{\mathrm{old}}(d)\chi$ with $b_{\mathrm{old}}(d) = [2^d \alpha_d(1; 1)]^{-1}$, yields $\widehat{\varphi} = \chi / [d\alpha_d(1;1)] \sim \chi \sqrt{\pi/(6d)} (4/3)^{d/2} \to \infty$ as $d \to \infty$, which [arXiv:2404.16819] rejects because it gives $S(K^+) = 1 + \chi + \mathcal{O}(\chi^2) \not\to 1$.)

In real-space $d \to \infty$ hard spheres [arXiv:1404.6809; arXiv:1411.0826], the dynamical (MCT/1RSB) glass transition occurs at
$$\frac{1}{\widehat{\varphi}_d} = \max_{A > 0} \left[ A e^{-A} \int_{-\infty}^{\infty} du \, e^u \frac{(q'(u; A))^2}{q(u; A)} \right], \qquad q(u; A) = \frac{1}{2}\operatorname{erfc}\!\left(-\frac{u}{\sqrt{4A}}\right).$$
Furthermore, [arXiv:1411.0826] (Rainone, Urbani, Yoshino, Zamponi, *Phys. Rev. Lett.* 114, 015701, 2015) establishes that the Gardner transition line $\widehat{\varphi}_G(\widehat{\varphi}_g)$ exists only along glass branches prepared at $\widehat{\varphi}_g \ge \widehat{\varphi}_d$ and terminates at $\widehat{\varphi}_G(\widehat{\varphi}_d) = \widehat{\varphi}_d$.

Computing $\widehat{\varphi}_d$ numerically with substitution $u = 2\sqrt{A}z$ over $z \in [\sqrt{A} - \mathrm{hw}, \sqrt{A} + \mathrm{hw}]$ (`verify_theory.py`):

| `half_width` | `quad` tol | $A_d$ | $M_{\max}$ | $\widehat{\varphi}_d = 1/M_{\max}$ |
| ---: | ---: | ---: | ---: | ---: |
| 8.0 | `1e-8` | 0.57667996 | 0.2080395336783308 | 4.806778703639053 |
| 12.0 | `1e-10` | 0.57667996 | 0.2080395336783354 | 4.806778703638946 |
| 16.0 | `1e-12` | 0.57667997 | 0.2080395336783354 | 4.806778703638947 |
| 20.0 | `1e-13` | 0.57667998 | 0.2080395336783355 | 4.806778703638945 |

Relative difference between `hw=16` (relied on) and `hw=20` (beyond): $3.70 \times 10^{-16}$.

Under the [arXiv:2404.16819] mapping $\widehat{\varphi} = \chi$, every $0 < \chi < 1/2$ lies nearly a factor of 10 below $\widehat{\varphi}_d = 4.80677870\ldots$ (and even under the dual-lattice relation $\chi_\Lambda = \widehat{\varphi}_{\Lambda^*}/2$ of Eq. (12) in [arXiv:2404.16819], $\widehat{\varphi} = 2\chi \in (0, 1) < \widehat{\varphi}_d$). Thus the heuristic mapping predicts a pure liquid with **no glass branch and no Gardner transition**.

### 2.2 Why the real-space hard-sphere mapping is not structurally exact in $d \to \infty$

The pair potential corresponding to $\tilde{v}(\mathbf{k}) = \rho^{-1}\Theta(K - |\mathbf{k}|)$ is
$$v(\mathbf{r}) = \frac{1}{\rho}\left(\frac{K}{2\pi r}\right)^{d/2} J_{d/2}(Kr) = 2d\chi \, \Gamma\!\left(1 + \frac{d}{2}\right)\left(\frac{2}{Kr}\right)^{d/2} J_{d/2}(Kr).$$
Its high-$d$ geometry is completely different from short-range hard spheres:
- **Core ($r = \mathcal{O}(\sqrt{d}/K)$):** $v(0) = 2d\chi$ and $v(r)/v(0) \to e^{-K^2 r^2/(2d)}$. The volume fraction of this Gaussian core is $\rho v_d (\sqrt{d}/K)^d \sim (e/\sqrt{d})^d \to 0$ (since the ball radius of volume $\rho^{-1}$ satisfies $Kr_{\mathrm{ball}} = K(\rho v_d)^{-1/d} \sim d/e$).
- **Turning point ($Kr \approx d/2$, i.e., $r/r_{\mathrm{ball}} \approx e/2 \approx 1.359$):** Here $z \sim (e/2)^d \to \infty$ neighbors each interact weakly with $|v(r)| \sim (2/e)^{d/2}$, and by Parseval's identity $\rho \int_{\mathbb{R}^d} v(\mathbf{r})^2 d\mathbf{r} = \frac{v_d K^d}{\rho(2\pi)^d} = 2d\chi = v(0)$.
- **Liquid free energy and $g_2(0)$:** The liquid phase is governed by the RPA/ring sum $\beta f_{\mathrm{liq}} = d\chi \ln(1 + \gamma)$ (not the hard-sphere second virial $\frac{d}{2}\widehat{\varphi}$). For $S(k) = 1 + \rho\mathcal{F}[e^{-w(r)} - 1](k)$ with $w(r) = v(r)$, we get $S(k) = \Theta(k - K)[1 + d\chi \alpha_d(k; K) + \dots]$ (notice the $O(\chi)$ prefactor in $S(k)$ agrees with [arXiv:2404.16819] Eq. (21) with $b(d) = 1$, i.e., $S(K^+) = 1 + \chi/2$ in $d = 1$ rather than $1 + \chi$ as claimed in [arXiv:1503.06436]), while at $r = 0$, $g_2(0) = e^{-2d\chi} \to 0$ (creating a soft exclusion hole of radius $r^* \sim \sqrt{2d\ln(2d\chi)}/K$, whose packing fraction $\rho v_d (r^*)^d \sim (e\sqrt{2\ln(2d\chi)/d})^d \to 0$ is still vanishingly small).
- **Cage displacement scaling:** In real-space hard spheres, $|\mathbf{u}| \sim \sigma/\sqrt{d}$ so $\hat{\mathbf{r}}\cdot\mathbf{u} \sim \sigma/d$ probes the boundary layer. In the stealthy potential, $v(r)$ oscillates on wavelength $2\pi/K$, so $|\mathbf{u}| \sim \sqrt{d}/K$ makes both $\mathbf{k}\cdot\mathbf{u}$ and $K\hat{\mathbf{r}}\cdot\mathbf{u}$ be $\mathcal{O}(1)$. Thus the natural rescaled MSD matrix is $y_{ab} = \frac{K^2}{d}\langle |\mathbf{u}^a - \mathbf{u}^b|^2 \rangle = \mathcal{O}(1)$.

A direct replica calculation of the stealthy model itself—not borrowed from hard spheres—is therefore essential.

---

## 3. Collective-Coordinate $n$-Replica Functional in $d \to \infty$

### 3.1 Exact Hubbard–Stratonovich representation

To probe amorphous glass states in a system without quenched disorder, replicate the $N$ particles $n$ times with matched labels $\mathbf{r}_i^a = \mathbf{R}_i + \mathbf{u}_i^a$ ($a = 1, \dots, n$, $\sum_{a=1}^n \mathbf{u}_i^a = 0$), and define the scaled single-particle overlap and MSD matrices
$$Q_{i,ab} = \frac{K^2}{d} \mathbf{u}_i^a \cdot \mathbf{u}_i^b, \qquad y_{i,ab} = \frac{K^2}{d} |\mathbf{u}_i^a - \mathbf{u}_i^b|^2 = Q_{i,aa} + Q_{i,bb} - 2 Q_{i,ab}.$$
Applying the exact complex Hubbard–Stratonovich identity to every mode $\mathbf{k} \in \mathcal{K}_+$ and every replica $a = 1, \dots, n$,
$$\exp\!\left(-\frac{\gamma}{N}|\tilde{n}_a(\mathbf{k})|^2\right) = \frac{N}{\pi \gamma}\int_{\mathbb{C}} d^2\phi_{\mathbf{k}}^a \exp\!\left(-\frac{N}{\gamma}|\phi_{\mathbf{k}}^a|^2 + 2i \operatorname{Re}\!\big[(\phi_{\mathbf{k}}^a)^* \tilde{n}_a(\mathbf{k})\big]\right),$$
we integrate over the $N$ center-of-mass positions $\mathbf{R}_1, \dots, \mathbf{R}_N \in F$ at fixed $\{\mathbf{u}_i^a\}$. Defining $\tilde{\phi}_{\mathbf{k},i} = \sum_{a=1}^n \phi_{\mathbf{k}}^a e^{i\mathbf{k}\cdot\mathbf{u}_i^a}$ (with $\tilde{\phi}_{-\mathbf{k},i} = \tilde{\phi}_{\mathbf{k},i}^*$), the exact $n$-replica partition function is
$$Z_N^{(n)}(\gamma) = \mathcal{C}_{n,M,\gamma} \int \prod_{i=1}^N d\mu(\mathbf{u}_i) \int \prod_{a,\mathbf{k}} d^2\phi_{\mathbf{k}}^a \exp\!\left(-\frac{N}{\gamma}\sum_{a,\mathbf{k}\in\mathcal{K}_+} |\phi_{\mathbf{k}}^a|^2 + \sum_{i=1}^N \ln\!\left[\frac{1}{V}\int_F d\mathbf{R}_i \, e^{i\sum_{0<|\mathbf{k}|\le K} \tilde{\phi}_{\mathbf{k},i} e^{i\mathbf{k}\cdot\mathbf{R}_i}}\right]\right).$$
Expanding the logarithm in cumulants of the zero-mean field $\Psi_i(\mathbf{R}_i) = \sum_{0<|\mathbf{k}|\le K} \tilde{\phi}_{\mathbf{k},i} e^{i\mathbf{k}\cdot\mathbf{R}_i}$:
- **2nd cumulant (exact Gaussian integral):** $-\frac{1}{2}\sum_{i=1}^N \sum_{0<|\mathbf{k}|\le K} |\tilde{\phi}_{\mathbf{k},i}|^2 = -N \sum_{\mathbf{k}\in\mathcal{K}_+} \phi_{\mathbf{k}}^\dagger C(\mathbf{k}; \{\mathbf{u}_i\}) \phi_{\mathbf{k}}$, where
  $$C_{ab}(\mathbf{k}; \{\mathbf{u}_i\}) = \frac{1}{N} \sum_{i=1}^N e^{i\mathbf{k}\cdot(\mathbf{u}_i^a - \mathbf{u}_i^b)}.$$
  Integrating out $\phi_{\mathbf{k}}$ gives exactly (up to a constant independent of $\{\mathbf{u}_i\}$)
  $$\exp\!\left(-\sum_{\mathbf{k} \in \mathcal{K}_+} \ln\det\!\big[\gamma^{-1} I + C(\mathbf{k}; \{\mathbf{u}_i\})\big]\right).$$
  Note that at fixed $\{\mathbf{u}_i\}$, the $\mathbf{k}_1 + \mathbf{k}_2 = 0, \mathbf{k}_3 + \mathbf{k}_4 = 0$ pairing in the 4th moment $\frac{1}{24}\overline{\Psi_i^4}$ cancels $-\frac{1}{8}(\overline{\Psi_i^2})^2$ identically!
- **Higher cumulants ($p \ge 3$):** involve $\mathbf{k}_1 + \dots + \mathbf{k}_p = 0$ with all $|\mathbf{k}_j| \le K$ (see Section 3.3).

### 3.2 Self-consistent single-molecule potential and exact saddle-point reduction

Split $C_{ab}(\mathbf{k}; \{\mathbf{u}_i\}) = C_{ab}^{\mathrm{iso}} + \delta C_{ab}^{\mathrm{aniso}}(\mathbf{k})$, where
$$C_{ab}^{\mathrm{iso}} = \frac{1}{N}\sum_{i=1}^N \mathbb{E}_{|\mathbf{k}|=k}\!\big[e^{i\mathbf{k}\cdot(\mathbf{u}_i^a - \mathbf{u}_i^b)}\big] \xrightarrow{d\to\infty} \frac{1}{N}\sum_{i=1}^N e^{-y_{i,ab}/2},$$
because the radial integral $\frac{1}{N}\sum_{0<|\mathbf{k}|\le K} f(k/K) = 2d\chi \cdot d\int_0^1 t^{d-1} f(t)\, dt$ concentrates on $t = 1 - \mathcal{O}(1/d)$ as $d \to \infty$. Introducing a matrix Lagrange multiplier $G_{ab}$ enforcing $C_{ab} = C_{ab}^{\mathrm{iso}}$ yields
$$Z_N^{(n)} \simeq \int dC\, dG \, \exp\!\left(N \mathcal{S}_n[C, G; \gamma]\right),$$
$$\frac{\mathcal{S}_n[C, G; \gamma]}{d} = -\chi \ln\det(\gamma^{-1} I + C) + \chi \operatorname{Tr}(G C) + \frac{1}{d}\ln \mathcal{Z}_1[G],$$
$$\mathcal{Z}_1[G] = \int \prod_{a=1}^n d\mathbf{u}^a \, \delta\!\left(\frac{1}{n}\sum_{a=1}^n \mathbf{u}^a\right) \exp\!\left(-d\chi \sum_{a,b=1}^n G_{ab} e^{-K^2|\mathbf{u}^a - \mathbf{u}^b|^2/(2d)}\right).$$
Passing to the Wishart variable $Q_{ab} = \frac{K^2}{d}\mathbf{u}^a\cdot\mathbf{u}^b \succ 0$ on the zero-sum hyperplane $\mathbf{1}^\perp$ (Jacobian $(\det' Q)^{(d-n)/2} dQ$, exact for all $d \ge n$) and taking $d \to \infty$ by Laplace's method gives the saddle-point equations $G = (\gamma^{-1} I + C)^{-1}$ and $C_{ab} = e^{-y_{ab}(Q)/2}$, which reduce directly to extremizing $\mathcal{F}_n(Q; \gamma) = -\frac{1}{d}\mathcal{S}_n$:
$$\mathcal{F}_n(Q; \gamma) = -\frac{1}{2}\ln\det'(Q) + \chi \ln\det\!\big(\gamma^{-1} I + C(Q)\big), \qquad C_{ab}(Q) = \exp\!\left(-\frac{Q_{aa} + Q_{bb} - 2Q_{ab}}{2}\right). \tag{1}$$
At finite $d$ (retaining the exact radial shell distribution of $t = |\mathbf{k}|/K \in (0, 1]$ while neglecting $p \ge 3$ cumulants), Eq. (1) becomes
$$\mathcal{F}_n^{\mathrm{shell}, d}(Q; \gamma) = -\frac{1}{2}\ln\det'(Q) + \chi \left\langle \ln\det\!\big(\gamma^{-1} I + C(t^2 Q)\big) \right\rangle_{0 < |\mathbf{k}| \le K}. \tag{2}$$

(Because $C_{ab}$ varies per particle via $y_{i,ab}$, the single-molecule potential in $\mathcal{Z}_1[G]$ automatically sums the $\mathcal{O}(Nd)$ fluctuation terms such as $S_4^{\mathrm{pair}}/(Nd) = \frac{\chi^2}{4}\sum_{a,b,c,d} G_{ab} G_{cd} e^{-(\hat\Delta_{ab}+\hat\Delta_{cd})/2} \hat{C}_{ab,cd}^2$ that would otherwise shift the naive Gaussian-cage expansion!)

### 3.3 Quantitative suppression of omitted diagrams as $d \to \infty$

At fixed cage MSD ($q < 1$, $\|G\| = \mathcal{O}(1)$):
- **2-loop sunset ($p = 3$):** proportional to $(2\chi d)^2 \bar{\alpha}_d$, where $\bar{\alpha}_d = d\int_0^1 t^{d-1} \alpha_d(t; 1)\, dt \sim \frac{3}{2}\sqrt{\frac{6}{\pi d}}\,(3/4)^{d/2}$.
- **1-loop bubble necklace:** $I_{\mathrm{bub}}(d; \chi) = d\int_0^1 t^{d-1} \ln(1 + \chi d \alpha_d(t; 1))\, dt$ (dominated by $t$ near $1$; the region $\chi d \alpha_d(t;1) \gtrsim 1$ has $t \lesssim \sqrt{8\ln(\chi d)/d}$ and exponentially tiny volume $t^d \sim (\ln d / d)^{d/2}$).
- **4-mode melon ($p = 4$):** $\mathbb{P}_{k_j \sim \mathrm{Unif}(B_1^d)}(|\mathbf{k}_1+\mathbf{k}_2+\mathbf{k}_3|\le 1)$, decaying exponentially with $d$.
- **Anisotropic $\delta C^{\mathrm{aniso}}(\mathbf{k})$:** for independent $\mathbf{u}_i$, $\sum_{\mathbf{k}}\operatorname{Tr}(G\delta C^{\mathrm{aniso}} G\delta C^{\mathrm{aniso}})$ contributes $\mathcal{O}(d)$ from $i = j$ and $\mathcal{O}(N)$ from $p=2$ cross terms $\frac{1}{2}\chi N \hat\Delta^2$, both subleading to $\mathcal{O}(Nd)$.

Exact numerical evaluation from `verify_theory.py` (sanity checks: $|\alpha_2(1;1) - (\frac{2}{3} - \frac{\sqrt{3}}{2\pi})| = 1.11 \times 10^{-16}$, $|\alpha_3(1;1) - \frac{5}{16}| = 2.22 \times 10^{-16}$):

| $d$ | $d\alpha_d(1;1)$ | $d^2 \bar{\alpha}_d$ | $\bar{\alpha}_d / \bar{\alpha}_d^{\mathrm{asym}}$ | $I_{\mathrm{bub}}(d; 0.45)$ | $d\int_1^2 t^{d-1}\alpha_d\,dt$ | $c_4(d)$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | $7.820\times 10^{-1}$ | $2.346\times 10^{0}$ | 0.5335 | $4.204\times 10^{-1}$ | 0.413497 | $3.815\times 10^{-1}$ |
| 4 | $1.013\times 10^{0}$ | $6.076\times 10^{0}$ | 0.6514 | $5.143\times 10^{-1}$ | 0.620245 | $1.195\times 10^{0}$ |
| 8 | $9.385\times 10^{-1}$ | $1.126\times 10^{1}$ | 0.7588 | $4.827\times 10^{-1}$ | 0.824040 | $1.973\times 10^{0}$ |
| 16 | $4.681\times 10^{-1}$ | $1.124\times 10^{1}$ | 0.8459 | $2.706\times 10^{-1}$ | 0.956113 | $1.023\times 10^{0}$ |
| 32 | $7.119\times 10^{-2}$ | $3.417\times 10^{0}$ | 0.9086 | $4.673\times 10^{-2}$ | 0.996663 | $5.864\times 10^{-2}$ |
| 64 | $1.054\times 10^{-3}$ | $1.012\times 10^{-1}$ | 0.9490 | $7.111\times 10^{-4}$ | 0.999975 | $4.567\times 10^{-5}$ |
| 128 | $1.535\times 10^{-7}$ | $2.947\times 10^{-5}$ | 0.9727 | $1.036\times 10^{-7}$ | 1.000000 | $7.433\times 10^{-12}$ |
| 256 | $2.220\times 10^{-15}$ | $8.523\times 10^{-13}$ | 0.9858 | $1.498\times 10^{-15}$ | 1.000000 | $6.119\times 10^{-26}$ |

Quadrature convergence at $d = 64$ ($d^2 \bar{\alpha}_{64}$): $n_{\mathrm{pts}} = 5000 \to 0.10115667$, $20000 \to 0.10117313$, $40000 \to 0.10117657$, $160000 \to 0.10117966$ (beyond relied-on $40000$; relative drift $3.0 \times 10^{-5}$). Notice also that the $d \to \infty$ asymptotic regime only sets in clearly for $d \gtrsim 32$.

Monte Carlo check of $p = 4$ melon probability $\mathbb{P}(|\mathbf{k}_1 + \mathbf{k}_2 + \mathbf{k}_3| \le 1)$ ($2\times 10^5$ samples): $d=2$: $0.4618 \pm 0.0011$; $d=4$: $0.2323 \pm 0.0009$; $d=8$: $0.0653 \pm 0.0006$; $d=12$: $0.01980 \pm 0.00031$; $d=16$: $0.00645 \pm 0.00018$ (empirical exponential rate between $d=12$ and $16$: $0.280$/dim).

---

## 4. Exact Non-Existence Theorems for $\mathcal{F}_n(Q; \gamma)$

### Theorem 1 (No replica-symmetric glass branch)
For every $0 < \chi < 1/2$, every $n \ge 0$, every $\gamma \in (0, \infty]$, and every radial wavevector distribution on $(0, K]$, the RS functional $\frac{1}{n-1}\mathcal{F}_n^{\mathrm{shell},d}(y; \gamma)$ (with $y_{a\neq b} = y > 0$, $q(t) = e^{-t^2 y/2}$) has strictly negative derivative for all $y > 0$:
$$\frac{d}{dy}\left(\frac{\mathcal{F}_n^{\mathrm{shell},d}(y; \gamma)}{n - 1}\right) < 0.$$
Thus no finite-cage RS glass branch exists (neither equilibrium $n \to 1$, nor cloned $n > 1$, nor complexity-selected $n \in (0, 1)$, nor $n \to \infty$ ground-state glass).

**Proof.** For a single shell $t \in (0, 1]$, set $z = t^2 y > 0$ and $u = z/2 > 0$, $q = e^{-u}$. The eigenvalues of $C(z)$ are $1 - q$ (multiplicity $n-1$) and $1 + (n-1)q$ (multiplicity $1$), so
$$\frac{d}{dy}\left(-\frac{1}{2}\ln\frac{y}{2} + \chi\ln(\gamma^{-1} + 1 - q) + \frac{\chi}{n-1}\ln(\gamma^{-1} + 1 + (n-1)q)\right) = -\frac{1}{2y}\left[1 - \chi R_n(z; \gamma)\right],$$
where
$$R_n(z; \gamma) = \frac{n z q^2}{(\gamma^{-1} + 1 - q)(\gamma^{-1} + 1 + (n-1)q)} \le \frac{2 n u e^{-2u}}{(1 - e^{-u})(1 + (n-1)e^{-u})} = \frac{2 n u}{(e^u - 1)(e^u + n - 1)}.$$
Now $(e^u - 1)(e^u + n - 1) - n u = (e^u - 1)^2 + n(e^u - 1 - u) > 0$ for all $u > 0$ and all $n \ge 0$ (since $e^u - 1 > u > 0$). Hence $R_n(z; \gamma) < 2$ strictly for every $z > 0$, $n \ge 0$, and $\gamma \in (0, \infty]$. Averaging over any probability measure on $t \in (0, 1]$ preserves $\langle R_n(t^2 y; \gamma)\rangle < 2$, so $1 - \chi\langle R_n \rangle > 1 - 2\chi > 0$. $\square$

*(Remark on $n = 2$ bimodal population: even if one allows a fraction $\alpha \in (0, 1]$ of pairs bound at $y > 0$ and $1 - \alpha$ unbound so $q = \alpha e^{-y/2}$, the local maximum condition $\partial \mathcal{F}_2/\partial y = 0$ gives $\chi^{-1} = \frac{2\alpha^2 y e^{-y}}{1 - \alpha^2 e^{-y}} \le \frac{2 y e^{-y}}{1 - e^{-y}} < 2$, impossible for $\chi < 1/2$; numerically $\max_{\alpha,y} = 1.99999000$.)*

### Theorem 2 (No $K$-step RSB glass branch)
Consider any $K$-step hierarchical matrix parameterized from inner (smallest MSD) to outer (largest MSD) by $0 < y_K < y_{K-1} < \dots < y_1 < \infty$ ($q_r = e^{-y_r/2}$, so $1 > q_K > \dots > q_1 > 0$) and block parameters $m_K, \dots, m_1 > 0$ in either:
1. the Parisi continuation $1 > m_K > m_{K-1} > \dots > m_1 > 0$ (with $q_0 = 0$, or with $q_0 > 0$, i.e., finite $y_0 > y_1$, and outer $m_0 = n = 1$), or
2. the integer/cloned hierarchy $1 < m_K < m_{K-1} < \dots < m_1 = n$ (with $q_0 = 0$).

For every $0 < \chi < 1/2$, every $\gamma \in (0, \infty]$, and every $K \ge 1$, the derivative of $\mathcal{F}_{K\mathrm{RSB}}/n$ with respect to the outermost finite MSD $y_{\mathrm{out}}$ is strictly nonzero. Consequently, no $K$-step RSB stationary point with finite overlaps exists; by induction on $K$, every level escapes to $y_r = \infty$ ($q_r = 0$, liquid).

**Proof.** Let $a_r, c_r$ denote the eigenvalues of $A$ and $\gamma^{-1} I + C$ at level $r = K, \dots, 1$:
$$a_K = \frac{1}{2} y_K, \qquad a_r = a_{r+1} + \frac{1}{2} m_{r+1}(y_r - y_{r+1}),$$
$$c_K = \gamma^{-1} + (1 - q_K), \qquad c_r = c_{r+1} + m_{r+1}(q_{r+1} - q_r), \qquad c_{\mathrm{top}} = c_{\mathrm{out}} + m_{\mathrm{out}} q_{\mathrm{out}},$$
with normalized multiplicities $\mu_K = 1 - 1/m_K$, $\mu_r = 1/m_{r+1} - 1/m_r$ ($r = K-1, \dots, 1$), and $\mu_{\mathrm{top}} = 1/m_{\mathrm{out}}$. Differentiating $\mathcal{F}/n = -\frac{1}{2}\sum_r \mu_r \ln a_r + \chi\sum_r \mu_r \ln c_r + \chi\mu_{\mathrm{top}}\ln c_{\mathrm{top}}$ with respect to $y_{\mathrm{out}}$ (letting $m_{\mathrm{prev}}$ be the adjacent inner block parameter, with $m_{\mathrm{prev}} = 1$ if $K = 1$) gives the exact identity
$$\frac{\partial (\mathcal{F}/n)}{\partial y_{\mathrm{out}}} = \frac{m_{\mathrm{prev}} - m_{\mathrm{out}}}{4 m_{\mathrm{out}} a_{\mathrm{out}}}\left[1 - \chi R_{\mathrm{out}}\right], \qquad R_{\mathrm{out}} \equiv \frac{2 m_{\mathrm{out}} a_{\mathrm{out}} q_{\mathrm{out}}^2}{c_{\mathrm{out}} c_{\mathrm{top}}}.$$
Define $f(t) = 1 - e^{-t/2}$. For all $t \in [0, y_{\mathrm{out}})$, $f'(t) = \frac{1}{2}e^{-t/2} > \frac{1}{2}e^{-y_{\mathrm{out}}/2} = \frac{1}{2}q_{\mathrm{out}}$. Therefore $1 - q_K = f(y_K) > \frac{1}{2}q_{\mathrm{out}} y_K$ and $q_{r+1} - q_r = f(y_r) - f(y_{r+1}) > \frac{1}{2}q_{\mathrm{out}}(y_r - y_{r+1})$ for every inner level. Since every $m_{r+1} > 0$ and $\gamma^{-1} \ge 0$, summing yields
$$c_{\mathrm{out}} > q_{\mathrm{out}} a_{\mathrm{out}}.$$
Furthermore, since $c_{\mathrm{out}} > 0$, $c_{\mathrm{top}} = c_{\mathrm{out}} + m_{\mathrm{out}} q_{\mathrm{out}} > m_{\mathrm{out}} q_{\mathrm{out}}$. Multiplying these two strict positive inequalities gives
$$R_{\mathrm{out}} = \frac{2 m_{\mathrm{out}} a_{\mathrm{out}} q_{\mathrm{out}}^2}{c_{\mathrm{out}} c_{\mathrm{top}}} < \frac{2 m_{\mathrm{out}} a_{\mathrm{out}} q_{\mathrm{out}}^2}{(q_{\mathrm{out}} a_{\mathrm{out}})(m_{\mathrm{out}} q_{\mathrm{out}})} = 2.$$
Hence $1 - \chi R_{\mathrm{out}} > 1 - 2\chi > 0$, and since $m_{\mathrm{prev}} \neq m_{\mathrm{out}}$, $\partial(\mathcal{F}/n)/\partial y_{\mathrm{out}} \neq 0$ strictly. (The finite-$d$ shell version obeys the same inequality inside every shell $t \in (0, 1]$.) For the $q_0 = 0$ hierarchies, setting $y_{\mathrm{out}} = \infty$ ($q_{\mathrm{out}} = 0$) decouples the outermost blocks and reduces the problem to $(K-1)$-RSB with outer parameter $m_{\mathrm{prev}}$, completing the induction. For the $n = 1, q_0 > 0$ case, $m_{\mathrm{prev}} = m_1 < 1 = m_{\mathrm{out}}$, so $\partial(\mathcal{F}/n)/\partial y_0 < 0$ drives $y_0 \to y_1$ when maximizing $\mathcal{F}/n$ (collapsing the outer level into $q_0 = q_1$, or driving $y_0 \to \infty$ when minimizing); in either direction no interior stationary point exists. $\square$

*Numerical verification (`verify_theory.py`, complex-step differentiation with $h = 10^{-20} y_{\mathrm{out}}$):*

| Hierarchy | Random trials | $\max R_{\mathrm{out}}$ (bound $< 2$) | $\max$ rel. err. $\partial f_{\mathrm{ent}}/\partial y_{\mathrm{out}}$ | $\max$ rel. err. $\partial f_{\mathrm{int}}/\partial y_{\mathrm{out}}$ |
| :--- | ---: | ---: | ---: | ---: |
| RS ($K = 1$, $n \in [0, 100]$, $\gamma^{-1} \in [0, 10]$) | 1.8M pts | 1.99999949 | — | — |
| Parisi $0 < m_1 < \dots < m_K < 1$, $q_0 = 0$ ($K \le 30$) | 2393 | 1.99783458 | $8.89\times 10^{-14}$ | $7.20\times 10^{-11}$ |
| Cloned $1 < m_K < \dots < m_1 = n$, $q_0 = 0$ ($K \le 30$) | 2396 | 1.99935722 | $1.42\times 10^{-13}$ | $6.23\times 10^{-12}$ |
| Parisi $0 < m_1 < \dots < m_K < 1$, $q_0 > 0$, $n = 1$ ($K \le 10$) | 2000 | 1.99806721 | $3.06\times 10^{-15}$ | $6.70\times 10^{-13}$ |
| Finite-$d$ shell RS ($d = 1, 2, 3, 4, 8, 16, 64$) | grid | $\le 1.999980$ | — | — |
| Discretized continuous fRSB boundary ($m_1 \in [10^{-3}, 0.8]$, $K = 100, 200$) | 360 profiles | 1.941181 | — | — |

*(Note on the formal $n \to 0$ limit: while $\frac{y^2}{2}\lambda_R(m) = 1 - 2\chi u^2 \frac{2+(m-2)q}{1+(m-1)q}$ with $u = \frac{y/2}{e^{y/2}-1}$ satisfies $\max_y 2u^2 \frac{2+(m-2)q}{1+(m-1)q} \to 4$ as $m \to 0^+$ and $y \to 0^+$ — giving a formal $\chi_R(0) = 1/4$ if a finite-$y$ RS state existed at $n=0$ — Theorem 1 shows that **no** such $n = 0$ RS glass branch exists for any $0 < \chi < 1/2$, and Theorem 2 rules out $K$-RSB for all $m_1 > 0$. The strict $m_1 = 0$ continuum limit with $y(x)$ defined on $[0, 1]$ is noted in Section 8.)*

### Theorem 3 (Exact pinned Franz–Parisi branch and absence of a Gardner transition)
Consider a reference ground state $\mathbf{r}^0$ drawn from the equilibrium $T \to 0^+$ ensemble at $\chi$, and $s \to 0$ target replicas pinned to $\mathbf{r}^0$ by adding $\frac{\epsilon}{2}\sum_{i=1}^N |\mathbf{r}_i^a - \mathbf{r}_i^0|^2$ (with $\hat{\epsilon} = \epsilon / K^2 > 0$ and $\gamma \to \infty$). Setting $Q_{0a} = 0$, $Q_{aa} = \tilde{y}$, $Q_{a\neq b} = \tilde{y} - y/2$ ($q = e^{-y/2}$, $\tilde{q} = e^{-\tilde{y}/2}$), the $(1+s)$-replica functional divided by $s$ as $s \to 0$ is
$$\mathcal{F}_{\mathrm{FP}}(\tilde{y}, y; \hat{\epsilon}, \chi) = -\frac{1}{2}\ln y - \frac{\tilde{y}}{y} + \frac{1}{2} + \frac{1}{2}\hat{\epsilon}\tilde{y} + \chi\left[\ln(1 - q) + \frac{q - \tilde{q}^2}{1 - q}\right]. \tag{3}$$
Then for every $0 < \chi < 1/2$ and every $\hat{\epsilon} > 0$:
1. **Unique smooth RS branch:** $\tilde{y} = y/2$ (so $\tilde{q}^2 = q$) solves $\partial \mathcal{F}_{\mathrm{FP}}/\partial y = 0$ identically, and $\partial \mathcal{F}_{\mathrm{FP}}/\partial \tilde{y} = 0$ reduces to
   $$\hat{\epsilon}(y) = \frac{2}{y} - \frac{2\chi}{e^{y/2} - 1}. \tag{4}$$
   Since $\hat{\epsilon}'(y) = -\frac{2}{y^2}\left[1 - \frac{\chi}{2}\frac{y^2 e^{y/2}}{(e^{y/2}-1)^2}\right]$ and $\frac{y^2 e^{y/2}}{4(e^{y/2}-1)^2} = \frac{(y/4)^2}{\sinh^2(y/4)} < 1$ for all $y > 0$, we have $\hat{\epsilon}'(y) < -\frac{2(1-2\chi)}{y^2} < 0$. Thus $\hat{\epsilon}: (0, \infty) \to (0, \infty)$ is a strictly decreasing bijection: there is no spinodal, no first-order jump, and $y(\hat{\epsilon}) \to \infty$ continuously as $\hat{\epsilon} \to 0^+$.
2. **Strictly positive replicon eigenvalue (no Gardner instability):** For a symmetric replicon perturbation $\delta Q_{ab}$ on the $s$-block ($\delta Q_{aa} = 0$, $\sum_{b=1}^s \delta Q_{ab} = 0$, $\delta Q_{0a} = 0$), $\delta^2 \mathcal{F}_{1+s} = \frac{1}{2}\lambda_R \sum_{a,b} (\delta Q_{ab})^2$ with
   $$\lambda_R = \frac{2}{y^2} - \frac{\chi q(2q - \tilde{q}^2)}{(1 - q)^2} \;\Big|_{\tilde{q}^2 = q}\; = \frac{2}{y^2}\left[1 - 2\chi\left(\frac{y/2}{e^{y/2} - 1}\right)^2\right] > \frac{2(1 - 2\chi)}{y^2} > 0, \tag{5}$$
   since $0 < \frac{u}{e^u - 1} < 1$ for all $u > 0$.
3. **Edge behavior at $\chi = 1/2$:** At $\chi = 1/2$, $\hat{\epsilon}(0^+) = \lim_{y\to 0^+}(\frac{2}{y} - \frac{1}{e^{y/2}-1}) = \frac{1}{2}$. Thus for $\hat{\epsilon} \ge 1/2$, $y(\chi, \hat{\epsilon}) \to 0^+$ as $\chi \to 1/2^-$ (with $\frac{y^2}{2}\lambda_R \to 0$), whereas for $0 < \hat{\epsilon} < 1/2$, $y(1/2, \hat{\epsilon}) > 0$ remains strictly finite and stable (e.g., $\hat{\epsilon} = 0.45 \implies y = 1.2073$, $\frac{y^2}{2}\lambda_R = 0.4695$).

**Numerical checks (`verify_theory.py`):**
- Against the explicit $s = 4$ matrix functional $\mathcal{F}_{1+4}(Q)$ across $\chi \in \{0.1, 0.25, 0.4, 0.49\}$ and $y \in \{0.05, 0.3, 1.0, 3.0\}$: maximum relative error between finite-difference and analytic $\lambda_R$ is $5.19 \times 10^{-6}$, and the minimum eigenvalue of the full $10\times 10$ symmetric $s$-block Hessian (including longitudinal and anomalous modes) is $+0.041064 > 0$.
- Pinned state-following ($\mathbf{r}^0$ at $\chi_g$, target replicas at $\chi \in [\chi_g, 0.49]$ using $K_g/K = (\chi_g/\chi)^{1/d} \to 1$ at the same $\hat{\epsilon} \in [0.05, 50]$): minimum normalized replicon $\frac{y^2}{2}\lambda_R = 0.020412$ (at $\chi_g = 0.45, \chi = 0.49, \hat{\epsilon} = 50$, right at $1 - 2\chi = 0.0200$).
- Maximum of $\frac{(y/4)^2}{\sinh^2(y/4)}$ over $y \in [10^{-5}, 20]$: $0.999999999998 \le 1$.

---

## 5. Marchenko–Pastur Constraint Gram Matrix on $\mathcal{M}$

For the $2M$ real constraints $\{A(\mathbf{k}), B(\mathbf{k})\}_{\mathbf{k}\in\mathcal{K}_+}$, the $2M \times 2M$ Gram matrix $H \equiv \frac{2}{K^2} J J^T$ is unitarily equivalent to $\tilde{H}(\mathbf{k}, \mathbf{k}') = \frac{\mathbf{k}\cdot\mathbf{k}'}{K^2} \frac{\tilde{n}(\mathbf{k}-\mathbf{k}')}{N}$ for $0 < |\mathbf{k}|, |\mathbf{k}'| \le K$. Taking $N \to \infty$ then $d \to \infty$ (where $|\mathbf{k}|/K \to 1$, $|\mathbf{k}-\mathbf{k}'| \approx \sqrt{2} K > K$, $S(\sqrt{2} K) \to 1$, and assuming factorized higher-order moments $\frac{1}{N}\mathbb{E}[\tilde{n}(\mathbf{q}_1)\cdots\tilde{n}(\mathbf{q}_r)] \to 1$ for generic unconstrained $\mathbf{q}_j$), non-crossing partitions of $p$ wavevectors with $k$ distinct blocks yield $(2M)^k / (2M N^{k-1}) = (2\chi d)^{k-1}$ times a cycle factor $\mathbb{E}[\prod_{r=1}^p (\hat{\mathbf{k}}_r\cdot\hat{\mathbf{k}}_{r+1})] = d^{-(k-1)}$, reproducing the exact Marchenko–Pastur moments of aspect ratio $\gamma_{\mathrm{MP}} = 2\chi \in (0, 1)$:
$$m_1 = 1, \qquad m_2 = 1 + 2\chi, \qquad m_3 = 1 + 6\chi + 4\chi^2, \qquad m_4 = 1 + 12\chi + 24\chi^2 + 8\chi^3.$$
Its bulk spectrum is supported on $[(1 - \sqrt{2\chi})^2, (1 + \sqrt{2\chi})^2]$, strictly gapped away from zero for all $0 < \chi < 1/2$ and touching zero only at $\chi = 1/2$. Monte Carlo check of the cycle factors (`verify_theory.py`, $2\times 10^5$ samples): at $d = 64$, $d^2 \mathbb{E}[(\hat{\mathbf{k}}_1\cdot\hat{\mathbf{k}}_2)(\hat{\mathbf{k}}_2\cdot\hat{\mathbf{k}}_3)(\hat{\mathbf{k}}_3\cdot\hat{\mathbf{k}}_1)] = 0.977$ and $d^3 \mathbb{E}[(\hat{\mathbf{k}}_1\cdot\hat{\mathbf{k}}_2)\cdots(\hat{\mathbf{k}}_4\cdot\hat{\mathbf{k}}_1)] = 0.902$ (at $d = 16$: $0.999$ and $1.051$).

---

## 6. Direct Canonical HMC and L-BFGS Simulations ($d = 1, 2, 3, 4, 6, 8$)

All simulations run with a single CPU thread (`OMP_NUM_THREADS=1`), periodic unit box $L = 1$ (except $d=1$: $L = 2\pi$), $\Phi_{\mathrm{code}} = \frac{1}{2}\sum_{\mathbf{k}\in\mathcal{K}_+} S(\mathbf{k})$ at temperature $T$ (corresponding to $\gamma^{-1} = 2T$), leapfrog HMC (`dt = 0.35/K`, `n_leap = 8`), and 16-block standard errors.

### 6.1 Pinned two-replica canonical HMC vs theory (`simulate_stealthy.py`, `postprocess_fdT.py`)

Center-of-mass shifts are removed from both the pinning potential and the measured displacements $\tilde{y} = \frac{K^2}{d(N-1)}\langle |\mathbf{r}_a - \mathbf{r}_0 - \bar{\mathbf{u}}_a|^2 \rangle$ and $y_{12} = \frac{K^2}{d(N-1)}\langle |\mathbf{r}_1 - \mathbf{r}_2 - \bar{\mathbf{u}}_{12}|^2 \rangle$. We compare against: (i) $d \to \infty$, $T = 0$ Eq. (4) (`inf`), (ii) finite-$d$ shell $T = 0$ (`fd0`), and (iii) finite-$d$ shell finite-$T$ with reference $T_0 = 0$ ($\gamma_0^{-1} = 0$, matching `minimize_ground_state`) and target $T > 0$ ($\gamma^{-1} = 2T$) (`fdT`), where the Schur complement of $C_{00} = 1$ in the $(1+s)$-replica matrix yields $(1 + \gamma^{-1} - q)I + (q - \tilde{q}^2)\mathbf{1}\mathbf{1}^T$ (omitting the $1/(1+\gamma_0^{-1})$ factor on $\tilde{q}^2$ and keeping $\tilde{y} = y/2$ exact in the $d \to \infty$ single-shell limit). Note also that in `conv_N_d4`, $N = 80$ runs for `n_steps = 6000` (whereas $N = 28, 40$ run for `10000`).

| $d$ | $N$ | $M$ | $\chi$ | $\hat{\epsilon}$ | $\tilde{y}_{\mathrm{obs}} \pm \mathrm{SE}$ | `fd0` | `fdT` | rel. vs `fdT` (pull) | $y_{12}/\tilde{y}$ | kurt($y_{12}$) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 60 | 18 | 0.1525 | 0.5 | $1.5670 \pm 0.0168$ | 1.5786 | 1.5933 | $-1.6\%$ ($-1.56\sigma$) | 2.011 | $+0.25$ |
| 2 | 60 | 18 | 0.1525 | 1.0 | $0.7564 \pm 0.0073$ | 0.7436 | 0.7580 | $-0.2\%$ ($-0.22\sigma$) | 2.012 | $-0.07$ |
| 2 | 60 | 18 | 0.1525 | 2.0 | $0.3704 \pm 0.0017$ | 0.3597 | 0.3730 | $-0.7\%$ ($-1.50\sigma$) | 2.008 | $+0.12$ |
| 2 | 60 | 18 | 0.1525 | 5.0 | $0.1505 \pm 0.0007$ | 0.1409 | 0.1517 | $-0.8\%$ ($-1.76\sigma$) | 1.990 | $-0.06$ |
| 2 | 23 | 18 | 0.4091 | 0.5 | $0.6398 \pm 0.0252$ | 0.5661 | 0.6857 | $-6.7\%$ ($-1.82\sigma$) | 1.962 | $+1.70$ |
| 2 | 23 | 18 | 0.4091 | 1.0 | $0.2870 \pm 0.0086$ | 0.2231 | 0.3190 | $-10.0\%$ ($-3.71\sigma$) | 1.913 | $+0.65$ |
| 2 | 23 | 18 | 0.4091 | 2.0 | $0.1544 \pm 0.0021$ | 0.1003 | 0.1716 | $-10.1\%$ ($-8.39\sigma$) | 1.950 | $+1.53$ |
| 4 | 40 | 44 | 0.2821 | 0.5 | $1.3289 \pm 0.0223$ | 1.3036 | 1.3215 | $+0.6\%$ ($+0.33\sigma$) | 2.016 | $-0.13$ |
| 4 | 40 | 44 | 0.2821 | 1.0 | $0.5444 \pm 0.0065$ | 0.5348 | 0.5542 | $-1.8\%$ ($-1.51\sigma$) | 2.022 | $0.00$ |
| 4 | 40 | 44 | 0.2821 | 2.0 | $0.2576 \pm 0.0014$ | 0.2412 | 0.2595 | $-0.8\%$ ($-1.42\sigma$) | 2.006 | $+0.19$ |
| 4 | 40 | 44 | 0.2821 | 5.0 | $0.1041 \pm 0.0004$ | 0.0907 | 0.1062 | $-1.9\%$ ($-5.86\sigma$) | 2.003 | $+0.29$ |
| 4 | 29 | 44 | 0.3929 | 0.5 | $0.8613 \pm 0.0203$ | 0.8454 | 0.8941 | $-3.7\%$ ($-1.62\sigma$) | 1.995 | $-0.20$ |
| 4 | 29 | 44 | 0.3929 | 1.0 | $0.3190 \pm 0.0044$ | 0.2920 | 0.3403 | $-6.3\%$ ($-4.82\sigma$) | 1.988 | $+0.60$ |
| 4 | 29 | 44 | 0.3929 | 2.0 | $0.1575 \pm 0.0012$ | 0.1240 | 0.1647 | $-4.3\%$ ($-5.79\sigma$) | 2.006 | $0.00$ |
| 6 | 35 | 36 | 0.1765 | 0.5 | $1.6693 \pm 0.0170$ | 1.6857 | 1.6908 | $-1.3\%$ ($-1.27\sigma$) | 1.985 | $+1.20$ |
| 6 | 35 | 36 | 0.1765 | 1.0 | $0.7522 \pm 0.0059$ | 0.7494 | 0.7556 | $-0.4\%$ ($-0.57\sigma$) | 1.985 | $-0.12$ |
| 6 | 35 | 36 | 0.1765 | 2.0 | $0.3548 \pm 0.0015$ | 0.3490 | 0.3552 | $-0.1\%$ ($-0.25\sigma$) | 1.996 | $-0.12$ |
| 6 | 35 | 36 | 0.1765 | 5.0 | $0.1391 \pm 0.0003$ | 0.1334 | 0.1392 | $-0.1\%$ ($-0.52\sigma$) | 2.003 | $-0.22$ |
| 6 | 16 | 36 | 0.4000 | 0.5 | $0.9377 \pm 0.0360$ | 0.9872 | 1.0221 | $-8.2\%$ ($-2.34\sigma$) | 2.002 | $-0.48$ |
| 6 | 16 | 36 | 0.4000 | 1.0 | $0.3336 \pm 0.0092$ | 0.2998 | 0.3399 | $-1.8\%$ ($-0.68\sigma$) | 1.998 | $+0.22$ |
| 6 | 16 | 36 | 0.4000 | 2.0 | $0.1463 \pm 0.0018$ | 0.1207 | 0.1554 | $-5.8\%$ ($-4.88\sigma$) | 1.946 | $+0.18$ |

At $d = 6, N = 35, \chi = 0.1765$, `fdT` matches HMC to $0.1\%\text{--}1.3\%$ across a decade in $\hat{\epsilon}$, with $y_{12}/\tilde{y} \approx 2.000$ throughout. At $\chi \approx 0.40, \hat{\epsilon} = 2.0$, the residual $-4\%$ to $-10\%$ negative offset occurs where $\hat{\epsilon} T = 0.010$ becomes comparable to the softest constraint eigenvalue $(1-\sqrt{2\chi})^2/2 \approx 0.005$ (indeed `S_constrained_mean` drops from $2T = 0.0100$ to $0.00873$ in $d=2$, $0.00931$ in $d=4$, and $0.00944$ in $d=6$). Only a single reference configuration $\mathbf{r}^0$ is used per $(d, N, M)$, which also accounts for the modest excess kurtosis fluctuations (e.g. $+1.70$ at $d=2, N=23$ and $+1.20$ at $d=6, N=35, \hat\epsilon=0.5$); no bimodal RSB peak is observed.

**Convergence table in $T$ and trajectory length** ($d = 6, N = 35, M = 36, \chi = 0.1765, \hat{\epsilon} = 1.0$, `fd0 = 0.7494`):

| $T$ | `n_steps` | $\tilde{y}_{\mathrm{obs}} \pm \mathrm{SE}$ | `fdT` | rel. vs `fdT` (pull) | $y_{12}/\tilde{y}$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.020 | 10000 | $0.7675 \pm 0.0032$ | 0.7719 | $-0.6\%$ ($-1.38\sigma$) | 1.992 |
| 0.005 | 10000 | $0.7542 \pm 0.0057$ | 0.7556 | $-0.2\%$ ($-0.24\sigma$) | 1.996 |
| 0.002 | 14000 | $0.7613 \pm 0.0070$ | 0.7519 | $+1.2\%$ ($+1.33\sigma$) | 1.998 |
| 0.005 | 20000 | $0.7503 \pm 0.0024$ | 0.7556 | $-0.7\%$ ($-2.20\sigma$) | 1.993 |

**Convergence table in system size $N$** ($d = 4, \hat{\epsilon} = 1.0, T = 0.005$, including $N = 80$ beyond baseline $N = 40$):

| $N$ | $M$ | $\chi$ | $\tilde{y}_{\mathrm{obs}} \pm \mathrm{SE}$ | `fd0` | `fdT` | rel. vs `fdT` (pull) | $y_{12}/\tilde{y}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 28 | 32 | 0.2963 | $0.5289 \pm 0.0077$ | 0.5178 | 0.5369 | $-1.5\%$ ($-1.04\sigma$) | 2.009 |
| 40 | 44 | 0.2821 | $0.5535 \pm 0.0056$ | 0.5348 | 0.5542 | $-0.1\%$ ($-0.12\sigma$) | 2.040 |
| 80 | 116 | 0.3671 | $0.3922 \pm 0.0035$ | 0.3612 | 0.3985 | $-1.6\%$ ($-1.79\sigma$) | 1.981 |

### 6.2 Unpinned high-$\chi$ ergodicity

Two unpinned canonical HMC replicas ($\hat{\epsilon} = 0, T = 0.005$) started from the **identical** ground state at $\chi \approx 0.39\text{--}0.41$ rapidly decorrelate with no glass plateau (unwrapped $y_{12}$ grows past the periodic-box scale $K^2 L^2 / 6$):

| $d$ | $N$ | $M$ | $\chi$ | $y_{12}$ (first 20%) | $y_{12}$ (last 20%) | $K^2 L^2 / 6$ | HMC acc. |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 23 | 18 | 0.4091 | 15.62 | 105.99 | 85.3 | 0.980 |
| 4 | 29 | 44 | 0.3929 | 17.60 | 141.52 | 26.3 | 0.960 |
| 6 | 16 | 36 | 0.4000 | 19.37 | 112.61 | 13.8 | 0.963 |

### 6.3 Constraint Gram matrix spectrum $H = \frac{2}{K^2} J J^T$

| $d$ | $N$ | $M$ | $\chi$ | $m_1$ | $m_2$ obs | $m_2$ (exact $S=1$) | $m_2$ (MP) | $\lambda_{\min}$ obs | $\lambda_{\min}$ (MP) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 120 | 34 | 0.1429 | 0.5461 | 0.4367 | 0.4308 | 1.2857 | 0.0450 | 0.2167 |
| 2 | 46 | 34 | 0.3778 | 0.5461 | 0.5244 | 0.4981 | 1.7556 | 0.0155 | 0.0171 |
| 3 | 120 | 40 | 0.1120 | 0.5453 | 0.3779 | 0.3762 | 1.2241 | 0.0999 | 0.2773 |
| 4 | 100 | 44 | 0.1111 | 0.6390 | 0.5023 | 0.5005 | 1.2222 | 0.1548 | 0.2794 |
| 4 | 30 | 44 | 0.3793 | 0.7045 | 0.7528 | 0.7420 | 1.7586 | 0.0118 | 0.0166 |
| 6 | 80 | 36 | 0.0759 | 0.8148 | 0.7415 | 0.7412 | 1.1519 | 0.2884 | 0.3724 |
| 6 | 17 | 36 | 0.3750 | 0.8720 | 1.0758 | 1.0601 | 1.7500 | 0.0267 | 0.0179 |
| 8 | 80 | 64 | 0.1013 | 0.8333 | 0.7861 | 0.7855 | 1.2025 | 0.2595 | 0.3025 |
| 8 | 22 | 64 | 0.3810 | 0.8333 | 0.9771 | 0.9686 | 1.7619 | 0.0199 | 0.0162 |

Notice $m_2$ matches the exact finite-$d$ $S(\mathbf{k}-\mathbf{k}') = 1$ shell prediction to $0.04\%\text{--}0.88\%$ for $\chi \le 0.14$ in $d \ge 3$ and to $0.9\%\text{--}1.5\%$ even at $\chi \approx 0.38$ in $d = 4, 6, 8$, with $\lambda_{\min}$ strictly gapped away from zero (approaching the Marchenko–Pastur edge $(1-\sqrt{2\chi})^2$).

### 6.4 Pair statistics: $d = 1$ $S(k > K)$ and $d = 2, 4, 6$ $g_2(r)$

- **$d = 1$ canonical HMC ($N = 80, T = 0.005$):** Testing $S(k) = 1 + \chi\alpha_1(k; K)$ (predicted by Hubbard–Stratonovich and [arXiv:2404.16819] Eq. (21)) versus $1 + 2\chi\alpha_1(k; K)$ on $k \in (K, 2K]$:
  - $M = 4$ ($\chi = 0.0506$, dof = 4): $\chi^2 = 3.42$ vs $1.91$ (signal too small to separate).
  - $M = 8$ ($\chi = 0.1013$, dof = 8): $\chi^2 = 3.57$ vs $10.09$.
  - $M = 12$ ($\chi = 0.1519$, dof = 12): $\chi^2 = 18.43$ vs $43.26$ ($S(K+1) = 1.0823 \pm 0.0264$ vs $1.0696$ and $1.1392$).
- **$d = 2, 4, 6$ canonical HMC $g_2(r)$ ($T = 0.005$):** Comparing the smallest populated radial bin against the RPA exponential $e^{-w_{\mathrm{exact}}(r)}$ and the unphysical linear truncation $1 - w_{\mathrm{exact}}(r)$:
  - $d = 2, N = 80, M = 24, \chi = 0.1519$ ($2d\chi = 0.61$), $Kr = 0.24$: $g_2 = 0.4928$, $e^{-w} = 0.5470$, $1 - w = 0.3966$.
  - $d = 4, N = 50, M = 44, \chi = 0.2245$ ($2d\chi = 1.80$), $Kr = 1.77$: $g_2 = 0.0895$, $e^{-w} = 0.2536$, $1 - w = -0.3719$.
  - $d = 6, N = 40, M = 36, \chi = 0.1538$ ($2d\chi = 1.85$), $Kr = 2.48$: $g_2 = 0.2120$, $e^{-w} = 0.2899$, $1 - w = -0.2381$.
  At $2d\chi > 1$ in $d = 4, 6$, $1 - w(r)$ goes strongly negative while $g_2(r)$ stays positive and develops the soft core predicted by $e^{-w(r)}$; the residual gap ($0.0895$ vs $0.2536$ at $d=4$ and $0.2120$ vs $0.2899$ at $d=6$) is consistent with the finite-$d$ small-$k$ bubble renormalization (`bub` $= 0.514$ at $d = 4$) and finite-box discretization of $w(r)$.

---

## 7. Literature Opened and Searches Performed

Only papers actually opened and read are cited:
1. P. K. Morse, P. J. Steinhardt, and S. Torquato, *Ordered and disordered stealthy hyperuniform point patterns across spatial dimensions*, Phys. Rev. Research **6**, 033260 (2024), [arXiv:2404.16819](https://arxiv.org/abs/2404.16819) (full `.tex` source read).
2. S. Torquato, G. Zhang, and F. H. Stillinger, *Ensemble theory for stealthy hyperuniform disordered ground states*, Phys. Rev. X **5**, 021020 (2015), [arXiv:1503.06436](https://arxiv.org/abs/1503.06436) (Sec. VII pseudo-hard-sphere ansatz and glass/freezing discussion read).
3. P. Charbonneau, J. Kurchan, G. Parisi, P. Urbani, and F. Zamponi, *Fractal free energy landscapes in structural glasses*, Nature Commun. **5**, 3725 (2014), [arXiv:1404.6809](https://arxiv.org/abs/1404.6809) (fullRSB equations and $\widehat{\varphi} = 2^d\varphi/d$ convention read).
4. C. Rainone, P. Urbani, H. Yoshino, and F. Zamponi, *Following the evolution of hard sphere glasses in infinite dimensions under external perturbations: compression and shear strain*, Phys. Rev. Lett. **114**, 015701 (2015), [arXiv:1411.0826](https://arxiv.org/abs/1411.0826) (Sec. on $\widehat{\varphi}_G(\widehat{\varphi}_g)$ and $\widehat{\varphi}_G(\widehat{\varphi}_d) = \widehat{\varphi}_d$ read).
5. Abstracts checked among the 8 OpenAlex citing works of `10.1103/PhysRevResearch.6.033260` through Dec 2026: A. Cohen, H. Cohn, M. S. Viazovska, [arXiv:2609.03121](https://arxiv.org/abs/2609.03121) ($E_8$/Leech optimal stealthiness); M. Björklund, [arXiv:2607.25616](https://arxiv.org/abs/2607.25616) (lattice induction). Additional OpenAlex metadata checked for S. Torquato (*Nat. Rev. Phys.* 2026, `10.1038/s42254-026-00925-w`), C. Vanoni et al. (2025, `10.1103/511q-ltf1`), and S. J. Dawley & S. Torquato (2025, `10.1103/9wbz-h7t4`). No paper solving PC-004157 was found.

---

## 8. Limitations, Weakest Step, and Open Questions

- **Weakest step:** The reduction from the exact microscopic canonical $n$-replica partition function $Z_N^{(n)}(\gamma)$ to Eq. (1) drops all $p \ge 3$ momentum-conservation cumulants ($\mathbf{k}_1 + \dots + \mathbf{k}_p = 0$) and anisotropic $\delta C^{\mathrm{aniso}}(\mathbf{k})$ fluctuations under $\lim_{d\to\infty}\lim_{N\to\infty}\lim_{\beta\to\infty}$. Although Section 3.3 verifies exponential $d$-suppression of the leading diagrams (2-loop sunset, 1-loop bubble log integral, $p = 4$ melon) and HMC simulations match the derived pinned Franz–Parisi equation quantitatively in $d = 2, 4, 6$, we do **not** have a rigorous non-perturbative proof (e.g., interpolation/cavity bounds) ruling out all-orders resummation effects or non-Gaussian single-particle cages strongly correlated with $\{\mathbf{R}_i\}$.
- **Still open:** (i) A mathematically rigorous proof controlling all $p \ge 3$ cumulants and justifying $\lim_{d\to\infty}\lim_{N\to\infty}$ without replica assumptions; (ii) the strict $m_1 = 0$ continuum fRSB boundary analysis (zero-parameter limit); (iii) the scaling window $\chi = \frac{1}{2} - o(1)$ as $d \to \infty$; (iv) the ordered regime $\chi > 1/2$ and non-canonical infinite-temperature quenches (ITQ).

---

## 9. Reproduce Commands and Files

Files in `submission/PC-004157/`:
- `verify_theory.py` — analytical/numerical checks (writes `theory_checks.json`, runtime $\sim 5$ s).
- `simulate_stealthy.py` — canonical HMC & L-BFGS simulations (writes `sim_results.json`, runtime $\sim 15$ min single-threaded).
- `postprocess_fdT.py` — finite-$T$ shell-theory comparison against `sim_results.json` (writes `fdT_comparison.json`, runtime $< 1$ s; imports `make_kvecs` from `simulate_stealthy` via the script directory on `sys.path` when run as `python3 submission/PC-004157/postprocess_fdT.py`).
- `theory_checks.json`, `sim_results.json`, `fdT_comparison.json` — generated outputs.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-004157/verify_theory.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-004157/simulate_stealthy.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-004157/postprocess_fdT.py
```

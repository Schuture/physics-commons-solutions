# PC-012363: Exact Screened Spivak–Kivelson Criterion, Phase-Boundary Estimates, and Defect Crossover in the Symmetric Dual-Gated 2DEG

## Status and Honest Scope

**Problem status:** **Partial result (rigorous analytic criterion + semi-analytic/numerical phase-boundary and defect analysis); microscopic existence of an equilibrium intermediate liquid-crystal/hexatic phase remains OPEN.**

This work does **not** prove (nor rule out) that an intermediate hexatic, nematic, stripe, or bubble phase occupies an equilibrium ground-state window in the symmetric dual-gated 2DEG at $T=0$. Resolving the microscopic competition among Wigner crystal (WC), Fermi liquid (FL), hexatic, and self-doped/hybrid states requires computing the microscopic WC–FL domain-wall surface tension $\sigma$ and resolving energy differences of order $10^{-5}\text{–}10^{-4}\,\mathrm{Ha}/e$ (cf. Valenti *et al.*, PRL **135**, 166501 (2025), [arXiv:2501.16430](https://arxiv.org/abs/2501.16430)), which lies beyond harmonic/variational models and requires large-scale fixed-node DMC or neural quantum states.

What is **rigorously proved and verified to high precision** here is:

1. **Exact screened Spivak–Kivelson crossover theorem (Theorem 1):** Unlike the unscreened 2D Coulomb gas (where macroscopic phase separation is strictly forbidden for every finite $\sigma > 0$), for $v_{\mathrm{sc}}(q) = \frac{2\pi}{q}\tanh(qd)$ there is an **exact, shape-independent critical surface tension**
   $$\sigma_c^{\mathrm{sharp}}(d, \Delta n) = \frac{7\zeta(3)}{\pi^2}\, d^2 (\Delta n)^2 \approx 0.852556797635\, d^2 (\Delta n)^2 \quad (\text{Ha}/a_B)$$
   (in SI units: $\frac{7\zeta(3)}{4\pi^3}\frac{e^2 d^2 (\Delta n)^2}{\varepsilon}$). For $\sigma \ge \sigma_c^{\mathrm{sharp}}$, macroscopic phase separation (MPS) **strictly beats every periodic sharp-wall microemulsion** of finite perimeter (arbitrary stripes, bubbles, honeycombs, labyrinths, any area fraction $x \in (0,1)$, strict inequality even at $\sigma = \sigma_c^{\mathrm{sharp}}$). For $\sigma < \sigma_c^{\mathrm{sharp}}$, MPS is strictly unstable to finite-period stripes (with logarithmic period divergence as $\sigma \to \sigma_c^{\mathrm{sharp},-}$) and, at smaller $x$ and $\tilde\sigma < \tilde\sigma_{sb}(x)$ ($\tilde\sigma_{sb}(0^+) = 0.72660332$), to a triangular lattice of circular bubbles.
2. **Exact curvature, wall-width, and finite-compressibility extensions (Theorem 2, Propositions 1–2):** Exact circular-bubble bending coefficient $I_2 = \frac{93\zeta(5)}{8\pi^4} \approx 0.123749077479$; exact monotonic wall-width reduction $\sigma_c(w/d) < \sigma_c^{\mathrm{sharp}}$; exact positive-compressibility ($\chi_1 = \chi_2 = \chi \ge 0$) RPA extension via the strong elliptic maximum principle, recovering Spivak–Kivelson's $\frac{(\Delta\mu)^2}{4\pi^2}[\ln(q_{\mathrm{TF}} d) + c_{\mathrm{RPA}}]$ with $c_{\mathrm{RPA}} = -0.5675142209$; and asymmetric-compressibility ($\chi_1 = 0, \chi_2 > 0$) **enhancement** of $\sigma_c$ above $\sigma_c^{\mathrm{sharp}}$.
3. **Quantitative phase-boundary estimates along both edges (including the reentrant edge $r_s \gg d$):** Reproducing Valenti *et al.* (2025) ($d_c^{\mathrm{Lind}} = 35.80\,a_B$, $d_c^{\mathrm{HV}} \approx 35.4\,a_B$ vs. published $\approx 35\,a_B$) and cross-checking against Yang *et al.* (2024, [arXiv:2410.07445](https://arxiv.org/abs/2410.07445)), the gate-screened density jump $\Delta n_{\mathrm{M}}/n$ jumps from $(1\text{–}3)\times 10^{-4}$ on the upper-density edge to $1.1\%\text{–}10.5\%$ on the reentrant edge, making $\sigma_c^{\mathrm{sharp}}/(|\Delta\mu| n a)$ up to $\sim 400\times$ larger on the reentrant edge ($d = 200\,a_B$).
4. **Connection to Matus & Holder (2026, [arXiv:2607.18477](https://arxiv.org/abs/2607.18477)) and classical defect reversal on the reentrant edge:** Clarifying the background-subtracted modulus convention $C_b^{\mathrm{MH}} = 2 B_{\mathrm{Cl}} < 0$ ($l_{\mathrm{sc}} < 0$, $d + l_{\mathrm{sc}} > 0$); proving the deep-reentrant Cauchy limit ($d/a \ll 1$: $C_b^{\mathrm{tot}}/C_s \to 2$, $l_{\mathrm{sc}}/d \to -1^+$, $\alpha \to 1/3$, reducing KTHNY dislocation stiffness $C_s(1-\alpha)$ to $\frac{2}{3} C_s$ and invalidating the continuum vacancy screening factor); and finding a **classical vacancy-to-interstitial crossover at $d_{\mathrm{vi}}/a \approx 0.23\text{–}0.24$**, where vacancies become strictly cheaper than interstitials on the deep reentrant edge ($d \gtrsim 100\,a_B$).

---

## 1. Model and Conventions

Throughout we use Hartree atomic units ($a_B = 4\pi\varepsilon_0\hbar^2/(me^2) = 1$, $\mathrm{Ha} = \hbar^2/(ma_B^2) = 1$, $e = 1$, $\varepsilon_0 = 1/(4\pi)$, $m = \hbar = 1$). For electrons at density $n = (\pi r_s^2)^{-1}$ between symmetric ideal metallic gates at $z = \pm d$ (Valenti *et al.* 2025 Eqs. (1)–(3); Yang *et al.* 2024 Eqs. (1)–(3)),
$$H = -\frac{1}{2}\sum_i \nabla_i^2 + \sum_{i<j} V_{\mathrm{sc}}(|\mathbf{r}_i - \mathbf{r}_j|) + \text{b.g.}, \qquad v_{\mathrm{sc}}(q) = \frac{2\pi}{q}\tanh(qd).$$
In real space, combining Valenti *et al.* App. B.2 ($\upsilon(x) = \frac{2}{\pi}\int_0^\infty \frac{x\,ds}{\sinh(x\cosh s)}$) with $\frac{1}{\sinh y} = 2\sum_{k=0}^\infty e^{-(2k+1)y}$ and $K_0(z) = \int_0^\infty e^{-z\cosh s}\,ds$ gives the exact convergent positive representation
$$V_{\mathrm{sc}}(r) = \frac{2}{d}\sum_{k=0}^{\infty} K_0\!\left(\frac{(2k+1)\pi r}{2d}\right) > 0 \qquad \forall r > 0,$$
with $V_{\mathrm{sc}} \in L^1(\mathbb{R}^2)$, $\int_{\mathbb{R}^2} V_{\mathrm{sc}}(|\mathbf{h}|)\,d^2h = v_{\mathrm{sc}}(0) = 2\pi d$, and asymptotic decay $V_{\mathrm{sc}}(r \gg d) \simeq \frac{2}{\sqrt{dr}}\, e^{-\pi r/(2d)}$.

---

## 2. Exact Screened Spivak–Kivelson Theory

### 2.1 Macroscopic Phase Separation and Exact BV Identity

Consider a uniform neutralizing background $\bar{n}$ and a $\Lambda$-periodic two-phase partition $\mathbb{R}^2 = \Omega \sqcup \Omega^c$ (unit cell $\mathbb{T}^2_\Lambda$ of area $A$, $\Omega$ a set of finite perimeter / Caccioppoli set) with area fraction $x = |\Omega\cap\mathbb{T}^2_\Lambda|/A \in (0,1)$, density $n_2$ on $\Omega$, $n_1$ on $\Omega^c$, contrast $\Delta n = n_2 - n_1$, and $\bar{n} = (1-x)n_1 + x n_2$. Writing $\delta n(\mathbf{r}) = \Delta n(\mathbf{1}_\Omega(\mathbf{r}) - x)$, Parseval's theorem gives $\langle (\delta n)^2 \rangle = (\Delta n)^2 x(1-x)$.

Define the periodic Green's function $V_{\mathrm{sc}}^{\mathrm{per}}(\mathbf{r}) = \sum_{\mathbf{R}\in\Lambda} V_{\mathrm{sc}}(|\mathbf{r}+\mathbf{R}|)$. By Tonelli's theorem (since $V_{\mathrm{sc}} > 0$ and $V_{\mathrm{sc}}\in L^1(\mathbb{R}^2)$), $\int_{\mathbb{T}^2_\Lambda} V_{\mathrm{sc}}^{\mathrm{per}}(\mathbf{r})\,d^2r = v_{\mathrm{sc}}(0) = 2\pi d$. Therefore:

- **(a) Macroscopic phase separation (MPS):** For two semi-infinite domains at densities $n_1, n_2$ in uniform background $\bar{n}$ (where $\delta n_1 = -x\Delta n$, $\delta n_2 = (1-x)\Delta n$, and the boundary-area ratio $|\partial\Omega|/A \to 0$), the electrostatic energy density is the exact parallel-plate capacitive penalty:
  $$e_{\mathrm{MPS}} = \frac{1}{2} v_{\mathrm{sc}}(0)\langle (\delta n)^2\rangle = \pi d (\Delta n)^2 x(1-x).$$
  (Check: a sheet of charge density $\sigma_s = e\delta n$ at $z=0$ between grounded planes at $z=\pm d$ has potential $\phi(0) = \sigma_s d/(2\varepsilon_0)$ and energy/area $\frac{1}{2}\sigma_s\phi(0) = \frac{\sigma_s^2 d}{4\varepsilon_0} = \pi d (\delta n)^2$ in Hartree units.)
- **(b) Universal upper bound & exact real-space identity:** Using $\delta n(\mathbf{r})\delta n(\mathbf{r}') = \frac{1}{2}[\delta n(\mathbf{r})^2 + \delta n(\mathbf{r}')^2 - (\delta n(\mathbf{r})-\delta n(\mathbf{r}'))^2]$ and $|\mathbf{1}_\Omega(\mathbf{r}+\mathbf{h}) - \mathbf{1}_\Omega(\mathbf{r})|^2 = |\mathbf{1}_\Omega(\mathbf{r}+\mathbf{h}) - \mathbf{1}_\Omega(\mathbf{r})|$, the total excess energy density (electrostatics plus bare domain-wall line tension $\sigma$) relative to MPS is **exact** for every $\Lambda$-periodic Caccioppoli set $\Omega$:
  $$\Delta e[\Omega] \equiv e_{\mathrm{el}}[\Omega] + \sigma\frac{|\partial^*\Omega\cap\mathbb{T}^2_\Lambda|}{A} - e_{\mathrm{MPS}} = \sigma\frac{|\partial^*\Omega\cap\mathbb{T}^2_\Lambda|}{A} - \frac{(\Delta n)^2}{4A}\int_{\mathbb{R}^2} d^2h\, V_{\mathrm{sc}}(|\mathbf{h}|)\,\mathrm{TV}_{\mathbf{h}}(\mathbf{1}_\Omega), \tag{1}$$
  where $\mathrm{TV}_{\mathbf{h}}(\mathbf{1}_\Omega) \equiv \int_{\mathbb{T}^2_\Lambda} |\mathbf{1}_\Omega(\mathbf{r}+\mathbf{h}) - \mathbf{1}_\Omega(\mathbf{r})|\,d^2r$. In Fourier space this equivalently reads $e_{\mathrm{el}}[\Omega] = \frac{1}{2}\sum_{\mathbf{G}\neq 0} v_{\mathrm{sc}}(G)|\delta n_{\mathbf{G}}|^2 \le e_{\mathrm{MPS}}$ because $\frac{\tanh u}{u}$ is strictly decreasing on $(0,\infty)$ (its derivative is $\frac{2u - \sinh 2u}{2u^2\cosh^2 u} < 0$).

### 2.2 Theorem 1 (Exact Screened Spivak–Kivelson Crossover Theorem — Sharp Walls)

**Theorem 1.** *Let $\Omega$ be any non-trivial $\Lambda$-periodic set of finite perimeter in $\mathbb{R}^2$ ($0 < |\partial^*\Omega\cap\mathbb{T}^2_\Lambda| < \infty$, $x \in (0,1)$), interacting via $v_{\mathrm{sc}}(q) = \frac{2\pi}{q}\tanh(qd)$ with uniform neutralizing background $\bar{n}$ and positive bare line tension $\sigma$. Define*
$$\sigma_c^{\mathrm{sharp}}(d, \Delta n) \equiv (\Delta n)^2 \int_0^\infty h^2 V_{\mathrm{sc}}(h)\,dh = \frac{7\zeta(3)}{\pi^2}\, d^2 (\Delta n)^2 \approx 0.852556797635\, d^2 (\Delta n)^2. \tag{2}$$
*Then:*
1. *(Exact no-microemulsion regime, $\sigma \ge \sigma_c^{\mathrm{sharp}}$):* $\Delta e[\Omega] > 0$ **strictly** for every such $\Omega$ (even at equality $\sigma = \sigma_c^{\mathrm{sharp}}$). Macroscopic phase separation strictly beats every periodic sharp-wall microemulsion regardless of shape, topology, period, or area fraction $x$.
2. *(Universal instability regime, $\sigma < \sigma_c^{\mathrm{sharp}}$):* For every $x \in (0,1)$, MPS is strictly unstable to finite-period alternating stripes. Writing $\tilde\sigma \equiv \sigma/[d^2(\Delta n)^2]$ and $\tilde\sigma_c \equiv 7\zeta(3)/\pi^2$, as $\tilde\sigma \to \tilde\sigma_c^-$ the optimal stripe period diverges logarithmically as
   $$L_p^*(x, \tilde\sigma) \simeq \frac{2d}{\pi\min(x, 1-x)}\ln\!\left(\frac{A_x}{\tilde\sigma_c - \tilde\sigma}\right), \qquad A_x = \frac{8}{\pi^2}\bigl(1 + \delta_{x,1/2}\bigr). \tag{3}$$

**Proof.**
*(1) Lower bound and strictness.* Let $u_\varepsilon = \rho_\varepsilon * \mathbf{1}_\Omega \in C^\infty(\mathbb{T}^2_\Lambda)$ be standard mollifications. By the fundamental theorem of calculus, triangle inequality, and translation invariance on $\mathbb{T}^2_\Lambda$,
$$\int_{\mathbb{T}^2_\Lambda} |u_\varepsilon(\mathbf{r}+\mathbf{h}) - u_\varepsilon(\mathbf{r})|\,d^2r \le \int_0^1 \int_{\mathbb{T}^2_\Lambda} |\mathbf{h}\cdot\nabla u_\varepsilon(\mathbf{r}+t\mathbf{h})|\,d^2r\,dt = \int_{\mathbb{T}^2_\Lambda} |\mathbf{h}\cdot\nabla u_\varepsilon(\mathbf{r})|\,d^2r.$$
Passing $\varepsilon \to 0^+$ yields $\mathrm{TV}_{\mathbf{h}}(\mathbf{1}_\Omega) \le \int_{\partial^*\Omega\cap\mathbb{T}^2_\Lambda} |\mathbf{h}\cdot\boldsymbol{\nu}_\Omega(\mathbf{s})|\,d\mathcal{H}^1(\mathbf{s})$ for every $\mathbf{h}\in\mathbb{R}^2$ (by $L^1$ convergence and standard BV lower semicontinuity / Reshetnyak continuity for the smooth convex 1-homogeneous integrand $\mathbf{p}\mapsto |\mathbf{h}\cdot\mathbf{p}|$). Since $V_{\mathrm{sc}}(|\mathbf{h}|)$ is radial and positive,
$$\frac{1}{4}\int_{\mathbb{R}^2} d^2h\, V_{\mathrm{sc}}(|\mathbf{h}|)|\mathbf{h}\cdot\boldsymbol{\nu}| = \frac{1}{4}\left(\int_0^{2\pi} |\cos\theta|\,d\theta\right)\int_0^\infty h^2 V_{\mathrm{sc}}(h)\,dh = \int_0^\infty h^2 V_{\mathrm{sc}}(h)\,dh.$$
Substituting into (1) gives $\Delta e[\Omega] \ge (\sigma - \sigma_c^{\mathrm{sharp}})\frac{|\partial^*\Omega\cap\mathbb{T}^2_\Lambda|}{A}$.

To evaluate $I_0 \equiv d^{-2}\int_0^\infty h^2 V_{\mathrm{sc}}(h)\,dh$ in three independent ways:
- *Real-space $\upsilon(x)$ representation:* set $h = \frac{2d}{\pi}x$, $y = x\cosh s$:
  $$I_0 = \frac{8}{\pi^3}\left(\int_0^\infty \frac{ds}{\cosh^3 s}\right)\left(\int_0^\infty \frac{y^2\,dy}{\sinh y}\right) = \frac{8}{\pi^3}\cdot\frac{\pi}{4}\cdot 2\sum_{k=0}^\infty \frac{2}{(2k+1)^3} = \frac{8}{\pi^2}\cdot\frac{7}{8}\zeta(3) = \frac{7\zeta(3)}{\pi^2}.$$
- *Momentum-space representation:* using $\frac{\tanh u}{u} = \sum_{k=0}^\infty \frac{2}{u^2 + c_k^2}$ with $c_k = (k+\frac{1}{2})\pi$ and $\sum_{k=0}^\infty \frac{2}{c_k^2} = 1$,
  $$I_0 = \int_0^\infty \frac{u - \tanh u}{u^3}\,du = \sum_{k=0}^\infty \frac{2}{c_k^2}\int_0^\infty \frac{du}{u^2 + c_k^2} = \pi\sum_{k=0}^\infty \frac{1}{c_k^3} = \frac{7\zeta(3)}{\pi^2}.$$
- *Jacobi theta representation:* $\Phi(t) = \frac{1}{2dt}\theta_2(e^{-\pi^2/(4d^2t)})$ gives the same sum via $\Gamma(3/2) = \sqrt{\pi}/2$.

To prove **strict** inequality at $\sigma = \sigma_c^{\mathrm{sharp}}$: equality requires the nonnegative integrand $V_{\mathrm{sc}}(|\mathbf{h}|)\bigl[\int_{\partial^*\Omega}|\mathbf{h}\cdot\boldsymbol{\nu}_\Omega|\,d\mathcal{H}^1 - \mathrm{TV}_{\mathbf{h}}(\mathbf{1}_\Omega)\bigr]$ to vanish for a.e. $\mathbf{h}$. Since $V_{\mathrm{sc}}(|\mathbf{h}|) > 0$ everywhere and $\mathbf{h}\mapsto \mathrm{TV}_{\mathbf{h}}(\mathbf{1}_\Omega)$ is continuous, equality must hold for *all* $\mathbf{h}\in\mathbb{R}^2$. Taking $\mathbf{h} = \mathbf{L}\in\Lambda$ gives $\mathrm{TV}_{\mathbf{L}}(\mathbf{1}_\Omega) = 0$ by periodicity, so $\int_{\partial^*\Omega}|\mathbf{L}\cdot\boldsymbol{\nu}_\Omega|\,d\mathcal{H}^1 = 0$ for every $\mathbf{L}\in\Lambda$. Since $\Lambda$ spans $\mathbb{R}^2$, this forces $\boldsymbol{\nu}_\Omega = 0$ $\mathcal{H}^1$-a.e., contradicting $|\partial^*\Omega\cap\mathbb{T}^2_\Lambda| > 0$.

*(2) Exact stripe energy and Poisson-summation wall repulsion.* For alternating sharp-wall stripes of period $L_p$ and area fraction $x$, $\delta n_n = \Delta n\,\frac{\sin(\pi n x)}{\pi n}$ ($q_n = 2\pi n/L_p$, $n\neq 0$), giving
$$\frac{e_{\mathrm{el}}^{\mathrm{stripe}}(L_p, x)}{d(\Delta n)^2} = 2\pi\sum_{n=1}^\infty \frac{\tanh(\alpha n)}{\alpha n}\frac{\sin^2(\pi n x)}{\pi^2 n^2} = \pi x(1-x) - \frac{2}{\pi}\sum_{n=1}^\infty \left(1 - \frac{\tanh(\alpha n)}{\alpha n}\right)\frac{\sin^2(\pi n x)}{n^2}, \qquad \alpha \equiv \frac{2\pi d}{L_p}. \tag{4}$$
Writing $f(u) = (u - \tanh u)/u^3$ (even, analytic in $|\mathrm{Im}\,u| < \pi/2$, with $\hat{f}(k) = \int_{-\infty}^\infty f(u)e^{iku}\,du = 2g(k)$ where $g(k) = \pi\sum_{r=0}^\infty \frac{e^{-(r+1/2)\pi|k|}}{((r+1/2)\pi)^3} > 0$ by closing in the upper half-plane at the simple poles $u = i(r+\frac{1}{2})\pi$ of $\tanh u$) and applying Poisson summation to $\sin^2(\pi n x) = \frac{1-\cos(2\pi n x)}{2}$ yields the **exact identity**:
$$\frac{e_{\mathrm{el}}^{\mathrm{stripe}}(L_p, x) - e_{\mathrm{MPS}}}{d^2(\Delta n)^2} = -\frac{2}{L_p}\left[\frac{7\zeta(3)}{\pi^2} - \sum_{m\in\mathbb{Z}} g\!\left(\frac{|m+x|L_p}{d}\right) + 2\sum_{k=1}^\infty g\!\left(\frac{k L_p}{d}\right)\right]. \tag{5}$$
For fixed $x \in (0,1)$ and $L_p/d \gg 1$, the leading correction is strictly positive (exponential wall-wall repulsion): from the bracket in (5), $\sum_{m\in\mathbb{Z}} g(|m+x|L_p/d) \simeq (1+\delta_{x,1/2})g(w_{\min}L_p/d) \simeq \frac{8}{\pi^2}(1+\delta_{x,1/2}) e^{-\pi w_{\min} L_p/(2d)}$ with $w_{\min} = \min(x, 1-x)$ (the outer factor $2/L_p$ multiplies both $\tilde\sigma_c$ and this sum). Adding $\frac{2\sigma}{L_p}$ gives $\Delta e^{\mathrm{stripe}}(L_p, x)/[d^2(\Delta n)^2] \simeq \frac{2}{L_p}\bigl[-(\tilde\sigma_c - \tilde\sigma) + A_x e^{-\pi w_{\min} L_p/(2d)}\bigr]$, which is strictly negative for sufficiently large finite $L_p$ whenever $\tilde\sigma < \tilde\sigma_c$, and whose minimization gives $(1 + b L_p^*) e^{-b L_p^*} = (\tilde\sigma_c - \tilde\sigma)/A_x$ ($b = \pi w_{\min}/(2d)$), yielding (3). $\blacksquare$

*(Remark on the grand-canonical / Maxwell construction.)* When comparing against *uniform* WC and FL at fixed $\bar{n}$ with gate-screened bulk energies $\tilde{f}_i(n) = f_i(n) + \pi d n^2$ (so $\tilde{\chi}_i^{-1} = \chi_i^{-1} + 2\pi d$), MPS with coexisting densities $(n_1^{\mathrm{M}}, n_2^{\mathrm{M}})$ lies strictly below both uniform phases on $(n_1^{\mathrm{M}}, n_2^{\mathrm{M}})$. For $\sigma < \sigma_c$, $\Delta e < 0$ pushes the microemulsion free energy below the common tangent, widening the stability window strictly beyond $[n_1^{\mathrm{M}}, n_2^{\mathrm{M}}]$ (even at $x \to 0^+$, isolated bubbles lower the energy per minority area by $\min_R \frac{2}{R}(\tilde\sigma - \sigma_{\mathrm{eff}}^{\mathrm{bubble}}(R/d)) < 0$ at finite $R^*(\tilde\sigma)$ for every $\tilde\sigma < \tilde\sigma_c$; see Table 4). Conversely, for $\sigma \ge \sigma_c^{\mathrm{sharp}}$ (rigid domains), Theorem 1 forbids *any* microemulsion from dropping below MPS inside $[n_1^{\mathrm{M}}, n_2^{\mathrm{M}}]$ or below the uniform phases outside it.

### 2.3 Exact Bubble Energy, Curvature Rigidity, and Phase Diagram in $(\tilde\sigma, x)$

For circular bubbles of radius $R$ and area fraction $x$ on a Bravais lattice $\Lambda$ (cell area $A_{\mathrm{cell}} = x^{-1}\pi R^2$, with $A_{\mathrm{cell}} = \frac{\sqrt{3}}{2}a^2$ triangular and $a^2$ square), $\delta n_{\mathbf{G}} = 2x\Delta n \frac{J_1(GR)}{GR}$ ($\mathbf{G}\neq 0$), so
$$\frac{e_{\mathrm{el}}^{\mathrm{bubble}}(\Lambda; a/d, x)}{d(\Delta n)^2} = 4\pi x^2 \sum_{\mathbf{G}\neq 0} \frac{\tanh(Gd)}{Gd}\left(\frac{J_1(GR)}{GR}\right)^2. \tag{6}$$
(By Babinet symmetry, $e_{\mathrm{el}}(x) = e_{\mathrm{el}}(1-x)$; for $x < 1/2$, minority WC bubbles in an FL matrix have smaller perimeter than inverted FL holes, and vice versa for $x > 1/2$.)

**Proposition 1 (Exact electrostatic curvature correction / bending rigidity).** *For an isolated circular disk $B_R$ of radius $R \gg d$, $\mathrm{TV}_{\mathbf{h}}(\mathbf{1}_{B_R}) = 4R^2(\arcsin t + t\sqrt{1-t^2})\,\mathbf{1}_{t<1} + 2\pi R^2\,\mathbf{1}_{t\ge 1}$ with $t = h/(2R)$, giving $4Rh\bigl(1 - \frac{h^2}{24R^2} - \cdots\bigr)$. Substituting into (1) yields*
$$\sigma_{\mathrm{eff}}^{\mathrm{bubble}}(R/d) = \frac{7\zeta(3)}{\pi^2} - \frac{93\zeta(5)}{8\pi^4}\left(\frac{d}{R}\right)^2 + O\!\left(\left(\frac{d}{R}\right)^4\right) \approx 0.85255680 - 1.23749077\times 10^{-1}\left(\frac{d}{R}\right)^2 + \cdots, \tag{7}$$
*where $I_2 = \frac{1}{24 d^4}\int_0^\infty h^4 V_{\mathrm{sc}}(h)\,dh = \frac{1}{24}\cdot\frac{32}{\pi^5}\cdot\frac{3\pi}{16}\cdot\frac{93}{2}\zeta(5) = \frac{93\zeta(5)}{8\pi^4} \approx 0.123749077479$. Thus curvature incurs an **extra** electrostatic energy cost $+\frac{1}{2}\kappa_{\mathrm{el}} R^{-2}$ per unit perimeter ($\kappa_{\mathrm{el}} = \frac{93\zeta(5)}{4\pi^4} d^4(\Delta n)^2$), which decays only algebraically as $(d/R)^2$—much slower than the exponential wall-wall repulsion $e^{-\pi w_{\min} L_p/(2d)}$ of stripes. Consequently, **stripes always beat circular bubbles near $\tilde\sigma_c$**, even in the dilute limit $x \to 0^+$!*

**Table 1: Verification of exact constants, isolated bubble curvature, and Fourier convergence** (`microemulsion_exact.py`).

| Quantity | Analytic exact | Momentum quad | Real-space quad | Error |
|---|---|---|---|---|
| $I_0 = 7\zeta(3)/\pi^2$ | `0.852556797635012` | `0.852556797634927` | `0.852556594992847` | `-8.5e-14` / `-2.0e-7` |
| $I_2 = 93\zeta(5)/(8\pi^4)$ | `0.123749077479164` | — | `0.123749077479159` | `-4.9e-15` |

*Isolated circular bubble $\sigma_{\mathrm{eff}}^{\mathrm{bubble}}(R/d)$:*

| $R/d$ | `0.5` | `1.0` | `2.0` | `5.0` | `10.0` | `20.0` | `50.0` |
|---|---|---|---|---|---|---|---|
| $\sigma_{\mathrm{eff}}$ (exact real-space) | `0.517558` | `0.714328` | `0.817611` | `0.847525` | `0.851314` | `0.852247` | `0.852507` |
| $I_0 - I_2/(R/d)^2$ | `0.357560` | `0.728808` | `0.821620` | `0.847607` | `0.851319` | `0.852247` | `0.852507` |
| $(I_0 - \sigma_{\mathrm{eff}})(R/d)^2$ | `0.08375` | `0.13823` | `0.13978` | `0.12579` | `0.12425` | `0.12395` | `0.12427` |

*Stripe Fourier convergence ($e_{\mathrm{el}}/[d(\Delta n)^2]$, Eq. (4) with $O(N_{\max}^{-2})$ tail vs. exact Poisson Eq. (5)):*

| $(L_p/d, x)$ | Poisson exact Eq. (5) | `N=10` err | `N=100` err | `N=1000` err | `N=1e4` err | `N=1e5` err | `N=5e5` err |
|---|---|---|---|---|---|---|---|
| `(2.0, 0.50)` | `0.2123837640113` | `+1.37e-3` | `+1.57e-5` | `+1.59e-7` | `+1.59e-9` | `+1.59e-11` | `+6.37e-13` |
| `(4.0, 0.25)` | `0.2494454818522` | `-1.23e-3` | `+1.55e-5` | `+1.59e-7` | `+1.59e-9` | `+1.59e-11` | `+6.37e-13` |
| `(10.0, 0.50)` | `0.6150126212944` | `+1.20e-3` | `+1.55e-5` | `+1.59e-7` | `+1.59e-9` | `+1.59e-11` | `+6.37e-13` |

*Bubble reciprocal-lattice convergence (direct $O(G^{-4})$ sum vs. Parseval+analytic-tail reference at `M=120`; $|m_1|, |m_2| \le M$ inscribed circle):*

| Lattice, $(a/d, x)$ | Ref (`M=120`+tail) | Direct `M=10` err | Direct `M=20` err | Direct `M=40` err | Direct `M=80` err | Direct `M=120` err |
|---|---|---|---|---|---|---|
| Tri, `(2.0, 0.20)` | `0.1098180187` | `-4.70e-4` | `-1.15e-4` | `-3.10e-5` | `-1.07e-5` | `-6.93e-6` |
| Tri, `(4.0, 0.30)` | `0.2864481936` | `-1.12e-3` | `-2.71e-4` | `-6.13e-5` | `-1.23e-5` | `-3.17e-6` |
| Tri, `(10.0, 0.25)` | `0.4303856777` | `-2.39e-3` | `-6.26e-4` | `-1.45e-4` | `-3.33e-5` | `-1.25e-5` |
| Sq, `(2.0, 0.20)` | `0.1187768445` | `-3.85e-4` | `-1.03e-4` | `-3.05e-5` | `-1.19e-5` | `-8.36e-6` |
| Sq, `(4.0, 0.30)` | `0.3054417822` | `-9.57e-4` | `-2.46e-4` | `-5.89e-5` | `-1.26e-5` | `-4.00e-6` |
| Sq, `(10.0, 0.25)` | `0.4409218624` | `-2.29e-3` | `-5.65e-4` | `-1.45e-4` | `-3.73e-5` | `-1.80e-5` |

*(Triangular bubbles strictly beat square bubbles throughout the interacting bubble regime; e.g., at $x=0.10, \tilde\sigma=0.10$: $\Delta e_{\mathrm{tri}} = -0.170122$ vs. $\Delta e_{\mathrm{sq}} = -0.169925$. For $a/d \gtrsim 12$ and $x \le 0.10$, neighboring bubbles are separated by $>8d$ so triangular-vs-square differences fall below $10^{-6}$, comparable to the $M=120$ tail residual.)*

**Table 2: Exact stripe-to-triangular-bubble phase boundary $\tilde\sigma_{sb}(x)$ and near-$\tilde\sigma_c$ / unscreened checks** (symmetric under $x \leftrightarrow 1-x$; MPS wins for all $\tilde\sigma \ge \tilde\sigma_c = 0.85255680$).

| $x$ | $\tilde\sigma_{sb}(x)$ | $L_p^*/d$ (stripe) | $a^*/d$ (tri) | $R^*/d$ (tri) | $\Delta e_{\mathrm{MPS}}/[d^2(\Delta n)^2]$ | Dominant for $\tilde\sigma < \tilde\sigma_c$ |
|---|---|---|---|---|---|---|
| `0.00+` (exact real space) | **`0.72660332`** | ($w_s^*=2.11789d$) | — | `1.88615` | $-0.091455\,x$ | Tri bub ($\tilde\sigma<\tilde\sigma_{sb}$), Stripe ($\tilde\sigma_{sb}<\tilde\sigma<\tilde\sigma_c$) |
| `0.02` | `0.727306` | `106.126` | `25.470` | `1.891` | `-1.816e-3` | Tri bub / Stripe |
| `0.05` | `0.727071` | `42.419` | `16.094` | `1.889` | `-4.551e-3` | Tri bub / Stripe |
| `0.10` | `0.726708` | `21.186` | `11.366` | `1.887` | `-9.136e-3` | Tri bub / Stripe |
| `0.15` | `0.725964` | `14.091` | `9.275` | `1.886` | `-1.381e-2` | Tri bub / Stripe |
| `0.20` | `0.721715` | `10.432` | `8.002` | `1.879` | `-1.922e-2` | Tri bub / Stripe |
| `0.25` | `0.704680` | `7.951` | `6.983` | `1.833` | `-2.820e-2` | Tri bub / Stripe |
| `0.28` | `0.674114` | `6.576` | `6.254` | `1.738` | `-4.047e-2` | Tri bub / Stripe |
| `0.30` | `0.631494` | `5.597` | `5.611` | `1.614` | `-5.774e-2` | Tri bub / Stripe |
| `0.32` | `0.534839` | `4.383` | `4.626` | `1.374` | `-1.014e-1` | Tri bub / Stripe |
| `0.35–0.50` | none in `[0.005, 0.84]` | — | — | — | — | **Stripe for all $\tilde\sigma < \tilde\sigma_c$** |

- **Near-$\tilde\sigma_c$ logarithmic period divergence** (Eq. (3) vs. exact minimization at $x=0.50$): for $\tilde\sigma_c - \tilde\sigma = 10^{-1}, 10^{-2}, 10^{-3}, 10^{-4}$, $L_p^*/d = 5.68232, 9.15430, 12.43609, 15.63499$ (single-exponential asymptotic solving $(1+bL_p)e^{-bL_p}=(\tilde\sigma_c-\tilde\sigma)/A_x$ with $A_{1/2} = 16/\pi^2$: $5.71473, 9.15635, 12.43625, 15.63501$; agreeing to `1.5e-5` at $\tilde\sigma_c-\tilde\sigma=10^{-4}$, with decade increment `3.1989` vs. asymptotic `3.1988`, slightly above the leading $\frac{4}{\pi}\ln 10 \approx 2.932$ slope due to the $\ln(bL_p)$ term). At $x=0.25$ ($A_{1/4} = 8/\pi^2$), $L_p^*/d = 9.23360, 16.28757, 22.91922, 29.35661$ vs. asymptotic $9.22788, 16.28755, 22.91922, 29.35661$ (decade increment `6.4374`, matching asymptotic `6.4374` to 6 digits).
- **Unscreened $d \to \infty$ recovery (rigid $\Delta n = 1$, $\sigma = 1$, $x = 0.5$):** For $L_p \ll d$, $e_{\mathrm{el}}^{\mathrm{stripe}} \to \frac{L_p(\Delta n)^2}{\pi^2} S_3(x)$ with $S_3(x) = \sum_{n=1}^\infty \sin^2(\pi n x)/n^3$, giving $L_p^{\mathrm{unscr}} = \pi\sqrt{2\sigma/(S_3\Delta n^2)} = 4.33209858$. Numerical optimization gives $L_p^*(d=5) = 4.33213082$ (`+7.4e-6`), $L_p^*(d=10) = 4.33209877$ (`+4.3e-8`), $L_p^*(d=20) = 4.33209810$ (`-1.1e-7`), $L_p^*(d=50) = 4.33209848$ (`-2.4e-8`), while for $d = 1$ ($\tilde\sigma = 1 > \tilde\sigma_c$) MPS wins ($L_p^* = \infty$).

### 2.4 Finite Wall Width, Finite Compressibility (Charge Relaxation), and Spivak–Kivelson Limit

**Finite monotonic wall width $w > 0$:** For $\delta n(X)/\Delta n = \frac{1}{2}(1 + \tanh(X/w))$ or $\frac{1}{2}(1 + \mathrm{erf}(X/w))$, the normalized wall-slope Fourier transform satisfies $|\hat\phi_w(q)| < 1$ for all $q > 0$ ($\hat\phi_w = \frac{\pi qw/2}{\sinh(\pi qw/2)}$ or $e^{-q^2w^2/4}$), so
$$\frac{\sigma_c(w/d)}{d^2(\Delta n)^2} = \int_0^\infty \frac{u - \tanh u}{u^3}\, |\hat\phi_w(u/d)|^2\, du < I_0.$$
Values from `microemulsion_exact.py`: at $w/d = 0.1, 0.3, 0.5, 1.0, 2.0, 5.0$, the ratio $\sigma_c(w/d)/\sigma_c^{\mathrm{sharp}}$ is `0.848, 0.647, 0.518, 0.337, 0.192, 0.081` ($\tanh$) and `0.875, 0.696, 0.572, 0.386, 0.226, 0.097` ($\mathrm{erf}$).

**Theorem 2 (Exact symmetric positive-compressibility RPA extension).** *If both phases share a positive bare compressibility $\chi_1 = \chi_2 = \chi \ge 0$ (so $f_{\mathrm{bulk}}[\eta] = \frac{1}{2\chi}\int \eta(\mathbf{r})^2\,d^2r$ with $\langle\eta\rangle = 0$; define $q_{\mathrm{TF}} = 2\pi\chi$ and $\lambda = q_{\mathrm{TF}} d$), minimizing over $\eta(\mathbf{r})$ yields the exact effective kernel*
$$v_{\mathrm{eff}}(q) = \frac{v_{\mathrm{sc}}(q)}{1 + \chi v_{\mathrm{sc}}(q)} = \frac{2\pi\tanh(qd)}{q + q_{\mathrm{TF}}\tanh(qd)}.$$
*Its real-space inverse $V_{\mathrm{eff}}(r; d, q_{\mathrm{TF}})$ is the $z=0$ slice of the 3D Green's function of $(-\nabla^2 + 2q_{\mathrm{TF}}\delta(z))\phi(\mathbf{r}, z) = 4\pi\delta^{(2)}(\mathbf{r})\delta(z)$ on $\mathbb{R}^2\times(-d,d)$ with $\phi|_{z=\pm d} = 0$ and $\phi \to 0$ as $|\mathbf{r}|\to\infty$ (with $\phi \to +\infty$ as $(\mathbf{r},z)\to(\mathbf{0},0)$). A non-positive global minimum $m \le 0$ cannot occur in either open harmonic half-slab $\mathbb{R}^2\times(0,d)$ or $\mathbb{R}^2\times(-d,0)$ by the strong maximum principle (since $\phi$ is non-constant). If $m \le 0$ were attained at a point $(\mathbf{r}_0, 0)$ with $\mathbf{r}_0 \neq \mathbf{0}$ on the $z=0$ interface, the Hopf boundary point lemma applied to each harmonic half-slab yields $\partial_z\phi(\mathbf{r}_0, 0^+) > 0 > \partial_z\phi(\mathbf{r}_0, 0^-)$, so $\partial_z\phi(\mathbf{r}_0, 0^-) - \partial_z\phi(\mathbf{r}_0, 0^+) + 2q_{\mathrm{TF}}\phi(\mathbf{r}_0, 0) < 0$ (since $q_{\mathrm{TF}} \ge 0$), contradicting the interface jump condition $\partial_z\phi(\mathbf{r}_0, 0^-) - \partial_z\phi(\mathbf{r}_0, 0^+) + 2q_{\mathrm{TF}}\phi(\mathbf{r}_0, 0) = 0$. Hence $V_{\mathrm{eff}}(r; d, q_{\mathrm{TF}}) = \phi(\mathbf{r}, 0) > 0$ strictly for all $r > 0$, $d > 0$, $q_{\mathrm{TF}} \ge 0$, with $\int_{\mathbb{R}^2} V_{\mathrm{eff}}\,d^2r = \frac{2\pi d}{1+\lambda}$. Therefore the BV proof of Theorem 1 extends verbatim to $V_{\mathrm{eff}}$, giving the exact shape-independent critical surface tension*
$$\sigma_c^{\mathrm{RPA}}(d, \chi, \Delta n_0) = \frac{d^2(\Delta n_0)^2}{1+\lambda}\int_0^\infty \frac{u - \tanh u}{u^2(u + \lambda\tanh u)}\,du = d^2(\Delta n_{\mathrm{M}})^2(1+\lambda)\int_0^\infty \frac{u - \tanh u}{u^2(u + \lambda\tanh u)}\,du, \tag{8}$$
*where $\Delta n_{\mathrm{M}} = \Delta n_0 / (1+\lambda)$ is the relaxed MPS density jump.*

In terms of the bare chemical-potential jump $\Delta\mu = \Delta n_0 / \chi = \frac{2\pi d}{\lambda}\Delta n_0$, Eq. (8) yields as $\lambda = q_{\mathrm{TF}} d \to \infty$ (i.e. $d \gg \ell_{\mathrm{TF}}$) the exact Spivak–Kivelson (2004) fringing-field logarithm, with $d$ acting as the infrared cutoff:
$$\sigma_c^{\mathrm{RPA}}(d, \chi, \Delta\mu) = \frac{(\Delta\mu)^2}{4\pi^2}\left[\ln(q_{\mathrm{TF}} d) + c_{\mathrm{RPA}} + O\!\left(\frac{\ln(q_{\mathrm{TF}} d)}{q_{\mathrm{TF}} d}\right)\right], \qquad c_{\mathrm{RPA}} = \int_0^1 \frac{u-\tanh u}{u^2\tanh u}\,du + \int_1^\infty \frac{u-\tanh u - u\tanh u}{u^2\tanh u}\,du \approx -0.5675142209. \tag{9}$$
Check (`check_defect_crossover.py`): $4\pi^2\sigma_c^{\mathrm{RPA}}/(\Delta\mu)^2 - \ln\lambda = -0.557484$ ($\lambda=10^2$), $-0.566514$ ($10^3$), $-0.567414$ ($10^4$), $-0.567504$ ($10^5$), $-0.567513$ ($10^6$), matching $c_{\mathrm{RPA}}$ to $1/\lambda$. In the unscreened limit $d \to \infty$ at fixed $\Delta\mu$, $\sigma_c^{\mathrm{RPA}}$ diverges logarithmically, restoring Spivak–Kivelson's exponentially large microemulsion period $L_p^* \sim q_{\mathrm{TF}}^{-1} \exp\!\bigl(\frac{4\pi^2\sigma}{(\Delta\mu)^2} - c_{\mathrm{RPA}}\bigr)$ when $L_p^* \ll d$, and crossing over to MPS when $\sigma \ge \sigma_c^{\mathrm{RPA}}(d)$. Real-space cross-check of $\int_0^\infty h^2 V_{\mathrm{eff}}(h)\,dh$ agrees with Eq. (8) to `1.1e-11` ($\lambda=0$), `9.9e-12` ($\lambda=0.5$), `1.0e-10` ($\lambda=1$), `3.5e-12` ($\lambda=5$), `1.1e-12` ($\lambda=10$).

**Proposition 2 (Asymmetric compressibility enhances $\sigma_c$ above $\sigma_c^{\mathrm{sharp}}$).** Solving the exact Schur-complement Fourier linear system for stripes with $\lambda_1 \neq \lambda_2$ ($\lambda_i = 2\pi\chi_i d \ge 0$, $x = 0.5$, $L_p/d = 20$, $M = 400$ vs. $800$ modes; validated against symmetric Eq. (8) to `2.4e-6` at $\lambda=1$ and `5.0e-6` at $\lambda=5$):

| $(\lambda_1, \lambda_2)$ | $\sigma_c/[d^2(\Delta n_0)^2]$ (`M=400`) | (`M=800`) | $\sigma_c^{\mathrm{sym}}(\frac{\lambda_1+\lambda_2}{2})$ | $\sigma_c^{\mathrm{sym}}(\frac{2\lambda_1\lambda_2}{\lambda_1+\lambda_2})$ |
|---|---|---|---|---|
| `(0.0, 1.0)` | `0.95113` | **`0.95109`** | `0.45379` | `0.85256` |
| `(0.0, 5.0)` | `1.08324` | **`1.08311`** | `0.11889` | `0.85256` |
| `(0.5, 2.0)` | `0.35776` | `0.35773` | `0.24001` | `0.34106` |
| `(1.0, 4.0)` | `0.20076` | `0.20072` | `0.11889` | `0.19092` |
| `(1.0, 10.0)` | `0.18794` | `0.18788` | `0.04371` | `0.16798` |
| `(5.0, 50.0)` | `0.02286` | `0.02280` | `0.00368` | `0.02120` |

When phase 1 is incompressible ($\lambda_1 = 0$) and phase 2 is compressible ($\lambda_2 > 0$), bulk MPS relaxation is blocked ($\Delta n_{\mathrm{M}} = \Delta n_0$), yet charge piles up inside phase 2 right next to the domain wall, driving $\sigma_c$ strictly *above* $I_0 = 0.85256$.

---

## 3. Quantitative Estimates Along the WC–FL Phase Boundary (Upper & Reentrant Edges)

We implemented Valenti *et al.* (2025) App. A–B (`phase_boundary_defects.py`):
- **Triangular WC:** exact Ewald ($r_d \equiv d/r_s > 0.75$) and real-space $K_0$-series ($r_d \le 0.75$) classical energy $\delta E_{\mathrm{Cl}}$ (matching to `1.1e-16` at $r_d = 0.8$, reproducing $C_0 = -1.1061025867$) and harmonic phonon spectrum $E_{\mathrm{SemiCl}}/N$ + Lindemann parameter $\gamma = \sqrt{\Upsilon(d/a)/\sqrt{r_s}}$ (BZ mesh $N_{\mathrm{BZ}} = 8, 12, 16, 24$: $\Upsilon(\infty) = 0.4779, 0.4870, 0.4916, 0.4961$; $e_{\mathrm{ZPE}}(\infty, r_s=1) = 0.81300, 0.81344, 0.81357, 0.81364$; matched at $r_s^\star(\infty) = 30.1 \implies \gamma_c = 0.30016$, matching Valenti *et al.*'s $\gamma_c \approx 0.3$).
- **Elastic moduli cross-check:** Homogeneous pure-shear strain and $q\to 0$ transverse dynamical matrix agree to `< 1e-8` across all $r_d$ ($C_s(\infty)/n^{3/2} = 0.49012902$). Homogeneous volume dilation $B_{\mathrm{Cl}} = n^2 \partial^2(n\delta E_{\mathrm{Cl}})/\partial n^2$ gives $B_{\mathrm{Cl}}(\infty)/n^{3/2} = -1.47038683 = \frac{3}{4}\sqrt{\pi} C_0$ (8-digit match), and the longitudinal dynamical matrix matches Matus & Holder Eq. (7)–(8) $\omega_L^2 = \frac{C_s + C_b^{\mathrm{MH}} + 4\pi n^2 d}{2n} q^2$ with the exact identification **$C_b^{\mathrm{MH}} = 2 B_{\mathrm{Cl}}$** (8-digit match: at $r_d = 0.5, 1, 2, 5$, $C_b^{\mathrm{dyn}} = -0.514982, -0.533828, -0.528144, -0.528125$ vs. $2 B_{\mathrm{Cl}} = -0.514982, -0.533828, -0.528144, -0.528125$).
- **Fluid:** Attaccalite *et al.* (2002, `cond-mat/0109492` v3) + Gori-Giorgi *et al.* (2004, `cond-mat/0403050`) verified to $S(0) = +3.1\times 10^{-5}$ and virial error $+2.4\times 10^{-9}$ at $r_s = 30$ (peak $S_c = 1.4013$ at $r_s = 30.1$ vs. Valenti *et al.* $\approx 1.5$), plus Yang *et al.* (2024, `2410.07445`) Padé functional for $r_s \le 30$.
- **Critical gate distance reproduction:**
  - **Lindemann:** $d_c = \mathbf{35.80\,a_B}$ at $r_s = 40.24$ ($d/a = 0.467$, $r_d = 0.890$).
  - **Hansen–Verlet (Skinner–Fogler):** $\max_{r_s}\mathfrak{r}_s^*(r_s, d)$ crosses $30.1$ between $d = 35.0$ (`29.779`) and $d = 36.0$ (`30.593`), giving $d_c \approx \mathbf{35.4\,a_B}$ at $r_s \approx 47$.
  - Both match Valenti *et al.* (2025)'s quoted approximate value **$d_c \approx 35\,a_B$** (DMC: $d_c \approx 29\,a_B$).
- **Yang *et al.* (2024) vs. Skinner–Fogler vs. harmonic WC ($r_s \le 30$):** At $r_s = 30$, $e_{\mathrm{SF}} - e_{\mathrm{YY}} = +1.43\times 10^{-5}$ ($d=200$), $+1.74\times 10^{-5}$ ($d=100$), $+6.16\times 10^{-6}$ ($d=60$), $-1.50\times 10^{-5}\,\mathrm{Ha}/e$ ($d=40$). Harmonic WC crosses Yang *et al.* (2024) at $r_s^\star(\infty) = 29.500$ and $r_s^\star(60) = 27.728$ (for $d=100, 200$, $e_{\mathrm{WC}} - e_{\mathrm{YY}} = +3.18\times 10^{-6}, +3.16\times 10^{-6}$ at $r_s = 30$). This confirms the $\sim 1.5\times 10^{-5}\,\mathrm{Ha}/e$ accuracy floor of the approximate models.

**Table 3: Thermodynamic, Spivak–Kivelson ($\sigma_c^{\mathrm{sharp}}$), and Matus–Holder parameters along the Lindemann boundary** (`refine_boundary_and_defects.py`; note $\tilde\chi_i^{-1} = \chi_i^{-1} + 2\pi d > 0$ everywhere, while bare $\chi_i^{-1} < 0$ everywhere).

| Boundary point | $r_s$ | $d/a$ | $\Delta\mu = \mu_{\mathrm{FL}}-\mu_{\mathrm{WC}}$ | $\tilde\chi_{\mathrm{WC}}^{-1}, \tilde\chi_{\mathrm{FL}}^{-1}$ | $\Delta n_{\mathrm{M}}^{\mathrm{lin}}/n$ | $\sigma_c^{\mathrm{sharp}}$ ($\mathrm{Ha}/a_B$) | $\frac{\sigma_c^{\mathrm{sharp}}}{|\Delta\mu| n a}$ | $l_{\mathrm{sc}}/d$ | $\alpha$ |
|---|---|---|---|---|---|---|---|---|---|
| `upper_inf` | `30.10` | $\infty$ | `-4.08e-5` | `-60.0, -60.4`* | — | — | — | — | `-0.2000`* |
| `upper_d200` | `29.85` | `3.518` | `-4.29e-5` | `1197.2, 1196.8` | `0.0001` | `4.38e-11` | `5.03e-5` | `-0.0516` | `0.0109` |
| `upper_d100` | `30.13` | `1.743` | `-3.99e-5` | `568.2, 567.9` | `0.0002` | `4.20e-11` | `5.24e-5` | `-0.1041` | `0.0233` |
| `upper_d60` | `30.88` | `1.020` | `-2.97e-5` | `315.2, 314.9` | `0.0003` | `2.73e-11` | `4.68e-5` | `-0.1779` | `0.0433` |
| `upper_d45` | `32.25` | `0.733` | `-1.34e-5` | `217.8, 217.3` | `0.0002` | `6.53e-12` | `2.60e-5` | `-0.2485` | `0.0655` |
| `upper_d40` | `33.79` | `0.622` | `+4.03e-6` | `182.8, 182.4` | `0.0001` | `6.63e-13` | `9.18e-6` | `-0.2950` | `0.0808` |
| `upper_d36` | `38.85` | `0.487` | `+5.31e-5` | `145.9, 145.3` | `0.0017` | `1.47e-10` | `1.78e-4` | `-0.3872` | `0.1092` |
| `reent_d36` | `44.76` | `0.422` | `+8.81e-5` | `132.2, 131.4` | `0.0042` | `2.32e-9` | `1.94e-3` | `-0.4572` | `0.1279` |
| `reent_d40` | `60.42` | `0.348` | `+1.16e-4` | `121.1, 120.5` | `0.0110` | `2.56e-9` | `2.20e-3` | `-0.5744` | `0.1548` |
| `reent_d45` | `75.36` | `0.314` | `+1.12e-4` | `118.6, 118.2` | `0.0169` | `2.11e-9` | `2.35e-3` | `-0.6437` | `0.1689` |
| `reent_d60` | `117.99` | `0.267` | `+8.33e-5` | `119.1, 120.2` | `0.0305` | `8.16e-10` | `1.91e-3` | `-0.7525` | `0.1900` |
| `reent_d100` | `236.03` | `0.222` | `+4.35e-5` | `125.9, 134.8` | `0.0584` | `9.51e-10` | `8.50e-3` | `-0.8611` | `0.2119` |
| `reent_d200` | `560.11` | `0.187` | `+1.65e-5` | `139.2, 168.9` | **`0.1054`** | `3.90e-10` | **`2.19e-2`** | **`-0.9338`** | **`0.2300`** |

*\*Unscreened $d=\infty$ has no $2\pi d$ capacitive shift; bare $\chi_i^{-1} < 0$ reflects negative compressibility of the Coulomb 2DEG, and $C_s + C_b^{\mathrm{MH}} = -2.4506\,n^{3/2} < 0$ reflects negative $q^2$ plasmon dispersion. Note also that along the approximate Lindemann curve, $e_{\mathrm{WC}} - e_{\mathrm{FL}}^{\mathrm{var}}$ is small and negative (`-7.2e-6` to `-1.27e-4` Ha/$e$), causing the sign flip in $\Delta\mu$ near $d \approx 41\,a_B$ (the true DMC crossing has $\Delta\mu < 0$ on the entire upper edge and $\Delta\mu > 0$ on the entire reentrant edge); thus $\Delta n_{\mathrm{M}}^{\mathrm{lin}}/n \equiv |\Delta\mu|/(n\,\overline{\tilde\chi^{-1}})$ is the leading-order Maxwell estimate.*

**Key physical takeaway (upper vs. reentrant asymmetry):** Because the uniform neutralizing background cancels the $-\pi d n^2$ piece of $f_i(n)$ in both phases, $\tilde\chi_i^{-1} = \chi_i^{-1} + 2\pi d$ stays strongly positive across the entire dome, dropping from $\approx 1197$ on the upper edge ($d=200$) to $139\text{–}169\,\mathrm{Ha}\cdot a_B^2$ on the reentrant edge ($d=200$). Consequently, the gate-screened density jump $\Delta n_{\mathrm{M}}/n$ is **three orders of magnitude larger** on the reentrant edge (`10.5%` at $d=200$, `5.8%` at $d=100$, `3.1%` at $d=60$, vs. `0.01%–0.03%` on the upper edge), and the dimensionless threshold $\sigma_c^{\mathrm{sharp}}/(|\Delta\mu| n a)$ is **$\sim 40\text{–}400\times$ larger** on the reentrant edge (peaking around `2.2e-2` at $d=200$). Note that the bare background-subtracted $\chi_i^{-1}$ is **negative** along the whole Lindemann boundary (so Theorem 2's positive-$\chi$ formula $\sigma_c^{\mathrm{RPA}}$ cannot be applied verbatim without adding gradient stiffness; $\sigma_c^{\mathrm{sharp}}(d, \Delta n_{\mathrm{M}})$ serves as the well-defined benchmark). Because $\sigma_c^{\mathrm{sharp}}/(|\Delta\mu| n a) \ll 1$ for $d \lesssim 200\,a_B$, a sharp-wall microemulsion requires either a **very small** microscopic surface tension $\sigma \ll |\Delta\mu| n a$ (which is actually plausible near a weakly first-order transition where $e_{\mathrm{WC}} - e_{\mathrm{FL}} \sim 10^{-5}\,\mathrm{Ha}/e$ — note $|\Delta\mu| n a$ is already an upper bound if the wall energy barrier is much smaller than $|\Delta\mu| n$!) or large gate distance $d$.

---

## 4. Connection to Matus & Holder (2026) and Classical Defect Crossover

### 4.1 Exact Deep-Reentrant Breakdown of the Incompressible Limit ($d/a \ll 1$)

In Matus & Holder ([arXiv:2607.18477](https://arxiv.org/abs/2607.18477)), Eqs. (14), (15), and (21) define $l_{\mathrm{sc}} = \frac{C_s + C_b^{\mathrm{MH}}}{4\pi n^2}$, $k_* = \sqrt{\frac{3(d+l_{\mathrm{sc}})}{d^2 l_{\mathrm{sc}}}}$, and $\alpha = \frac{C_s}{C_s + C_b^{\mathrm{MH}} + 4\pi n^2 d}$ (in Ha units). Using the exact background-subtracted modulus $C_b^{\mathrm{MH}} = 2 B_{\mathrm{Cl}} = 2 n^2 \partial^2(n\delta E_{\mathrm{Cl}})/\partial n^2$, we find:
1. **$l_{\mathrm{sc}}$ is negative everywhere along the WC dome** (since $C_b^{\mathrm{MH}}$ contains the negative uniform-background contribution: $-2.9408\,n^{3/2}$ at $d=\infty$, and $-4\pi n^2 d + O(e^{-\pi a/(2d)})$ for $d/a \ll 1$). Meanwhile the **physical** total bulk modulus $C_b^{\mathrm{tot}} = C_b^{\mathrm{MH}} + 4\pi n^2 d = 2 n^2 \partial^2\tilde{f}_{\mathrm{WC}}/\partial n^2 > 0$, so $d + l_{\mathrm{sc}} = \frac{C_s + C_b^{\mathrm{tot}}}{4\pi n^2} > 0$ always. (Matus & Holder obtained $l_{\mathrm{sc}} > 0$ by inserting a positive homogeneous-deformation bulk modulus $C_b \approx 0.39\,e^2 n^2 a/(4\pi\varepsilon)$ cited from Tozzini 1996, which does not include the background-subtraction term $-\pi n^2 d$.)
2. **Exact deep-reentrant Cauchy limit ($d/a \ll 1$):** As $d/a \to 0$, $V_{\mathrm{sc}}(r) \propto r^{-1/2} e^{-\pi r/(2d)}$ becomes a nearest-neighbor short-range repulsion with $V''(a) \gg |V'(a)|/a$, so the triangular lattice obeys the 2D Cauchy relation $B_{\mathrm{tot}} = 2\mu$ ($\nu = 1/3$), i.e., $C_b^{\mathrm{tot}}/C_s \to 2$:
   $$l_{\mathrm{sc}}/d \to -1^+, \qquad \alpha = \frac{C_s}{C_s + C_b^{\mathrm{tot}}} \to \frac{1}{3}, \qquad C_s(1-\alpha) \to \frac{2}{3} C_s.$$
   Verified numerically (`refine_boundary_and_defects.py`):

| $r_d = d/r_s$ | `10.0` | `2.0` | `1.0` | `0.8` | `0.5` | `0.3` | `0.2` | `0.15` | `0.12` |
|---|---|---|---|---|---|---|---|---|---|
| $d/a$ | `5.250` | `1.050` | `0.525` | `0.420` | `0.263` | `0.158` | `0.105` | `0.079` | `0.063` |
| $C_b^{\mathrm{tot}}/C_s$ | `138.65` | `22.93` | `9.029` | `6.774` | `4.205` | `3.065` | `2.641` | `2.450` | **`2.178`** |
| $l_{\mathrm{sc}}/d$ | `-0.0346` | `-0.1728` | `-0.3549` | `-0.4601` | `-0.7635` | `-0.9756` | `-0.9993` | `-1.0000` | **`-1.0000`** |
| $\alpha$ | `0.0072` | `0.0418` | `0.0997` | `0.1286` | `0.1921` | `0.2460` | `0.2747` | `0.2898` | **`0.3146`** |

   Hence, contrary to the incompressible approximation ($\alpha \ll 1$) valid on the upper edge ($d/a \gtrsim 1$), on the reentrant edge ($d/a \lesssim 0.4$) $\alpha$ rises to $0.13\text{–}0.31$ (reducing the KTHNY dislocation stiffness $C_s(1-\alpha)$ by up to $1/3$), and the continuum vacancy elastic-tail formula $\propto (d/(d+l_{\mathrm{sc}}))^2$ breaks down because $d + l_{\mathrm{sc}} \sim e^{-\pi a/(2d)} \to 0^+$: defects become purely short-range neutral lattice defects.

### 4.2 Classical Relaxed Vacancy vs. Interstitial Crossover on the Reentrant Edge

We relaxed single vacancies and interstitials (both triangle-center `interstitial_tri` and perturbed bridge/centered `interstitial_cen` initial guesses) in periodic $M\times M$ triangular supercells ($N = M^2 \pm 1$, $M = 6, 8, 10$) via exact L-BFGS-B minimization (`refine_boundary_and_defects.py`, `check_defect_crossover.py`; `gtol=1e-10, ftol=1e-15, maxiter=1000`, perfect-lattice Ewald error $\le 4.4\times 10^{-16}$). With these tight tolerances, both interstitial initial guesses relax to the same $C_3$-symmetric triangle-center minimum (e.g., agreeing to `3.6e-13` at $d/a = 0.15, M = 8$; looser `ftol` previously halted `interstitial_cen` `1.1e-4` high at $d/a=0.15, M=8$ and `7.2e-5` high at $M=10$, while leaving $d/a \ge 0.20$ unchanged to $\le 10^{-6}$). For finite $d \ll Ma$, adding $+\pi n d / M^2$ removes the exact finite-box uniform-background capacitor artifact $-\frac{1}{2}Q^2 v_{\mathrm{sc}}(0)/A_{\mathrm{cell}} = -\pi n d/M^2$ (note $E_{\mathrm{vac}} - E_{\mathrm{int}}$ is identically independent of this shift!).

**Table 4: Relaxed classical vacancy and interstitial energies (in units of $1/a = e^2/(4\pi\varepsilon a)$).**

*A. Capacitor-free formation energies ($d \ll Ma$, exact thermodynamic fixed-$d$ limit for $d/a \le 0.5$):*

| $d/a$ | `vac` (`M=8`) | `int` (`M=8`) | `vac` (`M=10`) | `int` (`M=10`) | $E_{\mathrm{vac}} - E_{\mathrm{int}}$ (`M=10`) | Cheaper defect |
|---|---|---|---|---|---|---|
| `0.15` | `0.001703` | `0.002714` | `0.001697` | `0.002599` | **`-0.000901`** | **Vacancy** |
| `0.20` | `0.013474` | `0.016178` | `0.013406` | `0.015600` | **`-0.002194`** | **Vacancy** |
| `0.22` | `0.022722` | `0.025078` | `0.022589` | `0.024208` | **`-0.001619`** | **Vacancy** |
| `0.24` | `0.034443` | `0.035377` | `0.034212` | `0.034167` | **`+0.000045`** | **Crossover** |
| `0.25` | `0.041087` | `0.040875` | `0.040793` | `0.039480` | `+0.001314` | Interstitial |
| `0.27` | `0.055573` | `0.052226` | `0.055125` | `0.050439` | `+0.004686` | Interstitial |
| `0.30` | `0.079126` | `0.069294` | `0.078372` | `0.066878` | `+0.011494` | Interstitial |
| `0.50` | `0.204530` | `0.144875` | `0.200212` | `0.138025` | `+0.062187` | Interstitial |

*(Finite-size check: at $d/a = 0.20$, $M = 6, 8, 10$ give `vac = 0.013625, 0.013474, 0.013406`, `int = 0.017747, 0.016178, 0.015600`, `v - i = -0.004122, -0.002704, -0.002194`; at $d/a = 0.30$, `v - i = +0.005024, +0.009832, +0.011494`.)*

*B. Unscreened / weak-screening regime (fixed-background $E_{\mathrm{fixed}\,n}$ for finite $d/a$, exact rescaled-box fixed-density for $d=\infty$; $E_{\mathrm{vac}} - E_{\mathrm{int}}$ is shift-invariant):*

- $d/a = 0.8$ (`M=8`): `vac = 0.21618`, `int = 0.13367`, `v - i = +0.08252`.
- $d/a = 1.0$ (`M=8, 10`): `v - i = +0.08501, +0.08757`.
- $d/a = 2.0, 5.0$ (`M=8`): `vac = 0.22192, 0.22201`, `int = 0.13563, 0.13565`, `v - i = +0.08629, +0.08636`.
- $d/a = \infty$ (exact rescaled-box fixed-density, `phase_boundary_defects.py`): `M=6, 8, 10` give `vac = 0.23525, 0.23624, 0.23682` and `int = 0.15199, 0.14682, 0.14591` (`v - i = +0.09091` at `M=10`).

**Physical mechanism:** Deep in the reentrant regime ($d/a \ll 1$), a vacancy removes 6 nearest-neighbor bonds at distance $a$ (energy $\propto e^{-\pi a/(2d)}$), whereas an interstitial forces a particle into an interstitial pocket at distance $\approx 0.7a$ (energy $\propto e^{-0.7\pi a/(2d)} \gg e^{-\pi a/(2d)}$). Thus **$E_{\mathrm{vac}}/E_{\mathrm{int}} \to 0$ exponentially as $d/a \to 0$**, forcing a sharp crossover at **$d_{\mathrm{vi}}/a \approx 0.23\text{–}0.24$** (between $d \approx 60\,a_B$, where $d/a = 0.267$, and $d \approx 100\,a_B$, where $d/a = 0.222$, on the Lindemann reentrant boundary). Any semiclassical self-doping instability therefore switches character from **interstitial-dominated** along the upper edge and $d \lesssim 80\,a_B$ to **vacancy-dominated** along the deep reentrant edge ($d \gtrsim 100\,a_B$). (Quantum zero-point and exchange corrections can shift $d_{\mathrm{vi}}/a$ quantitatively near the melting line.)

---

## 5. What Remains Open & Weakest Step

- **Weakest step in the present work:** The thermodynamic phase-boundary inputs ($\Delta\mu$, $\Delta n_{\mathrm{M}}$, $\chi_i^{-1}$) in Table 3 are evaluated along the *approximate* Lindemann boundary using non-variational harmonic WC and Skinner–Fogler variational FL energies (not the exact FN-DMC coexistence line), and the bare inverse compressibility $\chi_i^{-1}$ is negative along the entire dome (so the positive-$\chi$ charge-relaxation kernel of Theorem 2 requires a microscopic gradient-stiffness term to be applied directly to the real 2DEG). In addition, Table 4 gives *classical* defect energies without quantum zero-point or fermion-exchange contributions, and the $M=120$ bubble sum has $\sim 10^{-5}\text{–}10^{-6}$ tail uncertainty for $a/d \gtrsim 12$.
- **Genuinely open for PC-012363:** (1) Computing the microscopic WC–FL domain-wall surface tension $\sigma(d)$ (including finite wall width, charge relaxation with gradient stiffness, and spin polarization) to compare directly against $\sigma_c^{\mathrm{sharp}}(d, \Delta n_{\mathrm{M}})$ and $\sigma_c^{\mathrm{RPA}}$; (2) Determining whether a hexatic, self-doped (interstitial on upper edge / vacancy on deep reentrant edge), stripe, or bubble state beats both uniform WC and uniform FL at the $<10^{-5}\,\mathrm{Ha}/e$ level along both boundaries and near $d_c \approx 29\,a_B$ (requiring large-scale FN-DMC or neural-quantum-state calculations).

---

## 6. Files and Reproduction Commands

All scripts run strictly single-threaded (`OMP_NUM_THREADS=1`; approximate single-core runtimes noted inline):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-012363/microemulsion_exact.py           # ~2.5 min (2m31s)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-012363/phase_boundary_defects.py        # ~8 min
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-012363/refine_boundary_and_defects.py   # ~2.3 min
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-012363/check_defect_crossover.py        # ~42 s
```

Outputs are saved in `submission/PC-012363/data/`:
- `microemulsion_exact.json` — constants $I_0, I_2, c_{\mathrm{RPA}}$, curvature check, stripe/bubble convergence tables, $(\tilde\sigma, x)$ phase diagram, near-$\tilde\sigma_c$ scaling, $d\to\infty$ recovery, wall-width reduction, symmetric/asymmetric RPA tables, isolated-bubble shift.
- `phase_boundary_defects.json` — WC/moduli/BZ benchmarks, Gori-Giorgi sum rules, Yang *et al.* (2024) checks, Lindemann ($d_c = 35.80\,a_B$) and HV ($d_c \approx 35.4\,a_B$) boundaries, and $d=\infty$ defect scaling ($M=6,8,10$).
- `refine_boundary_and_defects.json` — exact $\tilde\sigma_{sb}(0^+) = 0.72660332$, deep-reentrant Cauchy scaling ($l_{\mathrm{sc}}/d\to -1^+$, $\alpha\to 1/3$), gate-screened Maxwell + Matus–Holder table, clean supercell-Ewald defect energies.
- `defect_crossover_and_c_rpa.json` — capacitor-free vacancy/interstitial crossover ($d_{\mathrm{vi}}/a \approx 0.23\text{–}0.24$), `c_RPA` 10-digit verification, and Yang *et al.* (2024) vs. harmonic WC crossings.

---

## References (All Opened and Read Directly)

1. A. Valenti, V. Calvera, Y. Yang, M. A. Morales, S. A. Kivelson, I. Esterlis, and S. Zhang, *Critical gate distance for Wigner crystallization in the two-dimensional electron gas*, Phys. Rev. Lett. **135**, 166501 (2025), [arXiv:2501.16430](https://arxiv.org/abs/2501.16430).
2. P. Matus and T. Holder, *Theory of two-dimensional Wigner crystals with defects: Interactions, melting transitions and collective modes*, Phys. Rev. B **114**, 245107 (2026), [arXiv:2607.18477](https://arxiv.org/abs/2607.18477).
3. Y. Yang, Y. Yang, K. Chen, M. A. Morales, and S. Zhang, *The two-dimensional homogeneous electron gas with symmetric dual-gate screening: exchange-correlation functional and other ground-state properties*, [arXiv:2410.07445](https://arxiv.org/abs/2410.07445) (2024).
4. C. Attaccalite, S. Moroni, P. Gori-Giorgi, and G. B. Bachelet, *Correlation energy and spin polarization in the 2D electron gas*, Phys. Rev. Lett. **88**, 256601 (2002); erratum **91**, 109902(E) (2003), [arXiv:cond-mat/0109492](https://arxiv.org/abs/cond-mat/0109492).
5. P. Gori-Giorgi, S. Moroni, and G. B. Bachelet, *Pair-distribution functions of the two-dimensional electron gas*, Phys. Rev. B **70**, 115102 (2004), [arXiv:cond-mat/0403050](https://arxiv.org/abs/cond-mat/0403050).

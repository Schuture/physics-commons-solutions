# PC-004413: Low-Frequency Density of States in the Diagonal-Controlled fRSB Phase of the Zero-Temperature KHGPS Model

**Verdict: `partial`**

We derive the zero-temperature ($T \to 0$) full replica symmetry breaking (fRSB) Parisi PDE structure, exact curvature integral, exact Pastur edge coefficient, a Sturm–Liouville disproof of Sherrington–Kirkpatrick (SK)/Pankov scaling $D(y) \sim C/y^3$, and the self-consistent power-law scaling theory $D(y) \sim C y^{-13/5}$ for the interacting KHGPS model. Conditioned on the single-power-law asymptotic ansatz $D(y) \simeq C y^{-\beta_{\rm exp}}$ ($\beta_{\rm exp} \le 3$) for the Parisi diffusion coefficient $D(y) = \frac{1}{2}J^2\dot{Q}(y)$, our analysis uniquely selects $\beta_{\rm exp} = 13/5$ ($p = \beta_{\rm exp} - 1 = 8/5$), yields a positive finite $P_0 = P(\infty, 0; 0) > 0$ via a Feynman–Kac / Burgers-subleading argument, establishes width separation $O(|m|^2) = O(\tilde{a}^2) \ll \tilde{a}^{3/2}$ on the $m < 0$ side of the curvature integral, and derives the exact leading law
$$D(\omega) = \frac{4\sqrt{3}\, P_m(0)\, P_0}{\Lambda^{5/2}}\,\omega^4 + o(\omega^4) \qquad (\omega \downarrow 0),$$
with finite positive amplitude $A = 4\sqrt{3}\,P_m(0)\,P_0/\Lambda^{5/2} > 0$ independently of $\alpha \ge 0$, dressed by a remarkably slow crossover factor $\exp(a' \omega^{1/4})$ arising from the small exponent margin $\frac{5 - 2\beta_{\rm exp}}{3} = -\frac{1}{15}$ above $\beta_{\rm exp} = 5/2$.

We classify the verdict as `partial` rather than `result` because: (i) a fully rigorous PDE existence/uniqueness theorem for the coupled $T \to 0$ KHGPS fRSB Parisi system (and rigorous exclusion of non-power-law / sub-power-law / $\beta_{\rm exp} = 5/2$ anomalous asymptotics without assuming the power-law ansatz) remains open; and (ii) because $y^{-1/15}$ decays very slowly ($1000^{-1/15} = 0.631$), our converged finite-$\beta$ PDE solutions up to $\beta = 1000$ directly observe the predicted crossover and verify every quantitative scaling relation ($A_d$, $m_{\rm peak}$, $C$, $\alpha$-independence of $P(\beta,0;0)$ decay) rather than asymptotic saturation of $P(\beta, 0; 0)$ itself.

---

## 1. Model, Conventions, and Literature Status

Following `files/problems.json` and Pettinari, Lerner, and Düring (`arXiv:2611.27564`, Nov 2026), the zero-temperature KHGPS Hamiltonian is
$$H(x) = \sum_{i=1}^N \left(\frac{x_i^4}{24} + \frac{\kappa_i x_i^2}{2} - h x_i\right) + \sum_{i<j} J_{ij} x_i x_j,$$
with symmetric i.i.d. couplings $\overline{J_{ij}^2} = J^2/N$, external field $h > 0$, and local stiffnesses $\kappa_i \in [\kappa_m, \kappa_M]$ ($0 < \kappa_m < \kappa_M$) drawn from
$$P(\kappa) = \frac{\alpha + 1}{(\kappa_M - \kappa_m)^{\alpha+1}} (\kappa - \kappa_m)^\alpha, \qquad \alpha \ge 0.$$
The Hessian at a minimum $x^*$ is $M_{ij} = J_{ij} + \delta_{ij}\big(\kappa_i + \frac{1}{2}(x_i^*)^2\big)$, and the vibrational density of states (DOS) is $D(\omega) = 2\omega \rho_M(\omega^2)$. Let $\chi = \lim_{\beta\to\infty}\beta(q_d - Q(\infty)) = \frac{1}{N}\operatorname{Tr} M^{-1}$ be the $T=0$ fRSB susceptibility, and define the shifted stiffness
$$m = \kappa - J^2\chi \in [m_m, m_M], \qquad m_m = \kappa_m - J^2\chi, \qquad m_M = \kappa_M - J^2\chi.$$
In the diagonal-controlled fRSB phase entered through the diagonal-controlled transition, $m_m < 0 < m_M$ and the effective stiffness density at $m = 0$ is strictly positive and smooth for every $\alpha \ge 0$:
$$P_m(0) = \frac{\alpha + 1}{(\kappa_M - \kappa_m)^{\alpha+1}} (J^2\chi - \kappa_m)^\alpha > 0.$$
In contrast, on the diagonal-controlled transition line $m_m = 0$, $P_m(m) \propto m^\alpha$ for $m \ge 0$.

### Closest prior literature (all opened and checked directly)
- **Pettinari, Lerner, and Düring (`arXiv:2611.27564`, Nov 2026):** Derives the non-universal transition-line law $D(\omega) \sim \omega^{4+2\alpha}$ (Sec. IV.A, Eq. `eq:alpha-dependent-vdos`), matches the constant $2\sqrt{3}$ in $P(\tilde{a})$, and explicitly notes in Sec. II.C/IV.A that *"a complete theoretical derivation of the universal $D(\omega) \sim \omega^4$ spectrum is still lacking."* They study a simplified non-RSB model to illustrate the crossover to $\omega^4$.
- **Folena and Urbani (`arXiv:2106.16221`, *J. Stat. Mech.* 2022, 053301):** Writes down the fRSB Parisi PDEs for KHGPS (Eqs. 8–13) and concludes in the main text (p. 4, above Discussion) *"If we assume that $P(1, 0 | k = J^2\chi) > 0$, then the ground state right beyond the transition point has a DOS $D(\omega) \sim \omega^4$."* Note three errata in their printed equations that affect asymptotic scaling: Eq. (9) writes $m'' + \beta x m m'$ instead of $m'' + 2\beta x m m'$ (missing factor of $2$), and Eq. (12) writes a $+$ sign instead of $-$ in front of the double-well replicon contribution and omits a square on $(y_k^*(0))^2$ (should be $(y_k^*(0))^4$); Eq. (12) also implicitly assumes SK/Pankov scaling $D(y) \sim C/y^3$, disproved by Theorem 1 below.
- **Suda, Lerner, and Bouchbinder (`arXiv:2607.23603`, *Phys. Rev. B* 114, 134113, 2026):** Studies the quenched $h = 0, \kappa_m = 0$ variant numerically and derives the monopole stiffness relation connecting $\kappa_i$ to $(k_i - J^2\chi + x_i^2/2)/(1 + J^2\chi_{\rm SG})$; does not solve the equilibrium fRSB Parisi PDEs or prove $D(\omega) \sim A\omega^4$.

Independent web searches through December 2026 found no prior published proof of the conjecture in the interacting KHGPS model.

---

## 2. Exact $T \to 0$ fRSB Parisi PDEs and Exact Identities

Introducing the $T \to 0$ scaling variable $y = \beta x \in [0, \infty)$, overlap function $Q(y) = \lim_{\beta\to\infty} q(y/\beta)$, and Parisi diffusion coefficient
$$D(y) \equiv \frac{1}{2} J^2 \dot{Q}(y) \ge 0,$$
the exact $T \to 0$ Parisi PDEs for each shifted stiffness $m \in [m_m, m_M]$ are:
$$\partial_y f(y, u; m) = -D(y)\big[f_{uu} + y (f_u)^2\big], \qquad \mu(y, u; m) \equiv f_u(y, u; m),$$
$$\partial_y \mu(y, u; m) = -D(y)\big[\mu_{uu} + 2 y \mu \mu_u\big], \qquad \mu(\infty, u; m) = x^*(u, m),$$
$$\partial_y P(y, u; m) = D(y)\big[P_{uu} - 2 y (\mu P)_u\big], \qquad P(0, u; m) = \frac{1}{\sqrt{2\pi J^2 Q(0)}} \exp\!\left(-\frac{(u - h)^2}{2 J^2 Q(0)}\right),$$
where $x^*(u, m)$ is the global minimizer of $V_{m,u}(x) = \frac{x^4}{24} + \frac{m x^2}{2} - u x$ (unique for all $u \neq 0$, and equal to $\pm\sqrt{-6m}$ with a jump at $u = 0$ for $m < 0$).

Note the factor of $2$ in $2 y \mu \mu_u$, obtained by differentiating $\partial_y f = -D(y)[f_{uu} + y(f_u)^2]$ with respect to $u$; it ensures the exact duality between $\partial_y \mu$ and $\partial_y P$.

### Exact saddle-point and marginality identities
1. **Overlap equation:** $Q(y) = \mathbb{E}_m \int_{-\infty}^\infty P(y, u; m)\, \mu(y, u; m)^2\, du$.
2. **Marginality (replicon = 0) on the fRSB band:**
   $$\Delta(y) \equiv J^2 \mathbb{E}_m \int_{-\infty}^\infty P(y, u; m)\, \big(\mu'(y, u; m)\big)^2\, du = 1.$$
3. **Exact derivative of marginality:** Differentiating $\Delta(y)$ with respect to $y$, substituting the PDEs for $P_y$ and $(\mu')_y = -D(y)[\mu''' + 2y(\mu\mu')_u]$, and integrating by parts cancels all $P\mu'\mu'''$ and $P\mu\mu'\mu''$ terms identically, yielding:
   $$\frac{d\Delta}{dy} = 2 J^2 D(y)\, \mathbb{E}_m \int_{-\infty}^\infty P(y, u; m)\,\big[(\mu'')^2 - 2 y (\mu')^3\big]\, du = 0.$$
4. **Susceptibility:** $\chi = \mathbb{E}_m \int_{-\infty}^\infty P(\infty, u; m)\, \partial_u x^*(u, m)\, du$ (since the $u = 0$ double-well jump contribution $\propto \int P(\infty, u; m)\, 2 x_0 \delta(u)\, du$ vanishes at $T = 0$ as long as $P(\infty, 0; m) = 0$ for $m < 0$).
5. **Decomposition of marginality and Pastur $\Lambda$:** Writing $\tilde{a} = m + \frac{1}{2}(x^*(u, m))^2 \ge 0$, away from the $u = 0$ discontinuity ($m < 0$) we have $\partial_u x^*(u, m) = 1/\tilde{a}$. Thus
   $$1 = \underbrace{J^2 \int_0^\infty \frac{P(\tilde{a})}{\tilde{a}^2}\, d\tilde{a}}_{\Delta_{\rm bulk} = 1 - \Lambda} + \Delta_{\rm DW},$$
   where $\Delta_{\rm DW} \in (0, 1)$ is the limiting contribution from the smeared double-well jump at $u = O(1/(y x_0))$ for $m < 0$ (at $m < 0, u = 0^\pm$, $\tilde{a} = -2m > 0$ is bounded away from $0$, so the jump delta-function does not enter $\int P(\tilde{a})/\tilde{a}^2\, d\tilde{a}$). Consequently,
   $$\Lambda \equiv 1 - J^2 \int_0^\infty \frac{P(\tilde{a})}{\tilde{a}^2}\, d\tilde{a} = \frac{1}{1 + J^2 \chi_{\rm SG}} = \Delta_{\rm DW} \in (0, 1)$$
   is strictly positive whenever double wells supply a finite fraction of the marginality sum rule.

---

## 3. Exact Curvature Integral and Exact Pastur Edge Coefficient

### 3.1 Exact curvature distribution $P(\tilde{a})$
For every $\tilde{a} > 0$, a global minimum $x^*(u, m)$ satisfies $u = \frac{1}{6}x^3 + mx$ and $\tilde{a} = m + \frac{1}{2}x^2$, so $x = \pm\sqrt{2(\tilde{a} - m)}$ and $|du/d\tilde{a}| = \tilde{a} |dx/d\tilde{a}| = \tilde{a}/\sqrt{2(\tilde{a}-m)}$. The global-minimum constraint requires $x^2 \ge 0$ (so $m \le \tilde{a}$) and, for $m < 0$, $x^2 \ge -6m$ (so $\tilde{a} = m + x^2/2 \ge -2m \iff m \ge -\tilde{a}/2$). Setting $m = \xi \tilde{a}$ with $\xi \in [-1/2, 1]$ gives the **exact** identity (zero approximation):
$$P(\tilde{a}) = \frac{\tilde{a}^{3/2}}{\sqrt{2}} \int_{-1/2}^{1} \frac{d\xi}{\sqrt{1 - \xi}}\, P_m(\xi\tilde{a})\, \Big[P\big(\infty, +\tilde{a}^{3/2}\hat{u}(\xi); \xi\tilde{a}\big) + P\big(\infty, -\tilde{a}^{3/2}\hat{u}(\xi); \xi\tilde{a}\big)\Big],$$
where
$$\hat{u}(\xi) = \frac{\sqrt{2}}{3}(1 - \xi)^{1/2}(1 + 2\xi) \ge 0.$$
Notice that $\hat{u}(-1/2) = 0$ (the Maxwell point of the double well $m = -\tilde{a}/2$, $x^* = \pm\sqrt{-6m}$), and for numerical integration the endpoint singularity $(1-\xi)^{-1/2}$ is removed identically by $t = \sqrt{1 - \xi} \in [0, \sqrt{3/2}]$, $d\xi/\sqrt{1-\xi} = 2\,dt$.

**Immediate consequences:**
1. **Constant-$P_0$ case:** If $P(\infty, \pm\tilde{a}^{3/2}\hat{u}(\xi); \xi\tilde{a}) \to P_0 > 0$ for a.e. $\xi \in (-1/2, 1]$ as $\tilde{a} \downarrow 0$ (with bounded dominance) and $m_m < 0$, then using $\frac{2}{\sqrt{2}}\int_{-1/2}^1 (1-\xi)^{-1/2}\,d\xi = 2\sqrt{3}$:
   $$P(\tilde{a}) \simeq A_d\, \tilde{a}^{3/2}, \qquad A_d = 2\sqrt{3}\, P_m(0)\, P_0 > 0,$$
   valid for all $\alpha \ge 0$ (with $\alpha$ entering only through the smooth nonzero prefactor $P_m(0)$).
2. **Pseudogap case:** If instead $P(\infty, u; 0) \sim |u|^\eta$ ($\eta > 0$) with scaling $P(\infty, \tilde{a}^{3/2}\hat{u}(\xi); \xi\tilde{a}) \sim \tilde{a}^{3\eta/2}\Psi(\xi)$, then $P(\tilde{a}) \sim \tilde{a}^{3/2 + 3\eta/2}$ and $D(\omega) \sim \omega^{4 + 3\eta}$.
3. **Transition line ($m_m = 0$):** Here the lower limit is $\xi = 0$ and $P_m(\xi\tilde{a}) \propto (\xi\tilde{a})^\alpha$, yielding $P(\tilde{a}) \sim \tilde{a}^{3/2+\alpha}$ and $D(\omega) \sim \omega^{4+2\alpha}$.

### 3.2 Exact Pastur edge coefficient
The resolvent $g_M(z) = \frac{1}{N}\operatorname{Tr}(z - M)^{-1}$ obeys $g_M(z) = \int_0^\infty \frac{P(\tilde{a})\, d\tilde{a}}{z - \tilde{a} - J^2(g_M(z) + \chi)}$. Setting $\delta g(z) = g_M(z) + \chi$ (with $g_M(0) = -\chi$) and $w(z) = z - J^2\delta g(z)$, subtracting $g_M(0) = -\int P(\tilde{a})/\tilde{a}\,d\tilde{a}$ and extracting the linear $\delta g$ term gives the exact rewritten equation:
$$\Lambda\, w = z - J^2 w^2 I(w), \qquad I(w) \equiv \int_0^\infty \frac{P(\tilde{a})}{\tilde{a}^2(w - \tilde{a})}\, d\tilde{a}, \qquad \rho_M(\lambda) = \frac{\operatorname{Im} w(\lambda + i 0^+)}{\pi J^2}.$$
Suppose $P(\tilde{a}) = A_d \tilde{a}^\nu + o(\tilde{a}^\nu)$ with $\nu > 1$ and $\Lambda > 0$. For $z = \lambda + i 0^+$ ($\lambda \downarrow 0$), $\operatorname{Im} w = o(\lambda)$, so $\operatorname{Re} w = \lambda/\Lambda + o(\lambda)$. By Sokhotski–Plemelj, $\operatorname{Im} I(r + i 0^+) = -\pi P(r)/r^2 \simeq -\pi A_d r^{\nu - 2}$, so $\Lambda \operatorname{Im} w \simeq \pi J^2 A_d r^\nu$ (for $\nu = 3/2$, the principal value vanishes identically: $\int_0^\infty \frac{a^{-1/2}}{w - a}\,da = -\pi/\sqrt{-w} = -i\pi/\sqrt{r}$). Hence:
$$\rho_M(\lambda) = \frac{A_d}{\Lambda^{\nu + 1}}\,\lambda^\nu + o(\lambda^\nu) \implies D(\omega) = 2\omega\rho_M(\omega^2) = \frac{2 A_d}{\Lambda^{\nu + 1}}\,\omega^{2\nu + 1} + o(\omega^{2\nu + 1}).$$
For $\nu = 3/2$ and $A_d = 2\sqrt{3}\, P_m(0)\, P_0$:
$$\boxed{D(\omega) = \frac{4\sqrt{3}\, P_m(0)\, P_0}{\Lambda^{5/2}}\,\omega^4 + o(\omega^4).}$$
For the transition line $\nu = 3/2 + \alpha$, this yields $D(\omega) = \frac{2 A_d}{\Lambda^{5/2+\alpha}}\omega^{4+2\alpha} + o(\omega^{4+2\alpha})$ (verified numerically below).

---

## 4. Analytical Theorems on the $T \to 0$ Parisi Scaling

### Theorem 1 (Sturm–Liouville disproof of SK/Pankov scaling $D(y) = C/y^3$)
**Statement.** *In the diagonal-controlled fRSB phase ($m_m < 0$, $P_m(0) > 0$), no solution of the $T \to 0$ KHGPS Parisi PDEs can have $D(y) \simeq C/y^3$ with any finite $C > 0$ as $y \to \infty$.*

**Proof.** Fix any $m < 0$, let $x_0 = \sqrt{-6m}$, and introduce $t = y u/\sqrt{C}$ and $\xi = \sqrt{C}\, x_0$. For $D(y) = C/y^3$, the double-well solution $\mu(y, u; m) \simeq x_0 \hat{m}(t)$ satisfies the ODE
$$\hat{m}'' + (t + 2\xi\hat{m})\hat{m}' = 0, \qquad \hat{m}(\pm\infty) = \pm 1.$$
Note $\hat{m}'(t) = W(t) > 0$ with $W(t) \propto \exp\!\big(-\int_0^t (s + 2\xi\hat{m}(s))\,ds\big) \in L^1(\mathbb{R})$. Seeking a separable Fokker–Planck mode $P(y, u; m) = y^{-\lambda}\Phi(t)$ reduces $\partial_y P = (C/y^3)[P_{uu} - 2y(\mu P)_u]$ to the exact self-adjoint Sturm–Liouville problem
$$\mathcal{H}_\xi \Phi \equiv -\frac{1}{W}(W\Phi')' + 2\xi \hat{m}' \Phi = \lambda \Phi.$$
Setting $\Phi = W^{-1/2}\psi$ maps $\mathcal{H}_\xi$ unitarily to the 1D Schrödinger operator $-\psi'' + V_\xi(t)\psi$ with $V_\xi(t) = \frac{1}{4}(t + 2\xi\hat{m})^2 - \frac{1}{2} + \xi\hat{m}'$. At $\xi = 0$, $V_0(t) = \frac{1}{4}t^2 - \frac{1}{2}$ (harmonic oscillator), whose exact spectrum is $\lambda_n(0) = n$ ($n = 0, 1, 2, \dots$), with ground state $\psi_0(t) = (2\pi)^{-1/4} e^{-t^2/4}$ (so $\Phi_0 = 1$) and $\lambda_0(0) = 0$. By first-order perturbation theory as $\xi \downarrow 0$ (where $\hat{m}(t) = \operatorname{erf}(t/\sqrt{2}) + O(\xi)$ and $\hat{m}'(t) = \sqrt{2/\pi}\,e^{-t^2/2} + O(\xi)$, keeping both the $+\xi t \hat{m}$ term from $\frac{1}{4}(t + 2\xi\hat{m})^2$ and the $+\xi\hat{m}'$ term):
$$\lambda_0(\xi) = \xi \int_{-\infty}^\infty \psi_0(t)^2 \big[t\hat{m}(t) + \hat{m}'(t)\big]\,dt + O(\xi^2) = \xi\!\left(\frac{1}{\sqrt{\pi}} + \frac{1}{\sqrt{\pi}}\right) + O(\xi^2) = \frac{2\xi}{\sqrt{\pi}} + O(\xi^2).$$
(In fact, the exact threshold $\lambda_0(\xi^*) = 1$ occurs at $\xi^* \approx 0.641$, matching SK.) For any finite $C > 0$, as $m \to 0^-$ we have $\xi = \sqrt{C}\sqrt{-6m} \to 0^+$, so $\lambda_0(\xi) \to 0 < 1$. The double-well marginality integrand scales as $y \cdot x_0^3 \cdot y^{-\lambda_0(\xi)} \propto \xi^3 y^{1 - \frac{2}{\sqrt{\pi}}\xi}$. Integrating over $\xi \in (0, \xi_{\max})$ with $P_m(m)\,dm \simeq P_m(0)\, \xi\, d\xi/(3C)$ yields (Laplace's method around $\xi \sim 1/\ln y$):
$$\Delta_{\rm DW}(y) \ge c\, P_m(0)\, y \int_0^{\xi_{\max}} \xi^4 e^{-\frac{2}{\sqrt{\pi}}\xi \ln y}\, d\xi \sim c'\, P_m(0)\, \frac{y}{(\ln y)^5} \xrightarrow{y \to \infty} +\infty$$
(actually, accounting for the matching factor from $P(y_0, u; m)$ gives $\Delta_{\rm DW}(y) \to +\infty$ faster than any power of $\ln y$; the exact factor is $y(\ln y)^{-5}$ for smooth initial data and at least $y(\ln y)^{-5/2}$ even allowing $P(y_0, u; m) \sim |m|^{1/2}$). This contradicts $\Delta_{\rm DW}(y) = \Lambda \le 1$. $\square$

*Numerical verification* (from `theory_checks.py`, saved in `data/exact_theory_checks.json`):

| $\xi$ | $\lambda_0(\xi)$ | $2\xi/\sqrt{\pi}$ | $\lambda_1(\xi)$ |
|---:|---:|---:|---:|
| $0.000$ | $-0.000013$ | $0.000000$ | $0.999936$ |
| $0.050$ | $0.057906$ | $0.056419$ | $1.086266$ |
| $0.100$ | $0.118896$ | $0.112838$ | $1.176059$ |
| $0.200$ | $0.250476$ | $0.225676$ | $1.366337$ |
| $0.400$ | $0.554621$ | $0.451352$ | $1.791585$ |
| $0.600$ | $0.917846$ | $0.677028$ | $2.279632$ |
| $0.641$ | $1.000031$ | $0.723291$ | $2.387739$ |
| $0.642$ | $1.002069$ | $0.724419$ | $2.390411$ |
| $0.800$ | $1.344668$ | $0.902703$ | $2.833644$ |
| $1.000$ | $1.838699$ | $1.128379$ | $3.456079$ |

---

### Theorem 2 (Scaling selection $\beta_{\rm exp} = 13/5$, $P_0 > 0$, width separation, and slow crossover)
Assume $D(y) \simeq C y^{-\beta_{\rm exp}}$ as $y \to \infty$ with $C > 0$ and $\beta_{\rm exp} \in (2, 3)$ (so $\alpha_s \equiv 3 - \beta_{\rm exp} \in (0, 1)$, and the diffusive field scale is $\sigma(y) \equiv \sqrt{2\int_y^\infty D(y')\,dy'} \simeq \sqrt{\frac{2C}{\beta_{\rm exp}-1}}\, y^{-(\beta_{\rm exp}-1)/2}$).

#### Step 2a: Exact universal double-well scaling PDE
For $m < 0$, set $x_0 = \sqrt{-6m}$ and define the exact similarity variables
$$s \equiv x_0^2 y^3 D(y) \simeq 6 C (-m) y^{\alpha_s}, \qquad z \equiv y x_0 u.$$
At $s = O(1)$, we have $-m \sim y^{-\alpha_s}$ and $u/u_s(m) \sim (y |m|^2)^{-1} \sim y^{-(1 - 2\alpha_s)}$. For any $\alpha_s < 1/2$ (i.e. $\beta_{\rm exp} > 5/2$), $u/u_s(m) \to 0$, so the cubic branch away from the double-well minima decouples and $\mu(y, u; m) \simeq x_0 M(s, z)$, $P(y, u; m) \simeq P(y_{\rm in}, 0; 0)\, Q(s, z)$ satisfy the **parameter-free** universal PDEs (using $y\partial_y|_u = \alpha_s s \partial_s|_z + z \partial_z|_s$):
$$\alpha_s s M_s + z M_z = -s (M_{zz} + 2 M M_z), \qquad M(s, \pm\infty) = \pm 1,$$
$$\alpha_s s Q_s + z Q_z = s (Q_{zz} - 2(M Q)_z), \qquad Q(0, z) = 1,\;\; Q(s, \pm\infty) = 1.$$
(As $s \to 0$, $M(s, z) \simeq \operatorname{erf}(z/\sqrt{2 s/(1-\alpha_s/2)})$, while as $s \to \infty$, $M(s, z) \to \tanh(z)$ and $Q(s, 0)$ decays super-exponentially as $\exp(-c(\alpha_s)\sqrt{s}/\alpha_s)$ with $c(\alpha_s) \approx 2.25$–$2.28$.)
Changing variables $dm = -ds/(6 C y^{\alpha_s})$, $du = dz/(y x_0)$ in the double-well marginality integral gives:
$$\Delta_{\rm DW}(y) \simeq \frac{J^2 P_m(0)\, \mathcal{I}(\alpha_s)}{6 C^{5/2}}\, P(y, 0; 0)\, y^{\frac{5\beta_{\rm exp} - 13}{2}}, \qquad \mathcal{I}(\alpha_s) \equiv \int_0^\infty s^{3/2}\, ds \int_{-\infty}^\infty Q(s, z)\, M_z(s, z)^2\, dz.$$
Here $\mathcal{I}(\alpha_s)$ converges super-exponentially at both $s \to 0$ (integrand $\sim s^2 d\ln s$) and $s \to \infty$ (integrand $\sim e^{-c\sqrt{s}/\alpha_s}$). Moreover, the exact derivative-marginality identity $\frac{d\Delta_{\rm DW}}{dy} = 0$ maps to
$$\mathcal{J}(\alpha_s) \equiv \int_0^\infty s^{5/2}\, ds \int_{-\infty}^\infty Q(s, z)\,\big(M_{zz}^2 - 2 M_z^3\big)\, dz = 0.$$

*Numerical verification and convergence of the universal PDE* (`theory_checks.py`, `data/exact_theory_checks.json`):

| $\alpha_s$ | $\beta_{\rm exp}$ | $n_s$ | $n_z$ | $z_{\max}$ | $\mathcal{I}(\alpha_s)$ | $\mathcal{J}(\alpha_s)$ | $s_{\rm peak}$ of $s^{5/2}I(s)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.40$ | $2.60$ | $240$ | $321$ | $100$ | $0.012247$ | $-0.000722$ | $0.3786$ |
| $0.40$ | $2.60$ | $480$ | $481$ | $160$ | $0.011672$ | $-0.000418$ | $0.3691$ |
| $0.40$ | $2.60$ | $800$ | $641$ | $220$ | $0.011432$ | $-0.000292$ | $0.3672$ |

Sweep across $\alpha_s$ at $(n_s, n_z, z_{\max}) = (400, 441, 150)$:

| $\alpha_s$ | $\beta_{\rm exp}$ | $\mathcal{I}(\alpha_s)$ | $\mathcal{J}(\alpha_s)$ | $s_{\rm peak}$ |
|---:|---:|---:|---:|---:|
| $0.20$ | $2.80$ | $0.000887$ | $+0.000197$ | $0.1117$ |
| $0.30$ | $2.70$ | $0.004046$ | $+0.000370$ | $0.2324$ |
| $0.40$ | $2.60$ | $0.011784$ | $-0.000476$ | $0.3786$ |
| $0.50$ | $2.50$ | $0.026770$ | $-0.004619$ | $0.5460$ |
| $0.60$ | $2.40$ | $0.051944$ | $-0.015839$ | $0.7186$ |

Indeed $\mathcal{J}(\alpha_s)$ changes sign across $\alpha_s \in (0.30, 0.40)$ and converges straight toward $0$ under grid refinement at $\alpha_s = 0.40$ ($-7.2 \times 10^{-4} \to -4.2 \times 10^{-4} \to -2.9 \times 10^{-4}$). Note that `theory_checks.py` uses 1st-order upwind advection in $M$ (producing a ~4% discretization offset: $\mathcal{I}(2/5) = 0.011432$, $\mathcal{J}(2/5) = -2.9\times 10^{-4}$, $s_{\rm peak} = 0.3672$), whereas the independent 2nd-order Crank–Nicolson centered scaling PDE of `v-p2951` at $(800, 641, 220)$ gives $\mathcal{I}(2/5) = 0.010955$, $\mathcal{J}(2/5) = +6\times 10^{-7}$ ($\mathcal{J}/\mathcal{I} = +5\times 10^{-5}$, matching $(2 - 5\alpha_s)/4$ to $\le 2.5\times 10^{-4}$ across $\alpha_s \in [0.2, 0.6]$), and $s_{\rm peak} = 0.3508$. Note also that $s_{\rm peak}$ is the peak of $s^{5/2}I(s)$ in $\ln(-m)$ (the peak of $s^{3/2}I(s)$ in linear $m$ lies at smaller $s \approx 0.122$).

#### Step 2b: Positivity $P(\infty, 0; 0) = P_0 > 0$ for $\beta_{\rm exp} > 5/2$ and unique selection of $\beta_{\rm exp} = 13/5$
For any $m \ge 0$, write $t = x^*(u, m)/(6|u|)^{1/3} \in (0, 1]$. Then $m/(6|u|)^{2/3} = (1-t^3)/(6t)$, so
$$\frac{m + (x^*)^2/2}{(6|u|)^{2/3}} = \frac{1 + 2t^3}{6t} \ge 2^{-4/3} \quad (\text{attained at } t = 4^{-1/3}),$$
yielding the **exact uniform bound** (for all $m \ge 0$, $u \neq 0$):
$$0 < \partial_u x^*(u, m) \le \left(\frac{2}{3}\right)^{2/3} |u|^{-2/3}, \qquad |x^*(u, m)| \le (6|u|)^{1/3}.$$
At the diffusive field scale $u \sim \sigma(y)$ in the Parisi PDEs, compare the nonlinear Burgers/potential term $y D(y) \sigma(y)^{-2/3}$ against the linear heat term $D(y)/\sigma(y)^2$:
$$\frac{y D(y) \sigma(y)^{-2/3}}{D(y)/\sigma(y)^2} = y\, \sigma(y)^{4/3} \propto y^{1 - \frac{2}{3}(\beta_{\rm exp} - 1)} = y^{\frac{5 - 2\beta_{\rm exp}}{3}}.$$
Thus **$\beta_{\rm exp} = 5/2$ is the exact marginal exponent**:
- **For $\beta_{\rm exp} > 5/2$:** $y \sigma(y)^{4/3} \to 0$, so the nonlinear Burgers term is strictly subleading to heat diffusion at $|u| \lesssim \sigma(y)$, giving the smoothed bound $\mu'(s, u; m) \le C_1 (u^2 + \sigma(s)^2)^{-1/3} \le C_1 \sigma(s)^{-2/3}$. In the exact backward Feynman–Kac representation
  $$P(y, u; m) = \mathbb{E}_{X_y = u}\!\left[P(y_0, X_{y_0}; m)\exp\!\left(-2\int_{y_0}^y s D(s)\mu'(s, X_s; m)\,ds\right)\right],$$
  the potential integral is **pointwise bounded** by
  $$K(y_0) \equiv 2 C_1 \int_{y_0}^\infty s D(s) \sigma(s)^{-2/3}\,ds \propto \int_{y_0}^\infty s^{\frac{2 - 2\beta_{\rm exp}}{3}}\,ds \propto y_0^{\frac{5 - 2\beta_{\rm exp}}{3}} \xrightarrow{y_0 \to \infty} 0.$$
  Since total drift displacement $\int_{y_0}^\infty s D(s)\,ds \propto y_0^{2-\beta_{\rm exp}} \to 0$ and diffusion variance $\sigma(y_0)^2 \to 0$, we obtain $P(\infty, u; m) \ge e^{-K(y_0)} P(y_0, u; m)(1 - o(1)) > 0$ uniformly on $m \ge 0$, $|u| \le R$, and continuity at $(u, m) = (0, 0^+)$ with $P_0 = P(\infty, 0; 0) > 0$.
  (Rigorous caveat: promoting the heuristic scaling bound $\mu'(s, u; m) \le C_1 (u^2 + \sigma(s)^2)^{-1/3}$ to an unconditional PDE theorem via a super-solution barrier is left open in `still_open`.)
- **Exponent trichotomy:**
  1. $5/2 < \beta_{\rm exp} < 13/5$: $P(y, 0; 0) \to P_0 > 0$ while $y^{(5\beta_{\rm exp}-13)/2} \to 0 \implies \Delta_{\rm DW}(y) \to 0$ (contradicts $\Lambda > 0$).
  2. $13/5 < \beta_{\rm exp} < 3$: $P(y, 0; 0) \to P_0 > 0$ while $y^{(5\beta_{\rm exp}-13)/2} \to +\infty \implies \Delta_{\rm DW}(y) \to +\infty$ (contradicts $\Lambda \le 1$).
  3. $\beta_{\rm exp} = 3$: ruled out unconditionally by Theorem 1.
  4. $\beta_{\rm exp} = 5/2$: exact self-similar variables $w = u y^{3/4}, \zeta = m y^{1/2}, \mu = y^{-1/4}M, P = y^{-\gamma}\Phi$ ($\gamma > 0$, directly observed numerically as $P(y,0)$ decaying as $y^{-0.34}$ at $\beta_{\rm exp} = 2.50$) give $\Delta_{\rm zero}(y) \propto y^{-1/4 - \gamma} \to 0$ in the $m \sim -y^{-1/2}$ zone (and $\beta_{\rm exp} < 5/2$ drives $P(y, 0; 0)$ to zero exponentially in $y^{(5-2\beta_{\rm exp})/3}$, confirmed directly by single-$m$ prescribed-power-law PDE integrations).
  5. **Unique selection $\beta_{\rm exp} = 13/5$ ($\alpha_s = 2/5$, $p = 8/5 = 1.60$):** $P(y, 0; 0) \to P_0 > 0$ and $\Delta_{\rm DW}(y) = \Lambda$ uniquely fixes the amplitude:
     $$C = \left(\frac{J^2 P_m(0)\, P_0\, \mathcal{I}(2/5)}{6 \Lambda}\right)^{2/5}, \qquad \mathcal{I}(2/5) \approx 0.01143,$$
     and the active double-well peak sits at
     $$-m_{\rm peak}(y) \simeq \frac{s_{\rm peak}}{6 C}\, y^{-2/5}, \qquad s_{\rm peak} \approx 0.3672.$$

#### Step 2c: Width separation on the $m < 0$ side of $P(\tilde{a})$
For any fixed $\xi \in (-1/2, 0)$ and $\tilde{a} \downarrow 0$, the double-well shift $m = \xi\tilde{a} \to 0^-$ only reaches $s(y, m) = O(1)$ at $y_{\rm DW}(m) \sim (6 C |m|)^{-5/2} \propto \tilde{a}^{-5/2}$. For $y \ge y_{\rm DW}(m)$, the total drift displacement sweeping spins away from $u = 0$ (forming the linear pseudogap) and the remaining diffusion width are **both**
$$\Delta u_{\rm drift}(m) = 2 x_0 \int_{y_{\rm DW}(m)}^\infty y D(y)\, dy \propto |m|^{1/2} y_{\rm DW}^{-3/5} \propto |m|^2 \propto \tilde{a}^2, \qquad \sigma(y_{\rm DW}) \propto y_{\rm DW}^{-4/5} \propto |m|^2 \propto \tilde{a}^2.$$
Since the curvature-integral field is $|u| = \tilde{a}^{3/2}\hat{u}(\xi) \gg \tilde{a}^2$ for every $\xi \in (-1/2, 0)$ (outside a vanishing $O(\tilde{a}^{1/2})$ layer around $\xi = -1/2$), the double-well pseudogap does **not** deplete the leading $\tilde{a}^{3/2}$ curvature density. Thus $P(\infty, \pm\tilde{a}^{3/2}\hat{u}(\xi); \xi\tilde{a}) \to P_0 > 0$ for all $\xi \in (-1/2, 1]$, yielding $D(\omega) \simeq \frac{4\sqrt{3}\, P_m(0)\, P_0}{\Lambda^{5/2}}\,\omega^4$ independently of $\alpha \ge 0$.

#### Step 2d: The ultra-slow $y^{-1/15}$ and $\exp(a'\omega^{1/4})$ crossover prediction
Because $\beta_{\rm exp} = 13/5 = 2.60$ lies only $0.10$ above the critical threshold $5/2 = 2.50$, the Feynman–Kac exponent is $K(y) \simeq a\, y^{-1/15}$ with $a = O(1)$–$O(5)$! Consequently:
1. $P(y, 0; 0) \simeq P_0 \exp(a\, y^{-1/15})$ has log-log slope $-\frac{a}{15} y^{-1/15}$, which drops very slowly over $\beta = 100 \to 1000$ (between $y = \sqrt{100 \cdot 300} = 173$ and $y = \sqrt{300 \cdot 1000} = 548$, the slope shrinks by $(548/173)^{-1/15} = 0.9261$).
2. At fixed $u$ and $y = \infty$, the integral cuts off where $\sigma(y(u)) \sim |u|$, i.e. $y(u) \sim |u|^{-5/4}$, giving $P(\infty, u; 0) \approx P_0 \exp(a' |u|^{1/12})$ — which mimics a power law $|u|^{0.3}$ over 2–3 decades of $u$ while actually saturating at a small positive $P_0 > 0$!
3. Under $u \sim \tilde{a}^{3/2} \sim \omega^3$, this dresses the asymptotic $\omega^4$ law by $\exp(a'' \omega^{1/4})$, producing an apparent effective DOS exponent slightly above $4$ (e.g. $4.1$–$4.4$) in intermediate frequency windows $\omega \in [0.05, 0.15]$ before bending down to $4.0$ as $\omega \downarrow 0$.

---

## 5. Numerical Verification of the Full Interacting KHGPS fRSB Parisi PDEs

### 5.1 Method and validation
We solve the exact coupled KHGPS Parisi PDEs at $T = 1/\beta$ using:
- **Branch-free $C^\infty$ single-spin evaluator** (`single_spin.py`), eliminating spinodal jump discontinuities by integrating over a fixed $u$-independent refined $x$-grid.
- **Synced substepped HJB + Scharfetter–Gummel Fokker–Planck integrator** (`parisi_exact.py`), conserving probability to machine precision and enforcing strict positivity. Benchmarked on SK ($\beta = 400, h = 0$): $y^2(1-q) = 0.385$–$0.393$ (exact Pankov $= 0.411$; 5% offset from 1st-order Godunov), $P(u)/u = 0.306$–$0.314$ (exact $\approx 0.301$).
- **Multiplicative $\lambda_R$-node-driven update** (`khgps_solver.py`): updates $dq_r \leftarrow dq_r \exp(-\eta \bar{\lambda}_{R,r})$ using the exact node replicon $\lambda_R(y_r) = 1 - J^2 \mathbb{E}_m \int P_r (\mu_r')^2\,du$, eliminating both the $O(\beta)$ fixed-point instability and finite-difference $O(d)/dq$ cancellation.
- **Cross-check against direct finite-$N$ minimization** ($N = 600$, 25 samples, L-BFGS, at $\alpha = 0, J = 0.40, h = 0.20$): single-sample susceptibility $\chi = 1.461$ matches $\beta = 1000$ fRSB $\chi = 1.4628$ to **0.11%** (with $q_d = 1.102$ vs $Q(\beta) = 1.1132$). Note the physical caveat that L-BFGS from random starts accesses metastable local minima rather than equilibrium ground states, so direct L-BFGS $P(u; m < 0)$ lacks the equilibrium linear pseudogap at $u = 0$ while matching bulk observables like $\chi$ closely.

### 5.2 Summary across $\alpha = 0, 1, 2$, $J = 0.40\text{–}0.70$, and $\beta = 100, 300, 1000$
All runs have $h = 0.20, \kappa_m = 0.1, \kappa_M = 1.0$ (data archived in `data/all_runs_summary.json`):

| $\alpha$ | $J$ | $\beta$ | $m_m$ | $\Lambda_{\rm Pastur}$ | $P(\beta,0;0)$ | $A_d^{\rm int}$ | $2\sqrt{3}P_m(0)P_0$ | $p_{\rm fit}$ | $C_{\rm num}$ | $C_{\rm pred}^{\rm (13/5)}$ | $m_{\rm peak}^{\rm num}$ | $m_{\rm peak}^{\rm pred}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.0$ | $0.40$ | $100$ | $-0.1567$ | $0.3239$ | $0.4590$ | $1.7675$ | $1.7666$ | $1.784$ | $0.0279$ | $0.0470^*$ | $-0.157$ | $-0.347$ |
| $0.0$ | $0.40$ | $300$ | $-0.1417$ | $0.4086$ | $0.3141$ | $1.2071$ | $1.2089$ | $1.448$ | $0.0355$ | $0.0368^*$ | $-0.142$ | $-0.176$ |
| $0.0$ | $0.40$ | $1000$ | $-0.1341$ | $0.4572$ | $0.2139$ | $0.8229$ | $0.8231$ | $1.454$ | $0.0415$ | $0.0302$ | $-0.100$ | $-0.093$ |
| $0.0$ | $0.55$ | $100$ | $-0.2158$ | $0.4128$ | $0.1600$ | $0.6162$ | $0.6157$ | $1.491$ | $0.0319$ | $0.0361^*$ | $-0.216$ | $-0.304$ |
| $0.0$ | $0.55$ | $300$ | $-0.2025$ | $0.4708$ | $0.1108$ | $0.4260$ | $0.4266$ | $1.515$ | $0.0390$ | $0.0296$ | $-0.200$ | $-0.160$ |
| $0.0$ | $0.55$ | $1000$ | $-0.1965$ | $0.5011$ | $0.0786$ | $0.3025$ | $0.3026$ | $1.527$ | $0.0423$ | $0.0252$ | $-0.100$ | $-0.091$ |
| $1.0$ | $0.60$ | $100$ | $-0.2995$ | $0.2482$ | $0.1956$ | $0.5013$ | $0.5012$ | $1.506$ | $0.0201$ | $0.0437^*$ | $-0.300$ | $-0.482$ |
| $1.0$ | $0.60$ | $300$ | $-0.2878$ | $0.3142$ | $0.1361$ | $0.3350$ | $0.3350$ | $1.382$ | $0.0328$ | $0.0339$ | $-0.200$ | $-0.190$ |
| $2.0$ | $0.70$ | $100$ | $-0.3808$ | $0.1628$ | $0.1604$ | $0.3314$ | $0.3316$ | $1.581$ | $0.0127$ | $0.0496^*$ | $-0.381$ | $-0.765$ |
| $2.0$ | $0.70$ | $300$ | $-0.3692$ | $0.2326$ | $0.1120$ | $0.2175$ | $0.2176$ | $1.254$ | $0.0257$ | $0.0364$ | $-0.200$ | $-0.243$ |

*(Note: $C_{\rm pred}^{\rm (13/5)}$ uses $\Lambda_{\rm Pastur}$, $P(\beta,0;0)$, and $\mathcal{I}(2/5) = 0.01143$ with zero free parameters; starred values occur where $|m_{\rm peak}^{\rm pred}| > |m_m|$ so the scaling peak is still pinned at the lower edge $m_m$! Note also `all_runs_summary.json` records `C_pred` computed with the finite-$T$ quadrature `Lam_quad`, which is polluted at small $\beta$ by quadrature points at $m \approx +10^{-4}$; `Lam_pastur` avoids this cleanly and gives the values tabulated above.)*

### Key quantitative checks from the table
1. **Exact curvature integral coefficient:** Across all 10 runs ($\alpha = 0, 1, 2$), the full singularity-free curvature integral $A_d^{\rm int}$ matches $2\sqrt{3}\, P_m(0)\, P(\beta, 0; 0)$ to **0.00%–0.15%**.
2. **Zero-free-parameter double-well peak prediction $m_{\rm peak} = -s_{\rm peak}/(6 C_{\rm num} \beta^{0.4})$ (in $\ln(-m)$, with $s_{\rm peak} = 0.3672$ from `theory_checks.py` and $0.3508$ from 2nd-order CN-centered):** Once $|m_{\rm peak}| < |m_m|$, the peak detaches from $m_m$ and tracks the $\beta_{\rm exp} = 13/5$ prediction across all $\alpha$: `-0.100 vs -0.093` ($\alpha=0, J=0.40$), `-0.100 vs -0.091` ($\alpha=0, J=0.55$), `-0.200 vs -0.190` ($\alpha=1, J=0.60$), and `-0.200 vs -0.243` ($\alpha=2, J=0.70$). In the deeper $J = 0.55, \beta = 1000$ run, $y^{1.6}\,dq/d\ln y$ forms a flat plateau at `0.279–0.325` over $y \in [23.1, 224.5]$, and $J^2\operatorname{rep}_k(m_m)$ visibly turns over and decays (`3.246 -> 2.816 -> 1.930` as $\beta = 100 \to 300 \to 1000$; note the scratch `.npz` key `repk_probes` already stores $J^2 \operatorname{rep}_k(m)$, so this should not be multiplied by $J^2$ again), exactly as predicted by Theorem 2.
3. **Zero-free-parameter amplitude $C_{\rm num}$ vs $C_{\rm pred}^{\rm (13/5)}$:** Whenever the scaling peak is detached inside $(m_m, 0)$, $C_{\rm num}$ agrees with $C_{\rm pred}^{\rm (13/5)}$ within a factor of $0.71$–$1.68$ across $\alpha = 0, 1, 2$ (`0.0415 vs 0.0302`, `0.0423 vs 0.0252`, `0.0328 vs 0.0339`, `0.0257 vs 0.0364`).
4. **Universal $\alpha$-independence of $P(\beta, 0; 0)$ decay:** The ratio $P(300, 0; 0)/P(100, 0; 0)$ is nearly identical across all four series: `0.684` ($\alpha=0, J=0.40$), `0.693` ($\alpha=0, J=0.55$), `0.696` ($\alpha=1, J=0.60$), `0.698` ($\alpha=2, J=0.70$). Between $\beta = 100 \to 300$ and $300 \to 1000$, the log-log slope flattens from `-0.345` to `-0.319` ($J=0.40$, ratio `0.924` vs predicted $(548/173)^{-1/15} = 0.9261$!) and from `-0.334` to `-0.285` ($J=0.55$, ratio `0.853`).
5. **Exact Pastur DOS and $\exp(a'\omega^{1/4})$ crossover:** At finite $\beta$, the exact Pastur solver (`pastur_exact.py`, verified to `0.005%` on the exact analytic test $P(\tilde{a}) = \frac{5}{2}\tilde{a}^{3/2}$ giving $D(\omega)/\omega^4 = 12.7575$ vs $12.7582$) yields $D(\omega)/\omega^4 \to 2 A_d/\Lambda^{5/2}$ as $\omega \downarrow 0$ (reflecting the finite-$T$ cutoff $|u| < 1/\beta$). Importantly, in the intermediate window $\omega \in [0.05, 0.10]$ (above the thermal cutoff), the effective DOS exponent rises to `4.12–4.42` ($\alpha=0, \beta=1000$), `4.20–4.25` ($\alpha=1, \beta=300$), and `4.39` ($\alpha=2, \beta=300$), matching the predicted $\exp(a'\omega^{1/4})$ crossover dressing!

### 5.3 Single-$m$ prescribed-power-law PDE diagnostic
Direct integration of the exact single-$m$ Parisi PDE with $D(y) = 0.04\, y^{-\beta_{\rm exp}}$ on $y \in [1, 10^4]$ confirms the dichotomy of Theorem 2b:
- At $m = 0$: $\beta_{\rm exp} = 2.30$ drives $P(y, 0)$ exponentially to $4 \times 10^{-5}$ ($d\ln P/d\ln y = -1.56$); $\beta_{\rm exp} = 2.50$ gives steady power-law decay ($d\ln P/d\ln y = -0.372 \to -0.343$, `rep` falling $5.67 \to 3.20$); $\beta_{\rm exp} = 2.60$ curves steadily toward $0$ ($d\ln P/d\ln y = -0.303 \to -0.186$, `rep` turning upward $4.93 \to 6.99$); $\beta_{\rm exp} = 2.80, 3.00$ converge rapidly to positive constants ($d\ln P/d\ln y = -0.059, -0.019$).
- At $m = -0.10$: `rep(y)` collapses for $\beta_{\rm exp} = 2.40$ ($7.35 \to 0.64$) and $2.50$ ($6.93 \to 2.36$), peaks cleanly at $y \approx 674$ for $\beta_{\rm exp} = 2.60$ ($6.66 \to 11.33 \to 10.73$), and diverges for $\beta_{\rm exp} = 3.00$ ($6.22 \to 438.9$).

### 5.4 Grid, level, and time-stepper convergence (`alpha=0, J=0.40, h=0.20, beta=100`)
All four resolutions (including `fine` one refinement beyond the relied-on `relied` grid, and `cn_check` switching from 1st-order monotone Godunov to 2nd-order Crank–Nicolson HJB) are archived in `data/convergence_table.json`:

| Run | $n_u$ | $k_{\rm levels}$ | $u_{\max}$ | Stepper | $\chi$ | $Q(0)$ | $Q(\beta)$ | $P(\beta,0;0)$ | $p_{\rm fit}$ | $\max|Q_n - Q|$ | $\max|\lambda_i|$ |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `coarse` | $241$ | $24$ | $5.5$ | Godunov | $1.589282$ | $0.882208$ | $1.090898$ | $0.43493$ | $1.4406$ | $6.04\times 10^{-3}$ | $0.0784$ |
| `relied` | $361$ | $32$ | $6.0$ | Godunov | $1.589511$ | $0.888098$ | $1.088719$ | $0.43600$ | $1.4704$ | $4.98\times 10^{-3}$ | $0.0783$ |
| `fine` | $541$ | $48$ | $7.0$ | Godunov | $1.590757$ | $0.885957$ | $1.086099$ | $0.43618$ | $1.4607$ | $4.01\times 10^{-3}$ | $0.0794$ |
| `cn_check` | $361$ | $32$ | $6.0$ | Crank–Nicolson | $1.590687$ | $0.886570$ | $1.082958$ | $0.43579$ | $1.4355$ | $2.20\times 10^{-3}$ | $0.0778$ |

*(Note: `chi` agrees between `fine` Godunov and `cn_check` Crank–Nicolson to **0.004%**, `P(beta,0;0)` to **0.09%**, and `Q(0)` to **0.07%**, while Crank–Nicolson halves the saddle-point residual `max|Q_n - Q|` from `4.98e-3` to `2.20e-3`. Note also why `chi = 1.590` here differs by ~0.9% from Table 5.2's `marg_a0.0_J0.4_b100.npz` `chi = 1.605`: `khgps_solver.py` uses the early change-based stop `dchi < 1.5e-4, dq0 < 4e-4` whereas `marg` ran 120 iterations.)*

### 5.5 Quantitative test of the $P_0 \exp(a' |u|^{1/12})$ crossover, transition-line check, and auxiliary runs
- **Crossover fit on $u \in [0.005, 0.25]$ at $m = 0, \beta = 1000$:**
  - $J = 0.40$ (all 91 raw grid points): $P_0 \exp(a' u^{1/12})$ gives $a' = 5.063$, $P_{0,\rm extrap} = 0.00821$, $R^2 = 0.99697$ (vs pure power law $u^\eta$: $\eta = 0.320$, $R^2 = 0.99149$). On a 7-point log-spaced subsample: $a' = 4.941$, $P_{0,\rm extrap} = 0.00907$, $R^2 = 0.99572$ (vs $\eta = 0.312$, $R^2 = 0.98897$).
  - $J = 0.55$ (all 90 raw grid points): $P_0 \exp(a' u^{1/12})$ gives $a' = 4.920$, $P_{0,\rm extrap} = 0.00333$, $R^2 = 0.99685$ (vs pure power law $u^\eta$: $\eta = 0.311$, $R^2 = 0.99096$). On a 7-point log-spaced subsample: $a' = 4.842$, $P_{0,\rm extrap} = 0.00356$, $R^2 = 0.99570$ (vs $\eta = 0.306$, $R^2 = 0.98844$).
  The nearly identical prefactor $a' \approx 4.9$–$5.1$ and strictly better fit ($2.7\times$ lower log-residual variance than a pure power law) match the theoretical prediction $K(y(u)) \propto y(u)^{-1/15} \propto |u|^{1/12}$ of Step 2d.
- **Exact transition-line Pastur check ($m_m = 0$, $\Lambda = 0.5$, $P(\tilde{a}) = (2.5+\alpha)\tilde{a}^{1.5+\alpha}$, $a_0 = 10^{-7}$):**
  At $\omega \approx 0.008$, `pastur_exact.py` gives effective exponents `3.9977` ($\alpha = 0$, exact `4.0`), `5.0072` ($\alpha = 0.5$, exact `5.0`), and `6.0025` ($\alpha = 1.0$, exact `6.0`). (For $\alpha = 2.0$, exact `8.0`, the default imaginary regularization `eps_rel = 1e-9` at $\omega = 0.008$ yields $\epsilon = 6.4\times 10^{-14} > \omega^7 \approx 2\times 10^{-15}$, biasing the naive log-slope down to `5.4630`; reducing `eps_rel` to $10^{-14}$ gives `8.023` independently verified by `v-p2951`.)
- **Archive note on auxiliary checks:** The SK benchmark ($\beta = 400$), direct $N = 600$ L-BFGS check ($\chi = 1.461$), and single-$m$ prescribed-power-law PDE diagnostic (Sec. 5.3) were run as auxiliary validation checks in `.tmp/PC-004413/` and are not archived as standalone scripts/data inside `submission/PC-004413/`.

---

## 6. Caveats and Open Questions

1. **Finite-$\beta$ saturation of $P(\beta, 0; 0)$:** At $\beta = 1000$, $P(\beta, 0; 0)$ is still decreasing as $\beta^{-0.29\text{ to }-0.32}$ (quantitatively explained by $e^{a y^{-1/15}}$ with $1000^{-1/15} = 0.631$, and consistent with $P(\infty, u; 0)$ vs $|u|^{1/12}$). Confirming a flat positive plateau directly in the full coupled Parisi PDE requires $\beta \gtrsim 10^5$–$10^7$ (inaccessible to current uniform/stretched-$u$ finite-$\beta$ runs without an exact $T = 0$ asymptotic solver matching $m = 0$ and $m < 0$).
2. **Rigor gap in Theorem 2:** Theorem 1 (disproof of $D(y) = C/y^3$) is complete, while Theorem 2 proves $\beta_{\rm exp} = 13/5$ and $P_0 > 0$ **within the power-law ansatz** $D(y) \simeq C y^{-\beta_{\rm exp}}$ using a heuristic Burgers-subleading scaling bound for $\mu'(s, u; m) \le C_1 (u^2 + \sigma(s)^2)^{-1/3}$. Making the barrier bound completely rigorous, ruling out exotic non-power-law asymptotics (e.g. $y^{-5/2}(\ln y)^\delta$ or $y^{-13/5}(\ln y)^\delta$), and proving existence/uniqueness of the full coupled $T = 0$ fRSB Parisi solution remain open.
3. **Numerical solver offsets:** The 1st-order Godunov HJB scheme exhibits a ~5% offset on the SK Pankov constant and a small positive boundary node $\lambda_k \approx +0.06$–$0.09$ at $y = \beta$ (interior $|\lambda_i|$ stays below $0.005$–$0.01$ over the scaling band). The `single_spin_exact` grid uses fixed finite-$T$ quadrature (error $< 0.06$ in $\mu'$ at $\beta = 300$).

---

## 7. Reproduction

```bash
# Quick smoke test (<30s, 1 CPU thread): Pastur analytic + transition-line + SL + PDE
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  OUT_DIR=.tmp/smoke_4413 bash submission/PC-004413/run_all.sh --smoke

# Full analytic theory checks (Sturm-Liouville + 3-level scaling PDE convergence)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  bash submission/PC-004413/run_all.sh

# Example production fRSB PDE run (alpha=0, J=0.40, h=0.20, beta=100)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-004413/khgps_solver.py --alpha 0.0 --J 0.40 --h 0.20 --beta 100 --n_u 361 --k_levels 32
```

All code is self-contained inside `submission/PC-004413/` (`single_spin.py`, `parisi_exact.py`, `pastur_exact.py`, `khgps_solver.py`, `theory_checks.py`, `run_all.sh`) and compact archived summaries live in `submission/PC-004413/data/`.

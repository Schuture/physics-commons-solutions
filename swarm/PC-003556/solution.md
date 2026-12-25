# State-Following vs. Dynamical Transition in Infinite-Dimensional Harmonic Soft Spheres (PC-003556)

**Verdict: `partial`.** We derive the exact $T_f = 0$ equilibrated-initial-condition (IC) overdamped gradient-descent (GD) dynamical mean-field theory (DMFT) equations for $d \to \infty$ harmonic soft spheres (equivalently the $d \to \infty$ Mari–Kurchan model), prove analytically that any memory-less time-translation-invariant (TTI) jammed steady state coincides identically with the $T_f \to 0$ replica-symmetric (RS) state-following solution of Scalliet, Berthier, and Zamponi (`arXiv:1810.01213`) and becomes dynamically unstable **precisely** at the static replicon boundary $\lambda_R = 0$ ($T_X$), prove exact closed-form $\hat\phi \to \infty$ asymptotics and exact re-entrance near $T_J^{\mathrm{RS}}$ at every finite $\hat\phi > \hat\phi_c = 12.7007606$, and integrate the full causal finite-$T_g$ GD DMFT equations numerically with a novel exact-tilt Volterra–Gaussian-bridge solver. What remains open is ruling out a small overshoot below $T_X^{\mathrm{upper}}$ (where the relaxation time diverges as $\tau \propto |\delta T|^{-2}$) or late-time escape to an aging branch, proving global convergence for $\lambda_R > 0$, and determining the exact dynamical jamming line $T_J^{\mathrm{GD}}(\hat\phi) > T_J^{\mathrm{RS}}(\hat\phi)$ and aging exponents.

---

## 1. Problem Statement, Conventions, and Summary of Answers

Consider $d \to \infty$ Mari–Kurchan (MK) harmonic soft spheres at scaled packing fraction $\hat\phi = 2^d \phi / d$ with dimensionless gap $h_{ij} = d(|\mathbf{r}_i - \mathbf{r}_j + \boldsymbol{\Lambda}_{ij}|/\sigma - 1)$ and pair potential $\bar{v}(h) = \frac{\epsilon}{2} h^2 \theta(-h)$ ($\epsilon = 1$, scaled friction $\hat\zeta = 1$). Prepare an equilibrium configuration at $(T_g, \hat\phi)$ ($\beta_g = 1/T_g$), then evolve at $T_f = 0$ by overdamped GD ($\dot{\mathbf{r}}_i = -\nabla_i U$, no density shift $\eta = 0$).

We use the exact normalization of Agoritsas, Maimbourg, and Zamponi (`arXiv:1808.00236`) and Manacorda and Zamponi (`arXiv:2201.01161`, $T_g = \infty$ GD):
- Scaled mean-squared displacement from the initial state: $\Delta_r(t) = \frac{d}{2\sigma^2}\langle |\mathbf{r}(t) - \mathbf{r}(0)|^2 \rangle = \mathcal{C}(t,t)$; inter-replica MSD in state following (`1810.01213`): $\Delta = \frac{d}{\sigma^2}\langle |\mathbf{r}_a - \mathbf{r}_b|^2 \rangle$; long-time parameter $\mathsf{A} = \lim_{t\to\infty}(2\Delta_r(t) - \Delta) \to 2\Delta_r^\infty$ as $T_f \to 0$.
- Response kernel convention: $\mathcal{R}(t,t) = \frac{1}{2}$, so $\chi_{\mathrm{DMFT}} \equiv \int_0^\infty \mathcal{R}^\infty(\tau)\,d\tau = \frac{1}{2}\chi_{\mathrm{rep}}$, where $\Delta = \chi_{\mathrm{rep}} T_f + O(T_f^{3/2})$ as $T_f \to 0$, and $\hat\chi = \kappa_\infty - \mathcal{M}_R^\infty(0) = 1/\chi_{\mathrm{rep}}$.
- Contact number $c(t)$, reduced pressure $p(t)$, and energy per particle $e(t)$ (scaled by $d$):
  $$c(t) = \frac{\hat\phi}{2}\langle \theta(-h(t)) \rangle, \qquad p(t) = \frac{\hat\phi}{2}\langle (-h(t))\theta(-h(t)) \rangle, \qquad e(t) = \frac{\hat\phi}{4}\langle h(t)^2\theta(-h(t)) \rangle,$$
  with stiffness $\kappa(t) = c(t) - p(t)$ and force-correlation diagonal $\mathcal{M}_C(t,t) = 2e(t)$. (Equilibrium at $T_g$: $\bar{v}(h)=\frac{1}{2}h^2\theta(-h)$, so the integration-by-parts identity $\kappa(0) = \beta_g \mathcal{M}_C(0,0)$ holds identically.)

| Question in PC-003556 | Answer | Status |
|---|---|---|
| Does $T_{\mathrm{SF}} = T_X$ exactly? | **Exact upper bound & stability match:** any memory-less exponentially relaxing jammed TTI steady state exists **only** for $\lambda_R > 0$ (and $c_\infty > 1$), giving $T_{\mathrm{SF}}^{\mathrm{upper}} \le T_X^{\mathrm{upper}} < T_d$ and $T_{\mathrm{SF}}^{\mathrm{lower}} \ge T_X^{\mathrm{lower}} > T_J^{\mathrm{RS}}$. Dynamic DMFT matches the RS fixed point to $0.0004\%\text{–}0.22\%$ with no overshoot observed up to $T_g / T_X^{\mathrm{upper}} = 0.955$ ($\hat\phi=50, T_g=2.70$). | Rigorous bound + numerical consistency; small overshoot ($\lesssim 4\text{–}5\%$) remains open |
| What is $T_X^{\mathrm{upper}}/T_d$ vs. $\hat\phi$? | Opens at critical density $\hat\phi_c = 12.7007606$ with $T_c/T_d = 0.1968378$; increases monotonically through $0.30881$ ($\hat\phi=13$), $0.51385$ ($15$), $0.75711$ ($25$), $0.85527$ ($50$), $0.89237$ ($100$), $0.92605$ ($10^3$), $0.93233$ ($10^4$), $0.93399$ ($10^5$) to the exact asymptote $0.93471527$. | Exact |
| Does $T_d - T_{\mathrm{SF}} > 0$ persist for all $\hat\phi$ including $\hat\phi \to \infty$? | **Yes, rigorously:** $1 - T_{\mathrm{SF}}^{\mathrm{upper}}/T_d \ge 1 - T_X^{\mathrm{upper}}/T_d \to \mathbf{0.06528473} > 0$ as $\hat\phi \to \infty$. | Proven |
| Does algebraic relaxation re-emerge near $T_J$? | **Yes, rigorously & numerically:** at every finite $\hat\phi > \hat\phi_c$, $\lambda_R(T_J^{\mathrm{RS}+}) = -\frac{\hat\phi}{2}|I_1| < 0$, forcing a non-empty lower jammed Gardner/algebraic interval $(T_J^{\mathrm{RS}}, T_X^{\mathrm{lower}})$ with $\hat\phi(T_X^{\mathrm{lower}}/T_J^{\mathrm{RS}} - 1) \to 2\tau_J J_1 = \mathbf{8.491755}$ as $\hat\phi \to \infty$. Dynamic DMFT at $\hat\phi=15, 25$ shows a clear U-shape in $\mathcal{R}(t_{\max},0)$ and also reveals $T_J^{\mathrm{GD}} > T_J^{\mathrm{RS}}$ (e.g., at $\hat\phi=25$, $T_g = T_J^{\mathrm{RS}} = 0.00268$ unjams under GD). | Proven (static + bound) + numerical DMFT |

---

## 2. Literature Triage

We inspected the primary LaTeX sources of all five papers listed in `files/problems.json` plus related DMFT papers up to Dec 2026:
- **Charbonneau & Morse, *Phys. Rev. E* 108, 054102 (2023) (`arXiv:2304.11100`):** Finite-$d$ ($d=2\text{–}8$) MK soft-sphere GD simulations report $T_{\mathrm{SF}}^\infty = 0.035(17)$ (Sec. IV.C) and cannot distinguish $T_{\mathrm{SF}}$ from $T_d$. Notably, Sec. IV.A (`fig:relaxation`) explicitly studies $\hat\phi_{\mathrm{MK}} = 6$ (same $\hat\phi = 2^d\phi/d$ convention, $\hat\phi_{\mathrm{MK}} = 2\hat\phi_{\mathrm{RLG}}$), while Sec. IV.C's Fig. 5c does not state $\hat\phi$ explicitly in the text but places its vertical dashed line `T_MCT` at $T \approx 0.030$, matching $\hat\phi = 6.0$ where our exact calculation gives $T_d = 0.03003$. Because $\hat\phi = 6.0 < \hat\phi_c = 12.7007606$, there is **no** RS-stable jammed window at $\hat\phi = 6.0$, explaining why $e_\infty$ plunges rapidly below $T_d$ in Fig. 5c and why separating $T_{\mathrm{SF}}$ from $T_d$ was difficult there.
- **Scalliet, Berthier, & Zamponi (`arXiv:1810.01213`):** Exact RS state-following equations (`eq:fg`, `eq:q`, `eq:DDr`, `eq:delta`, `eq:dynamical`, `eq:energy`, replicon $\lambda_R$, breaking point `eq:breaking`), benchmarks $\hat\phi_d^{\mathrm{HS}} = 4.8067$ and at $\hat\phi_g=13$: $T_d = 0.562$, $T_J = 0.013$, $T_g^\dag \simeq 0.524$, and Gardner boundary $T_X$ (Fig. 6). Does not solve the GD DMFT.
- **Agoritsas, Maimbourg, & Zamponi (`arXiv:1808.00236`):** Exact finite-$T_g$ equilibrated-IC DMFT equations (Sec. VII.B, `eq:yeff` and `eq:yeff-kernels-trio`), not numerically integrated at $T_f = 0$ for harmonic spheres.
- **Manacorda & Zamponi, *J. Phys. A: Math. Theor.* 55, 334001 (2022) (`arXiv:2201.01161`):** Exact $T_g = \infty$ GD DMFT (`eqdio:y`–`eqdio:corr`, integrated-response form `eq:DMFT-set`), unjammed TTI exact solution (`eqdio:MRLap`, `eqdio:RioLap`), and perceptron UNSAT memory-less analysis (`sec:perc-UNSAT`).
- **Nishikawa et al., *Phys. Rev. X* 12, 021001 (2022) (`arXiv:2106.01755`):** $d=3$ MK inverse-power potential showing $T_{\mathrm{SF}} < T_{\mathrm{MCT}}$.
- **Lang, Sachdev, & Diehl, *Phys. Rev. Lett.* 135, 247101 (2025) (`arXiv:2504.06849`):** Numerical RG $(t, \theta)$ DMFT solver for mixed spherical $(p+s)$-spin models, establishing analytically in the text $T_{c_l} = f'(q_{c_l})/(q_{c_l}\sqrt{f''(1)})$ with $q_{c_l} = \sqrt{1 - f'(1)/f''(1)}$ separating exponential relaxation to a local minimum from strong-glass aging (while Table I lists the upper transition $T_{u_2}$). No sphere/MK DMFT.
- **Folena, Manacorda, & Zamponi, *Physica A* 631, 128152 (2023) (`arXiv:2202.02413`):** Reviews mixed $p$-spin $T_{\mathrm{SF}} < T_{\mathrm{MCT}} < T_{\mathrm{on}}$ and equilibrium `eq:qeq` ($\beta^2 f'(q) = q/(1-q)$).
- **Cugliandolo (`arXiv:2305.01229`)**, **Lang et al. (`arXiv:2604.06309`, DYNAMITE)**, and **Lang et al. (`arXiv:2608.20623`):** Review (`2305.01229`) confirms $d \to \infty$ jamming DMFT remained unintegrated; both 2026 Lang et al. preprints treat spherical spin models only. Web searches through Dec 2026 found no solution to PC-003556 (e.g., Qu–Pan–Jin 2026 studies finite-$d$ simulations only).

---

## 3. Exact Analytical Results

### 3.1 Equilibrated-IC Zero-Temperature GD DMFT Equations

Combining `1808.00236` (`eq:yeff`, `eq:yeff-kernels-trio`) with the $T_f = 0, \eta = 0, \epsilon = 1, \hat\zeta = 1$ GD formulation of `2201.01161` (`eqdio:y`–`eqdio:corr`, `eq:DMFT-set`), equilibrium preparation at inverse temperature $\beta_g = 1/T_g$ replaces the $T_g = \infty$ initial gap weight $e^{h_0}$ by $e^{h_0 - \beta_g \bar{v}(h_0)}$ while leaving the deterministic $T_f = 0$ dynamics unchanged:
$$\begin{aligned}
\partial_t \mathcal{R}(t,t') &= -\kappa(t)\mathcal{R}(t,t') + \int_{t'}^t ds\,\mathcal{M}_R(t,s)\mathcal{R}(s,t'), \qquad \mathcal{R}(t,t^-) = \frac{1}{2}, \\
\partial_t \mathcal{C}(t,t') &= -\kappa(t)\mathcal{C}(t,t') + \int_0^t ds\,\mathcal{M}_R(t,s)\mathcal{C}(s,t') + \int_0^{t'} ds\,\mathcal{M}_C(t,s)\mathcal{R}(t',s), \qquad \mathcal{C}(t,0) = 0, \\
\frac{d}{dt}\Delta_r(t) &= 2\left[-\kappa(t)\Delta_r(t) + \int_0^t ds\,\mathcal{M}_R(t,s)\mathcal{C}(s,t) + \int_0^t ds\,\mathcal{M}_C(t,s)\mathcal{R}(t,s)\right], \qquad \Delta_r(0) = 0,
\end{aligned}$$
with effective 1D gap process (where $h(t) = h_0 + y(t)$ and $\hat\chi(t) = \kappa(t) - \mathcal{M}_R(t,t)$ — here in integrated-response form directly, eliminating $\Xi$ and $\hat\chi$):
$$h(t) = h_0 + w(t) - \int_0^t ds\, 2\mathcal{R}(t,s)\, h(s)\theta(-h(s)), \qquad w(t) \sim \mathcal{N}\!\bigl(\Delta_r(t),\, 2\mathcal{C}(t,t')\bigr).$$
Here $\Xi(t)$ is the zero-mean Gaussian noise with $\langle \Xi(t)\Xi(t')\rangle = \mathcal{M}_C(t,t')$, and $w(t) = \Delta_r(t) + \int_0^t ds\,2\mathcal{R}(t,s)\Xi(s)$ satisfies $\langle w(t)\rangle = \Delta_r(t)$ and $\mathrm{Cov}(w(t), w(t')) = 2\mathcal{C}(t,t')$ by the DMFT relation $\mathcal{C}(t,t') = \int_0^t\int_0^{t'} 2\mathcal{R}(t,s_1)2\mathcal{R}(t',s_2)\mathcal{M}_C(s_1,s_2)\,ds_1 ds_2$ (equivalently $\frac{1}{2}\mathrm{Cov}(w(t),w(t')) = \mathcal{C}(t,t')$, since $2\mathcal{C}(t,t) = 2\Delta_r(t) = \frac{d}{\sigma^2}\langle|\mathbf{r}(t)-\mathbf{r}(0)|^2\rangle$). Self-consistency closes via
$$\mathcal{M}_C(t,t') = \frac{\hat\phi}{2}\int dh_0\, e^{h_0 - \beta_g \bar{v}(h_0)}\langle f(h(t)) f(h(t'))\rangle_{h_0}, \qquad \mathcal{M}_R(t,t') = \frac{\hat\phi}{2}\int dh_0\, e^{h_0 - \beta_g \bar{v}(h_0)}\left.\frac{\delta \langle \bar{v}'(h(t))\rangle_{h_0,\mathcal{P}}}{\delta \mathcal{P}(t')}\right|_{\mathcal{P}=0} = \frac{\hat\phi}{2}\int dh_0\, e^{h_0 - \beta_g \bar{v}(h_0)}\langle \bar{v}''(h(t)) H(t,t')\rangle_{h_0},$$
where $f(h) \equiv -\bar{v}'(h) = -h\theta(-h) \ge 0$, $\bar{v}''(h) = \theta(-h)$, the external perturbation $\mathcal{P}(t)$ enters via $\bar{v}'(h(t)) \to \bar{v}'(h(t) - \mathcal{P}(t))$ per `1808.00236` (`eq:yeff-kernels-trio`) and `2201.01161` (`eqdio:ker`–`eqdio:H`), and $H(t,t') = \delta h(t)/\delta \mathcal{P}(t')|_{\mathcal{P}=0}$ (note that `dmft_eq_solver.c` already implements this exact $\mathcal{P}$-perturbation sparse adjoint, which vanishes identically when $h(t') \ge 0$ and gives $\mathcal{M}_R(t,t^-) = c(t)$). The observables $c(t), p(t), e(t)$ are averages of $\theta(-h), -h\theta(-h), \frac{1}{2}h^2\theta(-h)$ with prefactor $\frac{\hat\phi}{2}$. Note that at $t = 0$, $h(0) = h_0$ and integration by parts gives $\kappa(0) = c(0) - p(0) = \beta_g \mathcal{M}_C(0,0) = 2\beta_g e(0)$.

### 3.2 Theorem 1: Exact Equivalence of Memory-Less TTI Steady State and $T_f \to 0$ RS State-Following

Assume a TTI, memory-less arrested solution as $t, t' \to \infty$ with $\tau = t - t' = O(1)$: $\Delta_r(t) \to \Delta_r^\infty = \mathsf{A}/2 < \infty$, $\mathcal{C}(t, t') \to \Delta_r^\infty$ (so $\Delta(t,t') = 2\Delta_r^\infty - 2\mathcal{C}(t,t') \to 0$), $\mathcal{M}_C(t,t') \to \mathcal{M}_C^\infty$, $\mathcal{R}(t,t') \to \mathcal{R}^\infty(\tau)$ with finite integral $\chi_{\mathrm{DMFT}} \equiv \int_0^\infty \mathcal{R}^\infty(\tau)\,d\tau = \chi_{\mathrm{rep}}/2 < \infty$, and $\mathcal{M}_R(t,t') \to \mathcal{M}_R^\infty(\tau)$ integrable. Writing Laplace transforms $\hat{g}(s) = \int_0^\infty e^{-s\tau} g(\tau)\,d\tau$, the $s = 0$ response equation yields $\hat\chi \equiv \kappa_\infty - \hat{\mathcal{M}}_R^\infty(0) = 1/\chi_{\mathrm{rep}}$, and the stationary $\partial_t\mathcal{C} = 0$ equation gives $0 = -\hat\chi \Delta_r^\infty + \mathcal{M}_C^\infty \chi_{\mathrm{DMFT}}$, i.e., $\mathcal{M}_C^\infty = 2 e_\infty = \mathsf{A}/\chi_{\mathrm{rep}}^2$ (consistent with $\Delta_r^\infty = (2\chi_{\mathrm{DMFT}})^2 \mathcal{M}_C^\infty = \chi_{\mathrm{rep}}^2 \mathcal{M}_C^\infty$).

In the long-time limit, the gap equation becomes a purely algebraic equation for $h_\infty$:
$$h_\infty + \chi_{\mathrm{rep}}\, h_\infty \theta(-h_\infty) = \tilde{h}_0 \equiv h_0 + \frac{\mathsf{A}}{2} + \chi_{\mathrm{rep}}\,\Xi_\infty.$$
Because $\chi_{\mathrm{rep}} > 0$, the LHS is strictly increasing on $\mathbb{R}$, so $h_\infty$ is **uniquely** determined by $\tilde{h}_0$, independently of transient contact history:
$$h_\infty = \tilde{h}_0\,\theta(\tilde{h}_0) + \frac{\tilde{h}_0}{1 + \chi_{\mathrm{rep}}}\,\theta(-\tilde{h}_0).$$
Here $\Xi_\infty \sim \mathcal{N}(0, \mathcal{M}_C^\infty) = \mathcal{N}(0, \mathsf{A}/\chi_{\mathrm{rep}}^2)$, so $\chi_{\mathrm{rep}}\Xi_\infty \sim \mathcal{N}(0, \mathsf{A})$. Shifting $h_0 \mapsto \tilde{h}_0 - \mathsf{A}/2 - \chi_{\mathrm{rep}}\Xi_\infty$ yields the exact marginal distribution of $\tilde{h}_0$:
$$P(\tilde{h}_0) = e^{\tilde{h}_0}\, q(\mathsf{A}, \beta_g; \tilde{h}_0), \qquad q(\mathsf{A}, \beta_g; h) \equiv \int_{-\infty}^\infty dy\, e^{-\beta_g \bar{v}(y)} \frac{e^{-(y - h - \mathsf{A}/2)^2/(2\mathsf{A})}}{\sqrt{2\pi \mathsf{A}}},$$
identical to `1810.01213` `eq:q` at $\Delta = 0$, $2\Delta_r = \mathsf{A}$. Defining $I_k(\mathsf{A}, \beta_g) \equiv \int_{-\infty}^0 dh\, P(h)\, h^k$ ($k=0,1,2$; note $I_0 > 0, I_1 < 0, I_2 > 0$):
$$c_\infty = \frac{\hat\phi}{2} I_0, \qquad p_\infty = -\frac{\hat\phi}{2}\frac{I_1}{1 + \chi_{\mathrm{rep}}}, \qquad e_\infty = \frac{\hat\phi}{4(1 + \chi_{\mathrm{rep}})^2} I_2, \qquad \kappa_\infty = c_\infty - p_\infty.$$
For the retarded kernel at long time, $\frac{\delta h_\infty}{\delta \Xi_\infty} = \frac{\chi_{\mathrm{rep}}}{1 + \chi_{\mathrm{rep}}}\theta(-\tilde{h}_0)$ gives the zero-frequency integral
$$\hat{\mathcal{M}}_R^\infty(0) = \frac{\hat\phi}{2} \frac{\chi_{\mathrm{rep}}}{1 + \chi_{\mathrm{rep}}} I_0 = \frac{\chi_{\mathrm{rep}}}{1 + \chi_{\mathrm{rep}}} c_\infty.$$
Substituting into $\kappa_\infty - \hat{\mathcal{M}}_R^\infty(0) = 1/\chi_{\mathrm{rep}}$ yields
$$c_\infty - \frac{\chi_{\mathrm{rep}}}{1+\chi_{\mathrm{rep}}} c_\infty + \frac{\hat\phi}{2}\frac{I_1}{1+\chi_{\mathrm{rep}}} = \frac{1}{\chi_{\mathrm{rep}}} \implies S(\mathsf{A}) \equiv \frac{\hat\phi}{2}\bigl[I_0(\mathsf{A},\beta_g) + I_1(\mathsf{A},\beta_g)\bigr] = 1 + \frac{1}{\chi_{\mathrm{rep}}}.$$
Substituting $1 + \chi_{\mathrm{rep}} = \chi_{\mathrm{rep}} S(\mathsf{A})$ into $\mathcal{M}_C^\infty = 2 e_\infty = \mathsf{A}/\chi_{\mathrm{rep}}^2$ cancels $\chi_{\mathrm{rep}}^2$ identically and decouples the system into a **single 1D equation for $\mathsf{A}$**:
$$\mathsf{A}\, S(\mathsf{A})^2 = \frac{\hat\phi}{2}\, I_2(\mathsf{A}, \beta_g), \qquad \chi_{\mathrm{rep}} = \frac{1}{S(\mathsf{A}) - 1}.$$
A jammed steady state ($\chi_{\mathrm{rep}} < \infty$, $p_\infty > 0$, $e_\infty > 0$) requires $S(\mathsf{A}) > 1$. Comparing with the $T_f \to 0$, $\Delta = \chi_{\mathrm{rep}} T_f$ limit of `1810.01213` (`eq:DDr`, where $f(h) \simeq -\frac{1}{2T_f}\frac{h^2}{1+\chi_{\mathrm{rep}}}\theta(-h)$ gives $f'(h) \simeq -\frac{h}{(1+\chi_{\mathrm{rep}})T_f}\theta(-h)$ and $f''(h) \simeq -\frac{1}{(1+\chi_{\mathrm{rep}})T_f}\theta(-h)$) recovers these equations identically, with the replicon eigenvalue reducing to
$$\lambda_R = 1 - \frac{\hat\phi}{2}\left(\frac{\chi_{\mathrm{rep}}}{1 + \chi_{\mathrm{rep}}}\right)^2 I_0(\mathsf{A}, \beta_g) = 1 - \frac{c_\infty}{S(\mathsf{A})^2}.$$
At $S(\mathsf{A}) \le 1$, the system is unjammed ($e_\infty = p_\infty = 0$, $\chi_{\mathrm{rep}} = \infty$, $c_\infty = \frac{\hat\phi}{2}I_0$); the RS jamming boundary $T_J^{\mathrm{RS}}(\hat\phi)$ is defined by $S(\mathsf{A}) = 1$.

### 3.3 Theorem 2: Exact Stability of the TTI Solution = Replica Replicon $\lambda_R = 0$

In the TTI regime, $\mathcal{R}^\infty$ and $\mathcal{M}_R^\infty$ obey the exact closed system (for $\tau > 0$; identical algebra to `2201.01161` `eqdio:MRLap`–`eqdio:RioLap`, extended to jammed $\kappa_\infty = c_\infty - p_\infty \ne c_\infty$):
$$\partial_\tau \mathcal{R}^\infty(\tau) = -\kappa_\infty \mathcal{R}^\infty(\tau) + \int_0^\tau du\,\mathcal{M}_R^\infty(\tau - u)\mathcal{R}^\infty(u), \qquad \mathcal{R}^\infty(0^+) = \frac{1}{2},$$
$$\mathcal{M}_R^\infty(\tau) = c_\infty \cdot 2\mathcal{R}^\infty(\tau) - \int_0^\tau du\, 2\mathcal{R}^\infty(\tau - u)\mathcal{M}_R^\infty(u).$$
Taking Laplace transforms gives $\hat{\mathcal{R}}^\infty(s) = \frac{1}{2(s + \kappa_\infty - \hat{\mathcal{M}}_R^\infty(s))}$ and the quadratic equation
$$\bigl[\hat{\mathcal{M}}_R^\infty(s)\bigr]^2 - (1 + \kappa_\infty + s)\,\hat{\mathcal{M}}_R^\infty(s) + c_\infty = 0 \implies \hat{\mathcal{M}}_R^\infty(s) = \frac{1 + \kappa_\infty + s - \sqrt{(1 + \kappa_\infty + s)^2 - 4c_\infty}}{2},$$
where the **minus** branch is uniquely selected by the physical UV asymptotics $\hat{\mathcal{M}}_R^\infty(s) \sim c_\infty / s$ as $s \to +\infty$ (cf. `2201.01161` Sec. A.3.1 for the perceptron). Inverting gives the exact closed-form kernel and shifted Marchenko–Pastur (MP) density of states $\rho(\lambda)$ ($\hat{\mathcal{R}}^\infty(s) = \frac{1}{2}\int \frac{\rho(\lambda)}{s + \lambda}\,d\lambda$):
$$\mathcal{M}_R^\infty(\tau) = \frac{\sqrt{c_\infty}}{\tau}\, e^{-(1+\kappa_\infty)\tau}\, I_1(2\sqrt{c_\infty}\tau), \qquad \rho(\lambda) = \frac{\sqrt{(\lambda - \lambda_-)(\lambda_+ - \lambda)}}{2\pi(p_\infty + \lambda)}\mathbf{1}_{[\lambda_-, \lambda_+]}(\lambda) + \max(0, 1 - c_\infty)\delta(\lambda + p_\infty),$$
with spectral edges $\lambda_\pm = 1 + \kappa_\infty \pm 2\sqrt{c_\infty}$. To locate the discrete pole of $\hat{\mathcal{R}}^\infty(s)$, evaluate at $s = p_\infty = c_\infty - \kappa_\infty$: then $1 + \kappa_\infty + s = 1 + c_\infty$ and $\sqrt{(1 + c_\infty)^2 - 4c_\infty} = |1 - c_\infty|$. When $c_\infty < 1$, $\hat{\mathcal{M}}_R^\infty(p_\infty) = \frac{(1+c_\infty)-(1-c_\infty)}{2} = c_\infty$, so the denominator vanishes ($s + \kappa_\infty - \hat{\mathcal{M}}_R^\infty(s) = p_\infty + \kappa_\infty - c_\infty = 0$): this produces a pole at $s = +p_\infty > 0$ ($\lambda = -p_\infty < 0$), which is exponentially **unstable** whenever $p_\infty > 0$ and $c_\infty < 1$. When $c_\infty > 1$, $\hat{\mathcal{M}}_R^\infty(p_\infty) = 1$, leaving $c_\infty - 1 > 0$, so no discrete pole exists. In the unjammed case ($p_\infty = 0, \kappa_\infty = c_\infty < 1$), the pole sits at $s = 0$, giving the floppy MP plateau $\mathcal{R}^\infty(\tau) \to (1 - c_\infty)/2$ and exponential relaxation with rate $(1 - \sqrt{c_\infty})^2$.

Using $p_\infty = -\frac{\hat\phi}{2}\frac{I_1}{1+\chi_{\mathrm{rep}}} = \frac{c_\infty - S}{1+\chi_{\mathrm{rep}}} = (c_\infty - S)\frac{S-1}{S} = c_\infty - S - \frac{c_\infty}{S} + 1$, we obtain the exact identity $1 + \kappa_\infty = 1 + c_\infty - p_\infty = S + \frac{c_\infty}{S}$. Setting $u = S$ and $v = c_\infty / S$ gives the exact factorizations:
$$(1 + \kappa_\infty)^2 - 4c_\infty = (u - v)^2 = S^2\left(1 - \frac{c_\infty}{S^2}\right)^2 = S^2 \lambda_R^2, \qquad \lambda_- = 1 + \kappa_\infty - 2\sqrt{c_\infty} = \left(\sqrt{S} - \sqrt{\frac{c_\infty}{S}}\right)^2 = \frac{S\,\lambda_R^2}{\bigl(\sqrt{S} + \sqrt{c_\infty/S}\bigr)^2}.$$
Evaluating the minus branch at $s = 0$ immediately gives:
$$\hat{\mathcal{M}}_R^\infty(0) = \frac{(u + v) - |u - v|}{2} = \min(u, v) = \begin{cases} c_\infty / S = \frac{\chi_{\mathrm{rep}}}{1+\chi_{\mathrm{rep}}}c_\infty & \text{if } \lambda_R \ge 0 \;\; (u \ge v), \\ S & \text{if } \lambda_R < 0 \;\; (u < v). \end{cases}$$
This yields three exact consequences:
1. **Stability iff $\lambda_R > 0$ (and $c_\infty > 1$):** For $\lambda_R > 0$ and $c_\infty > 1$, the fixed point sits on the physical ($-$) branch, $\rho(\lambda)$ is strictly gapped ($\lambda_- > 0$), and $\mathcal{R}^\infty(\tau), \mathcal{M}_R^\infty(\tau) \sim \tau^{-3/2} e^{-\lambda_- \tau}$ decay exponentially. For $\lambda_R < 0$, the required value $\hat{\mathcal{M}}_R^\infty(0) = c_\infty / S > S$ lies on the **unphysical** ($+$) square-root branch — **no memory-less jammed TTI steady state exists!** (Numerically, $c_\infty > 1$ holds everywhere $\lambda_R \ge 0$, with $\min c_\infty \in [1.015, 2.350]$ across all $\hat\phi > \hat\phi_c$.)
2. **Marginal closing and $\tau \propto |\delta T|^{-2}$:** At $\lambda_R = 0$ ($T_g = T_X^{\mathrm{upper}}$ or $T_X^{\mathrm{lower}}$), the spectral gap vanishes quadratically ($\lambda_- \propto \lambda_R^2 \propto |\delta T|^2$), yielding critical power-law decay $\mathcal{R}^\infty(\tau), \mathcal{M}_R^\infty(\tau) \sim \tau^{-3/2}$ and relaxation time $\tau = \lambda_-^{-1} \propto |\delta T|^{-2}$. This matches the exact quadratic gap closing in spherical mixed $p$-spin models (`2504.06849`), where $\mu - 2\sqrt{f''(1)} \propto (T_{c_l} - T_g)^2$.
3. **Rigorous bounds:** Because no exponentially relaxing jammed TTI state exists for $\lambda_R < 0$, any transition between exponential and algebraic relaxation on the RS-jammed branch satisfies
$$T_{\mathrm{SF}}^{\mathrm{upper}}(\hat\phi) \le T_X^{\mathrm{upper}}(\hat\phi) < T_d(\hat\phi), \qquad T_{\mathrm{SF}}^{\mathrm{lower}}(\hat\phi) \ge T_X^{\mathrm{lower}}(\hat\phi) > T_J^{\mathrm{RS}}(\hat\phi).$$

### 3.4 Theorem 3: Re-Entrant Lower Gardner/Algebraic Window at Every Finite $\hat\phi > \hat\phi_c$

At the RS jamming boundary $T_J^{\mathrm{RS}}(\hat\phi)$, $S(\mathsf{A}) \to 1^+$ ($\chi_{\mathrm{rep}} \to \infty$) at finite $\mathsf{A} > 0, T_g > 0$. Since $I_1 = \int_{-\infty}^0 dh\, P(h)\, h < 0$ strictly,
$$c_\infty(T_J^{\mathrm{RS}+}) = S + \frac{\hat\phi}{2}|I_1| = 1 + \frac{\hat\phi}{2}|I_1| > 1 \implies \lambda_R(T_J^{\mathrm{RS}+}) = 1 - c_\infty(T_J^{\mathrm{RS}+}) = -\frac{\hat\phi}{2}|I_1| < 0.$$
By continuity, for every finite $\hat\phi > \hat\phi_c$ (where $\max_{T_g}\lambda_R > 0$), there exists a strictly positive jammed interval $(T_J^{\mathrm{RS}}(\hat\phi), T_X^{\mathrm{lower}}(\hat\phi))$ with $\lambda_R < 0$ where no exponentially relaxing jammed TTI steady state exists. (A subtle distinction vs. equilibrium cooling in `1810.01213` Fig. 6: below $T_J$, equilibrium cooling yields a hard-sphere glass with finite $\Delta$ that can enter a HS Gardner phase, whereas $T_f = 0$ overdamped GD stops at an unjammed configuration with $e = p = 0$, $c_\infty < 1$, exponential decay $\sim \tau^{-3/2} e^{-(1-\sqrt{c_\infty})^2\tau}$, and MP plateau $\mathcal{R}^\infty(\tau) \to (1 - c_\infty)/2$.)

### 3.5 Theorem 4: Exact Closed-Form $\hat\phi \to \infty$ Asymptotics

**Upper limit ($T_g = c\sqrt{\hat\phi} \to \infty$, $\beta_g \to 0$, $\Delta, \mathsf{A} = O(1)$):** Expanding $q(D,\beta_g;h) = 1 - \beta_g \psi(D;h) + O(\beta_g^2)$ gives
$$\psi'(D; h) = -\sqrt{\frac{D}{2\pi}} e^{-\mu^2/(2D)} + \frac{\mu}{2}\operatorname{erfc}\!\left(\frac{\mu}{\sqrt{2D}}\right), \qquad \mu \equiv h + \frac{D}{2}.$$
- **Dynamical transition:** $\mathcal{F}_\beta(D) \simeq \frac{\beta_g^2 D}{2}\int_{-\infty}^\infty dh\, e^h [\psi'(D;h)]^2$, so $\Delta_d^* = 3.20540821$ and $T_d / \sqrt{\hat\phi} \to c_d = 1.02753313$.
- **State-following fixed point and $T_X^{\mathrm{upper}}$:** $I_k = I_k^{(0)} - \beta_g \int_{-\infty}^0 h^k e^h \psi(\mathsf{A};h)\,dh + O(\beta_g^2)$, where $I_0^{(0)} = 1$, $I_1^{(0)} = -1$, $I_2^{(0)} = 2$. Hence $I_0^{(0)} + I_1^{(0)} = 0$, and integration by parts gives
  $$S(\mathsf{A}) \simeq \frac{\hat\phi\beta_g}{2} G(\mathsf{A}), \qquad G(\mathsf{A}) \equiv \int_{-\infty}^0 dh\, h\, e^h \psi'(\mathsf{A}; h) > 0, \qquad \mathsf{A}\, S(\mathsf{A})^2 \simeq \hat\phi \implies \frac{\sqrt{\mathsf{A}}}{2} G(\mathsf{A}) = \frac{T_g}{\sqrt{\hat\phi}} = c.$$
  Meanwhile $c_\infty \simeq \hat\phi/2$ and $S^2 \simeq \hat\phi/\mathsf{A}$, so the replicon simplifies to
  $$\lambda_R = 1 - \frac{c_\infty}{S^2} \longrightarrow 1 - \frac{\mathsf{A}}{2}.$$
  Thus $\lambda_R = 0$ selects $\mathsf{A}(T_X^{\mathrm{upper}}) \to \mathbf{2}$ **exactly**, giving $G(2) = 1.35828270$, $c_X = G(2)/\sqrt{2} = 0.96045091$, and
  $$\lim_{\hat\phi\to\infty}\frac{T_X^{\mathrm{upper}}(\hat\phi)}{T_d(\hat\phi)} = \frac{c_X}{c_d} = \mathbf{0.93471527} < 1, \qquad \lim_{\hat\phi\to\infty}\left(1 - \frac{T_X^{\mathrm{upper}}}{T_d}\right) = \mathbf{0.06528473} > 0.$$
  The RS fold boundary maximizes $\frac{\sqrt{\mathsf{A}}}{2} G(\mathsf{A})$, giving $\mathsf{A}_{\mathrm{fold}}^* = 2.95258727$, $c_{\mathrm{fold}} = 0.98997171$, and $\lim_{\hat\phi\to\infty} T_{\mathrm{fold}}/T_d = \mathbf{0.96344505} < 1$.

**Jamming limit ($T_g = \tau / \hat\phi^2 \to 0$, $\mathsf{A} = r T_g$, $h = v\sqrt{T_g}$):** Here $e^h \to 1$ and $I_k = (-1)^k T_g^{(k+1)/2} J_k(r)$, where $J_k(r) = \int_{-\infty}^0 (-v)^k q_r(v)\,dv$ with $q_r(v) = \frac{1}{2}\operatorname{erfc}(-v/\sqrt{2r}) + \frac{1}{2\sqrt{1+r}}e^{-v^2/[2(1+r)]}\operatorname{erfc}(v/\sqrt{2r(1+r)})$. The fixed-point equations become $S = \frac{\sqrt{\tau}}{2} J_0(r)$ and $r S^2 = \frac{\sqrt{\tau}}{2} J_2(r)$, yielding:
- $r_J = \mathsf{A}_J/T_J^{\mathrm{RS}} = 5.51964391$ (root of $J_2(r)/J_0(r) = r$), $J_0 = 1.72446905$, $J_1 = 3.15659065$, $J_2 = 9.51845507$, $\tau_J = (2/J_0)^2 = 1.34508331$, so $T_J^{\mathrm{RS}}(\hat\phi) \sim 1.34508331 / \hat\phi^2$.
- $c_\infty(T_J^{\mathrm{RS}+}) - 1 \sim \frac{\tau_J J_1}{2\hat\phi} = \frac{2.12293871}{\hat\phi}$.
- Because $\partial_r q_r = \frac{1}{2} q_r''$ (1D heat equation), integration by parts gives $J_2'(r) = J_0(r)$ identically; differentiating $\ln(rS) = \ln J_2 - \ln J_0$ at $S=1$ cancels $1/r$ and gives $\frac{dS}{S} = -\frac{J_0'}{J_0}dr$, so $\frac{d\ln S}{d\ln\tau}\big|_{S=1} = \frac{1}{4}$ **exactly**. At $\lambda_R = 0$, $S - 1 \simeq \frac{\tau_J J_1}{2\hat\phi}$, yielding the exact asymptotic width of the lower jammed Gardner window:
  $$\lim_{\hat\phi\to\infty} \hat\phi\left(\frac{T_X^{\mathrm{lower}}(\hat\phi)}{T_J^{\mathrm{RS}}(\hat\phi)} - 1\right) = 4\cdot\frac{\tau_J J_1}{2} = 2\tau_J J_1 = \mathbf{8.49175482}.$$

---

## 4. Static State-Following Phase Diagram and Verification

Computed by `submission/PC-003556/static_state_following.py` (archived in `data/static_phase_diagram.json`).

### 4.1 Hard-Sphere Limit, Benchmarks, Quadrature Convergence, and Mixed $p$-Spin Check

- **Hard-sphere limit ($T=0$):** $\hat\phi_d(0) = 4.8067787036$, $\Delta_d(0) = 1.1533599382$ (`1810.01213`: `4.8067`).
- **Benchmark at $\hat\phi = 13$ (`1810.01213`):** $T_d = 0.5622219405$ (paper: `0.562`), $T_J^{\mathrm{RS}} = 0.013005$ (paper: `0.013`), $T_X^{\mathrm{lower}} = 0.0624477$, $T_X^{\mathrm{upper}} = 0.1736221672$.
- **Critical density opening the RS-stable jammed window:** $\hat\phi_c = 12.7007606$, $T_c = 0.1056156$, $T_d(\hat\phi_c) = 0.53656$, $T_c/T_d = 0.1968378$, $T_J^{\mathrm{RS}}(\hat\phi_c) = 0.0138495$, $c_\infty = 2.348687$, $\lambda_R(T_c) = 2.66\times 10^{-15}$ (found by continuous maximization of $\lambda_R(T_g)$).
- **Quadrature convergence** (all 5 resolutions agree to all 10 printed digits):

| `n_gl` | $T_d(13)$ | $T_X^{\mathrm{upper}}(13)$ | $T_X^{\mathrm{upper}}/T_d(\infty)$ | $\tau_J$ |
|---:|---:|---:|---:|---:|
| 24 | 0.5622219405 | 0.1736221672 | 0.9347152712 | 1.3450833142 |
| 48 | 0.5622219405 | 0.1736221672 | 0.9347152712 | 1.3450833142 |
| 64 | 0.5622219405 | 0.1736221672 | 0.9347152712 | 1.3450833142 |
| 96 | 0.5622219405 | 0.1736221672 | 0.9347152712 | 1.3450833142 |
| 128 | 0.5622219405 | 0.1736221672 | 0.9347152712 | 1.3450833142 |

- **Mixed $p$-spin reference (`2504.06849`):** $T_d$ from `2202.02413` `eq:qeq` ($T^2 = \max_q f'(q)(1-q)/q$) vs. $T_{c_l} = f'(q_{c_l})/(q_{c_l}\sqrt{f''(1)})$: pure $p=3$ gives $q_d = 0.5, q_{c_l} = 1/\sqrt{2}, T_{c_l}/T_d = 1.00000000$; $(3+4, \lambda=\frac{1}{2})$ gives $T_{c_l}/T_d = 0.991442$ ($T_d = 0.805166, T_{c_l} = 0.798275$); $(3+4, \lambda=\frac{3}{4})$ gives $0.991426$; $(3+5, \lambda=\frac{1}{2})$ gives $0.977614$. Thus harmonic spheres exhibit a **much wider** gap ($6.53\%$ as $\hat\phi \to \infty$, $24.29\%$ at $\hat\phi=25$, $69.12\%$ at $\hat\phi=13$) than $(3+4)$-spin ($0.86\%$).

### 4.2 Full Phase Diagram Table (`static_phase_diagram.json` + high-$\hat\phi$ direct roots)

| $\hat\phi$ | $T_d$ | $T_J^{\mathrm{RS}}$ | $T_X^{\mathrm{lower}}$ | $T_X^{\mathrm{upper}}$ | $T_X^{\mathrm{upper}}/T_d$ | $T_{\mathrm{fold}}/T_d$ | $\max \lambda_R$ | $\min c_\infty$ ($\lambda_R>0$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6.0 | 0.03003 | — | — | — | — | — | — | — |
| 10.0 | 0.30857 | 0.0282033 | — | — | — | — | $-0.4351$ | — |
| 12.0 | 0.47663 | 0.0162015 | — | — | — | — | $-0.0823$ | — |
| 12.70076 | 0.53656 | 0.0138495 | — | — | — | — | $0.0000$ | — |
| 13.0 | 0.56222 | 0.0130050 | 0.0624477 | 0.17362 | 0.30881 | — | $+0.0306$ | 2.031 |
| 15.0 | 0.73386 | 0.0089641 | 0.0241433 | 0.37709 | 0.51385 | — | $+0.1956$ | 1.609 |
| 20.0 | 1.15521 | 0.0044660 | 0.0080530 | 0.79455 | 0.68780 | — | $+0.4316$ | 1.337 |
| 25.0 | 1.55792 | 0.0026790 | 0.0041185 | 1.17951 | 0.75711 | 0.8602 | $+0.5594$ | 1.236 |
| 30.0 | 1.94079 | 0.0017865 | 0.0025112 | 1.54222 | 0.79463 | — | $+0.6400$ | 1.192 |
| 40.0 | 2.65320 | 0.0009577 | 0.0012194 | 2.21381 | 0.83439 | — | $+0.7362$ | 1.138 |
| 50.0 | 3.30659 | 0.0005962 | 0.0007192 | 2.82804 | 0.85527 | 0.9169 | $+0.7918$ | 1.107 |
| 75.0 | 4.75192 | 0.0002557 | 0.0002885 | 4.18418 | 0.88052 | — | $+0.8637$ | 1.075 |
| 100.0 | 6.00931 | 0.0001414 | 0.0001545 | 5.36255 | 0.89237 | 0.9389 | $+0.8987$ | 1.048 |
| 200.0 | 10.02092 | $3.45\times 10^{-5}$ | $3.60\times 10^{-5}$ | 9.11837 | 0.90993 | — | $+0.9500$ | 1.043 |
| 500.0 | 18.22225 | $5.433\times 10^{-6}$ | $5.527\times 10^{-6}$ | 16.79026 | 0.92142 | — | $+0.9802$ | 1.017 |
| 1000.0 | 27.60425 | $1.352\times 10^{-6}$ | $1.363\times 10^{-6}$ | 25.56304 | 0.92605 | — | $+0.9901$ | 1.016 |
| 5000.0 | 67.57106 | $5.386\times 10^{-8}$ | $5.395\times 10^{-8}$ | 62.92532 | 0.93125 | — | $+0.9980$ | 1.016 |
| $10^4$ | 97.61660 | $1.346\times 10^{-8}$ | $1.347\times 10^{-8}$ | 91.01049 | 0.93233 | — | $+0.9990$ | 1.016 |
| $10^5$ | 319.71142 | — | — | 298.60784 | 0.93399 | — | $+0.9999$ | 1.015 |
| $\infty$ (exact) | $1.027533\,\hat\phi^{1/2}$ | $1.345083\,\hat\phi^{-2}$ | $T_J(1+8.491755/\hat\phi)$ | $0.960451\,\hat\phi^{1/2}$ | **0.93471527** | **0.96344505** | $+1$ | $>1$ |

*(Note: For $\hat\phi = 500\text{–}10^5$, $\hat\phi^2 T_J^{\mathrm{RS}} = 1.358281, 1.351649, 1.346391, 1.345737$ and $\hat\phi(T_X^{\mathrm{lower}}/T_J^{\mathrm{RS}} - 1) = 8.64012, 8.56518, 8.50632, 8.49903$, converging at exact $O(1/\hat\phi)$ rate to `1.345083` and `8.491755`. Note that $T_{\mathrm{fold}}$ at $\hat\phi=25, 50$ is `1.3401, 3.0319` and at $\hat\phi=100$ is `5.6424` (`0.938945 T_d`); values marked `—` in $T_{\mathrm{fold}}$ were not tabulated separately. In `static_phase_diagram.json`, the coarse `T_min` scan prints `None`/`0.0` for `T_J`/`T_X_lo` at $\hat\phi \ge 500$ and `T_X_hi` at $10^5$; the high-precision values above were computed directly with `solve_branches` and `brentq`.)*

---

## 5. Exact-Tilt Volterra–Gaussian-Bridge GD DMFT Solver

To integrate the full causal finite-$T_g$ GD DMFT without the `O(t ~ 10)` instabilities reported in `2201.01161` and without truncating $e^{h_0}$ exponentially, we developed `submission/PC-003556/dmft_eq_solver.c` (compiles cleanly with `gcc -O3 -Wall -Wextra -lm`, zero warnings):
1. **Analytical $e^{h_0}$ elimination via Girsanov tilt:** For each row $t_i$, we need expectations under the unbounded weight $e^{h_0 - \beta_g \bar{v}(h_0)}$ of quantities that are nonzero only when $h(t_i) < 0$. Define the free gap at $t_i$, $\tilde{h}_0 \equiv h_0 + w(t_i)$. Shifting the Gaussian path $w(\cdot) \mapsto w(\cdot) - 2\mathcal{C}(\cdot, t_i)$ absorbs $e^{h_0}$ **identically** (the Radon–Nikodym factor $e^{-\Delta_r(t_i) + \Delta_r(t_i)} = 1$ cancels exactly!), leaving $\tilde{h}_0 \sim P(\tilde{h}_0; \mathsf{A}_i, \beta_g)$ with $\mathsf{A}_i = 2\Delta_r(t_i)$, exact analytical conditional sampling of $h_0 \mid \tilde{h}_0$, and a Gaussian bridge for $\{w(t_a)\}_{a=1}^{i-1}$ conditioned on $w(t_i) = \tilde{h}_0 - h_0$.
2. **Exactness of `h_pad = 0` when $\mathcal{R} \ge 0$:** Because $-h(s)\theta(-h(s)) \ge 0$, whenever $\mathcal{R}(t,s) \ge 0$ (true in every run, `minR > 0`), the Volterra integral is nonnegative, so $h(t_i) \ge \tilde{h}_0$ pointwise; thus $h(t_i) < 0 \implies \tilde{h}_0 < 0$ with zero truncation error. We verify this numerically with `h_pad = 2.0` vs. `0.0` at $\hat\phi = 50, T_g = 3.15$ (Table 5.1).
3. **Noise-immune symmetric eigendecomposition & sparse exact adjoint:** The conditional bridge covariance is factored by Householder tridiagonalization (`tred2`) + implicit-shift QL (`tqli`), clipping eigenvalues $\le 10^{-10}\lambda_{\max}$ so tiny negative MC perturbations cannot blow up (replacing an earlier Cholesky version that caused rare drops). The Volterra equation for $h(t_a)$ is strictly lower-triangular and solved in $O(|{\cal A}|^2)$ on the active contact set ${\cal A} = \{a: h(t_a) < 0\}$; $\mathcal{M}_R(t_i, t_b)$ is computed by a single backward adjoint solve on ${\cal A}$ with exact endpoint weights `mr_row[i] += pref` and `mr_row[b] += pref * (1 - 0.5*(t[b+1]-t[b])) * sum_{a>b} 2R_{ab} q_a` (note that $(1 - \Delta t/2)/(1 + \Delta t/2) = e^{-\Delta t} + O(\Delta t^3)$ reproduces the exact short-time damping factor $\mathcal{M}_R(\tau)/(2c\mathcal{R}(\tau)) = e^{-\tau} + O(\tau^3)$).

### 5.1 Validation and Convergence Tables

**Dilute-limit analytical check** (`dilute_phi001_Tinf.csv`, $\hat\phi=0.01, T_g=\infty, \Delta t=0.05, t_{\max}=5.0, n_{\mathrm{mc}}=16000, n_{\mathrm{corr}}=2$):
At $O(\hat\phi)$, $h(t) = h_0 e^{-t}$ gives $e_{\mathrm{ex}}(t) = \frac{\hat\phi}{2}e^{-2t}$, $p_{\mathrm{ex}}(t) = \frac{\hat\phi}{2}e^{-t}$, $\mathcal{M}_{C,\mathrm{ex}}(t,0) = \hat\phi e^{-t}$. Measured maxima across $t \in [0,5]$: $\max|e - e_{\mathrm{ex}}| = 6.42\times 10^{-6}$, $\max|p - p_{\mathrm{ex}}| = 6.51\times 10^{-6}$, $\max|\mathcal{M}_C(t,0) - \hat\phi e^{-t}| = 1.56\times 10^{-5}$, and $\max|\mathcal{M}_C(t,t) - 2e(t)| = 1.00\times 10^{-12}$. (Contact number drops from $c(0) = 0.005000$ to $c(5) = 0.004375$ due to expected $O(\sqrt{\Delta_r}) = O(\sqrt{\hat\phi})$ diffusive opening of pairs near $h_0 = 0$, with $\sqrt{2\Delta_r(5)} = 0.0993$.)

**Exact $t=0$ IBP identity:** $|\kappa(0) - \mathcal{M}_C(0,0)/T_g|/\kappa(0) = 1.05\times 10^{-4}$ (`seed=42`) and $1.60\times 10^{-4}$ (`seed=43`) at $\hat\phi=25, T_g=0.50$.

**`h_pad` invariance** ($\hat\phi=50, T_g=3.15, \Delta t=0.03, t_{\max}=7.5, n_{\mathrm{mc}}=4000$):
`h_pad=0.0` (`exp2_phi50_Tg3.15.csv`): $e = 7.460433, c = 21.00711, p = 13.08454, \Delta_r = 0.683070, \chi_{\mathrm{rep}} = 0.30493, \mathcal{R} = 4.3473\times 10^{-3}$.
`h_pad=2.0` (`check_hpad2_phi50_Tg315.csv`): $e = 7.403451, c = 21.02552, p = 13.06965, \Delta_r = 0.682903, \chi_{\mathrm{rep}} = 0.30455, \mathcal{R} = 4.3254\times 10^{-3}$ (agreement to $0.024\%$ in $\Delta_r$, $0.12\%$ in $\chi_{\mathrm{rep}}$, $0.50\%$ in $\mathcal{R}$, and $0.76\%$ in $e$ where fewer samples fall in $\tilde{h}_0 < 0$ at fixed $n_{\mathrm{mc}}=4000$).

**Convergence & TTI verification at $\hat\phi = 25, T_g = 0.50, t_{\max} = 12.0$** (`RS`: $e_\infty = 0.733496, p_\infty = 2.454244, c_\infty = 7.03080, \Delta_r^\infty = 0.104398, \chi_{\mathrm{rep}} = 0.37727, \mathcal{M}_C^\infty = 1.466992, \lambda_R = 0.47245, \lambda_- = 0.27342$; TTI ratios over $\tau \in [0.2, 8.0]$):

| Run | $\Delta t$ | $n_{\mathrm{mc}}$ | $e(12)$ (rel err) | $p(12)$ | $c(12)$ | $\Delta_r(12)$ (rel err) | $\chi_{\mathrm{rep}}(12)$ (rel err) | $\mathcal{M}_C(12,6)$ (rel err) | $\mathcal{R}/\mathcal{R}^\infty$ | $\mathcal{M}_R/\mathcal{M}_R^\infty$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `v2_dt010` | 0.10 | 4k | 0.739108 (+0.765%) | 2.466836 | 7.03147 | 0.108231 (+3.671%) | 0.37955 (+0.604%) | 1.475619 (+0.588%) | [0.971, 1.299] | [0.986, 1.330] |
| `v2_dt005_s42` | 0.05 | 4k | 0.735073 (+0.215%) | 2.457463 | 7.03064 | 0.105503 (+1.058%) | 0.37810 (+0.222%) | 1.469738 (+0.187%) | [0.995, 1.073] | [0.998, 1.071] |
| `v2_dt005_s43` | 0.05 | 4k | 0.736690 (+0.435%) | 2.458355 | 7.02728 | 0.105547 (+1.100%) | 0.37807 (+0.214%) | — | — | — |
| `v2_dt005_mc16k` | 0.05 | 16k | 0.734805 (+0.178%) | 2.457148 | 7.03021 | 0.105500 (+1.055%) | 0.37814 (+0.233%) | 1.469731 (+0.187%) | [0.994, 1.086] | [0.998, 1.077] |
| `v2_dt0025` | **0.025** | 4k | **0.733626 (+0.018%)** | **2.454945** | **7.02713** | **0.104627 (+0.219%)** | **0.37739 (+0.032%)** | **1.466998 (+0.0004%)** | **[0.999, 1.017]** | **[0.996, 1.011]** |
| `test_geom` | geom | 4k | 0.741653 (+1.112%) | 2.473030 | 7.04313 | 0.109989 (+5.356%) | 0.38056 (+0.873%) | — | — | — |

The error decreases cleanly by $\approx 4\times$ per halving of $\Delta t$ across all observables (e.g., $\max|\mathcal{R}/\mathcal{R}^\infty - 1|$: $0.299 \to 0.073 \to 0.017$; $\Delta_r$ error: $3.67\% \to 1.06\% \to 0.22\%$; tail-averaged `mean[10,12]` for `v2_dt0025`: $e = 0.733951 \pm 0.000861$, $c = 7.02500 \pm 0.00242$, $\Delta_r = 0.104542 \pm 0.000087$; `mc16k` reduces `std[10,12]` in $e$ from `0.000900` to `0.000242`). Geometric grids (`test_geom`: `geom_r=1.015, dt_cap=0.12`) were rejected for production sweeps because large late $\Delta t$ inflates $\Delta_r$.

**Convergence & predictor–corrector (`n_corr`) diagnostic at $\hat\phi = 50, T_g = 2.00$** (`RS`: $e_\infty = 5.764156, c_\infty = 19.30470, \Delta_r^\infty = 0.242820, \chi_{\mathrm{rep}} = 0.20525, \mathcal{M}_C^\infty = 11.528312$):
- At $t_{\max} = 6.0$ (`n_corr=1`): `dt=0.04, 4k` gives $e = 5.772724$ (tail avg $5.774193\pm 0.008613$), $\Delta_r = 0.245417$, $\chi_{\mathrm{rep}} = 0.20539$, $\mathcal{R}/\mathcal{R}^\infty \in [0.988, 1.100]$; `dt=0.04, 16k` gives tail avg $5.774278\pm 0.003598$, $\Delta_r = 0.245478$, $\chi_{\mathrm{rep}} = 0.20541$ (single final row $e=5.787855$ is an isolated MC fluctuation); `dt=0.02, 4k` gives $e = 5.767780$ (tail avg $5.768608\pm 0.008553$), $\Delta_r = 0.243470$, $\chi_{\mathrm{rep}} = 0.20526$, $\mathcal{R}/\mathcal{R}^\infty \in [0.999, 1.030]$.
- `dt=0.04, n_corr=2` at $t_{\max} = 6.0$ gives $e = 5.766647, \Delta_r = 0.240051, \chi_{\mathrm{rep}} = 0.20324$ (`R/ex in [0.943, 0.992]`). Diagnosing this difference explicitly at $t_{\max} = 2.5$ (`diag_dt*`): `n_corr=2,3,4` at `dt=0.04` converge immediately (`Dr = 0.232211, 0.231745, 0.232261`, `chi_rep = 0.20004, 0.19979, 0.19999`), whereas `n_corr=1` leaves an opposite-sign predictor offset (`Dr = 0.236397, chi_rep = 0.20180`). At $t_{\max} = 1.2$ (`o_dt*`), `n_corr=2` converges cleanly (`dt = 0.04, 0.02, 0.01`: `chi_rep = 0.18955 -> 0.19033 -> 0.19077`, `Dr = 0.208396 -> 0.208528 -> 0.209003`, `R(1.2, 1.16) = 0.36662 -> 0.36763 -> 0.36813` vs. exact shifted-MP `0.36816`), agreeing with `n_corr=1` at `dt=0.01` (`chi_rep = 0.19044, Dr = 0.208284`) to $0.2\text{–}0.3\%$. Thus `n_corr=1` production sweeps at $\hat\phi = 50$ carry at most $\sim 1\%$ discretization offset in $\Delta_r$ and $\chi_{\mathrm{rep}}$, with all qualitative and exponent signatures completely unaffected.

---

## 6. Dynamic DMFT Results

All runs use uniform $\Delta t$ (`n_corr=1`, `n_mc=4000`, `h_pad=0.0`, `seed=42`). Slopes are OLS fits of $\ln \mathcal{R}(t,0)$ vs. $\ln t$ ($p_R$) or $t$ ($e_R$), and $\ln \Delta_r(t)$ vs. $\ln t$ ($p_{\Delta_r}$).

### 6.1 Upper Transition at $\hat\phi = 25$ ($T_X^{\mathrm{upper}} = 1.17951$, $T_{\mathrm{fold}} = 1.3401$, $T_d = 1.55792$)

Uniform $\Delta t = 0.05$, $t_{\max} = 12.0$ (`v2_dt005_s42.csv` + `exp1_phi25_Tg*.csv`):

| $T_g$ | $\lambda_R$ | $\lambda_-$ | $e(12)$ (RS) | $c(12)$ (RS) | $\Delta_r(12)$ (RS) | $\chi_{\mathrm{rep}}(12)$ (RS) | $\mathcal{R}(12,0)$ | $p_R[3,6]$ | $p_R[6,12]$ | $p_R[8,12]$ | $p_{\Delta_r}[6,12]$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.50 | $+0.4725$ | 0.2734 | 0.7351 (0.7335) | 7.031 (7.031) | 0.1055 (0.1044) | 0.3781 (0.3773) | $6.88\times 10^{-5}$ | $-2.67$ | $-3.86$ | $-4.16$ | 0.019 |
| 0.90 | $+0.2617$ | 0.0665 | 1.2863 (1.2826) | 8.308 (8.325) | 0.2314 (0.2307) | 0.4236 (0.4241) | $7.48\times 10^{-4}$ | $-1.79$ | $-2.12$ | $-2.19$ | 0.079 |
| 1.05 | $+0.1426$ | 0.0175 | 1.4614 (1.4563) | 8.655 (8.698) | 0.2995 (0.3050) | 0.4527 (0.4577) | $1.54\times 10^{-3}$ | $-1.51$ | $-1.66$ | $-1.68$ | 0.120 |
| 1.12 | $+0.0722$ | 0.0042 | 1.5381 (1.5312) | 8.790 (8.866) | 0.3349 (0.3501) | 0.4672 (0.4782) | $2.10\times 10^{-3}$ | $-1.40$ | $-1.47$ | $-1.48$ | 0.140 |
| 1.18 | $-0.0007$ | 0.0000 | 1.5990 (1.5921) | 8.906 (9.012) | 0.3693 (0.3976) | 0.4816 (0.4997) | $2.65\times 10^{-3}$ | $-1.32$ | $-1.33$ | $-1.33$ | 0.172 |
| 1.25 | $-0.1115$ | — | 1.6676 (1.6590) | 9.031 (9.194) | 0.4112 (0.4714) | 0.4987 (0.5330) | $3.43\times 10^{-3}$ | $-1.22$ | $-1.19$ | $-1.17$ | 0.189 |
| 1.35 | no RS | — | 1.7598 (—) | 9.195 (—) | 0.4751 (—) | 0.5235 (—) | $4.80\times 10^{-3}$ | $-1.09$ | $-1.01$ | $-0.99$ | 0.221 |
| 1.50 | no RS | — | 1.8834 (—) | 9.385 (—) | 0.5863 (—) | 0.5658 (—) | $7.42\times 10^{-3}$ | $-0.94$ | $-0.79$ | $-0.77$ | 0.272 |

The running exponent $p_R(t)$ **steepens** with $t$ for $T_g \le 1.12$ ($\lambda_R > 0$; exponential cutoff), sits nearly flat near $T_g = 1.18 \approx T_X^{\mathrm{upper}}$, and **shallows** monotonically with $t$ for $T_g \ge 1.25$ (aging). Simultaneously, for $T_g \ge 1.18$ the dynamic $\Delta_r(12)$ and $c(12)$ fall systematically below the unstable RS branch values.

### 6.2 Upper Transition at $\hat\phi = 50$ ($T_X^{\mathrm{upper}} = 2.82804$, $T_{\mathrm{fold}} = 3.0319$, $T_d = 3.30659$)

Two independent uniform-grid sweeps confirm both exact exponential decay rates below $T_X^{\mathrm{upper}}$ and the steepening-to-shallowing crossover **precisely** around $T_X^{\mathrm{upper}} = 2.828$:

**(a) `exp2_phi50_Tg*.csv` ($\Delta t = 0.03, t_{\max} = 7.5$):**

| $T_g$ | $\lambda_R$ | $\lambda_-$ | $e(7.5)$ (RS) | $c(7.5)$ (RS) | $\Delta_r(7.5)$ (RS) | $\chi_{\mathrm{rep}}$ (RS) | $\mathcal{R}(7.5,0)$ | $e_R[3.5,7.5]$ | $-\lambda_- - \frac{3}{2\cdot 5.5}$ | $p_R[3.5,7.5]$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.00 | $+0.6857$ | 1.4016 | 3.3738 (3.3739) | 16.566 (16.570) | 0.0862 (0.0861) | 0.1595 (0.1597) | $3.75\times 10^{-8}$ | $-1.669$ | $-1.674$ | $-8.87$ |
| 2.00 | $+0.4402$ | 0.3723 | 5.7634 (5.7642) | 19.301 (19.305) | 0.2446 (0.2428) | 0.2055 (0.2052) | $6.90\times 10^{-5}$ | $-0.659$ | $-0.645$ | $-3.51$ |
| 2.50 | $+0.2323$ | 0.0786 | 6.6167 (6.6187) | 20.153 (20.201) | 0.3863 (0.3881) | 0.2411 (0.2422) | $6.88\times 10^{-4}$ | $-0.375$ | $-0.351$ | $-2.00$ |
| 2.70 | $+0.1081$ | 0.0148 | 6.9084 (6.9074) | 20.452 (20.542) | 0.4618 (0.4786) | 0.2585 (0.2632) | $1.35\times 10^{-3}$ | $-0.300$ | $-0.288$ | $-1.60$ |
| 2.83 | $-0.0020$ | — | 7.0813 (7.0787) | 20.636 (20.776) | 0.5202 (0.5605) | 0.2714 (0.2814) | $2.00\times 10^{-3}$ | $-0.257$ | — | $-1.38$ |
| 2.95 | $-0.1538$ | — | 7.2312 (7.2244) | 20.790 (21.030) | 0.5770 (0.6760) | 0.2833 (0.3059) | $2.74\times 10^{-3}$ | $-0.225$ | — | $-1.20$ |
| 3.15 | no RS | — | 7.4604 (—) | 21.007 (—) | 0.6831 (—) | 0.3049 (—) | $4.35\times 10^{-3}$ | $-0.180$ | — | $-0.96$ |

**(b) Longer-time `exp6_phi50_Tg*_dt004_t12.csv` ($\Delta t = 0.04, t_{\max} = 12.0$):**

| $T_g$ | $\lambda_R$ | $\lambda_-$ | $e(12)$ | $c(12)$ | $\Delta_r(12)$ | $\chi_{\mathrm{rep}}(12)$ | $\mathcal{R}(12,0)$ | $p_R[4,8]$ | $p_R[8,12]$ | $e_R[8,12]$ | $-\lambda_- - \frac{3}{20}$ | $p_{\Delta_r}[8,12]$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2.50 | $+0.2323$ | 0.0786 | 6.6334 | 20.169 | 0.3977 | 0.2439 | $2.53\times 10^{-4}$ | $-2.012$ | **$-2.275$** | **$-0.230$** | **$-0.229$** | 0.029 |
| 2.70 | $+0.1081$ | 0.0148 | 6.9247 | 20.482 | 0.4864 | 0.2643 | $6.81\times 10^{-4}$ | $-1.566$ | **$-1.616$** | **$-0.163$** | **$-0.165$** | 0.059 |
| 2.83 | $-0.0020$ | — | 7.1008 | 20.679 | 0.5553 | 0.2795 | $1.14\times 10^{-3}$ | $-1.338$ | **$-1.304$** | $-0.132$ | $(-0.150)$ | 0.098 |
| 2.95 | $-0.1538$ | — | 7.2546 | 20.839 | 0.6286 | 0.2949 | $1.77\times 10^{-3}$ | $-1.159$ | **$-1.050$** | $-0.106$ | — | 0.132 |
| 3.15 | no RS | — | 7.4683 | 21.049 | 0.7669 | 0.3229 | $3.22\times 10^{-3}$ | $-0.914$ | **$-0.782$** | $-0.079$ | — | 0.150 |

At $T_g = 2.50$ ($0.884\,T_X^{\mathrm{upper}}$) and $T_g = 2.70$ ($0.955\,T_X^{\mathrm{upper}}$), the late-time exponential decay rate matches the exact shifted-MP prediction $-\lambda_- - \frac{3}{2\cdot 10}$ to **0.001–0.002** (`-0.230 vs -0.229`, `-0.163 vs -0.165`) and $p_R$ steepens with time; at $T_g = 2.83 \approx T_X^{\mathrm{upper}}$ and above, $p_R$ strictly **shallows** with time! (Note the slight positive $\Delta_r$ offset at $T_g = 2.50, 2.70$ at $t=12$, $\Delta_r = 0.3977$ vs. $0.3881$ and $0.4864$ vs. $0.4786$, consistent with the `n_corr=1, dt=0.04` offset diagnosed in Sec. 5.1; `R/ex` over $\tau \in [0.2, 8.0]$ spans `[0.990, 1.269]` at $2.50$ and `[0.996, 1.464]` at $2.70$, reflecting both `dt=0.04` and finite waiting time $t' = 12 - 8 = 4$.)

### 6.3 Lower Re-Entrant Transition Near $T_J$ ($\hat\phi = 25, 15$) and Below $\hat\phi_c$ ($\hat\phi = 10$)

**$\hat\phi = 25$ lower sweep** ($T_J^{\mathrm{RS}} = 0.002679$, $T_X^{\mathrm{lower}} = 0.004119$; `exp3_phi25_Tg*.csv` at $\Delta t = 0.08, t_{\max}=20$, and `exp5_phi25_Tg*_t45.csv` at $\Delta t = 0.15, t_{\max}=45$):

| $T_g$ | $t_{\max}$ | $\lambda_R$ | $e(t_{\max})$ (RS) | $c(t_{\max})$ (RS) | $\Delta_r$ (RS) | $\mathcal{R}(t_{\max},0)$ | $p_R$ | $p_e$ | $p_{\Delta_r}$ | Regime |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0.001 | 20 | unjam | $4.82\times 10^{-8}$ (0) | 0.384 (0.927) | $4.4\times 10^{-4}$ (0.0089) | $2.46\times 10^{-1}$ | $-0.054$ | $-4.45$ | 0.193 | Unjammed ($c<1$) |
| 0.002 | 20 / 45 | unjam | $5.1\times 10^{-6}$ / $2.4\times 10^{-7}$ | 0.650 / 0.516 | 0.0015 / 0.0019 | 0.148 / 0.140 | $-0.226$ / $-0.100$ | $-1.76$ / $-3.73$ | 0.410 / 0.230 | Unjammed ($c<1$) |
| **0.00268** | 20 / 45 | $-0.105$ | $2.4\times 10^{-5}$ / $7.3\times 10^{-6}$ | 0.797 / **0.768** | 0.0024 / 0.0034 | 0.107 / 0.087 | $-0.365$ / $-0.299$ | $-1.06$ / $-1.39$ | 0.479 / 0.389 | **Unjams under GD!** |
| 0.0033 | 20 / 45 | $-0.055$ | $6.1\times 10^{-5}$ / $3.6\times 10^{-5}$ | 0.906 / 0.920 | 0.0033 / 0.0048 | 0.082 / 0.057 | $-0.488$ / $-0.493$ | $-0.70$ / $-0.64$ | 0.500 / 0.442 | Near $T_J^{\mathrm{GD}}$ |
| 0.005 | 20 / 45 | $+0.049$ | $2.9\times 10^{-4}$ / $2.7\times 10^{-4}$ | 1.142 / 1.202 | 0.0051 / 0.0073 | 0.042 / 0.021 | $-0.794$ / $-0.943$ | $-0.26$ / $-0.09$ | 0.470 / 0.378 | Slow jammed (RS $e=2.5\times 10^{-4}$) |
| 0.015 | 20 | $+0.306$ | $4.56\times 10^{-3}$ ($4.54\times 10^{-3}$) | 1.905 (1.923) | 0.0100 (0.0103) | $3.53\times 10^{-3}$ | $-1.982$ | $-0.007$ | 0.176 | Fast jammed RS |
| 0.050 | 20 | $+0.493$ | $3.69\times 10^{-2}$ ($3.68\times 10^{-2}$) | 3.094 (3.097) | 0.0173 (0.0170) | $5.42\times 10^{-5}$ | $-4.298$ | $0.000$ | 0.017 | Fast jammed RS |

Together with Table 6.1, $\mathcal{R}(t_{\max},0)$ traces an unmistakable **U-shape**: high and unjammed near $T_J^{\mathrm{RS}}$, plunging to $5.4\times 10^{-5}$ deep inside the RS-stable window ($T_g = 0.05\text{–}0.50$), then rising again across $T_X^{\mathrm{upper}} = 1.18$. Remarkably, at $T_g = T_J^{\mathrm{RS}} = 0.00268$, $c(t)$ **decreases** from $0.797$ ($t=20$) to $0.768$ ($t=45$) while $e(t)$ falls as $t^{-1.39}$ to $7.3\times 10^{-6}$ — showing directly that the **dynamical** jamming line satisfies $T_J^{\mathrm{GD}}(\hat\phi) > T_J^{\mathrm{RS}}(\hat\phi)$ (here $0.00268 < T_J^{\mathrm{GD}}(25) \lesssim 0.004$).

**$\hat\phi = 15$ sweep** ($T_J^{\mathrm{RS}} = 0.008964$, $T_X^{\mathrm{lower}} = 0.02414$, $T_X^{\mathrm{upper}} = 0.37709$; `exp6_phi15_Tg*.csv`, $\Delta t = 0.08, t_{\max}=20$):
- $T_g = 0.005$ (below $T_J^{\mathrm{RS}}$): unjams ($c=0.569, e=5\times 10^{-6}, p_e=-2.41, \mathcal{R}=0.180, p_R=-0.150$).
- $T_g = 0.015$ (lower Gardner dome, $\lambda_R = -0.100$): aging ($c=1.128, e=6.57\times 10^{-4}$ vs. RS $4.6\times 10^{-4}, \mathcal{R}=0.0558, p_R=-0.636, p_e=-0.369, p_{\Delta_r}=0.493$).
- $T_g = 0.15$ (RS-stable window, $\lambda_R = +0.193$): converges cleanly to RS ($e=0.07483$ vs. $0.07447$, $c=2.961$ vs. $2.994$, $\Delta_r=0.0852$ vs. $0.0868$, $\mathcal{R}=2.80\times 10^{-3}, p_R=-1.722, p_e=-0.003$).
- $T_g = 0.50$ (upper Gardner dome, $\lambda_R = -0.258$): aging ($c=4.404$ vs. RS $4.623$, $\Delta_r=0.299$ vs. $0.381$, $\mathcal{R}=6.38\times 10^{-3}, p_R=-0.974, p_{\Delta_r}=0.245$).

**$\hat\phi = 10.0 < \hat\phi_c$** ($T_J^{\mathrm{RS}} = 0.02820$, $\max\lambda_R = -0.4351$; `exp4_phi10_Tg*.csv`, $\Delta t = 0.10, t_{\max}=25$):
Below $T_J^{\mathrm{RS}}$, GD unjams ($T_g = 0.010$: $c = 0.457, e = 7.9\times 10^{-7}, \mathcal{R} = 0.213, p_e = -4.04$). Above $T_J^{\mathrm{RS}}$, **no** temperature exhibits exponential relaxation: $\mathcal{R}(25,0)$ never drops below $0.0259$, and all jammed temperatures age algebraically ($T_g = 0.040, 0.080, 0.150, 0.250$: $p_R = -0.485, -0.660, -0.688, -0.594$; $p_{\Delta_r} = 0.479, 0.448, 0.406, 0.403$; $p_e = -0.495, -0.175, -0.087, -0.087$).

---

## 7. Honest Scope, Limitations, and Open Questions

- **What is rigorously proven:** (i) Exact equivalence between memory-less jammed TTI steady states of the $T_f=0$ GD DMFT and the $T_f \to 0$ RS state-following equations of `1810.01213`; (ii) exact stability condition $\lambda_R > 0$ (and $c_\infty > 1$), proving $T_{\mathrm{SF}}^{\mathrm{upper}} \le T_X^{\mathrm{upper}} < T_d$ and $T_{\mathrm{SF}}^{\mathrm{lower}} \ge T_X^{\mathrm{lower}} > T_J^{\mathrm{RS}}$; (iii) quadratic gap closing $\lambda_- \propto \lambda_R^2$; (iv) existence of a re-entrant lower jammed Gardner window at every finite $\hat\phi > \hat\phi_c = 12.7007606$; and (v) exact closed-form $\hat\phi \to \infty$ asymptotics ($T_X^{\mathrm{upper}}/T_d \to 0.93471527$, gap $\to 0.06528473 > 0$, $T_{\mathrm{fold}}/T_d \to 0.96344505$, $\tau_J = 1.34508331$, and $\hat\phi(T_X^{\mathrm{lower}}/T_J^{\mathrm{RS}} - 1) \to 8.49175482$).
- **What remains open:** (i) Because $\tau = \lambda_-^{-1} \propto |\delta T|^{-2}$ diverges at $T_X$, finite $t_{\max}$ ($7.5\text{–}45$) cannot numerically rule out a small overshoot ($T_{\mathrm{SF}}^{\mathrm{upper}} < T_X^{\mathrm{upper}}$ by $\lesssim 4\text{–}5\%$) or an ultra-late-time escape from the RS basin into a lower-energy aging branch (cf. the mixed $p$-spin question solved by RG grids in `2504.06849`); (ii) global convergence of GD DMFT trajectories into the RS steady state for $\lambda_R > 0$ is not proven; (iii) the exact location of the dynamical jamming line $T_J^{\mathrm{GD}}(\hat\phi) > T_J^{\mathrm{RS}}(\hat\phi)$ and the asymptotic aging exponents in the upper/lower Gardner domes and for $\hat\phi < \hat\phi_c$ require an adaptive/RG time solver reaching $t \gg 10^2$ (note that our $\hat\phi=50, \Delta t=0.04, n_{\mathrm{corr}}=1$ sweeps also carry a $\sim 1\%$ discretization offset in $\Delta_r$ and $\chi_{\mathrm{rep}}$).

---

## 8. Files and Reproduction Commands

All code and compact data reside in `submission/PC-003556/`:
- `static_state_following.py` — exact static RS state-following solver, `n_gl` convergence, $\hat\phi_c$, full table, $\hat\phi \to \infty$ asymptotics, mixed $p$-spin reference.
- `dmft_eq_solver.c` — exact-tilt Volterra–Gaussian-bridge causal GD DMFT solver (`gcc -O3 -Wall -Wextra -lm`, 0 warnings).
- `summarize_dmft.py` — computes RS comparisons, exact shifted-MP TTI ratios, IBP error, dilute error, and effective slopes into `data/dmft_summary.json`.
- `run_all.sh` — `--smoke` (runs in ~15 s, compiles C solver, runs dilute check + short $\hat\phi=25, T_g=0.50$ run + static check + re-summarizes `data/dmft/`) and `--full` (re-runs the entire static and DMFT suite).
- `data/static_phase_diagram.json`, `data/dmft_summary.json`, and `data/dmft/` (79 CSVs / `.row.csv` slices covering all reported runs).

```bash
# Fast smoke verification (~15 s, single-threaded):
bash submission/PC-003556/run_all.sh --smoke .tmp/PC-003556/repro

# Full reproduction of all static + DMFT data:
bash submission/PC-003556/run_all.sh --full .tmp/PC-003556/repro_full
```

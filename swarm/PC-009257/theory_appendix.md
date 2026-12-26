# PC-009257 Theoretical Proof Appendix & Sensitivity Analysis

This appendix provides self-contained proofs of every analytical claim in `phase1_theory.md` and quantifies sensitivity to: (i) profile coefficients $(\theta_m, \theta_c, \beta_g)$, (ii) deflection closure (Lagally vs. KL04 kinematic vs. no deflection), (iii) geometric shielding law $S_P(\psi)$ (two-circle union vs. linear contact interpolation vs. step function), and (iv) diabatic entrainment suppression strength $\kappa_H$ (and $\mathcal{H}$- vs. $c_m$-based suppression).

## Theorem 1 — Exact Self-Similar Solution & Merged-Pair Ratios for $q = G_h c^\gamma$
Assume constant entrainment coefficient $\alpha > 0$, constant profile coefficients $\theta_m, \theta_c, \beta_g > 0$, and an infinite HIZ ($\chi = 1$) with volumetric buoyancy source $q = G_h c^\gamma$ ($\gamma \ge 0$), acting on a conserved passive scalar flux $C_f = C_{f,0} = \mathrm{const}$.

### Proof
The integral conservation laws (true area integrals) are:
$$\frac{dQ}{dz} = 2\sqrt{\pi}\,\alpha\,M^{1/2}, \qquad \frac{dM}{dz} = \frac{FQ}{\theta_m \beta_g M}, \qquad \frac{dF}{dz} = G_h \int c^\gamma\,dA.$$
For Gaussian profiles $w = 2 w_m e^{-2r^2/r_m^2}$ and $c = 2 c_m \phi_c^{-2} e^{-2r^2/(\phi_c^2 r_m^2)}$ (with $r_m = Q/\sqrt{\pi M}$, $w_m = M/Q$, $c_m = C_{f,0}/(\theta_c Q)$, $\theta_c = 2/(\phi_c^2 + 1)$):
$$\int_0^\infty 2\pi r\,c^\gamma\,dr = \pi r_m^2 \frac{2^{\gamma-1}}{\gamma} \phi_c^{2-2\gamma} c_m^\gamma = \Lambda_\gamma \frac{Q^{2-\gamma}}{M} C_{f,0}^\gamma, \qquad \Lambda_\gamma \equiv \frac{2^{\gamma-1}}{\gamma} \phi_c^{2-2\gamma} \theta_c^{-\gamma}.$$
(For $\gamma = 1$: $\Lambda_1 = \theta_c^{-1}$ independently of $\phi_c$ — exact! Indeed $\int c\,dA = C_{\mathrm{int}} = C_{f,0}/(\theta_c w_m) = C_{f,0} Q / (\theta_c M)$ without even needing a Gaussian assumption on $c$, only constancy of $\theta_c$!)

Substituting $Q = c_Q z^p$, $M = c_M z^q$, $F = c_F z^s$:
1. $p - 1 = q/2 \implies q = 2p - 2$.
2. $q - 1 = s + p - q \implies s = 2q - p - 1 = 3p - 5$.
3. $s - 1 = (2 - \gamma)p - q = 2 - \gamma p \implies s = 3 - \gamma p$.

Equating (2) and (3): $(3 + \gamma)p = 8$, yielding:
$$p = \frac{8}{3+\gamma}, \qquad q = \frac{10-2\gamma}{3+\gamma}, \qquad s = \frac{9-5\gamma}{3+\gamma}.$$
Existence of a **growing** buoyancy flux ($s > 0$) requires $0 \le \gamma < \gamma_c \equiv 9/5 = 1.8$. Equivalently, evaluating $\int c^\gamma\,dA \propto Q^{2-\gamma} M^{-1}$ on a dry pure-plume background ($Q \propto z^{5/3}, M \propto z^{4/3}$) gives $z^{2 - \frac{5}{3}\gamma}$, whose integral $\int^\infty z^{2 - \frac{5}{3}\gamma}\,dz$ converges iff $2 - \frac{5}{3}\gamma < -1 \iff \gamma > 9/5 = 1.8$; both criteria give the exact same critical exponent $\gamma_c = 9/5$.

To find the scaling with $C_{f,0}$, put $c_Q \propto C_{f,0}^\eta$, $c_M \propto C_{f,0}^{2\eta}$, $c_F \propto C_{f,0}^{3\eta}$. From (3), $3\eta = \gamma + (2-\gamma)\eta - 2\eta = \gamma(1 - \eta)$, hence:
$$\eta = \frac{\gamma}{3+\gamma}, \qquad \frac{Q_{\mathrm{pair}}}{2 Q_{\mathrm{iso}}} = 2^{\eta - 1} = 2^{-\frac{3}{3+\gamma}}, \qquad \frac{F_{\mathrm{pair}}}{2 F_{\mathrm{iso}}} = 2^{3\eta - 1} = 2^{\frac{2\gamma-3}{3+\gamma}}, \qquad \frac{w_{m,\mathrm{pair}}}{w_{m,\mathrm{iso}}} = 2^{\eta} = 2^{\frac{\gamma}{3+\gamma}}.$$
For $\gamma = 1$ (including exact profile coefficients $\theta_m, \theta_c, \beta_g$!):
$$c_M = \alpha \sqrt{\frac{\pi G_h C_{f,0}}{2\,\theta_m \theta_c \beta_g}}, \qquad c_Q = 2^{-1/4}\pi^{3/4}\alpha^{3/2}\left(\frac{G_h C_{f,0}}{\theta_m \theta_c \beta_g}\right)^{1/4}, \qquad c_F = (2\pi)^{1/4}\alpha^{1/2}(\theta_m\beta_g)^{1/4}\left(\frac{G_h C_{f,0}}{\theta_c}\right)^{3/4}.$$
Notice that **all ratios** $D_Q = 2^{-3/4}$, $F_{\mathrm{pair}}/(2F_{\mathrm{iso}}) = 2^{-1/4}$, $w_{\mathrm{pair}}/w_{\mathrm{iso}} = 2^{1/4}$, $c_{\max,\mathrm{pair}}/c_{\max,\mathrm{iso}} = 2^{3/4}$, and
$$\frac{r_m}{z} = \alpha \quad (\text{exact, independent of } \theta_m, \theta_c, \beta_g!)$$
and
$$\frac{\mathrm{Ri}_{\mathrm{vh}}}{\mathrm{Ri}_p} = \frac{2\sqrt{\pi}\alpha \beta_g}{\frac{8}{5}\sqrt{\pi}\alpha \beta_g} = \frac{5}{4} \quad (\text{exact, independent of } \theta_m, \theta_c, \beta_g!)$$
are **completely invariant** to $(\theta_m, \theta_c, \beta_g)$ (provided they take equal values in isolated and merged plumes)! $\square$

### Corollary 1 — Invariance of Intensive Heating Numbers in Infinite HIZ ($\gamma = 1$)
$$\mathcal{H} \equiv \frac{r_m}{F}\frac{dF}{dz} = \frac{\alpha z}{c_F z} c_F = \alpha.$$
Using $c_Q^2 = \pi \alpha^2 c_M$ and $c_M^2 = \frac{\pi \alpha^2 G_h C_{f,0}}{2\,\theta_m \theta_c \beta_g}$,
$$\mathcal{B}_h \equiv \frac{G_h c_m r_m^2}{w_m^3} = \frac{G_h (C_{f,0}/(\theta_c c_Q z^2))(\alpha z)^2}{(c_M/c_Q)^3} = \frac{G_h \alpha^2 c_Q^2 C_{f,0}}{\theta_c c_M^3} = \frac{\pi \alpha^4 G_h C_{f,0}}{\theta_c c_M^2} = 2\,\theta_m \beta_g\,\alpha^2,$$
which is independent of $C_{f,0}$, $z$, and even $G_h$! (Dimensionally, $G_h$ has units $[L/T^3]$, so $\mathcal{B}_h$ is dimensionless: $G_h$ sets $w_m \propto G_h^{1/4}$ and $c_m \propto G_h^{-1/4}$, cancelling via $G_h \cdot G_h^{-1/4} / G_h^{3/4} = G_h^0$.)
**Consequence:** In the asymptotic sustained-HIZ regime, **both** $\mathcal{H} = \alpha$ and $\mathcal{B}_h = 2\theta_m\beta_g\alpha^2$ are self-regulating invariants independent of $C_{f,0}$ and $G_h$! Only a heating suppression tied to a **non-self-similar external scale** (finite HIZ edges $z_1, z_2$, viscosity $\nu$, or ambient $N$) can break $\alpha_{\mathrm{pair}} = \alpha_{\mathrm{iso}}$ in the far field.

## Theorem 2 — Exact Finite-HIZ Conservation-Law Bound ($\alpha_{\mathrm{pair}} = \alpha_{\mathrm{iso}} = \mathrm{const}$)
Suppose heating $q = G_h \chi(z) c$ is confined to a finite HIZ $[z_1, z_2]$, and above $z_2$ both plumes are dry ($dF/dz = 0$) with equal constant $\alpha$. Then as $z \to \infty$,
$$\frac{Q_{\mathrm{pair}}(z)}{2 Q_{\mathrm{iso}}(z)} \longrightarrow 2^{-2/3} \left(\frac{F_{\mathrm{pair}}(z_2)}{2 F_{\mathrm{iso}}(z_2)}\right)^{1/3}, \qquad F(z_2) = F_0 + \frac{G_h C_{f,0}}{\theta_c} \int_0^{z_2} \frac{\chi(z)}{w_m(z)}\,dz.$$
- Since merging reduces dilution and accelerates $w_{m,\mathrm{pair}} \ge w_{m,\mathrm{iso}}$ whenever the two plumes overlap inside $[z_1, z_2]$, we have $F_{\mathrm{pair}}(z_2) \le 2 F_{\mathrm{iso}}(z_2)$, hence:
  $$D_Q(\infty) \le 2^{-2/3} \approx 0.62996,$$
  with equality when $z_2 \le z_t$ (heating finishes before contact) or for fixed-per-plume heating ($F_{\mathrm{pair}} = 2 F_{\mathrm{iso}}$ identically).
- **Competing finite-HIZ $\alpha$-suppression:** At entry to a finite HIZ starting above merger ($z_1 > z_m$, dry incoming state), $w_{m,\mathrm{pair}}/w_{m,\mathrm{iso}} = 2^{1/3}$, $b_{m,\mathrm{pair}}/b_{m,\mathrm{iso}} = 2^{2/3}$, $c_{m,\mathrm{pair}}/c_{m,\mathrm{iso}} = 2^{2/3}$, and $r_{m,\mathrm{pair}} = r_{m,\mathrm{iso}}$. Therefore:
  $$\frac{\mathcal{H}_{\mathrm{pair}}(z_1^+)}{\mathcal{H}_{\mathrm{iso}}(z_1^+)} = \frac{1 \cdot 2^{2/3}}{2^{1/3} \cdot 2^{2/3}} = 2^{-1/3} \approx 0.79370, \qquad \frac{\mathcal{B}_{h,\mathrm{pair}}(z_1^+)}{\mathcal{B}_{h,\mathrm{iso}}(z_1^+)} = \frac{2^{2/3} \cdot 1}{(2^{1/3})^3} = 2^{-1/3} \approx 0.79370!$$
  Both dimensionless heating numbers drop by the **exact same factor $2^{-1/3}$** in a merged pair! If $\alpha$ decreases steeply with $\mathcal{H}$ or $\mathcal{B}_h$, the isolated plume suffers *stronger* entrainment shutdown than the merged pair, opposing the residence-time reduction in $F_{\mathrm{pair}}$ and allowing $D_Q(z)$ to exceed $2^{-2/3}$ transiently (and slightly in the far field if the frozen $F$-ratio gain is smaller than $(\bar{\alpha}_{\mathrm{pair}}/\bar{\alpha}_{\mathrm{iso}})^{4/3}$).

## Theorem 3 — Exact Lagally Mutual-Entrainment Force (2D Potential Flow)
On a circle $r = a$ centered at plume 1 $(x_c, 0)$, the horizontal potential flow is $\mathbf{u} = -\frac{E_1}{2\pi a}\hat{\mathbf{e}}_r + u_2 \hat{\mathbf{e}}_x$, where $u_2 = -\frac{E_2}{4\pi x_c}$ is the uniform ambient inflow induced by plume 2 (for $a \ll 2 x_c$).
- Momentum flux entering the circle: $-\oint u_x (\mathbf{u}\cdot\hat{\mathbf{e}}_r)\,a\,d\theta = E_1 u_2 \left(\frac{1}{2} + 1\right) = +\frac{3}{2} E_1 u_2$.
- Bernoulli pressure force on fluid inside circle ($p = -\frac{1}{2}|\mathbf{u}|^2$): $-\oint p \cos\theta\,a\,d\theta = +\frac{1}{2}\oint |\mathbf{u}|^2 \cos\theta\,a\,d\theta = -\frac{1}{2} E_1 u_2$.
- Net horizontal force: $F_x = +\frac{3}{2} E_1 u_2 - \frac{1}{2} E_1 u_2 = E_1 u_2 = -\frac{E_1 E_2}{4\pi x_c}$.
For two equal 2D Gaussian sink distributions of variance $\sigma^2 = r_1^2/4$, the difference vector $\mathbf{d} = \mathbf{r}_1 - \mathbf{r}_2 + 2 x_c \hat{\mathbf{e}}_x$ is 2D Gaussian with variance $2\sigma^2 = r_1^2/2$, giving the exact singularity-free force $F_x = -\frac{E_1 E_2}{4\pi x_c}(1 - e^{-4 x_c^2/r_1^2})$. $\square$

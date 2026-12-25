# PC-009453: Thickness–Bandwidth Limit for Finite Complex-Frequency Pulses on a Passive Absorber

## 1. Executive Summary & Main Answer

We study the thickness–bandwidth limit $d_{\inf}(\lambda_1, \lambda_2, \varepsilon; \sigma, T_p, T_w)$ for a planar, linear, passive, nonmagnetic ($\mu \equiv \mu_0$), time-invariant (LTI) layer of thickness $d$ on a perfect electric conductor (PEC) backplane. It is illuminated at normal incidence by a family of finite exponentially shaped pulses of fixed envelope rate $\sigma \in \mathbb{R}$, duration $T_p > 0$, and carrier wavelength $\lambda_0 \in [\lambda_1, \lambda_2]$, observed on a window $[0, T_w]$ under the uniform energy-reflection tolerance $E_{\mathrm{ref}}^{[0, T_w]}(\omega_0)/E_{\mathrm{inc}}(\omega_0) \le \varepsilon \in (0, 1)$.

**The main results hold for $\sigma T_p \gg 1$ and a window closing at the end of the pulse ($T_w = T_p$).** The infimum is computed exactly only for a relaxed (Faraday terminal-storage) class of layers. For physical slabs it is bracketed, with about 4% between the relaxed value and the vacuum-plus-sheet upper bound at $\sigma$ near $\omega_1$. The general finite-duration problem stays open.

1. **Moderate growth needs a thicker layer.** For $0 < \sigma < \sigma_{\mathrm{cross}}(\lambda_1, \lambda_2)$ in the computed cases, the required thickness is above the steady-state Rozanov bound $d_{\mathrm{Roz}} = (\lambda_2 - \lambda_1)|\ln\varepsilon|/(4\pi^2)$. The relaxed-class minimum peaks at **$2.301\,d_{\mathrm{Roz}}$** for the band $[\omega_1, \omega_2] = [1, 2]$ at $\varepsilon = 0.01$, **$6.269\,d_{\mathrm{Roz}}$** for $[1, 1.2]$, and **$1.581\,d_{\mathrm{Roz}}$** for $[1, 5]$. The thickening is supported by an analytic lower bound (Theorem 2, Corollary 2.1, for small $\sigma$ and bandwidth ratio below $2.84$) and by numerically checked dual certificates (Theorem 4).
2. **Thinning needs fast growth.** In the computed cases a layer beats $d_{\mathrm{Roz}}$ only once the growth rate exceeds about $\sigma_{\mathrm{cross}} \approx \frac{\pi^2 c}{\lambda_2 - \lambda_1} = \frac{\pi}{2(1/\omega_1 - 1/\omega_2)}$ (for example $\approx 3.04\,\omega_1$ for $[1,2]$ and $1.94\,\omega_1$ for $[1,5]$ at $\varepsilon = 0.01$). For fast growth the lower bound of Theorem 3 and the bare vacuum-gap upper bound bracket the infimum for physical slabs to within 6% at $\sigma = 5\omega_1$ ($0.5914$ to $0.6283\,d_{\mathrm{Roz}}$) and 1.5% at $\sigma = 10\omega_1$ ($0.3093$ to $0.3142\,d_{\mathrm{Roz}}$) on the band $[1,2]$ at $\varepsilon = 0.01$:
   $$d_{\inf}^{\mathrm{rel}}(\sigma) = \frac{c |\ln\varepsilon|}{4\sigma}\left[1 + O\!\left(\frac{\omega_1^2}{\sigma^2}\right)\right] \qquad (\sigma/\omega_1 \gg 1, \; \sigma T_p \gg 1, \; T_w = T_p).$$
   The thinnest layer in this regime is an empty gap in front of the conductor. It only delays the reflection, so nothing is absorbed.
3. **The energy is stored, then reflected after the window.** For every $\sigma > 0$ at $T_w = T_p$, the optimum in the relaxed class is lossless (Theorem 4(2)), so $1 - \varepsilon$ of the incident energy is stored at $t = T_w$ and radiated later. For every passive nonmagnetic LTI absorber, Theorem 5 gives a lower bound on the post-window reflection and stored energy:
   $$\sup_{\omega_0 \in [\omega_1, \omega_2]} \frac{E_{\mathrm{stored}}(T_w; \omega_0)}{E_{\mathrm{inc}}(\omega_0)} \ge \sup_{\omega_0 \in [\omega_1, \omega_2]} \frac{E_{\mathrm{ref}}^{(T_w, \infty)}(\omega_0)}{E_{\mathrm{inc}}(\omega_0)} \ge \big[\varepsilon_{\mathrm{all}}^{\min}(d; \sigma, T_p) - \varepsilon\big]_+.$$
   For the pulses tabulated here all-time absorption needs 10–42 $d_{\mathrm{Roz}}$ at $\varepsilon = 0.01$. For much faster pulses, whose spectrum lies far above the carrier band, it can fall below $d_{\mathrm{Roz}}$. In the tabulated fast-growth cases the late reflection is at least $22.9\%$ for any passive layer at $d = 0.628\,d_{\mathrm{Roz}}$, $\sigma = 5$, and $93.1\%\text{--}98.9\%$ in the simulated designs thinner than $d_{\mathrm{Roz}}$.
4. **Longer windows, decaying pulses, short pulses, real carriers.** Opening the window by $\Delta T = 2d/c$ removes the thinning in the simulated designs at $\sigma=5$ ($R_{\mathrm{in}}$ rises from $1\%$ to $89\%\text{--}98\%$). Very short pulses allow thinning by simple delay, $d_{\mathrm{vac}} = \frac{c T_p}{2}(1-\varepsilon)$ at $\sigma=0$, $T_w = T_p$. For real pulses, growth with $\sigma \gtrsim \omega_1$ makes the reflected fraction depend on the carrier phase.

---

## 2. Exact Mathematical Formulation & Normalization

We work in normalized vacuum units $c = 1$, $Z_0 = \sqrt{\mu_0/\varepsilon_0} = 1$ (restoring $c$ in final dimensional statements), so free-space wavelength is $\lambda = 2\pi c/\omega$ and the carrier band $[\lambda_1, \lambda_2]$ corresponds to angular frequencies $[\omega_1, \omega_2] = [2\pi c/\lambda_2, 2\pi c/\lambda_1]$.

A planar slab occupying $z \in [0, d]$ backed by a PEC at $z = d$ ($E(d, t) = 0$) is illuminated at normal incidence from vacuum $z < 0$ by an incident wave $x(t)$ producing reflected wave $y(t) = (S x)(t) = (h * x)(t)$, with boundary fields $E(0, t) = x(t) + y(t)$ and $H(0, t) = x(t) - y(t)$. In the Laplace domain ($s = \sigma + i\omega \in \mathbb{C}_+ := \{\operatorname{Re} s > 0\}$, convention $e^{st}$):
$$r(s) := \mathcal{L}[h](s) = \int_0^\infty h(t) e^{-st}\,dt, \qquad Y(s) := \frac{H(0, s)}{E(0, s)} = \frac{1 - r(s)}{1 + r(s)}.$$
Realness of the impulse response implies Schwarz symmetry $r(\bar s) = \overline{r(s)}$ and $Y(\bar s) = \overline{Y(s)}$; passivity and causality imply $r$ is a Schur function ($|r(s)| \le 1$ on $\mathbb{C}_+$) and $Y$ is symmetric positive-real ($\operatorname{Re} Y(s) \ge 0$ on $\mathbb{C}_+$).

### Rozanov's $4\pi^2$ Energy Normalization
For a nonmagnetic ($\mu_s = 1$) passive LTI PEC-backed slab, Rozanov's sum rule (Rozanov 2000; Goel 2026 [1], Eq. (1.1)) states
$$\int_0^\infty \ln\frac{1}{|r(i\omega)|}\,\frac{d\omega}{\omega^2} \le \frac{\pi d}{c} \quad \Longleftrightarrow \quad \int_0^\infty \ln\frac{1}{|r(\lambda)|}\,d\lambda \le 2\pi^2 d.$$
When the **energy** reflection ratio satisfies $|r(\lambda)|^2 \le \varepsilon$ on $[\lambda_1, \lambda_2]$, we have $\ln(1/|r(\lambda)|) = \frac{1}{2}|\ln(|r(\lambda)|^2)| \ge \frac{1}{2}|\ln\varepsilon|$, yielding
$$d \ge d_{\mathrm{Roz}}(\lambda_1, \lambda_2, \varepsilon) := \frac{(\lambda_2 - \lambda_1)|\ln\varepsilon|}{4\pi^2} = \frac{c|\ln\varepsilon|}{2\pi}\left(\frac{1}{\omega_1} - \frac{1}{\omega_2}\right).$$
This matches the problem statement's exact formula $d \ge (\lambda_2 - \lambda_1)|\ln\varepsilon|/(4\pi^2)$, with $\varepsilon \in (0, 1)$ the **energy** reflection ratio tolerance.

### Hierarchy of Passive Nonmagnetic LTI Slab Classes
We use four nested classes of thickness $d$:
1. **Faraday Terminal-Storage Class $\mathcal{A}_{\mathrm{Far}}(d)$** (Goel 2026 [1], Theorem 3.1): All causal passive LTI reflection functions obeying Faraday's magnetic flux bound $\operatorname{Re}[Y(s) - \frac{1}{ds}] \ge 0$ on $\mathbb{C}_+$, equivalently the Cauer–Herglotz representation
   $$Y(s) = \frac{1}{d s} + Y_{\mathrm{el}}(s), \qquad Y_{\mathrm{el}}(s) = \frac{c_0}{s} + G_0 + C_\infty s + \int_{(0,\infty)} \frac{s}{s^2 + \Omega^2}\,d\mu(\Omega)$$
   with $c_0, G_0, C_\infty \ge 0$ and nonnegative Borel measure $d\mu(\Omega) \ge 0$. Note $\mathcal{A}_{\mathrm{Far}}(d)$ does not enforce the relativistic vacuum floor $\varepsilon(\infty) \ge 1$.
2. **Relativistic Passive Nonmagnetic Class $\mathcal{A}_{\mathrm{rel}}(d) \subset \mathcal{A}_{\mathrm{Far}}(d)$:** All 1D Maxwell slabs on $z \in [0, d]$ with $\mu(z, s) \equiv 1$ and $\varepsilon(z, s) = 1 + \chi(z, s)$ obeying causal polarization passivity $\operatorname{Re}[s\chi(z, s)] \ge 0$ on $\mathbb{C}_+$ (front velocity $\le c$).
3. **Vacuum-Spacer + Passive-Sheet Class $\mathcal{A}_{\mathrm{VacSheet}}(d) \subset \mathcal{A}_{\mathrm{rel}}(d)$:** $Y(s) = \coth(sd/c) + Y_{\mathrm{el}}(s)$ with $Y_{\mathrm{el}}$ symmetric positive-real (Goel 2026 [1], Theorem 3.2).
4. **Multilayer Lorentz–Drude–Vacuum Class $\mathcal{A}_{\mathrm{ML}}(d) \subset \mathcal{A}_{\mathrm{rel}}(d)$:** Piecewise-uniform slabs of total thickness $\sum_\ell d_\ell = d$ with $\mu \equiv 1$ and strictly causal Herglotz permittivity $\varepsilon_\ell(s) = 1 + \frac{\sigma_\ell}{s} + \sum_m \frac{f_{\ell m}}{s^2 + 2\gamma_{\ell m} s + \Omega_{\ell m}^2}$ ($\sigma_\ell, f_{\ell m}, \gamma_{\ell m}, \Omega_{\ell m} \ge 0$).

Clearly $d_{\inf}^{\mathrm{Far}} \le d_{\inf}^{\mathrm{rel}} \le d_{\inf}^{\mathrm{VacSheet}}$ and $d_{\inf}^{\mathrm{rel}} \le d_{\inf}^{\mathrm{ML}}$.

### Incident Pulse Family & Exact 4-Way Energy Accounting
For fixed envelope rate $\sigma \in \mathbb{R}$ and duration $T_p > 0$, we analyze both complex analytic pulses $x_{\omega_0}(t) = e^{(\sigma + i\omega_0)(t - T_p)}\mathbf{1}_{[0, T_p]}(t)$ (normalized to unit amplitude at $t = T_p$ for $\sigma \ge 0$, or $e^{(\sigma + i\omega_0)t}\mathbf{1}_{[0, T_p]}(t)$ for $\sigma < 0$) and real physical pulses $x_{\omega_0}^{\mathrm{Re}}(t) = \operatorname{Re}[e^{i\phi} x_{\omega_0}(t)]$. For observation window $[0, T_w]$ ($T_w = T_p + \Delta T \ge T_p$), passive energy conservation splits the incident energy $E_{\mathrm{inc}} = \int_0^{T_p} |x(t)|^2\,dt$ into four exact fractions:
$$1 = \underbrace{\frac{E_{\mathrm{ref}}^{[0, T_w]}}{E_{\mathrm{inc}}}}_{R_{\mathrm{in}}} + \underbrace{\frac{E_{\mathrm{diss}}^{[0, T_w]}}{E_{\mathrm{inc}}}}_{D_{\mathrm{in}}} + \underbrace{\frac{E_{\mathrm{stored}}(T_w)}{E_{\mathrm{inc}}}}_{S_{T_w}}, \qquad S_{T_w} = \underbrace{\frac{E_{\mathrm{ref}}^{(T_w, \infty)}}{E_{\mathrm{inc}}}}_{R_{\mathrm{late}}} + \underbrace{\frac{E_{\mathrm{diss}}^{(T_w, \infty)}}{E_{\mathrm{inc}}}}_{D_{\mathrm{late}}}.$$

---

## 3. Main Theorems & Proofs

### Theorem 1 (Exact Finite-Duration Reduction to the Complex-Frequency Line $\operatorname{Re} s = \sigma$)
*Let $S : L^2(\mathbb{R}) \to L^2(\mathbb{R})$ be any causal, passive ($\|S\|_{L^2 \to L^2} \le 1$) LTI reflection operator with transfer function $r(s)$ on $\mathbb{C}_+$. For the finite exponentially growing pulse $x_{\omega_0}(t) = e^{(\sigma + i\omega_0)(t - T_p)}\mathbf{1}_{[0, T_p]}(t)$ ($\sigma > 0$) observed on $[0, T_p]$, the windowed energy reflection ratio $R_{\mathrm{in}}(\omega_0) = \|P_{[0, T_p]} S x_{\omega_0}\|_{L^2}^2 / \|x_{\omega_0}\|_{L^2}^2$ satisfies*
$$\left|\sqrt{R_{\mathrm{in}}(\omega_0)} - |r(\sigma + i\omega_0)|\right| \le \eta(\sigma T_p) := \frac{1}{\sqrt{e^{2\sigma T_p} - 1}}.$$
*Proof.* Decompose $x_{\omega_0} = x_\infty - x_{\mathrm{past}}$ where $x_\infty(t) = e^{(\sigma+i\omega_0)(t-T_p)}\mathbf{1}_{(-\infty, T_p]}(t)$ and $x_{\mathrm{past}}(t) = e^{(\sigma+i\omega_0)(t-T_p)}\mathbf{1}_{(-\infty, 0)}(t)$. By causality and time-invariance, $(S x_\infty)(t) = r(\sigma + i\omega_0) e^{(\sigma + i\omega_0)(t - T_p)}$ identically for all $t \le T_p$, hence $\|P_{[0, T_p]} S x_\infty\|_{L^2} = |r(\sigma + i\omega_0)|\,\|x_{\omega_0}\|_{L^2}$. By passivity, $\|P_{[0, T_p]} S x_{\mathrm{past}}\|_{L^2} \le \|S x_{\mathrm{past}}\|_{L^2} \le \|x_{\mathrm{past}}\|_{L^2} = (2\sigma)^{-1/2} e^{-\sigma T_p}$. Dividing by $\|x_{\omega_0}\|_{L^2} = (2\sigma)^{-1/2}\sqrt{1 - e^{-2\sigma T_p}}$ and applying the reverse triangle inequality yields the exact bound. $\square$

*Remark (Real pulses).* For $x_{\omega_0}^{\mathrm{Re}}(t) = \cos(\omega_0 t + \phi) e^{\sigma(t - T_p)}\mathbf{1}_{[0, T_p]}(t)$ with $r(\sigma + i\omega_0) = |r| e^{i\alpha}$, direct integration of $\cos^2(\omega_0 t + \psi) e^{2\sigma t}$ shows that as $\sigma T_p \to \infty$,
$$\frac{1 - \rho}{1 + \rho} |r(\sigma + i\omega_0)|^2 \le R_{\mathrm{in}}^{\mathrm{Re}}(\omega_0, \phi) \le \frac{1 + \rho}{1 - \rho} |r(\sigma + i\omega_0)|^2, \qquad \rho := \frac{\sigma}{\sqrt{\sigma^2 + \omega_0^2}}.$$
What recovers $|r(\sigma + i\omega_0)|^2$ (to within $O(e^{-2\sigma T_p})$) is the **ratio of phase-averaged energies** $\langle E_{\mathrm{ref}}^{\mathrm{Re}}\rangle_\phi / \langle E_{\mathrm{inc}}^{\mathrm{Re}}\rangle_\phi = |r(\sigma + i\omega_0)|^2 + O(e^{-2\sigma T_p})$; by contrast, averaging the reflection *ratio* $R_{\mathrm{in}}^{\mathrm{Re}}(\phi)$ directly over $\phi \in [0, \pi)$ yields the strictly larger value (whenever $\sin\alpha \ne 0$)
$$\frac{1}{\pi}\int_0^\pi R_{\mathrm{in}}^{\mathrm{Re}}(\omega_0, \phi)\,d\phi \xrightarrow{\sigma T_p \to \infty} |r(\sigma + i\omega_0)|^2 \left[\cos(2\alpha) + \frac{1 - \cos(2\alpha)}{\sqrt{1 - \rho^2}}\right] \ge |r(\sigma + i\omega_0)|^2.$$
Thus for sub-cycle growth ($\sigma \gtrsim \omega_1$), real-pulse reflection depends sensitively on the carrier phase $\phi$ at $t = T_p$ (quantified in Section 4.4).

---

### Theorem 2 (Nevanlinna–Blaschke Thickness–Bandwidth Lower Bound in $\mathcal{A}_{\mathrm{Far}}(d)$)
*Let $r \in \mathcal{A}_{\mathrm{Far}}(d)$ satisfy $|r(\sigma + i\omega)|^2 \le \varepsilon \in (0, 1)$ for all $\omega \in [\omega_1, \omega_2]$ at $\sigma > 0$. Then for every nonnegative integrable weight function $w \ge 0$ supported on $[\omega_1, \omega_2]$ with $\int_{\omega_1}^{\omega_2} w(\omega)\,d\omega > 0$,*
$$d \ge d_{\mathrm{NB}}(\sigma; w) := \frac{c |\ln\varepsilon|}{2} \cdot \frac{\int_{\omega_1}^{\omega_2} w(\omega)\,d\omega}{\sup_{z \in \mathbb{C}_+} \Phi_{\mathrm{Bl}}[w](z; \sigma)},$$
*where for $z = x + i y \in \mathbb{C}_+$ ($x > 0, y \ge 0$),*
$$\Phi_{\mathrm{Bl}}[w](x + iy; \sigma) := \frac{x^2 + y^2}{2x} \int_{\omega_1}^{\omega_2} w(\omega)\left[\ln\left|\frac{\sigma + x + i(\omega - y)}{\sigma - x + i(\omega - y)}\right| + \ln\left|\frac{\sigma + x + i(\omega + y)}{\sigma - x + i(\omega + y)}\right|\right] d\omega.$$

*Proof.* Every Schur function $r(s)$ on $\mathbb{C}_+$ with $r(\bar s) = \overline{r(s)}$ admits the canonical Riesz–Herglotz–Nevanlinna factorization:
$$-\ln |r(s)| = \frac{1}{\pi}\int_{-\infty}^\infty \frac{\operatorname{Re} s}{(\operatorname{Re} s)^2 + (\operatorname{Im} s - u)^2}\,d\mu_\partial(u) + \sum_k \ln\left|\frac{s + \bar z_k}{s - z_k}\right| + 2\tau_\infty \operatorname{Re} s,$$
with an even nonnegative boundary measure $d\mu_\partial \ge 0$ (whose absolutely continuous part is $\ln(1/|r(iu)|)\,du$), conjugate-symmetric zeros $\{z_k\} \subset \mathbb{C}_+$, and singular delay parameter $\tau_\infty \ge 0$. From $\operatorname{Re}[Y(s) - \frac{c}{ds}] \ge 0$ on real $s = \epsilon \downarrow 0$, we have $r(\epsilon) \le -\frac{1 - d\epsilon/c}{1 + d\epsilon/c}$, hence $-\ln|r(\epsilon)| \le \frac{2d}{c}\epsilon + O(\epsilon^3)$. Dividing the factorization by $2\epsilon$ and taking $\epsilon \downarrow 0$ (by Fatou's lemma) yields the exact three-component thickness budget:
$$\frac{d}{c} \ge \frac{1}{\pi}\int_0^\infty \frac{d\mu_\partial(u)}{u^2} + \sum_{\operatorname{Im} z_k > 0} \frac{2\operatorname{Re} z_k}{|z_k|^2} + \sum_{\operatorname{Im} z_k = 0} \frac{1}{z_k} + \tau_\infty.$$
Multiply $-\ln|r(\sigma + i\omega)| \ge \frac{1}{2}|\ln\varepsilon|$ by $w(\omega)$ and integrate over $[\omega_1, \omega_2]$. Grouping conjugate pairs $(z_k, \bar z_k)$ (and noting that real zeros $y = 0$ have $\frac{1}{2}\Phi_{\mathrm{Bl}}(x; \sigma) \cdot \frac{2}{x} = \Phi_{\mathrm{Bl}}(x;\sigma) \cdot \frac{1}{x}$), the integral equals
$$\int_0^\infty \Phi_{\mathrm{out}}[w](u;\sigma)\,\frac{d\mu_\partial(u)}{\pi u^2} + \sum_{\operatorname{Im} z_k > 0} \Phi_{\mathrm{Bl}}[w](z_k;\sigma)\,\frac{2\operatorname{Re} z_k}{|z_k|^2} + \sum_{\operatorname{Im} z_k = 0} \Phi_{\mathrm{Bl}}[w](z_k;\sigma)\,\frac{1}{z_k} + \Phi_\infty[w](\sigma)\,\tau_\infty.$$
Direct limiting evaluations show that the boundary outer kernel $\Phi_{\mathrm{out}}[w](u; \sigma) = \lim_{x \downarrow 0} \Phi_{\mathrm{Bl}}[w](x + iu; \sigma)$ and the singular delay kernel $\Phi_\infty[w](\sigma) = 2\sigma \int_{\omega_1}^{\omega_2} w(\omega)\,d\omega = \lim_{x \to \infty} \Phi_{\mathrm{Bl}}[w](x; \sigma)$ are both boundary limits of $\Phi_{\mathrm{Bl}}[w](z; \sigma)$ on $\overline{\mathbb{C}_+}$. Thus every term's coefficient is bounded above by $M[w] := \sup_{z \in \mathbb{C}_+} \Phi_{\mathrm{Bl}}[w](z; \sigma)$, giving $\frac{1}{2}|\ln\varepsilon|\int_{\omega_1}^{\omega_2} w\,d\omega \le M[w]\,(d/c)$. $\square$

### Corollary 2.1 (Analytic Proof of Small-$\sigma$ Thickening Beyond Rozanov)
*Taking $w(\omega) = \omega^{-2}$ on $[\omega_1, \omega_2]$ yields $d_{\mathrm{NB}}(0^+; \omega^{-2}) = d_{\mathrm{Roz}}$ and the exact small-$\sigma$ expansion for every $x = \alpha\sigma$ with $0 < \alpha \le 1$ and $y \in (\omega_1, \omega_2)$:*
$$\Phi_{\mathrm{Bl}}[\omega^{-2}](\alpha\sigma + i y; \sigma) = \pi + \sigma\, S(y; \omega_1, \omega_2) + O(\sigma^2), \qquad S(y; \omega_1, \omega_2) := \left[-\frac{2}{w} - \frac{2w}{w^2 - y^2} - \frac{2}{y}\ln\frac{|w - y|}{w + y}\right]_{w=\omega_1}^{w=\omega_2},$$
*(while for $\alpha > 1$, the leading term is $\pi/\alpha < \pi$). Whenever the bandwidth ratio satisfies $\beta = \omega_2/\omega_1 < \beta_* = 2.839750\ldots$ (the unique root of $\max_{y \in (1, \beta_*)} S(y; 1, \beta_*) = 0$), we have $S_{\max} := \max_{y \in (\omega_1, \omega_2)} S(y; \omega_1, \omega_2) < 0$ strictly, proving analytically that for all sufficiently small $\sigma > 0$,*
$$d_{\inf}^{\mathrm{Far}}(\sigma) \ge d_{\mathrm{NB}}(\sigma; \omega^{-2}) = d_{\mathrm{Roz}}\left[1 + \frac{|S_{\max}|}{\pi}\,\sigma + O(\sigma^2)\right] > d_{\mathrm{Roz}}.$$
*For example, on the octave band $[1, 2]$, $S_{\max} = -2.135425$ at $y = 1.6221$, giving initial thickening slope $+0.6797\,\sigma$ in $d_{\mathrm{NB}}(\sigma; \omega^{-2})/d_{\mathrm{Roz}}$ (confirmed numerically to 8 digits). For wider bands $\beta \ge \beta_*$, optimizing the weight $w(\omega)$ via LP or using the exact Herglotz–Cauer dual (Theorem 4) gives thickening $d_{\inf}^{\mathrm{Far}}(\sigma) > d_{\mathrm{Roz}}$ in the tested bands (e.g., $1.581\,d_{\mathrm{Roz}}$ at $\sigma = 0.5$ on $[1, 5]$).*

---

### Theorem 3 (Poynting–Variational Lower Bound and Fast-Growth Asymptotics in $\mathcal{A}_{\mathrm{rel}}(d)$)
*Every passive, causal, nonmagnetic relativistic slab in $\mathcal{A}_{\mathrm{rel}}(d)$ ($\mu \equiv 1$, $\varepsilon(z, s) = 1 + \chi(z, s)$ with $\operatorname{Re}[s\chi(z, s)] \ge 0$ on $\mathbb{C}_+$) obeys*
$$\operatorname{Re} Y(s) \ge \frac{\operatorname{Re} s}{|s|} \coth\!\left(\frac{|s| d}{c}\right) \qquad \forall s \in \mathbb{C}_+. \tag{3.1}$$
*In particular:*
1. *Along the real axis $s = \sigma > 0$: $Y(\sigma) \ge \coth(\sigma d/c)$, equivalently $-1 \le r(\sigma) \le -e^{-2\sigma d/c}$ (i.e. $\ln(1/|r(\sigma)|) \le 2\sigma d/c$) for all $\sigma > 0$ and all $d > 0$.*
2. *If $|r(\sigma + i\omega)|^2 \le \varepsilon$ on $[\omega_1, \omega_2]$ ($\sigma > 0$), then $\operatorname{Re} Y(\sigma + i\omega_1) \le \frac{1+\sqrt{\varepsilon}}{1-\sqrt{\varepsilon}}$, yielding the closed-form lower bound*
   $$d \ge d_{\mathrm{rel}}(\sigma, \omega_1, \varepsilon) := \frac{c}{\sqrt{\sigma^2 + \omega_1^2}}\,\operatorname{arccoth}\!\left(\frac{\sqrt{\sigma^2 + \omega_1^2}}{\sigma}\cdot \frac{1 + \sqrt{\varepsilon}}{1 - \sqrt{\varepsilon}}\right). \tag{3.2}$$
3. *Combined with the bare vacuum-spacer upper bound $r_{\mathrm{vac}}(s) = -e^{-2sd/c}$ (which achieves $|r_{\mathrm{vac}}(\sigma+i\omega)|^2 = e^{-4\sigma d/c} \le \varepsilon$ for all $\omega \in \mathbb{R}$ at $d_{\mathrm{vac}} = \frac{c|\ln\varepsilon|}{4\sigma}$), the relativistic infimum is asymptotically exact at fast growth:*
   $$d_{\mathrm{rel}}(\sigma, \omega_1, \varepsilon) \le d_{\inf}^{\mathrm{rel}}(\sigma) \le \frac{c |\ln\varepsilon|}{4\sigma}, \qquad \frac{d_{\mathrm{rel}}}{d_{\mathrm{vac}}} = 1 - O\!\left(\frac{\omega_1^2}{\sigma^2}\right) \xrightarrow{\sigma/\omega_1 \to \infty} 1.$$

*Proof.* In normalized units $c = 1$, Maxwell's 1D equations $\partial_z E = -s H$ and $\partial_z H = -s(1 + \chi)E$ on $[0, d]$ with $E(d, s) = 0$ give the Poynting identity $\partial_z(E^* H) = -s^*|H|^2 - s(1+\chi)|E|^2$. Integrating over $[0, d]$ and taking the real part using $\operatorname{Re}[s\chi] \ge 0$ yields
$$\operatorname{Re}[E(0)^* H(0)] = \int_0^d \left[\operatorname{Re}(s)\left(|E|^2 + |H|^2\right) + \operatorname{Re}(s\chi)|E|^2\right] dz \ge \operatorname{Re}(s) \int_0^d \left(|E(z)|^2 + \frac{1}{|s|^2}|E'(z)|^2\right) dz.$$
For fixed $E(0) = E_0 \ne 0$ and $E(d) = 0$, the strictly convex quadratic functional $\mathcal{F}[E] = \int_0^d (|E|^2 + |s|^{-2}|E'|^2)\,dz$ has Euler–Lagrange equation $E'' = |s|^2 E$, uniquely minimized by $E_*(z) = E_0 \sinh(|s|(d-z))/\sinh(|s|d)$ with minimum value $\mathcal{F}[E_*] = |E_0|^2 |s|^{-1}\coth(|s|d)$. Dividing by $|E_0|^2$ gives (3.1). On the real axis $|s| = \sigma = \operatorname{Re} s$, $Y(\sigma) \ge \coth(\sigma d)$ implies $r(\sigma) = \frac{1-Y(\sigma)}{1+Y(\sigma)} \le \frac{1-\coth(\sigma d)}{1+\coth(\sigma d)} = -e^{-2\sigma d}$. Finally, $|r(s)|^2 \le \varepsilon \iff \big|Y(s) - \frac{1+\varepsilon}{1-\varepsilon}\big| \le \frac{2\sqrt{\varepsilon}}{1-\varepsilon} \implies \operatorname{Re} Y(s) \le \frac{1+\sqrt{\varepsilon}}{1-\sqrt{\varepsilon}}$; evaluating (3.1) at $s = \sigma + i\omega_1$ (the tightest point since $\frac{\sigma}{|s|}\coth(|s|d)$ decreases in $|s|$) and inverting $\coth$ gives (3.2). $\square$

*Note on finite duration $T_p$ (any $\sigma \in \mathbb{R}$):* At $T_w = T_p$, a bare vacuum spacer ($y(t) = -x(t - 2d/c)$) gives exact $R_{\mathrm{in}} = (e^{2\sigma(T_p - 2d/c)_+} - 1)/(e^{2\sigma T_p} - 1)$ (or $(1 - 2d/(c T_p))_+$ at $\sigma = 0$), yielding the closed-form universal upper bound
$$d_{\mathrm{vac}}(\sigma, T_p, \varepsilon) = \begin{cases} \dfrac{c}{2}\left[T_p - \dfrac{1}{2\sigma}\ln\!\left(1 + \varepsilon(e^{2\sigma T_p} - 1)\right)\right], & \sigma \ne 0, \\[6pt] \dfrac{c T_p}{2}(1 - \varepsilon), & \sigma = 0, \end{cases}$$
which smoothly connects ballistic delay ($d_{\mathrm{vac}} = \frac{c T_p}{2}(1-\varepsilon)$ for short pulses) to virtual-absorption delay ($d_{\mathrm{vac}} \to \frac{c|\ln\varepsilon|}{4\sigma}$ for growing pulses $\sigma T_p \gg 1$), while approaching $\frac{c T_p}{2}$ for decaying pulses ($\sigma < 0, |\sigma| T_p \gg 1$).

---

### Theorem 4 (Herglotz–Cauer Convex Program and Dual Lower Bound for $\mathcal{A}_{\mathrm{Far}}(d)$)
*For fixed $\sigma > 0$, $[\omega_1, \omega_2]$, and $\varepsilon \in (0, 1)$, let $c_\varepsilon = \frac{1+\varepsilon}{1-\varepsilon}$ and $R_\varepsilon = \frac{2\sqrt{\varepsilon}}{1-\varepsilon}$. The condition $|r(\sigma + i\omega)|^2 \le \varepsilon$ is identically the convex second-order cone constraint $|Y(\sigma + i\omega) - c_\varepsilon| \le R_\varepsilon$ linear in $(d^{-1}, G_0, C_\infty, d\mu)$. Consequently:*
1. *($\mathcal{A}_{\mathrm{Far}}$ Dual Certificate) For any finite set $\{s_k = \sigma + i\omega_k\}_{k=1}^K \subset \sigma + i[\omega_1, \omega_2]$ and complex weights $\{q_k\}_{k=1}^K \subset \mathbb{C}$ satisfying*
   $$c_{G_0} := \operatorname{Re}\sum_{k=1}^K \bar q_k \ge 0, \quad c_{C_\infty} := \operatorname{Re}\sum_{k=1}^K \bar q_k s_k \ge 0, \quad \Psi(\Omega) := \operatorname{Re}\sum_{k=1}^K \bar q_k \frac{s_k}{s_k^2 + \Omega^2} \ge 0 \;\;\forall \Omega \ge 0,$$
   *every $r \in \mathcal{A}_{\mathrm{Far}}(d)$ obeying $|r(s_k)|^2 \le \varepsilon$ ($k=1,\dots,K$) satisfies the exact lower bound*
   $$d \ge \frac{c\,\operatorname{Re}\sum_{k=1}^K \bar q_k / s_k}{\sum_{k=1}^K \left(c_\varepsilon \operatorname{Re}(\bar q_k) + R_\varepsilon |q_k|\right)}. \tag{4.1}$$
2. *(Purely Lossless Extreme-Point Optimality for all $\sigma > 0$) For every $\sigma > 0$ and any optimal dual certificate with $\Psi(0) = \operatorname{Re}\sum_k \bar q_k/s_k > 0$ and $c_{C_\infty} > 0$, every primal-optimal Herglotz–Cauer measure $d\mu^*$ is purely atomic (finitely many lossless Foster poles $\sum_m \frac{a_m s}{s^2 + \Omega_m^2}$) with $G_0^* = 0$ — i.e., zero dissipation.*

*Proof.* By the Cauer–Herglotz representation $Y(s) = \frac{1}{ds} + \frac{c_0}{s} + G_0 + C_\infty s + \int_{(0,\infty)} \frac{s}{s^2+\Omega^2} d\mu(\Omega)$ with $c_0, G_0, C_\infty, d\mu \ge 0$ (and noting $\Psi(0) = \operatorname{Re}\sum_k \bar q_k/s_k \ge 0$ handles $c_0/s$):
$$\frac{1}{d}\operatorname{Re}\sum_k \frac{\bar q_k}{s_k} \le \operatorname{Re}\sum_k \bar q_k Y(s_k) = \sum_k \left(c_\varepsilon \operatorname{Re}(\bar q_k) + \operatorname{Re}\big[\bar q_k(Y(s_k) - c_\varepsilon)\big]\right) \le \sum_k \left(c_\varepsilon \operatorname{Re}(\bar q_k) + R_\varepsilon |q_k|\right).$$
Dividing by the right-hand side (positive whenever the left-hand side is positive) gives (4.1). Strong conic duality yields zero gap between (4.1) and the cutting-plane primal SOCP. For part (2), since $\operatorname{Re} s_k = \sigma > 0$, $\Omega \mapsto \Psi(\Omega) = \operatorname{Re}\sum_{k=1}^K \bar q_k \frac{s_k}{s_k^2+\Omega^2}$ extends to a non-identically-zero ($\Psi(0) > 0$) real-analytic rational function on the strip $|\operatorname{Im}\Omega| < \sigma$ with asymptotic tail $\Psi(\Omega) \sim c_{C_\infty}/\Omega^2 > 0$ as $\Omega \to \infty$; by the identity theorem, $\Psi$ has at most finitely many zeros on $[0, \infty)$, so complementary slackness $\int_{(0,\infty)}\Psi(\Omega)\,d\mu^*(\Omega) = 0$ forces $d\mu^*$ to be purely atomic (finite Foster poles). Furthermore, since $\frac{2}{\pi}\int_0^\infty \frac{s_k}{s_k^2 + \Omega^2}\,d\Omega = 1$ for every $\operatorname{Re} s_k > 0$, multiplying by $\bar q_k$, summing, and taking real parts yields the exact identity
$$c_{G_0} = \operatorname{Re}\sum_{k=1}^K \bar q_k = \frac{2}{\pi}\int_0^\infty \Psi(\Omega)\,d\Omega > 0$$
(strictly positive because $\Psi \ge 0$ is continuous with $\Psi(0) > 0$). Complementary slackness $c_{G_0} G_0^* = 0$ therefore forces $G_0^* = 0$ identically for all $\sigma > 0$. $\square$

---

### Theorem 5 (All-Time Multi-Carrier Water-Filling Floor and Late-Reflection Bound)
*Let $x_{\omega_0}(t)$ be any finite-energy pulse family supported on $[0, T_p]$ with normalized one-sided spectral energy densities $\tilde W_{\omega_0}(u) = (|X_{\omega_0}(u)|^2 + |X_{\omega_0}(-u)|^2)/(2\pi E_{\mathrm{inc}}(\omega_0))$ on $u > 0$ ($\int_0^\infty \tilde W_{\omega_0}(u)\,du = 1$). Define the convex all-time multi-carrier Rozanov floor*
$$\varepsilon_{\mathrm{all}}^{\min}(d) := \inf_{\substack{0 < R(u) \le 1 \\ \frac{1}{2\pi}\int_0^\infty (-\ln R(u))\frac{du}{u^2} \le \frac{d}{c}}} \; \sup_{\omega_0 \in [\omega_1, \omega_2]} \int_0^\infty R(u)\,\tilde W_{\omega_0}(u)\,du. \tag{5.1}$$
*Then:*
1. *(Exactness in $\mathcal{A}_{\mathrm{Far}}(d)$) Every $r \in \mathcal{A}_{\mathrm{Far}}(d)$ satisfies $\sup_{\omega_0 \in [\omega_1,\omega_2]} E_{\mathrm{ref}}^{\mathrm{all\text{-}time}}(\omega_0)/E_{\mathrm{inc}}(\omega_0) \ge \varepsilon_{\mathrm{all}}^{\min}(d)$, and this infimum is sharp in $\mathcal{A}_{\mathrm{Far}}(d)$ via the outer Schur function $r(s) = -\exp\!\big(-\frac{1}{\pi}\int_0^\infty \frac{s(-\ln R^*(u))}{s^2+u^2}\,du\big)$ (generalizing Goel 2026 [1], Theorem 4.1 from a single pulse to a uniform-device carrier family).*
2. *(Stored-Energy and Late-Reflection Lower Bound) For any observation window $[0, T_w]$ ($T_w \ge T_p$), every $r \in \mathcal{A}_{\mathrm{Far}}(d)$ meeting $E_{\mathrm{ref}}^{[0, T_w]}(\omega_0)/E_{\mathrm{inc}}(\omega_0) \le \varepsilon$ across $[\omega_1, \omega_2]$ must satisfy*
   $$\sup_{\omega_0 \in [\omega_1, \omega_2]} \frac{E_{\mathrm{stored}}(T_w; \omega_0)}{E_{\mathrm{inc}}(\omega_0)} \ge \sup_{\omega_0 \in [\omega_1, \omega_2]} \frac{E_{\mathrm{ref}}^{(T_w, \infty)}(\omega_0)}{E_{\mathrm{inc}}(\omega_0)} \ge \big[\varepsilon_{\mathrm{all}}^{\min}(d) - \varepsilon\big]_+. \tag{5.2}$$
3. *(All-Time Divergence for Truncated Exponentials) Whenever $W_{\omega_0}(0) > 0$ (which holds for every truncated exponential pulse $e^{(\sigma + i\omega_0)t}\mathbf{1}_{[0, T_p]}(t)$ regardless of the sign of $\sigma$), achieving all-time reflection $\le \varepsilon$ requires $d_{\mathrm{all}} = \Theta(W_{\omega_0}(0)/\varepsilon)$ as $\varepsilon \to 0$ at fixed pulse parameters, which exceeds $d_{\mathrm{Roz}}$ for small enough $\varepsilon$. At fixed $\varepsilon$ this ordering can fail: for very fast pulses the spectrum lies far above the carrier band and the all-time floor can drop below $d_{\mathrm{Roz}}$.*

*Proof.* By Parseval's theorem and Rozanov's sum rule for $R(u) = |r(iu)|^2$, $\sup_{\omega_0} E_{\mathrm{ref}}^{\mathrm{all\text{-}time}}(\omega_0)/E_{\mathrm{inc}}(\omega_0) \ge \varepsilon_{\mathrm{all}}^{\min}(d)$. Since $E_{\mathrm{ref}}^{\mathrm{all\text{-}time}} = E_{\mathrm{ref}}^{[0, T_w]} + E_{\mathrm{ref}}^{(T_w, \infty)}$ and passivity on $(T_w, \infty)$ (where $x \equiv 0$) gives $E_{\mathrm{stored}}(T_w) = E_{\mathrm{ref}}^{(T_w, \infty)} + E_{\mathrm{diss}}^{(T_w, \infty)} \ge E_{\mathrm{ref}}^{(T_w, \infty)}$, subtracting $E_{\mathrm{ref}}^{[0, T_w]}/E_{\mathrm{inc}} \le \varepsilon$ yields (5.2). For part 3, note $\tilde W_{\omega_0}(u)$ is symmetric under $\sigma \mapsto -\sigma$ and continuous at $u = 0$ with $\tilde W_{\omega_0}(0) > 0$; by single-carrier water-filling (Goel [1], Thm. 4.1), cutting off $R(u) = 1$ below $u_c \sim (\pi d/c)^{-1}$ reflects at least $\int_0^{u_c} \tilde W_{\omega_0}(u)\,du \approx \tilde W_{\omega_0}(0)/(\pi d/c)$, forcing $d \gtrsim c\tilde W_{\omega_0}(0)/(\pi \varepsilon)$. $\square$

---

## 4. Quantitative Results & Verification

All computations are in `solve_pc009453.py` (data in `results_pc009453.json`, `table_complex_freq_bounds.csv`, and `table_time_domain_energy.csv`).

### 4.1 Complex-Frequency Thickness–Bandwidth Phase Diagram ($T_p \to \infty$, $T_w = T_p$)

All thicknesses below are normalized by the steady-state Rozanov bound $d_{\mathrm{Roz}} = \frac{c|\ln\varepsilon|}{2\pi}(\frac{1}{\omega_1} - \frac{1}{\omega_2})$. Every dual bound $d_{\mathrm{dual}}^{\mathrm{Far}}$ was checked on a 22,000-point frequency grid for $\min_{\Omega \ge 0}\Psi(\Omega) \ge 0$, $c_{G_0} > 0$, $c_{C_\infty} > 0$, and agrees with the primal $d_{\mathrm{primal}}^{\mathrm{Far}}$ to the relative gap in the last column.

#### Primary Benchmark: Octave Band $[\omega_1, \omega_2] = [1, 2]$ ($\lambda_2/\lambda_1 = 2$), $\varepsilon = 0.01$ ($-20\text{ dB}$, $d_{\mathrm{Roz}} = 0.366468$)

| $\sigma$ | $d_{\mathrm{NB}}(\omega^{-2})/d_{\mathrm{Roz}}$ (Thm. 2) | $d_{\mathrm{NB}}^{\mathrm{opt}}/d_{\mathrm{Roz}}$ (Thm. 2) | $d_{\mathrm{rel}}/d_{\mathrm{Roz}}$ (Thm. 3) | $d_{\mathrm{dual}}^{\mathrm{Far}}/d_{\mathrm{Roz}}$ (Thm. 4) | $d_{\mathrm{primal}}^{\mathrm{Far}}/d_{\mathrm{Roz}}$ (Thm. 4) | $d_{\mathrm{VacSheet}}/d_{\mathrm{Roz}}$ | $d_{\mathrm{vac}}/d_{\mathrm{Roz}}$ | Lossy weight (%) | Primal–dual gap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 | 1.0000 | 1.0000 | 0.0000 | 1.0000 | 1.0195 | 1.0000 | $\infty$ | 100.00% | $1.9\times 10^{-2}$ |
| 0.05 | **1.0372** | 1.0502 | 0.1114 | **1.2238** | 1.2404 | 1.2478 | 62.8319 | 80.37% | $1.3\times 10^{-2}$ |
| 0.10 | **1.0801** | 1.2137 | 0.2215 | **1.4008** | 1.4057 | 1.4228 | 31.4159 | 64.42% | $3.5\times 10^{-3}$ |
| 0.20 | **1.1700** | 1.4493 | 0.4331 | **1.7010** | 1.7027 | 1.7248 | 15.7080 | **0.00%** | $9.9\times 10^{-4}$ |
| 0.50 | **1.3779** | 1.7711 | 0.9364 | **2.2569** | 2.2572 | 2.3623 | 6.2832 | **0.00%** | $1.6\times 10^{-4}$ |
| 1.00 | **1.4526** | 1.7218 | 1.2740 | **2.3006** | 2.3007 | 2.3972 | 3.1416 | **0.00%** | $1.3\times 10^{-5}$ |
| 2.00 | **1.1309** | 1.1921 | 1.1381 | **1.4831** | 1.4831 | 1.5550 | 1.5708 | **0.00%** | $2.7\times 10^{-6}$ |
| 3.00 | 0.7816 | 0.8199 | 0.8937 | **1.0100** | 1.0100 | 1.0472 | 1.0472 | **0.00%** | $1.7\times 10^{-6}$ |
| 5.00 | 0.4291 | 0.4592 | **0.5914** | 0.6016 | 0.6016 | **0.6283** | **0.6283** | **0.00%** | $8.5\times 10^{-7}$ |
| 10.00 | 0.1796 | 0.1935 | **0.3093** | 0.2559 | 0.2559 | **0.3142** | **0.3142** | **0.00%** | $3.6\times 10^{-7}$ |

**Observations from this table:**
- The apparent non-zero "Lossy weight" (`80.37%` at $\sigma = 0.05$, `64.42%` at $\sigma = 0.10$) in the fixed-grid primal SOCP is a discretization artifact because the fixed `Om_atoms` spacing ($\Delta\Omega = 0.0375 \sim \sigma$) causes continuous bin-averaged kernels to interpolate between discrete Foster poles. Refining the Foster-pole grid to $\Delta\Omega = 0.004 \ll \sigma$ gives lossless optima ($G_0^* = 0$, $d_{\mathrm{lossless}} = d_{\mathrm{with\,}G_0}$ to $\le 1.4\times 10^{-9}$: $0.4485$ at $\sigma = 0.05$ and $0.5134$ at $\sigma = 0.10$), consistent with Theorem 4(2).
- At $\sigma = 10.0$, the relativistic lower bound $d_{\mathrm{rel}} = 0.3093\,d_{\mathrm{Roz}}$ **strictly exceeds** the Faraday-only infimum $d_{\inf}^{\mathrm{Far}} = 0.2559\,d_{\mathrm{Roz}}$ (which exploits unphysical $\varepsilon(\infty) = 0$ front-speed $> c$) and brackets the bare vacuum gap $d_{\mathrm{vac}} = 0.3142\,d_{\mathrm{Roz}}$ to within **$1.55\%$** (at $\sigma = 5$ the bracket is 6%).
- For $\sigma \ge 3.0$, $d_{\inf}^{\mathrm{VacSheet}} = d_{\mathrm{vac}}$ to 5 digits: in these computations a passive surface sheet on top of a vacuum spacer does not beat the bare vacuum delay $r(s) = -e^{-2sd/c}$.

#### Cross-Bandwidth & Tolerance Scaling ($d_{\mathrm{dual}}^{\mathrm{Far}}/d_{\mathrm{Roz}}$ vs. $d_{\mathrm{rel}}/d_{\mathrm{Roz}}$ vs. $d_{\mathrm{vac}}/d_{\mathrm{Roz}}$)

| Benchmark | $d_{\mathrm{Roz}}$ | Peak $d_{\inf}^{\mathrm{Far}}/d_{\mathrm{Roz}}$ (at $\sigma$) | Crossover $\sigma_{\mathrm{cross}}$ ($d_{\inf}^{\mathrm{Far}} = d_{\mathrm{Roz}}$) | $\sigma = 5$: $(d_{\mathrm{rel}}, d_{\inf}^{\mathrm{Far}}, d_{\mathrm{vac}})/d_{\mathrm{Roz}}$ | $\sigma = 10$: $(d_{\mathrm{rel}}, d_{\inf}^{\mathrm{Far}}, d_{\mathrm{vac}})/d_{\mathrm{Roz}}$ |
|---|---:|---:|---:|---:|---:|
| Octave $[1, 2]$, $\varepsilon = 0.01$ | 0.3665 | **2.301** ($\sigma = 1.0$) | $\approx 3.04$ | (0.5914, 0.6016, 0.6283) | (**0.3093**, 0.2559, **0.3142**) |
| Octave $[1, 2]$, $\varepsilon = 0.10$ | 0.1832 | **2.463** ($\sigma = 1.0$) | $\approx 3.1$ | (0.6014, 0.6064, 0.6283) | (**0.3107**, 0.2879, **0.3142**) |
| Narrow $[1, 1.2]$, $\varepsilon = 0.01$ | 0.1222 | **6.269** ($\sigma = 1.0$) | $\approx 7.3$ ($\mathrm{rel}\approx 9.4$) | (**1.7741**, 1.6418, **1.8850**) | (**0.9279**, 0.6922, **0.9425**) |
| Wide $[1, 5]$, $\varepsilon = 0.01$ | 0.5863 | **1.581** ($\sigma = 0.5$) | $\approx 1.94$ | (0.3696, 0.3912, 0.3927) | (**0.1933**, 0.1890, **0.1963**) |

On the narrow band $[1, 1.2]$ at $\sigma = 5.0$, Theorem 3 proves $d_{\inf}^{\mathrm{rel}} \ge 1.7741\,d_{\mathrm{Roz}}$ (tightly bracketing $d_{\mathrm{vac}} = 1.8850\,d_{\mathrm{Roz}}$), and at $\sigma = 10.0$ it proves $d_{\inf}^{\mathrm{rel}} \in [0.9279, 0.9425]\,d_{\mathrm{Roz}}$, showing that narrowband pulses require an even higher sub-cycle growth rate $\sigma > \frac{\pi^2 c}{\lambda_2 - \lambda_1} \approx 9.42\,\omega_1$ to thin below $d_{\mathrm{Roz}}$.

---

### 4.2 Explicit Physical Passive Nonmagnetic Multilayer Designs ($\mu \equiv 1$, $[\omega_1, \omega_2] = [1, 2]$, $\varepsilon = 0.01$)

All designs strictly obey $\mu \equiv 1$ and causal Herglotz permittivity $\varepsilon_\ell(s) = 1 + \frac{\sigma_\ell}{s} + \sum_m \frac{f_{\ell m}}{s^2 + 2\gamma_{\ell m} s + \Omega_{\ell m}^2}$ on $z \in [0, d]$ backed by PEC:

| Design | Target $\sigma$ | Thickness $d$ | $d / d_{\mathrm{Roz}}$ | $\max_{\omega \in [1,2]} |r(\sigma+i\omega)|^2$ | Layer Structure (front $\to$ PEC: `frac`, $\sigma_\ell$, $(f_p, \gamma, \Omega_0)$) |
|---|---:|---:|---:|---:|---|
| **A** (3L steady) | 0.0 | 1.05392 | 2.8759 | 0.008800 | L0: 0.592, $\sigma$=0.031, (37.76, 4.63, 5.32); L1: 0.279, $\sigma$=1.881, (64.66, 2.09, 2.54); L2: 0.129, $\sigma$=5.650, (5.37, 5.80, 2.80) |
| **B** (3L mod. growth) | 1.0 | 0.92300 | **2.5186** | 0.009999 | L0: 0.776, $\sigma$=0.008, (14.80, 0.225, 5.65); L1: 0.031, $\sigma$=1.292, (25.07, 7.23, 5.12); L2: 0.192, $\sigma$=2.120, (33.71, 9.62, 5.71) |
| **C** (vacuum gap) | 5.0 | 0.23026 | **0.6283** | 0.010000 | Pure vacuum ($\varepsilon \equiv 1, \mu \equiv 1$) |
| **D** (2L lossy thin) | 5.0 | 0.26386 | **0.7200** | 0.009900 | L0: 0.946, $\sigma$=3.7e-5, (5.90, 0.156, 1.81); L1: 0.054, $\sigma$=0.133, (12.09, 0.774, 1.65) |
| **E** (vacuum gap) | 10.0 | 0.11513 | **0.3142** | 0.010000 | Pure vacuum ($\varepsilon \equiv 1, \mu \equiv 1$) |

**Design B** at $\sigma = 1.0$ achieves $2.5186\,d_{\mathrm{Roz}}$, within **$5.1\%$** of $d_{\inf}^{\mathrm{VacSheet}} = 2.3972\,d_{\mathrm{Roz}}$ and **$9.5\%$** of $d_{\inf}^{\mathrm{Far}} = 2.3007\,d_{\mathrm{Roz}}$, while **Design D** is a lossy Lorentz–Drude multilayer $28\%$ thinner than $d_{\mathrm{Roz}}$ at $\sigma = 5.0$, and **Designs C & E** (empty gaps, no absorption) are $37.2\%$ and $68.6\%$ thinner. In Design D most of the energy is also reflected after the window (Section 4.3).

---

### 4.3 Time-Domain Simulation and Energy Partition

Designs B–E were simulated in the time domain with two solvers: (1) a semi-discrete 1D Maxwell–Lorentz–Drude Yee/RK4 FDTD solver directly integrating $(E, H, P, J_P)$ on $z \in [0, d]$ with exact characteristic boundary condition $H(0,t) = 2x(t) - E(0,t)$ and exact spatial energy accounting; (2) a frequency-domain Bromwich-contour FFT inverse Laplace transform ($s = 0.15 + i\omega$, $N_{\mathrm{FFT}} = 32768$) plus exact Parseval all-time energy integration.

#### Carrier-Sweep Energy Partition and Theorem 5 Bound ($T_w = T_p = 8/\sigma$, $\omega_0 \in \{1.0, 1.25, 1.5, 1.75, 2.0\}$)

| Design | $\sigma$ | $d/d_{\mathrm{Roz}}$ | $\max R_{\mathrm{in}}^{\mathrm{FDTD}}$ | $\max R_{\mathrm{in}}^{\mathrm{FFT}}$ | $\max D_{\mathrm{in}}$ | $\min S_{T_w}$ (stored) | $\max R_{\mathrm{late}}^{\mathrm{FDTD}}$ (reflected later) | $D_{\mathrm{late}}$ ($\omega_0=1.5$) | **Thm. 5 LB** $[\varepsilon_{\mathrm{all}}^{\min}(d)-\varepsilon]_+$ | Max energy balance err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **B** (3L) | 1.0 | 2.5186 | 0.01003 | 0.01003 | 0.0293 | 0.9607 | **0.7622** | 0.2458 | **0.1758** | $4.7\times 10^{-4}$ |
| **C** (vac) | 5.0 | 0.6283 | 0.01000 | 0.01000 | 0.0000 | **0.9900** | **0.9891** | 0.0000 | **0.2293** | $8.6\times 10^{-4}$ |
| **D** (2L lossy) | 5.0 | 0.7200 | 0.00990 | 0.00990 | 0.0030 | **0.9872** | **0.9314** | 0.0489* | **0.2066** | $9.9\times 10^{-4}$ |
| **E** (vac) | 10.0 | 0.3142 | 0.01000 | 0.01000 | 0.0000 | **0.9900** | **0.9891** | 0.0000 | **0.2303** | $8.6\times 10^{-4}$ |

*\*Note:* For Design B ($\omega_0 = 1.5$), $D_{\mathrm{late}} = 0.2458$ with residual $S_{\mathrm{end}} = 4.47\times 10^{-4}$ at $T_{\max} = T_p + 12$; for Design D ($\omega_0 = 1.5$), $D_{\mathrm{late}} = 0.0489$ on $[T_p, T_p + 6]$ with residual stored energy $S_{\mathrm{end}} = 0.0077$ still decaying (long-time asymptotic $D_{\mathrm{late}} \approx 0.0548$). (Note also that Theorem 5 lower bounds in the table are evaluated on $u \in [10^{-3}, 150]$, omitting a small positive $u > 150$ spectral tail of $2.1\%$ at $\sigma = 5$ and $4.2\%$ at $\sigma = 10$, which makes the reported lower bounds strictly valid and conservative by $\sim 0.003\text{--}0.007$.)

*Cross-checks & Convergence:*
- At $\omega_0 = 1.5$, FDTD vs. Bromwich FFT agree on $R_{\mathrm{in}}$ to $< 10^{-6}$ across all designs (e.g., Design D: $r_{\mathrm{exact}}^2 = 0.009650$, $R_{\mathrm{in}}^{\mathrm{FDTD}} = 0.009651$, $R_{\mathrm{in}}^{\mathrm{FFT}} = 0.009651$), and on $R_{\mathrm{late}}$ to $< 0.3\%$ (Design D: $R_{\mathrm{late}}^{\mathrm{FDTD}} = 0.9298$ vs. Parseval $0.9328$). (The pointwise waveform $L^2$ norm over $[0, T_p+4d]$ shows $\sim 15\%$ localized Airy ringing right at the discontinuous step jump $t = T_p + 2d$, while smooth interior field amplitudes agree to $4 \times 10^{-5}$.)
- **Grid convergence (Design D, $\sigma = 5, \omega_0 = 1.5$):**
  - $N_z = 60$ ($\Delta t = 0.00220$): $R_{\mathrm{in}} = 0.009654$, $D_{\mathrm{in}} = 0.002982$, $S_{T_w} = 0.987364$, $R_{\mathrm{late}} = 0.929655$, energy balance error $8.2\times 10^{-10}$.
  - $N_z = 120$ ($\Delta t = 0.00110$): $R_{\mathrm{in}} = 0.009651$, $D_{\mathrm{in}} = 0.002981$, $S_{T_w} = 0.987368$, $R_{\mathrm{late}} = 0.929741$, energy balance error $6.1\times 10^{-11}$.
  - $N_z = 240$ ($\Delta t = 0.00055$): $R_{\mathrm{in}} = 0.009651$, $D_{\mathrm{in}} = 0.002980$, $S_{T_w} = 0.987369$, $R_{\mathrm{late}} = 0.929991$, energy balance error $9.1\times 10^{-11}$.
- **Physical interpretation of Design D:** Even when optimizing a lossy Lorentz–Drude multilayer slab at $d = 0.72\,d_{\mathrm{Roz}}$ ($\sigma = 5$) specifically to maximize dissipation, the layer can only afford $0.30\%$ in-window dissipation and $4.89\%$ post-window dissipation on $[T_p, T_p+6]$ ($\sim 5.5\%$ asymptotically)—leaving $98.7\%$ stored at $T_w$ and $93.1\%$ reflected later—because stronger front-layer loss causes immediate ($t=0$) impedance mismatch reflection that violates $R_{\mathrm{in}} \le 0.01$.

---

### 4.4 Finite Duration $T_p$, Window Overhang $\Delta T$, Real Pulses, Decaying Pulses, & Smooth Taper

1. **Finite duration $T_p$ (Theorem 1 check, Design D at $\sigma = 5, \omega_0 = 1.5$, $|r| = 0.09824$):**
   - $\sigma T_p = 0.5$: $R_{\mathrm{in}} = 0.00230$, $|\sqrt{R_{\mathrm{in}}} - |r|| = 0.0503 \le \eta = 0.7629$, $S_{T_w} = 0.9977$, $R_{\mathrm{late}} = 0.9736$.
   - $\sigma T_p = 2.0$: $R_{\mathrm{in}} = 0.00072$, $|\sqrt{R_{\mathrm{in}}} - |r|| = 0.0714 \le \eta = 0.1366$, $S_{T_w} = 0.9968$, $R_{\mathrm{late}} = 0.9443$.
   - $\sigma T_p = 5.0$: $R_{\mathrm{in}} = 0.00964$, $|\sqrt{R_{\mathrm{in}}} - |r|| = 0.00006 \le \eta = 0.00674$, $S_{T_w} = 0.9874$, $R_{\mathrm{late}} = 0.9298$.
   - $\sigma T_p = 8.0$: $R_{\mathrm{in}} = 0.00965$, $|\sqrt{R_{\mathrm{in}}} - |r|| = 0.00001 \le \eta = 0.00034$, $S_{T_w} = 0.9874$, $R_{\mathrm{late}} = 0.9298$.
   Every finite-$T_p$ simulation satisfies Theorem 1 with margin; moreover, at very short $\sigma T_p \le 2$ (where $T_p \lesssim 2d$), ballistic delay reduces $R_{\mathrm{in}}$ *below* $|r(\sigma+i\omega_0)|^2$ while driving $S_{T_w} \to 99.8\%$.
2. **Window overhang $\Delta T = T_w - T_p$ (Design C lossless vs. Design D lossy, $\sigma = 5, \omega_0 = 1.5, T_p = 1.6$):**
   - $\Delta T / (2d) = 0.00$: Design C $R_{\mathrm{in}} = 0.0100$ ($S_{T_w} = 0.9900$); Design D $R_{\mathrm{in}} = 0.00965$ ($S_{T_w} = 0.9874$).
   - $\Delta T / (2d) = 0.25$: Design C $R_{\mathrm{in}} = 0.0351$; Design D $R_{\mathrm{in}} = 0.0382$ (already $> 3.5\times$ tolerance).
   - $\Delta T / (2d) = 0.50$: Design C $R_{\mathrm{in}} = 0.1034$; Design D $R_{\mathrm{in}} = 0.1104$.
   - $\Delta T / (2d) = 1.00$: Design C $R_{\mathrm{in}} = 0.9777$ ($S_{T_w} = 0.0216$); Design D $R_{\mathrm{in}} = 0.8903$ ($S_{T_w} = 0.0934$).
   - $\Delta T / (2d) = 5.00$: Design C $R_{\mathrm{in}} = 0.9991$; Design D $R_{\mathrm{in}} = 0.9356$ ($D_{\mathrm{in}} = 0.0390$, $S_{T_w} = 0.0244$).
   Thus virtual-absorption thinning is strictly transient: the stored pulse exits on the timescale $\sim 2d/c$.
3. **Real physical pulse carrier-phase sensitivity ($\cos(\omega_0 t + \phi)e^{\sigma(t-T_p)}\mathbf{1}_{[0,T_p]}$ at $\omega_0 = 1.0$, swept over 9 uniform phases $\phi \in [0, \pi)$):**
   - Design B ($\sigma = 1.0$, $|r|^2 = 0.00997$): 9-pt $R_{\mathrm{in}}^{\mathrm{Re}} \in [0.00201, 0.04585]$ (ratio mean $0.01713$).
   - Design C ($\sigma = 5.0$, $|r|^2 = 0.01000$): 9-pt $R_{\mathrm{in}}^{\mathrm{Re}} \in [0.00107, 0.18029]$ (ratio mean $0.03000$; exact continuous-$\phi$ analytic range $[0.00046, 0.21704]$, ratio mean $0.02619$ per Theorem 1 Remark, while $\langle E_{\mathrm{ref}}^{\mathrm{Re}}\rangle_\phi / \langle E_{\mathrm{inc}}^{\mathrm{Re}}\rangle_\phi = 0.01000$).
   - Design D ($\sigma = 5.0$, $|r|^2 = 0.00990$): 9-pt $R_{\mathrm{in}}^{\mathrm{Re}} \in [0.00154, 0.15173]$ (ratio mean $0.02639$).
   Because $\sigma = 5 > \omega_0 = 1$ means less than one optical cycle occurs during the final $e$-folding time $1/\sigma$, a real cosine pulse whose peak falls near a zero crossing of $\cos(\omega_0 T_p + \phi)$ has much smaller $E_{\mathrm{inc}}$ than the delayed reflected peak, inflating worst-phase $R_{\mathrm{in}}^{\mathrm{Re}}$ by up to $\frac{1+\rho}{1-\rho}$. For uniform tolerance over *all* real carrier phases $\phi$, one simply replaces $\varepsilon$ by $\varepsilon_{\mathrm{eff}} = \varepsilon \frac{1-\rho}{1+\rho}$ in Theorems 2–4 (which increases $d_{\mathrm{vac}}$ by only $+\frac{c}{4\sigma}\ln\frac{1+\rho}{1-\rho}$, still $\ll d_{\mathrm{Roz}}$ at large $\sigma$).
4. **Growing ($\sigma > 0$) vs. flat ($\sigma = 0$) vs. decaying ($\sigma < 0$) pulses ($[\omega_1,\omega_2]=[1,2], \varepsilon = 0.01$):**
   - Decaying pulses ($\sigma = -1, T_p = 8$ and $\sigma = -5, T_p = 2$): $d_{\mathrm{vac}} = 10.91\,d_{\mathrm{Roz}}$ and $2.73\,d_{\mathrm{Roz}}$ (peak arrives at $t=0$, so Design C reflects $99.9\%$ inside $[0, T_p]$ with $S_{T_w} = 0.0000$). Even the thick steady-state absorber Design A ($2.88\,d_{\mathrm{Roz}}$) reflects $15.3\%$ ($\sigma = -1$) and $5.4\%$ ($\sigma = -5$) due to DC/low-frequency spectral tails ($\varepsilon_{\mathrm{all}}^{\min}(d_{\mathrm{Roz}}) = 0.372$ and $0.168$).
   - Short flat pulses ($\sigma = 0, T_p = 1.0$): $d_{\mathrm{vac}} = 1.351\,d_{\mathrm{Roz}}$; only when $c T_p / 2 < d_{\mathrm{Roz}}/(1-\varepsilon)$ (e.g., $T_p < 0.74$) does ballistic vacuum delay beat $d_{\mathrm{Roz}}$.
5. **Smoothly tapered growing pulse control (raised-cosine fall taper $t_{\mathrm{fall}}$ at $t = T_p$, Design C at $\sigma = 5, T_p = 2, \omega_0 = 1.5$):**
   - $t_{\mathrm{fall}} = 0.00$: $R_{\mathrm{in}} = 0.01000$, $S_{T_w} = 0.9900$.
   - $t_{\mathrm{fall}} = 0.05$ ($\sigma t_{\mathrm{fall}} = 0.25$): $R_{\mathrm{in}} = 0.01362$, $S_{T_w} = 0.9864$.
   - $t_{\mathrm{fall}} = 0.15$ ($\sigma t_{\mathrm{fall}} = 0.75$): $R_{\mathrm{in}} = 0.02462$, $S_{T_w} = 0.9754$.
   - $t_{\mathrm{fall}} = 0.60$ ($\sigma t_{\mathrm{fall}} = 3.00$): $R_{\mathrm{in}} = 0.21484$, $S_{T_w} = 0.7852$.
   Thinning persists whenever the turn-off taper is fast compared to the growth scale ($\sigma t_{\mathrm{fall}} \ll 1$), and degrades smoothly as $\sigma t_{\mathrm{fall}} \gtrsim 1$ (where the pulse peak moves inside the window, acting like an effective window overhang $\Delta T \sim t_{\mathrm{fall}}$).

---

## 5. Reproduction Command

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
  python3 solve_pc009453.py
```
Dependencies: `numpy`, `scipy`, `cvxpy` (with `CLARABEL` solver). Generates `results_pc009453.json`, `table_complex_freq_bounds.csv`, and `table_time_domain_energy.csv` (~10 min on 2 CPU cores).

---

## 6. Scope, Weakest Step, and What Remains Open

### Scope
The bounds are for $\sigma T_p \gg 1$ with the window closing at the end of the pulse. They apply to 1D normal-incidence reflection from linear, passive, nonmagnetic ($\mu \equiv \mu_0$), time-invariant planar layers of thickness $d$ on a PEC backplane under finite exponentially shaped pulses ($x_{\omega_0}(t) = e^{(\sigma+i\omega_0)t}\mathbf{1}_{[0,T_p]}(t)$, real cosine variants, and tapered controls).

### Weakest Step
1. **Finite-grid check of the dual witness $\Psi(\Omega)$ in Theorem 4:** Although we enforced a strictly positive margin $2\times 10^{-5}/(1+\Omega^2)$, applied an exact strictly-positive shift $q \mapsto q + t_{\mathrm{shift}}\mathbf{1}$, verified $\min\Psi(\Omega) \ge 0$ on 22,000 frequencies $\Omega \in [0, 10^4\max(\omega_2,\sigma)]$ plus $c_{G_0} > 0, c_{C_\infty} > 0$, we did not run exact symbolic Sturm-sequence root isolation on the rational function $\Psi(\Omega)$. (Theorems 2 and 3 do not use a numerical dual certificate.)
2. **Intermediate-$\sigma$ gap between $\mathcal{A}_{\mathrm{Far}}$ and $\mathcal{A}_{\mathrm{rel}}$:** At $\sigma \sim \omega_1$, our computed infimum is for $\mathcal{A}_{\mathrm{Far}}(d)$ ($2.301\,d_{\mathrm{Roz}}$ at $\sigma=1$ on $[1,2]$), while the tightest physical relativistic upper bound is $\mathcal{A}_{\mathrm{VacSheet}}(d)$ ($2.397\,d_{\mathrm{Roz}}$) and 3-layer Lorentz–Drude Design B ($2.519\,d_{\mathrm{Roz}}$)—leaving a $\sim 4\%$ gap for the intermediate-$\sigma$ relativistic infimum $d_{\inf}^{\mathrm{rel}}(\sigma)$.
3. **Finite $T_p$, overhang $\Delta T > 0$, and real carrier phase:** Our exact complex-frequency infima apply directly in the regime $\sigma T_p \gg 1$, $T_w = T_p$ (with explicit finite-$T_p$ error envelope $\eta(\sigma T_p)$ in Theorem 1); for small $\sigma T_p \lesssim 2$ or intermediate overhang $0 < \Delta T < 2d/c$, we provide closed-form upper bounds and FDTD/water-filling lower bounds rather than a single closed-form exact infimum across all $(\sigma, T_p, \Delta T, \phi)$.

### What Remains Open
- Determining whether any graded-index relativistic slab in $\mathcal{A}_{\mathrm{rel}}(d)$ can strictly beat $d_{\inf}^{\mathrm{VacSheet}}(\sigma)$ at intermediate $\sigma \sim \omega_1$, and computing the exact relativistic infimum $d_{\inf}^{\mathrm{rel}}(\sigma, T_p, T_w)$ for arbitrary intermediate window overhang $0 < \Delta T < 2d/c$ via finite-time passive-scattering operator optimization.
- Extending the shifted complex-frequency Rozanov theory to oblique incidence, magnetic layers ($\mu(\omega) \ne \mu_0$), non-PEC backings, and multi-port coherent virtual absorbers.

---

## 7. References

1. D. Goel, *Time-Varying Wave Absorption and Broadband Matching Obey Exact Universal Causal Limits*, Hexagon preprint `hexagon:2612.01883v1` (Dec 13, 2026), Theorems 3.1–3.2 (pp. 7–9) and Theorem 4.1 (p. 10).
2. S. Kim, A. Krasnok, and A. Alù, *Complex-frequency excitations in photonics and wave physics*, Science **387**, eado4128 (2025), p. 10 (Outlook on Rozanov bound) & Fig. 4 (virtual absorption).
3. M. Wang, Z. Li, M. S. Mirmoosa, and X. Wang, *Experimental Observation of Metasurface Absorption Beyond the Rozanov Bound via Temporal Modulation*, `arXiv:2611.38686` (Nov 2026), Abstract & Sec. II–IV.
4. O. D. Miller and F. Monticone, *Fundamental limits in photonics and electromagnetics: a tutorial*, `arXiv:2605.24738` (May 2026).

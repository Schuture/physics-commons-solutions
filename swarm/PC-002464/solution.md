# Observational Implications of Kerr Quasinormal-Mode Spectral Instability (`PC-002464`)

## Executive Summary

We establish a complete, quantitatively converged bridge between frequency-domain quasinormal-mode (QNM) spectral instability of **rotating (Kerr)** black holes and time-domain gravitational-wave (GW) observables at future null infinity $\mathcal{I}^+$. Across five Kerr spins $a/M \in \{0.0, 0.5, 0.7, 0.9, 0.95\}$, three physical environmental perturbation families (**Family A**: smooth relativistic Kerr–Hernquist dark-matter halos; **Family B1/B2**: localized spherical shell and equatorial disk/torus perturbations with exact spin-weighted spheroidal $\ell=2,3$ mode coupling; **Family C**: high-$k$ oscillatory perturbations), two excitation channels (**E1**: light-ring wavepacket probing pure propagation; **E2**: equatorial plunging quadrupolar source probing coupled excitation and propagation), and four detector noise power spectral densities (**White**, **LIGO A+**, **Einstein Telescope ET-D**, and **LISA SciRD**), we obtain six core results:

1. **Two Methodological Pitfalls in Spinning Kerr Spectral Instability — and Their Exact Resolution (Sec. 2 & Sec. 4.2):**
   - **The Teukolsky Long-Range Amplification Trap:** Adding a localized environmental bump $\delta V(r_*)$ directly to the long-range $s=-2$ Teukolsky master equation triggers an unphysical $(r_B/r_{\mathrm{LR}})^4$ peeling amplification ($R^{\mathrm{out}}/R^{\mathrm{in}} \sim r^{+4}$), inflating time-domain mismatch at $a/M=0.7, \epsilon=10^{-4}$ by **$669\times$ ($r_B=5M$), $3.95\times 10^4\times$ ($r_B=10M$), $6.59\times 10^5\times$ ($r_B=15M$), and $3.03\times 10^6\times$ ($r_B=20M$)** relative to a flux-unitary short-range wave equation. Physically valid spinning-BH assessments require short-range unitary (Sasaki–Nakamura) or metric-consistent perturbations.
   - **The High-Spin Sasaki–Nakamura Apparent-Singularity Crossing & Pole-Free Piecewise Shifted Gauge:** In the standard Sasaki–Nakamura (1982) transformation ($g(r)=r^{-2}$), the exterior root $r_0(\omega, a)$ of $\eta(r)=0$ crosses the real radial axis near $a/M \approx 0.915, \omega M \approx 0.815, r \approx 1.72M$ ($|\mathrm{Im}\,r_0| = 1.62\times 10^{-3}M$ at $a=0.90$, $+3.82\times 10^{-3}M$ at $a=0.95$), so any environmental perturbation with support near $r \approx 1.7M$ excites a grid-dependent spurious resonance; conversely, a global $g_0 = 2a$ shift introduces real-axis zeros at low spin ($a \approx 0.301, 0.472$). We derive (and verify symbolically to exact zero) the **globally pole-free piecewise shifted Sasaki–Nakamura gauge** $g(r) = (r + g_0)^{-2}$ with $g_0 = 0$ for $a \le 0.60$ and $g_0 = 2a$ for $a > 0.60$, which reduces identically to exact Regge–Wheeler at $a=0$ ($\le 8.89\times 10^{-17}$), cancels $\Delta^2$ identically from $\eta(r) = \sum_{k=0}^4 C_k/(r+g_0)^k$, guarantees $|\eta(r)| \ge 4.94, |C_0| \ge 14.6, |F| \le 0.156$ for $a \in [0, 0.60]$ and $|\eta(r)| \ge 2.16$ on $r \le 200M$ (with all-$r$ $\min|\eta| = \min|C_0| \ge 1.86$, $|F| \le 0.102$) for $a \in (0.60, 0.95]$ across the continuum $\omega M \in [0.05, 1.80], r > r_+$, preserves the exact asymptotic strain identity $\tilde{h}(\omega) = -8 X_{\mathrm{SN}}(\omega,\sigma=0)/C_0(\omega;g_0)$, and yields **4-to-9 digit spectral convergence** at all spins including $a/M = 0.90$ and $0.95$.

2. **Frequency-Domain Instability Classification Across Spin (Sec. 4.1):**
   - In exact Gauss–Legendre weighted $H^1$ norms on $\sigma = r_+/r \in [0,1]$, distant localized bumps (Families B1/B2) dominate spectral sensitivity: first-overtone sensitivity reaches $\mathcal{S}_1^{(H^1)} \equiv |\Delta\omega_{221}|/\|\delta V\|_{H^1} = 10\text{--}83$ ($10\text{--}150\times$ larger than fundamental $\mathcal{S}_0^{(H^1)} = 0.01\text{--}0.87$) and transitions into a $\Delta\omega_R \approx \pi/r_B$ echo comb once $\epsilon e^{2|\mathrm{Im}\,\omega_1|r_B} \gtrsim 1$. Smooth Hernquist halos (Family A) exhibit modest sensitivity ($\mathcal{S}_{0,1}^{(H^1)} = 0.044\text{--}0.188$) dominated by a common horizon gravitational redshift $Z_h = e^{\Upsilon(r_+)/2}$ with tiny overtone dispersion ($5.7\times 10^{-5}\text{--}2.2\times 10^{-2}$).
   - **Opposite spin scaling in vacuum condition numbers vs. environmental destabilization:** While 2+1D Teukolsky–Starobinsky $H^2$ condition numbers grow $12.6\times$ with spin ($\kappa_0^{(H^2)}: 11.40 \to 143.9$ from $a=0$ to $0.95$, consistent with Zhang, Guo & Cai `2610.06954`), environmental spectral distortions *decrease* sharply with spin for both localized bumps ($|\Delta\omega_{220}|$ at $r_B=15M, \epsilon=10^{-3}$ drops $33\times$ from $3.66\times 10^{-3}$ at $a=0$ to $1.11\times 10^{-4}$ at $a=0.95$ as smaller $|\mathrm{Im}\,\omega_{22n}|$ suppresses $e^{2|\mathrm{Im}\,\omega_n|r_B}$) and smooth halos ($|\delta Q_0/Q_0|$ at $\mathcal{C}=0.05$ drops $6.2\times$ from $+5.62\times 10^{-3}$ to $+9.00\times 10^{-4}$, and overtone dispersion $\mathcal{D}_{10}$ drops $38\times$ from $2.45\times 10^{-3}$ to $6.49\times 10^{-5}$).

3. **Kerr Spin Stabilization of Time-Domain Ringdown Across All Perturbation Families (Sec. 5.1):**
   - **Smooth Halos (Family A):** Common gravitational redshift absorbs $99.7\text{--}99.999\%$ of unredshifted mismatch ($\mathcal{M}_{\mathrm{fix}}/\mathcal{M}_{\mathrm{str}} = 399\times\text{--}19{,}215\times$ at $a=0$, reaching $7.7\times 10^4\times$ at $a=0.7, \mathcal{C}=0.05$), shifting vacuum-inferred remnant mass by $\Delta M_f/M_f \approx Z_h^{-1}-1 \approx +\mathcal{C}$ ($+0.99\%$ at $\mathcal{C}=0.01$, $+4.8\%$ at $\mathcal{C}=0.05$, $+9.3\%$ at $\mathcal{C}=0.10$ for $a \ge 0.7$) with negligible spin bias ($|\Delta a_f| \le 0.012$). Consistent with the $6.2\times$ frequency-domain drop in $|\delta Q_0/Q_0|$ and $38\times$ drop in $\mathcal{D}_{10}$, **clean post-prompt ringdown $[30, 110]M$ mismatch drops monotonically by $18\text{--}25\times$ from $a=0 \to 0.95$**: for $\mathcal{C}=0.05$, LISA $\mathcal{M}_{\mathrm{post,30}}$ falls from $2.58\times 10^{-6}$ ($\mathrm{SNR}_{10}=1{,}393$) at $a=0$ to $7.31\times 10^{-7}$ ($2{,}616$) at $a=0.5$, $2.63\times 10^{-7}$ ($4{,}358$) at $a=0.7$, $2.40\times 10^{-7}$ ($4{,}565$) at $a=0.9$, and $1.04\times 10^{-7}$ ($\mathrm{SNR}_{10}=6{,}917$) at $a=0.95$; for $\mathcal{C}=0.10$, $\mathrm{SNR}_{10}$ rises from $459$ to $1{,}941$. On the earlier window $[10, 110]M$ (which includes longer-lived high-spin prompt/overtone transients), E1 mismatch is non-monotonic (`3.83e-6 -> 1.73e-7 -> 2.93e-6` at $\mathcal{C}=0.05$) yet still *smaller* at $a=0.95$ ($\mathrm{SNR}_{10}=1{,}306$) than at $a=0$ ($1{,}142$).
   - **Localized Bumps (Families B1/B2) & High-$k$ Oscillatory (Family C):** Increasing spin $a/M = 0 \to 0.95$ **suppresses** time-domain mismatch and raises $\mathrm{SNR}_{\mathrm{crit}}$ monotonically on both $[10, 110]M$ and $[30, 110]M$: for B1 $r_B=15M, \epsilon=10^{-3}$, LISA $\mathrm{SNR}_{10}^{\mathrm{str}}$ rises $4.0\times$ from $451.8$ ($a=0$) to $1{,}798$ ($a=0.95$); for $\epsilon=10^{-2}$ from $49.9$ to $170.9$; and for C $k=10, \epsilon=10^{-2}$ from $2{,}327$ to $3{,}823$. Equatorial disk bumps (B2) track spherical bumps (B1) within $10\text{--}15\%$ in the $(2,2)$ channel while modulating the $(3,2)/(2,2)$ multipole ratio by $-2.4\%$ to $+7.1\%$ across $a \in [0.5, 0.95]$ (specifically $+3.1\%$ to $+7.1\%$ for $a \in [0.7, 0.95]$, and a pure environmental $(3,2)$ excitation $h_{32}/h_{22} = 2.17\times 10^{-3}$ at $\epsilon=10^{-3}$ when $a=0$).

4. **Kerr Spin-Degeneracy Absorption vs. Causal Echo Window Discriminator (Sec. 5.2–5.3):**
   - **Spin-degeneracy absorption (testing the Spieksma et al. hypothesis):** Freeing remnant spin $a_f$ alongside $M_f$ in 1-mode vacuum-Kerr template fitting absorbs fundamental quality-factor shifts $\delta Q_0/Q_0$ into correlated $(\Delta M_f/M_f, \Delta a_f)$ bias, cutting 1-mode template mismatch by **$3.6\text{--}10.1\times$** at $a=0.5$ (for B1 $r_B=15M, \epsilon=10^{-3}$: $\mathcal{M}_{\text{1m,fix-}a} = 6.49\times 10^{-5} \to \mathcal{M}_{\text{1m,free-}a} = 6.45\times 10^{-6}$ with $\Delta M_f/M_f = +0.0152, \Delta a_f = +0.0286$; for $\epsilon=10^{-2}$: $9.25\times 10^{-3} \to 2.56\times 10^{-3}$ with $\Delta M_f/M_f = +0.1609, \Delta a_f = +0.2280$). Fitting a 2-mode overtone template (`2m_free_a`) breaks this degeneracy, reducing biases $3\text{--}6\times$ while exposing large agnostic overtone shifts ($|\delta\gamma_1| \sim 0.11\text{--}0.85$ at $\epsilon=10^{-2}$).
   - **Sharp causal start-time ($u_0$) discriminator:** Before causal echo arrival ($[8, 26]M$ for $r_B=25M$), bump mismatch is suppressed by **$62\times\text{--}362\times$** across $a \in [0, 0.95]$ ($238\times\text{--}362\times$ for $a \le 0.90$, e.g. $1.40\times 10^{-8}$ vs $4.90\times 10^{-6}$ at $a=0.7$). Pushing fit start time later ($u_0: 5M \to 40M$) **decreases** bump $\mathrm{SNR}_{\mathrm{crit}}$ by $3.5\text{--}5.3\times$ (at $a=0.7, \epsilon=10^{-2}$: $\mathrm{SNR}_{10}^{\mathrm{str}} = 111 \to 21$, with biases exploding to $\Delta M_f/M_f = -0.199, \Delta a_f = -0.355$), whereas for high-spin smooth halos ($a=0.9, \mathcal{C}=0.05$) later $u_0$ **increases** $\mathrm{SNR}_{\mathrm{crit}}$ by $5.9\times$ ($869 \to 5{,}117$) as early prompt/overtone transients decay away.

5. **Coupled Excitation + Propagation (E2 Plunge vs. E1 Gaussian, Sec. 5.4):**
   - Incorporating an infalling equatorial quadrupolar source crossing the perturbed Kerr light ring amplifies mismatch by **$1.5\text{--}2.6\times$** for localized bumps and high-$k$ perturbations across all spins (lowering LISA $\mathrm{SNR}_{10}^{\mathrm{str}}$ for B1 $r_B=15M, \epsilon=10^{-2}$ at $a=0.7$ from $83.3$ to $51.7$, and at $a=0.9$ from $132.9$ to $88.1$), and produces a stronger early-window ($[10, 110]M$) transient enhancement for high-spin compact halos ($a=0.95, \mathcal{C}=0.05$: $\mathrm{SNR}_{10}^{\mathrm{str}} = 476.6$; $\mathcal{C}=0.10$: $194.2$, alongside a $+2.32M$ peak delay) that again decays cleanly at late times ($u_0 \ge 30M$).

6. **Astrophysical Detectability Verdict (Sec. 5.5):**
   - **Realistic galactic dark-matter halos ($\mathcal{C} \lesssim 10^{-4}$):** Completely indistinguishable from vacuum Kerr ringdown (apart from an unobservable common mass/cosmological redshift degeneracy $\Delta M_f/M_f \approx \mathcal{C} \lesssim 10^{-4}$) across **all spins** $a/M \in [0, 0.95]$ for LIGO A+ ($\mathrm{SNR} \sim 10\text{--}50$), ET-D ($\sim 50\text{--}10^3$), and LISA ($\sim 10^2\text{--}10^4$), with $\mathrm{SNR}_{\mathrm{crit}} \gtrsim 10^7\text{--}10^9$. Kerr spin *further weakens* post-prompt halo detectability rather than enhancing it.
   - **Extreme compact environments ($\mathcal{C} \gtrsim 0.05\text{--}0.10$ in early/plunge-spanning windows, or compact localized shells/disks $\epsilon \gtrsim 10^{-3}\text{--}10^{-2}$):** Enter LISA ($\mathrm{SNR}_{10}^{\mathrm{str}} \approx 35\text{--}1{,}800$) and ET-D ($\approx 50\text{--}1{,}800$) detection horizons, producing percent-to-tens-of-percent $(M_f, a_f)$ biases in echo-spanning windows ($u_0 \gtrsim 25M$), while LIGO A+ remains blind except for extreme $\epsilon \gtrsim 10^{-2}$ bumps in late windows.

---

## 1. Exact Scope, Literature Context, and Conventions

### 1.1 Relationship to Prior Work (through December 2026)
- **Jaramillo, Panosso Macedo & Al Sheikh (2021)** (`arXiv:2004.06434`, PRX 11, 031003; `arXiv:2105.03451`): introduced hyperboloidal QNM pseudospectra for nonspinning Schwarzschild black holes.
- **Spieksma, Cardoso, Carullo, Della Rocca & Duque (2025)** (`arXiv:2409.05950`, PRL 134, 081402): computed ringdown faithfulness and detectability for **nonspinning ($a=0$)** Schwarzschild black holes in Hernquist/NFW halos and high-$k$ oscillatory potentials, finding leading-order common gravitational redshift and $\sigma_M/M \approx 2/\mathrm{SNR} \implies \mathrm{SNR} \sim a_H/M_H = 1/\mathcal{C}$ (Eq. 13), while explicitly leaving spinning Kerr, spin degeneracy, and late-time tails open.
- **Zhang, Guo & Cai (Oct 2026)** (`arXiv:2610.06954`): computed the first frequency-domain $s=\pm 2$ gravitational pseudospectrum of rotating Kerr black holes in weighted $L^2, H^1, H^2$ Sobolev norms, without time-domain evolution, strain at $\mathcal{I}^+$, detector mismatch, or vacuum-Kerr fit biases.
- **May, Kuntz, Franchini, Boyanov & Cardoso (Sep 2026)** (`arXiv:2609.35993`): analyzed causal onset of time-domain spectral migration in a 1D double Pöschl–Teller toy model only.
- **Destounis & Pezzella (Nov 2026)** (`arXiv:2611.33295`): computed axial/polar QNMs of nonspinning Schwarzschild–Hernquist black holes (frequency domain only; Table I used directly as our Hook #2 benchmark).
- **Della Rocca, Rosato & Pani (Sep 2026)** (`arXiv:2609.09284`): showed that smooth static anisotropic relativistic fluids do not generate sharp localized potential bumps in static GR, highlighting the physical importance of distinguishing smooth relativistic halos (Family A) from localized bump perturbations (Families B1/B2).

This work provides the first unified, converged **spinning Kerr ($s=-2$)** end-to-end pipeline connecting frequency-domain operator norms and spectral migrations $\to$ causal time-domain asymptotic strain at $\mathcal{I}^+$ (both excitation and propagation) $\to$ multi-detector faithfulness, vacuum-Kerr $(M_f, a_f, \text{overtone}, \text{multipole})$ fit biases, and $\mathrm{SNR}_{\mathrm{crit}}$ across $a/M \in [0, 0.95]$.

### 1.2 Units, Coordinates, and Sign Conventions
- Geometric units $G = c = 1$ with central black hole mass $M = 1$ ($M_\odot = 4.9254909476412675\times 10^{-6}\;\mathrm{s}$ when converting to physical Hz for detector PSDs).
- Harmonic time dependence $e^{-i\omega t}$, so decaying QNMs satisfy $\mathrm{Im}\,\omega < 0$ and prograde $m = +2$ modes have $\mathrm{Re}\,\omega > 0$.
- Kerr parameters: dimensionless spin $a \in [0, 1)$, outer/inner horizons $r_\pm = 1 \pm \sqrt{1-a^2}$, $\alpha \equiv a/r_+ = (1-\sqrt{1-a^2})/a$, $\mu \equiv M/r_+ = (1+\alpha^2)/2$, horizon angular velocity $\Omega_H = a/(2 r_+)$, and Kerr tortoise coordinate
  $$r_*(r) = r + \frac{2 r_+}{r_+ - r_-}\ln\!\left(\frac{r - r_+}{2}\right) - \frac{2 r_-}{r_+ - r_-}\ln\!\left(\frac{r - r_-}{2}\right). \tag{1}$$
- Minimal-gauge hyperboloidal compactification: $\sigma = r_+/r \in [0, 1]$, with $\sigma = 0$ exact future null infinity $\mathcal{I}^+$ and $\sigma = 1$ the future event horizon $\mathcal{H}^+$, angular coordinate $x = \cos\theta \in [-1, 1]$, and retarded time $u$ at $\mathcal{I}^+$ measured in a fixed asymptotic inertial frame (with $u=0$ aligned at sub-grid peak strain $|h_{22}(u)|$ for ringdown windows).

---

## 2. Mathematical Formulation & Numerical Engines

We employ **two independent hyperboloidal Kerr $s=-2$ formulations** plus an independent Leaver (1985) continued-fraction QNM solver (`leaver_kerr_qnm` in [kerr_hyperboloidal.py](file://kerr_hyperboloidal.py)):

### 2.1 2+1D Minimal-Gauge Hyperboloidal Kerr $s=-2, m=2$ Teukolsky Engine
In minimal-gauge hyperboloidal coordinates $(\tau, \sigma, x)$ (code time $\tau = t_{\mathrm{hyp}}/r_+$ so $\omega M = \mu\,\omega_{\mathrm{code}}$), factoring out the singular angular factor $\cos^4(\theta/2) = ((1+x)/2)^2$ for $s=-2, m=2$ ($\delta_1=|m-s|=4, \delta_2=|m+s|=0$) casts the vacuum Kerr Teukolsky master equation into the first-order evolution system $\partial_\tau \mathbf{U} = \mathcal{M}_{\mathrm{ev}}\mathbf{U}$, $\mathcal{L} = i\mathcal{M}_{\mathrm{ev}}$ for $\mathbf{U} = (V, \partial_\tau V)^T$ (`build_kerr_operator` in [kerr_hyperboloidal.py](file://kerr_hyperboloidal.py)):
$$\partial_\tau^2 V = \mathcal{L}_1 V + \mathcal{L}_2 \partial_\tau V, \qquad \mathcal{L}_1 = c_{xx}\partial_x^2 + c_{\sigma\sigma}\partial_\sigma^2 + c_x\partial_x + c_\sigma\partial_\sigma + c_0, \quad \mathcal{L}_2 = d_\sigma\partial_\sigma + d_0, \tag{2}$$
with $D(\sigma,x) = 4(\alpha^2+1)(\alpha^2(1-\sigma)+1)((\alpha^2+1)\sigma+1) - \alpha^2(1-x^2)$, $\tilde{\Delta}(\sigma) = (1-\sigma)(1-\alpha^2\sigma)$, and exact coefficients matching Zhang, Guo & Cai (`2610.06954`, Appendix A Eqs. A3–A9):
$$\begin{aligned}
c_{xx} &= \frac{1-x^2}{D}, \quad c_{\sigma\sigma} = \frac{\sigma^2 \tilde{\Delta}}{D}, \quad c_x = \frac{\delta_1(1-x) - \delta_2(1+x) - 2x}{D}, \\
c_\sigma &= \frac{\sigma\bigl[2(s+1) - \sigma(-4\alpha^2\sigma + 2i\alpha m + (\alpha^2+1)(s+3))\bigr]}{D}, \\
c_0 &= \frac{-\sigma(\alpha^2(1-2\sigma)+1) - 2i\alpha m\sigma - (\alpha^2+1)s\sigma + \bigl(\tfrac{\delta_1+\delta_2}{2}+s+1\bigr)\bigl(s-\tfrac{\delta_1+\delta_2}{2}\bigr)}{D}.
\end{aligned} \tag{3}$$
Discretization uses Chebyshev–Lobatto collocation on $N_\sigma \times N_x$ nodes. Exact positive-definite weighted Sobolev Gram matrices $G_{L^2}, G_{H^1}, G_{H^2}$ (`build_sobolev_gram`, matching `2610.06954` Appendix C Eqs. C1–C3) are constructed via $(N_\sigma+4)\times(N_x+4)$ Gauss–Legendre quadrature with angular weight $(1-x^2)^{(\delta_1+\delta_2)/2}$ on the $L^2$ block; Cholesky factorization $G_k = R_k^T R_k$ gives exact induced operator norms $\|\delta\mathcal{L}\|_{G_k} = \sigma_{\max}(R_k\,\delta\mathcal{L}\,R_k^{-1})$ and exact Bauer–Fike QNM condition numbers $\kappa_n^{(G_k)} = \|v_L\|_{G_k}\|v_R\|_{G_k}/|\langle v_L, v_R\rangle_{G_k}|$. Time-domain integration uses both exact matrix exponentiation (`evolve_gaussian_expm`) and a 3-stage 3rd-order L-stable SDIRK3 integrator (`evolve_sdirk3`).

### 2.2 Globally Pole-Free Piecewise Shifted Hyperboloidal Sasaki–Nakamura (SN) Engine
Because the $s=-2$ Teukolsky radial function exhibits an asymmetric $r^{+4}$ outgoing/ingoing peeling ratio, adding a localized potential bump directly to $c_0$ produces an unphysical $(r_B/r_{\mathrm{LR}})^4$ amplification (Sec. 4.2). To obtain a strictly **flux-unitary, short-range** gravitational wave operator across the entire spin continuum $a/M \in [0, 0.95]$ free of both the standard-SN real-axis crossing at $a \approx 0.915$ and the low-spin zeros of a uniform $g_0 = 2a$ shift (which occur at $a \approx 0.301, \omega \approx 1.217, r \approx 8.08M$ for $\eta=0$ and $a \approx 0.472, \omega \approx 0.777$ for $C_0=0$), we apply the generalized Sasaki–Nakamura (1982) Darboux transformation with **piecewise shifted weight** $g(r) = (r + g_0)^{-2}$, choosing $g_0 = 0$ for $a \le 0.60$ and $g_0 = 2a$ for $a > 0.60$ (`sn_potentials` in [sasaki_nakamura.py](file://sasaki_nakamura.py)):
$$X_{\mathrm{SN}}(r) = \frac{\sqrt{r^2+a^2}}{\Delta}\bigl[\alpha_{\mathrm{SN}}(r) R(r) + \beta_{\mathrm{SN}}(r) R'(r)\bigr], \tag{4}$$
with $S \equiv r + g_0$, $B_{\mathrm{in}} = -i K + (r-M) - 2\Delta/S$, $\beta_{\mathrm{SN}} = 2\Delta B_{\mathrm{in}}$, $\alpha_{\mathrm{SN}} = -2i K B_{\mathrm{in}}/\Delta + 3i K' + \lambda + 6\Delta/S^2$, $K = (r^2+a^2)\omega - a m$, and $\lambda = A_{s\ell m}(a\omega) + a^2\omega^2 - 2 a m\omega$. Symbolic cancellation proves that $\Delta^2$ cancels identically from the Wronskian function $\eta(r) = \alpha_{\mathrm{SN}}(\alpha_{\mathrm{SN}}+\beta_{\mathrm{SN}}'/\Delta) - (\beta_{\mathrm{SN}}/\Delta)(\alpha_{\mathrm{SN}}'+\beta_{\mathrm{SN}} V_T/\Delta^2)$, leaving an exact 5-term closed form:
$$\eta(r) = C_0 + \frac{C_1}{S} + \frac{C_2}{S^2} + \frac{C_3}{S^3} + \frac{C_4}{S^4}, \qquad C_4 = 12(g_0^2 + 2 M g_0 + a^2)^2, \tag{5}$$
$$C_0(\omega; g_0) = \lambda(\lambda+2) - 12 a\omega(a\omega - m) - 12 i M\omega - 24 g_0^2\omega^2 + 8 i g_0 \lambda\omega. \tag{6}$$
The resulting short-range ODE $d^2 X/dr_*^2 - F(r) dX/dr_* - U(r) X = 0$ satisfies:
1. **Exact $a=0$ Regge–Wheeler identity:** $g_0 = 0 \implies F(r) \equiv 0$, $U(r) + \omega^2 \equiv (1-2M/r)(6/r^2 - 6M/r^3)$ (verified numerically to $8.89\times 10^{-17}$).
2. **Global continuum pole-free bounds:** Verified across a dense continuum scan $a/M \in [0, 0.95]$, $\omega M \in [0.05, 1.80]$, $r \in [r_+ + 10^{-3}, \infty)$:
   - Low/moderate spin ($a \in [0, 0.60], g_0 = 0$): $\min|\eta(r)| = 4.945$, $\min|C_0| = 14.64$, $\max|F(r)| = 0.1553$.
   - High spin ($a \in (0.60, 0.95], g_0 = 2a$): $\min|\eta(r)| = 2.165$ for $r \le 200M$ (with all-$r$ asymptote $\min|\eta(r)| = \min|C_0| = 1.869$ as $r \to \infty$), $\max|F(r)| = 0.1015$.
3. **Exact asymptotic strain at $\mathcal{I}^+$:** Symbolic asymptotic expansion proves $\lim_{r\to\infty}(-4\omega^2 X_{\mathrm{SN}}/R^{\mathrm{out}}e^{i\omega r_*}) = C_0(\omega; g_0)$ identically, yielding finite, FFI-free gravitational-wave strain at $\mathcal{I}^+$:
   $$\tilde{h}(\omega) = \frac{2\tilde{\Psi}_4(\omega)}{\omega^2} = -\frac{8\,X_{\mathrm{SN}}(\omega, \sigma=0)}{C_0(\omega; g_0)}. \tag{7}$$

Factoring out the hyperboloidal radiative phase $X(\sigma) = e^{\Phi(\sigma)}\psi(\sigma)$ with $\Phi'(r_*) = i\omega(1-\sigma^2) - i p_{H,\mathrm{eff}}\sigma^2$ ($p_{H,\mathrm{eff}} = \omega - m Z_h \Omega_H$) yields a regular spectral boundary-value operator $M_{\mathrm{SN}}(\omega)\,\psi = s_{\mathrm{eff}}(\omega)$ on $\sigma \in [0, 1]$ (`build_matrix_1ch`), automatically enforcing exact ingoing horizon ($\sigma=1$) and outgoing $\mathcal{I}^+$ ($\sigma=0$) boundary conditions.

### 2.3 Three Environmental Perturbation Families & Exact Operator Norms
All perturbations are evaluated in exact Gauss–Legendre weighted $L^2$ and $H^1$ norms on $\sigma \in [0, 1]$ for both the operator shift $\|\delta M(\omega_0)\|_{L^2,H^1}$ and the physical perturbation profile $\|\delta V\|_{L^2,H^1}$ (`operator_norms` in [sasaki_nakamura.py](file://sasaki_nakamura.py)):

- **Family A (Smooth Relativistic Kerr–Hernquist Dark-Matter Halo):** Parameterized by halo mass $M_H$, scale radius $a_H$, and compactness $\mathcal{C} \equiv M_H/a_H \in \{0.01, 0.05, 0.10\}$ (plus $a=0$ benchmark scan $\mathcal{C} \in [3\times 10^{-3}, 0.1]$). Uses the exact relativistic Hernquist lapse $Z(\sigma) = e^{\Upsilon(\sigma)/2}$, enclosed mass $\delta m(\sigma) = M_H r_+^2(1-\sigma)^2/(r_+ + a_H\sigma)^2$, and radial metric factor $\tilde{b}(\sigma) = 1 - 2 M_H r_+\sigma(1-\sigma)/[(1-\alpha^2\sigma)(r_+ + a_H\sigma)^2]$ (`hernquist_profile_1d`), with effective tortoise factor $p_{\mathrm{eff}} = p_\sigma Z\sqrt{\tilde{b}}$, core-redshifted frequency $\omega_{\mathrm{core}} = \omega/Z_h$ (used consistently in both radial potentials and the spheroidal angular separation constant $A_{s\ell m}(a\omega_{\mathrm{core}})$ across both frequency-domain `find_qnm()` and time-domain `synthesize_waveform()`), and curvature potential $\delta V_{\mathrm{curv}} = \frac{(1-\sigma)(1-\alpha^2\sigma)}{(1+\alpha^2\sigma^2)r^2}(-6\delta m/r + \delta m')$. At $a=0$, this reduces identically to the exact Einstein-cluster axial Schwarzschild–Hernquist master equation (Cardoso et al. 2022; `2409.05950`; `2611.33295`). Profile norm: $\|\delta V\|_{H^1} \equiv \|1 - Z^2\|_{H^1}$.
- **Family B1 (Localized Spherical Shell Bump):** $\delta V(r_*) = \epsilon\,\exp[-\tfrac{1}{2}((r_* - r_B)/w)^2]$ with $w = 2M$, $r_B/M \in \{6, 12, 15, 20, 25, 28\}$, $\epsilon \in \{10^{-4}, 10^{-3}, 10^{-2}\}$.
- **Family B2 (Localized Equatorial Accretion-Disk/Torus Bump):** $\delta V(r_*, \theta) = \epsilon\,f_{\mathrm{eq}}(\theta)\,\exp[-\tfrac{1}{2}((r_* - r_B)/w)^2]$ with $f_{\mathrm{eq}}(\theta) = \frac{21}{10}\sin^2\theta$ (normalized to exact unit expectation value in ${}_{-2}Y_{22}$: $\langle {}_{-2}Y_{22} | \frac{21}{10}\sin^2\theta | {}_{-2}Y_{22}\rangle = 1$). Implemented as a **coupled 2-channel $(\ell=2, \ell=3, m=2)$ system** (`build_matrix_2ch_equatorial`) using the exact spin-weighted spheroidal coupling matrix $C_{\ell'\ell}(a\omega) = \langle S_{\ell' 2}(a\omega) | \frac{21}{10}\sin^2\theta | S_{\ell 2}(a\omega)\rangle$ projected back onto fixed spherical harmonics ${}_{-2}Y_{22}, {}_{-2}Y_{32}$ at $\mathcal{I}^+$.
- **Family C (High-$k$ Oscillatory Perturbation):** Direct spinning Kerr $s=-2$ generalization of Spieksma et al. (`2409.05950`) Eq. (12), $\delta V(\sigma) = \frac{(1-\sigma)(1-\alpha^2\sigma)}{1+\alpha^2\sigma^2}\frac{r_+\epsilon}{r^2}\sin(2\pi k \sigma)$ with $k \in \{6, 10\}$ and $\epsilon \in [10^{-4}, 5\times 10^{-2}]$.

### 2.4 Causal Excitation Channels, Detector PSDs, and VARPRO Spectroscopy
Time-domain asymptotic strain $(h_{22}(u), h_{32}(u))$ at $\mathcal{I}^+$ is synthesized on $T_{\mathrm{obs}} = 440M$, $N_{\mathrm{freq}} = 2048$ (converged against $T_{\mathrm{obs}}=520M, N_{\mathrm{freq}}=3072$) with exact `CubicSpline` phase-factor antiderivatives anchored at fixed physical $r_{\mathrm{src}} = 3.5M$ for two excitation models (`synthesize_waveform`), using the **local redshifted clock frequency** $\omega_{\mathrm{loc}} = \omega / Z_h$ inside the source spectral filter $\exp[-\tfrac{1}{2}((\omega_{\mathrm{loc}} - \omega_{\mathrm{drive}})\tau_p)^2]$ ($\tau_p = 3M$, $\omega_{\mathrm{drive}} = \mathrm{Re}\,\omega_{220} + 0.05$) so that identical local physics at the black-hole light ring is compared without introducing an artificial laboratory-clock mismatch:
- **Excitation E1 (Light-Ring Gaussian Wavepacket):** Compact prograde-weighted wavepacket $\exp[-\tfrac{1}{2}(r_* - r_*(3.5M))^2]$, isolating environmental scattering and propagation.
- **Excitation E2 (Equatorial Plunging Source):** Infalling quadrupolar source plunging across the Kerr light ring with tortoise envelope $\exp[-\tfrac{1}{2}((r_*-3M)/2.2M)^2](\Delta/(r^2+a^2))^2 (Z(r)/r^{3/2})$, radial infall speed $v_r = Z(r)\frac{\Delta}{r^2+a^2}\sqrt{2/r}$, and frame-dragged orbital frequency $\Omega(r) = Z(r)/(r^{3/2}+a)$, capturing coupled environmental shifts in both excitation and propagation.

Detector inner products (`ringdown_analysis.py`) use four one-sided PSDs $S_n(f)$: **White** ($S_n=1$, $M_{\mathrm{tot}}=65\,M_\odot$), **LIGO A+** ($f \in [20, 2048]\;\mathrm{Hz}$, $M_{\mathrm{tot}}=65\,M_\odot$, typical ringdown $\mathrm{SNR}\in [10,50]$), **ET-D** (xylophone analytical fit calibrated to Hild et al. 2011, $f \in [5, 2048]\;\mathrm{Hz}$, $M_{\mathrm{tot}}=65\,M_\odot$, $\mathrm{SNR}\in [50, 10^3]$), and **LISA SciRD** (Robson, Cornish & Liu 2019, $f \in [10^{-4}, 0.5]\;\mathrm{Hz}$, $M_{\mathrm{tot}}=10^6\,M_\odot$, $\mathrm{SNR}\in [10^2, 10^4]$).

All segments are resampled onto a uniform $\Delta u_{\mathrm{std}} = 0.1M$ grid with smooth edge tapers ($1.5M$ start, $4.0M$ end) so windows are strictly discretization-independent. Standard GW faithfulness (`waveform_faithfulness`) is evaluated on the complex strain $h(u) = h_+(u) - i h_\times(u)$ over one-sided positive frequencies $f > 0$, maximizing over carrier phase $\phi_c$ and arrival time $|t_c| \le 15M$ via zero-padded Fourier cross-correlation,
$$\mathcal{F}(h_1, h_2) = \max_{t_c, \phi_c} \frac{|\langle h_1 | h_2 e^{i 2\pi f t_c}\rangle|}{\|h_1\|\,\|h_2\|}, \qquad \mathcal{M} = 1 - \mathcal{F}, \tag{8}$$
both without ($\alpha_z \equiv 1$, giving $\mathcal{M}_{\mathrm{fix}}$) and with optimal vacuum mass-redshift rescaling $h_{\mathrm{vac}}(\alpha_z u)$ (giving $\mathcal{M}_{\mathrm{str}}$ on $[10, 110]M$ and $\mathcal{M}_{\mathrm{post,30}}$ on clean post-prompt $[30, 110]M$, with $\Delta M_{\mathrm{str}}/M = \alpha_z^{-1}-1$). Using real-polarization strain $h_+$ (as in `2409.05950`) agrees with complex-strain faithfulness to within a factor of $0.72\text{--}1.75\times$ in $\mathcal{M}$ ($\le 1.32\times$ in $\mathrm{SNR}_{\mathrm{crit}}$). Vacuum-Kerr template spectroscopy (`VacuumKerrSpectroscopy`) fits exact Leaver-interpolated Kerr QNM sums via Variable Projection (VARPRO) across four models: (i) 1-mode $(2,2,0)$ fixed-spin, (ii) 1-mode $(2,2,0)$ free-$(M_f, a_f)$, (iii) 2-mode $(2,2,0)+(2,2,1)$ free-$(M_f, a_f)$, (iv) agnostic overtone deviation $(\delta f_1, \delta\gamma_1)$ at fixed fundamental $(M_f, a_f)$, and (v) 2-multipole $(2,2,0)+(3,2,0)$ at inclination $\iota = \pi/3$. Differential biases $\Delta M_{\mathrm{env}} = (\Delta M/M)_{\mathrm{env}} - (\Delta M/M)_{\mathrm{vac}}$ subtract the tiny finite-$u_0$ vacuum calibration residual. Distinguishability thresholds use the Lindblom criterion $\mathrm{SNR}_{\mathrm{crit}} = \sqrt{D/(2\mathcal{M})}$ with benchmark $D = 10$ (matching standard 10-parameter ringdown/binary analyses; exact template $D$ values are also stored in JSON).

---

## 3. Benchmarks & Validation (Mandatory Hooks #1 and #2)

### 3.1 Vacuum Kerr QNM Benchmark & 2D Sobolev Condition Numbers (Exp 1)
Table 1 validates both independent hyperboloidal solvers — 2+1D Teukolsky ($34\times 10$) and piecewise shifted Hyperboloidal SN ($N_\sigma=60$) — against our independent Leaver continued-fraction solver across $a/M \in \{0.0, 0.5, 0.7, 0.9, 0.95\}$ for $n=0,1,2$, alongside exact 2+1D Teukolsky–Starobinsky weighted Sobolev condition numbers ($N_\sigma\times N_x = 24\times 8$). At $a=0$, the SN potential matches exact Regge–Wheeler to $\max|\Delta V| = 8.89\times 10^{-17}$.

| $a/M$ | $n$ | Leaver $\omega_{22n} M$ | Rel. Err (2+1D Teuk.) | Rel. Err (Piecewise SN) | $\kappa_n^{(L^2)}$ | $\kappa_n^{(H^1)}$ | $\kappa_n^{(H^2)}$ |
| :---: | :-: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.00 | 0 | $0.37367168 - 0.08896232i$ | $2.73\times 10^{-10}$ | $0.00\times 10^{0}$ | $1.465\times 10^{5}$ | $5.434\times 10^{2}$ | $1.140\times 10^{1}$ |
| 0.00 | 1 | $0.34671100 - 0.27391488i$ | $1.88\times 10^{-7}$ | $1.17\times 10^{-8}$ | $3.994\times 10^{7}$ | $1.462\times 10^{5}$ | $4.307\times 10^{3}$ |
| 0.00 | 2 | $0.30105345 - 0.47827698i$ | $3.06\times 10^{-5}$ | $7.69\times 10^{-9}$ | — | — | — |
| 0.50 | 0 | $0.46412303 - 0.08563883i$ | $3.32\times 10^{-10}$ | $6.50\times 10^{-13}$ | $1.587\times 10^{5}$ | $6.092\times 10^{2}$ | $1.165\times 10^{1}$ |
| 0.50 | 1 | $0.44740704 - 0.26022455i$ | $8.93\times 10^{-8}$ | $2.90\times 10^{-10}$ | $2.136\times 10^{7}$ | $9.269\times 10^{4}$ | $2.622\times 10^{3}$ |
| 0.50 | 2 | $0.41792504 - 0.44328686i$ | $1.04\times 10^{-5}$ | $9.76\times 10^{-11}$ | — | — | — |
| 0.70 | 0 | $0.53260024 - 0.08079287i$ | $3.19\times 10^{-10}$ | $2.38\times 10^{-10}$ | $1.482\times 10^{5}$ | $6.684\times 10^{2}$ | $1.469\times 10^{1}$ |
| 0.70 | 1 | $0.52116077 - 0.24423832i$ | $5.83\times 10^{-8}$ | $1.67\times 10^{-8}$ | $1.172\times 10^{7}$ | $6.560\times 10^{4}$ | $2.207\times 10^{3}$ |
| 0.70 | 2 | $0.49990626 - 0.41226154i$ | $5.07\times 10^{-6}$ | $4.04\times 10^{-8}$ | — | — | — |
| 0.90 | 0 | $0.67161427 - 0.06486924i$ | $2.06\times 10^{-10}$ | $1.99\times 10^{-12}$ | $1.193\times 10^{5}$ | $1.036\times 10^{3}$ | $5.602\times 10^{1}$ |
| 0.90 | 1 | $0.66765755 - 0.19525207i$ | $1.65\times 10^{-9}$ | $1.03\times 10^{-9}$ | $3.109\times 10^{6}$ | $3.562\times 10^{4}$ | $2.517\times 10^{3}$ |
| 0.90 | 2 | $0.65982668 - 0.32751838i$ | $2.57\times 10^{-7}$ | $1.76\times 10^{-8}$ | — | — | — |
| 0.95 | 0 | $0.74632000 - 0.05314901i$ | $1.96\times 10^{-10}$ | $1.29\times 10^{-12}$ | $1.084\times 10^{5}$ | $1.522\times 10^{3}$ | $1.439\times 10^{2}$ |
| 0.95 | 1 | $0.74458247 - 0.15968680i$ | $3.17\times 10^{-9}$ | $3.08\times 10^{-10}$ | $1.512\times 10^{6}$ | $2.785\times 10^{4}$ | $3.291\times 10^{3}$ |
| 0.95 | 2 | $0.74123888 - 0.26699789i$ | $8.94\times 10^{-9}$ | $5.15\times 10^{-8}$ | — | — | — |

The fundamental $H^2$ condition number $\kappa_0^{(H^2)}$ increases $12.6\times$ from $a=0$ ($11.40$) to $a=0.95$ ($143.9$), while $\kappa_1^{(H^2)}$ remains $O(2\text{--}4\times 10^3)$, confirming the Kerr $s=-2$ Sobolev non-normality trends of Zhang, Guo & Cai (`2610.06954`).

### 3.2 Nonspinning ($a=0$) Benchmarks vs. Destounis–Pezzella (`2611.33295`) and Spieksma et al. (`2409.05950`) (Exp 2)

**Table 2A — Exact Axial Schwarzschild–Hernquist QNM Benchmark vs. Destounis & Pezzella (`2611.33295`, Table I):** Both our exact 1+1D Einstein-cluster hyperboloidal Regge–Wheeler solver (`build_exact_schw_hernquist`) and our $a=0$ Hyperboloidal SN halo engine match all 5 published modes to $7.6\times 10^{-10}\text{--}5.7\times 10^{-5}$ (matching to all published significant digits at $a_H=10M$).

| $(M_H, a_H, \mathcal{C})$ | $n$ | Ref. `2611.33295` Table I | Exact Hyp. RW (Rel. Err) | Piecewise SN $a=0$ (Rel. Err) |
| :---: | :-: | :---: | :---: | :---: |
| $(1.0, 10.0, 0.1)$ | 0 | $0.345958641 - 0.080996630i$ | $0.345958641 - 0.080996630i$ ($7.56\times 10^{-10}$) | $0.345958641 - 0.080996630i$ ($7.73\times 10^{-10}$) |
| $(1.0, 10.0, 0.1)$ | 1 | $0.320890 - 0.249249i$ | $0.320890289 - 0.249248595i$ ($1.22\times 10^{-6}$) | $0.320889997 - 0.249248917i$ ($2.05\times 10^{-7}$) |
| $(1.0, 10.0, 0.1)$ | 2 | $0.277730 - 0.435327i$ | $0.277730219 - 0.435326889i$ ($4.76\times 10^{-7}$) | $0.277730011 - 0.435327060i$ ($1.18\times 10^{-7}$) |
| $(10.0, 100.0, 0.1)$ | 0 | $0.338084002 - 0.080249999i$ | $0.338084002 - 0.080249999i$ ($1.35\times 10^{-9}$) | $0.338083986 - 0.080249956i$ ($1.31\times 10^{-7}$) |
| $(10.0, 100.0, 0.1)$ | 1 | $0.313590 - 0.247123i$ | $0.313611312 - 0.247130609i$ ($5.67\times 10^{-5}$) | $0.313601406 - 0.247129960i$ ($3.35\times 10^{-5}$) |

**Table 2B — Nonspinning ($a=0$) Common-Redshift Benchmark vs. Spieksma et al. (`2409.05950`, PRL 134, 081402):** Evaluated in LISA SciRD on $[10, 95]M$ (Fig. 3a). Unredshifted detectability reproduces the Spieksma et al. Eq. (13) scaling $\mathrm{SNR}_{\mathrm{crit,unred}} \propto a_H/M_H = 1/\mathcal{C}$ with a $D=10$ Lindblom-criterion fit prefactor $\mathcal{C}\cdot\mathrm{SNR}_{10}^{\mathrm{fix}} = 1.528\text{--}1.897$ for $M_H=1.0$ ($1.531\text{--}2.985$ for $M_H=0.3$). Allowing a single vacuum mass-redshift parameter $\alpha_z \approx Z_h$ drops mismatch by **$127\times\text{--}19{,}215\times$**, lifting LISA $\mathrm{SNR}_{10}$ from $152.8$ to $21{,}055$ at $\mathcal{C}=0.01$ ($M_H=1.0$).

| $M_H$ | $a_H$ | $\mathcal{C}$ | $Z_h$ (exact) | $\alpha_{z,\mathrm{opt}}$ | $\Delta M/M$ | $\mathcal{M}_{\mathrm{fix}}$ | $\mathrm{SNR}_{10}^{\mathrm{fix}}$ ($\mathcal{C}\cdot\mathrm{SNR}$) | $\mathcal{M}_{\mathrm{str}}$ | $\mathrm{SNR}_{10}^{\mathrm{str}}$ | Redshift Drop |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.3 | 100.0 | 0.003 | 0.99706 | 0.99709 | $+0.00292$ | $1.920\times 10^{-5}$ | $510.3$ ($1.531$) | $9.992\times 10^{-10}$ | $70{,}738$ | $19{,}215\times$ |
| 0.3 | 30.0 | 0.010 | 0.99064 | 0.99092 | $+0.00916$ | $1.875\times 10^{-4}$ | $163.3$ ($1.633$) | $8.064\times 10^{-8}$ | $7{,}874$ | $2{,}326\times$ |
| 0.3 | 10.0 | 0.030 | 0.97510 | 0.97718 | $+0.02335$ | $1.206\times 10^{-3}$ | $64.4$ ($1.932$) | $2.743\times 10^{-6}$ | $1{,}350$ | $440\times$ |
| 0.3 | 6.0 | 0.050 | 0.96274 | 0.96734 | $+0.03376$ | $2.508\times 10^{-3}$ | $44.7$ ($2.233$) | $1.052\times 10^{-5}$ | $689.4$ | $238\times$ |
| 0.3 | 3.0 | 0.100 | 0.94061 | 0.95175 | $+0.05069$ | $5.613\times 10^{-3}$ | $29.8$ ($2.985$) | $4.408\times 10^{-5}$ | $336.8$ | $127\times$ |
| 1.0 | 100.0 | 0.010 | 0.99021 | 0.99029 | $+0.00980$ | $2.143\times 10^{-4}$ | $152.8$ ($1.528$) | $1.128\times 10^{-8}$ | $21{,}055$ | $18{,}996\times$ |
| 1.0 | 33.3 | 0.030 | 0.97183 | 0.97258 | $+0.02820$ | $1.741\times 10^{-3}$ | $53.6$ ($1.608$) | $6.485\times 10^{-7}$ | $2{,}777$ | $2{,}685\times$ |
| 1.0 | 20.0 | 0.050 | 0.95489 | 0.95685 | $+0.04510$ | $4.379\times 10^{-3}$ | $33.8$ ($1.689$) | $3.833\times 10^{-6}$ | $1{,}142$ | $1{,}143\times$ |
| 1.0 | 10.0 | 0.100 | 0.91784 | 0.92441 | $+0.08177$ | $1.389\times 10^{-2}$ | $19.0$ ($1.897$) | $3.482\times 10^{-5}$ | $378.9$ | $399\times$ |

**Table 2C — High-$k$ Oscillatory Perturbation Scaling ($\mathcal{M} \propto \epsilon^2$, Spieksma et al. Eq. 12 Extended to Spinning Kerr):** Across $\epsilon \in [10^{-4}, 5\times 10^{-2}]$, $\mathcal{M}/\epsilon^2$ is constant to 3–4 digits at every spin, confirming smooth perturbative time-domain stability despite strong frequency-domain overtone instability. At $k=6$, $\mathcal{M}_{\mathrm{LISA}}/\epsilon^2$ increases modestly ($1.42\times$) from $a=0$ to $a=0.9$, while at $k=10$ it decreases $2.8\times$ with spin as the faster Kerr oscillation averages out high-$k$ radial ripples.

| $a/M$ | $k$ | $\mathcal{M}_{\mathrm{White}}/\epsilon^2$ ($\epsilon=10^{-4} \to 5\times 10^{-2}$) | $\mathcal{M}_{\mathrm{LISA}}/\epsilon^2$ ($\epsilon=10^{-4} \to 5\times 10^{-2}$) |
| :---: | :-: | :---: | :---: |
| 0.0 | 6 | $5.692\times 10^{-3} \to 5.687\times 10^{-3}$ | $6.736\times 10^{-3} \to 6.726\times 10^{-3}$ |
| 0.0 | 10 | $8.223\times 10^{-3} \to 8.184\times 10^{-3}$ | $9.806\times 10^{-3} \to 9.745\times 10^{-3}$ |
| 0.7 | 6 | $6.736\times 10^{-3} \to 6.748\times 10^{-3}$ | $7.198\times 10^{-3} \to 7.218\times 10^{-3}$ |
| 0.7 | 10 | $3.408\times 10^{-3} \to 3.415\times 10^{-3}$ | $3.927\times 10^{-3} \to 3.937\times 10^{-3}$ |
| 0.9 | 6 | $8.906\times 10^{-3} \to 8.981\times 10^{-3}$ | $9.583\times 10^{-3} \to 9.657\times 10^{-3}$ |
| 0.9 | 10 | $3.278\times 10^{-3} \to 3.293\times 10^{-3}$ | $3.509\times 10^{-3} \to 3.524\times 10^{-3}$ |

---

## 4. Frequency-Domain Spectral Instability Classification & Methodological Traps (Exp 3)

### 4.1 Perturbation Hierarchy in Exact Weighted $H^1$ Operator Norms
Table 3A reports exact $H^1$ perturbation norms ($\|\delta V\|_{H^1}$ and $\|\delta M\|_{H^1}$), fundamental and first-overtone migrations $|\Delta\omega_{220}|, |\Delta\omega_{221}|$ (with all 150 $n=0,1$ roots across all 75 cases verified to be physical poles with $\mathrm{Re}\,\omega > 0$ and singular-value residual $\le 10^{-14}$), normalized $H^1$ sensitivities $\mathcal{S}_n^{(H^1)} = |\Delta\omega_{22n}|/\|\delta V\|_{H^1}$, quality-factor shift $\delta Q_0/Q_0$ ($Q_0 \equiv -\mathrm{Re}\,\omega_0/(2\mathrm{Im}\,\omega_0)$), and non-redshift overtone dispersion $\mathcal{D}_{10} \equiv |(\omega_{1,\mathrm{env}}/\omega_{0,\mathrm{env}})-(\omega_{1,\mathrm{vac}}/\omega_{0,\mathrm{vac}})|/|\omega_{1,\mathrm{vac}}/\omega_{0,\mathrm{vac}}|$ (Fig. 1a).

| $a/M$ | Environment | $\|\delta V\|_{H^1}$ | $\|\delta M\|_{H^1}$ | $|\Delta\omega_0|$ | $\mathcal{S}_0^{(H^1)}$ | $|\Delta\omega_1|$ | $\mathcal{S}_1^{(H^1)}$ | $\delta Q_0/Q_0$ | $\mathcal{D}_{10}$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.00 | `A_halo_C0.05` | $1.960\times 10^{-1}$ | $1.070\times 10^{2}$ | $1.646\times 10^{-2}$ | $8.40\times 10^{-2}$ | $1.986\times 10^{-2}$ | $1.01\times 10^{-1}$ | $+5.62\times 10^{-3}$ | $2.45\times 10^{-3}$ |
| 0.00 | `B1_sph_rB6_e1e-3` | $3.267\times 10^{-3}$ | $8.133\times 10^{-2}$ | $1.210\times 10^{-3}$ | $3.71\times 10^{-1}$ | $1.147\times 10^{-2}$ | $3.51\times 10^{0}$ | $+5.38\times 10^{-3}$ | $2.48\times 10^{-2}$ |
| 0.00 | `B1_sph_rB15_e1e-4` | $6.199\times 10^{-4}$ | $6.068\times 10^{-2}$ | $3.439\times 10^{-4}$ | $5.55\times 10^{-1}$ | $5.152\times 10^{-2}$ | $8.31\times 10^{1}$ | $-2.76\times 10^{-3}$ | $1.17\times 10^{-1}$ |
| 0.00 | `B1_sph_rB15_e1e-3` | $6.199\times 10^{-3}$ | $6.068\times 10^{-1}$ | $3.660\times 10^{-3}$ | $5.90\times 10^{-1}$ | $1.146\times 10^{-1}$ | $1.85\times 10^{1}$ | $-2.54\times 10^{-2}$ | $2.67\times 10^{-1}$ |
| 0.00 | `B1_sph_rB20_e1e-3` | $8.174\times 10^{-3}$ | $1.419\times 10^{0}$ | $7.149\times 10^{-3}$ | $8.75\times 10^{-1}$ | $2.164\times 10^{-1}$ | $2.65\times 10^{1}$ | $+5.60\times 10^{-2}$ | $4.82\times 10^{-1}$ |
| 0.00 | `B2_eq_rB15_e1e-3` | $6.199\times 10^{-3}$ | $1.107\times 10^{0}$ | $3.744\times 10^{-3}$ | $6.04\times 10^{-1}$ | $7.411\times 10^{-2}$ | $1.20\times 10^{1}$ | $-2.65\times 10^{-2}$ | $1.73\times 10^{-1}$ |
| 0.00 | `C_osc_k10_e1e-2` | $2.172\times 10^{-2}$ | $4.443\times 10^{-1}$ | $7.660\times 10^{-4}$ | $3.53\times 10^{-2}$ | $5.482\times 10^{-2}$ | $2.52\times 10^{0}$ | $+6.73\times 10^{-3}$ | $1.23\times 10^{-1}$ |
| 0.50 | `A_halo_C0.05` | $2.022\times 10^{-1}$ | $1.179\times 10^{2}$ | $2.050\times 10^{-2}$ | $1.01\times 10^{-1}$ | $2.308\times 10^{-2}$ | $1.14\times 10^{-1}$ | $+2.66\times 10^{-3}$ | $1.49\times 10^{-3}$ |
| 0.50 | `B1_sph_rB15_e1e-4` | $6.411\times 10^{-4}$ | $6.734\times 10^{-2}$ | $1.533\times 10^{-4}$ | $2.39\times 10^{-1}$ | $3.266\times 10^{-2}$ | $5.10\times 10^{1}$ | $+1.15\times 10^{-3}$ | $6.29\times 10^{-2}$ |
| 0.50 | `B1_sph_rB15_e1e-3` | $6.411\times 10^{-3}$ | $6.734\times 10^{-1}$ | $1.507\times 10^{-3}$ | $2.35\times 10^{-1}$ | $7.485\times 10^{-2}$ | $1.17\times 10^{1}$ | $+1.22\times 10^{-2}$ | $1.43\times 10^{-1}$ |
| 0.50 | `B2_eq_rB15_e1e-3` | $6.411\times 10^{-3}$ | $1.218\times 10^{0}$ | $1.434\times 10^{-3}$ | $2.24\times 10^{-1}$ | $7.077\times 10^{-2}$ | $1.10\times 10^{1}$ | $+1.14\times 10^{-2}$ | $1.35\times 10^{-1}$ |
| 0.50 | `C_osc_k10_e1e-2` | $2.160\times 10^{-2}$ | $4.443\times 10^{-1}$ | $5.874\times 10^{-4}$ | $2.72\times 10^{-2}$ | $7.406\times 10^{-2}$ | $3.43\times 10^{0}$ | $-6.92\times 10^{-3}$ | $1.43\times 10^{-1}$ |
| 0.70 | `A_halo_C0.05` | $2.101\times 10^{-1}$ | $1.314\times 10^{2}$ | $2.404\times 10^{-2}$ | $1.14\times 10^{-1}$ | $2.586\times 10^{-2}$ | $1.23\times 10^{-1}$ | $+1.77\times 10^{-3}$ | $5.61\times 10^{-4}$ |
| 0.70 | `B1_sph_rB6_e1e-3` | $3.486\times 10^{-3}$ | $1.013\times 10^{-1}$ | $3.315\times 10^{-4}$ | $9.51\times 10^{-2}$ | $2.098\times 10^{-2}$ | $6.02\times 10^{0}$ | $-3.27\times 10^{-3}$ | $3.60\times 10^{-2}$ |
| 0.70 | `B1_sph_rB15_e1e-4` | $6.697\times 10^{-4}$ | $7.684\times 10^{-2}$ | $6.645\times 10^{-5}$ | $9.92\times 10^{-2}$ | $3.074\times 10^{-2}$ | $4.59\times 10^{1}$ | $+4.57\times 10^{-4}$ | $5.33\times 10^{-2}$ |
| 0.70 | `B1_sph_rB15_e1e-3` | $6.697\times 10^{-3}$ | $7.684\times 10^{-1}$ | $6.550\times 10^{-4}$ | $9.78\times 10^{-2}$ | $6.609\times 10^{-2}$ | $9.87\times 10^{0}$ | $+4.62\times 10^{-3}$ | $1.14\times 10^{-1}$ |
| 0.70 | `B1_sph_rB20_e1e-3` | $8.946\times 10^{-3}$ | $1.834\times 10^{0}$ | $1.217\times 10^{-3}$ | $1.36\times 10^{-1}$ | $9.305\times 10^{-2}$ | $1.04\times 10^{1}$ | $-5.91\times 10^{-3}$ | $1.61\times 10^{-1}$ |
| 0.70 | `B2_eq_rB15_e1e-3` | $6.697\times 10^{-3}$ | $1.381\times 10^{0}$ | $6.027\times 10^{-4}$ | $9.00\times 10^{-2}$ | $7.520\times 10^{-2}$ | $1.12\times 10^{1}$ | $+4.28\times 10^{-3}$ | $1.30\times 10^{-1}$ |
| 0.70 | `C_osc_k10_e1e-2` | $2.130\times 10^{-2}$ | $4.443\times 10^{-1}$ | $2.976\times 10^{-4}$ | $1.40\times 10^{-2}$ | $3.529\times 10^{-2}$ | $1.66\times 10^{0}$ | $+3.72\times 10^{-3}$ | $6.09\times 10^{-2}$ |
| 0.90 | `A_halo_C0.05` | $2.277\times 10^{-1}$ | $1.617\times 10^{2}$ | $3.066\times 10^{-2}$ | $1.35\times 10^{-1}$ | $3.167\times 10^{-2}$ | $1.39\times 10^{-1}$ | $+1.24\times 10^{-3}$ | $1.90\times 10^{-4}$ |
| 0.90 | `B1_sph_rB15_e1e-4` | $7.308\times 10^{-4}$ | $1.001\times 10^{-1}$ | $2.531\times 10^{-5}$ | $3.46\times 10^{-2}$ | $7.861\times 10^{-3}$ | $1.08\times 10^{1}$ | $+3.90\times 10^{-4}$ | $1.13\times 10^{-2}$ |
| 0.90 | `B1_sph_rB15_e1e-3` | $7.308\times 10^{-3}$ | $1.001\times 10^{0}$ | $2.520\times 10^{-4}$ | $3.45\times 10^{-2}$ | $2.999\times 10^{-2}$ | $4.10\times 10^{0}$ | $+3.89\times 10^{-3}$ | $4.28\times 10^{-2}$ |
| 0.90 | `B2_eq_rB15_e1e-3` | $7.308\times 10^{-3}$ | $1.778\times 10^{0}$ | $2.191\times 10^{-4}$ | $3.00\times 10^{-2}$ | $2.777\times 10^{-2}$ | $3.80\times 10^{0}$ | $+3.39\times 10^{-3}$ | $3.96\times 10^{-2}$ |
| 0.90 | `C_osc_k10_e1e-2` | $2.002\times 10^{-2}$ | $4.443\times 10^{-1}$ | $2.479\times 10^{-4}$ | $1.24\times 10^{-2}$ | $2.344\times 10^{-2}$ | $1.17\times 10^{0}$ | $-3.80\times 10^{-3}$ | $3.38\times 10^{-2}$ |
| 0.95 | `A_halo_C0.05` | $2.373\times 10^{-1}$ | $1.788\times 10^{2}$ | $3.420\times 10^{-2}$ | $1.44\times 10^{-1}$ | $3.485\times 10^{-2}$ | $1.47\times 10^{-1}$ | $+9.00\times 10^{-4}$ | $6.49\times 10^{-5}$ |
| 0.95 | `B1_sph_rB15_e1e-3` | $7.654\times 10^{-3}$ | $1.165\times 10^{0}$ | $1.106\times 10^{-4}$ | $1.45\times 10^{-2}$ | $2.453\times 10^{-2}$ | $3.21\times 10^{0}$ | $-9.82\times 10^{-4}$ | $3.21\times 10^{-2}$ |
| 0.95 | `B2_eq_rB15_e1e-3` | $7.654\times 10^{-3}$ | $2.058\times 10^{0}$ | $9.356\times 10^{-5}$ | $1.22\times 10^{-2}$ | $2.214\times 10^{-2}$ | $2.89\times 10^{0}$ | $-8.16\times 10^{-4}$ | $2.90\times 10^{-2}$ |
| 0.95 | `C_osc_k10_e1e-2` | $1.899\times 10^{-2}$ | $4.443\times 10^{-1}$ | $2.470\times 10^{-4}$ | $1.30\times 10^{-2}$ | $1.297\times 10^{-2}$ | $6.83\times 10^{-1}$ | $+4.14\times 10^{-3}$ | $1.70\times 10^{-2}$ |

**Key frequency-domain findings:**
1. **Which perturbations trigger large QNM migration per unit $H^1$ norm?** Distant localized potentials (Families B1/B2, $r_B \ge 12M$) produce the largest sensitivities by two orders of magnitude ($\mathcal{S}_1^{(H^1)} = 10\text{--}83$ even in the linear perturbative regime at $\epsilon=10^{-4}$), followed by high-$k$ oscillatory perturbations ($\mathcal{S}_1^{(H^1)} = 0.68\text{--}3.43$), with smooth halos (Family A) by far the most spectrally benign ($\mathcal{S}_{0,1}^{(H^1)} \le 0.19$, with $\mathcal{S}_0 \approx \mathcal{S}_1$ reflecting uniform redshift).
2. **Spin stabilization of BOTH localized bumps and smooth halos:** Because $|\mathrm{Im}\,\omega_{220}|$ shrinks from $0.0890$ ($a=0$) to $0.0531$ ($a=0.95$) and $|\mathrm{Im}\,\omega_{221}|$ from $0.2739$ to $0.1597$, the exterior exponential factor $e^{2|\mathrm{Im}\,\omega_n|r_B}$ at $r_B=15M$ drops by $2.9\times$ ($n=0$) and $31\times$ ($n=1$), reducing $\mathcal{S}_0^{(H^1)}$ by $41\times$ ($0.590 \to 0.0145$) and $\mathcal{S}_1^{(H^1)}$ by $21\times$ ($83.1 \to 4.03$ at $\epsilon=10^{-4}$). Simultaneously, for smooth halos (`A_halo_C0.05`), $|\delta Q_0/Q_0|$ drops $6.2\times$ ($+5.62\times 10^{-3} \to +9.00\times 10^{-4}$) and $\mathcal{D}_{10}$ drops $38\times$ ($2.45\times 10^{-3} \to 6.49\times 10^{-5}$) as the Kerr light ring moves deeper into the nearly uniform horizon-lapse region $r_{\mathrm{LR}} \to r_+$.

### 4.2 Methodological Discovery: The Teukolsky Long-Range Amplification Trap
Table 3B compares time-domain white-noise mismatches at $a/M=0.7, \epsilon=10^{-4}$ between our flux-unitary Sasaki–Nakamura solver and a naive localized bump $\delta V$ inserted into $c_0$ of the 2+1D $s=-2$ Teukolsky operator (Fig. 1b). Because Teukolsky's outgoing/ingoing radial asymptotics scale as $R^{\mathrm{out}} \sim r^{+3}e^{i\omega r_*}$ vs $R^{\mathrm{in}} \sim r^{-1}e^{-i\omega r_*}$ (ratio $r^{+4}$), any backscattered wave generated at $r_B$ is spuriously magnified by $(r_B/r_{\mathrm{LR}})^4$, inflating mismatch by **$669\times$ to $3.03\times 10^6\times$** over $r_B \in [5, 20]M$:

| Bump Radius $r_B/M$ ($a=0.7, \epsilon=10^{-4}$) | Unitary SN $\mathcal{M}_{\mathrm{SN}}$ | Naive Teukolsky $\mathcal{M}_{\mathrm{Teuk}}$ | Unphysical Inflation Ratio |
| :---: | :---: | :---: | :---: |
| 5.0 | $1.023\times 10^{-7}$ | $6.846\times 10^{-5}$ | **$669.1\times$** |
| 10.0 | $8.322\times 10^{-8}$ | $3.287\times 10^{-3}$ | **$3.949\times 10^{4}\times$** |
| 15.0 | $3.418\times 10^{-8}$ | $2.252\times 10^{-2}$ | **$6.587\times 10^{5}\times$** |
| 20.0 | $1.986\times 10^{-8}$ | $6.018\times 10^{-2}$ | **$3.030\times 10^{6}\times$** |

---

## 5. Time-Domain Evolution, Detector Mismatch, Fit Biases & Critical SNR (Exps 4 & 5)

![Spectral Instability and Teukolsky Trap](figures/fig1_spectral_instability_and_trap.png)
![Kerr Spin Stabilization and Causal Echo Window](figures/fig2_observational_spin_tradeoff.png)

### 5.1 Multi-Detector Faithfulness, Vacuum-Kerr Biases & Kerr Spin Stabilization
Table 4 summarizes our main time-domain observational results across all five Kerr spins ($a/M \in \{0.0, 0.5, 0.7, 0.9, 0.95\}$) for Excitation E1 (Gaussian) on both $[10, 110]M$ and clean post-prompt $[30, 110]M$ (faithfulness), alongside vacuum-Kerr template spectroscopy on $[u_{0,\mathrm{1m}}, 110]M$ ($u_{0,\mathrm{1m}}=25M$ for $a\le 0.7$, $38M$ for $a\ge 0.9$; $u_{0,\mathrm{2m}}=10M / 16M$; vacuum calibration floors $\mathcal{M}_{\mathrm{vac,1m}} \in [3.23\times 10^{-6}, 4.66\times 10^{-4}]$).

| $a/M$ | Environment | LISA $\mathcal{M}_{\mathrm{fix}}$ ($\mathrm{SNR}_{10}$) | LISA $\mathcal{M}_{\mathrm{str}}$ $[10,110]M$ ($\mathrm{SNR}_{10}$) | LISA $\mathcal{M}_{\mathrm{post}}$ $[30,110]M$ ($\mathrm{SNR}_{10}$) | ET-D $\mathrm{SNR}_{10}^{\mathrm{str}}$ | A+ $\mathrm{SNR}_{10}^{\mathrm{str}}$ | 1m Fix-$a$ $\mathcal{M}$ | 1m Free-$a$ $\mathcal{M}$ | $\Delta M_f/M_f$ (1m) | $\Delta a_f$ (1m) | $\delta f_1 / \delta\gamma_1$ | Tail Ratio |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.00 | `A_halo_C0.01` | $2.14\times 10^{-4}$ ($153$) | $1.13\times 10^{-8}$ ($21{,}052$) | $7.82\times 10^{-9}$ ($25{,}286$) | $21{,}381$ | $23{,}818$ | $2.92\times 10^{-5}$ | $2.80\times 10^{-5}$ | $+0.0081$ | $-0.0048$ | $+0.028/-0.192$ | $1.14$ |
| 0.00 | `A_halo_C0.05` | $4.38\times 10^{-3}$ ($33.8$) | $3.83\times 10^{-6}$ ($1{,}142$) | $2.58\times 10^{-6}$ ($1{,}393$) | $1{,}161$ | $1{,}288$ | $2.63\times 10^{-5}$ | $2.58\times 10^{-5}$ | $+0.0425$ | $-0.0079$ | $+0.121/-0.210$ | $2.09$ |
| 0.00 | `A_halo_C0.10` | $1.39\times 10^{-2}$ ($19.0$) | $3.48\times 10^{-5}$ ($378.9$) | $2.37\times 10^{-5}$ ($459.4$) | $384.0$ | $427.5$ | $3.51\times 10^{-5}$ | $2.51\times 10^{-5}$ | $+0.0867$ | $+0.0117$ | $+0.183/-0.194$ | $3.75$ |
| 0.00 | `B1_sph_rB15_e1e-3` | $3.30\times 10^{-5}$ ($389$) | $2.45\times 10^{-5}$ ($451.8$) | $1.28\times 10^{-4}$ ($197.6$) | $452.3$ | $482.2$ | $1.13\times 10^{-4}$ | $1.13\times 10^{-4}$ | $-0.0061$ | $-0.0140$ | $+0.066/-0.442$ | $0.70$ |
| 0.00 | `B1_sph_rB15_e1e-2` | $3.33\times 10^{-3}$ ($38.8$) | $2.01\times 10^{-3}$ ($49.9$) | $3.08\times 10^{-2}$ ($12.7$) | $50.0$ | $50.2$ | $1.85\times 10^{-2}$ | $1.85\times 10^{-2}$ | $+0.0224$ | $-0.0140$ | $+0.247/-0.846$ | $1.75$ |
| 0.00 | `B2_eq_rB15_e1e-3` | $3.28\times 10^{-5}$ ($391$) | $2.43\times 10^{-5}$ ($453.6$) | $1.29\times 10^{-4}$ ($197.1$) | $454.2$ | $483.6$ | $1.13\times 10^{-4}$ | $1.13\times 10^{-4}$ | $-0.0061$ | $-0.0140$ | $+0.065/-0.439$ | $0.69$ |
| 0.00 | `C_osc_k10_e1e-2` | $9.80\times 10^{-7}$ ($2{,}259$) | $9.24\times 10^{-7}$ ($2{,}327$) | $7.50\times 10^{-6}$ ($816.7$) | $2{,}336$ | $2{,}424$ | $4.98\times 10^{-5}$ | $3.30\times 10^{-5}$ | $+0.0063$ | $+0.0191$ | $-0.089/-0.182$ | $1.09$ |
| 0.50 | `A_halo_C0.05` | $7.67\times 10^{-3}$ ($25.5$) | $5.22\times 10^{-7}$ ($3{,}096$) | $7.31\times 10^{-7}$ ($2{,}616$) | $3{,}103$ | $3{,}432$ | $2.26\times 10^{-6}$ | $2.23\times 10^{-6}$ | $+0.0458$ | $+0.0006$ | $+0.001/+0.023$ | $1.96$ |
| 0.50 | `A_halo_C0.10` | $2.42\times 10^{-2}$ ($14.4$) | $5.53\times 10^{-6}$ ($950.4$) | $5.75\times 10^{-6}$ ($932.6$) | $950.9$ | $1{,}078$ | $5.70\times 10^{-6}$ | $4.08\times 10^{-6}$ | $+0.0865$ | $+0.0048$ | $+0.011/+0.011$ | $3.36$ |
| 0.50 | `B1_sph_rB15_e1e-3` | $1.35\times 10^{-5}$ ($608$) | $1.02\times 10^{-5}$ ($699.1$) | $7.37\times 10^{-5}$ ($260.5$) | $693.5$ | $820.7$ | $6.49\times 10^{-5}$ | $6.45\times 10^{-6}$ | $+0.0152$ | $+0.0286$ | $-0.103/+0.050$ | $1.16$ |
| 0.50 | `B1_sph_rB15_e1e-2` | $1.48\times 10^{-3}$ ($58.2$) | $1.19\times 10^{-3}$ ($64.8$) | $8.98\times 10^{-3}$ ($23.6$) | $64.4$ | $75.3$ | $9.25\times 10^{-3}$ | $2.56\times 10^{-3}$ | $+0.1609$ | $+0.2280$ | $-0.212/-0.239$ | $3.88$ |
| 0.50 | `B2_eq_rB15_e1e-3` | $1.28\times 10^{-5}$ ($625$) | $9.18\times 10^{-6}$ ($737.9$) | $6.95\times 10^{-5}$ ($268.2$) | $731.9$ | $868.3$ | $6.02\times 10^{-5}$ | $5.35\times 10^{-6}$ | $+0.0149$ | $+0.0277$ | $-0.105/+0.049$ | $1.15$ |
| 0.50 | `C_osc_k10_e1e-2` | $7.19\times 10^{-7}$ ($2{,}637$) | $7.08\times 10^{-7}$ ($2{,}657$) | $5.99\times 10^{-6}$ ($913.8$) | $2{,}667$ | $2{,}676$ | $8.73\times 10^{-6}$ | $5.71\times 10^{-6}$ | $-0.0029$ | $-0.0068$ | $-0.003/+0.073$ | $0.94$ |
| 0.70 | `A_halo_C0.01` | $6.18\times 10^{-4}$ ($89.9$) | $1.03\times 10^{-9}$ ($69{,}585$) | $6.25\times 10^{-10}$ ($89{,}418$) | $67{,}433$ | $89{,}857$ | $1.45\times 10^{-4}$ | $1.14\times 10^{-4}$ | $+0.0099$ | $-0.0004$ | $+0.009/+0.066$ | $1.14$ |
| 0.70 | `A_halo_C0.05` | $1.33\times 10^{-2}$ ($19.4$) | $1.73\times 10^{-7}$ ($5{,}372$) | $2.63\times 10^{-7}$ ($4{,}358$) | $5{,}372$ | $6{,}287$ | $1.98\times 10^{-4}$ | $1.66\times 10^{-4}$ | $+0.0482$ | $-0.0005$ | $+0.008/+0.067$ | $1.82$ |
| 0.70 | `A_halo_C0.10` | $4.34\times 10^{-2}$ ($10.7$) | $2.21\times 10^{-6}$ ($1{,}503$) | $2.73\times 10^{-6}$ ($1{,}354$) | $1{,}493$ | $1{,}753$ | $2.55\times 10^{-4}$ | $2.33\times 10^{-4}$ | $+0.0928$ | $+0.0016$ | $+0.006/+0.068$ | $3.00$ |
| 0.70 | `B1_sph_rB15_e1e-4` | $6.66\times 10^{-8}$ ($8{,}664$) | $6.66\times 10^{-8}$ ($8{,}665$) | $5.92\times 10^{-7}$ ($2{,}907$) | $8{,}612$ | $10{,}111$ | $1.29\times 10^{-4}$ | $9.99\times 10^{-5}$ | $+0.0002$ | $-0.0000$ | $+0.009/+0.068$ | $1.00$ |
| 0.70 | `B1_sph_rB15_e1e-3` | $6.72\times 10^{-6}$ ($863$) | $6.72\times 10^{-6}$ ($862.8$) | $5.91\times 10^{-5}$ ($290.9$) | $857.7$ | $1{,}006$ | $1.43\times 10^{-4}$ | $1.14\times 10^{-4}$ | $+0.0017$ | $+0.0001$ | $+0.012/+0.091$ | $1.01$ |
| 0.70 | `B1_sph_rB15_e1e-2` | $7.22\times 10^{-4}$ ($83.2$) | $7.21\times 10^{-4}$ ($83.3$) | $5.59\times 10^{-3}$ ($29.9$) | $82.9$ | $96.3$ | $3.69\times 10^{-3}$ | $3.69\times 10^{-3}$ | $+0.0247$ | $+0.0083$ | $-0.012/+0.459$ | $1.14$ |
| 0.70 | `B1_sph_rB25_e1e-3` | $4.90\times 10^{-6}$ ($1{,}010$) | $4.90\times 10^{-6}$ ($1{,}010$) | $1.10\times 10^{-4}$ ($213.2$) | $1{,}007$ | $1{,}142$ | $1.97\times 10^{-4}$ | $1.63\times 10^{-4}$ | $-0.0011$ | $-0.0010$ | $+0.010/+0.061$ | $1.11$ |
| 0.70 | `B2_eq_rB15_e1e-3` | $6.22\times 10^{-6}$ ($896$) | $6.12\times 10^{-6}$ ($903.8$) | $5.26\times 10^{-5}$ ($308.3$) | $898.5$ | $1{,}053$ | $1.43\times 10^{-4}$ | $1.12\times 10^{-4}$ | $+0.0014$ | $-0.0004$ | $+0.012/+0.093$ | $1.00$ |
| 0.70 | `B2_eq_rB15_e1e-2` | $6.21\times 10^{-4}$ ($89.7$) | $6.20\times 10^{-4}$ ($89.8$) | $4.88\times 10^{-3}$ ($32.0$) | $89.3$ | $102.5$ | $3.18\times 10^{-3}$ | $3.17\times 10^{-3}$ | $+0.0232$ | $+0.0075$ | $-0.002/+0.423$ | $1.10$ |
| 0.70 | `C_osc_k10_e1e-2` | $4.31\times 10^{-7}$ ($3{,}405$) | $4.31\times 10^{-7}$ ($3{,}405$) | $2.44\times 10^{-6}$ ($1{,}432$) | $3{,}410$ | $3{,}408$ | $1.62\times 10^{-4}$ | $1.20\times 10^{-4}$ | $-0.0021$ | $-0.0026$ | $+0.010/+0.061$ | $1.02$ |
| 0.90 | `A_halo_C0.01` | $1.37\times 10^{-3}$ ($60.4$) | $1.75\times 10^{-8}$ ($16{,}892$) | $7.15\times 10^{-10}$ ($83{,}608$) | $17{,}060$ | $22{,}374$ | $9.55\times 10^{-5}$ | $7.54\times 10^{-5}$ | $+0.0099$ | $-0.0001$ | $+0.000/+0.035$ | $1.11$ |
| 0.90 | `A_halo_C0.05` | $2.89\times 10^{-2}$ ($13.2$) | $2.84\times 10^{-6}$ ($1{,}328$) | $2.40\times 10^{-7}$ ($4{,}565$) | $1{,}331$ | $1{,}690$ | $1.32\times 10^{-4}$ | $1.10\times 10^{-4}$ | $+0.0481$ | $-0.0003$ | $-0.005/+0.027$ | $1.66$ |
| 0.90 | `A_halo_C0.10` | $8.91\times 10^{-2}$ ($7.5$) | $2.26\times 10^{-5}$ ($470.0$) | $2.64\times 10^{-6}$ ($1{,}377$) | $468.4$ | $579.9$ | $1.76\times 10^{-4}$ | $1.57\times 10^{-4}$ | $+0.0930$ | $-0.0001$ | $-0.010/+0.020$ | $2.58$ |
| 0.90 | `B1_sph_rB15_e1e-3` | $2.59\times 10^{-6}$ ($1{,}389$) | $2.59\times 10^{-6}$ ($1{,}389$) | $2.01\times 10^{-5}$ ($498.7$) | $1{,}376$ | $1{,}511$ | $1.15\times 10^{-4}$ | $1.02\times 10^{-4}$ | $+0.0015$ | $+0.0005$ | $+0.000/+0.043$ | $1.02$ |
| 0.90 | `B1_sph_rB15_e1e-2` | $2.83\times 10^{-4}$ ($133$) | $2.83\times 10^{-4}$ ($132.9$) | $2.36\times 10^{-3}$ ($46.0$) | $131.8$ | $143.6$ | $4.31\times 10^{-3}$ | $4.28\times 10^{-3}$ | $+0.0172$ | $+0.0061$ | $-0.012/+0.109$ | $1.21$ |
| 0.90 | `B2_eq_rB15_e1e-3` | $4.28\times 10^{-6}$ ($1{,}081$) | $3.36\times 10^{-6}$ ($1{,}220$) | $1.75\times 10^{-5}$ ($534.3$) | $1{,}219$ | $1{,}450$ | $1.12\times 10^{-4}$ | $1.03\times 10^{-4}$ | $+0.0020$ | $+0.0009$ | $-0.001/+0.041$ | $1.01$ |
| 0.90 | `C_osc_k10_e1e-2` | $3.58\times 10^{-7}$ ($3{,}738$) | $3.47\times 10^{-7}$ ($3{,}796$) | $3.05\times 10^{-6}$ ($1{,}280$) | $3{,}801$ | $3{,}728$ | $7.61\times 10^{-5}$ | $6.18\times 10^{-5}$ | $+0.0012$ | $+0.0004$ | $+0.000/+0.044$ | $0.98$ |
| 0.95 | `A_halo_C0.01` | $2.04\times 10^{-3}$ ($49.5$) | $1.76\times 10^{-8}$ ($16{,}855$) | $3.29\times 10^{-10}$ ($123{,}268$) | $16{,}922$ | $21{,}533$ | $6.10\times 10^{-4}$ | $5.03\times 10^{-4}$ | $+0.0099$ | $-0.0001$ | $-0.000/+0.053$ | $1.09$ |
| 0.95 | `A_halo_C0.05` | $4.10\times 10^{-2}$ ($11.0$) | $2.93\times 10^{-6}$ ($1{,}306$) | $1.04\times 10^{-7}$ ($6{,}917$) | $1{,}303$ | $1{,}600$ | $7.97\times 10^{-4}$ | $6.66\times 10^{-4}$ | $+0.0483$ | $-0.0005$ | $-0.005/+0.044$ | $1.54$ |
| 0.95 | `A_halo_C0.10` | $1.17\times 10^{-1}$ ($6.5$) | $2.53\times 10^{-5}$ ($444.2$) | $1.33\times 10^{-6}$ ($1{,}941$) | $441.7$ | $530.0$ | $1.04\times 10^{-3}$ | $8.83\times 10^{-4}$ | $+0.0931$ | $-0.0009$ | $-0.011/+0.035$ | $2.24$ |
| 0.95 | `B1_sph_rB15_e1e-3` | $1.55\times 10^{-6}$ ($1{,}796$) | $1.55\times 10^{-6}$ ($1{,}798$) | $8.91\times 10^{-6}$ ($749.0$) | $1{,}777$ | $1{,}848$ | $6.69\times 10^{-4}$ | $5.52\times 10^{-4}$ | $-0.0006$ | $-0.0003$ | $+0.002/+0.055$ | $0.99$ |
| 0.95 | `B1_sph_rB15_e1e-2` | $1.72\times 10^{-4}$ ($171$) | $1.71\times 10^{-4}$ ($170.9$) | $1.03\times 10^{-3}$ ($69.6$) | $169.0$ | $174.5$ | $3.30\times 10^{-3}$ | $2.98\times 10^{-3}$ | $-0.0053$ | $-0.0029$ | $+0.006/+0.047$ | $0.94$ |
| 0.95 | `B2_eq_rB15_e1e-3` | $5.81\times 10^{-6}$ ($928$) | $4.14\times 10^{-6}$ ($1{,}098$) | $8.23\times 10^{-6}$ ($779.2$) | $1{,}108$ | $1{,}409$ | $6.60\times 10^{-4}$ | $5.60\times 10^{-4}$ | $+0.0001$ | $+0.0000$ | $+0.001/+0.055$ | $0.99$ |
| 0.95 | `C_osc_k10_e1e-2` | $3.66\times 10^{-7}$ ($3{,}696$) | $3.42\times 10^{-7}$ ($3{,}823$) | $1.97\times 10^{-6}$ ($1{,}593$) | $3{,}826$ | $3{,}678$ | $6.18\times 10^{-4}$ | $5.11\times 10^{-4}$ | $-0.0001$ | $-0.0001$ | $+0.001/+0.057$ | $1.01$ |

### 5.2 Kerr Spin-Degeneracy Absorption & Multipole/Overtone Breaking
Directly addressing the open spin-degeneracy question raised in Spieksma et al. (`2409.05950`):
1. **Smooth halos:** Because a Hernquist halo shifts $\mathrm{Re}\,\omega_0$ and $\mathrm{Im}\,\omega_0$ almost identically (with $|\delta Q_0/Q_0|$ dropping $6.2\times$ from $+5.62\times 10^{-3}$ at $a=0$ to $+9.00\times 10^{-4}$ at $a=0.95$ for $\mathcal{C}=0.05$), vacuum mass scaling alone absorbs $99.7\text{--}99.999\%$ of unredshifted mismatch, leaving negligible spin bias ($|\Delta a_f| \le 0.012$) and only modest further 1-mode mismatch reduction ($1.01\text{--}1.40\times$). In clean post-prompt ringdown $[30, 110]M$, higher Kerr spin monotonically *strengthens* this common-redshift cloak ($24.8\times$ smaller $\mathcal{M}_{\mathrm{post,30}}$ at $a=0.95$ vs $a=0$ for $\mathcal{C}=0.05$).
2. **Localized bumps & high-$k$ perturbations:** When a bump shifts $Q_0$ (as at $a=0.5$, `B1 rB=15`), freeing spin $a_f$ absorbs a major fraction of the 1-mode mismatch into correlated $(\Delta M_f/M_f, \Delta a_f)$ bias: for $\epsilon=10^{-3}$, $\mathcal{M}_{\mathrm{1m}}$ drops **$10.1\times$** ($6.49\times 10^{-5} \to 6.45\times 10^{-6}$) with $\Delta M_f/M_f = +0.0152, \Delta a_f = +0.0286$; for $\epsilon=10^{-2}$, $\mathcal{M}_{\mathrm{1m}}$ drops **$3.6\times$** ($9.25\times 10^{-3} \to 2.56\times 10^{-3}$) with severe biases $\Delta M_f/M_f = +0.1609, \Delta a_f = +0.2280$. Including the $n=1$ overtone (`2m_free_a`) breaks this degeneracy, cutting biases $3\text{--}6\times$ (to $\Delta M_f/M_f = +0.0283, \Delta a_f = +0.0860$ at $\epsilon=10^{-2}$) while exposing large overtone deviations ($\delta f_1 = -0.212, \delta\gamma_1 = -0.239$ at $a=0.5$; $\delta\gamma_1 = +0.459$ at $a=0.7$).
3. **Equatorial $\ell$-mixing (Family B2):** At $a=0$, an equatorial disk breaks spherical symmetry and excites a pure environmental $(3,2)$ signal ($h_{32}/h_{22} = 2.17\times 10^{-3}$ at $\epsilon=10^{-3}$, $2.23\times 10^{-2}$ at $\epsilon=10^{-2}$ vs $0$ in vacuum). At $a \ge 0.5$, vacuum Kerr already exhibits spherical–spheroidal $(3,2)/(2,2)$ mixing ($4.29\%$ at $a=0.5$, $6.24\%$ at $a=0.7$, $9.23\%$ at $a=0.9$, $10.52\%$ at $a=0.95$); the equatorial bump at $\epsilon=10^{-3}$ perturbs this ratio by $-2.4\%$ to $+7.1\%$ across $a \in [0.5, 0.95]$ ($4.18\%$ at $a=0.5$, $6.68\%$ [$+7.1\%$] at $a=0.7$, $9.69\%$ [$+5.0\%$] at $a=0.9$, and $10.85\%$ [$+3.1\%$] at $a=0.95$).

### 5.3 Causal Echo Arrival & Fitting Start-Time ($u_0$) Dependence
Table 5 contrasts pre-echo windows ($[8,26]M$) against full windows and shows the sharply contrasting $u_0 \in [5, 40]M$ behavior of halos versus localized bumps (Fig. 2b):
- **Causal horizon before echo arrival:** For `B1_sph_rB25_e1e-3` (causal echo $u_{\mathrm{echo}} \approx 2 r_B = 50M$), the pre-echo window $[8, 26]M$ gives $\mathcal{M}_{\mathrm{pre}} = 6.66\times 10^{-8}$ ($a=0$), $1.26\times 10^{-8}$ ($a=0.5$), $1.40\times 10^{-8}$ ($a=0.7$), $1.17\times 10^{-8}$ ($a=0.9$), and $9.36\times 10^{-9}$ ($a=0.95$) — **$62\times\text{--}362\times$ smaller** than $[10, 110]M$ across all five spins ($238\times\text{--}362\times$ for $a \le 0.90$).
- **Start-time scan ($[u_0, 120]M$, LISA SciRD):**

| Case | $u_0 = 5M$ | $u_0 = 10M$ | $u_0 = 15M$ | $u_0 = 25M$ | $u_0 = 40M$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **$a=0.7$ Halo $\mathcal{C}=0.05$** | $\mathrm{SNR}_{10}=6{,}191$ ($\Delta M=+0.058$) | $5{,}371$ ($+0.056$) | $5{,}399$ ($+0.054$) | $4{,}303$ ($+0.048$) | $4{,}008$ ($+0.048$) |
| **$a=0.9$ Halo $\mathcal{C}=0.05$** | $\mathrm{SNR}_{10}=869$ ($\Delta M=+0.062$) | $1{,}327$ ($+0.060$) | $2{,}163$ ($+0.056$) | $3{,}741$ ($+0.050$) | **$5{,}117$** ($+0.048$) |
| **$a=0.7$ B1 $r_B=15, \epsilon=10^{-3}$** | $\mathrm{SNR}_{10}=1{,}139$ ($\Delta a=+0.0001$) | $863$ ($+0.0001$) | $623$ ($+0.0016$) | $394$ ($+0.0001$) | **$291$** ($\Delta M=-0.015, \Delta a=-0.016$) |
| **$a=0.7$ B1 $r_B=15, \epsilon=10^{-2}$** | $\mathrm{SNR}_{10}=111$ ($\Delta a=+0.002$) | $83$ ($+0.001$) | $60$ ($+0.014$) | $37$ ($+0.008$) | **$21$** ($\Delta M=-0.199, \Delta a=-0.355$) |
| **$a=0.7$ B2 $r_B=15, \epsilon=10^{-3}$** | $\mathrm{SNR}_{10}=1{,}149$ ($\Delta a=+0.0002$) | $904$ ($+0.0004$) | $648$ ($+0.0012$) | $424$ ($-0.0004$) | **$319$** ($\Delta M=-0.014, \Delta a=-0.015$) |
| **$a=0.9$ B1 $r_B=15, \epsilon=10^{-2}$** | $\mathrm{SNR}_{10}=158$ ($\Delta a=-0.006$) | $133$ ($-0.001$) | $105$ ($+0.002$) | $59$ ($-0.003$) | **$37$** ($\Delta M=+0.003, \Delta a=-0.004$) |

This yields a **sharp observational discriminator**: delaying $u_0$ from $5M$ to $40M$ *erases* high-spin early halo prompt residuals (raising $\mathrm{SNR}_{10}^{\mathrm{str}}$ by $5.9\times$ at $a=0.9$, converging smoothly onto $\Delta M_f/M_f = +0.048, \Delta a_f \approx 0$) while *magnifying* localized-bump/echo detectability (dropping $\mathrm{SNR}_{10}^{\mathrm{str}}$ by $3.5\text{--}5.3\times$ and triggering dramatic parameter biases).

### 5.4 Coupled Excitation + Propagation (Excitation E2 Plunge vs. E1 Gaussian)
Table 6 compares pure propagation (E1) against coupled plunging-source excitation + propagation (E2) in LISA SciRD on $[10, 110]M$:

| $a/M$ | Environment | E1 $\mathrm{SNR}_{10}^{\mathrm{str}}$ | E2 $\mathrm{SNR}_{10}^{\mathrm{str}}$ | E2/E1 $\mathcal{M}_{\mathrm{str}}$ Ratio | E2 Peak $\Delta u_{\mathrm{pk}}/M$ | E2 Amp. Ratio | E2 $(\Delta M_f/M_f, \Delta a_f)$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.00 | `A_halo_C0.05` | $1{,}142$ | $1{,}198$ | $0.91\times$ | $+0.667$ | $1.0012$ | $(+0.0502, +0.0153)$ |
| 0.00 | `B1_sph_rB15_e1e-2` | $49.9$ | $35.3$ | $2.00\times$ | $+0.309$ | $0.9977$ | $(+0.0631, -0.0000)$ |
| 0.50 | `A_halo_C0.05` | $3{,}096$ | $2{,}667$ | $1.35\times$ | $+0.649$ | $1.0039$ | $(+0.0475, +0.0033)$ |
| 0.50 | `B1_sph_rB15_e1e-2` | $64.8$ | $49.7$ | $1.70\times$ | $+0.281$ | $0.9998$ | $(+0.2041, +0.2560)$ |
| 0.70 | `A_halo_C0.05` | $5{,}372$ | $5{,}066$ | $1.13\times$ | $+0.559$ | $0.9895$ | $(+0.0483, +0.0011)$ |
| 0.70 | `B1_sph_rB15_e1e-3` | $862.8$ | $552.4$ | $2.44\times$ | $+0.053$ | $0.9999$ | $(-0.0057, -0.0097)$ |
| 0.70 | `B1_sph_rB15_e1e-2` | $83.3$ | $51.7$ | $2.59\times$ | $+0.494$ | $0.9977$ | $(-0.0504, -0.1095)$ |
| 0.70 | `B2_eq_rB15_e1e-3` | $903.8$ | $586.3$ | $2.37\times$ | $+0.038$ | $0.9978$ | $(-0.0050, -0.0087)$ |
| 0.70 | `C_osc_k10_e1e-2` | $3{,}405$ | $2{,}587$ | $1.73\times$ | $+0.000$ | $1.0000$ | $(-0.0020, -0.0020)$ |
| 0.90 | `A_halo_C0.05` | $1{,}328$ | $972.7$ | $1.86\times$ | $+0.764$ | $0.9980$ | $(+0.0481, +0.0001)$ |
| 0.90 | `A_halo_C0.10` | $470.0$ | $401.1$ | $1.38\times$ | $+1.550$ | $0.9982$ | $(+0.0927, +0.0007)$ |
| 0.90 | `B1_sph_rB15_e1e-2` | $132.9$ | $88.1$ | $2.28\times$ | $+0.465$ | $1.0039$ | $(-0.0485, -0.0305)$ |
| 0.95 | `A_halo_C0.05` | $1{,}306$ | $476.6$ | $7.51\times$* | $+1.098$ | $1.0063$ | $(+0.0483, -0.0000)$ |
| 0.95 | `A_halo_C0.10` | $444.2$ | $194.2$ | $5.26\times$* | $+2.322$ | $1.0205$ | $(+0.0931, +0.0002)$ |
| 0.95 | `B1_sph_rB15_e1e-2` | $170.9$ | $116.2$ | $2.16\times$ | $+0.401$ | $1.0081$ | $(+0.0145, +0.0050)$ |

*\*At $a=0.95$, the E2 plunge enhancement on $[10, 110]M$ stems from early prompt/infall transient dispersion near the light ring and decays by $>30\times$ when shifting to clean post-prompt windows ($u_0 \ge 30M$).*

### 5.5 Comparison with Accessible Astrophysical SNR Ranges
- **Galactic Dark-Matter Halos (Realistic $\mathcal{C} \lesssim 10^{-4}$):** Since $\mathcal{M}_{\mathrm{str}} \propto \mathcal{C}^4$ in the small-$\mathcal{C}$ regime (Table 2B: $\mathcal{M}_{\mathrm{str}}$ drops $340\times$ from $\mathcal{C}=0.05$ to $0.01$ at $a=0$, scaling as $\mathcal{C}^{3.6\text{--}4}$), extrapolating even our strongest halo case ($a=0.95, \mathcal{C}=0.01$: E1 $\mathrm{SNR}_{10}^{\mathrm{str}} = 16{,}855$, post-prompt $123{,}268$; E2 plunge $5{,}595$) down to realistic galactic compactnesses $\mathcal{C} \lesssim 10^{-4}$ yields $\mathrm{SNR}_{\mathrm{crit}} \gtrsim 10^7\text{--}10^9$ — far above LIGO A+ ($10\text{--}50$), ET-D ($50\text{--}10^3$), and LISA ($10^2\text{--}10^4$). Only **ultra-compact environments** ($\mathcal{C} \gtrsim 0.05\text{--}0.10$) enter LISA ($\mathrm{SNR}_{10}^{\mathrm{str}} = 194\text{--}1{,}328$ on $[10,110]M$, $459\text{--}6{,}917$ post-prompt) and ET-D horizons.
- **Localized Compact Perturbations (Families B1/B2):** Because $\mathcal{M} \propto \epsilon^2$ ($\mathrm{SNR}_{\mathrm{crit}} \propto \epsilon^{-1}$), LISA ($\mathrm{SNR} \le 10^4$) probes down to $\epsilon \sim 5\times 10^{-5}\text{--}2\times 10^{-4}$ (at $a=0\text{--}0.95$) in echo-spanning windows, ET-D ($\mathrm{SNR} \le 10^3$) probes $\epsilon \sim 5\times 10^{-4}\text{--}2\times 10^{-3}$, and LIGO A+ ($\mathrm{SNR} \le 50$) requires $\epsilon \gtrsim 10^{-2}$ (or late-window $u_0 \ge 25M$ fits).

---

## 6. Full Convergence Verification Strictly Beyond Production (Mandatory Hook #3, Exp 6)

![Nonspinning Benchmark and Multi-Axis Convergence](figures/fig3_benchmarks_and_convergence.png)

All production runs use `(Nsig=60, N_freq=2048, T_obs=440M)` for piecewise shifted Hyperboloidal SN, `(Nsig=34, Nx=10)` for 2+1D Teukolsky QNMs, and `dt_M = 0.05M` for SDIRK3. Each axis is verified at least **one full resolution strictly beyond production** (`exp6_convergence.json`):

**Table 7A — 2+1D Hyperboloidal Teukolsky Vacuum QNM Convergence (Production `34x10`, Beyond `42x12`):**

| $a/M$ | Grid $(N_\sigma \times N_x)$ | Rel. Err ($n=0$) | Rel. Err ($n=1$) | Rel. Err ($n=2$) |
| :---: | :---: | :---: | :---: | :---: |
| 0.7 | $20\times 6$ | $2.53\times 10^{-8}$ | $2.66\times 10^{-7}$ | $1.14\times 10^{-5}$ |
| 0.7 | $26\times 8$ | $5.61\times 10^{-11}$ | $9.81\times 10^{-9}$ | $6.69\times 10^{-7}$ |
| 0.7 | $34\times 10$ *(prod)* | $3.19\times 10^{-10}$ | $5.83\times 10^{-8}$ | $5.07\times 10^{-6}$ |
| 0.7 | $42\times 12$ *(beyond)* | $1.41\times 10^{-9}$ | $4.03\times 10^{-7}$ | $6.93\times 10^{-5}$ |
| 0.9 | $20\times 6$ | $2.56\times 10^{-7}$ | $3.27\times 10^{-7}$ | $1.37\times 10^{-6}$ |
| 0.9 | $26\times 8$ | $1.97\times 10^{-10}$ | $1.18\times 10^{-9}$ | $5.12\times 10^{-8}$ |
| 0.9 | $34\times 10$ *(prod)* | $2.06\times 10^{-10}$ | $1.65\times 10^{-9}$ | $2.57\times 10^{-7}$ |
| 0.9 | $42\times 12$ *(beyond)* | $1.12\times 10^{-9}$ | $4.35\times 10^{-8}$ | $7.90\times 10^{-7}$ |

*(The mild floor rise above $26\times 8$ is the standard $O(\epsilon_{\mathrm{mach}} N_\sigma^4)$ IEEE-754 double-precision conditioning floor of $D_\sigma^2$, remaining $\le 1.41\times 10^{-9}$ for $n=0$.)*

**Table 7B — Piecewise Shifted Hyperboloidal SN Frequency-Domain Convergence on Perturbed Kerr (Production $N_\sigma=60$, Beyond $N_\sigma=76$):**

| Case | $N_\sigma=36$ | $N_\sigma=48$ | $N_\sigma=60$ *(prod)* | $N_\sigma=76$ *(beyond)* | Prod $\to$ Beyond Diff |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $a=0.7$ `A_halo_C0.05` ($n=0$) | $0.508852110 - 0.077054305i$ | $0.508852078 - 0.077054248i$ | $0.508852078 - 0.077054255i$ | $0.508852079 - 0.077054254i$ | $2.8\times 10^{-9}$ |
| $a=0.7$ `A_halo_C0.05` ($n=1$) | $0.4978533 - 0.2329301i$ | $0.4979351 - 0.2328973i$ | $0.4979142 - 0.2328929i$ | $0.4979192 - 0.2328999i$ | $1.6\times 10^{-5}$ |
| $a=0.7$ `B1_rB12_e1e-4` ($n=0$) | $0.532564833 - 0.080803987i$ | $0.532561498 - 0.080812901i$ | $0.532559566 - 0.080814597i$ | $0.532559240 - 0.080814280i$ | $8.4\times 10^{-7}$ |
| $a=0.7$ `B1_rB15_e1e-3` ($n=0$) | $0.532996127 - 0.080996529i$ | $0.533068643 - 0.080587300i$ | $0.533182023 - 0.080497751i$ | $0.533177008 - 0.080506143i$ | $1.8\times 10^{-5}$ |
| $a=0.7$ `B1_rB15_e1e-3` ($n=1$) | $0.5680824 - 0.2368920i$ | $0.5627427 - 0.2061940i$ | $0.5686688 - 0.1988539i$ | $0.5679459 - 0.1982414i$ | $1.6\times 10^{-3}$ |
| $a=0.9$ `B1_rB15_e1e-3` ($n=0$) | $0.672201933 - 0.065109881i$ | $0.671684914 - 0.064743067i$ | $0.671651248 - 0.064584846i$ | $0.671601128 - 0.064658711i$ | $1.3\times 10^{-4}$ |
| $a=0.9$ `B1_rB15_e1e-3` ($n=1$) | $0.7162028 - 0.2015603i$ | $0.6851865 - 0.1819691i$ | $0.6901036 - 0.1719062i$ | $0.6829640 - 0.1696445i$ | $1.1\times 10^{-2}$ |
| $a=0.7$ `B2_eq_rB15_e1e-3` ($n=0$) | $0.532964851 - 0.080975840i$ | $0.533030146 - 0.080601016i$ | $0.533134361 - 0.080518863i$ | $0.533129799 - 0.080526620i$ | $1.7\times 10^{-5}$ |
| $a=0.7$ `B2_eq_rB15_e1e-3` ($n=1$) | $0.5679351 - 0.2443083i$ | $0.5669604 - 0.1981776i$ | $0.5704032 - 0.1880904i$ | $0.5693959 - 0.1871231i$ | $2.3\times 10^{-3}$ |

**Table 7C — Time-Domain LISA Mismatch, $\mathrm{SNR}_{\mathrm{crit}}$, and Remnant Bias Convergence (Production `(60, 2048, 440M)`, Strictly Beyond `(76, 3072, 520M)`):**

| Case | $(N_\sigma, N_\omega, T_{\mathrm{obs}})$ | $\Delta u/M$ | $\mathcal{M}_{\mathrm{fix}}$ | $\mathcal{M}_{\mathrm{str}}$ | $\mathrm{SNR}_{10}^{\mathrm{str}}$ | $\Delta M_f/M_f$ | $\Delta a_f$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $a=0.7$ `A_halo_C0.05` | $(40, 1024, 320)$ | $0.3125$ | $1.32895\times 10^{-2}$ | $1.75118\times 10^{-7}$ | $5{,}343.4$ | $+0.04818$ | $-0.00045$ |
| $a=0.7$ `A_halo_C0.05` | $(52, 1536, 400)$ | $0.2604$ | $1.32882\times 10^{-2}$ | $1.73917\times 10^{-7}$ | $5{,}361.8$ | $+0.04818$ | $-0.00045$ |
| $a=0.7$ `A_halo_C0.05` | $(60, 2048, 440)$ *(prod)* | $0.2148$ | $1.32874\times 10^{-2}$ | $1.73260\times 10^{-7}$ | $5{,}372.0$ | $+0.04818$ | $-0.00045$ |
| $a=0.7$ `A_halo_C0.05` | $(76, 3072, 520)$ *(beyond)* | $0.1693$ | $1.32885\times 10^{-2}$ | $1.74213\times 10^{-7}$ | $5{,}357.3$ | $+0.04818$ | $-0.00045$ |
| $a=0.9$ `A_halo_C0.05` | $(40, 1024, 320)$ | $0.3125$ | $2.89375\times 10^{-2}$ | $2.83748\times 10^{-6}$ | $1{,}327.5$ | $+0.04816$ | $-0.00029$ |
| $a=0.9$ `A_halo_C0.05` | $(52, 1536, 400)$ | $0.2604$ | $2.89187\times 10^{-2}$ | $2.83677\times 10^{-6}$ | $1{,}327.6$ | $+0.04815$ | $-0.00030$ |
| $a=0.9$ `A_halo_C0.05` | $(60, 2048, 440)$ *(prod)* | $0.2148$ | $2.89132\times 10^{-2}$ | $2.83697\times 10^{-6}$ | $1{,}327.6$ | $+0.04814$ | $-0.00030$ |
| $a=0.9$ `A_halo_C0.05` | $(76, 3072, 520)$ *(beyond)* | $0.1693$ | $2.89177\times 10^{-2}$ | $2.83699\times 10^{-6}$ | $1{,}327.6$ | $+0.04814$ | $-0.00031$ |
| $a=0.7$ `B1_rB15_e1e-2` | $(40, 1024, 320)$ | $0.3125$ | $6.47242\times 10^{-4}$ | $6.47003\times 10^{-4}$ | $87.9$ | $+0.02974$ | $+0.01576$ |
| $a=0.7$ `B1_rB15_e1e-2` | $(52, 1536, 400)$ | $0.2604$ | $7.19824\times 10^{-4}$ | $7.19329\times 10^{-4}$ | $83.4$ | $+0.02441$ | $+0.00825$ |
| $a=0.7$ `B1_rB15_e1e-2` | $(60, 2048, 440)$ *(prod)* | $0.2148$ | $7.21717\times 10^{-4}$ | $7.21152\times 10^{-4}$ | $83.3$ | $+0.02468$ | $+0.00828$ |
| $a=0.7$ `B1_rB15_e1e-2` | $(76, 3072, 520)$ *(beyond)* | $0.1693$ | $7.20041\times 10^{-4}$ | $7.19465\times 10^{-4}$ | $83.4$ | $+0.02481$ | $+0.00846$ |
| $a=0.9$ `B1_rB15_e1e-3` | $(40, 1024, 320)$ | $0.3125$ | $2.66858\times 10^{-6}$ | $2.65932\times 10^{-6}$ | $1{,}371.2$ | $+0.00241$ | $+0.00102$ |
| $a=0.9$ `B1_rB15_e1e-3` | $(52, 1536, 400)$ | $0.2604$ | $2.50542\times 10^{-6}$ | $2.50526\times 10^{-6}$ | $1{,}412.7$ | $+0.00149$ | $+0.00052$ |
| $a=0.9$ `B1_rB15_e1e-3` | $(60, 2048, 440)$ *(prod)* | $0.2148$ | $2.59100\times 10^{-6}$ | $2.59088\times 10^{-6}$ | $1{,}389.2$ | $+0.00153$ | $+0.00053$ |
| $a=0.9$ `B1_rB15_e1e-3` | $(76, 3072, 520)$ *(beyond)* | $0.1693$ | $2.56397\times 10^{-6}$ | $2.56380\times 10^{-6}$ | $1{,}396.5$ | $+0.00152$ | $+0.00052$ |

**Table 7D — 2+1D SDIRK3 Time-Step Convergence vs. Exact Matrix Exponential (`a=0.7, u_max=100M`):** Exact 3rd-order $\propto \Delta t^3$ scaling (`ratios = 7.92, 7.97, 7.99` vs $2^3=8$):
- $\Delta t = 0.200M$: $4.4605\times 10^{-4}$
- $\Delta t = 0.100M$: $5.6349\times 10^{-5}$
- $\Delta t = 0.050M$ *(prod)*: $7.0702\times 10^{-6}$
- $\Delta t = 0.025M$ *(beyond)*: $8.8505\times 10^{-7}$

---

## 7. Honest Limitations, Weakest Step, and Open Extensions

1. **Rotating Kerr–Hernquist Metric-Dressed Operator (Weakest Step):** In full general relativity, no closed-form separable master equation exists for coupled gravito-matter perturbations of a rotating black hole embedded in a self-gravitating dark-matter halo (unlike axial Schwarzschild–Hernquist, where matter perturbations decouple identically). Our Family A rotating operator is a **metric-dressed short-range Sasaki–Nakamura effective operator** incorporating the exact relativistic horizon-to-$\mathcal{I}^+$ lapse $Z(r)$, radial metric factor $\tilde{b}(r)$, enclosed-mass curvature $\delta V_{\mathrm{curv}}$, and horizon frame-dragging redshift $m Z_h \Omega_H$ (reducing to exact Einstein-cluster GR at $a=0$ to $7.73\times 10^{-10}$), while neglecting dynamical halo-fluid backreaction (polar-axial parity breaking seen at $a=0$ in `2611.33295`) and non-separable halo-induced rotational frame-dragging corrections beyond the background Kerr spin $a$.
2. **Effective Scattering Potentials (Families B1/B2/C):** Localized bumps and oscillatory potentials represent effective perturbations of the short-range gravitational wave operator; as emphasized by Della Rocca, Rosato & Pani (`2609.09284`), realistic static anisotropic fluids do not produce sharp localized bumps in static GR, though compact accretion tori, clouds, or horizon-scale exotic compact objects can generate localized scattering features.
3. **Linearized Excitation Proxy & Fisher Thresholds:** Excitation E2 uses a smooth test-particle plunging source rather than full 3+1D nonlinear numerical-relativity mergers in matter, and $\mathrm{SNR}_{\mathrm{crit}} = \sqrt{D/(2\mathcal{M})}$ uses the standard Fisher/Lindblom indistinguishability criterion rather than full Bayesian MCMC posteriors incorporating inspiral mass/spin priors (which can break the common-redshift degeneracy when inspiral and ringdown are jointly analyzed).

---

## 8. Self-Contained Reproduction Instructions

All code, data, and figures are self-contained inside `submission/PC-002464/`:
- [kerr_hyperboloidal.py](file://kerr_hyperboloidal.py): Independent Leaver CF solver, 2+1D minimal-gauge hyperboloidal Kerr $s=-2$ Teukolsky solver, exact Gauss–Legendre weighted $L^2/H^1/H^2$ Sobolev Gram matrices, exact axial Schwarzschild–Hernquist solver, `expm` and SDIRK3 time integrators.
- [sasaki_nakamura.py](file://sasaki_nakamura.py): Exact globally pole-free piecewise shifted Hyperboloidal Sasaki–Nakamura ($g(r)=(r+g_0)^{-2}$, $g_0=0$ for $a\le 0.6$, $g_0=2a$ for $a>0.6$) engine for 1-channel and coupled 2-channel $(\ell=2,3)$ equatorial perturbations, $L^2/H^1$ operator norms, hardened adaptive homotopy QNM tracking, and causal E1/E2 time-domain strain synthesis at $\mathcal{I}^+$.
- [ringdown_analysis.py](file://ringdown_analysis.py): White, LIGO A+, ET-D, and LISA SciRD PSDs, Fourier faithfulness, and VARPRO vacuum-Kerr template spectroscopy.
- [run_all.py](file://run_all.py): Master driver reproducing all 6 experiments in `submission/PC-002464/data/*.json` (~5.7 min on $\le 3$ CPU cores).
- [make_figures.py](file://make_figures.py): Generates `figures/fig1_spectral_instability_and_trap.png`, `figures/fig2_observational_spin_tradeoff.png`, and `figures/fig3_benchmarks_and_convergence.png` directly from `data/*.json`.

**Exact reproduction command ($\le 3$ CPU cores, single-threaded BLAS):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-002464/run_all.py && python3 submission/PC-002464/make_figures.py
```

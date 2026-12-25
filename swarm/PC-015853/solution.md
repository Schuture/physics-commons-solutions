# Hawking and Rotational-Superradiant Mixing of Entangled Modes in a Rotating Laboratory Analogue (PC-015853)

## 1. Executive Summary and Scope

We quantitatively determine how horizon Hawking pair creation and ergoregion rotational superradiance jointly determine the multi-channel Gaussian covariance matrix, bipartite and tripartite entanglement, nonseparability witnesses, thermal/loss robustness, and azimuth-resolved differential observables in two concrete $(2+1)$D axisymmetric draining-vortex analogues:

1. **Model 1 (Exact nondispersive draining-bathtub acoustic vortex):** $c_s = \hbar = k_B = 1$, drain radius $r_h = A$ (set $A=1$; all dimensionless results depend only on $\omega A$, $\beta = B/A$, $T_{\rm env}/T_H$, $z_{\rm sq}$, $\eta$, and $m$), ergosurface $r_e = A\sqrt{1+\beta^2}$, horizon angular velocity $\Omega_H = \beta/A$, and $\beta$-independent Hawking temperature $T_H = \kappa/(2\pi) = 1/(2\pi A)$. We solve the radial scattering ODE with Frobenius near-horizon initialization and normalized Hankel / asymptotic $1/r$ matching (Wronskian residual $\le 2.3\times 10^{-7}$ across production grids, $1.8\times 10^{-13}$ at tight tolerance), reproduce Table 2 of Belchior, Reis, and Silva (arXiv:2609.00642) to every quoted digit, and propagate the exact phase-retaining $6\times 6$ symplectic two-stage cascade $\bm{S}_{\omega m}^{\rm (tot)} = \bm{S}_{\omega m}^{\rm (erg)} \bm{S}_{\omega m}^{\rm (H)}$ (extending Agullo, Brady, Delhom, and Kranas, PRD 110, 025021 / arXiv:2307.06215, from Kerr to the rotating acoustic laboratory analogue).
2. **Model 2 (Dispersive Bogoliubov draining polariton vortex):** Exact 4th-order radial Bogoliubov–de Gennes (BdG) ODE with superluminal healing length $\xi > 0$, optional detuning mass gap $\mu_0 \ge 0$, smooth radial drain $v_r(r)$ ($-1.5 \to -0.1$), and azimuthal swirl $v_\theta(r)$ ($2.0 \to 0$). Using a 4th-order Gauss–Legendre Magnus propagator combined with an unconditionally stable Redheffer star product, we compute the exact pseudo-unitary $3\times 3$ and $2\times 2$ scattering matrices ($\|\bm{S}^\dagger\bm{\eta}_{\rm out}\bm{S}-\bm{\eta}_{\rm in}\|_\infty \le 4.3\times 10^{-6}$ on production grids and $3.1\times 10^{-8}$ at $n_{\rm slices}=640$) across all four kinematic frequency windows, directly testing and quantifying the breakdown of the nondispersive two-stage cascade ansatz and including polariton cavity propagation loss $\eta_k = \eta_{\rm det} e^{-\gamma \Delta r / |v_{g,k}|}$.

**Main new results:**
- **Exact analytic theorems (Model 1, thermal `in` at $n_{\rm env}$, vacuum `p, d`, $g \equiv \sinh^2 z_{\rm erg} = -\Gamma_m$, $h \equiv \sinh^2 z_H = (e^{2\pi A|\tilde\omega|}-1)^{-1}$, $\tilde\omega = \omega - m\Omega_H$):**
  1. *Cauchy–Schwarz / PPT thresholds:* In the non-superradiant (NSR, $\tilde\omega > 0$) sector, $\mathrm{LN}(\mathrm{out}|\mathrm{dn}) > 0 \iff n_{\rm env} < \Gamma_m/(1-\Gamma_m)$ (independent of $T_H$), while $\mathrm{LN}(\mathrm{out}|\mathrm{down}) \equiv 0$. In the superradiant (SR, $0 < \omega < m\Omega_H$, $\tilde\omega < 0$) sector, $\mathrm{LN}(\mathrm{out}|\mathrm{dn}) \equiv 0$ identically (the correlation flips from anomalous to normal), while $\mathrm{LN}(\mathrm{out}|\mathrm{down}) > 0 \iff g(1+n_{\rm env}+h) - n_{\rm env}h > 0$. Thus for $h \le g$, $\mathrm{out}|\mathrm{down}$ stays entangled at **arbitrarily high** $T_{\rm env}$ ($T_c = \infty$); for $h > g$, a finite critical temperature $T_c = \omega / \ln[1 + (h-g)/(g(1+h))]$ appears. Setting $h = n_{\rm env}$ recovers Eq. (35) of Delhom et al. (arXiv:2310.16031).
  2. *Symmetric V-cusp and thermal separability gap at $\omega = m\Omega_H$:* As $\tilde\omega \to 0^\pm$ at $T_{\rm env}=0$, the dominant bipartite entanglement vanishes linearly and symmetrically from both sides, $\mathrm{LN}(\mathrm{out}|\mathrm{dn})|_{\tilde\omega\to 0^+} \simeq \mathrm{LN}(\mathrm{out}|\mathrm{down})|_{\tilde\omega\to 0^-} \simeq \frac{2|\mathcal{T}_m(m\Omega_H)|^2}{m\Omega_H \ln 2}|\tilde\omega|$, while the total interior–exterior entanglement stays strictly positive and continuous at $\log_2(1 + 2\bar n_0 + 2\sqrt{\bar n_0(1+\bar n_0)})$ ($\bar n_0 = T_H|\mathcal{T}_m(m\Omega_H)|^2/(m\Omega_H)$). For any $T_{\rm env}>0$, a separability gap of full width $\Delta\omega_{\rm gap} \simeq 2 m\Omega_H n_{\rm env}(m\Omega_H)/|\mathcal{T}_m(m\Omega_H)|^2$ opens around $\omega = m\Omega_H$ where **both** bipartite pairs $\mathrm{out}|\mathrm{dn}$ and $\mathrm{out}|\mathrm{down}$ vanish while $\mathrm{LN}(\mathrm{out}|\mathrm{down,dn})$ remains large (100% delocalized tripartite entanglement).
  3. *Universal 1-ebit asymptotic suppression by a hot Hawking seed:* At $T_{\rm env}=0$ and fixed $g = \sinh^2 z_{\rm erg} > 0$, thermal Hawking seeding inhibits but never destroys ergoregion entanglement: $\lim_{h\to\infty}\mathrm{LN}(\mathrm{out}|\mathrm{down}) = \log_2(1+2g) = \log_2(\cosh 2z_{\rm erg}) > 0$, which approaches $\mathrm{LN}_{\rm erg} - 1\;\mathrm{ebit}$ at large $z_{\rm erg}$ (versus $\mathrm{LN}_{\rm erg} = \log_2 e^{2z_{\rm erg}}$ for $h=0$).
  4. *IR finiteness of entanglement rates in $(2+1)$D:* Unlike the logarithmically IR-divergent binned sparsity of arXiv:2609.00642, all exterior-coupled integrated entanglement rates $\dot{\mathcal{E}}_{A|B} = \sum_m \int_0^\infty \frac{d\omega}{2\pi}\,\mathrm{LN}_{A|B}(\omega,m)$ are strictly IR-finite ($\mathrm{LN}(\mathrm{out}|\mathrm{int}) \to \log_2(3+2\sqrt2) = 2.543107$ and $\mathrm{LN}(\mathrm{down}|\mathrm{dn}) \simeq -\log_2(3\pi A\omega/2)$ for $m=0, \omega\to 0^+$).
- **Integrated entanglement crossover in Model 1:** At $T_{\rm env}=0$, the ergoregion-generated rate $\dot{\mathcal{E}}(\mathrm{out}|\mathrm{down})$ overtakes the horizon Hawking rate $\dot{\mathcal{E}}(\mathrm{out}|\mathrm{dn})$ at $\beta_*^{(\mathrm{eq})} = 0.9893$ (right next to the geometric sparsity crossing $\beta_*^{(\mathrm{geo})} \simeq 0.97$ of arXiv:2609.00642). The SR sector carries $0\%, 4.78\%, 18.39\%, 34.88\%, 49.51\%, 69.48\%$ of $\dot{\mathcal{E}}(\mathrm{out}|\mathrm{down,dn})$ at $\beta = 0, 0.25, 0.50, 0.75, 1.00, 1.50$. Rotation also stabilizes total entanglement against a hot bath: at $T_{\rm env}=5T_H$, $\dot{\mathcal{E}}(\mathrm{out}|\mathrm{int}) = 1.76404$ at $\beta=1.5$ is $8.93\times$ larger than the nonrotating value $0.19753$ (and $\dot{\mathcal{E}}(\mathrm{out}|\mathrm{down})=0.97372$ exceeds $\dot{\mathcal{E}}(\mathrm{out}|\mathrm{dn})=0.35965$ by $2.71\times$).
- **Azimuthal convergence subtlety:** Because $\mathrm{LN} \sim |t|$ while flux $\bar n \sim |t|^2$, the mode sum over $m$ converges much more slowly for entanglement than for number/energy fluxes (at $\beta=1.0$, truncating at $m_{\max}=12$ leaves only $9.5\times 10^{-7}$ error in $\dot E$ but $4.7\times 10^{-4}$ in $\dot{\mathcal{E}}(\mathrm{out}|\mathrm{int})$). Meanwhile, the pure-interior pair rate $\sum_m \dot{\mathcal{E}}(\mathrm{down}|\mathrm{dn})$ diverges with $m_{\max}$ because barrier-trapped high-$m$ modes still undergo horizon pair creation, and the total thermal-bath outgoing flux $\dot N_{\rm out}(T_{\rm env}>0)$ depends on the retained $m$-window via reflected exterior thermal modes $(1-\Gamma_m)n_{\rm env}$.
- **Squeezed-input revival and loss crossover (Model 1):** At $(\omega=0.8, m=1, \beta=1.0)$, 9 dB single-mode squeezing ($z_{\rm sq}=1.04$) on `in` revives $\mathrm{LN}(\mathrm{out}|\mathrm{down})$ from $0$ to $0.4028$ at $T_{\rm env}=10T_H$, but degrades entanglement relative to vacuum input once symmetric efficiency drops to $\eta \lesssim 0.84$ (e.g. $0.6085$ vs $0.6701$ at $\eta=0.80$).
- **Dispersive polariton vortex physics (Model 2):** Superluminal dispersion splits the co-rotating $m=+3$ spectrum ($m\Omega_{\rm in}=0.60$, $\omega_{\max}^{\rm (disp)}=0.40102$ at $\xi=1.0$) into four sharp windows: $2\times 2$ pure SR ($0<\omega<0.199$), $3\times 3$ mixed Hawking+SR ($0.199<\omega<0.60$), $3\times 3$ NSR Hawking ($0.60<\omega<1.001$), and $2\times 2$ unitary ($\omega>1.001$). Three concrete departures from Model 1 emerge:
  1. *Breakdown of the two-stage cascade ansatz:* Identifying fast vs. slow inner outgoing modes by $|v_g|$ (since the fast branch flips norm from `down(+)` for $\tilde\omega>0$ to `dn(-)` for $\tilde\omega<0$, matching Model 1's labeling), the forbidden cascade entry $|S_{{\rm slow},{\rm in}}|^2$ reaches $0.7278$ at $(\omega=0.40, m=+3, \xi=0.25)$ (and $0.9891$ at $\omega=0.55, \xi=1.0$), and the consistent anomalous-to-normal ratios $|\beta/\alpha|^2$ disagree strongly: $r_{\rm out}\equiv |S_{{\rm out,d}}|^2/|S_{{\rm out,p}}|^2 = 0.1653$ vs $r_{\rm fast}\equiv |S_{{\rm dn,p}}|^2/|S_{{\rm dn,d}}|^2 = 0.0477$ ($3.46\times$ mismatch) and $r_{\rm slow}\equiv |S_{{\rm down,d}}|^2/|S_{{\rm down,p}}|^2 = 0.5762$ ($12.1\times$ vs $r_{\rm fast}$; $\ln r_{\rm out}/\ln r_{\rm slow} = 3.265$). At $(\omega=0.40, \xi=1.0, r_{\rm out}=100)$, $r_{\rm out}=0.1894$, $r_{\rm fast}=0.0358$ ($5.28\times$), and $r_{\rm slow}=0.4911$.
  2. *Sub-unit reflectivity with strong quantum pair creation:* At $(\omega=0.40, m=+3, \xi=1.0)$, horizon absorption ($|S_{{\rm down},{\rm in}}|^2 = 0.67739$) exceeds SR amplification ($|S_{{\rm dn},{\rm in}}|^2 = 0.34024$), giving $|\mathcal{R}|^2 = 0.66284 < 1$ even while $\mathrm{LN}(\mathrm{out}|\mathrm{dn}) = 0.43942$ and $\mathrm{LN}(\mathrm{out}|\mathrm{int}) = 0.79963$. Over the same window the horizonless vortex (`hl+3`, $v_r=-0.1$) is completely closed by the centrifugal gap ($\mathrm{ch}=1$, $\mathrm{LN}=0$), because only the radial drain Doppler-shifts the negative-norm branch into positivity.
  3. *Direct pairing on the negative-norm branch:* In Model 2, $\mathrm{out}$ pairs with `dn(-)` (the fast negative-norm branch when $\tilde\omega<0$, slow when $\tilde\omega>0$) across all three active windows, while `out|down` remains $0$ at $z_{\rm sq}=0$ (becoming entangled, $0.2671$ at $z_{\rm sq}=1.04$, only with input squeezing).
- **Differential measurement isolating rotational scattering:** We specify a 3-step protocol combining (i) stimulated-probe extraction of $|\mathcal{R}_m(\omega)|, |\mathcal{T}_m(\omega)|$ and phase $\phi_R - \phi_T$, (ii) $m=0$/NSR calibration of $T_H$ and $n_{\rm env}(\omega)$, and (iii) $\pm m$ parity-differential correlation/entanglement tomography $\Delta_{\pm m}\mathcal{O}(\omega,|m|) = \mathcal{O}(\omega,+|m|) - \mathcal{O}(\omega,-|m|)$ plus mixing excesses $\Delta\bar n_{\rm mix} = (|\mathcal{R}_m|^2-1)h_m$ and $\Xi_{\rm mix} = \langle a_{\rm out}a_{\rm down}\rangle/(\mathcal{R}_m t_m^*) - 1 - n_{\rm env} = h_m$, mapped directly to optical sideband/OAM channels $(\omega_p+\omega, C+m)$ and $(\omega_p-\omega, C-m)$ in polariton cavities.

**Exact scope and limitations:** All results are for linearized bosonic fluctuations on fixed, stationary, axisymmetric backgrounds (no backreaction, no dynamical ergoregion instability, no nonlinear four-wave-mixing background, no self-consistent 2D driven-dissipative GPE vortex with non-uniform density $n_0(r)$ or defect-supported QNM cavity, and no microscopic exciton-reservoir or lattice-phonon spectral bath beyond the parameterized Gaussian thermal inputs and independent leg losses). Model 1 covers $0\le\beta\le 1.5$ (plus zero-drain check to $\beta=4$), $T_{\rm env}/T_H\in[0,5]$, $z_{\rm sq}\in[0,1.04]$, $\eta\in[0.3,1.0]$. Model 2 uses a smooth `tanh` draining-vortex profile (with flat-$\partial_r v_r$ asymptotic eigenbases) for $m\in\{0,\pm 3\}$, $\xi\in[0.25,2.0]$, and gapped check $\mu_0=0.05$. What remains open is listed in Section 9.

---

## 2. Model 1: Nondispersive $(2+1)$D Draining-Bathtub Acoustic Vortex

### 2.1 Effective Metric, Radial ODE, and Full Complex Scattering Matrix

In natural acoustic units $c_s = \hbar = k_B = 1$, for an inward draining swirling flow $\bm{v}(r) = -(A/r)\hat{\bm{r}} + (B/r)\hat{\bm{\phi}}$ ($A>0, B\ge 0, \beta \equiv B/A$), the Painlevé–Gullstrand acoustic metric is
$$ds^2 = dt^2 - \left(dr + \frac{A}{r}dt\right)^2 - \left(r\,d\phi - \frac{B}{r}dt\right)^2.$$
(Note: arXiv:2609.00642 Eq. (1) writes $dr - (A/r)dt$ while stating $v_r=-A/r$ and using the correct Boyer–Lindquist metric in Eq. (2); using $dr + (A/r)dt$ matches the black-hole inward horizon consistently.) Under $dt_{\rm BL} = dt - \frac{A}{rf(r)}dr$ and $d\phi_{\rm BL} = d\phi - \frac{AB}{r^3 f(r)}dr$, with $f(r)=1-A^2/r^2$ and $g(r)=1-(A^2+B^2)/r^2$, this takes the Boyer–Lindquist form
$$ds^2 = g(r)\,dt_{\rm BL}^2 - \frac{dr^2}{f(r)} + 2B\,dt_{\rm BL}\,d\phi_{\rm BL} - r^2 d\phi_{\rm BL}^2,$$
with acoustic horizon $r_h = A$, ergosurface $r_e = A\sqrt{1+\beta^2}$, horizon angular velocity $\Omega_H = B/A^2 = \beta/A$, surface gravity $\kappa = 1/A$, and Hawking temperature $T_H = \kappa/(2\pi) = 1/(2\pi A)$ strictly independent of $\beta$.

Setting $\Phi = e^{-i\omega t_{\rm BL} + im\phi_{\rm BL}} u_{\omega m}(r)/\sqrt{r}$ and $dr_*/dr = 1/f(r)$ ($r_* = r + \frac{A}{2}\ln\frac{r-A}{r+A}$), $\Box_g\Phi=0$ yields (matching arXiv:2609.00642 Eqs. (20)–(21)):
$$\frac{d^2 u_{\omega m}}{dr_*^2} + \left[\left(\omega - \frac{mB}{r^2}\right)^2 - V_m(r)\right] u_{\omega m} = 0, \qquad V_m(r) = f(r)\left[\frac{m^2-1/4}{r^2} + \frac{5A^2}{4r^4}\right].$$
Writing $\tilde\omega \equiv \omega - m\Omega_H$ and taking the two basis solutions
$$u^{(1)} \sim \begin{cases}\mathcal{T}_m e^{-i\tilde\omega r_*}, & r_*\to-\infty,\\ e^{-i\omega r_*} + \mathcal{R}_m e^{+i\omega r_*}, & r_*\to+\infty,\end{cases}\qquad u^{(2)} \sim \begin{cases}e^{+i\tilde\omega r_*} + \tilde{\mathcal{R}}_m e^{-i\tilde\omega r_*}, & r_*\to-\infty,\\ \tilde{\mathcal{T}}_m e^{+i\omega r_*}, & r_*\to+\infty,\end{cases}$$
exact constancy of the four Wronskians $W(u^{(1)},u^{(1)*})$, $W(u^{(2)},u^{(2)*})$, $W(u^{(1)},u^{(2)})$, and $W(u^{(1)},u^{(2)*})$ implies (for all signs of $\tilde\omega$):
$$\Gamma_m(\omega) \equiv 1 - |\mathcal{R}_m|^2 = \frac{\tilde\omega}{\omega}|\mathcal{T}_m|^2, \qquad \tilde{\mathcal{T}}_m = \frac{\tilde\omega}{\omega}\mathcal{T}_m, \qquad \tilde{\mathcal{R}}_m = -\frac{\mathcal{T}_m}{\mathcal{T}_m^*}\mathcal{R}_m^*.$$
(Note that the sign of $\tilde\omega$ cancels in $\tilde{\mathcal{R}}_m$.) Note that $e^{-i\omega t_{\rm BL}+im\phi_{\rm BL}}e^{-i\tilde\omega r_*} \to e^{-i\omega t + im\phi}$ as $r\to A$, so $u^{(1)}$ is strictly regular at the future horizon $H^+$ for both $\tilde\omega>0$ and $\tilde\omega<0$.

Normalizing continuum waves by $(4\pi\omega)^{-1/2}$ at $r_*\to+\infty$ and $(4\pi|\tilde\omega|)^{-1/2}$ at $r_*\to-\infty$ defines the flux-normalized amplitudes $t_m = \sqrt{|\tilde\omega|/\omega}\,\mathcal{T}_m$ and $T_m = \mathrm{sgn}(\tilde\omega)\,t_m$. The mode transformation $\bm{B}_{\omega m} = \begin{pmatrix}\mathcal{R}_m & T_m \\ t_m & \tilde{\mathcal{R}}_m\end{pmatrix}$ is unitary for NSR ($\tilde\omega > 0$, $|\mathcal{R}_m|=\sin\theta$, $|t_m|=\cos\theta=\sqrt{\Gamma_m}$) and pseudo-unitary $\bm{B}^\dagger\mathrm{diag}(1,-1)\bm{B}=\mathrm{diag}(1,-1)$ for SR ($0<\omega<m\Omega_H$, $|\mathcal{R}_m|=\cosh z_{\rm erg}$, $|t_m|=\sinh z_{\rm erg}=\sqrt{-\Gamma_m}$).

### 2.2 Symplectic Two-Stage Cascade and Exact Covariance Formulas

In the complex operator ordering $\hat{\bm{A}} = (\hat a_0, \hat a_1, \hat a_2, \hat a_0^\dagger, \hat a_1^\dagger, \hat a_2^\dagger)^\top$ mapping $(\mathrm{in, p, d}) \xrightarrow{\bm{S}^{\rm (H)}} (\mathrm{in, up, dn}) \xrightarrow{\bm{S}^{\rm (erg)}} (\mathrm{out, down, dn})$, with $[\hat A^I, \hat A^J] = \Omega^{IJ}$ ($\bm\Omega = \begin{pmatrix}0 & \mathbb{I}_3 \\ -\mathbb{I}_3 & 0\end{pmatrix}$) and $\sigma^{IJ} = \langle\{\hat A^I-\mu^I, \hat A^J-\mu^J\}\rangle$, the total symplectic matrix $\bm{S}_{\omega m}^{\rm (tot)} = \bm{S}_{\omega m}^{\rm (erg)}\bm{S}_{\omega m}^{\rm (H)}$ retains all exact scattering phases (`gaussian_cascade.py`). Note that in the *nondispersive* draining-bathtub metric, the partner mode `dn` propagates strictly behind the future horizon $H^+$ and cannot backscatter into the exterior, so the two-stage factorization $\bm{S}^{\rm (tot)} = \bm{S}^{\rm (erg)}\bm{S}^{\rm (H)}$ is exact for the late-time Unruh state (as in Kerr, arXiv:2307.06215); it becomes an approximate ansatz only when short-wavelength dispersion is turned on (Model 2).

- **Horizon squeezer $\bm{S}^{\rm (H)}$:** $\hat a_{\rm up} = \cosh z_H\,\hat a_{\rm p} + \sinh z_H\,\hat a_{\rm d}^\dagger$, $\hat a_{\rm dn} = \cosh z_H\,\hat a_{\rm d} + \sinh z_H\,\hat a_{\rm p}^\dagger$, $\hat a_{\rm in}\mapsto\hat a_{\rm in}$, with $h \equiv \sinh^2 z_H = (e^{2\pi A|\tilde\omega|}-1)^{-1}$.
- **Ergoregion block $\bm{S}^{\rm (erg)}$:**
  - *NSR ($\tilde\omega>0$):* $\hat a_{\rm out} = \mathcal{R}_m\hat a_{\rm in} + t_m\hat a_{\rm up}$, $\hat a_{\rm down} = T_m\hat a_{\rm in} + \tilde{\mathcal{R}}_m\hat a_{\rm up}$, $\hat a_{\rm dn}\mapsto\hat a_{\rm dn}$. Here `out` and `down` carry azimuthal number $+m$, while `dn` carries $-m$.
  - *SR ($\tilde\omega<0$):* Because $f^{\rm (up)}, f^{\rm (down)}$ have negative Klein–Gordon norm, the positive-norm modes are $\varphi^{\rm (up)}=\bar f^{\rm (up)}$ and $\varphi^{\rm (down)}=\bar f^{\rm (down)}$ (azimuthal number $-m$, co-rotating frequency $-\tilde\omega>0$), giving $\hat a_{\rm out} = \mathcal{R}_m\hat a_{\rm in} + T_m\hat a_{\rm up}^\dagger$, $\hat a_{\rm down} = \tilde{\mathcal{R}}_m^*\hat a_{\rm up} + t_m^*\hat a_{\rm in}^\dagger$, $\hat a_{\rm dn}\mapsto\hat a_{\rm dn}$. Here `out` and `dn` carry $+m$, while `down` carries $-m$.

Note that in **both** regimes, the anomalous interior partner of `out(+m)` carries azimuthal number $-m$ (`dn(-m)` in NSR, `down(-m)` in SR), while the normally correlated mode carries $+m$ (`down(+m)` in NSR, `dn(+m)` in SR).

For thermal `in` ($\langle \hat a_{\rm in}^\dagger\hat a_{\rm in}\rangle = n_{\rm env}$) and vacuum `p, d`, exact closed-form output moments are:

| Quantity | NSR ($\tilde\omega > 0$) | SR ($0<\omega<m\Omega_H$, $g\equiv\sinh^2 z_{\rm erg}$) |
|---|---|---|
| $\bar n_{\rm out}$ | $(1-\Gamma_m)n_{\rm env} + \Gamma_m h$ | $n_{\rm env} + g(1 + n_{\rm env} + h)$ |
| $\bar n_{\rm down}$ | $\Gamma_m n_{\rm env} + (1-\Gamma_m) h$ | $g(1 + n_{\rm env}) + (1+g)h$ |
| $\bar n_{\rm dn}$ | $h$ | $h$ |
| $\langle a_{\rm out}a_{\rm dn}\rangle$ | $t_m\sqrt{h(1+h)}$ | $0$ |
| $\langle a_{\rm out}^\dagger a_{\rm dn}\rangle$ | $0$ | $T_m^*\sqrt{h(1+h)}$ |
| $\langle a_{\rm out}a_{\rm down}\rangle$ | $0$ | $\mathcal{R}_m t_m^*(1+n_{\rm env}+h)$ |
| $\langle a_{\rm out}^\dagger a_{\rm down}\rangle$ | $\mathcal{R}_m^* t_m(n_{\rm env}-h)$ | $0$ |
| $\langle a_{\rm down}a_{\rm dn}\rangle$ | $\tilde{\mathcal{R}}_m\sqrt{h(1+h)}$ | $\tilde{\mathcal{R}}_m^*\sqrt{h(1+h)}$ |

Direct $6\times 6$ matrix propagation matches all nine closed-form entries to max error $5.79\times 10^{-12}$, with symplectic error $\max\|\bm{S}\bm{\Omega}\bm{S}^\top - \bm{\Omega}\|_\infty \le 1.16\times 10^{-11}$ (`reproduce_all.py`). At $n_{\rm env}=0$, $\bar n_{\rm out} = \Gamma_m/(e^{\tilde\omega/T_H}-1)$ in both regimes, reproducing Eq. (27) of arXiv:2609.00642.

### 2.3 Logarithmic Negativity, Duan Criterion, and Exact Analytic Theorems

For any $1|N$ bipartition of a Gaussian state, $\mathrm{LN}(\sigma_{AB}) = \sum_I \max(0,-\log_2\tilde\nu_I)$ (where $\tilde\nu_I$ are the symplectic eigenvalues of the partially transposed covariance matrix $\tilde\sigma_{AB} = \bm{T}_A\sigma_{AB}\bm{T}_A$, obtained by swapping $a_k\leftrightarrow a_k^\dagger$ in $A$) is strictly necessary and sufficient for entanglement. For a two-mode zero-squeezing pair with occupations $\bar n_j, \bar n_k$ and anomalous correlator $c_{jk} = \langle a_j a_k\rangle$ ($a_j = 1+2\bar n_j$),
$$\tilde\nu_{\min} = \frac{1}{2}\left[(a_j+a_k) - \sqrt{(a_j-a_k)^2 + 16|c_{jk}|^2}\right],$$
so $\mathrm{LN}>0 \iff \tilde\nu_{\min}<1 \iff \Delta_{\rm CS}(j,k) \equiv |c_{jk}|^2 - \bar n_j\bar n_k > 0$, which is also identically equivalent to the optimal asymmetric Duan criterion $D_{\rm asym} = \min_{r>0} \frac{r a_j + a_k/r - 4|c_{jk}|}{r + 1/r} < 1$ (with symmetric Duan value $D_{\rm sym} = 1 + \bar n_j + \bar n_k - 2|c_{jk}| < 1$ certifying entanglement in balanced homodyne detection at optimal LO phase $\arg(c_{jk})$).

Four exact consequences follow immediately and are verified numerically in `model1_extras.json` and `reproduce_all.py`:

1. **Exact separability thresholds:**
   - NSR: $\Delta_{\rm CS}(\mathrm{out},\mathrm{dn}) = h[\Gamma_m - (1-\Gamma_m)n_{\rm env}] \implies n_c^{\rm (out|dn)} = \Gamma_m/(1-\Gamma_m)$ (independent of $T_H$); $\Delta_{\rm CS}(\mathrm{down},\mathrm{dn}) = h[(1-\Gamma_m) - \Gamma_m n_{\rm env}] \implies n_c^{\rm (down|dn)} = (1-\Gamma_m)/\Gamma_m$; $\mathrm{LN}(\mathrm{out}|\mathrm{down})\equiv 0$.
   - SR: $\Delta_{\rm CS}(\mathrm{out},\mathrm{down}) = g(1+n_{\rm env}+h) - n_{\rm env}h \implies n_c^{\rm (out|down)} = \frac{g(1+h)}{h-g}$ for $h>g$ and $n_c = \infty$ ($T_c = \infty$) for $h\le g$; $\Delta_{\rm CS}(\mathrm{down},\mathrm{dn}) = h(1-g n_{\rm env}) \implies n_c^{\rm (down|dn)} = 1/g$; $\mathrm{LN}(\mathrm{out}|\mathrm{dn})\equiv 0$. Setting $h=n_{\rm env}$ gives $n_c = g + \sqrt{g(1+g)}$, matching arXiv:2310.16031 Eq. (35).
2. **Symmetric V-cusp and thermal separability gap at $\omega = m\Omega_H$:** Writing $\bar n_0 \equiv \frac{T_H}{m\Omega_H}|\mathcal{T}_m(m\Omega_H)|^2$, as $\tilde\omega\to 0^\pm$ we have $g$ or $\Gamma_m = \bar n_0/h + O(h^{-2})$ and $h = T_H/|\tilde\omega| - 1/2 + O(|\tilde\omega|)$. Expanding $\tilde\nu_{\min}$ gives $\tilde\nu_{\min} = 1 - 2\bar n_0/h + O(h^{-2})$ on **both** sides:
   $$\mathrm{LN}(\mathrm{out}|\mathrm{dn})\Big|_{\tilde\omega\to 0^+} \simeq \mathrm{LN}(\mathrm{out}|\mathrm{down})\Big|_{\tilde\omega\to 0^-} \simeq \frac{2\bar n_0}{\ln 2}\frac{|\tilde\omega|}{T_H} = \frac{2|\mathcal{T}_m(m\Omega_H)|^2}{m\Omega_H\ln 2}\,|\tilde\omega|.$$
   Meanwhile $\bar n_{\rm out}\to \bar n_0$ continuously, so $\mathrm{LN}(\mathrm{out}|\mathrm{down,dn})\to \log_2(1+2\bar n_0+2\sqrt{\bar n_0(1+\bar n_0)})>0$. For $(m=1,\beta=1.0)$ we find $|\mathcal{T}_1(1)|^2 = 1.67750684$, $\bar n_0 = 0.26698350$, slope $4.84026158$, $\mathrm{LN}(\mathrm{out}|\mathrm{int})\to 1.43144958$; at $\delta\omega = -10^{-5}, +10^{-5}$ the numerical-to-analytic ratios are $1.000022$ and $1.000018$ (`model1_extras.json`). At $T_{\rm env}>0$, both bipartite criteria fail inside the gap $|\tilde\omega| \lesssim m\Omega_H n_{\rm env}(m\Omega_H)/|\mathcal{T}_m(m\Omega_H)|^2$ (for $n_{\rm env}=0.1$, half-width $0.0596$): at $\delta\omega = \pm 0.030$, $\mathrm{LN}(\mathrm{out}|\mathrm{dn}) = \mathrm{LN}(\mathrm{out}|\mathrm{down}) = 0$, while $\mathrm{LN}(\mathrm{out}|\mathrm{int}) = 1.34655\;(-0.030)$ and $1.31456\;(+0.030)$ — 100% tripartite delocalized entanglement.
3. **Hot-Hawking-seed 1-ebit limit ($T_{\rm env}=0$, fixed $g>0$):** Expanding $\tilde\nu_{\min}(\mathrm{out}|\mathrm{down})$ for $h\to\infty$ gives $\tilde\nu_{\min}\to 1/(1+2g) = 1/\cosh(2z_{\rm erg})$, so
   $$\lim_{h\to\infty}\mathrm{LN}(\mathrm{out}|\mathrm{down})\Big|_{T_{\rm env}=0} = \log_2(1 + 2g) = \log_2(\cosh 2z_{\rm erg}) > 0,$$
   compared to $\mathrm{LN}_{\rm erg} = \log_2 e^{2z_{\rm erg}}$ for $h=0$. Thus a hot Hawking seed inhibits ergoregion entanglement by at most $1$ exact ebit at large $z_{\rm erg}$ (at $g=0.195444$: $1.237332$ at $h=0$ vs $0.47600722$ at $h=10^6$, limit $0.47600687$).
4. **$m=0$ IR limits ($\omega\to 0^+$):** Using $\Gamma_0\simeq 2\pi A\omega$ and $h\simeq (2\pi A\omega)^{-1}$, $\bar n_{\rm out}\to 1$, so $\mathrm{LN}(\mathrm{out}|\mathrm{int})\to \log_2(3+2\sqrt2) = 2.543107$ (at $\omega=0.0005$: $2.539903$), $\mathrm{LN}(\mathrm{out}|\mathrm{dn})\simeq 4\pi A\omega/\ln 2$ ($0.00905$ vs $0.00906$), and $\mathrm{LN}(\mathrm{down}|\mathrm{dn})\simeq -\log_2(3\pi A\omega/2)$ ($8.73008$ vs $8.72933$) — all integrable, so every exterior-coupled rate $\dot{\mathcal{E}}_{A|B}$ is IR-finite.

---

## 3. Model 1 Numerical Results, Benchmark, and Convergence

### 3.1 Numerical Method and Validation Against arXiv:2609.00642

We integrate the radial ODE in $s = \ln((r-A)/A)$ on $r\in[A(1+x_{\rm in}), 2A]$ using an 8th-order Frobenius near-horizon series, and in $r$ on $[2A, r_{\max}]$ using `DOP853`. At $r_{\max} = \max(80, \min(2000, 20/\omega))$ (enlarged up to $600$ when needed for $m\ne 0$), we match to an 8th-order asymptotic $1/r$ series when $\omega r_{\max} \ge \max(25, 2.5(m^2+1))$ and to exact phase-aligned normalized Hankel functions $\sqrt{\pi\omega r/2}\,H_m^{(1,2)}(\omega r)e^{\pm i[\omega(r_*-r)+m\pi/2+\pi/4]}$ otherwise; deeply tunneling modes with WKB barrier action $S_{\rm WKB} > 35$ ($|\mathcal{T}_m|^2 < 10^{-30}$) are set to pure reflection ($\mathcal{T}_m=0$) to avoid float64 overflow. We evaluate $\Gamma_m$ using the cancellation-safe flux identity $\Gamma_m = (\tilde\omega/\omega)|\mathcal{T}_m|^2$. Frequency integrals use composite Gauss–Legendre quadrature split at $\omega = m\beta$ (avoiding the measure-zero $\tilde\omega=0$ pole, where `horizon_squeezer(0.0)` explicitly raises `ValueError`).

**Limiting checks:**
- Low-frequency absorption ($\beta=1.0$, $\omega A=0.01$): $\sigma_{\rm abs} = 6.1010$ vs $2\pi A = 6.2832$ (rel. $-2.9\%$; at $\beta=0, \omega A=0.005$: $6.1857$, rel. $-1.55\%$).
- High-frequency capture ($\omega A=4.0$, $\beta=1.0$): $\sigma_{\rm abs} = 5.6664$ vs $\Delta b = 4\sqrt{2} = 5.6569$ ($+0.17\%$).
- Zero-circulation ($\beta=0$): exact $m\leftrightarrow -m$ symmetry ($m=\pm 4$ both give $N=2.28\times 10^{-7}$, $\mathrm{LN}(\mathrm{out}|\mathrm{dn})=6.22\times 10^{-4}$), $\mathrm{LN}(\mathrm{out}|\mathrm{down})\equiv 0$.
- Zero-drain limit ($B=1, \omega=0.8, m=1, A\to 0$, `model1_extras.json`): as $A = 1.00, 0.70, 0.50, 0.35, 0.25$ ($\beta = 1.00\to 4.00$), $h = 3.98\times 10^{-1} \to 4.27\times 10^{-11}$, and $|\mathrm{LN}(\mathrm{out}|\mathrm{down}) - \mathrm{LN}_{\rm erg}| = 3.36\times 10^{-1}, 6.13\times 10^{-3}, 6.21\times 10^{-5}, 1.34\times 10^{-7}, 6.16\times 10^{-11}$, converging smoothly to pure ergoregion superradiance (Delhom et al. arXiv:2310.16031).
- Exact benchmark match to Table 2 of Belchior, Reis, and Silva (arXiv:2609.00642) (`model1_convergence.json`, `prod_n16`):

| $\beta$ | $\Sigma_N/\Delta b$ (ours / 2609.00642) | $\Sigma_E/\Delta b$ (ours / 2609.00642) | $\langle\omega\rangle_{\rm em}/T_H$ (ours / 2609.00642) | $\eta_T$ (ours / 2609.00642) | $\eta_{\rm sp}$ (ours / 2609.00642) |
|---|---|---|---|---|---|
| 0.00 | 1.1369 / 1.14 | 1.0363 / 1.04 | 1.3323 / 1.33 | 1.2276 / 1.23 | 1.1191 / 1.12 |
| 0.50 | 1.3914 / 1.39 | 2.3267 / 2.33 | 2.4441 / 2.44 | 0.8972 / 0.90 | 1.5003 / 1.50 |
| 1.00 | 2.2508 / 2.25 | 9.3295 / 9.33 | 6.0580 / 6.06 | 0.4385 / 0.44 | 1.8174 / 1.82 |
| 1.50 | 3.7562 / — | 30.8721 / — | 12.0122 / — | 0.2061 / — | 1.6940 / — |

Notably, extending beyond $\beta=1$ reveals that $\eta_{\rm sp}$ peaks near $\beta\approx 1$ and turns down to $1.6940$ at $\beta=1.50$.

### 3.2 Convergence Tables (Model 1, $\beta=1.0$, $T_{\rm env}=0$, $A=1$)

| Grid | $n_{\rm seg}$ | $\omega_{\rm tail}$ | $x_{\rm in}$ | `rtol` | $[m_{\rm lo}, m_{\rm hi}]$ | max Wronsk. | $\dot N$ | $\dot E$ | $\dot{\mathcal{E}}(\mathrm{o}|\mathrm{dn})$ | $\dot{\mathcal{E}}(\mathrm{o}|\mathrm{d})$ | $\dot{\mathcal{E}}(\mathrm{o}|\mathrm{int})$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `coarse_n8` | 8 | 3.0 | $10^{-5}$ | $10^{-7}$ | $[-3,10]$ | $3.7\times 10^{-6}$ | 0.0844372 | 0.0814292 | 0.3372948 | 0.3476891 | 0.9409278 |
| `med_n12` | 12 | 3.5 | $10^{-6}$ | $10^{-8}$ | $[-3,12]$ | $3.3\times 10^{-7}$ | 0.0844350 | 0.0814115 | 0.3380822 | 0.3480133 | 0.9427178 |
| `prod_n16` | 16 | 3.5 | $10^{-6}$ | $10^{-9}$ | $[-3,14]$ | $9.6\times 10^{-8}$ | 0.0844351 | 0.0814087 | 0.3382850 | 0.3480892 | 0.9431908 |
| `fine_n24` | 24 | 4.5 | $10^{-7}$ | $10^{-10}$ | $[-3,16]$ | $9.4\times 10^{-8}$ | 0.0844350 | 0.0814085 | 0.3383819 | 0.3481054 | 0.9433583 |

Relative differences of `prod_n16` vs `fine_n24`: $\dot N$: $1.72\times 10^{-7}$; $\dot E$: $2.75\times 10^{-6}$; $\dot{\mathcal{E}}(\mathrm{o}|\mathrm{dn})$: $2.86\times 10^{-4}$; $\dot{\mathcal{E}}(\mathrm{o}|\mathrm{d})$: $4.65\times 10^{-5}$; $\dot{\mathcal{E}}(\mathrm{o}|\mathrm{int})$: $1.78\times 10^{-4}$.

**Cumulative $m_{\max}$ convergence at $\beta=1.0, T_{\rm env}=0$** (`model1_thermal.json`, plus $m=15\text{–}18$ tail in `model2_checks.json`):

| $m_{\max}$ | $|\Delta \dot N|$ | $|\Delta \dot E|$ | $|\Delta\dot{\mathcal{E}}(\mathrm{o}|\mathrm{dn})|$ | $|\Delta\dot{\mathcal{E}}(\mathrm{o}|\mathrm{d})|$ | $|\Delta\dot{\mathcal{E}}(\mathrm{o}|\mathrm{int})|$ |
|---|---|---|---|---|---|
| 2 | $5.96\times 10^{-3}$ | $1.95\times 10^{-2}$ | $9.07\times 10^{-2}$ | $1.23\times 10^{-1}$ | $3.06\times 10^{-1}$ |
| 4 | $4.93\times 10^{-4}$ | $2.69\times 10^{-3}$ | $3.13\times 10^{-2}$ | $3.22\times 10^{-2}$ | $9.63\times 10^{-2}$ |
| 6 | $3.89\times 10^{-5}$ | $3.02\times 10^{-4}$ | $1.01\times 10^{-2}$ | $7.77\times 10^{-3}$ | $2.84\times 10^{-2}$ |
| 8 | $3.14\times 10^{-6}$ | $3.21\times 10^{-5}$ | $3.10\times 10^{-3}$ | $1.80\times 10^{-3}$ | $8.06\times 10^{-3}$ |
| 10 | $3.26\times 10^{-7}$ | $4.33\times 10^{-6}$ | $8.82\times 10^{-4}$ | $3.95\times 10^{-4}$ | $2.15\times 10^{-3}$ |
| 12 | $5.92\times 10^{-8}$ | $9.48\times 10^{-7}$ | $2.02\times 10^{-4}$ | $7.32\times 10^{-5}$ | $4.70\times 10^{-4}$ |
| $m=15\text{–}18$ sum | $2.89\times 10^{-8}$ | $5.44\times 10^{-7}$ | $7.13\times 10^{-5}$ | $2.02\times 10^{-5}$ | $1.61\times 10^{-4}$ |

Because two-mode squeezing entanglement scales as $\mathrm{LN}\sim |t|$ whereas flux scales as $|t|^2$, the angular-momentum sum for entanglement converges roughly **three orders of magnitude slower** than for particle number or energy (even $m_{\max}=12$, sufficient for arXiv:2609.00642's fluxes, leaves $4.7\times 10^{-4}$ ebits/$A^{-1}$ in $\dot{\mathcal{E}}(\mathrm{o}|\mathrm{int})$). By contrast, the purely interior pair rate $\sum_m \dot{\mathcal{E}}(\mathrm{down}|\mathrm{dn})$ grows without bound as $m_{\max}\to\infty$ (`1.43 -> 2.86 -> 4.95 -> 7.61` in `run_model1.log`, `rel_diff=0.129` at `prod_n16` vs `fine_n24`) because barrier-trapped high-$m$ modes undergo unattenuated horizon pair creation across $\omega = m\Omega_H$ with $\mathrm{LN}(\mathrm{down}|\mathrm{dn})\simeq 2z_H(\tilde\omega)/\ln 2$.

### 3.3 Integrated Entanglement Rates, Crossover $\beta_*$, and Thermal Baths

All rates in units of ebits per unit time $A$ (`model1_thermal.json`; at $T_{\rm env}=0$, values agree with `prod_n16` to $\le 2\times 10^{-4}$ except $\beta=0$ where $m\in[-3,3]$ omits $m=\pm 4$, shifting $\dot{\mathcal{E}}(\mathrm{o}|\mathrm{dn})$ from $0.22335$ to $0.22210$, exactly $2\times 6.22\times 10^{-4}$):

| $\beta$ ($[m_{\rm lo},m_{\rm hi}]$) | $T_{\rm env}/T_H$ | $\dot N_{\rm out}^*$ | $\dot{\mathcal{E}}(\mathrm{o}|\mathrm{dn})$ | $\dot{\mathcal{E}}(\mathrm{o}|\mathrm{d})$ | $\dot{\mathcal{E}}(\mathrm{o}|\mathrm{int})$ | SR % of $\dot{\mathcal{E}}(\mathrm{o}|\mathrm{int})$ |
|---|---|---|---|---|---|---|
| 0.00 ($[-3,3]$) | 0.0 | 0.03016 | 0.22210 | 0.00000 | 0.28657 | 0.00% |
| 0.00 | 1.0 | 1.30068 | 0.17505 | 0.00000 | 0.25154 | 0.00% |
| 0.00 | 5.0 | 7.31742 | 0.09089 | 0.00000 | 0.19753 | 0.00% |
| 0.25 ($[-3,6]$) | 0.0 | 0.03274 | 0.23290 | 0.00107 | 0.32211 | 4.78% |
| 0.25 | 1.0 | 1.80886 | 0.19046 | 0.00000 | 0.28717 | 1.73% |
| 0.25 | 5.0 | 10.44985 | 0.10012 | 0.00000 | 0.21805 | 0.97% |
| 0.50 ($[-3,8]$) | 0.0 | 0.04126 | 0.25861 | 0.02688 | 0.43031 | 18.39% |
| 0.50 | 1.0 | 2.06554 | 0.22376 | 0.00237 | 0.39565 | 15.08% |
| 0.50 | 5.0 | 12.10998 | 0.13043 | 0.00000 | 0.29086 | 7.32% |
| 0.75 ($[-3,11]$) | 0.0 | 0.05768 | 0.29521 | 0.13275 | 0.62931 | 34.88% |
| 0.75 | 1.0 | 2.43210 | 0.26452 | 0.10721 | 0.59450 | 33.06% |
| 0.75 | 5.0 | 14.48665 | 0.18245 | 0.00959 | 0.44969 | 21.06% |
| 1.00 ($[-3,14]$) | 0.0 | 0.08444 | 0.33828 | 0.34809 | 0.94319 | 49.51% |
| 1.00 | 1.0 | 2.76251 | 0.30951 | 0.32217 | 0.90775 | 48.67% |
| 1.00 | 5.0 | 16.63751 | 0.24301 | 0.15206 | 0.72836 | 39.54% |
| 1.50 ($[-3,19]$) | 0.0 | 0.17962 | 0.43417 | 1.23088 | 2.03319 | 69.48% |
| 1.50 | 1.0 | 3.24845 | 0.40681 | 1.20209 | 1.99556 | 69.35% |
| 1.50 | 5.0 | 19.68921 | 0.35965 | 0.97372 | 1.76404 | 66.08% |

$^*$Caveat: for $T_{\rm env}>0$, $\dot N_{\rm out}$ includes reflected exterior thermal quanta $(1-\Gamma_m)n_{\rm env}$ over the listed $[m_{\rm lo}, m_{\rm hi}]$ window (which diverges with window size); all $\dot{\mathcal{E}}(\mathrm{o}|\cdots)$ columns are strictly window-independent once $m$ is converged.

Pinpointing the crossover (`crossover_beta`, $m\in[-3,12]$): $\dot{\mathcal{E}}(\mathrm{o}|\mathrm{d}) - \dot{\mathcal{E}}(\mathrm{o}|\mathrm{dn}) = -0.008423$ at $\beta=0.98$ and $+0.000646$ at $\beta=0.99$, giving **$\beta_*^{(\mathrm{eq})} = 0.9893$**. Unlike Kerr (where $T_H\to 0$ as $a\to M$), the draining bathtub keeps $T_H=1/(2\pi A)$ fixed as $\beta$ grows, shifting the SR peak to higher $\omega\sim m\beta/A \gg T_H$; consequently `LN(out|down)` is remarkably resilient against ambient thermal baths at $\beta\gtrsim 1$ (losing only $20.9\%$ from $T_{\rm env}=0\to 5T_H$ at $\beta=1.5$, versus $59.3\%$ loss in `LN(out|dn)` at $\beta=0$).

At $\beta=1.0, T_{\rm env}=0$, the dominant azimuthal channels in $\dot{\mathcal{E}}(\mathrm{o}|\mathrm{int}) = 0.94319$ are $m=1$ ($0.28298$, $30.0\%$), $m=2$ ($0.21092$, $22.4\%$), $m=0$ ($0.13958$, $14.8\%$), and $m=3$ ($0.13206$, $14.0\%$), while counter-rotating modes are negligible ($m=-1$: $0.00397$, $m=-2$: $0.00010$, $m=-3$: $0.00000$).

### 3.4 Squeezed Inputs, Detection/Thermal Loss, and Optimal Homodyne Angles

From `model1_extras.json` at representative SR mode $(\omega=0.8, m=+1, \beta=1.0, \Gamma_1=-0.195444, \tilde\omega=-0.200)$ and counter-rotating NSR partner $(\omega=0.8, m=-1, \Gamma_{-1}=+0.998355)$:

- **Thermal revival via input squeezing ($z_{\rm sq}=1.04$, 9 dB):** At $T_{\rm env}=10T_H$, $\mathrm{LN}(\mathrm{o}|\mathrm{d})$ jumps from $0.0000$ ($z_{\rm sq}=0$) to $0.4028$ ($z_{\rm sq}=1.04$), and $\mathrm{LN}(\mathrm{o}|\mathrm{int})$ from $0.8691$ to $1.2688$. Caution for experiments: on the NSR mode $(\omega=0.8, m=-1, T_{\rm env}=0)$, squeezing `in` also creates beam-splitter entanglement on the normally passive witness channel $\mathrm{out}|\mathrm{down}$ ($0.0000 \to 0.1445$), so $\mathrm{LN}(\mathrm{o}|\mathrm{d})>0$ isolates superradiance unambiguously only for un-squeezed (vacuum/thermal/coherent) inputs or after subtracting the $m$-flipped baseline.
- **Loss crossover for squeezed-input superradiance (`sr_m1_w08`, pure vacuum loss):** At $\eta=1.00$, $z_{\rm sq}=1.04$ improves $\mathrm{LN}(\mathrm{o}|\mathrm{d})$ from $0.9009\to 1.3742$ ($+52.5\%$); at $\eta=0.90$, $0.7809\to 0.8805$; at $\eta=0.80$, squeezing *hurts*, $0.6701\to 0.6085$ (and $0.3812\to 0.1960$ at $\eta=0.50$) because amplified anti-squeezed fluctuations leak vacuum noise faster than squeezing reduces it. Under thermal loss ($T_{\rm loss}=T_{\rm env}=T_H$), `sr_m1_w08` drops to $0.8627$ ($\eta=0.98$) and $0.5516$ ($\eta=0.70$, $z=0$).
- **Optimal peak-entanglement vs peak-gain frequencies and phase shear (`spectra_beta1`):** For $m=1$, peak amplification occurs at $\omega=0.689$ ($\Gamma_1=-0.21223$, $\Delta\bar n_{\rm mix}=0.0349$), peak $\mathrm{LN}(\mathrm{o}|\mathrm{d})=1.1443$ at $\omega=0.588$ ($D_{\rm sym}=0.4555$, $D_{\rm asym}=0.4524$, $\Delta_{\rm mix}\mathrm{LN}=-0.1028$, $T_c=\infty$), and peak $\mathrm{LN}(\mathrm{o}|\mathrm{int})=1.4664$ at $\omega=0.890$ (with $1.4421$ at $\omega=0.789$). Crucially, the optimal homodyne squeezing angle $\arg(c_{\rm od})$ shears rapidly with $m$: $-142.5^\circ$ ($m=1, \omega=0.588$), $+81.1^\circ$ ($m=2, \omega=1.480$), $-51.8^\circ$ ($m=3, \omega=2.320$).

---

## 4. Model 2: Dispersive (Bogoliubov) Draining Polariton Vortex

### 4.1 Exact 4th-Order Radial BdG Equation and Redheffer Star-Product Solver

Starting from the linearized driven-dissipative polariton Gross–Pitaevskii equation (arXiv:2310.16031 Eq. (66), arXiv:2511.12339 Eq. (4)) around an axisymmetric steady state $\psi_0 = \sqrt{n_0}\,e^{i(D(r)+C\phi)}$ with velocity $\bm{v}(r) = v_r(r)\hat{\bm{r}} + v_\theta(r)\hat{\bm{\phi}}$, in units $c_s = 1$ with healing length $\xi = \hbar/(m^* c_s)$ and detuning mass parameter $\mu_0 = (gn_0 - \delta_{\rm eff})/(gn_0) \ge 0$, setting $\delta\psi = e^{-i\omega t+im\phi}\tilde u(r)/\sqrt{r} + e^{+i\omega t-im\phi}\tilde v^*(r)/\sqrt{r}$ cancels the $v_r/(2r)$ term identically and gives:
$$\left(\omega - \frac{mv_\theta(r)}{r}\right)\begin{pmatrix}\tilde u \\ \tilde v\end{pmatrix} = \begin{pmatrix}H_r(r) - i(v_r\partial_r + \frac{1}{2}v_r') & 1/\xi \\ -1/\xi & -H_r(r) - i(v_r\partial_r + \frac{1}{2}v_r')\end{pmatrix}\begin{pmatrix}\tilde u \\ \tilde v\end{pmatrix}, \quad H_r = -\frac{\xi}{2}\left(\partial_r^2 - \frac{m^2-1/4}{r^2}\right) + \frac{1+\mu_0}{\xi}.$$
The local dispersion is $(\omega - mv_\theta/r - v_r k)^2 = K^2(1+\mu_0+\xi^2 K^2/4) + \mu_0(2+\mu_0)/\xi^2$ ($K^2=k^2+m^2/r^2$). The exact conserved Bogoliubov current is $J(Y) = Y^\dagger \bm{J}_0(r) Y = v_r(|\tilde u|^2-|\tilde v|^2) + \xi\,\mathrm{Im}(\tilde u^*\tilde u' + \tilde v^*\tilde v')$, satisfying $\partial_r\bm{J}_0 + \bm{J}_0 M + M^\dagger\bm{J}_0 = 0$ identically for $Y' = M(r)Y$, $Y=(\tilde u,\tilde u',\tilde v,\tilde v')^\top$.

We choose a smooth constant-asymptote vortex profile modeling a structured SLM pump:
$$v_r(r) = -\frac{v_{\rm in}+v_{\rm out}}{2} + \frac{v_{\rm in}-v_{\rm out}}{2}\tanh\frac{r-r_h}{w_h}, \qquad v_\theta(r) = \frac{v_{\theta 0}}{2}\left(1 - \tanh\frac{r-r_e}{w_e}\right),$$
with canonical parameters $v_{\rm in}=1.5$, $v_{\rm out}=0.1$, $r_h=20$, $w_h=2.0$, $v_{\theta 0}=2.0$, $r_e=26$, $w_e=2.5$, giving true horizon $r_H=19.4120$ ($\kappa = |v_r'(r_H)| = 0.32141$, $T_H = 0.05115$), true ergosurface $r_e=26.0130$, and inner angular velocity $\Omega(r_{\rm in}=10)=0.20000$. Because $n_0$ is held constant while $\nabla\cdot(n_0\bm v)\neq 0$, this is a prescribed effective-flow model (requiring pump–decay balancing rather than being a conservative GPE steady state); the Hermitian $-\frac{i}{2}(\nabla\cdot\bm v)$ term in the linearized BdG operator ensures exact current conservation $\partial_r\bm{J}_0 + \bm{J}_0 M + M^\dagger\bm{J}_0 = 0$. We integrate $Y'=M(r)Y$ on $[r_{\rm in}, r_{\rm out}]$ with a 4th-order Gauss–Legendre Magnus step combined with the Redheffer star product (`model2_polariton_bdg.py`). Setting `flat_vrp=True` ($\partial_r v_r = 0$) is used solely to build the local interface/boundary conditioning eigenbases (not in the ODE propagation `M(r)`; at $r_{\rm in}=10$, $\mathrm{sech}^2((10-20)/2)\approx 1.8\times 10^{-4}$), eliminating spurious $O(v_r'(r_{\rm in}))$ real parts in the asymptotic eigenvalues and preventing evanescent blow-up.

### 4.2 Convergence and Limiting Checks (Model 2)

**Slice convergence** ($m=+3, \xi=1.0, r_{\rm in}=10, r_{\rm out}=46$, `model2_results.json`) exhibits exact $O(n_{\rm slices}^{-4})$ Magnus-4 convergence (factor $16\times$ reduction in `pu_err` per doubling):

| Mode | $n_{\rm slices}$ | `pu_err` | $|\mathcal{R}|^2$ | $\bar n_{\rm out}$ | $\mathrm{LN}(\mathrm{o}|\mathrm{dn})$ | $\mathrm{LN}(\mathrm{o}|\mathrm{int})$ |
|---|---|---|---|---|---|---|
| pure SR ($\omega=0.10$) | 80 / 160 / 320 / 640 | $3.0\times 10^{-4}$ / $1.9\times 10^{-5}$ / $1.2\times 10^{-6}$ / $7.3\times 10^{-8}$ | 1.26579787 / 1.26582720 / 1.26582901 / 1.26582912 | 0.26578304 / 0.26582627 / 0.26582895 / 0.26582912 | 1.42879310 / 1.42859558 / 1.42858318 / 1.42858240 | (same) |
| mixed SR ($\omega=0.40$) | 80 / 160 / 320 / 640 | $2.2\times 10^{-4}$ / $1.4\times 10^{-5}$ / $8.6\times 10^{-7}$ / $5.4\times 10^{-8}$ | 0.66290587 / 0.66299080 / 0.66299610 / 0.66299643 | 0.07867275 / 0.07874690 / 0.07875151 / 0.07875180 | 0.43949904 / 0.43934004 / 0.43933007 / 0.43932945 | 0.79974412 / 0.79947034 / 0.79945313 / 0.79945206 |
| NSR H ($\omega=0.75$) | 80 / 160 / 320 / 640 | $1.3\times 10^{-4}$ / $7.9\times 10^{-6}$ / $5.0\times 10^{-7}$ / $3.1\times 10^{-8}$ | 0.00781503 / 0.00782416 / 0.00782473 / 0.00782476 | $-1.4\times 10^{-6}$ / $5.52\times 10^{-5}$ / $5.87\times 10^{-5}$ / $5.89\times 10^{-5}$ | 0.01919713 / 0.01914352 / 0.01914016 / 0.01913994 | 0.02228380 / 0.02216352 / 0.02215593 / 0.02215545 |

**Outer-domain convergence** (`model2_checks.json`, fixed $\Delta r \le 0.1125$, $r_{\rm out} = 46, 60, 80, 100, 130$):
- `mixed_SR_w040`: $|\mathcal{R}|^2 = 0.662996, 0.662883, 0.662805, 0.662842, 0.662823$; $\mathrm{LN}(\mathrm{o}|\mathrm{dn}) = 0.439330 \to 0.439433$ ($<0.025\%$).
- `nsr_H_w075`: $\mathrm{LN}(\mathrm{o}|\mathrm{dn}) = 0.01914016 \to 0.01914017$ (7 digits).
- `pure_SR_w010`: $|\mathcal{R}|^2 = 1.26583, 1.24814, 1.25672, 1.25546, 1.25510$ (long-wavelength centrifugal tail settles to $0.03\%$ by $r_{\rm out}=100\to 130$).

**Limiting checks:**
- *Nonrotating parity:* At $(v_{\theta 0}=0, \omega=0.20)$, $\max\big||\bm{S}_{m=+3}| - |\bm{S}_{m=-3}|\big| = 0.00\times 10^0$.
- *Adiabatic Hawking slope* (`model2_adiabatic_and_matrix.json`, $v_{\theta 0}=0, m=0, \omega=0.20, \xi=0.5, w_h=1,2,4,6$): $r_{\rm out} = |S_{{\rm out},d}|^2/|S_{{\rm out},p}|^2$ tracks $e^{-2\pi\omega/\kappa}$ ($\kappa = \frac{0.7}{w_h}\frac{45}{49}$ at $|v_r|=1$) over five orders of magnitude, while the non-cascade leakage $|S_{{\rm dn},{\rm in}}|^2$ vanishes exponentially with $w_h$:

| $w_h$ | $\kappa$ | `pu_err` | $|S_{{\rm dn},{\rm in}}|^2$ | $r_{\rm out}$ | $e^{-\omega/T_H}$ | $r_{\rm out}/e^{-\omega/T_H}$ |
|---|---|---|---|---|---|---|
| 1.0 | 0.6429 | $3.2\times 10^{-5}$ | $7.665\times 10^{-1}$ | $1.331\times 10^{-1}$ | $1.416\times 10^{-1}$ | 0.940 |
| 2.0 | 0.3214 | $7.4\times 10^{-6}$ | $1.758\times 10^{-1}$ | $1.906\times 10^{-2}$ | $2.005\times 10^{-2}$ | 0.951 |
| 4.0 | 0.1607 | $1.8\times 10^{-6}$ | $1.743\times 10^{-2}$ | $3.783\times 10^{-4}$ | $4.020\times 10^{-4}$ | 0.941 |
| 6.0 | 0.1071 | $7.7\times 10^{-7}$ | $2.124\times 10^{-3}$ | $7.285\times 10^{-6}$ | $8.060\times 10^{-6}$ | 0.904 |

### 4.3 Four Kinematic Regimes, Cascade Breakdown, Cavity Loss, and Mass Gap

For $v_{\rm in}=1.5, \xi=1.0, \mu_0=0$, the comoving cutoff is $\omega_{\max}^{\rm (disp)} = 0.40102$ (at $k=1.2355$). With $m=+3$ ($m\Omega_{\rm in}=0.600$), the spectrum partitions cleanly into four windows (`model2_checks.json` at $r_{\rm out}=100$, comparing rotating `+3`, counter-rotating `-3`, and horizonless `hl+3` with $v_{\rm in}=v_{\rm out}=0.1$):

| $\omega$ | Regime (`+3`) | `rot+3` $|\mathcal{R}|^2$ | `rot+3` $\bar n_{\rm out}$ | `rot+3` $\mathrm{LN}(\mathrm{o}|\mathrm{dn})$ | `rot+3` $\mathrm{LN}(\mathrm{o}|\mathrm{int})$ | `rot-3` $|\mathcal{R}|^2$ ($\mathrm{LN}$) | `hl+3` ch, $|\mathcal{R}|^2$, $\mathrm{LN}(\mathrm{o}|\mathrm{dn})$ |
|---|---|---|---|---|---|---|---|
| 0.10 | $2\times 2$ pure SR | 1.2555 | 0.2555 | 1.4025 | 1.4025 | 0.4034 (0) | ch=2, 1.6322, 2.1029 |
| 0.16 | $2\times 2$ pure SR | 1.3880 | 0.3880 | 1.6976 | 1.6976 | 0.1460 (0) | ch=2, 1.2649, 1.4264 |
| 0.25 | $3\times 3$ mixed$^*$ | 1.2787 | 0.2787 | 1.4602 | 1.4602 | 0.0423 (0) | ch=2, 1.0671, 0.7393 |
| 0.40 | $3\times 3$ mixed | **0.6628** | 0.0788 | **0.4394** | **0.7996** | 0.0026 (0) | **ch=1, 1.0000, 0.0000** |
| 0.55 | $3\times 3$ mixed | 0.0861 | 0.0045 | 0.1149 | 0.1942 | 0.0000 (0) | ch=1, 1.0000, 0.0000 |
| 0.75 | $3\times 3$ NSR H | 0.0078 | 0.0001 | 0.0191 | 0.0222 | 0.0001 (0) | ch=1, 1.0000, 0.0000 |

$^*$At $\omega=0.25, \xi=1.0$, the local centrifugal term $(m^2-1/4)/r_{\rm in}^2$ slightly shifts the inner positive-norm threshold upward from $0.199$ so `p/down` close just above $0.25$, leaving a $2\times 2$ pure-SR channel (`ch=2`).

At $(\omega=0.40, m=+3, \xi=1.0, r_{\rm out}=100)$, the full $3\times 3$ probability matrix $|\bm{S}_{\rm prop}|^2$ for $[\mathrm{p}(+),\mathrm{d}(-),\mathrm{in}(+)] \to [\mathrm{out}(+),\mathrm{down}(+),\mathrm{dn}(-)]$ (`model2_adiabatic_and_matrix.json`, `pu_err=5.6e-6` at `ns=500`, `ro=100`; cf. `8.6e-7` at `ro=100, ns=800`) is:
$$|\bm{S}_{\rm prop}|^2 = \begin{pmatrix} 0.41594 & 0.07879 & 0.66284 \\ 0.63387 & 0.31127 & 0.67739 \\ 0.04982 & 1.39005 & 0.34024 \end{pmatrix},$$
with inner outgoing group velocities $v_g(\mathrm{down})=-0.451$ (slow, positive norm — the analog of Model 1's `dn`) and $v_g(\mathrm{dn})=-1.255$ (fast, negative norm — the analog of Model 1's `down`). Every row and column obeys pseudo-unitarity to $5$ digits. Three physical effects stand out:
1. **Absorption masks superradiance in $|\mathcal{R}|^2$:** $|\mathcal{R}|^2 = 1 - |S_{{\rm down,in}}|^2 + |S_{{\rm dn,in}}|^2 = 1 - 0.67739 + 0.34024 = 0.66284 < 1$, yet SR pair creation produces $\mathrm{LN}(\mathrm{o}|\mathrm{dn}) = 0.43942$ and $\mathrm{LN}(\mathrm{o}|\mathrm{int}) = 0.79963$.
2. **Quantitative cascade breakdown:** Even at $\xi=0.25$, the cascade-forbidden scattering into the slow inner mode is $|S_{{\rm slow,in}}|^2 = 0.72784$ at $\omega=0.40$ (and $0.98873$ at $\omega=0.55, \xi=0.50$; $0.98913$ at $\omega=0.55, \xi=1.0$), while the consistent anomalous-to-normal ratios $|\beta/\alpha|^2$ disagree sharply: $r_{\rm out}=|S_{{\rm out,d}}|^2/|S_{{\rm out,p}}|^2 = 0.16527$ vs $r_{\rm fast}=|S_{{\rm dn,p}}|^2/|S_{{\rm dn,d}}|^2 = 0.04770$ ($3.46\times$ mismatch) and $r_{\rm slow}=|S_{{\rm down,d}}|^2/|S_{{\rm down,p}}|^2 = 0.57617$ ($12.1\times$ vs $r_{\rm fast}$; $\ln r_{\rm out}/\ln r_{\rm slow}=3.265$). At $(\omega=0.40, \xi=1.0, r_{\rm out}=100, n_{\rm slices}=500)$ (`pu_err=5.6e-6`), $r_{\rm out}=0.18942$, $r_{\rm fast}=0.03584$ ($5.28\times$), and $r_{\rm slow}=0.49106$.
3. **Drain-induced opening beyond the horizonless centrifugal gap:** In `hl+3` ($v_r=-0.1$), the centrifugal gap closes the negative-norm branch above $\omega \approx m(\Omega_{\rm in} - c_s/r_{\rm in}) = 0.30$ (cf. arXiv:2310.16031 Eq. (71)); at $\omega=0.40$ the entire signal in `rot+3` exists strictly because the radial drain pulls the negative-norm branch to positive lab frequency.

**Cavity propagation loss and detuning mass gap (`model2_results.json`):** Modelling polariton decay over distance $\Delta r = 5\xi$ via $\eta_k = 0.98\,e^{-\gamma\Delta r/|v_{g,k}|}$ (using the canonical Langevin loss channel `apply_loss`, which injects vacuum noise $(1-\eta_k)$ and preserves Heisenberg CCRs exactly; at realistic $\tau_{\rm pol}\approx 15\;\mathrm{ps}$, $\xi/c_s\approx 1.25\;\mathrm{ps}$, $\gamma\approx 0.083$), for `mixed_w040` evaluated at $r_{\rm out}=46$ ($v_g=[0.957,-0.451,-1.255]$; at $r_{\rm out}=100$, $v_g(\mathrm{out})=0.967$) at $\gamma=0.05$ ($\eta=[0.755,0.563,0.803]$), $\mathrm{LN}(\mathrm{o}|\mathrm{dn})$ stays robust at $0.3249$ ($n_{\rm env}=0$) and $0.2117$ ($n_{\rm env}=0.5$); at $\gamma=0.10$ ($\eta=[0.581,0.323,0.658]$), $\mathrm{LN}(\mathrm{o}|\mathrm{dn})=0.2480$ ($n_{\rm env}=0$) and $0.1647$ ($n_{\rm env}=0.5$). For `pure_sr_w012` at $\gamma=0.10, n_{\rm env}=0.5$, $\mathrm{LN}(\mathrm{o}|\mathrm{dn})=0.6559$. Adding a realistic polariton mass gap $\mu_0=0.05$ ($\omega_{\min}=0.3202$) shifts the open $3\times 3$ window to $0.35\text{–}0.75$ with $\mathrm{LN}(\mathrm{o}|\mathrm{dn}) = 0.1011, 0.1093, 0.1031, 0.0234, 0.0185$ (closing to $2\times 2$ unitary at $\omega=0.90$).

---

## 5. Frequency- and Azimuth-Resolved Differential Measurement Protocol

To isolate the correlation and entanglement change specifically caused by rotational scattering using separate characterization of the horizon and ergoregion mixing:

1. **Ergoregion characterization (stimulated coherent probe spectroscopy):** Inject a weak coherent tone at $(\omega, m)$ into exterior channel `in` (as in arXiv:2511.12339 / arXiv:2507.14539) and measure complex reflection $\mathcal{R}_m(\omega)$ (and transmission $\mathcal{T}_m(\omega)$ where accessible). In Model 1, $|\mathcal{R}_m|^2 > 1$ directly fixes $\sinh^2 z_{{\rm erg},m} = |\mathcal{R}_m|^2 - 1$ (SR) and $|\mathcal{R}_m|^2 < 1$ fixes $\cos^2\theta_m = 1 - |\mathcal{R}_m|^2$ (NSR), plus the squeezing phase $\phi_R - \phi_T$. This determines the unseeded horizonless ergoregion baseline $\bar n_{\rm erg} = n_{\rm env} + (|\mathcal{R}_m|^2-1)(1+n_{\rm env})$ and $\mathrm{LN}_{\rm erg}$. *(Caution from Model 2: in a dispersive draining vortex, $|\mathcal{R}_m|^2 < 1$ does NOT rule out SR pair creation when horizon absorption exceeds gain; one must also measure $|S_{{\rm dn,in}}|^2$ on the negative-norm interior sideband.)*
2. **Horizon and bath characterization ($m=0$ and NSR reference modes):** Using $m=0$ (and/or counter-rotating $m<0$, strictly NSR), measure $\bar n_{\rm out}(\omega, m) = (1-\Gamma_m)n_{\rm env}(\omega) + \Gamma_m h(\omega)$ and $\langle a_{\rm out}a_{\rm dn}\rangle_0 = t_0\sqrt{h(1+h)}$ to extract $T_H$ (horizon squeezer) and $n_{\rm env}(\omega)$ independently of $\beta$. Together with $\Omega_H$ (from the SR threshold $\omega = m\Omega_H$ or off-axis phase holography of $\nabla\phi_p$), this predicts the shifted horizon seed $h_m(\omega) = (e^{|\omega-m\Omega_H|/T_H}-1)^{-1}$ for every $(\omega, m)$.
3. **Differential isolation via $\pm m$ parity reversal and baseline subtraction:** In a polariton fluid with pump phase $C\phi-\omega_p t$, the signal (`out`) and anomalous partner (`dn` in NSR, `down` in SR) appear in conjugate sidebands $(\omega_p+\omega, C+m)$ and $(\omega_p-\omega, C-m)$ (measured by OAM-sorted balanced homodyne tomography at the $m$-dependent optimal angle $\arg(c_{jk})$ — note that azimuth-unresolved bucket detection cancels the $\pm m$ sign flip and averages over incompatible squeezing angles $-142.5^\circ, +81.1^\circ, -51.8^\circ$). Form:
   - *Parity differential (strictly zero at $\beta=0$, cancels isotropic bath & $m$-even noise):*
     $$\Delta_{\pm m}\mathcal{O}(\omega,|m|) \equiv \mathcal{O}(\omega,+|m|) - \mathcal{O}(\omega,-|m|).$$
     In Model 1 at $(\beta=1, \omega=0.8, |m|=1)$: $\Delta_{\pm m}\Gamma = -1.1938$, $\Delta_{\pm m}\bar n_{\rm out} = +0.27319$, $\Delta_{\pm m}\mathrm{LN}(\mathrm{o}|\mathrm{d}) = +0.90089$, $\Delta_{\pm m}\mathrm{LN}(\mathrm{o}|\mathrm{dn}) = -0.01009$, $\Delta_{\pm m}\mathrm{LN}(\mathrm{o}|\mathrm{int}) = +1.43667$ (an $89\times$ asymmetry between $+1$ and $-1$!). In Model 2 at $(\omega=0.40, |m|=3)$, $\Delta_{\pm 3}\mathrm{LN}(\mathrm{o}|\mathrm{dn}) = +0.4394$ and $\Delta_{\pm 3}\mathrm{LN}(\mathrm{o}|\mathrm{int}) = +0.7996$ (zero for $-3$).
   - *Rotational-mixing excess & cascade test:* In Model 1, subtracting Step 1 yields the exact bilinear product $\Delta\bar n_{\rm mix}(\omega,m) \equiv \bar n_{\rm out} - \bar n_{\rm erg} = (|\mathcal{R}_m|^2-1)h_m$, while $\Xi_{\rm mix}(\omega,m) \equiv \frac{\langle a_{\rm out}a_{\rm down}\rangle}{\mathcal{R}_m t_m^*} - 1 - n_{\rm env} = h_m$ isolates the Hawking seed entering the ergoregion, and $\Delta_{\rm mix}\mathrm{LN}_{\rm od} \equiv \mathrm{LN}(\mathrm{o}|\mathrm{d}) - \mathrm{LN}_{\rm erg} < 0$ isolates the thermal Hawking inhibition (bounded by $-1$ ebit at large $z_{\rm erg}$). Any discrepancy between $\Xi_{\rm mix}$ and Step 2's $h_m$ (or nonzero $|S_{{\rm slow,in}}|^2$ in Step 1) directly certifies dispersive breakdown of the two-stage cascade as quantified in Model 2.

---

## 6. Reproducibility Command and Files

All results are reproduced in one thread via:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR=./.tmp/PC-015853 python3 submission/PC-015853/reproduce_all.py
```
Files in `submission/PC-015853/`:
- `model1_dbt.py` — Nondispersive draining-bathtub radial ODE solver.
- `gaussian_cascade.py` — Phase-retaining $2N\times 2N$ complex symplectic Gaussian engine and closed-form formulas.
- `model2_polariton_bdg.py` — Dispersive 4th-order radial BdG Magnus-4 + Redheffer star-product solver.
- `reproduce_all.py` — Standalone verification script checking all 8 assertions (symplectic identities, analytic theorems, zero-drain limit, Table 2 of arXiv:2609.00642, crossover $\beta_*$, absorption limits, Model 2 matrix/parity/adiabatic Hawking slope, and JSON consistency).
- `model1_convergence.json`, `model1_thermal.json`, `model1_extras.json`, `model2_results.json`, `model2_checks.json`, `model2_adiabatic_and_matrix.json` — Compact verified datasets.

---

## 7. Comparison to Closest Prior Work and Sources Opened

Only papers opened and read in this session are cited:
- **Agullo, Brady, Delhom, and Kranas, PRD 110, 025021 (2024), arXiv:2307.06215** *(full HTML read)*: Formulates the 3-mode cascade $\bm{S}^{(\rm NSR/SR)}\bm{S}^{(\rm H)}$ for Kerr photons and gravitons in a thermal bath; does not treat rotating laboratory analogues (constant $T_H$ draining vortex), complex scattering phases / Duan angles, dispersive Bogoliubov breakdown of the cascade, polariton cavity loss, or $\pm m$ differential isolation protocols.
- **Delhom et al., PRD 109, 105024 (2024), arXiv:2310.16031** *(full HTML read)*: Horizonless polariton vortex ($D=0$, pure rotational superradiance, 2-mode squeezer, $T_c$, squeezed-input enhancement, pure loss $\eta$); explicitly leaves the horizon+ergoregion interplay for future work.
- **Belchior, Reis, and Silva (2026), arXiv:2609.00642** *(full HTML read)*: Solves the nondispersive draining-bathtub radial ODE for greybody factors, number/energy fluxes, and operational sparsity; does not compute covariances, entanglement, thermal baths, dispersive BdG scattering, or differential measurements.
- **Burkhard et al. (2025/2026), arXiv:2511.12339** *(full HTML read)*: 1D nonrotating driven polariton stimulated Hawking effect and QNM resonance.
- **Gil de Olivera et al. (2025/2026), arXiv:2512.17807** *(full HTML read)*: 1D nonrotating transcritical polariton TWA momentum correlations separating Hawking–partner and witness channels.
- **Giacobino and Jacquet (2025), arXiv:2512.14194** *(TOC, Sec. 4, and Sec. 5 HTML read)*: Lecture notes posing the horizon+superradiance cascade and $m$-resolved tomography in Sec. 5 as an open roadmap.
- **Additional checked abstracts/metadata (none solve PC-015853):** Guerrero et al. (2025), arXiv:2507.14539; Delhom et al. (2026), arXiv:2612.15457; Brady (2025), arXiv:2512.24344 (0 occurrences of draining/bathtub); Delhom & Giacomelli (2025), arXiv:2512.14209 (0 occurrences of bathtub/logarithmic negativity); arXiv:2603.05557, 2605.20354, 2610.35493, 2612.03606, 2512.06790, 2311.11117; plus OpenAlex citation graphs of PRD 110, 025021 (14 cites through Dec 2026) and PRD 109, 105024 (36 cites through Dec 2026), Semantic Scholar, and Crossref.

---

## 8. Weakest Step

The weakest physical assumption is replacing a self-consistent, spatially inhomogeneous driven-dissipative 2D polariton GPE steady state (including non-uniform density $n_0(r)$, defect-induced QNM resonators, intrinsic linewidth $\gamma$ inside the BdG operator itself, exciton-reservoir/lattice-phonon baths, and nonlinear four-wave-mixing backgrounds) with (i) the fixed nondispersive draining-bathtub metric (Model 1) and (ii) a smooth constant-asymptote `tanh` draining-vortex profile with post-scattering leg-loss channels (Model 2). Technically, the single slowest-converging numerical quantity is the $m$-summed entanglement rate $\dot{\mathcal{E}}(\mathrm{o}|\mathrm{int})$ at large $\beta$ (truncation residual $1.6\times 10^{-4}$ for $m=15\text{–}18$ at $\beta=1.0$, and slightly larger relative uncertainty for $\beta=1.5$ at $m_{\max}=19$ vs $22$); for Model 2's `pure_SR_w010` mode, the outer centrifugal tail still shows a $0.03\%$ shift between $r_{\rm out}=100$ and $130$.

---

## 9. What Remains Open

A full nonlinear, self-consistent 2D driven-dissipative Gross–Pitaevskii + truncated Wigner simulation of a realistic draining polariton vortex (with non-uniform $n_0(r)$, finite-lifetime complex BdG eigenfrequencies including any near-horizon QNMs, exciton-reservoir and thermal lattice-phonon noise spectra, finite spatial/OAM detection apertures, and calibrated experimental shot-noise SNR integration times) remains open for future work.

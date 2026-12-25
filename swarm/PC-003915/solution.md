# Independent Quenched Gaussian Forcing versus Simple Shear near Mean-Field Jamming (PC-003915)

## Summary and Main Conclusion

We derive and numerically solve the exact $d\to\infty$ steady-state Dynamical Mean-Field Theory (DMFT) scalar interparticle-gap equations for homogeneous, athermal, overdamped harmonic spheres ($\ell=\epsilon=\hat\zeta=1$, $\bar v(h)=\frac{1}{2}h^2\theta(-h)$) at fixed scaled packing fraction $\hat\varphi = 2^d\phi/d = \rho V_d \ell^d/d$, comparing:
- **RF** (independent, time-independent Gaussian random forces, Cartesian variance $f_0^2 = \frac{2d^2}{\ell^2}\hat f_0^2$ at fixed scaled drag $\hat\zeta = \frac{\ell^2\zeta}{2d^2}$), and
- **SH** (constant simple shear rate $\dot\gamma$).

The long-time limit ($t_* \to \infty$) is taken strictly **after** $N\to\infty$ and $d\to\infty$ using an exact Cameron–Martin shift to the observation time $t=0$, eliminating the $e^{h_0}$ variance divergence and making the steady-state limit explicitly independent of the initial preparation distribution $g_{\rm in}(h_0)$.

**Key results (strictly scoped to single-timescale, time-translation-invariant $d\to\infty$ steady-flow DMFT for $\hat\varphi\in[0.1,20]$ and $v_0\in[3\times 10^{-4},1]$):**

1. **Failure of literal equivalence in prior literature (two exact discrepancies identified and verified).**
   - In `arXiv:2009.08944` (Agoritsas, *J. Stat. Mech.* 2021, 023401), Eq. (`\eqref{eq-def-frakF-Gaussian-PDF}`, lines 431–444) models the rescaled relative displacement norm amplitude $\tilde c_{ij}$ of $\sqrt d\,\mathbf c_{ij} \equiv \tilde c_{ij}\hat{\mathbf c}_{ij}$ as Gaussian $\mathcal N(0,\mathfrak F)$. For a $d$-component isotropic Gaussian vector with component variance $\mathfrak F/d^2$, the law of large numbers instead gives deterministic norm concentration $d|\mathbf c_{ij}|^2 = (\mathfrak F/d)\chi^2_d \xrightarrow{P} \mathfrak F$ (projection kurtosis $3$, not the normal-product kurtosis $9$ of SH and Eq. 9; verified numerically in `test_units.py` from $d=4$ to $1024$). Hence **RF** has deterministic relative speed $v = v_0$ ($P_{\rm RF}(v)=\delta(v-v_0)$, with $v_0 = \hat f_0/\hat\zeta_{\rm eff}$), whereas **SH** retains the fluctuating shear-plane coordinate $v = v_0|g_2|$ ($g_2\sim\mathcal N(0,1)$, $v_0=\dot\gamma$).
   - This breaks exact equivalence in: (i) **hard-sphere RS state-following** (`qs_compare.py`, $\hat\varphi_{\rm in}=\hat\varphi_{\rm out}=6.0$): identical linear modulus $\mu_0=3.328926$, $+18.0\%$ stronger cubic softening in SH ($c_3=-4.743523$ vs $-4.019738$), peak stress $0.885377$ (SH) vs $0.913224$ (RF) at $\gamma=0.360$, and RS spinodal $(\gamma_Y,\sigma_Y^{\rm spin})=(0.435271,0.632896)$ SH vs $(0.429870,0.666567)$ RF ($+5.32\%$ higher stress, RF already yielded at $\gamma=0.430$); (ii) **exact dilute steady flow** ($\hat\varphi\ll 1, v_0\to 0$): $\hat\sigma_{\rm RF}=\hat\sigma_{\rm SH}=\frac{\hat\varphi}{4}\hat\zeta v_0$ and $e_{\rm RF}=e_{\rm SH}=\frac{\hat\varphi}{8}\hat\zeta^2 v_0^2$, yet $p_{\rm SH}/p_{\rm RF} = \langle|g_2|\rangle = \sqrt{2/\pi}\approx 0.7979$ and $(D_{\rm na}/v_0)_{\rm RF}/(D_{\rm na}/v_0)_{\rm SH} = \sqrt{\pi/2}\approx 1.2533$; and (iii) **finite-$v_0$ steady flow**, where `mode=2` (`AQRD_g2`, implementing Eq. 9's $v=v_0|g_2|$) reproduces SH rather than RF at $\hat\varphi=2,4,6, v_0=0.1$.
   - In `arXiv:1903.12572` (AMZ II, *J. Phys. A* 52, 334001, 2019), Eq. (`\eqref{eq:obser}`, lines 1403–1406) writes the shear stress using $g_1 g_2\langle\beta\bar v'(h(t))\rangle$ rather than the exact strained direction $\tilde g_1 g_2 = (g_1+\gamma(t)g_2)g_2$ (which Appendix A.3 retains). Restoring $\tilde g_1 g_2$ is required for finite steady-state shear stress, zero ideal-gas stress, and exact power balance.

2. **Matching effective exponents across all 9 densities ($\hat\varphi=2,3,4,5,6,8,10,14,20$) after drive-scale matching.**
   - Matching RMS relative speed $\langle v^2\rangle_{\rm SH}=\langle v^2\rangle_{\rm RF}=v_0^2$ ($v_0=\dot\gamma$ for SH, $v_0=\hat f_0/\hat\zeta_{\rm eff}$ for RF), the effective log-log power-law exponents $q_\sigma$ of the conjugate interaction stress ($\hat\sigma_{\rm RF} = \hat f_0 - \hat\zeta v_0 = v_0\int_0^\infty\hat\chi^{\rm RF}d\tau$ vs $\hat\sigma_{\rm SH} = -\Pi_{12}/(d\rho) = \dot\gamma\int_0^\infty\hat\chi^{(22)}d\tau$) and $q_p$ of pressure agree closely between RF and SH at every density tested: $|q_\sigma^{\rm RF}-q_\sigma^{\rm SH}|\le 0.014$ for $\hat\varphi\le 8$ ($|z|\le 0.38$) and $\le 0.059$ ($|z|\le 1.55$) across $\hat\varphi=2\text{–}20$; $|q_p^{\rm RF}-q_p^{\rm SH}|\le 0.024$ everywhere.
   - Because $\hat f_0 = \hat\zeta v_0 + \hat\sigma_{\rm RF}(v_0)$, in the critical and jammed regimes ($\hat\sigma_{\rm RF}\gg\hat\zeta v_0$) $\hat f_0\simeq\hat\sigma_{\rm RF}(v_0)$ directly yields the force-controlled law $v_0(\hat f_0)$ with reciprocal exponent $1/q_\sigma$; below jamming ($\hat\sigma_{\rm RF}=(\hat\zeta_{\rm eff}-\hat\zeta)v_0$) both yield Newtonian $v_0\propto \hat f_0$ and $\hat\sigma\propto v_0$.

3. **Regime map, prefactor structure, and steady-state jamming location ($\hat\varphi_J^{\rm dyn}\approx 5.5\text{–}6.2$).**
   - **Below jamming ($\hat\varphi=2,3,4,5$):** $c=z/(2d)$ drops below $1$ at $\hat\varphi=4.0$ ($0.875$ at $v_0=0.001$) and heads toward $1$ at $\hat\varphi=5.0$ ($1.207$ RF, $1.186$ SH at $v_0=0.001$; local $\hat\sigma_{\rm MR}$ slope steepens from $0.50\to 0.70$ RF and $0.48\to 0.58$ SH). Non-affine diffusivity per strain $\tilde D = D_{\rm na}/v_0$ saturates to distinct finite constants ($\hat\varphi=2$: $0.273$ RF vs $0.218$ SH; $\hat\varphi=4$: $0.766$ RF at $v_0=0.001$), $p_{\rm SH}/p_{\rm RF}=0.775\text{–}0.922$ ($0.775\text{–}0.863$ at $\hat\varphi=2\text{–}4, v_0\le 0.03$, matching exact dilute $\sqrt{2/\pi}=0.798$; $0.898$ at $\hat\varphi=4, v_0=0.1$ and $0.805\text{–}0.922$ at $\hat\varphi=5$), $c_{\rm SH}/c_{\rm RF}=0.875\text{–}0.963$, and $\hat\sigma_{\rm RF}/\hat\sigma_{\rm SH}\approx 1.06\text{–}1.14$ (within $\sim 1\text{–}2\sigma$ of $1.00$–$1.10$ in `sig_dir`).
   - **Above jamming ($\hat\varphi=8,10,14,20$):** Static contact observables ($c,p,e$) lock onto finite jammed values independent of $v_0$ (HB fits to $p(v_0)$ beat pure power laws by $\Delta\mathrm{AIC}=-4.6$ to $-21.8$ at $\hat\varphi=8,10,14,20$; at $\hat\varphi=20$, $c\approx 8.13, p\approx 3.50, e\approx 1.330$ flat between $v_0=0.001$ and $0.0003$), and $c_{\rm SH}/c_{\rm RF}$ and $p_{\rm SH}/p_{\rm RF}$ collapse to $0.95\text{–}1.04$ ($\approx 1.00$). However, integrated dynamic kernels retain an $O(1)$ prefactor difference: $\tilde D_{\rm RF}/\tilde D_{\rm SH}\approx 1.15\text{–}1.25$ and $\hat\zeta_{\rm eff}^{\rm RF}/\hat\zeta_{\rm eff}^{\rm SH}\approx 0.82\text{–}0.90$ due to the slow-pair $|g_2|\ll 1$ tail in SH, while $\hat\sigma_{\rm RF}/\hat\sigma_{\rm SH}$ stays near $1$ ($0.91\text{–}1.20$; `sig_dir` ratios $0.79\text{–}1.36$, all within $\sim 1\sigma$ of $1.00$).
   - **Open high-density slow-driving behavior ($\hat\varphi=20$, $v_0=0.1\to 0.0003$):** Over 2.5 decades in $v_0$, $\hat\sigma_{\rm MR}$ continues decreasing ($0.865\to 0.644\to 0.449\to 0.403\to 0.299\to 0.234$; `sig_dir` $=0.197\pm 0.052$ at $v_0=0.0003$), $\tilde D$ grows ($1.41\to 4.38$) with the product $\hat\sigma_{\rm MR}\,\tilde D\approx 0.97\text{–}1.22$, and $\tau_{50}(\mathcal M_C)$ scales near $v_0^{-0.75}$ ($\tau_{50}v_0^{3/4}\in[0.71,0.97]$, reaching $0.973$ at $v_0=0.003$; $\Delta_{\rm na}(\tau_{50})\approx 0.82\pm 0.03$). Intermediate $\hat\chi(\tau)\sim \tau^{-a}$ ($a\approx 0.13\text{–}0.20$) and super-diffusive $\Delta_{\rm na}(\tau)\sim\tau^b$ ($b\approx 2.0\to 1.5\to 1.1$) explain the very slow decay (scaling identity $q=(b-1+a)/(b+1-a)$). With $v_0\ge 3\times 10^{-4}$ and $M=10^4$, our data cannot rigorously distinguish a small finite yield stress $\sigma_Y(\hat\varphi=20)\lesssim 0.20$ ($\mu_Y=\sigma_Y/p_0\lesssim 0.06$, approached very slowly) from a zero-yield-stress single-timescale flowing branch ($\hat\sigma\sim v_0^{0.23}$).

---

## 1. Exact Literature Audit (Opened Sources Only)

All cited papers were downloaded and read directly from source in `.tmp/papers/` (plus web searches across 2024–2026 arXiv preprints). No prior work solves the steady-state $d\to\infty$ DMFT comparison of overdamped harmonic spheres under simple shear vs independent quenched Gaussian random forces:

1. **Agoritsas, Maimbourg, Zamponi**, *J. Phys. A* **52**, 144002 (2019), [`arXiv:1808.00236`](https://arxiv.org/abs/1808.00236) (AMZ I): Derives isotropic $d\to\infty$ DMFT. Sec. VIII.B (Eqs. 143–144, `\eqref{eq-state-following-equa0-bis}`–`\eqref{eq-state-following-equa1-constant-forces}`) treats constant random forces $\Gamma_C(t,s)=f_0^2$ in restricted-equilibrium state-following (note: adds $f_0^2/k_{\rm eff}^2$ directly to $\mathcal A$, no $\int\mathcal D g_2$ integral — consistent with our RF formula) and explicitly leaves flowing yielding dynamics open (*"The investigation of the dynamics around this yielding transition is a very interesting potential application"*).
2. **Agoritsas, Maimbourg, Zamponi**, *J. Phys. A* **52**, 334001 (2019), [`arXiv:1903.12572`](https://arxiv.org/abs/1903.12572) (AMZ II): Derives $d\to\infty$ DMFT under shear (`eq-effective-stoch-process-gap-MSD-shear`, `eq-def-kernels-high-dim-gap`). Does not solve steady shear flow; Eq. (`\eqref{eq:obser}`) omits the $+ \gamma(t) g_2$ strain shift in the shear stress formula (kept in Appendix A.3).
3. **Morse, Roy, Agoritsas, Stanifer, Corwin, Manning**, *PNAS* **118**, e2019909118 (2021), [`arXiv:2009.07706`](https://arxiv.org/abs/2009.07706): Establishes pre-yielding quasistatic avalanche collapse (citing `2009.08944`) and leaves finite driving velocities and post-yielding flow open.
4. **Agoritsas**, *J. Stat. Mech.* (2021) 023401, [`arXiv:2009.08944`](https://arxiv.org/abs/2009.08944): Asserts dynamical equivalence between AQRD and AQS under effective strain rescaling, using Eq. (`\eqref{eq-def-frakF-Gaussian-PDF}`) ($\tilde c_{ij}\sim\mathcal N(0,\mathfrak F)$) rather than the exact $d\to\infty$ norm concentration $d|\mathbf c_{ij}|^2\xrightarrow{P}\mathfrak F$.
5. **Manacorda, Zamponi**, *J. Phys. A* **55**, 334001 (2022), [`arXiv:2201.01161`](https://arxiv.org/abs/2201.01161): Solves gradient-descent jamming in $d\to\infty$ (infinite-$T$ quench), reporting many-body $\hat\varphi_J\approx 4.2$ (below $\hat\varphi_d=4.8$ and hard-sphere $\hat\varphi_{\rm GCP}=6.26$). Does not study steady shear or quenched random forces.
6. **Berthier, Biroli, Manning, Zamponi**, *Nat. Rev. Phys.* (2025), doi:10.1038/s42254-025-00833-5, [`arXiv:2401.09385`](https://arxiv.org/abs/2401.09385): Reviews Liao–Xu (2018) finite-$d$ random-force scaling and Morse et al. / Agoritsas (2021) quasistatic pre-yielding equivalence; does not resolve finite-rate $d\to\infty$ steady flow.
7. **Jiang, Klamser, Berthier** (Nov 2026), [`arXiv:2611.17777`](https://arxiv.org/abs/2611.17777): 2D simulations of infinitely persistent particles driven at fixed average velocity $V$, reporting a Herschel–Bulkley force-velocity flow curve; does not solve $d\to\infty$ DMFT.

---

## 2. Exact $d\to\infty$ Steady-State Scalar Gap DMFT

### 2.1 Rescaling and Relative-Force vs Relative-Shear Statistics

Let $r_{ij}(t) = \ell(1 + h_{ij}(t)/d)$, $\hat\varphi = \rho V_d \ell^d/d$, and $\bar v(h) = \frac{\epsilon}{2}h^2\theta(-h)$ (setting $\ell=\epsilon=1$, $\hat\zeta=\frac{\ell^2\zeta}{2d^2}=1$). Since $S_d=dV_d$, the coordination number satisfies $z/d = \hat\varphi\int_{-\infty}^0 dh\,e^h g(h) = 2c$, so Maxwell isostaticity is $z=2d \iff c=1$.

In overdamped Langevin dynamics with bare drag $\zeta = \frac{2d^2}{\ell^2}\hat\zeta$:
- **Independent quenched Gaussian random forces (RF):** $\overline{f_{i,\mu}^{\rm RF}f_{j,\nu}^{\rm RF}} = \delta_{ij}\delta_{\mu\nu} f_0^2$ with $\hat f_0^2 \equiv \frac{\ell^2 f_0^2}{2d^2} = O(1)$ (variance $\propto d^2$ at fixed $\hat\zeta$). For any pair $(i,j)$, $\mathbf f_{ij}=\mathbf f_i^{\rm RF}-\mathbf f_j^{\rm RF}$ is an isotropic $d$-dimensional Gaussian vector with component variance $2f_0^2$. Two distinct contacts $(i,j)$ and $(i,k)$ share particle $i$ (producing the single-particle kernel $\Gamma_C(t,s)=f_0^2$ of AMZ I), while their projections onto orthogonal unit vectors $\hat{\mathbf r}_{ij}(0),\hat{\mathbf r}_{ik}(0)$ decorrelate as $O(d^{-1/2})$ in $d\to\infty$. In the gap equation,
  $$\frac{d}{\ell}\hat{\mathbf r}_{ij}(0)\cdot\frac{\mathbf f_{ij}}{\zeta} = \frac{\hat f_0}{\hat\zeta}\,g \quad (g\sim\mathcal N(0,1)), \qquad \frac{d}{2\ell^2}\frac{|\mathbf f_{ij}|^2}{\zeta^2} = \frac{1}{2}\frac{\hat f_0^2}{\hat\zeta^2}\cdot\frac{\chi^2_d}{d} \xrightarrow{P} \frac{1}{2}\frac{\hat f_0^2}{\hat\zeta^2}.$$
  Hence the affine gap trajectory is $h_{\rm aff}^{\rm RF}(t) = h_0 + \gamma_{\rm RF}(t)\,g + \frac{1}{2}\gamma_{\rm RF}(t)^2$ with $\gamma_{\rm RF}(t) = 2\hat f_0\int_0^t ds\,\mathcal R(t,s) \sim v_{\rm RF} t$, where $v_{\rm RF} = \hat f_0/\hat\zeta_{\rm eff}$ and $\hat\zeta_{\rm eff} = \hat\zeta + \int_0^\infty\hat\chi^{\rm RF}(\tau)\,d\tau$.
- **Constant simple shear (SH):** The affine displacement $\dot\gamma t\,x_{ij,2}\hat{\mathbf x}_1$ acts only along two coordinates out of $d$, so $x_{ij,2}/\ell$ does **not** concentrate. Writing $g_1=\sqrt d\,\hat r_{ij,1}(0)$ and $g_2=\sqrt d\,\hat r_{ij,2}(0)$ (i.i.d. $\mathcal N(0,1)$),
  $$h_{\rm aff}^{\rm SH}(t) = h_0 + \dot\gamma t\,g_1 g_2 + \frac{1}{2}(\dot\gamma t)^2 g_2^2.$$

### 2.2 Cameron–Martin Shift to Steady State ($t_*\to\infty$ after $d\to\infty$)

In time-translation-invariant steady flow, set $t = t_* + \tau$ ($\tau \le 0$) and shift the incoming Gaussian variable $\tilde g = g + v t_*$ (where $v=v_0$ for RF and $v=v_0|g_2|$ for SH, $v_0=\dot\gamma$) together with $h_* = h_{\rm off}(t_*)$. Using the exact Cameron–Martin Radon–Nikodym derivative, the factor $e^{-\frac{1}{2}v^2 t_*^2 - \Delta_{\rm na}(t_*)}$ cancels identically against the measure $e^{h_0}dh_0\mathcal D g$, pushing $h_0\to+\infty$ where $g_{\rm in}(h_0)\to 1$ (independent of preparation temperature). We obtain the unified steady-state scalar gap process on $\tau\in(-\infty,0]$:
$$h(\tau) = h_* - \tilde g\,v|\tau| + \frac{1}{2}v^2\tau^2 + \Delta_{\rm na}(|\tau|) + y_{\rm free}(\tau) + y_{\rm int}(\tau), \qquad h_*\sim -\mathrm{Exp}(1)\text{ on }(-\infty,0],$$
with $\tilde g\sim\mathcal N(0,1)$ independent of $g_2\sim\mathcal N(0,1)$, where $y_{\rm int}(\tau)=2\int_{-\infty}^\tau R(\tau-s)f(s)\,ds$, $y_{\rm free}(\tau)=2\int_{-\infty}^\tau R(\tau-s)\eta(s)\,ds - (\text{shift at }0)$ (Gaussian with stationary force noise covariance $\langle\eta(t)\eta(s)\rangle=\mathcal M_C(|t-s|)$), and $f(s)=-\bar v'(h(s))=(-h(s))\theta(-h(s))$. Setting $y_{\rm int}(-\infty)=0$ and $y_{\rm free}(0)=0$, the shift gives $h(0)=h_*+y_{\rm int}(0)$ (verified directly via $\hat\chi(\infty)\to 0$ with `chi_end_f <= 0.011`, and against finite-$t$ AMZ I/II in `validation.log`).

The self-consistent kernels and observables are:
$$\mathcal M_C(\tau) = \frac{\hat\varphi}{2}\int_{-\infty}^0 dh_*\,e^{h_*}\mathbb E\big[f(0)f(-\tau)\big], \qquad \mathcal M_R(\tau) = \frac{\hat\varphi}{2}\int_{-\infty}^0 dh_*\,e^{h_*}\mathbb E\!\left[\frac{\delta f(0)}{\delta \eta(-\tau)}\right],$$
$$\hat\chi(\tau) = \int_\tau^\infty \mathcal M_R(s)\,ds, \qquad \kappa = c - p = \int_0^\infty \mathcal M_R(s)\,ds, \qquad \mathcal R(-i\omega) = \frac{1/2}{\hat\zeta + \hat\chi_{\rm Lap}(-i\omega)},$$
$$C_v^{\rm na}(0) = \int_0^\infty\frac{d\omega}{\pi}\frac{\frac{1}{2}\tilde{\mathcal M}_C(\omega)}{|\hat\zeta+\hat\chi_{\rm Lap}(-i\omega)|^2}, \qquad \Delta_{\rm na}(\tau) = 2\int_0^\infty\frac{d\omega}{\pi} S_v(\omega)\frac{1-\cos(\omega\tau)}{\omega^2}, \qquad D_{\rm na} = \frac{\int_0^\infty \mathcal M_C(\tau)\,d\tau}{2\hat\zeta_{\rm eff}^2}.$$
By Stein's lemma in $\tilde g$, the conjugate interaction stresses are:
- **RF:** $\hat\sigma_{\rm RF} = -\frac{\ell}{\sqrt 2\,d^{3/2}}\langle\mathbf F_i\cdot\hat{\mathbf f}_i\rangle = \hat f_0 - \hat\zeta v_0 = \frac{\hat\varphi}{2}\int_{-\infty}^0 dh_*\,e^{h_*}\mathbb E[-\tilde g f(0)] = v_0\int_0^\infty d\tau\,\hat\chi^{\rm RF}(\tau)$.
- **SH:** $\hat\sigma_{\rm SH} = -\frac{\Pi_{12}}{d\rho} = \frac{\hat\varphi}{2}\int_{-\infty}^0 dh_*\,e^{h_*}\mathbb E[-\tilde g |g_2| f(0)] = \dot\gamma\int_0^\infty d\tau\,\hat\chi^{(22)}(\tau)$, where $\hat\chi^{(22)}(\tau) = \int_\tau^\infty \mathcal M_R^{(22)}(s)\,ds$ weights $\mathcal M_R$ by $g_2^2$.

Exact sum rules: (1) $\kappa = c - p = \int_0^\infty\mathcal M_R(\tau)\,d\tau$; (2) $\hat\sigma_{\rm dir}=\hat\sigma_{\rm MR}$ (and $\hat\sigma_{\rm RF}=(\hat\zeta_{\rm eff}-\hat\zeta)v_0$ for RF); (3) exact power balance $\hat\sigma v_0 = 2\hat\zeta C_v^{\rm na}(0)$.

### 2.3 Analytical Scaling Insights

1. **Exact dilute limit ($\hat\varphi\ll 1$, $v_0\to 0$):** Setting $\mathcal M_C=\mathcal M_R=0$, each collision at speed $v$ lasts $T_c\simeq\sqrt{2u}/v$ ($u\sim\mathrm{Exp}(1)$) with force $f\simeq\hat\zeta v(1-e^{-(t-t_0)/\hat\zeta})$, giving $\hat\sigma_{\rm RF}=\hat\sigma_{\rm SH}=\frac{\hat\varphi}{4}\hat\zeta v_0$, $e_{\rm RF}=e_{\rm SH}=\frac{\hat\varphi}{8}\hat\zeta^2 v_0^2$, $\kappa_{\rm RF}=\kappa_{\rm SH}=\frac{\hat\varphi}{4}$, while $p_{\rm SH}/p_{\rm RF} = \langle|g_2|\rangle = \sqrt{2/\pi}\approx 0.7979$ and $(D_{\rm na}/v_0)_{\rm RF}/(D_{\rm na}/v_0)_{\rm SH} = \sqrt{\pi/2}\approx 1.2533$.
2. **High-density self-consistent scaling identity ($\hat\varphi\gg\hat\varphi_J$, $v_0\to 0$):** If $\hat\chi(\tau)\sim\tau^{-a}$ ($0\le a<1$) and $\Delta_{\rm na}(\tau)\sim C_v(0)\tau^b$ ($1\le b\le 2$) on the intermediate window $1\ll\tau\ll\tau_*$, then $\hat\sigma\sim v_0\tau_*^{1-a}$, power balance gives $C_v(0)=\hat\sigma v_0/(2\hat\zeta)$, and decorrelation at $\Delta_{\rm na}(\tau_*)\sim\Delta_*(\hat\varphi)$ gives $v_0^2\tau_*^{1-a+b}\sim\Delta_*$, hence:
   $$\tau_* \sim v_0^{-\frac{2}{b+1-a}}, \qquad \hat\sigma \sim v_0^{\frac{b-1+a}{b+1-a}}.$$
   - For purely ballistic intermediate motion ($b=2, a=0$): $\tau_*\sim v_0^{-2/3}$ and $\hat\sigma\sim v_0^{1/3}$.
   - For super-diffusive motion ($b\approx 1.5, a\approx 0.15$, as seen at $\hat\varphi=20, v_0=3\times 10^{-4}$): $\tau_*\sim v_0^{-0.85}$ and $\hat\sigma\sim v_0^{0.28}$.
   - Recovering a finite yield stress $\sigma_Y>0$ ($\hat\sigma\to\mathrm{const}, \tau_*\sim v_0^{-1}$) requires $b\to 1^+$ and $a\to 0^+$ (i.e., $C_v(\tau)$ must decay on a fast avalanche scale $\tau_{\rm av}\ll\tau_*$ rather than persisting to $\tau_*$).

---

## 3. Numerical Solvers and Validation

We implement three independent C solvers:
- `dmft_steady_v2.c`: Uniform-grid FFT + $O(dt^2)$ trapezoidal adjoint steady-state solver (exact Volterra, zero Prony approximation).
- `dmft_fast_v2.c`: Non-uniform geometric time-grid ($N=340\text{–}420$, spanning $dt_{\rm fast}=0.03\text{–}0.05$ to $T_1=100\text{–}24000$) Markovian-embedding solver using completely-monotone exponential NNLS for $\hat\chi(\tau)$ and **pure smooth OU(3) / Matérn-5/2** NNLS ($k(\tau)=(1+\mu\tau+\frac{1}{3}\mu^2\tau^2)e^{-\mu\tau}$, $S(\omega)=\frac{16}{3}\mu^5/(\omega^2+\mu^2)^3$) with exact 3×3 closed-form matrix exponential $\Phi(u)$, deterministic per-mode SplitMix64 CRN streams (Marsaglia polar), and exact $O(NK_c)$ reverse-mode autodiff adjoint. Pure OU(3) eliminates the $O(\omega^{-2})$ UV-cusp artifact of OU(1) modes observed in our v1 solver prototype.
- `dmft_finite_t.c`: Direct two-time ($t\in[0,T]$) finite-time AMZ I/II solver with Cholesky noise sampling (used solely to independently verify the Cameron–Martin steady-state limit; emits one harmless unused-variable warning on `y` at line 100).

### 3.1 Exact Unit Tests (`test_units.py` / `data_v2/unit_tests.log`)
- OU(3) algebra: Lyapunov err $1.3\times 10^{-16}$, `expm` err $1.1\times 10^{-16}$, covariance err $0.0$, FT err $2.4\times 10^{-15}$, min step-cov eigenvalue $6.45\times 10^{-5}>0$.
- Reverse-mode adjoint vs central finite differences (including contact release and recontact): max abs err $9.46\times 10^{-11}$ (max $|fd|=0.0696$).
- Relative-force norm concentration ($M=50{,}000$): $d|\mathbf c_{ij}|^2/\mathfrak F$ mean/SD $=1.0000\pm 0.0444$ at $d=1024$ (theory $0.0442$), projection kurtosis $2.986$ vs SH/Eq. (9) normal-product kurtosis $9.035$ (exact $9.000$).

### 3.2 Cross-Validation Across Solvers and Exact Dilute Limit (`data_v2/dilute_exact.log`, `data_v2/validation.log`, `data_v2/conv.log`)

| Test | Solver / Ref | $c$ | $p$ | $e$ | $\hat\sigma_{\rm dir}$ | $\hat\sigma_{\rm MR}$ | $\hat\sigma_{\rm PB}$ |
|---|---|---|---|---|---|---|---|
| Dilute RF $\hat\varphi=0.1, v_0=1.0$ | Zero-bath exact | 0.03730 | 0.01574 | 0.00561 | — | 0.01121 | — |
| Dilute RF $\hat\varphi=0.1, v_0=1.0$ | `dmft_steady_v2` ($M=30\text{k}$) | 0.03749(13) | 0.01594(10) | 0.00571(6) | 0.01130(15) | 0.01116 | 0.01120 |
| Dilute SH $\hat\varphi=0.1, v_0=1.0$ | Zero-bath exact | 0.03436 | 0.01195 | 0.00431 | — | 0.00861 | — |
| Dilute SH $\hat\varphi=0.1, v_0=1.0$ | `dmft_steady_v2` ($M=30\text{k}$) | 0.03390(14) | 0.01214(10) | 0.00436(7) | 0.00865(18) | 0.00859 | 0.00854 |
| RF $\hat\varphi=0.5, v_0=1.0$ | `dmft_steady_v2` | 0.1900(8) | 0.0823(7) | 0.0305(4) | 0.0555(9) | 0.0563 | 0.0556 |
| RF $\hat\varphi=0.5, v_0=1.0$ | `dmft_finite_t` ($T=3.0$) | 0.1898 | 0.0826 | 0.0306 | 0.0553 | — | — |
| SH $\hat\varphi=0.5, v_0=1.0$ | `dmft_steady_v2` | 0.1709(8) | 0.0640(6) | 0.0234(5) | 0.0427(12) | 0.0427 | 0.0424 |
| SH $\hat\varphi=0.5, v_0=1.0$ | `dmft_finite_t` ($T=6.0$) | 0.1761 | 0.0644 | 0.0232 | 0.0405 | — | — |
| RF $\hat\varphi=6.0, v_0=0.1$ | `dmft_steady_v2` (FFT) | 2.109(14) | 0.580(7) | 0.1307(26) | 0.2713(92) | 0.2714 | 0.2595 |
| RF $\hat\varphi=6.0, v_0=0.1$ | `dmft_fast_v2` (OU3) | 2.113(14) | 0.580(7) | 0.1311(26) | 0.2715(94) | 0.2763 | 0.2556 |
| SH $\hat\varphi=6.0, v_0=0.1$ | `dmft_steady_v2` (FFT) | 2.039(14) | 0.550(7) | 0.1236(26) | 0.2371(108) | 0.2411 | 0.2647 |
| SH $\hat\varphi=6.0, v_0=0.1$ | `dmft_fast_v2` (OU3) | 2.021(14) | 0.536(6) | 0.1180(26) | 0.2382(114) | 0.2451 | 0.2332 |

### 3.3 Convergence in $dt_{\rm fast}$, $T_1$, $M$, and Seed (Including One Finer Resolution)

| Point | Settings | $c$ | $p$ | $\hat\sigma_{\rm MR}$ | $\hat\sigma_{\rm RF}$ | $\hat\sigma_{\rm PB}$ | $D_{\rm na}/v_0$ | $\hat\zeta_{\rm eff}$ | `conv` |
|---|---|---|---|---|---|---|---|---|---|
| RF $\hat\varphi=4, v_0=0.01$ | $dt_0=0.10, T_1=1000, M=10\text{k}$ | 1.063 | 0.0716 | 0.04053 | 0.04063 | 0.04316 | 0.701 | 5.06 | 1 |
| RF $\hat\varphi=4, v_0=0.01$ | $dt_0=0.05, T_1=1000, M=10\text{k}$ (base) | 1.055 | 0.0743 | 0.0393 | 0.0393 | — | 0.730 | 4.94 | 0 |
| RF $\hat\varphi=4, v_0=0.01$ | $dt_0=0.025, T_1=1000, N=400, M=10\text{k}$ | 1.061 | 0.0689 | 0.04000 | 0.03991 | 0.03824 | 0.679 | 4.99 | 1 |
| RF $\hat\varphi=4, v_0=0.01$ | $dt_0=0.05, T_1=2000, N=380, M=10\text{k}$ | 1.061 | 0.0710 | 0.03993 | 0.03971 | 0.04279 | 0.695 | 4.97 | 1 |
| RF $\hat\varphi=4, v_0=0.01$ | $dt_0=0.05, T_1=1000, M=20\text{k}$ | 1.077 | 0.0733 | 0.04178 | 0.04193 | 0.04159 | 0.687 | 5.19 | 1 |
| RF $\hat\varphi=10, v_0=0.03$ | $dt_0=0.05, T_1=350, M=12\text{k}$ (`s111`) | 3.739 | 1.210 | 0.3279 | 0.3284 | 0.3689 | 1.314 | 11.95 | 1 |
| RF $\hat\varphi=10, v_0=0.03$ | $dt_0=0.05, T_1=350, M=12\text{k}$ (`s222`) | 3.688 | 1.185 | 0.3255 | 0.3244 | 0.3479 | 1.316 | 11.81 | 1 |
| RF $\hat\varphi=10, v_0=0.03$ | $dt_0=0.04, T_1=350, M=10\text{k}$ (block1) | 3.690 | 1.204 | 0.3082 | 0.3084 | 0.3776 | 1.410 | 11.28 | 1 |
| RF $\hat\varphi=10, v_0=0.03$ | $dt_0=0.015, T_1=350, N=460, M=12\text{k}$ | 3.727 | 1.193 | 0.3196 | 0.3192 | 0.3743 | 1.325 | 11.64 | 1 |
| RF $\hat\varphi=10, v_0=0.03$ | $dt_0=0.05, T_1=700, N=400, M=12\text{k}$ | 3.709 | 1.211 | 0.3215 | 0.3217 | 0.3777 | 1.365 | 11.72 | 1 |
| RF $\hat\varphi=10, v_0=0.003$ | $dt_0=0.05, M=8\text{k}$ (`s12345`) | 3.490 | 0.895 | 0.1921 | 0.1917 | 0.2359 | 1.762 | 64.89 | 1 |
| RF $\hat\varphi=10, v_0=0.003$ | $dt_0=0.05, M=8\text{k}$ (`s99999`) | 3.564 | 0.887 | 0.1990 | 0.2003 | 0.0821 | 1.780 | 67.77 | 0 |
| RF $\hat\varphi=10, v_0=0.003$ | $dt_0=0.04, M=10\text{k}$ (block1) | 3.544 | 0.905 | 0.1803 | 0.1808 | 0.1752 | 1.890 | 61.27 | 0 |

**Note on $\hat\sigma_{\rm PB}$ cancellation and high-$\hat\varphi$ basis/seed sensitivity at tiny $v_0$:** Because $\hat\sigma_{\rm PB} = 2\hat\zeta C_v(0)/v_0 = \mathcal M_C(0)/v_0 + \frac{8}{v_0}\int_0^\infty \mathcal M_C(\tau) G_R^{\rm sm}(\tau)\,d\tau$, evaluating $\hat\sigma_{\rm PB}$ at high $\hat\varphi$ and small $v_0$ subtracts two $O(\mathcal M_C(0)/v_0)$ quantities ($\approx 129$ at $\hat\varphi=10, v_0=0.003$; $\approx 8870$ at $\hat\varphi=20, v_0=3\times 10^{-4}$). This causes large seed-to-seed variance in $\hat\sigma_{\rm PB}$ (e.g., $0.236, 0.082, 0.175$, mean $0.164\pm 0.045$, consistent with $\hat\sigma_{\rm MR}=0.190\pm 0.006$ across 3 seeds at $\hat\varphi=10, v_0=0.003$). In `block3.log`, $\hat\sigma_{\rm PB}$ sits $1.4\text{–}2.2\times$ above $\hat\sigma_{\rm MR}$ ($0.6134$ vs $0.2994$ at $\hat\varphi=20, v_0=0.001$; $0.5043$ vs $0.2341$ at $\hat\varphi=20, v_0=3\times 10^{-4}$; $0.0278$ vs $0.0180$ RF and $0.0241$ vs $0.0168$ SH at $\hat\varphi=5, v_0=0.001$). Independent finer verification by `ver-1` at $\hat\varphi=20, v_0=0.001$ RF ($K_{m3}=60, K_c=45, dt_{\rm fast}=0.015, N=460, \mathrm{wexp}=0.0, \mathrm{seed}=77777$, `conv=0, relM=2.32e-2`) cut `PB_hi` $32\times$ ($0.0201\to 0.000617$) and $\hat\sigma_{\rm PB}$ from $0.6134\to 0.4077$ (still $1.7\times$ above $\hat\sigma_{\rm MR}$), while shifting $\hat\sigma_{\rm MR}$ by $-20\%$ ($0.2994\to 0.2386$), $\tilde D$ by $+34\%$ ($3.244\to 4.351$), and $\hat\zeta_{\rm eff}$ by $-18\%$ ($301.1\to 246.0$). Thus, while $\hat\sigma_{\rm MR}$ and $\hat\sigma_{\rm RF}$ have zero cancellation and agree to $<0.3\%$ within each run, our uncertainty at $\hat\varphi=20, v_0\le 0.001$ is $\pm 20\text{–}34\%$.

---

## 4. Main Results: RF vs SH Across $\hat\varphi = 2\text{–}20$

### 4.1 Hard-Sphere RS State-Following and `AQRD_g2` (`data_v2/qs_compare.log`, `data_v2/block3.log`)
At $\hat\varphi_{\rm in}=\hat\varphi_{\rm out}=6.0$, `qs_compare.py` confirms exact equilibrium recovery ($D=A$ to $10^{-14}$), identical linear modulus $\mu_0=3.328926$, distinct cubic coefficient ($c_3^{\rm SH}=-4.743523$ vs $c_3^{\rm RF}=-4.019738$), peak stress $0.885377$ (SH) vs $0.913224$ (RF) at $\gamma=0.360$, and RS spinodal $\gamma_Y^{\rm SH}=0.435271, \sigma_Y^{\rm SH}=0.632896$ vs $\gamma_Y^{\rm RF}=0.429870, \sigma_Y^{\rm RF}=0.666567$ ($+5.32\%$).

In steady flow at $v_0=0.1$, `mode=2` (`AQRD_g2`, using Eq. 9's $v=v_0|g_2|$) matches **SH**, not **RF** (note: `mode=2` prints `sig_dir` without $|g_2|$, so compare the gap observables $c,p,e,\tilde D,\hat\zeta_{\rm eff}$):
- $\hat\varphi=2.0$: RF `(0.590, 0.0792, 0.242, 1.65)` | SH `(0.526, 0.0655, 0.184, 1.67)` | AQRD\_g2 `(0.535, 0.0664, 0.190, 1.70)`.
- $\hat\varphi=4.0$: RF `(1.319, 0.2739, 0.493, 2.65)` | SH `(1.220, 0.2460, 0.367, 2.89)` | AQRD\_g2 `(1.242, 0.2490, 0.392, 2.84)`.
- $\hat\varphi=6.0$: RF `(2.116, 0.5863, 0.702, 3.69)` | SH `(2.059, 0.5580, 0.571, 4.14)` | AQRD\_g2 `(2.068, 0.5594, 0.561, 4.17)`.

### 4.2 Effective Flow-Law Exponents: RF vs SH (`data_v2/exponents_table.log`)

Log-log OLS fits to $\hat\sigma_{\rm MR}(v_0)\propto v_0^{q_\sigma}$ and $\hat p(v_0)\propto v_0^{q_p}$ over identical shared $v_0$ ranges (full tables in `data_v2/analysis_summary.txt`):

| $\hat\varphi$ | Shared $v_0$ | $q_\sigma^{\rm RF}$ | $q_\sigma^{\rm SH}$ | $\Delta q_\sigma$ ($z$) | $q_p^{\rm RF}$ | $q_p^{\rm SH}$ | $\Delta q_p$ | $p_0$ HB $\Delta$AIC (RF/SH) |
|---|---|---|---|---|---|---|---|---|
| 2.0 | $0.003\text{–}0.1$ | $0.892\pm 0.026$ | $0.877\pm 0.027$ | $+0.014\ (+0.38)$ | $0.915\pm 0.019$ | $0.920\pm 0.025$ | $-0.005$ | $+2.0/+2.0$ |
| 3.0 | $0.003\text{–}0.1$ | $0.803\pm 0.035$ | $0.799\pm 0.044$ | $+0.004\ (+0.07)$ | $0.810\pm 0.029$ | $0.825\pm 0.047$ | $-0.015$ | $+2.0/+2.0$ |
| 4.0 | $0.003\text{–}0.1$ | $0.655\pm 0.028$ | $0.644\pm 0.028$ | $+0.011\ (+0.27)$ | $0.627\pm 0.037$ | $0.639\pm 0.022$ | $-0.011$ | $+2.0/+2.0$ |
| 5.0 | $0.001\text{–}0.1$ | $0.535\pm 0.024$ | $0.543\pm 0.015$ | $-0.008\ (-0.27)$ | $0.462\pm 0.010$ | $0.469\pm 0.015$ | $-0.007$ | $+2.0/+2.0$ |
| 6.0 | $0.003\text{–}0.1$ | $0.412\pm 0.016$ | $0.409\pm 0.012$ | $+0.003\ (+0.14)$ | $0.322\pm 0.007$ | $0.346\pm 0.008$ | $-0.024$ | $+1.0/+2.0$ |
| 8.0 | $0.003\text{–}0.1$ | $0.297\pm 0.025$ | $0.287\pm 0.036$ | $+0.010\ (+0.22)$ | $0.213\pm 0.010$ | $0.190\pm 0.015$ | $+0.023$ | $-6.5/-21.8$ |
| 10.0 | $0.001\text{–}0.1$ | $0.290\pm 0.017$ | $0.248\pm 0.022$ | $+0.042\ (+1.52)$ | $0.122\pm 0.010$ | $0.113\pm 0.016$ | $+0.010$ | $-13.9/-2.5$ |
| 14.0 | $0.003\text{–}0.1$ | $0.236\pm 0.039$ | $0.242\pm 0.003$ | $-0.006\ (-0.16)$ | $0.087\pm 0.004$ | $0.078\pm 0.006$ | $+0.009$ | $-4.6/-5.6$ |
| 20.0 | $0.003\text{–}0.1$ | $0.228\pm 0.034$ | $0.169\pm 0.017$ | $+0.059\ (+1.55)$ | $0.050\pm 0.003$ | $0.051\pm 0.009$ | $-0.000$ | $-12.9/-11.8$ |

Local low-$v_0$ slopes confirm the jamming transition sits at $\hat\varphi_J^{\rm dyn}\approx 5.5\text{–}6.2$:
- $\hat\varphi=2.0$ ($0.003\to 0.01$): $0.975$ (RF), $0.957$ (SH) $\to$ Newtonian $1$; $c=0.460/0.403$; $p_{\rm SH}/p_{\rm RF}=0.812$.
- $\hat\varphi=4.0$: RF reaches $c=0.875<1$, local slope $0.897$ ($0.001\to 0.003$), $\tilde D=0.766$ (saturated vs $0.730$ at $0.01$, $0.732$ at $0.003$).
- $\hat\varphi=5.0$: RF drops $c=1.704\to 1.207$ (SH $1.662\to 1.186$), local slope steepens to $0.703$ (RF) / $0.576$ (SH) at $0.001\to 0.003$.
- $\hat\varphi=6.0$: $c=1.737/1.685$, $\hat\sigma_{\rm MR}$ slope $0.35\text{–}0.46$, $p_0$ HB barely differs from zero ($0.025\pm 0.042$ RF, $0.003\pm 0.051$ SH).
- $\hat\varphi=20.0$ RF extended to $v_0=3\times 10^{-4}$ (`block3.log`):

| $v_0$ | $c$ | $p$ | $e$ | $\hat\sigma_{\rm MR}$ | $\hat\sigma_{\rm dir}$ | $\tilde D=D_{\rm na}/v_0$ | $\hat\zeta_{\rm eff}$ | $\hat\sigma_{\rm MR}\tilde D$ |
|---|---|---|---|---|---|---|---|---|
| 0.1 | 8.345(42) | 4.331(52) | 2.016(49) | 0.8654 | 0.805(71) | 1.407 | 9.67 | 1.22 |
| 0.03 | 8.324(42) | 4.037(48) | 1.747(40) | 0.6439 | 0.647(65) | 1.845 | 22.52 | 1.19 |
| 0.01 | 8.201(43) | 3.812(46) | 1.584(37) | 0.4487 | 0.487(62) | 2.523 | 45.66 | 1.13 |
| 0.003 | 8.210(43) | 3.630(44) | 1.419(32) | 0.4032 | 0.365(57) | 2.713 | 136.09 | 1.09 |
| 0.001 | 7.968(40) | 3.469(38) | 1.330(27) | 0.2994 | 0.330(51) | 3.244 | 301.07 | 0.97 |
| 0.0003 | 8.131(39) | 3.504(38) | 1.330(27) | 0.2341 | 0.197(52) | 4.384 | 784.32 | 1.03 |

*(Independent `ver-1` fresh-seed check at $\hat\varphi=20, v_0=0.003, M=16\text{k}, \mathrm{seed}=88888$, `conv=0`: RF $\hat\sigma_{\rm MR}=0.3682$, $\tilde D=2.9538$, $\hat\zeta_{\rm eff}=125.44$; SH $\hat\sigma_{\rm MR}=0.3720$, $\tilde D=2.5956$, $\hat\zeta_{\rm eff}=141.00$; ratio $\hat\sigma_{\rm MR}^{\rm RF}/\hat\sigma_{\rm MR}^{\rm SH}=0.990$, `sig_dir` ratio $1.005$, shifting $q_\sigma^{\rm SH}(\hat\varphi=20)$ from $0.169$ to $0.210$, closer to $q_\sigma^{\rm RF}=0.228$, and reflecting $\pm 10\text{–}15\%$ seed/iteration variance at $\hat\varphi=20, v_0=0.003$.)*

### 4.3 Figures
- `figs/fig1_flow_curves.png`: Log-log flow curves $\hat\sigma_{\rm MR}(v_0)$ and drive-scale-matched ratio $\hat\sigma_{\rm RF}/\hat\sigma_{\rm SH}$ across $\hat\varphi=2\text{–}20$.
- `figs/fig2_pressure_coord_diff.png`: $p_{\rm SH}/p_{\rm RF}$ (dilute $\sqrt{2/\pi}$ to dense $\approx 1$), $c(v_0)$ relative to isostatic $c=1$, and $\tilde D(v_0)$.
- `figs/fig3_kernel_scaling_phi10.png`: RF $\hat\varphi=10$ kernels showing intermediate $\hat\chi(\tau)\sim\tau^{-0.30}$, $\mathcal M_C(\tau)/\mathcal M_C(0)$ scaling near $\tau v_0^{2/3}$, and ballistic-to-diffusive $\Delta_{\rm na}(\tau)$ crossover.

---

## 5. Limitations and Weakest Step

1. **High-density $v_0\to 0$ asymptotics ($\sigma_Y>0$ vs zero-yield-stress flow):** Reaching $v_0=3\times 10^{-4}$ at $\hat\varphi=20$ (single-timescale TTI ansatz) does not yet separate a small yield stress $\sigma_Y(\hat\varphi=20)\lesssim 0.20$ ($\mu_Y=\sigma_Y/p_0\lesssim 0.06$) from a vanishing power law $\hat\sigma\sim v_0^{0.23}$ (and `conv=0`, `relM=2.1e-3` at $M=10\text{k}$). We therefore report effective exponents over the tested $v_0$ decades rather than claiming exact asymptotic Herschel–Bulkley $n$ or $\sigma_Y=0$.
2. **Sample-size noise, non-converged iterations, and `PB_hi` bias/cancellation at $v_0\le 0.003$:** At `maxiter=45–50`, exact `conv=0` counts are **`29/48` in `block2.log`** (`relM=1.56e-3..3.29e-2`, `relC=3.66e-4..1.16e-2`) and **`5/8` in `block3.log`** (`relM=2.13e-3..1.01e-2`, `relC=4.60e-4..2.31e-3`, with `mc_end_f=0.0000` in all `v0<=0.003` runs). At high $\hat\varphi$ and small $v_0$, $O(\mathcal M_C(0)/v_0)$ cancellation drives $\hat\sigma_{\rm PB}$ $1.4\text{–}2.2\times$ above $\hat\sigma_{\rm MR}$ in `block3.log` and introduces $\pm 10\text{–}15\%$ seed/iteration variance at $\hat\varphi=20, v_0=0.003$ (`ver-1` $M=16\text{k}$ check: RF/SH $\hat\sigma_{\rm MR}=0.3682/0.3720$) and $\pm 20\text{–}34\%$ basis/resolution sensitivity at $\hat\varphi=20, v_0\le 0.001$ (`ver-1` $K_{m3}=60, K_c=45, dt_{\rm fast}=0.015, \mathrm{wexp}=0.0$ check: $\hat\sigma_{\rm MR}=0.2386$, $\tilde D=4.351$, $\hat\zeta_{\rm eff}=246.0$, $\hat\sigma_{\rm PB}=0.4077$). This limits precision on $\Delta q_\sigma$ at $\hat\varphi=10,20$ to $\pm 0.03\text{–}0.04$ (and prevents proving whether $\hat\sigma_{\rm RF}/\hat\sigma_{\rm SH}\to 1$ strictly or to a constant $\approx 1.0\text{–}1.1$).
3. **Single-timescale TTI / non-aging assumption:** Our steady-state DMFT assumes a single stationary correlation/response decay to zero (`chi_end_f <= 0.011`, `mc_end_f <= 0.009`). It does not include marginal-stability/full-RSB two-timescale aging or finite-$d$ spatial cooperativity (e.g. shear banding or vortices in `arXiv:2611.17777`).

---

## 6. Files and Exact Reproduction Command

Package in `submission/PC-003915/` (~3.1 MB):
- Solvers: `dmft_steady_v2.c`, `dmft_fast_v2.c`, `dmft_finite_t.c`
- Scripts: `qs_compare.py`, `test_units.py`, `analyze.py`, `make_figs.py`, `reproduce.sh`
- Data (`data_v2/`): `block1.log`, `block2.log`, `block3.log`, `conv.log`, `validation.log`, `dilute_exact.log`, `exponents_table.log`, `qs_compare.log`, `unit_tests.log`, `analysis_summary.txt`, and 74+ converged kernel `.dat` files
- Figures (`figs/`): `fig1_flow_curves.png`, `fig2_pressure_coord_diff.png`, `fig3_kernel_scaling_phi10.png`

Exact single-threaded reproduction command (compiles all 3 C solvers, runs unit tests, `qs_compare.py`, dilute spot-check, verifies `analysis_summary.txt` byte-identically, and regenerates `figs/`):
```bash
cd submission/PC-003915 && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 bash reproduce.sh
```

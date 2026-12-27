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

2. **Consistent effective exponents across all 9 densities ($\hat\varphi=2,3,4,5,6,8,10,14,20$) within multi-estimator, convergence-, and seed-aware uncertainties.**
   - Matching RMS relative speed $\langle v^2\rangle_{\rm SH}=\langle v^2\rangle_{\rm RF}=v_0^2$ ($v_0=\dot\gamma$ for SH, $v_0=\hat f_0/\hat\zeta_{\rm eff}$ for RF), we compare effective log-log power-law exponents $q_\sigma$ of the conjugate interaction stress using **both** Stein's-lemma equivalent stress estimators—the response-integral estimator $\hat\sigma_{\rm MR}$ ($\hat\sigma_{\rm RF} = \hat f_0 - \hat\zeta v_0 = v_0\int_0^\infty\hat\chi^{\rm RF}d\tau$ vs $\hat\sigma_{\rm SH} = -\Pi_{12}/(d\rho) = \dot\gamma\int_0^\infty\hat\chi^{(22)}d\tau$) and the direct contact-force estimator $\hat\sigma_{\rm dir}$ (both OLS and MC-weighted WLS)—across a **5-realization converged ensemble** ($M_{\rm eff}=40\text{k}\text{–}50\text{k}$ per point: continuation of all 48 previously unconverged runs from `block1–3.log`, lifting convergence from $34/82$ to $77/82$, plus 4 fresh independent sweeps across all 79 RF/SH points, including one sweep with unique independent per-point seeds).
   - **Why single-run/single-estimator bounds are fragile:** In the initial single-seed dataset (`block1–3.log`, where $48/82$ runs had `conv=0`: $14/26$ in `block1`, $29/48$ in `block2`, $5/8$ in `block3`), refitting with $\hat\sigma_{\rm dir}$ gave $\Delta q_\sigma = q_\sigma^{\rm RF}-q_\sigma^{\rm SH} = +0.036, +0.049, -0.068$ at $\hat\varphi=2,5,6$ (vs $+0.014, -0.008, +0.003$ from $\hat\sigma_{\rm MR}$); continuing the 48 unconverged runs shifted single-seed $\Delta q_\sigma$ by up to $0.046$ ($\hat\sigma_{\rm MR}$) and $0.073$ ($\hat\sigma_{\rm dir}$); and the empirical single-run ($M=8\text{k}\text{–}10\text{k}$) seed-to-seed SD of $\Delta q_\sigma$ is $0.011\text{–}0.032$ for $\hat\varphi\le 8$ and $0.038\text{–}0.073$ for $\hat\varphi=10\text{–}20$.
   - **Revised multi-estimator, convergence-, and seed-aware headline result:** On the 5-realization ensemble, $\hat\sigma_{\rm MR}$ and $\hat\sigma_{\rm dir}$ give $\Delta q_\sigma^{\rm MR}\in[-0.003,+0.018]$ and $\Delta q_\sigma^{\rm dir}\in[-0.013,+0.015]$ (WLS $\in[-0.013,+0.017]$) for $\hat\varphi\le 8$, and $\Delta q_\sigma^{\rm MR}\in[-0.003,+0.018]$ and $\Delta q_\sigma^{\rm dir}\in[-0.013,+0.026]$ (WLS $\in[-0.013,+0.027]$) across all $\hat\varphi=2\text{–}20$. Combining fit scatter, multi-seed/MC error, estimator discrepancy, and residual non-convergence sensitivity in quadrature yields conservative total uncertainties $\sigma_{\rm tot}(\Delta q_\sigma)\in[0.017,0.056]$ across $\hat\varphi=2\text{–}20$, giving $|\Delta q_{\rm mid}|/\sigma_{\rm tot}\le 0.89$ and an upper envelope $|\Delta q_{\rm mid}|+\sigma_{\rm tot}\le 0.057$ for $\hat\varphi\le 8$ and $\le 0.061$ overall ($\hat\varphi=20$: $\Delta q_{\rm mid}=+0.013\pm 0.048$). Pressure exponents agree within $|\Delta q_p|\le 0.017$ everywhere ($\sigma_{p,\rm tot}\in[0.009,0.051]$). Thus our numerics are consistent with equal effective exponents over the tested $v_0$ windows to within $\sim 0.02\text{–}0.06$ (envelope $\le 0.061$), and cannot exclude small $O(0.01\text{–}0.05)$ differences.
   - Because $\hat f_0 = \hat\zeta v_0 + \hat\sigma_{\rm RF}(v_0)$, in the critical and jammed regimes ($\hat\sigma_{\rm RF}\gg\hat\zeta v_0$) $\hat f_0\simeq\hat\sigma_{\rm RF}(v_0)$ directly yields the force-controlled law $v_0(\hat f_0)$ with reciprocal exponent $1/q_\sigma$; below jamming ($\hat\sigma_{\rm RF}=(\hat\zeta_{\rm eff}-\hat\zeta)v_0$) both yield Newtonian $v_0\propto \hat f_0$ and $\hat\sigma\propto v_0$.

3. **Regime map, prefactor structure, and steady-state jamming location ($\hat\varphi_J^{\rm dyn}\approx 5.5\text{–}6.2$).**
   - **Below jamming ($\hat\varphi=2,3,4,5$):** On the 5-seed averages (and converged continuation), $c=z/(2d)$ drops below $1$ at $\hat\varphi=4.0$ ($0.868$ continued at $v_0=0.001$) and approaches $1$ at $\hat\varphi=5.0$ ($1.197$ RF, $1.250$ SH continued at $v_0=0.001$). Non-affine diffusivity per strain $\tilde D = D_{\rm na}/v_0$ saturates to distinct finite constants ($\hat\varphi=2$: $\approx 0.28$ RF vs $0.21$ SH; $\hat\varphi=4$: $\approx 0.83$ RF at $v_0=0.001$), with 5-seed ratios $p_{\rm SH}/p_{\rm RF}=0.812\text{–}0.925$ (approaching exact dilute $\sqrt{2/\pi}=0.798$ at low $\hat\varphi,v_0$), $c_{\rm SH}/c_{\rm RF}=0.893\text{–}0.985$, $\tilde D_{\rm RF}/\tilde D_{\rm SH}=1.197\text{–}1.321$, and $\hat\sigma_{\rm RF}/\hat\sigma_{\rm SH}=1.028\text{–}1.136$ (`sig_MR`) / $1.081\text{–}1.170$ (`sig_dir`).
   - **Above jamming ($\hat\varphi=8,10,14,20$):** Static contact observables ($c,p,e$) lock onto finite jammed values independent of $v_0$ (HB fits to $p(v_0)$ beat pure power laws by $\Delta\mathrm{AIC}=-8.0$ to $-29.4$ on converged runs at $\hat\varphi=8,10,14,20$; at $\hat\varphi=20$, 5-seed means $c\approx 8.07, p\approx 3.46, e\approx 1.31$ are nearly flat between $v_0=0.001$ and $0.0003$), and $c_{\rm SH}/c_{\rm RF}=0.971\text{–}0.998$ and $p_{\rm SH}/p_{\rm RF}=0.936\text{–}0.999$ collapse toward $1$. However, integrated dynamic kernels retain an $O(1)$ prefactor difference: $\tilde D_{\rm RF}/\tilde D_{\rm SH}=1.050\text{–}1.233$ and $\hat\zeta_{\rm eff}^{\rm RF}/\hat\zeta_{\rm eff}^{\rm SH}=0.861\text{–}0.979$ due to the slow-pair $|g_2|\ll 1$ tail in SH, while $\hat\sigma_{\rm RF}/\hat\sigma_{\rm SH}=1.053\text{–}1.164$ (`sig_MR`) / $1.051\text{–}1.171$ (`sig_dir`).
   - **Open high-density slow-driving behavior ($\hat\varphi=20$, $v_0=0.1\to 0.0003$):** Over 2.5 decades in $v_0$, the 5-seed mean $\hat\sigma_{\rm MR}$ decreases from $0.879(24)\to 0.627(35)\to 0.480(45)\to 0.379(61)\to 0.289(37)\to 0.251(64)$ ($\hat\sigma_{\rm dir}=0.301\pm 0.072$ at $v_0=0.0003$), $\tilde D$ grows from $1.400(28)\to 4.168(1.110)$ with the product $\hat\sigma_{\rm MR}\,\tilde D\approx 1.02\text{–}1.23$, and $\tau_{50}(\mathcal M_C)$ scales near $v_0^{-0.75}$ ($\tau_{50}v_0^{3/4}\in[0.71,0.97]$, $\Delta_{\rm na}(\tau_{50})\approx 0.82\pm 0.03$). Intermediate $\hat\chi(\tau)\sim \tau^{-a}$ ($a\approx 0.13\text{–}0.20$) and super-diffusive $\Delta_{\rm na}(\tau)\sim\tau^b$ ($b\approx 2.0\to 1.5\to 1.1$) explain the slow decay via $q=(b-1+a)/(b+1-a)$. With $v_0\ge 3\times 10^{-4}$ and $\sim 20\text{–}26\%$ seed/resolution uncertainty at $v_0\le 0.001$, our data cannot rigorously distinguish a small finite yield stress $\sigma_Y(\hat\varphi=20)\lesssim 0.20$ ($\mu_Y=\sigma_Y/p_0\lesssim 0.06$, approached very slowly) from a zero-yield-stress single-timescale flowing branch ($\hat\sigma\sim v_0^{0.24}$).

---

## 1. Exact Literature Audit (Opened Sources Only)

All cited papers were read directly from their arXiv LaTeX/PDF sources (supplemented by web searches across 2024–2026 arXiv preprints). No prior work solves the steady-state $d\to\infty$ DMFT comparison of overdamped harmonic spheres under simple shear vs independent quenched Gaussian random forces:

1. **Agoritsas, Maimbourg, Zamponi**, *J. Phys. A* **52**, 144002 (2019), [`arXiv:1808.00236`](https://arxiv.org/abs/1808.00236) (AMZ I): Derives isotropic $d\to\infty$ DMFT. Sec. VIII.B (Eqs. 143–144, `\eqref{eq-state-following-equa0-bis}`–`\eqref{eq-state-following-equa1-constant-forces}`) treats constant random forces $\Gamma_C(t,s)=f_0^2$ in restricted-equilibrium state-following (adds $f_0^2/k_{\rm eff}^2$ directly to $\mathcal A$, no $\int\mathcal D g_2$ integral — consistent with our RF formula) and explicitly leaves flowing yielding dynamics open (*"The investigation of the dynamics around this yielding transition is a very interesting potential application"*).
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
- `dmft_fast_v2.c`: Non-uniform geometric time-grid ($N=340\text{–}420$, spanning $dt_{\rm fast}=0.03\text{–}0.05$ to $T_1=100\text{–}24000$) Markovian-embedding solver using completely-monotone exponential NNLS for $\hat\chi(\tau)$ and **pure smooth OU(3) / Matérn-5/2** NNLS ($k(\tau)=(1+\mu\tau+\frac{1}{3}\mu^2\tau^2)e^{-\mu\tau}$, $S(\omega)=\frac{16}{3}\mu^5/(\omega^2+\mu^2)^3$) with exact 3×3 closed-form matrix exponential $\Phi(u)$, deterministic per-mode SplitMix64 CRN streams (Marsaglia polar, lazily memoized per active mode across iterations with bit-for-bit identical trajectories), and exact $O(NK_c)$ reverse-mode autodiff adjoint. Pure OU(3) eliminates the $O(\omega^{-2})$ UV-cusp artifact of OU(1) modes.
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

### 3.3 Convergence in $dt_{\rm fast}$, $T_1$, $M$, Iteration Depth, and Independent Seeds

| Point | Settings | $c$ | $p$ | $\hat\sigma_{\rm MR}$ | $\hat\sigma_{\rm RF}$ | $\hat\sigma_{\rm PB}$ | $D_{\rm na}/v_0$ | $\hat\zeta_{\rm eff}$ | `conv` |
|---|---|---|---|---|---|---|---|---|---|
| RF $\hat\varphi=4, v_0=0.01$ | $dt_0=0.10, T_1=1000, M=10\text{k}$ | 1.063 | 0.0716 | 0.04053 | 0.04063 | 0.04316 | 0.701 | 5.06 | 1 |
| RF $\hat\varphi=4, v_0=0.01$ | $dt_0=0.05, T_1=1000, M=10\text{k}$ (`block2`) | 1.055 | 0.0743 | 0.0393 | 0.0394 | 0.0477 | 0.730 | 4.94 | 0 |
| RF $\hat\varphi=4, v_0=0.01$ | $dt_0=0.05, T_1=1000, M=10\text{k}$ (`continued`) | 1.061 | 0.0716 | 0.04015 | 0.04029 | 0.04279 | 0.714 | 5.03 | 1 |
| RF $\hat\varphi=4, v_0=0.01$ | $dt_0=0.025, T_1=1000, N=400, M=10\text{k}$ | 1.061 | 0.0689 | 0.04000 | 0.03991 | 0.03824 | 0.679 | 4.99 | 1 |
| RF $\hat\varphi=4, v_0=0.01$ | $dt_0=0.05, T_1=2000, N=380, M=10\text{k}$ | 1.061 | 0.0710 | 0.03993 | 0.03971 | 0.04279 | 0.695 | 4.97 | 1 |
| RF $\hat\varphi=4, v_0=0.01$ | $dt_0=0.05, T_1=1000, M=20\text{k}$ | 1.077 | 0.0733 | 0.04178 | 0.04193 | 0.04159 | 0.687 | 5.19 | 1 |
| RF $\hat\varphi=10, v_0=0.03$ | $dt_0=0.05, T_1=350, M=12\text{k}$ (`s111`) | 3.739 | 1.210 | 0.3279 | 0.3284 | 0.3689 | 1.314 | 11.95 | 1 |
| RF $\hat\varphi=10, v_0=0.03$ | $dt_0=0.05, T_1=350, M=12\text{k}$ (`s222`) | 3.688 | 1.185 | 0.3255 | 0.3244 | 0.3479 | 1.316 | 11.81 | 1 |
| RF $\hat\varphi=10, v_0=0.03$ | $dt_0=0.04, T_1=350, M=10\text{k}$ (`block1`) | 3.690 | 1.204 | 0.3082 | 0.3084 | 0.3776 | 1.410 | 11.28 | 1 |
| RF $\hat\varphi=10, v_0=0.03$ | $dt_0=0.015, T_1=350, N=460, M=12\text{k}$ | 3.727 | 1.193 | 0.3196 | 0.3192 | 0.3743 | 1.325 | 11.64 | 1 |
| RF $\hat\varphi=10, v_0=0.03$ | $dt_0=0.05, T_1=700, N=400, M=12\text{k}$ | 3.709 | 1.211 | 0.3215 | 0.3217 | 0.3777 | 1.365 | 11.72 | 1 |
| RF $\hat\varphi=10, v_0=0.003$ | $dt_0=0.05, M=8\text{k}$ (`s12345`) | 3.490 | 0.895 | 0.1921 | 0.1917 | 0.2359 | 1.762 | 64.89 | 1 |
| RF $\hat\varphi=10, v_0=0.003$ | $dt_0=0.05, M=8\text{k}$ (`s99999`) | 3.564 | 0.887 | 0.1990 | 0.2003 | 0.0821 | 1.780 | 67.77 | 0 |
| RF $\hat\varphi=10, v_0=0.003$ | $dt_0=0.04, M=10\text{k}$ (`block1` $\to$ `continued`) | 3.544 $\to$ 3.546 | 0.905 $\to$ 0.928 | 0.1803 $\to$ 0.1583 | 0.1808 $\to$ 0.1598 | 0.1752 $\to$ 0.1544 | 1.890 $\to$ 2.195 | 61.27 $\to$ 54.26 | 0 $\to$ 1 |

**Full non-convergence continuation and multi-seed protocol (`data_v2/continued.log`, `data_v2/continued_drift.log`, `data_v2/seeds.log`, `data_v2/seeds_tail.log`):**
- In the original three blocks (`maxiter=45–50`, `tol=1.5e-3`), **$48/82$ ($58.5\%$) runs had `conv=0`**: **$14/26$ in `block1.log`**, **$29/48$ in `block2.log`**, and **$5/8$ in `block3.log`**. At $\hat\varphi=4, 5, 14$, *every* shared $v_0$ value used in the exponent fit had at least one `conv=0` run ($4/4, 5/5, 4/4$).
- **Continuation (`continued.log`):** Warm-starting all 48 `conv=0` runs from their saved `data_v2/*.dat` kernels with `maxiter=150, mix=0.30, tol=1.5e-3, seed=12345` brought **$43/48$ runs to `conv=1`** (`relM < 1.5e-3`), raising total convergence across the 82 points from **$34/82$ ($41.5\%$) to $77/82$ ($93.9\%$)**. Recording `iter 0` (the loaded `.dat` kernel evaluated on `seed=12345`) versus the final iteration separates pure same-seed relaxation drift from seed change.
- **Independent multi-seed replicates (`seeds.log`):** We ran 4 additional fresh sweeps across all 79 RF/SH points (`316` runs, `mix=0.30, tol=1.5e-3`): three fixed-seed sweeps (`161803`, `271828`, `314159`, `maxiter=120`; `65/79`, `67/79`, `55/79` `conv=1`) plus one strictly independent per-point-seed sweep (`indep5`, unique seed `500001 + 1009*idx` per `(mode, phi, v0)`, `maxiter=110`; `61/79` `conv=1`). Together with the continued baseline, this provides **$K=5$ independent realizations** ($M_{\rm eff}=40\text{k}\text{–}50\text{k}$ trajectories per point) at every $(\text{mode},\hat\varphi,v_0)$.
- **Origin and size of remaining `conv=0` runs:** Inspecting iteration traces reveals two distinct mechanisms behind `conv=0`: (i) genuine incomplete relaxation at `maxiter=45` (which caused 5–21% stress drift in `block1–3.log` and is cured by continuation to `maxiter=110–150`), and (ii) stationary NNLS active-set chatter when a minor OU(3) basis weight $d_3[b]$ switches near $0$ (where $\sqrt{d_3[b]}$ has infinite slope). Across all 73 remaining `conv=0` runs after `110–150` iterations (5 in `continued.log` plus 68 across the 4 fresh sweeps), the last-20-iteration CV has median **`0.87%`** (`90%` quantile `2.08%`) for $\hat\sigma_{\rm MR}$ and **`0.55%`** (`90%` quantile `1.39%`) for $\hat\sigma_{\rm dir}$. Replacing `conv=0` points with their tail-20 averages or restricting strictly to `conv=1` runs shifts $\Delta q_\sigma$ by at most `0.001–0.018` across all densities (`res_cv` in Section 4.2).

**Note on $\hat\sigma_{\rm PB}$ cancellation and high-$\hat\varphi$ basis/seed sensitivity at tiny $v_0$:** Evaluating $\hat\sigma_{\rm PB} = 2\hat\zeta C_v(0)/v_0 = \mathcal M_C(0)/v_0 + \frac{8}{v_0}\int_0^\infty \mathcal M_C(\tau) G_R^{\rm sm}(\tau)\,d\tau$ at high $\hat\varphi$ and small $v_0$ subtracts two $O(\mathcal M_C(0)/v_0)$ quantities ($\approx 129$ at $\hat\varphi=10, v_0=0.003$; $\approx 8870$ at $\hat\varphi=20, v_0=3\times 10^{-4}$), causing large seed-to-seed variance in $\hat\sigma_{\rm PB}$. An independent finer-basis check at $\hat\varphi=20, v_0=0.001$ RF ($K_{m3}=60, K_c=45, dt_{\rm fast}=0.015, N=460, \mathrm{wexp}=0.0, \mathrm{seed}=77777$, `conv=0, relM=2.32e-2`) cut `PB_hi` $32\times$ ($0.0201\to 0.000617$) and $\hat\sigma_{\rm PB}$ from $0.6134\to 0.4077$ while shifting $\hat\sigma_{\rm MR}$ by $-20\%$ ($0.2994\to 0.2386$), $\tilde D$ by $+34\%$ ($3.244\to 4.351$), and $\hat\zeta_{\rm eff}$ by $-18\%$ ($301.1\to 246.0$), consistent with the 5-seed single-run SD of $\pm 13\text{–}26\%$ we now measure directly at $\hat\varphi=20, v_0\le 0.001$.

---

## 4. Main Results: RF vs SH Across $\hat\varphi = 2\text{–}20$

### 4.1 Hard-Sphere RS State-Following and `AQRD_g2` (`data_v2/qs_compare.log`, `data_v2/block3.log`)
At $\hat\varphi_{\rm in}=\hat\varphi_{\rm out}=6.0$, `qs_compare.py` confirms exact equilibrium recovery ($D=A$ to $10^{-14}$), identical linear modulus $\mu_0=3.328926$, distinct cubic coefficient ($c_3^{\rm SH}=-4.743523$ vs $c_3^{\rm RF}=-4.019738$), peak stress $0.885377$ (SH) vs $0.913224$ (RF) at $\gamma=0.360$, and RS spinodal $\gamma_Y^{\rm SH}=0.435271, \sigma_Y^{\rm SH}=0.632896$ vs $\gamma_Y^{\rm RF}=0.429870, \sigma_Y^{\rm RF}=0.666567$ ($+5.32\%$).

In steady flow at $v_0=0.1$, `mode=2` (`AQRD_g2`, using Eq. 9's $v=v_0|g_2|$) matches **SH**, not **RF** (comparing gap observables $(c, p, \tilde D, \hat\zeta_{\rm eff})$; note `AQRD_g2` at $\hat\varphi=2.0$ converges cleanly to `conv=1` in `continued.log`, giving `(0.525, 0.0660, 0.184, 1.67)`, even closer to SH):
- $\hat\varphi=2.0$: RF `(0.590, 0.0792, 0.242, 1.65)` | SH `(0.526, 0.0655, 0.184, 1.67)` | AQRD\_g2 `(0.525, 0.0660, 0.184, 1.67)` (`continued`, `conv=1`).
- $\hat\varphi=4.0$: RF `(1.292, 0.2731, 0.497, 2.62)` | SH `(1.220, 0.2460, 0.367, 2.89)` | AQRD\_g2 `(1.242, 0.2490, 0.392, 2.84)`.
- $\hat\varphi=6.0$: RF `(2.116, 0.5863, 0.702, 3.69)` | SH `(2.059, 0.5580, 0.571, 4.14)` | AQRD\_g2 `(2.068, 0.5594, 0.561, 4.17)`.

### 4.2 Effective Flow-Law Exponents: Estimator Sensitivity, Non-Convergence Shifts, and Multi-Seed Error Budget (`data_v2/uncertainty_summary.txt`)

All numbers in Tables 4.2a–4.2c are reproduced byte-identically by `python3 analyze_uncertainty.py data_v2`.

#### Table 4.2a: Original Single-Seed Logs (`48/82 conv=0`) vs Continued Runs (`77/82 conv=1`) — Both Estimators

| $\hat\varphi$ | Unconv $v_0$ (Orig$\to$Cont) | Orig $\Delta q_{\rm MR}$ | Orig $\Delta q_{\rm dir}$ (OLS/WLS) | Cont $\Delta q_{\rm MR}$ | Cont $\Delta q_{\rm dir}$ | Shift (Cont$-$Orig) MR / dir | Same-seed drift MR (RF, SH) |
|---|---|---|---|---|---|---|---|
| 2.0 | $3/4 \to 0/4$ | $+0.014$ | $+0.036 / +0.038$ | $+0.023$ | $+0.001$ | $+0.009 / -0.034$ | $(+0.009, -0.011)$ |
| 3.0 | $2/4 \to 1/4$ | $+0.004$ | $+0.008 / +0.011$ | $-0.002$ | $-0.015$ | $-0.006 / -0.023$ | $(-0.001, +0.022)$ |
| 4.0 | $4/4 \to 2/4$ | $+0.011$ | $-0.015 / -0.019$ | $-0.023$ | $-0.038$ | $-0.034 / -0.023$ | $(-0.008, +0.022)$ |
| 5.0 | $5/5 \to 0/5$ | $-0.008$ | $+0.049 / +0.042$ | $+0.038$ | $+0.031$ | $+0.046 / -0.018$ | $(+0.008, -0.031)$ |
| 6.0 | $2/4 \to 1/4$ | $+0.003$ | $-0.068 / -0.063$ | $+0.048$ | $+0.005$ | $+0.045 / +0.073$ | $(+0.024, -0.012)$ |
| 8.0 | $3/4 \to 0/4$ | $+0.010$ | $-0.000 / -0.004$ | $+0.026$ | $+0.016$ | $+0.016 / +0.016$ | $(+0.019, -0.004)$ |
| 10.0 | $2/5 \to 1/5$ | $+0.042$ | $+0.006 / -0.000$ | $+0.034$ | $+0.022$ | $-0.009 / +0.016$ | $(-0.012, -0.003)$ |
| 14.0 | $4/4 \to 0/4$ | $-0.006$ | $-0.022 / +0.035$ | $+0.033$ | $+0.027$ | $+0.040 / +0.049$ | $(-0.014, -0.040)$ |
| 20.0 | $2/4 \to 0/4$ | $+0.059$ | $+0.051 / +0.060$ | $+0.057$ | $+0.101$ | $-0.002 / +0.050$ | $(+0.007, -0.001)$ |

This audit demonstrates why single-seed, single-estimator bounds based on OLS fit scatter were not robust:
1. Refitting the original logs with $\hat\sigma_{\rm dir}$ yields $\Delta q_\sigma = +0.036, +0.049, -0.068$ at $\hat\varphi=2,5,6$, exceeding the earlier `0.014` figure by up to $5\times$.
2. Continuing the 48 unconverged runs moves single-seed $\Delta q_\sigma$ by up to $+0.046$ ($\hat\sigma_{\rm MR}$, $\hat\varphi=5$) and $+0.073$ ($\hat\sigma_{\rm dir}$, $\hat\varphi=6$), including pure same-seed relaxation drifts (`iter0 -> final` at fixed `seed=12345`) of $-0.040$ (SH $\hat\varphi=14$) and $-0.031$ (SH $\hat\varphi=5$).
3. Point-by-point Stein's-lemma consistency $z=(\hat\sigma_{\rm dir}-\hat\sigma_{\rm MR})/\mathrm{SE}(\hat\sigma_{\rm dir})$ tightens upon continuation from $\mathrm{std}(z)=1.129$ ($\mathrm{frac}(|z|>2)=7.6\%$) to $\mathrm{std}(z)=0.890$ ($\mathrm{frac}(|z|>2)=5.1\%$), and on the strictly independent per-point-seed sweep `indep5` gives $\mathrm{mean}(z)=+0.184$, $\mathrm{std}(z)=0.901$, $\max|z|=2.08$, $\mathrm{frac}(|z|>2)=3.8\%$, confirming the sum rule with zero systematic bias. (On the three fixed-seed sweeps `161803`, `271828`, `314159`, reusing one seed across all $(\hat\varphi,v_0)$ correlates the sample mean $\overline{\tilde g}$ across $v_0$—e.g. $z_{\tilde g}=-M^{1/2}\overline{\tilde g}=+2.87$ at $M=8000$ for `314159`—so we conservatively evaluate single-seed slope variance using the maximum of matched-seed and independent-across-$v_0$ propagation.)

#### Table 4.2b: 5-Realization Ensemble ($M_{\rm eff}=40\text{k}\text{–}50\text{k}$) Master Exponent and Error-Budget Table

For each density over its shared $v_0$ range, we average all $K=5$ independent realizations (`continued` + `161803`, `271828`, `314159`, `indep5`) before fitting $\hat\sigma_{\rm MR}(v_0)$ (OLS) and $\hat\sigma_{\rm dir}(v_0)$ (OLS and MC-weighted WLS). We compute:
- `se_fit`: OLS fit-scatter SE on $\Delta q_\sigma$ (for both MR and dir),
- `sd1_seed`: conservative single-run ($M=8\text{k}\text{–}10\text{k}$) seed-to-seed SD of $\Delta q_\sigma$, taking $\max(\mathrm{SD}_{\rm matched}, \mathrm{SD}_{{\rm indep-}v_0})$ per mode and combining RF and SH in quadrature; `se_sd_mn` $= \mathrm{sd1\_seed}/\sqrt{5}$,
- `se_mc_D`: direct MC SE of $\hat\sigma_{\rm dir}$ propagated to the 5-seed OLS slope difference,
- `res_cv`: maximum shift in $\Delta q_\sigma$ when replacing remaining `conv=0` runs by their tail-20 means or restricting strictly to `conv=1` runs,
- $\sigma_{\rm tot} = \sqrt{\max(\mathrm{se\_fit}_{\rm MR},\mathrm{se\_fit}_{\rm dir})^2 + \max(\mathrm{se\_sd\_mn}_{\rm MR},\mathrm{se\_sd\_mn}_{\rm dir},\mathrm{se\_mc\_D})^2 + \Delta_{\rm est}^2 + \mathrm{res\_cv}^2}$, where $\Delta_{\rm est} = \max(|\Delta q_{\rm MR}-\Delta q_{\rm dir}|,|\Delta q_{\rm MR}-\Delta q_{\rm WLS}|,|\Delta q_{\rm dir}-\Delta q_{\rm WLS}|)$.

| $\hat\varphi$ | Shared $v_0$ ($n$) | $q_{\rm MR}$ (RF / SH) | $\Delta q_{\rm MR}$ | $q_{\rm dir}$ (RF / SH) | $\Delta q_{\rm dir}$ (OLS/WLS) | `se_fit` (M/D) | `se_sd_mn` (M/D) | `sd1_seed` (M/D) | `res_cv` | $\Delta q_{\rm mid}\pm\sigma_{\rm tot}$ | $\Delta q_p\pm\sigma_{p,\rm tot}$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2.0 | $0.003\text{–}0.1$ (4) | $0.900 / 0.889$ | $+0.011$ | $0.900 / 0.894$ | $+0.006/+0.007$ | $0.044/0.043$ | $0.007/0.009$ | $0.016/0.020$ | $0.002$ | $+0.008\pm 0.045$ | $-0.008\pm 0.033$ |
| 3.0 | $0.003\text{–}0.1$ (4) | $0.793 / 0.792$ | $+0.001$ | $0.792 / 0.795$ | $-0.002/-0.002$ | $0.056/0.055$ | $0.005/0.009$ | $0.011/0.020$ | $0.003$ | $-0.001\pm 0.056$ | $-0.017\pm 0.051$ |
| 4.0 | $0.003\text{–}0.1$ (4) | $0.641 / 0.644$ | $-0.003$ | $0.639 / 0.652$ | $-0.013/-0.013$ | $0.033/0.030$ | $0.009/0.011$ | $0.019/0.025$ | $0.003$ | $-0.008\pm 0.036$ | $-0.013\pm 0.030$ |
| 5.0 | $0.001\text{–}0.1$ (5) | $0.529 / 0.518$ | $+0.011$ | $0.525 / 0.518$ | $+0.007/+0.006$ | $0.013/0.014$ | $0.008/0.009$ | $0.019/0.021$ | $0.007$ | $+0.009\pm 0.019$ | $-0.001\pm 0.013$ |
| 6.0 | $0.003\text{–}0.1$ (4) | $0.421 / 0.405$ | $+0.015$ | $0.418 / 0.403$ | $+0.015/+0.017$ | $0.007/0.009$ | $0.012/0.014$ | $0.028/0.031$ | $0.003$ | $+0.015\pm 0.017$ | $+0.010\pm 0.009$ |
| 8.0 | $0.003\text{–}0.1$ (4) | $0.340 / 0.322$ | $+0.018$ | $0.333 / 0.321$ | $+0.012/+0.014$ | $0.010/0.010$ | $0.013/0.014$ | $0.028/0.032$ | $0.003$ | $+0.015\pm 0.020$ | $+0.006\pm 0.019$ |
| 10.0 | $0.001\text{–}0.1$ (5) | $0.275 / 0.260$ | $+0.015$ | $0.271 / 0.262$ | $+0.010/+0.004$ | $0.015/0.013$ | $0.018/0.020$ | $0.039/0.044$ | $0.008$ | $+0.013\pm 0.028$ | $+0.003\pm 0.015$ |
| 14.0 | $0.003\text{–}0.1$ (4) | $0.246 / 0.236$ | $+0.010$ | $0.238 / 0.219$ | $+0.019/+0.023$ | $0.021/0.012$ | $0.017/0.021$ | $0.038/0.046$ | $0.001$ | $+0.015\pm 0.033$ | $+0.007\pm 0.013$ |
| 20.0 | $0.003\text{–}0.1$ (4) | $0.240 / 0.240$ | $+0.001$ | $0.232 / 0.206$ | $+0.026/+0.027$ | $0.014/0.014$ | $0.031/0.033$ | $0.069/0.073$ | $0.018$ | $+0.013\pm 0.048$ | $+0.006\pm 0.009$ |

Key takeaways from Table 4.2b (and cross-checks in `uncertainty_summary.txt`):
- **Estimator agreement:** Across $\hat\varphi=2\text{–}14$, $|\Delta q_{\rm MR}-\Delta q_{\rm dir}|\le 0.010$ on the 5-seed averages; at $\hat\varphi=20$, $\Delta q_{\rm MR}=+0.001$ vs $\Delta q_{\rm dir}=+0.026$ (difference $0.025$, fully folded into $\sigma_{\rm tot}=0.048$).
- **Conservative error bars vs single-run spread:** For $\hat\varphi\le 8$, fit curvature over $v_0\in[0.003,0.1]$ dominates at $\hat\varphi=2\text{–}4$ ($\sigma_{\rm tot}=0.036\text{–}0.056$), while seed/MC error dominates at $\hat\varphi=6\text{–}20$ ($\sigma_{\rm tot}=0.017\text{–}0.048$, with single-seed $\mathrm{sd1\_seed}$ reaching $0.028\text{–}0.073$; across all $5\times 5=25$ independent RF$\times$SH single-seed pairs, $\Delta q_\sigma$ spans up to $[-0.040,+0.069]$ for $\hat\varphi\le 8$ and $[-0.113,+0.139]$ at $\hat\varphi=20$).
- **Consistency check on 4 purely fresh sweeps (`161803`, `271828`, `314159`, `indep5`, excluding `continued`):** Yields $\Delta q_{\rm MR}\in[-0.015,+0.016]$ and $\Delta q_{\rm dir}\in[-0.007,+0.018]$ across all 9 densities, confirming that the 5-seed result does not depend on the original logs.
- **Jamming location ($\hat\varphi_J^{\rm dyn}\approx 5.5\text{–}6.2$) unchanged:** Local low-$v_0$ slopes steepen toward Newtonian $1$ at $\hat\varphi=2,3,4$ ($c=0.868<1$ at $\hat\varphi=4, v_0=0.001$; local RF slope $0.982$ at $0.001\to 0.003$), stay intermediate near $0.4\text{–}0.5$ at $\hat\varphi=5,6$ ($p_0$ HB barely differs from zero at $\hat\varphi=6$, $\Delta\mathrm{AIC}=+0.3$), and strongly prefer a finite jammed pressure $p_0>0$ for $\hat\varphi=8,10,14,20$ ($\Delta\mathrm{AIC}=-8.0$ to $-29.4$ on converged curves in `analysis_summary.txt`).

#### Table 4.2c: $\hat\varphi=20.0$ RF Extended Slow-Driving Table ($v_0=0.1\to 3\times 10^{-4}$, 5-Seed Mean and SD)

| $v_0$ | $c$ (SD) | $p$ (SD) | $e$ (SD) | $\hat\sigma_{\rm MR}$ (SD) | $\hat\sigma_{\rm dir}$ (SD) | $\tilde D=D_{\rm na}/v_0$ (SD) | $\hat\zeta_{\rm eff}$ (SD) | $\hat\sigma_{\rm MR}\tilde D$ |
|---|---|---|---|---|---|---|---|---|
| 0.1 | 8.411 (0.046) | 4.366 (0.042) | 2.013 (0.041) | 0.8790 (0.0239) | 0.9076 (0.0851) | 1.400 (0.028) | 9.79 (0.25) | 1.23 |
| 0.03 | 8.260 (0.058) | 3.990 (0.043) | 1.708 (0.037) | 0.6268 (0.0353) | 0.6811 (0.0640) | 1.902 (0.109) | 21.92 (1.17) | 1.19 |
| 0.01 | 8.188 (0.092) | 3.782 (0.027) | 1.543 (0.029) | 0.4800 (0.0447) | 0.5485 (0.0724) | 2.398 (0.212) | 49.00 (4.51) | 1.15 |
| 0.003 | 8.148 (0.071) | 3.614 (0.016) | 1.417 (0.017) | 0.3788 (0.0611) | 0.3972 (0.0727) | 2.932 (0.446) | 127.52 (20.63) | 1.11 |
| 0.001 | 8.068 (0.071) | 3.521 (0.032) | 1.361 (0.019) | 0.2885 (0.0372) | 0.3639 (0.0448) | 3.540 (0.506) | 289.97 (38.14) | 1.02 |
| 0.0003 | 8.072 (0.066) | 3.456 (0.027) | 1.312 (0.021) | 0.2505 (0.0640) | 0.3010 (0.0720) | 4.168 (1.110) | 841.30 (218.41) | 1.04 |

### 4.3 Figures
- `figs/fig1_flow_curves.png`: 5-seed averaged log-log flow curves $\hat\sigma_{\rm MR}(v_0)$ and drive-scale-matched ratio $\hat\sigma_{\rm RF}/\hat\sigma_{\rm SH}$ (with $\pm 1\text{ SE}$ error bars) across $\hat\varphi=2\text{–}20$.
- `figs/fig2_pressure_coord_diff.png`: 5-seed averaged $p_{\rm SH}/p_{\rm RF}$ (dilute $\sqrt{2/\pi}$ to dense $\approx 1$), $c(v_0)$ relative to isostatic $c=1$, and $\tilde D(v_0)$.
- `figs/fig3_kernel_scaling_phi10.png`: RF $\hat\varphi=10$ kernels showing intermediate $\hat\chi(\tau)\sim\tau^{-0.30}$, $\mathcal M_C(\tau)/\mathcal M_C(0)$ scaling near $\tau v_0^{2/3}$, and ballistic-to-diffusive $\Delta_{\rm na}(\tau)$ crossover.
- `figs/fig4_exponents_uncertainty.png`: Direct visual comparison of $\Delta q_\sigma = q_\sigma^{\rm RF}-q_\sigma^{\rm SH}$ across all 9 densities for original vs continued runs (`sig_MR` vs `sig_dir`) and the 5-realization ensemble with combined $\pm\sigma_{\rm tot}$ error bars and single-seed $\pm\mathrm{SD}_1$ band.

---

## 5. Limitations and Weakest Step

1. **High-density $v_0\to 0$ asymptotics ($\sigma_Y>0$ vs zero-yield-stress flow):** Reaching $v_0=3\times 10^{-4}$ at $\hat\varphi=20$ (single-timescale TTI ansatz) does not yet separate a small yield stress $\sigma_Y(\hat\varphi=20)\lesssim 0.20$ ($\mu_Y=\sigma_Y/p_0\lesssim 0.06$) from a vanishing power law $\hat\sigma\sim v_0^{0.24}$. We therefore report effective exponents over the tested $v_0$ decades rather than claiming exact asymptotic Herschel–Bulkley $n$ or $\sigma_Y=0$.
2. **Sample-size noise, residual NNLS active-set chatter, and `PB_hi` cancellation at $v_0\le 0.003$:**
   - In the original `block1–3.log` (`maxiter=45–50`), $48/82$ runs had `conv=0` ($14/26$ `block1`, $29/48$ `block2`, $5/8$ `block3`). Continuing all 48 runs (`maxiter=150`) converged $43/48$ to `conv=1` ($77/82$ overall), and 4 fresh sweeps (`maxiter=110–120`) converged $65/79$, $67/79$, $55/79$, and $61/79$ points. The remaining `conv=0` runs exhibit small stationary NNLS active-set chatter (median tail-20 CV $0.87\%$ in $\hat\sigma_{\rm MR}$, $0.55\%$ in $\hat\sigma_{\rm dir}$; residual exponent sensitivity $\le 0.018$).
   - Finite-$M$ sampling plus self-consistent bath feedback yields single-run ($M=8\text{k}\text{–}10\text{k}$) seed-to-seed SDs on $\Delta q_\sigma$ of $0.011\text{–}0.032$ ($\hat\varphi\le 8$) and $0.038\text{–}0.073$ ($\hat\varphi=10\text{–}20$). Even after 5-seed averaging ($M_{\rm eff}=40\text{k}\text{–}50\text{k}$), combined uncertainties $\sigma_{\rm tot}=0.017\text{–}0.056$ (and $\pm 20\text{–}34\%$ basis/resolution sensitivity in $\hat\sigma_{\rm MR}$ and $\tilde D$ at $\hat\varphi=20, v_0\le 0.001$) prevent proving whether $\Delta q_\sigma=0$ strictly or whether $\hat\sigma_{\rm RF}/\hat\sigma_{\rm SH}\to 1$ vs a constant $\approx 1.05\text{–}1.16$.
   - At high $\hat\varphi$ and small $v_0$, $O(\mathcal M_C(0)/v_0)$ cancellation drives large variance and occasional bias in $\hat\sigma_{\rm PB}$ relative to $\hat\sigma_{\rm MR}$.
3. **Single-timescale TTI / non-aging assumption:** Our steady-state DMFT assumes a single stationary correlation/response decay to zero (`chi_end_f <= 0.011`, `mc_end_f <= 0.009`). It does not include marginal-stability/full-RSB two-timescale aging or finite-$d$ spatial cooperativity (e.g. shear banding or vortices in `arXiv:2611.17777`).

---

## 6. Files and Exact Reproduction Command

Package contents:
- Solvers: `dmft_steady_v2.c`, `dmft_fast_v2.c` (with bit-exact CRN OU(3) mode trajectory memoization), `dmft_finite_t.c`
- Scripts: `qs_compare.py`, `test_units.py`, `analyze.py`, `analyze_uncertainty.py`, `make_figs.py`, `reproduce.sh`
- Data (`data_v2/`): original `block1.log`, `block2.log`, `block3.log`, continuation logs `continued.log`, `continued_drift.log`, 4-fresh-sweep logs `seeds.log`, `seeds_tail.log`, validation/convergence logs `conv.log`, `validation.log`, `dilute_exact.log`, `qs_compare.log`, `unit_tests.log`, verified summaries `analysis_summary.txt`, `uncertainty_summary.txt`, `exponents_table.log`, and kernel `.dat` files
- Figures (`figs/`): `fig1_flow_curves.png`, `fig2_pressure_coord_diff.png`, `fig3_kernel_scaling_phi10.png`, `fig4_exponents_uncertainty.png`

Exact single-threaded reproduction command (run from the submission directory; compiles all 3 C solvers, runs unit tests, `qs_compare.py`, dilute spot-check, verifies `analysis_summary.txt` and `uncertainty_summary.txt` byte-identically, and regenerates `figs/`):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 bash reproduce.sh
```

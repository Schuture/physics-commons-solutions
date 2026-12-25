# Front profiles of Lévy-type kick models for the ballistic spin signal in irrational easy-plane XXZ chains (PC-014066)

**Summary (partial result).** The question is which scaling profile the ballistic spin front of the irrational easy-plane XXZ chain has: 4/3-stable Lévy, Gaussian, or another. This work does not decide it. It gives

1. the high-temperature thermodynamic Bethe ansatz (TBA) input for the golden-ratio anisotropy: a uniform Euler box and a dressed scattering kernel that decays exponentially and changes sign;
2. the profiles that follow from two assumed kinetic models of independent kicks: instantaneous kicks (**Process I**, 4/3-stable with log-periodic modulation) and kicks of finite duration (**Process II**, finite variance and light tails);
3. a bound, for irrationals with irrationality measure above 14 and under the assumption $\mathcal{D}_{\lambda_\infty} \le (1-\Delta_\infty^2)/12$, showing that the exponent 4/3 cannot hold for every irrational.

All profiles below are model output, not results derived for the lattice chain. "Exact" refers to the solution of the stated model. The simulations stop at $t = 16$, before the regime of interest, and do not test the models.

---

## 0. Related Work

1. Agrawal, Gopalakrishnan, Vasseur, Ware, *Anomalous low-frequency conductivity in easy-plane XXZ spin chains*, Phys. Rev. B **101**, 224415 (2020), `arXiv:1909.05263`. Predicts the Lévy-flight picture with parameter 4/3 and leaves the comparison of the spin structure factor with Lévy scaling forms to future work. It already contains the collision time growing as $q^4$, the largest kick $q \sim t^{1/4}$ and the variance $\sim t^{3/2}$, which are the ingredients of Process II, and the restriction to irrationals far from rationals.
2. Bulchandani, Gopalakrishnan, Ilievski, *Superdiffusion in spin chains*, J. Stat. Mech. (2021) 084001, `arXiv:2103.01976`. States that the Lévy-flight prediction has not been confirmed at the level of scaling functions.
3. Gopalakrishnan, Vasseur, *Anomalous transport from hot quasiparticles in interacting spin chains*, Rep. Prog. Phys. **86**, 036502 (2023), `arXiv:2208.11133`. Review.
4. Shinya Ae, *Infinite temperature spin dc conductivity of the spin-1/2 XXZ chain*, `arXiv:2310.04790`. High-temperature dc conductivity for rational and irrational anisotropy; no structure factor.

---

## 1. Infinite-Temperature Takahashi–Suzuki TBA and Dressed Kernel

We study $H = \sum_j (S^x_j S^x_{j+1} + S^y_j S^y_{j+1} + \Delta S^z_j S^z_{j+1})$ ($J=1$) with $\Delta = \cos\theta$, $\theta = \pi\lambda$, at $\beta = 0$ and zero magnetization $h = 0$.

### 1.1 Golden-Ratio Parameters and Exact Algebraic Solution

Set $\varphi = (1 + \sqrt{5})/2 = 1.618033988750$ and consider the golden-ratio anisotropy
$$\lambda_\infty = \frac{1}{\varphi^2} = 0.381966011250, \qquad \theta = \frac{\pi}{\varphi^2} = 1.199981614864, \qquad \Delta_\infty = \cos\theta = 0.362374890080,$$
$$v_0 = \sin\theta = 0.932032423813, \qquad \mathcal{D}_\infty = \frac{1-\Delta_\infty^2}{12} = \frac{v_0^2}{12} = 0.072390369920, \qquad \chi = \frac{1}{4}.$$

The continued-fraction approximants are $\lambda_n = F_{n-1}/F_{n+1}$ ($1/\lambda_n = [2; \underbrace{1,\dots,1}_{n-2}, 2]$, $m_\alpha = n$ string species, denominator $y_\alpha = q_n = F_{n+1}$, string lengths $n_j = F_j$ for $j \le n-2$, $n_{n-1} = F_n$, $n_n = F_{n-1}$). At $\beta = 0, h = 0$, the Takahashi–Suzuki (TS) algebraic solution is
$$\eta_j = \left(\frac{\tilde{n}_{j+1}}{y_r}\right)^2 - 1 \quad (j \le m_\alpha - 2), \qquad \eta_{m_\alpha - 1} = \eta_{m_\alpha}^{-1} = \frac{y_\alpha}{y_{\alpha-1}} - 1 = \frac{y_\alpha - y_{\alpha-1}}{y_{\alpha-1}},$$
with Fermi factors $\vartheta_j = (1+\eta_j)^{-1}$ (and particle occupation $\mathrm{occ}_{m_\alpha} = 1 - \vartheta_{m_\alpha} = \vartheta_{m_\alpha-1}$). In the golden-ratio bulk ($1 \ll j \ll n$), $\vartheta_j \to \varphi^{-2} = 0.381966011250$ and $1 - \vartheta_j \to \varphi^{-1} = 0.618033988750$; the string signs satisfy $\sigma_j = (-1)^{j-1}$ for $j \le n-1$ and $\sigma_n = -\sigma_{n-1}$.

The dressed magnetizations are $m_j^{\rm dr} = 0$ for $j \le m_\alpha - 2$ and $m_{m_\alpha-1}^{\rm dr} = m_{m_\alpha}^{\rm dr} = y_\alpha$ (spin-$S^z$ charge $y_\alpha/2$). In `reproduce_pc014066.py`, the Fourier-space TBA matrix solver satisfies Takahashi's algebraic system to `< 1e-10` and the bare dressing integral equation $(1 + T^T \sigma \vartheta) T^{\rm dr}_{\cdot, m_\alpha-1} = T_{\cdot, m_\alpha-1}$ to residual **`5.55e-17`** (`nu=[2,1,1,1,2], w=0.3`).

### 1.2 Exact Closed-Form Charged Densities, Velocities, and Euler Structure Factor

The two charged species ($k = n-1, n$) have exact closed-form state density and effective velocity:
$$\rho_{n-1}^{\rm s}(u) = \rho_n^{\rm s}(u) = \frac{y_\alpha}{2 n_{n-1} n_n} \frac{\theta}{2\pi} \frac{\sin(\pi/y_\alpha)}{\cosh(\theta u) + \cos(\pi/y_\alpha)} \xrightarrow{n\to\infty} \frac{c_{ma}}{2 y_\alpha^2} \operatorname{sech}^2\!\left(\frac{\theta u}{2}\right),$$
$$v_{n-1}(u) = v_n(u) = v_0 \frac{\sinh(\theta u)}{\cosh(\theta u) + \cos(\pi/y_\alpha)} \xrightarrow{n\to\infty} v_0 \tanh\!\left(\frac{\theta u}{2}\right),$$
with $c_{ma} = \theta\varphi^3/4$. Numerically, $\max_u |\rho_{m_\alpha}^{\rm s}(u) - \text{exact}| \le 2.1 \times 10^{-16}$ across all tested $\lambda = 1/\ell$ and Fibonacci approximants (`ghd_results.json`), the susceptibility integrates to $\chi = 0.250000000$, the Drude weight matches $\mathcal{D}_{\lambda_n}$ to $\le 6.4 \times 10^{-10}$, and the entropy matches $\ln 2$ to $\le 1.7 \times 10^{-9}$.

Because $dv = \frac{\theta v_0}{2} \operatorname{sech}^2(\theta u/2)\,du$, the rapidity Jacobian cancels $\operatorname{sech}^2(\theta u/2)$ identically. For **any irrational $\lambda_\infty$**, the Euler-scale dynamic spin structure factor is a **uniform flat box**:
$$S^{\rm Euler}(x, t) = \frac{1}{8 v_0 t}\,\mathbf{1}_{|x| < v_0 t} \qquad \left(\frac{\mathrm{rms}}{t} = \frac{v_0}{\sqrt{3}} = 0.53811,\quad \text{kurtosis} = \frac{9}{5} = 1.8000\right),$$
contrasting with free fermions ($\Delta = 0$: arcsine $\frac{1}{4\pi\sqrt{t^2-x^2}}$, integrating to $\chi = 1/4$, $\mathrm{rms}/t = 1/\sqrt{2} = 0.70711$, kurtosis $= 1.5$) and small-denominator rationals (e.g. $q=3$ has $P_3(v) \propto \frac{\cosh(\theta u)+1/2}{1+\frac{1}{2}\cosh(\theta u)}$, a factor-of-2 pile-up at $v = \pm v_0$).

### 1.3 Neutral Strings and the Dressed Scattering Kernel $F(\xi)$

For bulk neutral strings ($1 \ll j$ and $1 \ll n-j$, $F_j \simeq \varphi^j/\sqrt{5}$):
- State density: $\rho_j^{\rm s}(u) \simeq \frac{c_\rho}{2 F_j^2} \operatorname{sech}^2(\theta u/2)$ with $c_\rho = \theta/(2\varphi^2)$, so $c_\rho/c_{ma} = 2/\varphi^5 = 0.180340$.
- Velocity splitting: $v_j(u) - v_n(u) = \mathcal{O}(F_j^{-2})$ (not $F_j^{-1}$).
- Dressed scattering kernel: solving the Fibonacci bulk recurrence at $s = w/F_j$ ($s=0$ yields $r^2 - \sqrt{5}r - 1 = 0 \implies r = \varphi^2, -\varphi^{-2}$) gives the self-similar scaling form
$$T^{\rm dr}_{j, n-1}(u) = -T^{\rm dr}_{j, n}(u) \simeq (-1)^{\alpha+1}\frac{F_j^3}{y_\alpha^2}\,F(F_j u),$$
where $\operatorname{sgn}(T^{\rm dr}_{j,n-1}(0)) = (-1)^{\alpha+1}$ is constant across $j \le n-2$ (`-1` for even $\alpha$, `+1` for odd $\alpha$; verified for $\alpha = 5,\dots,10$ in `extras_results.json`). Crucially, whereas Eq. (10) of the supplement of `arXiv:1909.05263` approximates a dominant **bare** kernel contribution by a Lorentzian (which has a $u^{-2}$ tail and a $|s|$ cusp in Fourier space), the exact **dressed** kernel $\hat{F}(s)$ is smooth at $s=0$ (no $|s|$ cusp): $(\hat{F}(s)-\hat{F}(0))/s^2 = -2.0994$ at $s=0.0286$ and $-2.0991$ at $s=0.0571$. Consequently, **$F(\xi)$ decays exponentially and oscillates/changes sign** (it is not a Lorentzian):

| Quantity | Value (`ma=18, q=4181, j=10`) |
|---|---|
| $\hat{F}(0)$ | `9.679240` (exact $\varphi^7/3 = 9.678147$) |
| $F(0), F(1), F(2), F(3), F(3.5), F(4), F(5), F(6)$ | `6.4753, 1.5772, 0.1163, +6.72e-4, -2.96e-3, -2.31e-3, -4.50e-4, +1.02e-4` |
| First three zeros of $F(\xi)$ | `3.0403, 5.6270, 9.4933` |
| Moments $\int |F|\,d\xi$, $\int |\xi| F^2\,d\xi$, $\int |\xi| |F|^{4/3}\,d\xi$ | `9.694090, 13.933206, 6.507316` |
| Exact dimensionless duty cycle $\vartheta_\infty (c_\rho/c_{ma}) \hat{F}(0)$ | $\frac{1}{\varphi^2}\cdot\frac{2}{\varphi^5}\cdot\frac{\varphi^7}{3} = \mathbf{2/3}$ (with $|F|$: `0.66769`) |

*(Note: for $j = n-2$, $F_{n-2}^3/y_\alpha^2 = \varphi^{-9} y_\alpha \sim q$ since $F_{n-2}/F_{n+1} \to \varphi^{-3}$, matching the height $q$ and width $1/q$ scaling of the supplement of `arXiv:1909.05263` Eq. (9); for $j=1$, it is $\mathcal{O}(q^{-2})$ with $\mathcal{O}(1)$ width.)*

### 1.4 Exact $\sigma_{\rm dc}$ Cross-Check vs `1909.05263`

Using $\sigma_{\rm dc} = \frac{1}{2} L_{qq}$, our exact TBA values reproduce the supplement of `arXiv:1909.05263` Figs. 2(b) and 3(b) (e.g. $n=4, \sigma_{\rm dc} = 0.19$; $n=5, \sigma_{\rm dc} = 0.44$):
- $\lambda = 1/\ell$ ($\ell = 3,\dots,8$): $\sigma_{\rm dc} = 0.068018, 0.139867, 0.213405, 0.281768, 0.341313, 0.389925$.
- Fibonacci $\lambda_n = F_{n-1}/F_{n+1}$ ($n = 4,\dots,10$, $q = 5, 8, 13, 21, 34, 55, 89$):
  - $\sigma_{\rm dc} = 0.189903, 0.440932, 1.082332, 2.695024, 6.898656, 17.770896, 46.107770$,
  - $\sigma_{\rm dc}/q^2 = 0.007596, 0.006890, 0.006404, 0.006111, 0.005968, 0.005875, 0.005821$.
  At $n=10$ ($q=89$), charged–charged self-scattering $(n-1,n)$ contributes $1.68488/89^2 = 2.127\times 10^{-4}$ ($\approx 3.65\%$ of total); the bulk neutral asymptotic estimate is $\frac{1}{2}[\vartheta_\infty(1-\vartheta_\infty)]^2 (2/\varphi^5) v_0 \int |\xi| F^2 d\xi = 0.065256\cdot\varphi^{-5} = 0.005884$ (before the finite-$n$ edge reduction at $j=n-2$).

---

## 2. Process I: Scaling Form of the Instantaneous-Kick Model

This section assumes independent, instantaneous kicks. That assumption is not derived for the chain, and it is in tension with the conductivity $\sim\omega^{-1/2}$ (Section 4.1).

A charged quasiparticle ($k \in \{n-1, n\}$) at rapidity $u_1$ (velocity $v = v_0 \tanh(\theta u_1/2)$, setting $s(u_1) = \cosh^2(\theta u_1/2) = (1 - v^2/v_0^2)^{-1}$) colliding with neutral species $j$ at $u_2 = u_1 + \xi/F_j$ experiences:
- Differential collision rate ($dR_j$ over $\xi \in \mathbb{R}$):
  $$dR_j(u_1, \xi) = \rho_j^{\rm s}(u_1)\,|v'(u_1)|\,\frac{|\xi|}{F_j^2}\,d\xi = R_0\,s^{-2} F_j^{-4} |\xi|\,d\xi, \qquad R_0 = \frac{c_\rho \theta v_0}{4}.$$
- Dressed displacement jump (with i.i.d. Bernoulli occupation $\eta_j \in \{0,1\}$, $\mathbb{P}(\eta_j = 1) = \vartheta_\infty = \varphi^{-2}$, and $\sigma_j = (-1)^{j-1}$):
  $$\Delta x_{k\leftarrow j}(u_1, \xi) = \pm \sigma_j (\eta_j - \vartheta_\infty)\,x_0\,s\,F_j^3\,F(\xi), \qquad x_0 = \frac{2}{c_{ma}},$$
  (with opposite overall signs for $k = n-1$ and $k = n$).

### 2.1 Compound-Poisson Characteristic Exponent, $\alpha = 4/3$, Skewness, and Exact $h=0$ Symmetry

In **Process I** (**Model A**: 2-outcome compound Poisson, preserving exact 2nd/3rd cumulants and infinite divisibility), collisions are modeled as instantaneous independent kicks over time $t$. Note that for Fibonacci approximants with even $\alpha$ (e.g. $\alpha = 6, 8, 10$), $\operatorname{sgn}(T^{\rm dr}_{j,n-1}(0)) = -1$ for all $j \le n-2$, so the displacement sign factor is $-\sigma_j \operatorname{sgn}(T^{\rm dr}_{j,k}(0)) = s_k \sigma_j$ with $s_{n-1} = +1$, $s_n = -1$ and fixed string parity $\sigma_j = (-1)^{j-1}$ (for odd $\alpha$, $\operatorname{sgn}(T^{\rm dr}_{j,n-1}(0)) = +1$, swapping labels $n-1 \leftrightarrow n$; verified for $\alpha = 5,\dots,10$ in `extras_results.json`). Writing $\psi_{{\rm I},k}(\tilde{k}/t^{3/4}, t) = \ln \mathbb{E}[e^{i \tilde{k} \delta x / t^{3/4}}]$ gives
$$\psi_{{\rm I},k}(k, t) = t \sum_{j=1}^\infty R_0 s^{-2} F_j^{-4} \Bigl[\Phi_{\rm re}\!\bigl(k x_0 s F_j^3\bigr) + i\,s_k \sigma_j\,\Phi_{\rm im}\!\bigl(k x_0 s F_j^3\bigr)\Bigr],$$
$$\Phi_{\rm re}(S) = 2\int_0^\infty \xi \Bigl[\vartheta_\infty\bigl(\cos(S(1-\vartheta_\infty)F(\xi)) - 1\bigr) + (1-\vartheta_\infty)\bigl(\cos(S\vartheta_\infty F(\xi)) - 1\bigr)\Bigr]\,d\xi,$$
$$\Phi_{\rm im}(S) = 2\int_0^\infty \xi \Bigl[\vartheta_\infty \sin(S(1-\vartheta_\infty)F(\xi)) - (1-\vartheta_\infty)\sin(S\vartheta_\infty F(\xi))\Bigr]\,d\xi.$$
Because $F_j \simeq \varphi^j/\sqrt{5}$, shifting $t \to \varphi^4 t$ and $k \to \varphi^{-3} k$ leaves $\operatorname{Re}\psi_{{\rm I},k}$ asymptotically invariant while **negating** $\operatorname{Im}\psi_{{\rm I},k}$ (since $\sigma_{j+1} = -\sigma_j$):
$$\operatorname{Re}\psi_{{\rm I},k}\!\left(\frac{\tilde{k}}{t^{3/4}}, t\right) \xrightarrow{t\to\infty} -\gamma(v)\,|\tilde{k}|^{4/3}\,\frac{\Psi(\tau)}{c_0}, \qquad \tau = \frac{\ln(t^{3/4} |\tilde{k}| x_0 s)}{3\ln\varphi} \bmod 1,$$
where $\Psi(\tau)$ is strictly 1-periodic in $\tau$ (exact **discrete scale invariance, DSI**, period $4\ln\varphi = 1.924847$ in $\ln t$ and $3\ln\varphi = 1.443635$ in $\ln|x|$), with mean $c_0 = \int_0^1 \Psi(\tau)\,d\tau$ matching the Mellin integral to `0.03%`.

**Exact skewness ($\mathcal{O}(1)$ anti-log-periodic per species, $\beta \equiv 0$ in $S(x,t)$ at $h=0$):** Because $\vartheta_\infty = \varphi^{-2} \ne 1/2$ makes $\mathbb{E}[(\eta_j - \vartheta_\infty)^3] = \vartheta_\infty(1-\vartheta_\infty)(1-2\vartheta_\infty) = +0.055728 \ne 0$, and $F(\xi)$ is even in $\xi$ while $\sigma_j = (-1)^{j-1}$ is *fixed per species $j$* (and $\operatorname{sgn}(T^{\rm dr}_{j,n-1}(0)) = -1$ is constant for $j \le n-2$), **each individual charged species $k=n-1$ carries an $\mathcal{O}(1)$ anti-log-periodic skewness** (half-period $4\ln\varphi$, full period $8\ln\varphi = 3.849695$ in $\ln t$, zero log-period mean $\bar\beta = 0$):
- In **Process I** (`extras_results.json`): $\operatorname{Im}\psi_{{\rm I},n-1}/(-\operatorname{Re}\psi_{\rm I}) \in [-0.07365, +0.07133]$, corresponding to $\beta_{\rm eff}(\tau) = \frac{1}{\sqrt{3}}\frac{\operatorname{Im}\psi}{-\operatorname{Re}\psi} \in [-0.04252, +0.04119]$ (since $-\tan(2\pi/3) = +\sqrt{3}$). At $t = 10^6$, this yields a pronounced mirror asymmetry on a single species: $P_{{\rm I},n-1}(-2) = 0.01624$ vs. $P_{{\rm I},n-1}(+2) = 0.02814$ (`1.73x`), $P_{{\rm I},n-1}(-4) = 0.00437$ vs. $P_{{\rm I},n-1}(+4) = 0.00523$, and $P_{{\rm I},n}(w) = P_{{\rm I},n-1}(-w)$.
- In **Process II** (`extras_results.json`): the corresponding $\mathcal{O}(1)$ anti-log-periodic skewness on $k=n-1$ is $\kappa_3/\kappa_2^{3/2} = +0.005425\,(10^4),\, -0.003076\,(10^6),\, +0.003074\,(10^6\varphi^4),\, -0.007407\,(10^8)$, giving $P_{{\rm II},n-1}(-4) = 4.722\times 10^{-11}$ vs. $P_{{\rm II},n-1}(+4) = 8.254\times 10^{-11}$. *(Subleading $\mathcal{O}(t^{-1/4})$ rapidity-gradient skewness at $u_1 = 1.0$ also alternates in sign: `skew * t^{1/4} = -0.01157, -0.00733, +0.00732, +0.00654`.)*
- In the **full $h=0$ dynamic spin structure factor $S(x,t)$**, we average equally over $k=n-1$ and $k=n$, yielding, within the model, the characteristic function $\frac{1}{2}(e^{\psi_{n-1}} + e^{\psi_n}) = e^{\operatorname{Re}\psi}\cos(\operatorname{Im}\psi_{n-1})$. Thus $S(x,t)$ is **strictly even ($\beta_{\rm DSF} \equiv 0$)** at all times $t$. (Away from half filling, $h \ne 0$, $\vartheta_{n-1} \ne 1-\vartheta_n$ breaks this exact cancellation and produces genuine nonzero skewness in $S(x,t)$.) Furthermore, replacing the randomized-sign ("coin-flip") characteristic function $e^{\operatorname{Re}\psi}$ by the exact fixed-parity $e^{\operatorname{Re}\psi}\cos(\operatorname{Im}\psi_{n-1})$ changes $P_{\rm I}(w)$ at $t=10^6$ by at most **`1.133e-3`** (`P1_sym(0) = 0.72110` vs. `P1_coin(0) = 0.72223`; `P1_sym(2) = 0.02219` vs. `0.02234`) and $P_{\rm II}(w)$ by at most **`9.757e-7`** (`P2_sym(4) = 6.488e-11` vs. `6.338e-11`).

### 2.2 Exact Golden-Ratio Scale Constants and DSI Modulation

At $v = 0$ (with rapidity dependence $\gamma(v) = \gamma(0)(1 - v^2/v_0^2)^{2/3}$, $\sigma(v) = \sigma(0)(1 - v^2/v_0^2)^{1/2}$):
$$\gamma(0) = R_0 x_0^{4/3} c_0 = 0.29996026, \qquad \sigma(0) = \gamma(0)^{3/4} = 0.40531977, \qquad c_{\rm edge} = \sigma(0)\sqrt{\frac{2}{v_0}} = 0.59374132,$$
$$A_{\rm tail}(0) = \frac{\gamma(0)}{\Gamma(-4/3)} = 0.09845204 \quad (\Gamma(-4/3) = 3.04676536), \qquad C_+ = \frac{c_{\rm edge}^{4/3}}{\Gamma(-4/3)} 2^{-4/3} B\!\left(\frac{1}{2}, \frac{2}{3}\right) = 0.16816367.$$
The asymptotic **log-periodic scaling form** of the Process I model (at $h=0$) is
$$S_{\rm I}(x, t) \simeq \frac{1}{8 v_0 t} \int_{-v_0}^{v_0} \frac{dv}{\sigma(v) t^{3/4}}\,L_{4/3,0}^{\rm DSI}\!\left(\frac{x - vt}{\sigma(v) t^{3/4}};\,\tau_v\right),$$
where $L_{4/3,0}^{\rm DSI}$ has Fourier symbol $\exp(-|q|^{4/3}\Psi(\tau)/c_0)$:

| Irrational | Growth factor | Period in $\ln t$ | $\Psi(\tau)$ p2p | $|c_1|/c_0$ | $|c_2|/c_0$ |
|---|---|---|---|---|---|
| Golden $[2;1^\infty]$ | $\varphi = 1.618034$ | `1.924847` | **`2.7150%`** | `6.2402e-3` | `9.1645e-4` |
| Silver $[2;2^\infty]$ | $1+\sqrt{2} = 2.414214$ | `3.525494` | **`16.6629%`** | `4.1210e-2` | `4.9087e-3` |
| Bronze $[2;3^\infty]$ | $(3+\sqrt{13})/2 = 3.302776$ | `4.779053` | **`22.1874%`** | `5.3292e-2` | `1.1364e-2` |

Although $\Psi(\tau)$ varies by only `2.72%` for the golden ratio, exact Jacobian evaluation of the **single-jump asymptotic tail** $P_{\rm I}(\delta x, t) \sim t\,|\delta x|^{-7/3} A_{\rm tail}^{\rm DSI}(\ln|\delta x|/(3\ln\varphi))$ along the dominant positive lobe $[0, \xi_0)$ gives a **macroscopic `2.738x` sawtooth oscillation** (`min = 0.05461`, `max = 0.14951`, `mean = 0.09838` vs. full $A_{\rm tail}(0) = 0.09845$), driven by the two $\xi = 0$ Bernoulli step discontinuities separated by $\ln(\varphi)/(3\ln\varphi) = 1/3$ of a period (at $\tau = 0.2748$ with step height `0.07982`, and $\tau = 0.9414$ with step height `0.06799`). At interior extrema $F'(\xi_k) = 0$ ($\xi_k > 0$; first trough $\xi_1 \approx 3.56$, $F \approx -2.98\times 10^{-3}$), the Jacobian produces tiny **integrable $(\tau - \tau_k)^{-1/2}$ van Hove spikes**, so the literal pointwise $\sup/\inf$ diverges even though the macroscopic sawtooth ratio is `2.74x`.

---

## 3. Edge Integral Identity for an Ideal Superposition

The following is an integral identity for a superposition of rescaled copies of one symmetric profile. It is **not a result for the XXZ front**: at distance $t^{1/2}$ from the front the relevant string length is $\mathcal{O}(1)$, so the scaling profile is used outside its range, and the logarithmically enhanced bulk diffusion from light strings, which acts on the same scale, is left out.

The Euler profile is a sharp box on $[-v_0 t, v_0 t]$, and the model width vanishes as $\sigma(v) = \sigma(0)(1 - v^2/v_0^2)^{1/2} \simeq c\,(\delta v)^{1/2}$ ($\delta v = v_0 - |v|$). Convolving a symmetric profile $P(w) = P(-w)$ (normalized to unit scale $\sigma(v)$) with $S^{\rm Euler}(x,t)$ then gives an edge width $\sim t^{1/2}$, not $t^{3/4}$:
$$S(v_0 t + z t^{1/2}, t) \simeq \frac{1}{8 v_0 t}\,\mathcal{G}(z), \qquad \mathcal{G}(z) = \begin{cases} 1, & z \le 0,\\ 2\displaystyle\int_0^\infty P\!\left(\sqrt{y^2 + \frac{4z}{c^2}}\right)\,dy, & z > 0, \end{cases}$$
(substituting $\delta v\,t = \frac{1}{4} c^2 y^2 + z$ as $t \to \infty$ with $z = (x - v_0 t)/t^{1/2}$ fixed; the lower limit $v = -v_0$ introduces an $\mathcal{O}(t^{-1/3})$ mass-conservation correction inside $x < v_0 t$ for Process I). Consequences within this idealization:
- **Linear cusp at $z = 0^+$:** $\mathcal{G}'_{\rm I}(0^+) = -\frac{3\sqrt{\pi}}{4 c_{\rm edge}^2} = -3.7709$ (for $L_{4/3,0}$) vs. $\mathcal{G}'_{\rm III}(0^+) = -\frac{2}{c_{\rm II}^2} = -3.7825$ (for Gaussian matched to Process II's variance, $c_{\rm II} = 0.72715$).
- **Large-$z$ tail:** $\mathcal{G}_{\rm I}(z) \sim C_+ z^{-2/3}$ with $C_+ = 0.168164$ (verified by asymptotic quadrature: `z=100` gives `0.16774`, `z=1000` gives `0.16621` with `y_max=2000`), $\mathcal{G}_{\rm III}(z) = e^{-2z/c_{\rm II}^2}$ exact, and $\mathcal{G}_{\rm II}(z)$ super-exponential.
- **Range of validity:** at $x - v_0 t \sim t^{1/2}$, $\delta v \sim t^{-1/2}$ sets $s = \cosh^2(\theta u/2) \sim t^{1/2}$, so the characteristic neutral string index with $\tau_j(u) \sim s^2 F_j^4 \sim t$ is $F_j^* \sim \mathcal{O}(1)$ — the lattice cutoff $j \ge 1$ matters there and the identity does not describe the microscopic edge.

| $z$ | $\mathcal{G}_{\rm I}(z)$ | $\mathcal{G}_{\rm II}(z)$ | $\mathcal{G}_{\rm III}(z)$ (matched var) |
|---|---|---|---|
| `0.0` | `1.00000` | `1.00000` | `1.00000` |
| `0.2` | `0.54332` | `0.45762` | `0.46930` |
| `0.5` | `0.31655` | `0.15048` | `0.15088` |
| `1.0` | `0.19029` | `0.02661` | `0.02276` |
| `2.0` | `0.11090` | `1.138e-3` | `5.182e-4` |
| `4.0` | `0.06389` | `4.501e-6` | `2.686e-7` |
| `6.0` | `0.04598` | `3.356e-8` | `1.392e-10` |
| `10.0` | `0.03003` | `3.395e-12` | `3.738e-17` |

---

## 4. Limits of Process I, and a Finite-Duration Model (Process II)

### 4.1 Limits of the Instantaneous-Kick Assumption

The finite collision time $\sim q^4$, the largest completed kick $q \sim t^{1/4}$ and the variance $\sim t^{3/2}$ are already in `arXiv:1909.05263`; the points below restate their consequence for the profile.

Process I treats a jump $\Delta x_j \sim F_j^3$ as instantaneous, even for arbitrarily large $F_j \gg t^{1/4}$. This has two consequences:
1. **Lieb–Robinson violation:** non-zero probability outside the causal lightcone $|x| > v_{\rm LR} t$ (from species with $F_j^3 \gg t$).
2. **Divergent regular conductivity:** because $\mathbb{E}[\delta x^2] = \infty$, $\lim_{k\to 0} \frac{\omega^2}{k^2} S_{\rm I}(k,\omega) = \infty$ for all $\omega > 0$ instead of $\omega^{-1/2}$.

### 4.2 Finite-Duration Collision Model (Process II)

This is a phenomenological model. Generalized hydrodynamics does not fix it: changing the occupation statistics (Model A to Model B below) flips the excess kurtosis from $+0.161$ to $-0.230$. It also assumes independent pulses, although the duty cycle is $2/3$ per string species and the total number of overlapping pulses grows like $\ln t$.

In the 2-particle-hole form-factor kinematics, a neutral excitation at $u_2 = u_1 + \xi/F_j$ with momentum change $q_n = 2\pi\rho_j^{\rm s}\delta u_2$ satisfies $\omega - v_k k = (v_j - v_k) q_n \sim F_j^{-3}\delta u_2$, so staying inside the kernel width $\delta u_2 \lesssim F_j^{-1}$ imposes $F_j \lesssim |\omega - v_k k|^{-1/4}$ — identically matching the wavepacket passage (collision duration) time
$$\tau_j(u_1, \xi) = \frac{|\Delta x_j|}{|v_j - v_k|} = \frac{x_0}{v_0 \theta/2}\,s^2 F_j^4 \frac{|F(\xi)|}{|\xi|} \sim F_j^4.$$
At the $z=4/3$ scaling front ($|\omega - v_k k| \sim |k|^{4/3}$), the temporal cutoff ($|\omega - v_k k|^{-1/4}$) and spatial cutoff ($|k|^{-1/3}$) coincide; at $k = 0, \omega > 0$, the temporal cutoff yields finite $\sigma_{\rm reg}(\omega) \sim \omega^{-1/2}$.

In **Process II** (**Model A**), each collision arriving as a stationary Poisson process of rate $dR_j$ over $s_{\rm arr} \in (-\infty, t]$ produces a rectangular velocity pulse of amplitude $\pm (\eta_j - \vartheta_\infty) \Delta v_j$ ($\Delta v_j = v'(u_1)|\xi|/F_j$) and duration $\tau_j$ (held independent of $|\eta_j - \vartheta_\infty|$), giving displacement overlap $L = \max(0, \min(s_{\rm arr}+\tau_j, t) - \max(s_{\rm arr}, 0))$. **Campbell's theorem** gives the log-characteristic function of the model:
$$\psi_{\rm II}(k, t) = \sum_{j=1}^\infty \int_0^\infty dR_j \Bigl[|t - \tau_j|\,g(k \Delta v_j m_j) + 2 m_j\,G_{\rm int}(k \Delta v_j m_j)\Bigr], \qquad m_j = \min(t, \tau_j),$$
where $g(x) = \vartheta_\infty(\cos((1-\vartheta_\infty)x)-1) + (1-\vartheta_\infty)(\cos(\vartheta_\infty x)-1)$ and $G_{\rm int}(x) = \vartheta_\infty(\operatorname{sinc}((1-\vartheta_\infty)x)-1) + (1-\vartheta_\infty)(\operatorname{sinc}(\vartheta_\infty x)-1)$. *(Modeling caveats: (i) placing dressed shifts $\Delta x^{\rm dr} \sim F_j^3$ inside an iterative flea-gas crossing loop double-counts dressing and causes supercritical branching because the per-species duty cycle is $2/3$, and in fact the total number of simultaneously overlapping pulses across all species with $F_j \le t^{1/4}$ grows as $\frac{2}{3} J \sim \frac{\ln t}{6\ln\varphi}$; (ii) Model A is not uniquely fixed by the 2-point GHD variance — replacing it by the Fermi–Dirac/Binomial log-CF $\ln(1-\vartheta_\infty + \vartheta_\infty e^{iSF}) - i\vartheta_\infty SF$ (**Model B**, valid only for integer slot counts and **not** infinitely divisible for continuous $dR_j$: Process II FFT gives `min = -1.323e-3`) flips the sign of the 4th cumulant from $1 - 3\vartheta_\infty(1-\vartheta_\infty) = +0.2918$ (`ex_kurt = +0.1611`) to $1 - 6\vartheta_\infty(1-\vartheta_\infty) = -0.4164$ (`ex_kurt = -0.2299`), and shifts Process I $\gamma(0)$ from `0.29996` to `0.27281` and DSI p2p from `2.715%` to `15.73%` (`extras_results.json`).)*

Properties of the model (`ghd_results.json`, `extras_results.json`):
- **Numerical $z=4/3$ collapse over 6 decades in $t$** (`pdf_II_min = -5.4e-12`, `norm = 1.00000000`):

| $t$ | $\kappa_2 / t^{3/2}$ | Excess kurtosis $\kappa_4/\kappa_2^2$ | $C_v(t;0)\,t^{1/2}$ |
|---|---|---|---|
| $10^4$ | `0.244871` | `0.163515` | `0.092526` |
| $10^6$ | `0.246404` | `0.161112` | `0.092351` |
| $10^8$ | `0.246525` | `0.161227` | `0.092562` |
| $10^{10}$ | `0.246576` | `0.161109` | `0.092409` |

- **Non-Gaussian finite kurtosis:** $\kappa_4/\kappa_2^2 = \mathbf{0.1611}$ (neither Gaussian `0` nor Lévy `∞`), $\sigma_{\rm II}(0) = 0.496391$.
- **Current correlator and $\sigma_{\rm reg}(\omega)$ in the model:** averaging over $u_1$ gives $t^{1/2}(C(t) - \mathcal{D}_\infty) = \mathbf{0.015410}$ (p2p DSI ripple only `0.123%`), hence
  $$\sigma_{\rm reg}(\omega) = \int_0^\infty \cos(\omega t)\bigl(C(t)-\mathcal{D}_\infty\bigr)\,dt \simeq \mathbf{0.019313}\,\omega^{-1/2},$$
  and matching $\int_0^{t_q^*} (C-\mathcal{D}_\infty)\,dt = \sigma_{\rm dc}(q) \simeq 0.005821\,q^2$ yields **$t_q^* \simeq 0.03567\,q^4$** ($t_5^* \approx 22.3$, $t_8^* \approx 146.1$, $t_{13}^* \approx 1019$ — consistent with the supplement of `arXiv:1909.05263` Fig. 3(b)).
- **Super-exponential Poisson-like tail:** $-\ln P_{\rm II}(w) / (w\ln(w+1)) = 3.28, 3.35, 3.44, 3.51, 3.57, 3.61, 3.65$ for $w = 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0$ (while $-\ln P_{\rm II}/w^2$ drops monotonically `2.28 -> 1.47`).

### 4.3 Comparison of Candidate $z = 4/3$ Profiles (None Selected) ($t = 10^6, u_1 = 0, w = \delta x/t^{3/4}$)

We compare Process I, ideal $L_{4/3,0}$, Process II, **Process III** (fractional Brownian motion $H=3/4$, Gaussian matched to $\sigma_{\rm II}$), and **Process IV** (memory-kernel Caputo-$3/2$ Mittag–Leffler $E_{3/2}(-D_0 k^2 t^{3/2})$ with $D_0 = \frac{1}{2}\sigma_{\rm II}^2\Gamma(5/2) = 0.163778$):

| $w$ | $P_{\rm I}(w)$ | $P_{\rm L}(w)$ | $P_{\rm II}(w)$ | $P_{\rm III}(w)$ (Gauss) |
|---|---|---|---|---|
| `0.00` | `0.72223` | `0.72178` | `0.82084` | `0.80368` |
| `0.25` | `0.60897` | `0.60910` | `0.71516` | `0.70796` |
| `0.50` | `0.38932` | `0.39077` | `0.47644` | `0.48392` |
| `1.00` | `0.12538` | `0.12418` | `0.10263` | `0.10564` |
| `1.50` | `0.04922` | `0.04750` | `9.972e-3` | `8.361e-3` |
| `2.00` | `0.02234` | `0.02316` | `5.213e-4` | `2.399e-4` |
| `3.00` | `7.803e-3` | `8.466e-3` | `3.602e-7` | `9.413e-9` |
| `4.00` | `4.777e-3` | `4.199e-3` | `6.338e-11` | `6.381e-15` |

**Process IV** is **strictly positive everywhere** — contrary to naive FFT truncation of $E_{3/2}(-D_0 k^2)$ — by Mainardi's (1996) / Kanter's positive $3/4$-stable Wright-function representation:
$$P_{\rm IV}(w) = \frac{1}{2\sqrt{D_0}}\,M_{3/4}\!\left(\frac{|w|}{\sqrt{D_0}}\right) > 0, \qquad M_{3/4}(r) = \frac{1}{\frac{3}{4}}\,r^{-7/3}\,p_{S_{3/4}}(r^{-4/3}),$$
where $S_{3/4} > 0$ has Laplace transform $\mathbb{E}[e^{-s S_{3/4}}] = e^{-s^{3/4}}$. Evaluating the exact Kanter/Zolotarev integral (`extras_results.json`, `norm = 0.999995`, $\langle w^2\rangle = 0.246405$ vs. target `0.246404`) yields: `P_IV(0) = 0.34077`, off-center peak `0.77049` at $|w| = 0.46875$, `P_IV(1.46875) = 3.039e-8`, `P_IV(1.53125) = 1.146e-9`, `P_IV(2.0) = 1.740e-27`, `P_IV(3.0) = 2.626e-138`. Process IV is bimodal, with a V-shaped cusp at $w = 0$ and an $\exp(-c w^4)$ tail.

**Direct Monte Carlo of the two models, 200,000 samples ($t = 10^6$, randomized-sign `e^{Re psi}`, `extras_results.json`):**
- Process I (MC): `P(0) ~ 0.7021`, `var = 35.12`, `ex_kurt = 25694`, tail bins `[2,4): 0.03678` (Lévy pred `0.03535`), `[4,8): 0.01645` (`0.01403`), `[8,16): 0.00469` (`0.00557`).
- Process II (MC): `P(0) ~ 0.8155`, `var = 0.24516` (FFT `0.24640`), `ex_kurt = 0.115` (4th-moment finite-sample noise vs FFT `0.1611`), `[2,4): 1.6e-4`, `[4,8): 0`, `[8,16): 0`.

---

## 5. Other Irrationals and a Diophantine Bound

In `extras_results.json`, adaptive-grid TBA shows that for the tested irrationals the Lévy-flight invariant $|\Delta x_0|\,R_j^{3/4}$ stays $\mathcal{O}(1)$ (giving stability index $\alpha_{\rm L\acute{e}vy} = 4/3$, dynamical exponent $z = 4/3$, and conductivity exponent $\alpha_{\rm cond} = 1/2$ in Process I, with non-universal DSI modulation):
- `golden` (`q=610`): `[1.242, 1.241, 1.232, 1.229]`
- `silver` (`q=408`): `[1.285, 0.939, 1.272, 0.927]`
- `bronze` (`q=578`): `[1.287, 1.055, 0.763, 1.281]`
- `1/phi^3` (`q=843`): `[1.581, 1.582, 1.570, 1.567]`
- `[2;(1,2)^4,2]` (`q=989`): `[1.309, 1.333, 0.966, 1.231]`
- `[2;(1,3)^3,2]` (`q=575`): `[1.350, 1.406, 1.145, 0.853]`
- `[2;(1,5)^2,2]` (`q=254`): `[1.268, 1.108, 0.943, 0.722]`
- `1/e` (`q=2721`): `[1.111, 1.283, 1.005, 0.664]`; `1/pi` (`q=688`): `[1.656, 0.869, 0.655, 0.525]`.

By contrast, inside a large partial-quotient block `[2; 1, 1, nu_b, 1, 1, 2]` ($\nu_b = 5, 10, 20, 40$, properly resolved with per-species adaptive $w$-grid), the occupation falls as $\mathrm{occ} \propto k^{-2}$, the invariant $|\Delta x_0|\,R_j^{3/4}$ at the block end drops systematically (`0.712 -> 0.540 -> 0.411 -> 0.314`), and each species' contribution $D_j/y_\alpha^2$ scales as $k/\nu_b^2$ (`j_end`: `8.39e-3, 4.83e-3, 2.61e-3, 1.36e-3`).

**Diophantine bound: $z = 4/3$ ($\alpha_{\rm cond} = 1/2$) cannot hold for every irrational, assuming $\mathcal{D}_{\lambda_\infty} \le (1-\Delta_\infty^2)/12$.** The restriction to irrationals far from rationals, and the $1/\omega$ behaviour for Liouville numbers, are already in `arXiv:1909.05263`; the bound makes this quantitative. Let $\lambda_\infty$ have irrationality measure $\mu_{\rm irr} = \sup\{\mu : 0 < |\lambda_\infty - p/q| < q^{-\mu} \text{ has i.o. solutions}\}$. For any rational $p/q$, the exact Mazur/TBA Drude-weight excess satisfies $\delta\mathcal{D}_q = \mathcal{D}_{p/q} - \mathcal{D}_{\lambda_\infty} \ge \frac{2\pi^2}{15}\mathcal{D}_{\lambda_\infty} q^{-2} + \mathcal{O}(q^{-4}) + \mathcal{O}(q^{-\mu_{\rm irr}})$, under the assumption $\mathcal{D}_{\lambda_\infty} \le (1-\Delta_\infty^2)/12$ (since $\mathcal{D}_{p/q} \ge \frac{1-\Delta_{p/q}^2}{12} f(\pi/q)$ is a rigorous lower bound). Using the nonnegative Fejér window $W_T(t) = \frac{1}{T}(1-|t|/T)_+$ ($\hat{W}_T(\omega) = \operatorname{sinc}^2(\omega T/2) \ge 0$), $\int_{-T}^T W_T(t) C_{p/q}(t)\,dt \ge \mathcal{D}_{p/q}$.
- **Rigorous operator-norm Duhamel–Lieb–Robinson bound:** $|C_{\lambda_\infty}(t) - C_{p/q}(t)| \le c\,|\Delta_\infty - \Delta_{p/q}|\,t^3$ holds up to $T \sim (\delta\mathcal{D}_q / |\Delta_\infty - \Delta_{p/q}|)^{1/3} \gtrsim q^{(\mu_{\rm irr}-2)/3}$, forcing $\int_{-T}^T W_T(t)(C_{\lambda_\infty}(t) - \mathcal{D}_{\lambda_\infty})\,dt \ge \frac{1}{2}\delta\mathcal{D}_q \gtrsim T^{-6/(\mu_{\rm irr}-2)}$ along good approximants. This rules out $\limsup$ decay $C_{\lambda_\infty}(t) - \mathcal{D}_{\lambda_\infty} = \mathcal{O}(t^{-(1-\alpha_{\rm cond})})$ (equivalently $\sigma_{\rm reg}(\omega) = \mathcal{O}(\omega^{-\alpha_{\rm cond}})$, $z = 2/(1+\alpha_{\rm cond})$) unless **$\alpha_{\rm cond} \ge 1 - \frac{6}{\mu_{\rm irr}-2} > \frac{1}{2}$** and **$z \le \frac{\mu_{\rm irr}-2}{\mu_{\rm irr}-5} < \frac{4}{3}$** for all $\mu_{\rm irr} > 14$.
- **Under further, unproved assumptions:** with lightcone scaling $t_q^* \gtrsim |\lambda_\infty - p/q|^{-1} \gtrsim q^{\mu_{\rm irr}}$, any $\mu_{\rm irr} > 4$ forces $\alpha_{\rm cond} \ge 1 - 2/\mu_{\rm irr} > 1/2$ and $z \le \mu_{\rm irr}/(\mu_{\rm irr}-1) < 4/3$ (and under Golden-Rule scaling $t_q^* \gtrsim |\lambda_\infty - p/q|^{-2}$, even $\mu_{\rm irr} > 2$ forces $\alpha_{\rm cond} \ge 1 - 1/\mu_{\rm irr} > 1/2$). For Liouville numbers ($\mu_{\rm irr} = \infty$), this yields $\alpha_{\rm cond} \ge 1$ and $z \le 1$ ($z = 1$ with Lieb–Robinson causality).

---

## 6. Microscopic Quantum `U(1)` Heisenberg MPO-TEBD

We implemented a `U(1)`-symmetric Heisenberg-picture MPO-TEBD solver (`xxz_mpo_tebd.c`, orthonormal basis $\{I, Z, \sqrt{2}S^+, \sqrt{2}S^-\}$, 4th-order Yoshida Trotter, time-reversal doubling, `QMAX=20`). Convergence checks (`extras_results.json`):
- **Free fermions** ($\Delta=0$, $t=16$, `te=1.67e-24`): max pointwise error vs exact $\frac{1}{4}[J_x(16)]^2$ is **`2.770e-07`**.
- **Golden-ratio bond-dimension & Trotter convergence** ($\Delta_\infty = 0.362374890080$, $\delta t_{\rm half}=0.1$, $L=56$, `maxq=4`):
  - `max |S_c256 - S_c128|`: `0.0` ($t\le 4$), `4.5e-9` ($t=6$), `6.0e-8` ($t=8$), `1.5e-6` ($t=10$), `5.0e-6` ($t=12$), `8.3e-6` ($t=14$), **`2.01e-5`** ($t=16$).
  - `max |S_dt005 - S_dt01|` ($\chi=256$): $\le$ **`2.24e-7`** for all $t \le 8$.

| Run ($t = 16$) | $\Delta$ | `maxchi` | `te` | `SUM` | `rms/t` (Euler box) | `kurt` (box `1.8`, arcsine `1.5`) |
|---|---|---|---|---|---|---|
| Free ($\Delta=0$) | `0.0000` | `4` | `1.67e-24` | `0.25000000` | `0.70711` (`0.57735`) | `1.5078` |
| `q=5` ($\lambda=2/5$) | `0.3090` | `128` | `2.37e-06` | `0.25001653` | `0.63914` (`0.54909`) | `1.7491` |
| **Golden** ($\chi=256$) | `0.3624` | `256` | `2.40e-07` | `0.25000141` | **`0.62168`** (`0.53811`) | **`1.7990`** |
| `q=3` ($\lambda=1/3$) | `0.5000` | `128` | `1.35e-05` | `0.25013148` | `0.57896` (`0.50000`) | `1.8864` |

Current correlators $C(t)$ at $t = 0, 4, 8, 12, 16$:
- Golden (`c256`): `0.125000, 0.098057, 0.079515, 0.076821, 0.081085` (`c128` agrees to `1.4e-5` at $t=16$).
- `q=3` (`c128`): `0.125000, 0.078577, 0.062042, 0.071098, 0.076253` (matches supplement Fig. 2(a), rebounding toward $\mathcal{D}_3 = 0.073313$).
- `q=5` (`c128`): `0.125000, 0.104795, 0.088261, 0.082110, 0.082602` (matches supplement Fig. 3(a) `n=4`).

At $t = 16$ ($v_0 t = 14.91$), golden $S(x, 16)$ ($x=0..20$: `0.00847, 0.00617, 0.00880, 0.00569, 0.00929, 0.00583, 0.00804, 0.00839, 0.00492, 0.00870, 0.00820, 0.00260, 0.00381, 0.00999, 0.01235, 0.00950, 0.00523, 0.00222, 0.00076, 0.00022, 0.00005`) shows a developing flat interior ($\sim 0.0072$ vs Euler box height $\frac{1}{8v_0 t} = 0.00838$) and kurtosis `1.7990` drifting away from free-fermion `1.5`. However, **$t = 16$ is strictly below $t_5^* \approx 22.3$ and far below $t_8^* \approx 146.1$**, so these data do not test the models. At $t = 16$ the measured $C(t) - \mathcal{D}_\infty = 0.0087$ is about twice the $0.0039$ given by Process II, and $C(t)$ is still rising.

---

## 7. What Is Obtained and What Stays Open

| Component | Status |
|---|---|
| High-temperature TBA for golden-ratio approximants, uniform Euler box, $\sigma_{\rm dc}$ | From TBA |
| Dressed kernel $F(\xi)$ (exponential decay, sign changes, $\hat F(0)=\varphi^7/3$) | From TBA, numerical |
| Profile of Process I (4/3-stable with log-periodic modulation) | Holds for the assumed instantaneous-kick model |
| Edge function with width $t^{1/2}$ | Integral identity for an ideal superposition; not an XXZ result |
| Profile of Process II (finite variance, light tail) | Holds for the assumed finite-duration model; sign of the kurtosis depends on the occupation statistics |
| $z=4/3$ not valid for every irrational ($\mu_{\rm irr}>14$) | Shown assuming $\mathcal{D}_{\lambda_\infty}\le (1-\Delta_\infty^2)/12$ |
| Which profile the XXZ chain has (4/3-stable Lévy, Gaussian, finite-duration or another), for any irrational | **Open** |

## 8. Reproduction

Run from this folder (single CPU core):
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 reproduce_pc014066.py          # -> ghd_results.json
python3 extras_verify.py               # -> extras_results.json
gcc -O3 -march=native xxz_mpo_tebd.c -llapack -lopenblas -lm -o xxz_mpo_tebd
./xxz_mpo_tebd sz 0.36237489008048024 16.0 0.1 256 56 10 1e-10 > tebd_sz_golden_c256.txt
./xxz_mpo_tebd j  0.36237489008048024 16.0 0.1 256 56 10 1e-10 > tebd_j_golden_c256.txt
```
The other `tebd_*.txt` files are the same program at bond dimension 128, at time step 0.05, and at $\Delta = 0$, $q=3$, $q=5$.

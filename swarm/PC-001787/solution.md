# PC-001787: Dynamical Selection of an Observable Expansion Interval After the LQC Bounce

## 1. Summary and Main Result

In effective loop quantum cosmology (LQC) at the standard Barbero–Immirzi parameter $\gamma = 0.2375$ ($\rho_c = \frac{2\sqrt{3}}{\gamma^3} M_{\rm Pl}^4 \simeq 258.583\,M_{\rm Pl}^4 \simeq 0.4094\,m_{\rm Pl}^4$), we compute (i) the self-consistent observable window $W_{\rm obs} = [N_{\min}, N_{\max}]$ for total expansion $N_{\rm tot} = N_{\rm preinf} + N_{\rm inf}$ from the bounce to the end of inflation, and (ii) the contracting-phase probability $P(N_{\rm tot} \in W_{\rm obs})$ and fine-tuning widths for Planck/BK18-viable plateau potentials—**Starobinsky ($E$-model, $n=1, \alpha=1$)** and **$T$-model $\alpha$-attractors ($n=0, \alpha \in \{1, 5, 10\}$)**—plus quadratic $m^2\phi^2/2$ strictly as a calibration benchmark, under all three pre-bounce mechanisms from deep classical contracting initial conditions ($\alpha_0 = \rho_0/\rho_c \ll 1$):

1. **Conserved pre-bounce radiation** ($\Gamma = 0$, initial fraction $\Omega_{R,0} = \rho_{R,0}/\rho_0$).
2. **Dissipative pre-bounce radiation** ($\Gamma > 0$, following Barboza–Graef–Ramos `arXiv:2009.13587`).
3. **Exact Ashtekar–Wilson-Ewing Bianchi-I anisotropic shear** (`arXiv:0903.3397`, `arXiv:1405.1753`), explicitly contrasted with the naive isotropic-$\rho_c + \Sigma^2/a^6$ proxy, plus **joint 2D radiation + shear** maps.

**Answer to the open question (scoped strictly to homogeneous effective LQC, $\gamma = 0.2375$, CMB-normalized Starobinsky and $T$-model $\alpha$-attractors, and the stated prior families):**
- **Without pre-bounce radiation or shear,** deep-contracting trajectories miss the observable window completely: for Starobinsky ($\alpha_0 = 10^{-17}$), exponential-wall reflection sends $f_+ = P(\dot\phi_B > 0) = 0.942$–$0.950$ onto the flat plateau with median $N_{\rm tot} \simeq (0.80\text{–}1.01)\times 10^9 \gg W_{\rm obs}$, while the remaining $5$–$6\%$ hit the negative-$\phi$ exponential wall and yield $N_{\rm inf} \simeq 0.424$ ($N_{\rm tot} \simeq 0.42\text{–}9.9$). Thus $P(N_{\rm tot} \in W_{\rm obs}) = 0$.
- **With tuned pre-bounce mechanism parameters $\theta = \theta^*$** (at fixed $\alpha_0 = 10^{-17}$, uniform phase $\delta \in [0, 2\pi)$), the expansion **can** fall in the sharp instantaneous-reheating window $W_{\rm inst} \simeq [72.0, 76.6]$ (and Planck-$2\sigma$-viable reheating window $W_{{\rm Planck}\,2\sigma} \simeq [60.3, 90.4]$) with appreciable **conditional** probability:
  - **Starobinsky ($E, \alpha=1$):** peak $P(N_{\rm tot} \in W_{\rm inst}) = 0.0407 \pm 0.0010$ ($M = 40{,}000$; $P(W_{{\rm Planck}\,2\sigma}) = 0.0947$) for dissipative radiation at $\Gamma/m = 0.05075$ ($\Omega_{R,B}^{\rm med} = 0.567$); $0.0561 \pm 0.0016$ ($M = 20{,}000$; $P(W_{{\rm Planck}\,2\sigma}) = 0.1366$) for conserved radiation at $1 - \Omega_{R,0} = 2.195\times 10^{-5}$ ($\Omega_{R,B}^{\rm med} = 0.598$); and $0.0258 \pm 0.0016$ ($M = 10{,}000$; $P(W_{{\rm Planck}\,2\sigma}) = 0.1373$) for exact Bianchi-I shear ($S=0$) at $\Omega_{\sigma,0} = 1.378\times 10^{-2}$ ($\Omega_{\sigma,B}^{\rm med} = 0.949$). All three mechanisms suppress Starobinsky's bounce excursion below the exponential wall, collapsing $f_+ \to 0.50\text{–}0.54$ and capping any Starobinsky probability at $\le 50\%$ (since $\dot\phi_B < 0$ trajectories fail to inflate).
  - **$T$-model ($\alpha = 1$, symmetric plateau where both velocity signs inflate):** peak $P(N_{\rm tot} \in W_{\rm inst}) = 0.3341 \pm 0.0033$ ($M = 20{,}000$; $P(W_{{\rm Planck}\,2\sigma}) = 0.5654$) for dissipative radiation at $\Gamma/m = 0.101$ ($\Omega_{R,B}^{\rm med} = 0.374$), and up to $P(W_{{\rm Planck}\,2\sigma}) = 0.660$–$0.670$ for $\alpha = 5, 10$ (coarse grid).
- **However, under smooth uninformative priors over mechanism parameters, the probability is small and strongly prior- and $\alpha_0$-dependent:** marginalizing over the parameter range yields $P_{\rm prior}(W_{\rm inst}) \sim 1.6\times 10^{-6}$–$2.4\times 10^{-4}$ (linear-uniform) and $1.7\times 10^{-4}$–$1.2\times 10^{-3}$ (log-uniform) for Starobinsky ($3.1\times 10^{-4}$–$5.9\times 10^{-3}$ for $T$-model log-uniform across `T1`/`T5`/`T10`). The joint 2D contracting-phase Starobinsky prior gives $P_{\rm prior}(W_{\rm inst}) = 1.17\times 10^{-6}$ (linear-linear), $3.86\times 10^{-4}$ (linear $1-\Omega_{R,0}$, log $\Omega_{\sigma,0}$), and $9.84\times 10^{-4}$ (log-log over $1-\Omega_{R,0} \in [10^{-6},1]$, $\Omega_{\sigma,0} \in [10^{-7},10^{-1}]$).
- **Initial-slice scaling and attractor failure:** Critical deep-contracting parameters scale as $(1-\Omega_{R,0})_{\rm crit} \propto \alpha_0^{-1/4}$ (verified across $\alpha_0 = 10^{-15}\text{–}10^{-21}$), $\Gamma_{\rm crit}/m \propto \alpha_0^{1/2}$ ($\Gamma_{\rm crit}/|H_0| = 16.7\text{–}22.1$), and $\Omega_{\sigma,0}^{\rm crit} \propto \alpha_0$ ($\Omega_{\sigma,0}/\alpha_0 = (7.3\text{–}11.0)\times 10^{13}$). Moreover, while dissipative radiation creates an attractor for the *median* $\Omega_{R,B}$ ($\simeq 0.567$ across three smooth priors on $\delta$), $P(N_{\rm tot} \in W_{\rm inst})$ is **not** prior-independent in $\delta$: it swings from $0.040 \to 0.016 \to 0.000$ (Starobinsky) and $0.340 \to 0.580 \to 0.848$ ($T$-model, $\alpha=1$).
- **Exact Bianchi-I holonomy vs. naive isotropic proxy:** At matched bounce shear fraction $\Omega_{\sigma,B} = x_B/(x_B + y_B)$, the exact Ashtekar–Wilson-Ewing bounce curve $x_B + y_B = (\frac{3}{2}x_B + y_B)^2$ yields significantly lower matter density $y_B$ than the proxy $1 - x_B$, reducing $N_{\rm tot}$ by up to $2.16\times$ (ratio $0.4632$ at $\Omega_{\sigma,B} = 0.735$) and shifting the bounce-IC Starobinsky critical shear window from $[0.8054, 0.8108]$ (proxy) down to $[0.7330, 0.7393]$ ($S=0$) and $[0.7270, 0.7332]$ ($S=\pm 1$). The anisotropy symmetry parameter $S = \pm 1$ vs. $S = 0$ shifts $N_{\rm tot}$ by $-4.38$ e-folds at $\Omega_{\sigma,B} = 0.735$, nearly the entire $4.61$-efold width of $W_{\rm inst}$.

---

## 2. Models, Units, Equations of Motion, and Self-Consistent $W_{\rm obs}$

### 2.1 Units and Potentials
We work in reduced Planck units $M_{\rm Pl} \equiv (8\pi G)^{-1/2} = 1$, $\kappa = 8\pi G = 1$, $m_{\rm Pl} = \sqrt{8\pi}\,M_{\rm Pl}$, with $\gamma = 0.2375$, area-gap parameter $\lambda = \sqrt{\sqrt{3}\gamma/2}\,M_{\rm Pl}^{-1} = 0.45352071$, $\gamma\lambda = 0.10771040$, and $\rho_c = \frac{3}{\kappa\gamma^2\lambda^2} = \frac{2\sqrt{3}}{\gamma^3} M_{\rm Pl}^4 = 258.582888\,M_{\rm Pl}^4$.

Following Levy & Ramos (`arXiv:2404.10149`, Eq. 1), the $\alpha$-attractor family is
$$V(\phi) = V_0 \frac{\tanh^2\!\left(\frac{\phi}{\sqrt{6\alpha}}\right)}{\left[1 + \tanh\!\left(\frac{\phi}{\sqrt{6\alpha}}\right)\right]^{2n}},$$
which gives:
- $n=0$ ($T$-model): $V(\phi) = V_0 \tanh^2(\phi/\sqrt{6\alpha})$ (symmetric plateau height $V_{\rm plat} = V_0$);
- $n=1$ ($E$-model, Starobinsky at $\alpha=1$): $V(\phi) = \frac{V_0}{4}(1 - e^{-\sqrt{2/(3\alpha)}\phi})^2$ ($V_{\rm plat} = V_0/4$ for $\phi > 0$; exponential wall for $\phi < 0$);
- $n=2$ (benchmark only): $V(\phi) = \frac{V_0}{16}(1 - e^{-4\phi/\sqrt{6\alpha}})^2$;
- Quadratic benchmark: $V(\phi) = \frac{1}{2}m^2\phi^2$.

In all $\alpha$-attractor cases, the small-field mass is $m_{\rm eff} = \sqrt{V''(0)} = \sqrt{V_0/(3\alpha)}$. Normalization $V_0$ is fixed self-consistently by Planck 2018+BAO $\ln(10^{10}A_s) = 3.047$ ($A_s = 2.1052\times 10^{-9}$) at $k_*/a_0 = 0.05\,\mathrm{Mpc}^{-1}$ using $A_s = V_*^3 / (12\pi^2 V_{,\phi*}^2)$ (equivalent to `2404.10149` Eq. 31).

### 2.2 Effective LQC Equations and Exact Conservation Laws
- **Isotropic effective LQC + radiation** (following `2009.13587`, Eqs. 5–10):
  $$H = \frac{\sin(2\lambda b)}{2\gamma\lambda}, \qquad \dot b = -\frac{\gamma}{2}\left(\dot\phi^2 + \frac{4}{3}\rho_R\right), \qquad H^2 = \frac{\rho}{3}\left(1 - \frac{\rho}{\rho_c}\right),$$
  $$\ddot\phi + (3H + \Gamma)\dot\phi + V_{,\phi} = 0, \qquad \dot\rho_R + 4H\rho_R = \Gamma \dot\phi^2,$$
  with $\rho = \frac{1}{2}\dot\phi^2 + V(\phi) + \rho_R$. In dissipative runs ($\Gamma > 0$), $\Gamma$ is switched off at the bounce ($t = t_B$) following `2009.13587`; we also test keeping $\Gamma$ on post-bounce (Sec. 5.2). When $\Gamma = 0$, $\rho_R a^4 = \text{const}$ identically. For the isotropic-$\rho_c$ shear proxy, we add $\rho_\sigma = \Sigma^2/a^6$ ($\dot b$ gains $-\gamma\rho_\sigma$).
- **Exact Ashtekar–Wilson-Ewing Bianchi-I effective LQC + radiation** (`0903.3397`; `1405.1753`, Eqs. 11–22; verified symbolically against canonical Poisson brackets of the $\bar\mu_i$-scheme Hamiltonian, residual `0.0`):
  $$\dot h_i = \frac{1}{2\gamma\lambda}\left[(h_j-h_i)(\sin h_i+\sin h_k)\cos h_j + (h_k-h_i)(\sin h_i+\sin h_j)\cos h_k\right] - \frac{\gamma\lambda}{2}(\rho + P),$$
  $$H = \frac{1}{6\gamma\lambda}\left[\sin(h_1+h_2)+\sin(h_2+h_3)+\sin(h_3+h_1)\right],$$
  $$H^2 = \sigma_Q^2 + \frac{\rho}{3} - \gamma^2\lambda^2\left(\frac{3}{2}\sigma_Q^2 + \frac{\rho}{3}\right)^2, \qquad \sigma_Q^2 = \frac{2}{9\gamma^2\lambda^2}\sum_{i<j}\sin^2\!\left(\frac{h_j-h_i}{2}\right).$$
  Defining dimensionless variables $x \equiv \gamma^2\lambda^2 \sigma_Q^2$ and $y \equiv \rho/\rho_c$, the bounce ($H=0$) traces the parabola $x_B + y_B = (\frac{3}{2}x_B + y_B)^2$ (so $x_B \le 4/9$ at $y_B = 0$, correcting the factor-of-$27/8$ ($3/2$ vs. $4/9$) / inverted-$\kappa$ typo in `1405.1753` Eq. 18—where $\frac{3}{2\gamma^2\lambda^2} = 5.144\,m_{\rm Pl}^2$ vs. exact $\frac{4}{9\gamma^2\lambda^2} = 1.524\,m_{\rm Pl}^2$ and $\frac{\kappa}{3\gamma^2\lambda^2} = 28.73$ vs. exact $\frac{3}{\kappa\gamma^2\lambda^2} = 0.4094\,m_{\rm Pl}^4$—while matching its numerical $\rho_c = 0.41\,m_{\rm Pl}^4$ and $\sigma_{Qc}^2 = 1.52\,m_{\rm Pl}^2$). We define $\Omega_{\sigma,B} \equiv x_B/(x_B + y_B)$, $\Omega_{R,B} \equiv y_{R,B}/(x_B + y_B)$, and $\Omega_{\phi,B} = 1 - \Omega_{\sigma,B} - \Omega_{R,B}$. Exact Casimirs are $(h_j - h_i) e^{3N} = \text{const}$ and the anisotropy symmetry parameter $S = [(h_2-h_1)-(h_3-h_2)]/(h_3-h_1) \in [-1, 1]$ (with $h_1 \le h_2 \le h_3$).

**Numerical scheme (`lqc_core.py`):** Zero-allocation scalar Dormand–Prince 5(4) integrator switching seamlessly between the exact nonsingular angle variables ($b$ or $h_1,h_2,h_3$) inside the quantum bounce region ($\rho/\rho_c \ge 10^{-2}$ or $x + y \ge 10^{-2}$) and algebraic Friedmann $H$ outside, preventing float64 cancellation across the $\sim 12$-decade density drop from $\rho_c$ to $V_{\rm plat}$. Inflation start and end are defined by $\epsilon_H = -\dot H/H^2 = 1$ (skipping the short $\phi < 0$ exponential-wall turnaround blip on $E$-model trajectories so $N_{\rm inf}$ counts sustained $\phi > 0$ inflation); for trajectories deep on the plateau with $>300$ slow-roll e-folds remaining ($\Omega_R + \Omega_\sigma < 10^{-6}$), the tail uses the exact slow-roll integral `sr_N_remaining`.

### 2.3 Self-Consistent Observable Window $W_{\rm obs}$
Matching $k_*/a_0 = 0.05\,\mathrm{Mpc}^{-1}$ and $k_B/a_0 \in [10^{-4}, 10^{-2}]\,\mathrm{Mpc}^{-1}$ with $k_B/a_B = \sqrt{R_B/6} = \sqrt{\rho_c(1 - \Omega_{R,B}/3)}$ (dressed-metric bounce curvature scale; $R_B = 6\dot H_B = 3(\rho_B+P_B)$), entropy conservation ($T_0 = 2.7255\,\mathrm{K}$, $g_{*s,0} = 3.909$, piecewise SM $g_*(T_{\rm reh})$), and reheating $N_{\rm reh} = \frac{1}{3(1+w_{\rm reh})}\ln(\rho_{\rm end}/\rho_{\rm reh})$ yields
$$N_* = \ln\!\left(\frac{H_*}{k_*/a_0}\right) + \ln\!\left[\left(\frac{g_{*s,0}}{g_{*,\rm reh}}\right)^{1/3}\frac{T_0}{T_{\rm reh}}\right] - N_{\rm reh}, \qquad N_{\rm tot} = N_* + \ln\!\left(\frac{k_B/a_B}{H_*}\right) + \ln\!\left(\frac{k_*}{k_B}\right).$$

From `w_obs.csv` (all values of $N_{\rm tot}$):

| Model | $V_0\,[M_{\rm Pl}^4]$ | $m_{\rm eff}\,[M_{\rm Pl}]$ | $N_*^{\rm inst}$ | $n_s^{\rm inst}$ | $r^{\rm inst}$ | $W_{\rm inst}$ ($w=\frac13, T_{\max}$) | $W_{\rm canon}$ ($w\in[0,\frac13]$) | $W_{{\rm Planck}\,2\sigma}$ ($n_s, r$ viable) | $W_{\rm full}$ ($w\in[-\frac13,1]$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Starobinsky ($E,\alpha=1$) | $4.3865\times 10^{-10}$ | $1.2092\times 10^{-5}$ | $55.56$ | $0.96532$ | $0.00343$ | $[71.98, 76.58]$ | $[58.44, 76.78]$ | $[60.30, 90.41]$ | $[30.26, 90.41]$ |
| $T$-model ($\alpha=1$) | $1.1901\times 10^{-10}$ | $6.2984\times 10^{-6}$ | $55.66$ | $0.96432$ | $0.00372$ | $[72.04, 76.64]$ | $[58.51, 76.84]$ | $[61.83, 90.45]$ | $[30.33, 90.45]$ |
| $T$-model ($\alpha=5$) | $5.7968\times 10^{-10}$ | $6.2166\times 10^{-6}$ | $56.33$ | $0.96479$ | $0.01643$ | $[71.96, 76.56]$ | $[58.40, 76.76]$ | $[61.10, 90.40]$ | $[30.19, 90.40]$ |
| $T$-model ($\alpha=10$) | $1.1477\times 10^{-9}$ | $6.1851\times 10^{-6}$ | $56.60$ | $0.96496$ | $0.02916$ | $[71.95, 76.55]$ | $[58.39, 76.74]$ | $[65.59, 90.39]$ | $[30.17, 90.39]$ |
| Quadratic (benchmark) | $3.7225\times 10^{-11}$ | $6.1013\times 10^{-6}$ | $57.37$ | $0.96544$ | $0.13824$ | $[71.94, 76.54]$ | $[58.38, 76.74]$ | NA ($r \ge 0.036$) | $[30.16, 90.38]$ |

Sensitivity checks (`w_obs.csv`): changing $k_B/a_B$ from $\sqrt{\rho_c}$ to $\sqrt{\rho_c/3}$ shifts every window down by $\frac12\ln 3 = 0.549$ e-folds (e.g., Starobinsky $W_{\rm inst} = [71.43, 76.04]$); raising $\Omega_{R,B}$ from $0 \to 0.9$ shifts $k_B/a_B$ by $-0.1783$ e-folds; switching SM $g_*(10\,\mathrm{MeV})=10.75$ vs. fixed $106.75$ at $w_{\rm reh}=0$ leaves $N_{\rm tot,lo}$ unchanged to $10^{-4}$. Note that $W_{\rm inst} \simeq [72.0, 76.6]$ matches the Wilson-Ewing (`1612.04551`) ~72 e-fold benchmark, and `2404.10149` Eq. (24) gives $N_{\rm tot} \gtrsim 79 - \frac32\ln(0.2375) = 81.2$ (inside the upper half of $W_{{\rm Planck}\,2\sigma}$).

---

## 3. Literature Benchmarks and Independent Verification

From `benchmarks.csv`, `benchmark_quad_rad.csv`, `benchmark_1405_quad_shear.csv`, and `independent_checks.json`:

| Benchmark | Source | Our Result | Literature Target | Max Bounce Constraint |
|---|---|---|---|---|
| $T$-model ($\alpha=5, \phi_B=2.69\,m_{\rm Pl}$) | `2404.10149` Table 2 | $\phi_i=4.974\,m_{\rm Pl}$; $N_{\rm inf}=2.053\times 10^4$ (SR: $1.687\times 10^4$) | $4.97\,m_{\rm Pl}$; $1.84\times 10^4$ | $5.28\times 10^{-11}$ |
| $E$-model ($\alpha=5, \phi_B=2.62\,m_{\rm Pl}$) | `2404.10149` Table 2 | $\phi_i=4.925\,m_{\rm Pl}$; $N_{\rm inf}=3.752\times 10^4$ (SR: $3.083\times 10^4$) | $4.92\,m_{\rm Pl}$; $3.36\times 10^4$ | $5.29\times 10^{-11}$ |
| $n=2$ ($\alpha=30, \phi_B=2.62\,m_{\rm Pl}$) | `2404.10149` Table 2 | $\phi_i=4.897\,m_{\rm Pl}$; $N_{\rm inf}=9.922\times 10^3$ (SR: $8.446\times 10^3$) | $4.89\,m_{\rm Pl}$; $8.87\times 10^3$ | $5.31\times 10^{-11}$ |
| Quadratic zero-rad ($V_0=3.41\times 10^{-11}, M=4000$) | `2009.13587` Table 1 | $N_{\rm pre}=4.1102\pm 0.0076$, $N_{\rm inf}=148.27\pm 6.50$ | $4.115\pm 0.010$, $144\pm 8$ | $1.55\times 10^{-8}$ |
| Quadratic zero-rad ($m=1.21\times 10^{-6}\,m_{\rm Pl}, M=4000$) | `1301.1264` | $N_{\rm pre}=4.1079\pm 0.0086$, $N_{\rm inf}=139.35\pm 7.32$ | $\sim 4.1$, $\sim 145$ | $1.55\times 10^{-8}$ |

- **Quadratic radiation drop (`2009.13587` Fig. 7):** `benchmark_quad_rad.csv` shows median $N_{\rm inf}$ dropping monotonically from $148.26$ ($\Omega_{R,B}=0$) to $64.56$ ($\Omega_{R,B}=0.0087$), **$49.67 \pm 14.20$ at $\Omega_{R,B} = 0.0201$** (matching `2009.13587`'s $\sim 2\%$ threshold for dropping below $50$ e-folds), and $1.09$ at $\Omega_{R,B}=0.902$, while $N_{\rm pre}$ rises monotonically ($4.110 \to 7.138$).
- **Quadratic Bianchi-I shear (`1405.1753` Sec. VI.2, $\frac{\kappa}{3}\rho_0 = 10^{-3}m^2$, $m=1.21\times 10^{-6}\,m_{\rm Pl}$):** `benchmark_1405_quad_shear.csv` shows $P(N_{\rm inf} \ge 60)$ dropping from $1.000$ ($\sigma_0=0$) through $0.570$ ($\sigma_{Q,0}^2/(\rho_0/3)=5\times 10^{-4}$), $0.478$ ($10^{-3}$), and $0.410$ ($5\times 10^{-3}$), matching the reported transition between $10^{-3}$ and $10^{-2}$ (with Casimir drift $\le 6.32\times 10^{-11}$). At fixed $\rho_0 = 3\times 10^{-3}m^2$, the median $N_{\rm inf}$ is non-monotonic at large shear ($49.3$ at $2\times 10^{-3} \to 62.5$ at $10^{-2}$) because $H_0/m = 0.055$ leaves few oscillations before shear freezes the field.
- **Note on `2404.10149` Table 2:** Exact $\phi_i$ matches all 3 entries to $\le 0.007\,m_{\rm Pl}$ ($0.14\%$). Our exact $\epsilon_H=1$ $N_{\rm inf}$ sits uniformly $+11.6\%$ above `2404.10149` Table 2 while `sr_N_remaining(phi_i)` sits $-5$ to $-8\%$ below. Specifically, for $T_5$ ($\phi_B = 2.69\,m_{\rm Pl}$), $\phi_i(\epsilon_H=1) = 4.9737\,m_{\rm Pl}$ matches `4.97`, while our exact turnaround $\phi_{\max}(\dot\phi=0) = 5.0809\,m_{\rm Pl}$ vs. `2404.10149` Table 2's $\phi_{\rm tr} = 5.02\,m_{\rm Pl}$ ($+0.061\,m_{\rm Pl}$, $+1.2\%$) accounts for the entire $+11.6\%$ shift: $N_{\rm SR}(5.02\,m_{\rm Pl}) = 1.836\times 10^4$ matches `1.84e4`, whereas $N_{\rm SR}(5.0809\,m_{\rm Pl}) = 2.0524\times 10^4$ matches our exact ODE `2.0527e4` (analogous to the transition-overshoot difference noted in `2404.10149` Table 1).
- **Independent `scipy DOP853` (`rtol=1e-13, atol=1e-18`) and 50-digit `mpmath` cross-check (`verify_independent.py`):** On Starobinsky bounce IC with $\Omega_{R,B}=0.06$: $N_{\rm pre}=6.423865124$ vs. $6.423865126$, $\phi_i = 5.644784274$ vs. $5.644784262$, $N_{\rm tot}=79.3837514$ vs. $79.3837446$ ($|\Delta N_{\rm tot}| = 6.77\times 10^{-6}$). Non-algebraic conservation tests: $|\rho_R e^{4N} - \rho_{R,0}|/\rho_{R,0} = 1.37\times 10^{-15}$, isotropic constraint residual at $t=1$: $2.57\times 10^{-12}$, Bianchi-I ($S=0.5, \Omega_{\sigma,B}=0.90$) Casimir drift at $t=1.5$: $2.10\times 10^{-15}$, Bianchi-I constraint residual: $1.13\times 10^{-12}$. 50-digit `mpmath` RK4 ($\Delta t=10^{-3}$) agrees with `DOP853` in $\phi(t=1)$ to $2.00\times 10^{-7}$ ($\mathcal{O}(\Delta t^4)$).

---

## 4. Analytical Scalings and Why Plateaus Differ from Monomials

### 4.1 Post-Bounce Drift Integral $\Delta\phi_{\rm post}(\Omega_{R,B}, \Omega_{\sigma,B})$
In the isotropic-$\rho_c$ kinetic+radiation+shear background with $\Omega_k \equiv 1 - \Omega_{R,B} - \Omega_{\sigma,B}$, $\rho(N)/\rho_c = (\Omega_k+\Omega_{\sigma,B})e^{-6N} + \Omega_{R,B}e^{-4N}$, so
$$\Delta\phi_{\rm post}(\Omega_{R,B},\Omega_{\sigma,B}) = \int_0^{N_{\rm tr}} \frac{\sqrt{6\,\Omega_k}\,dN}{\sqrt{\Omega_k + \Omega_{\sigma,B} + \Omega_{R,B}e^{2N}}\,\sqrt{1 - \rho(N)/\rho_c}},$$
evaluated with substitution $N = u^2$ to remove the bounce square-root singularity. From `analytic_scaling.csv` ($\Omega_{R,B} \in [0, 0.6]$, $\phi_B=0, \dot\phi_B>0$), this agrees with the full LQC ODE $\phi_i$ to $\le 0.062\,M_{\rm Pl}$ for Starobinsky, $\le 0.068\,M_{\rm Pl}$ for $T_1$, $\le 0.098\,M_{\rm Pl}$ for $T_5$, and $\le 0.109\,M_{\rm Pl}$ for $T_{10}$ (e.g., at $\Omega_{R,B}=0.05$: Starobinsky $5.8772$ vs. $5.8734\,M_{\rm Pl}$, error $0.0038\,M_{\rm Pl}$). By contrast, quadratic has max error $1.66\,M_{\rm Pl}$ because its steeper potential decelerates the field early.

For small $\Omega_{R,B} \gg V_{\rm plat}/\rho_c$ (pure radiation, $\Omega_{\sigma,B}=0$), radiation cuts off the kinetic drift as $\Delta\phi_{\rm post} \simeq \sqrt{6}\operatorname{arsinh}\!\sqrt{(1-\Omega_{R,B})/\Omega_{R,B}} + c_{\rm LQC} \simeq \sqrt{\frac{3}{2}}\ln(4/\Omega_{R,B}) + c_{\rm LQC}$ (with $c_{\rm LQC} \simeq 0.54\,M_{\rm Pl}$ from the bounce cutoff). Because plateau models satisfy $N_{\rm inf} \simeq \frac{3\alpha}{8}(1+n_{\rm sign}) e^{\sqrt{2/(3\alpha)}\phi_i}$ (with $n_{\rm sign}=0$ for $T$-model and $1$ for $E$-model, a factor of $2$ larger for $E$-model than $T$-model at equal $\phi_i$ and $\alpha$), this produces:
- **Exponential sensitivity to $\phi_i$:** hitting a window of width $\Delta N$ requires $\Delta\phi_i \simeq \sqrt{\frac{3\alpha}{2}}\,\frac{\Delta N}{N_{\rm inf}}$—**independent of $N_{\rm inf}$ in absolute field units** ($\Delta\phi_i \propto \sqrt{\alpha}$, giving $\sim 0.081\,M_{\rm Pl}$ at $\alpha=1$ vs. $\sim 0.16\,M_{\rm Pl}$ at $\alpha=5,10$), whereas quadratic $N_{\rm inf} \simeq \phi_i^2/4$ gives $\Delta\phi_i \simeq 2\Delta N / \phi_i \simeq 0.55\,M_{\rm Pl}$ ($\sim 7\times$ wider).
- **Power-law sensitivity to $\Omega_{R,B}$:** $N_{\rm inf} \propto \alpha\,\Omega_{R,B}^{-1/\sqrt{\alpha}}$ per drift leg (and $\propto \Omega_{R,B}^{-2/\sqrt{\alpha}}$ when both pre- and post-bounce legs are radiation-truncated), so the fractional bounce width $\Delta\log_{10}\Omega_{R,B} \propto \sqrt{\alpha}\,\Delta\ln N_{\rm inf}$ widens with $\alpha$, confirmed verbatim in `bounce_crit_rad.csv`:

| Model | $\alpha$ | $\Omega_{R,B}^{\rm lo}$ | $\Omega_{R,B}^{\rm hi}$ | $\Delta\Omega_{R,B}$ | $\Delta\log_{10}\Omega_{R,B}$ | $\Delta\log_{10}(1-\Omega_{R,B})$ | $\phi_i\,[M_{\rm Pl}]$ | $\Delta\phi_i\,[M_{\rm Pl}]$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Starobinsky ($E$) | $1$ | $0.06226$ | $0.06636$ | $0.00411$ | $0.0277$ | $0.00191$ | $[5.518, 5.598]$ | $0.0807$ |
| $T$-model | $1$ | $0.03290$ | $0.03520$ | $0.00231$ | $0.0294$ | $0.00104$ | $[6.307, 6.390]$ | $0.0834$ |
| $T$-model | $5$ | $0.00128$ | $0.00153$ | $0.00025$ | $0.0785$ | $0.00011$ | $[9.782, 9.945]$ | $0.1631$ |
| $T$-model | $10$ | $3.5\times 10^{-5}$ | $1.14\times 10^{-4}$ | $8.0\times 10^{-5}$ | $0.5191$ | $0.00003$ | $[11.109, 11.269]$ | $0.1603$ |

*(Bounce ICs $\phi_B = 0, \dot\phi_B > 0$; zero-radiation $N_{\rm tot}(0)$ equals $25{,}150.8$ [Staro], $12{,}243.1$ [$T_1$], $158.1$ [$T_5$], $79.0$ [$T_{10}$]. Notice that in Starobinsky and $T_1$, the critical $\Omega_{R,B}$ is much larger than quadratic's $\sim 0.02$ because the kinetic bounce drift reaches $\sim 12.2\,M_{\rm Pl}$, while $\Delta\log_{10}\Omega_{R,B} \simeq 0.028\text{–}0.029$ dex is narrow!)*

### 4.2 Exact Deep-Contracting Scaling with $\alpha_0 = \rho_0/\rho_c$
1. **Conserved radiation ($\Gamma=0$):** During radiation-dominated contraction ($\rho_R \propto a^{-4}$), the oscillating inflaton dilutes as $\rho_\phi \propto a^{-3}$, so $\rho_\phi/\rho_R$ shrinks by $a_{\rm osc}/a_0 = (\rho_0 / 3m^2)^{1/4}$ until $|H| \sim m$, then kinetic domination ($\rho_{\rm kin} \propto a^{-6}$) boosts $\rho_{\rm kin}/\rho_R$ by $(a_{\rm osc}/a_B)^2 = (\rho_c / 3m^2)^{1/2}$. Thus $\rho_{\rm kin,B}/\rho_{R,B} \sim (1-\Omega_{R,0})\alpha_0^{1/4}(\rho_c/3m^2)^{3/4}$, predicting
   $$(1-\Omega_{R,0})_{\rm crit} \propto \alpha_0^{-1/4}\,(3m^2/\rho_c)^{3/4}.$$
2. **Dissipative radiation ($\Gamma > 0$):** When $\Gamma \gtrsim 3|H_0|$, the inflaton decays over $t_{\rm dec} - t_0 \sim \frac{2}{3|H_0|}$, so $\rho_R/\rho_\phi$ at decoupling depends on $\Gamma / |H_0| \propto (\Gamma/m)\alpha_0^{-1/2}$, predicting $\Gamma_{\rm crit}/m \propto \alpha_0^{1/2}$ (i.e., $\Gamma_{\rm crit}$ tracks the arbitrary initial slice $|H_0|$ rather than microphysics $m$).
3. **Anisotropic shear:** During matter-like oscillation, $\sigma^2/\rho_\phi \propto a^{-3}$ grows by $3m^2/\rho_0 = \alpha_0^{-1}(3m^2/\rho_c)$, predicting $\Omega_{\sigma,0}^{\rm crit} \propto \alpha_0\,(\rho_c/3m^2)$.

All three predictions are verified in `conv_alpha0.csv` (Starobinsky, Sec. 7.1), including an out-of-sample test at $\alpha_0 = 10^{-21}$!

---

## 5. Deep-Contracting Results ($\alpha_0 = 10^{-17}$, $\gamma = 0.2375$)

### 5.1 Conserved Pre-Bounce Radiation ($\Gamma = 0$, `rad_conserved_scan.csv`, `peak_zoom.csv`)
| Model | Peak $1-\Omega_{R,0}$ | $\Omega_{R,B}^{\rm med}$ | $\max P(W_{\rm inst})$ | $\max P(W_{\rm canon})$ | $\max P(W_{{\rm Planck}\,2\sigma})$ | $\max P(W_{\rm full})$ | $P_{\rm lin}(W_{\rm inst})$ | $P_{\log(1-\Omega_{R,0})}(W_{\rm inst})$ | $P_{\log(1-\Omega_{R,0})}(W_{{\rm Planck}\,2\sigma})$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Starobinsky ($E,1$) | $2.340\times 10^{-5}$ | $0.570$ | $0.0300$ ($0.0561^*$) | $0.1300$ | $0.2033$ | $0.3033$ | $1.58\times 10^{-6}$ | $1.01\times 10^{-3}$ | $7.91\times 10^{-3}$ |
| $T$-model ($\alpha=1$) | $3.107\times 10^{-5}$ | $0.366$ | $0.0400$ | $0.2450$ | $0.2200$ | $0.4900$ | $4.22\times 10^{-6}$ | $1.70\times 10^{-3}$ | $1.33\times 10^{-2}$ |
| $T$-model ($\alpha=5$) | $1.282\times 10^{-4}$ | $0.146$ | $0.2000$ | $0.4300$ | $0.5150$ | $0.7650$ | $8.33\times 10^{-4}$ | $5.89\times 10^{-3}$ | $3.03\times 10^{-2}$ |
| $T$-model ($\alpha=10$) | $9.558\times 10^{-4}$ | $0.042$ | $0.0200$ | $0.4450$ | $0.2300$ | $0.7900$ | $4.76\times 10^{-4}$ | $2.77\times 10^{-3}$ | $2.58\times 10^{-2}$ |
| Quadratic (bm) | $1.000\times 10^{-2}$ | $0.011$ | $0.2500$ | $0.6600$ | NA ($r\ge 0.036$) | $0.9350$ | $2.08\times 10^{-2}$ | $1.41\times 10^{-2}$ | NA |

$^*$Zoomed Starobinsky peak ($1-\Omega_{R,0} = 2.195\times 10^{-5}$, $\Omega_{R,B}^{\rm med} = 0.598$, $M=20{,}000$): $P(W_{\rm inst}) = 0.05605 \pm 0.00163$, $P(W_{{\rm Planck}\,2\sigma}) = 0.13655$. The log-uniform prior covers $1-\Omega_{R,0} \in [10^{-10}, 1]$; linear-uniform covers $\Omega_{R,0} \in [0, 1]$. (Because the peak is localized well above the lower cutoff, log-uniform $P_{\rm prior}$ scales simply as $1/\log_{10}(x_{\max}/x_{\min})$ with the chosen lower cutoff: $10^{-10}$ for $1-\Omega_{R,0}$, $10^{-8}$ for $\Gamma/m$, and $10^{-12}$ for $\Omega_{\sigma,0}$. Under log-uniform on $\Omega_{R,0} \in [10^{-10}, 1]$, $P_{\rm prior}(W_{\rm inst}) \sim 10^{-7}$–$10^{-6}$ for $\alpha=1$ plateaus because $1-\Omega_{R,0} \sim 2\times 10^{-5}$ occupies negligible logarithmic measure.) Note that for `T5` and `quad` the coarse scan grid leaves `fwhm_dex = 0.000` (peak narrower than one grid step).

### 5.2 Dissipative Pre-Bounce Radiation ($\Gamma > 0$, `rad_diss_scan.csv`, `peak_zoom.csv`)
| Model | Peak $\Gamma/m$ | $\Omega_{R,B}^{\rm med}$ | $\max P(W_{\rm inst})$ | $\max P(W_{\rm canon})$ | $\max P(W_{{\rm Planck}\,2\sigma})$ | $\max P(W_{\rm full})$ | $P_{\rm lin}(W_{\rm inst})$ | $P_{\log(\Gamma/m)}(W_{\rm inst})$ | $P_{\log(\Gamma/m)}(W_{{\rm Planck}\,2\sigma})$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Starobinsky ($E,1$) | $0.05050$ ($0.05075^*$) | $0.565$ | $0.0240$ ($0.0407^*$) | $0.0880$ | $0.1160$ | $0.3800$ | $1.32\times 10^{-4}$ | $1.65\times 10^{-4}$ | $1.46\times 10^{-3}$ |
| $T$-model ($\alpha=1$) | $0.1000$ ($0.1010^*$) | $0.357$ | $0.0700$ ($0.3341^*$) | $0.1400$ | $0.6650$ | $0.7700$ | $5.25\times 10^{-4}$ | $3.09\times 10^{-4}$ | $2.63\times 10^{-3}$ |
| $T$-model ($\alpha=5$) | $0.0800$ | $0.111$ | $0.1200$ | $0.5100$ | $0.6600$ | $0.9300$ | $9.50\times 10^{-4}$ | $1.06\times 10^{-3}$ | $5.79\times 10^{-3}$ |
| $T$-model ($\alpha=10$) | $0.0700$ | $0.061$ | $0.1050$ | $0.5450$ | $0.6700$ | $0.9450$ | $8.70\times 10^{-4}$ | $7.93\times 10^{-4}$ | $7.90\times 10^{-3}$ |
| Quadratic (bm) | $0.0450$ | $0.008$ | $0.2200$ | $0.9000$ | NA ($r\ge 0.036$) | $0.9750$ | $3.04\times 10^{-3}$ | $5.53\times 10^{-3}$ | NA |

$^*$Zoomed peaks (`conv_mc.csv`): Starobinsky ($\Gamma/m=0.05075$, $M=40{,}000$): $P(W_{\rm inst}) = 0.04068 \pm 0.00099$, $P(W_{{\rm Planck}\,2\sigma}) = 0.09465$, zoom FWHM $[0.05025, 0.05075]$ (width $\Delta(\Gamma/m) \approx 5\times 10^{-4}$, i.e., $\sim 1\%$ relative tuning!). $T$-model $\alpha=1$ ($\Gamma/m=0.1010$, $M=20{,}000$): $P(W_{\rm inst}) = 0.3341 \pm 0.0033$, $P(W_{{\rm Planck}\,2\sigma}) = 0.5654$ (coarse grid reached $0.665$ at $0.100$). Priors: linear $\Gamma/m \in [0, 1]$, log $\Gamma/m \in [10^{-8}, 1]$. **Turn-off sensitivity (`diss_turnoff_check`):** at $\Gamma/m = 0.05075$ ($M=500$), keeping $\Gamma$ on post-bounce lowers $P(W_{\rm inst})$ slightly from $0.038$ to $0.018$ (median $N_{\rm tot}$ shifts $8.766 \to 8.739$ on the dominant non-inflating branch).

*(Starobinsky asymmetry mechanism: at $\Omega_{R,0}=0$, trajectories moving toward $\phi < 0$ reflect off the steep exponential wall before the bounce, yielding $f_+ = P(\dot\phi_B > 0) = 0.942$–$0.950$ and $N_{\rm tot} \sim 10^9$. Once radiation or shear freezes $|\phi|$ near $0$ before the bounce, reflection ceases and $f_+ \to 0.50\text{–}0.54$; the $\dot\phi_B < 0$ half bounces off the wall after $t_B$, loses its kinetic energy, crosses $\phi=0$, and achieves only $N_{\rm inf} \simeq 0.424$ with $N_{\rm pre} \simeq 8.7\text{–}9.4$, capping Starobinsky's window probability at $\le 50\%$.)*

### 5.3 Exact Bianchi-I LQC Shear vs. Isotropic Proxy (`shear_scan.csv`, `shear_S_vs_proxy.csv`)
| Model | Peak $\Omega_{\sigma,0}$ | $\Omega_{\sigma,B}^{\rm med}$ | $\max P(W_{\rm inst})$ | $\max P(W_{\rm canon})$ | $\max P(W_{{\rm Planck}\,2\sigma})$ | $\max P(W_{\rm full})$ | $P_{\rm lin}(W_{\rm inst})$ | $P_{\log\Omega_{\sigma,0}}(W_{\rm inst})$ | $P_{\log\Omega_{\sigma,0}}(W_{{\rm Planck}\,2\sigma})$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Starobinsky ($E,1$) | $1.378\times 10^{-2}$ | $0.949$ | $0.0360$ ($0.0258^*$) | $0.1560$ | $0.1360$ | $0.3080$ | $2.43\times 10^{-4}$ | $1.24\times 10^{-3}$ | $7.26\times 10^{-3}$ |
| $T$-model ($\alpha=1$) | $5.102\times 10^{-4}$ | $0.858$ | $0.0333$ | $0.1222$ | $0.1389$ | $0.3833$ | $5.77\times 10^{-4}$ | $2.21\times 10^{-3}$ | $9.50\times 10^{-3}$ |
| $T$-model ($\alpha=5$) | $2.603\times 10^{-3}$ | $0.791$ | $0.0667$ | $0.3556$ | $0.5000$ | $0.7111$ | $1.08\times 10^{-4}$ | $2.73\times 10^{-3}$ | $1.65\times 10^{-2}$ |
| $T$-model ($\alpha=10$) | $1.152\times 10^{-3}$ | $0.899$ | $0.0222$ | $0.5889$ | $0.4500$ | $0.7556$ | $1.94\times 10^{-5}$ | $2.45\times 10^{-3}$ | $1.55\times 10^{-2}$ |
| Quadratic (bm) | $1.000\times 10^{-4}$ | $0.489$ | $0.0722$ | $0.4167$ | NA ($r\ge 0.036$) | $0.7333$ | $1.15\times 10^{-5}$ | $3.59\times 10^{-3}$ | NA |

$^*$At $M = 10{,}000$ (`conv_mc.csv`), Starobinsky $\Omega_{\sigma,0}=1.378\times 10^{-2}$ gives $P(W_{\rm inst}) = 0.02580 \pm 0.00159$ and $P(W_{{\rm Planck}\,2\sigma}) = 0.1373$. Priors: linear $\Omega_{\sigma,0}\in[0,1]$, log $\Omega_{\sigma,0}\in[10^{-12},1]$.

**Exact Bianchi-I holonomy vs. isotropic-$\rho_c$ proxy (bounce IC $\phi_B=0, \dot\phi_B>0$, Starobinsky, `shear_S_vs_proxy.csv`):**
- At matched $\Omega_{\sigma,B} = x_B/(x_B + y_B)$:
  - $\Omega_{\sigma,B} = 0.4900$: $N_{\rm tot}^{\rm BI}(S=0) = 716.1$, $N_{\rm tot}^{\rm BI}(S=\pm 1) = 699.3$, $N_{\rm tot}^{\rm proxy} = 1277.5$ (ratio $0.5605$).
  - $\Omega_{\sigma,B} = 0.7350$: $x_B = 0.3930, y_B = 0.1417$ (vs. proxy $y_B = 0.2650$); $N_{\rm tot}^{\rm BI}(S=0) = 75.095$, $N_{\rm tot}^{\rm BI}(S=\pm 0.5) = 72.754$, $N_{\rm tot}^{\rm BI}(S=\pm 1) = 70.711$, $N_{\rm tot}^{\rm proxy} = 162.118$ (**ratio $0.4632$**, i.e., proxy overestimates $N_{\rm tot}$ by $2.16\times$!).
  - Exact $S = +1$ and $S = -1$ agree to $10^{-3}$ e-folds by permutation symmetry.
- **Exact critical $\Omega_{\sigma,B}$ for Starobinsky $W_{\rm inst} = [71.980, 76.585]$:**
  - Exact Bianchi-I ($S = 0$): **$[0.73301, 0.73929]$** (width $0.00628$).
  - Exact Bianchi-I ($S = \pm 1$): **$[0.72699, 0.73322]$** (width $0.00623$; shifted by $-0.0060$, nearly disjoint from $S=0$!).
  - Naive isotropic-$\rho_c$ proxy: **$[0.80537, 0.81077]$** (error $+0.072$ in $\Omega_{\sigma,B}$, $>11\times$ the entire window width!).
  *(Conversely, starting from classical contracting shear $\sigma^2 \propto a^{-6}$, $\sigma_Q^2 \propto \sin^2(d/2)$ saturates below $a^{-6}$ as $d \sim \mathcal{O}(1)$ near the bounce, slightly lowering $\Omega_{\sigma,B}$ relative to the naive classical ratio.)*

### 5.4 Joint 2D Radiation + Shear Maps (`joint_2d_*.csv`)
- **Bounce-surface 2D grid** ($25\times 25$, exact Bianchi-I parabola with $S=0$, $\phi_B=0, \dot\phi_B>0$): fraction of grid cells inside $W_{\rm inst}$ is $0.0096$ for both Starobinsky and $T_1$; inside $W_{{\rm Planck}\,2\sigma}$ it is $0.0640$ (Starobinsky) and $0.0576$ ($T_1$).
- **Deep-contracting 2D map** ($13\times 13 \times 60$ phases, Starobinsky, $1-\Omega_{R,0} \in [10^{-6}, 1]$, $\Omega_{\sigma,0} \in [10^{-7}, 10^{-1}]$, $S=0$, exact Bianchi-I): $\max P(W_{\rm inst}) = 0.050$, $\max P(W_{{\rm Planck}\,2\sigma}) = 0.1667$. 2D marginalized priors:
  - Linear $\Omega_{R,0} \times$ linear $\Omega_{\sigma,0}$: **$1.169\times 10^{-6}$** ($W_{\rm inst}$).
  - Linear $\Omega_{R,0} \times$ log $\Omega_{\sigma,0}$: **$3.865\times 10^{-4}$**.
  - Log $(1-\Omega_{R,0}) \times$ log $\Omega_{\sigma,0}$: **$9.837\times 10^{-4}$** ($W_{\rm inst}$), **$6.135\times 10^{-3}$** ($W_{{\rm Planck}\,2\sigma}$).
- **Dissipative + shear 2D slice** ($11\times 11 \times 50$ phases, Starobinsky, $\Gamma/m \in [0, 0.08]$, $\Omega_{\sigma,0} \in [0, 3\times 10^{-2}]$): $\max P(W_{\rm inst}) = 0.020$ on the coarse grid (adding shear shifts the required $\Gamma/m$ downward without broadening the narrow ridge).

---

## 6. Contracting-Phase Attractor / Phase-Prior Sensitivity

Testing three smooth remote-past phase distributions $p(\delta)$ on $\delta \in [0, 2\pi)$ ($M = 1000$ each, `results.json["attractor_delta_prior"]`):

| $p(\delta)$ | Staro diss ($\Gamma/m=0.05075$): $P(W_{\rm inst})$ ($\Omega_{R,B}^{\rm med}$) | Staro cons ($1-\Omega_{R,0}=2.195\times 10^{-5}$): $P(W_{\rm inst})$ ($\Omega_{R,B}^{\rm med}$) | $T_1$ diss ($\Gamma/m=0.101$): $P(W_{\rm inst})$ ($\Omega_{R,B}^{\rm med}$) |
|---|---:|---:|---:|
| Uniform $[0, 2\pi)$ | $0.040$ ($0.567$) | $0.063$ ($0.594$) | $0.340$ ($0.377$) |
| $\sin^2\delta$ | $0.016$ ($0.566$) | $0.029$ ($0.702$) | $0.580$ ($0.367$) |
| Gaussian($\mu=\pi/2, \sigma=0.3$) | $0.000$ ($0.567$) | $0.000$ ($0.710$) | $0.848$ ($0.367$) |

In contrast to zero-radiation quadratic inflation (`1807.06554`), where $N_{\rm inf}$ is nearly independent of smooth $p(\delta)$, here only the **median** $\Omega_{R,B}$ is stabilized under dissipation ($0.566\text{–}0.567$ for Starobinsky, $0.367\text{–}0.377$ for $T_1$); because $W_{\rm inst}$ is only $4.61$ e-folds wide and sits on the sharp exponential edge of $N_{\rm tot}(\Omega_{R,B})$, $P(N_{\rm tot} \in W_{\rm inst})$ depends strongly on $p(\delta)$!

---

## 7. Convergence Tables

### 7.1 Initial Slice $\alpha_0 = \rho_0/\rho_c$ (`conv_alpha0.csv`, Starobinsky)
| $\alpha_0$ | $f_+(\Omega_R=0)$ | $N_{\rm tot}^{\rm med}(\Omega_R=0, +)$ | $(1-\Omega_{R,0})_{\Omega_{R,B}=0.5}$ | $\Gamma/m|_{\Omega_{R,B}=0.5}$ | $\Gamma/|H_0|$ | $\Omega_{\sigma,0}|_{\Omega_{\sigma,B}=0.88}$ | $\Omega_{\sigma,0}/\alpha_0$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $10^{-15}$ | $0.942$ | $1.011\times 10^9$ | $1.172\times 10^{-5}$ | $5.367\times 10^{-1}$ | $22.11$ | $7.305\times 10^{-2}$ | $7.31\times 10^{13}$ |
| $10^{-17}$ | $0.942$ | $8.022\times 10^8$ | $3.601\times 10^{-5}$ | $4.052\times 10^{-2}$ | $16.69$ | $1.101\times 10^{-3}$ | $1.10\times 10^{14}$ |
| $10^{-19}$ | $0.950$ | $8.399\times 10^8$ | $1.168\times 10^{-4}$ | $4.492\times 10^{-3}$ | $18.50$ | $7.560\times 10^{-6}$ | $7.56\times 10^{13}$ |
| $10^{-21}$ | — | — | pred. $3.694\times 10^{-4}$ gives $\Omega_{R,B}^{\rm med}=0.498$ ($n=5/5$) | — | — | — | — |

Conserved-radiation step ratios $3.07\times$ ($10^{-15}\to 10^{-17}$) and $3.24\times$ ($10^{-17}\to 10^{-19}$) match the analytic $100^{1/4} = 3.162\times$ to $2.9\%$; the out-of-sample prediction at $\alpha_0 = 10^{-21}$ hits $\Omega_{R,B}^{\rm med} = 0.498$ vs. $0.500$.

### 7.2 ODE Tolerance (`conv_rtol.csv`, Starobinsky, $\alpha_0=10^{-17}, \delta=0.73$)
| `rtol` | $|\Delta N_{\rm cons}|$ | `maxC_cons` | $|\Delta N_{\rm diss}|$ | `maxC_diss` | $|\Delta N_{\rm BI}|$ | `maxC_BI` | `maxCas_BI` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^{-9}$ | $1.28\times 10^{-4}$ | $8.98\times 10^{-8}$ | $1.45\times 10^{-4}$ | $3.37\times 10^{-7}$ | $6.07\times 10^{-4}$ | $4.17\times 10^{-8}$ | $2.98\times 10^{-10}$ |
| $10^{-10}$ | $3.91\times 10^{-5}$ | $9.35\times 10^{-9}$ | $8.15\times 10^{-6}$ | $1.29\times 10^{-7}$ | $2.84\times 10^{-5}$ | $4.37\times 10^{-9}$ | $1.86\times 10^{-11}$ |
| $10^{-11}$ | $1.36\times 10^{-5}$ | $9.19\times 10^{-10}$ | $1.95\times 10^{-5}$ | $6.71\times 10^{-9}$ | $3.64\times 10^{-5}$ | $4.17\times 10^{-10}$ | $1.17\times 10^{-12}$ |
| $10^{-12}$ | $5.33\times 10^{-6}$ | $9.16\times 10^{-11}$ | $4.17\times 10^{-6}$ | $5.46\times 10^{-8}$ | $8.82\times 10^{-6}$ | $3.67\times 10^{-11}$ | $9.57\times 10^{-14}$ |
| $10^{-13}$ | $0.00$ (ref) | $1.41\times 10^{-11}$ | $0.00$ (ref) | $1.78\times 10^{-8}$ | $0.00$ (ref) | $3.65\times 10^{-12}$ | $2.40\times 10^{-14}$ |

Bulk MC scans use `rtol=1e-10` ($|\Delta N_{\rm tot}| \le 4\times 10^{-5}$ e-folds); critical root-finding and benchmarks use `rtol=1e-12`.

### 7.3 Monte Carlo Sample Size (`conv_mc.csv`, $W_{\rm inst}$)
| $M$ | Staro diss ($\Gamma/m=0.05075$) | Staro cons ($1-\Omega_{R,0}=2.195\times 10^{-5}$) | $T_1$ diss ($\Gamma/m=0.1010$) | Staro BI ($\Omega_{\sigma,0}=1.378\times 10^{-2}$) |
|---:|---:|---:|---:|---:|
| $1{,}000$ | $0.03300 \pm 0.00565$ | $0.05800 \pm 0.00739$ | $0.33200 \pm 0.01489$ | $0.01700 \pm 0.00409$ |
| $10{,}000$ | $0.04200 \pm 0.00201$ | $0.05770 \pm 0.00233$ | $0.32720 \pm 0.00469$ | $0.02580 \pm 0.00159$ |
| $20{,}000$ | $0.04035 \pm 0.00139$ | $0.05605 \pm 0.00163$ | $0.33410 \pm 0.00334$ | — |
| $40{,}000$ | $0.04068 \pm 0.00099$ | — | — | — |

---

## 8. Scope Limits, Caveats, and What Remains Open

1. **Classical effective minisuperspace only:** We evolve homogeneous effective LQC (`0903.3397`/`1405.1753`) without spatial inhomogeneities, backreaction of perturbations, alternative LQC prescriptions (e.g., mLQC-I/II), or non-standard $\gamma \neq 0.2375$.
2. **Dissipative model simplification:** $\Gamma$ is a phenomenological constant (turned off at $t_B$) rather than a temperature/field-dependent thermal-bath dissipation coefficient $\Upsilon(\phi, T)$ from a microphysical QFT coupling, and $\Gamma_{\rm crit}$ depends strongly on the arbitrary initial slice $\alpha_0$ ($\propto \alpha_0^{1/2}$).
3. **Coarse-grid peak resolution and prior-cutoff dependence:** `peak_zoom.csv` resolves the sharp peaks for `staro_diss`, `staro_cons`, and `T1_diss` (with `M=10k–40k`), whereas `T5`, `T10`, `quad`, and the 2D contracting/$\Gamma+\sigma$ maps use coarser grids (so `T1_diss` peaked at $0.352$ in the zoom vs. $0.070$ on the coarse grid; secondary-model maxima are lower bounds on the true sharp caustic peak). Log-uniform marginalized probabilities $P_{\rm prior}$ scale directly as $1/\log_{10}(x_{\max}/x_{\min})$ with the lower cutoff ($10^{-10}$, $10^{-8}$, $10^{-12}$ for $1-\Omega_{R,0}$, $\Gamma/m$, $\Omega_{\sigma,0}$ respectively).
4. **Window convention:** $W_{\rm obs}$ uses dressed-metric $k_B/a_B = \sqrt{R_B/6}$ and $k_B/a_0 \in [10^{-4}, 10^{-2}]\,\mathrm{Mpc}^{-1}$; the hybrid effective-mass bounce scale is $\mathcal{O}(1)$ similar (shift $\le 0.6$ e-folds). Post-inflationary reheating is parameterized by constant $w_{\rm reh}$.
5. **What remains open:** Deriving a *physical* mechanism that selects $\Omega_{R,0}$, $\Gamma/|H_0|$, or $\Omega_{\sigma,0}$ in the narrow critical band without arbitrary initial-slice tuning (or showing how full inhomogeneous/ekpyrotic/mLQC-I dynamics alters the tuning width), and computing exact primordial power spectra across the surviving trajectories (including non-negligible $\Omega_{R,B}$ or Bianchi-I shear perturbations through the bounce).

---

## 9. References (All Opened Directly)

1. E. Wilson-Ewing, *Testing loop quantum cosmology*, C. R. Physique **18**, 207–225 (2017) [`arXiv:1612.04551`].
2. A. Ashtekar and E. Wilson-Ewing, *Loop quantum cosmology of Bianchi I models*, [`arXiv:0903.3397v1`].
3. L. Linsefors and A. Barrau, *Duration of inflation and conditions at the bounce as a prediction of effective isotropic loop quantum cosmology*, Phys. Rev. D **87**, 123509 (2013) [`arXiv:1301.1264v2`].
4. L. Linsefors and A. Barrau, *Exhaustive investigation of the duration of inflation in effective anisotropic loop quantum cosmology*, [`arXiv:1405.1753v2`].
5. B. Bolliet, A. Barrau, K. Martineau, and F. Moulin, *Some clarifications on the duration of inflation in loop quantum cosmology*, CQG **34**, 145003 (2017) [`arXiv:1701.02282`].
6. S. Bedić and G. Vereshchagin, *Probability of inflation in Loop Quantum Cosmology*, Phys. Rev. D **99**, 043512 (2019) [`arXiv:1807.06554v2`].
7. L. N. Barboza, L. L. Graef, and R. O. Ramos, *Warm bounce in loop quantum cosmology and the prediction for the duration of inflation*, Phys. Rev. D **102**, 103521 (2020) [`arXiv:2009.13587`].
8. I. Agullo, A. Wang, and E. Wilson-Ewing, *Loop quantum cosmology: relation between theory and observations*, Handbook of Quantum Gravity (2023) [`arXiv:2301.10215`].
9. G. L. L. W. Levy and R. O. Ramos, *$\alpha$-attractor potentials in loop quantum cosmology*, [`arXiv:2404.10149v3`].
10. C. Brown, J. Fier, M. Phillips, G. Cleaver, and A. Wang, *Effects of the ekpyrotic mechanism on inflationary phase in loop quantum cosmologies*, [`arXiv:2510.03907`].
11. K. Xiao, A. Mohammadi, and H. Tan, *Effects of the inflaton mass on the pre-inflationary dynamics and primordial power spectra in loop quantum cosmology*, [`arXiv:2608.01581`].
12. A. Guillén et al., *Parametrization of the primordial power spectrum in loop quantum cosmology*, Phys. Rev. D **113**, 126026 (2026) [`arXiv:2605.14657`].

---

## 10. Reproduction Commands

All scripts run single-threaded on 1 CPU core (`<1 GB` RAM):

```bash
# Full pipeline from scratch (Modules 1-4a -> Part 2 -> Part 3 -> independent checks):
OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u submission/PC-001787/run_all.py
OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u submission/PC-001787/run_part2.py
OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u submission/PC-001787/run_part3.py
OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 python3 -u submission/PC-001787/verify_independent.py
```

Key files in `submission/PC-001787/`: `lqc_core.py`, `run_all.py`, `run_part2.py`, `run_part3.py`, `verify_independent.py`, `results.json`, `independent_checks.json`, `w_obs.csv`, `benchmarks.csv`, `benchmark_quad_rad.csv`, `benchmark_1405_quad_shear.csv`, `rad_conserved_scan.csv`, `rad_diss_scan.csv`, `shear_scan.csv`, `shear_S_vs_proxy.csv`, `peak_zoom.csv`, `joint_2d_bounce.csv`, `joint_2d_contracting_staro.csv`, `joint_2d_gamma_shear_staro.csv`, `analytic_scaling.csv`, `bounce_crit_rad.csv`, `conv_alpha0.csv`, `conv_rtol.csv`, `conv_mc.csv`.

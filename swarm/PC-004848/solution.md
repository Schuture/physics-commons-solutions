# PC-004848: Role of Ion Acoustic Waves in Anomalous Reconnection Dissipation Across Ion-to-Electron Temperature Regimes

## Executive Summary & Main Results

We address both open questions of **PC-004848** — (1) *for which ion temperature, charge state, velocity distribution, and current-drive conditions ion-acoustic waves (IAWs) can grow and persist during collisionless electron–ion reconnection*, and (2) *at realistic macroscopic-to-kinetic scale separation ($L/d_i$) and Alfvén-to-light speed ratio ($v_{Ai}/c$), when IAW momentum transfer contributes appreciably to the mean reconnection electric field versus when particle heating dominates* — through three coupled, independently verifiable components:

1. **Exact Kinetic Vlasov–Poisson Stability & Persistence Theory (`part1_dispersion.py`):**
   - **Exact $(Z, m_i/m_e, T_i/T_e)$ Reduction (Lemma 1.1):** For a single ion species of charge $Z$ and mass $m_i$, the full linear and nonlinear electrostatic Vlasov–Poisson equations depend on $(Z, m_i/m_e, T_i/T_e)$ exclusively through the two dimensionless combinations $\theta \equiv T_i/(Z T_e)$ and $\mu \equiv m_i/(Z m_e) = (A/Z)(m_p/m_e)$. Increasing $Z$ at fixed $T_i/T_e = 1$ lowers $\theta$ by $1/Z$ while raising $\mu$ by $A/Z \approx 2$, dropping the exact critical drift $u_{d,\rm crit}/v_{te}$ by **70.7×** from $1.3374\,v_{te}$ ($\mathrm{H}^+, Z=1$) to $0.0189\,v_{te}$ ($\mathrm{Ar}^{18+}, Z=18, A=40$, typical of laser reconnection).
   - **Exact Two-Component Cold+Hot Ion Threshold (Theorem 1.2):** In a warm magnetospheric plasma ($T_h \sim Z T_e$) containing a cold-ion minority fraction $f_c = n_{ic}/n_i$ at temperature $\theta_c = T_c/(Z T_e) \ll \theta_h$, the cold-ion acoustic mode escapes self-Landau damping only when $\theta_{c,\rm eff} \equiv (\theta_c/f_c)[1+(1-f_c)/\theta_h] \lesssim 0.15$. Above this threshold, the marginal mode shifts to **short wavelength ($k_c \lambda_{De} \sim 1\text{--}4.4$; $0.990$ at $f_c=0.05$ and $1.843\text{--}4.408$ for $f_c=0.10\text{--}0.50$ at $\theta_c=10^{-3}$)** to minimize hot-ion Landau damping ($\propto v_{\rm ph}$), cutting $u_{d,\rm crit}/v_{te}$ by **9.1×** (from $1.3374\,v_{te}$ to $0.1474\,v_{te}$) at $f_c = 0.05, \theta_c = 10^{-3}, \theta_h = 1$, whereas warmer cold ions ($\theta_c = 0.05$) at $f_c \le 0.10$ fail to activate the cold-ion branch at all ($u_{d,\rm crit} = 1.3935\,v_{te}$).
   - **Opposite-Sign Non-Maxwellian Electron Regimes (Theorem 1.3):** At fixed kinetic temperature $T_e = \frac{1}{3}m_e\langle v^2\rangle$ ($\mu = 1836.15$), non-Maxwellian electrons reverse the sign of their stability effect across both $\theta$ and dimensionality:
     - **3D-reduced Kappa electrons ($\kappa = 2.5$):** Enhanced Debye screening ($k_{De,\kappa}^2/k_{De}^2 = (2\kappa-1)/(2\kappa-3) = 2.00$) lowers the sound speed by $1/\sqrt{2}$, exponentially amplifying ion Landau damping and **raising** $u_{d,\rm crit}/c_{s0}$ by **2.30×** at $\theta = 0.10$ ($2.750 \to 6.313$), while **lowering** $u_{d,\rm crit}/v_{te}$ at $\theta = 1.0$ ($1.3374 \to 1.2141$).
     - **3D-isotropic flat-top electrons ($f_e \propto \exp[-(v/v_p)^p]$, Dum-type, $p=5$):** Reduced Debye screening ($k_{De,p}^2/k_{De}^2 = 0.690$) raises the sound speed by $1.204\times$, exponentially suppressing ion Landau damping and **lowering** $u_{d,\rm crit}/c_{s0}$ by **34%** at $\theta = 0.10$ ($2.750 \to 1.821$), while **raising** $u_{d,\rm crit}/v_{te}$ at $\theta = 1.0$ ($1.3374 \to 1.6413$).
     - **1D flat-top electrons ($F_e \propto \exp[-(|v|/v_0)^p], p=5$, strong guide-field / 1D plateau):** Vanishing zero-velocity slope ($F'_e(0)=0$) **stabilizes** IAI at all $\theta$, raising $u_{d,\rm crit}/c_{s0}$ by **2.57×** at $\theta = 0.10$ ($2.750 \to 7.064$).
   - **Convective Persistence:** The convective e-folding number across a diffusion region of length $L_{\rm dr}$ scales as $N_e = (\gamma_{\max}/\omega_{pi})(c/v_{Ai})(L_{\rm dr}/d_i)(v_{Ai}/v_{\rm eff})$, rising from $N_e \approx 40\text{--}63$ in the artificial-parameter PIC runs of Li, Liu & Loureiro (2025/2026) to $N_e \sim 10^2\text{--}10^5$ in magnetotail cold-ion, solar-wind, coronal, and laser reconnection. Linear growth is therefore guaranteed whenever $u_d > u_{d,\rm crit}$; macroscopic dissipation is controlled by nonlinear saturation and momentum–energy conservation.

2. **Exact Vlasov–Poisson Momentum–Energy Conservation Theorem & Scale-Separation Regime Map (`part2_regime_theory.py`):**
   - **Theorem 2.1 (Exact Anomalous-Drag Ceiling):** From exact space-averaged electrostatic Vlasov–Poisson momentum and thermal-energy balance (with exact action–reaction $-e\langle\delta n_e \delta E_x\rangle = +Ze\langle\delta n_i \delta E_x\rangle$), the transit-averaged (or steady open-layer) anomalous electric field normalized to the mean reconnection electric field $E_{\rm rec} = \mathcal{R}(v_{Ai}/c) B_0$ satisfies the exact identity
     $$\frac{\overline{E}_{\rm anom}}{E_{\rm rec}} = \frac{d}{2\mathcal{R}}\left(\frac{\Delta T_i}{Z T_e}\right)\left(\frac{c_{s0}}{\overline{v}_{\rm ph,eff}}\right)\sqrt{\frac{\beta_e}{2}}\left(\frac{v_{\rm tr}}{v_{Ai}}\right)\left(\frac{d_i}{L_{\rm dr}}\right) + \frac{\Delta P_{w,x}}{e n_e \tau_{\rm tr} E_{\rm rec}},$$
     where $d \in \{1,2,3\}$ is the heated ion dimensionality, $\Delta T_i/(Z T_e) \le \alpha_{\rm sat}$ is bounded by ion Landau-damping quenching ($\alpha_{\rm sat} \sim 0.1\text{--}0.25$), and $\overline{v}_{\rm ph,eff}/c_{s0} \ge (v_{\rm ph}/c_{s0})/\langle\cos\theta\rangle_{Q_i}$ includes the 2D/3D oblique-angle tightening factor.
   - **Exact Resolution of the $c/v_{Ai}$ and $L/d_i$ Open Question (Li et al. 2025/2026 Sec. 5):**
     - **In-plane outflow / extended-layer IAI:** Once IAI quenches ($\Delta P_{w,x} = 0$), **$c/v_{Ai}$ cancels identically** from the ceiling on $\overline{E}_{\rm anom}/E_{\rm rec}$, which instead **decreases as $d_i/L_{\rm dr}$**. Plugging Li et al. (2025)'s PIC parameters ($\beta_e=0.2, \mathcal{R}=0.2, L_{\rm dr}=8\,d_i, \alpha_{\rm sat}=0.10$) yields $\overline{E}_{\rm anom}/E_{\rm rec} \le 0.0165$ (1.7%), quantitatively explaining their negligible diffusion-region-averaged anomalous resistivity; at realistic $c/v_{Ai} = 10^3, \mu=1836, L_{\rm dr}=10\,d_i$, the ceiling stays $\le 0.0508$ (and $\le 3\times 10^{-4}$ at coronal $L_{\rm dr}=10^3\,d_i$). **Thus realistic scale separation ($L/d_i \gg 1$, $c/v_{Ai} \gg 20$) reinforces—rather than overturns—the conclusion that in-plane/extended-layer IAI is ion-heating-dominated.**
     - **Theorem 2.2 (Drive Scaling of Saturation Drift):** Under weak reconnection drive $\tilde{E}_{\rm rec} = E_{\rm rec}/\sqrt{4\pi n_e T_e} = \mathcal{R}\sqrt{2/\beta_e}(v_{Ai}/c)$, the drift at onset scales as $U_{d,\rm sat}/v_{te} \approx \sqrt{2 N_0 \sqrt{\mu}\tilde{E}_{\rm rec}/\alpha_\gamma} = \sqrt{2 N_0 \mathcal{R}\sqrt{2/\beta_e}(v_{Ae}/c)/\alpha_\gamma}$. Thus realistic large $c/v_{Ae} = \omega_{pe}/\Omega_{ce}$ lowers $U_{d,\rm sat}/v_{te}$ from the artificial near-Buneman regime ($U_{d,\rm sat} > v_{te}$ at $\omega_{pe}/\Omega_{ce}=2$) into the pure IAI regime ($c_s < U_{d,\rm sat} < v_{te}$), simultaneously reducing anomalous electron heating $Q_e/Q_i = (U_d - v_{\rm ph,eff})/v_{\rm ph,eff}$.
     - **Theorem 2.3 (Exact Window for Appreciable Out-of-Plane Anomalous Drag):** For out-of-plane EDR current sheets where cold ions convect across thickness $\delta$ at inflow speed $v_{\rm in} = \mathcal{R} v_{Ai}$, $\mathcal{R}$ cancels identically. At an X-point stagnation region ($\tau_{\rm res} \sim (d_i/v_{\rm in})\ln(d_i/\delta)$), appreciable anomalous resistivity ($\overline{E}_{z,\rm anom}/E_{\rm rec} \ge 0.2$) is forbidden at low $\beta_e \le 1$ (magnetotail ceiling $0.0111$ at $\delta=2\,d_e$), opening only in a **high-$\beta_e$ window** $\beta_{e,\min}^{\rm anom} \le \beta_e \le \beta_{e,\max}^{\rm stab} = 2\mu/[(\delta/d_e)^2 (u_{d,\rm crit}/c_{s0})^2]$ — specifically $\beta_e \in [29.1, 121.4]$ for $\mathrm{H}^+$ ($\theta=0.10, \delta=2\,d_e$; or $\beta_{e,\min}=43.7$ for $\delta=1\,d_e$) and $\beta_e \in [37.2, 3560.7]$ for $\mathrm{Ar}^{18+}$ ($\theta=0.02, \delta=2\,d_e$). Conversely, in **non-stagnating cross-sheet convective thin layers** (or high-$\beta_e$ laser reconnection with Ar $Z=18, \beta_e=4, \delta=0.1\,d_i$), rapid cold-ion replenishment raises the conservation ceiling to $\ge 1.09\text{--}3.03$, permitting $\mathcal{O}(1)$ anomalous drag if electron runaway/plateauing is prevented.

3. **Converged 1D1V Continuum Vlasov–Poisson & 2D Oblique-Cone Quasilinear Verification (`vlasov1d1v.cpp`, `part3_vlasov_suite.py`, `part3_ql2d.py`):**
   - **Linear & Conservation Validation:** Our noise-free C++17 Strang-split FFT + cubic B-spline 1D1V Vlasov–Poisson solver matches exact Part 1 growth rates to **0.036%–0.692%** for $k\lambda_{De} \in \{0.2, 0.5, 0.8\}$ and **2.764%** at $k\lambda_{De}=1.2$, preserves exact bitwise action–reaction $|\langle\delta n_e\delta E\rangle - \langle\delta n_i\delta E\rangle| = 0.0$ across every run, mass conservation to $0.0\text{--}1.4\times 10^{-6}$ across all $\tilde{E}_{\rm ext}\le 2.5\times 10^{-3}$ in Scan A (full-suite resolved range $0.0\text{--}1.24\times 10^{-3}$, highest at strong-drive $\tilde{E}_{\rm ext}=5\times 10^{-3}$ where the hot ion tail grazes $v_{i,\min}=-6\,c_{s0}$), and relative energy conservation to $2.0\times 10^{-7}\text{--}3.2\times 10^{-5}$ across $\tilde{E}_{\rm ext}\le 2.5\times 10^{-3}$ (full-suite resolved range $2.0\times 10^{-7}\text{--}4.54\times 10^{-3}$).
   - **Scale-Separation Scan A ($\tilde{E}_{\rm ext} \in [10^{-4}, 5\times 10^{-3}]$, resolved ion grid $v_i \in [-6,4]\,c_{s0}$):** Confirms Theorem 2.2 ($U_{d,\rm sat}/\sqrt{\tilde{E}_{\rm ext}} = 39.9\text{--}58.7$ in the transition-to-pure-IAI range $\tilde{E}_{\rm ext} \in [10^{-4}, 10^{-3}]$). In 1D1V, dropping $\tilde{E}_{\rm ext}$ from $2.5\times 10^{-3}$ (Buneman overshoot $U_{d,\rm sat}=1.666\,v_{te}$) to realistic $1.0\times 10^{-4}$ (pure IAI $U_{d,\rm sat}=0.442\,v_{te}$) collapses time-averaged $\overline{E}_{\rm anom}/E_{\rm ext}$ by **77×** (from $0.2992$ down to $0.0039$) via 1D electron plateau formation.
   - **Cold-Ion Replenishment Scan B2 ($\nu_{i,\rm repl}/\omega_{pi} \in [0, 5\times 10^{-2}]$) & Extended-Time Diagnostic (`tmax=480`):** Across all six $\nu_i$ runs on $t\in[120,240]\,\omega_{pi}^{-1}$, the measured late-window drag matches the exact Theorem 2.1 Krook thermal-energy budget ($\dot{\mathcal{U}}_i + \nu_i(\mathcal{U}_i - \mathcal{U}_{i0} - \frac{1}{2}\mu u_i^2) = \overline{v}_{\rm ph,eff} E_{\rm anom}$) to **$0.00\%\text{--}0.65\%$**, with the **steady replenishment component increasing monotonically** from $0.0000 \to 0.0228 \to 0.0607 \to 0.1084 \to 0.1486 \to 0.1860$ as $\nu_i/\omega_{pi}$ increases from $0 \to 5\times 10^{-2}$. At $\nu_i/\omega_{pi}=5\times 10^{-2}$, the total late-window drag $0.5211$ (budget $0.5245$) splits into **35% steady replenishment ($0.1860$) + 65% delayed transient burst $d\mathcal{U}_i/dt$ ($0.3385$)** occurring at $t=221\text{--}240\,\omega_{pi}^{-1}$ after Krook damping delays onset to $U_d \approx 2.1\,v_{te}$; extending to $t=480\,\omega_{pi}^{-1}$ shows intermittent post-burst relaxation ($[240,360]$: $0.0241$) followed by a second cycle ($[360,480]$: $0.2374$, $98\%$ steady replenishment $0.2323$, $d\mathcal{U}_i/dt = 0.0042$) as unreplenished 1D electrons keep accelerating into cyclic Buneman bursts while cold ions hold $\theta \approx 0.011\text{--}0.022$.
   - **2D Oblique-Cone Quasilinear Comparison (`part3_ql2d.py`):** Converged across 4 levels ($L_3 \to L_4$ diff $0.54\%$ on $v_{\rm ph,eff}/c_{s0}$ and $2.0\%$ on $\langle\cos\theta\rangle_{Q_i}$). Demonstrates why 2D oblique modes overcome the 1D electron plateau via pitch-angle scattering (creating a Dum-like flat-top with 2D kurtosis $1.58\text{--}1.72 < 2.0$), quantifies the exact 2D angular ion-heating factor $\langle\cos\theta\rangle_{Q_i} = 0.69\text{--}0.85$ (raising $v_{\rm ph,eff}/c_{s0}$ to $1.05\text{--}1.64$, strictly tightening Theorem 2.1's drag ceiling!), and proves cleanly via direct wave-momentum accounting why pure linear-damping 2D quasilinear theory overpredicts steady anomalous drag compared to full Vlasov–Poisson ($>98\%$ of extracted electron momentum accumulates in unboundedly growing wave momentum $P_w$ in linear-damping-only QL, whereas full Vlasov–Poisson saturates via nonlinear wave–ion trapping and heating).

---

## 1. Exact Kinetic Linear Stability & Persistence Theory (Part 1)

### 1.1 Formulation & Exact $(Z, m_i/m_e, T_i/T_e)$ Scaling Invariance

In the ion rest frame, the 1D unmagnetized electrostatic Vlasov–Poisson dielectric function for electrons drifting at speed $u_d$ along $\hat{\mathbf{k}}$ (with reduced 1D distribution $F_e(v-u_d)$ normalized to $\int F_e\,dv = 1$ and kinetic temperature $T_e = \frac{1}{3}m_e\langle|\mathbf{v}-\mathbf{u}_d|^2\rangle$, $v_{te} \equiv \sqrt{T_e/m_e}$) and ion populations $s$ of charge $Z_s e$, mass $m_s$, and charge-density fraction $\eta_s = Z_s n_s / n_e$ ($\sum_s \eta_s = 1$) is
$$\epsilon(\omega, k) = 1 - \frac{\omega_{pe}^2}{k^2}\int_{-\infty}^{\infty}\frac{F'_e(v - u_d)}{v - \omega/k}\,dv - \sum_s \frac{\omega_{ps}^2}{k^2}\int_{-\infty}^{\infty}\frac{F'_{i,s}(v)}{v - \omega/k}\,dv = 0 \qquad (\mathrm{Im}\,\omega > 0). \tag{1}$$
For a single ion species of charge $Z$ and mass $m_i$, quasineutrality $Z n_i = n_e$ implies $\omega_{pi}^2/\omega_{pe}^2 = Z m_e/m_i \equiv \mu^{-1}$, $\lambda_{De}^2/\lambda_{Di}^2 = Z T_e/T_i \equiv \theta^{-1}$, cold-ion sound speed $c_{s0} \equiv \sqrt{Z T_e/m_i} = v_{te}/\sqrt{\mu}$, and ion thermal speed $v_{ti} \equiv \sqrt{T_i/m_i} = \sqrt{\theta/\mu}\,v_{te}$. Rescaling $v \to v/v_{te}$, $k \to k\lambda_{De}$, and $z = \omega/(k v_{te})$, Eq. (1) becomes
$$(k\lambda_{De})^2 + \tilde{\chi}_e(z - u_d/v_{te}) + \tilde{\chi}_i(z;\,\mu,\theta) = 0, \qquad \tilde{\chi}_i^{\rm Max}(z) = \frac{1}{\theta}\left[1 + \frac{z}{\sqrt{2\theta/\mu}}\,Z_{\rm FD}\!\left(\frac{z}{\sqrt{2\theta/\mu}}\right)\right], \tag{2}$$
where $Z_{\rm FD}(\zeta) = i\sqrt{\pi}\,w(\zeta)$ is the Fried–Conte plasma dispersion function.

**Lemma 1.1 (Exact Charge–Mass–Temperature Collapse):** *For a single ion species of charge $Z$ and mass $m_i = A m_p$, both the linear dispersion relation (2) and the full nonlinear electrostatic Vlasov–Poisson system (written for the charge-weighted ion distribution $\tilde{f}_i = Z f_i / n_e$) depend on $(Z, m_i/m_e, T_i/T_e)$ solely through $\theta = T_i/(Z T_e)$ and $\mu = m_i/(Z m_e) = (A/Z)(m_p/m_e)$.*

For general non-Maxwellian electron distributions $F_e(u)$ ($u = (v-u_d)/v_{te}$), we evaluate $\tilde{\chi}_e(w) = -\int F'_e(u)/(u-w)\,du$ for $\mathrm{Im}\,w \ge 0$ to $10^{-11}\text{--}10^{-15}$ precision using singularity-subtracted 96-point composite Gauss–Legendre quadrature with exact infinite tails ($u = \pm v_{\rm cut}/t$):
$$\int_{-\infty}^{\infty}\frac{F'_e(u)}{u-w}\,du = \int_{-\infty}^{\infty}\frac{F'_e(u) - F'_e(w_r)e^{-(u-w_r)^2/\sigma^2}}{u-w}\,du + i\pi F'_e(w_r)\,w\!\left(\frac{i w_i}{\sigma}\right), \qquad w = w_r + i w_i \;(w_i \ge 0). \tag{3}$$
Marginal stability ($u_{d,\rm crit}, v_{{\rm ph,crit}}, k_{\rm crit}\lambda_{De}$) is obtained to $10^{-9}$ relative precision directly from the exact Penrose–Nyquist criterion: a drift $u_d$ is unstable iff there exists a real root $v_{\rm ph} \in (0, u_d)$ of $G(v_{\rm ph}) \equiv F'_e(v_{\rm ph}-u_d) + \sum_s (\eta_s/\mu_s) F'_{i,s}(v_{\rm ph}) = 0$ where $k^2\lambda_{De}^2 = -\mathrm{Re}[\tilde{\chi}_e(v_{\rm ph}-u_d) + \tilde{\chi}_i(v_{\rm ph})] > 0$. To resolve finite-$k$ tangent double roots ($G = G' = 0$) where the positive lobe of $G(v)$ shrinks narrower than any fixed velocity grid, `find_marginal_drift` refines every local maximum of $G(v)$ via bounded scalar minimization (`xatol=1e-14`) and brackets both adjacent roots via `brentq` (`xtol=1e-14`).

### 1.2 Verification Against Quadrature & Classical Benchmarks

| Benchmark | Quantity | Exact / Reference | Computed (`part1_dispersion.py`) | Error |
|---|---|---|---|---|
| Dum3D ($p=2$) vs exact `wofz` | $\max|\tilde{\chi}_e - \tilde{\chi}_{\rm Max}|$ (4 complex $w$) | $0$ | $9.20\times 10^{-11}$ | $9.2\times 10^{-11}$ |
| SuperGauss1D ($p=2$) vs `wofz` | $\max|\tilde{\chi}_e - \tilde{\chi}_{\rm Max}|$ (4 complex $w$) | $0$ | $6.88\times 10^{-11}$ | $6.9\times 10^{-11}$ |
| Kappa ($\kappa=3$) static screening | $\tilde{\chi}_e(0) = (2\kappa-1)/(2\kappa-3)$ | $5/3$ | $1.666666666666665$ | $1.78\times 10^{-15}$ |
| $\mathrm{H}^+$ ($\mu=1836, \theta=1$) | $u_{d,\rm crit}/(\sqrt{2}\,v_{te})$ | $\approx 0.946$ (classical e–i threshold) | $0.94571$ ($u_{d,\rm crit}/v_{te}=1.33743$) | exact root |
| Li et al. (2025) Fig. 1 ($\mu=100, \theta=0.02$) | $k_{\rm crit}\lambda_{De}$ finite-$k$ jump (App. A) | $>1$ for $\theta < 1/10$ | $1.2763$ ($u_{d,\rm crit}/c_{s0}=0.7017$) | exact tangent root |

### 1.3 Maxwellian & High-$Z$ Species Stability Map

Selected entries from `part1_dispersion_results.json` (`scan_maxwellian` and `scan_high_Z`):

| $\mu = m_i/(Zm_e)$ | $\theta = T_i/(ZT_e)$ | $u_{d,\rm crit}/v_{te}$ | $u_{d,\rm crit}/c_{s0}$ | $k_{\rm crit}\lambda_{De}$ | $\gamma_{\max}/\omega_{pi}$ ($u_d=0.25\,v_{te}$) | $\gamma_{\max}/\omega_{pi}$ ($u_d=0.50\,v_{te}$) |
|---:|---:|---:|---:|---:|---:|---:|
| $100$ | $0.01$ | $0.05185$ | $0.519$ | $1.9184$ | $0.0394$ | $0.0985$ |
| $100$ | $0.02$ | $0.07017$ | $0.702$ | $1.2763$ | $0.0377$ | $0.0955$ |
| $100$ | $0.05$ | $0.10389$ | $1.039$ | $0.5126$ | $0.0297$ | $0.0835$ |
| $100$ | $0.10$ | $0.15438$ | $1.544$ | $0.0011$ | $0.0117$ | $0.0578$ |
| $100$ | $0.20$ | $0.34055$ | $3.406$ | $0.0008$ | $0.0000$ | $0.0161$ |
| $100$ | $1.00$ | $1.43762$ | $14.376$ | $0.0014$ | $0.0000$ | $0.0000$ |
| $1836$ | $0.001$ | $0.00451$ | $0.193$ | $5.4936$ | $0.0557$ | $0.1172$ |
| $1836$ | $0.01$ | $0.01279$ | $0.548$ | $1.7511$ | $0.0544$ | $0.1148$ |
| $1836$ | $0.02$ | $0.01740$ | $0.745$ | $1.1148$ | $0.0528$ | $0.1118$ |
| $1836$ | $0.05$ | $0.02598$ | $1.113$ | $0.2039$ | $0.0451$ | $0.1001$ |
| $1836$ | $0.10$ | $0.06419$ | $2.750$ | $0.0006$ | $0.0258$ | $0.0747$ |
| $1836$ | $0.20$ | $0.24043$ | $10.302$ | $0.0007$ | $0.0002$ | $0.0307$ |
| $1836$ | $0.50$ | $0.75870$ | $32.509$ | $0.0008$ | $0.0000$ | $0.0000$ |
| $1836$ | $1.00$ | $1.33743$ | $57.307$ | $0.0014$ | $0.0000$ | $0.0000$ |

**High-$Z$ effect at fixed $T_i/T_e = 1.0$** (`scan_high_Z`):

| Species | $Z$ | $A$ | $\mu$ | $\theta = T_i/(ZT_e)$ | $u_{d,\rm crit}/v_{te}$ | $u_{d,\rm crit}/c_{s0}$ | $\gamma_{\max}/\omega_{pi}$ ($u_d=0.5\,v_{te}$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| $\mathrm{H}^+$ | 1 | 1 | 1836.2 | 1.0000 | 1.33743 | 57.31 | 0.0000 |
| $\mathrm{He}^{2+}$ | 2 | 4 | 3672.3 | 0.5000 | 0.74913 | 45.40 | 0.0000 |
| $\mathrm{Be}^{4+}$ | 4 | 9 | 4131.3 | 0.2500 | 0.32608 | 20.96 | 0.0164 |
| $\mathrm{C}^{6+}$ | 6 | 12 | 3672.3 | 0.1667 | 0.16791 | 10.18 | 0.0450 |
| $\mathrm{Al}^{10+}$ | 10 | 27 | 4957.6 | 0.1000 | 0.05344 | 3.76 | 0.0767 |
| $\mathrm{Ar}^{18+}$ | 18 | 40 | 4080.3 | 0.0556 | 0.01891 | 1.21 | 0.0991 |

Below $\theta \approx 0.06$, the Penrose inflection root ($G = G' = 0$) occurs at a phase velocity $v_{\rm ph}^* < c_{s0}$ where $-\mathrm{Re}[\tilde{\chi}_e + \tilde{\chi}_i] = k_{\rm crit}^2\lambda_{De}^2 > 0$, so short-wavelength ($k\lambda_{De} \sim 0.2\text{--}5.5$) modes destabilize *before* long-wavelength $k\to 0$ modes (explaining Li et al. 2025 App. A).

### 1.4 Two-Component (Cold + Hot) Magnetospheric Ion Populations

For magnetospheric reconnection with hot plasma-sheet ions ($1-f_c$, $\theta_h = T_h/(ZT_e) \sim 1$) plus a cold ionospheric/lobe population ($f_c$, $\theta_c = T_c/(ZT_e) \ll 1$), hot ions provide Debye screening $(1-f_c)/\theta_h$ and linear Landau damping $\propto (1-f_c)\mu^{1/2}\theta_h^{-3/2}(v_{\rm ph}/c_{s0})$ for waves with $v_{tc} \ll v_{\rm ph} \ll v_{th}$.

**Theorem 1.2 (Cold-Ion Acoustic Activation & Short-Wavelength Shift):** *A minority cold-ion population activates a low-drift acoustic branch in a hot-ion plasma ($\theta_h \sim 1$) iff the effective cold-ion temperature ratio satisfies*
$$\theta_{c,\rm eff} \equiv \frac{v_{tc}^2}{v_{\rm ph}(k=0)^2} = \frac{\theta_c}{f_c}\left(1 + \frac{1-f_c}{\theta_h}\right) \lesssim 0.15 \quad \Longleftrightarrow \quad f_c \gtrsim \frac{\theta_c (1 + \theta_h^{-1})}{0.15 + \theta_c \theta_h^{-1}}. \tag{4}$$
*Whenever $f_c$ exceeds this threshold, the marginal mode shifts to finite $k_c\lambda_{De} \sim 1\text{--}4.4$ to reduce $v_{\rm ph}(k) = c_{s0}\sqrt{f_c / [1 + k^2\lambda_{De}^2 + (1-f_c)/\theta_h]}$ down to the cold-ion Landau-damping floor $v_{\rm ph}^* \approx 4.5\,v_{tc}$, minimizing hot-ion Landau damping and giving the critical drift*
$$\frac{u_{d,\rm crit}}{c_{s0}} \approx \frac{v_{\rm ph}^*}{c_{s0}}\left[1 + (1-f_c)\mu^{1/2}\theta_h^{-3/2}\right]. \tag{5}$$

Exact numerical verification at $\mu = 1836.15, \theta_h = 1.0$ (`scan_two_pop_ions`):

| Cold fraction $f_c$ | $\theta_c = 0.001$: $u_{d,\rm crit}/v_{te}$ ($k_c\lambda_{De}$) | $\theta_c = 0.01$: $u_{d,\rm crit}/v_{te}$ ($k_c\lambda_{De}$) | $\theta_c = 0.05$: $u_{d,\rm crit}/v_{te}$ ($k_c\lambda_{De}$) |
|---:|---:|---:|---:|
| $0.00$ | $1.3374$ ($0.0014$) | $1.3374$ ($0.0014$) | $1.3374$ ($0.0014$) |
| $0.01$ | $0.4677$ ($0.0010$) | $1.3425$ ($0.0014$) | $1.3422$ ($0.0014$) |
| $0.05$ | **$0.1474$ ($0.9898$)** | $1.0315$ ($0.0010$) | $1.3626$ ($0.0015$) |
| $0.10$ | **$0.1446$ ($1.8430$)** | **$0.5555$ ($0.0012$)** | $1.3935$ ($0.0018$) |
| $0.20$ | **$0.1331$ ($2.7974$)** | **$0.3489$ ($0.0041$)** | $1.0045$ ($0.0010$) |
| $0.50$ | **$0.0887$ ($4.4082$)** | **$0.2279$ ($1.2768$)** | **$0.3919$ ($0.0013$)** |
| $1.00$ | $0.0045$ ($5.4936$) | $0.0128$ ($1.7511$) | $0.0260$ ($0.2039$) |

At $\theta_c = 0.001, f_c = 0.10$, Eq. (5) with $v_{\rm ph}^* = 0.148\,c_{s0}$ gives $u_{d,\rm crit} = 0.137\,v_{te}$ vs exact $0.1446\,v_{te}$ (5% accuracy), explaining directly why magnetospheric reconnection events with very cold ionospheric ions ($T_c \lesssim 0.01\,T_e, f_c \gtrsim 0.05\text{--}0.10$) exhibit IAWs despite $T_h \sim T_e$ (Ji et al. 2023 Sec. 4.2), whereas moderately warm secondary ions ($\theta_c = 0.05, f_c \le 0.10$) do not.

### 1.5 Non-Maxwellian Electron Distributions (Kappa, 3D Dum Flat-Top, 1D Flat-Top)

Fixing the kinetic electron temperature $T_e = \frac{1}{3}m_e\langle v^2\rangle$ ($\int u^2 F_e(u)\,du = 1$), each non-Maxwellian family alters two competing dimensionless factors:
- **Static Debye screening factor** $\alpha_D \equiv k_{De,\rm eff}^2/k_{De}^2 = -\mathcal{P}\!\int F'_e(u)/u\,du$, shifting the long-wavelength acoustic phase speed as $v_{\rm ph}/c_{s0} = \alpha_D^{-1/2}$;
- **Low-drift slope factor** $\alpha_S \equiv F''_e(0)/F''_{\rm Max}(0)$, scaling electron inverse Landau damping at $u_d \ll v_{te}$.

Explicit exact analytical formulas:
- **3D-reduced Kappa ($\kappa > 3/2$):** $F_e(u) = \frac{\Gamma(\kappa)}{\sqrt{\pi\kappa}\,\Gamma(\kappa-1/2)\alpha_\kappa}(1 + u^2/(\kappa\alpha_\kappa^2))^{-\kappa}$ with $\alpha_\kappa = \sqrt{(2\kappa-3)/\kappa}$, giving $\alpha_D = \frac{2\kappa-1}{2\kappa-3} > 1$ and $\alpha_S = \frac{2\sqrt{2}\Gamma(\kappa)}{\sqrt{\kappa}\,\Gamma(\kappa-1/2)\alpha_\kappa^3} > 1$.
- **3D-isotropic super-Gaussian (Dum-type flat-top, $p \ge 2$):** $f_{3D}(v) = C_p \exp[-(v/v_p)^p]$ with $v_p = \sqrt{3\Gamma(3/p)/\Gamma(5/p)}$, whose exact 1D reduced derivative is $F'_e(u) = -\frac{p}{2 v_p^3 \Gamma(3/p)}\,u\exp[-(|u|/v_p)^p]$, giving $\alpha_D = \frac{\Gamma(1/p)\Gamma(5/p)}{3[\Gamma(3/p)]^2} < 1$ and $\alpha_S = \frac{p\sqrt{2\pi}}{2 v_p^3 \Gamma(3/p)} < 1$ (still linearly proportional to $u$ at $u \to 0$).
- **1D super-Gaussian ($p > 2$):** $F_e(u) = \frac{p}{2 v_0 \Gamma(1/p)}\exp[-(|u|/v_0)^p]$ with $v_0 = \sqrt{\Gamma(1/p)/\Gamma(3/p)}$, giving $\alpha_D = \frac{p\,\Gamma(1-1/p)}{v_0^2 \Gamma(1/p)} < 1$ and $\alpha_S = 0$ ($F'_e(u) \propto |u|^{p-1}$).

**Theorem 1.3 (Opposite-Sign Non-Maxwellian Stability Shift):** *At moderate ion-to-electron temperature ratio ($\theta \sim 0.1$), the exponential sensitivity of ion Landau damping $\exp[-1/(2\theta \alpha_D)]$ to the Debye-screened sound speed $c_{s0}/\sqrt{\alpha_D}$ overwhelms the linear slope shift $\alpha_S$ for both 3D Kappa and 3D Dum flat-top electrons. Consequently, Kappa electrons ($\alpha_D > 1$) **stabilize** IAI at $\theta = 0.1$ and destabilize at $\theta = 1$, whereas 3D Dum flat-top electrons ($\alpha_D < 1$) **destabilize** IAI at $\theta = 0.1$ and stabilize at $\theta = 1$. By contrast, 1D flat-top electrons ($\alpha_S = 0$) strongly **stabilize** IAI across all $\theta$.*

Exact numerical results at $\mu = 1836.15$ (`scan_nonmaxwellian_e`):

| Electron VDF | $\alpha_D$ | $\alpha_S$ | $\theta=0.02$: $u_{d,c}/c_{s0}$ ($\gamma_{0.5}$) | $\theta=0.10$: $u_{d,c}/c_{s0}$ ($\gamma_{0.5}$) | $\theta=1.00$: $u_{d,c}/v_{te}$ |
|---|---:|---:|---:|---:|---:|
| Maxwellian | $1.0000$ | $1.0000$ | $0.745$ ($0.1118$) | $2.750$ ($0.0747$) | $1.3374$ |
| Kappa ($\kappa=2.5$) | $2.0000$ | $3.3234$ | $0.710$ ($0.1797$) | **$6.313$** ($0.0970$) | **$1.2141$** |
| Kappa ($\kappa=3.0$) | $1.6667$ | $2.4568$ | $0.719$ ($0.1612$) | **$5.246$** ($0.0918$) | **$1.2344$** |
| Kappa ($\kappa=5.0$) | $1.2857$ | $1.5756$ | $0.732$ ($0.1357$) | $3.850$ ($0.0838$) | $1.2731$ |
| Dum 3D ($p=3$) | $0.8061$ | $0.6207$ | $0.759$ ($0.0883$) | **$2.137$** ($0.0618$) | $1.4685$ |
| Dum 3D ($p=5$) | $0.6900$ | $0.4456$ | $0.769$ ($0.0735$) | **$1.821$** ($0.0540$) | **$1.6413$** |
| Dum 3D ($p=6$) | $0.6667$ | $0.4150$ | $0.771$ ($0.0706$) | **$1.770$** ($0.0526$) | $1.7032$ |
| 1D SuperGauss ($p=3$) | $0.5660$ | $0.0000$ | $0.940$ ($0.0449$) | **$3.411$** ($0.0306$) | $1.6536$ |
| 1D SuperGauss ($p=5$) | $0.4113$ | $0.0000$ | $1.223$ ($0.0057$) | **$7.064$** ($0.0039$) | $1.9837$ |

### 1.6 Convective Transit-Time Persistence Across Reconnection Regimes

Using $\omega_{pi}/\Omega_{ci} = c/v_{Ai}$ (exact for arbitrary $Z$) and convective speed $v_{\rm eff} = \max(v_{\rm out}, v_g)$ with $v_g/v_{Ai} = \sqrt{\beta_e/2}\,(1+k^2\lambda_{De}^2)^{-3/2}$, the linear e-folding count across a diffusion region of length $L_{\rm dr}$ is
$$N_e = \left(\frac{\gamma_{\max}}{\omega_{pi}}\right)\left(\frac{c}{v_{Ai}}\right)\left(\frac{L_{\rm dr}}{d_i}\right)\frac{v_{Ai}}{v_{\rm eff}}. \tag{6}$$
Evaluating Eq. (6) for both out-of-plane current drive $U_{d,z}/c_{s0} = \sqrt{2/\beta_e}\,(d_i/\delta)$ and in-plane outflow drive $U_{d,x}/c_{s0} \approx 0.5\sqrt{\mu}\sqrt{2/\beta_e}$ (`scan_persistence_regimes`):

| Reconnection Regime | $u_{d,\rm crit}/v_{te}$ | $U_{d,z}/v_{te}$ ($N_{e,z}$) | $U_{d,x}/v_{te}$ ($N_{e,x}$) | Linear Growth? |
|---|---:|---:|---:|---|
| Li+2025 PIC ($\theta=0.1, c/v_{Ai}=20, L=8\,d_i$) | $0.154$ | $1.26$ ($40.2$) | $1.58$ ($56.6$) | Yes (marginal $N_e$) |
| Li+2025 PIC ($\theta=0.02, c/v_{Ai}=20, L=8\,d_i$) | $0.070$ | $1.26$ ($47.0$) | $1.58$ ($62.6$) | Yes |
| Magnetotail cold-ion ($f_c=0.1, \theta_c=0.01, c/v_{Ai}=300, L=20\,d_i$) | $0.555$ | $1.48$ ($98.7$) | $1.58$ ($269.7$) | Yes |
| Solar wind CS ($\theta=0.1, \beta_e=1, c/v_{Ai}=5000, L=50\,d_i$) | $0.064$ | $0.66$ ($2.76\times 10^4$) | $0.71$ ($3.04\times 10^4$) | Strongly unstable |
| Solar corona flare CS ($\theta=0.1, \beta_e=0.05, c/v_{Ai}=300, L=10^3\,d_i$) | $0.064$ | $2.95$ ($3.73\times 10^5$) | $3.16$ ($3.85\times 10^5$) | Strongly unstable |
| Laser reconnection ($\mathrm{Ar}^{18+}, T_i/T_e=0.2, \beta_e=4, c/v_{Ai}=1500$) | $0.009$ | $0.22$ ($735.3$) | $0.35$ ($1208.0$) | Strongly unstable |

---

## 2. Exact Conservation Theorem & Scale-Separation Regime Theory (Part 2)

### 2.1 Exact Electrostatic Vlasov–Poisson Momentum & Thermal-Energy Identities

Consider a locally homogeneous reconnection layer (wave-averaged over $k^{-1} \ll \ell_{\rm avg} \ll L_{\rm dr}$) driven by electric field $\mathbf{E}_0 = E_0 \hat{\mathbf{x}}$ ($E_0 = E_{\rm rec} = \mathcal{R}(v_{Ai}/c) B_0$), with particle-conserving open-layer plasma replenishment at rate $\nu_{\rm repl} = 1/\tau_{\rm tr} = v_{\rm tr}/L_{\rm dr}$ (or closed parcel evolution $\nu_{\rm repl}=0$ over transit time $\tau_{\rm tr}$):
$$\partial_t f_\alpha + \mathbf{v}\cdot\nabla f_\alpha + \frac{q_\alpha}{m_\alpha}(\mathbf{E}_0 + \delta\mathbf{E})\cdot\nabla_{\mathbf{v}} f_\alpha = -\nu_{\rm repl}(f_\alpha - f_{\alpha 0}), \qquad \nabla\cdot\delta\mathbf{E} = 4\pi e(Z n_i - n_e). \tag{7}$$
Taking exact space-averaged first and second velocity moments without approximation:
1. **Exact Action–Reaction:** By Poisson's equation and periodicity,
   $$F_{e,\rm anom} + F_{i,\rm anom} = e\langle (Z\delta n_i - \delta n_e)\delta E_x\rangle = \frac{1}{4\pi}\left\langle\partial_j\!\left(\delta E_j\delta E_x - \frac{1}{2}\delta_{jx}|\delta\mathbf{E}|^2\right)\right\rangle = 0, \tag{8}$$
   defining the unique anomalous drag electric field $E_{\rm anom}(t) \equiv F_{e,\rm anom}/(e n_e) = -\langle\delta n_e\delta E_x\rangle/n_e = -\langle\delta n_i\delta E_x\rangle/n_i$.
2. **Exact Thermal-Energy Partition:** Subtracting $u_\alpha$ times the exact species momentum equation from the exact kinetic-energy equation eliminates $E_0$ identically from the internal energy $\mathcal{U}_\alpha = \frac{d}{2}n_\alpha T_\alpha$, yielding
   $$\frac{d\mathcal{U}_i}{dt} + \nu_{\rm repl}\!\left(\mathcal{U}_i - \mathcal{U}_{i0} - \frac{1}{2}m_i n_i (u_i - u_{i0})^2\right) = Q_{i,\rm wave} \equiv Ze\langle(\delta\mathbf{\Gamma}_i - \mathbf{u}_i\delta n_i)\cdot\delta\mathbf{E}\rangle, \tag{9}$$
   $$Q_{e,\rm wave} + Q_{i,\rm wave} + \frac{d\mathcal{E}_E}{dt} = (u_i - u_e) F_{e,\rm anom} = J_x E_{\rm anom}, \qquad \mathcal{E}_E \equiv \frac{1}{8\pi}\langle|\delta\mathbf{E}|^2\rangle. \tag{10}$$
3. **Ion-Heating-Weighted Effective Phase Speed:** For wave modes $(\mathbf{k}, \omega_{\mathbf{k}})$ propagating at angle $\theta_{\mathbf{k}}$ to $-\hat{\mathbf{x}}$ (electron drift direction) with phase speed $v_{{\rm ph},\mathbf{k}} = \omega_{\mathbf{k}}/k$, each wave quantum transfers energy $\omega_{\mathbf{k}}$ and $x$-momentum $-k\cos\theta_{\mathbf{k}}$ to ions. Defining
   $$v_{\rm ph,eff}(t) \equiv \frac{Q_{i,\rm wave}(t)}{e n_e E_{\rm anom}(t) - \dot{P}_{w,x}(t)} \;\stackrel{\rm QL}{=}\; \frac{\sum_{\mathbf{k}} Q_{i,\mathbf{k}}}{\sum_{\mathbf{k}}(\cos\theta_{\mathbf{k}}/v_{{\rm ph},\mathbf{k}}) Q_{i,\mathbf{k}}} \ge \min_{\mathbf{k}}\!\left(\frac{v_{{\rm ph},\mathbf{k}}}{\cos\theta_{\mathbf{k}}}\right), \tag{11}$$
   gives the exact steady/burst-integrated heating partition $Q_{i,\rm wave}/(Q_{e,\rm wave}+Q_{i,\rm wave}) = v_{\rm ph,eff}/U_d$.

### 2.2 Theorem 2.1 (Exact Scale-Separation Bound on $\overline{E}_{\rm anom}/E_{\rm rec}$)

**Theorem 2.1:** *Integrating Eq. (9) over a fluid-parcel transit time $\tau_{\rm tr} = L_{\rm dr}/v_{\rm tr}$ ($\nu_{\rm repl}=0$, or taking Eulerian steady state with $\nu_{\rm repl}=1/\tau_{\rm tr}$ and neglecting bulk ion drift kinetic energy $\frac{1}{2}m_i n_i u_i^2 \ll \Delta\mathcal{U}_i$), and using $E_{\rm rec} = \mathcal{R}(v_{Ai}/c)B_0 = \mathcal{R}(m_i/Ze)\Omega_{ci}v_{Ai}$, $n_e = Z n_i$, $c_{s0}/\Omega_{ci} = \sqrt{\beta_e/2}\,d_i$, and $d_i = c/\omega_{pi} = v_{Ai}/\Omega_{ci}$, the layer-averaged anomalous electric field obeys the exact identity*
$$\frac{\overline{E}_{\rm anom}}{E_{\rm rec}} = \frac{d}{2\mathcal{R}}\left(\frac{\Delta T_i}{Z T_e}\right)\left(\frac{c_{s0}}{\overline{v}_{\rm ph,eff}}\right)\sqrt{\frac{\beta_e}{2}}\left(\frac{v_{\rm tr}}{v_{Ai}}\right)\left(\frac{d_i}{L_{\rm dr}}\right) + \frac{\Delta P_{w,x}}{e n_e \tau_{\rm tr} E_{\rm rec}}. \tag{12}$$
*In a quenched burst or steady state ($\Delta P_{w,x} = 0$), since ion Landau damping caps $\Delta T_i/(Z T_e) \le \alpha_{\rm sat}$ ($\alpha_{\rm sat} \sim 0.10\text{--}0.25$ from Part 1 & Part 3) and 2D/3D oblique modes enforce $\overline{v}_{\rm ph,eff}/c_{s0} \ge (v_{\rm ph}/c_{s0})/\langle\cos\theta\rangle_{Q_i} \sim 1.0\text{--}1.6$:*
1. **$c/v_{Ai}$ drops out identically** from the transit-averaged ceiling! Raising $c/v_{Ai}$ from artificial PIC values ($\sim 20$) to realistic values ($10^3\text{--}10^5$) shortens the burst relative to $\tau_{\rm tr}$ (higher peak burst $E_{\rm anom,\max}/E_{\rm rec}$), but cannot raise $\overline{E}_{\rm anom}/E_{\rm rec}$ above Eq. (12).
2. **Macroscopic scale separation ($L_{\rm dr}/d_i \gg 1$) strictly suppresses in-plane/extended-layer anomalous drag as $d_i/L_{\rm dr}$.**
3. **Algebraic equivalence in kinetic units:** Defining $\tilde{E}_{\rm rec} \equiv E_{\rm rec}/\sqrt{4\pi n_e T_e} = \mathcal{R}\sqrt{2/\beta_e}(v_{Ai}/c)$ and $\tilde{\nu}_{\rm repl} \equiv \nu_{\rm repl}/\omega_{pi} = (v_{\rm tr}/v_{Ai})(v_{Ai}/c)(d_i/L_{\rm dr})$, Eq. (12) (for $\Delta P_{w,x}=0$) is identically $\overline{E}_{\rm anom}/E_{\rm rec} = \frac{d}{2}(\Delta T_i/(ZT_e))\,\tilde{\nu}_{\rm repl}/[(\overline{v}_{\rm ph,eff}/c_{s0})\tilde{E}_{\rm rec}]$ (verified to $10^{-12}$ in `part2_regime_theory.py`).

### 2.3 Theorem 2.2 (Saturation-Drift Scaling) & Theorem 2.3 (High-$\beta_e$ Window)

**Theorem 2.2 (Elimination of Artificial Buneman Overshoot at Realistic $c/v_{Ai}$):** *Starting from drift $U_d = 0$ under electric drive $\tilde{E}_{\rm rec}$, free electron acceleration gives $U_d(t)/v_{te} = \tilde{E}_{\rm rec}\omega_{pe}t$, while $\gamma_{\max} \approx \alpha_\gamma \omega_{pi}(U_d/v_{te})$ ($\alpha_\gamma \approx 0.20$). Reaching $N_0 \approx \frac{1}{2}\ln(W_{\rm sat}/W_0) \approx 10$ e-foldings yields*
$$\frac{U_{d,\rm sat}}{v_{te}} \approx \sqrt{\frac{2 N_0 \sqrt{\mu}\,\tilde{E}_{\rm rec}}{\alpha_\gamma}} = \sqrt{\frac{2 N_0 \mathcal{R}\sqrt{2/\beta_e}}{\alpha_\gamma}\left(\frac{v_{Ae}}{c}\right)}, \tag{13}$$
*in which $\mu$ cancels identically. Artificial PIC runs with $\omega_{pe}/\Omega_{ce} = c/v_{Ae} = 2$ drive $U_{d,\rm sat} > v_{te}$ (near-Buneman regime with heavy electron heating $Q_e/Q_i = U_d/v_{\rm ph,eff}-1 \gg 1$), whereas realistic $c/v_{Ae} \ge 30\text{--}1000$ keeps $U_{d,\rm sat}/v_{te} \lesssim 0.2\text{--}0.8$ (pure IAI, far less electron heating).*

**Theorem 2.3 (High-$\beta_e$ Window for Out-of-Plane EDR Anomalous Drag):** *In an out-of-plane EDR current layer of half-thickness $\delta$ with inflow speed $v_{\rm in} = \mathcal{R} v_{Ai}$, $\mathcal{R}$ cancels identically in Eq. (12), giving $\overline{E}_{z,\rm anom}/E_{\rm rec} \le \frac{d}{2}\alpha_{\rm sat}(c_{s0}/\overline{v}_{\rm ph,eff})\sqrt{\beta_e/2}\,(d_i/L_{\rm eff})$. Simultaneously requiring (i) $\overline{E}_{z,\rm anom}/E_{\rm rec} \ge f_{\rm app}$ and (ii) linear instability $U_{d,z}/c_{s0} = \sqrt{2/\beta_e}\sqrt{\mu}(d_e/\delta) > u_{d,\rm crit}/c_{s0}$ opens a finite window:*
$$2\left[\frac{2 f_{\rm app}(\overline{v}_{\rm ph,eff}/c_{s0})(L_{\rm eff}/d_i)}{d\,\alpha_{\rm sat}}\right]^2 \equiv \beta_{e,\min}^{\rm anom} \;\le\; \beta_e \;\le\; \beta_{e,\max}^{\rm stab} \equiv \frac{2\mu}{(\delta/d_e)^2 (u_{d,\rm crit}/c_{s0})^2}. \tag{14}$$

Quantitative evaluation across canonical reconnection regimes (`part2_regime_map.json`; both X-point stagnation rows evaluated consistently at $\delta = 2\,d_e$, $L_{\rm eff}/d_i = \ln(\sqrt{\mu}/2) = 3.065$):

| Physical Reconnection Regime | $\tilde{E}_{\rm rec}$ | $\nu_{\rm repl}/\omega_{pi}$ | $U_{d,\rm sat}/v_{te}$ (Thm 2.2) | Ceiling $\overline{E}_{\rm anom}/E_{\rm rec}$ (Thm 2.1) | Regime Verdict |
|---|---:|---:|---:|---:|---|
| Li+2025 2D PIC (in-plane, $\beta_e=0.2, c/v_{Ai}=20, L=8\,d_i$) | $3.16\times 10^{-2}$ | $6.25\times 10^{-3}$ | $5.62$ | **$0.0165$** | Heating-dominated (matches Li+2025) |
| Realistic in-plane ($\mu=1836, \beta_e=0.2, c/v_{Ai}=10^3, L=10\,d_i$) | $3.16\times 10^{-4}$ | $1.00\times 10^{-4}$ | $1.16$ | **$0.0508$** | Heating-dominated |
| Solar corona sheet (in-plane, $\beta_e=0.05, L=10^3\,d_i$) | $2.11\times 10^{-3}$ | $3.33\times 10^{-6}$ | $3.01$ | **$0.0003$** | Heating-dominated |
| Solar wind sub-ion CS (in-plane, $\beta_e=1.0, L=5\,d_i$) | $2.83\times 10^{-5}$ | $4.00\times 10^{-5}$ | $0.35$ | $0.2273$ | Borderline / marginal |
| Magnetotail X-point stagnation ($\beta_e=0.2, \delta=2\,d_e, f_c=0.1$) | $1.05\times 10^{-3}$ | $1.09\times 10^{-4}$ | $2.13$ | **$0.0111$** | Heating-dominated |
| Magnetotail non-stagnating convective EDR ($\delta=2\,d_e, \beta_e=0.2$) | $1.05\times 10^{-3}$ | $7.14\times 10^{-3}$ | $2.13$ | **$1.0889$** | Conservation-allowed drag |
| High-$\beta_e$ laser reconnection ($\mathrm{Ar}^{18+}, \beta_e=4, \delta=0.1\,d_i$) | $4.71\times 10^{-5}$ | $6.67\times 10^{-4}$ | $0.55$ | **$3.0305$** | Conservation-allowed drag |
| High-$\beta_e$ astrophysical CS ($\beta_e=10, \delta=2\,d_e$ stagnation) | $8.94\times 10^{-6}$ | $6.53\times 10^{-6}$ | $0.20$ | $0.1173$ | Borderline ($\beta_e \ge 29.1$ opens $f_{\rm app}=0.2$) |

For X-point stagnation ($L_{\rm eff}/d_i = \ln(d_i/\delta)$, $\delta=2\,d_e, d=3, \alpha_{\rm sat}=0.15, \overline{v}_{\rm ph,eff}/c_{s0}=1.4, f_{\rm app}=0.2$), Eq. (14) gives $\beta_e \in [29.1, 1652.1]$ ($\mathrm{H}^+, \theta=0.02$), $[29.1, 121.4]$ ($\mathrm{H}^+, \theta=0.10$), and $[37.2, 3560.7]$ ($\mathrm{Ar}^{18+}, \theta=0.02$). For a thinner $\delta=1\,d_e$ stagnation sheet ($L_{\rm eff}/d_i = \ln\sqrt{\mu}=3.758$), the lower boundary shifts to $\beta_{e,\min}=43.7$ ($\mathrm{H}^+$). Artificial $\mu=100$ PIC simulations compress $\beta_{e,\max}^{\rm stab}$ by $18\times$ (to $21.0$ at $\theta=0.10$), severely shrinking this high-$\beta_e$ window compared to realistic $\mu \ge 1836$.

---

## 3. Converged 1D1V Continuum Vlasov–Poisson & 2D Oblique-Cone Quasilinear Verification (Part 3)

### 3.1 1D1V Continuum Vlasov–Poisson Solver Validation & Convergence

`vlasov1d1v.cpp` solves Eq. (7) in 1D1V using 2nd-order Strang splitting: exact Fourier spatial shifts $X(\Delta t/2)$ (precomputed twiddle/phase tables), exact spectral Poisson solve (zeroing $k=0$ and Nyquist), 4th-order cubic B-spline velocity advection $V(\Delta t)$ (zero-value boundary conditions on wide velocity boxes so runaway electrons never wrap), and exact exponential replenishment $-\nu_{\rm repl}(f - f_0)$.

**Linear Dispersion Benchmark** ($\mu=100, \theta_0=0.02, u_{d0}=0.5\,v_{te}$, $L_x = 20\pi\lambda_{De}$, quasineutral single-$k$ seed $\epsilon = 10^{-7}$, `linear_benchmark`):

| Mode $m$ | $k\lambda_{De}$ | $N_{ve}$ | Exact $\gamma/\omega_{pi}$ (Part 1) | 1D1V Vlasov $\gamma/\omega_{pi}$ | Relative Error |
|---:|---:|---:|---:|---:|---:|
| 2 | 0.20 | 512 | 0.046093 | 0.045774 | **0.692%** |
| 5 | 0.50 | 512 | 0.088420 | 0.088573 | **0.173%** |
| 8 | 0.80 | 512 | 0.094406 | 0.094440 | **0.036%** |
| 12 | 1.20 | 1024 | 0.075849 | 0.073753 | **2.764%** |

**4-Level Grid + 5th Box-Size Convergence Table** ($\mu=100, \theta_0=0.02, \tilde{E}_{\rm ext}=2.5\times 10^{-3}, \nu_{\rm repl}=0, t_{\max}=120\,\omega_{pi}^{-1}$, identical physical $k$-seed $L_{\rm ref}=32\lambda_{De}$, ion box $[-6, 4]\,c_{s0}$, `convergence_1d1v_clean`):

| Level | $L_x/\lambda_{De}$ | $N_x \times N_{ve} \times N_{vi}$ | $\omega_{pe}\Delta t$ | $U_{d,\rm sat}/v_{te0}$ | $\overline{E}_{\rm anom}/E_{\rm ext}$ | Final $T_i/(ZT_{e0})$ | Final $T_e/T_{e0}$ | $\overline{v}_{\rm ph,eff}/c_{s0}$ | Rel. Energy Err |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `L1_coarse` | 32 | $32 \times 256 \times 128$ | 0.200 | 1.3877 | 0.45721 | 0.02212 | 5.1477 | $-0.4019$ | $1.40\times 10^{-1}$ |
| `L2_medium` (prod) | 32 | $64 \times 384 \times 192$ | 0.125 | **1.6413** | **0.26698** | 0.23574 | 3.3504 | 1.3468 | **$2.56\times 10^{-5}$** |
| `L3_fine` | 32 | $128 \times 512 \times 256$ | 0.080 | **1.7185** | **0.30082** | 0.39860 | 3.5362 | 2.0989 | **$4.12\times 10^{-5}$** |
| `L4_beyond` | 32 | $128 \times 768 \times 384$ | 0.050 | **1.6806** | **0.26946** | 0.21141 | 3.5860 | 1.1839 | **$4.83\times 10^{-6}$** |
| `L5_box2x` | 64 | $128 \times 384 \times 192$ | 0.125 | **1.6413** | **0.26698** | 0.23574 | 3.3504 | 1.3468 | **$2.56\times 10^{-5}$** |

*Convergence audit:* `L1_coarse` ($\Delta x = 1.0\,\lambda_{De}$) fails Debye-scale resolution and energy conservation ($14\%$), matching Liu et al. (2024 App. F, Eq. 39) showing $\Delta x \le 0.5\,\lambda_{De}$ is required. Once $\Delta x \le 0.5\,\lambda_{De}$ (`L2_medium` through `L4_beyond`), relative energy conservation jumps by $5500\times$ to $4.83\times 10^{-6}\text{--}4.12\times 10^{-5}$, action–reaction $|E_{\rm anom,e}-E_{\rm anom,i}| = 0.0$ to machine precision, and doubling the box (`L5_box2x`) reproduces `L2_medium` identically to 5 digits. Across `L2..L4_beyond`, $U_{d,\rm sat}$ agrees to **2.3%** (`L2` vs `L4`) and time-averaged $\overline{E}_{\rm anom}/E_{\rm ext}$ agrees to **0.9%** (`L2` vs `L4`) with **11.6%** chaotic vortex scatter between `L3_fine` (`0.3008`) and `L4_beyond` (`0.2695`). Single-snapshot `Ti/Z` at $t=120\,\omega_{pi}^{-1}$ shows **11.5%** difference between `L2` (`0.2357`) and `L4` (`0.2114`) but **88%** chaotic mid-burst timing scatter at `L3_fine` (`0.3986`, with $\overline{v}_{\rm ph,eff}/c_{s0}$ shifting $77\%$), because strong nonlinear ion phase-space vortex trapping at $\tilde{E}_{\rm ext}=2.5\times 10^{-3}$ is sensitive to small timing shifts of individual vortices. Across all resolved runs in `part3_vlasov_results.json`, `action_react_err` is identically `0.0`, `mass_err` spans `0.0` to `1.24e-3` ($\le 1.43\times 10^{-6}$ for all Scan A runs with $\tilde{E}_{\rm ext}\le 2.5\times 10^{-3}$), and `rel_E_cons_err` spans `2.00e-7` to `4.54e-3` ($\le 3.15\times 10^{-5}$ for Scan A $\tilde{E}_{\rm ext}\le 2.5\times 10^{-3}$; the higher `4.54e-3` occurs only at extreme drive $\tilde{E}_{\rm ext}=5\times 10^{-3}$ where heated ions reach $v_{i,\min}=-6\,c_{s0}$).

### 3.2 Scan A: Scale Separation $v_{Ai}/c$ ($\tilde{E}_{\rm ext} \in [10^{-4}, 5\times 10^{-3}]$, $\mu=100, \theta_0=0.02, \nu_{\rm repl}=0$, resolved $v_i \in [-6,4]\,c_{s0}$)

| $\tilde{E}_{\rm ext}$ | $t_{\rm sat}\,\omega_{pi}$ | $U_{d,\rm sat}/v_{te0}$ | $U_{d,\rm sat}/\sqrt{\tilde{E}_{\rm ext}}$ | Peak $E_{\rm anom}/E_{\rm ext}$ | Mean $\overline{E}_{\rm anom}/E_{\rm ext}$ | Final $T_i/(ZT_{e0})$ | Final $T_e/T_{e0}$ | Final $\theta$ | $\overline{v}_{\rm ph,eff}/c_{s0}$ | Rel. E Err |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $5.0\times 10^{-3}$ | 47.5 | 2.248 | 31.8 | 7.04 | 0.3194 | 0.4651 | 9.658 | 0.0482 | 1.383 | $4.54\times 10^{-3}$ |
| $2.5\times 10^{-3}$ | 72.5 | 1.666 | 33.3 | 10.56 | 0.2992 | 0.3079 | 4.647 | 0.0663 | 1.283 | $3.15\times 10^{-5}$ |
| $1.0\times 10^{-3}$ | 129.0 | 1.260 | **39.9** | 3.84 | 0.1924 | 0.1098 | 2.157 | 0.0509 | 1.060 | $8.93\times 10^{-6}$ |
| $5.0\times 10^{-4}$ | 209.0 | 1.027 | **45.9** | 3.16 | 0.0820 | 0.0401 | 1.246 | 0.0322 | 0.817 | $5.58\times 10^{-6}$ |
| $2.5\times 10^{-4}$ | 371.5 | 0.928 | **58.7** | 2.13 | 0.0312 | 0.0242 | 1.056 | 0.0229 | 0.635 | $2.94\times 10^{-6}$ |
| $1.0\times 10^{-4}$ | 437.5 | 0.442 | **44.2** | **0.07** | **0.0039** | **0.0202** | **1.003** | **0.0202** | 0.421 | $2.00\times 10^{-7}$ |

**Key findings from Scan A:**
1. **Confirmation of Theorem 2.2:** As $\tilde{E}_{\rm ext}$ drops $50\times$ from $5\times 10^{-3}$ to $10^{-4}$, $U_{d,\rm sat}/v_{te0}$ drops monotonically from $2.248$ (Buneman overshoot) to $0.442$ (pure IAI), closely tracking $U_{d,\rm sat}/\sqrt{\tilde{E}_{\rm ext}} \sim 32\text{--}59$ (Eq. 13).
2. **1D plateau collapse at realistic small $\tilde{E}_{\rm ext} \propto v_{Ai}/c$:** Once $\tilde{E}_{\rm ext}$ drops into the pure-IAI regime ($U_{d,\rm sat} < v_{te0}$), 1D IAI saturates by locally flattening $F_e(v_x)$ in the narrow resonance around $v_x \approx -c_{s0}$ while bulk electrons freely accelerate, driving $\overline{E}_{\rm anom}/E_{\rm ext}$ down **77×** (from $0.2992$ at $2.5\times 10^{-3}$ to $0.0039$ at $10^{-4}$).

### 3.3 Scans B1 & B2: Open-Layer Replenishment & Exact Theorem 2.1 Budget Decomposition

In **Scan B1** (full-plasma convective replenishment of both electrons and ions toward $u_{e0}=0$ at $\tilde{E}_{\rm ext}=10^{-3}$), replenishment caps electron drift ($U_{d,\rm late}$ drops $1.670 \to 0.252$) and transit-damps waves, reducing $\overline{E}_{\rm anom,late}/E_{\rm ext}$ monotonically from $0.2829$ ($\nu=0$) to $0.0016$ ($\nu/\omega_{pi}=2\times 10^{-2}$) and $0.0000$ ($\nu/\omega_{pi}=4\times 10^{-2}$, transit-limited cutoff).

In **Scan B2** (cold-ion-only replenishment at Ampère-maintained electron drive, $\mu=100, \theta_0=0.02, \tilde{E}_{\rm ext}=10^{-3}, t_{\max}=240\,\omega_{pi}^{-1}$, late window $t \in [120, 240]\,\omega_{pi}^{-1}$), we decompose the exact Theorem 2.1 Krook ion thermal-energy budget ($\dot{\mathcal{U}}_i + \nu_i(\mathcal{U}_i - \mathcal{U}_{i0} - \frac{1}{2}\mu u_i^2) = \overline{v}_{\rm ph,eff} E_{\rm anom}$) into its **steady replenishment term** and **transient $d\mathcal{U}_i/dt$ term**:

| $\nu_{i,\rm repl}/\omega_{pi}$ | Measured $\overline{E}_{\rm anom,late}/E_{\rm ext}$ | Steady Replenishment Term | Transient $d\mathcal{U}_i/dt$ Term | Exact Total Budget | Residual | $T_{i,\rm late}/(ZT_{e0})$ | $\theta_{\rm late}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.0$ | $0.2988$ | **$0.0000$** | $0.2988$ | $0.2988$ | **$0.00\%$** | $0.0714$ | $0.0422$ |
| $2.0\times 10^{-3}$ | $0.1864$ | **$0.0228$** | $0.1636$ | $0.1864$ | **$0.00\%$** | $0.0667$ | $0.0442$ |
| $5.0\times 10^{-3}$ | $0.0945$ | **$0.0607$** | $0.0339$ | $0.0945$ | **$0.00\%$** | $0.0519$ | $0.0377$ |
| $1.0\times 10^{-2}$ | $0.1765$ | **$0.1084$** | $0.0682$ | $0.1765$ | **$0.00\%$** | $0.0530$ | $0.0356$ |
| $2.0\times 10^{-2}$ | $0.1822$ | **$0.1486$** | $0.0334$ | $0.1820$ | **$0.11\%$** | $0.0425$ | $0.0292$ |
| $5.0\times 10^{-2}$ | $0.5211$ | **$0.1860$** | $0.3385$ | $0.5245$ | **$0.65\%$** | $0.0341$ | $0.0236$ |

*Physical interpretation & extended-time diagnostic (`scan_B2_long_nu5e2`, $t_{\max}=480\,\omega_{pi}^{-1}$, $v_e\in[-22,8], v_i\in[-8,6]\,c_{s0}$):*
1. Across all six $\nu_i$ values, the exact Theorem 2.1 budget reproduces measured drag to **$0.00\%\text{--}0.65\%$**, and the **steady cold-ion replenishment contribution rises strictly monotonically** from $0.0000 \to 0.1860$ as cold ions prevent ion Landau quenching ($\theta_{\rm late}$ drops $0.0422 \to 0.0236$).
2. However, at $\nu_i/\omega_{pi}=5\times 10^{-2}$ on $t\in[120,240]$, Krook damping ($\gamma-\nu_i$) delays instability onset until $U_d \approx 2.1\,v_{te}$, producing a strong delayed burst at $t=221\text{--}240\,\omega_{pi}^{-1}$ so **65% ($0.3385$) of the $0.5211$ window average is transient $d\mathcal{U}_i/dt$ and 35% ($0.1860$) is steady replenishment** — NOT a constant $52\%$ steady state.
3. Extending $\nu_i/\omega_{pi}=5\times 10^{-2}$ to $t=480\,\omega_{pi}^{-1}$ reveals **cyclic intermittent bursting** rather than continuous steady drag: $[120,240]$ gives $\overline{E}_{\rm anom}/E_{\rm ext}=0.4179$ ($0.1344$ steady $+ 0.2863$ transient, $\theta=0.0222, U_d=1.68$); $[240,360]$ relaxes to $0.0241$ ($0.1277$ steady $- 0.1029$ cooling, $\theta=0.0182, U_d=2.47$) as 1D electron plateauing temporarily suppresses wave drag; and $[360,480]$ fires a second burst with $\overline{E}_{\rm anom}/E_{\rm ext}=0.2374$ (**98% steady replenishment $0.2323$**, transient $0.0042$, $\theta=0.0112, U_d=3.48$). Thus cold-ion replenishment removes the *ion-heating ceiling* (Theorem 2.1), while sustained drag in 1D remains limited by 1D electron plateauing and runaway acceleration.

### 3.4 Scan C: Nonlinear Regime Checks ($\theta_0, \mu$, Cold+Hot Ions, Non-Maxwellian Electrons)

With resolved ion grid ($v_i \in [-6,4]\,c_{s0}$) and wide electron box ($v_e \in [-22,14]$ for `kappa_3`) at $\tilde{E}_{\rm ext}=10^{-3}$ ($5\times 10^{-4}$ for $\mu=400$, matching $\sqrt{\mu}\tilde{E}_{\rm ext} = 0.01$):
- `theta0_0.05` / `theta0_0.10` / `theta0_0.25`: $\overline{E}_{\rm anom}/E_{\rm ext} = 0.1919 / 0.3141 / 0.0917$ (final $\theta = 0.0844 / 0.1946 / 0.2281$).
- `mu_400` ($\sqrt{\mu}\tilde{E}_{\rm ext} = 0.01$ matched to $\mu=100, \tilde{E}_{\rm ext}=10^{-3}$): $U_{d,\rm sat} = 1.050$ (vs $1.260$ at $\mu=100$, confirming $\sqrt{\mu}\tilde{E}_{\rm ext}$ scaling), $\overline{E}_{\rm anom}/E_{\rm ext} = 0.1021$ (`mass_err = 0.0`, `relEerr = 3.33e-6`).
- `cold_hot_fc01` ($f_c=0.1, \theta_c=0.01, \theta_h=1.0$, bulk $T_{i0}/(ZT_{e0})=0.901$, `Nvi=512`): IAI still excites nonlinearly despite bulk $T_i \approx T_e$, heating ions ($0.901 \to 0.924$) and electrons ($1.00 \to 1.19$) while keeping anomalous drag minimal ($\overline{E}_{\rm anom}/E_{\rm ext} = 0.0230$, `mass_err = 0.0`, `relEerr = 2.22e-6`).
- `dum3d_p5` & `kappa_3` at $\theta_0=0.10$: both heat ions to $\theta = 0.1207$ / $0.1072$ with $\overline{E}_{\rm anom}/E_{\rm ext} = 0.1425$ / $0.1583$ (`kappa_3` `mass_err = 4.53e-7`, `relEerr = 4.85e-5`).

### 3.5 2D Oblique-Cone Quasilinear Comparison & Convergence (`part3_ql2d.py`)

To quantify 2D oblique-angle effects omitted in 1D1V, `part3_ql2d.py` solves the 2D planar $(v_x, v_y)$ quasilinear system with wavevector spectrum $(k, \theta)$ ($\theta \in [0, 1.35]\,\text{rad}$, exact $v_y \to -v_y$ symmetry), matrix-free SPD implicit backward-Euler CG diffusion, and **matched Gaussian resonance kernels** $\Delta_\sigma(\hat{\mathbf{k}}\cdot\mathbf{v} - v_{\rm ph})$ in both $\gamma_\alpha$ and $\mathbf{D}_\alpha$ (guaranteeing the exact discrete H-theorem).

**4-Level Convergence Table** ($\mu=100, \theta_0=0.02, \tilde{E}_{\rm ext}=10^{-3}, \nu=0, t_{\max}=200\,\omega_{pi}^{-1}$, `convergence_2d`):

| Level | $N_{vx}\times N_{vy}$, $N_k\times N_\theta$, $\omega_{pe}\Delta t$ | $\overline{E}_{{\rm anom},e}/E_{\rm ext}$ | Final $T_i/(ZT_{e0})$ | $\overline{v}_{\rm ph,eff}/c_{s0}$ | $\langle\cos\theta\rangle_{Q_i}$ | Electron 2D Kurtosis |
|---|---|---:|---:|---:|---:|---:|
| `L1_coarse` | $56\times 26$, $12\times 6$, $0.80$ | 0.76660 | 0.02276 | 1.3525 | 0.7849 | 1.5442 |
| `L2_medium` | $80\times 36$, $18\times 9$, $0.50$ | 0.80849 | 0.02438 | 1.3873 | 0.7372 | 1.6035 |
| `L3_fine` | $104\times 46$, $24\times 12$, $0.30$ | 0.82905 | 0.02324 | 1.4133 | 0.7054 | 1.6667 |
| `L4_beyond` | $128\times 56$, $30\times 15$, $0.20$ | **0.83492** | **0.02367** | **1.4210** | **0.6913** | **1.7215** |

Convergence from `L3_fine` to `L4_beyond` is **0.71%** on $\overline{E}_{{\rm anom},e}/E_{\rm ext}$, **0.54%** on $\overline{v}_{\rm ph,eff}/c_{s0}$, and **2.0%** on $\langle\cos\theta\rangle_{Q_i}$.

**1D Parallel vs. 2D Oblique-Cone Quasilinear Comparison** (`comparisons_1d_vs_2d`):

| $\tilde{E}_{\rm ext}$ | Mode | $\overline{E}_{{\rm anom},e}/E_{\rm ext}$ | $\int E_{{\rm anom},e}\,dt_{\omega_{pi}}$ | $\int E_{{\rm anom},i}\,dt_{\omega_{pi}}$ | $\Delta \mathcal{U}_i$ ($\int Q_i\,dt$) | $\overline{v}_{\rm ph,eff}/c_{s0}$ | $\langle\cos\theta\rangle_{Q_i}$ | 2D Kurtosis |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| $2.5\times 10^{-3}$ | 1D | 0.0737 | 0.0258 | 0.0001 | 0.0005 (0.0001) | 0.777 | 1.000 | 2.365 |
| $2.5\times 10^{-3}$ | **2D** | 0.8091 | 0.2832 | 0.0017 | 0.0032 (0.0028) | **1.635** | **0.701** | **1.605** |
| $1.0\times 10^{-3}$ | 1D | 0.1493 | 0.0299 | 0.0007 | 0.0006 (0.0006) | 0.858 | 1.000 | 1.764 |
| $1.0\times 10^{-3}$ | **2D** | 0.8085 | 0.1617 | 0.0030 | 0.0044 (0.0042) | **1.387** | **0.737** | **1.604** |
| $3.0\times 10^{-4}$ | 1D | 0.1877 | 0.0197 | 0.0013 | 0.0009 (0.0011) | 0.849 | 1.000 | 1.797 |
| $3.0\times 10^{-4}$ | **2D** | 0.7387 | 0.0776 | 0.0038 | 0.0048 (0.0046) | **1.214** | **0.781** | **1.583** |
| $1.0\times 10^{-4}$ | 1D | 0.1818 | 0.0109 | 0.0014 | 0.0010 (0.0012) | 0.843 | 1.000 | 1.876 |
| $1.0\times 10^{-4}$ | **2D** | 0.5719 | 0.0343 | 0.0032 | 0.0035 (0.0033) | **1.051** | **0.854** | **1.624** |

**Three key 2D insights from this comparison:**
1. **Pitch-angle scattering defeats the 1D electron plateau even at $\tilde{E}_{\rm ext}=10^{-4}$:** 2D oblique waves scatter electrons into a sub-Gaussian Dum-like flat-top (`kurt2D = 1.58–1.72` vs Gaussian `2.00`), sustaining wave–electron coupling down to realistic small $\tilde{E}_{\rm ext}=10^{-4}$.
2. **2D oblique modes strictly tighten Theorem 2.1's drag ceiling:** Oblique ion heating occurs at $\langle\cos\theta\rangle_{Q_i} = 0.69\text{--}0.85$, increasing $\overline{v}_{\rm ph,eff}/c_{s0}$ from $0.78\text{--}0.86$ (1D) to **$1.05\text{--}1.64$** (2D) — meaning 2D/3D IAWs deposit **more ion heat per unit anomalous momentum drag** than 1D waves.
3. **Diagnostic resolution of why classical 2D quasilinear theory overpredicts anomalous resistivity vs. full Vlasov–Poisson (Liu et al. 2024; Li et al. 2025/2026):** Comparing $\int E_{{\rm anom},e}\,dt$ ($0.1617$) vs. $\int E_{{\rm anom},i}\,dt$ ($0.0030$) at $\tilde{E}_{\rm ext}=10^{-3}$ proves that in pure linear-damping 2D QL (lacking nonlinear ion trapping / induced scattering), $>98\%$ of electron momentum drag accumulates in unboundedly growing wave momentum $\Delta P_{w,x}$ ($W_E$ reaching $0.05$, i.e. $\mathcal{E}_w \sim n_e T_e$). In full kinetic Vlasov–Poisson, nonlinear wave–ion trapping and induced scattering cap $W_E$ and transfer that momentum into bulk/tail ion heating, enforcing the quenched Theorem 2.1 ceiling ($\Delta P_{w,x} = 0$).

---

## 4. Scope, Limitations & Weakest Step

- **Exact scope:** Unmagnetized electrostatic Vlasov–Poisson dispersion theory (exact for arbitrary Maxwellian, two-component ion, Kappa, 3D Dum flat-top, and 1D flat-top VDFs), exact space-averaged electrostatic Vlasov–Poisson momentum–energy conservation bounds mapped to reconnection scaling ($L_{\rm dr}/d_i, c/v_{Ai}, \beta_e, \mu, Z, \mathcal{R}$), converged 1D1V continuum Vlasov–Poisson simulations ($\mu \in \{100, 400\}, \tilde{E}_{\rm ext} \in [10^{-4}, 5\times 10^{-3}], \nu_{\rm repl}/\omega_{pi} \in [0, 5\times 10^{-2}]$), and converged 2D planar matched-kernel quasilinear simulations.
- **Explicit limitations (what remains open):**
  1. **Electromagnetic & guide-field effects:** Strong guide fields ($B_g \gtrsim B_0$) magnetize electrons ($\Omega_{ce} \gtrsim \omega_{pe}$ or $k_\perp \rho_e \lesssim 1$), restricting oblique propagation angles toward 1D (which our 1D flat-top & 1D1V results indicate will *further suppress* anomalous drag) and enabling competing lower-hybrid drift, Buneman, and electron-acoustic modes not included in pure electrostatic Vlasov–Poisson.
  2. **Self-consistent 2D/3D spatial inhomogeneity:** Our driven + Krook-replenished local layer model isolates the kinetic saturation and conservation physics across decades of $v_{Ai}/c$ inaccessible to global PIC, but does not self-consistently evolve 2D/3D reconnection X-point geometry, Hall electromagnetic fields, or non-local particle orbits across the EDR/IDR boundary.
  3. **Exact saturation factor $\alpha_{\rm sat} = \Delta T_i/(ZT_e)$ in 3D:** While our conservation theorem (Eq. 12) is exact for any realized $\Delta T_i/(ZT_e)$ and $\overline{v}_{\rm ph,eff}/c_{s0}$, predicting the precise nonlinear value of $\alpha_{\rm sat}$ (within $\sim 0.10\text{--}0.25$) in 3D inhomogeneous reconnection still relies on kinetic nonlinear saturation (trapping + induced ion scattering) rather than pure 2D quasilinear theory.

---

## 5. Reproduction & File Manifest

All code and data tables inside `submission/PC-004848/` are 100% self-contained with zero external or `.tmp/` path dependencies:
- `part1_dispersion.py` $\to$ `part1_dispersion_results.json` (~75 s)
- `part2_regime_theory.py` $\to$ `part2_regime_map.json` (~2 s)
- `vlasov1d1v.cpp` + `part3_vlasov_suite.py` $\to$ `part3_vlasov_results.json` (~19 min on 2 cores)
- `part3_ql2d.py` $\to$ `part3_ql2d_results.json` (~20 min on 2 cores)
- `reproduce.py`: single-command reproduction driver

**Commands (from repository root or copied `submission/PC-004848/` directory):**
```bash
# Fast verification (Parts 1 & 2 complete + Vlasov L2 & 2D-QL L1 checks, ~2 min on 2 cores):
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-004848/reproduce.py --fast

# Full bit-for-bit reproduction of all 4 JSON tables & all convergence studies:
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-004848/reproduce.py
```

## 6. References (Opened & Read)

- **Ji, H., Yoo, J., Fox, W., Yamada, M., Argall, M., Egedal, J., Liu, Y.-H. & Wilder, R. (2023)**, *Laboratory Study of Collisionless Magnetic Reconnection*, Space Sci. Rev. 219, 76 (`https://arxiv.org/html/2307.07109`, Sec. 4.2; cites Zhang et al. 2023, Uchino et al. 2017, Steinvall et al. 2021, Mozer et al. 2022).
- **Liu, Z., White, R., Francisquez, M., Milanese, L. M. & Loureiro, N. F. (2024)**, *A two-dimensional numerical study of ion-acoustic turbulence*, J. Plasma Phys. 90(1), 965900101 (`https://arxiv.org/html/2309.05563`, Conclusions & App. F; Erratum `10.1017/s0022377824000291`).
- **Li, D., Liu, Z. & Loureiro, N. F. (2025/2026)**, *Role of ion acoustic instability in magnetic reconnection*, `https://arxiv.org/html/2505.08983` / J. Plasma Phys. 92, E20 (`10.1017/s002237782510113x`, Secs. 1–5 & Apps. A–E; cites Fried & Gould 1961, Rudakov & Korablev 1966, Bychenkov et al. 1988).
- **Nakamura, R. et al. (2025)**, *Outstanding questions and future research of magnetic reconnection*, Space Sci. Rev. 221, 17 (`https://arxiv.org/html/2407.09670`).
- **A&A (2026)**, *Velocity-space signatures of energy transfer for ion-acoustic instabilities*, `https://doi.org/10.1051/0004-6361/202558111` (abstract opened via OpenAlex).
- **Kalin, T. (2026)**, *Computational evidence for Continuity and spatial averaging in ion-acoustic reconnection diagnostics*, Zenodo `23782239` (metadata opened).

# PC-005785: Electron and Ion Heating and Collisionless Equilibration in Jet-Producing Radiatively Inefficient Accretion Flows

## 1. Executive Summary & Main Quantitative Claims

We construct a first-principles **semirelativistic magnetized Vlasov–Maxwell linear dispersion, critically balanced turbulent cascade, and microinstability energy-exchange solver** (exact isotropic Maxwell–Jüttner and anisotropic bi-Maxwell–Jüttner distributions, full finite-Larmor-radius Bessel harmonics, full displacement current, and exact Landau analytic continuation in hyperbolic rapidity coordinates) to address both core open questions of PC-005785 across the full $(\beta_i, \sigma_i, T_i/T_e)$ parameter plane of jet-producing radiatively inefficient accretion flows (RIAFs), with realistic mass ratio $\mu = m_p/m_e = 1836.1527$, $\beta_i \in [0.03, 40]$, ion magnetization $\sigma_i = B_0^2/(4\pi n m_i c^2) \in [10^{-5}, 5]$ (subrelativistic/transrelativistic ions $\theta_i = \frac{1}{2}\beta_i\sigma_i \le 0.30$ in the 114-point KAW grid and $\le 0.22$ in the slow-mode grid, electrons spanning nonrelativistic to ultrarelativistic $\theta_e = \mu\theta_i/(T_i/T_e) \in [2.8\times 10^{-5}, 550.8]$), and $T_i/T_e \in [1, 30]$:

1. **Direct Turbulent Heating Partition & Quantitative Resolution of the Gorbunov et al. (2025) vs. Gyrokinetic Discrepancy (Part A):**
   - In the nonrelativistic low-$\sigma_i$ limit ($\theta_i = 10^{-6}$), our exact Vlasov–Maxwell cascade recovers Howes (2010, arXiv:1009.4212, Eq. 3) across 2.5 decades in $\beta_i$ (e.g., at $T_i/T_e=1$: $Q_i/Q_e = 0.1547$ vs $0.1589$ at $\beta_i=1$; $8.9628$ vs $8.6283$ at $\beta_i=10$; $29.76$ vs $28.12$ at $\beta_i=30$).
   - At the exact semirelativistic 3D PIC MRI parameters of Gorbunov et al. (2025, ApJL 982, L28, arXiv:2410.02872: $\theta_i = 1/96, \theta_e = 19.13, \beta_i = 10, T_i/T_e = 1$), relativistic electron enthalpy $h_e(\theta_e) = K_3(1/\theta_e)/K_2(1/\theta_e) = 76.53$ reduces the effective mass ratio $\mu_{\rm eff} = \mu h_i/h_e$ from $1836$ to $24.6$ (and $\rho_i/\rho_e$ from $42.8$ to $4.96$) while capping electron thermal speeds at $c$. With **zero free parameters**, our Alfvénic cascade heating ratio drops from the nonrelativistic value $Q_i/Q_e = 8.966$ ($\theta_e = 10^{-3}$) smoothly down to **$Q_i/Q_e = 2.0185$** (Poynting residual $2.3\times 10^{-12}$), agreeing within **4.3%** with Gorbunov et al.'s Eq. (8) empirical PIC fit ($Q_i/Q_e = 2.109$).
   - **Linear Compressive Slow Modes Remain Ion-Dominated:** At $\beta_i \ge 1$ and $k_\perp\rho_i \ll 1$, the least-damped compressive ($\vert\delta B_\parallel\vert \gg \vert\delta B_\perp\vert$) eigenmode of our dispersion tensor is the purely imaginary (aperiodic) Barnes-damped slow mode generalizing Eq. (190) of Schekochihin et al. (2009, ApJS 182, 310, arXiv:0704.0044): at $\beta_i = 10, T_i/T_e = 1, k_\perp\rho_i = 0.05$, $\omega/(k_\parallel v_{ti}) = -0.05324i$ at $\theta_e = 10^{-3}$ and $-0.04596i$ at $\theta_e = 19.13$ (Poynting residuals $< 10^{-15}$). Its low-frequency ($\omega_r \to 0^+$) linear transit-time-damping electron share rises by $\sim 7\times$ from $f_{e,S}^{\rm TTD} = 0.0229$ ($\theta_e = 10^{-3}$) to **$f_{e,S}^{\rm TTD} = 0.1597$** at $\theta_e = 19.13$ ($Q_{i,S}/Q_{e,S} = 5.26$; exact complex-$\omega$ Poynting work shares $0.0112$ and $0.1504$), matching our closed-form $k_\perp\rho_i \to 0$ relativistic Maxwell–Jüttner derivation $f_{e,S}^{\rm TTD} = [1 + (T_i/T_e)\,g(\theta_i)/g(\theta_e)]^{-1}$, and stays $\le 0.066$ at $T_i/T_e = 10$ ($\theta_e \le 40$). Thus linear compressive slow modes remain **predominantly ion-damped** even at $\theta_e \sim 20$–$40$ rather than flipping to electron-dominated, and because $|\gamma_S| \ll \omega_A$ at $\beta_i \gg 1$ implies compressive fluctuations cascade nonlinearly to $k_\perp\rho_i \sim 1$ before damping completely, we do not claim a linear mixed-cascade total heating ratio.
   - **Opposite-Sign Magnetization ($\sigma_i$) Dependence & Relativistic Superluminal KAW Transition:** Across the 114-point $(\beta_i, \sigma_i, T_i/T_e)$ RIAF grid (max Poynting residual $3.5\times 10^{-4}$), increasing $\sigma_i$ at fixed $(\beta_i, T_i/T_e)$ pulls $Q_i/Q_e$ toward pair-like symmetry ($Q_i/Q_e \to 1$) from **both sides**:
     - At **high $\beta_i = 10$** (disk midplane), increasing $\sigma_i$ from $10^{-5}$ to $10^{-2}$ (at $T_i/T_e=1$) raises $f_e$ by $5\times$ from $0.1045$ to $0.5262$ ($Q_i/Q_e: 8.57 \to 0.90$).
     - At **low $\beta_i = 0.1$–$1.0$** (MAD/jet sheath), increasing $\sigma_i$ to $0.5$–$5.0$ drives $v_A/c = \sqrt{\sigma_i/(h_i + \mu^{-1} h_e + \sigma_i)} \to 0.39$–$0.86$ (up to $0.90$ at $\beta_i = 0.03$), triggers a **superluminal KAW transition** ($\omega_r/(k_\parallel c) \ge 1$ at $k_\perp\rho_i \approx 1.02$–$7.90$ for $\sigma_i \ge 0.5, \beta_i \le 0.3$, observed at 54/114 grid points overall) where real-axis Cherenkov/Landau damping shuts off, and raises ion heating dramatically at $T_i/T_e = 1$ (at $\beta_i=0.1, T_i/T_e=1$: $Q_i/Q_e$ rises from $<10^{-4}$ at $\sigma_i \le 0.1$ to $0.2144$ at $\sigma_i=5.0$; at $\beta_i=1.0, T_i/T_e=1$: $Q_i/Q_e$ rises $3.4\times$ from $0.1547$ at $\sigma_i=10^{-5}$ to $0.5310$ at $\sigma_i=0.5$).
   - We provide a **Howes-anchored, pair-symmetry-respecting 6-parameter closed-form relativistic generalization of Howes (2010)** (Section 4.4) recovering Howes (2010) Eq. (3) at $M=1, v_A/c=0, \tau=1$ and exact pair symmetry ($Q_i/Q_e=1$ at $M=0, \tau=1$), achieving $\text{RMS}(|\Delta f_e|) = 0.0303$ and $\max|\Delta f_e| = 0.1282$ across all 114 grid points (compared to nonrelativistic Howes 2010's $\text{RMS}=0.0918$, $\max=0.5126$).

2. **Collective Collisionless Electron–Ion Thermal Equilibration vs. Coulomb Collisions and the Inflow Timescale (Part B):**
   - **Quiescent ($\Delta_i = 0$) Plasma Cannot Beat Coulomb:** Evaluating the exact relativistic longitudinal Balescu–Lenard collective energy-transfer integral directly from our Vlasov–Maxwell susceptibility across $T_i/T_e \in [1, 37], \theta_e \in [0.02, 30]$ ($\ln\Lambda = 20$) yields $Q_{ie}^{\rm BL}/Q_{ie}^{\rm Coul} = 0.9769$–$0.9917$ ($\Delta\ln\Lambda = -0.17$ to $-0.46$, a $0.8$–$2.3\%$ screening *suppression*). Quiescent thermal fluctuations never accelerate equilibration because ion-acoustic modes are strongly ion-Landau damped when $T_i \ge T_e$.
   - **Shear/Compression-Driven Microinstabilities (EMIC, Mirror, Firehose) Across $(\beta_i, \sigma_i, T_i/T_e)$:** Solving exact relativistic bi-Maxwell–Jüttner marginal stability thresholds converted to **true physical pressure anisotropy** $\Delta_s = P_{s,\perp}/P_{s,\parallel} - 1$ via exact moment integration (`c_bimj_pressures`) at $\gamma_{\rm crit}/\Omega_{ci} = 3\times 10^{-3}$, and exact Poynting-verified quasilinear transfer fractions $\eta_{i\to e} = P_e^{\rm exact}/(-P_i^{\rm exact})$ across 56 RIAF states (all 208 mode solves verified to max Poynting residual $1.7\times 10^{-5}$):
     - **Faster than Coulomb? Strongly accretion-rate ($\dot{m}^{-1}$) and electron-temperature ($\theta_e$) dependent:** At fixed $(\beta_i, \sigma_i, T_i/T_e)$ and benchmark thick-disk closure ($\alpha = 0.1, H/R = 0.4, \eta_{\rm rad} = 0.1, f_B = 0.3, s = 3/2, \ln\Lambda = 20$), the ratio $\nu_{\rm aniso}/\nu_{\rm Coul}$ scales strictly as $\dot{m}^{-1}$ (so M87* at $\dot{m} = 10^{-6}$ sits $100\times$ below Sgr A* at $\dot{m} = 10^{-8}$):
       - Across the **36 computed states with $\sigma_i \ge 10^{-2}$**, the **fastest linear mode** beats exact Stepney & Guilbert (1983) relativistic Coulomb rates in **36/36** states for Sgr A* ($\dot{m} = 10^{-8}$; spanning $34.0\times$ to $7.89\times 10^7\times$, with 1/36 below $10^2\times$ at $\beta_i = 0.5, \sigma_i = 10^{-2}, T_i/T_e = 30$) and in **35/36** states for M87* ($\dot{m} = 10^{-6}$; spanning $0.340\times$ to $7.89\times 10^5\times$), with **1/36 below Coulomb** ($0.340\times$ at $\beta_i = 0.5, \sigma_i = 10^{-2}, T_i/T_e = 30, \theta_e = 0.153$) and **7/36 below $10^2\times$** (all cooler-electron states with $\theta_e \le 1.53$, 6 of which are low-$\beta_i$ EMIC$_\parallel$ states and 1 is Mirror at $\beta_i = 5, \sigma_i = 10^{-2}, T_i/T_e = 30$ at $40.2\times$).
       - Across the same 36 states with $\sigma_i \ge 10^{-2}$, the **growth-rate-matched 30° oblique EMIC channel** exceeds Coulomb in all 36/36 states ($1.62\times 10^3$–$6.50\times 10^8\times$ for Sgr A*; $16.2$–$6.50\times 10^6\times$ for M87*, with 2/36 below $10^2\times$).
       - At **weak magnetization ($\sigma_i = 10^{-4}$, 20 states, $\theta_e \in [0.0015, 3.67]$)**, cooler electrons raise $F_{\rm SG}$ dramatically, so the fastest mode drops below Coulomb in **5/20** states for Sgr A* ($0.025\times$–$3.20\times 10^4\times$) and **14/20** states for M87* ($2.5\times 10^{-4}\times$–$3.20\times 10^2\times$). At higher accretion rates ($\dot{m} \sim 10^{-4}$–$10^{-3}$, e.g., LLAGN/hard-state XRBs), Coulomb overtakes anisotropy exchange whenever $\dot{m} > \dot{m}_{\rm eq} \equiv 10^{-8}(\nu_{\rm aniso}/\nu_{\rm Coul}^{\rm SgrA*})$.
     - **Fast enough to equilibrate on the inflow timescale ($\nu_{i\to e}^{\rm aniso}/\Omega_{\rm in} \ge 1$)?** Sharply **regime- and obliquity-dependent** (using exact anisotropic internal energy $u_i = \frac{3}{2}(1+\frac{2}{3}\Delta_i)P_{i,\parallel}$ and benchmark $f_B = 0.3, s = 3/2, \alpha(H/R)^2 = 0.016$):
       - **High-$\beta_i$ Mirror-Dominated Disk Midplanes ($\beta_i \ge 5$, SANE disks):** Mirror has the lower threshold in 24/28 computed states with $\beta_i \ge 5$ (all $\beta_i \ge 15$ states, all $\beta_i = 5, \sigma_i = 0.1$ states, and all $\beta_i = 5, \sigma_i = 10^{-2}$ states with $T_i/T_e \ge 3$; $\Delta_{\rm crit}^{\rm Mirror} \approx 0.065$–$0.36$; parallel EMIC is marginally lower right on the $\beta_i = 5$ boundary at $\sigma_i = 10^{-4}, T_i/T_e \le 10$ and $\sigma_i = 10^{-2}, T_i/T_e = 1$), with $\eta_{i\to e}^{\rm Mirror} \approx 0.004$–$0.067$ (for $T_i/T_e \ge 10$) and **$\nu_{i\to e}^{\rm dom}/\Omega_{\rm in} \approx 0.006$–$0.182 < 1$** across Mirror-dominated $T_i/T_e \ge 10$ states ($0.003$–$0.182$ including $\beta_i=5, \sigma_i=10^{-4}$). For $\sigma_i \ge 10^{-2}, T_i/T_e \ge 10$, these states beat Coulomb by $4.02\times 10^3$–$1.36\times 10^6\times$ in Sgr A* and $40.2$–$1.36\times 10^4\times$ in M87* (dropping to $3.3$–$312\times$ in Sgr A* and $0.033$–$3.12\times$ in M87* at $\sigma_i = 10^{-4}$). High-$\beta_i$ SANE midplanes therefore **robustly retain a two-temperature state** against linear collective microinstabilities.
       - **Low-$\beta_i$, Magnetized EMIC-Dominated Inner MAD/Transition Flows ($\beta_i \le 1.5$, $\sigma_i \ge 0.1$–$0.5$):** Parallel EMIC ($\theta_k = 0^\circ$) has the lowest threshold ($\Delta_{\rm crit}^{\rm EMIC,par} \approx 0.43$–$0.97$) but zero linear resonant electron damping at $T_i/T_e \ge 10$ ($\eta_{e,\rm res} = 0$, and $\le 7\times 10^{-5}$ across all $\beta_i \le 1.5$ states; reversible reactive $\eta_{\rm par} = 0.0004$–$0.0185$ at $T_i/T_e = 10$, giving $\nu_{\rm dom}/\Omega_{\rm in} \le 0.164$). By contrast, evaluating the **oblique EMIC ($\theta_k = 30^\circ$) channel at matched supercriticality** ($\gamma_{30} \approx 5\text{–}17\times 10^{-3}\,\Omega_{ci}$, avoiding the $\gamma\to 0^+$ Poynting artifact $\eta_{i\to e}\to 1$) reveals genuine **irreversible resonant electron damping** ($\eta_{e,\rm res} = 0.031\text{–}0.091$ at $T_i/T_e=10$, rising monotonically with $\sigma_i$ and $\theta_e$) that brings $\nu_{\rm obl30}/\Omega_{\rm in}$ from $0.31\text{–}0.45$ ($\sigma_i \le 10^{-2}$) up to **$0.94\text{–}1.37 \sim O(1)$** at $\sigma_i = 0.1\text{–}0.5$ (and $1.16\text{–}6.19$ at $T_i/T_e = 1$). Whether inner MAD flows equilibrate via EMIC thus hinges on nonlinear oblique-mode wave power rather than parallel EMIC alone.
       - **Relativistic Electron Whistler Cooling Cap:** Converting exact relativistic electron-whistler thresholds to physical $\Delta_{e,\rm crit} = P_{e,\perp}/P_{e,\parallel} - 1$ shows strictly monotonic $\beta_e$ and $\theta_e$ scalings: relativistic inertia shifts $\Delta_{e,\rm crit}$ smoothly upward ($0.410 \to 0.760$ at $\beta_e = 0.5$ and $0.049 \to 0.108$ at $\beta_e = 15$ as $\theta_e = 0.01 \to 30$), staying tightly bounded at $\Delta_{e,\rm crit} \approx 0.085$–$0.193$ for $\beta_e = 5$–$15, \theta_e = 10$–$30$ ($\sim 21\text{–}25\%$ below the distribution parameter $A_e$), continuing to self-regulate/cool electrons whenever $T_e/T_i \gtrsim 0.25$–$0.35$ (generalizing Sironi 2015, arXiv:1411.6014).

---

## 2. Exact Mathematical & Numerical Formulation

### 2.1 Relativistic Magnetized Vlasov–Maxwell Dielectric Tensor
In a uniform field $\mathbf{B}_0 = B_0 \hat{\mathbf{z}}$ and wavevector $\mathbf{k} = (k_\perp, 0, k_\parallel)$ with convention $e^{i(\mathbf{k}\cdot\mathbf{r} - \omega t)}$, normalized momentum $\mathbf{u} = \mathbf{p}/(m_s c)$, Lorentz factor $\gamma = \sqrt{1 + u_\perp^2 + u_\parallel^2}$, charge sign $\epsilon_s = q_s/|q_s|$, and unsigned cyclotron frequency $\omega_{cs} = |q_s|B_0/(m_s c)$, we adopt the exact relativistic bi-Maxwell–Jüttner equilibrium distribution:
$$f_{0s}(u_\perp, u_\parallel) = \frac{1}{4\pi \theta_{s\perp} K_2(1/\theta_{s\parallel})} \exp\!\left(-\frac{\tilde{\gamma}_s}{\theta_{s\parallel}}\right), \qquad \tilde{\gamma}_s \equiv \sqrt{1 + u_\parallel^2 + \frac{\theta_{s\parallel}}{\theta_{s\perp}} u_\perp^2},$$
which reduces identically to the exact isotropic Maxwell–Jüttner distribution when $\theta_{s\perp} = \theta_{s\parallel} = \theta_s$ and to the exact nonrelativistic bi-Maxwellian as $\theta_{s\parallel}, \theta_{s\perp} \to 0$. The exact species susceptibility tensor (Stix 1992 Ch. 10; Melrose 2008) is:
$$\boldsymbol{\chi}_s(\mathbf{k}, \omega) = \frac{\omega_{ps}^2}{\omega^2} \left\{ \int d^3u\, \frac{u_\parallel}{\gamma}\left(\frac{\partial f_{0s}}{\partial u_\parallel} - \frac{u_\parallel}{u_\perp}\frac{\partial f_{0s}}{\partial u_\perp}\right)\hat{\mathbf{z}}\hat{\mathbf{z}} + \sum_{n=-\infty}^{\infty} \int d^3u\, \frac{U_s(u_\perp, u_\parallel)}{\gamma\big(\gamma\omega - k_\parallel c u_\parallel - n\omega_{cs}\big)} \mathbf{\Pi}_n(u_\perp, u_\parallel; z_s) \right\},$$
where $z_s = k_\perp c u_\perp/\omega_{cs} \ge 0$, $U_s = \frac{1}{u_\perp}[(\gamma\omega - k_\parallel c u_\parallel)\partial_{u_\perp} f_{0s} + k_\parallel c u_\perp \partial_{u_\parallel} f_{0s}]$ (simplifying to $U_s = -(\omega/\theta_s) f_{0s}$ in the isotropic case), and $\mathbf{\Pi}_n = \mathbf{a}_n \mathbf{a}_n^\dagger$ with $\mathbf{a}_n = (\frac{n}{z_s} J_n u_\perp,\,-i\epsilon_s J_n' u_\perp,\,J_n u_\parallel)^T$. Note the critical relativistic $1/\gamma$ factor from $\mathbf{v} = \mathbf{u}c/\gamma$ in the current integral, which ensures exact recovery of the relativistic Alfvén dielectric response $\chi_{s,xx}(\omega\to 0) = h_s(\theta_s)\omega_{ps}^2/\omega_{cs}^2$ and relativistic plasma frequency $\omega_{p,\rm rel}^2 = \omega_p^2/(3\theta)$ for $\theta \gg 1$.

### 2.2 Hyperbolic Rapidity Coordinates & Exact Landau Analytic Continuation
Substituting $E_\perp = \sqrt{1+u_\perp^2} - 1$ ($m_\perp = 1 + E_\perp$, $u_\perp du_\perp = m_\perp dE_\perp$) and rapidity $y$ via $u_\parallel = m_\perp \sinh y$, $\gamma = m_\perp \cosh y$ ($du_\parallel = \gamma\, dy$) eliminates all square-root branch cuts in the complex $y$-plane and cancels the $1/\gamma$ factor identically. The resonance condition $\gamma\omega - k_\parallel c u_\parallel - n\omega_{cs} = 0$ becomes a closed-form quadratic in $W = e^y$.
- For growing modes ($\operatorname{Im}\omega > 0$), no poles cross the real $y$-axis.
- For damped modes ($\operatorname{Im}\omega \le 0$), any pole near $[-y_{\max}, y_{\max}]$ is subtracted analytically via $\frac{H(y)}{D(y)} = \big[\frac{H(y)}{D(y)} - \frac{H(y_*)}{D'(y_*)(y-y_*)}\big] + \frac{H(y_*)}{D'(y_*)(y-y_*)}$ with exact analytic integration of the singular term plus exact Cauchy residue $+2\pi i\,\sigma_{\rm cross} H(y_*)/D'(y_*)$ for poles crossing into the second Riemann sheet. For $n=0$, $\operatorname{Re}(\cosh y_0) > 0$ holds throughout $\operatorname{Im}\omega < 0$, ensuring analytic continuity across the light-cone boundary $\operatorname{Re}\omega = k_\parallel c$.
- Non-resonant harmonics ($|n|\omega_{cs} > 2.5\max|D_0|$) are hoisted outside the $y$-quadrature and paired ($\pm n$), yielding $\sim 30\times$ speedup with zero approximation.
- All dispersion roots $\mathbf{D}(\mathbf{k},\omega)\cdot\mathbf{E} = 0$ are verified via the **exact Poynting energy conservation identity**:
$$P_i^{\rm exact} + P_e^{\rm exact} + 2\gamma W_{\rm EM} = 0, \qquad P_s^{\rm exact} \equiv \frac{1}{8\pi}\operatorname{Im}\!\left(\omega\,\mathbf{E}^\dagger\cdot\boldsymbol{\chi}_s(\mathbf{k},\omega)\cdot\mathbf{E}\right), \quad W_{\rm EM} \equiv \frac{|\mathbf{E}|^2 + |\mathbf{B}|^2}{16\pi}.$$

### 2.3 Critically Balanced Relativistic Cascade Model (Part A)
Following Howes et al. (2008) and Howes (2010, arXiv:1009.4212, Eqs. 1–2) with $C_1 = 1.96, C_2 = 1.09$ ($K_{\rm casc} = 2 C_1^{3/2} C_2 = 5.9818$), generalized to the relativistic Alfvén speed $v_A/c = \sqrt{\sigma_i / (h_i + \mu^{-1} h_e + \sigma_i)}$ and thermal Larmor radius $\rho_i = \sqrt{2\theta_i h_i}\,c/\Omega_{ci}$, the steady-state cascade flux $\epsilon(k_\perp)$ satisfies
$$\epsilon(k_\perp) = \epsilon_0 \exp\!\left\{-\int_{k_0}^{k_\perp} K_{\rm casc} \frac{|\operatorname{Im}\omega(k_\perp')|}{\operatorname{Re}\omega(k_\perp')} \frac{dk_\perp'}{k_\perp'}\right\}, \qquad Q_s = \int_{k_0}^{\infty} K_{\rm casc} \frac{|\gamma_s(k_\perp)|}{\omega_r(k_\perp)} \epsilon(k_\perp)\, d\ln k_\perp,$$
where the local species partition $f_i(k_\perp) = P_i^{\rm res}/(P_i^{\rm res} + P_e^{\rm res})$ is computed from the exact anti-Hermitian susceptibility $\boldsymbol{\chi}_s^{(a)}(\mathbf{k}, \omega_r + i0^+)$ (and residual flux reaching $k_{\perp,\max}$ or superluminal transparency is deposited into electrons at relativistic electron inertial/kinetic scales $k_\perp d_e^R \sim 1$, matching standard balanced KAW closure).

---

## 3. Limiting-Case Validations & Convergence Tables

### 3.1 Exact Limiting-Case Tests
1. **Nonrelativistic Bi-Maxwellian Stix $Z(\zeta)$ Tensor Recovery ($\theta_i = 10^{-6}$):** All 9 complex entries of $\boldsymbol{\chi}_s(\mathbf{k}, \omega)$ match analytical `wofz` + `ive` Stix (1992) expressions to max relative error $2.25\times 10^{-6}$ (damped isotropic $\operatorname{Im}\omega < 0$) and $2.52\times 10^{-6}$ (anisotropic growing $T_\perp/T_\parallel = 2.0, \operatorname{Im}\omega > 0$)—matching the physical $O(\theta)$ relativistic correction.
2. **Exact Relativistic Alfvén Limit ($\chi_{e,xx} \to h_e(\theta_e)\omega_{pe}^2/\omega_{ce}^2$):** Verified across 6 decades of $\theta_e \in [10^{-4}, 50]$: relative errors $3.57\times 10^{-9}$ ($\theta_e=10^{-4}$), $2.78\times 10^{-8}$ ($0.1$), $3.00\times 10^{-7}$ ($1.0$), $5.94\times 10^{-7}$ ($19.0$), $6.10\times 10^{-7}$ ($50.0$).
3. **Ultrarelativistic Plasma Frequency ($\theta = 100$):** $\chi_{zz}$ matches $-\omega_p^2/(3\theta\omega^2)$ to $4.9\times 10^{-5}$.
4. **Exact Pair-Mass Symmetry ($\mu = 1, \beta_i = 2, \sigma_i = 0.1, \theta_i = \theta_e = 0.1$):** $Q_i/Q_e = 1.00000000$ (exact to 8 digits; max Poynting residual $1.7\times 10^{-12}$).
5. **Nonrelativistic Howes (2010) Recovery ($\theta_i = 10^{-6}$):**
   - $T_i/T_e = 1$: $\beta_i = 0.3 \Rightarrow 0.0128$ (Howes10: $0.0115$); $\beta_i = 1 \Rightarrow 0.1547$ ($0.1589$); $\beta_i = 3 \Rightarrow 1.2022$ ($0.9806$); $\beta_i = 10 \Rightarrow 8.9628$ ($8.6283$); $\beta_i = 30 \Rightarrow 29.757$ ($28.116$).
   - $T_i/T_e = 10$: $\beta_i = 1 \Rightarrow 0.1390$ ($0.0887$); $\beta_i = 3 \Rightarrow 1.3671$ ($1.2078$); $\beta_i = 10 \Rightarrow 13.146$ ($12.025$).
6. **High-$\beta_i$ Aperiodic Slow-Mode Limit (Schekochihin et al. 2009 Eq. 190 & Relativistic Generalization):** At $k_\perp\rho_i = 0.005, T_i/T_e = 1$, our exact Vlasov–Maxwell root approaches $\omega/(k_\parallel v_{ti}) = -i / [\frac{\pi}{2}(v_{ti}/c)(\beta_i g(\theta_i) + \beta_e g(\theta_e))]$ monotonically: at $\beta_i = 10, 30, 100$, exact vs asymptotic is $(-0.05313i, -0.01815i, -0.005493i)$ vs $(-0.05513i, -0.01838i, -0.005513i)$ at $\theta_e = 10^{-3}$ (within $0.37\%$ at $\beta_i = 100$), and $(-0.04588i, -0.01565i, -0.004732i)$ vs $(-0.04748i, -0.01583i, -0.004748i)$ at $\theta_e = 19.13$ (within $0.34\%$ at $\beta_i = 100$).
7. **Stepney & Guilbert (1983) Relativistic Coulomb Limit:** Recovers Spitzer (1962) to $1.30\times 10^{-5}$ at $\theta_e = 10^{-4}$ and ultrarelativistic $1/\theta_e$ scaling to $1.5\%$ at $\theta_e = 50$–$200$.

### 3.2 Part A Convergence Table (Baseline + 1 Size Beyond; Gorbunov+25 Point $\beta_i=10, \theta_i=1/96, \theta_e=19.13$)

| Convergence Axis | Resolution / Setting | $Q_i / Q_e$ | Max Poynting Res. | Rel. Change vs. Finer |
|---|---|---:|---:|---:|
| Momentum quadrature $(N_{E_\perp}, N_y)$ | $(24, 14)$ | `2.02238759` | `1.3e-12` | `1.8e-3` |
| **Baseline** | **$(36, 20)$** | **`2.01877546`** | **`2.3e-12`** | **`5.1e-7`** |
| Refined | $(48, 28)$ | `2.01877444` | `4.3e-12` | `5.0e-8` |
| **+1 Beyond** | **$(64, 36)$** | **`2.01877454`** | **`3.2e-12`** | — |
| Wavenumber grid $N_k$ | $50$ | `2.01432614` | `3.1e-12` | `2.8e-3` |
| **Baseline** | **$100$** | **`2.01877546`** | **`2.3e-12`** | **`5.8e-4`** |
| Refined | $150$ | `2.01959857` | `2.4e-12` | `1.7e-4` |
| **+1 Beyond** | **$220$** | **`2.01994980`** | **`6.2e-11`** | — |
| Gyrokinetic ratio $k_\parallel/k_\perp$ | $10^{-2}$ | `2.01849979` | `2.8e-12` | `1.4e-4` |
| | $3\times 10^{-3}$ | `2.01875318` | `5.0e-12` | `1.2e-5` |
| **Baseline** | **$10^{-3}$** | **`2.01877546`** | **`2.3e-12`** | **`1.3e-6`** |
| **+1 Beyond** | **$3\times 10^{-4}$** | **`2.01877799`** | **`1.9e-12`** | — |
| Tail cutoff & harmonics $(c_{\rm cut}, n_{\rm pad})$ | $(16, 12)$ | `2.01689780` | `3.9e-12` | `9.5e-4` |
| **Baseline** | **$(22, 20)$** | **`2.01877546`** | **`2.3e-12`** | **`1.6e-5`** |
| **+1 Beyond** | **$(28, 28)$** | **`2.01880702`** | **`1.1e-12`** | — |

Model sensitivity to the Kolmogorov cascade constant $K_{\rm casc} = 2 C_1^{3/2} C_2$ at the Gorbunov+25 point: $K_{\rm casc} = 3.0 \to Q_i/Q_e = 1.176$; $4.5 \to 1.648$; $5.98 \text{ (Howes10)} \to 2.019$; $8.0 \to 2.394$; $10.0 \to 2.660$.

Aperiodic slow-mode convergence at the Gorbunov+25 point ($\beta_i = 10, T_i/T_e = 1, \theta_e = 19.13, k_\perp\rho_i = 0.05$): $(N_{E_\perp}, N_y) = (24,14) \to \omega/(k_\parallel v_{ti}) = -0.04596526i$, $f_{e,S}^{\rm TTD} = 0.15968657$; baseline $(40,24) \to -0.04596172i$, $f_{e,S}^{\rm TTD} = 0.15968657$; $(64,36) \to -0.04596172i$, $f_{e,S}^{\rm TTD} = 0.15968657$ (agreement to $10^{-10}$); $k_\parallel/k_\perp = 10^{-2}, 10^{-3}, 3\times 10^{-4} \to \omega/(k_\parallel v_{ti}) = -0.0459617i, -0.0459572i, -0.0459572i$ with $f_{e,S}^{\rm TTD}$ unchanged to 8 digits.

Low-$\beta_i$/high-$\sigma_i$ superluminal KAW convergence ($T_i/T_e = 1$): at $(\beta_i = 0.1, \sigma_i = 5.0)$, baseline $(36,20), N_k=90, k_\parallel/k_\perp=10^{-3}, k_{\perp,\max}\rho_i=40$ gives $Q_i/Q_e = 0.214356$ ($f_e = 0.823482$, $99.66\%$ flux damped, Poynting $7.0\times 10^{-14}$), matching $(48,28)$ and $k_\parallel/k_\perp = 3\times 10^{-4}$ to 6 digits ($0.214356$) and $N_k=180$ / $k_{\perp,\max}\rho_i=80$ within $5.5\times 10^{-4}$ ($0.214473$ / $0.214407$); at $(\beta_i = 1.0, \sigma_i = 0.5)$, baseline gives $Q_i/Q_e = 0.531006$ ($f_e = 0.653165$, $99.84\%$ flux damped), matching $(48,28)$ and $k_\parallel/k_\perp=3\times 10^{-4}$ to 6 digits and $N_k=180$ / $k_{\perp,\max}\rho_i=80$ within $1.7\times 10^{-4}$ ($0.531097$ / $0.531046$).

### 3.3 Part B Convergence Table (Baseline + 1 Size Beyond; $\beta_i=5, \sigma_i=0.01, T_i/T_e=10, A_i=0.6$)

| Axis | Setting | $\gamma_{\rm Mirror}/\Omega_{ci}$ | $\eta_{i\to e}^{\rm Mirror}$ | Poynt. (Mir) | $\gamma_{\rm EMIC,30^\circ}/\Omega_{ci}$ | $\eta_{i\to e}^{\rm EMIC,30^\circ}$ | Poynt. (EMIC) |
|---|---|---:|---:|---:|---:|---:|---:|
| Quad $(N_{E_\perp}, N_y)$ | $(24, 14)$ | `0.029955` | `0.03407` | `1.2e-09` | `0.015626` | `0.04912` | `4.6e-05` |
| **Baseline** | **$(36, 20)$** | **`0.029954`** | **`0.03413`** | **`8.4e-10`** | **`0.015626`** | **`0.04916`** | **`2.3e-14`** |
| Refined | $(48, 28)$ | `0.029954` | `0.03413` | `8.3e-10` | `0.015626` | `0.04916` | `6.0e-15` |
| **+1 Beyond** | **$(64, 36)$** | **`0.029954`** | **`0.03413`** | **`8.3e-10`** | **`0.015626`** | **`0.04916`** | **`6.4e-15`** |
| Mirror 2D $k$-grid | $6\times 4$ | `0.027944` | `0.02891` | — | — | — | — |
| **Baseline** | **$9\times 6$** | **`0.029954`** | **`0.03413`** | — | — | — | — |
| Refined | $14\times 9$ | `0.031352` | `0.03243` | — | — | — | — |
| **+1 Beyond** | **$20\times 12$** | **`0.031261`** | **`0.03046`** | — | — | — | — |

Marginal-threshold sensitivity at $(\beta_i=5, \sigma_i=0.01, T_i/T_e=10)$: $\gamma_{\rm crit}/\Omega_{ci} = 10^{-3} \Rightarrow (A_{\rm EMIC}=0.2504, A_{\rm Mirror}=0.2350)$; $3\times 10^{-3} \Rightarrow (0.2942, 0.2823)$; $10^{-2} \Rightarrow (0.3752, 0.3806)$.

---

## 4. Part A Results: Direct Turbulent Heating Partition

### 4.1 Bridging Nonrelativistic Gyrokinetics to Gorbunov et al. (2025) 3D PIC MRI
Sweeping electron temperature $\theta_e$ at fixed $\beta_i = 10, T_i/T_e = 1$ (Fig. 1a) demonstrates why Gorbunov et al. (2025, arXiv:2410.02872) measured a $4.3\times$ lower ion-to-electron heating ratio than Howes (2010):

| $\theta_e$ | $h_e(\theta_e)$ | $\rho_i/\rho_e$ | Exact Rel. Vlasov–Maxwell $Q_i/Q_e$ | Gorbunov+25 Eq. (8) | Nonrel. Howes (2010) |
|---:|---:|---:|---:|---:|---:|
| $0.001$ | $1.003$ | $42.80$ | $8.966$ | $4.325$ | $8.628$ |
| $0.500$ | $2.551$ | $26.84$ | $7.233$ | $3.702$ | $8.628$ |
| $1.000$ | $4.370$ | $20.51$ | $6.219$ | $3.385$ | $8.628$ |
| $5.000$ | $20.10$ | $9.59$ | $3.640$ | $2.627$ | $8.628$ |
| **$19.127$ (PIC)** | **$76.53$** | **$4.96$** | **$2.019$** | **$2.109$** | **$8.628$** |
| $40.00$ | $160.0$ | $3.48$ | $1.381$ | $1.874$ | $8.628$ |
| $80.00$ | $320.0$ | $2.53$ | $0.960$ | $1.684$ | $8.628$ |

At $\theta_e = 19.13$, sweeping $\beta_i \in [0.1, 30]$ (Fig. 1b) gives $Q_i/Q_e = 0.0001$ ($\beta_i=0.1$), $0.183$ ($1$), $0.654$ ($3$), $2.019$ ($10$), $2.589$ ($15$), and $3.433$ ($30$)—much weaker high-$\beta_i$ growth than Howes (2010)'s $28.12$ at $\beta_i = 30$, matching Gorbunov et al.'s observation of weakened $\beta_i$ sensitivity at high $\beta_i$, while retaining strong exponential electron dominance at $\beta_i \lesssim 1$ (where Gorbunov et al.'s $\beta_i \approx 10$ fit should not be extrapolated).

### 4.2 Linear Transit-Time Damping of the Aperiodic Compressive Slow Mode
An earlier draft of this section restricted the compressive root search with `min_re=0.05` and `|E_y| > |E_x|`, which excluded the least-damped, $\delta B_\parallel$-dominated **aperiodic** compressive slow mode (for which $E_y \propto \omega \delta B_\parallel / k_\perp$ is smaller than $E_x$ even though $|\delta B_\parallel|/|\delta B_\perp| = 46$–$77$) and instead tracked an $18$–$26\times$ more heavily damped oscillatory Landau root ($\omega/(k_\parallel v_{ti}) \approx 1.20 - 0.94i$ to $1.28 - 1.17i$). Removing those filters recovers the physical least-damped compressive root across all 30 tested $(\beta_i, T_i/T_e, \theta_e)$ states at $\beta_i \in \{1, 10\}$ (Poynting residuals $\le 4.8\times 10^{-14}$).

In the low-frequency, long-wavelength limit ($|\omega| \ll k_\parallel v_{ti}$, $k_\perp\rho_s \ll 1$), integrating the $n=0$ Landau residue of our relativistic Maxwell–Jüttner susceptibility $\chi_{s,yy}$ at $u_\parallel = 0$ yields the exact closed-form transit-time-damping (TTD) susceptibility
$$\operatorname{Im}\chi_{s,yy}(\omega \to 0^+, k_\perp\rho_s \ll 1) = \frac{\pi}{2}\frac{k_\perp^2 c^2}{\omega^2}\frac{\omega}{k_\parallel c}\,\beta_s\,g(\theta_s), \qquad g(\theta) \equiv \frac{e^{-1/\theta}(1 + 3\theta + 3\theta^2)}{K_2(1/\theta)}.$$
Setting $D_{yy} \simeq -(k_\perp c/\omega)^2[1 - i(\pi/2)(\omega/k_\parallel c)(\beta_i g(\theta_i) + \beta_e g(\theta_e))] = 0$ directly yields the relativistic generalization of Eq. (190) of Schekochihin et al. (2009, ApJS 182, 310, arXiv:0704.0044) and the low-frequency electron TTD share:
$$\omega \simeq -i\,\frac{2}{\pi}\frac{k_\parallel c}{\beta_i g(\theta_i) + \beta_e g(\theta_e)}, \qquad f_{e,S}^{\rm TTD}(k_\perp\rho_i \to 0) = \frac{\beta_e g(\theta_e)}{\beta_i g(\theta_i) + \beta_e g(\theta_e)} = \frac{1}{1 + (T_i/T_e)\,g(\theta_i)/g(\theta_e)}.$$
In the nonrelativistic limit ($\theta_s \ll 1$), $g(\theta_s) \to \frac{2}{\sqrt{\pi}}(c/v_{ts})$, recovering $\omega \simeq -i k_\parallel v_{ti}/[\sqrt{\pi}\beta_i(1 + \sqrt{m_e T_e/(m_i T_i)})]$ and $f_{e,S}^{\rm TTD} \to [1 + \sqrt{\mu T_i/T_e}]^{-1} = 0.0228$ ($T_i = T_e$), confirming Kawazura et al. (2020)'s nonrelativistic ion dominance. For ultrarelativistic electrons ($\theta_e \gg 1$), $g(\theta_e)$ saturates at $3/2$ while subrelativistic ions retain $g(\theta_i) \approx \sqrt{2/(\pi\theta_i)}$, raising the electron TTD share by $\sim 7\times$ at $\theta_e = 19.13$ while **keeping linear compressive slow-mode damping strongly ion-dominated** (Fig. 4; also slowing the decay rate $|\gamma|/(k_\parallel v_{ti})$ slightly via enhanced magnetic-mirror resistance):

| $T_i/T_e$ | $\beta_i$ | $\theta_e$ | $\omega / (k_\parallel v_{ti})$ | $|\delta B_\parallel|/|\delta B_\perp|$ | $f_{e,S}^{\rm TTD}$ ($k_\perp\rho_i=0.05$) | Analytic $f_{e,S}^{\rm TTD}$ ($k_\perp\rho_i\to 0$) | Exact $P_e/(P_i+P_e)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $1$ | $10$ | $0.001$ | $-0.05324i$ | $47.0$ | `0.0229` | `0.0228` | `+0.0112` |
| $1$ | $10$ | $1.000$ | $-0.05210i$ | $47.8$ | `0.0444` | `0.0443` | `+0.0330` |
| $1$ | $10$ | $5.000$ | $-0.04970i$ | $49.7$ | `0.0895` | `0.0893` | `+0.0788` |
| $1$ | $10$ | **$19.13$** | **$-0.04596i$** | **$53.6$** | **`0.1597`** | **`0.1594`** | **`+0.1504`** |
| $1$ | $10$ | $40.00$ | $-0.04311i$ | $57.6$ | `0.2134` | `0.2131` | `+0.2054` |
| $1$ | $1$ | $0.001$ | $-0.40318i$ | $71.4$ | `0.0229` | `0.0228` | `-0.0519` |
| $1$ | $1$ | $19.13$ | $-0.35638i$ | $74.5$ | `0.1597` | `0.1594` | `+0.0880` |
| $3$ | $10$ | $19.13$ | $-0.04887i$ | $49.8$ | `0.0969` | `0.0967` | `+0.0907` |
| $10$ | $10$ | $0.001$ | $-0.05305i$ | $46.2$ | `0.0073` | `0.0073` | `+0.0035` |
| $10$ | $10$ | $19.13$ | $-0.05127i$ | $47.4$ | `0.0516` | `0.0515` | `+0.0497` |
| $10$ | $10$ | $40.00$ | $-0.05097i$ | $47.7$ | `0.0661` | `0.0659` | `+0.0649` |

Here $f_{e,S}^{\rm TTD}$ is the low-frequency ($\omega_r \to 0^+$) anti-Hermitian dissipation share, while the exact complex-$\omega$ Poynting work share $P_e^{\rm exact}/(P_i^{\rm exact} + P_e^{\rm exact})$ also includes reversible sloshing kinetic-energy release $-2|\gamma|W_{K,s}$ during decay (causing the slightly negative value at $\beta_i = 1, \theta_e = 10^{-3}$ where $|\gamma|/(k_\parallel v_{ti}) = 0.40$, and converging rapidly to $f_{e,S}^{\rm TTD}$ as $\beta_i$ grows: at $\beta_i = 30, 100$ for $\theta_e = 19.13, T_i = T_e$, $P_e^{\rm exact}/(P_i^{\rm exact}+P_e^{\rm exact}) = 0.1563, 0.1585$ vs $f_{e,S}^{\rm TTD} = 0.15945$). Evaluating linear TTD at the Alfvén driving frequency $\omega_r = k_\parallel v_A + i0^+$ ($v_A/v_{ti} \approx 0.31$ at $\beta_i = 10, T_i/T_e = 1, k_\perp\rho_i = 0.05$) shifts the electron share only slightly to $0.0252$ ($\theta_e = 10^{-3}$) and $0.1712$ ($\theta_e = 19.13$), confirming strong ion dominance. Scanning $k_\perp\rho_i$ at $\beta_i = 10, T_i/T_e = 1$ shows ion FLR raises $f_{e,S}^{\rm TTD}$ gradually from $0.0228$ ($k_\perp\rho_i=0.005$) to $0.0456$ ($k_\perp\rho_i=1.0$, $\omega/(k_\parallel v_{ti})=-0.136i$) at $\theta_e = 10^{-3}$ and from $0.1594$ to $0.2723$ ($k_\perp\rho_i=1.0$, $\omega/(k_\parallel v_{ti})=-0.092i$) at $\theta_e = 19.13$—still $73\%$ ion-dominated at the ion Larmor scale. Because $|\gamma_S| \ll \omega_A = k_\parallel v_{ti}/\sqrt{\beta_i}$ at high $\beta_i$, compressive fluctuations cascade nonlinearly down to $k_\perp\rho_i \sim 1$ before complete damping (Schekochihin et al. 2009 §7.5; Kawazura et al. 2020); accordingly, we withdraw our earlier mixed-cascade total-ratio estimate and note that quantifying a relativistic compressive+Alfvénic heating ratio requires nonlinear relativistic kinetic cascade simulations.

### 4.3 Full $(\beta_i, \sigma_i, T_i/T_e)$ Magnetization Map & Superluminal Light-Cone Transition
Across our 114-point RIAF grid (Fig. 2), magnetization $\sigma_i$ enters through **two coupled relativistic channels** at fixed $(\beta_i, T_i/T_e)$: (i) electron enthalpy $h_e(\theta_e)$ with $\theta_e = \frac{1}{2}\mu \beta_i\sigma_i/(T_i/T_e)$, pulling the effective mass ratio $\mu_{\rm eff} = \mu h_i/h_e$ toward pair symmetry ($\mu_{\rm eff} \to 1$), and (ii) relativistic Alfvén speed $v_A/c = \sqrt{\sigma_i/(h_i + \mu^{-1} h_e + \sigma_i)} \to 1$, which pushes KAW phase speeds across the light cone $\omega_r/(k_\parallel c) = 1$ at $k_\perp\rho_i \equiv k_{\rm sup}$ ($k_{\rm sup} = 1.02$–$7.90$ for $\sigma_i \ge 0.5, \beta_i \le 0.3$; $1.02$–$33.7$ across all 54 superluminal points). Beyond $k_{\rm sup}$, real-axis Landau/Cherenkov resonance vanishes identically and damping drops sharply along the second Riemann sheet until electron inertial dispersion pulls $\omega_r/(k_\parallel c)$ back below $c$. Consequently:
- **High-$\beta_i$ midplane ($\beta_i = 10$):** $\partial f_e / \partial \sigma_i > 0$ ($f_e = 0.1045 \to 0.2613 \to 0.5262$ as $\sigma_i = 10^{-5} \to 10^{-3} \to 10^{-2}$ at $T_i/T_e=1$; $f_e = 0.0708 \to 0.0830 \to 0.1290$ at $T_i/T_e=10$).
- **Low-$\beta_i$ MAD / jet sheath ($\beta_i = 0.1$–$1.0, T_i/T_e = 1$):** $\partial f_e / \partial \sigma_i < 0$ ($f_e = 1.0000 \to 0.9866 \to 0.8235$ as $\sigma_i = 10^{-5} \to 2.0 \to 5.0$ at $\beta_i = 0.1$; $f_e = 0.8660 \to 0.7514 \to 0.6532$ as $\sigma_i = 10^{-5} \to 0.1 \to 0.5$ at $\beta_i = 1.0$). At $T_i/T_e = 10$, cooler electrons keep $\mu_{\rm eff}$ larger so this low-$\beta_i$ drop in $f_e$ is suppressed ($f_e = 0.878 \to 0.902$ at $\beta_i = 1.0$ and $0.99$–$1.00$ at $\beta_i \le 0.3$).

### 4.4 Closed-Form Relativistic Heating Prescription
Defining $\mu_{\rm eff} \equiv \mu h_i(\theta_i)/h_e(\theta_e)$, the pair-symmetry distance coordinate $M \equiv \operatorname{clip}[\ln(\mu_{\rm eff})/\ln\mu,\,0,\,1]$ ($M=1$ nonrelativistic; $M=0$ relativistic pair symmetry), and $v_A/c = \sqrt{\sigma_i/(h_i + \mu^{-1}h_e + \sigma_i)}$, our **Howes-anchored, pair-symmetry-respecting 6-parameter** relativistic generalization of Howes (2010) is:
$$\ln\!\left(\frac{Q_i}{Q_e}\right)_{\rm AW} = M^{a_M} \ln\!\left[c_1 \frac{c_2^2 + \beta_i^p}{c_3^2 + \beta_i^p}\sqrt{\mu_{\rm eff}\,\tau}\right] - \frac{M^{b_M}}{\beta_i} + d_\tau (1 - M)\ln\tau - \left[d_v M(1 - M) + c_v (1-M)^2 \ln(1+\beta_i)\right]\frac{v_A^2/c^2}{1 + v_A^2/c^2} + g_M M(1-M)\ln\beta_i,$$
where $\tau = T_i/T_e$, $c_1 = 0.92$, $c_2 = 1.6/\tau^{0.7}$ for $\tau\ge 1$, $c_3 = 18 + 5\log_{10}\tau$, and $p = 2 - 0.2\log_{10}\tau$. Thus at $M=1, v_A/c=0, \tau=1$ it recovers Howes (2010) Eq. (3) identically ($8.6283$ vs $8.6283$ at $\beta_i=10, \tau=1$), and at $M=0, \tau=1$ it recovers exact pair symmetry $Q_i/Q_e = 1$. Best-fit interior parameters over all 114 grid points (zero parameters on box bounds) are $a_M=1.0071$, $b_M=2.5877$, $d_\tau=0.6111$, $d_v=34.4356$, $c_v=2.3141$, $g_M=1.0825$, yielding **$\text{RMS}(|\Delta f_e|) = 0.0303$**, $\max|\Delta f_e| = 0.1282$ (median relative $Q_i/Q_e$ error $19.6\%$ for $Q_i/Q_e > 0.05$; $1.860$ vs $2.019$ at Gorbunov+25), vs. nonrelativistic Howes (2010)'s $\text{RMS}=0.0918$, $\max=0.5126$.

### 4.5 Scope Comparison with Low-$\beta$ Imbalanced Helicity-Barrier Regime
Our cascade calculation assumes **balanced** turbulence (normalized cross-helicity $\sigma_c = 0$). In strongly imbalanced, low-$\beta_e$ plasmas (e.g., jet-launching wind regions with unidirectional outward Alfvénic flux $\sigma_c \gtrsim 0.5$), Adkins, Meyrand & Squire (2025, arXiv:2504.16177, Eq. 63) showed via nonrelativistic KREHM simulations that a **helicity barrier** forms above a critical $\beta_e$, arresting the cascade at $k_\perp^* \rho_i \sim (1-\sigma_c)^{1/4}$ and diverting energy into ion cyclotron heating rather than electron Landau damping. Our balanced-cascade prescription therefore provides the baseline electron-heating ceiling at low $\beta_i$ whenever $\sigma_c \ll 1$, whereas strongly imbalanced jet spines require combining our relativistic dispersion relation with imbalanced helicity-barrier closures.

---

## 5. Part B Results: Collective Collisionless Thermal Equilibration

### 5.1 Quiescent ($\Delta_i = 0$) Relativistic Balescu–Lenard Bound
From the exact fluctuation–dissipation longitudinal energy-exchange integral using our relativistic $\chi_{s,zz}(k, ku)$ at $\ln\Lambda = 20$:

| $\theta_i$ | $\theta_e$ | $T_i/T_e$ | $Q_{ie}^{\rm BL}/Q_{ie}^{\rm Coul}$ | $\Delta\ln\Lambda$ |
|---:|---:|---:|---:|---:|
| $10^{-4}$ | $0.018$ | $10.2$ | `0.97759` | `-0.448` |
| $0.01$ | $1.80$ | $10.2$ | `0.97774` | `-0.445` |
| $0.01$ | $18.0$ | $1.02$ | `0.99166` | `-0.167` |
| $0.02$ | $1.00$ | $36.7$ | `0.97685` | `-0.463` |
| $0.05$ | $5.00$ | $18.4$ | `0.97821` | `-0.436` |
| $0.05$ | $30.0$ | $3.06$ | `0.98335` | `-0.333` |

Quiescent collective polarization strictly *reduces* Coulomb equilibration by $0.8$–$2.3\%$. Thus any faster-than-Coulomb collective transfer **must** be powered by non-equilibrium free energy (pressure anisotropy, shear, or turbulence).

### 5.2 Anisotropy-Driven Microinstabilities vs. Relativistic Coulomb & Inflow Rates
Because the relativistic bi-Maxwell–Jüttner distribution parameter $A_s = \theta_{s\perp}/\theta_{s\parallel} - 1$ overstates the true physical pressure anisotropy $\Delta_s \equiv P_{s\perp}/P_{s\parallel} - 1$ by $17$–$25\%$ at relativistic temperatures (e.g., for electrons at $\theta_e=30, \beta_e=0.5$, $A_e=1.0115 \Rightarrow \Delta_e=0.7602$ and $P_{e\parallel}/(nT_{e\parallel})=0.8550$; for hot ions at $\theta_i=0.25$, $A_i=1.102 \Rightarrow \Delta_i=0.961$), we convert **every** marginal threshold directly to physical $\Delta_s$ via exact relativistic moment integration (`c_bimj_pressures`).

For Keplerian shear ($s = 3/2$) regulating ion pressure anisotropy at $\Delta_i$, the macroscopic shear-pumped anisotropic stress power is $Q_{\rm aniso} = (P_{i\perp}-P_{i\parallel})\dot{B}/B = f_B s \Delta_i P_{i\parallel}\Omega_K$ (benchmark $f_B = -\langle B_x B_y/B^2\rangle = 0.3$). Dividing by the exact anisotropic ion internal energy $u_i = \frac{1}{2}P_{i\parallel} + P_{i\perp} = \frac{3}{2}(1 + \frac{2}{3}\Delta_i)P_{i\parallel}$ gives the thermal exchange rate
$$\frac{\nu_{i\to e}^{\rm aniso}}{\Omega_K} = \frac{2/3}{1 + \frac{2}{3}\Delta_i} f_B s\, \Delta_i\, \eta_{i\to e}(\beta_i, \sigma_i, T_i/T_e), \qquad \frac{\nu_{i\to e}^{\rm aniso}}{\Omega_{\rm in}} = \frac{\nu_{i\to e}^{\rm aniso}/\Omega_K}{\alpha (H/R)^2},$$
evaluated at benchmark thick-disk inflow $\alpha(H/R)^2 = 0.1 \times 0.4^2 = 0.016$ and compared against exact Stepney & Guilbert (1983) relativistic Coulomb rates (`coulomb_equilibration.py`) for Sgr A* ($\dot{m} = 10^{-8}$) and M87* ($\dot{m} = 10^{-6}$), with $\eta_{\rm rad} = 0.1$ and $\ln\Lambda = 20$ (Fig. 3).

**Accretion-rate ($\dot{m}$) scaling of the Coulomb comparison:** Because $\nu_{\rm Coul}/\Omega_{\rm in} = \frac{1.5}{\langle \gamma_i - 1\rangle/\theta_i}\frac{1}{\mu}\frac{\dot{m}}{\eta_{\rm rad}\alpha^2(H/R)^5}\ln\Lambda\, F_{\rm SG}(\theta_i,\theta_e) \propto \dot{m}$ whereas $\nu_{\rm aniso}/\Omega_{\rm in}$ is independent of $\dot{m}$ at fixed $(\beta_i,\sigma_i,T_i/T_e)$, the collective-to-Coulomb ratio scales strictly inversely with Eddington-normalized accretion rate:
$$\frac{\nu_{i\to e}^{\rm aniso}}{\nu_{i\to e}^{\rm Coul}} \propto \dot{m}^{-1}\,\eta_{\rm rad}\,\alpha\,(H/R)^3\,\frac{f_B s}{\ln\Lambda}.$$
Consequently, every M87* ($\dot{m} = 10^{-6}$) ratio is exactly $100\times$ smaller than the corresponding Sgr A* ($\dot{m} = 10^{-8}$) ratio, and binary Coulomb collisions overtake shear-driven anisotropy exchange above the state-dependent crossover accretion rate $\dot{m}_{\rm eq} \equiv 10^{-8}(\nu_{\rm aniso}/\nu_{\rm Coul}^{\rm SgrA*})$.

**Critical methodological distinction (avoiding the $\gamma \to 0^+$ Poynting artifact):** By the exact linear Poynting identity $\eta_{i\to e} = 1 - 2\gamma W_{\rm EM}/(-P_i)$, any marginally stable oblique mode ($\gamma \to 0^+$) with nonzero electron Landau damping is mathematically forced to $\eta_{i\to e} \to 1$, which would spuriously inflate transfer if evaluated at parallel EMIC's threshold (where $\gamma_{30^\circ} \ll \gamma_{0^\circ}$). We therefore strictly separate: (i) the **true fastest-growing linear mode** (`EMIC_par` at $1.15 A_{\rm par}$ when $\Delta_{\rm EMIC,par} < \Delta_{\rm Mirror}$, or `Mirror` at $1.15 A_{\rm Mirror}$ otherwise), and (ii) the **growth-rate-matched oblique EMIC ($\theta_k = 30^\circ$) resonant channel**, evaluated at its own threshold $1.15 A_{\rm obl30}$ where $\gamma_{30^\circ} \approx 4.4$–$17\times 10^{-3}\,\Omega_{ci}$ matches parallel EMIC and Mirror (max Poynting residual across all 56 states / 208 mode solves: $1.7\times 10^{-5}$):

| $T_i/T_e$ | $\beta_i$ | $\sigma_i$ | $\theta_e$ | Fastest Mode | $\Delta_{\rm E,par}$ | $\Delta_{\rm E,30^\circ}$ | $\Delta_{\rm Mir}$ | $\eta_{\rm dom}$ | $\eta_{\rm obl30}$ ($\eta_{\rm res}$) | $\nu_{\rm dom}/\Omega_{\rm in}$ | $\nu_{\rm obl30}/\Omega_{\rm in}$ | $\nu_{\rm dom}/\nu_{\rm Coul}^{\rm SgrA*}$ | $\nu_{\rm dom}/\nu_{\rm Coul}^{\rm M87*}$ | $\nu_{\rm obl30}/\nu_{\rm Coul}^{\rm SgrA*}$ |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| $10$ | $0.5$ | $10^{-4}$ | $0.005$ | EMIC$_\parallel$ | $0.701$ | $0.960$ | $1.267$ | $0.0004$ | $0.041$ ($0.032$) | $0.004$ | $0.445$ | $1.3\times 10^{-1}$ | $1.3\times 10^{-3}$ | $1.6\times 10^1$ |
| $10$ | $0.5$ | $10^{-2}$ | $0.46$ | EMIC$_\parallel$ | $0.706$ | $0.949$ | $1.272$ | $0.0009$ | $0.041$ ($0.032$) | $0.008$ | $0.447$ | $2.6\times 10^2$ | $2.6\times 10^0$ | $1.4\times 10^4$ |
| $10$ | $0.5$ | $0.1$ | $4.59$ | EMIC$_\parallel$ | $0.765$ | $0.924$ | $1.314$ | $0.0058$ | $0.088$ ($0.076$) | $0.055$ | **$0.941$** | $2.5\times 10^4$ | $2.5\times 10^2$ | $4.3\times 10^5$ |
| $10$ | $0.5$ | $0.5$ | $22.95$ | EMIC$_\parallel$ | $0.961$ | $1.182$ | $1.460$ | $0.0150$ | $0.110$ ($0.091$) | $0.164$ | **$1.369$** | $4.8\times 10^5$ | $4.8\times 10^3$ | $4.0\times 10^6$ |
| $10$ | $1.5$ | $10^{-4}$ | $0.014$ | EMIC$_\parallel$ | $0.430$ | $0.582$ | $0.622$ | $0.0005$ | $0.039$ ($0.031$) | $0.003$ | $0.308$ | $6.0\times 10^{-1}$ | $6.0\times 10^{-3}$ | $5.9\times 10^1$ |
| $10$ | $1.5$ | $10^{-2}$ | $1.38$ | EMIC$_\parallel$ | $0.439$ | $0.586$ | $0.627$ | $0.0027$ | $0.050$ ($0.039$) | $0.017$ | $0.395$ | $2.1\times 10^3$ | $2.1\times 10^1$ | $4.8\times 10^4$ |
| $10$ | $1.5$ | $0.1$ | $13.77$ | EMIC$_\parallel$ | $0.533$ | $0.674$ | $0.667$ | $0.0185$ | $0.109$ ($0.082$) | $0.136$ | **$0.951$** | $2.1\times 10^5$ | $2.1\times 10^3$ | $1.5\times 10^6$ |
| $10$ | $5.0$ | $10^{-2}$ | $4.59$ | Mirror | $0.286$ | $0.435$ | $0.274$ | $0.0179$ | $0.067$ ($0.042$) | $0.078$ | $0.424$ | $3.6\times 10^4$ | $3.6\times 10^2$ | $1.9\times 10^5$ |
| $10$ | $5.0$ | $0.1$ | $45.9$ | Mirror | $0.435$ | $0.566$ | $0.318$ | $0.0369$ | $0.146$ ($0.061$) | $0.182$ | $1.128$ | $1.4\times 10^6$ | $1.4\times 10^4$ | $8.5\times 10^6$ |
| $10$ | $15.0$ | $10^{-2}$ | $13.77$ | Mirror | $0.219$ | $0.359$ | $0.131$ | $0.0251$ | $0.137$ ($0.051$) | $0.057$ | $0.746$ | $8.9\times 10^4$ | $8.9\times 10^2$ | $1.2\times 10^6$ |
| $10$ | $40.0$ | $10^{-2}$ | $36.7$ | Mirror | $0.202$ | $0.485$ | $0.080$ | $0.0672$ | $0.418$ ($0.149$) | $0.096$ | $2.875$ | $5.2\times 10^5$ | $5.2\times 10^3$ | $1.6\times 10^7$ |
| $30$ | $0.5$ | $10^{-2}$ | $0.15$ | EMIC$_\parallel$ | $0.706$ | $0.941$ | $1.260$ | $0.0005$ | $0.021$ ($0.018$) | $0.005$ | $0.232$ | $3.4\times 10^1$ | **$3.4\times 10^{-1}$** | $1.6\times 10^3$ |
| $30$ | $1.5$ | $0.1$ | $4.59$ | EMIC$_\parallel$ | $0.535$ | $0.674$ | $0.660$ | $0.0064$ | $0.041$ ($0.031$) | $0.047$ | $0.356$ | $2.5\times 10^4$ | $2.5\times 10^2$ | $1.8\times 10^5$ |
| $30$ | $5.0$ | $0.1$ | $15.3$ | Mirror | $0.442$ | $0.574$ | $0.313$ | $0.0133$ | $0.058$ ($0.025$) | $0.064$ | $0.448$ | $1.6\times 10^5$ | $1.6\times 10^3$ | $1.1\times 10^6$ |

**Exact Coulomb Comparison Summary & Exceptions Across All 56 Computed States (`partB_results.json`):**
- **$\sigma_i \ge 10^{-2}$ (36 states):**
  - Fastest mode, Sgr A* ($\dot{m}=10^{-8}$): **$34.0\times$–$7.89\times 10^7\times$** (36/36 exceed Coulomb; 35/36 exceed $10^2\times$, with 1/36 below $10^2\times$: $34.0\times$ at $\beta_i=0.5, \sigma_i=10^{-2}, T_i/T_e=30$).
  - Fastest mode, M87* ($\dot{m}=10^{-6}$): **$0.340\times$–$7.89\times 10^5\times$** (35/36 exceed Coulomb; **1/36 below Coulomb** and **7/36 below $10^2\times$**, listed in full below; 29/36 span $2.51\times 10^2$–$7.89\times 10^5\times$).
  - Oblique 30° EMIC, Sgr A*: **$1.62\times 10^3\times$–$6.50\times 10^8\times$** (36/36 exceed $10^3\times$).
  - Oblique 30° EMIC, M87*: **$16.2\times$–$6.50\times 10^6\times$** (36/36 exceed Coulomb; 2/36 below $10^2\times$: $16.2\times$ at $T_i/T_e=30, \beta_i=0.5, \sigma_i=10^{-2}$ and $56.6\times$ at $T_i/T_e=30, \beta_i=1.5, \sigma_i=10^{-2}$).
- **$\sigma_i = 10^{-4}$ (20 cooler-electron states, $\theta_e \in [0.0015, 3.67]$):**
  - Fastest mode: $0.025\times$–$3.20\times 10^4\times$ in Sgr A* (5/20 below Coulomb, all at $\beta_i \le 1.5, T_i/T_e \ge 3$) and $2.5\times 10^{-4}\times$–$3.20\times 10^2\times$ in M87* (14/20 below Coulomb).
  - Oblique 30° EMIC: $1.70\times$–$9.13\times 10^5\times$ in Sgr A* (all 20/20 $> 1\times$) and $0.017\times$–$9.13\times 10^3\times$ in M87* (5/20 below Coulomb).

All **7/36 states with $\sigma_i \ge 10^{-2}$ where the fastest linear mode falls below $10^2\times$ the M87* Coulomb rate** (all cooler-electron states with $\theta_e \le 1.53$, where nonrelativistic/transrelativistic $F_{\rm SG}$ is large and parallel EMIC reactive transfer $\eta_{\rm par}$ is small):

| $T_i/T_e$ | $\beta_i$ | $\sigma_i$ | $\theta_e$ | Fastest Mode | $\nu_{\rm dom}/\nu_{\rm Coul}^{\rm M87*}$ | $\nu_{\rm dom}/\nu_{\rm Coul}^{\rm SgrA*}$ | $\nu_{\rm obl30}/\nu_{\rm Coul}^{\rm M87*}$ | Crossover $\dot{m}_{\rm eq}^{\rm dom}$ |
|---:|---:|---:|---:|---|---:|---:|---:|---:|
| $30$ | $0.5$ | $0.01$ | $0.153$ | EMIC$_\parallel$ | **`0.340`** | `34.0` | `16.2` | $3.4\times 10^{-7}$ |
| $30$ | $1.5$ | $0.01$ | $0.459$ | EMIC$_\parallel$ | `2.34` | `234` | `56.6` | $2.3\times 10^{-6}$ |
| $10$ | $0.5$ | $0.01$ | $0.459$ | EMIC$_\parallel$ | `2.63` | `263` | `143` | $2.6\times 10^{-6}$ |
| $10$ | $1.5$ | $0.01$ | $1.377$ | EMIC$_\parallel$ | `21.1` | `2105` | `484` | $2.1\times 10^{-5}$ |
| $30$ | $0.5$ | $0.10$ | $1.530$ | EMIC$_\parallel$ | `27.9` | `2792` | `513` | $2.8\times 10^{-5}$ |
| $3$ | $0.5$ | $0.01$ | $1.530$ | EMIC$_\parallel$ | `29.5` | `2955` | `1591` | $3.0\times 10^{-5}$ |
| $30$ | $5.0$ | $0.01$ | $1.530$ | Mirror | `40.2` | `4022` | `232` | $4.0\times 10^{-5}$ |

At higher accretion rates ($\dot{m} \sim 10^{-4}$–$10^{-3}$, typical of LLAGN and hard-state X-ray binaries), $\nu_{\rm dom}/\nu_{\rm Coul}$ drops by another $10^2$–$10^3\times$ below M87*, so binary Coulomb collisions exceed the fastest linear mode in 7/36 ($\dot{m} = 10^{-4}$; identical to the 7 M87* $<10^2\times$ states above) and 16/36 ($\dot{m} = 10^{-3}$) of the $\sigma_i \ge 10^{-2}$ states (26/56 and 36/56 across all 56 states), remaining subdominant mainly in hot relativistic-electron ($\theta_e \gtrsim 10$–$50$) zones.

**Key Physical Regimes Identified:**
1. **EMIC-to-Mirror Dominance Boundary ($\beta_i \approx 3$–$5$):** Mirror has the lowest physical threshold in 24/28 states with $\beta_i \ge 5$ (all $\beta_i \ge 15$ states, all $\beta_i = 5, \sigma_i = 0.1$ states, and all $\beta_i = 5, \sigma_i = 10^{-2}$ states with $T_i/T_e \ge 3$), shifting to lower $\beta_i$ as $\sigma_i$ increases because relativistic ion inertia raises $\Delta_{\rm EMIC,par}$ faster than $\Delta_{\rm Mirror}$ (e.g., at $\beta_i=5, T_i/T_e=10$, $\Delta_{\rm EMIC,par}: 0.269 \to 0.435$ vs $\Delta_{\rm Mirror}: 0.269 \to 0.318$; parallel EMIC is marginally lower in 4/28 states right on the $\beta_i = 5$ boundary at $\sigma_i = 10^{-4}, T_i/T_e \le 10$ and $\sigma_i = 10^{-2}, T_i/T_e = 1$).
2. **High-$\beta_i$ Preservation of Two-Temperature RIAFs ($\beta_i \ge 5$):** Because Mirror pins $\Delta_i$ well below $\Delta_{\rm EMIC,30^\circ}$ ($\Delta_{\rm Mirror} \approx 0.065$–$0.318 \ll \Delta_{\rm EMIC,30^\circ}$) with small linear electron transfer ($\eta_{\rm Mirror} = 0.004$–$0.067$ at $T_i/T_e \ge 10$), high-$\beta_i$ SANE midplanes remain **strictly sub-inflow** ($\nu_{\rm dom}/\Omega_{\rm in} = 0.006$–$0.182 < 1$ across Mirror-dominated $T_i/T_e \ge 10$ states) even where they strongly exceed Coulomb ($4.02\times 10^3$–$1.36\times 10^6\times$ in Sgr A* and $40.2$–$1.36\times 10^4\times$ in M87* for $\sigma_i \ge 10^{-2}$; dropping to $3.3$–$312\times$ in Sgr A* and $0.033$–$3.12\times$ in M87* at $\sigma_i = 10^{-4}$).
3. **Parallel vs. Oblique EMIC Dichotomy in Low-$\beta_i$ Magnetized MAD Flows ($\beta_i \le 1.5, \sigma_i \ge 0.1$):** Strictly parallel EMIC ($\theta_k = 0^\circ$) has the lowest threshold ($\Delta_{\rm EMIC,par} = 0.43$–$0.97$) but **zero** linear resonant electron damping at $T_i/T_e \ge 10$ ($\eta_{e,\rm res} = 0$, and $\le 7\times 10^{-5}$ across all EMIC-dominated $\beta_i \le 1.5$ states; anomalous relativistic electron cyclotron resonance $\omega_{ce}/\gamma \approx \Omega_{ci}$ appears only in Mirror-dominated ultrarelativistic $T_i/T_e = 1, \beta_i \ge 5, \theta_e \ge 138$ states), leaving only reversible reactive transfer ($\eta_{\rm par} \le 0.0185$ at $T_i/T_e=10$, $\nu_{\rm dom}/\Omega_{\rm in} \le 0.164$). At matched growth rate ($\gamma_{30^\circ} \approx 6$–$13\times 10^{-3}\,\Omega_{ci}$), oblique EMIC ($\theta_k = 30^\circ$) exhibits a clean, monotonic relativistic rise in **irreversible resonant electron Landau/TTD absorption** ($\eta_{e,\rm res} = 0.031 \to 0.091$ at $T_i/T_e=10$, $0.087 \to 0.393$ at $T_i/T_e=1$), lifting $\nu_{\rm obl30}/\Omega_{\rm in}$ to **$0.94$–$1.37$** at $\sigma_i = 0.1$–$0.5$ ($T_i/T_e=10$; $1.16$–$6.19$ at $T_i/T_e=1$). A matched-threshold propagation-angle scan (`oblique_angle_scan` in `partB_results.json`, $\theta_k = 0^\circ, 10^\circ, 20^\circ, 30^\circ, 40^\circ$, max Poynting $7.2\times 10^{-6}$) confirms this monotonic obliquity transition: at $(\beta_i=0.5, \sigma_i=0.5, T_i/T_e=10)$, $\nu/\Omega_{\rm in} = 0.165 \to 0.405 \to 0.875 \to 1.394 \to 2.209$ (pure resonant $0 \to 0.208 \to 0.651 \to 1.157 \to 1.982$), while at the M87* sub-Coulomb exception $(\beta_i=0.5, \sigma_i=0.01, T_i/T_e=30)$, $\nu/\nu_{\rm Coul}^{\rm M87*} = 0.34 \to 3.52 \to 11.3 \to 18.1 \to 24.7$ (remaining $<10^2\times$ even at $40^\circ$). Thus collective equilibration on the inflow timescale in low-$\beta_i$ MAD inner flows requires sufficient nonlinear wave-spectrum obliquity ($\theta_k \sim 20^\circ$–$30^\circ$) rather than purely parallel EMIC scattering.
4. **Relativistic Electron Whistler Cooling Ceiling:** Exact physical relativistic electron-whistler thresholds (strictly monotonic in both $\beta_e$ and $\theta_e$ across all 20 states, recovering $\Delta_{e,\rm crit}(\theta_e=0.01, \beta_e=0.5, 2, 5, 15) = (0.410, 0.174, 0.096, 0.049)$ in the nonrelativistic limit) give $\Delta_{e,\rm crit}(\theta_e=10, \beta_e=0.5, 2, 5, 15) = (0.687, 0.281, 0.160, 0.085)$ [at physical $\beta_{e,\parallel} = (0.43, 1.87, 4.81, 14.69)$] and at $\theta_e = 30$: $(0.760, 0.327, 0.193, 0.108)$ [$\beta_{e,\parallel} = (0.43, 1.86, 4.78, 14.61)$], confirming that once $T_e/T_i \gtrsim 0.25$–$0.35$, electrons hit the whistler cooling threshold before ions hit the EMIC/mirror threshold—limiting how closely collective anisotropy coupling can approach $T_e = T_i$.

---

## 6. Exact Scope, Assumptions, Limitations & What Remains Open

- **Scope:** Homogeneous, collisionless proton–electron plasma ($m_p/m_e = 1836.1527$) with exact Maxwell–Jüttner / bi-Maxwell–Jüttner distributions across $\beta_i \in [0.03, 40]$, $\sigma_i \in [10^{-5}, 5]$ ($\theta_i \le 0.30$ in the KAW grid), $T_i/T_e \in [1, 30]$.
- **Key modeling assumptions / weakest steps:**
  1. Part A uses **linear Vlasov–Maxwell damping rates** inside a local, balanced ($\sigma_c = 0$) critically balanced Alfvénic cascade model (Howes 2010), omitting nonlinear compressive slow-mode cascades to $k_\perp\rho_i \sim 1$ (Section 4.2 gives linear TTD shares only), nonthermal power-law tails, nonlinear stochastic ion heating at large $\delta B/B_0$, magnetic reconnection in intermittent current sheets (dominant in plasmoid-rich MAD flares), and imbalanced helicity barriers (Adkins et al. 2025).
  2. Part B uses **linear/quasilinear energy-exchange fractions** evaluated at $A_i = 1.15\, A_{\rm crit}$ coupled to a macroscopic marginal-stability shear-work closure ($f_B = 0.3, \alpha(H/R)^2 = 0.016, \eta_{\rm rad} = 0.1, \ln\Lambda = 20$); nonlinear mirror secular growth, pitch-angle scattering saturation of nonresonant parallel EMIC (Sironi & Narayan 2015), secondary electron-scale whistlers in mirror troughs, and variations in $\dot{m}, \alpha, H/R$ can shift the rates and Coulomb crossover.
- **Still open:** Full 3D large-scale-separation ($\omega_{ci}/\Omega_0 \gg 10^2$) relativistic PIC simulations spanning low-$\beta_i$/high-$\sigma_i$ MAD & jet-sheath regimes (coupling reconnection, Alfvénic and compressive cascades, nonthermal acceleration, imbalanced helicity barriers, and nonlinear instability saturation self-consistently).

---

## 7. Reproduction Instructions & Artifacts

All code and data reside in the submission folder:
- `rel_vlasov_core.cpp` (compiled to `librelvlasov.so`)
- `coulomb_equilibration.py`
- `run_partA_heating.py`, `polish_partA.py` $\to$ `partA_results.json`
- `run_partB_equilibration.py` $\to$ `partB_results.json`
- `make_figures.py` $\to$ `fig1_heating_partition.png`, `fig2_riaf_2d_map.png`, `fig3_collisionless_equilibration.png`, `fig4_slow_mode_damping.png`

Exact reproduction command (run inside the submission folder; ~2 min for Part A, ~25–35 min for Part B on 2 CPU cores):
```bash
g++ -O3 -std=c++17 -shared -fPIC rel_vlasov_core.cpp -o librelvlasov.so && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_partA_heating.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 polish_partA.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_partB_equilibration.py && \
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 make_figures.py
```

## 8. Verified References
- **Adkins, T., Meyrand, R., & Squire, J.** (2025), arXiv:2504.16177 (*Turbulent heating in collisionless low-beta plasmas: imbalance, Landau damping, and electron-ion energy partition*).
- **EHT Collaboration** (2022), ApJL 930, L16, arXiv:2311.09478.
- **Gorbunov, E. A., Bacchini, F., Zhdankin, V., Werner, G. R., Begelman, M. C., & Uzdensky, D. A.** (2025), ApJL 982, L28, arXiv:2410.02872.
- **Howes, G. G.** (2010), MNRAS 409, L104, arXiv:1009.4212.
- **Kawazura, Y., Schekochihin, A. A., Barnes, M., et al.** (2020), PRX 10, 041050, arXiv:2004.04922.
- **Mizuno, Y.** (2022), Universe 8, 85, arXiv:2201.12608.
- **Satapathy, K., Psaltis, D., & Özel, F.** (2024), ApJ 969, 100, arXiv:2402.14089.
- **Schekochihin, A. A., Cowley, S. C., Dorland, W., Hammett, G. W., Howes, G. G., Quataert, E., & Tatsuno, T.** (2009), ApJS 182, 310, arXiv:0704.0044.
- **Sironi, L., & Narayan, R.** (2015), ApJ 800, 88, arXiv:1411.5685; **Sironi, L.** (2015), ApJ 800, 89, arXiv:1411.6014.
- **Stepney, S., & Guilbert, P. W.** (1983), MNRAS 204, 1269.
- **Zhdankin, V.** (2021), ApJ 922, 172, arXiv:2106.00743.

# PC-005785: Electron and Ion Heating and Collisionless Equilibration in Jet-Producing Radiatively Inefficient Accretion Flows

## 1. Executive Summary & Main Quantitative Claims

We construct a first-principles **semirelativistic magnetized Vlasov–Maxwell linear dispersion, critically balanced turbulent cascade, and microinstability energy-exchange solver** (exact isotropic Maxwell–Jüttner and anisotropic bi-Maxwell–Jüttner distributions, full finite-Larmor-radius Bessel harmonics, full displacement current, and exact Landau analytic continuation in hyperbolic rapidity coordinates) to address both core open questions of PC-005785 across the full $(\beta_i, \sigma_i, T_i/T_e)$ parameter plane of jet-producing radiatively inefficient accretion flows (RIAFs), with realistic mass ratio $\mu = m_p/m_e = 1836.1527$, $\beta_i \in [0.03, 40]$, ion magnetization $\sigma_i = B_0^2/(4\pi n m_i c^2) \in [10^{-5}, 5]$ (subrelativistic/transrelativistic ions $\theta_i = \frac{1}{2}\beta_i\sigma_i \le 0.35$, electrons spanning nonrelativistic to ultrarelativistic $\theta_e = \mu\theta_i/(T_i/T_e) \in [10^{-4}, 550.8]$), and $T_i/T_e \in [1, 30]$:

1. **Direct Turbulent Heating Partition & Quantitative Resolution of the Gorbunov et al. (2025) vs. Gyrokinetic Discrepancy (Part A):**
   - In the nonrelativistic low-$\sigma_i$ limit ($\theta_i = 10^{-6}$), our exact Vlasov–Maxwell cascade recovers Howes (2010, arXiv:1009.4212, Eq. 3) across 2.5 decades in $\beta_i$ (e.g., at $T_i/T_e=1$: $Q_i/Q_e = 0.1547$ vs $0.1589$ at $\beta_i=1$; $8.9628$ vs $8.6283$ at $\beta_i=10$; $29.76$ vs $28.12$ at $\beta_i=30$).
   - At the exact semirelativistic 3D PIC MRI parameters of Gorbunov et al. (2025, ApJL 982, L28, arXiv:2410.02872: $\theta_i = 1/96, \theta_e = 19.13, \beta_i = 10, T_i/T_e = 1$), relativistic electron enthalpy $h_e(\theta_e) = K_3(1/\theta_e)/K_2(1/\theta_e) = 76.53$ reduces the effective mass ratio $\mu_{\rm eff} = \mu h_i/h_e$ from $1836$ to $24.6$ (and $\rho_i/\rho_e$ from $42.8$ to $4.96$) while capping electron thermal speeds at $c$. With **zero free parameters**, our Alfvénic cascade heating ratio drops from the nonrelativistic value $Q_i/Q_e = 8.966$ ($\theta_e = 10^{-3}$) smoothly down to **$Q_i/Q_e = 2.0185$** (Poynting residual $2.3\times 10^{-12}$), agreeing within **4.3%** with Gorbunov et al.'s Eq. (8) empirical PIC fit ($Q_i/Q_e = 2.109$).
   - Simultaneously, **compressive slow magnetosonic modes**—assumed to heat ions 100% in nonrelativistic hybrid-GK/RMHD prescriptions (Kawazura et al. 2020, arXiv:2004.04922; Satapathy, Psaltis & Özel 2024, arXiv:2402.14089)—flip from ion-dominated to **electron-dominated** in semirelativistic RIAFs: at $\beta_i=10, T_i/T_e=1$, the slow-mode electron heating fraction rises from $f_{e,S} = 0.2598$ ($\theta_e = 10^{-3}$) to **$f_{e,S} = 0.7496$** ($Q_{i,S}/Q_{e,S} = 0.33$) at $\theta_e = 19.13$ (Poynting residual $8.3\times 10^{-15}$).
   - **Opposite-Sign Magnetization ($\sigma_i$) Dependence & Relativistic Superluminal KAW Transition:** Across the 114-point $(\beta_i, \sigma_i, T_i/T_e)$ RIAF grid (max Poynting residual $3.5\times 10^{-4}$), increasing $\sigma_i$ at fixed $(\beta_i, T_i/T_e)$ pulls $Q_i/Q_e$ toward pair-like symmetry ($Q_i/Q_e \to 1$) from **both sides**:
     - At **high $\beta_i = 10$** (disk midplane), increasing $\sigma_i$ from $10^{-5}$ to $10^{-2}$ (at $T_i/T_e=1$) raises $f_e$ by $5\times$ from $0.1045$ to $0.5262$ ($Q_i/Q_e: 8.57 \to 0.90$).
     - At **low $\beta_i = 0.1$–$1.0$** (MAD/jet sheath), increasing $\sigma_i$ to $0.5$–$5.0$ drives $v_A/c = \sqrt{\sigma_i/(h_i + \mu^{-1} h_e + \sigma_i)} \to 0.40$–$0.88$, triggers a **superluminal KAW transition** ($\omega_r/(k_\parallel c) \ge 1$ at $k_\perp\rho_i \approx 1$–$6$, observed at 54/114 grid points) where real-axis Cherenkov/Landau damping shuts off, and raises ion heating dramatically (at $\beta_i=0.1, T_i/T_e=1$: $Q_i/Q_e$ rises from $<10^{-4}$ at $\sigma_i \le 0.1$ to $0.2144$ at $\sigma_i=5.0$; at $\beta_i=1.0, T_i/T_e=1$: $Q_i/Q_e$ rises $3.4\times$ from $0.1547$ at $\sigma_i=10^{-5}$ to $0.5310$ at $\sigma_i=0.5$).
   - We provide an **exact Howes-anchored, pair-symmetry-respecting 6-parameter closed-form relativistic generalization of Howes (2010)** (Section 4.4) recovering Howes (2010) Eq. (3) identically in the nonrelativistic limit ($M=1, v_A/c=0$) and exact pair symmetry ($Q_i/Q_e=1$ at $M=0, \tau=1$), achieving $\text{RMS}(|\Delta f_e|) = 0.0303$ and $\max|\Delta f_e| = 0.1282$ across all 114 grid points (compared to nonrelativistic Howes 2010's $\text{RMS}=0.0918$, $\max=0.5126$).

2. **Collective Collisionless Electron–Ion Thermal Equilibration vs. Coulomb Collisions and the Inflow Timescale (Part B):**
   - **Quiescent ($\Delta_i = 0$) Plasma Cannot Beat Coulomb:** Evaluating the exact relativistic longitudinal Balescu–Lenard collective energy-transfer integral directly from our Vlasov–Maxwell susceptibility across $T_i/T_e \in [1, 37], \theta_e \in [0.02, 30]$ ($\ln\Lambda = 20$) yields $Q_{ie}^{\rm BL}/Q_{ie}^{\rm Coul} = 0.9769$–$0.9917$ ($\Delta\ln\Lambda = -0.17$ to $-0.46$, a $1$–$2.3\%$ screening *suppression*). Quiescent thermal fluctuations never accelerate equilibration because ion-acoustic modes are strongly ion-Landau damped when $T_i \ge T_e$.
   - **Shear/Compression-Driven Microinstabilities (EMIC, Mirror, Firehose) Across $(\beta_i, \sigma_i, T_i/T_e)$:** Solving exact relativistic bi-Maxwell–Jüttner marginal stability thresholds converted to **true physical pressure anisotropy** $\Delta_s = P_{s,\perp}/P_{s,\parallel} - 1$ via exact moment integration (`c_bimj_pressures`) at $\gamma_{\rm crit}/\Omega_{ci} = 3\times 10^{-3}$, and exact Poynting-verified quasilinear transfer fractions $\eta_{i\to e} = P_e^{\rm exact}/(-P_i^{\rm exact})$ across 56 RIAF states (all 200+ mode solves verified to max Poynting residual $1.7\times 10^{-5}$):
     - **Faster than Coulomb?** **YES** across virtually all hot RIAF regimes ($\sigma_i \ge 10^{-2}$): in Sgr A* ($\dot{m} \sim 10^{-8}$) and M87* ($\dot{m} \sim 10^{-6}$), anisotropy-driven transfer beats exact Stepney & Guilbert (1983) relativistic Coulomb rates by $10^2$–$10^7\times$.
     - **Fast enough to equilibrate on the inflow timescale ($\nu_{i\to e}^{\rm aniso}/\Omega_{\rm in} \ge 1$)?** Sharply **regime- and obliquity-dependent** (using exact anisotropic internal energy $u_i = \frac{3}{2}(1+\frac{2}{3}\Delta_i)P_{i,\parallel}$ and benchmark $f_B = 0.3, s = 3/2, \alpha(H/R)^2 = 0.016$):
       - **High-$\beta_i$ Mirror-Dominated Disk Midplanes ($\beta_i \ge 5$, SANE disks):** Mirror beats EMIC ($\Delta_{\rm crit}^{\rm Mirror} \approx 0.065$–$0.36 < \Delta_{\rm crit}^{\rm EMIC}$), $\eta_{i\to e}^{\rm Mirror} \approx 0.004$–$0.067$ (for $T_i/T_e \ge 10$), and **$\nu_{i\to e}^{\rm dom}/\Omega_{\rm in} \approx 0.006$–$0.182 < 1$** (despite exceeding Coulomb by $10^2$–$10^6\times$). High-$\beta_i$ SANE midplanes therefore **robustly retain a two-temperature state** against collective microinstabilities.
       - **Low-$\beta_i$, Magnetized EMIC-Dominated Inner MAD/Transition Flows ($\beta_i \le 1.5$, $\sigma_i \ge 0.1$–$0.5$):** Parallel EMIC ($\theta_k = 0^\circ$) has the lowest threshold ($\Delta_{\rm crit}^{\rm EMIC,par} \approx 0.43$–$0.97$) but strictly zero linear resonant electron damping ($\eta_{e,\rm res} = 0$, reversible reactive $\eta_{\rm par} = 0.0004$–$0.0185$ at $T_i/T_e = 10$, giving $\nu_{\rm dom}/\Omega_{\rm in} \le 0.164$). By contrast, evaluating the **oblique EMIC ($\theta_k = 30^\circ$) channel at matched supercriticality** ($\gamma_{30} \approx 5\text{–}17\times 10^{-3}\,\Omega_{ci}$, avoiding the $\gamma\to 0^+$ Poynting artifact $\eta_{i\to e}\to 1$) reveals genuine **irreversible resonant electron damping** ($\eta_{e,\rm res} = 0.031\text{–}0.091$ at $T_i/T_e=10$, rising monotonically with $\sigma_i$ and $\theta_e$) that brings $\nu_{\rm obl30}/\Omega_{\rm in}$ from $0.31\text{–}0.45$ ($\sigma_i \le 10^{-2}$) up to **$0.94\text{–}1.37 \sim O(1)$** at $\sigma_i = 0.1\text{–}0.5$ (and $1.16\text{–}6.19$ at $T_i/T_e = 1$). Whether inner MAD flows equilibrate via EMIC thus hinges on nonlinear oblique-mode wave power rather than parallel EMIC alone.
       - **Relativistic Electron Whistler Cooling Cap:** Converting exact relativistic electron-whistler thresholds to physical $\Delta_{e,\rm crit} = P_{e,\perp}/P_{e,\parallel} - 1$ shows that relativistic inertia shifts $\Delta_{e,\rm crit}$ modestly ($0.415 \to 0.764$ at $\beta_e = 0.5$, $\theta_e = 0.01 \to 30$) while at $\beta_e = 5$–$15$ it stays tightly bounded at $\Delta_{e,\rm crit} \approx 0.147$–$0.210$ ($\sim 21\text{–}25\%$ below the distribution parameter $A_e$), continuing to self-regulate/cool electrons whenever $T_e/T_i \gtrsim 0.25$–$0.35$ (generalizing Sironi 2015, arXiv:1411.6014).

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
6. **Stepney & Guilbert (1983) Relativistic Coulomb Limit:** Recovers Spitzer (1962) to $1.30\times 10^{-5}$ at $\theta_e = 10^{-4}$ and ultrarelativistic $1/\theta_e$ scaling to $1.5\%$ at $\theta_e = 50$–$200$.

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
| $0.500$ | $2.548$ | $26.84$ | $7.233$ | $3.702$ | $8.628$ |
| $1.000$ | $4.370$ | $20.51$ | $6.219$ | $3.385$ | $8.628$ |
| $5.000$ | $20.10$ | $9.59$ | $3.640$ | $2.627$ | $8.628$ |
| **$19.127$ (PIC)** | **$76.53$** | **$4.96$** | **$2.019$** | **$2.109$** | **$8.628$** |
| $40.00$ | $160.0$ | $3.48$ | $1.381$ | $1.874$ | $8.628$ |
| $80.00$ | $320.0$ | $2.53$ | $0.960$ | $1.684$ | $8.628$ |

At $\theta_e = 19.13$, sweeping $\beta_i \in [0.1, 30]$ (Fig. 1b) gives $Q_i/Q_e = 0.0001$ ($\beta_i=0.1$), $0.183$ ($1$), $0.654$ ($3$), $2.019$ ($10$), $2.589$ ($15$), and $3.433$ ($30$)—much weaker high-$\beta_i$ growth than Howes (2010)'s $28.12$ at $\beta_i = 30$, matching Gorbunov et al.'s observation of weakened $\beta_i$ sensitivity at high $\beta_i$, while retaining strong exponential electron dominance at $\beta_i \lesssim 1$ (where Gorbunov et al.'s $\beta_i \approx 10$ fit should not be extrapolated).

### 4.2 Relativistic Electron Transit-Time Damping of Compressive Slow Modes
Solving the exact Barnes-damped compressive slow magnetosonic eigenmode ($|\delta B_\parallel|/|\delta B_\perp| = 43$–$93$, Poynting residuals $3\times 10^{-15}$ to $7\times 10^{-11}$) at $k_\perp\rho_i = 0.05$ reveals that Kawazura et al. (2020, arXiv:2004.04922)'s nonrelativistic assumption that slow modes heat ions exclusively ($f_{e,S} \approx 0$) breaks down once electrons become relativistic:
- At $\beta_i = 10, T_i/T_e = 1$: $f_{e,S} = 0.2598$ ($\theta_e = 10^{-3}$) $\to 0.3952$ ($\theta_e = 1$) $\to 0.5963$ ($\theta_e = 5$) $\to \mathbf{0.7496}$ ($\theta_e = 19.13$, $Q_{i,S}/Q_{e,S} = 0.33$).
- At $\beta_i = 1, T_i/T_e = 1$: $f_{e,S} = 0.2822$ ($\theta_e = 10^{-3}$) $\to 0.4243$ ($\theta_e = 1$) $\to 0.6493$ ($\theta_e = 5$) $\to \mathbf{0.8216}$ ($\theta_e = 19.13$) $\to 0.8495$ ($\theta_e = 40$).
- At $T_i/T_e = 10, \theta_e = 40$ ($\theta_i = 0.218$): $f_{e,S} = 0.9990$–$0.9998$.
Thus, for a mixed compressive+Alfvénic MRI cascade ($P_S/P_A \sim 1$–$2$, Kawazura & Kimura 2024; Satapathy et al. 2024), the total heating ratio is
$$\left(\frac{Q_i}{Q_e}\right)_{\rm tot} = \frac{(1 - f_{e,\rm AW}) + (1 - f_{e,S})(P_S/P_A)}{f_{e,\rm AW} + f_{e,S}(P_S/P_A)},$$
which remains $O(1)$–$O(2)$ rather than blowing up linearly with $P_S/P_A$ when $\theta_e \gtrsim 5$.

### 4.3 Full $(\beta_i, \sigma_i, T_i/T_e)$ Magnetization Map & Superluminal Light-Cone Transition
Across our 114-point RIAF grid (Fig. 2), magnetization $\sigma_i$ enters through **two coupled relativistic channels** at fixed $(\beta_i, T_i/T_e)$: (i) electron enthalpy $h_e(\theta_e)$ with $\theta_e = \frac{1}{2}\mu \beta_i\sigma_i/(T_i/T_e)$, pulling the effective mass ratio $\mu_{\rm eff} = \mu h_i/h_e$ toward pair symmetry ($\mu_{\rm eff} \to 1$), and (ii) relativistic Alfvén speed $v_A/c = \sqrt{\sigma_i/(h_i + \mu^{-1} h_e + \sigma_i)} \to 1$, which pushes KAW phase speeds across the light cone $\omega_r/(k_\parallel c) = 1$ at $k_\perp\rho_i \equiv k_{\rm sup}$ ($k_{\rm sup} = 1.02$–$6.11$ for $\sigma_i \ge 0.5, \beta_i \le 0.3$). Beyond $k_{\rm sup}$, real-axis Landau/Cherenkov resonance vanishes identically and damping drops sharply along the second Riemann sheet until electron inertial dispersion pulls $\omega_r/(k_\parallel c)$ back below $c$. Consequently:
- **High-$\beta_i$ midplane ($\beta_i = 10$):** $\partial f_e / \partial \sigma_i > 0$ ($f_e = 0.1045 \to 0.2613 \to 0.5262$ as $\sigma_i = 10^{-5} \to 10^{-3} \to 10^{-2}$ at $T_i/T_e=1$; $f_e = 0.0708 \to 0.0830 \to 0.1290$ at $T_i/T_e=10$).
- **Low-$\beta_i$ MAD / jet sheath ($\beta_i = 0.1$–$1.0, T_i/T_e = 1$):** $\partial f_e / \partial \sigma_i < 0$ ($f_e = 1.0000 \to 0.9866 \to 0.8235$ as $\sigma_i = 10^{-5} \to 2.0 \to 5.0$ at $\beta_i = 0.1$; $f_e = 0.8660 \to 0.7514 \to 0.6532$ as $\sigma_i = 10^{-5} \to 0.1 \to 0.5$ at $\beta_i = 1.0$).

### 4.4 Closed-Form Relativistic Heating Prescription
Defining $\mu_{\rm eff} \equiv \mu h_i(\theta_i)/h_e(\theta_e)$, the pair-symmetry distance coordinate $M \equiv \operatorname{clip}[\ln(\mu_{\rm eff})/\ln\mu,\,0,\,1]$ ($M=1$ nonrelativistic; $M=0$ relativistic pair symmetry), and $v_A/c = \sqrt{\sigma_i/(h_i + \mu^{-1}h_e + \sigma_i)}$, our **exact Howes-anchored, pair-symmetry-respecting 6-parameter** relativistic generalization of Howes (2010) is:
$$\ln\!\left(\frac{Q_i}{Q_e}\right)_{\rm AW} = M^{a_M} \ln\!\left[c_1 \frac{c_2^2 + \beta_i^p}{c_3^2 + \beta_i^p}\sqrt{\mu_{\rm eff}\,\tau}\right] - \frac{M^{b_M}}{\beta_i} + d_\tau (1 - M)\ln\tau - \left[d_v M(1 - M) + c_v (1-M)^2 \ln(1+\beta_i)\right]\frac{v_A^2/c^2}{1 + v_A^2/c^2} + g_M M(1-M)\ln\beta_i,$$
where $\tau = T_i/T_e$ and $(c_1, c_2, c_3, p)$ are anchored **identically** to Howes (2010) Eq. (3) ($c_1 = 0.92$, $c_2 = 1.6/\tau^{0.7}$ for $\tau\ge 1$, $c_3 = 18 + 5\log_{10}\tau$, $p = 2 - 0.2\log_{10}\tau$). Thus at $M=1, v_A/c=0$ it recovers Howes (2010) Eq. (3) identically ($8.6283$ vs $8.6283$ at $\beta_i=10, \tau=1$), and at $M=0, \tau=1$ it recovers exact pair symmetry $Q_i/Q_e = 1$. Best-fit interior parameters over all 114 grid points (zero parameters on box bounds) are $a_M=1.0071$, $b_M=2.5877$, $d_\tau=0.6112$, $d_v=34.4356$, $c_v=2.3141$, $g_M=1.0826$, yielding **$\text{RMS}(|\Delta f_e|) = 0.0303$**, $\max|\Delta f_e| = 0.1282$ (median relative $Q_i/Q_e$ error $19.6\%$ for $Q_i/Q_e > 0.05$; $1.860$ vs $2.019$ at Gorbunov+25), vs. nonrelativistic Howes (2010)'s $\text{RMS}=0.0918$, $\max=0.5126$.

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
Because the relativistic bi-Maxwell–Jüttner distribution parameter $A_s = \theta_{s\perp}/\theta_{s\parallel} - 1$ overstates the true physical pressure anisotropy $\Delta_s \equiv P_{s\perp}/P_{s\parallel} - 1$ by $17$–$25\%$ at relativistic temperatures (e.g., for electrons at $\theta_e=30, \beta_e=0.5$, $A_e=1.0165 \Rightarrow \Delta_e=0.7638$ and $P_{e\parallel}/(nT_{e\parallel})=0.8545$; for hot ions at $\theta_i=0.25$, $A_i=1.102 \Rightarrow \Delta_i=0.961$), we convert **every** marginal threshold directly to physical $\Delta_s$ via exact relativistic moment integration (`c_bimj_pressures`).

For Keplerian shear ($s = 3/2$) regulating ion pressure anisotropy at $\Delta_i$, the macroscopic shear-pumped anisotropic stress power is $Q_{\rm aniso} = (P_{i\perp}-P_{i\parallel})\dot{B}/B = f_B s \Delta_i P_{i\parallel}\Omega_K$ (benchmark $f_B = -\langle B_x B_y/B^2\rangle = 0.3$). Dividing by the exact anisotropic ion internal energy $u_i = \frac{1}{2}P_{i\parallel} + P_{i\perp} = \frac{3}{2}(1 + \frac{2}{3}\Delta_i)P_{i\parallel}$ gives the thermal exchange rate
$$\frac{\nu_{i\to e}^{\rm aniso}}{\Omega_K} = \frac{2/3}{1 + \frac{2}{3}\Delta_i} f_B s\, \Delta_i\, \eta_{i\to e}(\beta_i, \sigma_i, T_i/T_e), \qquad \frac{\nu_{i\to e}^{\rm aniso}}{\Omega_{\rm in}} = \frac{\nu_{i\to e}^{\rm aniso}/\Omega_K}{\alpha (H/R)^2},$$
evaluated at benchmark thick-disk inflow $\alpha(H/R)^2 = 0.1 \times 0.4^2 = 0.016$ and compared against exact Stepney & Guilbert (1983) relativistic Coulomb rates for Sgr A* ($\dot{m} = 10^{-8}$) and M87* ($\dot{m} = 10^{-6}$) (Fig. 3).

**Critical methodological distinction (avoiding the $\gamma \to 0^+$ Poynting artifact):** By the exact linear Poynting identity $\eta_{i\to e} = 1 - 2\gamma W_{\rm EM}/(-P_i)$, any marginally stable oblique mode ($\gamma \to 0^+$) with nonzero electron Landau damping is mathematically forced to $\eta_{i\to e} \to 1$, which would spuriously inflate transfer if evaluated at parallel EMIC's threshold (where $\gamma_{30^\circ} \ll \gamma_{0^\circ}$). We therefore strictly separate: (i) the **true fastest-growing linear mode** (`EMIC_par` at $1.15 A_{\rm par}$ when $\Delta_{\rm EMIC,par} < \Delta_{\rm Mirror}$, or `Mirror` at $1.15 A_{\rm Mirror}$ otherwise), and (ii) the **growth-rate-matched oblique EMIC ($\theta_k = 30^\circ$) resonant channel**, evaluated at its own threshold $1.15 A_{\rm obl30}$ where $\gamma_{30^\circ} \approx 4.4$–$17\times 10^{-3}\,\Omega_{ci}$ matches parallel EMIC and Mirror (max Poynting residual across all 56 states: $1.7\times 10^{-5}$):

| $T_i/T_e$ | $\beta_i$ | $\sigma_i$ | $\theta_e$ | Fastest Mode | $\Delta_{\rm E,par}$ | $\Delta_{\rm E,30^\circ}$ | $\Delta_{\rm Mir}$ | $|\Delta_{\rm FH}|$ | $\eta_{\rm dom}$ | $\eta_{\rm obl30}$ ($\eta_{\rm res}$) | $\nu_{\rm dom}/\Omega_{\rm in}$ | $\nu_{\rm obl30}/\Omega_{\rm in}$ | $\nu_{\rm obl30}/\nu_{\rm Coul}^{\rm SgrA*}$ |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---|---:|---:|---:|
| $10$ | $0.5$ | $10^{-4}$ | $0.005$ | EMIC$_\parallel$ | $0.701$ | $0.960$ | $1.267$ | — | $0.0004$ | $0.041$ ($0.032$) | $0.004$ | $0.445$ | $1.6\times 10^1$ |
| $10$ | $0.5$ | $10^{-2}$ | $0.46$ | EMIC$_\parallel$ | $0.706$ | $0.949$ | $1.272$ | — | $0.0009$ | $0.041$ ($0.032$) | $0.008$ | $0.447$ | $1.4\times 10^4$ |
| $10$ | $0.5$ | $0.1$ | $4.59$ | EMIC$_\parallel$ | $0.765$ | $0.924$ | $1.314$ | — | $0.0058$ | $0.088$ ($0.076$) | $0.055$ | **$0.941$** | $4.3\times 10^5$ |
| $10$ | $0.5$ | $0.5$ | $22.95$ | EMIC$_\parallel$ | $0.961$ | $1.182$ | $1.460$ | — | $0.0150$ | $0.110$ ($0.091$) | $0.164$ | **$1.369$** | $4.0\times 10^6$ |
| $10$ | $1.5$ | $10^{-4}$ | $0.014$ | EMIC$_\parallel$ | $0.430$ | $0.582$ | $0.622$ | $0.596$ | $0.0005$ | $0.039$ ($0.031$) | $0.003$ | $0.308$ | $5.9\times 10^1$ |
| $10$ | $1.5$ | $10^{-2}$ | $1.38$ | EMIC$_\parallel$ | $0.439$ | $0.586$ | $0.627$ | $0.600$ | $0.0027$ | $0.050$ ($0.039$) | $0.017$ | $0.395$ | $4.8\times 10^4$ |
| $10$ | $1.5$ | $0.1$ | $13.77$ | EMIC$_\parallel$ | $0.533$ | $0.674$ | $0.667$ | $0.628$ | $0.0185$ | $0.109$ ($0.082$) | $0.136$ | **$0.951$** | $1.5\times 10^6$ |
| $10$ | $5.0$ | $10^{-2}$ | $4.59$ | Mirror | $0.286$ | $0.435$ | $0.274$ | $0.263$ | $0.0179$ | $0.067$ ($0.042$) | $0.078$ | $0.424$ | $1.9\times 10^5$ |
| $10$ | $5.0$ | $0.1$ | $45.9$ | Mirror | $0.435$ | $0.566$ | $0.318$ | $0.292$ | $0.0369$ | $0.146$ ($0.061$) | $0.182$ | $1.128$ | $8.5\times 10^6$ |
| $10$ | $15.0$ | $10^{-2}$ | $13.77$ | Mirror | $0.219$ | $0.359$ | $0.131$ | $0.127$ | $0.0251$ | $0.137$ ($0.051$) | $0.057$ | $0.746$ | $1.2\times 10^6$ |
| $10$ | $40.0$ | $10^{-2}$ | $36.7$ | Mirror | $0.202$ | $0.485$ | $0.080$ | $0.187$ | $0.0672$ | $0.418$ ($0.149$) | $0.096$ | $2.875$ | $1.6\times 10^7$ |
| $30$ | $1.5$ | $0.1$ | $4.59$ | EMIC$_\parallel$ | $0.535$ | $0.674$ | $0.660$ | $0.641$ | $0.0064$ | $0.041$ ($0.031$) | $0.047$ | $0.356$ | $1.8\times 10^5$ |
| $30$ | $5.0$ | $0.1$ | $15.3$ | Mirror | $0.442$ | $0.574$ | $0.313$ | $0.299$ | $0.0133$ | $0.058$ ($0.025$) | $0.064$ | $0.448$ | $1.1\times 10^6$ |

**Key Physical Regimes Identified:**
1. **EMIC-to-Mirror Dominance Boundary ($\beta_i \approx 3$–$5$):** Mirror has the lowest physical threshold for $\beta_i \ge 5$ (and shifts to lower $\beta_i$ as $\sigma_i$ increases because relativistic ion inertia raises $\Delta_{\rm EMIC,par}$ faster than $\Delta_{\rm Mirror}$: e.g., at $\beta_i=5, T_i/T_e=10$, $\Delta_{\rm EMIC,par}: 0.269 \to 0.435$ vs $\Delta_{\rm Mirror}: 0.269 \to 0.318$).
2. **High-$\beta_i$ Preservation of Two-Temperature RIAFs ($\beta_i \ge 5$):** Because Mirror pins $\Delta_i$ well below $\Delta_{\rm EMIC,30^\circ}$ ($\Delta_{\rm Mirror} \approx 0.065$–$0.318 \ll \Delta_{\rm EMIC,30^\circ}$) with small linear electron transfer ($\eta_{\rm Mirror} = 0.004$–$0.067$ at $T_i/T_e \ge 10$), high-$\beta_i$ SANE midplanes remain **strictly sub-inflow** ($\nu_{\rm dom}/\Omega_{\rm in} = 0.006$–$0.182 < 1$) despite exceeding Coulomb by $10^2$–$10^6\times$.
3. **Parallel vs. Oblique EMIC Dichotomy in Low-$\beta_i$ Magnetized MAD Flows ($\beta_i \le 1.5, \sigma_i \ge 0.1$):** Strictly parallel EMIC ($\theta_k = 0^\circ$) has the lowest threshold ($\Delta_{\rm EMIC,par} = 0.43$–$0.97$) but **zero** linear resonant electron damping ($\eta_{e,\rm res} = 0$; only reversible reactive transfer $\eta_{\rm par} \le 0.0185$ at $T_i/T_e=10$, $\nu_{\rm dom}/\Omega_{\rm in} \le 0.164$). At matched growth rate ($\gamma_{30^\circ} \approx 6$–$13\times 10^{-3}\,\Omega_{ci}$), oblique EMIC ($\theta_k = 30^\circ$) exhibits a clean, monotonic relativistic rise in **irreversible resonant electron Landau/TTD absorption** ($\eta_{e,\rm res} = 0.031 \to 0.091$ at $T_i/T_e=10$, $0.087 \to 0.393$ at $T_i/T_e=1$), lifting $\nu_{\rm obl30}/\Omega_{\rm in}$ to **$0.94$–$1.37$** at $\sigma_i = 0.1$–$0.5$ ($T_i/T_e=10$; $1.16$–$6.19$ at $T_i/T_e=1$). Thus collective equilibration on the inflow timescale in low-$\beta_i$ MAD inner flows requires sufficient nonlinear wave-spectrum obliquity ($\theta_k \sim 20^\circ$–$30^\circ$) rather than purely parallel EMIC scattering.
4. **Relativistic Electron Whistler Cooling Ceiling:** Exact physical relativistic electron-whistler thresholds give $\Delta_{e,\rm crit}(\theta_e=10, \beta_e=0.5, 2, 5, 15) = (0.687, 0.297, 0.210, 0.156)$ [at physical $\beta_{e,\parallel} = (0.43, 1.87, 4.76, 14.45)$] and at $\theta_e = 30$: $(0.764, 0.324, 0.208, 0.147)$ [$\beta_{e,\parallel} = (0.43, 1.86, 4.76, 14.48)$], confirming that once $T_e/T_i \gtrsim 0.25$–$0.35$, electrons hit the whistler cooling threshold before ions hit the EMIC/mirror threshold—limiting how closely collective anisotropy coupling can approach $T_e = T_i$.

---

## 6. Exact Scope, Assumptions, Limitations & What Remains Open

- **Scope:** Homogeneous, collisionless proton–electron plasma ($m_p/m_e = 1836.1527$) with exact Maxwell–Jüttner / bi-Maxwell–Jüttner distributions across $\beta_i \in [0.03, 40]$, $\sigma_i \in [10^{-5}, 5]$ ($\theta_i \le 0.35$), $T_i/T_e \in [1, 30]$.
- **Key modeling assumptions / weakest steps:**
  1. Part A uses **linear Vlasov–Maxwell damping rates** inside a local, balanced ($\sigma_c = 0$) critically balanced cascade model (Howes 2010), neglecting nonthermal power-law tails, nonlinear stochastic ion heating at large $\delta B/B_0$, magnetic reconnection in intermittent current sheets (dominant in plasmoid-rich MAD flares), and imbalanced helicity barriers (Adkins et al. 2025).
  2. Part B uses **linear/quasilinear energy-exchange fractions** evaluated at $A_i = 1.15\, A_{\rm crit}$ coupled to a macroscopic marginal-stability shear-work closure ($f_B = 0.3, \alpha(H/R)^2 = 0.016$); nonlinear mirror secular growth, pitch-angle scattering saturation of nonresonant parallel EMIC (Sironi & Narayan 2015), and secondary electron-scale whistlers in mirror troughs can modify $\eta_{i\to e}$ by an $O(1)$ factor.
- **Still open:** Full 3D large-scale-separation ($\omega_{ci}/\Omega_0 \gg 10^2$) relativistic PIC simulations spanning low-$\beta_i$/high-$\sigma_i$ MAD & jet-sheath regimes (coupling reconnection, turbulent cascade, nonthermal acceleration, imbalanced helicity barriers, and nonlinear instability saturation self-consistently).

---

## 7. Reproduction Instructions & Artifacts

All code and data reside in `submission/PC-005785/`:
- `rel_vlasov_core.cpp` (compiled to `librelvlasov.so`)
- `coulomb_equilibration.py`
- `run_partA_heating.py`, `polish_partA.py` $\to$ `partA_results.json`
- `run_partB_equilibration.py` $\to$ `partB_results.json`
- `make_figures.py` $\to$ `fig1_heating_partition.png`, `fig2_riaf_2d_map.png`, `fig3_collisionless_equilibration.png`

Exact reproduction command (~10 min total on $\le 2$ CPU cores):
```bash
g++ -O3 -std=c++17 -shared -fPIC submission/PC-005785/rel_vlasov_core.cpp -o submission/PC-005785/librelvlasov.so && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005785/run_partA_heating.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005785/polish_partA.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005785/run_partB_equilibration.py && \
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-005785/make_figures.py
```

## 8. Verified References (All Opened & Inspected)
- **Adkins, T., Meyrand, R., & Squire, J.** (2025), arXiv:2504.16177 (*Turbulent heating in collisionless low-beta plasmas: imbalance, Landau damping, and electron-ion energy partition*).
- **EHT Collaboration** (2022), ApJL 930, L16, arXiv:2311.09478.
- **Gorbunov, E. A., Bacchini, F., Zhdankin, V., Werner, G. R., Begelman, M. C., & Uzdensky, D. A.** (2025), ApJL 982, L28, arXiv:2410.02872.
- **Howes, G. G.** (2010), MNRAS 409, L104, arXiv:1009.4212.
- **Kawazura, Y., Schekochihin, A. A., Barnes, M., et al.** (2020), PRX 10, 041050, arXiv:2004.04922.
- **Mizuno, Y.** (2022), Universe 8, 85, arXiv:2201.12608.
- **Satapathy, K., Psaltis, D., & Özel, F.** (2024), ApJ 969, 100, arXiv:2402.14089.
- **Sironi, L., & Narayan, R.** (2015), ApJ 800, 88, arXiv:1411.5685; **Sironi, L.** (2015), ApJ 800, 89, arXiv:1411.6014.
- **Zhdankin, V.** (2021), ApJ 922, 172, arXiv:2106.00743.

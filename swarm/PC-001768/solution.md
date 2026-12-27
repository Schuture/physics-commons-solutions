# Linear Coupling Between the Kinetic Electron Magnetothermal Instability (eMTI) and Heat-Flux-Driven Whistlers (WHFI) with an Externally Imposed Parallel Heat Flux

**Problem ID:** `PC-001768`  
**Verdict:** `partial` (local linear stratified Vlasov–Maxwell dispersion theory for a horizontally magnetized atmosphere $\mathbf{B}_0 \perp \mathbf{g}, \nabla T_0$ with an externally imposed parallel electron heat flux $q_\parallel$; exact high-frequency identity verified, benchmarks, overlap map, convergence-tested coupling peaks, reality-symmetry-verified fixed-$k_y$ asymmetry, quasilinear heat-flux feedback, and convergence; self-consistent generation of $q_\parallel$ from $\nabla_\parallel T_0 \ne 0$ and nonlinear 2D3V/3D3V stratified EM-PIC saturation remain open).

---

## 1. Executive Summary

We construct, audit, and solve the local linear stratified Vlasov–Maxwell dispersion tensor (`stratified_vlasov.py`) in electron units ($\rho_e = v_{{\rm th}e}/\Omega_e$, $\Omega_e = eB_0/m_e c$, $v_{{\rm th}e} = \sqrt{2T_e/m_e}$) retaining:
- finite $\omega/\Omega_e$, finite $k_\parallel\rho_e$ and $k_\perp\rho_e$, and arbitrary cyclotron harmonics $|n|\le N_e$ (and $|n|\le N_i$ for magnetized ions, plus an exact $\sum_n \Gamma_n(\alpha_i)=1$ stratified closure for fast $k_\perp\rho_i\gg 1$ scans);
- horizontal magnetic field $\mathbf{B}_0 = B_0\hat{\mathbf{e}}_x$ **strictly perpendicular** to vertical gravity $\mathbf{g}=-g\hat{\mathbf{e}}_z$, self-consistent ambipolar $\mathbf{E}_0 = E_0\hat{\mathbf{e}}_z$, and vertical temperature/pressure gradients $\nabla T_0 = -(T_0/L_T)\hat{\mathbf{e}}_z$, $\nabla P_0 = -(P_0/H)\hat{\mathbf{e}}_z$, plus arbitrary wavevector obliquity $\psi = \tan^{-1}(k_z/k_y)$;
- exact zero-current parallel heat-flux equilibria $F_{0e}(\mathcal{Z}_e,\mathcal{E}_e,v_x)$ built from exact constants of motion — both the analytic Krook model $h_K = \epsilon_q x_\parallel(x^2-5/2)$ (including $\partial_{\mathcal{Z}_e}(h_K F_M)$ and optional $\nabla\epsilon_q$) and a Galilean-exact two-population core–strahl Maxwellian equilibrium — **with the exact non-resonant $\sigma_{xy}^{\rm nr}, \sigma_{yx}^{\rm nr}, \sigma_{yy}^{\rm nr}$ terms ensuring the exact high-frequency identity $\tilde{\mathbf{D}}_{eq}(\omega\to\infty)\equiv \mathbf{0}$**.

**Scope of the equilibrium model (imposed parallel heat flux):** Because $\mathbf{B}_0 = B_0\hat{\mathbf{e}}_x$ is strictly perpendicular to $\mathbf{g}$ and $\nabla T_0$, there is **no equilibrium field-aligned temperature gradient** ($\hat{\mathbf{b}}_0 \cdot \nabla T_0 = 0$). Consequently, the parallel electron heat flux $q_\parallel = \frac{5}{4}\epsilon_q n_e T_e v_{{\rm th}e}$ (parameterized by $\epsilon_q$) is **not determined by $L_T$**; it is an **externally imposed free parameter** admitted because $v_x$ is an exact constant of motion in this 1D stratified geometry. As discussed in §2 and §8, this provides a clean idealized local model of kinetic wave–particle coupling once a parallel heat flux has been established along quasi-horizontal field lines (e.g., by weak field-line tilting/bending $\theta_B \ll 1$ from large-scale MTI motions in a weakly collisional plasma, where $\nabla_\perp T \approx -T/L_T$ is nearly unchanged while $\nabla_\parallel T \simeq -(T/L_T)\sin\theta_B$ drives $q_\parallel$, or by external parallel thermal reservoirs), but all quantitative conclusions below apply **strictly to an externally imposed $q_\parallel$** rather than a self-consistently generated parallel-gradient equilibrium.

### Headline Quantitative Findings

1. **Exact Benchmarks & Regression Verification (`Exp 1`, `Exp 4-0`):**
   - **High-frequency identity:** $\max|\tilde{\mathbf{D}}_{eq}(\omega=10^4+10i)| = 1.69\times 10^{-10}$ (Krook full, $\psi=0$), $1.46\times 10^{-10}$ ($\psi=30^\circ$, $r=1.5$), $3.60\times 10^{-9}$ (Krook no-`q_grad`), $9.58\times 10^{-9}$ / $8.31\times 10^{-9}$ (`core_strahl`, $N_e=10$, $\psi=0/30^\circ$); electrostatic $\beta_e=10^{-3}$ $\chi_{eq}(0.01+0.015i) = +0.00330366 + 0.02157648i$ matches direct Vlasov quadrature to 6 digits.
   - **Xu & Kunz (2016, `arXiv:1608.05316`) Eq. (103) / Fig. 6 slice** ($\beta_i=10^4, H/L_T=1/3, k_\parallel H=5, L_T=3\times 10^4\rho_e$): full magnetized Vlasov ($N_e=4, N_i=7\text{--}180$) matches gyrokinetic Eq. (103) to **`0.50%–1.52%`** across all 13 points spanning MTI $\to$ ion-FLR $\to$ eMTI $\to$ electron-FLR.
   - **Komarov et al. (2018, `arXiv:1711.11462`) unstratified WHFI** ($L_T=\infty$): universal threshold $\epsilon_q\beta_e \approx 0.55$ across $\beta_e\in\{20, 100, 1000\}$ for waves propagating along $+\hat{\mathbf{e}}_x$ ($v_{{\rm ph},\parallel} = \omega_r/k_\parallel > 0$, parallel to $\mathbf{q}_0$), $P_{\rm RH,phys}(B)=+1.000\to+0.741$ ($\theta=0\to 60^\circ$), and negative quasilinear feedback $\dot{q}_\parallel^{\rm QL}=-6.264\times 10^{-3}$ ($\beta_e=100, \epsilon_q\beta_e=2$).
   - **Quasilinear energy conservation:** `energy_cons_err` $= 3.5\times 10^{-15}\text{--}9.3\times 10^{-13}$ across parallel WHFI, oblique WHFI, eMTI, `no_qg`, `dln_epsq_ratio`, `psi=30°`, and full coupled modes.

2. **Parameter-Space Scale & Frequency Overlap Map (`Exp 2`):**
   - Wavenumber overlap ($k_{\parallel,\max}^{\rm eMTI}\sim k_{\parallel,\max}^{\rm WHFI}$) occurs along $\sqrt{\beta_e}\,\rho_e/L_T \sim 0.3\text{--}0.8$ (bulk ICM $\sim 10^{-14}$ is cleanly decoupled; sharp fronts/PIC boxes above Davies+26 $\eta_{\rm HWI}=\beta_e\rho_e/L_T=1$ overlap).
   - Along $\sqrt{\beta_e}/L_T = 0.5$, $\gamma_{\rm eMTI}^*/\omega_{r,\rm WHFI}^*$ rises from `0.353` ($\beta_e=25$) to `1.264` (`100`), `3.103` (`400`), `3.520` (`1600`), `7.415` (`6400`), and `15.115` (`25600`), fitting $\propto \beta_e^{0.42}$ for $\beta_e\ge 100$ (steeper than naive $\beta_e^{0.25}$).

3. **Coupled Growth Rates, Fixed-$k_y$ Asymmetry & Reality Symmetry (`Exp 3`, `Exp 4-5`):**
   - **Wave kinematics and true origin of the fixed-$k_y$ $\pm k_\parallel$ asymmetry:** Under our plane-wave convention $\exp[i(k_\parallel x + k_y y + k_z z - \omega t)]$, any real linear PDE satisfies exact **reality symmetry** $(\omega_r + i\gamma, \mathbf{k}) \leftrightarrow (-\omega_r + i\gamma, -\mathbf{k})$, representing the **exact same physical wave** with phase velocity $v_{{\rm ph},j} = \omega_r / k_j$ and temporal right-hand circular polarization about $+\mathbf{B}_0$ given by $P_{\rm RH,phys}(B) = \operatorname{sgn}(\omega_r) P_{\rm RH}(B)$ (both invariant under reality conjugation). For $q_\parallel > 0$ along $+\hat{\mathbf{e}}_x$, the unstratified WHFI destabilizes waves propagating along $+\hat{\mathbf{e}}_x$ ($v_{{\rm ph},\parallel} = \omega_r / k_\parallel > 0$, right-hand temporally polarized $P_{\rm RH,phys} > 0$) for **either** sign of $k_\parallel$ (at $k_\parallel > 0$ with $\omega_r > 0$, or identically by reality symmetry at $k_\parallel < 0$ with $\omega_r < 0$). Stratification ($\nabla T_0, \nabla P_0 \parallel -\hat{\mathbf{e}}_z$) breaks $+y$/$-y$ symmetry via cross-field drifts ($\mathbf{E}_0\times\mathbf{B}_0$ along $+\hat{\mathbf{e}}_y$ vs electron diamagnetic/$\nabla T_e$ drift along $-\hat{\mathbf{e}}_y$). At high $|k_\parallel|$ (whistler-overlap band, e.g. $|k_\parallel|\rho_e = 0.70, k_y\rho_e = +0.25$ at C2), the uncoupled eMTI has $\omega_r = -2.57\times 10^{-3} < 0$ ($v_{{\rm ph},y} < 0$, propagating in the electron diamagnetic/$\nabla T_e$ drift direction $-\hat{\mathbf{e}}_y$) and right-hand temporal polarization ($P_{\rm RH,phys} = +0.91$).
   - **Constructive vs destructive orientation of $k_y$ relative to propagation direction:** At flagship `C2` ($\beta_e=100, L_T=25, \epsilon_q\beta_e=2$) and **`(-0.70, +0.25)`**, the coupled mode has $\omega = (-2.646 + 3.055i)\times 10^{-3}\,\Omega_e$: because $\omega_r < 0$, it travels **along $+\hat{\mathbf{e}}_x$** ($v_{{\rm ph},x} = \omega_r/k_\parallel = +3.781\times 10^{-3} > 0$, the direction of $\mathbf{q}_0$) **and** along $-\hat{\mathbf{e}}_y$ ($v_{{\rm ph},y} = \omega_r/k_y = -1.059\times 10^{-2} < 0$, the electron diamagnetic/$\nabla T_e$ drift direction), with $P_{\rm RH,phys}(B) = +0.952$ (`3.73×` faster than `eMTI-only` `8.19e-4`, `2.18×` faster than `WHFI-only` `1.40e-3`, and `1.38×` faster than their sum `2.22e-3`). By exact reality symmetry (verified to machine precision), `(-0.70, +0.25)` is **literally the same physical wave** as the unstable mode at **`(+0.70, -0.25)`** ($\omega = (+2.646 + 3.055i)\times 10^{-3}$, identical $v_{{\rm ph},x}, v_{{\rm ph},y}, P_{\rm RH,phys}, \dot{q}_\parallel^{\rm QL}$). By contrast, at **`(+0.70, +0.25)`** (waves with $v_{{\rm ph},x} > 0$ also have $v_{{\rm ph},y} > 0$, opposite the high-$k_\parallel$ eMTI drift; conversely $v_{{\rm ph},y} < 0$ forces $v_{{\rm ph},x} < 0$, antiparallel to $\mathbf{q}_0$ where the heat flux damps), the mode is **damped** ($\omega = (+3.632 - 0.349i)\times 10^{-3}$). At low $|k_\parallel|$ ($0.15\text{--}0.30$ at $k_y=+0.50$), where pure eMTI has $\omega_r > 0$ ($v_{{\rm ph},y} > 0$ along $+\hat{\mathbf{e}}_y$), the alignment reverses: $+k_\parallel$ ($v_{{\rm ph},x} > 0$) is enhanced (`+12%–+19%`) and $-k_\parallel$ ($v_{{\rm ph},x} < 0$) is suppressed (`-13%–-18%`).
   - **Convergence-tested 4-way ablations in the box ($|k_\parallel|\rho_e, k_y\rho_e \le 0.8$) and unconstrained maxima (`Exp 3-1`, `Exp 4-5`):**
     - At $\epsilon_q\beta_e = 2$ inside $|k_\parallel|\rho_e, k_y\rho_e \le 0.8$:
       - `C1` ($40, 15$): eMTI `3.311e-3` `(±0.580, 0.763)` (interior), WHFI `4.145e-3` `(±0.705, 0)`, coupled **`7.495e-3`** `(-0.642, 0.739)` (interior) $\implies$ **`syn_max = 1.81×`** (`syn_sum = 1.01×`). Unconstrained interior peaks are identical.
       - `C2` ($100, 25$): eMTI `3.498e-3` `(±0.600, 0.800)` (**on $k_y=0.8$ edge**), WHFI `1.614e-3` `(±0.714, 0)`, coupled **`5.649e-3`** `(-0.655, 0.800)` (**on $k_y=0.8$ edge**) $\implies$ **`syn_max = 1.61×`** (`syn_sum = 1.11×`; already `1.14×` at $\epsilon_q\beta_e=0.5$, below unstratified WHFI threshold). Unconstrained interior peaks lie slightly beyond $k_y=0.8$: eMTI `3.643e-3` `(±0.588, 0.913)` vs coupled **`5.744e-3`** `(-0.638, 0.891)` (**`1.58×`**).
       - `C3` ($1000, 80$): eMTI `1.834e-3` `(±0.690, 0.800)` (**on $k_y=0.8$ edge**), WHFI `1.589e-4` `(±0.720, 0)`, coupled **`2.135e-3`** `(-0.715, 0.800)` (**on $k_y=0.8$ edge**) $\implies$ **`syn_max = 1.16×`** (`syn_sum = 1.07×`). Unconstrained interior peaks: eMTI `2.258e-3` `(±0.673, 1.113)` vs coupled **`2.545e-3`** `(-0.692, 1.108)` (**`1.13×`**).
     - Thus across `C1–C3` at $\epsilon_q\beta_e=2$, the coupled peak over $|k_\parallel|\rho_e, k_y\rho_e \le 0.8$ is **`1.16–1.81×`** the larger single-drive peak (**`1.13–1.81×`** unconstrained).
     - Decoupled control **`U0`** ($100, 300$, $\sqrt{\beta_e}/L_T=0.033$): `coupled_full` collapses to `WHFI-only` (`syn_max = 1.00×`, `1.61e-3`).
     - **Critical role of $\partial_{\mathcal{Z}_e}(h_K F_M)$ (`include_q_grad`):** omitting this stratification cross-term (`coupled_no_qgrad`) spuriously overpredicts peak growth by `1.6×–3.8×` at `C1`/`C2` (and `2.5×` in decoupled `U0`).
   - **Quasilinear heat-flux feedback (`Exp 3-1`, `3-2`, `Exp 4-4`):**
     - At fixed `C2 (-0.70, +0.25)` (and identically at `(+0.70, -0.25)`), the coupled mode yields $\dot{q}_\parallel^{\rm QL} = -1.3270\times 10^{-2}$ per $|\delta B/B_0|^2$ (`from_max = -8.135e-4`, `from_hf = -1.2456e-2`, `e_err = 2.07e-13`), **`2.16×` more negative** than unstratified `WHFI-only` (`-6.149e-3`, where `from_max = +6.714e-3` partially cancels `from_hf = -1.2862e-2`). At the C2 box peak `(-0.655, 0.800)` ($\epsilon_q\beta_e=2$), $\dot{q}_\parallel^{\rm QL} = -1.798\times 10^{-2}$ (`2.87×` stronger than the unstratified WHFI peak `-6.264e-3`). Note that in pure eMTI ($\epsilon_q=0$), $\pm k_\parallel$ modes are degenerate and have equal-and-opposite $\dot{q}_\parallel^{\rm QL}$, yielding zero net parallel heat-flux transport by $x\to -x$ symmetry.
   - **Oblique $k_z H$ persistence (`Exp 3-5`) & core–strahl ablation (`Exp 3-6`):** At `C2 (-0.70, +0.25)`, `eMTI-only` shuts off by $k_z H=5$ (`6.2e-6`), while the coupled mode holds **`1.884e-3`** (`62%` of $k_z=0$) before cutting off by $k_z H = 10$ (`2.2e-5`). The two-temperature core–strahl equilibrium ($n_s=0.1, T_s/T_c=2.0, u_s=0.25, q/q_{\rm fs}=0.071$) reproduces the fixed-$k_y$ asymmetry at `(∓0.70, +0.25)` (`3.145e-3` vs `8.43e-4`, `3.73×`), while also exhibiting a separate $\beta_e$-independent two-temperature drift mode at `(+0.30, 0.50)` even at $u_s=0$ (`6.361e-3`).

---

## 2. Governing Equations, Equilibrium Geometry & Implementation (`stratified_vlasov.py`)

### 2.1 Equilibrium Geometry & Status of the Imposed Heat Flux $q_\parallel$

Following Xu & Kunz (2016), we consider a 1D stratified atmosphere in Cartesian coordinates $(x, y, z)$ with:
$$\mathbf{B}_0 = B_0 \hat{\mathbf{e}}_x, \qquad \mathbf{g} = -g \hat{\mathbf{e}}_z, \qquad \mathbf{E}_0 = E_0 \hat{\mathbf{e}}_z, \qquad \frac{{\rm d}\ln T_0}{{\rm d}z} = -\frac{1}{L_T} < 0, \qquad \frac{{\rm d}\ln P_0}{{\rm d}z} = -\frac{1}{H} < 0.$$
Crucially, **$\mathbf{B}_0$ is strictly perpendicular to both $\mathbf{g}$ and $\nabla T_0$**, so $\hat{\mathbf{b}}_0 \cdot \nabla T_0 = 0$ identically: there is **no equilibrium field-aligned temperature gradient**. Because $v_x$, the canonical guiding-center coordinate $\mathcal{Z}_e = z - v_y/\Omega_e$, and the total energy $\mathcal{E}_e = \frac{1}{2}m_e v^2 + q_e \Phi_e(z)$ are exact constants of motion of the unperturbed Vlasov equation, any distribution $F_{0e}(\mathcal{Z}_e, \mathcal{E}_e, v_x) = F_{M,e}(\mathcal{Z}_e, \mathcal{E}_e)[1 + h_q(\mathcal{Z}_e, \mathcal{E}_e, v_x)]$ carrying a nonzero parallel heat flux $q_\parallel = \frac{5}{4}\epsilon_q n_e T_e v_{{\rm th}e}$ is an **exact Vlasov equilibrium** (verified numerically to residual `1.71e-10`), in which $\epsilon_q$ is an **externally imposed free parameter not determined by $L_T$**.

**Physical relevance and limits of this model:**
- In a weakly collisional, high-$\beta_e$ magnetized atmosphere initially supporting MTI/eMTI on horizontal field lines, even a small magnetic-field tilt or finite-amplitude bending angle $\theta_B \ll 1$ (from a weak background vertical field component or large-scale MTI plumes) creates a field-aligned temperature gradient $\nabla_\parallel T \simeq -(T/L_T)\sin\theta_B$ while leaving the cross-field gradient $\nabla_\perp T \simeq -(T/L_T)\cos\theta_B \approx -T/L_T$ virtually unchanged. When the electron mean free path $\lambda_{\rm mfp}$ is long, a tiny tilt $\theta_B \ll 1$ suffices to drive $q_\parallel/q_{\rm fs} \sim (\lambda_{\rm mfp}/L_T)\sin\theta_B \gtrsim \beta_e^{-1}$ (reaching or exceeding the WHFI threshold) while keeping parallel-stratification equilibrium modifications small on local $k_\parallel\rho_e \sim 1$ scales ($k_\parallel L_T/\sin\theta_B \gg 1$). Similarly, an imposed $q_\parallel$ arises along horizontal field lines connected to external hot/cold reservoirs along $x$ on scales $L_\parallel \gg L_T$.
- **Explicit limitation:** Because our equations omit $\nabla_\parallel T_0$, parallel gravity $g_\parallel$, and any collisional/turbulent closure linking $\epsilon_q$ to $L_T$ and $\theta_B$, **all conclusions of this work are strictly limited to the local linear and quasilinear response of a horizontally stratified equilibrium with an externally imposed parallel heat flux $\epsilon_q$**. Self-consistent generation and saturation of $q_\parallel$ require tilted-field or nonlinear stratified kinetic simulations.

### 2.2 Dispersion Tensor & Non-Resonant Cancellation

In electron dimensionless units ($m_e=1, v_{{\rm th}e}=\sqrt{2T_e/m_e}=1, \Omega_e=1, \rho_e=1$, $\tilde{\mathbf{D}}=(\rho_e^2/v_A^2)\mathbf{D}$ with $\beta_e=8\pi n_e T_e/B_0^2$):
$$\tilde{\mathbf{D}}(\omega,\mathbf{k}) = (k^2\mathbf{I}-\mathbf{k}\mathbf{k}) - \frac{\beta_e(1+\tau_i)}{2HL_T}\hat{\mathbf{e}}_y\hat{\mathbf{e}}_y + \tilde{\mathbf{D}}_e^{\rm res} + \tilde{\mathbf{D}}_e^{\rm nr} + \tilde{\mathbf{D}}_i + \tilde{\mathbf{D}}_{\rm disp},$$
with default $H/L_T=1/3$, $\omega_{Te}=-k_y/(2L_T)$, $\omega_{Pe}=-k_y/(2H)$, $v_{de}=-1/(2H)$ (equilibrium $\mathbf{E}_0\times\mathbf{B}_0$ drift $\mathbf{v}_E = +\frac{1}{2H}\hat{\mathbf{e}}_y$ balanced by electron diamagnetic drift $\mathbf{v}_{*e} = -\frac{1}{2H}\hat{\mathbf{e}}_y$ so net $u_{y,e}=0$). Defining $\chi_e \equiv \frac{1}{n_e}\int {\rm d}^3v\,(v_\parallel/v_{{\rm th}e})(-T_e\partial_{\mathcal{E}_e}F_{0e})$ ($-\frac{1}{2}\epsilon_q$ for Krook; $\frac{n_c u_c}{T_c} + \frac{n_s u_s}{T_s}$ for core–strahl), exact cancellation of $\tilde{\mathbf{D}}_e^{\rm res}(\omega\to\infty)$ requires $\tilde{D}_{eq}^{\rm nr}[0,1]=\tilde{D}_{eq}^{\rm nr}[1,0]=-\beta_e\chi_e/H$ (plus $\tilde{D}_{cs}^{\rm nr}[1,1]=-2\beta_e v_{de}^2(n_c/T_c+n_s/T_s-1)$ and $-2\beta_e n_a u_a^2/T_a$ in $[0,0]$ for core–strahl). For fast $k_\perp\rho_i\gg 1$ scans, `boltzmann` and `unmagnetized_kinetic` ions include the exact stratified non-resonant closure $\tilde{D}_i[1,1]\mathrel{+}=(2\beta_e/\tau_i)[(\omega_{Pi}-\omega_{Ti})\omega + \omega_{Pi}\omega_{Ti}]/k_y^2$ (valid for $k_y=0$ where omitted or $k_y\rho_i\gg 1$).

In `eigenmode_diagnostics`, the raw circular-polarization index $P_{\rm RH}(B) = (|B_R|^2 - |B_L|^2)/(|B_R|^2 + |B_L|^2)$ with $B_{R,L} = (B_y \mp i B_z)/\sqrt{2}$ measures temporal right-hand rotation about $+\mathbf{B}_0$ for $\omega_r > 0$; for arbitrary sign of $\omega_r$, the reality-invariant physical temporal polarization about $+\mathbf{B}_0$ is $P_{\rm RH,phys}(B) = \operatorname{sgn}(\omega_r) P_{\rm RH}(B)$ (`+1` = right-hand electron-cyclotron sense in time).

---

## 3. Benchmarks & Regression Tests (`Exp 1`, `Exp 4-0`, `Exp 4-1`)

- **Xu & Kunz (2016) Eq. (103) / Fig. 6 (`fig1(a)`):** All 13 points ($\beta_i=10^4, k_\parallel H=5, H/L_T=1/3, L_T=3\times 10^4\rho_e$) match to **`0.50%–1.52%`**. `UK+closure` matches `Full` to `0.03%–0.22%` for $k_y\rho_e\ge 0.50$. High-mass-ratio Fig. 7 check ($\mu=183600$): `0.88%` at $k_y\rho_e=0.7$.
- **Unstratified WHFI (`fig1(b,c)`):** Universal threshold $\epsilon_q\beta_e\approx 0.55$ for waves with $v_{{\rm ph},\parallel}=\omega_r/k_\parallel > 0$ ($\beta_e=100$: $\beta_e\gamma_{\max}/\Omega_e = -0.0118, +0.0032, +0.0377, +0.1609, +0.4668$ at $\epsilon_q\beta_e=0.3, 0.6, 1, 2, 4$), while waves with $v_{{\rm ph},\parallel} < 0$ are damped. Oblique ($\beta_e=100, \epsilon_q\beta_e=4$): $\theta=0^\circ\to 60^\circ$, $P_{\rm RH,phys}=+1.000\to+0.741$, $|\delta B_\parallel|/|\delta B|=0\to 0.585$, $\dot{q}_\parallel^{\rm QL}=-1.442\times 10^{-2}\to -3.633\times 10^{-3}$ (`e_err = 7.5e-15–1.1e-13`).
- **Overlap-zone ion closure (`Exp 1c`, $\beta_e=100, L_T=25, \epsilon_q=0.02$):** At $\psi=0^\circ$: `(0.15, 0.35)` `UK+closure` vs `Full(N_i=65)` agrees to `5.05%`; `(0.30, 0.50)` vs `Full(N_i=90)` to `9.98%`.
- **Equilibrium Vlasov residual (`Exp 4-1`):** `1.71e-10`; Krook moments at $\epsilon_q=0.04$: $\delta n=-1.73\times 10^{-18}$, $u_x=-6.16\times 10^{-16}$, $\delta P_{zz}=-2.60\times 10^{-18}$, $q_\parallel/q_{\rm fs}=0.050000$.
- **High-frequency regression (`Exp 4-0`):** All 5 cases pass `< 1e-7` (`1.46e-10` to `9.58e-9`).

---

## 4. Overlap Map & Coupled Regime (`Exp 2`, `fig2`)

The 8×8 $(\beta_e, L_T/\rho_e)$ grid ($\beta_e\in[10, 10^4], L_T/\rho_e\in[10, 10^3]$) maps $k_{\parallel,\max}^{\rm eMTI}/k_{\parallel,\max}^{\rm WHFI}$ and $\gamma_{\rm eMTI}^*/\omega_{r,\rm WHFI}^*$:
- Scale overlap sits along $\sqrt{\beta_e}\rho_e/L_T \sim 0.3\text{--}0.8$ (bulk ICM $\sim 10^{-14}$ is decoupled; sharp fronts/PIC boxes above Davies+26 $\eta_{\rm HWI}=1$ overlap).
- Along $\sqrt{\beta_e}/L_T=0.5$ (`fig2(c)`), $\gamma_{\rm eMTI}^*/\omega_{r,\rm WHFI}^*$ rises from `0.353` ($\beta_e=25$) to `1.264` (`100`), `3.103` (`400`), `3.520` (`1600`), `7.415` (`6400`), and `15.115` (`25600`), fitting $\propto \beta_e^{0.42}$ for $\beta_e\ge 100$.

---

## 5. Coupled Physics: Convergence-Tested Peaks, Fixed-$k_y$ Asymmetry & QL Feedback (`Exp 3`, `fig3`–`fig4`)

### 5.1 Convergence-Tested 4-Way Ablations (`|k_par|, k_y <= 0.8` Box and Unconstrained Maxima)

Peak growth rates are computed on fine continuation-seeded $(k_\parallel, k_y)$ grids followed by 2D interior and 1D boundary continuous polish (verified against multi-resolution grids in §6). Several box maxima in `C2` and `C3` lie strictly on the **`k_y*rho_e = 0.8` box boundary** (flagged below alongside the unconstrained interior maxima):

| Case ($\beta_e, L_T, \sqrt{\beta_e}/L_T$) | $\epsilon_q\beta_e$ | `eMTI-only` ($k_\parallel^*, k_y^*$) | `WHFI-only` ($k_\parallel^*$) | **`C_full`** ($k_\parallel^*, k_y^*$) | Box edge? | **`syn_max`** | `syn_sum` | $\dot{q}_\parallel^{\rm QL}$ |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| `C1` ($40, 15, 0.42$) | 0.5 | `3.311e-3` (`±0.580, 0.763`) | `0` | **`4.282e-3`** (`-0.596, 0.764`) | interior | **`1.29×`** | `1.29×` | `-2.790e-2` |
| `C1` ($40, 15, 0.42$) | 2.0 | `3.311e-3` (`±0.580, 0.763`) | `4.145e-3` (`±0.705`) | **`7.495e-3`** (`-0.642, 0.739`) | interior | **`1.81×`** | `1.01×` | `-3.867e-2` |
| `C2` ($100, 25, 0.40$) | 0.5 | `3.498e-3` (`±0.600, 0.800`) | `0` | **`4.004e-3`** (`-0.615, 0.800`) | **`k_y=0.8`** | **`1.14×`** | `1.14×` | `-1.442e-2` |
| `C2` ($100, 25, 0.40$) | 1.0 | `3.498e-3` (`±0.600, 0.800`) | `3.826e-4` (`±0.619`) | **`4.533e-3`** (`-0.629, 0.800`) | **`k_y=0.8`** | **`1.30×`** | `1.17×` | `-1.558e-2` |
| `C2` ($100, 25, 0.40$) | 2.0 | `3.498e-3` (`±0.600, 0.800`) | `1.614e-3` (`±0.714`) | **`5.649e-3`** (`-0.655, 0.800`) | **`k_y=0.8`** | **`1.61×`** | `1.11×` | `-1.798e-2` |
| `C2` ($100, 25, 0.40$) | 4.0 | `3.498e-3` (`±0.600, 0.800`) | `4.668e-3` (`±0.800*`) | **`8.045e-3`** (`-0.697, 0.800`) | **`k_y=0.8`** | **`1.72×`** | `0.99×` | `-2.308e-2` |
| `C3` ($1000, 80, 0.40$) | 2.0 | `1.834e-3` (`±0.690, 0.800`) | `1.589e-4` (`±0.720`) | **`2.135e-3`** (`-0.715, 0.800`) | **`k_y=0.8`** | **`1.16×`** | `1.07×` | `-4.0e-3` |
| `U0` ($100, 300, 0.03$) | 2.0 | `~1e-5` | `1.614e-3` (`±0.714`) | **`1.614e-3`** (`±0.714, 0`) | interior | **`1.00×`** | `1.00×` | `-6.26e-3` |

*(*At $\epsilon_q\beta_e=4.0$, unstratified WHFI also hits the $|k_\parallel|=0.8$ box edge; in `C1`, `eMTI-only` also has a secondary low-$k_\parallel$ peak `3.159e-3` at `(±0.182, 0.402)`.)*

**Unconstrained global interior maxima ($\epsilon_q\beta_e = 2.0$, removing the $k_y\rho_e \le 0.8$ cutoff):**
- **`C1`:** unchanged — both eMTI (`3.311e-3` at `(±0.580, 0.763)`) and coupled (`7.495e-3` at `(-0.642, 0.739)`) peak strictly inside the box (**`syn_max = 1.81×`**).
- **`C2`:** eMTI peaks at `3.643e-3` `(±0.588, 0.913)` and coupled at **`5.744e-3`** `(-0.638, 0.891)` $\implies$ **`syn_max = 1.58×`** (`syn_sum = 1.09×`).
- **`C3`:** eMTI peaks at `2.258e-3` `(±0.673, 1.113)` and coupled at **`2.545e-3`** `(-0.692, 1.108)` $\implies$ **`syn_max = 1.13×`** (`syn_sum = 1.05×`).

Omitting the $\partial_{\mathcal{Z}_e}(h_K F_M)$ stratification cross-term (`coupled_no_qgrad`) spuriously inflates box peak growth to `2.19e-2` (`C1`, `2.9×`), `9.30e-3–2.01e-2` (`C2`, `1.6×–2.5×`), and `~4.1e-3` (`U0`, `2.5×`).

### 5.2 Fixed-$k_y$ $\pm k_\parallel$ Asymmetry, Wave Propagation Direction & Exact Reality Symmetry (`C2`, $\epsilon_q\beta_e=2$)

Because $\delta\mathbf{E}(\mathbf{r},t) = \operatorname{Re}[\hat{\mathbf{E}} e^{i(\mathbf{k}\cdot\mathbf{r}-\omega t)}]$ is real, **exact reality symmetry** $(\omega_r + i\gamma, k_\parallel, k_y, k_z) \leftrightarrow (-\omega_r + i\gamma, -k_\parallel, -k_y, -k_z)$ holds for the entire dispersion tensor. Therefore, changing $(k_\parallel, k_y) \to (-k_\parallel, -k_y)$ and $\omega_r \to -\omega_r$ leaves the physical wave, its phase velocity $\mathbf{v}_{\rm ph}$ ($v_{{\rm ph},j}=\omega_r/k_j$), its temporal polarization $P_{\rm RH,phys}(B) = \operatorname{sgn}(\omega_r)P_{\rm RH}(B)$, and its quasilinear rate $\dot{q}_\parallel^{\rm QL}$ completely unchanged:
- **Verified to machine precision (`Exp 3-2`):**
  - `(-0.70, +0.25)`: $\omega = (-2.6464581 + 3.0550640i)\times 10^{-3}$, $v_{{\rm ph},x} = +3.7807\times 10^{-3} > 0$, $v_{{\rm ph},y} = -1.0586\times 10^{-2} < 0$, $P_{\rm RH,phys} = +0.9517$, $\dot{q}_\parallel^{\rm QL} = -1.326988\times 10^{-2}$.
  - `(+0.70, -0.25)`: $\omega = (+2.6464581 + 3.0550640i)\times 10^{-3}$, $v_{{\rm ph},x} = +3.7807\times 10^{-3} > 0$, $v_{{\rm ph},y} = -1.0586\times 10^{-2} < 0$, $P_{\rm RH,phys} = +0.9517$, $\dot{q}_\parallel^{\rm QL} = -1.326988\times 10^{-2}$.
  - Similarly `(+0.30, +0.50)` and `(-0.30, -0.50)` give $\omega = (\pm 2.3346223 + 1.2207108i)\times 10^{-3}$ with identical $v_{{\rm ph},x}=+7.7821\times 10^{-3} > 0$, $v_{{\rm ph},y}=+4.6692\times 10^{-3} > 0$, $P_{\rm RH,phys}=-0.0401$, $\dot{q}_\parallel^{\rm QL}=+3.9087\times 10^{-3}$.

Thus, the unstable mode at `(-0.70, +0.25)` is **not** a whistler propagating along $-\hat{\mathbf{e}}_x$ and is **not** selected by $k_\parallel q_\parallel < 0$: because $\omega_r < 0$, it propagates **along $+\hat{\mathbf{e}}_x$, the direction of the imposed heat flux $\mathbf{q}_0$** (just like the unstratified whistler for either sign of $k_\parallel$), and **along $-\hat{\mathbf{e}}_y$**, the electron diamagnetic / $\nabla T_e$ drift direction, with right-hand temporal circular polarization about $+\mathbf{B}_0$ ($P_{\rm RH,phys} = +0.952$). At **fixed $k_y > 0$**, the $\pm k_\parallel$ asymmetry reflects the orientation of $k_y$ relative to the propagation direction and the equilibrium stratification drifts (expressed invariantly under $\mathbf{k}\to -\mathbf{k}$ by $(\mathbf{k}\cdot\mathbf{q}_0)(\mathbf{k}\cdot\mathbf{v}_{*e}) > 0$ at high $|k_\parallel|$ where eMTI drifts along $\mathbf{v}_{*e} \parallel -\hat{\mathbf{e}}_y$, and $(\mathbf{k}\cdot\mathbf{q}_0)(\mathbf{k}\cdot\mathbf{v}_E) > 0$ at low $|k_\parallel|$ where eMTI drifts along $\mathbf{v}_E \parallel +\hat{\mathbf{e}}_y$):

| $(|k_\parallel|, k_y)$ ($k_y > 0$) | `eMTI-only` ($\omega_r, P_{\rm RH,phys}$) | `WHFI` ($v_{{\rm ph},x}>0$) | `coupled` ($+k_\parallel$) | **`coupled` ($-k_\parallel$)** | $v_{{\rm ph},x}(-k_\parallel)$ | $v_{{\rm ph},y}(-k_\parallel)$ | $\dot{q}_\parallel^{\rm QL}(-k_\parallel)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `(0.15, 0.50)` | `1.946e-3` (`+5.70e-3, -0.06`) | `0` | **`2.180e-3`** | `1.698e-3` | `< 0` | `> 0` | `-1.189e-2` |
| `(0.30, 0.50)` | `1.027e-3` (`+3.06e-3, -0.05`) | `0` | **`1.221e-3`** | `8.463e-4` | `< 0` | `> 0` | `-5.616e-3` |
| `(0.50, 0.50)` | `1.650e-3` (`-1.95e-3, +0.63`) | `7.17e-5` | `7.555e-4` | **`2.509e-3`** | `> 0` | `< 0` | `-1.662e-2` |
| `(0.70, 0.25)` | `8.191e-4` (`-2.57e-3, +0.91`) | `1.402e-3` | **damped** | **`3.055e-3`** | `+3.78e-3` | `-1.06e-2` | **`-1.327e-2`** |
| `(0.70, 0.50)` | `2.090e-3` (`-2.77e-3, +0.89`) | `6.531e-4` | **damped** | **`4.494e-3`** | `+3.7e-3` | `-5.2e-3` | **`-1.707e-2`** |

*(Note: at `C3` near the high-$k_y$ edge `(-0.715, 0.800)`, where $\gamma = 2.135\times 10^{-3} \gg |\omega_r| = 3.19\times 10^{-4}$, the real frequency crosses gently through zero while the same $(k_\parallel, k_y)$ quadrant retains the higher growth rate `2.135e-3` vs `1.532e-3` at `(+0.70, 0.80)`.)*

At `(-0.70, +0.25)`, decomposing $\dot{q}_\parallel^{\rm QL}$ explains the `2.16×` stronger cooling per $|\delta B/B_0|^2$:
- `WHFI-only`: `-6.149e-3` (`from_max = +6.714e-3`, `from_hf = -1.2862e-2`, `e_err = 9.73e-14`)
- `coupled_full`: **`-1.3270e-2`** (`from_max = -8.135e-4`, `from_hf = -1.2456e-2`, `e_err = 2.07e-13`) — the Maxwellian response switches sign from opposing to reinforcing heat-flux relaxation.

### 5.3 Oblique $k_z H$ & Core–Strahl Controls

- **Local-WKB $k_z H$ (`C2`, $\epsilon_q\beta_e=2$):** At `(-0.70, +0.25)`, `eMTI-only` drops from `8.191e-4` ($k_z H=0$) to `6.2e-6` ($k_z H=5$), whereas `coupled_full` maintains **`1.884e-3`** at $k_z H=5$ ($\psi=67.4^\circ$) before cutting off by $k_z H=10$ (`2.2e-5`).
- **Core–strahl (`Exp 3-6`, `fig4(c)`):** At `(∓0.70, +0.25)` ($n_s=0.1, T_s/T_c=2.0, u_s=0.25, q/q_{\rm fs}=0.071$), the same fixed-$k_y$ asymmetry appears: `3.145e-3` (`P_RH,phys=+0.97`) vs `8.432e-4` (`3.73×`), converged to `3.30e-3` with `magnetized_full` (`N_i=60`). At `(+0.30, +0.50)`, setting $u_s=0$ (`q=0`, pure two-temperature $T_s/T_c=2.0$) exposes a separate $\beta_e$-independent two-temperature drift mode (`6.361e-3` at $\beta_e=100$, `6.000e-3` at $\beta_e=1$) due to the relative $\mathbf{E}_0\times\mathbf{B}_0$ vs diamagnetic drift $u_{y,a}=(T_a-1)v_{de}$ between core and strahl; thus our single-component `Krook` model provides the unconfounded headline.

---

## 6. Convergence & Robustness (`Exp 4`)

- **$(k_\parallel, k_y)$ grid convergence inside $|k_\parallel|\rho_e, k_y\rho_e \le 0.8$ (`Exp 4-5`, $\epsilon_q\beta_e=2$):**
  - `C1`: `dk = 0.05` gives eMTI `3.255e-3`, WHFI `4.143e-3`, coupled `7.481e-3` (`syn_max = 1.806`); continuous interior polish gives `3.311e-3`, `4.145e-3`, `7.495e-3` (`syn_max = 1.808`, `<0.2%` shift in coupled peak and ratio).
  - `C2`: `dk = 0.05` gives eMTI `3.498e-3` (`+0.60, 0.80`), WHFI `1.609e-3`, coupled `5.648e-3` (`-0.65, 0.80`, `syn_max = 1.615`); continuous/edge polish gives `3.498e-3` (`+0.600, 0.800`), `1.614e-3`, `5.649e-3` (`-0.655, 0.800`, `syn_max = 1.615`, `<0.02%` shift).
  - `C3`: `dk = 0.05` gives eMTI `1.832e-3` (`+0.70, 0.80`), WHFI `1.579e-4`, coupled `2.133e-3` (`-0.70, 0.80`, `syn_max = 1.164`); continuous/edge polish gives `1.834e-3` (`+0.690, 0.800`), `1.589e-4`, `2.135e-3` (`-0.715, 0.800`, `syn_max = 1.164`, `<0.15%` shift).
- **Electron harmonics $N_e$ (`C2, (-0.70, +0.25)`):** `N_e=0`: `rel=9.47e-1`; `1`: `3.94e-2`; `2`: `6.29e-4`; `4`: `2.68e-8`; `8, 12`: `3.87e-16` (`(-2.646458e-3, +3.055064e-3)`).
- **Ion harmonics $N_i$ (`magnetized_full`) vs closures (`C2, (-0.70, +0.25)`):** `N_i=40`: `(-3.260599e-3, +3.100203e-3)`; `60, 80, 120`: **`(-3.260596e-3, +3.100206e-3)`** (7-digit exact). `UK+closure` gives `(-2.646e-3, +3.055e-3)` (**`1.45%` error in growth rate**, `13.7%` in complex $\omega$ due to $\omega_r$ shift); `Boltz+closure` gives `2.20%` in $\gamma$.
- **Quasilinear Gauss–Laguerre $N_u$:** `N_u=16, 24, 32, 48, 64` all return **`dq = -1.32698829e-02`** (9 digits identical), `e_err = 3.51e-15` to `2.08e-13`.
- **Robustness (`C2, eb=2, (-0.70, +0.25)`):** $H/L_T = 0.20, 0.33, 0.50 \implies \gamma = 2.737, 3.055, 3.189\times 10^{-3}$; $\tau_i = 0.5, 1.0, 2.0 \implies 3.017, 3.055, 3.091\times 10^{-3}$ (`±1.2%`); `dln_epsq_ratio` $= -1, 0, +2 \implies 3.098, 3.055, 2.969\times 10^{-3}$ (`±2.8%`); displacement current $v_{{\rm th}e}/c = 0, 0.1, 0.2 \implies$ identical to 5 digits (`3.05506e-3`).

---

## 7. Primary References

- Xu, R. & Kunz, M. W. (2016), *J. Plasma Phys.* **82**, 905820507 (`https://arxiv.org/abs/1608.05316`) — Eqs. (17), (24–26), (36–40a), (46–55), (101–114), (120–132), Figs. 6–7.
- Komarov, S., Schekochihin, A. A., Churazov, E. & Spitkovsky, A. (2018), *J. Plasma Phys.* **84**, 905840305 (`https://arxiv.org/abs/1711.11462`) — §§2.2–2.5, WHFI threshold and oblique dispersion.
- Perrone, L. M., Berlok, T. & Pfrommer, C. (2025), (`https://arxiv.org/abs/2402.06718`) — fluid MTI with scale-separated whistler heat-flux closure.
- Davies, M. et al. (2026), (`https://arxiv.org/abs/2607.11761`) — §4.1–4.2, Eq. (31), $\eta_{\rm HWI}=\beta_e\rho_e/L_T$ boundary.

---

## 8. Limitations & Open Work

- **Imposed heat flux vs self-consistent $\nabla_\parallel T_0$:** Because $\mathbf{B}_0 \perp \mathbf{g}, \nabla T_0$ ($\hat{\mathbf{b}}_0\cdot\nabla T_0 = 0$), $\epsilon_q$ is an externally imposed free parameter independent of $L_T$; tilted-field equilibria with $\nabla_\parallel T_0 \ne 0$, parallel gravity $g_\parallel$, and collisional closures determining $q_\parallel$ self-consistently remain open.
- **Nonlinear saturation & turbulent heat flux:** No self-consistent 2D3V/3D3V nonlinear stratified EM-PIC simulation is performed; nonlinear saturation amplitude and the steady turbulent parallel electron heat flux remain open.
- **Finite-orbit terms & ion closure:** Finite-orbit $\mathcal{O}((\rho_e/H)^2)$ corrections (`W_{n,s}` in Xu & Kunz Eq. 54 and the $\mathcal{O}(v_{de}^2)$ $yy$ piece) are omitted at reduced scale separation ($L_T/\rho_e = 15\text{--}25$). `UK+closure` agrees with converged `magnetized_full` (`N_i=120`) to `1.45%` in growth rate (`13.7%` in complex $\omega$) at `C2 (-0.70, +0.25)` and `5.1%–10.0%` at `(+0.15, 0.35)/(+0.30, 0.50)`.

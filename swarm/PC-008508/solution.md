# Real-Time Evolution of Critical Baryon Correlations Through Freeze-Out (PC-008508)

## 1. Executive Summary

We solve the linearized fluctuating **Hydro+ / coupled Model H** equations for the conserved hydrodynamic multiplet $\delta U = (\delta\epsilon, \delta n, \delta g_\perp, \delta g_\eta)^T$ on both (i) a Bjorken $0+1$D expanding background along isentropic QCD cooling trajectories and (ii) a $1+1$D boost-invariant, azimuthally symmetric Woods–Saxon radial-flow background, using continuum $(2+1)$-flavor lattice QCD thermodynamics (`1309.5258`, `2402.08636v3`) coupled to an exact-derivative 3D Ising equation of state (`2508.19237v2`). For every trajectory we evolve **both** the full critical system and its **non-critical baseline** (`is_noncritical=True`: $c_p^{\rm sing}=0$, $\xi=\xi_0$, $\zeta_{\rm crit}=0$ on the same thermodynamic background), isolating the **coupled critical contribution**
$$W_{nn}^{\rm crit}(\tau, \tau'; \mathbf Q) \equiv W_{nn}^{\rm full}(\tau, \tau'; \mathbf Q) - W_{nn}^{\rm nc}(\tau, \tau'; \mathbf Q), \qquad W_{nn}(\tau, \tau'; \mathbf Q) = \sqrt{\tau\tau'}\,[G^R(\tau,\tau';\mathbf Q)\,C(\tau',\tau';\mathbf Q)]_{nn},$$
alongside its equal-time acceptance integrals ($y_{\max}=1.0, 0.5$), real-space Fourier transform $\tilde W_{nn}^{\rm crit}(\tau, \Delta x)$, and unequal-time retarded propagator $G^R(\tau,\tau';\mathbf Q)$.

**Headline assumptions (canonical runs):** Bjorken $0+1$D expansion initialized in **local equilibrium at $\tau_i = 1.0\text{ fm}$ with $T_i = 110.0, 120.0, 160.0\text{ MeV}$** along isentropes $m = s/n = 6.95, 7.70, 11.15$ for three assumed critical points—**CEP-A** $(89.93, 600)\text{ MeV}$ (`2508.19237v2`), **CEP-B** $(107.00, 635)\text{ MeV}$ (`2512.03614` fRG CEP), and **CEP-C** $(115.98, 500)\text{ MeV}$ (`2402.08636v3` Fig. 12)—with Ising mapping $(w,\rho,\alpha_2)=(5,1,0^\circ)$, $f_\xi=0.5$, $\xi_0=0.5\text{ fm}$, Model H diffusion $D_0=0.5\text{ fm}$, chemical freeze-out $\Delta T_f = 6\text{ MeV}$ below crossover, and rapidity acceptance $y_{\max}=1.0$.

**Main physical conclusions:**

1. **Separation of non-critical conservation/expansion from critical effects (equal-time freeze-out at $\Delta T_f = 6\text{ MeV}$):**
   - For the **total** acceptance-integrated baryon variance ($y_{\max}=1$), Model H gives $R_{\rm full/eq} = I_{\rm full}/I_{\rm eq,full} = \mathbf{0.342}$ (CEP-A), $\mathbf{0.490}$ (CEP-B), and $\mathbf{0.230}$ (CEP-C). On the identical trajectories, however, the **non-critical** Model H baseline gives $R_{\rm nc/eq,nc} = I_{\rm nc}/I_{\rm eq,nc} = \mathbf{0.322}$, $\mathbf{0.490}$, and $\mathbf{0.202}$, while equilibrium with and without the singular part differs by at most $6.7\%$ ($I_{\rm eq,crit}/I_{\rm eq,nc} = -4.24\%, +0.33\%, -6.73\%$).
   - Similarly, coupled non-conserved **Model A** already yields much higher **non-critical** ratios ($R_{\rm nc/eq,nc} = \mathbf{0.753, 0.627, 0.786}$ for $\Gamma_0=1\text{ fm}^{-1}$ and $\mathbf{0.820, 0.890, 0.809}$ for $\Gamma_0=8\text{ fm}^{-1}$) than Model H, whereas its full ratios are **lower** than its non-critical baselines ($R_{\rm full/eq} = 0.582, 0.509, 0.631$ for $\Gamma_0=1$ and $0.804, 0.651, 0.802$ for $\Gamma_0=8$, giving $I_{\rm crit}/I_{\rm nc} < 0$).
   - **Therefore, neither the total suppression ratios $R_{\rm full/eq}$ nor the total Model H vs Model A gap by themselves show suppression due to critical slowing down.** In Model H, the suppression of $R_{\rm full/eq}$ is predominantly a non-critical baryon-conservation plus Bjorken-expansion effect: as the regular QCD fluid cools from $(T_i,\mu_i)$ to $(T_f,\mu_f)$, $\tau W_{nn}^{\rm eq,nc}(\tau, 0)$ grows by $2.2\text{–}5.3\times$, whereas exact baryon conservation freezes $\tau W_{nn}(\tau, 0) = \tau_i W_{nn}^{\rm eq}(\tau_i, 0)$ and diffusion at small $Q \lesssim (\tau_f y_{\max})^{-1}$ is too slow to rebuild the regular variance. In coupled Model A, applying non-conserved relaxation $\gamma_A(Q=0)>0$ to the total $\delta m$ mode relaxes the regular background upward even without a CEP; turning on $\xi>\xi_0$ reduces $\gamma_A \propto (\xi_0/\xi)^2$, suppressing that regular relaxation.
2. **Separated coupled critical contribution $W_{nn}^{\rm crit} = W_{nn}^{\rm full} - W_{nn}^{\rm nc}$ vs equilibrium:**
   - **At the crossover ($\Delta T_f = 0\text{ MeV}$)**, where the equilibrium critical peak is large ($I_{\rm eq,crit}/I_{\rm eq,nc} = +130.0\%$ on CEP-A, $+7.99\%$ on CEP-B, $+196.9\%$ on CEP-C), critical slowing down and baryon conservation suppress Model H's acceptance-integrated critical contribution to **$I_{\rm crit}/I_{\rm eq,crit} = 0.003$ (CEP-A), $0.010$ (CEP-B), and $0.005$ (CEP-C)** ($I_{\rm crit}/I_{\rm nc} = +1.47\%, +0.45\%, +5.62\%$).
   - **Just below crossover ($\Delta T_f = 2\text{ MeV}$)**, where $I_{\rm eq,crit}/I_{\rm eq,nc} = +3.14\%, +0.40\%, +4.74\%$, Model H gives **$I_{\rm crit}/I_{\rm eq,crit} = 0.229$ (A), $0.551$ (B), and $0.337$ (C)**.
   - **At canonical chemical freeze-out ($\Delta T_f = 6\text{ MeV}$, $\xi_f \approx 0.68\text{–}0.70\text{ fm}$):**
     - On **CEP-B** ($I_{\rm eq,crit}/I_{\rm eq,nc} = +0.33\% > 0$), Model H gives **$I_{\rm crit}/I_{\rm eq,crit} = 0.655$** ($I_{\rm crit}/I_{\rm nc} = +0.45\%$, $I_{\rm crit}/I_{\rm eq,nc} = +0.22\%$).
     - On **CEP-A** and **CEP-C**, $c_p^{\rm sing}(T_f,\mu_f) < 0$ on the hadronic side of the Ising mapping ($I_{\rm eq,crit}/I_{\rm eq,nc} = -4.24\%$ and $-6.73\%$), yet Model H retains a **positive** acceptance-integrated critical memory from the crossover peak: **$I_{\rm crit}/I_{\rm nc} = +1.79\%$ (CEP-A, $+0.58\%$ of $I_{\rm eq,nc}$) and $+6.23\%$ (CEP-C, $+1.26\%$ of $I_{\rm eq,nc}$)**, opposite in sign to the instantaneous freeze-out singular equilibrium ($I_{\rm crit}/I_{\rm eq,crit} = -0.136$ and $-0.187$). Initializing without critical fluctuations at $\tau_i$ (`init_equilibrium=False`) still yields $74\text{–}84\%$ of this signal ($+1.51\%, +0.34\%, +4.60\%$), confirming it is predominantly generated dynamically near the crossover.
   - **Momentum-space peak and real-space negative conservation tail:** At $\Delta T_f = 6\text{ MeV}$, the coupled Model H critical spectrum $W_{nn}^{\rm crit}(\tau_f, Q)$ develops a positive finite-$Q$ memory peak at $Q_{\rm peak} = 0.325, 0.775, 0.250\text{ fm}^{-1}$ for CEP-A, B, C (relaxing toward negative $W_{nn}^{\rm eq,crit}$ at $Q \gtrsim 1\text{ fm}^{-1}$ on A and C), and a negative real-space conservation dip ($\min \Delta x^2 \tilde W_{nn}^{\rm crit} = -5.29\times 10^{-6}$ at $10.2\text{ fm}$ for A, $-6.31\times 10^{-6}$ at $4.0\text{ fm}$ for B, and $-2.01\times 10^{-5}$ at $12.3\text{ fm}$ for C).
3. **Strong initial-temperature sensitivity and consistent freeze-out scans:**
   - Lowering only $T_i$ at $\tau_i = 1\text{ fm}$ to $100, 114, 130\text{ MeV}$ raises Model H $R_{\rm full/eq}$ to **$0.622, 0.884, 0.473$**, closely tracking the non-critical shift ($R_{\rm nc/eq,nc} = 0.575, 0.871, 0.416$), while raising $I_{\rm crit}/I_{\rm nc}$ on CEP-A and CEP-B ($+3.56\%, +1.73\%$; on CEP-B, $I_{\rm crit}/I_{\rm eq,crit} = 4.85$ from starting near $\tau_{\rm peak}$) and keeping CEP-C $I_{\rm crit}/I_{\rm nc} \approx +6.0\text{–}6.2\%$. Varying $\tau_i \in [0.5, 2.0]\text{ fm}$ at fixed $T_i$ shifts $R_{\rm full/eq}$ across the full span by $\le 0.037$ ($\le 0.021$ relative to $\tau_i = 1\text{ fm}$) because $\tau_f/\tau_i = s_i/s_f$ is invariant.
   - Along the **CEP-B** chemical freeze-out curve ($\mu_{B,f} = 515.7\text{–}611.4\text{ MeV}$), replacing our earlier inconsistent $T_i$ fallback with a single consistent initial prescription—fixed offset $T_i - T_{\rm co}(\mu_i) = 20.0\text{ MeV}$ at $\tau_i=1\text{ fm}$—eliminates artificial lifetime jumps ($\tau_f = 2.56\text{–}2.23\text{ fm}$), gives smooth total ratios $R_{\rm full/eq}^H = 0.528\text{–}0.491$ (tracking $R_{\rm nc/eq,nc}^H = 0.525\text{–}0.490$), and reveals a clean critical-slowing-down suppression of the separated critical ratio **$I_{\rm crit}/I_{\rm eq,crit}$**, dropping monotonically from **$0.863$ ($m=9.5$; $0.840$ at $m=10.5$) down to $0.525$ ($m=7.3$)** as $\xi_{\max}$ grows from $1.65$ to $6.56\text{ fm}$ (confirmed at offset $15.0\text{ MeV}$: $1.047$ at $m=10.5$, peaking at $1.060$ and dropping to $0.675$; and strictly monotonically $1.524 \to 0.741$ across all 8 points at fixed $\tau_f/\tau_i = 2.00$). Along **CEP-C** (fixed $T_i = 160\text{ MeV}$), the drop in $R_{\rm full/eq}^H$ ($0.486 \to 0.185$) tracks $R_{\rm nc/eq,nc}^H$ ($0.450 \to 0.164$), while $I_{\rm crit}/I_{\rm nc}$ rises mildly ($+5.06\% \to +7.13\%$).
4. **Coupled unequal-time critical correlator (with explicit normalization):**
   - For the coupled $4\times 4$ critical correlator $W_{nn}^{\rm crit}(\tau,\tau';Q) = \sqrt{\tau\tau'}\,C_{nn}^{\rm crit}(\tau,\tau';Q) = W_{nn}^{\rm full} - W_{nn}^{\rm nc}$, the peak-to-freeze-out ratio $W_{nn}^{\rm crit}(\tau_f,\tau_{\rm peak};Q)/W_{nn}^{\rm crit}(\tau_{\rm peak},\tau_{\rm peak};Q)$—which includes the Bjorken Wigner factor $\sqrt{\tau_f/\tau_{\rm peak}} = 1.497, 1.166, 1.433$ and equals $\sqrt{\tau_{\rm peak}/\tau_f}$ identically at $Q=0$ by exact baryon conservation—at $Q = 0.25\text{ fm}^{-1}$ is **$0.679$ (CEP-A), $0.855$ (CEP-B), and $0.635$ (CEP-C)**.
   - In unscaled comoving density covariance $C_{nn}^{\rm crit}(\tau_f,\tau_{\rm peak};Q)/C_{nn}^{\rm crit}(\tau_{\rm peak},\tau_{\rm peak};Q)$ (without the $\sqrt{\tau_f/\tau_{\rm peak}}$ factor, equal to $\tau_{\rm peak}/\tau_f$ at $Q=0$), the same $Q=0.25\text{ fm}^{-1}$ ratios are **$0.453$ (CEP-A), $0.733$ (CEP-B), and $0.443$ (CEP-C)**.
   - The separate clipped fixed-$p$ single-mode diagnostic (`evolve_isolated_crit_mode`) gave smaller ratios ($0.472, 0.296, 0.394$) because fixing $\delta p = 0$ and multiplying by $n_m(\tau_f)/n_m(\tau_{\rm peak}) = 0.395, 0.260, 0.383$ (from $c_s^2$ rebounding out of its critical dip) breaks exact $Q=0$ baryon conservation; we therefore adopt the coupled $4\times 4$ difference as primary and retain the clipped mode only as a secondary diagnostic.

---

## 2. Theoretical Framework & Numerical Method

### 2.1 QCD-Mapped 3D Ising Equation of State (`qcd_ising_hydro_eos.py`)

Total pressure is $P(T,\mu_B) = P_{\rm lat}(T,\mu_B) + P_{\rm sing}(T,\mu_B)$:

- **Regular part $P_{\rm lat}(T,\mu_B)$:** continuum $(2+1)$-flavor lattice QCD zero-density trace anomaly from Borsanyi et al. (`1309.5258`, Eq. (2), Table 1) extended to finite $\mu_B$ via the $T'$-expansion of Kahangirwe et al. (`2402.08636v3`, Eqs. (4), (7), (8), Tables 1–2):
  $$n_B^{\rm lat}(T,\mu_B) = T^2\mu_B\,\chi_2^B(T'(T,\mu_B)), \qquad T' = T\!\left[1 + \kappa_2^{BB}(T)\left(\frac{\mu_B}{T}\right)^2\right].$$
  We use `2402.08636v3` Eq. (8) for $\kappa_2^{BB}(x)$ ($x=T/200\text{ MeV}$): $(A_1 b_0 x + a_2 x^2 + a_3 x^3 + A_2 x^4)/(b_0 + b_1 x + x^2)$ with $A_1=1/(6 m_p/200)$, $A_2=1/(54 d_3 d_4^2)$, $a_2=0.652$, $a_3=-2.60$, $b_0=21.4$, $b_1=-9.81$ (avoiding the spurious pole near $T\approx 158\text{ MeV}$ in v1 Table 2).
- **Singular part $P_{\rm sing}(T,\mu_B)$:** exact degree-4 automatic-differentiation (`Jet2`) 3D Ising Schofield scaling EoS (`ising_eos.py`, from `2508.19237v2`), plus exact analytic $2\times 2$ Schofield Jacobian (`_sing_sn_fast`) in the isentrope root-finder (verified against `Jet2` to $\le 7.2\times 10^{-13}$ relative error). On the hadronic side well below $T_c$ ($\Delta T_f \ge 4\text{ MeV}$ on CEP-A and CEP-C), the mapped singular heat capacity $c_p^{\rm sing} = T(P_{TT}^{\rm sing} - 2m P_{T\mu}^{\rm sing} + m^2 P_{\mu\mu}^{\rm sing})$ turns mildly negative ($c_p^{\rm sing}/c_p^{\rm reg} \approx -0.10$ at $\Delta T_f = 6\text{ MeV}$) while total $c_p = c_p^{\rm reg} + c_p^{\rm sing} > 0$ remains thermodynamically stable.
- **Correlation length:** `2508.19237v2` Eqs. (7)–(9), $\xi_{\rm Ising}^2 = R^{-2\nu} g_\xi(\theta)$ with $\mathcal{O}(\epsilon^2)$ integral $I = \int_0^1 \ln[x(1-x)]/[1-x(1-x)]\,dx = -2.34390723868946$, combined as $\xi = \sqrt{\xi_0^2 + \min(f_\xi \xi_{\rm Ising},\,\xi_{\rm cap})^2}$ with $\xi_0=0.5\text{ fm}$, default $f_\xi=0.5$.
- **Benchmark CEPs** (default mapping $w=5, \rho=1, \alpha_2=0^\circ$, all thermodynamically stable with $c_s^2>0, c_p>0, c_V>0, \chi_{nn}>0$ along every trajectory):
  - **CEP-A** (`2508.19237v2`, quadratic map): $(T_c,\mu_{Bc}) = (89.93, 600.0)\text{ MeV}$, $\alpha_1=16.61^\circ$.
  - **CEP-B** (`2512.03614` fRG CEP, linear map + fRG crossover curve $T_0=156\text{ MeV}, \kappa_2=0.0153$): $(T_c,\mu_{Bc}) = (107.00, 635.0)\text{ MeV}$, $\alpha_1=10.43^\circ$.
  - **CEP-C** (`2402.08636v3` Fig. 12, quadratic map): $(T_c,\mu_{Bc}) = (115.98, 500.0)\text{ MeV}$, $\alpha_1=12.31^\circ$.

Chemical freeze-out curves are parameterized as $T_f(\mu_B) = T_{\rm co}(\mu_B) - \Delta T_f$ with canonical $\Delta T_f = 6\text{ MeV}$ and scans over $\Delta T_f \in \{0, 2, 4, 6, 9\}\text{ MeV}$.

### 2.2 Coupled $4\times 4$ Linearized Fluctuating Hydro+ / Model H (`hydro_modelh.py`)

Following An, Basar, Stephanov & Yee (`1912.13456`, Eqs. (16)–(27), (49)–(51), (155)–(157)), we evolve the conserved local-rest-frame density vector $\delta U = (\delta\epsilon, \delta n, \delta g_\perp, \delta g_\eta)^T$ (the orthogonal shear mode $\delta g_\phi$ decouples):
$$\partial_\tau \delta U = -M(\tau, \mathbf Q)\,\delta U + \xi, \qquad \langle \xi(\tau)\xi^\dagger(\tau')\rangle = \frac{2L(\tau,\mathbf Q)}{V_{\rm eff}}\,\delta(\tau-\tau'),$$
where $M = A_{\rm rev} + D_{\rm diss}$ uses the exact thermodynamic Jacobian $T_2: (\delta m, \delta p) \mapsto (\delta\epsilon, \delta n)$ with $m=s/n$, Ornstein–Zernike $c_p^{\rm eq}(Q) = c_p^{\rm reg} + c_p^{\rm sing,-} + c_p^{\rm sing,+}/(1+Q^2\xi^2)$, and wavevector redshifting $Q_\eta(\tau) = k_\eta/\tau$.

- **Model H transport:** with $\alpha=\mu_B/T$, the Onsager baryon conductivity is $\lambda_B(Q) = T\sigma_B(Q) = \lambda_{\rm reg} + \lambda_{\rm crit}(Q)$ (units $[\text{fm}^{-2}]$, giving $L_{11}=\lambda_B Q^2$ in $[\text{fm}^{-4}]$ and exact fixed-$p$ relaxation rate $(T_2^{-1} L T_2^{-T})_{00}/W_{mm} = D_B(Q)Q^2$):
  $$\lambda_{\rm reg} = \frac{T^2 n^2}{w^2}\max(c_p^{\rm reg}+c_p^{\rm sing,-},0)\,D_0, \qquad \lambda_{\rm crit}(Q) = \frac{T^2 n^2}{w^2}\frac{c_p^{\rm sing,+}}{1+x^2}\,\frac{D_0 \xi_0}{\xi}\left(\frac{\xi_0}{\xi}\right)^{z_H-3}\frac{K(x)}{x^2}, \qquad x = Q\xi,$$
  $$K(x) = \frac{3}{4}\!\left[1 + x^2 + \left(x^3 - \frac{1}{x}\right)\arctan x\right] \underset{x\to 0}{=} x^2 + \frac{3}{5}x^4 - \frac{1}{7}x^6 + \frac{1}{15}x^8 - \frac{3}{77}x^{10}+\cdots,$$
  with baseline $D_0=0.5\text{ fm}$, $\eta/s = 0.08 (\xi/\xi_0)^{x_\eta}$, $\zeta_{\rm reg}/s=0.05$, and Onuki/Hydro+ critical bulk viscosity $\zeta_{\rm crit}(Q) = c_\zeta \frac{T}{4\pi\Gamma_\xi \xi^3}(c_p^{\rm sing,+}/c_p^{\rm tot})^2(\xi/\xi_0)^{-\alpha/\nu}/(1+x^2)$ (default $c_\zeta=1$, $z_H=3$, $x_\eta=0$; RG check $z_H=3.048, x_\eta=0.068, \alpha/\nu=0.174$).
- **Model A comparison:** non-conserved relaxation placed on the **total** $\delta m$ mode at rate $\gamma_A(Q) = \frac{\Gamma_0}{2}(\xi_0/\xi)^{z_A}(1+Q^2\xi^2)$ ($\Gamma_0 = 1.0, 8.0\text{ fm}^{-1}$; $z_A=2.0$ or $2.024$) coupled to the ideal/viscous $(\delta p, \delta g)$ sector. Because $\gamma_A(0) > 0$ violates baryon conservation even for the regular fluid, its non-critical baseline ($c_p^{\rm sing}=0, \xi=\xi_0$) already relaxes $\delta m$ upward toward freeze-out equilibrium.
- **Non-critical baseline & coupled critical definition:** On every trajectory we run both `is_noncritical=False` (full critical $c_p^{\rm eq}(Q)$, $\xi(T,\mu)$, $\lambda_{\rm crit}$, $\zeta_{\rm crit}$) and `is_noncritical=True` ($c_p^{\rm sing}=0$, $\xi=\xi_0$, $\lambda_{\rm crit}=0$, $\zeta_{\rm crit}=0$ on the identical background trajectory). We define the **coupled critical correlator** and its equilibrium counterpart as
  $$W_{nn}^{\rm crit}(\tau,\tau';\mathbf Q) \equiv W_{nn}^{\rm full}(\tau,\tau';\mathbf Q) - W_{nn}^{\rm nc}(\tau,\tau';\mathbf Q), \qquad W_{nn}^{\rm eq,crit}(T,\mu;\mathbf Q) \equiv W_{nn}^{\rm eq,full} - W_{nn}^{\rm eq,nc}.$$
  By linearity of the $Q=0$ baryon conservation law $\partial_\tau(\tau\delta n)=0$, $W_{nn}^{\rm crit}$ inherits exact $Q=0$ conservation identically in both equal- and unequal-time evolution.
- **Equal-time and exact unequal-time integration:** Using an unconditionally stable, PSD- and Hermitian-preserving Cayley-midpoint propagator $U_k = (I+\frac{\Delta\tau}{2}M_m)^{-1}(I-\frac{\Delta\tau}{2}M_m)$:
  $$C_{k+1} = U_k C_k U_k^\dagger + \Delta\tau\,B_k\,(2L_m/\tau_m)\,B_k^\dagger, \qquad B_k = \left(I+\tfrac{\Delta\tau}{2}M_m\right)^{-1},$$
  $$G^R(\tau_{k+1},\tau';\mathbf Q) = U_k\,G^R(\tau_k,\tau';\mathbf Q), \qquad W(\tau,\tau';\mathbf Q) = \sqrt{\tau\tau'}\,G^R(\tau,\tau';\mathbf Q)\,C(\tau',\tau';\mathbf Q).$$
  Thus $W(\tau,\tau')/W(\tau',\tau') = \sqrt{\tau/\tau'}\,C(\tau,\tau')/C(\tau',\tau')$ includes the factor $\sqrt{\tau/\tau'}$ relative to the unscaled comoving density covariance $C(\tau,\tau')$; both ratios are reported explicitly.
- **Acceptance integral & real-space transform:** Acceptance integrals use the `2204.00639` Eq. (62) Cooper–Frye kernel $K(Q; y_{\max}, \tau_f, T_f)$ integrated over $Q$. Spatial transforms $\tilde W_{nn}^{\rm crit}(\Delta x)$ subtract the constant large-$Q$ contact term $W_{nn}^{\rm crit}(Q_{\max})$ (which removes the $\delta^{(3)}(\mathbf r)$ piece from $c_p^{\rm sing,-}$) and apply a cosine taper on $[0.75, 1.0]\,Q_{\max}$ with $Q_{\max}=16\text{ fm}^{-1}$ ($N_Q=641$) on $\Delta x \in [0.1, 16.0]\text{ fm}$.
- **1+1D radial flow (`RadialHydro1p1D`):** Conservative Kurganov–Tadmor SSP-RK2 solver for ideal boost-invariant, azimuthally symmetric relativistic hydrodynamics with central Au+Au Woods–Saxon profile ($R_{\rm WS}=6.38\text{ fm}$, $a_{\rm WS}=0.535\text{ fm}$, $T_{\rm bg}=82\text{ MeV}$, $T_{\min}=80\text{ MeV}$, $N_r=200$, $r_{\max}=16\text{ fm}$, $\Delta\tau=0.02\text{ fm}$), extended below $T_{\min}=80\text{ MeV}$ via a constant-$c_{\rm bar}=P_0/\epsilon_0$ isentropic barotropic tail (`floor_hits = 0`, global $N_B$ drift $+0.065\%$ through $\tau=12\text{ fm}$ and $-14.1\%$ by $\tau=16\text{ fm}$ from open-boundary outflow), with uniform-$m$ identity $\alpha_p w a_r + \partial_r\alpha = 0$ enforced along streamlines.

---

## 3. Verification & Benchmarks

### 3.1 Analytic & Limit Checks (`verify_basics.py`) — All 8/8 PASS

| Test | Result | Tolerance / Metric |
|---|---|---|
| `test_kawasaki_taylor` | PASS | Exact series matches closed-form at $x\to 0.05$ and $(3\pi/8)x^3$ at $x=100$ |
| `test_thermo_identities_fd` | PASS | $H_{nn}$ reconstruction err $=0.0\times 10^0$; $c_s^2=0.1413$, $c_p/s=2.563$ |
| `test_static_fdt_and_kms` | PASS | Model H & Model A static FDT and unequal-time KMS err $<10^{-12}$ (Lyapunov err $2.91\times 10^{-13}$) |
| `test_bjorken_conservation_and_limits` | PASS | Exact $\lambda_B$ diffusion rate err $=2.9\times 10^{-16}$ (scalar & batch); $n$ conservation $1.2\times 10^{-15}$, coupled critical $Q=0$ unequal-time conservation $<10^{-11}$, $s/n$ drift $6.9\times 10^{-4}$, Sogabe–Yin `2111.14667` diffusive propagator err $2.99\times 10^{-5}$ |
| `test_radial_to_bjorken_limit` | PASS | Uniform 1+1D radial hydro matches Bjorken: $T$ err $9.98\times 10^{-6}$, $W_{nn}$ err $5.61\times 10^{-4}$, $\max|v_r|=0$, `floor_hits=0`, $N_B$ drift $5.15\times 10^{-5}$ |
| `test_expm_coupled_unequal_time` | PASS | Independent `scipy.linalg.expm` midpoint cross-check of coupled $W_{nn}^{\rm crit}(\tau_f,\tau_{\rm pk})/W_{nn}^{\rm crit}(\tau_{\rm pk},\tau_{\rm pk})$ at $Q=0.25\text{ fm}^{-1}$ ($n=400$): CEP-A rel err $2.8\times 10^{-6}$, CEP-B $3.9\times 10^{-8}$, CEP-C $2.1\times 10^{-6}$ |
| `test_radial_streamline_volume_conservation` | PASS | Central-to-corona 1+1D streamlines (`Nr=200`, `floor_hits=0`, $N_B$ drift $+0.065\%$ at $\tau=12\text{ fm}$): $V_f/V_i = 11.18, 11.18, 11.08, 9.64$ for $r_i=0, 2, 4, 5.5\text{ fm}$, Lagrangian $V n$ conserved to $<0.15\%$, $Q=0$ equal- and unequal-time conservation to $<10^{-4}$, coupled unequal-time $W_{nn}^{\rm crit}(Q=0.25)$ ratio $0.639 \to 0.681$ |
| `test_rapidity_correlator_dip` | PASS | Cooper–Frye smeared rapidity-difference correlator $C_{\rm crit}(\Delta y)/C_{\rm eq,nc}(0)$ of coupled $W_{nn}^{\rm crit}$: positive peak at $\Delta y=0$ ($+0.0069, +0.0025, +0.0184$), negative conservation dip ($-0.0021$ at $\Delta y=1.35$, $-0.0005$ at $1.55$, $-0.0050$ at $1.25$) for CEP-A, B, C, and CEP-B $I_{\rm crit}/I_{\rm eq,crit}(y_{\max}=0.25)=0.851 > (y_{\max}=2.0)=0.487$ |

### 3.2 Benchmark Against Pradeep et al. (`2204.00639` Sec. III.3, Fig. 7) (`bench_2204.py`)

Using the toy $c_V(T)$ EoS of `2204.00639` App. A ($\tau_f=8.97\text{ fm}$ at $T_f=140\text{ MeV}$; $\xi_{\max}=3\text{ fm}$):
- Normalized variance $\tilde\omega_p = \omega_p / \omega_p^{\rm nc}$ at $\xi_{\max}=3\text{ fm}$:
  - Equilibrium: $1.80$ ($T_f=140\text{ MeV}$), $7.51$ ($156\text{ MeV}$).
  - Model H (`2204.00639` Eq. (53), no dilution/redshift): $D_0=0.25\text{ fm}\to 1.08$ ($140$), $1.12$ ($156$); $D_0=1.0\text{ fm}\to 1.25$ ($140$), $1.41$ ($156$).
  - Model H **with** longitudinal redshifting: $D_0=1.0\text{ fm}\to 1.62$ ($140$, $+30\%$ boost from $k_\eta/\tau$ shifting modes to slower $Q$), $1.56$ ($156$).
  - Model A: $\Gamma_0=1.0\text{ fm}^{-1}\to 2.61$ ($140$), $3.09$ ($156$); $\Gamma_0=8.0\text{ fm}^{-1}\to 1.87$ ($140$), $9.41$ ($156$).
- Shape & rapidity correlator ($\xi_{\max}=3, D_0=1, T_f=140$): Model H peaks at $Q_{\rm peak}=0.425\text{ fm}^{-1}$ ($\phi_{\rm peak}=2.589$, $\phi(0)=1.019$); $C_p^H(0)=1.597$ with conservation dip $C_p^{H,\min}=-0.174$ (vs Model A $\phi(0)=2.619$, $C_p^{A,\min}=+0.004$).

### 3.3 Convergence Tables (CEP-C, Model H $D_0=0.5\text{ fm}$ — Including Coupled Critical Observables)

**Time step** (rely on $n_{\rm steps}=800$, check $1600$):

| $n_{\rm steps}$ | $\Delta\tau$ [fm] | $R_{\rm full/eq}$ | $R_{\rm nc/eq,nc}$ | $I_{\rm crit}/I_{\rm nc}$ | $W_{nn}^{\rm full}(0.5)$ | $W_{nn}^{\rm crit}(0.25)$ | $W_{nn}^{\rm crit}(\tau_f,\tau_{\rm pk})/W_{nn}^{\rm crit}(\tau_{\rm pk},\tau_{\rm pk})$ ($Q=0.25$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 200 | 0.05090 | 0.2297419 | 0.2017137 | 0.0623267 | $5.554321\times 10^{-2}$ | $2.870872\times 10^{-3}$ | 0.635168 |
| 400 | 0.02545 | 0.2297446 | 0.2017165 | 0.0623244 | $5.553998\times 10^{-2}$ | $2.870706\times 10^{-3}$ | 0.635718 |
| **800** | **0.01273** | **0.2297454** | **0.2017172** | **0.0623243** | **$5.553909\times 10^{-2}$** | **$2.870722\times 10^{-3}$** | **0.635442** |
| 1600 | 0.00636 | 0.2297455 | 0.2017174 | 0.0623241 | $5.553889\times 10^{-2}$ | $2.870709\times 10^{-3}$ | 0.635580 |

Relative change $800\to 1600$: $7.5\times 10^{-7}$ in $R_{\rm full/eq}$, $2.5\times 10^{-6}$ in $I_{\rm crit}/I_{\rm nc}$, $4.7\times 10^{-6}$ in $W_{nn}^{\rm crit}(0.25)$, and $2.2\times 10^{-4}$ in the unequal-time ratio (dominated by snapping $\tau_{\rm peak}$ to the discrete grid).

**Momentum grid / cutoff** (rely on $N_Q=321, Q_{\max}=8\text{ fm}^{-1}$ for acceptance integrals and $N_Q=641, Q_{\max}=16\text{ fm}^{-1}$ for spatial transforms; check $N_Q=961, Q_{\max}=24\text{ fm}^{-1}$):

| $N_Q$ | $Q_{\max}$ [fm$^{-1}$] | $\Delta Q$ [fm$^{-1}$] | $R_{\rm full/eq}$ | $I_{\rm crit}/I_{\rm nc}$ | $\tilde W_{nn}^{\rm crit}(1\text{ fm})$ | $\tilde W_{nn}^{\rm crit}(3\text{ fm})$ | $\tilde W_{nn}^{\rm crit}(6\text{ fm})$ | $\min \Delta x^2 \tilde W_{nn}^{\rm crit}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 81 | 4.0 | 0.05000 | 0.2297454 | 0.0623243 | $2.0669\times 10^{-4}$ | $1.7207\times 10^{-5}$ | $7.3568\times 10^{-7}$ | $-2.1191\times 10^{-5}$ |
| 161 | 6.0 | 0.03750 | 0.2297454 | 0.0623243 | $1.9485\times 10^{-4}$ | $1.5958\times 10^{-5}$ | $8.0781\times 10^{-7}$ | $-2.0389\times 10^{-5}$ |
| **321** | **8.0** | **0.02500** | **0.2297454** | **0.0623243** | $1.7156\times 10^{-4}$ | $1.4938\times 10^{-5}$ | $8.0527\times 10^{-7}$ | $-2.0203\times 10^{-5}$ |
| 641 | 12.0 | 0.01875 | 0.2297454 | 0.0623243 | $1.9160\times 10^{-4}$ | $1.5110\times 10^{-5}$ | $8.1247\times 10^{-7}$ | $-2.0105\times 10^{-5}$ |
| **641** | **16.0** | **0.02500** | 0.2297446 | 0.0623244 | **$1.8050\times 10^{-4}$** | **$1.5103\times 10^{-5}$** | **$8.1586\times 10^{-7}$** | **$-2.0085\times 10^{-5}$** |
| 961 | 24.0 | 0.02500 | 0.2297446 | 0.0623244 | $1.8378\times 10^{-4}$ | $1.5117\times 10^{-5}$ | $8.1855\times 10^{-7}$ | $-2.0073\times 10^{-5}$ |

Acceptance integrals agree to 7 significant digits across $Q_{\max}=4\text{–}12\text{ fm}^{-1}$ ($n_{\rm steps}=800$; the $Q_{\max}=16, 24\text{ fm}^{-1}$ spatial rows use $n_{\rm steps}=400$). From our relied-upon spatial grid ($Q_{\max}=16\text{ fm}^{-1}$) to $Q_{\max}=24\text{ fm}^{-1}$, the negative conservation dip changes by only **$0.06\%$** and $\tilde W_{nn}^{\rm crit}(3\text{–}6\text{ fm})$ by $\le 0.33\%$.

**1+1D radial hydro grid** (streamline $r_i=2.0\text{ fm}$; rely on $N_r=200$, check $400$):

| $N_r$ | $\Delta\tau$ [fm] | $\tau_f$ [fm] | $r_f$ [fm] | $\max v_r$ | $W_{nn}^{\rm full}(0.5)$ | $W_{nn}^{\rm crit}(0.25)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 0.04 | 10.3021 | 2.0406 | 0.02112 | $5.162231\times 10^{-2}$ | $2.882414\times 10^{-3}$ |
| **200** | **0.02** | **10.3156** | **2.0396** | **0.02072** | **$5.165817\times 10^{-2}$** | **$2.882424\times 10^{-3}$** |
| 400 | 0.01 | 10.3187 | 2.0394 | 0.02064 | $5.167471\times 10^{-2}$ | $2.883228\times 10^{-3}$ |

Relative change $200\to 400$: $0.030\%$ in $\tau_f$, $0.032\%$ in $W_{nn}^{\rm full}(0.5)$, and $0.028\%$ in $W_{nn}^{\rm crit}(0.25)$.

---

## 4. Main Results

### 4.1 Equal-Time Freeze-Out Strength: Separated Full, Non-Critical, and Coupled Critical Contributions

Canonical Bjorken trajectories (equilibrium IC at $\tau_i=1.0\text{ fm}$ with $T_i=110, 120, 160\text{ MeV}$; $w=5, \rho=1, \alpha_2=0^\circ$, $f_\xi=0.5$, $\Delta T_f=6\text{ MeV}$, $\mathbf Q\parallel\hat\eta$, $y_{\max}=1.0$):

| Benchmark | $m$ | $T_i(\mu_i)\to T_{\rm pk}\to T_f(\mu_f)$ [MeV] | $\tau_{\rm pk}/\tau_f$ [fm] | $\xi_{\max}/\xi_f$ [fm] | $I_{\rm eq,crit}/I_{\rm eq,nc}$ | H: $R_{\rm full/eq}$ / $R_{\rm nc/eq,nc}$ | H: $I_{\rm crit}/I_{\rm nc}$ ($I_{\rm crit}/I_{\rm eq,nc}$, $I_{\rm crit}/I_{\rm eq,crit}$) | A1: $R_{\rm full/eq}$ / $R_{\rm nc/eq,nc}$ ($I_{\rm crit}/I_{\rm nc}$) | A8: $R_{\rm full/eq}$ / $R_{\rm nc/eq,nc}$ ($I_{\rm crit}/I_{\rm nc}$) |
|---|---:|---|---:|---:|---:|---|---|---|---|
| CEP-A $(89.93,600)$ | 6.95 | $110(653)\to 93.0\to 76.2(625)$ | $2.80 / 6.28$ | $4.95 / 0.68$ | $-4.24\%$ | 0.342 / 0.322 | $+1.79\%$ ($+0.58\%$, $-0.136$) | 0.582 / 0.753 ($-26.0\%$) | 0.804 / 0.820 ($-6.1\%$) |
| CEP-B $(107.0,635)$ [fRG] | 7.70 | $120(675)\to 111.9\to 108.0(595)$ | $1.70 / 2.31$ | $3.29 / 0.70$ | $+0.33\%$ | 0.490 / 0.490 | $+0.45\%$ ($+0.22\%$, $+0.655$) | 0.509 / 0.627 ($-18.6\%$) | 0.651 / 0.890 ($-26.6\%$) |
| CEP-C $(115.98,500)$ | 11.15 | $160(659)\to 119.9\to 106.7(515)$ | $5.44 / 11.18$ | $4.31 / 0.70$ | $-6.73\%$ | 0.230 / 0.202 | $+6.23\%$ ($+1.26\%$, $-0.187$) | 0.631 / 0.786 ($-25.2\%$) | 0.802 / 0.809 ($-7.6\%$) |

(For $y_{\max}=0.5$, Model H gives $R_{\rm full/eq} = 0.358, 0.513, 0.255$ vs $R_{\rm nc/eq,nc} = 0.336, 0.512, 0.221$, with $I_{\rm crit}/I_{\rm nc} = +2.14\%, +0.48\%, +7.50\%$ and CEP-B $I_{\rm crit}/I_{\rm eq,crit} = 0.798$. Scanning $y_{\max}$ from $0.25$ to $2.0$ shows the expected conservation signature: narrowing $y_{\max}$ probes the finite-$Q$ critical peak, raising CEP-B $I_{\rm crit}/I_{\rm eq,crit}$ from $0.487$ at $y_{\max}=2.0$ to $0.851$ at $y_{\max}=0.25$, while $I_{\rm crit}/I_{\rm nc}$ peaks at $y_{\max}\approx 0.5$ on all three CEPs.)

**Physical interpretation of the separation (`fig1_spectra_and_spatial.png`):**
- **Total ratios and the Model H vs Model A gap are dominated by conservation of the regular background:** At $Q=0$, Model H conserves baryon number identically, giving $W_{nn}^{\rm nc}(\tau_f, 0)/W_{nn}^{\rm eq,nc}(\tau_f, 0) = \tau_i W_{nn}^{\rm eq,nc}(\tau_i, 0) / [\tau_f W_{nn}^{\rm eq,nc}(\tau_f, 0)] = 0.314$ (A), $0.465$ (B), and $0.189$ (C) purely because $\tau W_{nn}^{\rm eq,nc}$ rises $2.2\text{–}5.3\times$ as the regular QCD EoS cools from QGP-like $(T_i,\mu_i)$ toward hadronic freeze-out. Non-critical Model A places $\gamma_A(0)>0$ on the total $\delta m$ mode, relaxing the regular background upward ($R_{\rm nc/eq,nc}^{A1} = 0.753, 0.627, 0.786$). Turning on $\xi>\xi_0$ reduces $\gamma_A \propto (\xi_0/\xi)^2$, suppressing this regular relaxation so $W_{nn}^{\rm full} < W_{nn}^{\rm nc}$ in coupled Model A.
- **What the separated coupled critical contribution $W_{nn}^{\rm crit} = W_{nn}^{\rm full} - W_{nn}^{\rm nc}$ shows across freeze-out gaps $\Delta T_f$:**

| Benchmark | $\Delta T_f$ [MeV] | $\tau_f$ [fm] | $\xi_f$ [fm] | $I_{\rm eq,crit}/I_{\rm eq,nc}$ | H: $R_{\rm full/eq}$ / $R_{\rm nc/eq,nc}$ | H: $I_{\rm crit}/I_{\rm eq,crit}$ | H: $I_{\rm crit}/I_{\rm nc}$ | A1: $R_{\rm full/eq}$ / $R_{\rm nc/eq,nc}$ |
|---|---:|---:|---:|---:|---|---:|---:|---|
| **CEP-A** | 0 (crossover) | 2.75 | 4.78 | $+130.0\%$ | 0.107 / 0.243 | **+0.003** | $+1.47\%$ | 0.119 / 0.350 |
| | 2 | 3.75 | 0.95 | $+3.14\%$ | 0.367 / 0.371 | **+0.229** | $+1.93\%$ | 0.462 / 0.734 |
| | 4 | 4.60 | 0.77 | $-0.88\%$ | 0.372 / 0.361 | $-0.777$ (opp. sign) | $+1.89\%$ | 0.515 / 0.755 |
| | 6 (canonical) | 6.28 | 0.68 | $-4.24\%$ | 0.342 / 0.322 | $-0.136$ (opp. sign) | $+1.79\%$ | 0.582 / 0.753 |
| **CEP-B** | 0 (crossover) | 1.73 | 2.86 | $+7.99\%$ | 0.170 / 0.183 | **+0.010** | $+0.45\%$ | 0.173 / 0.219 |
| | 2 | 1.95 | 0.96 | $+0.40\%$ | 0.473 / 0.473 | **+0.551** | $+0.46\%$ | 0.483 / 0.599 |
| | 4 | 2.12 | 0.78 | $+0.32\%$ | 0.500 / 0.499 | **+0.712** | $+0.45\%$ | 0.513 / 0.635 |
| | 6 (canonical) | 2.31 | 0.70 | $+0.33\%$ | 0.490 / 0.490 | **+0.655** | $+0.45\%$ | 0.509 / 0.627 |
| | 9 | 2.65 | 0.65 | $+0.40\%$ | 0.459 / 0.458 | **+0.508** | $+0.44\%$ | 0.488 / 0.596 |
| **CEP-C** | 0 (crossover) | 5.37 | 4.21 | $+196.9\%$ | 0.059 / 0.165 | **+0.005** | $+5.62\%$ | 0.087 / 0.374 |
| | 2 | 7.36 | 0.96 | $+4.74\%$ | 0.244 / 0.239 | **+0.337** | $+6.69\%$ | 0.478 / 0.825 |
| | 4 | 8.91 | 0.78 | $-2.44\%$ | 0.250 / 0.229 | $-0.613$ (opp. sign) | $+6.52\%$ | 0.568 / 0.811 |
| | 6 (canonical) | 11.18 | 0.70 | $-6.73\%$ | 0.230 / 0.202 | $-0.187$ (opp. sign) | $+6.23\%$ | 0.631 / 0.786 |
| | 9 | 14.48 | 0.66 | $-10.29\%$ | 0.199 / 0.169 | $-0.097$ (opp. sign) | $+5.94\%$ | 0.702 / 0.803 |

At the crossover ($\Delta T_f = 0$), critical slowing down and diffusive conservation suppress Model H's coupled critical variance to $\le 1\%$ of the equilibrium critical peak ($I_{\rm crit}/I_{\rm eq,crit} = 0.003, 0.010, 0.005$). Below crossover, the equilibrium critical contribution drops rapidly as $\xi_f$ falls below $1\text{ fm}$ (and flips sign at $\Delta T_f \ge 4\text{ MeV}$ on CEP-A and CEP-C where $c_p^{\rm sing} < 0$), while Model H retains a slowly decaying positive critical memory ($I_{\rm crit}/I_{\rm nc} \approx +1.8\%, +0.45\%, +6.2\%$).

- **Coupled $Q$-spectrum and real-space critical correlator at $\Delta T_f = 6\text{ MeV}$ (`fig1_spectra_and_spatial.png`):**
  - **CEP-C:** $W_{nn}^{\rm crit}(\tau_f, Q)$ in Model H rises from $+6.19\times 10^{-4}$ at $Q=0$ to a positive memory peak $+2.87\times 10^{-3}\text{ fm}^{-3}$ at $Q_{\rm peak}=0.250\text{ fm}^{-1}$, then turns negative at $Q \ge 1.0\text{ fm}^{-1}$ ($-2.40\times 10^{-3}$ at $Q=1.0$, $-4.32\times 10^{-3}$ at $Q=2.0$) as fast high-$Q$ diffusion relaxes toward $W_{nn}^{\rm eq,crit} = -6.58\times 10^{-3}\text{ fm}^{-3}$. In real space (contact term stripped), $\Delta x^2 \tilde W_{nn}^{\rm crit}$ peaks at $+1.90\times 10^{-4}\text{ fm}^{-1}$ ($\Delta x = 1.2\text{ fm}$) with a negative conservation dip $-2.01\times 10^{-5}\text{ fm}^{-1}$ at $\Delta x = 12.3\text{ fm}$ (cleanly inside our $16\text{ fm}$ window).
  - **CEP-A:** $W_{nn}^{\rm crit}(\tau_f, Q)$ peaks at $Q_{\rm peak} = 0.325\text{ fm}^{-1}$ ($+5.89\times 10^{-4}$, vs $+9.89\times 10^{-5}$ at $Q=0$ and $-8.04\times 10^{-4}$ at $Q=2.0$ toward $W_{nn}^{\rm eq,crit} = -2.17\times 10^{-3}$); real space peaks at $+7.27\times 10^{-5}$ ($0.7\text{ fm}$) with negative dip $-5.29\times 10^{-6}$ at $10.2\text{ fm}$.
  - **CEP-B:** $W_{nn}^{\rm crit}(\tau_f, Q) > 0$ at all $Q$, peaking at $Q_{\rm peak} = 0.775\text{ fm}^{-1}$ ($+3.70\times 10^{-4}$, vs $+1.20\times 10^{-4}$ at $Q=0$ and equilibrium $W_{nn}^{\rm eq,crit}(0) = +3.90\times 10^{-4}$): conservation suppresses $W_{nn}^{\rm crit}/W_{nn}^{\rm eq,crit}$ at low $Q$ ($0.307$ at $Q=0$, $0.545$ at $Q=0.25\text{ fm}^{-1}$) while crossover memory overshoots freeze-out equilibrium at intermediate $Q$ ($1.323$ at $Q=1.0\text{ fm}^{-1}$). In real space, $\Delta x^2 \tilde W_{nn}^{\rm crit}$ peaks at $+1.96\times 10^{-5}$ ($1.2\text{ fm}$) with negative dip $-6.31\times 10^{-6}$ at $4.0\text{ fm}$.
  - **Rapidity-difference correlator (`2204.00639` Eqs. (57), (60), verified in `verify_basics.py`):** Projecting the coupled Model H critical spectrum $W_{nn}^{\rm crit}(\tau_f, Q)$ through Cooper–Frye thermal smearing yields a positive short-range peak $C_{\rm crit}(0)/C_{\rm eq,nc}(0) = +0.0069$ (A), $+0.0025$ (B), $+0.0184$ (C) followed by a measurable negative baryon-conservation dip at $\Delta y = 1.35$ ($-0.0021$), $1.55$ ($-0.0005$), and $1.25$ ($-0.0050$).

![Total vs non-critical ratios, coupled critical spectra, and coupled real-space critical correlators for CEP-C and CEP-B](fig1_spectra_and_spatial.png)

### 4.2 Coupled Unequal-Time Critical Correlator & Real-Time Retarded Propagator

From the correlation-length peak $\tau_{\rm peak}$ to freeze-out $\tau_f$ (`fig2_unequal_time_and_memory.png`), we report the **coupled critical correlator** $W_{nn}^{\rm crit}(\tau, \tau_{\rm peak}; Q) = \sqrt{\tau\tau_{\rm peak}}\,C_{nn}^{\rm crit}(\tau, \tau_{\rm peak}; Q) = W_{nn}^{\rm full} - W_{nn}^{\rm nc}$ in **both** the Wigner-scaled normalization $W_{nn}^{\rm crit}(\tau_f,\tau_{\rm peak})/W_{nn}^{\rm crit}(\tau_{\rm peak},\tau_{\rm peak})$ (which includes the factor $\sqrt{\tau_f/\tau_{\rm peak}}$) and the unscaled comoving density covariance $C_{nn}^{\rm crit}(\tau_f,\tau_{\rm peak})/C_{nn}^{\rm crit}(\tau_{\rm peak},\tau_{\rm peak})$ (without $\sqrt{\tau_f/\tau_{\rm peak}}$):

| Benchmark ($\tau_{\rm pk}\to\tau_f$, $\Delta\tau$, $\sqrt{\tau_f/\tau_{\rm pk}}$) | $Q$ [fm$^{-1}$] | $G^R_{nn}(\tau_f,\tau_{\rm pk};Q)$ | Coupled $W_{nn}^{\rm crit}$ ratio (incl. $\sqrt{\tau_f/\tau_{\rm pk}}$) | Coupled $C_{nn}^{\rm crit}$ ratio (unscaled) | Full $W_{nn}^{\rm full}$ ratio (incl. $\sqrt{\tau_f/\tau_{\rm pk}}$) | Secondary single-mode $W_{nn}^{\rm crit+}$ ratio (incl. $\sqrt{\tau_f/\tau_{\rm pk}}$) |
|---|---:|---:|---:|---:|---:|---:|
| **CEP-A** ($2.802\to 6.280$, $3.48\text{ fm}$, $1.497$) | 0.00 / 0.10 / **0.25** / 0.50 / 1.00 | 0.446 / 0.434 / 0.375 / 0.238 / 0.094 | 0.668 / 0.705 / **0.679** / 0.545 / 0.241 | 0.446 / 0.471 / **0.453** / 0.364 / 0.161 | 0.668 / 0.661 / 0.629 / 0.564 / 0.424 | 0.591 / 0.571 / 0.472 / 0.228 / 0.012 |
| **CEP-B** ($1.700\to 2.311$, $0.61\text{ fm}$, $1.166$) | 0.00 / 0.10 / **0.25** / 0.50 / 1.00 | 0.735 / 0.733 / 0.717 / 0.664 / 0.486 | 0.858 / 0.860 / **0.855** / 0.802 / 0.621 | 0.735 / 0.738 / **0.733** / 0.688 / 0.533 | 0.858 / 0.857 / 0.855 / 0.845 / 0.801 | 0.303 / 0.302 / 0.296 / 0.274 / 0.200 |
| **CEP-C** ($5.441\to 11.180$, $5.74\text{ fm}$, $1.433$) | 0.00 / 0.10 / **0.25** / 0.50 / 1.00 | 0.487 / 0.464 / 0.362 / 0.179 / 0.045 | 0.698 / 0.714 / **0.635** / 0.435 / 0.111 | 0.487 / 0.498 / **0.443** / 0.303 / 0.077 | 0.698 / 0.670 / 0.608 / 0.488 / 0.207 | 0.549 / 0.523 / 0.394 / 0.132 / 0.001 |

**Exact conservation, channel mechanism & robustness of the coupled unequal-time ratio:**
- At $Q=0$, exact baryon conservation enforces $G^R_{nn}(\tau_f,\tau_{\rm peak};0)=\tau_{\rm peak}/\tau_f$, so the coupled critical correlator satisfies $C_{nn}^{\rm crit}(\tau_f,\tau_{\rm peak};0)/C_{nn}^{\rm crit}(\tau_{\rm peak},\tau_{\rm peak};0) = \tau_{\rm peak}/\tau_f$ ($0.446, 0.735, 0.487$) and $W_{nn}^{\rm crit}(\tau_f,\tau_{\rm peak};0)/W_{nn}^{\rm crit}(\tau_{\rm peak},\tau_{\rm peak};0) = \sqrt{\tau_{\rm peak}/\tau_f}$ ($0.668, 0.858, 0.698$) identically. At $Q = 0.10\text{ fm}^{-1}$, critical slowing down reduces the diffusive damping of $G^R_{nn}^{\rm full}$ relative to $G^R_{nn}^{\rm nc}$, so the difference $(G^R_{\rm full}-G^R_{\rm nc})C_{\rm nc}$ pushes the coupled critical ratio slightly above $\sqrt{\tau_{\rm peak}/\tau_f}$ ($0.705, 0.860, 0.714$), before Kawasaki diffusion damps larger $Q$ (and on CEP-A and CEP-C, $W_{nn}^{\rm crit}(\tau_f,\tau_{\rm peak}; Q)$ turns negative at $Q=2.0\text{ fm}^{-1}$ as high-$Q$ modes track $c_p^{\rm sing}<0$). By contrast, the secondary decoupled fixed-$p$ single mode (`evolve_isolated_crit_mode`, $\delta n_{\rm crit} = n_m(\tau)\delta m_{\rm sing}$) multiplies the $Q=0$ ratio by $\sqrt{\tau_f/\tau_{\rm peak}}\,n_m(\tau_f)/n_m(\tau_{\rm peak})$ where $n_m(\tau_f)/n_m(\tau_{\rm peak}) = 0.395, 0.260, 0.383$ drops sharply as $c_s^2$ rebounds out of its critical dip—violating exact $Q=0$ baryon conservation and artificially reducing its $Q=0.25\text{ fm}^{-1}$ ratio to $0.472, 0.296, 0.394$ (most starkly on CEP-B where $\Delta\tau = 0.61\text{ fm}$).
- **Robustness to initial conditions & transport (`unequal_time_sensitivity` at $Q=0.25\text{ fm}^{-1}$):** Unlike the equal-time total variance ratio $R_{\rm full/eq}$ (which shifts $+80\%$ to $+106\%$ when lowering $T_i$ to $100, 114, 130\text{ MeV}$), the coupled unequal-time peak-to-freeze-out ratio $W_{nn}^{\rm crit}(\tau_f,\tau_{\rm peak}; 0.25)/W_{nn}^{\rm crit}(\tau_{\rm peak},\tau_{\rm peak}; 0.25)$ changes by at most $5.4\%$ under the same $T_i$ shift (**$0.679\to 0.653$** on CEP-A, **$0.855\to 0.857$** on CEP-B, **$0.635\to 0.670$** on CEP-C; unscaled $C_{nn}^{\rm crit}$: $0.453\to 0.434$, $0.733\to 0.742$, $0.443\to 0.466$) because $\tau_f/\tau_{\rm peak} = s(T_{\rm peak})/s(T_f)$ is strictly invariant under $T_i$ along an isentrope. Setting initial critical fluctuations to zero (`init_equilibrium=False`) gives **$0.679, 0.886, 0.636$**; halving/doubling $D_0$ ($0.25 / 1.00\text{ fm}$) shifts the ratio to $0.747 / 0.581$ (A), $0.861 / 0.842$ (B), and $0.731 / 0.488$ (C); switching to transverse wavevectors ($\mathbf Q\perp\hat\eta$, no longitudinal redshifting) raises memory to $0.703$ (A), $0.855$ (B), and $0.707$ (C).

In real space, the coupled unequal-time critical correlator $\Delta x^2 \tilde W_{nn}^{\rm crit}(\tau,\tau_{\rm peak};\Delta x)$ on CEP-C spreads diffusively from peak $+1.51\times 10^{-4}$ ($\Delta x=1.6\text{ fm}$, dip $-4.21\times 10^{-5}$ at $10.8\text{ fm}$) at $\Delta\tau=0$, to $+9.71\times 10^{-5}$ ($2.1\text{ fm}$, dip $-3.08\times 10^{-5}$ at $12.5\text{ fm}$) at $\Delta\tau=2.88\text{ fm}$, to $+8.18\times 10^{-5}$ ($3.2\text{ fm}$, dip $-2.50\times 10^{-5}$ at $12.6\text{ fm}$) at $\Delta\tau=5.75\text{ fm}$. On CEP-B ($\Delta\tau=0.61\text{ fm}$), the peak moves $0.7\to 1.2\to 1.2\text{ fm}$ ($4.22\to 2.70\to 1.87\times 10^{-5}$) while the negative dip shifts $3.4\to 3.8\to 4.1\text{ fm}$.

![Coupled unequal-time critical correlator decay and real-space diffusive spreading from the critical peak](fig2_unequal_time_and_memory.png)

### 4.3 Initial-Condition Sensitivity Scan ($T_i$, $\tau_i$, and Initial Critical Fluctuations)

Because conserved-charge dilution depends on the ratio between initial and freeze-out states, we scan $T_i$ at $\tau_i = 1.0\text{ fm}$, $\tau_i \in \{0.5, 1.0, 2.0\}\text{ fm}$ at canonical $T_i$, and non-critical initial fluctuations (`init_equilibrium=False`, setting $W_{nn}^{\rm crit}(\tau_i)=0$):

| Benchmark ($m$) | Initial condition ($\tau_i$ [fm], $T_i$ [MeV], IC) | $\mu_i$ [MeV] | $\tau_f$ [fm] | H: $R_{\rm full/eq}$ | H: $R_{\rm nc/eq,nc}$ | H: $I_{\rm crit}/I_{\rm nc}$ | H: $I_{\rm crit}/I_{\rm eq,crit}$ | A1: $R_{\rm full/eq}$ / $R_{\rm nc/eq,nc}$ |
|---|---|---:|---:|---:|---:|---:|---:|---|
| **CEP-A** (6.95) | $\tau_i=1.0, T_i=100$, eq | 584.5 | 3.17 | **0.622** | 0.575 | $+3.56\%$ | $-0.484$ | 0.693 / 0.779 |
| | $\tau_i=1.0, T_i=105$, eq | 604.6 | 4.34 | **0.475** | 0.445 | $+2.20\%$ | $-0.230$ | 0.619 / 0.766 |
| | $\tau_i=1.0, T_i=110$, eq *(canon.)* | 652.9 | 6.28 | **0.342** | 0.322 | $+1.79\%$ | $-0.136$ | 0.582 / 0.753 |
| | $\tau_i=1.0, T_i=110$, non-crit IC | 652.9 | 6.28 | 0.341 | 0.322 | $+1.51\%$ | $-0.114$ | — |
| | $\tau_i=0.5 / 2.0, T_i=110$, eq | 652.9 | $3.14 / 12.56$ | $0.358 / 0.330$ | $0.338 / 0.310$ | $+1.40\% / +1.83\%$ | $-0.112 / -0.134$ | — |
| **CEP-B** (7.70) | $\tau_i=1.0, T_i=114$, eq | 608.5 | 1.54 | **0.884** | 0.871 | $+1.73\%$ | $+4.847$ | 0.891 / 0.920 |
| | $\tau_i=1.0, T_i=117$, eq | 630.7 | 1.85 | **0.620** | 0.618 | $+0.68\%$ | $+1.293$ | 0.631 / 0.709 |
| | $\tau_i=1.0, T_i=120$, eq *(canon.)* | 675.2 | 2.31 | **0.490** | 0.490 | $+0.45\%$ | $+0.655$ | 0.509 / 0.627 |
| | $\tau_i=1.0, T_i=120$, non-crit IC | 675.2 | 2.31 | 0.490 | 0.490 | $+0.34\%$ | $+0.495$ | — |
| | $\tau_i=0.5 / 2.0, T_i=120$, eq | 675.2 | $1.16 / 4.62$ | $0.508 / 0.479$ | $0.507 / 0.478$ | $+0.38\% / +0.45\%$ | $+0.670 / +0.603$ | — |
| **CEP-C** (11.15) | $\tau_i=1.0, T_i=130$, eq | 482.1 | 3.41 | **0.473** | 0.416 | $+6.09\%$ | $-0.376$ | 0.605 / 0.742 |
| | $\tau_i=1.0, T_i=145$, eq | 550.5 | 6.56 | **0.312** | 0.274 | $+5.96\%$ | $-0.243$ | 0.588 / 0.772 |
| | $\tau_i=1.0, T_i=160$, eq *(canon.)* | 659.4 | 11.18 | **0.230** | 0.202 | $+6.23\%$ | $-0.187$ | 0.631 / 0.786 |
| | $\tau_i=1.0, T_i=160$, non-crit IC | 659.4 | 11.18 | 0.226 | 0.202 | $+4.60\%$ | $-0.138$ | — |
| | $\tau_i=0.5 / 2.0, T_i=160$, eq | 659.4 | $5.59 / 22.36$ | $0.251 / 0.214$ | $0.222 / 0.188$ | $+5.69\% / +5.91\%$ | $-0.187 / -0.165$ | — |

Key lessons (`fig4_radial_and_sensitivity.png`, left panel):
1. Lowering $T_i$ to $100, 114, 130\text{ MeV}$ raises Model H $R_{\rm full/eq}$ substantially to $0.622, 0.884, 0.473$, tracking the non-critical baseline ($0.575, 0.871, 0.416$) because starting closer to $(T_f,\mu_f)$ reduces the non-critical growth of $\tau W_{nn}^{\rm eq,nc}$.
2. On CEP-B at $T_i = 114\text{ MeV}$ ($\tau_f = 1.54\text{ fm}$), starting very close to the critical peak ($T_{\rm peak}=111.9\text{ MeV}$) injects large initial critical fluctuations that overshoot freeze-out critical equilibrium ($I_{\rm crit}/I_{\rm eq,crit} = 4.85$). On CEP-C, $I_{\rm crit}/I_{\rm nc}$ stays remarkably steady ($+6.0\text{–}6.2\%$) across $T_i = 130\text{–}160\text{ MeV}$.
3. Setting initial critical fluctuations to zero (`init_equilibrium=False`) retains $84\%$ (A), $76\%$ (B), and $74\%$ (C) of $I_{\rm crit}/I_{\rm nc}$ (with $W_{nn}^{\rm crit}(Q=0)=0$ identically), demonstrating that the finite-$Q$ critical peak is predominantly generated dynamically during passage through the critical region.
4. Changing $\tau_i$ by $4\times$ ($0.5\to 2.0\text{ fm}$) at fixed $T_i$ leaves $\tau_f/\tau_i = s(T_i)/s(T_f)$ invariant and moves $R_{\rm full/eq}$ by only $\le 0.037$.

### 4.4 Consistent Chemical Freeze-Out Curve Scans (`fig3_freezeout_modelH_vs_modelA.png`)

To avoid confounding freeze-out trends with inconsistent initial temperatures:
- **CEP-C ($\mu_{B,f}=406.0\text{–}534.6\text{ MeV}$, $m=17.0\to 10.15$):** Every point uses constant $T_i = 160.0\text{ MeV}$ at $\tau_i=1.0\text{ fm}$. Total Model H $R_{\rm full/eq}$ drops from $0.486 \to 0.185$ ($\tau_f = 3.88 \to 13.53\text{ fm}$), closely tracking the non-critical baseline $R_{\rm nc/eq,nc} = 0.450 \to 0.164$ as $T_f$ decreases from $127.0$ to $103.9\text{ MeV}$ at fixed $T_i$. Meanwhile, the separated Model H critical excess grows mildly from $I_{\rm crit}/I_{\rm nc} = +5.06\%$ to $+7.13\%$ ($I_{\rm crit}/I_{\rm eq,nc}$ decreases from $+2.28\%$ to $+1.17\%$), opposite in sign to $I_{\rm eq,crit}/I_{\rm eq,nc} = -2.64\%$ to $-7.13\%$. Coupled Model A stays high in its non-critical baseline ($R_{\rm nc/eq,nc}^{A1} = 0.710\text{–}0.843$, $R_{\rm full/eq}^{A1} = 0.564\text{–}0.654$; $R_{\rm full/eq}^{A8} = 0.788\text{–}0.828$).
- **CEP-B [fRG] ($\mu_{B,f}=515.7\text{–}611.4\text{ MeV}$, $m=10.5\to 7.3$):** Along high-$\mu_B$ isentropes ($m \le 8.6$), constant $T_i = 145\text{ MeV}$ exits the $T'$-expansion domain, whereas constant $T_i = 115\text{ MeV}$ starts below $T_{\rm co}$ for $m \ge 8.6$. We therefore adopt a single consistent, root-found initial prescription: **fixed initial thermal offset above the fRG crossover curve, $T_i - T_{\rm co}(\mu_i) = 20.0\text{ MeV}$ at $\tau_i = 1.0\text{ fm}$** (matching canonical CEP-B at $m=7.7$, where $T_i = 119.8\text{ MeV}$), and cross-check against two alternative consistent prescriptions: **$T_i - T_{\rm co}(\mu_i) = 15.0\text{ MeV}$** and **strictly constant Bjorken expansion factor $\tau_f/\tau_i = 2.00$** ($s_i = 2 s_f$):

| $m$ | $T_i$ [MeV] ($\Delta T_i=20$) | $\mu_{B,f}$ [MeV] | $T_f$ [MeV] | $\tau_f$ [fm] | $\xi_{\max}$ [fm] | $I_{\rm eq,crit}/I_{\rm eq,nc}$ | H: $R_{\rm full/eq}$ / $R_{\rm nc/eq,nc}$ | H: $I_{\rm crit}/I_{\rm eq,crit}$ ($\Delta T_i=20$ / $15$ / $\tau_f=2$) | H: $I_{\rm crit}/I_{\rm nc}$ ($\Delta T_i=20$) | A1: $R_{\rm full/eq}$ / $R_{\rm nc/eq,nc}$ | A8: $R_{\rm full/eq}$ |
|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---|---:|
| 10.5 | 138.5 | 515.7 | 119.8 | 2.56 | 1.43 | $+1.01\%$ | 0.528 / 0.525 | **0.840** / 1.047 / 1.524 | $+1.61\%$ | 0.568 / 0.642 | 0.729 |
| 9.5 | 133.1 | 539.4 | 116.5 | 2.48 | 1.65 | $+0.70\%$ | 0.517 / 0.515 | **0.863** / 1.060 / 1.402 | $+1.17\%$ | 0.547 / 0.625 | 0.699 |
| 8.6 | 127.3 | 564.5 | 112.8 | 2.39 | 2.04 | $+0.47\%$ | 0.508 / 0.506 | **0.853** / 1.049 / 1.287 | $+0.80\%$ | 0.530 / 0.613 | 0.670 |
| 8.2 | 124.3 | 577.2 | 110.9 | 2.34 | 2.38 | $+0.40\%$ | 0.503 / 0.502 | **0.805** / 0.997 / 1.186 | $+0.64\%$ | 0.522 / 0.613 | 0.659 |
| 7.9 | 121.7 | 587.6 | 109.2 | 2.31 | 2.75 | $+0.36\%$ | 0.500 / 0.499 | **0.738** / 0.923 / 1.073 | $+0.53\%$ | 0.517 / 0.619 | 0.654 |
| 7.7 | 119.8 | 595.1 | 108.0 | 2.28 | 3.09 | $+0.33\%$ | 0.497 / 0.496 | **0.676** / 0.854 / 0.976 | $+0.46\%$ | 0.515 / 0.631 | 0.656 |
| 7.5 | 117.8 | 603.0 | 106.7 | 2.25 | 4.09 | $+0.31\%$ | 0.494 / 0.494 | **0.603** / 0.769 / 0.864 | $+0.38\%$ | 0.514 / 0.660 | 0.669 |
| 7.3 | 115.5 | 611.4 | 105.2 | 2.23 | 6.56 | $+0.29\%$ | 0.491 / 0.490 | **0.525** / 0.675 / 0.741 | $+0.31\%$ | 0.517 / 0.740 | 0.718 |

With these consistent initial prescriptions, total ratios are smooth and nearly flat across the curve ($R_{\rm full/eq}^H = 0.528\text{–}0.491$, tracking $R_{\rm nc/eq,nc}^H = 0.525\text{–}0.490$ at $\Delta T_i=20\text{ MeV}$; $0.653\text{–}0.553$ tracking $0.645\text{–}0.553$ at fixed $\tau_f/\tau_i=2$), eliminating the artificial spread from our earlier inconsistent $T_i$ fallback. Crucially, the **separated critical ratio** $I_{\rm crit}/I_{\rm eq,crit}$ in Model H shows a robust critical-slowing-down suppression as the trajectory approaches the CEP across all three prescriptions: monotonically from $0.863$ ($m=9.5$; $0.840$ at $m=10.5$) down to $0.525$ ($m=7.3$) at $\Delta T_i=20\text{ MeV}$, from $1.060$ ($m=9.5$; $1.047$ at $m=10.5$) down to $0.675$ at $\Delta T_i=15\text{ MeV}$, and strictly monotonically across all 8 points ($1.524 \to 0.741$) at fixed $\tau_f/\tau_i=2.00$, while the critical slowing down of coupled Model A similarly widens $R_{\rm nc/eq,nc}^{A1} - R_{\rm full/eq}^{A1}$ from $0.074$ to $0.223$. Note also that on CEP-B at $\Delta T_f=6\text{ MeV}$, $I_{\rm eq,crit}/I_{\rm eq,nc}$ is $\le 1.0\%$, so the total baryon variance remains dominated by the non-critical background.

![Freeze-out curve scans for CEP-C and consistent CEP-B (full vs non-critical and separated critical ratio) plus 2204.00639 Fig. 7 benchmark](fig3_freezeout_modelH_vs_modelA.png)

### 4.5 Transport, Orientation, Mapping Sensitivity & 1+1D Radial Flow (`fig4_radial_and_sensitivity.png`)

**Transport & orientation scan (CEP-C, $y_{\max}=1$, full / non-critical / critical):**
- $D_0 = 0.15, 0.25, 0.50, 1.00, 2.00\text{ fm}$: $R_{\rm full/eq} = 0.209, 0.216, 0.230, 0.249, 0.272$ (vs $R_{\rm nc/eq,nc} = 0.186, 0.191, 0.202, 0.216, 0.234$); $I_{\rm crit}/I_{\rm nc} = +4.63\%, +5.19\%, +6.23\%, +7.46\%, +8.45\%$; coupled $Q_{\rm peak}^{\rm crit} = 0.400, 0.325, 0.250, 0.175, 0.125\text{ fm}^{-1}$.
- 3D Ising RG exponents ($z_H=3.048, x_\eta=0.068$): $R_{\rm full/eq} = 0.2297$, $I_{\rm crit}/I_{\rm nc} = +6.22\%$ ($<0.2\%$ shift vs Kawasaki).
- Critical bulk viscosity ($c_\zeta = 0, 1, 2$): $R_{\rm full/eq} = 0.2297, 0.2297, 0.2298$, $I_{\rm crit}/I_{\rm nc} = +6.21\%, +6.23\%, +6.26\%$ ($<1\%$ shift; sound decouples from the slow diffusive mode).
- Shear viscosity ($\eta/s=0.16$ vs $0.08$): $R_{\rm full/eq} = 0.234$ vs $0.230$ ($R_{\rm nc/eq,nc} = 0.205$ vs $0.202$; $I_{\rm crit}/I_{\rm nc} = +6.12\%$ vs $+6.23\%$).
- Wavevector orientation (longitudinal Bjorken redshifting): $\hat\eta$ ($R_{\rm full/eq}=0.230$, $R_{\rm nc}=0.202$, $I_{\rm crit}/I_{\rm nc}=+6.23\%$, $R(Q=0.5)=0.609$), diagonal ($0.247$, $0.221$, $+4.33\%$, $0.758$), $\perp$ ($0.258$, $0.233$, $+3.26\%$, $1.015$). Longitudinal redshifting nearly doubles the surviving positive critical excess ($+6.23\%$ vs $+3.26\%$) by shifting finite-$Q$ peak modes to smaller, slower $Q$.
- Model A ($\Gamma_0 = 0.5, 1.0, 2.0, 8.0\text{ fm}^{-1}$; $z_A=2.024$): $R_{\rm full/eq} = 0.509, 0.631, 0.724, 0.802$ vs $R_{\rm nc/eq,nc} = 0.711, 0.786, 0.819, 0.809$ ($I_{\rm crit}/I_{\rm nc} = -33.2\%, -25.2\%, -17.5\%, -7.6\%$); $z_A=2.024$ shifts $R_{\rm full/eq}$ by $-0.4\%$.

**Mapping sensitivity (CEP-C, $D_0=0.5\text{ fm}$, all stable):**
- Width $w=5\to 10\to 20$: $\xi_{\max}=4.31\to 6.38\to 9.81\text{ fm}$, $R_{\rm full/eq}^H = 0.230\to 0.294\to 0.314$ (tracking $R_{\rm nc/eq,nc}^H = 0.202\to 0.282\to 0.309$ as $\tau_f$ shortens), while $I_{\rm crit}/I_{\rm nc}$ drops $+6.23\%\to +2.26\%\to +0.83\%$ (and $I_{\rm eq,crit}/I_{\rm eq,nc}$ moves $-6.73\%\to -1.97\%\to -0.73\%$).
- Aspect ratio $\rho=0.5\to 1\to 2$: $R_{\rm full/eq}^H = 0.235\to 0.230\to 0.228$, $I_{\rm crit}/I_{\rm nc} = +7.43\%\to +6.23\%\to +6.20\%$.
- Angle $\alpha_2=0^\circ\to 90^\circ$: $R_{\rm full/eq}^H = 0.230\to 0.357$ ($R_{\rm nc}=0.202\to 0.351$); here $c_p^{\rm sing}(\tau_f)>0$ ($I_{\rm eq,crit}/I_{\rm eq,nc}=+2.16\%$) and $I_{\rm crit}/I_{\rm nc}=+3.81\%$ ($I_{\rm crit}/I_{\rm eq,crit} = +0.620$).
- Prefactor $f_\xi=0.35\to 0.50\to 0.75$: $R_{\rm nc/eq,nc}^H = 0.202$ is unchanged while $I_{\rm crit}/I_{\rm nc}$ decreases monotonically $+7.01\%\to +6.23\%\to +5.35\%$ as $\xi_{\max}=3.04\to 4.31\to 6.44\text{ fm}$ increases (genuine Kawasaki slowing down).
- Hard cap $\xi_{\rm cap}=3, 5, 10, 100\text{ fm}$: $I_{\rm crit}/I_{\rm nc} = +6.44\%, +6.23\%, +6.23\%, +6.23\%$ (exact saturation once $\xi_{\rm cap}\ge 5\text{ fm}$).

**1+1D radial-flow background (CEP-C, central Au+Au Woods–Saxon, $N_r=200$, `floor_hits=0`, $N_B$ drift $+0.065\%$ at $\tau=12\text{ fm}$ / $-14.1\%$ at $\tau=16\text{ fm}$ outflow boundary):**

| $r_i$ [fm] | $T_i$ [MeV] | $r_f$ [fm] | $\tau_f$ [fm] | $\max v_r$ | H: $R_{\rm full/eq}$ / $R_{\rm nc/eq,nc}$ | H: $I_{\rm crit}/I_{\rm nc}$ ($I_{\rm crit}/I_{\rm eq,nc}$) | A1: $R_{\rm full/eq}$ / $R_{\rm nc/eq,nc}$ |
|---:|---:|---:|---:|---:|---|---|---|
| 0.0 | 160.0 | 0.00 | 11.02 | 0.000 | 0.2296 / 0.2016 | $+6.23\%$ ($+1.26\%$) | 0.6248 / 0.7830 |
| 2.0 | 160.0 | 2.04 | 10.32 | 0.021 | 0.2293 / 0.2013 | $+6.23\%$ ($+1.25\%$) | 0.6013 / 0.7728 |
| 4.0 | 159.7 | 4.24 | 8.02 | 0.092 | 0.2299 / 0.2027 | $+5.80\%$ ($+1.17\%$) | 0.5300 / 0.7329 |
| 5.5 | 155.7 | 6.05 | 5.77 | 0.201 | 0.2503 / 0.2216 | $+5.33\%$ ($+1.18\%$) | 0.4773 / 0.6811 |

The central streamline ($r_i=0$) agrees with Bjorken $0+1$D ($R_{\rm full/eq}^H=0.2297$, $R_{\rm nc/eq,nc}^H=0.2017$, $I_{\rm crit}/I_{\rm nc}=+6.23\%$) to $0.06\%$. Because each ideal streamline is isentropic, its total comoving volume expansion $V(\tau_f)/V(\tau_i) = s(T_i)/s(T_f)$ depends on $T_i$ rather than on $\tau_f$ alone: across $r_i = 0\text{–}4.0\text{ fm}$ ($T_i = 160.0\text{–}159.7\text{ MeV}$), $V_f/V_i \approx 11.18\text{–}11.08$ stays nearly constant despite $\tau_f$ dropping from $11.02$ to $8.02\text{ fm}$, keeping Model H $R_{\rm full/eq}$ flat ($0.230$). In the corona ($r_i=5.5\text{ fm}$, where the Woods–Saxon initial temperature drops to $T_i = 155.7\text{ MeV}$, reducing $V_f/V_i$ to $9.64$ and $\tau_f$ to $5.77\text{ fm}$), the $+9.0\%$ rise in total Model H ($0.230\to 0.250$) tracks the $+9.9\%$ rise in non-critical Model H ($0.202\to 0.222$) from the lower $T_i$, while the critical excess $I_{\rm crit}/I_{\rm nc}$ decreases modestly ($+6.23\%\to +5.33\%$) and Model A1 drops in both full ($0.625\to 0.477$) and non-critical ($0.783\to 0.681$) runs from the shorter relaxation time. Checking earlier freeze-out surfaces on the same 1+1D radial streamlines confirms that crossover critical slowing down holds uniformly across the transverse profile: at $\Delta T_f = 0$ ($r_i = 0, 2, 4, 5.5\text{ fm}$), Model H gives $I_{\rm crit}/I_{\rm eq,crit} = 0.0047, 0.0047, 0.0047, 0.0056$ ($I_{\rm crit}/I_{\rm nc} = +5.62\%, +5.61\%, +5.38\%, +5.18\%$); at $\Delta T_f = 2\text{ MeV}$, $I_{\rm crit}/I_{\rm eq,crit} = 0.338, 0.336, 0.319, 0.336$. Computing the coupled unequal-time critical correlator $W_{nn}^{\rm crit}(\tau_f,\tau_{\rm peak};Q) = \sqrt{V_f V_{\rm peak}}\,C_{nn}^{\rm crit}(\tau_f,\tau_{\rm peak};Q)$ along the same four streamlines (`verify_basics.py`) confirms exact $Q=0$ volume conservation ($\sqrt{V_{\rm peak}/V_f} = 0.699\text{–}0.695$ to $<10^{-4}$) and shows that faster radial cooling in the corona ($\Delta\tau = \tau_f - \tau_{\rm peak} = 5.56 \to 2.11\text{ fm}$) reduces diffusive damping and enhances finite-$Q$ unequal-time memory: at $Q=0.25\text{ fm}^{-1}$, the $W_{nn}^{\rm crit}$ ratio rises from $0.639$ ($r_i=0$, matching Bjorken $0.635$ to $0.5\%$) to $0.651, 0.672, 0.681$ ($C_{nn}^{\rm crit}$: $0.446 \to 0.455, 0.468, 0.474$), and at $Q=1.0\text{ fm}^{-1}$ it rises from $0.122$ to $0.268$.

![Initial-condition T_i sensitivity, transport sensitivity (full vs non-critical), and 1+1D radial flow vs Bjorken 0+1D](fig4_radial_and_sensitivity.png)

---

## 5. Honest Scope, Caveats & Closest Prior Work

- **What is verified vs approximated:** Static thermodynamic derivatives (`Jet2` + analytic Schofield Jacobian), Kawasaki Taylor expansion, Onsager baryon diffusion rate $D_{\rm eff}=D_B(Q)Q^2$ ($2.9\times 10^{-16}$), Cayley-midpoint positivity/PSD, static FDT/KMS ($<10^{-12}$), Lyapunov fixed point ($2.9\times 10^{-13}$), Bjorken $Q=0$ conservation sum rules (for full, non-critical, and coupled critical correlators), Sogabe–Yin diffusive limit ($3.0\times 10^{-5}$), and uniform radial-to-Bjorken reduction are verified numerically. The dynamics remains **linearized** fluctuating Hydro+ (no nonlinear mode-coupling loops beyond Kawasaki scaling, no 3- or 4-point cumulants $\kappa_3,\kappa_4$, no 3+1D event-by-event viscous background).
- **EoS, initial-condition & model caveats:**
  1. The `2402.08636v3` $T'$-expansion is calibrated to lattice QCD up to $\mu_B/T\lesssim 3.5\text{–}4$ and is extrapolated into higher $\mu_B/T$ at CEP-A and CEP-B. On CEP-A and CEP-C, $c_p^{\rm sing}$ turns mildly negative at $\Delta T_f \ge 4\text{ MeV}$, making the freeze-out equilibrium singular contribution negative ($-4.2\%$ to $-6.7\%$).
  2. Total baryon variance ratios $R_{\rm full/eq}$ are strongly sensitive to the assumed initial temperature $T_i$ (through conserved-charge dilution of the regular background), and our coupled Model A implementation relaxes total $\delta m$ without baryon conservation, so comparing total Model H vs Model A conflates regular-fluid conservation with critical slowing down.
  3. The $1+1$D radial-flow background is ideal relativistic hydrodynamics (without Israel–Stewart/MIS viscous backreaction), uses a smooth barotropic tail below $T=80\text{ MeV}$ (open-boundary outflow past $\tau\sim 12\text{ fm}$), and omits post-freeze-out hadronic rescattering / resonance feed-down beyond the `2204.00639` Cooper–Frye kernel.
- **Comparison with prior literature:**
  - `2204.00639` (Pradeep et al.): toy $c_V(T)$ EoS, single slow mode without full $4\times 4$ $(\epsilon,n,\mathbf g)$ coupling, drops $1/\tau$ dilution and $k_\eta/\tau$ redshifting in Eq. (53), no unequal-time correlator.
  - `2111.14667` (Sogabe & Yin): analytic unequal-time retarded propagator for generic 1D diffusion, without full hydrodynamic coupling or QCD-Ising EoS.
  - `2502.11202` (MUSIC stochastic baryon diffusion) & `2205.12834`: baryon diffusion without full Model H energy-momentum-critical-mode unequal-time propagator and lattice-matched 3D Ising $g_\xi(\theta)$.
  - `2512.03614` (Tan et al., fRG): Model A relaxation estimate at $(107, 635)\text{ MeV}$ concluding mild critical slowing down at freeze-out. Our separated Model H calculation on CEP-B shows that at $\Delta T_f = 6\text{ MeV}$ the equilibrium critical excess itself is tiny ($\le 1\%$) while Model H's critical ratio $I_{\rm crit}/I_{\rm eq,crit}$ drops from $0.84\text{–}0.86$ away from the CEP monotonically to $0.53$ near the CEP (and $\le 0.01$ at crossover $\Delta T_f = 0$).
  - `2606.03703` & `2608.01957`: restate real-time unequal-time Model H evolution near the QCD CEP through freeze-out as open.

---

## 6. Reproducibility (Self-Contained Bundle, 1 CPU Core)

All code, data files (`ising_eos.py`, `tf_pdg2020.dat`), precomputed outputs (`results_pc008508.json`, `bench_2204.json`), and figures (`fig1`–`fig4`) reside in this folder:

```bash
# Fast unit, Deff, FDT/KMS, conservation, Sogabe-Yin, radial-volume & 3-CEP expm verification (~60 s, 1 core):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_basics.py

# Benchmark reproducing 2204.00639 Fig. 7 (~25 s, 1 core):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 bench_2204.py

# Full production run + initial-condition & unequal-time scans + consistent freeze-out scans + convergence (~14.3 min, 1 core, RAM < 4 GB):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_pc008508.py

# Regenerate all 4 figures (~2 s):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 make_figures.py
```

Production run metadata: `wall_time_s = 858.88 s` on 1 CPU core (`hbarc = 197.3269804 MeV fm`, `n_steps_main = 800`, `N_Q_main = 321`, `Q_max_main = 8.0 fm^-1`, `r_max_spatial_fm = 16.0 fm`).

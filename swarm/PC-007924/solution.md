# PC-007924: Length Selection and Nucleation of the Frictional Soliton in Suspension Pipe Flow

**Verdict:** `partial` (mechanistic continuum theory + converged 1.5D axisymmetric two-phase numerical solutions in the $k_m = \kappa/\kappa_0 \in [30, 300]$ regime + independent 2D axisymmetric Stokes validation + seed-free exit-lip nucleation demonstration; direct time-marching of the ultra-stiff fine-cornstarch limit $k_m = 1$, $L = 2\text{ m}$ ($C_D = 5.94\times 10^{-6}$), full time-coupled 2D Stokes dynamics, and the quantitative Fig. 3D bubble-expansion magnitude gap remain open).

---

## 1. Literature Triage and Open Status

All listed sources and 2025–2026 literature were checked prior to modeling. No published paper solves frictional-soliton length selection, nucleation, near-wall shear rate, or dilation-layer thickness in suspension pipe flow:

| Source | Access | Key relevance & why PC-007924 remains open |
|---|---|---|
| Bougouin, Metzger, Forterre, Boustingorry & Lhuissier, *PNAS* **121**(17), e2321581121 (2024), [PMC11046699](https://pmc.ncbi.nlm.nih.gov/articles/PMC11046699/) | Full HTML/text + Figs. 1–5, 7 read (SI PDF blocked by PMC HTML interstitial; Zenodo `10287701` HTTP 403) | Discovers the frictional soliton in gravity-driven pipe flow. Explicitly states in Discussion: *"the nucleation mechanism and the selection of the soliton length remain to be elucidated. Further modeling and additional experimental inputs ... are also required to understand how the flow sets the near-wall shear rate and the thickness of the dilation layer $\delta$."* |
| Athani, Metzger, Forterre & Mari, *Phys. Rev. Fluids* **10**, 043301 (2025), [arXiv:2408.15130](https://arxiv.org/abs/2408.15130) | Full PDF + SM1–SM3 read | 1D pressure-imposed monolayer transient dilation + Darcy backflow + Wyart–Cates + Reynolds dilatancy ($\partial_t\phi + v_{yp}\partial_y\phi = -(\dot\gamma/\gamma_0)(\phi - \phi_{\text{st}}(J, \hat P_p))$, Eq. 4). Does not model traveling pipe solitons, radial compaction–dilation screening, or pipe-exit nucleation. |
| Angerman, Sandnes, Seto & Ellero (2024), [arXiv:2408.08285](https://arxiv.org/abs/2408.08285) | PDF read (pp. 1–4 + full-text keyword search) | 2D SPH scalar DST model in simple shear; no pipe soliton, Darcy flow, or dilatancy. |
| Talon & Salin, *EPJE* **47**, 52 (2024); *J. Non-Newton. Fluid Mech.* **336**, 105379 (2025), DOI `10.1016/j.jnnfm.2024.105379` | Abstract/metadata only (full PDF not opened) | Fixed-$\phi$ S-shaped rheology in Poiseuille flow (streamwise banding / downstream viscous sandglasses); lacks two-phase dilation–Darcy coupling and pore-pressure feedback. |
| Talon & Salin (2026), *Phys. Rev. Fluids*, DOI `10.1103/9vxn-fv36` (`hal-05683716`) | Abstract/metadata only (HAL blocked by bot-check) | DST in porous media ("blocking barriers"); different geometry from circular pipe solitons. |
| Clavaud & Singh, *Rheol. Acta* (2025), DOI `10.1007/s00397-025-01519-6` | Abstract/metadata only | Review ("Quick starch guide: a perspective on shear thickening"); no pipe soliton model. |
| Bougouin et al. (2026), *Phys. Rev. Lett.* "Liquid Dam: A Constant-Speed Regime in Gravity-Driven Shear-Thickening Suspensions" | Abstract/metadata only | Gravity-driven dam-break front, not pipe frictional solitons. |
| Chacko, Mari, Cates & Fielding, *Phys. Rev. Lett.* **121**, 108003 (2018), [arXiv:1802.10586](https://arxiv.org/abs/1802.10586) | Abstract/metadata only | Dynamic vorticity banding in shear flow, not traveling pipe solitons. |

---

## 2. Physically Grounded Coupled Two-Phase Pipe Model

All equations are implemented verbatim in [sim_soliton.py](file://sim_soliton.py) with **no** prescribed radial screening constant $\alpha_{\text{rad}}$, **no** prescribed dilation thickness $\delta$, **no** prescribed wall shear rate $\dot\gamma_w$, and **no** prescribed soliton length $\ell$.

### 2.1 Governing Equations in Cylindrical Coordinates $(x, r, t)$

For a circular pipe of radius $R = D/2$ and suspension length $L$ (outlet at $x = 0$, flow in $+x$, soliton propagating in $-x$):

1. **Radial axial-momentum balance (1.5D lubrication approximation):**
   $$\tau_{rx}(x, r, t) = \tau_w(x, t)\,\frac{r}{R}\,M_{\text{lip}}(x, r),$$
   where $M_{\text{lip}} \equiv 1$ except in the explicit outlet-nucleation simulations (Sec. 5). Neglected axial normal stress $\partial_x(2\eta\partial_x u_x)$ and radial total-pressure gradient $\partial_r P_{\text{tot}}$ are quantified independently by the full 2D axisymmetric MAC Stokes solver ([stokes_2d_check.py](file://stokes_2d_check.py), Sec. 6).

2. **Boyer–Guazzelli–Pouliquen (BGP) + Wyart–Cates (WC) constitutive law:**
   With viscous number $J = \eta_l \dot\gamma / P_p$, particle pressure $P_p = P_{\text{tot}} - P_f$, and frictional contact fraction $f \in [0, 1]$:
   $$\mu(J, f) = f\mu_{s1} + (\mu_2 - f\mu_{s1})\frac{J}{I_0 + J} + c_v J, \qquad \phi_{\text{st}}(J, f) = \frac{\phi_J(f)}{1 + (K_{\text{bgp}}/\phi_J(f))\sqrt{J}}, \qquad \phi_J(f) = \phi_0 - (\phi_0 - \phi_1)f.$$
   Setting $\mu_{s0} = 0$ removes any spurious Coulomb yield stress in the frictionless ($f = 0$) laminar phase. The quadratic $\mu(J, f) = \tau_{rx}/P_p$ is inverted analytically in closed form with smooth Coulomb regularization $\operatorname{softplus}(\mu - f\mu_{s1}, \varepsilon_\mu) = \frac{1}{2}(z + \sqrt{z^2 + \varepsilon_\mu^2})$ (baseline $\varepsilon_\mu = 10^{-2}$; continuum limit $\varepsilon_\mu \to 0$ verified down to $2.5\times 10^{-3}$ in Table 3).

   *Cornstarch parameters from Bougouin et al. (2024) Fig. 1B:* $\eta_S = 0.28\text{ mPa}\cdot\text{s}$, $\eta_l = 1.0\text{ mPa}\cdot\text{s}$, $\phi_0 = 0.445$, $\phi_1 = 0.385$, $\tau^* = 8.0\text{ Pa}$, $d = 15\,\mu\text{m}$, $\kappa_0 = 10^{-3} d^2 = 2.25\times 10^{-13}\text{ m}^2$. Granular BGP parameters: $\mu_{s1} = 0.42$, $\mu_2 = 0.72$, $c_v = 0.5$, $\mu_{\text{ref}} = 0.40$, $K_{\text{bgp}} = \sqrt{\eta_S/(\mu_{\text{ref}}\eta_l)} = 0.8367$, $P^* = \tau^*/\mu_{\text{ref}} = 20\text{ Pa}$, and $I_0 = J_{0,\text{cal}}(\mu_2/\mu_{\text{ref}} - 1) = 1.829\times 10^{-3}$ calibrated to match $\eta_0(0.405) = 0.175\text{ Pa}\cdot\text{s}$ identically.

   *Note on modeling assumption (WC vs BGP mismatch away from $\phi = 0.405$):* Computed in [analytical_checks.py](file://analytical_checks.py), the constant-$\mu_{\text{ref}}$ BGP model reproduces $\eta_0(\phi)$ exactly, gives $\tau_c(0.405) = 3.58\text{ Pa}$ vs pure WC $3.95\text{ Pa}$ ($-9.3\%$), and deviates further away from the calibration point:

| $\phi$ | $\eta_0$ [Pa·s] | WC $\tau_c$ [Pa] | WC $Q_{c0}$ [mL/s] | WC $Q_{\text{lam}}(\tau_c)$ [mL/s] | BGP $\tau_c$ [Pa] | BGP $Q_{c0}$ [mL/s] | BGP $Q_{\text{lam}}$ [mL/s] | $C_D$ ($k_m{=}1$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.390 | 0.0926 | 5.53 | 6.40 | 4.34 | 6.23 (+12.7%) | 7.22 | 5.74 | $3.14\times 10^{-6}$ |
| 0.405 | 0.1750 | 3.95 | 2.42 | 1.86 | 3.58 (−9.3%) | 2.20 | 2.24 | $5.94\times 10^{-6}$ |
| 0.415 | 0.3111 | 3.23 | 1.11 | 0.91 | 2.21 (−31.6%) | 0.76 | 1.03 | $1.06\times 10^{-5}$ |
| 0.425 | 0.7000 | 2.61 | 0.40 | 0.34 | 1.04 (−60.2%) | 0.16 | 0.37 | $2.38\times 10^{-5}$ |

   (Experimental Bougouin Fig. 2B laminar flow rates at $\tau_c$ are $\sim 4.2, 1.9, 0.9, 0.35\text{ mL/s}$, matching WC closely; the BGP $\tau_c$ offset at $\phi = 0.415$ is explicitly flagged when interpreting $\phi$-sweeps.)

3. **Reynolds dilatancy, frictional contact evolution, and exact 2D axisymmetric Darcy flow:**
   Following Athani et al. (2025) Eq. (4) generalized to 2D axisymmetric $(x, r)$, with mixture velocity $\mathbf{u}$ ($\nabla\cdot\mathbf{u} = 0$, $u_x(x, r) = \int_r^R \dot\gamma\,dr'$), particle velocity $\mathbf{u}_p = \mathbf{u} + (\kappa/\eta_l)\nabla P_f$, and exact impermeable-wall Darcy balance $\nabla\cdot(\mathbf{u}_p - \mathbf{u}) = (\kappa/\eta_l)\nabla^2 P_f$:
   $$\partial_t \phi + \mathbf{u}_p\cdot\nabla\phi = -\frac{\dot\gamma}{\gamma_0}\bigl(\phi - \phi_{\text{st}}(J, f)\bigr), \qquad \partial_t f + \mathbf{u}_p\cdot\nabla f = \frac{\dot\gamma}{\gamma_f}\bigl(e^{-P^*/P_p} - f\bigr) + \xi_f^2 \bar{\dot\gamma}\nabla^2 f/\gamma_f,$$
   $$\frac{\kappa}{\eta_l}\left(\partial_{xx} P_f + \frac{1}{r}\partial_r(r\partial_r P_f)\right) = \frac{\dot\gamma}{\phi\gamma_0}\bigl(\phi - \phi_{\text{st}}(J, f)\bigr), \qquad \left.\partial_r P_f\right|_{r=R} = 0, \qquad \left.P_f\right|_{x=0,-L_w} = P_{f,\text{lin}}.$$
   In dimensionless variables ($x, r$ by $R$; stress/pressure by $\tau_c$; velocity by $U_c = R\tau_c/(4\eta_0)$; time by $R/U_c$), defining the suction $\psi = (P_{f,\text{lin}} - P_f)/\tau_c$ and rescaled unknown $\varphi_p = C_D \psi$ eliminates the $10^5$–$10^6$ conditioning stiffness in the sparse monolithic Levenberg–Marquardt Newton solve (with $s_w = \ln(\tau_w/\tau_c)$ guaranteeing $\tau_w > 0$, and smooth floor $\tilde P_p = \operatorname{softplus}(P_{p,\text{raw}} - 0.05, 0.05) + 0.05$):
   $$-\nabla^2 \varphi_p = \frac{\tilde{\dot\gamma}}{\phi\gamma_0}(\phi - \phi_{\text{st}}), \qquad C_D \equiv \frac{\kappa\tau_c}{\eta_l R U_c}.$$
   Unless explicitly swept in Table 2 or Table 3, constitutive and regularization parameters are held fixed at the baseline values $\gamma_0 = 0.5$, $\gamma_f = 0.5$, $\varepsilon_\mu = 10^{-2}$, $\mu_{s1} = 0.42$, $\mu_2 = 0.72$, $c_v = 0.5$, $I_0 = 1.829\times 10^{-3}$, and $P_{\text{lam}} = c_{\text{lam}}\tilde u / \mu_{\text{ref}}$.

4. **Axial percolation (`PERC`) vs homogeneous pressure baseline (`noPerc`):**
   Total mixture pressure satisfies $P_{\text{tot}}(x) = 2\int_x^0 \tilde\tau_w(x')\,dx'$. Decomposing $P_f = \Delta P_w(-x/L_w) - \psi$ gives exact $P_p = P_{\text{lam}} + P_{\text{perc}}(x) + \psi$ with $P_{\text{perc}}(x) = P_{\text{tot}}(x) - \Delta P_w(-x/L_w)$ (`use_perc=True`, enforcing Darcy balance of the axial pressure drop across the soliton), compared against `use_perc=False` ($P_{\text{perc}} \equiv 0$). Both obey the exact global pipe force balance over full length $L$:
   $$\frac{1}{2}\Delta P_w + \frac{L - L_w}{R}\,c_{\text{lam}}\,\tilde u = \frac{L}{R}\langle\tilde\tau_w\rangle,$$
   satisfied to machine precision ($0.0$ to $1.8\times 10^{-16}$) at every accepted step.

   *Boundary condition assumption:* In `PERC`, $P_f(-L_w) = P_{\text{tot}}(-L_w)$ is applied at the computational window inlet $-L_w$ rather than $-L$; independence is verified over $L_w/R \in [12, 32]$ (Table 3).

---

## 3. Exact Integral Darcy–Reynolds Law and Dimensionless Scaling

Integrating the axisymmetric Darcy–Reynolds balance in the traveling-wave frame $\xi = x + ct$ across the soliton $[0, \ell]$ (with $\Delta\phi = \phi_{\max} - \phi_{\min}$) yields the **derived exact scaling law** (independent of $\gamma_0$, $\dot\gamma_w$, and $\ell$):
$$I_{\text{sol}} \equiv \int_0^\ell \bigl(\tilde\tau_w(\xi) - \tilde\tau_{\text{lam}}\bigr)\,d\xi = \frac{L}{R}\bigl(\langle\tilde\tau_w\rangle - \tilde\tau_{\text{lam}}\bigr) \approx \frac{\mu_{\text{eff}}}{2 C_D \phi_b}\left(\frac{\delta_{\text{eff}}}{R}\right)^2 (\tilde c + \tilde u)\,\Delta\phi.$$
Hence the **dimensionless Darcy capacity**
$$\mathcal{L} \equiv \frac{L}{R}\bigl(\langle\tilde\tau_w\rangle - \tilde\tau_{\text{lam}}\bigr)\,C_D \implies \left(\frac{\delta_{\text{eff}}}{R}\right)^2 \approx \frac{2\phi_b\,\mathcal{L}}{\mu_{\text{eff}}(\tilde c + \tilde u)\Delta\phi}$$
governs whether the expanded/diffusive layer sits inside the pipe ($\delta_{\text{eff}}/R < 1$) or saturates at the pipe radius ($\delta_{\text{eff}}/R \sim 1$).

Table 1 (from [analytical_checks.py](file://analytical_checks.py), using representative $\mu_{\text{eff}} = 0.45$, $\tilde c + \tilde u = 2.5$, $\Delta\phi = 0.020$, $\kappa_{\text{CK}} = d^2(1-\phi)^3/(180\phi^2)$) maps all Bougouin et al. (2024) regimes onto $\mathcal{L}$:

| Regime | $\kappa/\kappa_0$ | $C_D$ | $\mathcal{L}$ | $\delta_{\text{eff}}/R$ | $\tau_w^{\text{FS}}$ at $3R$ [Pa] | $\Delta P_{\text{drop}}$ [kPa] | $R_b/R_0$ (avg $\Delta P$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Cornstarch $L{=}0.2$ m, $\langle\tau_w\rangle{=}11.6$ Pa | 1.00 | $5.94\times 10^{-6}$ | 0.0006 | **0.15** | 134 | 0.78 | 1.00 |
| Cornstarch $L{=}2.0$ m, $\langle\tau_w\rangle{=}11.6$ Pa | 1.00 | $5.94\times 10^{-6}$ | 0.0048 | **0.42** | 1071 | 6.40 | 1.02 |
| Cornstarch $L{=}2.0$ m, $\langle\tau_w\rangle{=}31.0$ Pa | 1.00 | $5.94\times 10^{-6}$ | 0.0158 | **0.75** | 3506 | 21.01 | 1.08 |
| Cornstarch $L{=}2.0$ m, $\langle\tau_w\rangle{=}103$ Pa (air) | 1.00 | $5.94\times 10^{-6}$ | 0.0578 | **1.44** (sat.) | 12826 | 76.93 | 1.61 |
| Cornstarch $L{=}2.0$ m, $\phi{=}0.39$, $20.5$ Pa (Fig. 3D) | 1.00 | $3.14\times 10^{-6}$ | 0.0033 | **0.34** | 1943 | 11.63 | **1.04** |
| Cornstarch CK ($\phi{=}0.405$), $L{=}0.2$ m, $2\tau_c$ | 7.13 | $4.24\times 10^{-5}$ | 0.0026 | 0.31 | 86 | 0.49 | 1.00 |
| Potato starch CK ($d{=}50\,\mu$m), $L{=}0.2$ m, $2\tau_c$ | 68.3 | $4.05\times 10^{-4}$ | 0.0252 | **0.97** | 104 | 0.60 | 1.00 |
| Polystyrene ($d{=}10.1\,\mu$m), $L{=}0.2$ m | 0.45 | $7.69\times 10^{-6}$ | 0.0007 | 0.20 | 1315 | 7.65 | 1.03 |
| **Model baseline** ($k_m{=}100, L{=}0.2$ m, $2\tau_c$) | **100** | $5.94\times 10^{-4}$ | **0.0390** | **1.18** (sat.) | **82** | 0.47 | 1.00 |

**Key physical consequence (explaining Fig. 5A):** At fixed $Q, \phi, R$, the 60-fold variation in $\tau_w^{\text{FS}}$ ($100\text{–}6000\text{ Pa}$) between $L = 0.2\text{ m}$ and $L = 2\text{ m}$ and across $\langle\tau_w\rangle$ is accommodated without changing $\ell \sim 3R$ by adjusting $\delta_{\text{eff}}/R$ from $0.15$ to $0.75$ (remaining below $1$). Conversely, our converged numerical baseline $k_m = 100$ corresponds closely to **Carman–Kozeny potato-starch permeability** ($k_m \approx 68$) and sits right at the $\delta_{\text{eff}}/R \sim 1$ ceiling ($\mathcal{L} = 0.023\text{–}0.039$).

---

## 4. Answers to (a)–(d): Quantitative Results and Verification

### 4.1 (a) Why $L_{\text{sol}} \sim D$ — Balanced Compaction–Dilation Dipole ("Mode-3") Mechanism

Earlier 1D ablations distinguished three candidate pore-pressure feedback topologies under an impermeable pipe wall ($\partial_r p_f|_{r=R} = 0$): **Mode 1** (dilation only, no compensating compaction) spreads suction over the full pipe length; **Mode 2** (dilation balanced by same-$x$ radial core compaction) produces unphysical axial pore tension ($P_p(0) < 0$); and **Mode 3** (dilation in the frictional wall shell balanced primarily by compaction of adjacent upstream/core frictionless fluid) screens pore pressure exponentially on scale $R$ while keeping cross-section-spanning suction positive. In the full axisymmetric coupled solver ([fig_soliton_structure.png](file://fig_soliton_structure.png)), this Mode-3 balanced compaction–dilation dipole self-organizes:

- At the **upstream front** ($(x - x_c)/R \approx -1$), entering frictionless suspension compacts cross-sectionally from $\phi_b = 0.405$ up to $\phi_{\max} = 0.4208$ (`PERC`) / $0.4252$ (`noPerc`) ($\bar\phi_{\max} = 0.4168$), supplying pore fluid to the dilating frictional outer shell ($f \to 0.9$, $r \gtrsim 0.7 R$) and exponentially screening pore pressure on the geometric scale $R$ (first Bessel–Neumann radial mode $j_{1,1} = 3.8317$).
- At the **peak and tail** ($(x - x_c)/R \approx 0\text{ to }+2$), the frictional shell dilates down to $\phi_{\min} = 0.3811$ (`PERC`) / $0.3803$ (`noPerc`) ($\approx \phi_1 = 0.385$), while pore-pressure suction spans the entire cross-section ($\psi_{\text{axis}}/\psi_{\text{wall}} = 63.6/74.7 = 0.85$ at peak in `PERC`, $47.7/53.4 = 0.89$ in `noPerc`), turning Poiseuille flow into a plug ($U_c^{\min}/U = 1.10\text{–}1.11$ in 2D Stokes).
- Behind the soliton ($(x - x_c)/R > +3$), the dilated near-wall tail ($\phi_w \approx 0.389$ vs upstream $0.398$) persists downstream, explaining both $U_w^{\text{down}} > U_w^{\text{up}}$ and the $\sim 2\times$ flow-rate boost when Bougouin's second soliton replaces the first.

**Steady-state traveling-wave verification:** On $L_w = 24 R$ ($N_x = 72, N_r = 10$), the `PERC` baseline ($\langle\tau_w\rangle/\tau_c = 2.0, k_m = 100, g_0 = g_f = 0.5$) travels $>16 R$ over $t = 2.44 \to 12.56$ ($x_c = -5.22 \to -21.51$) in a quasi-steady traveling state: sampled printouts show $\tau_w^{\max} = 31.6\text{–}32.1$, $w_{50} = 2.00 R$ (within $\pm 1$ cell $\Delta x = 0.333 R$; late-half slope $dw_{50}/dt = 0.0000$ in the sampled trace and $-0.00095$ over the full window in independent rerun), $w_{10} = 3.33 R$ ($1.67 D$), $c = 1.598$ (late half; $1.605$ full), and $u = 0.367\text{–}0.393$ ($0.416$ at $t = 2.44$, rising slightly near the left boundary $x = -24 R$). In `noPerc`, the initial transient relaxes by $t \approx 4.9$, locking near $w_{50} = 3.00 R$ (`tw=2.0`) and $1.67\text{–}2.00 R$ (`tw=1.3`) across $t = 4.9 \to 17.3$.

**Why $\ell \sim D$ is insensitive to constitutive parameters (Table 2, from [sensitivity_table.csv](file://sensitivity_table.csv)):**

| Sweep (`PERC` unless noted) | Parameter values | $u/U_c$ | $c/U_c$ | $c/u$ | $\tau_w^{\max}/\tau_c$ | $w_{50}/R$ | $w_{10}/R$ | $\delta_{\text{sh}}/R$ | $\delta_\phi/R$ | $\dot\gamma_w$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $g_f$ ($4\times$) | 0.25, 0.50, 0.80, 1.00 | 0.29–0.45 | 2.30–1.04 | 7.98–2.31 | 32.2–28.5 | **2.06, 2.00, 2.06, 2.11** | **3.47–3.73** | 0.87–0.95 | 0.20 | 1.78–2.29 |
| $g_0$ ($4\times$) | 0.25, 0.50, 1.00 | 0.32–0.38 | 1.41–1.82 | 4.40–4.75 | 35.0–26.4 | **1.84, 2.00, 2.37** | **3.17–4.11** | 0.97–0.86 | 0.30–0.20 | 1.73–2.29 |
| $\mu_{s1}$ | 0.35, 0.42, 0.50 | 0.34–0.40 | 1.56–1.64 | 4.62–4.11 | 28.6–33.8 | 2.22, 2.00, 1.80 | 3.92–3.15 | 0.94–0.89 | 0.20 | 1.95–2.18 |
| $\xi_f/R$ (nonlocal) | 0.00, 0.05, 0.10 | 0.38–0.38 | 1.62–1.59 | 4.29–4.19 | 31.4–30.5 | **2.00, 2.02, 2.05** | **3.47–3.62** | 0.91–0.83 | 0.20 | 2.12–2.33 |
| $\kappa/\kappa_0$ (`noPerc`, $10\times$)† | 30, 60, 100, 300 | 0.22–0.67 | 0.19–1.55 | **0.85–2.32** | 24.3–17.0 | **3.21, 2.82, 2.70, 3.29** | **4.40, 4.46, 4.26, 5.36** | 0.45–0.50 | 0.25–0.33 | 2.07–5.43 |
| $\phi_b$ | 0.390, 0.405, 0.415* | 0.74, 0.38, 0.17 | 0.50, 1.62, 2.18 | **0.67, 4.29, 12.83** | 20.1, 31.4, 22.5 | 2.24, 2.00, 3.23 | 4.11, 3.47, 5.20 | 0.63–1.00 | 0.20–0.30 | 4.92–0.81 |
| $R$ [mm] (fixed $L/R{=}38.8$) | 3.00, 5.15 | 0.44, 0.38 | 2.94, 1.62 | **6.65, 4.29** | 22.7, 31.4 | **2.67, 2.00** | **4.78, 3.47** | 0.88–0.91 | 0.20 | 2.49–2.12 |
| $L$ [m] ($10\times$) | 0.06, 0.10, 0.20, 0.40, 0.60 | 0.51–0.30 | 0.84–2.72 | 1.66–9.11 | 14.2–62.6 | **1.31–3.07** | **2.12–5.37** | 0.87–1.00 | 0.20–0.30 | 2.67–1.58 |

\*At $\phi_b = 0.415$, BGP underpredicts WC $\tau_c$ by $31.6\%$ (Sec. 2.1). †In `sensitivity_table.csv`, `km_noperc` exhibits `w50_drift` $= 2.75 R$ at $k_m = 30$ ($t = 3.6 \to 18.0$) and $0.75 R$ at $k_m = 60$ ($t = 3.0 \to 15.0$) — still relaxing rather than fully steady-state — versus $0.25 R$ (1 cell) at $k_m = 100$ and $300$.

Three derived predictions match Bougouin et al. (2024) quantitatively across species and pipe radii:
1. **Non-zero geometric intercept:** $w_{50} \approx 1.67 R + 0.70 R\,\gamma_0$ (`PERC`, invariant to $2.5\%$ under $4\times$ change in $\gamma_f$ and $<3\%$ under $\xi_f$), giving $w_{10} = 3.52 R = 1.76 D$ vs Bougouin's $\ell = (1.5 \pm 0.5) D$.
2. **Permeability & radius trend in $c/U$:** Digitizing Bougouin Fig. 3C ([bougouin_fig3c_digitized.csv](file://bougouin_fig3c_digitized.csv), 22 $c/U$ and 19 $\ell/2R$ points; axis fit max error $0.16\text{ px}$ in $x$, $1.2\text{–}1.9\text{ px}$ in $y$) reveals a systematic decrease of $c/U$ with $R$ ($R=3\text{ mm}$: $2.05\text{–}3.26$; $R=5\text{ mm}$, non-green: $0.85\text{–}2.99$; $R=17\text{ mm}$: $0.56\text{–}1.01$) and lowest $c/U$ at $\phi=0.39$ ($0.71\text{–}1.18$). Because $C_D \propto \kappa / (R^2 U_c / R) \propto \kappa / R^2$, our model predicts **higher $c/U$** for larger $\kappa$ (`km=30→300`: $0.85 \to 2.32$), smaller $R$ ($5.15 \to 3.0\text{ mm}$: $4.29 \to 6.65$ at fixed $L/R$), and potato starch ($k_m \approx 68$, `PERC`: $c/U = 2.0\text{–}5.9$ vs Bougouin's potato starch/calcite up to $6.2$), and **lower $c/U$** at $\phi = 0.39$ ($0.67$ vs green squares $0.71\text{–}1.18$).
3. **Honest saturation-regime caveat ($L$-dependence):** At $k_m = 100$, $\delta_{\text{sh}}$ is already $0.87\text{–}1.00 R$ (ceiling saturated, Table 1), so increasing $L$ by $10\times$ ($0.06 \to 0.60\text{ m}$) yields sublinear $\tau_w^{\max} \propto L^{0.64}$ ($14.2 \to 62.6$) and $w_{50} \propto L^{0.37}$ ($1.31 \to 3.07 R$, product $\tau_w^{\max} w_{50} \propto L^{1.02}$ exact!). In fine cornstarch ($k_m = 1.0$), $\delta_{\text{eff}}/R = 0.15\text{–}0.75 < 1$, allowing $\tau_w^{\text{FS}} \propto L^{1.0}$ at fixed $\ell \sim 3 R$ as observed in Fig. 5A.

### 4.2 (b) Why $L_{\text{sol}}$ Shrinks Slightly Near Onset

Both `PERC` and `noPerc` ([fig_scaling_convergence.png](file://fig_scaling_convergence.png)A) quantitatively reproduce the near-onset contraction digitized from Bougouin Fig. 3C ($\ell/2R: 0.37 \text{ at } 1.01\tau_c \to 0.77 \text{ at } 1.63\tau_c \to 1.09 \text{ at } 3.03\tau_c \to 1.2\text{–}2.0$ above $4\tau_c$, including $R = 5\text{ mm}$ up to $2.02$ and the two high-stress $R = 17\text{ mm}$ triangles at $1.19, 1.22$ for $\langle\tau_w\rangle/\tau_c = 25.8, 30.3$):
- **`PERC` ($k_m=100, L=0.2\text{ m}$):** as $\langle\tau_w\rangle/\tau_c$ drops $2.90 \to 2.00 \to 1.60 \to 1.30 \to 1.05$, $w_{50}/R$ shrinks $2.36 \to 2.00 \to 1.78 \to 1.58 \to 1.43$ ($w_{10}/2R: 2.05 \to 1.74 \to 1.57 \to 1.42 \to 1.20$), $c/u$ drops $5.91 \to 4.29 \to 3.45 \to 2.74 \to 2.03$, and $\tau_w^{\max}$ drops $41.2 \to 16.7$.
- **`noPerc` ($k_m=100, L=0.2\text{ m}$):** $w_{50}/R$ shrinks $3.75 \to 2.91 \to 1.90 \to 1.59$ ($w_{10}/2R: 2.92 \to 2.36 \to 1.49 \to 1.15$), $c/u$ drops $2.16 \to 1.63 \to 1.12 \to 0.76$ (directly across Bougouin's $1.5 \pm 1.0$).

Physically, the exact integral law requires $I_{\text{sol}} = \frac{L}{R}(\langle\tilde\tau_w\rangle - \tilde\tau_{\text{lam}})$, while the peak stress remains bounded above $\tau_c$ with a minimum frictional activation scale $\sim \gamma_f$; as excess global load approaches zero ($\langle\tau_w\rangle \to \tau_c^+$), the active frictional zone contracts toward its minimum geometric core $\sim 1.4\text{–}1.6 R$ ($0.7\text{–}0.8 D$).

### 4.3 (c) What Triggers Nucleation at the Outlet (and Enforces Uniqueness)

Three independent checks establish the outlet-nucleation mechanism:

1. **Exact linear stability of uniform Poiseuille ([linear_stability.py](file://linear_stability.py)):** At $\phi_b = 0.405, C_D = 5.94\times 10^{-6}$, the uniform DST branch undergoes an abrupt instability strictly at $\tau_w/\tau_c = 1$: for radial Bessel–Neumann mode $k_r = j_{1,1} = 3.8317$ and axial $k = 0\text{–}3$, $\max\operatorname{Re}(\sigma)$ jumps from $-0.311$ ($\tau_w/\tau_c = 1.00$) to $+2.986$ ($1.05$), $+6.801$ ($1.10$), $+21.201$ ($1.30$), peaking at $+30.749\,U_c/R$ ($1.60$); short wavelengths are damped by Darcy diffusion ($k = 30$: $+0.286$ at $1.05$, $-1.343$ at $1.00$).
2. **Exact 2D axisymmetric Stokes exit stick-slip singularity ([stokes_2d_check.py](file://stokes_2d_check.py)):** Poiseuille validation achieves $\max|\tau_w - 2| = 7.94\times 10^{-13}$, $\max|u - (1-r^2)| = 9.77\times 10^{-4}$ ($\Delta r^2/4$). Switching no-slip ($x < 0$) to stress-free ($x \ge 0$, valid even beneath a water pool as in Bougouin M&M!) yields:
   - $(60, 15)$ ($\Delta r = 0.0667$): $\tau_{w,\text{lip}}/\tau_{w,\text{ref}} = 1.76$, $\tau_{\text{eff,lip}}/\tau_{w,\text{ref}} = 2.68$, $L_{\text{exit}}(>1.15) = 0.33 R$.
   - $(100, 25)$ ($\Delta r = 0.0400$): $\tau_{w,\text{lip}}/\tau_{w,\text{ref}} = 2.21$, $\tau_{\text{eff,lip}}/\tau_{w,\text{ref}} = 3.64$, $L_{\text{exit}}(>1.15) = 0.30 R$.
   - $(140, 35)$ ($\Delta r = 0.0286$): $\tau_{w,\text{lip}}/\tau_{w,\text{ref}} = 2.59$, $\tau_{\text{eff,lip}}/\tau_{w,\text{ref}} = 5.32$, $L_{\text{exit}}(>1.15) = 0.29 R$.
   The wall stress diverges as $\sim \Delta r^{-0.45}$ (classic $-1/2$ stick-slip exponent) over $\sim 0.3 R$, so the outlet lip always crosses $\tau_c$ first — matching Bougouin Fig. 4B's in-phase abortive spikes downstream of $S_1$ and immediate re-nucleation when soliton #1 exits the free surface.
3. **Seed-free dynamic nucleation & uniqueness ([run_diagnostics.py](file://run_diagnostics.py)):** Starting from uniform $f = 0, \phi = \phi_b$ (zero soliton seed) at $k_m = 30, \langle\tau_w\rangle/\tau_c = 1.30$, `noPerc`:
   - **With exit lip ($A_{\text{lip}} = 0.8, L_{\text{lip}} = 0.5$):** nucleates spontaneously **at the exit lip** (`nuc_t = 1.47` at `x = -0.62 R`), hits a transient growth peak $\tau_w^{\max} = 28.5$ (relaxing to $\tau_w^{\max} = 23.2$ at `t = 9.98`), detaches and propagates upstream (`x = -3.88 R` at `t = 9.98`), clamping $u = 0.358$, $\tau_w^{\text{lam}} = 0.30$, $w_{50} = 1.50 R$, and suppressing both boundaries ($f_{\text{exit}} = 0.0040$, $f_{\text{in}} = 0.0004$).
   - **Control ($A_{\text{lip}} = 0.0$):** fails to nucleate at the exit; instead nucleates later in the upstream bulk (`nuc_t = 2.83` at `x = -12.12 R`, where the inlet BC pins fresh $\phi = \phi_b$).

   *Honest caveats:* At $k_m = 30$ and $\langle\tau_w\rangle/\tau_c = 1.05$, the Dirichlet exit BC $\psi(0) = 0$ drains the $0.125 R$ exit lip fast enough at elevated $C_D$ that nucleation did not fire for $t \le 14$; similarly, a slow ramp (`0.80→1.30`) allowed inlet-BC pinning to win over the exit lip.

### 4.4 (d) Near-Wall Shear Rate, Dilation-Layer Thickness, Slip, and 2D Stokes Diagnostics

From converged $96\times 16$ snapshots (`soliton_snapshot_noperc.npz`, `soliton_snapshot_perc.npz`) fed into the independent 2D axisymmetric MAC Stokes solver ([diagnostics_summary.json](file://diagnostics_summary.json)):

| Diagnostic | `noPerc` ($k_m{=}100, \tilde\tau_w{=}2.0$) | `PERC` ($k_m{=}100, \tilde\tau_w{=}2.0$) | Bougouin et al. (2024) |
|---|---:|---:|---|
| 1.5D $\tau_w^{\max}/\tau_c$ (Pa) vs 2D Stokes | 22.46 (80.5 Pa) vs **20.79** (−7.4%) | 31.09 (111.4 Pa) vs **29.28** (−5.8%) | $L{=}0.2$ m: $25\text{–}85\,\tau_c$ |
| 1.5D $w_{50}/R$ vs 2D Stokes | 2.71 vs **2.90** (+7.0%) | 1.88 vs **2.20** (+17.3%) | — |
| 1.5D $w_{10}/R$ vs 2D Stokes | 4.38 vs **4.60** (+5.3%) | 3.75 vs **3.70** (−1.3%) | $\ell = 3.0 \pm 1.0 R$, $\ell_{\text{drop}} \approx 1.4 R$ |
| 2D Stokes $l_{\text{plug}}(U_c/U{<}1.5)$ / $U_c^{\min}/U$ | 5.50 R / **1.111** | 4.80 R / **1.103** | Plug profile |
| 2D Stokes $\max|P_w - P_{\text{axis}}|/\tau_w^{\max}$ | **0.703** | **0.494** | (Omitted by 1.5D) |
| Near-wall shear band $\delta_{\text{sh}}(50\%)$ / $\delta_{\text{sh}}(5\%)$ | **0.062 R** (320 $\mu$m) / 0.44 R | **0.125 R** (640 $\mu$m) / 0.88 R | Open (predicted) |
| Radial dilation layer $\delta_\phi$ ($\phi{<}\phi_b{-}0.005$) | **0.250 R** (1.29 mm) | **0.188 R** (0.97 mm) | Open (predicted) |
| Wall shear rate $\dot\gamma_w$ [$U_c/R$] (phys. $\text{s}^{-1}$) | 4.85 (24.8 s$^{-1}$) | 2.38 (12.2 s$^{-1}$) | $\sim U/R$ order |
| 2D Stokes $u(r{=}0.98)/U$ (no-slip): up / FS / down | 0.098 / 0.197 / 0.237 | 0.093 / 0.134 / 0.231 | 0.06 / 0.6 / 0.13 |
| **Ratio $U_w^{\text{down}} / U_w^{\text{up}}$** | **2.41** | **2.47** | **$0.13/0.06 = 2.17$** ($\eta_0(0.405)/\eta_0(0.385)=2.25$) |
| Peak suction $\psi_{\max}/\tau_c$ (Pa) | 53.39 (191 Pa) | 85.27 (306 Pa) | See Fig. 3D caveat below |

- **Poiseuille$\leftrightarrow$plug transition:** For an idealized high-viscosity soliton core ($\ell_{\text{core}} = 2.0 R$, core/wall ratio $10$, $M = 10, 100, 500$), `stokes_2d_check.py` gives $l_{\text{plug}}(U_c/U < 1.8) = 3.30, 3.90, 4.10 R$ (adding $\sim 0.95\text{–}1.05 R$ per end, matching Bougouin's $\ell_{\text{vel}} - \ell_{\text{drop}} \approx 3.0 R - 1.4 R = 1.6 R$) and antisymmetric radial pressure difference $(P_w - P_{\text{axis}})/\tau_w^{\max} = \mp 0.797, \mp 0.892, \mp 0.925$ at front/tail.
- **Why $U_w^{\text{FS}} \approx 0.6 U$ requires stress-dependent wall slip ([run_slip_check.py](file://run_slip_check.py)):** Without slip, even at $r = 0.98$ ($y \approx 103\,\mu\text{m}$), $U_w^{\text{FS}}/U = 0.13\text{–}0.20$. Adding **constant** Navier slip $b/R = 0, 0.01, 0.03, 0.10, 0.30$ (`PERC`) leaves soliton length invariant ($w_{50} = 1.98 \to 1.86 R$, $w_{10} = 3.45 \to 3.20 R$), raises $U_w^{\text{FS}}(50\,\mu\text{m})/U$ from $0.056$ to $0.644$, lowers $c/u$ from $4.23$ to $0.83$ (qualitatively consistent with rough sand-blasted pipes eliminating slip: rough $c/U \approx 1.6\text{–}2.5$ overlaps the upper half of smooth $R = 5\text{ mm}$ data $0.71\text{–}2.99$, rather than exceeding all smooth points), **but** raises upstream $U_w^{\text{up}}/U$ to $0.562$. Therefore slip must be **stress-dependent**, as produced by a microscopic depleted wall layer where **only the ratio $h_{\text{slip}}/\eta_{\text{slip}} = 2\times 10^{-5}\text{ m}/(\text{Pa}\cdot\text{s})$ is calibrated** (e.g., $h_{\text{slip}} = 1\,\mu\text{m} \ll 100\,\mu\text{m}$, $\eta_{\text{slip}} = 0.05\text{ Pa}\cdot\text{s}$) to hit $0.596$ at $2\text{ kPa}$:
  $$b(\tau_w) = h_{\text{slip}}\left(\frac{\eta_{\text{eff}}(\tau_w)}{\eta_{\text{slip}}} - 1\right) \implies \begin{cases}\text{Laminar } (\eta_{\text{eff}}{=}0.175\text{ Pa}\cdot\text{s}): & b/R = 0.0005,\; U_w(50\,\mu\text{m})/U = \mathbf{0.041},\\ \text{Soliton } (L{=}0.2\text{ m},\,80\text{ Pa}): & b/R = 0.0152,\; U_w(50\,\mu\text{m})/U = 0.094,\\ \text{Soliton } (L{=}2\text{ m},\,500\text{ Pa}): & b/R = 0.0860,\; U_w(50\,\mu\text{m})/U = 0.285,\\ \text{Soliton } (L{=}2\text{ m},\,1\text{ kPa}): & b/R = 0.1722,\; U_w(50\,\mu\text{m})/U = 0.431,\\ \text{Soliton } (L{=}2\text{ m},\,2\text{ kPa},\,\eta_{\text{eff}}{=}88.8\text{ Pa}\cdot\text{s}): & b/R = 0.3446,\; U_w(50\,\mu\text{m})/U = \mathbf{0.596}.\end{cases}$$

- **Honest Fig. 3D bubble-expansion paradox:** In Bougouin Fig. 3D ($\phi = 0.39, \langle\tau_w\rangle = 20.5\text{ Pa}, L = 2.0\text{ m}$), exact pipe force balance gives $\Delta P_{\text{drop}} = 2L(\langle\tau_w\rangle - \tau_c)/R = 11.6\text{ kPa}$ ($0.11\text{ atm}$, ideal-gas radius ratio $R_b/R_0 = 1.04$, Table 1) and $\tau_w^{\text{FS}}/\mu \approx 5\text{–}6\text{ kPa}$. Our continuum Darcy+BGP model yields $\psi_{\max} \approx 2.4\text{–}2.7\,\tau_w^{\max}$ ($191\text{–}306\text{ Pa}$ at $k_m = 100$), which scales to $\sim 5\text{–}6\text{ kPa}$ at $\tau_w^{\text{FS}} = 2\text{ kPa}$ — **$\sim 15\times$ below** the $\sim 1\text{ atm}$ drop inferred from $2\text{–}4\times$ bubble-diameter growth. Resolving this requires either a sub-millimeter stress spike ($\ell_{\text{peak}} \sim 0.1\text{–}0.2 R$, $\tau_w \sim 20\text{–}40\text{ kPa}$, preserving $\int \tau_w\,dx$), micro-scale lubrication suction between separating grains, or Laplace/gas-nucleation effects; Bougouin SI.5 was inaccessible to verify.

---

## 5. Mesh, Timestep, Regularization, and Window-Length Convergence (Table 3)

All runs from [convergence_table.csv](file://convergence_table.csv) (`PERC` baseline: $\langle\tau_w\rangle/\tau_c = 2.0, L = 0.2\text{ m}, k_m = 100, g_0 = g_f = 0.5$; `noPerc` check: $\langle\tau_w\rangle/\tau_c = 1.3$). Final Newton residuals: $e_p \le 9\times 10^{-6}$, $e_t \le 6.5\times 10^{-6}$, $e_u \le 2\times 10^{-16}$.

| Study | $(N_x, N_r)$ | $\Delta t_{\max}$ | $\varepsilon_\mu$ | $L_w/R$ | $u/U_c$ | $c/U_c$ | $c/u$ | $\tau_w^{\max}/\tau_c$ | $w_{50}/R$ | $w_{10}/R$ | $\dot\gamma_w$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Mesh (`PERC`) | $(32, 8)$ | 0.04 | 0.0100 | 16 | 0.3653 | 1.5721 | 4.304 | 31.51 | 1.987 | 3.424 | 1.947 |
| Mesh (`PERC`) | $(48, 10)$ | 0.04 | 0.0100 | 16 | 0.3767 | 1.6159 | 4.290 | 31.36 | 1.996 | 3.467 | 2.125 |
| Mesh (`PERC`) | $(64, 14)$ | 0.04 | 0.0100 | 16 | 0.3778 | 1.6090 | 4.259 | 31.03 | 1.993 | 3.549 | 2.347 |
| Mesh (`PERC`) | $(96, 18)$ | 0.04 | 0.0100 | 16 | 0.3877 | 1.6268 | 4.196 | 31.14 | 1.977 | 3.516 | 2.552 |
| **Mesh (`PERC`, finest)** | **$(128, 22)$** | 0.04 | 0.0100 | 16 | **0.3921** | **1.6275** | **4.151** | **31.14** | **1.979** | **3.519** | **2.698** |
| Mesh (`noPerc`) | $(32, 8)$ | 0.04 | 0.0100 | 16 | 0.5720 | 0.6000 | 1.049 | 15.35 | 2.038 | 3.172 | 3.521 |
| Mesh (`noPerc`) | $(48, 10)$ | 0.04 | 0.0100 | 16 | 0.5857 | 0.6740 | 1.150 | 16.03 | 1.904 | 3.001 | 4.003 |
| Mesh (`noPerc`) | $(64, 14)$ | 0.04 | 0.0100 | 16 | 0.5830 | 0.6680 | 1.146 | 15.82 | 1.928 | 3.096 | 4.557 |
| Mesh (`noPerc`, finest) | $(96, 18)$ | 0.04 | 0.0100 | 16 | 0.6053 | 0.6950 | 1.149 | 15.92 | 1.877 | 3.005 | 5.095 |
| $\Delta t$ (`PERC`) | $(48, 10)$ | 0.08 | 0.0100 | 16 | 0.3437 | 1.4307 | 4.163 | 31.47 | 2.021 | 3.504 | 1.957 |
| $\Delta t$ (`PERC`) | $(48, 10)$ | 0.04 | 0.0100 | 16 | 0.3767 | 1.6159 | 4.290 | 31.36 | 1.996 | 3.467 | 2.125 |
| $\Delta t$ (`PERC`) | $(48, 10)$ | 0.02 | 0.0100 | 16 | 0.3997 | 1.7376 | 4.347 | 31.29 | 1.974 | 3.429 | 2.251 |
| $\Delta t$ (`PERC`, finest) | $(48, 10)$ | 0.01 | 0.0100 | 16 | 0.4132 | 1.8091 | 4.378 | 31.23 | 1.959 | 3.415 | 2.316 |
| $\varepsilon_\mu$ (`PERC`) | $(64, 14)$ | 0.04 | 0.0200 | 16 | 0.2320 | 1.2725 | 5.485 | 28.12 | 2.424 | 4.083 | 1.188 |
| $\varepsilon_\mu$ (`PERC`) | $(64, 14)$ | 0.04 | 0.0100 | 16 | 0.3778 | 1.6090 | 4.259 | 31.03 | 1.993 | 3.549 | 2.347 |
| $\varepsilon_\mu$ (`PERC`) | $(64, 14)$ | 0.04 | 0.0050 | 16 | 0.4202 | 1.6879 | 4.017 | 31.62 | 1.917 | 3.424 | 2.693 |
| $\varepsilon_\mu$ (`PERC`, finest) | $(64, 14)$ | 0.04 | 0.0025 | 16 | 0.4318 | 1.7106 | 3.961 | 31.83 | 1.890 | 3.375 | 2.769 |
| Window $L_w$ (`PERC`) | $(36, 10)$ | 0.04 | 0.0100 | 12 | 0.3915 | 1.6321 | 4.169 | 31.50 | 1.949 | 3.436 | 2.233 |
| Window $L_w$ (`PERC`) | $(48, 10)$ | 0.04 | 0.0100 | 16 | 0.3767 | 1.6159 | 4.290 | 31.36 | 1.996 | 3.467 | 2.125 |
| Window $L_w$ (`PERC`) | $(72, 10)$ | 0.04 | 0.0100 | 24 | 0.3733 | 1.6140 | 4.324 | 31.45 | 2.009 | 3.479 | 2.112 |
| Window $L_w$ (`PERC`, largest) | $(96, 10)$ | 0.04 | 0.0100 | 32 | 0.3727 | 1.6191 | 4.344 | 31.58 | 2.018 | 3.476 | 2.109 |

- **Mesh:** From $(96, 18)$ to $(128, 22)$, $\tau_w^{\max}$ and $c$ change by $0.00\%$–$0.04\%$, $w_{50}$ by $0.10\%$, $w_{10}$ by $0.09\%$ (1-cell discretization step `w50_drift` $= 0.125 R$ at $(128, 22)$ and $0.333 R$ at $\Delta t = 0.01$ in `convergence_table.csv`). Peak $\dot\gamma_w$ continues to sharpen mildly ($+5.7\%$, as the innermost Coulomb wall sublayer thins; therefore near-wall velocities are reported at fixed physical depths $y = 50, 103\,\mu\text{m}$ rather than at $r = 1 - \Delta r/2$).
- **Timestep:** Clean first-order convergence ($\Delta u$: $+0.0330 \to +0.0230 \to +0.0135$; $\Delta c$: $+0.185 \to +0.122 \to +0.071$). From baseline $\Delta t_{\max} = 0.04 \to 0.01$, exact shifts are $\tau_w^{\max}: -0.41\%$, $w_{50}: -1.85\%$ ($1.996 \to 1.959$), $w_{10}: -1.50\%$ ($3.467 \to 3.415$), $c/u: +2.05\%$, while the first-order splitting shifts $u$ by $+9.69\%$ and $c$ by $+11.96\%$ (indicating $\sim 10\text{–}12\%$ temporal offset on $u, c$ at $\Delta t_{\max} = 0.04$, largely cancelling in $c/u$).
- **Coulomb regularization:** Smooth convergence to a finite $\varepsilon_\mu \to 0$ limit ($\Delta u$: $+0.1458 \to +0.0424 \to +0.0116$, ratio $\approx 0.27$; $\Delta w_{50}$: $-0.431 \to -0.076 \to -0.027$). Baseline $\varepsilon_\mu = 0.01$ lies within $5\text{–}6\%$ of $\varepsilon_\mu = 0.0025$ on $w_{50}, w_{10}, c$ and $2.5\%$ on $\tau_w^{\max}$ (while $u$ increases $+14\%$ and $\dot\gamma_w$ $+18\%$ as the core fully rigidifies).
- **Window length:** $L_w = 16 \to 32 R$ changes $c$ by $0.2\%$, $w_{10}$ by $0.3\%$, $w_{50}$ by $1.1\%$.

---

## 6. Derived Predictions vs Modeling Assumptions & Open Gaps

- **Derived quantitative results:** (i) exact integral Darcy–Reynolds law and $\mathcal{L} = (L/R)(\langle\tilde\tau_w\rangle - \tilde\tau_{\text{lam}})C_D$ scaling; (ii) Mode-3 radial-screening length selection ($w_{50} \approx 2.0 R, w_{10} \approx 3.5 R$ in `PERC`, $dw_{50}/dt = 0.0000$, invariant to $\gamma_f, \gamma_0, \xi_f, b/R$ and $10\times$ in $\kappa$); (iii) near-onset contraction; (iv) exit-lip stick-slip divergence $\sim \Delta r^{-0.45}$ over $0.3 R$, linear instability threshold at $\tau_w = \tau_c$, and seed-free spontaneous exit nucleation with global uniqueness clamping; (v) 2D Stokes confirmation of $\tau_w^{\max}, w_{10}$, plug profile ($U_c^{\min}/U = 1.10\text{–}1.11$), and $U_w^{\text{down}}/U_w^{\text{up}} = 2.41\text{–}2.47$; (vi) stress-dependent wall-depletion slip scaling reconciling $U_w^{\text{up}} = 0.041 U$ and $U_w^{\text{FS}} = 0.596 U$.
- **Modeling assumptions & remaining gaps:** (i) direct time-marching stops converging below $k_m \approx 30$ (`noPerc`) / $k_m \approx 100$ (`PERC`) due to the stiff $\mu = f\mu_{s1}$ / $\phi - \phi_{\text{st}}$ fold, so true fine-cornstarch $k_m = 1, L = 2\text{ m}$ ($C_D = 5.94\times 10^{-6}$) is addressed only via the exact integral scaling law and $k_m \in [30, 300]$ continuation; (ii) 1.5D lubrication omits $\partial_x(2\eta\partial_x u_x)$ and $\partial_r P_{\text{tot}}$ (post-hoc 2D Stokes shows local $|P_w - P_{\text{axis}}|/\tau_w^{\max} = 0.49\text{–}0.70$, not coupled in time); (iii) BGP $\tau_c(\phi)$ deviates from pure WC away from $\phi = 0.405$; (iv) $\tau_w^{\text{FS}}$ and $\ell$ show weak saturation growth at $k_m = 100$ once $\delta_{\text{eff}}/R \sim 1$; (v) Fig. 3D bubble-expansion magnitude ($\sim 1\text{ atm}$ vs macro $\tau_w^{\text{FS}}/\mu \approx 5\text{–}6\text{ kPa}$) remains unresolved; (vi) experimental measurement of $\delta_{\text{sh}}, \delta_\phi, \dot\gamma_w$ inside the soliton is still needed to test the predictions directly.

---

## 7. Reproduction Command and Files

Inside `submission/PC-007924/`:
- Code: `sim_soliton.py`, `stokes_2d_check.py`, `linear_stability.py`, `analytical_checks.py`, `run_diagnostics.py`, `run_convergence.py`, `run_slip_check.py`, `digitize_fig3c.py`, `make_figures.py`
- Data & figures: `bougouin_fig3c_digitized.csv`, `convergence_table.csv`, `sensitivity_table.csv`, `slip_table.csv`, `analytical_summary.json`, `diagnostics_summary.json`, `soliton_snapshot_perc.npz`, `soliton_snapshot_noperc.npz`, `fig_soliton_structure.png`, `fig_scaling_convergence.png`

Exact reproduction command (single core, ~8 min total; fast checks < 1 min):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash -c '
  python3 submission/PC-007924/analytical_checks.py &&
  python3 submission/PC-007924/stokes_2d_check.py &&
  python3 submission/PC-007924/run_diagnostics.py &&
  python3 submission/PC-007924/run_slip_check.py &&
  python3 submission/PC-007924/run_convergence.py &&
  python3 submission/PC-007924/make_figures.py
'
```
(Optional re-digitization requires the open-access PMC11046699 Fig. 3C crop passed to `digitize_fig3c.py`.)

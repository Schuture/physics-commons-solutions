# PC-007924: Frictional Soliton in Suspension Pipe Flow — Two-Phase Dilation–Darcy Modeling at Raised Permeability, Outlet Nucleation, and Limits of 1.5D Length Selection

**Verdict:** `partial` (converged 1.5D axisymmetric two-phase dilation–Darcy PDE solutions in the raised-permeability regime $k_m = \kappa/\kappa_0 \in [40, 300]$ (`PERC`) / $[30, 300]$ (`noPerc`), Mode 1–3 and pure-1D-axial pore-pressure ablations, near-onset contraction, outlet-lip stick-slip + linear-instability + seed-free exit nucleation, and raised-permeability near-wall shear rate / dilated-layer predictions validated against an independent 2D axisymmetric MAC Stokes solver; **geometric length selection $\ell \sim D \propto R$ independent of $L$ and $\kappa$ is NOT explained by this 1.5D model and remains open**, alongside radial compaction screening as an untested hypothesis at fine-cornstarch permeability $k_m = 1$, direct time-marching at $k_m = 1, L = 2\text{ m}$ and $R = 10, 17\text{ mm}$, full time-coupled 2D Stokes dynamics, and the quantitative Fig. 3D bubble-expansion gap).

---

## 1. Literature Triage and Open Status

All listed sources and 2025–2026 literature were checked prior to modeling. No published paper solves frictional-soliton length selection, nucleation, near-wall shear rate, or dilation-layer thickness in suspension pipe flow:

| Source | Access | Key relevance & why PC-007924 remains open |
|---|---|---|
| Bougouin, Metzger, Forterre, Boustingorry & Lhuissier, *PNAS* **121**(17), e2321581121 (2024), [PMC11046699](https://pmc.ncbi.nlm.nih.gov/articles/PMC11046699/) | Full HTML/text + Figs. 1–5, 7 read (SI PDF blocked by PMC HTML interstitial; Zenodo `10287701` HTTP 403) | Discovers the frictional soliton in gravity-driven pipe flow. Explicitly states in Discussion: *"the nucleation mechanism and the selection of the soliton length remain to be elucidated. Further modeling and additional experimental inputs ... are also required to understand how the flow sets the near-wall shear rate and the thickness of the dilation layer $\delta$."* |
| Athani, Metzger, Forterre & Mari, *Phys. Rev. Fluids* **10**, 043301 (2025), [arXiv:2408.15130](https://arxiv.org/abs/2408.15130) | Full PDF + SM1–SM3 read | 1D pressure-imposed monolayer transient dilation + Darcy backflow + Wyart–Cates + Reynolds dilatancy ($\partial_t\phi + v_{yp}\partial_y\phi = -(\dot\gamma/\gamma_0)(\phi - \phi_{\text{st}}(J, \hat P_p))$, Eq. 4). Does not model traveling pipe solitons, pipe-geometry length selection, or pipe-exit nucleation. |
| Angerman, Sandnes, Seto & Ellero (2024), [arXiv:2408.08285](https://arxiv.org/abs/2408.08285) | PDF read (pp. 1–4 + full-text keyword search) | 2D SPH scalar DST model in simple shear; no pipe soliton, Darcy flow, or dilatancy. |
| Talon & Salin, *EPJE* **47**, 52 (2024); *J. Non-Newton. Fluid Mech.* **336**, 105379 (2025), DOI `10.1016/j.jnnfm.2024.105379` | Abstract/metadata only (full PDF not opened) | Fixed-$\phi$ S-shaped rheology in Poiseuille flow (streamwise banding / downstream viscous sandglasses); lacks two-phase dilation–Darcy coupling and pore-pressure feedback. |
| Talon & Salin (2026), *Phys. Rev. Fluids*, DOI `10.1103/9vxn-fv36` (`hal-05683716`) | Abstract/metadata only (HAL blocked by bot-check) | DST in porous media ("blocking barriers"); different geometry from circular pipe solitons. |
| Clavaud & Singh, *Rheol. Acta* (2025), DOI `10.1007/s00397-025-01519-6` | Abstract/metadata only | Review ("Quick starch guide: a perspective on shear thickening"); no pipe soliton model. |
| Bougouin et al. (2026), *Phys. Rev. Lett.* "Liquid Dam: A Constant-Speed Regime in Gravity-Driven Shear-Thickening Suspensions" | Abstract/metadata only | Gravity-driven dam-break front, not pipe frictional solitons. |
| Chacko, Mari, Cates & Fielding, *Phys. Rev. Lett.* **121**, 108003 (2018), [arXiv:1802.10586](https://arxiv.org/abs/1802.10586) | Abstract/metadata only | Dynamic vorticity banding in shear flow, not traveling pipe solitons. |

---

## 2. Physically Grounded Coupled Two-Phase Pipe Model

All equations are implemented verbatim in [sim_soliton.py](sim_soliton.py) with **no** prescribed radial screening constant $\alpha_{\text{rad}}$, **no** prescribed dilation thickness $\delta$, **no** prescribed wall shear rate $\dot\gamma_w$, and **no** prescribed soliton length $\ell$.

### 2.1 Governing Equations in Cylindrical Coordinates $(x, r, t)$

For a circular pipe of radius $R = D/2$ and suspension length $L$ (outlet at $x = 0$, flow in $+x$, soliton propagating in $-x$):

1. **Radial axial-momentum balance (1.5D lubrication approximation):**
   $$\tau_{rx}(x, r, t) = \tau_w(x, t)\,\frac{r}{R}\,M_{\text{lip}}(x, r),$$
   where $M_{\text{lip}} \equiv 1$ except in the explicit outlet-nucleation simulations (Sec. 4.3). Neglected axial normal stress $\partial_x(2\eta\partial_x u_x)$ and radial total-pressure gradient $\partial_r P_{\text{tot}}$ are quantified independently by the full 2D axisymmetric MAC Stokes solver ([stokes_2d_check.py](stokes_2d_check.py), Sec. 4.4).

2. **Boyer–Guazzelli–Pouliquen (BGP) + Wyart–Cates (WC) constitutive law:**
   With viscous number $J = \eta_l \dot\gamma / P_p$, particle pressure $P_p = P_{\text{tot}} - P_f$, and frictional contact fraction $f \in [0, 1]$:
   $$\mu(J, f) = f\mu_{s1} + (\mu_2 - f\mu_{s1})\frac{J}{I_0 + J} + c_v J, \qquad \phi_{\text{st}}(J, f) = \frac{\phi_J(f)}{1 + (K_{\text{bgp}}/\phi_J(f))\sqrt{J}}, \qquad \phi_J(f) = \phi_0 - (\phi_0 - \phi_1)f.$$
   Setting $\mu_{s0} = 0$ removes any spurious Coulomb yield stress in the frictionless ($f = 0$) laminar phase. The quadratic $\mu(J, f) = \tau_{rx}/P_p$ is inverted analytically in closed form with smooth Coulomb regularization $\operatorname{softplus}(\mu - f\mu_{s1}, \varepsilon_\mu) = \frac{1}{2}(z + \sqrt{z^2 + \varepsilon_\mu^2})$ (baseline $\varepsilon_\mu = 10^{-2}$; continuum limit $\varepsilon_\mu \to 0$ verified down to $2.5\times 10^{-3}$ in Table 3).

   *Cornstarch parameters from Bougouin et al. (2024) Fig. 1B:* $\eta_S = 0.28\text{ mPa}\cdot\text{s}$, $\eta_l = 1.0\text{ mPa}\cdot\text{s}$, $\phi_0 = 0.445$, $\phi_1 = 0.385$, $\tau^* = 8.0\text{ Pa}$, $d = 15\,\mu\text{m}$, $\kappa_0 = 10^{-3} d^2 = 2.25\times 10^{-13}\text{ m}^2$. Granular BGP parameters: $\mu_{s1} = 0.42$, $\mu_2 = 0.72$, $c_v = 0.5$, $\mu_{\text{ref}} = 0.40$, $K_{\text{bgp}} = \sqrt{\eta_S/(\mu_{\text{ref}}\eta_l)} = 0.8367$, $P^* = \tau^*/\mu_{\text{ref}} = 20\text{ Pa}$, and $I_0 = J_{0,\text{cal}}(\mu_2/\mu_{\text{ref}} - 1) = 1.829\times 10^{-3}$ calibrated to match $\eta_0(0.405) = 0.175\text{ Pa}\cdot\text{s}$ identically.

   *Note on modeling assumption (WC vs BGP mismatch away from $\phi = 0.405$):* Computed in [analytical_checks.py](analytical_checks.py), the constant-$\mu_{\text{ref}}$ BGP model reproduces $\eta_0(\phi)$ exactly, gives $\tau_c(0.405) = 3.58\text{ Pa}$ vs pure WC $3.95\text{ Pa}$ ($-9.3\%$), and deviates further away from the calibration point:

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
   $$-\nabla^2 \varphi_p = \frac{\tilde{\dot\gamma}}{\phi\gamma_0}(\phi - \phi_{\text{st}}) \equiv S(x, r), \qquad C_D \equiv \frac{\kappa\tau_c}{\eta_l R U_c} = \frac{4\eta_0 \kappa}{\eta_l R^2}.$$
   Notice the exact dimensionless structure: $J_{\text{sc}} = \eta_l/(4\eta_0)$, $P^*/\tau_c$, and $c_{\text{lam}}$ are independent of $R$, $L$, and $\kappa$; the pipe geometry and permeability enter the dimensionless PDE **solely** through $C_D \propto \kappa/R^2$ and $L_{\text{nd}} = L/R$. Unless explicitly swept in Tables 2–3, constitutive and regularization parameters are held fixed at $\gamma_0 = 0.5$, $\gamma_f = 0.5$, $\varepsilon_\mu = 10^{-2}$, $\mu_{s1} = 0.42$, $\mu_2 = 0.72$, $c_v = 0.5$, $I_0 = 1.829\times 10^{-3}$, and $P_{\text{lam}} = c_{\text{lam}}\tilde u / \mu_{\text{ref}}$.

4. **Axial percolation (`PERC`) vs homogeneous pressure baseline (`noPerc`):**
   Total mixture pressure satisfies $P_{\text{tot}}(x) = 2\int_x^0 \tilde\tau_w(x')\,dx'$. Decomposing $P_f = \Delta P_w(-x/L_w) - \psi$ gives exact $P_p = P_{\text{lam}} + P_{\text{perc}}(x) + \psi$ with $P_{\text{perc}}(x) = P_{\text{tot}}(x) - \Delta P_w(-x/L_w)$ (`use_perc=True`, enforcing Darcy balance of the axial pressure drop across the soliton), compared against `use_perc=False` ($P_{\text{perc}} \equiv 0$). Both obey the exact global pipe force balance over full length $L$:
   $$\frac{1}{2}\Delta P_w + \frac{L - L_w}{R}\,c_{\text{lam}}\,\tilde u = \frac{L}{R}\langle\tilde\tau_w\rangle,$$
   satisfied to machine precision ($0.0$ to $3.0\times 10^{-16}$) at every accepted step.

   *Boundary condition assumption:* In `PERC`, $P_f(-L_w) = P_{\text{tot}}(-L_w)$ is applied at the computational window inlet $-L_w$ rather than $-L$; independence of soliton observables is verified over $L_w/R \in [12, 32]$ (Table 3).

---

## 3. Global Force Balance, Exact Cross-Sectional Darcy Identity, and Approximate Scaling Relations

We explicitly distinguish **exact identities** of the governing equations from **approximate scaling estimates** that introduce closure approximations or representative constants:

1. **Exact global axial force balance** (for a single localized soliton flanked by uniform laminar flow at $\tilde\tau_{\text{lam}}$, up to the $<1\%$ upstream/downstream laminar stress difference $\tilde\tau_{\text{dn}} - \tilde\tau_{\text{up}} \approx 0.02\text{–}0.04$):
   $$I_{\text{sol}} \equiv \int_{\text{sol}} \bigl(\tilde\tau_w(\xi) - \tilde\tau_{\text{lam}}\bigr)\,d\xi = \frac{L}{R}\bigl(\langle\tilde\tau_w\rangle - \tilde\tau_{\text{lam}}\bigr), \qquad \mathcal{L} \equiv I_{\text{sol}}\,C_D = \frac{L}{R}\bigl(\langle\tilde\tau_w\rangle - \tilde\tau_{\text{lam}}\bigr)\,C_D.$$

2. **Exact cross-section-averaged Darcy identity:** Integrating $-C_D \nabla^2 \psi = S(x, r)$ over the pipe cross-section ($2\int_0^1 (\cdot)\,r\,dr$) with the exact impermeable-wall boundary condition $\left.\partial_r\psi\right|_{r=1} = 0$ eliminates the radial Laplacian identically:
   $$-C_D \frac{\partial^2 \bar\psi}{\partial x^2} = \bar S(x) \equiv 2\int_0^1 \frac{\tilde{\dot\gamma}}{\phi\gamma_0}\bigl(\phi - \phi_{\text{st}}\bigr)\,r\,dr.$$
   Crucially, the cross-section-averaged pore suction $\bar\psi(x)$ satisfies a strictly 1D axial Poisson equation with **zero radial eigenvalue ($k_r = 0$)** — radial Bessel–Neumann modes ($j_{1,1} = 3.8317, \dots$) act only on the zero-mean radial deviation $\psi - \bar\psi$.

3. **Approximate 1D axial dipole scaling (realized in the converged $k_m \in [40, 300]$ simulations):**
   In all converged simulations of this model, $\bar\psi$ carries $95\text{–}97\%$ of the excess particle pressure ($\text{rms}(\psi - \bar\psi)/\bar\psi \le 0.09$; Sec. 4.1). In the traveling-wave frame $\xi = x + \tilde c t$, cross-sectional particle conservation links $\bar S(\xi) \approx -((\tilde c + \tilde u)/\phi_b)\,d\bar\phi/d\xi$, so integrating $-C_D \partial_{\xi\xi}\bar\psi = \bar S$ twice across the compaction–dilation dipole and substituting $I_{\text{sol}} = \mu_{\text{eff}} \int \bar P_p^{\text{ex}}\,d\xi$ gives the **approximate** axial width scaling
   $$\frac{\ell_{\text{1D}}}{R} \equiv \sqrt{\frac{\phi_b\,\mathcal{L}}{\mu_{\text{eff}}\,(\tilde c + \tilde u)\,\Delta\bar\phi}}, \qquad w_{50} \approx (1.54\text{–}1.87)\,\ell_{\text{1D}}\;\text{(`PERC`)}, \quad (1.72\text{–}2.12)\,\ell_{\text{1D}}\;\text{(`noPerc`)}.$$
   Evaluated directly from each simulation's measured $(\mu_{\text{eff}}, \tilde c + \tilde u, \Delta\bar\phi)$ in [sensitivity_table.csv](sensitivity_table.csv) ([fig_length_scaling_ablations.png](fig_length_scaling_ablations.png)B), this approximate 1D balance collapses all converged sweeps across $L$, $k_m$, $R$, $\langle\tau_w\rangle/\tau_c$, $\gamma_0$, $\gamma_f$, and $\mu_{s1}$ with mean $w_{50}/\ell_{\text{1D}} = 1.66$ (`PERC`) and $1.91$ (`noPerc`). Because $\mathcal{L} \propto (L/R) C_D \propto L\kappa/R^3$, this balance directly explains **why the 1.5D model's soliton width depends on $L$, $\kappa$, and $R$ instead of locking to $\sim D$**.

4. **Approximate thin-layer radial scaling heuristic (order-of-magnitude regime map, Table 1):**
   If instead radial drainage across a thin expanded wall layer $\delta_{\text{eff}} \ll R$ were to dominate in the untested fine-cornstarch limit ($k_m = 1, C_D \sim 10^{-6}$), replacing $\nabla^2\psi$ by $\sim \psi/(\delta_{\text{eff}}/R)^2$ yields the **approximate** Bougouin-type scaling estimate
   $$I_{\text{sol}} \approx \frac{\mu_{\text{eff}}}{2 C_D \phi_b}\left(\frac{\delta_{\text{eff}}}{R}\right)^2 (\tilde c + \tilde u)\,\Delta\phi \implies \left(\frac{\delta_{\text{eff}}}{R}\right)^2 \approx \frac{2\phi_b\,\mathcal{L}}{\mu_{\text{eff}}(\tilde c + \tilde u)\,\Delta\phi}.$$
   This relation is **not exact**: it relies on a radial-boundary-layer approximation and, in Table 1 ([analytical_checks.py](analytical_checks.py)), plugs in **representative assumed constants** ($\mu_{\text{eff}} = 0.45$, $\tilde c + \tilde u = 2.5$, $\Delta\phi = 0.020$, $\kappa_{\text{CK}} = d^2(1-\phi)^3/(180\phi^2)$) strictly to map experimental Bougouin et al. (2024) regimes onto the dimensionless Darcy capacity $\mathcal{L}$:

| Regime | $\kappa/\kappa_0$ | $C_D$ | $\mathcal{L}$ | Approx. $\delta_{\text{eff}}/R$ | $\tau_w^{\text{FS}}$ at $3R$ [Pa] | $\Delta P_{\text{drop}}$ [kPa] | $R_b/R_0$ (avg $\Delta P$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Cornstarch $L{=}0.2$ m, $\langle\tau_w\rangle{=}11.6$ Pa | 1.00 | $5.94\times 10^{-6}$ | 0.0006 | ~0.15 | 134 | 0.78 | 1.00 |
| Cornstarch $L{=}2.0$ m, $\langle\tau_w\rangle{=}11.6$ Pa | 1.00 | $5.94\times 10^{-6}$ | 0.0048 | ~0.42 | 1071 | 6.40 | 1.02 |
| Cornstarch $L{=}2.0$ m, $\langle\tau_w\rangle{=}31.0$ Pa | 1.00 | $5.94\times 10^{-6}$ | 0.0158 | ~0.75 | 3506 | 21.01 | 1.08 |
| Cornstarch $L{=}2.0$ m, $\langle\tau_w\rangle{=}103$ Pa (air) | 1.00 | $5.94\times 10^{-6}$ | 0.0578 | ~1.44 (sat.) | 12826 | 76.93 | 1.61 |
| Cornstarch $L{=}2.0$ m, $\phi{=}0.39$, $20.5$ Pa (Fig. 3D) | 1.00 | $3.14\times 10^{-6}$ | 0.0033 | ~0.34 | 1943 | 11.63 | **1.04** |
| Cornstarch CK ($\phi{=}0.405$), $L{=}0.2$ m, $2\tau_c$ | 7.13 | $4.24\times 10^{-5}$ | 0.0026 | ~0.31 | 86 | 0.49 | 1.00 |
| Potato starch CK ($d{=}50\,\mu$m), $L{=}0.2$ m, $2\tau_c$ | 68.3 | $4.05\times 10^{-4}$ | 0.0252 | ~0.97 | 104 | 0.60 | 1.00 |
| Polystyrene ($d{=}10.1\,\mu$m), $L{=}0.2$ m | 0.45 | $7.69\times 10^{-6}$ | 0.0007 | ~0.20 | 1315 | 7.65 | 1.03 |
| **Model baseline** ($k_m{=}100, L{=}0.2$ m, $2\tau_c$) | **100** | $5.94\times 10^{-4}$ | **0.0390** | ~1.18 (sat.) | **82** | 0.47 | 1.00 |

Note that the exact force-balance columns ($\tau_w^{\text{FS}}$ at $3R$ and $\Delta P_{\text{drop}}$) do not depend on the thin-layer approximation, whereas $\delta_{\text{eff}}/R$ is an order-of-magnitude heuristic showing that our converged numerical baseline ($k_m = 100$) sits near Carman–Kozeny potato-starch permeability ($k_m \approx 68$) at $\mathcal{L} \approx 0.023\text{–}0.039$, well above fine cornstarch at $L = 0.2\text{ m}$ ($\mathcal{L} = 6\times 10^{-4}$).

---

## 4. Quantitative Results, Ablations, and Verification

### 4.1 Soliton Structure, Mode 1–3 Ablations, and Failure of 1.5D Geometric Length Selection

**Claim status (revised):** We **withdraw** the earlier claim that this 1.5D model explains or selects a soliton length of about one pipe diameter ($\ell \sim D \propto R$ independent of $L$ and $\kappa$) or reproduces $\ell/D$ across species and pipe radii. As documented below, the model produces steady localized traveling solitons at raised permeability, but their width grows systematically with both $L$ and $\kappa$ and stays nearly constant in millimetres (rather than proportional to $R$) at fixed $L = 0.2\text{ m}$.

**Internal structure ([fig_soliton_structure.png](fig_soliton_structure.png)):** At the converged `PERC` baseline ($\langle\tau_w\rangle/\tau_c = 2.0, L = 0.2\text{ m}, R = 5.15\text{ mm}, k_m = 100$), entering frictionless suspension compacts at the upstream front ($(x - x_c)/R \approx -1$) from $\phi_b = 0.405$ up to $\phi_{\max} = 0.4208$ (`PERC`) / $0.4252$ (`noPerc`) ($\bar\phi_{\max} = 0.4166$), supplying pore fluid to the dilating frictional outer shell ($f \to 0.9$, $r \gtrsim 0.7 R$), which dilates down to $\phi_{\min} = 0.3811$ (`PERC`) / $0.3803$ (`noPerc`). Pore-pressure suction spans the full cross-section nearly uniformly ($\psi_{\text{axis}}/\psi_{\text{wall}} = 63.6/74.7 = 0.85$ at peak in `PERC`, $47.7/53.4 = 0.89$ in `noPerc`; $\text{rms}(P_p^{\text{ex}} - \bar P_p^{\text{ex}})/\bar P_p^{\text{ex}} = 0.044$ in `PERC`, $0.027$ in `noPerc`), turning Poiseuille flow into a plug ($U_c^{\min}/U = 1.10\text{–}1.11$ in 2D Stokes), while the dilated near-wall tail ($\phi_w \approx 0.389$ vs upstream $0.398$) persists downstream. On $L_w = 24 R$ ($N_x = 72, N_r = 10$), the baseline `PERC` soliton travels in a steady state ($w_{50} = 2.01 R$, `w50_drift` $= 0.00$, $w_{10} = 3.48 R$, $c = 1.614$, $u = 0.373$).

**Mode 1–3 and pure-1D-axial pore-pressure ablations ([run_ablations.py](run_ablations.py), [ablation_table.csv](ablation_table.csv), [fig_length_scaling_ablations.png](fig_length_scaling_ablations.png)C):** To test what the compaction–dilation dipole actually does under an impermeable wall ($\partial_r P_f|_{r=R} = 0$), we perform both (A) exact static 2D Darcy decompositions of the converged soliton source $S(x,r)$ across $L_w = 16, 24, 32 R$ and (B) full dynamical coupled PDE ablations via `darcy_mode` in [sim_soliton.py](sim_soliton.py):

| Ablation (`PERC` / `noPerc`, $k_m{=}100, L{=}0.2\text{ m}, \langle\tau_w\rangle/\tau_c{=}2$) | Static $P_p^{\text{ex}}$ wall max ($L_w{=}16, 24, 32R$) | Static axis@pk ($L_w{=}24R$) | Static $w_{50,p}$ ($L_w{=}16, 24, 32R$) | Dynamic $u$ | Dynamic $\tau_w^{\max}$ | Dynamic $w_{50}/R$ | Dynamic $w_{10}/R$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Mode 1:** dilation only ($S_+ = \max(S,0)$) | 399, 741, 938 / 255, 479, 615 | +730.8 / +471.5 | **9.3, 13.0, 17.7 $R$** / **9.3, 13.3, 18.0 $R$** | 0.025 / 0.011 | 10.7 / 7.7 | **7.16 / 10.67** | 10.23 / 12.80 |
| **Mode 2:** same-$x$ radial only ($S - \bar S$) | 4.1, 4.1, 4.1 / 3.0, 2.9, 2.9 | **−7.45 / −5.47** | 2.0, 1.7, 1.7 $R$ / 1.3, 1.3, 1.3 $R$ | 1.806 / 1.785 | 2.55 / 2.59 | **16.0 / 16.0** (dies) | 16.0 / 16.0 |
| **Mode 3:** full 2D dipole ($S$) | 83.2, 83.6, 83.9 / 49.8, 51.0, 51.2 | +72.0 / +45.8 | **2.0, 2.0, 2.0 $R$** / **3.0, 3.0, 3.0 $R$** | 0.375 / 0.467 | 31.3 / 21.8 | **2.00 / 2.87** | 3.47 / 4.67 |
| **Pure 1D axial** ($\bar S$ only, $k_r \equiv 0$) | 79.1, 79.5, 79.8 / 47.9, 49.3, 49.5 | +79.5 / +49.3 | **2.0, 2.0, 2.0 $R$** / **3.0, 3.0, 3.0 $R$** | 0.434 / 0.485 | 30.6 / 21.6 | **1.99 / 2.93** | 3.53 / 4.55 |

This 4-way ablation establishes two sharp, complementary conclusions:
1. **Axial compaction–dilation balance IS required for localization:** Suppressing compaction (Mode 1) leaves a net Darcy monopole whose static suction amplitude and half-width grow linearly with $L_w$ ($\approx 0.55 L_w$) and whose dynamical solution broadens across the pipe ($w_{50} = 7.16\text{–}10.67 R$, choking flow to $u = 0.01\text{–}0.03$). Enforcing zero cross-sectional mean at every $x$ (Mode 2) yields only $5\text{–}6\%$ of the actual suction amplitude with negative axis suction (core tension) and dynamically destroys the soliton ($\tau_w^{\max} \approx 2.6$, uniform flow).
2. **Radial Bessel–Neumann screening on scale $R$ does NOT select the soliton length in this 1.5D regime:** Explicitly disabling all radial pore-pressure variation dynamically (`1d_axial`, $k_r \equiv 0$) changes $w_{50}$ by only **0.5%** in `PERC` ($1.99 R$ vs $2.00 R$) and **2.1%** in `noPerc` ($2.93 R$ vs $2.87 R$), and the pure 1D axial static mode accounts for $95.1\text{–}96.7\%$ of the peak excess particle pressure. Consequently, radial compaction screening in the ultra-stiff low-$C_D$ fine-cornstarch limit ($k_m = 1$) remains an **untested hypothesis**.

**Complete parameter-sensitivity table (Table 2, from [sensitivity_table.csv](sensitivity_table.csv); all rows at $\langle\tau_w\rangle/\tau_c = 2.0, \phi_b = 0.405, R = 5.15\text{ mm}, L = 0.2\text{ m}, k_m = 100, g_0 = g_f = 0.5$ unless varied; fast `PERC` runs use $L_w = 24 R, N_x = 72$ at fixed $\Delta x = R/3$ to prevent left-boundary truncation):**

| Sweep | Parameter values | Status / notes | $u/U_c$ | $c/U_c$ | $\tau_w^{\max}/\tau_c$ | $w_{50}/R$ ($w_{50}$ [mm]) | $w_{10}/R$ | $w_{50}/\ell_{\text{1D}}$ |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `L_perc` ($10\times$) | 0.06, 0.10, 0.20, 0.40, 0.60 m | Converged ($w_{50} \propto L^{0.40}$) | 0.51–0.26 | 0.84–2.62 | 14.2–60.8 | **1.31, 1.55, 2.00, 2.70, 3.25** (6.8–16.7 mm) | 2.13–5.59 | 1.54–1.87 |
| `L_noperc` ($10\times$) | 0.06, 0.10, 0.20, 0.40, 0.60 m | Delocalizes at 0.6 m (drift +5.67 $R$) | 0.66–0.19 | 0.52–0.84 | 11.6–33.9 | **1.59, 1.90, 2.91, 4.41, 6.58** (8.2–33.9 mm) | 2.32–9.46 | 1.72–1.91† |
| `km_perc` ($10\times$) | **30**; 40, 50, 70, 100, 150, 200, 300 | **Stops at $k_m{=}30$ ($t{=}0.05$)**; $40\text{–}300$: $w_{50}\propto k_m^{0.26}$ | 0.29–0.43 | 0.90–2.94 | 40.0–22.7 | **1.61, 1.68, 1.82, 2.00, 2.21, 2.40, 2.71** (8.3–14.0 mm) | 2.78–4.84 | 1.60–1.76 |
| `km_noperc` ($10\times$, $64{\times}12$) | 30, 60, 100, 300 | $k_m{=}30, 60$ still relaxing (drift 2.75, 0.75 $R$) | 0.22–0.67 | 0.19–1.55 | 24.3–17.0 | 3.21, 2.82, 2.70, 3.29 (13.9–16.9 mm) | 4.26–5.36 | 1.80–2.12‡ |
| `R_fixedL` (`PERC`, $L{=}0.2$ m) | **3.0, 5.15, 7.0**; 10.0, 17.0 mm | **Stops at $R{=}10, 17$ mm ($t{\le}0.07$)**; $w_{50}\propto R^{0.07}$ [mm] | 0.39–0.36 | 3.83–0.95 | 31.9–30.5 | **3.32, 2.00, 1.52** (**9.97, 10.28, 10.60 mm**) | 5.90, 3.47, 2.62 | 1.59–1.87 |
| `R_fixedLnd` (`PERC`, $L/R{=}38.8$) | **3.0, 5.15, 7.0**; 10.0, 17.0 mm | **Stops at $R{=}10, 17$ mm ($t{\le}0.09$)**; $w_{50}/R\propto R^{-0.54}$ | 0.43–0.33 | 2.91–1.11 | 22.8–37.1 | **2.69, 2.00, 1.71** (8.08, 10.28, 11.98 mm) | 4.81, 3.47, 2.97 | 1.64–1.76 |
| `R_noperc_fixedL` ($L{=}0.2$ m) | 3.0, 5.15, 7.0, 10.0; 17.0 mm | $c{<}0$ at 3 mm; **stops at 17 mm ($t{=}0.41$)** | 0.83–0.31 | −0.25..0.76 | 21.2–20.0 | **4.12, 2.91, 2.15, 1.82** (12.4–18.2 mm) | 6.52–2.78 | 1.84–2.03§ |
| `R_noperc_fixedLnd` ($L/R{=}38.8$) | 3.0, 5.15, 7.0; 10.0, 17.0 mm | **Stops at $R{=}10, 17$ mm ($t{\le}0.11$)** | 0.66–0.37 | 1.53–0.54 | 17.2–25.5 | **3.30, 2.91, 2.58** (9.91, 14.98, 18.05 mm) | 5.29–4.07 | 1.82–1.96 |
| `g0_perc` ($8\times$) | 0.125, 0.25, 0.50, 1.00 | **Not invariant** (+29% over $0.25\text{–}1.0$) | 0.25–0.38 | 1.22–1.82 | 37.0–26.4 | **1.80, 1.84, 2.00, 2.37** (9.3–12.2 mm) | 3.06–4.11 | 1.57–1.77 |
| `gf_perc` ($4\times$) | 0.25, 0.50, 0.80, 1.00 | Nearly invariant ($\pm 3\%$) | 0.29–0.45 | 2.30–1.04 | 32.2–28.5 | **2.06, 2.00, 2.06, 2.11** (10.3–10.9 mm) | 3.47–3.73 | 1.64–1.79 |
| `mus1_perc` | 0.35, 0.42, 0.50 | Decreases with $\mu_{s1}$ (−19%) | 0.34–0.40 | 1.56–1.64 | 28.6–33.8 | 2.22, 2.00, 1.80 (11.5–9.3 mm) | 3.92–3.15 | 1.60–1.66 |
| `xif_perc` (nonlocal) | 0.00, 0.05, 0.10 | Nearly invariant ($<3\%$) | 0.38–0.38 | 1.62–1.59 | 31.4–30.5 | **2.00, 2.02, 2.05** (10.3–10.6 mm) | 3.47–3.62 | 1.65–1.68 |
| `phi_perc` | 0.390, 0.405, 0.415* | Strong BGP $\tau_c$ shift at 0.415* | 0.74–0.15 | 0.50–2.09 | 20.1–31.4 | 2.24, 2.00, 3.36 (11.6–17.3 mm) | 4.11, 3.47, 5.41 | 1.65–2.27 |

\*At $\phi_b = 0.415$, BGP underpredicts WC $\tau_c$ by $31.6\%$ (Sec. 2.1). †Excluding delocalizing $L = 0.6\text{ m}$ ($2.20$). ‡Excluding still-relaxing $k_m = 30$ ($2.48$). §Excluding downstream-moving $R = 3\text{ mm}$ ($c < 0$).

**Summary of what Table 2 proves about length scaling and robustness:**
1. **No $R$-proportional, $L$-independent length selection:** In `PERC`, $w_{50}/R \propto L^{0.40}$ across $L = 0.06\text{–}0.60\text{ m}$ ($w_{50} = 1.31 \to 3.25 R$, $\tau_w^{\max} \propto L^{0.63}$, product $\tau_w^{\max} w_{50} \propto L^{1.03}$) and $w_{50}/R \propto k_m^{0.26}$ across $k_m = 40\text{–}300$ ($w_{50} = 1.61 \to 2.71 R$, with $k_m = 30$ stopping at $t = 0.05$). Because $C_D \propto \kappa / R^2$, at fixed $L = 0.2\text{ m}$ the factors $(L/R) C_D \propto R^{-3}$ and $(\tilde c + \tilde u)$ combine to make $w_{50}/R \propto R^{-0.93}$ ($w_{50} = 3.32, 2.00, 1.52 R$ for $R = 3.0, 5.15, 7.0\text{ mm}$), i.e., **nearly constant in millimetres ($9.97, 10.28, 10.60\text{ mm}$; $w_{50} \propto R^{0.07}$)** ([fig_length_scaling_ablations.png](fig_length_scaling_ablations.png)A). Even at fixed $L/R = 38.835$, $w_{50}/R$ falls as $R^{-0.54}$ ($w_{50} = 2.69 \to 1.71 R$) because $C_D \propto R^{-2}$ decreases; at $R = 10$ and $17\text{ mm}$, $C_D$ drops to $1.58\times 10^{-4}$ and $5.45\times 10^{-5}$ and the solver stalls immediately ($t \le 0.09$). In `noPerc`, $w_{50}/R$ grows even more strongly with $L$ ($w_{50} = 1.59 \to 6.58 R$) and likewise shrinks in $R$-units at fixed $L = 0.2\text{ m}$ ($w_{50} = 4.12 \to 1.82 R$ for $R = 3\text{–}10\text{ mm}$).
2. **Accurate robustness breakdown:** In the baseline `PERC` run, $w_{50}$ is nearly invariant only to the contact strain $\gamma_f$ ($2.00\text{–}2.11 R$ over $4\times$), nonlocal diffusion $\xi_f/R \in [0, 0.10]$ ($2.00\text{–}2.05 R$), and constant Navier wall slip $b/R \in [0, 0.30]$ ($1.86\text{–}1.98 R$, Sec. 4.4). It is **not** invariant to permeability $\kappa$ in `PERC` ($1.61 \to 2.71 R$ for $k_m = 40\text{–}300$; fails at $k_m = 30$), **not** invariant to dilatancy strain $\gamma_0$ ($w_{50} = 1.80, 1.84, 2.00, 2.37 R$ across $\gamma_0 = 0.125\text{–}1.00$, fitted by $w_{50} \approx 1.66 R + 0.71 R\gamma_0$ on $[0.25, 1.0]$ and $1.69 R + 0.67 R\gamma_0$ on $[0.125, 1.0]$), and **not** invariant to $\mu_{s1}$, $\phi_b$, $L$, $R$, or $\langle\tau_w\rangle/\tau_c$.
3. **Qualitative $c/U$ trend vs digitized Fig. 3C:** Digitizing Bougouin Fig. 3C ([bougouin_fig3c_digitized.csv](bougouin_fig3c_digitized.csv), 22 $c/U$ and 19 $\ell/2R$ points; axis fit max error $0.16\text{ px}$ in $x$, $1.2\text{–}1.9\text{ px}$ in $y$) shows $c/U$ decreasing with larger $R$ ($R=3\text{ mm}$: $2.05\text{–}3.26$; $R=5\text{ mm}$, non-green: $0.85\text{–}2.99$; $R=17\text{ mm}$: $0.56\text{–}1.01$) and lowest at $\phi=0.39$ ($0.71\text{–}1.18$). Our model qualitatively reproduces the direction of this trend (higher $c/U$ at larger $C_D \propto \kappa/R^2$ and lower $c/U$ at $\phi = 0.39$: $0.67$), but at $k_m = 100$ `PERC` overpredicts cornstarch $c/U$ ($2.03\text{–}6.05$ vs $1.5 \pm 1.0$) and does not match $\ell/2R$ across pipe radii or species.

**Co-moving-frame Newton continuation down to $k_m = 10$ and $R = 15\text{ mm}$ ([run_comoving_continuation.py](run_comoving_continuation.py), [comoving_continuation.csv](comoving_continuation.csv)):** To test whether the low-$C_D$ failure of time-marching hides a transition to radial compaction screening, we solved the steady traveling-wave PDE directly in the co-moving frame $\xi = x + ct$ via a fully coupled Newton solver (residuals $< 10^{-7}$, eliminating time-splitting stiffness; note that first-order co-moving upwinding with $v_x = u_{p,x} + c$ adds modest axial diffusion relative to lab-frame time-marching, giving $w_{50} = 2.25 R$ at $48\times 10$ and $2.20 R$ at $72\times 14$ vs $2.00 R$ in lab-frame `PERC`). Continuing `PERC` ($L = 0.2\text{ m}, R = 5.15\text{ mm}$) across a full decade from $k_m = 100$ down to $k_m = 10$ ($C_D = 5.94\times 10^{-5}$, approaching Carman–Kozeny cornstarch $k_m = 7.1$) gives $w_{50} = 2.25, 2.04, 1.94, 1.71, 1.67, 1.68, 1.84 R$ ($k_m = 100, 70, 50, 30, 20, 14, 10$), while $u$ drops from $0.3765$ to $0.0816$ and $c$ from $1.919$ to $0.266$. Likewise, continuing at fixed $L/R = 38.835$ ($k_m = 100$) across $R = 5.15, 7.0, 10.0, 13.0, 15.0\text{ mm}$ gives $w_{50} = 2.25, 1.96, 1.69, 1.67, 1.71 R$ ($11.6\text{–}25.6\text{ mm}$, $u: 0.3765 \to 0.1192$). Across this entire decade of $C_D$, the radial pore-pressure rms remains $\text{rms}(P_p^{\text{ex}} - \bar P_p^{\text{ex}})/\bar P_p^{\text{ex}} = 0.040\text{–}0.065$ ($>93\%$ 1D axial mode) and the 1D axial dipole scaling ratio remains constant within $\pm 2.5\%$ ($w_{50}/\ell_{\text{1D}} = 1.67\text{–}1.75$), including the slight upturn at $k_m = 10$ as the traveling-wave branch approaches a low-$C_D$ jamming/extinction limit ($u, c \to 0$ near $C_D \approx 5.8\times 10^{-5}$). Thus, no radial compaction-screening transition appears down to $k_m = 10$ ($R = 15\text{ mm}$ at fixed $L/R$).

### 4.2 Near-Onset Contraction

At fixed geometry ($L = 0.2\text{ m}, R = 5.15\text{ mm}, k_m = 100$), both `PERC` and `noPerc` ([fig_scaling_convergence.png](fig_scaling_convergence.png)A) reproduce the near-onset contraction digitized from Bougouin Fig. 3C ($\ell/2R: 0.37 \text{ at } 1.01\tau_c \to 0.77 \text{ at } 1.63\tau_c \to 1.09 \text{ at } 3.03\tau_c \to 1.2\text{–}2.0$ above $4\tau_c$):
- **`PERC` ($k_m=100, L=0.2\text{ m}$):** as $\langle\tau_w\rangle/\tau_c$ drops $2.90 \to 2.00 \to 1.60 \to 1.30 \to 1.05$, $w_{50}/R$ shrinks $2.39 \to 2.00 \to 1.78 \to 1.59 \to 1.43$ ($w_{10}/2R: 2.07 \to 1.73 \to 1.57 \to 1.42 \to 1.19$), $c/u$ drops $6.05 \to 4.29 \to 3.45 \to 2.74 \to 2.03$, and $\tau_w^{\max}$ drops $40.9 \to 16.7$.
- **`noPerc` ($k_m=100, L=0.2\text{ m}$):** $w_{50}/R$ shrinks $3.75 \to 2.91 \to 1.90 \to 1.59$ ($w_{10}/2R: 2.92 \to 2.36 \to 1.49 \to 1.15$), $c/u$ drops $2.16 \to 1.63 \to 1.12 \to 0.76$.

In this model, contraction as $\langle\tau_w\rangle \to \tau_c^+$ follows directly from the global excess load $I_{\text{sol}} = (L/R)(\langle\tilde\tau_w\rangle - \tilde\tau_{\text{lam}})$ shrinking toward zero while peak stress remains well above $\tau_c$, reducing the 1D axial dipole scale $\ell_{\text{1D}}/R \propto \sqrt{\mathcal{L}/(\tilde c + \tilde u)}$ (`1.38 -> 0.90 R` in `PERC`, `1.87 -> 0.79 R` in `noPerc`). Note the caveat that in our 1.5D model this same $\mathcal{L}$-dependence also causes $w_{50}$ to keep growing with forcing above onset rather than plateauing at $\sim 1.5 D$ as in the experiments.

### 4.3 Outlet Nucleation and Uniqueness

Three independent checks support the outlet-nucleation mechanism:

1. **Linear stability of uniform Poiseuille ([linear_stability.py](linear_stability.py)):** At $\phi_b = 0.405, C_D = 5.94\times 10^{-6}$ ($k_m = 1$), the uniform DST branch undergoes an abrupt instability strictly at $\tau_w/\tau_c = 1$: for radial Bessel–Neumann mode $k_r = j_{1,1} = 3.8317$ and $g_0 = 0.5, g_f = 0.1$, $\max\operatorname{Re}(\sigma)$ at $k = 0$ jumps from $-0.311$ ($\tau_w/\tau_c = 1.00$) to $+2.986$ ($1.05$), $+6.801$ ($1.10$), $+21.201$ ($1.30$), peaking at $+30.749\,U_c/R$ ($1.60$), while short wavelengths are damped by Darcy diffusion ($k = 30$: $-1.343$ at $1.00$, $+0.286$ at $1.05$). At the baseline PDE value $g_f = 0.5$ ([analytical_summary.json](analytical_summary.json)), the threshold stays strictly at $\tau_w/\tau_c = 1.00$ ($-0.065 \to +0.522$ at $1.05$, peaking at $+6.117\,U_c/R$ at $1.60$).
2. **2D axisymmetric Stokes exit stick-slip singularity ([stokes_2d_check.py](stokes_2d_check.py)):** Poiseuille validation achieves $\max|\tau_w - 2| = 7.94\times 10^{-13}$, $\max|u - (1-r^2)| = 9.77\times 10^{-4}$ ($\Delta r^2/4$). Switching no-slip ($x < 0$) to stress-free ($x \ge 0$, valid even beneath a water pool as in Bougouin M&M) yields:
   - $(60, 15)$ ($\Delta r = 0.0667$): $\tau_{w,\text{lip}}/\tau_{w,\text{ref}} = 1.76$, $\tau_{\text{eff,lip}}/\tau_{w,\text{ref}} = 2.68$, $L_{\text{exit}}(>1.15) = 0.33 R$.
   - $(100, 25)$ ($\Delta r = 0.0400$): $\tau_{w,\text{lip}}/\tau_{w,\text{ref}} = 2.21$, $\tau_{\text{eff,lip}}/\tau_{w,\text{ref}} = 3.64$, $L_{\text{exit}}(>1.15) = 0.30 R$.
   - $(140, 35)$ ($\Delta r = 0.0286$): $\tau_{w,\text{lip}}/\tau_{w,\text{ref}} = 2.59$, $\tau_{\text{eff,lip}}/\tau_{w,\text{ref}} = 5.32$, $L_{\text{exit}}(>1.15) = 0.29 R$.
   Wall stress diverges as $\sim \Delta r^{-0.45}$ (classic $-1/2$ stick-slip exponent) over $\sim 0.3 R$, so the outlet lip always crosses $\tau_c$ first — consistent with Bougouin Fig. 4B's abortive spikes downstream of $S_1$ and immediate re-nucleation when soliton #1 exits.
3. **Seed-free dynamic nucleation & uniqueness ([run_diagnostics.py](run_diagnostics.py)):** Starting from uniform $f = 0, \phi = \phi_b$ (zero soliton seed) at $k_m = 30, \langle\tau_w\rangle/\tau_c = 1.30$, `noPerc`:
   - **With imposed exit-lip stress multiplier ($A_{\text{lip}} = 0.8, L_{\text{lip}} = 0.5$):** nucleates spontaneously **at the exit lip** (`nuc_t = 1.47` at `x = -0.62 R`), hits a transient peak $\tau_w^{\max} = 28.5$ (relaxing to $\tau_w^{\max} = 23.2$ at `t = 9.98`), detaches and propagates upstream (`x = -3.88 R` at `t = 9.98`), clamping $u = 0.358$, $\tau_w^{\text{lam}} = 0.30$, $w_{50} = 1.50 R$, and suppressing both boundaries ($f_{\text{exit}} = 0.0040$, $f_{\text{in}} = 0.0004$).
   - **Control ($A_{\text{lip}} = 0.0$):** fails to nucleate at the exit; instead nucleates later in the upstream bulk (`nuc_t = 2.83` at `x = -12.12 R`, where the inlet BC pins fresh $\phi = \phi_b$).

   *Honest caveats:* At $k_m = 30$ and $\langle\tau_w\rangle/\tau_c = 1.05$, the Dirichlet exit BC $\psi(0) = 0$ drains the $0.125 R$ exit lip fast enough at elevated $C_D$ that nucleation did not fire for $t \le 14$; similarly, a slow ramp (`0.80→1.30`) allowed inlet-BC pinning to compete with the exit lip.

### 4.4 Near-Wall Shear Rate, Dilation-Layer Thickness, Slip, and 2D Stokes Diagnostics

From converged $96\times 16$ snapshots at raised permeability ($k_m = 100, L = 0.2\text{ m}, \langle\tau_w\rangle/\tau_c = 2.0$; `soliton_snapshot_noperc.npz`, `soliton_snapshot_perc.npz`) fed into the independent 2D axisymmetric MAC Stokes solver ([diagnostics_summary.json](diagnostics_summary.json)):

| Diagnostic | `noPerc` ($k_m{=}100, \tilde\tau_w{=}2.0$) | `PERC` ($k_m{=}100, \tilde\tau_w{=}2.0$) | Bougouin et al. (2024) |
|---|---:|---:|---|
| 1.5D $\tau_w^{\max}/\tau_c$ (Pa) vs 2D Stokes | 22.46 (80.5 Pa) vs **20.79** (−7.4%) | 31.09 (111.4 Pa) vs **29.28** (−5.8%) | $L{=}0.2$ m: $25\text{–}85\,\tau_c$ |
| 1.5D $w_{50}/R$ vs 2D Stokes | 2.71 vs **2.90** (+7.0%) | 1.88 vs **2.20** (+17.3%) | — |
| 1.5D $w_{10}/R$ vs 2D Stokes | 4.38 vs **4.60** (+5.3%) | 3.75 vs **3.70** (−1.3%) | $\ell = 3.0 \pm 1.0 R$, $\ell_{\text{drop}} \approx 1.4 R$ |
| 2D Stokes $l_{\text{plug}}(U_c/U{<}1.5)$ / $U_c^{\min}/U$ | 5.50 R / **1.111** | 4.80 R / **1.103** | Plug profile |
| 2D Stokes $\max|P_w - P_{\text{axis}}|/\tau_w^{\max}$ | **0.703** | **0.494** | (Omitted by 1.5D) |
| Near-wall shear band $\delta_{\text{sh}}(50\%)$ / $\delta_{\text{sh}}(5\%)$ | **0.062 R** (320 $\mu$m) / 0.44 R | **0.125 R** (640 $\mu$m) / 0.88 R | Open (model prediction at $k_m{=}100$) |
| Radial dilation layer $\delta_\phi$ ($\phi{<}\phi_b{-}0.005$) | **0.250 R** (1.29 mm) | **0.188 R** (0.97 mm) | Open (model prediction at $k_m{=}100$) |
| Wall shear rate $\dot\gamma_w$ [$U_c/R$] (phys. $\text{s}^{-1}$) | 4.85 (24.8 s$^{-1}$) | 2.38 (12.2 s$^{-1}$) | $\sim U/R$ order |
| 2D Stokes $u(r{=}0.98)/U$ (no-slip): up / FS / down | 0.098 / 0.197 / 0.237 | 0.093 / 0.134 / 0.231 | 0.06 / 0.6 / 0.13 |
| **Ratio $U_w^{\text{down}} / U_w^{\text{up}}$** | **2.41** | **2.47** | **$0.13/0.06 = 2.17$** ($\eta_0(0.405)/\eta_0(0.385)=2.25$) |
| Peak suction $\psi_{\max}/\tau_c$ (Pa) | 53.39 (191 Pa) | 85.27 (306 Pa) | See Fig. 3D caveat below |

- **Poiseuille$\leftrightarrow$plug rearrangement on scale $R$:** For an idealized high-viscosity soliton core ($\ell_{\text{core}} = 2.0 R$, core/wall ratio $10$, $M = 10, 100, 500$), [stokes_2d_check.py](stokes_2d_check.py) gives $l_{\text{plug}}(U_c/U < 1.8) = 3.30, 3.90, 4.10 R$ (adding $\sim 0.95\text{–}1.05 R$ per end, matching Bougouin's $\ell_{\text{vel}} - \ell_{\text{drop}} \approx 3.0 R - 1.4 R = 1.6 R$) and antisymmetric radial pressure difference $(P_w - P_{\text{axis}})/\tau_w^{\max} = \mp 0.797, \mp 0.892, \mp 0.925$ at front/tail. Notably, this genuinely 2D geometric pressure/velocity feedback on scale $R$ is omitted from the 1.5D lubrication PDE and is a prime candidate for the missing geometric length-selection mechanism.
- **Why $U_w^{\text{FS}} \approx 0.6 U$ requires stress-dependent wall slip ([run_slip_check.py](run_slip_check.py), [slip_table.csv](slip_table.csv)):** Without slip, even at $r = 0.98$ ($y \approx 103\,\mu\text{m}$), $U_w^{\text{FS}}/U = 0.13\text{–}0.20$. Adding **constant** Navier slip $b/R = 0, 0.01, 0.03, 0.10, 0.30$ (`PERC`) leaves baseline soliton length nearly invariant ($w_{50} = 1.98 \to 1.86 R$, $w_{10} = 3.45 \to 3.20 R$), raises $U_w^{\text{FS}}(50\,\mu\text{m})/U$ from $0.056$ to $0.644$, lowers $c/u$ from $4.23$ to $0.83$, **but** raises upstream $U_w^{\text{up}}/U$ to $0.562$. Therefore slip must be **stress-dependent**, as produced by a microscopic depleted wall layer where only the ratio $h_{\text{slip}}/\eta_{\text{slip}} = 2\times 10^{-5}\text{ m}/(\text{Pa}\cdot\text{s})$ is calibrated (e.g., $h_{\text{slip}} = 1\,\mu\text{m} \ll 100\,\mu\text{m}$, $\eta_{\text{slip}} = 0.05\text{ Pa}\cdot\text{s}$; [analytical_checks.py](analytical_checks.py)) to hit $0.596$ at $2\text{ kPa}$:
  $$b(\tau_w) = h_{\text{slip}}\left(\frac{\eta_{\text{eff}}(\tau_w)}{\eta_{\text{slip}}} - 1\right) \implies \begin{cases}\text{Laminar } (\eta_{\text{eff}}{=}0.175\text{ Pa}\cdot\text{s}): & b/R = 0.0005,\; U_w(50\,\mu\text{m})/U = \mathbf{0.041},\\ \text{Soliton } (L{=}0.2\text{ m},\,80\text{ Pa}): & b/R = 0.0152,\; U_w(50\,\mu\text{m})/U = 0.094,\\ \text{Soliton } (L{=}2\text{ m},\,500\text{ Pa}): & b/R = 0.0860,\; U_w(50\,\mu\text{m})/U = 0.285,\\ \text{Soliton } (L{=}2\text{ m},\,1\text{ kPa}): & b/R = 0.1722,\; U_w(50\,\mu\text{m})/U = 0.431,\\ \text{Soliton } (L{=}2\text{ m},\,2\text{ kPa},\,\eta_{\text{eff}}{=}88.8\text{ Pa}\cdot\text{s}): & b/R = 0.3446,\; U_w(50\,\mu\text{m})/U = \mathbf{0.596}.\end{cases}$$
- **Honest Fig. 3D bubble-expansion paradox:** In Bougouin Fig. 3D ($\phi = 0.39, \langle\tau_w\rangle = 20.5\text{ Pa}, L = 2.0\text{ m}$), exact pipe force balance gives $\Delta P_{\text{drop}} = 2L(\langle\tau_w\rangle - \tau_c)/R = 11.6\text{ kPa}$ ($0.11\text{ atm}$, ideal-gas radius ratio $R_b/R_0 = 1.04$, Table 1) and $\tau_w^{\text{FS}}/\mu \approx 5\text{–}6\text{ kPa}$. Our continuum Darcy+BGP model yields $\psi_{\max} \approx 2.4\text{–}2.7\,\tau_w^{\max}$ ($191\text{–}306\text{ Pa}$ at $k_m = 100$), which scales to $\sim 5\text{–}6\text{ kPa}$ at $\tau_w^{\text{FS}} = 2\text{ kPa}$ — **$\sim 15\times$ below** the $\sim 1\text{ atm}$ drop inferred from $2\text{–}4\times$ bubble-diameter growth. Resolving this remains open (possible sub-millimeter stress spike, grain-pair lubrication suction, or Laplace/gas-nucleation effects; Bougouin SI.5 was inaccessible).

---

## 5. Mesh, Timestep, Regularization, and Window-Length Convergence (Table 3)

All runs from [convergence_table.csv](convergence_table.csv) (`PERC` baseline: $\langle\tau_w\rangle/\tau_c = 2.0, L = 0.2\text{ m}, k_m = 100, g_0 = g_f = 0.5$; `noPerc` check: $\langle\tau_w\rangle/\tau_c = 1.3$). Final Newton residuals: $e_p \le 9\times 10^{-6}$, $e_t \le 6.5\times 10^{-6}$, $e_u \le 2\times 10^{-16}$.

| Study | $(N_x, N_r)$ | $\Delta t_{\max}$ | $\varepsilon_\mu$ | $L_w/R$ | $u/U_c$ | $c/U_c$ | $c/u$ | $\tau_w^{\max}/\tau_c$ | $w_{50}/R$ | $w_{10}/R$ | $\dot\gamma_w$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Mesh (`PERC`) | $(32, 8)$ | 0.04 | 0.0100 | 16 | 0.3653 | 1.5721 | 4.304 | 31.51 | 1.987 | 3.424 | 1.947 |
| Mesh (`PERC`) | $(48, 10)$ | 0.04 | 0.0100 | 16 | 0.3767 | 1.6159 | 4.290 | 31.36 | 1.996 | 3.467 | 2.125 |
| Mesh (`PERC`) | $(64, 14)$ | 0.04 | 0.0100 | 16 | 0.3778 | 1.6090 | 4.259 | 31.03 | 1.993 | 3.549 | 2.347 |
| Mesh (`PERC`) | $(96, 18)$ | 0.04 | 0.0100 | 16 | 0.3877 | 1.6268 | 4.196 | 31.14 | 1.977 | 3.516 | 2.552 |
| **Mesh (`PERC`, finest)** | **$(128, 22)$** | 0.04 | 0.0100 | 16 | **0.3921** | **1.6275** | **4.151** | **31.14** | **1.979** | **3.519** | **2.698** |
| Mesh (`noPerc`) | $(32, 8)$ | 0.04 | 0.0100 | 16 | 0.5720 | 0.6003 | 1.049 | 15.35 | 2.038 | 3.172 | 3.521 |
| Mesh (`noPerc`) | $(48, 10)$ | 0.04 | 0.0100 | 16 | 0.5857 | 0.6738 | 1.150 | 16.03 | 1.904 | 3.001 | 4.003 |
| Mesh (`noPerc`) | $(64, 14)$ | 0.04 | 0.0100 | 16 | 0.5830 | 0.6682 | 1.146 | 15.82 | 1.928 | 3.096 | 4.557 |
| Mesh (`noPerc`, finest) | $(96, 18)$ | 0.04 | 0.0100 | 16 | 0.6053 | 0.6954 | 1.149 | 15.92 | 1.877 | 3.005 | 5.095 |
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

- **Mesh:** From $(96, 18)$ to $(128, 22)$, $\tau_w^{\max}$ and $c$ change by $0.00\%\text{–}0.04\%$, $w_{50}$ by $0.10\%$, $w_{10}$ by $0.09\%$. Peak $\dot\gamma_w$ continues to sharpen mildly ($+5.7\%$, as the innermost Coulomb wall sublayer thins; near-wall velocities are therefore reported at fixed physical depths $y = 50, 103\,\mu\text{m}$).
- **Timestep:** First-order convergence ($\Delta u$: $+0.0330 \to +0.0230 \to +0.0135$; $\Delta c$: $+0.185 \to +0.122 \to +0.071$). From $\Delta t_{\max} = 0.04 \to 0.01$, shifts are $\tau_w^{\max}: -0.41\%$, $w_{50}: -1.85\%$, $w_{10}: -1.50\%$, $c/u: +2.05\%$, while $u$ increases $+9.69\%$ and $c$ $+11.96\%$.
- **Coulomb regularization:** Smooth convergence to a finite $\varepsilon_\mu \to 0$ limit ($\Delta u$: $+0.1458 \to +0.0424 \to +0.0116$; $\Delta w_{50}$: $-0.431 \to -0.076 \to -0.027$).
- **Window length:** $L_w = 16 \to 32 R$ changes $c$ by $0.2\%$, $w_{10}$ by $0.3\%$, $w_{50}$ by $1.1\%$.

---

## 6. Derived Results vs Modeling Assumptions & Open Gaps

- **Derived quantitative results (in the raised-permeability 1.5D regime and independent checks):**
  1. Exact global axial force balance ($I_{\text{sol}} = (L/R)(\langle\tilde\tau_w\rangle - \tilde\tau_{\text{lam}})$) and exact cross-section-averaged Darcy identity ($-C_D \partial_{xx}\bar\psi = \bar S(x)$, zero radial eigenvalue), leading to the approximate 1D axial dipole scaling $\ell_{\text{1D}}/R = \sqrt{\phi_b \mathcal{L}/[\mu_{\text{eff}}(\tilde c+\tilde u)\Delta\bar\phi]}$ that collapses all converged `PERC` ($w_{50}/\ell_{\text{1D}} = 1.54\text{–}1.87$) and steady `noPerc` ($1.72\text{–}2.12$) runs.
  2. Static and dynamical Mode 1–3 + pure-1D-axial ablations demonstrating that **axial compaction–dilation balance** localizes positive cross-section-spanning suction into a steady traveling pulse (Mode 1 fails to localize; Mode 2 kills the soliton and produces core tension), while **disabling radial Darcy variation ($k_r \equiv 0$) leaves $w_{50}$ unchanged within $0.5\text{–}2.1\%$** — showing why radial Bessel screening does not set the soliton length in the converged 1.5D regime.
  3. At fixed geometry ($k_m = 100, L = 0.2\text{ m}, R = 5.15\text{ mm}$), converged traveling solitons (`PERC`: $w_{50} = 1.98 R, w_{10} = 3.52 R$) that contract toward onset ($w_{50}: 2.39 \to 1.43 R$ as $\langle\tau_w\rangle/\tau_c: 2.90 \to 1.05$) and are nearly invariant to $\gamma_f$ ($2.00\text{–}2.11 R$), $\xi_f/R \le 0.10$ ($2.00\text{–}2.05 R$), and constant wall slip $b/R \le 0.30$ ($1.86\text{–}1.98 R$), while **not** invariant to $L$, $R$, $\kappa$ (`PERC`: $1.61 \to 2.71 R$ for $k_m = 40\text{–}300$, stops at $k_m = 30$; `noPerc`: $2.70\text{–}3.29 R$ for $k_m = 30\text{–}300$ with $k_m = 30, 60$ relaxing), $\gamma_0$ ($1.80 \to 2.37 R$ for $\gamma_0 = 0.125\text{–}1.00$), $\mu_{s1}$, or $\phi_b$.
  4. Exit-lip stick-slip stress divergence ($\sim \Delta r^{-0.45}$ over $0.29\text{–}0.33 R$, persisting submerged in water), abrupt uniform-flow linear instability strictly at $\tau_w = \tau_c$, and seed-free spontaneous exit nucleation at $k_m = 30, \langle\tau_w\rangle/\tau_c = 1.30$ (`nuc_t = 1.47` at `x = -0.62 R` vs control `2.83` at `x = -12.12 R`) with global uniqueness clamping.
  5. Independent 2D axisymmetric MAC Stokes validation of $k_m = 100$ snapshots ($\tau_w^{\max}$ within $5.8\text{–}7.4\%$, $w_{10}$ within $1.3\text{–}5.3\%$, plug flow $U_c^{\min}/U = 1.10\text{–}1.11$, $U_w^{\text{down}}/U_w^{\text{up}} = 2.41\text{–}2.47$ vs Bougouin $2.17$), raised-permeability predictions $\delta_\phi = 0.19\text{–}0.25 R$, $\dot\gamma_w = 2.4\text{–}4.9\,U_c/R$, and calibrated stress-dependent wall-depletion slip scaling reconciling $U_w^{\text{up}} = 0.041 U$ and $U_w^{\text{FS}} = 0.596 U$.
- **Remaining open gaps & modeling limitations:**
  1. **Geometric length selection ($\ell \sim D \propto R$ independent of $L$ and $\kappa$) remains OPEN:** Our 1.5D model does **not** select a length proportional to $R$ and independent of $L$ ($w_{50}/R \propto L^{0.40}$ and $k_m^{0.26}$ in `PERC`, and $w_{50} = 10.0, 10.3, 10.6\text{ mm}$ nearly constant in millimetres across $R = 3.0, 5.15, 7.0\text{ mm}$ at $L = 0.2\text{ m}$). Radial compaction screening in the fine-cornstarch low-$C_D$ limit ($k_m = 1$) remains an untested hypothesis, and time-coupled 2D axisymmetric Stokes feedback (where Poiseuille$\leftrightarrow$plug rearrangement and $|P_w - P_{\text{axis}}|/\tau_w^{\max} = 0.49\text{–}0.70$ naturally introduce scale $R$) is not yet coupled into the time-marching PDE.
  2. **Low-$C_D$ / fine-cornstarch and large-radius solver limits:** Direct time-marching stalls immediately at $k_m = 30$ (`PERC`), $R = 10, 17\text{ mm}$ (`PERC` fixed-$L$ and fixed-$L/R$; `noPerc` fixed-$L/R$, plus $R = 17\text{ mm}$ fixed-$L$), and true fine cornstarch ($k_m = 1, L = 2\text{ m}, C_D = 5.94\times 10^{-6}$). Co-moving-frame Newton continuation extends `PERC` down to $k_m = 10$ ($C_D = 5.94\times 10^{-5}$) and $R = 15\text{ mm}$ (fixed $L/R$), where the traveling-wave branch approaches a low-$C_D$ jamming limit ($u \to 0.08, c \to 0.27$) while remaining $>93\%$ 1D axial ($w_{50}/\ell_{\text{1D}} = 1.67\text{–}1.75$); fine cornstarch $k_m = 1, L = 2\text{ m}$ remains unreached.
  3. **Fig. 3D bubble-expansion gap:** Macroscopic force balance and continuum Darcy suction ($\sim 5\text{–}6\text{ kPa}$ at $\tau_w^{\text{FS}} = 2\text{ kPa}$) remain $\sim 15\times$ below the $\sim 1\text{ atm}$ drop inferred from $2\text{–}4\times$ bubble-diameter growth.
  4. **Constitutive & exit-BC caveats:** BGP $\tau_c(\phi)$ deviates from pure WC away from $\phi = 0.405$; at $k_m = 30, \langle\tau_w\rangle/\tau_c = 1.05$, Dirichlet $\psi(0) = 0$ drains the lip and prevents nucleation for $t \le 14$; experimental measurements of $\delta_{\text{sh}}, \delta_\phi, \dot\gamma_w$ inside the soliton remain needed.

---

## 7. Reproduction Command and Files

Files in this submission folder:
- Code: `sim_soliton.py`, `stokes_2d_check.py`, `linear_stability.py`, `analytical_checks.py`, `run_diagnostics.py`, `run_ablations.py`, `run_comoving_continuation.py`, `run_slip_check.py`, `run_convergence.py`, `digitize_fig3c.py`, `make_figures.py`
- Data & figures: `bougouin_fig3c_digitized.csv`, `convergence_table.csv`, `sensitivity_table.csv`, `ablation_table.csv`, `ablation_summary.json`, `comoving_continuation.csv`, `slip_table.csv`, `analytical_summary.json`, `diagnostics_summary.json`, `soliton_snapshot_perc.npz`, `soliton_snapshot_noperc.npz`, `fig_soliton_structure.png`, `fig_scaling_convergence.png`, `fig_length_scaling_ablations.png`

Every script resolves its own directory (`os.path.dirname(os.path.abspath(__file__))`) and runs cleanly from inside the submission folder (or by passing a relative/absolute path to each script). Full reproduction command (~15.5 min single-core; fast analytical + Stokes + ablation + continuation checks < 4.5 min):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 bash -c '
  python3 analytical_checks.py &&
  python3 linear_stability.py &&
  python3 stokes_2d_check.py &&
  python3 run_diagnostics.py &&
  python3 run_ablations.py &&
  python3 run_comoving_continuation.py &&
  python3 run_slip_check.py &&
  python3 run_convergence.py &&
  python3 make_figures.py
'
```
(Optional re-digitization requires the open-access PMC11046699 Fig. 3C crop passed as the first argument to `python3 digitize_fig3c.py <fig03c_crop.png>`.)
